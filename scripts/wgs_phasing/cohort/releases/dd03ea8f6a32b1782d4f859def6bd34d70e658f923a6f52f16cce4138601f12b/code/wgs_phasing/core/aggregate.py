"""Freeze one accepted donor WGS batch and mark duplicates within physical preparations."""
import argparse
from collections import Counter,defaultdict
from contextlib import ExitStack
import fcntl
from itertools import groupby
import json
import os
from pathlib import Path
import re
import subprocess
import tempfile

def safe_id(s):
    if not isinstance(s,str) or not re.fullmatch(r'[A-Za-z0-9_][A-Za-z0-9_.-]*',s):
        raise ValueError(f'Invalid sample/version identifier: {s!r}')
    return s

def check_batch(b):
    safe_id(b['sample'])
    safe_id(b['version'])
    seen,ids,paths,libraries=set(),set(),set(),set()
    if not b['units'] or b['assay'] not in ('WGS','FamilyWGS') or not b.get('pooling_decision'):
        raise ValueError('Expected an accepted donor/library batch')
    for u in b['units']:
        take=set(u['read_set_ids'])
        if (not take or len(take)!=len(u['read_set_ids']) or '' in take or seen&take
            or u['unit'] in ids or str(Path(u['bam']).resolve()) in paths):
            raise ValueError('Repeated delivery or unspecified sequencing read set')
        if (u['sample']!=b['sample'] or u['reference']!=b['reference'] or u['assay']!=b['assay']
            or u['decision'] not in ('baseline','same_library_increment','distinct_library')
            or not all(u.get(k) for k in ('identity_evidence','physical_library_evidence','clone','preparation','coverage_stratum','rg_libraries'))
            or not u.get('complete_templates') or u.get('previous_duplicate_removal') not in ('retained','removed','unknown')):
            raise ValueError(f'Unqualified or incompatible WGS source {u["unit"]}')
        if not all(str(rg) and str(lb).strip() for rg,lb in u['rg_libraries'].items()):
            raise ValueError('Unresolved physical-library membership')
        physical=set(u['rg_libraries'].values())
        if u['decision']=='same_library_increment' and not physical<=libraries:
            raise ValueError('Existing library increment refers to an unrepresented original library')
        if u['decision']=='distinct_library' and physical & libraries:
            raise ValueError('Distinct preparation would overlap an existing duplicate domain')
        libraries.update(physical)
        seen.update(take)
        ids.add(u['unit'])
        paths.add(str(Path(u['bam']).resolve()))
    return sorted(seen)

def run(*args):
    subprocess.run(['samtools',*map(str,args)],check=True)

def merge(paths,out,threads):
    if len(paths)==1:
        os.link(paths[0],out)
    else:
        run('merge','-c','-p','-@',threads,'-o',out,*paths)

def aggregate(b,dest,threads):
    import pysam
    check_batch(b)
    # Capture mutable path/stat separately from the human-readable frozen decisions.
    identity=[(str(Path(u['bam']).resolve()),os.stat(u['bam']).st_size,os.stat(u['bam']).st_mtime_ns) for u in b['units']]
    objects=[(os.stat(path).st_dev,os.stat(path).st_ino) for path,_,_ in identity]
    if len(objects)!=len(set(objects)):
        raise ValueError('Repeated delivery through a hard-linked BAM')
    receipt=json.loads(json.dumps(dict(batch=b,inputs=identity)))
    dest=Path(dest)/b['sample']/b['version']
    dest.parent.mkdir(parents=True,exist_ok=True)
    with (dest.parent/(dest.name+'.lock')).open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        overlap = None
        if dest.exists():
            saved=json.loads((dest/'aggregation.json').read_text())
            if saved['frozen']!=receipt:
                raise ValueError('New input requires new donor version')
            if len(b['units'])>1:
                from delivery_overlap import METHOD, audit, file_key
                previous = saved.get('source_overlap') or {}
                sources = previous.get('sources', {})
                current = all(sources.get(u['unit'],{}).get('identity',{}).get('source') == file_key(u['bam'])
                              for u in b['units'])
                if previous.get('method') != METHOD or not current:
                    refreshed = audit(b,dest.parent/'.delivery_catalogues',threads)
                    if previous.get('method') == METHOD and any(
                            sources[u]['sha256'] != v['sha256'] for u,v in refreshed['sources'].items()):
                        raise ValueError('New source content requires a new donor version')
            run('quickcheck',dest/'donor.bam')
            if not (dest/'donor.bam.bai').is_file():
                raise ValueError('Missing accepted donor index')
            return dest/'donor.bam'
        if len(b['units'])>1:
            from delivery_overlap import audit
            overlap = audit(b,dest.parent/'.delivery_catalogues',threads)
        with tempfile.TemporaryDirectory(dir=dest.parent) as scratch:
            work=Path(scratch)
            result=work/'publish'
            result.mkdir()
            byrg=defaultdict(list)
            metadata={}
            lib_of={}
            units={}
            master_sq=None
            ref=Path(b['reference'])
            with open(str(ref)+'.fai') as f:
                dictionary=[(s[0],int(s[1])) for line in f if (s:=line.split())]
            for i,u in enumerate(b['units']):
                n=Counter()
                with pysam.AlignmentFile(u['bam'],'rb') as src,ExitStack() as stack:
                    h=src.header.to_dict()
                    sq=h['SQ']
                    if [(x['SN'],x['LN']) for x in sq]!=dictionary or (master_sq is not None and sq!=master_sq):
                        raise ValueError('Native reference dictionary differs across input BAMs')
                    master_sq=sq
                    groups={r['ID']:r for r in h.get('RG',[])}
                    if set(groups)!=set(u['rg_libraries']) or len(groups)!=len(h.get('RG',[])):
                        raise ValueError('Every native RG must be assigned to a physical library exactly once')
                    handles={}
                    for j,(rg,row) in enumerate(groups.items()):
                        lib=u['rg_libraries'][rg]
                        if (row.get('SM')!=b['sample'] or metadata.get(rg,row)!=row or lib_of.get(rg,lib)!=lib):
                            raise ValueError('Unresolved SM/RG collision or conflicting physical library')
                        metadata[rg]=row
                        lib_of[rg]=lib
                        part=work/f'unit{i}.rg{j}.bam'
                        handles[rg]=stack.enter_context(pysam.AlignmentFile(str(part),'wb',header={**h,'RG':[row]}))
                        byrg[rg].append(part)
                    for read in src.fetch(until_eof=True):
                        rg=read.get_tag('RG')
                        n['records']+=1
                        n['old_duplicate']+=read.is_duplicate
                        read.is_duplicate=False
                        for tag in ('ms','MC','dt','do','dc'):
                            if read.has_tag(tag):
                                read.set_tag(tag,None)
                        handles[rg].write(read)
                units[u['unit']]=dict(n)
            libraries=defaultdict(list)
            for i,(rg,parts) in enumerate(sorted(byrg.items())):
                # Collation groups templates in each actual RG, never the duplicate-decision domain.
                combined=work/f'r{i}.combined.bam'
                if len(parts)==1:
                    os.link(parts[0],combined)
                else:
                    run('cat','-o',combined,*parts)
                names=work/f'r{i}.names.bam'
                # A full name sort makes equal-score duplicate representatives reproducible
                # when the same complete templates arrive in different input files.
                run('sort','-n','-@',threads,'-T',work/f'name{i}','-o',names,combined)
                with pysam.AlignmentFile(names,'rb') as f:
                    for qname,group in groupby(f.fetch(until_eof=True),lambda r:r.query_name):
                        mates=Counter((r.is_read1,r.is_read2) for r in group if not r.is_secondary and not r.is_supplementary)
                        if any(n>1 for n in mates.values()):
                            raise ValueError(f'Replayed or colliding primary template in {rg}: {qname}')
                mates=work/f'r{i}.mates.bam'
                ordered=work/f'r{i}.ordered.bam'
                run('fixmate','-m','-@',threads,names,mates)
                run('sort','-@',threads,'-T',work/f'sort{i}','-o',ordered,mates)
                libraries[lib_of[rg]].append(ordered)
            marked=[]
            library_counts={}
            for i,(lib,parts) in enumerate(sorted(libraries.items())):
                merged=work/f'library{i}.bam'
                dst=work/f'library{i}.marked.bam'
                merge(parts,merged,threads)
                run('markdup','-c','-m','t','-@',threads,'-s','-f',result/f'library{i}.markdup.txt',merged,dst)
                marked.append(dst)
                with pysam.AlignmentFile(dst,'rb') as f:
                    n=Counter()
                    for r in f.fetch(until_eof=True):
                        n['records']+=1
                        n['duplicates']+=r.is_duplicate
                    library_counts[lib]=dict(n)
            bam=result/'donor.bam'
            merge(marked,bam,threads)
            run('index','-@',threads,bam)
            run('quickcheck',bam)
            if sum(v.get('records',0) for v in units.values())!=sum(v.get('records',0) for v in library_counts.values()):
                raise ValueError('Record count changed across duplicate marking')
            if any((os.stat(path).st_size,os.stat(path).st_mtime_ns)!=(size,mtime) for path,size,mtime in identity):
                raise ValueError('Donor source changed during aggregation')
            (result/'aggregation.json').write_text(json.dumps(dict(frozen=receipt,units=units,libraries=library_counts,source_overlap=overlap),indent=2)+'\n')
            result.rename(dest)
    return dest/'donor.bam'

if __name__=='__main__':
    a=argparse.ArgumentParser()
    a.add_argument('batch',type=Path)
    a.add_argument('destination',type=Path)
    a.add_argument('--threads',type=int,default=2)
    v=a.parse_args()
    print(aggregate(json.loads(v.batch.read_text()),v.destination,v.threads))
