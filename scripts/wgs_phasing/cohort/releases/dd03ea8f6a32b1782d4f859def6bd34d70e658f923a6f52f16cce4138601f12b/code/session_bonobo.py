#!/usr/bin/env python3
"""Bonobo resource, native population evidence and final population decision adapters."""
import argparse
import bisect
from collections import Counter
from contextlib import ExitStack
import fcntl
import gzip
import heapq
import itertools
from pathlib import Path
import shutil
import subprocess
import sys
from types import SimpleNamespace

import pysam
import production_mapping as mapping
import production_population as population
from population_support import phase_helpers as core
from population_support import records

HERE=Path(__file__).resolve().parent
MODELS=('bonobo13','bonobo13_joint','bonobo18','bonobo21')
BASE_ROSTER_SIZE={m:n for m,n in zip(MODELS,(13,13,18,21))}

def checked(condition, message):
    if not condition: raise ValueError(message)

def stamp(path): return population.file_stamp(path)

def verify(files):
    for item in files:
        checked(stamp(item['path'])==item,'Input or output changed: '+item['path'])

def remote_identity(url):
    """A byte-range continuation needs a stable server-side representation."""
    result=subprocess.run(['curl','--silent','--show-error','--fail','--location','--head',
                           '--proto','=https','--proto-redir','=https','--max-time','45',url],
                          capture_output=True,text=True)
    if result.returncode: return {},None
    headers={}
    for line in result.stdout.splitlines():
        if line.startswith('HTTP/'):headers={}
        elif ':' in line:
            key,value=line.split(':',1);headers[key.lower()]=value.strip()
    size=headers.get('content-length','')
    tag=headers.get('etag','')
    validator=tag if tag and not tag.startswith('W/') else headers.get('last-modified')
    return {'url':url,'validator':validator},int(size) if size.isdigit() else None

def validate_download(path,entry,expected_size):
    name=entry['name']
    checked(path.is_file() and path.stat().st_size>0,'Empty resource: '+str(path))
    checked(expected_size is None or path.stat().st_size==expected_size,'Resource size mismatch: '+str(path))
    if name.endswith(('.gz','.tbi','.csi','.bcf')):
        with gzip.open(path,'rb') as fh:
            prefix=fh.read(64)
            if name.endswith(('.fa.gz','.fasta.gz','.fna.gz')):checked(prefix.startswith(b'>'),'Invalid FASTA: '+name)
            elif name.endswith('.vcf.gz'):checked(prefix.startswith(b'##fileformat=VCF'),'Invalid VCF: '+name)
            elif name.endswith(('.csi','.tbi','.bcf')):checked(prefix[:3].lower().decode('ascii')==name[-3:].lower(),'Invalid genomic index or BCF: '+name)
            while fh.read(4*1024*1024): pass
    elif name.endswith('.bb'):
        with path.open('rb') as stream:magic=stream.read(4)
        checked(int.from_bytes(magic,'little')==0x8789F2EB or int.from_bytes(magic,'big')==0x8789F2EB,'Invalid bigBed: '+name)
    elif name.endswith('.bed'):
        with path.open() as stream:
            cols=next((line.split() for line in stream if line.strip() and not line.startswith(('#','track','browser'))),[])
        checked(len(cols)>=3 and cols[1].isdigit() and cols[2].isdigit(),'Invalid BED: '+name)
    measured=population.digest(path)
    checked(not entry.get('sha256') or measured==entry['sha256'].lower(),'Resource SHA-256 mismatch: '+name)
    return measured

def download(cache,entry):
    path=cache/entry['name']
    checked(Path(entry['name']).name==entry['name'] and path.parent==cache and entry['url'].startswith('https://'),'Invalid catalog entry')
    if path.exists(): return path,validate_download(path,entry,entry.get('bytes'))
    partial=path.with_name(path.name+'.partial');state=path.with_name(path.name+'.partial.identity.json')
    identity,remote_size=remote_identity(entry['url'])
    expected_size=entry.get('bytes')
    if expected_size is not None and remote_size is not None:checked(remote_size==expected_size,'Source size changed: '+entry['name'])
    if expected_size is None:expected_size=remote_size
    pinned=bool(entry.get('sha256'))
    resumable=partial.exists() and partial.stat().st_size>0 and (pinned or (identity.get('validator') and state.is_file() and population.load(state)==identity))
    if not resumable:partial.unlink(missing_ok=True)
    population.dump(state,identity)
    if not partial.exists() or expected_size is None or partial.stat().st_size!=expected_size:
        args=['curl','--fail','--location','--retry','3','--retry-all-errors','--proto','=https','--proto-redir','=https','--connect-timeout','30','--speed-limit','64','--speed-time','120','--output',str(partial)]
        extra=['--continue-at','-'] if resumable else []
        if resumable and identity.get('validator'):extra+=['--header','If-Range: '+identity['validator']]
        status=subprocess.run([*args,*extra,entry['url']])
        if resumable and status.returncode in (22,33):
            partial.unlink(missing_ok=True);subprocess.run([*args,entry['url']],check=True)
        else:status.check_returncode()
    try: measured=validate_download(partial,entry,expected_size)
    except (ValueError,OSError,EOFError):
        partial.unlink(missing_ok=True);raise
    partial.replace(path);state.unlink(missing_ok=True)
    return path,measured

def fetch(r,out):
    catalog=population.load(r['catalog']);group=r['group'];root=Path(r['resource_root'])
    cache=root/'population_sources'/group;cache.mkdir(parents=True,exist_ok=True)
    outputs={};hashes={}
    with (cache/'fetch.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        if group=='panpan':
            for name in catalog['panpan_candidates']:
                path=Path(name)
                if path.is_file() and any(Path(name+x).is_file() for x in ('.tbi','.csi')): break
            else: raise FileNotFoundError('Indexed staged PANPAN SNP VCF missing: '+str(catalog['panpan_candidates']))
            outputs={'panpan.vcf.gz':str(path),'panpan_index':next(str(path)+x for x in ('.tbi','.csi') if Path(str(path)+x).is_file())}
        else:
            for entry in catalog['assets'][group]:
                path,measured=download(cache,entry);hashes[path.name]=measured;outputs[path.name]=str(path)
    return outputs,dict(resource_sha256=hashes,group=group)

def alias_set(chrom):
    path=HERE.parent/'inputs/bonobo_reference_assets/mPanPan1_v2.0.alias'
    for line in path.read_text().splitlines():
        fields=line.split('\t')
        if fields[4]==chrom:return {fields[i] for i in (0,1,2,3,4,5,6)}
    raise ValueError('No exact project primary contig aliases for '+chrom)

class Mask:
    def __init__(self,intervals,length):
        self.intervals=[]
        for a,b in sorted(intervals):
            checked(0<=a<b<=length,'Mask interval exceeds native contig')
            if self.intervals and a<=self.intervals[-1][1]: self.intervals[-1][1]=max(b,self.intervals[-1][1])
            else:self.intervals.append([a,b])
        self.starts=[a for a,b in self.intervals]
    def contains(self,position):
        i=bisect.bisect_right(self.starts,position)-1
        return i>=0 and position<self.intervals[i][1]

def read_mask(path,aliases,length,work):
    if path.endswith('.bb'):
        try:import pyBigWig
        except ImportError:
            converter=shutil.which('bigBedToBed')
            if not converter:
                env=Path(path).parent/'python_modules';env.mkdir(exist_ok=True)
                with (env/'install.lock').open('a') as lock:
                    fcntl.flock(lock,fcntl.LOCK_EX);sys.path.insert(0,str(env))
                    try:import pyBigWig
                    except ImportError:
                        subprocess.run([sys.executable,'-m','pip','install','--target',str(env),'--no-deps','--only-binary=:all:','--no-cache-dir','pyBigWig==0.3.30'],check=True)
                        import importlib;importlib.invalidate_caches();import pyBigWig
            else:
                # The published bigBed names use the UCSC parental chromosome label.
                label=next(x for x in aliases if '_hsa' in x and '#' not in x)
                dest=work/'yoo_accessibility.bed';subprocess.run([converter,'-chrom='+label,path,str(dest)],check=True)
                return read_mask(str(dest),aliases,length,work)
        with pyBigWig.open(path) as bb:
            labels=set(bb.chroms())&aliases;checked(len(labels)==1,'Missing or ambiguous positive bigBed chromosome')
            label=labels.pop();checked(bb.chroms()[label]==length,'bigBed/native length differs')
            return Mask(((a,b) for a,b,_ in (bb.entries(label,0,length) or [])),length)
    with open(path) as fh:
        return Mask(((int(cols[1]),int(cols[2])) for line in fh if line.strip() and not line.startswith(('#','track','browser')) for cols in [line.split()] if cols[0] in aliases),length)

def matrix_header(chrom,length,donors):
    h=pysam.VariantHeader();h.contigs.add(chrom,length=length)
    h.formats.add('GT',1,'String','Diploid genotype');h.formats.add('PS',1,'Integer','Source phase set in the original source chromosome')
    h.info.add('AC','A','Integer','Alternate count in observed genotypes');h.info.add('AN',1,'Integer','Observed allele count')
    for d in donors:h.add_sample(d)
    return h

def matrix_record(dest,chrom,pos,alleles,calls):
    v=dest.new_record(contig=chrom,start=pos-1,alleles=alleles,filter='PASS');ac=an=0
    for name in dest.header.samples:
        gt,phased,ps=calls.get(name,((None,None),False,None))
        v.samples[name]['GT']=gt;v.samples[name].phased=phased
        if phased and ps is not None:v.samples[name]['PS']=ps
        if None not in gt:ac+=sum(gt);an+=len(gt)
    v.info['AC']=(ac,);v.info['AN']=an;dest.write(v)

def source_records(group,paths,donors,chrom,length,aliases,ref,work,stats):
    is_aarhus=group.startswith('aarhus');kind='aarhus' if is_aarhus else group
    vcf=next(v for k,v in paths.items() if k.endswith(('.bcf','.vcf.gz')))
    with pysam.VariantFile(vcf) as src:
        labels=set(src.header.contigs)&aliases
        if not labels and is_aarhus:return
        checked(len(labels)==1,'Missing or ambiguous source chromosome '+group);label=labels.pop()
        checked(src.header.contigs[label].length in (None,length),'Source chromosome length differs '+group)
        checked(set(donors)<=set(src.header.samples) and (is_aarhus or set(donors)==set(src.header.samples)),f'{group}: donor header differs from documented crosswalk {list(src.header.samples)}')
        maskpath=next((v for k,v in paths.items() if k.endswith(('.bb','.bed'))),None)
        mask=read_mask(maskpath,aliases,length,work) if maskpath else None
        if mask and not mask.starts and is_aarhus:return
        src.subset_samples(list(donors));last=0
        for pos,batch in itertools.groupby(src.fetch(label),key=lambda v:v.pos):
            checked(pos>last,'Unsorted source');last=pos
            if mask and not mask.contains(pos-1):continue
            rows=[v for v in batch if len(v.alleles)==2 and all(len(a)==1 and a in 'ACGT' for a in v.alleles) and not set(v.filter)-{'PASS'}]
            if len(rows)!=1:continue
            v=rows[0];checked(ref.fetch(chrom,pos-1,pos).upper()==v.ref,f'{group} REF differs at {chrom}:{pos}')
            observed={}
            for name,canon in donors.items():
                s=v.samples[name];gt=s.get('GT');
                if not gt or len(gt)!=2 or any(a not in (0,1) for a in gt):continue
                if is_aarhus and ((s.get('GQ') or 0)<30 or (s.get('DP') or 0)<10):continue
                if kind=='yoo' and gt[0]!=gt[1]:checked(s.phased,'Published Yoo heterozygote is unphased')
                observed[canon]=(gt,s.phased or kind=='yoo',s.get('PS'))
            if observed:
                stats[group+'_records']+=1;yield pos,group,v.alleles,observed

def pedigree(calls):
    if {'Erin','Loretta','Vernon'}<=calls.keys():
        possible={(m,p) for m in calls['Loretta'][0] for p in calls['Vernon'][0] if sorted((m,p))==sorted(calls['Erin'][0])}
        if len(possible)==1 and set(calls['Erin'][0])=={0,1}: yield 'Erin',*possible.pop(),'trio'
    if {'Erin','Mhudiblu'}<=calls.keys() and set(calls['Mhudiblu'][0])=={0,1} and len(set(calls['Erin'][0]))==1:
        p=calls['Erin'][0][0];yield 'Mhudiblu',1-p,p,'sire'

def prepare(r,out):
    catalog=population.load(r['catalog']);manifest=population.load(r['reference_manifest']);chrom=r['chrom'];model=r['panel_model']
    checked(model in MODELS and manifest['assembly']==catalog['assembly'] and chrom in manifest['autosomes'],'Wrong model or reference')
    length=manifest['lengths'][chrom];aliases=alias_set(chrom);stats=Counter();raw={}
    groups={k:population.load(v)['outputs'] for k,v in r['receipts'].items()};donors=catalog['donors'];roster=sorted(set().union(*(set(donors['aarhus' if k.startswith('aarhus') else k].values()) for k in groups)))
    checked(len(roster)==BASE_ROSTER_SIZE[model] and 'CongoA4B' not in roster and 'Chinobo' not in roster,'Failed public roster identity/count check')
    vcf=out/'panel.vcf.gz';origin=out/'pedigree.tsv.gz';counts=Counter()
    with ExitStack() as stack:
        ref=stack.enter_context(pysam.FastaFile(r['reference']));dest=stack.enter_context(pysam.VariantFile(str(vcf),'wz',header=matrix_header(chrom,length,roster)))
        ped=stack.enter_context(gzip.open(origin,'wt'));ped.write('chrom\tpos\tref\talt\tsample\tmaternal\tpaternal\tevidence\n')
        streams=[]
        for group,paths in groups.items():
            kind='aarhus' if group.startswith('aarhus') else group
            if kind not in raw:raw[kind]=stack.enter_context(pysam.VariantFile(str(out/(kind+'.source.vcf.gz')),'wz',header=matrix_header(chrom,length,sorted(donors[kind].values()))))
            streams.append(source_records(group,paths,donors[kind],chrom,length,aliases,ref,out,stats))
        for pos,batch in itertools.groupby(heapq.merge(*streams,key=lambda x:x[0]),key=lambda x:x[0]):
            batch=list(batch);alleles={row[2] for row in batch};kinds=['aarhus' if row[1].startswith('aarhus') else row[1] for row in batch]
            if len(set(kinds))!=len(kinds): stats['overlapping_batches_excluded']+=1;continue
            for row,kind in zip(batch,kinds):
                matrix_record(raw[kind],chrom,pos,row[2],row[3]);
                if kind=='aarhus':
                    for sample,m,p,evidence in pedigree(row[3]):ped.write(f'{chrom}\t{pos}\t{row[2][0]}\t{row[2][1]}\t{sample}\t{m}\t{p}\t{evidence}\n')
            if len(alleles)!=1: stats['discordant_alleles_excluded']+=1;continue
            consensus={}
            for donor in roster:
                values=[row[3][donor] for row in batch if donor in row[3]]
                if len({tuple(sorted(v[0])) for v in values})>1:stats['conflicting_genotypes_masked']+=1;continue
                if values:
                    consensus[donor]=values[0] if model=='bonobo13' else (tuple(sorted(values[0][0])),False,None)
            if model.startswith('bonobo13') and len(consensus)!=13:continue
            if not consensus:continue
            ac=sum(sum(v[0]) for v in consensus.values());an=2*len(consensus)
            if model.startswith('bonobo13') and not 0<ac<an:continue
            matrix_record(dest,chrom,pos,alleles.pop(),consensus);counts.update(consensus.keys());stats['markers']+=1
    checked(set(counts)==set(roster),'At least one listed public donor lacks any eligible genotype')
    outputs=dict(panel=str(vcf),pedigree=str(origin))
    for kind in raw:outputs['source_'+kind]=str(out/(kind+'.source.vcf.gz'))
    for k,p in list(outputs.items()):
        if p.endswith('.vcf.gz'):pysam.tabix_index(p,preset='vcf',force=True,csi=True);outputs[k+'_index']=p+'.csi'
    return outputs,dict(panel_model=model,roster=roster,counts=dict(stats),observed_genotypes=dict(counts),reference_manifest_sha256=population.digest(r['reference_manifest']))

def write_inference_input(panel_path, target_path, chrom, sample, model, expected, dest):
    eligible=set()
    with pysam.VariantFile(str(panel_path)) as panel, pysam.VariantFile(str(target_path)) as target:
        members=list(panel.header.samples);length=panel.header.contigs[chrom].length
        checked(sample not in members,'Population panel contains target')
        joint=model!='bonobo13'; header=matrix_header(chrom,length,members+[sample] if joint else [sample]);candidate=next(target,None)
        with pysam.VariantFile(str(dest),'wz',header=header) as output:
            for source in panel.fetch(chrom):
                while candidate is not None and candidate.pos<source.pos:candidate=next(target,None)
                if candidate is not None and candidate.pos==source.pos:
                    if candidate.alleles!=source.alleles:continue
                    gt=core.genotype(candidate,sample)
                elif joint:gt=(None,None)
                else:continue
                ac=source.info['AC'][0];an=source.info['AN']
                if core.key(source) in expected and set(gt)=={0,1} and 0<ac<an:eligible.add(core.key(source))
                calls={s:(core.genotype(source,s),False,None) for s in members} if joint else {}
                calls[sample]=(gt,False,None);matrix_record(output,chrom,source.pos,source.alleles,calls)
    pysam.tabix_index(str(dest),preset='vcf',force=True,csi=True)
    return eligible

def result_matrix(observed,inferred,masked,sample,eligible):
    assignments={};counts=Counter()
    with pysam.VariantFile(str(observed)) as orig,pysam.VariantFile(str(inferred)) as result,pysam.VariantFile(str(masked),'wz',header=orig.header) as dest:
        checked(list(orig.header.samples)==list(result.header.samples),'Beagle output sample mismatch')
        for left,right in itertools.zip_longest(orig,result):
            checked(left is not None and right is not None and core.key(left)==core.key(right),'Beagle changed marker set or order')
            calls={}
            for s in orig.header.samples:
                gt=core.genotype(left,s);inferred_gt=core.genotype(right,s)
                if None in gt:
                    counts['restored_missing_genotypes']+=1;continue
                checked(core.same_genotype(gt,inferred_gt),'Beagle changed observed genotype')
                calls[s]=(inferred_gt,right.samples[s].phased,None)
            matrix_record(dest,left.contig,left.pos,left.alleles,calls)
            if core.key(left) in eligible and right.samples[sample].phased:
                assignments[core.key(left)]=(core.genotype(right,sample),(left.contig,'POPULATION'))
    pysam.tabix_index(str(masked),preset='vcf',force=True,csi=True)
    return core.remove_singletons(assignments),dict(counts)

def phase(r,out,threads):
    resolved=population.resolve_calls(r);manifest=population.native_manifest(r['reference_manifest']);chrom=r['chrom'];model=r['panel_model'];sample=r['sample']
    checked(sample=='CongoA4B' and manifest['species']=='bonobo' and manifest['assembly']=='GCA_029289425.2' and chrom in manifest['autosomes'] and model in MODELS,'Wrong population scope')
    prep=population.load(r['artifacts']['panel_artifact']);expected_hash=population.digest(r['reference_manifest'])
    for name,value in [('reference',r['reference']),('reference_manifest_sha256',expected_hash),('chrom',chrom),('panel_model',model),('status','complete')]:checked(prep.get(name)==value,'Panel envelope mismatch '+name)
    verify(prep['files']); panel=Path(prep['outputs']['panel']); master=out/'caller.vcf';population.shard_text(resolved['caller'],chrom,sample,master)
    confidence=out/'confidence.vcf';population.shard_text(resolved['gvcf'],chrom,sample,confidence);gz=out/'confidence.vcf.gz';population.compress(confidence,gz);confidence.unlink()
    args=SimpleNamespace(sample=sample,contig=chrom,reference=Path(r['reference']),reference_manifest=Path(r['reference_manifest']),sex=r['sex'],vcf=master,gvcf=gz,outdir=out,threads=threads,bcftools=r['artifacts'].get('bcftools','bcftools'),aux_min_gq=20,aux_min_mac=1,panel=panel)
    commands=core.Commands(out/'commands.log'); units=[(chrom,0,manifest['lengths'][chrom])]
    with pysam.FastaFile(str(args.reference)) as ref:
        checked(dict(zip(ref.references,ref.lengths))==manifest['lengths'],'Native FASTA/manifest mismatch')
        population.check_gvcf(args,ref,manifest['lengths'][chrom]); eligible_input,expected,_,qc=core.write_target(args,commands,units,ref)
    input_path,coverage_qc=core.population_input(args,commands,eligible_input[chrom],*units[0],core.variant_exclusions(args))
    observed=out/'observed.vcf.gz'; eligible=write_inference_input(panel,input_path,chrom,sample,model,expected,observed);assignments={};stats={};outputs={}
    if len(eligible)>=2:
        jar=HERE/'population_support/beagle/beagle.27Feb25.75f.jar';checked(population.digest(jar)==population.JAR_SHA256,'Beagle build differs')
        rate=out/'native.map';length=manifest['lengths'][chrom];rate.write_text(f'{chrom}\tstart\t0\t1\n{chrom}\tend\t{(length-1)/1e6:.12g}\t{length}\n')
        pref=out/'beagle'; args_java=['java','-Xmx16g','-Djava.io.tmpdir='+str(out),'-jar',str(jar),'gt='+str(observed),'map='+str(rate),'out='+str(pref),'impute=false','seed=42','nthreads='+str(threads)]
        if model=='bonobo13':args_java.append('ref='+str(panel))
        commands.run(args_java);inferred=Path(str(pref)+'.vcf.gz');pysam.tabix_index(str(inferred),preset='vcf',force=True,csi=True)
        masked=out/'observed_phased.vcf.gz';assignments,stats=result_matrix(observed,inferred,masked,sample,eligible)
        if model!='bonobo13':outputs.update(observed_phased_matrix=str(masked),observed_phased_matrix_index=str(masked)+'.csi')
    native_ref=records.Reference(str(args.reference),chrom)
    try: target=records.target_index(master,chrom,native_ref)
    finally:native_ref.file.close()
    destination=out/'population.vcf.gz';validation=population.emit(master,destination,chrom,sample,assignments,target);outputs.update(population=str(destination),population_index=str(destination)+'.csi')
    return outputs,dict(validation=validation,reference_manifest_sha256=expected_hash,metrics={'target_eligibility':dict(qc),'confident_reference':coverage_qc,'masked_back':stats,'panel_informative_hets':len(eligible)},population_status='phased' if assignments else 'no_shared_phase',source_phase_as_constraints=(model=='bonobo13'),map_cM_per_Mb=1,engine='Beagle5.5',held_reason=None if assignments else 'Insufficient usable population phase')

def selected_phase_spec(r,out,threads):
    selector=mapping.artifact(r['population_selection_artifact']);decision=population.load(selector['outputs']['population_selection']);model=decision['selected_model'];manifest=population.load(r['reference_manifest'])
    checked(selector['operation']=='select_bonobo_population' and selector['status']=='complete','Invalid selection receipt')
    verify(selector['files'])
    checked(model in ('bonobo13','bonobo18','bonobo21') and selector['selected_model']==model,'Invalid selected population arm')
    checked(decision['artifacts']==selector['request']['population_artifacts'][model] and set(decision['artifacts'])==set(manifest['autosomes']),'Selection input binding differs')
    for field in ('sample','version','reference'):
        checked(selector[field]==decision[field]==r[field],'Selected population owner mismatch')
    checked(selector['reference_manifest_sha256']==decision['reference_manifest_sha256']==population.digest(r['reference_manifest']),'Selection reference mismatch')
    for p in decision['artifacts'].values():
        component=mapping.artifact(p);checked(component['panel_model']==model,'Selected component uses wrong model');verify(component['files'])
    resolved=dict(r);resolved.pop('population_selection_artifact');resolved['population_artifacts']={c:decision['artifacts'].get(c) for c in manifest['nuclear_contigs']}
    return mapping.phase_spec(resolved,out,threads),dict(selected_model=model)

def tracked_paths(r):
    paths=set(mapping.input_paths(r))
    for key in ('call_artifact','reads_artifact','population_selection_artifact'):
        if key in r:paths.update(mapping.input_paths(population.load(r[key]).get('outputs',{})))
    if r.get('population_selection_artifact'):
        for item in population.load(r['population_selection_artifact'])['files']:paths.add(item['path'])
    if r.get('artifacts',{}).get('panel_artifact'):
        paths.update(mapping.input_paths(population.load(r['artifacts']['panel_artifact']).get('outputs',{})))
    for receipt in r.get('receipts',{}).values(): paths.update(mapping.input_paths(population.load(receipt)['outputs']))
    for path in list(paths):
        for suffix in ('.csi','.tbi','.fai'):
            if Path(path+suffix).is_file(): paths.add(path+suffix)
    return paths

def run(r,out,threads):
    out=Path(out).resolve();out.mkdir(parents=True,exist_ok=True);code_hash=population.digest(__file__)
    with (out/'.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX);receipt=out/'artifact.json';files=[stamp(p) for p in sorted(tracked_paths(r))]
        if receipt.exists():
            prev=population.load(receipt);checked(prev['request']==r and prev['code_sha256']==code_hash,'Immutable request/code changed');verify(prev['files']);return prev
        operation=r['operation']
        if operation=='fetch':outputs,fields=fetch(r,out)
        elif operation=='prepare':outputs,fields=prepare(r,out)
        elif operation=='population':outputs,fields=phase(r,out,threads)
        elif operation=='phase_spec':outputs,fields=selected_phase_spec(r,out,threads)
        else:raise ValueError('Unknown operation')
        verify(files);files.extend(stamp(p) for p in set(outputs.values()));fields.update({k:r[k] for k in ('sample','version','sex','species','reference','reference_manifest','chrom','panel_model') if k in r})
        result=dict(status='complete',schema='session_bonobo_v1',request=r,code_sha256=code_hash,operation=operation,outputs=outputs,files=files,**fields);population.dump(receipt,result);return result

if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--request',required=True);parser.add_argument('--out',required=True);parser.add_argument('--threads',type=int,default=2);args=parser.parse_args();run(population.load(args.request),args.out,args.threads)
