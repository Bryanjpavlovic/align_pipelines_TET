#!/usr/bin/env python3
"""Project Erin parental assemblies on the native mixed primary and check source phase."""
import argparse
from collections import Counter, defaultdict
from contextlib import ExitStack
import fcntl
import gzip
import importlib
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile
from typing import NamedTuple


def read(path):
    return json.loads(Path(path).read_text())


def write(path, data):
    tmp = path.with_name(path.name+'.partial')
    tmp.write_text(json.dumps(data, sort_keys=True, indent=2)+'\n'); tmp.replace(path)


def digest(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as src:
        for chunk in iter(lambda: src.read(1048576), b''): h.update(chunk)
    return h.hexdigest()


def stamp(path):
    path = Path(path).resolve(strict=True); s = path.stat()
    return dict(path=str(path), bytes=s.st_size, mtime_ns=s.st_mtime_ns)


class Block(NamedTuple):
    target: str
    start: int
    end: int
    query: str
    low: int
    high: int
    strand: str
    chain: str

    def inverse(self):
        return Block(self.query,self.low,self.high,self.target,self.start,self.end,self.strand,self.chain)

    def offset(self):
        return self.low-self.start if self.strand=='+' else self.high+self.start

    def slice(self, start, end):
        q0 = self.low+start-self.start if self.strand=='+' else self.high-(end-self.start)
        return self._replace(start=start,end=end,low=q0,high=q0+end-start)


def bigrows(path):
    try:
        import pyBigWig
    except ImportError:
        converter=shutil.which('bigBedToBed')
        if converter:
            with tempfile.TemporaryDirectory(dir=os.environ.get('TMPDIR') or str(Path(path).parent)) as d:
                bed=Path(d)/'decoded.bed';subprocess.run([converter,str(path),str(bed)],check=True)
                with bed.open() as s:
                    for row in s:yield row.rstrip('\n').split('\t')
            return
        # Share the Yoo worker's locked, isolated wheel location. Do not depend
        # on the order in which either species-resource job is scheduled.
        env=Path(path).parent.parent/'yoo'/'python_modules';env.mkdir(parents=True,exist_ok=True)
        with (env/'install.lock').open('a') as lock:
            fcntl.flock(lock,fcntl.LOCK_EX);sys.path.insert(0,str(env))
            try:import pyBigWig
            except ImportError:
                subprocess.run([sys.executable,'-m','pip','install','--target',str(env),'--no-deps','--only-binary=:all:','--no-cache-dir','pyBigWig==0.3.30'],check=True)
                importlib.invalidate_caches();import pyBigWig
    with pyBigWig.open(str(path)) as track:
        if not track.isBigBed():raise ValueError(f'Expected bigBed {path}')
        for chrom,size in track.chroms().items():
            for lo,hi,extra in track.entries(chrom,0,size) or ():
                yield [chrom,lo,hi,*extra.split('\t')]


def parse_chains(headers, links, target_sizes, query_sizes):
    chains = {}; counts=Counter()
    for t,s,e,cid,_,strand,tsize,q,qsize,qs,qe,_ in headers:
        if (t,cid) in chains or strand not in ('+','-') or target_sizes.get(t)!=int(tsize) or query_sizes.get(q)!=int(qsize):
            raise ValueError(f'Chain frame mismatch {t} {q} {cid}')
        s,e,qs,qe,qsize=map(int,(s,e,qs,qe,qsize))
        if not (0<=s<e<=int(tsize) and 0<=qs<qe<=qsize):raise ValueError('Invalid chain bounds')
        chains[t,cid]=(s,e,q,qs,qe,qsize,strand)
    blocks=[];ends={}
    for t,start,end,cid,q0 in links:
        s,e,q,qs,qe,qlen,strand=chains[t,cid];start,end,q0=map(int,(start,end,q0));q1=q0+end-start
        if not (s<=start<end<=e and qs<=q0<q1<=qe):raise ValueError('Link outside chain')
        last=ends.get((t,cid))
        if (last is None and (start,q0)!=(s,qs)) or (last and (start<last[0] or q0<last[1])):raise ValueError('Invalid ordered links')
        ends[t,cid]=end,q1
        if strand=='-':q0,q1=qlen-q1,qlen-q0
        blocks.append(Block(t,start,end,q,q0,q1,strand,cid));counts[strand]+=1
    if any(ends.get(k)!=(v[1],v[4]) for k,v in chains.items()):raise ValueError('Chain terminal links differ')
    return blocks


def unique(blocks):
    # Conservatively exclude an entire link that overlaps any competing link,
    # on either parental coordinate system, including trans-chromosomal hits.
    bad=set()
    for ci,lo,hi in ((0,1,2),(3,4,5)):
        order=sorted(range(len(blocks)),key=lambda i:(blocks[i][ci],blocks[i][lo]))
        previous=None;maximum=-1
        for index,i in enumerate(order):
            b=blocks[i];c=b[ci]
            if c!=previous:maximum=-1
            overlap_next=index+1<len(order) and blocks[order[index+1]][ci]==c and blocks[order[index+1]][lo]<b[hi]
            if b[lo]<maximum or overlap_next:bad.add(i)
            previous=c;maximum=max(b[hi],maximum)
    return [b for i,b in enumerate(blocks) if i not in bad]


def reciprocal(forward, reverse):
    # Both inputs have been globally filtered for uniqueness in both frames.
    direct=sorted(forward,key=lambda b:(b.target,b.start));back=sorted((x.inverse() for x in reverse),key=lambda b:(b.target,b.start))
    i=0
    for f in direct:
        while i<len(back) and (back[i].target<f.target or (back[i].target==f.target and back[i].end<=f.start)):i+=1
        j=i
        while j<len(back) and back[j].target==f.target and back[j].start<f.end:
            b=back[j];start=max(b.start,f.start);end=min(b.end,f.end)
            if start<end and f.query==b.query and f.strand==b.strand and f.offset()==b.offset():yield f.slice(start,end),b.chain
            j+=1


def prepare(r,out):
    import pysam
    manifest=read(r['reference_manifest'])
    if manifest['assembly']!='GCA_029289425.2':raise ValueError('Unexpected native bonobo assembly')
    native={}; used=[]; fasta={}; tracks={}; counts={}
    with open(r['aliases']) as src:
        for row in src:
            if row.startswith('#'):continue
            cols=row.rstrip().split('\t');native[cols[4]]=cols[0]
    with ExitStack() as handles:
        ref=handles.enter_context(pysam.FastaFile(r['reference'])); seq={};sizes={}
        for role,receipt in r['receipts'].items():
            a=read(receipt);paths=a['outputs'];entry=f'mPanPan1.{role}.cur.20231122.fasta.gz';key=f'mPanPan1{role}_to_mPanPan1_v2.0.wfmash_v0.13.0.bigChain'
            src=paths[entry];tracks[role]=paths[key+'.bb'],paths[key+'.link.bb'];used.extend([src,*tracks[role]])
            target=out/(role+'.fa');tmp=target.with_suffix('.partial')
            with gzip.open(src,'rb') as f,tmp.open('wb') as dst:shutil.copyfileobj(f,dst,1024*1024)
            tmp.replace(target);index=Path(str(target)+'.fai');index.unlink(missing_ok=True);pysam.faidx(str(target));fasta[role]=str(target)
            seq[role]=handles.enter_context(pysam.FastaFile(str(target)));sizes[role]=dict(zip(seq[role].references,seq[role].lengths))
        maps={}
        for role,other in [('pat','mat'),('mat','pat')]:
            blocks=parse_chains(bigrows(tracks[role][0]),bigrows(tracks[role][1]),sizes[other],sizes[role]);maps[role]=unique(blocks)
            counts[role]={'input_links':len(blocks),'entire_links_unique_both_frames':len(maps[role])};del blocks
        selected={}
        for c in manifest['autosomes']:
            alias=native[c];present=[role for role in ('mat','pat') if alias in sizes[role]]
            if len(present)!=1:raise ValueError('Ambiguous/missing parental chromosome '+alias)
            role=present[0];length=ref.get_reference_length(c)
            if sizes[role][alias]!=length:raise ValueError('Parent/native length differs '+c)
            for pos in range(0,length,1048576):
                stop=min(pos+1048576,length)
                if ref.fetch(c,pos,stop).upper()!=seq[role].fetch(alias,pos,stop).upper():raise ValueError('Parent/native sequence differs '+c)
            selected[alias]=(c,role)
        outputs={role:p for role,p in fasta.items()}; outputs.update({role+'_index':p+'.fai' for role,p in fasta.items()})
        writers={}
        for _,(c,role) in selected.items():
            p=out/(c+'.blocks.tsv.gz');writers[c]=handles.enter_context(gzip.open(p,'wt'));outputs[c]=str(p)
        for query,target in [('mat','pat'),('pat','mat')]:
            for b,bid in reciprocal(maps[query],maps[target]):
                if b.target in selected:
                    c,role=selected[b.target]
                    if role==target:writers[c].write('\t'.join(map(str,(*b,bid)))+'\n')
    details=out/'primary.json';write(details,{c:{'role':role,'native_parent_contig':alias} for alias,(c,role) in selected.items()});outputs['primary']=str(details)
    return outputs,{'link_counts':counts,'native_assembly':manifest['assembly'],'input_files':[stamp(p) for p in used]}


def project(r,out):
    import pysam
    import numpy as np
    c=r['chrom'];info=read(r['prepared']);files=info['outputs'];primary=read(files['primary'])[c];role=primary['role'];other='mat' if role=='pat' else 'pat'
    # One local PS per contiguous reciprocal tract. Gaps, Ns, chain and affine
    # mapping changes explicitly break phase continuity.
    vpath=out/'Erin.physical.vcf.gz';mask=out/'Erin.callable.bed.gz';bed=out/'Erin.blocks.bed.gz'
    rc=str.maketrans('ACGT','TGCA');records=callable_bp=blocks=0;prev=None;ps=None
    with pysam.FastaFile(r['reference']) as ref,pysam.FastaFile(files[other]) as alt:
        header=pysam.VariantHeader();header.contigs.add(c,length=ref.get_reference_length(c));header.formats.add('GT',1,'String','Maternal then paternal genotype');header.formats.add('PS',1,'Integer','Contiguous reciprocal parental alignment block');header.formats.add('PHS',1,'String','Physical phase source');header.add_sample('Erin')
        with pysam.VariantFile(str(vpath),'wz',header=header) as vcf,gzip.open(files[c],'rt') as rows,pysam.BGZFile(str(mask),'w') as callable_out,pysam.BGZFile(str(bed),'w') as phases:
            last_end=-1
            for line in rows:
                t,s,e,q,qs,qe,strand,chain,reverse=line.rstrip().split('\t');b=Block(t,int(s),int(e),q,int(qs),int(qe),strand,chain)
                if b.target!=primary['native_parent_contig'] or b.start<last_end:raise ValueError('Overlapping/wrong projected native chromosome')
                last_end=b.end
                for start in range(b.start,b.end,1048576):
                    end=min(start+1048576,b.end);part=b.slice(start,end);x=ref.fetch(c,start,end).upper();y=alt.fetch(q,part.low,part.high).upper()
                    if strand=='-':y=y.translate(rc)[::-1]
                    if len(x)!=len(y) or len(x)!=end-start:raise ValueError('Incomplete FASTA fetch')
                    xb=np.frombuffer(x.encode(),dtype='uint8');yb=np.frombuffer(y.encode(),dtype='uint8');valid=np.isin(xb,[65,67,71,84]) & np.isin(yb,[65,67,71,84]);bounds=np.flatnonzero(np.diff(np.r_[False,valid,False].astype('int8'))).reshape(-1,2)
                    for aa,bb in bounds:
                        a,z=int(aa),int(bb);lo,hi=start+a,start+z;signature=(chain,reverse,q,strand,b.offset())
                        if prev!=(lo,signature):ps=lo+1;blocks+=1
                        prev=(hi,signature);callable_bp+=hi-lo
                        callable_out.write(f'{c}\t{lo}\t{hi}\n'.encode());phases.write(f'{c}\t{lo}\t{hi}\t{ps}\t{chain}\t{reverse}\n'.encode())
                        for delta in np.flatnonzero(xb[a:z]!=yb[a:z]):
                            i=a+int(delta);v=vcf.new_record(contig=c,start=start+i,alleles=(x[i],y[i]),filter='PASS');g=v.samples['Erin'];g['GT']=(0,1) if role=='mat' else (1,0);g.phased=True;g['PS']=ps;g['PHS']='ASSEMBLY';vcf.write(v);records+=1
    outputs={}
    for k,p,preset in [('vcf',vpath,'vcf'),('callable',mask,'bed'),('phase_blocks',bed,'bed')]:
        pysam.tabix_index(str(p),preset=preset,force=True,csi=True);outputs[k]=str(p);outputs[k+'_index']=str(p)+'.csi'
    return outputs,dict(physical_hets=records,callable_bases=callable_bp,phase_blocks=blocks,scope='native autosomal SNPs with reciprocal unique parental alignment')


def compare(r,out):
    import pysam
    model=r['model'];c=r['chrom'];population=read(r['population']);phys=read(r['physical']);counts=Counter()
    if population.get('chrom')!=c or population.get('sample')!='CongoA4B' or population.get('panel_model',population.get('model'))!=model or phys.get('chrom')!=c or phys.get('reference')!=r['reference']:raise ValueError('Source comparison owner differs')
    matrix=population.get('outputs',{}).get('observed_phased_matrix')
    if matrix:
        with pysam.VariantFile(matrix) as panel,pysam.VariantFile(phys['outputs']['vcf']) as truth:
            if 'Erin' not in panel.header.samples or list(truth.header.samples)!=['Erin']:raise ValueError('Erin sample missing')
            it=iter(panel.fetch(c));v=next(it,None);last={}
            for h in truth.fetch(c):
                while v is not None and v.pos<h.pos:v=next(it,None)
                if v is None:break
                if v.pos!=h.pos or v.alleles!=h.alleles:continue
                counts['shared_alleles']+=1;gs=v.samples['Erin'];gh=h.samples['Erin'];gt=gs.get('GT')
                if not gt or None in gt:continue
                if set(gt)!={0,1} or len(gt)!=2:counts['genotype_disagreements']+=1;continue
                counts['matched_hets']+=1
                if not gs.phased:continue
                key=(gh['PS'],gs.get('PS'));flip=gt[0]!=gh['GT'][0]
                if key in last:counts['local_pairs']+=1;counts['discordant_pairs']+=int(last[key]!=flip)
                last[key]=flip
    result=dict(model=model,sample='Erin',counts=dict(counts),scope='Same-donor source concordance within physical blocks; expanded model comparison only',state='scored' if counts['local_pairs'] else 'no_usable_pairs')
    qc=out/'concordance.json';write(qc,result);return {'qc':str(qc)},result


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--request',type=Path,required=True);p.add_argument('--out',type=Path,required=True);p.add_argument('--threads',type=int,default=2);a=p.parse_args()
    out=a.out.resolve();out.mkdir(parents=True,exist_ok=True);r=read(a.request);request_inputs=[r[k] for k in ('reference','reference_manifest','aliases','prepared','physical','population') if k in r]+list(r.get('receipts',{}).values())
    for k in ('prepared','physical','population'):
        if k in r:
            receipt=read(r[k]);request_inputs.extend(v for v in receipt['outputs'].values() if isinstance(v,str) and Path(v).is_file())
    for receipt_path in r.get('receipts',{}).values():request_inputs.extend(read(receipt_path)['outputs'].values())
    captured={p:stamp(p) for p in set(request_inputs)};binding={'request':r,'worker_sha256':digest(__file__),'input_files':list(captured.values())};binding['input_files'].sort(key=lambda x:x['path'])
    with (out/'.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX);receipt=out/'artifact.json'
        if receipt.exists():
            old=read(receipt)
            if old['binding']!=binding or any(stamp(v['path'])!=v for v in old['files']):raise ValueError('Published Erin inputs or outputs changed')
            return
        outputs,metrics={'prepare':prepare,'project':project,'compare':compare}[r['operation']](r,out)
        if any(stamp(p)!=v for p,v in captured.items()):raise ValueError('Erin task inputs changed')
        result={**r,'status':'complete','sample':'Erin','schema':'erin_source_qc_v1','reference_manifest_sha256':digest(r['reference_manifest']),'binding':binding,'metrics':metrics,'outputs':outputs,'files':[stamp(v) for v in outputs.values()]};write(receipt,result)


if __name__=='__main__':main()
