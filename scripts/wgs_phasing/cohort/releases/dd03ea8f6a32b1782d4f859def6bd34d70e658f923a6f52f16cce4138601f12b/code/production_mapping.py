#!/usr/bin/env python3
"""Cohort transport, mapping and input binding. Scientific helpers stay separate."""
import argparse
import fcntl
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
from types import SimpleNamespace

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE/'wgs_phasing'))
sys.path.insert(0, str(HERE/'wgs_phasing'/'core'))

def load(p): return json.loads(Path(p).read_text())
def save(p, obj):
    p=Path(p); p.parent.mkdir(parents=True,exist_ok=True)
    tmp=p.with_name(p.name+'.partial'); tmp.write_text(json.dumps(obj,indent=2,sort_keys=True)+'\n'); tmp.replace(p)
def sha(p): return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def stamp(p):
    p=Path(p).resolve();s=p.stat()
    return {'path':str(p),'bytes':s.st_size,'mtime_ns':s.st_mtime_ns,'inode':s.st_ino}
def input_paths(value):
    if isinstance(value,dict):
        for x in value.values():yield from input_paths(x)
    elif isinstance(value,list):
        for x in value:yield from input_paths(x)
    elif isinstance(value,str) and value.startswith('/') and Path(value).is_file():yield value
def run(args, **kw): return subprocess.run(list(map(str,args)),check=True,**kw)
def artifact(p):
    a=load(p)
    if a.get('status',a.get('state')) not in ('complete','completed','ready','held'):
        raise ValueError('Incomplete upstream artifact: '+str(p))
    return a
def output(p,k):
    a=artifact(p); v=a.get('outputs',{}).get(k,a.get(k))
    if not v: raise ValueError(f'Missing {k}: {p}')
    return v
def bam_header(bam):
    import pysam
    run(['samtools','quickcheck',bam])
    with pysam.AlignmentFile(bam,'rb') as f: return f.header.to_dict()

def reference(r,out,t):
    import pysam
    ref=Path(r['reference']); manifest=load(r.get('source_manifest',r['reference_manifest']))
    if r.get('source_manifest'):
        # An absent MT is explicit. No mitochondrial sequence or sex-chromosome
        # PAR coordinates are invented for the female orangutan nuclear route.
        manifest.setdefault('par_intervals',{manifest['x_contig']:[],manifest['y_contig']:[]})
        if Path(r['reference_manifest']).exists():
            if load(r['reference_manifest'])!=manifest:raise ValueError('Prepared reference manifest changed')
        else:save(r['reference_manifest'],manifest)
    with pysam.FastaFile(str(ref)) as f:
        lengths=dict(zip(f.references,f.lengths))
    if lengths!=manifest['lengths']: raise ValueError('FASTA/manifest dictionary mismatch')
    expected=r.get('expected',{})
    for k in ('autosomes','x_contig','y_contig'):
        if k in expected and (set(expected[k])!=set(manifest[k]) if k=='autosomes' else expected[k]!=manifest[k]): raise ValueError('Unexpected native reference '+k)
    # Build a fresh private index once. This binds the minimap2 index to the
    # accepted FASTA instead of trusting an unlabeled index found nearby.
    idx=out/'reference.sr.mmi'
    run(['minimap2','-x','sr','-I','8G','-t',t,'-d',idx,ref])
    return {'reference':str(ref),'reference_manifest':r['reference_manifest'],'index':str(idx)}

def mapping(r,out,t):
    for k in ('r1','r2'):
        if not Path(r[k]).is_file(): raise ValueError('Missing genomic mate '+r[k])
    ref_art=artifact(r['reference_artifact'])
    if ref_art.get('reference')!=r['reference'] or ref_art.get('reference_manifest')!=r['reference_manifest']:
        raise ValueError('Mapping index belongs to another reference')
    idx=output(r['reference_artifact'],'index')
    rg='@RG\tID:'+r['read_group_id']+'\tSM:'+r['sample']+'\tLB:'+r['library_id']+'\tPL:ILLUMINA\tPU:'+r['unit']
    # minimap2 wants escaped tabs in its -R value.
    rg=rg.replace('\t','\\t')
    bam=out/'aligned.bam'
    commands=[['minimap2','-t',str(max(1,t-4)),'-a','-x','sr','-R',rg,idx,r['r1'],r['r2']],
              ['samtools','sort','-n','-u','-@','0','-m','2G','-T',str(out/'names'),'-'],
              ['samtools','fixmate','-m','-u','-','-'],
              ['samtools','sort','-@','0','-m','2G','-T',str(out/'coords'),'-o',str(bam),'-']]
    procs=[]
    with (out/'mapping.log').open('a') as log:
        try:
            for cmd in commands:
                previous=procs[-1].stdout if procs else None
                p=subprocess.Popen(cmd,stdin=previous,stdout=subprocess.PIPE if len(procs)<3 else log,stderr=log)
                if previous: previous.close()
                procs.append(p)
            codes=[p.wait() for p in procs]
            if any(codes): raise RuntimeError('Mapping pipeline exit codes '+str(codes))
        finally:
            for p in procs:
                if p.poll() is None: p.terminate()
    run(['samtools','quickcheck',bam]); run(['samtools','index','-@',t,bam])
    return {'bam':str(bam),'bai':str(bam)+'.bai'}

def prepare_batch(r,out,t):
    import pysam
    from aggregate import check_batch
    units=[]; libraries=set(); ref=r['reference']
    with pysam.FastaFile(ref) as f: dictionary=list(zip(f.references,f.lengths))
    for i,s in enumerate(r['units']):
        if s.get('map_artifact'):
            a=artifact(s['map_artifact'])
            if any(a.get(k)!=r[k] for k in ('sample','version','reference')):raise ValueError('Mapping artifact owner differs')
        bam=output(s['map_artifact'],'bam') if s.get('map_artifact') else s['bam']
        header=bam_header(bam)
        if [(x['SN'],x['LN']) for x in header['SQ']]!=dictionary: raise ValueError('Source native dictionary differs: '+s['unit'])
        groups=header.get('RG',[])
        if not groups or len({g['ID'] for g in groups})!=len(groups): raise ValueError('Missing/colliding source read groups')
        allowed=set(r.get('aliases',[]))|{r['sample']}
        if any(g.get('SM') not in allowed for g in groups): raise ValueError('Unresolved source sample: '+s['unit'])
        if any(g['SM']!=r['sample'] for g in groups):
            for g in groups: g['SM']=r['sample']
            hp=out/f'alias{i}.sam'; hp.write_text(str(pysam.AlignmentHeader.from_dict(header)))
            dest=out/f'alias{i}.bam'
            with dest.open('wb') as stream: run(['samtools','reheader',hp,bam],stdout=stream)
            run(['samtools','index','-@',t,dest]); bam=str(dest)
        lib=s['library_id']
        if len({g.get('LB') for g in groups})>1 and not s.get('rg_libraries'):
            raise ValueError('Pre-pooled BAM requires an explicit per-RG physical library map')
        assignments=s.get('rg_libraries') or {g['ID']:lib for g in groups}
        if set(assignments)!={g['ID'] for g in groups} or set(assignments.values())!={lib}:
            raise ValueError('Input unit must represent one explicit physical library')
        decision='baseline' if not units else ('same_library_increment' if lib in libraries else 'distinct_library')
        units.append(dict(unit=s['unit'],bam=bam,sample=r['sample'],reference=ref,assay=r['assay'],
            role='target_wgs' if r['assay']=='WGS' else 'relative_wgs',
            decision=decision,rg_libraries=assignments,read_set_ids=s['read_set_ids'],
            identity_evidence=s['identity_evidence'],physical_library_evidence=s['physical_library_evidence'],
            clone=s.get('clone','unspecified_in_source'),specimen=r['sample'],preparation=lib,
            coverage_stratum=s['coverage_stratum'],complete_templates=True,
            previous_duplicate_removal=s.get('previous_duplicate_removal','unknown')))
        libraries.add(lib)
    batch=dict(sample=r['sample'],version=r['version'],reference=ref,assay=r['assay'],units=units,
        pooling_decision='Pool authorized same-donor sources; mark duplicates within explicit physical libraries; audit delivery overlap before aggregation.')
    check_batch(batch); p=out/'batch.json'; save(p,batch)
    return {'batch':str(p)}

def coverage(r,out,t):
    import cohort_qc
    bam=output(r['aggregate_artifact'],'bam')
    args=SimpleNamespace(reference=r['reference'],reference_metadata=load(r['reference_manifest']),
                         mosdepth='mosdepth',threads=t,mapq=20,bam=bam)
    result=cohort_qc.coverage(args,out/r['sample'],out/'coverage.log')
    p=out/'coverage.json'; save(p,{'sample':r['sample'],'version':r['version'],'coverage':result,
        'scope':'Donor WGS after physical-library duplicate marking; overlapping mates counted once; MAPQ>=20; excludes secondary/supplementary/duplicate/QC-failed/unmapped reads.',
        'note':'This is measured pooled depth, not a sum of source depths or a claim of net incremental depth.'})
    return {'coverage_json':str(p),'coverage_tsv':str(out/r['sample'])+'.coverage.tsv'}

def phase_spec(r,out,t):
    calls=artifact(r['call_artifact']); reads=artifact(r['reads_artifact'])
    owner={k:r[k] for k in ('sample','version','reference')}; owner['reference_manifest_sha256']=sha(r['reference_manifest'])
    for a in (calls,reads):
        for k in ('sample','version','reference'):
            if a.get(k)!=r[k]: raise ValueError('Cross-owner phase source '+k)
    def source(role,path=None,shards=None):
        x={**owner,'role':role}
        x.update({'complete':path} if path else {'shards':shards})
        return x
    spec={**r,'schema':'native_phase_v1',**owner,'sources':{
        'caller':source('caller',calls['outputs']['vcf']),
        'gvcf':source('gvcf',calls['outputs']['gvcf']),
        'reads':source('reads',reads['outputs']['reads']), 'population':None},'optional':[]}
    # The complete declaration is identical for every chromosome, including
    # held sources whose genotype-preserving output contains no phase.
    import pysam
    manifest=load(r['reference_manifest'])
    scope=[c for c in manifest['nuclear_contigs'] if not (r['sex']=='female' and c==manifest['y_contig'])]
    def validate(a,c):
        for k in ('sample','version','reference'):
            if a.get(k)!=r[k]:raise ValueError('Phase component owner mismatch '+k)
        if a.get('chrom',a.get('contig'))!=c:raise ValueError('Phase component chromosome mismatch')
        if a.get('reference_manifest_sha256',owner['reference_manifest_sha256'])!=owner['reference_manifest_sha256']:
            raise ValueError('Phase component reference content mismatch')
    fillers={}
    def unphased(c):
        if c not in fillers:
            p=out/(c+'.unphased.vcf.gz')
            run(['bcftools','view','-r',c,'-Oz','-o',p,reads['outputs']['population']])
            run(['bcftools','index','-f','-c',p]);fillers[c]=str(p)
        return fillers[c]
    if r.get('population_artifacts'):
        shards={}
        for c,p in r['population_artifacts'].items():
            if p:
                a=artifact(p);validate(a,c);shards[c]=output(p,'population')
            else:shards[c]=unphased(c)
        spec['sources']['population']=source('population',shards=shards)
    qualifications=[]
    for role,entries in r.get('aux_artifacts',{}).items():
        accepted={c:artifact(p) for c,p in entries.items() if p}
        for c,a in accepted.items():validate(a,c)
        qualifications.append({'role':role,'components':accepted})
        if not any(a.get('state')=='ready' and a.get('phase_sites',0)>0 for a in accepted.values()): continue
        # Every component has a complete target genotype stream, even if held.
        shards={c:(accepted[c].get('complete') or accepted[c].get('vcf') or accepted[c].get('outputs',{}).get('vcf'))
                   if c in accepted else None for c in scope}
        shards={c:p or unphased(c) for c,p in shards.items()}
        arm=source(role,shards=shards); arm['accepted_evidence']={'qualification':str(out/'qualification.json'),'policy':'Only qualified per-contig phase; held components contribute no phase'}
        spec['optional'].append(arm)
    for k in ('operation','call_artifact','reads_artifact','population_artifacts','aux_artifacts'): spec.pop(k,None)
    # Empty chromosome streams are explicit, not missing inputs.
    for src in [x for x in spec['sources'].values() if x]+spec['optional']:
        src['verified_empty']={}
        if 'shards' in src:
            for c,p in src['shards'].items():
                with pysam.VariantFile(p) as f:
                    if next(iter(f),None) is None: src['verified_empty'][c]=True
        else:
            with pysam.VariantFile(src['complete']) as f:
                for c in scope:
                    if next(f.fetch(c),None) is None:src['verified_empty'][c]=True
    save(out/'qualification.json',qualifications); save(out/'phase_spec.json',spec)
    return {'spec':str(out/'phase_spec.json'),'qualification':str(out/'qualification.json')}

def main():
    a=argparse.ArgumentParser(); a.add_argument('--request',required=True); a.add_argument('--out',required=True); a.add_argument('--threads',type=int,default=4); v=a.parse_args()
    r=load(v.request); out=Path(v.out).resolve(); out.mkdir(parents=True,exist_ok=True)
    with (out/'.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        existing=out/'artifact.json'
        if existing.exists():
            saved=load(existing)
            if saved.get('request')!=r: raise ValueError('Changed request requires a new output/version')
            if any(stamp(x['path'])!=x for x in saved.get('files',[])):raise ValueError('Mapped input/output changed since completion')
            return
        op=r['operation']; funcs={'reference':reference,'map':mapping,'prepare_batch':prepare_batch,'coverage':coverage,'phase_spec':phase_spec}
        if op not in funcs: raise ValueError('Unsupported operation '+op)
        before=[stamp(p) for p in sorted(set(input_paths(r)))]
        outputs=funcs[op](r,out,v.threads)
        if any(stamp(x['path'])!=x for x in before):raise ValueError('Input changed during stage')
        files={x['path']:x for x in before}
        for path in input_paths(outputs):files[str(Path(path).resolve())]=stamp(path)
        save(existing,{**{k:r[k] for k in ('sample','version','species','sex','reference','reference_manifest') if k in r},
            'status':'complete','schema':'production_mapping_v1','operation':op,'request':r,'outputs':outputs,'files':list(files.values()),
            **({'reference_manifest_sha256':sha(r['reference_manifest'])} if Path(r.get('reference_manifest','')).is_file() else {})})
if __name__=='__main__': main()
