#!/usr/bin/env python3
"""Bounded, descriptive shared-reference F1 mapping-bias diagnostic.

Request: sample, father_sample, reference, reference_manifest, call_artifact,
aggregate_artifact, father_call_artifact, optional version/max_sites/seed.
Call artifacts must contain indexed VCF and gVCF outputs from completed native
call gathers. No remapping or calibration threshold is performed. At most
10,000 reproducibly sampled high-confidence autosomal biallelic target SNVs
are evaluated. Father-homozygous callable sites identify a father-consistent
allele; the other allele is not asserted to be maternally confirmed.
"""
from __future__ import annotations
import argparse
from collections import Counter, defaultdict
import csv
import hashlib
import heapq
import json
import math
from pathlib import Path
import statistics
import pysam

EXCLUDE_FLAGS = 0xF04

def load(path):
    return json.loads(Path(path).read_text())

def dump(path, data):
    Path(path).write_text(json.dumps(data, indent=2, sort_keys=True, allow_nan=False)+'\n')

def stamp(path):
    p = Path(path).resolve()
    st = p.stat()
    return dict(path=str(p), bytes=st.st_size, mtime_ns=st.st_mtime_ns, inode=st.st_ino)

def indexed(path, bam=False):
    p = Path(path)
    choices = [Path(str(p)+x) for x in (('.bai','.csi') if bam else ('.csi','.tbi'))]
    if bam:
        choices.append(p.with_suffix('.bai'))
    if not p.is_file() or not any(x.is_file() for x in choices):
        raise ValueError(f'Missing indexed input: {p}')
    return str(p.resolve())

def read_artifact(path, sample, request, operation):
    obj = load(path)
    if obj.get('schema') != 'production_native_artifact_v1' or not obj.get('files'):
        raise ValueError(f'Expected a native artifact with file provenance: {path}')
    if obj.get('status') not in ('complete','completed','ready'):
        raise ValueError(f'Upstream artifact is incomplete: {path}')
    if obj.get('sample') != sample or obj.get('reference') != request['reference']:
        raise ValueError(f'Upstream donor/reference mismatch: {path}')
    if sample == request['sample'] and request.get('version') and obj.get('version') != request['version']:
        raise ValueError(f'Upstream target version mismatch: {path}')
    if obj.get('operation') != operation:
        raise ValueError(f'Expected {operation} artifact: {path}')
    if operation == 'gather' and obj.get('kind') != 'calls':
        raise ValueError('F1 diagnostic requires completed gathered calls, including gVCF.')
    if obj.get('reference_manifest') != request['reference_manifest']:
        raise ValueError('Upstream native reference manifest differs.')
    digest = hashlib.sha256(Path(request['reference_manifest']).read_bytes()).hexdigest()
    if obj.get('reference_manifest_sha256') != digest:
        raise ValueError('Upstream reference manifest hash differs.')
    for recorded in obj.get('files', []):
        current = stamp(recorded['path'])
        if any(current.get(k) != v for k,v in recorded.items()):
            raise ValueError(f'Upstream output changed: {recorded["path"]}')
    return obj

def pass_filter(record):
    return set(record.filter.keys()) == {'PASS'}

def integer(value):
    return isinstance(value, (int,float)) and not isinstance(value,bool) and math.isfinite(value)

def callable_sample(call, gq=20, depth=10, block=False):
    quality = call.get('GQ')
    dp = call.get('MIN_DP') if block else call.get('DP')
    if dp is None:
        dp = call.get('DP')
    return integer(quality) and quality >= gq and integer(dp) and dp >= depth

def target_candidates(vcf, sample, autosomes, max_sites, seed, counters):
    heap = []
    for chrom in autosomes:
        for record in vcf.fetch(chrom):
            counters['target_autosomal_records_seen'] += 1
            if not pass_filter(record) or len(record.alleles) != 2 or any(len(a)!=1 or a not in 'ACGT' for a in record.alleles):
                continue
            call = record.samples[sample]
            if call.get('GT') not in ((0,1),(1,0)) or not callable_sample(call):
                continue
            counters['eligible_target_heterozygous_snvs'] += 1
            key = (chrom, record.pos, record.ref, record.alts[0])
            priority = int.from_bytes(hashlib.sha256((str(seed)+'\t'+'\t'.join(map(str,key))).encode()).digest(),'big')
            entry = (-priority,key)
            if len(heap) < max_sites:
                heapq.heappush(heap,entry)
            elif priority < -heap[0][0]:
                heapq.heapreplace(heap,entry)
    order = {c:i for i,c in enumerate(autosomes)}
    return sorted((k for _,k in heap),key=lambda k:(order[k[0]],k[1],k[2:]))

def father_allele(vcf, sample, site):
    chrom,pos,ref,alt = site
    candidates = []
    for record in vcf.fetch(chrom,pos-1,pos):
        if not record.start <= pos-1 < record.stop:
            continue
        call = record.samples[sample]
        gt = call.get('GT')
        if not gt or len(gt)!=2 or gt[0] is None or gt[0]!=gt[1]:
            continue
        block = record.start != pos-1 or record.stop-record.start > 1 or any(a in ('<NON_REF>','<*>') for a in record.alts or [])
        # gVCF reference-confidence blocks may have FILTER='.' rather than PASS.
        # Their explicit homozygous GT/GQ/depth qualify the site; actual filtered
        # records and unfiltered nonreference variants remain excluded.
        if not pass_filter(record) and not (block and gt[0]==0 and not record.filter.keys()):
            continue
        if not callable_sample(call,block=block):
            continue
        if gt[0] == 0:
            if record.start == pos-1 and len(record.ref)==1 and record.ref != ref:
                raise ValueError(f'Father REF differs at {chrom}:{pos}')
            if record.start == pos-1 and len(record.ref)>1:
                continue
            allele = ref
        elif record.start == pos-1 and len(record.ref)==1 and gt[0]<len(record.alleles):
            allele = record.alleles[gt[0]]
        else:
            continue
        if allele in (ref,alt):
            candidates.append(allele)
    if not candidates:
        return None,'father_not_callable_homozygous_matching_allele'
    if len(set(candidates)) != 1:
        return None,'conflicting_father_records'
    return candidates[0],None

def observations(bam, site, counters, max_depth=100000):
    chrom,pos,_,_ = site
    templates = {}
    censored = False
    for column in bam.pileup(chrom,pos-1,pos,truncate=True,stepper='nofilter',
            min_base_quality=0,min_mapping_quality=0,flag_filter=0,flag_require=0,
            compute_baq=False,ignore_overlaps=False,ignore_orphans=False,max_depth=max_depth):
        if column.reference_pos != pos-1:
            continue
        if column.nsegments >= max_depth:
            censored = True
        for entry in column.pileups:
            read = entry.alignment
            if read.flag & EXCLUDE_FLAGS or entry.is_del or entry.is_refskip or entry.query_position is None:
                continue
            if read.mapping_quality == 255:
                counters['excluded_mapq_unavailable_observations'] += 1
                continue
            q = entry.query_position
            if read.query_qualities is None or read.query_qualities[q] < 20:
                continue
            base = read.query_sequence[q].upper()
            if base not in 'ACGT':
                continue
            rg = read.get_tag('RG') if read.has_tag('RG') else None
            if rg is None:
                raise ValueError('Accepted aggregate contains a read without RG.')
            key = (rg,read.query_name)
            rank = (read.query_qualities[q],read.mapping_quality)
            previous = templates.get(key)
            if previous is None or rank > previous[0]:
                templates[key] = (rank,base,read.mapping_quality)
            elif rank == previous[0] and base != previous[1]:
                templates[key] = (rank,None,read.mapping_quality)
    if censored:
        counters['excluded_pileup_depth_cap_sites'] += 1
        return None
    counters['overlapping_equal_quality_conflict_templates'] += sum(x[1] is None for x in templates.values())
    return [(base,mq) for _,base,mq in templates.values() if base is not None]

def wilson(success,total):
    if total == 0:
        return None
    z=1.959963984540054
    p=success/total
    center=(p+z*z/(2*total))/(1+z*z/total)
    half=z*math.sqrt(p*(1-p)/total+z*z/(4*total*total))/(1+z*z/total)
    return [max(0,center-half),min(1,center+half)]

def depth_bin(depth):
    for ceiling,label in ((1,'0'),(5,'1-4'),(10,'5-9'),(20,'10-19'),(40,'20-39')):
        if depth<ceiling:
            return label
    return '40+'

def summarize(rows):
    result=[]
    for group in ('all','0','1-4','5-9','10-19','20-39','40+'):
        selected=[r for r in rows if group=='all' or r['depth_bin_mapq0']==group]
        for mq in (0,20):
            father=sum(r[f'father_mapq{mq}'] for r in selected)
            other=sum(r[f'other_mapq{mq}'] for r in selected)
            balances=[r[f'father_mapq{mq}']/(r[f'father_mapq{mq}']+r[f'other_mapq{mq}']) for r in selected if r[f'father_mapq{mq}']+r[f'other_mapq{mq}']]
            result.append(dict(depth_bin_mapq0=group,mapq_min=mq,sites=len(selected),
                informative_sites=len(balances),father_consistent_observations=father,other_allele_observations=other,
                father_fraction=father/(father+other) if father+other else None,
                father_fraction_wilson95=wilson(father,father+other),
                mean_site_father_fraction=statistics.mean(balances) if balances else None,
                median_site_father_fraction=statistics.median(balances) if balances else None,
                non_target_bases=sum(r[f'non_target_mapq{mq}'] for r in selected)))
    return result

def run(request,out):
    out=Path(out).resolve()
    out.mkdir(parents=True,exist_ok=True)
    r=dict(request)
    published=out/'artifact.json'
    saved=load(published) if published.exists() else None
    if saved is not None and (saved.get('schema')!='production_f1_qc_artifact_v1'
            or saved.get('status')!='complete' or saved.get('request')!=r):
        raise ValueError('Published diagnostic request/status differs; use an immutable new destination.')
    if r['sample']==r['father_sample']:
        raise ValueError('Target and father must be distinct biological donors.')
    n=int(r.get('max_sites',10000))
    if not 1<=n<=10000:
        raise ValueError('max_sites must be between 1 and 10000.')
    calls=read_artifact(r['call_artifact'],r['sample'],r,'gather')
    father=read_artifact(r['father_call_artifact'],r['father_sample'],r,'gather')
    aggregate=read_artifact(r['aggregate_artifact'],r['sample'],r,'aggregate')
    aggregation_path=aggregate['outputs']['aggregation_json']
    aggregation=load(aggregation_path)
    batch=aggregation.get('frozen',{}).get('batch',{})
    if batch.get('sample')!=r['sample'] or batch.get('reference')!=r['reference'] or batch.get('assay')!='WGS' or not aggregation.get('libraries'):
        raise ValueError('Diagnostic needs the accepted WGS aggregate with recorded library duplicate marking.')
    vcfpath=indexed(calls['outputs']['vcf'])
    fatherpath=indexed(father['outputs']['gvcf'])
    bampath=indexed(aggregate['outputs']['bam'],bam=True)
    native=load(r['reference_manifest'])
    if native.get('species')!='bonobo' or not native.get('autosomes'):
        raise ValueError('Expected the approved shared bonobo native manifest.')
    before=[stamp(p) for p in (r['reference'],r['reference_manifest'],r['call_artifact'],r['father_call_artifact'],r['aggregate_artifact'],aggregation_path,vcfpath,fatherpath,bampath)]
    if saved is not None:
        expected_outputs={'metrics':str(out/'f1_mapping_bias.json'),'sites':str(out/'f1_mapping_bias.sites.tsv')}
        if saved.get('outputs')!=expected_outputs:
            raise ValueError('Published diagnostic output binding differs.')
        if saved.get('files')!=before+[stamp(path) for path in expected_outputs.values()]:
            raise ValueError('Published diagnostic inputs or outputs changed.')
        return saved
    counters=Counter()
    rows=[]
    with pysam.VariantFile(vcfpath) as vcf, pysam.VariantFile(fatherpath) as fv, pysam.AlignmentFile(bampath,'rb') as bam, pysam.FastaFile(r['reference']) as ref:
        if r['sample'] not in vcf.header.samples or r['father_sample'] not in fv.header.samples:
            raise ValueError('Declared sample is absent from caller/gVCF header.')
        if {g.get('SM') for g in bam.header.to_dict().get('RG',[])}!={r['sample']}:
            raise ValueError('Aggregate RG sample identity differs.')
        for chrom in native['autosomes']:
            length=native['lengths'][chrom]
            if bam.get_reference_length(chrom)!=length or ref.get_reference_length(chrom)!=length:
                raise ValueError('Reference dictionary mismatch.')
        sites=target_candidates(vcf,r['sample'],native['autosomes'],n,r.get('seed',42),counters)
        counters['sampled_target_snvs']=len(sites)
        for site in sites:
            chrom,pos,ref_base,alt=site
            if ref.fetch(chrom,pos-1,pos).upper()!=ref_base:
                raise ValueError(f'Target REF mismatch at {chrom}:{pos}')
            inherited,reason=father_allele(fv,r['father_sample'],site)
            if reason:
                counters[reason]+=1
                continue
            obs=observations(bam,site,counters)
            if obs is None:
                continue
            other=alt if inherited==ref_base else ref_base
            row=dict(chrom=chrom,pos=pos,ref=ref_base,alt=alt,father_consistent_allele=inherited,other_allele=other)
            for mq in (0,20):
                counts=Counter(base for base,q in obs if q>=mq)
                row.update({f'father_mapq{mq}':counts[inherited],f'other_mapq{mq}':counts[other],
                    f'non_target_mapq{mq}':sum(v for base,v in counts.items() if base not in (inherited,other))})
            row['depth_bin_mapq0']=depth_bin(row['father_mapq0']+row['other_mapq0'])
            for label,allele in (('father',inherited),('other',other)):
                qualities=[q for base,q in obs if base==allele]
                row[label+'_mapq_sum']=sum(qualities)
                row[label+'_mapq_mean']=statistics.mean(qualities) if qualities else None
            rows.append(row)
    for saved in before:
        if stamp(saved['path'])!=saved:
            raise ValueError('Input changed while diagnostic was running.')
    counters['father_callable_evaluated_sites']=len(rows)
    summary=summarize(rows)
    father_n=sum(x['father_mapq0'] for x in rows)
    other_n=sum(x['other_mapq0'] for x in rows)
    father_high=sum(x['father_mapq20'] for x in rows)
    other_high=sum(x['other_mapq20'] for x in rows)
    mapq=dict(father_mean=sum(x['father_mapq_sum'] for x in rows)/father_n if father_n else None,
        other_mean=sum(x['other_mapq_sum'] for x in rows)/other_n if other_n else None,
        father_retention_mapq20=father_high/father_n if father_n else None,
        other_retention_mapq20=other_high/other_n if other_n else None,
        father_retention_wilson95=wilson(father_high,father_n),other_retention_wilson95=wilson(other_high,other_n))
    metrics=dict(schema='production_f1_mapping_bias_v1',sample=r['sample'],father_sample=r['father_sample'],
        reference=r['reference'],status='measured' if rows else 'no_informative_sites',counters=dict(counters),
        strata=summary,mapq_asymmetry=mapq,
        settings=dict(max_sites=n,seed=r.get('seed',42),selection='Smallest SHA256 ranks of eligible target autosomal SNP keys; father callability assessed after bounded selection.',
            target_gq_min=20,target_dp_min=10,father_gq_min=20,father_dp_min=10,base_quality_min=20,
            father_filter_policy='PASS variants; PASS or unfiltered homozygous reference-confidence blocks, each meeting GQ/depth thresholds.',
            mapq_thresholds=[0,20],exclude_flags=hex(EXCLUDE_FLAGS),exclude_mapq255=True,
            overlap_policy='One observation per RG/query-name; greatest BQ then MAPQ, exclude equal-quality conflicting bases.',
            pileup_depth_cap=100000,depth_bin_basis='MAPQ0 informative father/other observations'),
        interpretation='Diagnostic only: no empirical pass/fail cutoff and no automatic cohort hold. Father-consistent allele is not a confirmed parental origin; the other allele is not maternally validated.',
        limitations=['Target heterozygote ascertainment can hide complete allele dropout and is not a genome-wide reference-bias estimate.',
            'No reciprocal-reference remapping; results describe allele balance and MAPQ sensitivity in this approved coordinate frame.',
            'Wilson intervals treat allele observations as binomial for description; they do not account for linked sites or residual dependence.',
            'Autosomes only; report excludes sex chromosomes, mitochondrial and unplaced sequences.'],
        inputs=before)
    metrics_path=out/'f1_mapping_bias.json'
    dump(metrics_path,metrics)
    sites_path=out/'f1_mapping_bias.sites.tsv'
    fields=['chrom','pos','ref','alt','father_consistent_allele','other_allele','depth_bin_mapq0','father_mapq0','other_mapq0','non_target_mapq0','father_mapq20','other_mapq20','non_target_mapq20','father_mapq_sum','other_mapq_sum','father_mapq_mean','other_mapq_mean']
    with sites_path.open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=fields,delimiter='\t');writer.writeheader();writer.writerows(rows)
    artifact=dict(schema='production_f1_qc_artifact_v1',status='complete',operation='f1_qc',sample=r['sample'],
        version=r.get('version'),father_sample=r['father_sample'],reference=r['reference'],
        reference_manifest=r['reference_manifest'],measurement_status=metrics['status'],
        outputs={'metrics':str(metrics_path),'sites':str(sites_path)},files=before+[stamp(metrics_path),stamp(sites_path)],request=r)
    dump(out/'artifact.json',artifact)
    return artifact

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--request',required=True,type=Path)
    parser.add_argument('--out',required=True,type=Path)
    parser.add_argument('--threads',type=int,default=1,help='Accepted for the common worker interface; the bounded diagnostic is serial.')
    args=parser.parse_args()
    if args.threads < 1:
        parser.error('--threads must be positive')
    result=run(load(args.request),args.out)
    print(json.dumps({'status':result['status'],'measurement_status':result['measurement_status'],'artifact':str(args.out.resolve()/'artifact.json')}))

if __name__=='__main__':
    main()
