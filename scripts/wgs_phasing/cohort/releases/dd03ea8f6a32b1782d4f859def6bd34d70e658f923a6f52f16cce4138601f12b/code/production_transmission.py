#!/usr/bin/env python3
"""Use the accepted CongoA4B phase as one-way transmission evidence for Chinobo."""
from argparse import ArgumentParser
from bisect import bisect_right
from collections import Counter, defaultdict
from contextlib import ExitStack
from itertools import groupby
from pathlib import Path
import csv
import fcntl
import gzip
import heapq
import math
import os
import tempfile

import pysam
import production_aux as aux
from family import Cursor
from records import Reference, product, target_index

CUTOFF = .999
RATES = (.5, 1., 2.)  # Sensitivity models, cM/Mb
SOURCES = {'READ', 'READ_LINKED', 'POPULATION', 'HIC', 'HIC_LINKED', 'FAMILY', 'FAMILY_LINKED'}


def source(req, field, sample, kind, keys):
    record = aux.load(req[field])
    if record.get('status') != 'complete' or record.get('sample') != sample or record.get('version') != req['version']:
        raise ValueError(f'Wrong donor/version/status in {field}')
    if record.get('operation') != 'gather' or record.get('kind') != kind:
        raise ValueError(f'Expected native {kind} gather for {field}')
    if record.get('reference') != req['reference'] or record.get('reference_manifest_sha256') != aux.digest(req['reference_manifest']):
        raise ValueError(f'Wrong reference for {field}')
    return {key: record['outputs'][key] for key in keys}


def regions(manifest, chrom):
    length = manifest['lengths'][chrom]
    if chrom in manifest['autosomes']:
        return [(1, length, 'autosome', 2)]
    if chrom != manifest['x_contig'] or manifest.get('par_status') != 'qualified':
        return []
    entries = []
    cursor = 0
    for i, (start, end) in enumerate(manifest['par_intervals'][chrom]):
        if not cursor <= start < end <= length:
            raise ValueError('Invalid PAR intervals')
        if cursor < start:
            entries.append((cursor+1, start, f'X_nonPAR{i}', 1))
        entries.append((start+1, end, f'X_PAR{i}', 2))
        cursor = end
    if cursor < length:
        entries.append((cursor+1, length, 'X_nonPAR_end', 1))
    return entries


class NativeGenotypes:
    def __init__(self, paths, sample, chrom, length, stack):
        self.sample = sample
        files = [stack.enter_context(pysam.VariantFile(paths[key])) for key in ('vcf','gvcf')]
        for file in files:
            if list(file.header.samples) != [sample] or file.header.contigs[chrom].length != length:
                raise ValueError('Family sample or sequence length mismatch')
        self.sites = Cursor(files[0].fetch(chrom))
        self.blocks = (r for r in files[1].fetch(chrom) if r.alts in (('<*>',), ('<NON_REF>',)))
        self.block = next(self.blocks, None)

    def lookup(self, key, ploidy):
        pos, ref, alt = key
        sites = self.sites.at(pos)
        if sites:
            if len(sites) != 1 or sites[0].alleles != (ref, alt):
                return None
            record = sites[0]
        else:
            while self.block is not None and self.block.stop < pos:
                self.block = next(self.blocks, None)
            record = self.block
            if record is None or not record.pos <= pos <= record.stop:
                return None
        data = record.samples[self.sample]
        gt, gq = data.get('GT'), data.get('GQ')
        depth = data.get('MIN_DP') if 'MIN_DP' in record.format else data.get('DP')
        if not gt or None in gt or not set(gt) <= {0,1} or gq is None or gq < 20 or not depth or depth < 1 or tuple(record.filter) != ('PASS',):
            return None
        if ploidy == 1 and len(gt) == 2 and gt[0] == gt[1]:
            gt = (gt[0],)
        if len(gt) != ploidy or (not sites and any(gt)):
            return None
        return tuple(gt), gq


def snps(paths, chrom, stack):
    streams = [stack.enter_context(pysam.VariantFile(path)).fetch(chrom) for path in paths]
    covered_end = 0
    for pos, group in groupby(heapq.merge(*streams, key=lambda r: r.pos), key=lambda r: r.pos):
        records = list(group)
        overlaps = pos <= covered_end
        covered_end = max(covered_end, max(r.stop for r in records))
        alleles = {r.alleles for r in records}
        if not overlaps and len(alleles) == 1:
            a = alleles.pop()
            if len(a) == 2 and all(len(x)==1 and x in 'ACGT' for x in a):
                yield pos, *a


def conditional(left, pos, right):
    # Equal observed paternal state at each flank. Prior transmitted homologues
    # are equiprobable. Errors bound the two genotype calls at each observation.
    result = []
    for rate in RATES:
        def support(distance, err):
            recombination = -.5 * math.expm1(-2*rate*distance/1e8)
            return (1-err)*(1-recombination) + err*recombination
        a = support(pos-left[0], left[2]); b = support(right[0]-pos, right[2])
        result.append(a*b/(a*b+(1-a)*(1-b)))
    # Read-derived flanks may share their direct parental anchor. Bound that
    # shared error once per flank instead of treating it as independent.
    anchor_error=sum(flank[3] for flank in (left,right) if len(flank)>3)
    return max(0.,min(result)-anchor_error)


def infer(req, calls, reads, dad, phased, chromosome, eligible, ref, work):
    chrom = req['chrom']; manifest = aux.load(req['reference_manifest']); routes = regions(manifest, chrom)
    if not routes:
        return {}, {'disposition':'unsupported_contig_or_unqualified_PAR'}, [], []
    def route(pos):
        return next(((label,ploidy) for start,end,label,ploidy in routes if start<=pos<=end),(None,None))
    dname, cname = 'CongoA4B','Chinobo'
    def shard(path, name, sample):
        return aux.shard(path, work/(name+'.vcf'), sample, chrom, manifest['lengths'][chrom])
    fmaster = shard(dad['vcf'], 'father', dname)
    father_target = target_index(fmaster, chrom, ref)
    father, flags = product(shard(phased['vcf'], 'father_phased', dname), chrom, dname, 'PATERNAL', father_target, ref)
    child, _ = product(shard(reads['reads'],'child_reads',cname), chrom, cname, 'READ', chromosome, ref)
    barriers = defaultdict(list)
    for flag in flags:
        if set(flag['disposition'])-{'unique_reference_normalized_match'}:
            pos=flag['key'][0]; barriers[route(pos)[0]].append(pos)
    for k, (_, _, source_label) in father.items():
        if source_label not in SOURCES:
            barriers[route(k[0])[0]].append(k[0])
    # A PS label may reappear after an intervening block. Brackets stay in a
    # single contiguous run of the accepted paternal phase-set assignment.
    last_domain = None
    for key in sorted(father):
        ps, _, evidence = father[key]
        label, _ = route(key[0])
        domain = (label, ps)
        if last_domain and last_domain != domain:
            barriers[label].append(key[0])
        last_domain = domain
    barriers={r:sorted(set(v)) for r,v in barriers.items()}
    counts=Counter(); direct={}; direct_quality={}; observed=defaultdict(list); shared={}; physical=defaultdict(dict)
    with ExitStack() as stack:
        c = NativeGenotypes(calls,cname,chrom,manifest['lengths'][chrom],stack)
        d = NativeGenotypes(dad,dname,chrom,manifest['lengths'][chrom],stack)
        for key in snps([calls['vcf'],dad['vcf']],chrom,stack):
            label,ploidy=route(key[0]); cg=c.lookup(key,2); fg=d.lookup(key,ploidy)
            if cg is None:
                continue
            cgt,cq=cg
            if key in child and key in eligible and set(cgt)=={0,1}:
                ps, bit, _ = child[key]; physical[(label,ps)][key]=bit
            if fg is None:
                continue
            fgt,fq=fg; counts['jointly_callable_snps']+=1
            if not set(cgt)&set(fgt):
                counts['incompatible_snps']+=1; continue
            error=min(.49,10**(-fq/10)+10**(-cq/10))
            if len(set(fgt))==1 and set(cgt)=={0,1} and key in eligible:
                direct_quality[key]=error
                direct[key]=(fgt[0], label, 'paternal_haploid_X' if ploidy==1 else 'homozygous_father')
            elif set(fgt)=={0,1} and key in father and father[key][2] in SOURCES:
                fps, first, provenance=father[key]; domain=(label,fps)
                if len(set(cgt))==1:
                    observed[domain].append((key[0], first^cgt[0], error, 0., 'child_homozygous'))
                elif key in eligible:
                    shared[key]=(domain,first,provenance,error)
    if counts['jointly_callable_snps']<1000 or counts['incompatible_snps']>.02*counts['jointly_callable_snps']:
        return {},dict(counts,disposition='paternal_compatibility_gate_held'),[],[]
    # A directly oriented child read block identifies the transmitted paternal
    # homologue at shared heterozygotes. These observations use only original
    # reads and homozygous-father anchors. Statistical assignments never return
    # to the observation pool. A contradictory block cannot supply flanks.
    direct_read_sites=set()
    for (label,ps),members in physical.items():
        anchors=[k for k in members if k in direct]
        flips={members[k]^direct[k][0] for k in anchors}
        if len(flips)!=1:
            continue
        flip=next(iter(flips));anchor_error=max(direct_quality[k] for k in anchors)
        direct_read_sites.update(members)
        for k,bit in members.items():
            if k in shared:
                domain,first,provenance,error=shared[k]
                observed[domain].append((k[0],first^bit^flip,error,anchor_error,'child_READ_direct'))
                counts['direct_read_flanks']+=1
    for obs in observed.values():obs.sort()
    starts={dom:[x[0] for x in obs] for dom,obs in observed.items()}
    predictions={}; ledgers=[]; intervals=[]
    for domain,obs in observed.items():
        blocked=barriers.get(domain[0],[])
        for left,right in zip(obs,obs[1:]):
            i=bisect_right(blocked,left[0]); crosses=i<len(blocked) and blocked[i]<right[0]
            decision='phase_ambiguity' if crosses else 'unresolved_crossover' if left[1]!=right[1] else 'compatible_flanks'
            intervals.append((*domain,left[0],right[0],decision,left[4],right[4],left[1],right[1]))
    accepted={row[:4] for row in intervals if row[4]=='compatible_flanks'}
    for k,(dom,first,provenance,error) in shared.items():
        if k in direct_read_sites:continue
        obs=observed[dom]; i=bisect_right(starts.get(dom,[]),k[0])-1
        if not 0<=i<len(obs)-1:continue
        left,right=obs[i:i+2]
        if (*dom,left[0],right[0]) not in accepted:continue
        prob=conditional(left,k[0],right)
        if prob>=CUTOFF:
            predictions[k]=(first^left[1],dom[0],'conditional_transmission',dom[1],provenance,prob)
    result={k:(p,r,s,None,None,None) for k,(p,r,s) in direct.items()}
    conflicts=0
    for (label,ps),members in physical.items():
        # All direct anchors must agree. Conflicting read blocks contribute no
        # propagated assignments. Independent direct sites retain their own calls.
        direct_flips={bit^direct[k][0] for k,bit in members.items() if k in direct}
        statistical_flips={bit^predictions[k][0] for k,bit in members.items() if k in predictions}
        supported=direct_flips or statistical_flips
        if len(supported)>1 or (direct_flips and statistical_flips-direct_flips):
            conflicts+=1
            for k in members:predictions.pop(k,None)
            continue
        if supported:
            flip=next(iter(supported)); method='child_READ_direct' if direct_flips else 'child_READ_conditional'
            for k,bit in members.items():
                if k not in result and k not in predictions:result[k]=(bit^flip,label,method,ps,None,None)
    result.update(predictions)
    for k,row in sorted(result.items()):ledgers.append((*k,*row))
    metrics=dict(counts,disposition='qualified' if result else 'no_supported_transmission',
                 conflicting_child_blocks=conflicts,policy_min_conditional_posterior=CUTOFF,
                 assumed_rates_cM_per_Mb=list(RATES),physical_PS_order='maternal|paternal in this FAMILY component')
    return {k:('PARENT:'+v[1],1-v[0],'FAMILY') for k,v in result.items()},metrics,ledgers,intervals


def stamp(path):
    path=Path(path).resolve(); st=path.stat()
    return {'path':str(path),'bytes':st.st_size,'mtime_ns':st.st_mtime_ns}


def table(path,columns,rows):
    with gzip.open(path,'wt') as out:
        w=csv.writer(out,delimiter='\t');w.writerow(columns);w.writerows(rows)


def run(req, out):
    if (req['sample'],req['father_sample'],req['sex'],req['father_sex'],req['species'])!=('Chinobo','CongoA4B','female','male','bonobo') or not req['relationship']:
        raise ValueError('Expected the qualified Chinobo and CongoA4B pair on the bonobo reference')
    manifest=aux.load(req['reference_manifest']); chrom=req['chrom']
    if manifest.get('species')!='bonobo' or manifest.get('assembly')!='GCA_029289425.2':
        raise ValueError('Incorrect shared native bonobo reference')
    out=Path(out).resolve();out.mkdir(parents=True,exist_ok=True)
    required=[('call_artifact','Chinobo','calls',('vcf','gvcf')),('reads_artifact','Chinobo','reads',('reads',)),
              ('father_call_artifact','CongoA4B','calls',('vcf','gvcf')),('father_phase_artifact','CongoA4B','phase',('vcf',))]
    paths=[source(req,*args) for args in required]
    files={req['reference'],req['reference']+'.fai',req['reference_manifest'],*[req[row[0]] for row in required]}
    for source_paths in paths:
        for path in source_paths.values():
            files.add(path)
            idx=next((path+ext for ext in ('.tbi','.csi') if Path(path+ext).is_file()),None)
            if not idx:raise ValueError('Missing native VCF index for '+path)
            files.add(idx)
    if any(out in Path(f).resolve().parents for f in files):raise ValueError('Source overlaps destination')
    initial=[stamp(f) for f in sorted(files)]
    code={'worker':aux.digest(__file__),'publish':aux.digest(aux.__file__)}
    receipt=out/'artifact.json'
    with (out/'.family.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        if receipt.is_file():
            old=aux.load(str(receipt))
            if old['request']!=req or old['code']!=code or any(stamp(v['path'])!=v for v in old['files']):
                raise ValueError('Published FAMILY inputs or outputs changed')
            return old
        product_dir=out/'products'; product_dir.mkdir(exist_ok=True)
        with tempfile.TemporaryDirectory(prefix='work.',dir=out) as tmp:
            work=Path(tmp); caller=aux.shard(paths[0]['vcf'],work/'caller.vcf',req['sample'],chrom,manifest['lengths'][chrom]); ref=Reference(req['reference'],chrom)
            try:
                chromosome=target_index(caller,chrom,ref)
                assignments,metrics,rows,intervals=infer(req,*paths,chromosome,chromosome[1],ref,work)
            finally:ref.file.close()
            tsv=product_dir/'transmissions.tsv.gz'; spans=product_dir/'paternal_intervals.tsv.gz'
            table(tsv,['pos','REF','ALT','paternal_allele','region','evidence','anchor_phase_set','father_source','minimum_conditional_probability'],rows)
            table(spans,['region','father_phase_set','left','right','disposition','left_source','right_source','left_homologue','right_homologue'],intervals)
            if any(stamp(v['path'])!=v for v in initial):raise ValueError('Transmission input changed during processing')
            result=aux.publish({**req,'kind':'FAMILY'},caller,chromosome,assignments,metrics,product_dir)
            result['outputs'].update(transmissions=str(tsv),intervals=str(spans),index=result['index'])
            result.update(request=req,operation='PATERNAL_TRANSMISSION',code=code,
                          limitation='Paternal interpolation is conditional on flanking genotype quality, accepted paternal phase, and assumed recombination rates. Parent-of-origin order is specific to this FAMILY component.',
                          files=initial+[stamp(f) for f in sorted(set(result['outputs'].values()))])
            aux.save(receipt,result);return result


if __name__=='__main__':
    parser=ArgumentParser(description=__doc__);parser.add_argument('--request',required=True);parser.add_argument('--out',required=True)
    parser.add_argument('--threads',type=int,default=1);args=parser.parse_args();run(aux.load(args.request),args.out)
