#!/usr/bin/env python3
"""Bounded SNP/reference-confidence qualification, not a production VCF projector.

Uses actual native calls and gVCF evidence. No reads are remapped. Coordinates in
--region are VCF-style 1-based inclusive. Output TSV coordinates are 1-based.
"""
from __future__ import annotations
import argparse
from collections import Counter, defaultdict
import json
from pathlib import Path
import re
import shlex
import subprocess
import sys

import pysam

COMPLEMENT = str.maketrans('ACGT','TGCA')


def run(command, stdout=None):
    print('+ '+shlex.join(map(str,command)),file=sys.stderr,flush=True)
    return subprocess.run(list(map(str,command)),check=True,text=True,stdout=stdout or subprocess.PIPE).stdout


def required(value):
    path=Path(value).resolve(strict=True)
    if not path.is_file() or not path.stat().st_size:
        raise ValueError(f'Missing/empty input: {path}')
    return path


def read_bed(path):
    rows=defaultdict(list)
    with Path(path).open() as handle:
        for line in handle:
            if not line.strip() or line.startswith('#'):continue
            f=line.rstrip().split('\t')
            if len(f)<6 or int(f[2])-int(f[1])!=1 or f[5] not in ('+','-'):
                raise ValueError(f'Expected 1-base BED6 HAL output: {line.rstrip()}')
            rows[f[3]].append((f[0],int(f[1]),f[5]))
    return rows


def reciprocal_map(forward,backward,source_contig):
    accepted,rejected={},{}
    for name,rows in forward.items():
        if len(rows)!=1:
            rejected[name]='MULTIMAP';continue
        reverse=backward.get(name,[])
        # Forward BED6 retains transformed strand; mapping it back must recover +.
        if reverse != [(source_contig,int(name),'+')]:
            rejected[name]='NONRECIPROCAL';continue
        accepted[name]=rows[0]
    # Two source bases may not silently collapse to one target position.
    collisions=Counter((c,p) for c,p,s in accepted.values())
    for name,value in list(accepted.items()):
        if collisions[value[:2]]!=1:
            del accepted[name];rejected[name]='TARGET_COLLISION'
    return accepted,rejected


def read_hal_sequence(hal,genome,contig,start,length):
    text=run(['hal2fasta',hal,genome,'--sequence',contig,'--start',start,'--length',length])
    lines=text.splitlines()
    headers=[x for x in lines if x.startswith('>')]
    seq=''.join(x.strip() for x in lines if x and not x.startswith('>')).upper()
    if len(headers)!=1 or len(seq)!=length:
        raise ValueError(f'HAL extraction did not return one exact interval: {genome}:{contig}:{start}+{length}')
    return seq


def alleles_to_target(source_alleles,gt,target_ref,strand):
    if target_ref not in 'ACGT' or len(target_ref)!=1 or strand not in ('+','-'):
        raise ValueError('Unsupported target nucleotide or strand')
    if any(len(a)!=1 or a not in 'ACGT' for a in source_alleles):
        raise ValueError('Only explicit SNP alleles are supported')
    if len(gt)!=2 or any(i is None or i<0 or i>=len(source_alleles) for i in gt):
        raise ValueError('Qualification requires complete diploid genotypes')
    oriented=tuple(a.translate(COMPLEMENT) if strand=='-' else a for a in source_alleles)
    # Keep explicit source alleles, including those not present in this GT.
    target_alleles=tuple(dict.fromkeys((target_ref,*oriented)))
    target_gt=tuple(target_alleles.index(oriented[i]) for i in gt)
    # Allele order may change; haplotype order never changes on reverse strand.
    if tuple(target_alleles[i] for i in target_gt)!=tuple(oriented[i] for i in gt):
        raise ValueError('Donor allele equivalence failed')
    return target_alleles,target_gt


def high_quality(record,sample,min_gq,min_dp,reference=False):
    filt=set(record.filter)
    if (not reference and filt!={'PASS'}) or (reference and filt-{'PASS'}):return False
    call=record.samples[sample]
    gq,dp=call.get('GQ'),call.get('MIN_DP') if reference else None
    if dp is None:dp=call.get('DP')
    return (isinstance(gq,(int,float)) and isinstance(dp,(int,float))
            and gq>=min_gq and dp>=min_dp)


def alias_name(name,aliases,reference):
    canonical=aliases.get(name,name)
    if canonical not in reference.references:
        raise ValueError(f'Target HAL contig has no explicit FASTA alias: {name}')
    return canonical


def reject_alias_collisions(mapped,aliases,reference):
    counts=Counter((alias_name(c,aliases,reference),p) for c,p,strand in mapped.values())
    accepted,rejected={},{}
    for name,value in mapped.items():
        c,p,strand=value
        if counts[(alias_name(c,aliases,reference),p)]!=1:
            rejected[name]='TARGET_ALIAS_COLLISION'
        else:accepted[name]=value
    return accepted,rejected


def check_variant_header(handle,source,sample,chrom,label):
    if list(handle.header.samples)!=[sample]:raise ValueError(f'{label} sample mismatch')
    if chrom not in handle.header.contigs:raise ValueError(f'{label} lacks selected contig {chrom}')
    for c,entry in handle.header.contigs.items():
        if c not in source.references or entry.length!=source.get_reference_length(c):
            raise ValueError(f'{label} contig length/reference mismatch: {c}')


def check_record_reference(record,source,label):
    if not 0<=record.start<record.stop<=source.get_reference_length(record.contig):
        raise ValueError(f'{label} record outside reference: {record.contig}:{record.pos}')
    observed=source.fetch(record.contig,record.start,record.start+len(record.ref)).upper()
    if observed!=record.ref.upper():
        raise ValueError(f'{label} REF anchor mismatch at {record.contig}:{record.pos}')


def qualify(args):
    match=re.fullmatch(r'([^:]+):(\d+)-(\d+)',args.region)
    if not match:raise ValueError('--region requires CONTIG:START-END (1-based inclusive)')
    chrom,start,end=match[1],int(match[2])-1,int(match[3])
    if not 0<=start<end or end-start>100_000:
        raise ValueError('Choose 1..100000 bases for bounded qualification')
    paths={k:required(getattr(args,k)) for k in ('hal','source_fasta','target_fasta','native_vcf','gvcf','reference_manifest')}
    manifest=json.loads(paths['reference_manifest'].read_text())
    if chrom not in manifest['autosomes']:
        raise ValueError('This qualification currently supports autosomes only; ploidy is diploid')
    if args.target_genome not in ('Anc1','AncV1'):
        raise ValueError('Target must be Anc1 or AncV1')
    out=Path(args.output_dir).absolute();out.mkdir(parents=True,exist_ok=True)
    temporary=out/'tmp';temporary.mkdir(exist_ok=True)
    import os
    for key in ('TMPDIR','TMP','TEMP'):os.environ[key]=str(temporary)
    source_hal_chrom=args.hal_source_contig or chrom
    aliases={}
    if args.target_aliases:
        data=json.loads(required(args.target_aliases).read_text())
        aliases=data.get('aliases',data)
        if not isinstance(aliases,dict) or any(not isinstance(v,str) for v in aliases.values()):
            raise ValueError('--target-aliases must map HAL names directly to target FASTA names')
    forward_in=out/'source.bed';forward_out=out/'forward.bed';reverse_in=out/'reverse_input.bed';reverse_out=out/'reverse.bed'
    with pysam.FastaFile(str(paths['source_fasta'])) as source, pysam.FastaFile(str(paths['target_fasta'])) as target:
        if chrom not in source.references or end>source.get_reference_length(chrom):raise ValueError('Region outside source FASTA')
        source_seq=source.fetch(chrom,start,end).upper()
        hal_seq=read_hal_sequence(paths['hal'],args.source_genome,source_hal_chrom,start,end-start)
        if source_seq!=hal_seq:raise ValueError('Selected source interval is not identical to HAL native sequence')
        forward_in.write_text(''.join(f'{source_hal_chrom}\t{p}\t{p+1}\t{p}\t0\t+\n' for p in range(start,end)))
        run(['halLiftover',paths['hal'],args.source_genome,forward_in,args.target_genome,forward_out])
        forward=read_bed(forward_out)
        unknown_names=set(forward)-{str(p) for p in range(start,end)}
        if unknown_names:raise ValueError('HAL returned unknown source BED identifiers')
        reverse_in.write_text(''.join(f'{c}\t{p}\t{p+1}\t{name}\t0\t{strand}\n'
                            for name,rows in forward.items() if len(rows)==1 for c,p,strand in rows))
        if reverse_in.stat().st_size:
            run(['halLiftover',paths['hal'],args.target_genome,reverse_in,args.source_genome,reverse_out])
        else:reverse_out.write_text('')
        mapped,rejections=reciprocal_map(forward,read_bed(reverse_out),source_hal_chrom)
        mapped,alias_rejections=reject_alias_collisions(mapped,aliases,target)
        rejections.update(alias_rejections)
        # Check target FASTA against HAL only within bounded windows actually used.
        windows=defaultdict(list)
        for name,(c,p,strand) in mapped.items():windows[(c,p//10000)].append(p)
        if len(windows)>200:
            raise ValueError('Region has >200 target windows; choose a less fragmented qualification interval')
        for (c,_),positions in windows.items():
            lo,hi=min(positions),max(positions)+1
            tc=alias_name(c,aliases,target)
            seq=target.fetch(tc,lo,hi).upper()
            if seq!=read_hal_sequence(paths['hal'],args.target_genome,c,lo,hi-lo):
                raise ValueError(f'Target FASTA differs from its HAL genome in selected window: {c}:{lo}-{hi}')
        variants=defaultdict(list);reference_calls={}
        with pysam.VariantFile(str(paths['native_vcf'])) as vcf:
            check_variant_header(vcf,source,args.sample,chrom,'Native VCF')
            for record in vcf.fetch(chrom,start,end):
                check_record_reference(record,source,'Native VCF')
                for p in range(max(start,record.start),min(end,record.stop)):
                    variants[p].append(record.copy())
        with pysam.VariantFile(str(paths['gvcf'])) as gvcf:
            check_variant_header(gvcf,source,args.sample,chrom,'gVCF')
            for record in gvcf.fetch(chrom,start,end):
                check_record_reference(record,source,'gVCF')
                gt=record.samples[args.sample].get('GT')
                # Only actual reference blocks supply implicit native-reference genotypes.
                if gt!=(0,0) or record.alts not in (('<*>',),('<NON_REF>',),None):continue
                if not high_quality(record,args.sample,args.min_gq,args.min_dp,reference=True):continue
                for p in range(max(start,record.start),min(end,record.stop)):
                    reference_calls[p]=reference_calls.get(p,0)+1
        rows=[];rejected=[]
        for p in range(start,end):
            name=str(p);base=source_seq[p-start]
            reason=rejections.get(name)
            if name not in mapped:reason=reason or 'UNMAPPED'
            if reason:
                rejected.append((p+1,reason));continue
            hc,tp,strand=mapped[name];tc=alias_name(hc,aliases,target)
            target_ref=target.fetch(tc,tp,tp+1).upper()
            if base not in 'ACGT' or target_ref not in 'ACGT':
                rejected.append((p+1,'AMBIGUOUS_REFERENCE_BASE'));continue
            existing=variants.get(p,[])
            if len(existing)>1:
                rejected.append((p+1,'OVERLAPPING_NATIVE_CALLS'));continue
            phased=False;ps='.'
            if existing:
                record=existing[0];call=record.samples[args.sample]
                if (record.start!=p or not record.alleles or
                        any(len(a)!=1 or a not in 'ACGT' for a in record.alleles)):
                    rejected.append((p+1,'INDEL_OR_COMPLEX_NATIVE_CALL'));continue
                if record.ref!=base:raise ValueError(f'Native REF mismatch at {chrom}:{p+1}')
                if not high_quality(record,args.sample,args.min_gq,args.min_dp):
                    rejected.append((p+1,'LOW_CONFIDENCE_NATIVE_CALL'));continue
                gt=call.get('GT');alleles=record.alleles;origin='NATIVE_VARIANT'
                phased=call.phased;ps=call.get('PS')
                if ps is None:ps='.'
            elif reference_calls.get(p)!=1:
                rejected.append((p+1,'NO_UNIQUE_CONFIDENT_REFERENCE_BLOCK'));continue
            else:
                gt=(0,0);alleles=(base,);origin='REFERENCE_BLOCK'
            if not gt or len(gt)!=2 or any(i is None for i in gt):
                rejected.append((p+1,'INCOMPLETE_OR_NONDIPLOID_GT'));continue
            ta,tg=alleles_to_target(alleles,gt,target_ref,strand)
            sep='|' if phased else '/'
            rows.append([chrom,p+1,tc,tp+1,strand,base,target_ref,','.join(alleles),sep.join(map(str,gt)),
                         ','.join(ta),sep.join(map(str,tg)),str(ps),origin,
                         'VARIANT' if any(i!=0 for i in tg) else 'REFERENCE'])
        with (out/'qualified.tsv').open('w') as handle:
            handle.write('SOURCE_CHROM\tSOURCE_POS\tTARGET_CHROM\tTARGET_POS\tSTRAND\tSOURCE_REF\tTARGET_REF\tSOURCE_ALLELES\tSOURCE_GT\tTARGET_ALLELES\tTARGET_GT\tSOURCE_PS\tEVIDENCE\tTARGET_STATE\n')
            for row in rows:handle.write('\t'.join(map(str,row))+'\n')
        with (out/'rejected.tsv').open('w') as handle:
            handle.write('SOURCE_CHROM\tSOURCE_POS\tREASON\n')
            for p,reason in rejected:handle.write(f'{chrom}\t{p}\t{reason}\n')
    report={'sample':args.sample,'source_genome':args.source_genome,'target_genome':args.target_genome,
            'region':args.region,'input_paths':{k:str(v) for k,v in paths.items()},
            'source_bases':end-start,'qualified_bases':len(rows),'rejected_bases':len(rejected),
            'target_variant_bases':sum(r[-1]=='VARIANT' for r in rows),
            'reference_difference_variant_bases':sum(r[-2]=='REFERENCE_BLOCK' and r[-1]=='VARIANT' for r in rows),
            'rejection_counts':dict(Counter(x[1] for x in rejected)),
            'min_GQ':args.min_gq,'min_DP':args.min_dp,'status':'qualification_completed',
            'limitations':['Autosomal SNP/reference-block allele equivalence only; not a production ancestral VCF.',
              'SOURCE_PS and phased GT retain source haplotype order as evidence; no target PS or chromosome-wide phase is assigned.',
              'Indels, structural differences, overlapping calls and ambiguous or nonreciprocal mappings remain unresolved.',
              'This qualifies only the requested interval; successful execution is not an accuracy estimate.']}
    (out/'qualification.json').write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps(report,indent=2))


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for key in ('hal','source-fasta','target-fasta','native-vcf','gvcf','reference-manifest','sample','source-genome','target-genome','region','output-dir'):
        p.add_argument('--'+key,required=True)
    p.add_argument('--hal-source-contig',help='Explicit native FASTA -> HAL sequence alias, if names differ')
    p.add_argument('--target-aliases',help='JSON with aliases mapping HAL names to target FASTA names')
    p.add_argument('--min-gq',type=int,default=20)
    p.add_argument('--min-dp',type=int,default=10)
    args=p.parse_args()
    if args.min_gq<0 or args.min_dp<1:p.error('Require GQ>=0 and DP>=1')
    try:qualify(args)
    except (ValueError,OSError,subprocess.CalledProcessError) as exc:
        print(f'Qualification failed: {exc}',file=sys.stderr);return 1
    return 0

if __name__=='__main__':raise SystemExit(main())
