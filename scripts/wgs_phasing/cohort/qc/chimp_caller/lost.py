"""Audit C8861 losses against the archived r12 baseline without changing any calls.

Only aggregate counts leave the worker. Assembly eligibility, call anchoring,
phase runs and pair selection use the frozen first validation routines.
"""
from bisect import bisect_right
from collections import Counter, namedtuple
import csv
import hashlib
from pathlib import Path
import re
import compare
import holdout
from cmp_alleles import row, with_overlap, variant_kind
from compare import require

DONOR = 'C8861'
# Round-one result hashes over the two-arm phase counts, both pair-status
# distributions and both complete score details, including chromosome VCF hashes.
FIRST = {'CM054434.2': '727dc8db74ca95a3d5780ad06c4a4bcac3ae737608270b0a4551b54da62cc9a1',
 'CM054437.2': '39c84f3e15bcb105963fc5f3f36a60299b9162ccb3b4c1ba1647075bdffd97a0',
 'CM054438.2': '4df4bed22ccf23f67afa1383eb4c296ca05937aaafe7fd23b29df3181cf96304',
 'CM054439.2': '40e6db6fa7bd3234980fcc35adc16a12e5cb8ba99ab259eea9dcfb38770b59a6',
 'CM054440.2': 'd46a8b75dc60a11decd8e7b2074293565ff2b1fcee175086e15973655e94afb4',
 'CM054441.2': '53ae25f0026f0c94b9c5efb365e745b9f3fcc06b607b876ee7fb46a33a439ace',
 'CM054442.2': '32cbb51f7dd43b00a8cc4503308e44a8c266f4d0d3ecab2bad267189e6e2182a',
 'CM054443.2': '246ff8cabbd4e80c26e9e3a63ee2880dbd102daf55462c33f7cffb8038972d75',
 'CM054444.2': '4c12ea39d2ff3464e815dd1268a7f9b197c3fec1d3ae8d2db15c72121edd1949',
 'CM054445.2': 'e1c00dd46cb05f745874a34ca69aa287ce78bc06af7c584f6fd5145df61c6329',
 'CM054446.2': '7d47626a204dac45faf4a2e4bfdac6f9675ad75aa25e9afee671544e5a78e6e4',
 'CM054447.2': '1b8bd44cc95799aed6bb14a47b2b492f85df25f5edd2fe4bf2bbd4627842a955',
 'CM054448.2': '6c3ac9282a1347db0aff6f795e7773286d8432b3449d9617b02813249f81fafc',
 'CM054449.2': '6127381188823a5a21b3f9fdaecee7afc4adf9945b0a89ec7f479d2ddd2deb20',
 'CM054450.2': '49db153637d77081d3bc12dfb661668f7987829c1529cc3b0cf6d4a37b874013',
 'CM054451.2': '9d963ea7a55819176e4f960eeeb43e6eb63289af8248d34611375c6975e2fbfb',
 'CM054452.2': '02c487175d5154607e0416bd7d0065f70b2d79a563bf6918dee9778d58e6b809',
 'CM054453.2': 'ff4a6b42770cda5042da659e5a6d6ed10fb40de91a5692a16987b8890a4faa42',
 'CM054454.2': 'ed6cf6ba58c0d1b4695b052007c270d1fa7fa07a4585c1ef3bd58822bed9efa3',
 'CM054455.2': 'c25a31d412b80c0c3afbd2bd7f521db655d9e900db8b4da01a31e3ad19182ded',
 'CM054456.2': 'be9fbc8e8a077b2fcf48180e36dcfb159aed08d1fbba01b1e734b7155e71fe78',
 'CM068905.1': 'a1a4f1e06a6bef49cb5a2ae848ad5eae658bc69014f7b4c804f167c859f0d317',
 'CM068906.1': '87d9102e7f7802c11548b4e375e445a08d9d36fcbd195eb817cd141266ad9faf'}

def paths(chrom):
    return {k: p for k,p in compare.paths(DONOR,chrom).items()
            if not k.startswith(('reads','core'))}


def bucket(raw, boundaries):
    if not raw.isdigit():
        return 'unknown'
    n=int(raw)
    for lo,hi in zip(boundaries,boundaries[1:]):
        if n < hi:
            return str(lo) if lo+1==hi else f'{lo}-{hi-1}'
    return str(boundaries[-1])+'+'


def balance(raw,nalleles):
    """All nonreference allele depths combined. Also report allele class."""
    depths=raw.split(',')
    if len(depths)!=nalleles or not all(n.isdigit() for n in depths):
        return 'unknown'
    z=sum(map(int,depths))
    if z==0:
        return 'zero_AD'
    a=z-int(depths[0])
    if 10*a<z: return '<0.10'
    if 10*a<3*z: return '0.10_to_<0.30'
    if 10*a<=7*z: return '0.30_to_0.70'
    if 10*a<=9*z: return '>0.70_to_0.90'
    return '>0.90'


Details=namedtuple('Details','reason alleles filt dp gq alt_fraction')


def empty(reason):
    return Details(reason,*(['NA']*5))


def describe(asm, a, w, fields, overlap, hit):
    """One WGS record intersects the assembly REF span. Check projection
    independently of FILTER and genotype so the exact SNP subset is explicit.
    """
    genotype=tuple(a.alleles[j] for j in a.gt)
    if (a.pos,a.alleles[0])!=(w.pos,w.alleles[0]):
        shape='different_REF_span'
    elif any(x not in w.alleles for x in genotype):
        shape='different_ALT'
    elif (len(w.alleles)==2 and set(w.alleles)==set(genotype)
          and all(len(x)==1 and x in 'ACGT' for x in w.alleles)):
        shape='same_biallelic_SNP'
    else:
        shape='projectable_other'
    if hit is not None:
        require(not overlap and shape.startswith(('same_','projectable_')),
                'Projected anchor conflicts with final records')
        why='match_phased' if hit.epoch else 'match_no_explicit_phase'
    elif overlap:
        why='overlapping_WGS'
    elif shape in ('different_REF_span','different_ALT'):
        why=shape
    elif 'NoCall' in w.filt.split(';') and '.' in w.raw_gt:
        why='NoCall'
    elif 'RefCall' in w.filt.split(';'):
        why='RefCall'
    elif w.gt is None:
        why='other_missing_or_nondiploid'
    elif w.filt not in ('PASS','.'):
        why='other_filtered'
    else:
        reason,evidence=asm.evaluate(w,overlap)
        if evidence is None:
            why=reason
        else:
            require(not evidence.agrees, 'Matching assembly genotype dropped')
            why='different_called_genotype'
    fmt=dict(zip(fields[8].split(':'),fields[9].split(':')))
    return Details(why,shape,w.filt,
                   bucket(fmt.get('DP','.'),[0,1,10,20,40,60,80,100,120,160,240]),
                   bucket(fmt.get('GQ','.'),[0,1,5,10,20,30,50,80]),
                   balance(fmt.get('AD','.'),len(w.alleles)))


def trace(asm, targets, final, lines, digest):
    ordered=[targets[p] for p in sorted(targets)]
    ends=[a.end for a in ordered]
    result={}
    check=hashlib.sha256()
    def stream():
        for line in lines:
            check.update((line+'\n').encode())
            yield line
    for fields,overlap in with_overlap(stream()):
        pos=int(fields[1])-1
        end=pos+len(fields[3])
        if '<' in fields[4]:
            m=re.search(r'(?:^|;)END=(\d+)(?:;|$)',fields[7])
            if m: end=max(end,int(m[1]))
        i=bisect_right(ends,pos)
        if i>=len(ordered) or ordered[i].pos>=end:
            continue
        w=row(fields,9)
        while i<len(ordered) and ordered[i].pos<end:
            a=ordered[i]
            if a.pos in result:
                result[a.pos]=empty('multiple_intersecting_WGS')
            else:
                hit=final.get(a.pos)
                result[a.pos]=describe(asm,a,w,fields,overlap,hit)
            i+=1
    require(check.hexdigest()==digest,'Final VCF changed during endpoint audit')
    for p in targets:
        if p not in result:
            result[p]=empty('no_intersecting_WGS')
        require((p in final)==result[p].reason.startswith('match_'),
                'Endpoint classification disagrees with first-pass scoring')
    return result


def pair_class(status,x,y):
    if status!='missing_matching_genotype':
        return status
    missing={r for r in (x,y) if not r.startswith('match_')}
    require(missing,'Missing genotype had no failed endpoint')
    return next(iter(missing)) if len(missing)==1 else 'mixed_endpoint_failures'


def explain(asm,arms,selected,scored,stream,digest):
    final=arms['final']
    prev=None
    lost=[]
    sites={}
    for v in asm.calls:
        if not v.phased:
            continue
        u,prev=prev,v
        if u is None or u.block!=v.block or (
                selected is not None and int(v.block[3:]) not in selected):
            continue
        old=compare.link(arms['control'],u.pos,v.pos)
        if old[0] is None:
            continue
        now=compare.link(final,u.pos,v.pos)
        if now[0] is None:
            lost.append((u.pos,v.pos,now[1]))
            sites[u.pos]=u
            sites[v.pos]=v
    agg=scored['phase']
    require(len(lost)==agg['control_supported']-agg['shared'],'r12 link loss count changed')
    entries=trace(asm,sites,final,stream,digest)
    counts=Counter(fixed=agg['fixed'],r12=agg['control_supported'],final=agg['supported'],
                   shared=agg['shared'],gained=agg['supported']-agg['shared'],lost=len(lost),
                   distinct_endpoints=len(sites),endpoints_without_match=0,
                   pairs_with_NoCall=0,pairs_with_same_SNP_NoCall=0,
                   pairs_with_balanced_same_SNP_NoCall_DP40_119=0,
                   same_SNP_NoCall=0,balanced_same_SNP_NoCall_DP40_119=0,
                   NoCall=0)
    endpoint=Counter()
    joint=Counter()
    balanced=set()
    for p,d in entries.items():
        endpoint[d.reason]+=1
        joint[(d.reason,variant_kind(sites[p].alleles),*d[1:])]+=1
        if not d.reason.startswith('match_'):
            counts['endpoints_without_match']+=1
        if d.reason=='NoCall':
            counts['NoCall']+=1
            if d.alleles=='same_biallelic_SNP':
                counts['same_SNP_NoCall']+=1
                if d.alt_fraction=='0.30_to_0.70' and d.dp in ('40-59','60-79','80-99','100-119'):
                    balanced.add(p)
    counts['balanced_same_SNP_NoCall_DP40_119']=len(balanced)
    pair=Counter()
    labels=Counter()
    status=Counter()
    for u,v,why in lost:
        a,b=entries[u],entries[v]
        classes=sorted([a.reason,b.reason])
        pair[(why,*classes)]+=1
        labels[pair_class(why,*classes)]+=1
        status[why]+=1
        counts['pairs_with_NoCall']+=int('NoCall' in classes)
        counts['pairs_with_same_SNP_NoCall']+=int(any(
            d.reason=='NoCall' and d.alleles=='same_biallelic_SNP' for d in (a,b)))
        counts['pairs_with_balanced_same_SNP_NoCall_DP40_119']+=int(u in balanced or v in balanced)
    missing=sum(g['control_supported']-g['shared'] for key,g in scored['source'].items()
                if 'MISSING_MATCH' in key.split('+'))
    require(missing==status['missing_matching_genotype'],'Missing genotype count changed')
    require(sum(pair.values())==sum(labels.values())==len(lost) and
            sum(joint.values())==sum(endpoint.values())==len(sites),'Incomplete accounting')
    return dict(counts=dict(counts),loss_status=dict(status),pair_counts=dict(labels),
                site_counts=dict(endpoint),pair_details=[[*k,n] for k,n in sorted(pair.items())],
                site_details=[[*k,n] for k,n in sorted(joint.items())])


def run(chrom,work):
    files=paths(chrom)
    def stamps():
        return {k:(s.st_size,s.st_mtime_ns,s.st_ino) for k,p in files.items() for s in (p.stat(),)}
    before=stamps()
    meta=compare.validate_inputs(files,DONOR,chrom)
    selected=holdout.assessment_blocks(DONOR,chrom,files['phase'])
    asm=compare.load_assembly(files,meta['bundle'],DONOR,chrom)
    arms,info={},{}
    for key in ('final','control'):
        arms[key],info[key]=compare.score(compare.records(files,key,chrom,DONOR),asm,
                                          meta[key+'_summary']['contigs'][chrom])
    scored=compare.pairs(asm,arms,selected)
    require(scored['phase']['fixed']==holdout.expected_edges(DONOR,chrom)
            and scored['all_phase']['fixed']==meta['bundle']['by_contig'][chrom]['counts']['phase_pairs'],
            'Wrong assessment pair set')
    proof=compare.fingerprint([scored['phase'],scored['pair_status'],info])
    require(proof==FIRST[chrom], 'r12 / final counts or VCF hashes differ from first validation')
    result=explain(asm,arms,selected,scored,compare.records(files,'final',chrom,DONOR),
                   info['final']['records_sha256'])
    require(stamps()==before,'Input changed while tracing lost pairs')
    return dict(donor=DONOR,chrom=chrom,
                split='reserved' if holdout.is_reserved(DONOR,chrom) else 'development',
                verified_round1=proof,**result)


def render(units,out):
    out=Path(out)
    out.mkdir(parents=True,exist_ok=True)
    grouped={'all':[],'reserved':[],'development':[]}
    for chrom,(_,m) in sorted(units.items()):
        require(m['chrom']==chrom and m['donor']==DONOR and
                m['verified_round1']==FIRST[chrom], 'Unverified unit')
        grouped['all'].append(m)
        grouped[m['split']].append(m)
        grouped[chrom]=[m]
    totals={}
    fields={'counts':['metric'],'loss_status':['status'],'pair_counts':['classification'],
            'site_counts':['reason'],'pair_details':['status','end_A','end_B'],
            'site_details':['reason','assembly_variant','projection','filter','DP','GQ','AD_alt_fraction']}
    for key,header in fields.items():
        with (out/('C8861_'+key+'.tsv')).open('w',newline='') as f:
            writer=csv.writer(f,delimiter='\t',lineterminator='\n')
            writer.writerow(['group','autosomes',*header,'count'])
            for g,records in grouped.items():
                if not records:
                    continue
                freq=Counter()
                for r in records:
                    if key.endswith('_details'):
                        for item in r[key]:
                            freq[tuple(item[:-1])]+=item[-1]
                    else:
                        for k,n in r[key].items():
                            freq[(k,)]+=n
                if key=='counts':
                    totals[g]={k[0]:n for k,n in freq.items()}
                else:
                    expected=totals[g]['distinct_endpoints' if key.startswith('site') else 'lost']
                    require(sum(freq.values())==expected,'Count mismatch in '+key)
                for k,n in sorted(freq.items()):
                    writer.writerow([g,len(records),*k,n])
    with (out/'C8861_lost_links.md').open('w') as f:
        print('# C8861 links present before pooling and absent in production\n',file=f)
        print(f'{len(units)} of 23 autosomes verified against the first assembly validation. '
              'The baseline is the r12 pre-pooling VCF. The selected Western plus Kevin experiment is separate.\n',file=f)
        print('| Group | Autosomes | r12 links | Final links | Lost | Gained | Lost involving NoCall | Lost involving balanced SNP NoCall at DP 40 to 119 |',file=f)
        print('|---|---:|---:|---:|---:|---:|---:|---:|',file=f)
        for g in ('reserved','development','all'):
            if g not in totals: continue
            t=totals[g]
            print(f"| {g} | {len(grouped[g])} | {t['r12']:,} | {t['final']:,} | {t['lost']:,} | {t['gained']:,} | {t['pairs_with_NoCall']:,} | {t['pairs_with_balanced_same_SNP_NoCall_DP40_119']:,} |",file=f)
        print("""
Each lost pair was linked in r12. Pair details count each loss once, preserving both endpoint classes in alphabetical order. In pair counts, mixed failures mean two distinct reasons for a missing matching genotype. A single reason can affect either or both endpoints. Counts involving NoCall include mixed failures. The two rightmost columns overlap.

Site details count each assembly endpoint once across all lost pairs, including matching neighbors. Projection checks whether both assembly alleles occur in the final record at the same position and REF. NoCall and RefCall categories require a single projectable record without competing WGS overlaps. A different span or alternate need not imply a biological disagreement. No intersecting WGS record means no final VCF record overlaps this anchor's REF span. Repeat shifts outside that span can also produce absence.

AD fractions use summed alternate depth divided by total allele depth. The balanced SNP subset requires the same two single-base alleles, NoCall, DP 40 to 119 and alternate fraction 0.30 to 0.70 inclusive. These bins describe evidence and do not modify genotypes. Report groups overlap. Use one group at a time. No observed rows in a breakdown means zero for that group where autosomes were processed.
""",file=f)
