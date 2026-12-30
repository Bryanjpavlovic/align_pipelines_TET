"""Matched-window extraction and diagnostic summaries. Python standard library."""
from collections import Counter
from functools import lru_cache
from statistics import median
import csv
import math

from design import PAIRS, DONORS, TARGET, W
import plots

CASE=DONORS[0]
METRICS=('raw_reads','nondup_reads','q40_reads','pairs','unique_pairs','strict_pairs',
         'exact_pairs','short_pairs','long_pairs')
REGIONS=('target','control')
BIN=5_000_000
ANCHOR=18_000_000


def divide(a,b):
    return a/b if b else None


def med(values):
    items=[x for x in values if x is not None]
    return median(items) if items else None


def fmt(x):
    return 'NA' if x is None else f'{x:.4f}'


def pct(x):
    return 'NA' if x is None else f'{100*x:.2f}%'


def save(path,rows):
    with path.open('w',newline='') as fh:
        w=csv.DictWriter(fh,fieldnames=list(rows[0]),delimiter='\t',lineterminator='\n')
        w.writeheader()
        w.writerows(rows)


def block(x):
    return ANCHOR+BIN*((x-ANCHOR)//BIN)


def address(d,p,region):
    return (d,TARGET,p[0]) if region=='target' else (d,p[1],p[2])


def tables(dirs,out):
    expected={address(d,p,r) for d in DONORS for r in REGIONS for p in PAIRS}
    result=[]
    for file,field in [('fragments.tsv','start'),('alleles.tsv','start0'),('phase_sets.tsv','start0')]:
        data={}
        with (out/file).open('w',newline='') as sink:
            writer=None
            for folder in dirs:
                with (folder/file).open(newline='') as fh:
                    rows=csv.DictReader(fh,delimiter='\t')
                    if writer is None:
                        writer=csv.DictWriter(sink,fieldnames=rows.fieldnames,delimiter='\t',lineterminator='\n')
                        writer.writeheader()
                    elif rows.fieldnames!=writer.fieldnames:raise ValueError('Column mismatch '+file)
                    for row in rows:
                        key=(row['donor'],row['chrom'],int(row[field]))
                        if key not in expected or int(row['end0' if field=='start0' else 'end'])!=key[2]+W:
                            raise ValueError('Unexpected window '+str(key))
                        writer.writerow(row)
                        if file=='phase_sets.tsv':continue
                        if key in data:raise ValueError('Repeat '+str(key))
                        data[key]={k:(float(v) if k=='gc' else int(v)) for k,v in row.items()
                                   if k not in ('donor','chrom')}
        if file=='phase_sets.tsv':continue
        if set(data)!=expected:raise ValueError('Incomplete '+file)
        result.append(data)
    return result


def ratios(raw,out):
    per=[]
    checks=[]
    for p in PAIRS:
        x,c,y,prior,tight=p
        r=dict(target_start=x,control=c,control_start=y,tight=int(tight),block_start=block(x),prior=prior)
        for k in METRICS:
            values=[]
            for d in DONORS:
                t,b=(raw[address(d,p,j)] for j in REGIONS)
                a=t[k]
                h=b[k]
                # Sparse fragment-length strata can otherwise produce unstable ratios.
                v=(a/t['acgt_bp'])/(h/b['acgt_bp']) if min(a,h)>=50 else None
                values.append(v)
                checks.append(dict(target_start=x,control=c,control_start=y,metric=k,donor=d,
                                   target_n=a,control_n=h,ratio=v))
            r[k]=None if None in values else values[0]/median(values[1:])
        per.append(r)
    save(out/'counts_by_pair.tsv',checks)
    save(out/'peer_adjusted.tsv',per)
    def summarize(rows,k):
        vs=[r[k] for r in rows if r[k] is not None]
        tight=[r[k] for r in rows if r['tight'] and r[k] is not None]
        return dict(metric=k,n=len(vs),ratio=med(vs),tight_n=len(tight),tight_ratio=med(tight),
                    above_one=sum(v>1 for v in vs),above_1_1=sum(v>1.1 for v in vs))
    measures=('prior',)+METRICS
    metrics=[summarize(per,k) for k in measures]
    byblock=[]
    for b in sorted({r['block_start'] for r in per}):
        rows=[r for r in per if r['block_start']==b]
        for k in measures:
            byblock.append(dict(block_start=b,block_end=min(b+BIN,103750000),pairs=len(rows),
                               **summarize(rows,k)))
    save(out/'fragment_ratios.tsv',metrics)
    save(out/'fragment_blocks.tsv',byblock)
    return metrics


def readqc(raw,out):
    rows=[]
    for d in DONORS:
        for region in REGIONS:
            sums=Counter()
            for p in PAIRS:sums.update(raw[address(d,p,region)])
            n=sums['nondup_reads']
            pairs=sums['pairs']
            rows.append(dict(donor=d,region=region,reads=sums['raw_reads'],
                        duplicate_fraction=divide(sums['duplicate_reads'],sums['raw_reads']),
                        nondup=n,clipped_fraction=divide(sums['clipped_reads'],n),
                        low_mapq_fraction=divide(sums['low_mapq_reads'],n),
                        unknown_mapq_fraction=divide(sums['unknown_mapq_reads'],n),
                        missing_nm_fraction=divide(sums['nm_missing_reads'],n),
                        edits_per_aligned_query_base=divide(sums['nm_sum'],sums['nm_bases']),
                        pairs=pairs,distinct_fraction=divide(sums['unique_pairs'],pairs),
                        strict_fraction=divide(sums['strict_pairs'],pairs),
                        exact_fraction=divide(sums['exact_pairs'],pairs),
                        short_fraction=divide(sums['short_pairs'],pairs),
                        mean_pair_span=divide(sums['span_sum'],pairs)))
    save(out/'read_qc.tsv',rows)


def summarize(a,d,region,pairs):
    sums=Counter()
    for p in pairs:sums.update(a[address(d,p,region)])
    sums.pop('start0',None)
    sums.pop('end0',None)
    return dict(donor=d,region=region,windows=len(pairs),
                fraction=divide(sums['heldout_major'],sums['heldout_total']),total=sums['heldout_total'],
                swap=divide(sums['swap_major'],sums['swap_total']),
                alt_fraction=divide(sums['alt'],sums['ref']+sums['alt']),**sums)


def contrast(rows,key):
    v={(r['donor'],r['region']):r[key] for r in rows}
    if any(x is None for x in v.values()):return None
    delta=[v[d,'target']-v[d,'control'] for d in DONORS]
    return delta[0]-median(delta[1:])


def allelic(a,out):
    def group(pairs):
        return [summarize(a,d,region,pairs) for d in DONORS for region in REGIONS]
    allrows=group(PAIRS)
    save(out/'allele_summary.tsv',allrows)
    skips=[]
    regional=[]
    for b in sorted({block(p[0]) for p in PAIRS}):
        keep=[p for p in PAIRS if block(p[0])!=b]
        part=[p for p in PAIRS if block(p[0])==b]
        for row in group(part):
            regional.append(dict(block_start=b,block_end=min(b+BIN,103750000),**row))
        if keep:
            partial=group(keep)
            skips.append(dict(omitted_block_start=b,heldout=contrast(partial,'fraction'),
                              swap=contrast(partial,'swap')))
    if skips:save(out/'leave_one_block_out.tsv',skips)
    save(out/'allele_blocks.tsv',regional)
    tight=[p for p in PAIRS if p[4]]
    if tight:save(out/'allele_tight.tsv',group(tight))
    return allrows,skips


@lru_cache(maxsize=None)
def direction(n,p):
    """P(training picks true favored haplotype | training does not tie).
    Exact binomial lower tail via recurrence starting at the midpoint.
    All training totals are even by construction. Used only for p>=0.5.
    """
    if n<=0 or n%2 or not 0.5<=p<1:raise ValueError('Unexpected split')
    if p==0.5:return 0.5
    m=n//2
    tied=math.exp(math.lgamma(n+1)-2*math.lgamma(m+1)+m*math.log(p*(1-p)))
    mass=tied
    worse=0.0
    for i in range(m,0,-1):
        mass*=i*(1-p)/((n-i+1)*p)
        worse+=mass
        if mass<1e-17:break
    return 1-worse/(1-tied)


def benchmark(out,prior):
    # This is a model expectation, not a fitted estimate of copy number.
    if prior is None or prior<=1:return None,None
    p=1-0.5/prior
    expected=0
    total=0
    with (out/'phase_sets.tsv').open(newline='') as f:
        for r in csv.DictReader(f,delimiter='\t'):
            if r['donor']!=CASE or r['chrom']!=TARGET:continue
            n=int(r['heldout_total'])
            if n:
                size=int(r['train_h1'])+int(r['train_h2'])
                correct=direction(size,p)
                expected+=n*((1-p)+(2*p-1)*correct)
                total+=n
    return p,divide(expected,total)


def build(dirs,out):
    fragment,allele=tables(dirs,out)
    metrics=ratios(fragment,out)
    readqc(fragment,out)
    rows,skips=allelic(allele,out)
    plots.draw(out,metrics,rows)
    result={r['metric']:r for r in metrics}
    t,c=rows[:2]
    p,ideal=benchmark(out,result['prior']['ratio'])
    lines=['C40670  |  CM054449.2  |  Native chimp chromosome 15',
           'Matched target/control ratios divided by the corresponding four-peer median',
           'A ratio of 1.00 means equal relative coverage. NA indicates insufficient data.']
    for m in metrics:
        lines.append(f"{m['metric']:16} {fmt(m['ratio'])} in {m['n']} pairs     tighter subset {fmt(m['tight_ratio'])} in {m['tight_n']}")
    lines+=['','Do separate markers in the same local phase block favor the same chromosome copy?',
            'With no direction, the expected fraction is 50%.']
    for r in [t,c]:
        lines.append(f"{r['region']:8} {pct(r['fraction'])} of {r['total']:,} votes at {r['heldout_snps']:,} test SNPs. Reversing the split gives {pct(r['swap'])}.")
    lines.append('Case target minus control, less the median peer difference, in percentage points')
    for key,k in [('fraction','heldout'),('swap','swap')]:
        v=contrast(rows,key)
        vals=[100*s[k] for s in skips if s[k] is not None]
        sensitivity=f'{min(vals):+.3f} to {max(vals):+.3f}' if vals else 'NA'
        lines.append(f'{k}  '+('NA' if v is None else f'{100*v:+.3f}')+
                     '    omitting one 5 Mb group at a time  '+sensitivity)
    lines+=['','Idealized comparison if one chromosome copy alone accounted for the prior excess',
            f'Favored fraction {pct(p)}. Expected test fraction after direction errors {pct(ideal)}.',
            'This assumes linear depth, correct phase, independent fragments and no selection bias.',
            'Genotype selection, phase errors and unequal coverage can weaken a real effect.',
            'The split reversal and neighboring windows reuse data. These are sensitivity checks.',
            'The same physical library underlies every C40670 result. Keep the reported normal karyotype.',
            'See diagnostic.svg. Independent confirmation is unavailable.']
    if any(r['total']==0 for r in rows):
        lines.insert(1,'WARNING  At least one donor or region has no held-out votes. No full allelic comparison.')
    if any(result[k]['n']<len(PAIRS) for k in ('pairs','unique_pairs','strict_pairs')):
        lines.insert(1,'WARNING  Some fragment comparisons are sparse. Check common pairs in peer_adjusted.tsv.')
    (out/'SUMMARY.txt').write_text('\n'.join(lines)+'\n')

