"""Compare the separate caller and delivered files by autosome. No site records leave this worker."""
from pathlib import Path
from collections import Counter, defaultdict
import csv
from bisect import bisect_right
from itertools import zip_longest

JOBS=Path('/mnt/beegfs/genomes_annotations/Tet_panel_Phasing/production/Session02_chimp/jobs')
MEAN={'C40280':77.86123301993423, 'C40670':30.489299784568175}
STAGES=('raw','normalized','final')
# December 16 production harvest. Ordered pairs are input records and GT missing.
EXPECTED = {
    'CM054434.2': {'C40280': [746694, 277817], 'C40670': [630308, 30795]},
    'CM054437.2': {'C40280': [659799, 227962], 'C40670': [556229, 24832]},
    'CM054438.2': {'C40280': [542295, 194995], 'C40670': [555619, 23696]},
    'CM054439.2': {'C40280': [617516, 222190], 'C40670': [439017, 30816]},
    'CM054440.2': {'C40280': [687629, 266825], 'C40670': [742907, 57980]},
    'CM054441.2': {'C40280': [508564, 187676], 'C40670': [616112, 40496]},
    'CM054442.2': {'C40280': [513671, 200143], 'C40670': [408315, 43919]},
    'CM054443.2': {'C40280': [514184, 193656], 'C40670': [538039, 27208]},
    'CM054444.2': {'C40280': [460559, 165826], 'C40670': [554068, 33695]},
    'CM054445.2': {'C40280': [481218, 189930], 'C40670': [473593, 30632]},
    'CM054446.2': {'C40280': [477368, 194363], 'C40670': [434597, 38309]},
    'CM054447.2': {'C40280': [453360, 167963], 'C40670': [347483, 36861]},
    'CM054448.2': {'C40280': [499043, 217495], 'C40670': [385557, 42589]},
    'CM054449.2': {'C40280': [360888, 141569], 'C40670': [352522, 26988]},
    'CM054450.2': {'C40280': [443444, 193840], 'C40670': [420986, 52401]},
    'CM054451.2': {'C40280': [332199, 130262], 'C40670': [324612, 26279]},
    'CM054452.2': {'C40280': [329718, 128283], 'C40670': [420808, 44416]},
    'CM054453.2': {'C40280': [467664, 196424], 'C40670': [407764, 48545]},
    'CM054454.2': {'C40280': [322560, 127942], 'C40670': [278125, 35815]},
    'CM054455.2': {'C40280': [347608, 148546], 'C40670': [314953, 43266]},
    'CM054456.2': {'C40280': [237854, 102480], 'C40670': [151808, 34423]},
    'CM068905.1': {'C40280': [440552, 137673], 'C40670': [772928, 29009]},
    'CM068906.1': {'C40280': [249136, 112034], 'C40670': [178459, 42476]},
}

def paths(chrom):
    ps={}
    for d in MEAN:
        for t in STAGES:
            if t=='final':
                x=JOBS/f'phase_final_{d}/outputs/products/nuclear/candidate.vcf.gz'
                ext='.csi'
            else:
                x=JOBS/f'call_{d}_{chrom}/outputs/work/{d}.{chrom}.{t}.vcf.gz'
                ext='.tbi'
            ps[d+'_'+t]=x
            ps[d+'_'+t+'_idx']=Path(str(x)+ext)
    return ps

BINS={
    'DP':((10,20,40,60,80,100,120,160,240),('0-9','10-19','20-39','40-59','60-79','80-99','100-119','120-159','160-239','240+','NA')),
    'GQ':((1,5,10,20,30,50,80),('0','1-4','5-9','10-19','20-29','30-49','50-79','80+','NA')),
    'DP_relative':((.25,.5,.75,1,1.25,1.5,2,3),('<0.25','0.25-0.5','0.5-0.75','0.75-1','1-1.25','1.25-1.5','1.5-2','2-3','3+','NA'))
}
def bucket(k,n):
    bounds,labels=BINS[k]
    return labels[-1 if n is None else bisect_right(bounds,n)]

def _tsv(p, rows):
    if not rows: return
    with p.open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t',lineterminator='\n')
        w.writeheader()
        w.writerows(rows)

def _records(chrom,d,t,paths,sections):
    import pysam
    k=d+'_'+t
    bins=defaultdict(lambda:[0,0,0])
    count=dict.fromkeys(('records','missing_gt','pass_called','high_dp','missing_gt_high_dp',
                         'no_dp','missing_gt_no_dp','no_gq','missing_gt_no_gq','missing_gt_pass',
                         'missing_gt_gq_zero','dp_twice_mean','missing_gt_twice_mean'),0)
    mean=MEAN[d]
    with pysam.VariantFile(str(paths[k]),index_filename=str(paths[k+'_idx'])) as stream:
        if list(stream.header.samples)!=[d]:
            raise ValueError(f'{t} sample differs from {d}')
        labels={x:stream.header.filters[x].description or '' for x in stream.header.filters}
        for rec in stream.fetch(chrom):
            if rec.contig!=chrom: raise ValueError('Unexpected contig')
            s=rec.samples[d]
            gt=s.get('GT') or ()
            missing=not gt or None in gt
            filt=';'.join(sorted(rec.filter.keys())) or '.'
            passed=filt=='PASS'
            dp,gq=s.get('DP'),s.get('GQ')
            if dp is not None and dp<0: dp=None
            if gq is not None and gq<0: gq=None
            count['records']+=1
            if dp is None:
                count['no_dp']+=1
                count['missing_gt_no_dp']+=missing
            else:
                if dp>=160:
                    count['high_dp']+=1
                    count['missing_gt_high_dp']+=missing
                if dp>=mean*2:
                    count['dp_twice_mean']+=1
                    count['missing_gt_twice_mean']+=missing
            if gq is None:
                count['no_gq']+=1
                count['missing_gt_no_gq']+=missing
            if missing:
                count['missing_gt']+=1
                count['missing_gt_pass']+=passed
                count['missing_gt_gq_zero']+=(gq==0)
            elif passed:
                count['pass_called']+=1
            for key in (('FILTER',filt),('DP',bucket('DP',dp)),('GQ',bucket('GQ',gq)),
                        ('DP_relative',bucket('DP_relative',None if dp is None else dp/mean))):
                b=bins[key]; b[0]+=1; b[1]+=missing; b[2]+=(passed and not missing)
            if t!='raw':
                yield (rec.pos,rec.alleles),missing,tuple(sorted(-1 if a is None else a for a in gt)),filt,dp,gq
    if not count['records']: raise ValueError(f'No records returned for {d} {t} {chrom}')
    sections[t]={**count,'filter_labels':labels,'bins':[[k,v,*b] for (k,v),b in sorted(bins.items())]}

def _rows(d,c,t,z):
    return dict(donor=d,chrom=c,stage=t,**{k:v for k,v in z.items() if isinstance(v,int)})

def _bins(d,c,t,z):
    return [dict(donor=d,chrom=c,stage=t,field=key,band=band,records=n,missing_gt=m,pass_called=a,
                 other_called=n-m-a,missing_pct=round(100*m/n,5)) for key,band,n,m,a in z['bins']]

def run(chrom,out):
    ps=paths(chrom)
    result={'chrom':chrom,'donors':{}}
    rows=[]; bands=[]
    for d in MEAN:
        stages={}
        for _ in _records(chrom,d,'raw',ps,stages): pass
        checks=dict.fromkeys(('aligned','unaligned','newly_missing','newly_called','gt_different',
                              'filter_different','dp_different','gq_different'),0)
        for a,b in zip_longest(*(_records(chrom,d,t,ps,stages) for t in ('normalized','final'))):
            if a is None or b is None or a[0]!=b[0]:
                checks['unaligned']+=1
                continue
            checks['aligned']+=1
            checks['newly_missing']+=(not a[1] and b[1])
            checks['newly_called']+=(a[1] and not b[1])
            for i,field in enumerate(('gt','filter','dp','gq'),2):
                checks[field+'_different']+=(a[i]!=b[i])
        expected=EXPECTED[chrom][d]
        for t,s in stages.items():
            rows.append(_rows(d,chrom,t,s)); bands.extend(_bins(d,chrom,t,s))
            checks[t+'_baseline_mismatch']=int([s['records'],s['missing_gt']]!=expected)
        result['donors'][d]=dict(stages=stages,checks=checks,expected=expected)
    _tsv(out/'trace_counts.tsv',rows); _tsv(out/'trace_bins.tsv',bands)
    return result

def _pct(m,n):
    return f'{100*m/n:.2f}%' if n else 'NA'

def render(units,dest):
    if not units: return
    counts=defaultdict(Counter)
    checks=defaultdict(Counter)
    bins=defaultdict(lambda:defaultdict(lambda:[0,0,0]))
    definitions=set()
    details=[]; lines=[]; summaries=[]
    for chrom,(_,data) in sorted(units.items()):
        for d,z in data['donors'].items():
            if z['expected']!=EXPECTED[chrom][d]:
                raise ValueError('Different reference totals')
            checks[d].update(z['checks'])
            details.append(dict(donor=d,chrom=chrom,expected_records=z['expected'][0],expected_missing_gt=z['expected'][1],**z['checks']))
            for t,v in z['stages'].items():
                counts[d,t].update({k:x for k,x in v.items() if isinstance(x,int)})
                for k,label in v['filter_labels'].items():
                    definitions.add((d,t,k,label))
                for key,band,n,m,a in v['bins']:
                    b=bins[d,t][key,band]; b[0]+=n; b[1]+=m; b[2]+=a
    _tsv(dest/'stage_checks.tsv',details)
    _tsv(dest/'filter_definitions.tsv',[dict(donor=d,stage=t,filter_id=k,header_description=l) for d,t,k,l in sorted(definitions)])
    totals=[]; hist=[]
    lines.extend(['# Genotype completeness from DeepVariant to the final phased file','',
        f'{len(units)}/23 autosomes assessed in both donors. All percentages use emitted VCF records, excluding reference-confidence blocks. Each donor has a different set of candidate sites.','',
        '| Donor | Stage | Records | Missing GT | Missing % | Called PASS | Missing GT with GQ 0 |',
        '|---|---|---:|---:|---:|---:|---:|'])
    for d in MEAN:
        for t in STAGES:
            n=counts[d,t]; m=n['missing_gt']
            totals.append(_rows(d,'combined',t,n))
            hist.extend(_bins(d,'combined',t,dict(bins=[[k,v,*b] for (k,v),b in sorted(bins[d,t].items())])))
            lines.append(f"| {d} | {t} | {n['records']:,} | {m:,} | {_pct(m,n['records'])} | {n['pass_called']:,} | {n['missing_gt_gq_zero']:,} |")
        ck=checks[d]
        raw=counts[d,'raw']
        masks=sorted(((b[1],band) for (k,band),b in bins[d,'raw'].items() if k=='FILTER' and b[1]),reverse=True)
        dp=raw['dp_twice_mean']; high=raw['missing_gt_twice_mean']
        other=raw['records']-raw['no_dp']-dp; om=raw['missing_gt']-raw['missing_gt_no_dp']-high
        summaries.extend(['',f'## {d}','',
            f"Raw, normalized and final files differed from the recorded production totals in {ck['raw_baseline_mismatch']}, {ck['normalized_baseline_mismatch']} and {ck['final_baseline_mismatch']} autosomes respectively. Each comparison checks the emitted count and number of missing genotypes.",
            f"Of {ck['aligned']:,} normalized and final records matched in order by position and alleles, {ck['newly_missing']:,} became missing, {ck['newly_called']:,} became called and {ck['gt_different']:,} differed in unordered genotype including missing alleles. {ck['unaligned']:,} records could not be paired.",
            '',f"Raw missing genotypes by FILTER combination include "+(', '.join(f'{k} ({n:,})' for n,k in masks[:6]) or 'no records')+'.',
            '',f"At least twice the donor mean depth ({MEAN[d]:.2f}×) accounted for {high:,} of {raw['missing_gt']:,} no-calls ({_pct(high,raw['missing_gt'])}). The no-call rate was {_pct(high,dp)} among {dp:,} such records and {_pct(om,other)} among {other:,} lower-depth records. {raw['missing_gt_no_dp']:,} no-calls lacked DP and {raw['missing_gt_no_gq']:,} lacked GQ."])
    _tsv(dest/'stage_totals.tsv',totals); _tsv(dest/'depth_quality_filters.tsv',hist)
    lines.extend(summaries+['','## Interpretation','',
        'GT missing includes any missing allele. Called PASS includes nonmissing genotypes of any variant type and zygosity that pass FILTER. Phase eligibility requires further checks.',
        'Depth and genotype quality use sample FORMAT values. DP_relative divides DP by each donor’s archived mean autosomal depth. Fractional bands include the lower bound and exclude the upper bound. Depth bands are descriptive. Enrichment alone cannot prove a depth filter, sample mix-up or copy-number change.',
        'Raw and normalized positions can shift during allele normalization, so only their aggregate counts are compared. Equal counts do not prove site-level identity. The normalized-to-final comparison ignores phase orientation. Review any nonzero unaligned counts before interpreting matched results.',
        'The depth, quality and FILTER tables describe the same records from different perspectives. Sum within a single field and stage. See filter_definitions.tsv for header descriptions.'])
    (dest/'Genotype_trace.md').write_text('\n'.join(lines)+'\n')
    _figure(bins,len(units),dest)

def _figure(bins,n,dest):
    import matplotlib as mpl
    mpl.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.ticker import PercentFormatter
    import numpy as np
    ink='#2B2D42'; muted='#525C72'
    with mpl.rc_context({'font.family':'DejaVu Sans','text.color':ink,'axes.labelcolor':ink,
                         'xtick.color':ink,'ytick.color':ink,'pdf.fonttype':42,'axes.spines.top':False,
                         'axes.spines.right':False,'axes.spines.left':False,'axes.spines.bottom':False}):
        fig,axs=plt.subplots(2,3,figsize=(14,8))
        fig.subplots_adjust(left=.08,right=.98,bottom=.23,top=.76,hspace=.36,wspace=.22)
        fig.text(.042,.946,'CELLBOUNCER    /    DONOR WGS     •     CHIMPANZEE CALLER AUDIT',color='#2E86AB',weight='bold')
        fig.text(.97,.946,f'{n}/23 AUTOSOMES',ha='right',weight='bold',color=muted)
        fig.text(.042,.866,'Where do missing genotypes occur in the raw calls?',size=21,weight='bold')
        fig.text(.042,.82,'Top row shows the no-call rate within each band. Bottom row shows how much each band contributes to all missing genotypes.',size=11,color=muted)
        for col,(key,title) in enumerate(zip(BINS,('Sample depth','Genotype quality','Depth / donor mean'))):
            labels=BINS[key][1]
            x=np.arange(len(labels))
            for i,(d,color) in enumerate(zip(MEAN,('#CE581E','#2E86AB'))):
                m=[bins[d,'raw'].get((key,k),[0,0,0]) for k in labels]
                den=sum(v[1] for v in m)
                for r,ax in enumerate(axs[:,col]):
                    vals=[v[1]/(den if r else v[0]) if (den if r else v[0]) else np.nan for v in m]
                    if r: ax.bar(x+(i-.5)*.38,vals,width=.36,color=color)
                    else:
                        ax.scatter(x+(i-.5)*.2,vals,color=color,s=31,marker='os'[i],label=d)
                        ax.set_title(title,weight='bold',fontsize=12,pad=12)
            for r,ax in enumerate(axs[:,col]):
                ax.set_xticks(x)
                ax.set_xticklabels(labels if r else ['']*len(labels),rotation=48,ha='right',fontsize=9)
                ax.set_ylim(-.04,1.04); ax.set_xlim(-.6,len(x)-.4)
                ax.set_yticks([0,.25,.5,.75,1]); ax.yaxis.set_major_formatter(PercentFormatter(1,decimals=0))
                ax.tick_params(length=0,labelsize=9)
                ax.set_axisbelow(True); ax.grid(axis='y',color='#DCE2EA',lw=.8)
        axs[0,0].set_ylabel('Missing within band',weight='bold'); axs[1,0].set_ylabel('Share of no-calls',weight='bold')
        fig.legend(*axs[0,0].get_legend_handles_labels(),ncol=2,loc='upper right',bbox_to_anchor=(.985,.91),frameon=False)
        fig.text(.042,.08,'NA denotes an absent FORMAT value. Blank dots indicate no records. Donor means are 77.86× for C40280 and 30.49× for C40670.',color=muted)
        fig.text(.042,.043,'Each donor contributes its own emitted records. The depth bands describe associations and cannot establish why the caller withheld a genotype.',color=muted)
        fig.savefig(dest/'Caller_depth_and_quality.pdf'); plt.close(fig)
