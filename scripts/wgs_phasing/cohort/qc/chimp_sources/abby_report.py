"""C40280. Summarize all observed autosomes without weighting a tiny chromosome as a large one."""
from collections import Counter, defaultdict
import csv
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.backends.backend_pdf import PdfPages

INK='#2B2D42'
SUB='#525C72'
BLUE='#2E86AB'
TEAL='#218476'
ORANGE='#CE581E'
GRAY='#CED5DC'
SRC=['WGS_18','SCM-4','SRR20006656','SRR20006662']
LAB=['WGS_18','SCM-4','SRR20006656','SRR20006662']
DEP=['0-9','10-39','40-119','120-159','160+','NA']
STR=['panel','het','unphased','missing']
def pct(a,b,d=2):
    return f'{100*a/b:.{d}f}%' if b else 'NA'
def table(dest,name,rows):
    if not rows: return
    with (dest/(name+'.tsv')).open('w', newline='') as f:
        w=csv.DictWriter(f,fieldnames=rows[0],delimiter='\t',lineterminator='\n')
        w.writeheader()
        w.writerows(rows)
def aggregate(data,field,keys):
    counts=defaultdict(Counter)
    for z in data:
        for r in z.get(field,[]):
            counts[tuple(r[k] for k in keys)].update({k:v for k,v in r.items() if k not in keys and isinstance(v,(int,float))})
    return [dict(zip(keys,t),**v) for t,v in sorted(counts.items())]
def box(fig,x,y,w,h):
    return fig.add_axes([x/1008,1-(y+h)/648,w/1008,h/648])
def text(fig,x,y,s,n=10,c=INK,b=False,a='left'):
    return fig.text(x/1008,1-y/648,s,va='center',ha=a,color=c,fontsize=n,weight='bold' if b else 'normal')
def rule(fig,x,y,z=966):
    fig.add_artist(Line2D([x/1008,z/1008],[1-y/648]*2,transform=fig.transFigure,color=GRAY,lw=.65))
def page(k,n,title,subtitle):
    f=plt.figure(figsize=(14,9),facecolor='white')
    text(f,42,24,'CELLBOUNCER   /   C40280    •    WGS SOURCE REVIEW',9.7,BLUE,True)
    text(f,966,24,f'{"PARTIAL    /    " if n!=23 else ""}{n} OF 23 AUTOSOMES    /    {k} OF 4',9.7,SUB if n==23 else ORANGE,True,'right')
    text(f,42,57,title,20,INK,True)
    text(f,42,84,subtitle,11,SUB)
    rule(f,42,104)
    return f
def end(pdf,f,line1,line2,line3):
    rule(f,42,566)
    text(f,42,585,line1,10.6,INK,True)
    text(f,42,605,line2,10,SUB)
    text(f,42,627,line3,9,SUB)
    pdf.savefig(f)
    plt.close(f)
def render(units,dest):
    if not units: return
    data=[v[1] for _,v in sorted(units.items())]
    v=sum((Counter(q['vcf']) for q in data),Counter())
    anchored=aggregate(data,'anchored',['stratum','anchor','query'])
    for r in anchored:
        r['conflicting_pct']=pct(r['conflicting_fragments'],r['query_fragments'],4)
    table(dest,'anchored_read_conflicts',anchored)
    pairs=aggregate(data,'pairs',['stratum','left','right'])
    src=aggregate(data,'sources',['stratum','source'])
    bins=aggregate(data,'bins',['gt','filter','depth','ad','kind'])
    sampled=aggregate(data,'bam_depth',['stratum','depth'])
    hist=aggregate(data,'balance_bins',['stratum','source','bin_lo','bin_hi'])
    for row in pairs:
        row['discordance_pct']=pct(row['discordant'],row['callable'],4)
        row['opposite_hom_pct']=pct(row['opposite_hom'],row['callable'],4)
    for row in src:
        row['alt_fraction_pct']=pct(row['alt'],row['alt']+row['ref'],4)
    table(dest,'pair_counts_by_chromosome',[dict(chrom=q['chrom'],**row) for q in data for row in q['pairs']])
    table(dest,'source_counts_by_chromosome',[dict(chrom=q['chrom'],**row) for q in data for row in q['sources']])
    table(dest,'pair_counts',pairs)
    table(dest,'source_counts',src)
    table(dest,'vcf_strata',bins)
    table(dest,'allele_balance',hist)
    table(dest,'chromosome_counts',[dict(chrom=q['chrom'],**q['vcf']) for q in data])
    depth=Counter()
    filters=Counter()
    for r in bins:
        for tab,key in [(depth,r['depth']),(filters,r['filter'])]:
            tab[key,'all']+=r['records']
            tab[key,r['gt']]+=r['records']
    if sum(r['records'] for r in bins)!=v['records'] or sum(r['records'] for r in bins if r['gt']=='missing')!=v['missing_gt']:
        raise ValueError('C40280 record totals disagree with GT counts')
    def tabrows(cnt,keys,label):
        return [{label:k,'records':cnt[k,'all'],'missing':cnt[k,'missing'],'pct_missing':pct(cnt[k,'missing'],cnt[k,'all'],4),
                 'pct_of_all_missing':pct(cnt[k,'missing'],v['missing_gt'],4),'phased':cnt[k,'phased'],'unphased':cnt[k,'unphased']} for k in keys]
    tags=sorted({r['filter'] for r in bins},key=lambda k:(-filters[k,'missing'],-filters[k,'all'],k))
    table(dest,'depth_summary',tabrows(depth,DEP,'depth'))
    table(dest,'filter_summary',tabrows(filters,tags,'filter'))
    missing=v['missing_gt']
    high=depth['160+','missing']
    ns=len(data)
    fp=[r for r in pairs if r['stratum']=='panel']
    fp.sort(key=lambda r:(SRC.index(r['left']),SRC.index(r['right'])))
    marks=sum(q['strata']['panel'] for q in data)
    with mpl.rc_context({'font.family':'DejaVu Sans','font.size':10,'text.color':INK,'axes.labelcolor':INK,
                        'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':INK,
                        'xtick.color':INK,'ytick.color':INK,'pdf.fonttype':42}),PdfPages(dest/'C40280_Source_Review.pdf',metadata={'Title':'C40280 | Source concordance and missing genotypes'}) as pdf:
        # Panel-selected markers. Each pair has a distinct denominator of joint calls.
        f=page(1,ns,'Do all four sequencing sources agree on Abby’s genotypes?',
               f'{marks:,} panel markers selected independently of the pooled genotype. Each pair uses only the sites callable in both sources.')
        text(f,42,129,'A    Fingerprint concordance',13,INK,True)
        for x,name in zip([42,236,475,600,725,850,966],['Source A','Source B','Joint calls','Concordant','Discordant','Discordance','Opposite hom.']):
            text(f,x,158,name,10,SUB,True,'left' if x<400 else 'right')
        for i,r in enumerate(fp):
            y=186+25*i
            for j,(x,s) in enumerate(zip([42,236,475,600,725,850,966],[r['left'],r['right'],f"{r['callable']:,}",f"{r['concordant']:,}",f"{r['discordant']:,}",pct(r['discordant'],r['callable'],3),f"{r['opposite_hom']:,}"])):
                text(f,x,y,s,11.3,BLUE if j==5 else INK,j==5,'left' if j<2 else 'right')
        if not fp:text(f,42,209,'No panel marker data available.',11,ORANGE)
        rule(f,42,330)
        text(f,42,356,'B    How often can each source support a call?',13,INK,True)
        text(f,42,378,'At each panel SNP, fewer than 8 or more than 60 REF + ALT fragments preclude a source call. An ambiguous result also counts as uncalled.',10.2,SUB)
        for x,name in zip([42,260,360,480,600,720,840,966],['Source','Sites','Called','Low depth','High depth','Ambiguous','Call rate','Other bases¹']):
            text(f,x,409,name,10,SUB,True,'left' if x==42 else 'right')
        for i,s in enumerate(SRC):
            r=next((t for t in src if t['stratum']=='panel' and t['source']==s),Counter())
            vals=[s]+[f"{r[k]:,}" for k in ['sites','callable','low_depth','high_depth','ambiguous']]+[pct(r['callable'],r['sites']),pct(r['other'],r['ref']+r['alt']+r['other'])]
            for j,(x,val) in enumerate(zip([42,260,360,480,600,720,840,966],vals)):
                text(f,x,436+i*26,val,11.3,BLUE if j==6 else INK,j==6,'left' if j==0 else 'right')
        text(f,42,545,'¹ Other bases are observations that match neither allele, divided by all retained base observations at these markers.',9.5,SUB)
        end(pdf,f,'Look for a source with repeated disagreement against all three others, especially opposite homozygotes.',
            'Opposite homozygotes are a subset of discordant calls. Differences in sequencing depth and mapping can also cause discordance.',
            'WGS_18 pools four lanes. SCM-4 is the Wray dataset. SRR20006656 and SRR20006662 are the public C40280 and NS05083 datasets.')
        # Histogram shapes at the same sampled positions help reveal opposing biases masked by pooled means.
        f=page(2,ns,'Does allele balance change by source or phase status?',
               'Each plot shows ALT fractions at sampled biallelic SNVs with at least eight REF + ALT fragments from that source. Scales are shared.')
        histmax=0
        for z in SRC:
            for g in STR[1:]:
                vv=[q['sites'] for q in hist if q['source']==z and q['stratum']==g]
                if sum(vv):histmax=max(histmax,100*max(vv)/sum(vv))
        ymax=next(y for y in (20,40,60,80,100) if y>=histmax)
        for i,(s,l) in enumerate(zip(SRC,LAB)):
            top=166+i*96
            text(f,42,top+29,l,10.6,INK,True)
            for j,(key,label) in enumerate(zip(['het','unphased','missing'],['Phased heterozygotes','Unphased heterozygotes','Missing genotype'])):
                x=181+274*j
                if not i:text(f,x+114,125,label,11.4,INK,True,'center')
                ax=box(f,x,top,226,60)
                vals=[r for r in hist if r['stratum']==key and r['source']==s]
                total=sum(r['sites'] for r in vals)
                h=100*sum(r['sites'] for r in vals if r['bin_hi']<=.200001 or r['bin_lo']>=.799999)/total if total else None
                text(f,x,top-11,f'{total:,} sites',9,SUB)
                text(f,x+226,top-11,'Tails  '+(f'{h:.1f}%' if total else 'NA'),9,ORANGE,True,'right')
                if total:
                    for r in vals:
                        lo=r['bin_lo']
                        ax.bar(lo,100*r['sites']/total,width=.05,align='edge',facecolor=ORANGE if lo<.199999 or lo>=.799999 else BLUE,edgecolor=INK,lw=.35)
                else:
                    ax.text(.5,.5,'No qualifying sites',transform=ax.transAxes,ha='center',color=SUB,fontsize=9)
                ax.axvline(.5,color=INK,ls=(0,(3,2)),lw=.8)
                ax.set(xlim=(0,1),ylim=(0,ymax),xticks=[0,.25,.5,.75,1],yticks=[0,ymax//2,ymax])
                ax.tick_params(labelsize=8.2,labelbottom=i==3,labelleft=j==0,length=2.5,pad=2)
                if j==0:ax.set_yticklabels(['0',str(ymax//2),f'{ymax}%'])
                if i==3:ax.set_xticklabels(['0','.25','.5','.75','1'])
        text(f,566,548,'ALT fragments / (REF + ALT fragments)',10.3,INK,True,'center')
        end(pdf,f,'Orange bins show sites with ALT fractions below 0.20 or at least 0.80. The dashed line marks equal allele support.',
            'Bar heights are percentages of qualifying sites in each plot. Missing genotypes can include homozygotes, so their tails may be larger.',
            'Each column uses up to one site per 200 kb window. Sites may differ across sources after depth filtering. Sampling noise widens distributions at low depth.')
        # Full donor VCF counts for screening. Explicitly separate missing GT and unresolved phase.
        f=page(3,ns,'Are missing genotypes concentrated at unusually high depth?',
              f"{missing:,} of {v['records']:,} input variant records ({pct(missing,v['records'])}) have a missing GT. The count of eligible unphased calls is {v['unphased']:,}.")
        text(f,42,129,'A    Missing GT by VCF depth',12.8,INK,True)
        text(f,525,129,'B    Share of all missing records',12.8,INK,True)
        text(f,42,151,'Denominator is all records in each depth group.',10.3,SUB)
        text(f,525,151,'Denominator is all missing GT records across depths.',10.3,SUB)
        for j,x in enumerate([102,585]):
            ax=box(f,x,172,263,141)
            for i,k in enumerate(DEP):
                den=missing if j else depth[k,'all']
                n=depth[k,'missing']
                if den:
                    ax.barh(i,n*100/den,height=.62,facecolor=ORANGE if k=='160+' else BLUE,edgecolor=INK,lw=.55)
                ax.text(104,i,pct(n,den,1),ha='left',va='center',color=INK,fontsize=9)
                ax.text(144,i,f'{n if j else den:,}',ha='right',va='center',color=SUB,fontsize=9)
            ax.set_xlim(0,100)
            ax.set_ylim(5.5,-.5)
            ax.set_yticks(range(6),[s+'×' if s!='NA' else 'No DP' for s in DEP])
            ax.set_xticks([0,25,50,75,100],['0','25','50','75','100%'])
            ax.tick_params(labelsize=9)
            text(f,x+379,167,'Missing' if j else 'Total',8.5,SUB,True,'right')
        text(f,42,358,'C    Which FILTER labels account for missing genotypes?',12.3,INK,True)
        def cols(y,vals,header=False):
            for i,(x,t) in enumerate(zip([42,485,621,786,966],vals)):
                text(f,x,y,t,9.6 if header else 10.4,SUB if header else INK,header,'left' if i==0 else 'right')
        cols(382,['VCF FILTER','All records','Missing GT','Missing within label','Share of all missing'],True)
        groups=[[k] for k in tags] if len(tags)<=7 else [[k] for k in tags[:6]]+[tags[6:]]
        for i,g in enumerate(groups):
            den=sum(filters[k,'all'] for k in g)
            n=sum(filters[k,'missing'] for k in g)
            tag=(g[0] if len(g[0])<=46 else g[0][:45]+'…') if len(g)==1 else f'{len(g)} other FILTER combinations'
            cols(404+i*21,[tag,f'{den:,}',f'{n:,}',pct(n,den),pct(n,missing)])
        end(pdf,f,f"Among records with missing GT, the count at ≥160× is {high:,} ({pct(high,missing)}). Depth is unavailable for {depth['NA','missing']:,}.",
            'The 160× screen is about twice Abby’s mean depth. A high missing rate at that depth alone cannot establish a caller cutoff.',
            'The bars count all autosomal variant records before eligibility filtering. Missing GT and a failed FILTER can coexist. The tables retain the exact FILTER combinations.')
        # Depth directly from filtered reads is a cross-check when a VCF has sparse FORMAT/DP.
        f=page(4,ns,'What depth do the aligned fragments support?',
               'This check counts retained fragments in the BAM, including bases that match neither allele. It works even where VCF depth is unavailable.')
        totals=Counter()
        counts=Counter()
        for row in sampled:
            g,k=row['stratum'],row['depth']
            counts[g,k]+=row['sites']
            if k!='capped':totals[g]+=row['sites']
        labels=['Panel markers','Phased heterozygotes','Unphased heterozygotes','Missing genotype']
        text(f,42,131,'A    Pooled depth at sampled SNPs',12.8,INK,True)
        text(f,966,131,'Percent of uncapped sites in each row',10.3,SUB,False,'right')
        for i,(k,l) in enumerate(zip(STR,labels)):
            y=185+i*43
            text(f,42,y,l,10.6,INK,True)
            text(f,253,y,f'{totals[k]:,}',10.5,SUB,False,'right')
            if i==0:
                text(f,253,158,'Sites',9.7,SUB,True,'right')
                text(f,966,158,'Capped',9.7,SUB,True,'right')
            text(f,966,y,f"{counts[k,'capped']:,}",10.5,SUB,False,'right')
            for j,d in enumerate(DEP[:-1]):
                x=282+j*122
                if i==0:text(f,x+50,158,d+'×',10.2,INK,True,'center')
                h=counts[k,d]
                text(f,x+50,y-3,pct(h,totals[k],1),10.5,INK,False,'center')
                if totals[k]:
                    for length,c in [(100,GRAY),(100*h/totals[k],ORANGE if j==4 else BLUE)]:
                        if length:f.add_artist(Line2D([x/1008,(x+length)/1008],[1-(y+9)/648]*2,transform=f.transFigure,color=c,lw=4,solid_capstyle='butt'))
        text(f,42,348,'Gray tracks represent 100% of a row. The orange segments show the ≥160× screen. Sites hitting the pileup limit of 4,000 reads are excluded.',9.7,SUB)
        rule(f,42,367)
        text(f,42,392,'B    Mean retained fragments per sampled SNP',12.8,INK,True)
        text(f,966,392,'Same sampled SNPs across all four sources within each row',10.3,SUB,False,'right')
        for j,t in enumerate(SRC+['Pooled']):
            text(f,396+j*141,420,t,9.9,SUB,True,'right')
        for i,(k,l) in enumerate(zip(STR,labels)):
            y=445+i*29
            text(f,42,y,l,10.8,INK,True)
            numbers=[]
            for z in SRC:
                numbers.append(sum(r['ref']+r['alt']+r['other'] for r in src if r['stratum']==k and r['source']==z))
            for j,n in enumerate(numbers+[sum(numbers)]):
                text(f,396+j*141,y,f'{n/totals[k]:.2f}' if totals[k] else 'NA',10.7,BLUE if j==4 else INK,j==4,'right')
        end(pdf,f,'Compare missing sites with phased and unphased sites. A depth difference suggests where to inspect the caller and mapping filters.',
            'Each category samples its own set of loci. The percentages describe sampled SNPs and cannot be extrapolated to all missing records.',
            'The screen requires base and mapping qualities ≥20. It removes duplicates and counts agreeing overlapping mates once. See the summary for the remaining filters.')
    table(dest,'sampled_bam_depth',sampled)
    lines=['# C40280 source review','',
           f'Analysis covers {ns} of 23 autosomes. The summaries below pool counts from the available chromosomes only.',
           '','## Fingerprint check','',
           f'The Western panel supplied {marks:,} SNPs sampled without selecting on Abby’s genotype. Screening requires reported calls across 15 panel donors and at least six copies of each allele. Upstream missing-to-reference filling may affect panel marker selection. The comparisons themselves use Abby’s observed fragments. Compare all six pairs. When one source differs disproportionately from the others, check its depth and opposite homozygotes before considering exclusion. No independent truth genotype is assumed.','']
    for r in fp:
        lines.append(f"- **{r['left']} vs {r['right']}** disagreed at {r['discordant']:,} of {r['callable']:,} joint calls ({r['discordance_pct']}). Opposite homozygote count was {r['opposite_hom']:,}.")
    if anchored:
        lines+=['','## Evidence at low coverage','',
            'A second screen uses every retained REF or ALT fragment in a query source at panel SNPs where WGS_18 has a confident homozygous call. Even a single read contributes. This read-weighted comparison can be influenced by high depth, mapping errors and errors in the anchor. All directions are in anchored_read_conflicts.tsv.','']
        for r in anchored:
            if r['stratum']=='panel' and r['anchor']=='WGS_18':
                lines.append(f"- **{r['query']}** had {r['conflicting_fragments']:,} conflicting REF or ALT fragments of {r['query_fragments']:,} ({r['conflicting_pct']}) across {r['covered_sites']:,} covered WGS_18 homozygous sites.")
    lines+=['','## Missing calls and sequencing depth','',
            f"{missing:,} of {v['records']:,} variant records had missing genotypes. The VCF reported at least 160× depth in {pct(high,missing)} of missing records. It omitted depth in {pct(depth['NA','missing'],missing)} of missing records.",
            f"The fraction missing was {pct(high,depth['160+','all'])} at ≥160× and {pct(depth['40-119','missing'],depth['40-119','all'])} at 40 to 119×. These are screening bands. They do not establish why a genotype was missing.",
            '','The full VCF counts and the BAM samples use different denominators. BAM counts provide a second view of high depth even when the caller omits the DP field.','']
    for key,label in [('missing','Missing genotype'),('het','Phased heterozygote'),('unphased','Unphased heterozygote')]:
        hits=sum(r['sites'] for r in sampled if r['stratum']==key and r['depth']=='160+')
        allsites=sum(r['sites'] for r in sampled if r['stratum']==key and r['depth']!='capped')
        lines.append(f'- **{label}** had {hits:,} of {allsites:,} sampled SNPs ({pct(hits,allsites)}) at ≥160× pooled fragment depth, excluding capped sites.')
    lines+=['','## How to read the tables','',
            '- `source_counts.tsv` and `pair_counts.tsv` summarize sampled SNPs. The `panel` rows form the primary fingerprint. The `het`, `unphased` and `missing` rows use pooled site selection and can introduce selection bias.',
            '- Source calls require 8 to 60 REF + ALT fragments and at most 5% other bases. Homozygous calls permit at most 5% minor allele support. Heterozygous calls require an ALT fraction of 0.25 to 0.75 and at least three fragments per allele. Low depth, excessive depth and ambiguous evidence do not contribute to joint calls.',
            '- `allele_balance.tsv` counts sites per source with at least eight REF + ALT fragments. A site can contribute to the distribution even when its genotype is indeterminate. ALT fraction bins include the lower bound and the final bin includes 1.',
            '- `sampled_bam_depth.tsv` uses observed pooled fragment support. `depth_summary.tsv`, `filter_summary.tsv` and `vcf_strata.tsv` instead count all input records using VCF fields. `chromosome_counts.tsv` preserves individual autosomes.',
            '- The analysis uses a 200 kb sampling grid within each site category. Reads require mapping and base qualities of at least 20. Overlapping mates count once when they agree and contribute no base when they disagree. Duplicate, secondary, supplementary, unmapped and QC-failed records are excluded.',
            '','No results from this diagnostic change the production calls or identify phase errors on their own.']
    (dest/'C40280_Summary.md').write_text('\n'.join(lines)+'\n')
