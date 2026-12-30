"""Population-only comparison, with frozen read pairs."""
import csv
import numpy as np
import matplotlib as mpl
mpl.use('Agg')
from matplotlib import pyplot as plt

def perc(n,d):
    return f'{100*n/d:.3f}%' if d else 'NA'

def render(units,dest):
    rows=[z for c,(p,z) in sorted(units.items())]
    cols=list(rows[0])
    t={k:sum(v[k] for v in rows) for k in cols if k!='chrom'}
    for v in [*rows,t]:
        assert v['shared']+v['west_only']==v['west_scored']<=v['read_edges']
        assert v['shared']+v['plus_only']==v['plus_scored']<=v['read_edges']
        assert v['plus_phased']-v['west_phased']==v['gained']-v['lost']
        assert v['plus_discordant_shared']-v['west_discordant_shared']==v['shared_new_discordant']-v['shared_resolved']
    with (dest/'C40280_Kevin.tsv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=cols,delimiter='\t',lineterminator='\n')
        w.writeheader()
        w.writerows([*rows,dict(chrom='All_available',**t)])
    n=len(rows)
    title=f'{n} OF 23 AUTOSOMES'
    scope=title if n==23 else 'PARTIAL    /    '+title
    q=t['shared']
    gain=t['gained']-t['lost']
    diff=t['shared_new_discordant']-t['shared_resolved']
    a=perc(t['west_discordant_shared'],q)
    b=perc(t['plus_discordant_shared'],q)
    note=f"""# C40280 and the Western panel with Kevin

{n} of 23 autosomes measured. This is a sensitivity analysis of population phase only. All original donor files are unchanged.

| Metric | Western 15 | Western 15 plus Kevin |
|---|---:|---:|
| Eligible heterozygotes | {t['eligible']:,} | {t['eligible']:,} |
| Phased by this panel | {t['west_phased']:,} | {t['plus_phased']:,} |
| Fraction phased | {perc(t['west_phased'],t['eligible'])} | {perc(t['plus_phased'],t['eligible'])} |
| Read pairs scorable by the panel out of {t['read_edges']:,} | {t['west_scored']:,} | {t['plus_scored']:,} |
| Disagreements among {q:,} shared pairs | {t['west_discordant_shared']:,} ({a}) | {t['plus_discordant_shared']:,} ({b}) |
| Disagreements on pairs scored only by this panel | {t['west_only_discordant']:,} of {t['west_only']:,} | {t['plus_only_discordant']:,} of {t['plus_only']:,} |

The added panel phased {t['gained']:,} previously unphased sites and lost {t['lost']:,} previously phased sites. On the shared pairs, {t['shared_resolved']:,} disagreements were resolved and {t['shared_new_discordant']:,} were introduced. Review both directions and chromosome consistency. A larger number of phased sites alone cannot establish a gain in accuracy.

Each pair links consecutive heterozygotes in one read-only phase set. A panel scores it only if both sites have a phase assignment in one panel block. Swapping both haplotypes preserves agreement. The read-based result uses the same donor sequencing, so a disagreement is internal evidence. Neither result is an independent assembly. This comparison does not assign missing genotypes, infer kinship, or recalculate Abby’s final combined phase.
"""
    (dest/'C40280_Kevin.md').write_text(note)
    ink='#2B2D42'; sub='#525C72'; blue='#2E86AB'; orange='#CE581E'
    with mpl.rc_context({'font.family':'DejaVu Sans','pdf.fonttype':42,'text.color':ink,'axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False,'axes.edgecolor':sub,'xtick.color':sub,'ytick.color':ink}):
        f=plt.figure(figsize=(14,9))
        tx=lambda x,y,s,size=10,c=ink,w='normal',ha='left':f.text(x,y,s,fontsize=size,color=c,weight=w,ha=ha)
        tx(.04,.95,'CELLBOUNCER    /    C40280     •     POPULATION PHASING',10,blue,'bold')
        tx(.96,.95,scope,10,sub,'bold','right')
        tx(.04,.894,'Does adding Kevin change agreement with read-backed phase?',20,ink,'bold')
        tx(.04,.85,f"Population phase changed by {gain:+,} sites out of {t['eligible']:,} eligible. Shared-pair disagreement changed from {a} to {b} ({q:,} pairs).",11,sub)
        for j,(start,width,heading,pos,neg) in enumerate([(.153,.30,'Phased sites','gained','lost'),(.54,.25,'Disagreements on shared pairs','shared_new_discordant','shared_resolved')]):
            ax=f.add_axes([start,.164,width,.565])
            tx(start,.78,heading,12,ink,'bold')
            tx(start,.746,'Lost' if not j else 'Resolved',10,blue,'bold')
            tx(start+width,.746,'Gained' if not j else 'Introduced',10,orange,'bold','right')
            values=np.array([v[pos]-v[neg] for v in rows])
            y=np.arange(n)
            lim=max(1,max(abs(values))*1.12)
            ax.barh(y,values,height=.56,color=[blue if v<0 else orange for v in values])
            ax.axvline(0,color=sub,lw=.8)
            ax.set_yticks(y,[r['chrom'] for r in rows] if not j else ['']*n,fontsize=9)
            ax.tick_params(axis='y',length=0,pad=9)
            ax.set_xlim(-lim,lim)
            ax.set_ylim(n-.5,-.5)
            ax.xaxis.set_major_locator(mpl.ticker.MaxNLocator(nbins=5,integer=True))
            ax.grid(axis='x',c='#CED5DC',lw=.45)
            ax.set_axisbelow(True)
            ax.tick_params(axis='x',labelsize=9)
            if j:
                tx(.954,.746,'Shared pairs',10,sub,'bold','right')
                for i,r in enumerate(rows):
                    ax.text(1.65,i,f"{r['shared']:,}" if r['shared'] else 'NA',transform=ax.get_yaxis_transform(),ha='right',va='center',fontsize=9)
        tx(.04,.075,'Bars show net counts after adding Kevin. Fewer disagreements on the same pairs favor the expanded panel.',11,ink,'bold')
        tx(.04,.041,'Adjacent heterozygotes within a read-only phase set provide an internal check. The final combined donor phase remains unchanged.',10,sub)
        f.savefig(dest/'C40280_Kevin.pdf')
        plt.close(f)
