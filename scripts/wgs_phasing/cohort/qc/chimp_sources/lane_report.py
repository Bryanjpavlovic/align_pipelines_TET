"""Plot aggregate C40670 depth and allele balance. No sample genotypes needed."""
from pathlib import Path
import matplotlib as mpl
mpl.use('Agg')
from matplotlib import pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd
from lane import RGS, W

ink='#2B2D42'
blue='#2E86AB'
red='#B83B1E'
sub='#525C72'
teal='#007F70'
gray='#E3E6EA'
groups=['ALL',*RGS]
labels=['Pool','BP14543 / 5','BPAP08 / 5','BPAP08 / 6','BPAP08 / 7','BPAP08 / 8','RMAP07 / 3']
cmap=LinearSegmentedColormap.from_list('diff',[blue,'#FAFBFC','#D65D34'])
cmap.set_bad(gray)
style={'font.family':'DejaVu Sans','font.size':10,'axes.labelsize':10,'axes.labelweight':'bold','text.color':ink,'axes.edgecolor':ink,'xtick.color':ink,'ytick.color':ink,'axes.labelcolor':ink,'pdf.fonttype':42,'axes.spines.right':False,'axes.spines.top':False}
def txt(f,x,y,s,n=10,b=False,col=ink,a='left'):
    f.text(x/1008,1-y/648,s,ha=a,va='center',fontsize=n,color=col,weight='bold' if b else 'normal')
def axis(f,x,y,w,h):
    return f.add_axes([x/1008,1-(y+h)/648,w/1008,h/648])
def page(n,N,title,scope):
    f=plt.figure(figsize=(14,9))
    txt(f,42,24,'CELLBOUNCER    /    C40670     •     LIBRARY WGS_25',10,True,blue)
    txt(f,966,24,('PARTIAL    /    ' if n<23 else '')+f'{n} OF 23 AUTOSOMES    /    PAGE {N}',10,True,red if n<23 else sub,'right')
    txt(f,42,56,title,20,True)
    txt(f,42,82,scope,10.7,False,sub)
    for y in (98,562):
        f.add_artist(Line2D([.0417,.9583],[1-y/648]*2,linewidth=.6,color=gray,transform=f.transFigure))
    return f

def save(f,book,dest,name):
    book.savefig(f)
    f.savefig(dest/(name+'.png'),dpi=300)
    plt.close(f)

def pct(x):
    return 'NA' if pd.isna(x) else f'{x:.1%}'

def render(units,dest):
    if not units:return
    dest=Path(dest)
    dest.mkdir(parents=True,exist_ok=True)
    base=pd.read_csv(Path(__file__).with_name('baseline.tsv'),sep='\t')
    base=base.loc[base.donor=='C40670'].set_index('chrom')
    if len(base)!=23 or not set(units)<=set(base.index):
        raise ValueError('Expected the original 23 chimp autosomes')
    win=[];chrom=[];hist=[]
    for c in base.index:
        if c not in units: continue
        p,r=units[c]
        if r['chrom']!=c or r['length']!=int(base.loc[c,'length']):
            raise ValueError('Wrong chromosome or length in lane scan')
        win.append(pd.read_csv(Path(p)/r['windows_file'],sep='\t'))
        hist.append(pd.read_csv(Path(p)/r['histogram_file'],sep='\t'))
        chrom.extend(r['rows'])
    win=pd.concat(win,ignore_index=True)
    hist=pd.concat(hist,ignore_index=True)
    chrom=pd.DataFrame(chrom)
    n=len(units)
    # Compare lane and peer chromosome ratios on the same observed subset.
    lane=chrom.groupby('rg')[['aligned_bp','length']].sum()
    means=lane.aligned_bp/lane.length
    base['peer']=base.ratio/base.relative_to_peer_median
    present=base.loc[list(units)]
    norm=np.average(present.peer,weights=present.length) if n<23 else 1.
    chrom['lane_mean']=chrom.rg.map(means)
    chrom['peer_ratio']=chrom.chrom.map(base.peer)/norm
    chrom['vs_peers_pct']=100*(chrom.depth/chrom.lane_mean/chrom.peer_ratio-1) if n>1 else np.nan
    chrom['original_pooled_vs_peers_pct']=100*(chrom.chrom.map(base.relative_to_peer_median)-1)
    chrom['original_pooled_depth']=chrom.chrom.map(base.depth)
    for t in (win,chrom):
        t['fraction_skewed']=t.skewed_sites/t.het_sites.replace(0,np.nan)
        t['acgt_fraction']=t.acgt_bp/t.length
    win['included']=(win.acgt_fraction>=.95)&(win.low_mapq_fraction<=.1)&(win.length>=W*.8)
    win['gc_bin']=np.floor(100*win.gc_fraction/2)
    win['lane_expected']=win.rg.map(means)
    clean=win[win.included]
    gc_stats=clean.groupby(['rg','gc_bin']).depth_acgt.agg(['median','size'])
    gc_stats['gc_expected']=gc_stats['median'].where((gc_stats['size']>=20)&(gc_stats['median']>0))
    win=win.join(gc_stats[['gc_expected']],on=['rg','gc_bin'])
    win['gc_relative_depth']=win.depth_acgt.where(win.included)/win.gc_expected
    win['lane_relative_depth']=win.depth_acgt/win.lane_expected
    metrics=win.groupby(['chrom','rg']).gc_relative_depth.agg(['median','count','size']).rename(
        columns={'median':'median_gc_relative_depth','count':'used_windows','size':'all_windows'})
    chrom=chrom.join(metrics,on=['chrom','rg'])
    for name,t in [('chromosomes',chrom),('windows',win),('balance',hist)]:
        t.to_csv(dest/(name+'.tsv'),sep='\t',index=False,na_rep='NA')
    targets=['CM054449.2','CM054454.2','CM068906.1']
    notes=['# C40670 coverage by lane','',f'{n} of 23 autosomes measured. Displaying the five largest original depth deviations. Each range compares six sequencing lanes of one library, with the donor and the peer ratios normalized over available chromosomes.','',
           '| Autosome | Production deviation | Rescanned deviation | Lane range | Median GC-adjusted depth | Kept windows |',
           '|---|---:|---:|---:|---:|---:|']
    for c in targets+['CM054453.2','CM054452.2']:
        if c not in units: continue
        x=chrom[chrom.chrom==c]
        t=x[x.rg=='ALL'].iloc[0]
        v=x.loc[x.rg!='ALL','vs_peers_pct']
        ran=f'{v.min():+.1f}% to {v.max():+.1f}%' if n>1 else 'NA'
        res=f'{t.vs_peers_pct:+.1f}%' if n>1 else 'NA'
        gc=f'{t.median_gc_relative_depth:.3f}×' if t.used_windows else 'NA'
        notes.append(f'| {c} | {t.original_pooled_vs_peers_pct:+.1f}% | {res} | {ran} | {gc} | {t.used_windows} / {t.all_windows} |')
    notes+=['','Inspect the five chromosome plots for changes spanning adjacent windows after GC adjustment and for shifts in allele balance. A deviation isolated to one lane suggests a technical issue. Agreement across lanes can also reflect a bias shared by the library. The original peer ratios come from production coverage and use its read filters. The new scan counts aligned bases at MAPQ ≥20 with overlap correction, so values can differ. The GC comparison is internal to each lane or pool.','',
           'Read-group depth, pooled depth and heterozygote summaries for all available chromosomes are in chromosomes.tsv and windows.tsv. Shallow lanes show more sampling variation. Missing or homozygous calls cannot contribute to heterozygote balance. Low mapping quality is a proxy for mapping difficulty. Neither depth nor balance alone establishes a copy-number change.']
    (dest/'C40670_Summary.md').write_text('\n'.join(notes)+'\n')
    with mpl.rc_context(style),PdfPages(dest/'C40670.pdf') as book:
        f=page(n,1,'Do the depth changes recur across the six sequencing lanes?',
               'Each column uses that lane’s own mean depth. A value of +20 means 20% above the chromosome ratio of the other ten chimpanzees.')
        xt=['Pool','14543','08 / 5','08 / 6','08 / 7','08 / 8','07 / 3']
        v=chrom.pivot(index='chrom',columns='rg',values='vs_peers_pct').reindex(index=base.index,columns=groups)
        txt(f,42,120,'A    Chromosome depth relative to peers (%)',12,True)
        a=axis(f,130,159,371,378)
        a.imshow(v.to_numpy(),aspect='auto',cmap=cmap,vmin=-25,vmax=25,interpolation='nearest')
        a.set_xticks(range(7),xt)
        a.set_yticks(range(23),v.index)
        a.xaxis.tick_top()
        a.tick_params(axis='both',length=0,labelsize=9,pad=6)
        for l in a.get_yticklabels():
            if l.get_text() in targets:l.set_weight('bold')
        for sp in a.spines.values():sp.set_visible(False)
        for i,row in enumerate(v.to_numpy()):
            for k,x in enumerate(row):
                if np.isfinite(x):
                    a.text(k,i,f'{x:+.1f}',fontsize=9,va='center',ha='center',color='white' if abs(x)>17 else ink,weight='bold' if k==0 else 'normal')
        txt(f,536,120,'B    Pooled alternate allele fraction',12,True)
        a=axis(f,582,145,370,155)
        h=hist[hist.rg=='ALL']
        def profile(rows,color,name):
            v=rows.groupby('bin_lo').sites.sum()
            if v.sum():
                a.stairs(v.to_numpy()/v.sum()*100,np.r_[v.index,1],color=color,label=name,lw=1.8)
        profile(h[~h.chrom.isin(targets)],'#969BA7','Other autosomes')
        for c,color in zip(targets,[red,blue,teal]):
            if c in units:profile(h[h.chrom==c],color,c)
        a.set(xlim=(0,1),ylabel='Sites (%)',xlabel='Alternate reads / (reference + alternate)')
        if a.patches:a.legend(fontsize=8,frameon=False,loc='upper left')
        txt(f,536,365,'C    Sensitivity to GC and mapping quality',12,True)
        for x,label in [(536,'Chromosome'),(700,'Kept bins'),(833,'GC ratio'),(958,'Skewed sites')]:
            txt(f,x,389,label,9.4,True,sub,'left' if x==536 else 'right')
        for j,c in enumerate(targets):
            y=411+j*19
            txt(f,536,y,c,10,True)
            q=chrom[(chrom.chrom==c)&(chrom.rg=='ALL')]
            if q.empty:
                txt(f,700,y,'Missing',9.5,False,sub,'right')
                continue
            t=q.iloc[0]
            z=t.median_gc_relative_depth
            for x,val in [(700,f'{t.used_windows}/{t.all_windows}'),(833,f'{z:.2f}×' if pd.notna(z) else 'NA'),(958,pct(t.fraction_skewed))]:
                txt(f,x,y,val,10,False,ink,'right')
        txt(f,536,477,'GC ratio is the median relative depth of kept bins. A value near',9.7,False,sub)
        txt(f,536,493,'1 indicates depth typical of similarly GC-rich bins. Skew uses all',9.7,False,sub)
        txt(f,536,509,'assessed heterozygous SNVs with ≤25% or ≥75% alternate reads.',9.7,False,sub)
        txt(f,536,525,'Only sites with at least 10 pooled observations enter B and C.',9.7,False,sub)
        txt(f,42,580,'All lanes come from one physical library. Agreement across lanes can reflect library bias as well as biology. These plots cannot assign copy number.',9.7,True)
        txt(f,42,598,'14543 is BP14543 lane 5. 08 is BPAP08_230830 lanes 5 to 8. 07 is RMAP07_RM12218 lane 3. Color saturates at ±25%. Gray denotes missing values.',9.5,False,sub)
        txt(f,42,616,'A uses all bases and pooled peer ratios. Partial runs use only available chromosomes to normalize both sides. With one chromosome, A remains blank.',9.5,False,sub)
        txt(f,42,633,'GC correction uses 2 percentage point GC bins, at least 20 qualifying windows per bin and the available autosomes. See the window pages for exclusions.',9.5,False,sub)
        save(f,book,dest,'01_lanes')

        for idx,c in enumerate([k for k in targets+['CM054453.2','CM054452.2'] if k in units],2):
            m=win[win.chrom==c].sort_values('start')
            t=m[m.rg=='ALL']
            size=t.end.max()/1e6
            f=page(n,idx,c+'    /    Where does depth change along the chromosome?',
                   'Each column spans 250 kb, apart from the last partial window. Gray means insufficient data. Values in blue are lower and orange are higher.')
            for y,metric,low,high,desc,scale in [
                    (117,'gc_relative_depth',.5,1.5,'A    Depth relative to the typical window at similar GC content','0.5×        1.0×        1.5×'),
                    (280,'fraction_skewed',0,.6,'B    Fraction of sites with skewed allele balance','0%          30%         60%')]:
                txt(f,42,y,desc,11.5,True)
                txt(f,956,y,scale,9.6,False,sub,'right')
                a=axis(f,130,y+16,823,108)
                v=m.pivot(index='rg',columns='start',values=metric).reindex(index=groups)
                if metric=='fraction_skewed':
                    ns=m.pivot(index='rg',columns='start',values='het_sites').reindex(index=groups)
                    v=v.where(ns>=25)
                a.pcolormesh(np.r_[v.columns/1e6,size],np.arange(8),v.to_numpy(),cmap=cmap,vmin=low,vmax=high,rasterized=True)
                a.set_yticks(np.arange(7)+.5,labels)
                a.set_ylim(7,0)
                a.tick_params(axis='y',length=0,labelsize=9)
                a.tick_params(axis='x',labelsize=9)
                a.axhline(1,lw=.65,color=ink)
                a.set_xlim(0,size)
            txt(f,42,438,'C    Pooled depth and the fraction of aligned bases with low mapping quality',11.5,True)
            a=axis(f,130,453,823,64)
            b=a.twinx()
            x=(t.start+t.end)/2e6
            a.plot(x,t.depth,color=blue,lw=1)
            b.plot(x,100*t.low_mapq_fraction,color=red,lw=.9,alpha=.8)
            a.set(xlim=(0,size),xlabel='Position (Mb)')
            a.set_ylim(bottom=0)
            b.set_ylim(0,100)
            a.set_ylabel('Depth (×)',color=blue)
            b.set_ylabel('Low MQ (%)',color=red)
            a.tick_params(labelsize=9);b.tick_params(labelsize=9)
            txt(f,42,580,'A retains windows with ≥95% ACGT, ≤10% low mapping quality and length ≥200 kb. Color limits in A and B truncate the scale only.',9.6,True)
            txt(f,42,598,'B requires ≥25 eligible SNVs per window. Skew means ≤25% or ≥75% alternate reads. Minimum observations per site are 10 pooled or 3 within a lane.',9.5,False,sub)
            txt(f,42,616,'Shallow lanes have greater sampling noise. Compare each lane across positions. B uses called heterozygotes and can miss losses that remove those calls.',9.5,False,sub)
            txt(f,42,633,'C uses all positions. Depth requires MAPQ ≥20 and counts overlapping mates once. The low-MQ share uses aligned bases before mate correction.',9.5,False,sub)
            save(f,book,dest,f'{idx:02}_{c}')

