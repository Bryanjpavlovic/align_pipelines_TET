"""Read-only per-autosome fingerprint, no-call and physical-source audit.

Each worker reads one donor/contig from the raw and final VCFs, one Western
marker shard and up to four small BAM pileups per 200 kb. The output contains
counts only. The original calling and phasing files are never altered.
"""
from pathlib import Path
from collections import Counter, defaultdict
from itertools import combinations, permutations
from bisect import bisect_right
import csv
import gzip
import hashlib
import json

BASE=Path('/mnt/beegfs/genomes_annotations/Tet_panel_Phasing')
VERSION='production_20261203_57686cba8e'
REFERENCE='038a267b01639f7f97dd42ee0102fc0ed1a5f4284e1789460ac09221c3cde194'
STRATA=('panel','het','unphased','missing')
WINDOW=200000
CAP=4000
W15=('PR01227 PR01223 PR00512 PR01225 PR01228 PR01100 AG18357_3 AG18358_4 '
     'AG18354_5 AG18359_7 AG18355_8 AG18353_9 AG18361_10 AG18360_11 AG06939_13').split()
# Frozen Western roster and record counts from the 16 Dec 2026 production harvest.
PANEL_COUNTS={
    'CM054434.2': 894521,
    'CM054437.2': 705078,
    'CM054438.2': 720077,
    'CM054439.2': 702177,
    'CM054440.2': 656045,
    'CM054441.2': 605279,
    'CM054442.2': 527336,
    'CM054443.2': 514947,
    'CM054444.2': 495608,
    'CM054445.2': 456246,
    'CM054446.2': 443973,
    'CM054447.2': 501441,
    'CM054448.2': 546095,
    'CM054449.2': 419857,
    'CM054450.2': 319516,
    'CM054451.2': 362628,
    'CM054452.2': 368264,
    'CM054453.2': 374162,
    'CM054454.2': 281299,
    'CM054455.2': 312573,
    'CM054456.2': 292751,
    'CM068905.1': 697984,
    'CM068906.1': 262755,
}
# Read groups and physical library keys from December batch receipts.
GROUPS={
    'C8861': {
        'C8861.BP14543__WGS_24_S27_L005': ('WGS_24', 'project__8861'),
        'C8861.BPAP08_230830__WGS_24_S6_L005': ('WGS_24', 'project__8861'),
        'C8861.BPAP08_230830__WGS_24_S6_L006': ('WGS_24', 'project__8861'),
        'C8861.BPAP08_230830__WGS_24_S6_L007': ('WGS_24', 'project__8861'),
        'C8861.BPAP08_230830__WGS_24_S6_L008': ('WGS_24', 'project__8861'),
        'C8861.RMAP07_RM12218__WGS_24_S34_L003': ('WGS_24', 'project__8861'),
        'SRR20006582.paired': ('SRR20006582', 'public__SRX16047514'),
        'SRR20006600.paired': ('SRR20006600', 'public__SRX16047496'),
        'SCM-5.paired': ('SCM-5', 'wray__SCM-5'),
    },
    'C3649': {
        'C3649.BP14543__WGS_32_S33_L005__001': ('WGS_32', 'project__3649'),
        'C3649.RMAP08_RM12217__WGS_32_S703_L008__001': ('WGS_32', 'project__3649'),
        'SRR20006619.paired': ('SRR20006619', 'public__SRX16047476'),
        'SRR20006628.paired': ('SRR20006628', 'public__SRX16047467'),
        'SRR20006630.paired': ('SRR20006630', 'public__SRX16047465'),
        'SRR20006678.paired': ('SRR20006678', 'public__SRX16047418'),
        'SCM-2.paired': ('SCM-2', 'wray__SCM-2'),
    },
}

def check(condition,message):
    if not condition:
        raise ValueError('Fingerprint screen: '+message)


def paths(donor,chrom):
    check(donor in GROUPS and chrom in PANEL_COUNTS,'Unexpected donor or autosome')
    jobs=BASE/'production/Session02_chimp/jobs'
    final=jobs/f'phase_final_{donor}/outputs'
    agg=jobs/f'aggregate_{donor}/outputs'
    call=jobs/f'call_{donor}_{chrom}/outputs'
    bam=agg/'products'/donor/VERSION/'donor.bam'
    vcf=final/'products/nuclear/candidate.vcf.gz'
    raw=call/f'work/{donor}.{chrom}.raw.vcf.gz'
    return dict(bam=bam,bai=Path(str(bam)+'.bai'),vcf=vcf,csi=Path(str(vcf)+'.csi'),
                summary=vcf.with_name('summary.json'),final=final/'artifact.json',aggregate=agg/'artifact.json',
                raw=raw,tbi=Path(str(raw)+'.tbi'),caller=call/'artifact.json',
                batch=jobs/f'batch_{donor}/outputs/batch.json',
                population=jobs/f'population_{donor}_{chrom}/outputs/population.json',
                panel=BASE/'resources/panels/chimp/western'/chrom/'panel.vcf.gz')


def provenance(p,donor,chrom,groups):
    meta={k:json.loads(p[k].read_bytes()) for k in ('summary','final','aggregate','batch','population','caller')}
    for k,m in meta.items():
        check(m['sample']==donor and m['version']==VERSION,'Different sample/version in '+k)
        if k in ('final','aggregate','population','caller'):
            check(m['status']=='complete' and m['reference_manifest_sha256']==REFERENCE,'Wrong reference/status in '+k)
    for k,outs in [('final',{'vcf':'vcf','csi':'csi','summary':'summary'}),
                   ('aggregate',{'bam':'bam','bai':'bam_index'}),
                   ('caller',{'raw':'raw_vcf','tbi':'raw_vcf_index'})]:
        m=meta[k]
        sizes={i['path']:i['bytes'] for i in m['files']}
        for key,label in outs.items():
            path=p[key]
            check(m['outputs'][label]==str(path) and path.stat().st_size==sizes[str(path)]>0,'Path or size differs for '+key)
    # Retained native project BAMs can carry several RGs in one production unit.
    rg=[(r,l) for u in meta['batch']['units'] for r,l in u['rg_libraries'].items()]
    check(len(rg)==len(groups) and dict(rg)=={r:l for r,(_,l) in groups.items()},'Unexpected batch RG libraries')
    pop=meta['population']
    check(pop['species']=='chimp' and pop['chrom']==chrom and pop['population_status']=='phased','Population metadata mismatch')
    art=pop['request']['artifacts']
    aliases={a.casefold() for a in art['target_aliases']}
    check(art['identity_verified'] and donor.casefold() in aliases,'Missing target identity')
    check(aliases.isdisjoint(m.casefold() for m in W15),'Target alias in Western screen')
    check(meta['summary']['complete_nuclear'],'Incomplete final product')
    return meta['summary']['contigs'][chrom],pop


def band(v,edges,labels):
    return labels[bisect_right(edges,int(v))] if v.isdigit() else 'NA'


def caller_depth(dp):
    return band(dp,(1,10,20,40,60,80,100,120,160,240),
                ('0','1-9','10-19','20-39','40-59','60-79','80-99','100-119','120-159','160-239','240+'))


def caller_quality(gq):
    return band(gq,(1,5,10,20,30,50,80),('0','1-4','5-9','10-19','20-29','30-49','50-79','80+'))


def depth(n):
    if n is None: return 'NA'
    if n<10: return '0-9'
    if n<40: return '10-39'
    if n<120: return '40-119'
    if n<160: return '120-159'
    return '160+'

def ad_class(raw,nalt):
    vals=raw.split(',')
    if len(vals)!=nalt+1 or any(not x.isdigit() for x in vals): return 'NA'
    total=sum(map(int,vals))
    if not total: return 'zero'
    a=total-int(vals[0])
    if 10*a<total: return '<0.1'
    if 10*a<3*total: return '0.1-0.3'
    if 10*a<=7*total: return '0.3-0.7'
    if 10*a<=9*total: return '0.7-0.9'
    return '>0.9'

def snv(ref,alt):
    return ref!=alt and len(ref)==len(alt)==1 and ref in 'ACGT' and alt in 'ACGT'

def select(keep,chrom,pos,ref,alt):
    slot=(pos-1)//WINDOW
    key=hashlib.blake2b(f'{chrom}|{pos}|{ref}|{alt}'.encode(),digest_size=8).digest()
    if slot not in keep or key<keep[slot][0]:
        keep[slot]=(key,pos,ref,alt)

def vcf_scan(p,donor,chrom,keep,expected,pop,stage):
    import pysam
    final=stage=='final'
    cnt=Counter(dict.fromkeys('records missing_gt nocall missing_gq1_19 missing_dp0 missing_dp_na missing_snv missing_balanced_snv_dp40_119 balanced_snv_dp40_119'.split(),0))
    phs=Counter()
    joint=Counter()
    digest=hashlib.sha256()
    file,index=('vcf','csi') if final else ('raw','tbi')
    with pysam.TabixFile(str(p[file]),index=str(p[index])) as tab:
        check(tab.header[-1].split('\t')[9:]==[donor],'Wrong target VCF sample')
        for line in tab.fetch(chrom):
            if final:
                digest.update((line+'\n').encode())
            f=line.split('\t')
            check(len(f)==10 and f[0]==chrom,'Unexpected VCF shape')
            sample=dict(zip(f[8].split(':'),f[9].split(':')))
            gt=sample['GT']
            missing='.' in gt
            src=sample.get('PHS')
            if final:
                phs[src]+=1
                check(('|' in gt)==(src not in ('UNPHASED','INELIGIBLE')),'PHS and GT disagree')
            dp=sample.get('DP','.')
            gq=sample.get('GQ','.')
            ad=ad_class(sample.get('AD','.'),1+f[4].count(','))
            is_snv=snv(f[3],f[4])
            balanced=is_snv and ad=='0.3-0.7' and dp.isdigit() and 40<=int(dp)<120
            cnt['records']+=1
            cnt['nocall']+=int('NoCall' in f[6].split(';'))
            cnt['balanced_snv_dp40_119']+=int(balanced)
            if missing:
                cnt['missing_gt']+=1
                cnt['missing_gq1_19']+=int(gq.isdigit() and 1<=int(gq)<20)
                cnt['missing_dp0']+=int(dp=='0')
                cnt['missing_dp_na']+=int(not dp.isdigit())
                cnt['missing_snv']+=int(is_snv)
                cnt['missing_balanced_snv_dp40_119']+=int(balanced)
            joint['missing' if missing else 'called',f[6],caller_depth(dp),caller_quality(gq),ad,'snv' if is_snv else 'other']+=1
            if final and is_snv and (missing or src!='INELIGIBLE'):
                label='missing' if missing else ('unphased' if src=='UNPHASED' else 'het')
                select(keep[label],chrom,int(f[1]),f[3],f[4])
    check(cnt['records']>0,'No VCF rows at '+chrom)
    if final:
        orig=pop['metrics']['input']
        check(cnt['records']==expected['records']==orig['input_records'] and digest.hexdigest()==expected['records_sha256']
              and dict(phs)==expected['sources'],'Final VCF does not reconcile to gather')
        check(cnt['missing_gt']==orig.get('eligibility_missing',0),'Original missing count differs')
    return dict(stage=stage,**cnt),[dict(stage=stage,gt=g,filter=f,dp=dp,gq=q,ad=a,kind=k,records=n)
                                  for (g,f,dp,q,a,k),n in sorted(joint.items())]


def panel_scan(p,chrom,keep):
    n=0
    eligible=0
    header=False
    dosages={'0|0':0,'1|0':1,'0|1':1,'1|1':2,'0/0':0,'1/0':1,'0/1':1,'1/1':2}
    with gzip.open(p['panel'],'rt') as h:
        for line in h:
            if line.startswith('##'): continue
            f=line.rstrip('\n').split('\t')
            if line.startswith('#CHROM'):
                check(sorted(f[9:])==sorted(W15),'Panel header differs from recorded members')
                header=True
                continue
            check(header and f[0]==chrom and len(f)==24,'Panel contig or shape differs')
            n+=1
            if not snv(f[3],f[4]) or f[6] not in ('PASS','.'): continue
            check(f[8].split(':',1)[0]=='GT','Invalid panel FORMAT')
            calls=[dosages.get(x.split(':',1)[0],-1) for x in f[9:]]
            if -1 in calls or not 6<=sum(calls)<=24: continue
            eligible+=1
            select(keep,chrom,int(f[1]),f[3],f[4])
    check(n==PANEL_COUNTS[chrom] and eligible>0,'Unexpected marker count or no usable Western panel SNPs')
    return eligible

def pile(bam,chrom,pos,ref,alt,groups,sources):
    frag={}
    counts={s:[0,0,0] for s in sources}
    for col in bam.pileup(chrom,pos-1,pos,truncate=True,stepper='samtools',flag_filter=0xF04,
                          min_base_quality=0,min_mapping_quality=20,ignore_overlaps=False,
                          ignore_orphans=False,compute_baq=False,max_depth=CAP):
        if col.nsegments>=CAP: return counts,True
        for pr in col.pileups:
            a=pr.alignment
            idx=pr.query_position
            if idx is None or a.flag & 0xF04 or a.mapping_quality<20 or a.mapping_quality==255: continue
            if a.query_qualities is None or not 20<=a.query_qualities[idx]<255 or a.query_sequence is None: continue
            base=a.query_sequence[idx]
            if base not in 'ACGT': continue
            rg=a.get_tag('RG')
            check(rg in groups and bool(a.query_name),'Unknown RG or read missing QNAME')
            key=(rg,a.query_name)
            frag[key]=base if frag.get(key,base)==base else None
    for (rg,name),base in frag.items():
        if base is not None: counts[groups[rg][0]][0 if base==ref else 1 if base==alt else 2]+=1
    return counts,False

def call(r,a,o,capped):
    n=r+a
    if capped: return 'ambiguous'
    if n<8: return 'low_depth'
    if n>60: return 'high_depth'
    if 20*o>n+o: return 'ambiguous'
    if 20*a<=n: return 'hom_ref'
    if 20*r<=n: return 'hom_alt'
    if min(r,a)>=3 and 4*min(r,a)>=n: return 'het'
    return 'ambiguous'

def screen(p,donor,chrom,keep,groups,sources):
    import pysam
    names='sites callable indeterminate low_depth high_depth ambiguous hom_ref het hom_alt ref alt other'
    S={(g,s):Counter(dict.fromkeys(names.split(),0)) for g in STRATA for s in sources}
    P={(g,l,r):Counter(dict.fromkeys('sites callable concordant discordant opposite_hom indeterminate'.split(),0))
       for g in STRATA for l,r in combinations(sources,2)}
    # A source below eight reads can still contradict another source's strong
    # homozygote. Each ordered pair is assessed without calling the query.
    anchored={(g,l,r):Counter(dict.fromkeys('anchor_sites covered_sites query_fragments other_bases conflicting_fragments'.split(),0))
              for g in STRATA for l,r in permutations(sources,2)}
    support=Counter()
    hist=Counter()
    depths=Counter()
    targets=sorted((pos,ref,alt,g) for g in STRATA for _,pos,ref,alt in keep[g].values())
    with pysam.AlignmentFile(str(p['bam']),'rb',index_filename=str(p['bai'])) as bam:
        check(bam.check_index() and chrom in bam.references,'Missing index or contig')
        rg=bam.header.to_dict()['RG']
        # Physical libraries come from batch.json. Native LB tags can be generic
        # (e.g. Illumina) and do not define duplicate domains or sources.
        check(len(rg)==len(groups) and {x['ID']:x['SM'] for x in rg}==
              {r:donor for r in groups},'BAM RG IDs or samples differ from batch')
        for pos,ref,alt,g in targets:
            counts,capped=pile(bam,chrom,pos,ref,alt,groups,sources)
            total=sum(sum(q) for q in counts.values())
            depths[g,'capped' if capped else depth(total)]+=1
            calls={}
            for s,(r,a,o) in counts.items():
                q=S[g,s]
                t=call(r,a,o,capped)
                q.update(sites=1,ref=r,alt=a,other=o)
                q[t]+=1
                if t in ('hom_ref','hom_alt','het'):
                    calls[s]=t
                    q['callable']+=1
                else:
                    q['indeterminate']+=1
                if r+a>=8 and not capped:
                    hist[g,s,min(19,20*a//(r+a))]+=1
            het_count=sum(z=='het' for z in calls.values())
            support[g,len(sources),len(calls),het_count]+=1
            for l,r in permutations(sources,2):
                if calls.get(l) not in ('hom_alt','hom_ref'):continue
                nr,na,no=counts[r]
                q=anchored[g,l,r]
                q.update(anchor_sites=1,covered_sites=int(nr+na>0),query_fragments=nr+na,
                         other_bases=no,conflicting_fragments=na if calls[l]=='hom_ref' else nr)
            for l,r in combinations(sources,2):
                q=P[g,l,r]
                q['sites']+=1
                if l not in calls or r not in calls:
                    q['indeterminate']+=1
                    continue
                q['callable']+=1
                q['concordant' if calls[l]==calls[r] else 'discordant']+=1
                q['opposite_hom']+=int({calls[l],calls[r]}=={'hom_ref','hom_alt'})
    return dict(support=[dict(stratum=g,n_sources=n,n_callable=c,n_het=h,sites=i)
                         for (g,n,c,h),i in sorted(support.items())],
                anchored=[dict(stratum=g,anchor=l,query=r,**q) for (g,l,r),q in anchored.items()],
                sources=[dict(stratum=g,source=s,**q) for (g,s),q in S.items()],
                pairs=[dict(stratum=g,left=l,right=r,**q) for (g,l,r),q in P.items()],
                balance_bins=[dict(stratum=g,source=s,bin_lo=i/20,bin_hi=(i+1)/20,sites=hist[g,s,i])
                              for g in STRATA for s in sources for i in range(20)],
                bam_depth=[dict(stratum=g,depth=d,sites=n) for (g,d),n in sorted(depths.items())])

def run(donor,chrom,work):
    p=paths(donor,chrom)
    groups=GROUPS[donor]
    sources=tuple(dict.fromkeys(v[0] for v in groups.values()))
    expected,pop=provenance(p,donor,chrom,groups)
    keep={g:{} for g in STRATA}
    vcf,bins=[],[]
    for stage in ('raw','final'):
        counts,joint=vcf_scan(p,donor,chrom,keep,expected,pop,stage)
        vcf.append(counts)
        bins.extend(joint)
    n=panel_scan(p,chrom,keep['panel'])
    measures=screen(p,donor,chrom,keep,groups,sources)
    for g in STRATA:
        check(sum(x['sites'] for x in measures['support'] if x['stratum']==g)==len(keep[g]),'Joint genotype summary mismatch')
    for x in measures['pairs']+measures['sources']:
        check(x['callable']+x['indeterminate']==x['sites']==len(keep[x['stratum']]),'Screen denominator mismatch')
    return dict(donor=donor,chrom=chrom,vcf=vcf,bins=bins,panel_candidates=n,
                production_panel=pop['panel_model'],screen_panel='western',
                strata={g:len(k) for g,k in keep.items()},**measures)


def _tsv(path,rows):
    if not rows:
        return
    with path.open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t',lineterminator='\n')
        w.writeheader()
        w.writerows(rows)


def pct(a,b):
    return round(100*a/b,5) if b else 'NA'


def render(units,out):
    """Aggregate independent units by summing integer counts before rates."""
    out=Path(out)
    out.mkdir(parents=True,exist_ok=True)
    if not units:
        return {}
    inventory=[]
    for (d,c),(_,m) in sorted(units.items()):
        check(d==m['donor'] and c==m['chrom'] and d in GROUPS and c in PANEL_COUNTS,'Unmatched result key')
        inventory.append(dict(donor=d,chrom=c,production_panel=m['production_panel'],screen_panel=m['screen_panel'],
                              panel_candidates=m['panel_candidates'],**m['strata']))
    _tsv(out/'fingerprint_inventory.tsv',inventory)
    spec={
        'vcf':('vcf_totals',('stage',)),
        'bins':('vcf_strata',('stage','gt','filter','dp','gq','ad','kind')),
        'sources':('source_counts',('stratum','source')),
        'pairs':('pair_counts',('stratum','left','right')),
        'support':('joint_support',('stratum','n_sources','n_callable','n_het')),
        'anchored':('anchored_read_conflicts',('stratum','anchor','query')),
        'balance_bins':('allele_balance',('stratum','source','bin_lo','bin_hi')),
        'bam_depth':('sampled_bam_depth',('stratum','depth')),
    }
    counted=Counter(d for d,c in units)
    for key,(name,dims) in spec.items():
        total=defaultdict(Counter)
        rows=[]
        def append(d,c,measures):
            v=dict(donor=d,chrom=c,**measures)
            if key=='vcf':
                v['missing_pct']=pct(v['missing_gt'],v['records'])
                v['balanced_snv_missing_pct']=pct(v['missing_balanced_snv_dp40_119'],v['balanced_snv_dp40_119'])
            elif key=='pairs':
                v['discordant_pct']=pct(v['discordant'],v['callable'])
                v['opposite_hom_pct']=pct(v['opposite_hom'],v['callable'])
            elif key=='sources':
                v['alt_fraction_pct']=pct(v['alt'],v['ref']+v['alt'])
                v['het_pct_of_callable']=pct(v['het'],v['callable'])
            elif key=='anchored':
                v['conflict_pct']=pct(v['conflicting_fragments'],v['query_fragments'])
            rows.append(v)
        for (d,c),(_,m) in sorted(units.items()):
            for row in m[key]:
                total[(d,)+tuple(row[i] for i in dims)].update({i:j for i,j in row.items() if i not in dims})
                append(d,c,row)
        for k,counts in sorted(total.items()):
            append(k[0],'All_available',dict(zip(dims,k[1:]),**counts))
        _tsv(out/(name+'.tsv'),rows)
    (out/'Fingerprint.md').write_text("""# C8861 and C3649 source screens

Counts by donor and chromosome appear in fingerprint_inventory.tsv. All_available in the other tables sums only the listed units. Each donor has 23 autosomes when complete.

Start with the panel rows in pair_counts.tsv. The fixed Western 15 SNP screen selects one marker per nonempty 200 kb window without using the target’s genotype. It requires 15 called genotypes and at least six copies of each allele. The donor aliases in production metadata are absent from the marker roster. This checks labels only. Upstream reference filling can affect marker selection. Neither Kevin nor the donor's own inferred phase enters marker choice.

The other strata sample final biallelic SNVs in separate 200 kb grids by phased heterozygote (het), unphased heterozygote (unphased) and missing GT. In joint_support.tsv n_sources is the number of source groups, n_callable is the number yielding a screen call and n_het is the number supporting a heterozygote. Sum sites with n_het equal to n_sources to count unanimous heterozygote screens. No production genotypes are replaced. Sampling by window does not yield a record-weighted genome-wide rate.

Project lanes are grouped by physical library. Wray SCM-2 (clone K) and project WGS_32 (clone B) are separate in C3649. SRR20006678 is S-phase sorted. C8861 uses WGS_24, SCM-5 and two public sources. The screen excludes marked duplicates, secondary, supplementary, unmapped and QC-failed reads and requires MAPQ and base quality of 20 or greater, excluding 255. Overlapping mates are counted once and disagreements discarded. A source requires 8 to 60 REF plus ALT fragments with no more than 5% other bases. Homozygote screens permit at most 5% minor allele support. Heterozygote screens require 25% to 75% ALT and at least three fragments per allele. A capped pileup yields no source calls. The allele histogram includes noncapped sites with at least eight REF plus ALT fragments. Its bins include the lower endpoint and the final bin includes 1. Anchored conflicts count query REF or ALT fragments opposing another source’s homozygote screen, including low-depth queries.

VCF tables count emitted records before normalization (raw) and after phasing (final). Compare aggregate totals, since normalization can change position and representation. GT missing includes any missing allele. The AD fraction sums all alternate depths over reported REF plus all ALT depths. The central interval includes both 0.30 and 0.70. Balanced SNVs use that interval at FORMAT DP 40 to 119 inclusive. FORMAT GQ and DP bins use inclusive integer bounds. These bins describe observations and do not define caller thresholds. Shared mapping artifacts can affect multiple sources. Screens cannot establish ground truth or prove phase accuracy.
""",encoding='utf-8')
    return dict(counted)
