"""Reconcile all C40280 VCF records and screen source genotypes using indexed, marked BAM.
Fixed sampling has separate ascertainment for panel, phased, unresolved, missing.
No new variant calls or position-level read/genotype data are written.
"""
from pathlib import Path
from collections import Counter
from itertools import combinations, permutations
import gzip
import hashlib
import json

BASE=Path('/mnt/beegfs/genomes_annotations/Tet_panel_Phasing')
VERSION='production_20261203_57686cba8e'
SAMPLE='C40280'
REFERENCE='038a267b01639f7f97dd42ee0102fc0ed1a5f4284e1789460ac09221c3cde194'
SOURCES=('WGS_18','SCM-4','SRR20006656','SRR20006662')
STRATA=('panel','het','unphased','missing')
WINDOW=200000
CAP=4000
RGS={f'C40280.BPAP08_230830__WGS_18_S18_L{i:03d}__001':('WGS_18','project__40280') for i in range(5,9)}
RGS.update({'SCM-4.paired':('SCM-4','wray__SCM-4'),
            'SRR20006656.paired':('SRR20006656','public__SRX16047440'),
            'SRR20006662.paired':('SRR20006662','public__SRX16047434')})

def paths(chrom):
    jobs=BASE/'production/Session02_chimp/jobs'
    final=jobs/'phase_final_C40280/outputs'
    agg=jobs/'aggregate_C40280/outputs'
    b=agg/'products'/SAMPLE/VERSION/'donor.bam'
    v=final/'products/nuclear/candidate.vcf.gz'
    return dict(bam=b,bai=Path(str(b)+'.bai'),vcf=v,csi=Path(str(v)+'.csi'),
                summary=v.with_name('summary.json'),final=final/'artifact.json',aggregate=agg/'artifact.json',
                batch=jobs/'batch_C40280/outputs/batch.json',population=jobs/f'population_C40280_{chrom}/outputs/population.json',
                panel=BASE/'resources/panels/chimp/western'/chrom/'panel.vcf.gz')

def check(condition,message):
    if not condition:
        raise ValueError(message)

def provenance(p,chrom):
    meta={k:json.loads(p[k].read_bytes()) for k in ('summary','final','aggregate','batch','population')}
    for k,m in meta.items():
        check(m['sample']==SAMPLE and m['version']==VERSION,'Different sample/version in '+k)
        if k in ('final','aggregate','population'):
            check(m['status']=='complete' and m['reference_manifest_sha256']==REFERENCE,'Wrong reference/status in '+k)
    for k,outs in [('final',{'vcf':'vcf','csi':'csi','summary':'summary'}),('aggregate',{'bam':'bam','bai':'bam_index'})]:
        m=meta[k]
        sizes={i['path']:i['bytes'] for i in m['files']}
        for key,label in outs.items():
            path=p[key]
            check(m['outputs'][label]==str(path) and path.stat().st_size==sizes[str(path)]>0,'Path or size differs for '+key)
    units=meta['batch']['units']
    rg=[(r,l) for u in units for r,l in u['rg_libraries'].items()]
    check(len(units)==len(rg)==len(RGS) and dict(rg)=={r:l for r,(_,l) in RGS.items()},'Unexpected batch units or RG libraries')
    pop=meta['population']
    check(pop['chrom']==chrom and pop['panel_model']=='western' and pop['panel']['panel']==str(p['panel'])
          and len(set(pop['panel']['members']))==15,'Panel mismatch')
    check(meta['summary']['complete_nuclear'],'Incomplete final product')
    return meta['summary']['contigs'][chrom],pop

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

def vcf_scan(p,chrom,keep,expected,pop):
    import pysam
    cnt=Counter(dict.fromkeys('records missing_gt missing_dp missing_ad eligible phased unphased missing_gt_high_dp missing_gt_no_dp missing_gt_low_dp missing_gt_mid_dp'.split(),0))
    phs=Counter()
    joint=Counter()
    digest=hashlib.sha256()
    with pysam.TabixFile(str(p['vcf']),index=str(p['csi'])) as tab:
        check(tab.header[-1].split('\t')[9:]==[SAMPLE],'Wrong target VCF sample')
        for line in tab.fetch(chrom):
            digest.update((line+'\n').encode())
            f=line.split('\t')
            check(len(f)==10 and f[0]==chrom,'VCF row error')
            sample=dict(zip(f[8].split(':'),f[9].split(':')))
            gt=sample['GT']
            src=sample['PHS']
            phs[src]+=1
            check(('|' in gt)==(src not in ('UNPHASED','INELIGIBLE')),'PHS and GT disagree')
            dp=sample.get('DP','.')
            dp=int(dp) if dp.isdigit() else None
            ad=ad_class(sample.get('AD','.'),1+f[4].count(','))
            cnt['records']+=1
            cnt['missing_dp']+=int(dp is None)
            cnt['missing_ad']+=int(ad=='NA')
            if '.' in gt:
                g='missing'
                cnt['missing_gt']+=1
                band='no' if dp is None else ('low' if dp<10 else ('high' if dp>=160 else 'mid'))
                cnt['missing_gt_'+band+'_dp']+=1
            elif src=='INELIGIBLE':
                g='other'
            else:
                g='unphased' if src=='UNPHASED' else 'phased'
                cnt[g]+=1
                cnt['eligible']+=1
            kind='snv' if snv(f[3],f[4]) else 'other'
            joint[g,f[6],depth(dp),ad,kind]+=1
            if kind=='snv' and g!='other':
                select(keep['het' if g=='phased' else g],chrom,int(f[1]),f[3],f[4])
    orig=pop['metrics']['input']
    check(cnt['records']==expected['records']==orig['input_records'] and digest.hexdigest()==expected['records_sha256']
          and dict(phs)==expected['sources'] and cnt['phased']==expected['phased_sites'],'Final VCF does not reconcile to gather')
    check(cnt['missing_gt']==orig.get('eligibility_missing',0),'Original missing count differs')
    # The caller and final composition apply distinct duplicate-coordinate checks.
    # Preserve both denominators, even if an eligibility difference is observed.
    cnt['population_eligible']=orig.get('eligibility_unphased',0)
    cnt['eligibility_difference']=cnt['eligible']-cnt['population_eligible']
    return dict(cnt),[dict(gt=g,filter=f,depth=d,ad=a,kind=k,records=n) for (g,f,d,a,k),n in sorted(joint.items())]

def panel_scan(p,chrom,keep,pop):
    n=0
    eligible=0
    header=False
    dosages={'0|0':0,'1|0':1,'0|1':1,'1|1':2,'0/0':0,'1/0':1,'0/1':1,'1/1':2}
    with gzip.open(p['panel'],'rt') as h:
        for line in h:
            if line.startswith('##'): continue
            f=line.rstrip('\n').split('\t')
            if line.startswith('#CHROM'):
                check(sorted(f[9:])==sorted(pop['panel']['members']),'Panel header differs from recorded members')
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
    check(n==pop['metrics']['panel_checks']['markers'] and eligible>0,'Unexpected marker count or no usable Western panel SNPs')
    return eligible

def pile(bam,chrom,pos,ref,alt):
    frag={}
    counts={s:[0,0,0] for s in SOURCES}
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
            check(rg in RGS and bool(a.query_name),'Unknown RG or read missing QNAME')
            key=(rg,a.query_name)
            frag[key]=base if frag.get(key,base)==base else None
    for (rg,name),base in frag.items():
        if base is not None: counts[RGS[rg][0]][0 if base==ref else 1 if base==alt else 2]+=1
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

def screen(p,chrom,keep):
    import pysam
    names='sites callable indeterminate low_depth high_depth ambiguous hom_ref het hom_alt ref alt other'
    S={(g,s):Counter(dict.fromkeys(names.split(),0)) for g in STRATA for s in SOURCES}
    P={(g,l,r):Counter(dict.fromkeys('sites callable concordant discordant opposite_hom indeterminate'.split(),0))
       for g in STRATA for l,r in combinations(SOURCES,2)}
    # A source below eight reads can still contradict another source's strong
    # homozygote. Each ordered pair is assessed without calling the query.
    anchored={(g,l,r):Counter(dict.fromkeys('anchor_sites covered_sites query_fragments other_bases conflicting_fragments'.split(),0))
              for g in STRATA for l,r in permutations(SOURCES,2)}
    hist=Counter()
    depths=Counter()
    targets=sorted((pos,ref,alt,g) for g in STRATA for _,pos,ref,alt in keep[g].values())
    with pysam.AlignmentFile(str(p['bam']),'rb',index_filename=str(p['bai'])) as bam:
        check(bam.check_index() and chrom in bam.references,'Missing index or contig')
        rg=bam.header.to_dict()['RG']
        # Physical libraries come from batch.json. Native LB tags can be generic
        # (e.g. Illumina) and do not define duplicate domains or sources.
        check(len(rg)==len(RGS) and {x['ID']:x['SM'] for x in rg}==
              {r:SAMPLE for r in RGS},'BAM RG IDs or samples differ from batch')
        for pos,ref,alt,g in targets:
            counts,capped=pile(bam,chrom,pos,ref,alt)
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
            for l,r in permutations(SOURCES,2):
                if calls.get(l) not in ('hom_alt','hom_ref'):continue
                nr,na,no=counts[r]
                q=anchored[g,l,r]
                q.update(anchor_sites=1,covered_sites=int(nr+na>0),query_fragments=nr+na,
                         other_bases=no,conflicting_fragments=na if calls[l]=='hom_ref' else nr)
            for l,r in combinations(SOURCES,2):
                q=P[g,l,r]
                q['sites']+=1
                if l not in calls or r not in calls:
                    q['indeterminate']+=1
                    continue
                q['callable']+=1
                q['concordant' if calls[l]==calls[r] else 'discordant']+=1
                q['opposite_hom']+=int({calls[l],calls[r]}=={'hom_ref','hom_alt'})
    return dict(anchored=[dict(stratum=g,anchor=l,query=r,**q) for (g,l,r),q in anchored.items()],
                sources=[dict(stratum=g,source=s,**q) for (g,s),q in S.items()],
                pairs=[dict(stratum=g,left=l,right=r,**q) for (g,l,r),q in P.items()],
                balance_bins=[dict(stratum=g,source=s,bin_lo=i/20,bin_hi=(i+1)/20,sites=hist[g,s,i])
                              for g in STRATA for s in SOURCES for i in range(20)],
                bam_depth=[dict(stratum=g,depth=d,sites=n) for (g,d),n in sorted(depths.items())])

def run(chrom,out):
    p=paths(chrom)
    expected,pop=provenance(p,chrom)
    keep={g:{} for g in STRATA}
    vcf,bins=vcf_scan(p,chrom,keep,expected,pop)
    n=panel_scan(p,chrom,keep['panel'],pop)
    return dict(donor=SAMPLE,chrom=chrom,vcf=vcf,bins=bins,panel_candidates=n,
                strata={g:len(k) for g,k in keep.items()},**screen(p,chrom,keep))
