"""Paired, bounded sequencing depth, physical source and WGS model comparisons."""
import os, sys, json, subprocess, hashlib, socket, csv, shutil
from collections import Counter, defaultdict
from pathlib import Path
from cmp_alleles import with_overlap, row, Intervals
from fingerprint import VERSION, REFERENCE
import holdout
BASE=Path('/mnt/beegfs/genomes_annotations/Tet_panel_Phasing')
JOBS=BASE/'production/Session02_chimp/jobs'
REF=BASE/'resources/references/chimp'
ASM=BASE/'resources/assemblies/C8861/qualified_r10'
STARTS={'CM054434.2':(44000000,113500000,180500000),
        'CM054439.2':(34750000,90000000,143250000),
        'CM054444.2':(26750000,68750000,109500000),
        'CM054449.2':(20000000,51250000,81750000)}
SIZE=500000
DEPTH={'C8861':81.702,'C40280':77.861233,'C3649':109.399,'C40670':30.4893}
TRIALS=('full','pool35a','pool35b','pool55','project','project_match','cnn')
def arms(d):
    if d=='C40670':return ('full','cnn')
    return TRIALS+(('omit_s','omit_s_match') if d=='C3649' else ())
assert not (set(STARTS) & set(holdout.RESERVED['C8861']))
TASKS=[(d,c,arm) for c in STARTS for d in DEPTH for arm in arms(d)]
def paths(d,c,arm):
    agg=JOBS/f'aggregate_{d}/outputs'
    call=JOBS/f'call_{d}_{c}/outputs'
    bam=agg/'products'/d/VERSION/'donor.bam'
    p=dict(bam=bam,bai=Path(str(bam)+'.bai'),agg=agg/'artifact.json',
           batch=JOBS/f'batch_{d}/outputs/batch.json',call=call/'artifact.json',
           baseline=call/'work'/f'{d}.{c}.normalized.vcf.gz',
           ref=REF/'reference.fa',fai=REF/'reference.fa.fai',manifest=REF/'reference_manifest.json')
    p['idx']=Path(str(p['baseline'])+'.tbi')
    if d=='C8861':
        p.update(asm=ASM/'qualified.vcf.gz',mask=ASM/'genotype_callable.bed.gz',bundle=ASM/'qualified_bundle.json')
        for name in ['mask','asm']:p[name+'_idx']=Path(str(p[name])+'.csi')
    return p
def check(ok,s):
    if not ok:raise ValueError(s)
def load(p):return json.loads(p.read_bytes())
def check_inputs(p,d,c):
    meta=load(p['call'])
    for a,files in [(load(p['agg']),{'bam':'bam','bai':'bam_index'}),(meta,{'baseline':'vcf','idx':'vcf_index'})]:
        check(a['sample']==d and a['species']=='chimp' and a['status']=='complete' and a['version']==VERSION and
              a['reference_manifest_sha256']==REFERENCE,'Unexpected production metadata')
        sizes={f['path']:f['bytes'] for f in a['files']}
        for k,v in files.items():
            check(a['outputs'][v]==str(p[k]) and p[k].stat().st_size==sizes[str(p[k])], 'Different production input '+k)
    check(meta['contig']==c and hashlib.sha256(p['manifest'].read_bytes()).hexdigest()==REFERENCE,'Wrong contig or manifest')
    check(c in load(p['manifest'])['autosomes'],'Outside autosomes')
    batch=load(p['batch'])
    check(batch['sample']==d and batch['version']==VERSION,'Batch sample')
    libs={r:v for s in batch['units'] for r,v in s['rg_libraries'].items()}
    if d=='C8861':
        x=load(p['bundle'])
        check(x['donor']==d and x['reference']['assembly']=='GCA_028858775.2','Wrong assembly')
    return meta['sex'],libs
def regions(chrom,pad=0):
    return [(s-pad,s+SIZE+pad) for s in STARTS[chrom]]
def alignments(bam,c):
    for a,b in regions(c,40000):
        for x in bam.fetch(c,a,b):
            if not x.is_unmapped:yield x
def weighted(x):
    if x.flag & 3844 or x.mapping_quality<20:return 0
    return x.query_alignment_length or 0
def key(rg,qname,seed):
    check(qname and qname!='*','Cannot subsample unnamed reads')
    return int.from_bytes(hashlib.blake2b((seed+'\0'+rg+'\0'+qname).encode(),digest_size=8).digest(),'big')
def subset(bam,c,arm,d,libs,out):
    import pysam
    seed='B' if arm=='pool35b' else 'A'
    groups=set(libs)
    with pysam.AlignmentFile(str(bam),'rb',threads=2) as source:
        hdr=source.header.to_dict()['RG']
        # Physical assignments are in batch.json. Native LB tags can be generic.
        check(len(hdr)==len(libs) and {r['ID'] for r in hdr}==groups and all(r['SM']==d for r in hdr),'Wrong RG or donor')
        keep=groups.copy()
        if arm.startswith('project'):keep={r for r,v in libs.items() if v.startswith('project__')}
        if arm.startswith('omit_s'):keep.remove('SRR20006678.paired')
        prob={'pool35a':35/DEPTH[d],'pool35b':35/DEPTH[d],'pool55':55/DEPTH[d]}.get(arm,1)
        if arm.endswith('_match'):
            totals=Counter()
            for x in alignments(source,c):totals[x.get_tag('RG')]+=weighted(x)
            prob=sum(totals[r] for r in keep)/sum(totals.values())
            keep=groups
        check(0<prob<=1 and keep,'No qualifying templates')
        cut=int(prob*2**64)
        accepted=Counter()
        with pysam.AlignmentFile(str(out),'wb',template=source,threads=2) as dest:
            for x in alignments(source,c):
                rg=x.get_tag('RG')
                check(rg in groups,'Unexpected RG')
                if rg not in keep or (prob<1 and key(rg,x.query_name,seed)>=cut):continue
                accepted[libs[rg]]+=weighted(x)
                dest.write(x)
    check(all(accepted[libs[r]]>0 for r in keep),'An expected library has zero selected evidence')
    pysam.index(str(out))
    return dict(seed=seed if prob<1 else None,probability=prob,bases_by_library=dict(accepted))
def run(d,c,arm,work):
    check(arm in arms(d),'Unknown trial')
    p=paths(d,c,arm)
    sex,libs=check_inputs(p,d,c)
    bam=p['bam']
    samp={'seed':None,'probability':1}
    if arm not in ('full','cnn'):
        bam=work/'trial.bam'
        samp=subset(p['bam'],c,arm,d,libs,bam)
    bed=work/'intervals.bed'
    bed.write_text(''.join(f'{c}\t{a}\t{b}\n' for a,b in regions(c,20000)))
    tool=Path(__file__).resolve().with_name('cohort_call_variants.py')
    args=[sys.executable,str(tool),'nuclear','--sample',d,'--sex',sex,'--chrom',c,
          '--reference',str(p['ref']),'--reference-manifest',str(p['manifest']),
          '--autosome-bed',str(bed),'--bam',str(bam),'--threads',os.environ.get('SLURM_CPUS_PER_TASK','8'),
          '--output-prefix',str(work/'pilot')]
    if arm=='cnn':args.append('--cnn-only')
    subprocess.run(args,check=True)
    trial=work/'pilot.normalized.vcf.gz'
    result=measure(d,c,p,trial)
    support={}
    if arm=='full' and d!='C40670':
        support=source_support(p,d,c,work,libs)
        check(sum(support.values())==sum(x['counts']['balanced_nocall'] for x in result),'Wrong source test total')
    return dict(donor=d,chrom=c,arm=arm,node=socket.gethostname(),sampling=samp,results=result,source_counts=support,
                invocation=load(work/'pilot.calling.json')['official_dry_run_command'])

def snps(tab,c,start,end):
    data={}
    complex_positions=set()
    count=Counter(records=0,missing=0,snps=0,pass_het=0)
    for f,overlap in with_overlap(tab.fetch(c,max(0,start-500),end+500)):
        w=row(f,9)
        if not (start<=w.pos<end):
            if w.pos<start<w.end:complex_positions.update(range(start,min(w.end,end)))
            continue
        count['records']+=1
        count['missing']+=int(w.gt is None)
        if overlap or len(w.alleles)!=2 or not all(x in ('A','C','G','T') for x in w.alleles) or w.alleles[0]==w.alleles[1]:
            complex_positions.update(range(w.pos,min(w.end,end)))
            continue
        fmt=dict(zip(f[8].split(':'),f[9].split(':')))
        dp=int(fmt['DP']) if fmt.get('DP','').isdigit() else None
        ad=fmt.get('AD','').split(',')
        bal=False
        if len(ad)==2 and all(n.isdigit() for n in ad):
            r,a=map(int,ad)
            bal=r+a>0 and 3*(r+a)<=10*a<=7*(r+a)
        gt=tuple(sorted(w.gt)) if w.gt else None
        st=('missing' if gt is None else 'filtered' if w.filt!='PASS' else
            'pass_het' if gt==(0,1) else 'pass_alt' if gt==(1,1) else 'pass_ref')
        count['snps']+=1
        count['pass_het']+=int(st=='pass_het')
        pl=fmt.get('PL','').split(',')
        best='unknown'
        if len(pl)==3 and all(x.isdigit() for x in pl):
            lk=list(map(int,pl))
            best=('homref','het','homalt')[lk.index(min(lk))] if lk.count(min(lk))==1 else 'tie'
        data[(w.pos,*w.alleles)]=(st,dp,bal,gt,w.filt,best)
    return data,complex_positions,count

def get_metrics(old,new,truth,mask,ambiguous):
    def hits(t):
        return {k for k,v in t.items() if v[0]=='pass_het'}
    previous=hits(old)
    current=hits(new)
    target=balanced_target(old)
    n=Counter(prev_snps=len(old),shared_snps=len(old.keys()&new.keys()),prev_pass_het=len(previous),
              kept=len(previous&current),lost=len(previous-current),added=len(current-previous),
              same_gt_filter=sum(old[k][3:5]==new[k][3:5] for k in old.keys()&new.keys()),
              balanced_nocall=len(target),recovered=len(target&current),trial_dp_sum=0,trial_dp_n=0)
    lo={k for k,v in old.items() if v[0]=='missing' and v[4]=='NoCall' and v[2] and v[1] is not None and 10<=v[1]<40}
    n.update(dict(balanced_nocall_dp10_39=len(lo),recovered_dp10_39=len(lo&current)))
    for s in ('missing','filtered','pass_alt','pass_ref','absent'):
        n['target_'+s]=0
    for k in target:
        v=new.get(k)
        if v is None:n['target_absent']+=1
        else:
            if v[0]!='pass_het':n['target_'+v[0]]+=1
            if v[1] is not None:
                n['trial_dp_sum']+=v[1]
                n['trial_dp_n']+=1
        n['baseline_PL_best_'+old[k][5]]+=1
    check(n['balanced_nocall']==n['recovered']+sum(x for k,x in n.items() if k.startswith('target_')),'Recovery accounting')
    if truth is not None:
        eligible=lambda key:key[0] not in ambiguous and mask.contains(key[0],key[0]+1)
        anchors={k for k in hits(truth) if eligible(k)}
        assess={k for k in current if eligible(k)}
        old_assess={k for k in previous if eligible(k)}
        n.update(dict(assembly_hets=len(anchors),prev_hits=len(previous&anchors),trial_hits=len(current&anchors),
                      prev_evaluable=len(old_assess),evaluable=len(assess),unsupported=len(assess-anchors),
                      prev_unsupported=len(old_assess-anchors),new_hit=len((current-previous)&anchors),
                      lost_hit=len((previous-current)&anchors),new_unsupported=len((assess-old_assess)-anchors),
                      target_evaluable=sum(eligible(k) for k in target),target_asm=len(target&anchors),
                      recovered_asm=len(target&anchors&current),recovered_unsupported=len((target&assess)-anchors)))
    return n, sorted([k[0] for k in target&current])
def measure(d,c,p,trial):
    import pysam
    from contextlib import ExitStack
    with ExitStack() as stack:
        def tab(path,idx,vcf=True):
            t=stack.enter_context(pysam.TabixFile(str(path),index=str(idx)))
            if vcf:check([h.split('\t')[9:] for h in t.header if h.startswith('#CHROM\t')]==[[d]],'Unexpected donor '+str(path))
            check(c in t.contigs,'Contig absent '+str(path))
            return t
        prod=tab(p['baseline'],p['idx'])
        test=tab(trial,str(trial)+'.tbi')
        if d=='C8861':
            asm=tab(p['asm'],p['asm_idx'])
            bed=tab(p['mask'],p['mask_idx'],False)
        records=[]
        recpos=[]
        for a,b in regions(c):
            old,_,_=snps(prod,c,a,b)
            new,_,cnt=snps(test,c,a,b)
            truth=mask=complex_pos=None
            if d=='C8861':
                truth,complex_pos,_=snps(asm,c,a,b)
                mask=Intervals([tuple(map(int,x.split('\t')[1:3])) for x in bed.fetch(c,a,b)])
                check(all(v[3] is not None and v[4]=='PASS' for v in truth.values()),'Unexpected assembly call')
            tally,selected=get_metrics(old,new,truth,mask,complex_pos)
            tally.update(cnt)
            recpos+=selected
            records.append(dict(start=a,end=b,counts=dict(tally)))
        check(sum(i['counts']['records'] for i in records)>0,'No trial calls in core regions')
        trial.with_name('recovered.private').write_text(json.dumps(recpos))
        return records

def pct(x,y):return round(100*x/y,4) if y else 'NA'
def enrich(n):
    z=dict(n)
    z.update(missing_pct=pct(n['missing'],n['records']),previous_retained_pct=pct(n['kept'],n['prev_pass_het']),
             recovery_pct=pct(n['recovered'],n['balanced_nocall']),same_gt_filter_pct=pct(n['same_gt_filter'],n['shared_snps']),
             avg_trial_dp_at_emitted_target=round(n['trial_dp_sum']/n['trial_dp_n'],3) if n['trial_dp_n'] else 'NA')
    if 'assembly_hets' in z:
        z.update(assembly_recall_pct=pct(n['trial_hits'],n['assembly_hets']),
                 production_recall_pct=pct(n['prev_hits'],n['assembly_hets']),
                 assembly_support_pct=pct(n['trial_hits'],n['evaluable']),
                 production_support_pct=pct(n['prev_hits'],n['prev_evaluable']),
                 target_asm_recall_pct=pct(n['recovered_asm'],n['target_asm']))
    return z

def table(path,rows):
    if not rows:return
    keys=list(dict.fromkeys(k for r in rows for k in r))
    with path.open('w',newline='') as out:
        w=csv.DictWriter(out,fieldnames=keys,delimiter='\t',lineterminator='\n',restval='NA')
        w.writeheader()
        w.writerows(rows)

def render(units,out):
    windows=[]
    totals=defaultdict(Counter)
    arm_counts=Counter()
    recovered={}
    baseline={}
    for (d,c,arm),(wd,z) in sorted(units.items()):
        check((d,c,arm)==(z['donor'],z['chrom'],z['arm']),'Wrong trial key')
        check([(r['start'],r['end']) for r in z['results']]==regions(c),'Wrong regions')
        recovered[d,c,arm]=set(load(wd/'recovered.private'))
        n=Counter()
        for r in z['results']:
            u=r['counts']
            fixed=(u['balanced_nocall'],u['prev_pass_het'],u.get('assembly_hets'))
            check(baseline.setdefault((d,c,r['start']),fixed)==fixed,'Different baseline counts')
            n.update(u)
            windows.append(dict(donor=d,arm=arm,chrom=c,start=r['start'],end=r['end'],node=z['node'],
                                fraction=z['sampling']['probability'],**enrich(Counter(u))))
        check(n['recovered']==len(recovered[d,c,arm]),'Incorrect local recovery count')
        totals[d,arm].update(n)
        arm_counts[d,arm]+=1
    support=defaultdict(Counter)
    for (d,c,arm),hit in recovered.items():
        if d=='C40670' or (d,c,'full') not in units:continue
        wd,full=units[d,c,'full']
        screened=load(wd/'support.private')
        check(hit.issubset({pos for pos,label in screened}),'Recovery outside target set')
        for pos,label in screened:
            support[d,c,arm,label].update(dict(sites=1,recovered=int(pos in hit)))
    table(out/'recovery_by_source_support.tsv',[dict(donor=d,chrom=c,arm=arm,support=label,**n,
             recovery_pct=pct(n['recovered'],n['sites'])) for (d,c,arm,label),n in sorted(support.items())])
    rows=[]
    replication=[]
    for (d,arm),n in totals.items():
        rows.append(dict(donor=d,arm=arm,autosomes=arm_counts[d,arm],**enrich(n)))
        if arm=='full':continue
        control='pool35a' if arm=='pool35b' else 'project' if arm=='project_match' else 'omit_s' if arm=='omit_s_match' else 'full'
        g=Counter()
        for c in STARTS:
            if (d,c,arm) not in recovered or (d,c,control) not in recovered:continue
            a,b=recovered[d,c,arm],recovered[d,c,control]
            g.update(dict(autosomes=1,arm_only=len(a-b),control_only=len(b-a),both=len(a&b),either=len(a|b)))
        if g:replication.append(dict(donor=d,arm=arm,control=control,**g,intersection_pct=pct(g['both'],g['either'])))
    table(out/'trial_counts.tsv',rows)
    table(out/'by_window.tsv',windows)
    table(out/'paired_recovery.tsv',replication)
    with (out/'caller_comparisons.md').open('w') as f:
        print('# Bounded WGS comparisons\n',file=f)
        print('Only compare arms with all four autosomes. Start with full against the stored calls. A different full result requires investigation before attributing changes to depth or source.\n',file=f)
        print('| Donor | Trial | Autosomes | Balanced no-calls | Recovered PASS het | Retained old PASS het (%) | C8861 assembly recall (%) | C8861 assembly support (%) |',file=f)
        print('|---|---|---:|---:|---:|---:|---:|---:|',file=f)
        for r in rows:
            print('| '+' | '.join(str(r.get(k,'NA')) for k in ('donor','arm','autosomes','balanced_nocall','recovered','previous_retained_pct','assembly_recall_pct','assembly_support_pct'))+' |',file=f)
        print('\nSee methods/experiment.py for model settings and denominators. C8861 is the only donor with an assembly comparator here. Recovery in other donors is a candidate change. A lower fraction missing among emitted records is insufficient evidence on its own.',file=f)

def source_support(p,d,c,work,libs):
    """For the fixed high-depth no-call set, score each physical library in the original pool."""
    import pysam, fingerprint
    groups={r:(l,l) for r,l in libs.items()}
    sources=sorted(set(libs.values()))
    check(len(sources)=={'C8861':4,'C3649':6,'C40280':4}[d],'Unexpected physical source count')
    tested=[]
    with pysam.AlignmentFile(str(p['bam']),'rb',index_filename=str(p['bai'])) as bam, \
         pysam.TabixFile(str(p['baseline']),index=str(p['idx'])) as tab:
        for a,b in regions(c):
            old,_,_=snps(tab,c,a,b)
            for (pos,ref,alt) in sorted(balanced_target(old)):
                counts,capped=fingerprint.pile(bam,c,pos+1,ref,alt,groups,sources)
                calls={s:fingerprint.call(*v,capped) for s,v in counts.items()}
                n=sum(v=='het' for v in calls.values())
                hom=sum(v in ('hom_alt','hom_ref') for v in calls.values())
                label=('contains_homozygote' if hom else 'all_sources_het' if n==len(sources) else
                       'two_or_more_het' if n>=2 else 'single_het' if n==1 else 'no_confident_calls')
                tested.append([pos,label])
    (work/'support.private').write_text(json.dumps(tested))
    return dict(Counter(l for _,l in tested))

def balanced_target(old):
    return {k for k,v in old.items() if v[0]=='missing' and v[4]=='NoCall' and v[2] and v[1] is not None and 40<=v[1]<120}
