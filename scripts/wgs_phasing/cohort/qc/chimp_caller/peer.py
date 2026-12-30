"""Targeted peer depth and unselected Western-marker balance for C40670."""
from pathlib import Path
from collections import Counter, defaultdict
from statistics import median
from bisect import bisect_left
import csv, gzip, hashlib, json

BASE=Path('/mnt/beegfs/genomes_annotations/Tet_panel_Phasing')
VERSION='production_20261203_57686cba8e'
REFERENCE='038a267b01639f7f97dd42ee0102fc0ed1a5f4284e1789460ac09221c3cde194'
TARGET='CM054449.2'
DONORS=('C40670','C3624','C8919','C4955','C3651')
W=250000
COUNTS={'CM054449.2':419857,'CM054443.2':514947,'CM054445.2':456246,'CM054447.2':501441,'CM054450.2':319516}
WEST=set(('PR01227 PR01223 PR00512 PR01225 PR01228 PR01100 AG18357_3 AG18358_4 '
          'AG18354_5 AG18359_7 AG18355_8 AG18353_9 AG18361_10 AG18360_11 AG06939_13').split())
TASKS=[(d,c) for d in DONORS for c in COUNTS]
# Paired windows from the prior lane audit. Control index per target window
# in target start order. Thousands digit indexes the control chromosome.
_CODES="""
1034 3070 2081 1053 1312 1202 4292 1540 1496 1414 4294 3297 2044 2180
1498 1254 2269 2097 1252 3519 4309 2369 3502 3197 3429 4166 3068 2423
3190 1118 2425 3350 2416 2349 1408 1335 1332 1426 3167 4186 3196 1236
3214 1409 2155 1300 1092 1423 3205 1390 3292 4347 1446 2381 3209 3495
2459 4300 1043 1083 4203 3118 2073 1331 4354 3092 1416 1322 3286 3430
2138 1422 3467 1376 1104 3404 1249 4251 2432 2335 2282 1334 3259 3346
2341 3349 3225 2141 1128 3065 3348 3379 1404 3385 1170 3382 2257 3227
4153 4157 1432 2442 3443 1123 1371 1114 1363 3230 3169 3094 4113 3403
3273 1171 1421 3177 2443 2401 2303 2436 4285 3213 3250 2156 3508 3507
3304 4204 3298 3516 3206 1099 3287 3233 3210 1442 4180 4254 3301 2328
4035 2118 3242 1383 3413 1389 3302 4042 2451 2397 4045 2103 4139 2149
2354 4036 2270 3373 4144 3325 4344 1362 4145 1129 1149 1247 3537 2334
2069 1173 4194 2259 2108 2261 2437 4046 4095 4253 2196 3563 1500 4240
3460 2068 4189 4313 3236 3363 3469 3244 3312 1410 1436 4212 2169 1238
4149 2159 1472 3476 4288 1305 3529 2446 4206 3203 3408 2386 2207 2314
1514 4363 3114 1098 1297 4132 3539 3113 1470 4272 4176 1491 1067 2268
4038 2195 2024 1485 2316 1528 4338 1529 1323 3518 4332 3322 1447 3490
2457 1360 3338 1080 1348 3107 2129 1076 2075 1097 3277 3452 3164 3376
3464 3171 1372 3454 1140 3365 1427 3168 1369 3156 3247 2360 2412 3337
1112 1180 3262 1433 3300 2447 2204 2333 2405 1451 4197 2065 1532 3477
2168 1282 2022 2105 2178 4322 4104 3423 1537 3129 3485 1482 1292 3100
2125 1477 1095 1530 1464 2158 1153 2026 3115 4130 3111 1511 4281 4179
4361 4037 2206 3291 2085 3424 2236 4239 1198 4262 2035 3546 4093 1193
4278 4236 1086 4029 4327 3542 4128 4320 1264 1293 3084 1094 2181 2330
2012 3565 2017 2006 2009 1022 1021
"""
PAIRS={i+72:(tuple(COUNTS)[code//1000],code%1000) for i,code in enumerate(map(int,_CODES.split()))}

def check(ok,why):
    if not ok:
        raise ValueError('peer screen '+why)

def bins(c):
    return sorted(PAIRS if c==TARGET else [j for chrom,j in PAIRS.values() if chrom==c])

def paths(donor,chrom):
    check((donor,chrom) in TASKS,'unexpected unit')
    agg=BASE/'production/Session02_chimp/jobs'/('aggregate_'+donor)/'outputs'
    bam=agg/'products'/donor/VERSION/'donor.bam'
    ref=BASE/'resources/references/chimp/reference.fa'
    return dict(bam=bam,bai=Path(str(bam)+'.bai'),aggregate=agg/'artifact.json',
                fasta=ref,fai=Path(str(ref)+'.fai'),
                panel=BASE/'resources/panels/chimp/western'/chrom/'panel.vcf.gz')

def markers(path,c):
    # Fixed common panel markers, independent of all target data.
    choices={j:{} for j in bins(c)}
    seen=set()
    count=0
    header=False
    dose={'0|0':0,'1|0':1,'0|1':1,'1|1':2,'0/0':0,'1/0':1,'0/1':1,'1/1':2}
    with gzip.open(path,'rt') as f:
        for line in f:
            if line.startswith('##'):continue
            r=line.rstrip().split('\t')
            if line.startswith('#CHROM'):
                check(set(r[9:])==WEST and len(r)==24,'Western panel members')
                header=True
                continue
            check(header and r[0]==c and len(r)==24,'panel shape')
            count+=1
            x=int(r[1])-1
            j=x//W
            if j not in choices:continue
            if x in seen:
                choices[j].pop(x,None)
                continue
            seen.add(x)
            ref,alt=r[3:5]
            if r[6] not in ('.','PASS') or len(ref)!=1 or len(alt)!=1 or ref not in 'ACGT' or alt not in 'ACGT' or ref==alt:continue
            check(r[8].split(':')[0]=='GT','panel FORMAT')
            calls=[dose.get(a.partition(':')[0],-1) for a in r[9:]]
            if -1 not in calls and 6<=sum(calls)<=24:
                choices[j][x]=(ref,alt)
    check(count==COUNTS[c] and any(choices.values()),'panel marker count')
    for j,s in choices.items():
        keep=sorted(s,key=lambda x:hashlib.blake2b(f'{c}:{x}'.encode(),digest_size=8).digest())[:96]
        choices[j]={x:s[x] for x in sorted(keep)}
    return choices

def scan(bam,c,j,seq,sites):
    start=j*W
    end=start+W
    acgt=sum(seq.count(s) for s in 'ACGT')
    check(len(seq)==W and acgt>=.95*W,'unexpected reference window')
    for x,(r,a) in sites.items():
        check(seq[x-start]==r,'panel REF mismatch')
    pos=sorted(sites)
    fragments={x:{} for x in pos}
    total=low=depth=0
    pending={}
    sweep=start
    for read in bam.fetch(c,start,end):
        if read.flag & 0xF04:continue
        left,right=read.reference_start,read.reference_end
        if right is None or left>=right: continue
        blocks=[(max(a,start),min(b,end)) for a,b in read.get_blocks() if a<end and b>start]
        size=sum(b-a for a,b in blocks)
        total+=size
        if read.mapping_quality<20:
            low+=size
            continue
        depth+=size
        # Merge overlapping aligned portions of mates at the window edges too.
        if left>=sweep:
            pending={k:v for k,v in pending.items() if v[0]>=left}
            sweep=left+20000
        if read.flag&1 and not read.flag&8 and read.next_reference_id==read.reference_id:
            mate=read.next_reference_start
            if mate<right:
                key=(read.get_tag('RG'),read.query_name)
                prior=pending.pop(key,None) if mate<=left else None
                if prior is not None:
                    check(prior[0]==left and prior[1]!=bool(read.flag&64),'mate mismatch')
                    depth-=sum(max(0,min(b,d)-max(a,t)) for a,b in blocks for t,d in prior[2])
                elif left<=mate<right:
                    pending[key]=(mate,bool(read.flag&64),blocks)
        i=bisect_left(pos,left)
        if i>=len(pos) or pos[i]>=right or read.mapping_quality==255:continue
        q,quals=read.query_sequence,read.query_qualities
        if not q or quals is None:continue
        key=(read.get_tag('RG'),read.query_name)
        ro=left
        qo=0
        for op,n in read.cigartuples:
            if op in (0,7,8):
                while i<len(pos) and pos[i]<ro+n:
                    x=pos[i]
                    if x>=ro:
                        p=qo+x-ro
                        if 20<=quals[p]<255 and q[p] in 'ACGT':
                            f=fragments[x]
                            if len(f)<2001:
                                f[key]=q[p] if f.get(key,q[p])==q[p] else None
                    i+=1
                ro+=n
                qo+=n
            elif op in (1,4):qo+=n
            elif op in (2,3):ro+=n
            elif op not in (5,6):raise ValueError('unexpected CIGAR')
            if i>=len(pos) or pos[i]>=right:break
    hist=Counter()
    for x,f in fragments.items():
        if len(f)>2000:
            hist[('capped',-1,-1)]+=1
            continue
        ref,alt=sites[x]
        good=[(k,v) for k,v in f.items() if v in (ref,alt)]
        n=len(good)
        other=sum(v is not None and v not in (ref,alt) for v in f.values())
        hist[('observed',n,sum(v==alt for k,v in good))]+=1
        if n<24 or 20*other>n+other:continue
        ranked=sorted(good,key=lambda a:hashlib.blake2b(repr((c,x,a[0])).encode(),digest_size=8).digest())
        hist[('fixed',24,sum(v==alt for k,v in ranked[:24]))]+=1
    check(sum(n for (k,_,_),n in hist.items() if k!='fixed')==len(pos),'site total')
    row=dict(chrom=c,start=start,end=end,acgt_bp=acgt,gc=(seq.count('C')+seq.count('G'))/acgt,
             depth=depth/acgt,low_mapq=low/total if total else 1.,markers=len(pos),
             capped=hist[('capped',-1,-1)],fixed_sites=sum(n for (k,_,_),n in hist.items() if k=='fixed'))
    return row,hist

def write(path,rows):
    if not rows:return
    with path.open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t',lineterminator='\n')
        w.writeheader()
        w.writerows(rows)

def run(donor,chrom,workdir):
    import pysam
    p=paths(donor,chrom)
    a=json.loads(p['aggregate'].read_bytes())
    check(a['sample']==donor and a['version']==VERSION and a['status']=='complete' and
          a['operation']=='aggregate' and a['reference_manifest_sha256']==REFERENCE and
          Path(a['reference'])==p['fasta'],'aggregate receipt')
    sizes={r['path']:r['bytes'] for r in a['files']}
    for name,label in [('bam','bam'),('bai','bam_index')]:
        check(str(p[name])==a['outputs'][label] and p[name].stat().st_size==sizes[str(p[name])]>0,'input '+name)
    sel=markers(p['panel'],chrom)
    rows=[]
    hist=[]
    with pysam.AlignmentFile(str(p['bam']),'rb',index_filename=str(p['bai']),require_index=True,threads=2) as bam, \
         pysam.FastaFile(str(p['fasta']),filepath_index=str(p['fai'])) as ref:
        check(bam.check_index() and bam.get_reference_length(chrom)==ref.get_reference_length(chrom),'contig or index')
        check({x['SM'] for x in bam.header.to_dict()['RG']}=={donor},'donor identity')
        for j in bins(chrom):
            row,h=scan(bam,chrom,j,ref.fetch(chrom,j*W,(j+1)*W).upper(),sel[j])
            rows.append(dict(donor=donor,**row))
            for (mode,n,k),v in sorted(h.items()):
                hist.append(dict(donor=donor,chrom=chrom,start=j*W,mode=mode,fragments=n,alt=k,sites=v))
    check(any(r['depth']>0 for r in rows) and hist,'no usable data')
    write(Path(workdir)/'windows.tsv',rows)
    write(Path(workdir)/'counts.tsv',hist)
    return dict(donor=donor,chrom=chrom,windows=len(rows),markers=sum(r['markers'] for r in rows),
                fixed_sites=sum(r['fixed_sites'] for r in rows))

def render(units,outdir):
    out=Path(outdir)
    out.mkdir(parents=True,exist_ok=True)
    windows={}
    freq=defaultdict(Counter)
    obs=Counter()
    check(len(PAIRS)==len(set(PAIRS.values()))==343,'pair design')
    for (d,c),(folder,m) in sorted(units.items()):
        check((d,c) in TASKS and m['donor']==d and m['chrom']==c and m['windows']==len(bins(c)),'unit key')
        with (Path(folder)/'windows.tsv').open() as f:
            for r in csv.DictReader(f,delimiter='\t'):
                j=int(r['start'])//W
                check((d,c,j) not in windows and r['donor']==d and r['chrom']==c and j in bins(c),'window mismatch')
                windows[d,c,j]=r
        with (Path(folder)/'counts.tsv').open() as f:
            for r in csv.DictReader(f,delimiter='\t'):
                j=int(r['start'])//W
                check((d,c,j) in windows and r['donor']==d and r['chrom']==c,'histogram mismatch')
                if r['mode']=='fixed':
                    freq[d,c,j][int(r['alt'])]+=int(r['sites'])
                else:
                    obs[d,c,j]+=int(r['sites'])
                del r['start']
                count=int(r.pop('sites'))
                freq['observed'][tuple(r.values())]+=count
        for j in bins(c):
            check(obs[d,c,j]==int(windows[d,c,j]['markers']) and
                  sum(freq[d,c,j].values())==int(windows[d,c,j]['fixed_sites']),'marker totals')
    write(out/'windows.tsv',list(windows.values()))
    write(out/'panel_depth_counts.tsv',[dict(donor=d,chrom=c,mode=t,fragments=n,alt=a,sites=v)
         for (d,c,t,n,a),v in sorted(freq['observed'].items())])
    lines=['# C40670 and same-window peer comparison','',f'{len(units)} of {len(TASKS)} units available. Only ratios with all five donors measured are shown.','']
    paired=[]
    dist=defaultdict(Counter)
    for i,(control,k) in PAIRS.items():
        keys=[(d,c,j) for d in DONORS for c,j in ((TARGET,i),(control,k))]
        if not all(key in windows for key in keys):continue
        for c,j in ((TARGET,i),(control,k)):
            check(len({(windows[d,c,j]['markers'],windows[d,c,j]['gc']) for d in DONORS})==1,'donors on different window grids')
        clean=all(float(windows[key]['low_mapq'])<=.10 and float(windows[key]['depth'])>0 for key in keys)
        row=dict(target_start=i*W,control=control,control_start=k*W,usable=int(clean),
                 gc_delta=float(windows[DONORS[0],TARGET,i]['gc'])-float(windows[DONORS[0],control,k]['gc']))
        for d in DONORS:
            a=float(windows[d,TARGET,i]['depth'])
            b=float(windows[d,control,k]['depth'])
            row[d]=a/b if b>0 else None
            if clean:
                dist[d,'target'].update(freq[d,TARGET,i])
                dist[d,'control'].update(freq[d,control,k])
        row['peer_median']=median(row[d] for d in DONORS[1:]) if clean else None
        row['C40670_over_peers']=row[DONORS[0]]/row['peer_median'] if clean else None
        paired.append(row)
    write(out/'paired_depth.tsv',paired)
    keep=[r for r in paired if r['usable']]
    lines.append(f'{len(keep)} of {len(paired)} available pairs passed common coverage and mapping checks. The full design contains 343 pairs.')
    summary=[]
    if keep:
        lines+=['','| Group | Median target / control | Above 1.10 | Pairs |','|---|---:|---:|---:|']
        for d in (*DONORS,'peer_median','C40670_over_peers'):
            med=median(r[d] for r in keep)
            n=sum(r[d]>1.1 for r in keep)
            summary.append(dict(group=d,pairs=len(keep),median_ratio=med,above_110=n))
            lines.append(f'| {d} | {med:.4f} | {n} | {len(keep)} |')
        lines+=['','C40670_over_peers divides the C40670 ratio by the median of four peer ratios within each pair before summarizing.','',
                '| Donor | Region | SNPs at 24 fragments | Both alleles ≥3 | Minor count 6–9 among both ≥3 | Minor count 10–12 among both ≥3 |',
                '|---|---|---:|---:|---:|---:|']
        for (d,group),h in sorted(dist.items()):
            mixed=sum(n for a,n in h.items() if min(a,24-a)>=3)
            def rate(lo,hi):
                n=sum(n for a,n in h.items() if lo<=min(a,24-a)<=hi)
                return f'{n/mixed:.2%}' if mixed else 'NA'
            lines.append(f'| {d} | {group} | {sum(h.values())} | {mixed} | {rate(6,9)} | {rate(10,12)} |')
    write(out/'depth_summary.tsv',summary)
    write(out/'fixed24.tsv',[dict(donor=d,region=group,ref=24-a,alt=a,sites=h[a])
                              for (d,group),h in sorted(dist.items()) for a in range(25)])
    lines+=['','## Methods and limits','',
        'We used the 343 consecutive 250 kb CM054449.2 windows at 18,000,000–103,750,000 bp retained by the earlier C40670 audit. Coordinates start at zero and exclude the right boundary. Each has a distinct full-width control from CM054443.2, CM054445.2, CM054447.2 or CM054450.2. We selected these chromosomes after observing near-baseline medians in C40670, so this follow-up tests specificity and does not independently discover the interval. We do not infer breakpoints.',
        '',
        'The fixed matches use the previous pooled lane/windows.tsv with valid GC-adjusted depth. In descending order of |GC − 0.415| + low-MAPQ fraction, each target takes the unused control minimizing (GC difference / 0.007)² + (low-MAPQ difference / 0.02)². We use identical windows for every donor. The four comparator donors are production samples without the flagged C3647 and C3649 timing sources. They need not be unrelated or independently validated for copy number.',
        '',
        'We count aligned M, = and X bases from the indexed production BAM after excluding SAM flags 0xF04, requiring MAPQ ≥20 and counting overlapping mates once per read group and name. Depth divides by reference A/C/G/T bases. Paired summaries require positive depth and ≤10% raw aligned bases below MAPQ 20 in both windows of every donor. BAM depth includes MAPQ 255 for continuity with the previous audit. The 1.10 ratio is descriptive.',
        '',
        'Panel selection never uses any donor VCF. We take up to 96 distinct Western-panel biallelic SNPs per window with PASS or unset filter, unique coordinates, all 15 genotypes called and alternate count 6–24 of 30. We rank by BLAKE2b of chromosome and position. For balance we also exclude MAPQ 255, require BQ 20–254, and collapse matching read-group/name observations, removing conflicting fragments. Markers above 2,000 observed fragment keys are counted as capped. Observed histograms include zero depth. The fixed analysis requires ≥24 REF or ALT fragments and ≤5% other alleles, then takes the first 24 fragments by a deterministic hash independent of the base. The 25-bin distributions include both homozygote tails. The mixed subset is descriptive and conditions on observed alleles.',
        '',
        'The panel and depth filters still select sites. A sample-specific ratio supports further review of copy number, library and mapping effects. Balance bins overlap at finite depth. Neither a depth difference nor these bins establish copy number or mosaicism. No genotypes, phase sets or production files were modified.']
    (out/'peer.md').write_text('\n'.join(lines)+'\n')
    return dict(units=len(units),pairs=len(paired),usable=len(keep),summary=summary)
