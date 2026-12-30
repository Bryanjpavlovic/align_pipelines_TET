"""C40670 RG-resolved depth and BAF scan. Only aggregates leave this worker.

Windows use zero-based half-open coordinates. Raw aligned bases before mate
overlap correction give a low-MAPQ proxy, not a unique-mappability mask.
Depth uses reference-aligned matches/mismatches only. No indel padding.
"""
from pathlib import Path
from bisect import bisect_left
from array import array
import csv
import json
import hashlib

PANEL = Path('/mnt/beegfs/genomes_annotations/Tet_panel_Phasing')
JOBS = PANEL/'production/Session02_chimp/jobs'
VERSION = 'production_20261203_57686cba8e'
SAMPLE = 'C40670'
W = 250000
RGS = (['C40670.BP14543__WGS_25_S28_L005__001'] +
       [f'C40670.BPAP08_230830__WGS_25_S9_L{i:03}__001' for i in range(5, 9)] +
       ['C40670.RMAP07_RM12218__WGS_25_S36_L003__001'])
DELIVERY = {rg: rg.split('.',1)[1].split('__')[0] for rg in RGS}
DELIVERY['ALL'] = 'ALL'


def paths(chrom):
    agg = JOBS/'aggregate_C40670/outputs'
    final = JOBS/'phase_final_C40670/outputs'
    bam = agg/'products/C40670'/VERSION/'donor.bam'
    ref = PANEL/'resources/references/chimp/reference.fa'
    vcf = final/'products/nuclear/candidate.vcf.gz'
    return dict(bam=bam, bai=Path(str(bam)+'.bai'), fasta=ref, fai=Path(str(ref)+'.fai'),
                vcf=vcf, csi=Path(str(vcf)+'.csi'), summary=vcf.with_name('summary.json'),
                aggregate=agg/'artifact.json', final=final/'artifact.json')


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def markers(files, chrom, seq):
    import pysam
    summary = json.loads(files['summary'].read_bytes())
    require(summary['version']==VERSION and summary['sample']==SAMPLE and summary['complete_nuclear'],
            'Wrong final summary or incomplete product')
    expected = summary['contigs'][chrom]
    pos, alleles = [], []
    digest = hashlib.sha256()
    count = 0
    with pysam.TabixFile(str(files['vcf']), index=str(files['csi'])) as f:
        require([x.split('\t')[9:] for x in f.header if x.startswith('#CHROM\t')]==[[SAMPLE]],
                'Wrong final VCF sample')
        for line in f.fetch(chrom):
            count += 1
            digest.update((line+'\n').encode())
            fields = line.split('\t')
            r, a = fields[3:5]
            if fields[6]!='PASS' or len(r)!=1 or len(a)!=1 or r not in 'ACGT' or a not in 'ACGT' or r==a:
                continue
            fmt = dict(zip(fields[8].split(':'),fields[9].split(':')))
            if fmt['PHS']=='INELIGIBLE' or fmt['GT'] not in ('0/1','1/0','0|1','1|0'):
                continue
            x = int(fields[1])-1
            require(fields[0]==chrom and 0<=x<len(seq) and (not pos or x>pos[-1]) and seq[x]==ord(r),
                    'Invalid het coordinates or reference mismatch')
            pos.append(x)
            alleles.append((r,a))
    require(count==expected['records'] and digest.hexdigest()==expected['records_sha256'],
            'Final VCF record digest or count mismatch')
    return pos, alleles


def minus(blocks, older):
    # Both lists are reference coordinates, sorted by alignment position.
    i = 0
    output = []
    for s,e in blocks:
        while i<len(older) and older[i][1]<=s:
            i+=1
        j=i
        while j<len(older) and older[j][0]<e:
            lo,hi=older[j]
            if s<lo:
                output.append((s,lo))
            s=max(s,hi)
            j+=1
        if s<e:
            output.append((s,e))
    return output


def add_bins(bins, blocks):
    for lo,hi in blocks:
        while lo<hi:
            j=lo//W
            end=min(hi,(j+1)*W)
            bins[j]+=end-lo
            lo=end


def observe(read, first, end, pos, alleles, refs, alts, skip):
    # CIGAR query offsets include soft clips and insertions. Hard clips and
    # pads consume neither aligned bases nor sequence in the BAM record.
    seen=[]
    q=read.query_sequence
    quals=read.query_qualities
    if q is None or quals is None:
        return seen
    r0=read.reference_start
    q0=0
    i=first
    for op,size in read.cigartuples:
        if op in (0,7,8):
            while i<end and pos[i]<r0+size:
                if pos[i]>=r0 and i not in skip:
                    off=q0+pos[i]-r0
                    if quals[off]>=20:
                        if q[off]==alleles[i][0]:
                            refs[i]+=1
                            seen.append(i)
                        elif q[off]==alleles[i][1]:
                            alts[i]+=1
                            seen.append(i)
                i+=1
            q0+=size
            r0+=size
        elif op in (1,4):
            q0+=size
        elif op in (2,3):
            r0+=size
        elif op not in (5,6):
            raise ValueError('Unsupported CIGAR operation')
        if i==end:
            break
    return seen


def tally(src,chrom,length,pos,alleles):
    n=(length+W-1)//W
    # raw mapped bases, raw low-MAPQ bases, high-quality deduplicated
    # aligned bases, and two allele-count vectors indexed by shared markers.
    data={rg:([0]*n,[0]*n,[0]*n,array('I',[0])*len(pos),array('I',[0])*len(pos)) for rg in RGS}
    pending={}
    sentinel=length+1000
    cursor=0
    prev=-1
    next_sweep=0
    for read in src.fetch(chrom):
        flag=read.flag
        if flag & 3844:
            continue
        start=read.reference_start
        stop=read.reference_end
        if start<prev or not start<stop<=length:
            raise ValueError('Unsorted or out-of-bounds BAM alignment')
        prev=start
        if start>=next_sweep:
            pending={k:v for k,v in pending.items() if v[0]>=start}
            next_sweep=start+50000
        rg=read.get_tag('RG')
        raw,low,hi,refs,alts=data[rg]
        blocks=read.get_blocks()
        if not blocks:
            continue
        add_bins(raw,blocks)
        if read.mapping_quality<20:
            add_bins(low,blocks)
            continue
        skip=()
        save=None
        other=None
        if flag & 1 and not (flag & 8) and read.next_reference_id==read.reference_id:
            mate=read.next_reference_start
            if mate<=start:
                other=pending.pop((rg,read.query_name),None)
                if other is not None:
                    if other[0]!=start or other[3]==bool(flag&64):
                        raise ValueError('Ambiguous mate identity in RG')
                    skip=other[2]
            if other is None and start<=mate<stop:
                save=(rg,read.query_name)
        add_bins(hi,minus(blocks,other[1]) if other is not None else blocks)
        while cursor<len(pos) and pos[cursor]<start:
            cursor+=1
        seen=()
        if cursor<len(pos) and pos[cursor]<stop:
            end=bisect_left(pos,stop,cursor)
            seen=observe(read,cursor,end,pos,alleles,refs,alts,skip)
        if save is not None:
            pending[save]=(mate,blocks,seen,bool(flag&64))
    require(all(sum(d[2])>0 for d in data.values()), 'A read group had no usable alignment on this chromosome')
    data['ALL']=tuple([sum(vs) for vs in zip(*(d[k] for d in data.values()))] for k in range(5))
    return data



def ratio(a,b):
    return a/b if b else None


def summarize(chrom,seq,pos,data,out):
    n=(len(seq)+W-1)//W
    totals=[]
    windows=[]
    histogram=[]
    acgt=[]
    gc=[]
    for j in range(n):
        s=seq[j*W:(j+1)*W]
        gc.append(s.count(b'C')+s.count(b'G'))
        acgt.append(s.count(b'A')+s.count(b'T')+gc[-1])
    for rg in ['ALL',*RGS]:
        raw,low,hi,refs,alts=data[rg]
        threshold=10 if rg=='ALL' else 3
        hist=[0]*20
        # eligible, assessed, ref, alt, absolute deviation, balanced, skewed
        hits=[[0,0,0,0,0.,0,0] for j in range(n)]
        for x,r,a in zip(pos,refs,alts):
            v=hits[x//W]
            v[0]+=1
            count=r+a
            if count<threshold:
                continue
            v[1]+=1
            v[2]+=r
            v[3]+=a
            v[4]+=abs(a/count-.5)
            v[5]+=2*count<=a*5<=3*count
            v[6]+=4*a<=count or 4*a>=3*count
            hist[min(19,(20*a)//count)]+=1
        for j in range(n+1):
            if j<n:
                start=j*W
                end=min(len(seq),start+W)
                g,c,rb,lb,hb=gc[j],acgt[j],raw[j],low[j],hi[j]
                cand,k,r,a,ab,b,s=hits[j]
            else:
                start,end=0,len(seq)
                g,c,rb,lb,hb=sum(gc),sum(acgt),sum(raw),sum(low),sum(hi)
                cand,k,r,a,ab,b,s=map(sum,zip(*hits))
                require(k==sum(hist),'Histogram total mismatch')
            rec=dict(chrom=chrom,start=start,end=end,rg=rg,delivery=DELIVERY[rg],
                     length=end-start,acgt_bp=c,gc_fraction=ratio(g,c),aligned_bp=hb,
                     low_mapq_fraction=ratio(lb,rb),depth=hb/(end-start),depth_acgt=ratio(hb,c),
                     het_sites=k,ref_reads=r,alt_reads=a,alt_fraction=ratio(a,r+a),
                     abs_imbalance=ratio(ab,k),balanced_sites=b,skewed_sites=s,
                     candidate_sites=cand,raw_aligned_bp=rb,low_mapq_bp=lb,min_het_observations=threshold)
            (windows if j<n else totals).append(rec)
        for i,v in enumerate(hist):
            histogram.append(dict(chrom=chrom,rg=rg,delivery=DELIVERY[rg],bin_lo=i/20,bin_hi=(i+1)/20,sites=v))
    require(totals[0]['aligned_bp']==sum(r['aligned_bp'] for r in totals[1:]),'Pooled read-group mismatch')
    for f,rows in (('windows.tsv',windows),('balance.tsv',histogram)):
        with (out/f).open('x',newline='') as fh:
            w=csv.DictWriter(fh,fieldnames=list(rows[0]),delimiter='\t',lineterminator='\n')
            w.writeheader()
            w.writerows(rows)
    return dict(chrom=chrom,length=len(seq),rows=totals,windows_file='windows.tsv',
                histogram_file='balance.tsv',window_bp=W)


def run(chrom,out):
    """One indexed pass per chromosome. Write no alignments or single-site records."""
    import pysam
    files=paths(chrom)
    for key,op,roles in [('aggregate','aggregate',{'bam':'bam','bai':'bam_index'}),
                         ('final','gather',{'vcf':'vcf','csi':'csi','summary':'summary'})]:
        a=json.loads(files[key].read_bytes())
        require(a['status']=='complete' and a['operation']==op and a['sample']==SAMPLE and
                a['version']==VERSION and Path(a['reference'])==files['fasta'], 'Wrong '+key+' artifact')
        sizes={x['path']:x['bytes'] for x in a['files']}
        for name,role in roles.items():
            p=files[name]
            require(str(p)==a['outputs'][role] and p.stat().st_size==sizes[str(p)],'Changed input '+str(p))
    with pysam.FastaFile(str(files['fasta']),filepath_index=str(files['fai'])) as f:
        seq=f.fetch(chrom).upper().encode('ascii')
    pos,alleles=markers(files,chrom,seq)
    print(chrom,len(seq),'bp,',len(pos),'eligible heterozygous SNVs',flush=True)
    with pysam.AlignmentFile(str(files['bam']),'rb',index_filename=str(files['bai']),require_index=True) as src:
        require(src.get_reference_length(chrom)==len(seq),'Wrong chromosome length')
        groups=src.header.to_dict()['RG']
        require(len(groups)==len(RGS) and {g['ID'] for g in groups}==set(RGS) and
                all(g.get('SM')==SAMPLE for g in groups),'Unexpected read groups or sample identity')
        data=tally(src,chrom,len(seq),pos,alleles)
    return summarize(chrom,seq,pos,data,Path(out))

