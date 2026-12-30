"""Matched C8861 callers, selective rescue and common read phase."""
from collections import Counter
import math
import os
from pathlib import Path
import re
import socket
import subprocess
from time import monotonic

from cmp_alleles import with_overlap, row
import inputs
import hc
import score

PAD = 300
B = score.BLOCK
FLANK = 5000
HET = (0, 1)


def balanced(fmt):
    ad = fmt.get('AD', '.').split(',')
    if len(ad) != 2 or not all(x.isdigit() for x in ad):
        return False
    r, a = map(int, ad)
    return r + a >= 20 and 3 * (r+a) <= 10*a <= 7 * (r+a)


def gatk_filter(f, fmt, kind):
    """Fixed single-sample QC, identical in both GATK runs."""
    if f[6] not in ('.', 'PASS'):
        return 'FILTER'
    if f[5] == '.' or not math.isfinite(float(f[5])) or float(f[5]) < 30:
        return 'QUAL'
    if not fmt.get('GQ', '').isdigit() or int(fmt['GQ']) < 20:
        return 'GQ'
    info = dict(t.split('=', 1) for t in f[7].split(';') if '=' in t)
    limits = (('QD',2,None),('FS',None,60),('SOR',None,3),('MQ',40,None),
              ('MQRankSum',-12.5,None),('ReadPosRankSum',-8,None)) if kind == 'snp' else (
              ('QD',2,None),('FS',None,200),('ReadPosRankSum',-20,None))
    for key, low, high in limits:
        if info.get(key, '.') == '.':
            if key.endswith('RankSum'):
                continue
            return 'missing_' + key
        x = float(info[key])
        if not math.isfinite(x) or (low is not None and x < low) or (high is not None and x > high):
            return key
    return None


def collect(path, chrom, cores, is_dv):
    """Unphased genotype rows. Complex calls never become repair targets."""
    import pysam
    variants, targets, credible, totals = {}, set(), set(), Counter()
    with pysam.TabixFile(str(path)) as tab:
        if [s.split('\t')[9:] for s in tab.header if s.startswith('#CHROM\t')] != [[inputs.DONOR]]:
            raise ValueError('Wrong or missing VCF sample ' + str(path))
        if chrom not in tab.contigs and tab.contigs:
            raise ValueError('Unexpected contigs in ' + str(path))
        for a,b in cores:
            if chrom not in tab.contigs:
                continue
            for f, overlap in with_overlap(tab.fetch(chrom, a-FLANK-500, b+FLANK+500)):
                v = row(f, 9)
                if v.pos < a-FLANK or v.end > b+FLANK:
                    continue
                kind = score._kind(v)
                if overlap or kind is None:
                    totals['overlap_or_complex'] += 1
                    continue
                fmt = dict(zip(f[8].split(':'),f[9].split(':')))
                key = (v.pos, *v.alleles)
                if (is_dv and kind=='snp' and v.gt is None and v.filt=='NoCall'
                        and v.raw_gt in ('./.','.|.','.') and a <= v.pos < b
                        and fmt.get('DP','').isdigit() and int(fmt['DP']) >= 40 and balanced(fmt)):
                    targets.add(key)
                if not v.gt or not any(v.gt):
                    totals['missing_or_reference'] += 1
                    continue
                reason = (None if v.filt == 'PASS' else 'FILTER') if is_dv else gatk_filter(f, fmt, kind)
                if reason:
                    totals['rejected_' + reason] += 1
                    continue
                gt = tuple(sorted(v.gt))
                variants[key] = gt
                totals['kept_' + kind] += 1
                if gt == HET and balanced(fmt):
                    credible.add(key)
    return variants, targets, credible, dict(totals)


def merge(targets):
    merged = []
    for pos, _, _ in sorted(targets):
        a, b = pos-PAD, pos+1+PAD
        if merged and a <= merged[-1][1]:
            merged[-1] = (merged[-1][0], max(b,merged[-1][1]))
        else:
            merged.append((a,b))
    return merged


def rescue(dv, targets, credible):
    result = dv.copy()
    for k in targets & credible:
        if k in dv or len(k[1]) != 1 or len(k[2]) != 1:
            raise ValueError('Attempted replacement or nonsimple repair')
        result[k] = HET
    end = -1
    for p, ref, alt in sorted(result):
        if p < end:
            raise ValueError('Overlapping genotypes at ' + str(p+1))
        end = p + len(ref)
    if not dv.items() <= result.items() or not (result.keys()-dv.keys()) <= targets:
        raise ValueError('Unintended edit outside selected SNPs')
    return result


def write_calls(path, chrom, length, calls):
    import pysam
    with path.open('x') as out:
        out.write('##fileformat=VCFv4.2\n')
        out.write(f'##contig=<ID={chrom},length={length}>\n')
        out.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
        out.write('#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tC8861\n')
        for (pos,ref,alt), (u,v) in sorted(calls.items()):
            out.write(f'{chrom}\t{pos+1}\t.\t{ref}\t{alt}\t.\tPASS\t.\tGT\t{u}/{v}\n')
    return Path(pysam.tabix_index(str(path), preset='vcf'))


def evidence(chrom, cores, bam, original, work):
    """Measure matched input depth and use the original reads for phasing."""
    import pysam
    blocks = [(lo,lo+B) for a,b in cores for lo in range(a,b,B)]
    bed = work/'blocks.bed'
    bed.write_text(''.join(f'{chrom}\t{lo}\t{hi}\n' for lo,hi in blocks))
    depth = {}
    for line in pysam.bedcov('-Q','20','-j','-G','0x800',str(bed),str(bam)).splitlines():
        name, start, end, bases = line.split('\t')
        if name != chrom or int(end)-int(start) != B:
            raise ValueError('Wrong depth interval')
        depth[int(start)] = int(bases)
    if set(depth) != {lo for lo,_ in blocks} or not sum(depth.values()):
        raise ValueError('Missing BAM evidence')
    read_bed = work/'read.bed'
    read_bed.write_text(''.join(f'{chrom}\t{a-FLANK-2000}\t{b+FLANK+2000}\n' for a,b in cores))
    reads = work/'phase.bam'
    pysam.view('-M','-L',str(read_bed),'-f','3','-F','3852','-q','20',
               '-x','HP','-x','PS','-x','PC','-b','-o',str(reads),str(original),catch_stdout=False)
    pysam.index(str(reads))
    with pysam.AlignmentFile(str(reads),'rb') as r:
        if not r.mapped:
            raise ValueError('Empty phase evidence')
    return depth, reads


def phase(chrom, path, calls, reads, ref, work):
    import pysam
    if sum(gt == HET for gt in calls.values()) < 2:
        return path
    output = work / (path.name.split('.')[0] + '.phased.vcf')
    subprocess.run(['whatshap','phase','--reference',str(ref),'--chromosome',chrom,
                    '-o',str(output),str(path),str(reads)],cwd=work,check=True)
    return Path(pysam.tabix_index(str(output), preset='vcf'))


def version(cmd, pattern):
    text = subprocess.check_output(cmd, stderr=subprocess.STDOUT, text=True)
    found = re.search(pattern, text)
    if not found:
        raise ValueError('Unexpected tool version ' + text[:500])
    return found.group(1)


def cpu():
    return sum(os.times()[:4])


def run(chrom, depth, work, threads):
    import pysam
    start = monotonic()
    work = Path(work).resolve()
    p, cores = inputs.paths(chrom), inputs.regions(chrom)
    versions = dict(gatk=version(['gatk','--java-options',f'-XX:-UsePerfData -Djava.io.tmpdir={work} -Duser.home={work} -XX:ActiveProcessorCount=1 -Xmx1g','--version'],r'(?<![\d.])(4\.\d+\.\d+\.\d+)(?!\d)'),
                    whatshap=version(['whatshap','--version'], r'(\d+\.\d+(?:\.\d+)?)'),
                    pysam=pysam.__version__, deepvariant='1.10.0')
    bam, baseline, meta = inputs.prepare(chrom, depth, work, threads)
    clock = monotonic()
    cpu_start = cpu()
    dv, targets, _, dv_qc = collect(baseline, chrom, cores, True)
    if not dv:
        raise ValueError('No passing DeepVariant genotypes in these cores')
    requests = merge(targets)
    plan_time = monotonic()-clock
    # The comparator cannot contribute to the patch.
    clock = monotonic()
    repair_qc, hits = {}, set()
    if requests:
        patch_path = hc.call(bam,p['ref'],chrom,requests,work/'selective',threads)
        _, _, hits, repair_qc = collect(patch_path,chrom,cores,False)
    patched = rescue(dv,targets,hits)
    patch_time = monotonic()-clock
    incremental_cpu = cpu()-cpu_start
    added = set(patched)-set(dv)
    clock = monotonic()
    cpu_start = cpu()
    all_ranges = [(a-inputs.CALL_PAD,b+inputs.CALL_PAD) for a,b in cores]
    all_path = hc.call(bam,p['ref'],chrom,all_ranges,work/'all',threads)
    gatk, _, all_hits, all_qc = collect(all_path,chrom,cores,False)
    gatk_cpu = cpu()-cpu_start
    all_time = monotonic()-clock
    if not gatk:
        raise ValueError('No passing HaplotypeCaller genotypes in these cores')
    actual, reads = evidence(chrom,cores,bam,p['bam'],work)
    phases, vcfs, seconds = {}, {}, {}
    length = inputs.load(p['manifest'])['lengths'][chrom]
    for name, calls in [('dv',dv),('gatk',gatk),('hybrid',patched)]:
        clock = monotonic()
        if name == 'hybrid' and not added:
            vcfs[name],phases[name] = vcfs['dv'],phases['dv']
        else:
            vcfs[name] = write_calls(work/(name+'.vcf'),chrom,length,calls)
            phases[name] = phase(chrom,vcfs[name],calls,reads,p['ref'],work)
        seconds[name] = monotonic()-clock
    scores = score.evaluate(chrom,cores,p['asm'].parent,vcfs,phases)
    routed = []
    for a,b in cores:
        for lo in range(a,b,B):
            hi = lo+B
            choose = {k for k in targets if lo <= k[0] < hi}
            routed.append(dict(start=lo,end=hi,depth_bases=actual[lo],targets=len(choose),
                          added=len(added & choose),either_arm_disagrees=len((hits ^ all_hits) & choose),
                          requested_inside_bp=sum(max(0,min(hi,y)-max(lo,x)) for x,y in requests)))
    if sum(x['added'] for x in routed) != len(added):
        raise ValueError('Repair outside scored cores')
    return dict(chrom=chrom,depth=depth,versions=versions,metadata=meta,
                node=socket.gethostname(),job=os.environ.get('SLURM_JOB_ID','local'),
                comparison='confirmation' if chrom in inputs.HOLDOUT else 'development',
                scores=scores,blocks=routed,intervals=requests,full_intervals=all_ranges,
                qc=dict(gatk=all_qc,dv=dv_qc,patch=repair_qc),
                time=dict(plan=plan_time,selective=patch_time,gatk=all_time,phase=seconds,
                          incremental_cpu_s=incremental_cpu,gatk_cpu_s=gatk_cpu,worker=monotonic()-start))

