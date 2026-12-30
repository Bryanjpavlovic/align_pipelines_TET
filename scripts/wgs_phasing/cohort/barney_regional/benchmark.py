"""Matched C8861 callers, full-depth regional calling and common read phase."""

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

CUTOFF = 50
B = score.BLOCK
FLANK = 5000
HET = (0, 1)


def gatk_filter(f, fmt, kind):
    """Fixed single-sample QC, identical in both GATK runs."""
    if f[6] not in ('.', 'PASS'):
        return 'FILTER'
    if f[5] == '.' or not math.isfinite(float(f[5])) or float(f[5]) < 30:
        return 'QUAL'
    if not fmt.get('GQ', '').isdigit() or int(fmt['GQ']) < 20:
        return 'GQ'
    info = dict(t.split('=', 1) for t in f[7].split(';') if '=' in t)
    limits = (
        (
            ('QD', 2, None),
            ('FS', None, 60),
            ('SOR', None, 3),
            ('MQ', 40, None),
            ('MQRankSum', -12.5, None),
            ('ReadPosRankSum', -8, None),
        )
        if kind == 'snp'
        else (('QD', 2, None), ('FS', None, 200), ('ReadPosRankSum', -20, None))
    )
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
    """Unphased genotype rows. Keep the same simple allele scope as the preceding comparison."""
    import pysam

    variants, totals = {}, Counter()
    with pysam.TabixFile(str(path)) as tab:
        if [s.split('\t')[9:] for s in tab.header if s.startswith('#CHROM\t')] != [[inputs.DONOR]]:
            raise ValueError('Wrong or missing VCF sample ' + str(path))
        if chrom not in tab.contigs and tab.contigs:
            raise ValueError('Unexpected contigs in ' + str(path))
        for a, b in cores:
            if chrom not in tab.contigs:
                continue
            for f, overlap in with_overlap(tab.fetch(chrom, a - FLANK - 500, b + FLANK + 500)):
                v = row(f, 9)
                if v.pos < a - FLANK or v.end > b + FLANK:
                    continue
                kind = score._kind(v)
                if overlap or kind is None:
                    totals['overlap_or_complex'] += 1
                    continue
                fmt = dict(zip(f[8].split(':'), f[9].split(':')))
                key = (v.pos, *v.alleles)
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
    return variants, dict(totals)


def write_calls(path, chrom, length, calls):
    import pysam

    with path.open('x') as out:
        out.write('##fileformat=VCFv4.2\n')
        out.write(f'##contig=<ID={chrom},length={length}>\n')
        out.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
        out.write('#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tC8861\n')
        for (pos, ref, alt), (u, v) in sorted(calls.items()):
            out.write(f'{chrom}\t{pos+1}\t.\t{ref}\t{alt}\t.\tPASS\t.\tGT\t{u}/{v}\n')
    return Path(pysam.tabix_index(str(path), preset='vcf'))


def evidence(chrom, cores, bam, original, work):
    """Measure matched input depth and use the original reads for phasing."""
    import pysam

    blocks = [(lo, lo + B) for a, b in cores for lo in range(a, b, B)]
    bed = work / 'blocks.bed'
    bed.write_text(''.join(f'{chrom}\t{lo}\t{hi}\n' for lo, hi in blocks))
    depth = {}
    for line in pysam.bedcov('-Q', '20', '-j', '-G', '0x800', str(bed), str(bam)).splitlines():
        name, start, end, bases = line.split('\t')
        if name != chrom or int(end) - int(start) != B:
            raise ValueError('Wrong depth interval')
        depth[int(start)] = int(bases)
    if set(depth) != {lo for lo, _ in blocks} or not sum(depth.values()):
        raise ValueError('Missing BAM evidence')
    read_bed = work / 'read.bed'
    read_bed.write_text(''.join(f'{chrom}\t{a-FLANK-2000}\t{b+FLANK+2000}\n' for a, b in cores))
    reads = work / 'phase.bam'
    pysam.view(
        '-M',
        '-L',
        str(read_bed),
        '-f',
        '3',
        '-F',
        '3852',
        '-q',
        '20',
        '-x',
        'HP',
        '-x',
        'PS',
        '-x',
        'PC',
        '-b',
        '-o',
        str(reads),
        str(original),
        catch_stdout=False,
    )
    pysam.index(str(reads))
    with pysam.AlignmentFile(str(reads), 'rb') as r:
        if not r.mapped:
            raise ValueError('Empty phase evidence')
    return depth, reads


def phase(chrom, path, calls, reads, ref, work):
    import pysam

    if sum(gt == HET for gt in calls.values()) < 2:
        return path
    output = work / (path.name.split('.')[0] + '.phased.vcf')
    subprocess.run(
        [
            'whatshap',
            'phase',
            '--reference',
            str(ref),
            '--chromosome',
            chrom,
            '-o',
            str(output),
            str(path),
            str(reads),
        ],
        cwd=work,
        check=True,
    )
    return Path(pysam.tabix_index(str(output), preset='vcf'))


def version(cmd, pattern):
    text = subprocess.check_output(cmd, stderr=subprocess.STDOUT, text=True)
    found = re.search(pattern, text)
    if not found:
        raise ValueError('Unexpected tool version ' + text[:500])
    return found.group(1)


def cpu():
    return sum(os.times()[:4])


def plan(cores, depths):
    """Use measured BAM depth alone and choose one caller per block."""
    blocks, changes, high, ranges = [], [], {}, []
    for a, b in cores:
        previous = None
        for lo in range(a, b, B):
            if depths[lo] < 0 or lo + B > b:
                raise ValueError('Invalid depth/region')
            selected = depths[lo] >= B * CUTOFF
            if previous is not None and previous != selected:
                changes.append(lo)
            previous = high[lo] = selected
            blocks.append(
                dict(
                    core=a,
                    start=lo,
                    end=lo + B,
                    depth_bases=depths[lo],
                    measured_x=depths[lo] / B,
                    owner='gatk' if selected else 'dv',
                    switch_at_left=int(lo in changes),
                )
            )
            if selected:
                x, y = lo - inputs.CALL_PAD, lo + B + inputs.CALL_PAD
                if ranges and x <= ranges[-1][1]:
                    ranges[-1] = (ranges[-1][0], max(ranges[-1][1], y))
                else:
                    ranges.append((x, y))
    return blocks, changes, high, ranges


def combine(cores, high, dv, subset, comparator):
    """Use normalized left anchor ownership, including the 5 kb phase context."""

    def slot(pos):
        for a, b in cores:
            if a - FLANK <= pos < b + FLANK:
                return a + min((b - a) // B - 1, max(0, (pos - a) // B)) * B
        raise ValueError('Position outside cores and context')

    marked = []
    counts = {
        lo: Counter(regional_selected=0, collision_dropped=0, partial_vs_all=0, dv_kept=0, gatk_kept=0)
        for lo in high
    }
    for gatk, calls in [(False, dv), (True, subset)]:
        for k, v in calls.items():
            lo = slot(k[0])
            if high[lo] == gatk:
                marked.append((k, v, lo))
    end = -1
    calls = {}
    conflicts = []
    for key, gt, lo in sorted(marked):
        pos, ref, alt = key
        if pos < end:
            conflicts.append(
                dict(kept_start=prior, kept_end=end, dropped_start=pos, dropped_end=pos + len(ref))
            )
            counts[lo]['collision_dropped'] += 1
            continue
        prior, end = pos, pos + len(ref)
        calls[key] = gt
        if lo <= pos < lo + B:
            counts[lo]['regional_selected'] += 1
            counts[lo]['gatk_kept' if high[lo] else 'dv_kept'] += 1
    for key in subset.keys() | comparator.keys():
        lo = slot(key[0])
        if high[lo] and lo <= key[0] < lo + B and subset.get(key) != comparator.get(key):
            counts[lo]['partial_vs_all'] += 1
    return calls, counts, conflicts


def run(chrom, work, threads):
    import pysam

    started = monotonic()
    work = Path(work).resolve()
    p, length = inputs.prepare(chrom)
    cores = inputs.regions(chrom)
    versions = dict(
        gatk=version(
            [
                'gatk',
                '--java-options',
                f'-XX:-UsePerfData -Djava.io.tmpdir={work} -Duser.home={work} -XX:ActiveProcessorCount=1 -Xmx1g',
                '--version',
            ],
            r'(?<![\d.])(4\.\d+\.\d+\.\d+)(?!\d)',
        ),
        whatshap=version(['whatshap', '--version'], r'(\d+\.\d+(?:\.\d+)?)'),
        pysam=pysam.__version__,
        deepvariant='1.10.0',
    )
    if versions['gatk'] != '4.7.0.0':
        raise ValueError('Expected installed gatk/4.7.0.0')
    depth, reads = evidence(chrom, cores, p['bam'], p['bam'], work)
    blocks, changes, high, ranges = plan(cores, depth)
    all_ranges = inputs.regions(chrom, inputs.CALL_PAD)
    print(
        chrom,
        'high-depth blocks',
        sum(high.values()),
        'of',
        len(high),
        'switches',
        len(changes),
        flush=True,
    )
    dv, dv_qc = collect(p['baseline'], chrom, cores, True)
    if not dv:
        raise ValueError('Missing production baseline across all three windows')

    def invoke(name, requests):
        if not requests:
            return {}, {}, 0.0
        before = cpu()
        vcf = hc.call(p['bam'], p['ref'], chrom, requests, work / name, threads)
        filtered, qc = collect(vcf, chrom, cores, False)
        return filtered, qc, cpu() - before

    subset, subset_qc, part_cpu = invoke('regional', ranges)
    if ranges == all_ranges:
        gatk, all_qc, all_cpu = subset, subset_qc, part_cpu
    else:
        gatk, all_qc, all_cpu = invoke('comparator', all_ranges)
    if not gatk:
        raise ValueError('Missing GATK comparison across all three windows')
    regional, stats, conflicts = combine(cores, high, dv, subset, gatk)
    for z in blocks:
        z.update(stats[z['start']])
        z['cohort'] = inputs.panel(chrom, z['core'])
    sets = {'dv': dv, 'gatk': gatk, 'regional': regional}
    vcfs, phases, reused = {}, {}, {}
    for m, calls in sets.items():
        identical = next((other for other in vcfs if sets[other] == calls), None)
        if identical:
            vcfs[m], phases[m] = vcfs[identical], phases[identical]
            reused[m] = identical
        else:
            v = write_calls(work / (m + '.vcf'), chrom, length, calls)
            vcfs[m] = v
            phases[m] = phase(chrom, v, calls, reads, p['ref'], work)
    locus = []
    scores = score.evaluate(chrom, cores, p['asm'].parent, vcfs, phases, changes, locus)
    return dict(
        chrom=chrom,
        locus=locus,
        blocks=blocks,
        scores=scores,
        versions=versions,
        changes=changes,
        conflicts=conflicts,
        intervals=ranges,
        full_intervals=all_ranges,
        qc=dict(dv=dv_qc, gatk=all_qc, regional=subset_qc),
        identical_phase_reuse=reused,
        seconds=dict(gatk_regional_cpu=part_cpu, gatk_all_cpu=all_cpu, worker=monotonic() - started),
        shared_request=ranges == all_ranges,
        node=socket.gethostname(),
        job=os.getenv('SLURM_JOB_ID'),
    )
