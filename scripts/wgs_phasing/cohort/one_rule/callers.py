"""Matched diploid autosome callers and read phasing.

BED ranges are native, zero based and half open. Both callers receive 20 kb of
padding. Collection retains 5 kb of unscored phase context. The read evidence
for every method comes from the same original donor BAM. Caller comparisons
start from unordered genotypes, ignoring all pre-existing phase annotations.
"""

import math
import os
from pathlib import Path
import subprocess
import sys
import tempfile

import cohort_call_variants as dv
from cmp_alleles import row, with_overlap
import hc
from truth import _kind

CALL_PAD = 20_000
FLANK = 5_000
READ_PAD = FLANK + 2_000
HET = (0, 1)


def _padded(cores, pad, length):
    intervals = []
    stop = 0
    for a, b in sorted(cores):
        if type(a) is not int or type(b) is not int or a >= b or a - pad < stop or b + pad > length:
            raise ValueError(f'Invalid or overlapping padded interval {a}-{b} with {pad} bp flanks')
        intervals.append((a - pad, b + pad))
        stop = b + pad
    if not intervals:
        raise ValueError('Expected one or more autosomal intervals')
    return intervals


def _intervals(chrom, cores, p, threads):
    if type(threads) is not int or threads < 1:
        raise ValueError('Expected a positive CPU count')
    manifest = dv.reference_manifest(p['manifest'], dv.lengths(p['ref']))
    if chrom not in manifest['autosomes']:
        raise ValueError(f'Expected native autosome, got {chrom}')
    return _padded(cores, CALL_PAD, manifest['lengths'][chrom])


def haplotype(donor, chrom, cores, p, bam, work, threads):
    """Call at the original depth with GATK's per-alignment-start cap disabled."""
    intervals = _intervals(chrom, cores, p, threads)
    return hc.call(donor, bam, p['ref'], chrom, intervals, work, threads)


def _dv_tool(work):
    # Also support a Python zipapp without requiring an external copy of the runner.
    path = Path(dv.__file__)
    if path.is_file():
        return path.absolute()
    path = work / 'cohort_call_variants.py'
    with path.open('xb') as f:
        f.write(dv.__loader__.get_data(dv.__file__))
    return path


def deepvariant(donor, chrom, cores, p, bam, work, threads):
    """Run fresh CPU DeepVariant on the supplied reads. Retry a failed writer once."""
    import panel

    intervals = _intervals(chrom, cores, p, threads)
    work = Path(work).absolute()
    tool = _dv_tool(work)
    bed = work / 'intervals.bed'
    with bed.open('x') as out:
        for a, b in intervals:
            out.write(f'{chrom}\t{a}\t{b}\n')
    args = [
        sys.executable,
        str(tool),
        'nuclear',
        '--sample',
        donor,
        '--sex',
        panel.DONORS[donor]['sex'],
        '--chrom',
        chrom,
        '--reference',
        str(Path(p['ref']).absolute()),
        '--reference-manifest',
        str(Path(p['manifest']).absolute()),
        '--autosome-bed',
        str(bed),
        '--bam',
        str(Path(bam).absolute()),
        '--threads',
        str(threads),
    ]
    env = dict(os.environ, DV_INFERENCE_IDLE_SECONDS='900')
    for attempt in (1, 2):
        directory = Path(tempfile.mkdtemp(prefix=f'dv{attempt}_', dir=work))
        command = [*args, '--output-prefix', str(directory / 'pilot')]
        try:
            subprocess.run(command, cwd=directory, check=True, env=env)
        except subprocess.CalledProcessError as error:
            if error.returncode != 75 or attempt == 2:
                raise
            print(
                'DeepVariant writer timeout. Retrying once in a fresh directory.',
                file=sys.stderr,
                flush=True,
            )
            continue
        result = dv.required(directory / 'pilot.normalized.vcf.gz')
        dv.required(str(result) + '.tbi')
        return result


def gatk_filter(f, fmt, kind):
    """Fixed single-sample QC from the full-depth Barney benchmark."""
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


def collect(donor, chrom, cores, vcf, is_dv, *, recheck=False):
    """Return normalized simple non-reference calls and the 5 kb phasing context."""
    import pysam

    variants = {}
    index = Path(str(vcf) + '.csi')
    if not index.is_file():
        index = Path(str(vcf) + '.tbi')
    with pysam.TabixFile(str(vcf), index=str(dv.required(index))) as tab:
        if [s.split('\t')[9:] for s in tab.header if s.startswith('#CHROM\t')] != [[donor]]:
            raise ValueError(f'Wrong or missing VCF sample in {vcf}, expected {donor}')
        if chrom not in tab.contigs:
            if tab.contigs:
                raise ValueError(f'Unexpected contigs in {vcf}, expected {chrom}')
            return variants
        for a, b in cores:
            # Extra context lets neighboring records disqualify overlaps at the margin.
            for f, overlap in with_overlap(
                tab.fetch(chrom, max(0, a - FLANK - 500), b + FLANK + 500)
            ):
                v = row(f, 9)
                if overlap or v.pos < a - FLANK or v.end > b + FLANK or not v.gt or not any(v.gt):
                    continue
                kind = _kind(v)
                if kind is None:
                    continue
                if recheck and not is_dv and f[6] == 'TetExcluded':
                    # Restore unfiltered status for this independent QC replay.
                    # Any original nonpassing filter would still have its own tag.
                    f[6] = '.'
                if is_dv:
                    if v.filt != 'PASS':
                        continue
                elif gatk_filter(f, dict(zip(f[8].split(':'), f[9].split(':'))), kind):
                    continue
                variants[(v.pos, *v.alleles)] = tuple(sorted(v.gt))
    return variants


def _write_calls(path, donor, chrom, length, calls):
    import pysam

    with path.open('x') as out:
        out.write('##fileformat=VCFv4.2\n')
        out.write(f'##contig=<ID={chrom},length={length}>\n')
        out.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
        out.write(f'#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{donor}\n')
        for (pos, ref, alt), (u, v) in sorted(calls.items()):
            out.write(f'{chrom}\t{pos+1}\t.\t{ref}\t{alt}\t.\tPASS\t.\tGT\t{u}/{v}\n')
    return Path(pysam.tabix_index(str(path), preset='vcf'))


def _evidence(donor, chrom, length, cores, original, work, threads):
    """Filter proper primary pairs at MQ 20 and strip inherited phase tags."""
    import pysam

    intervals = _padded(cores, READ_PAD, length)
    read_bed = work / 'read.bed'
    with read_bed.open('x') as out:
        for a, b in intervals:
            out.write(f'{chrom}\t{a}\t{b}\n')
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
        '-@',
        str(max(0, threads - 1)),
        '-b',
        '-o',
        str(reads),
        str(original),
        catch_stdout=False,
    )
    pysam.index(str(reads))
    with pysam.AlignmentFile(str(reads), 'rb') as r:
        if r.get_reference_length(chrom) != length or {
            rg.get('SM') for rg in r.header.to_dict().get('RG', [])
        } != {donor}:
            raise ValueError(f'Wrong phase evidence for {donor} {chrom}')
        return reads if r.mapped else None


def phase_calls(donor, chrom, length, cores, calls, p, work, threads):
    """Phase each arm using identical original reads and return indexed VCFs."""
    import pysam

    work = Path(work).absolute()
    vcfs, phases = {}, {}
    needs_phase = {
        m for m, genotypes in calls.items() if sum(g == HET for g in genotypes.values()) >= 2
    }
    reads = _evidence(donor, chrom, length, cores, p['bam'], work, threads) if needs_phase else None
    for i, (method, genotypes) in enumerate(calls.items()):
        path = _write_calls(work / f'arm{i}.vcf', donor, chrom, length, genotypes)
        vcfs[method] = path
        if reads is None or method not in needs_phase:
            phases[method] = path
            continue
        output = work / f'arm{i}.phased.vcf'
        subprocess.run(
            [
                'whatshap',
                'phase',
                '--reference',
                str(Path(p['ref']).absolute()),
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
        phased = Path(pysam.tabix_index(str(output), preset='vcf'))
        if collect(donor, chrom, cores, phased, True) != genotypes:
            raise ValueError(f'WhatsHap changed eligible genotypes in {donor} {chrom} {method}')
        phases[method] = phased
    return vcfs, phases
