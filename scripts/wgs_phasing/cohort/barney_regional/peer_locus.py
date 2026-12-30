"""Read-only native WGS evidence around the C8861 outlier."""

from array import array
from collections import Counter
import csv
import hashlib
import json
from pathlib import Path
from statistics import median

DONORS = [
    'C3624',
    'C3647',
    'C3649',
    'C3651',
    'C40210',
    'C40280',
    'C40670',
    'C4955',
    'C6007',
    'C8861',
    'C8919',
]
CHROM = 'CM054450.2'
START, END = 18_500_000, 19_000_000
HOT = 18_700_000
W = 50_000
RANGES = [(10_000_000, 10_500_000), (18_000_000, 19_500_000), (23_000_000, 23_500_000)]
REGIONS = dict(
    left=[(18_000_000, START)],
    right=[(END, 19_500_000)],
    focal=[(START, END)],
    hotspot=[(HOT, HOT + W)],
    distal_left=[RANGES[0]],
    distal_right=[RANGES[2]],
)
REGIONS['flanks'] = REGIONS['left'] + REGIONS['right']
REGIONS['distal'] = RANGES[::2]
SCOPES = ('all', 'C8861_mask')
FIELDS = (
    'ref_bp acgt_bp gc_bp mapq20_bases low_bases unknown_bases clipped_bases '
    'q20_zero_bp q20_lt10_bp snp_records snp_pass_het snp_nocall snp_missing_gt '
    'snp_balanced_nocall40'
).split()


def paths(donor):
    import inputs

    if donor not in DONORS:
        raise ValueError('Unknown chimp donor ' + str(donor))
    jobs = inputs.BASE / 'production/Session02_chimp/jobs'
    a = jobs / ('aggregate_' + donor) / 'outputs'
    c = jobs / f'call_{donor}_{CHROM}' / 'outputs'
    bam = a / 'products' / donor / inputs.VERSION / 'donor.bam'
    vcf = c / 'work' / f'{donor}.{CHROM}.normalized.vcf.gz'
    ref = inputs.paths(CHROM)
    return dict(
        bam=bam,
        bam_index=Path(str(bam) + '.bai'),
        vcf=vcf,
        vcf_index=Path(str(vcf) + '.tbi'),
        aggregate=a / 'artifact.json',
        call=c / 'artifact.json',
        **{k: ref[k] for k in ('ref', 'fai', 'manifest', 'mask', 'mask_idx')},
    )


def _check(d, p):
    import inputs

    data = p['manifest'].read_bytes()
    ref = json.loads(data)
    if (
        hashlib.sha256(data).hexdigest() != inputs.REFERENCE
        or ref['species'] != 'chimp'
        or CHROM not in ref['autosomes']
        or ref['lengths'][CHROM] < RANGES[-1][1]
    ):
        raise ValueError('Unexpected reference manifest')
    for stage, roles in [('aggregate', ('bam', 'bam_index')), ('call', ('vcf', 'vcf_index'))]:
        r = json.loads(p[stage].read_bytes())
        if (
            r['sample'] != d
            or r['species'] != 'chimp'
            or r['operation'] != stage
            or r['status'] != 'complete'
            or r['version'] != inputs.VERSION
            or r['reference_manifest_sha256'] != inputs.REFERENCE
            or (stage == 'call' and r['contig'] != CHROM)
        ):
            raise ValueError(f'{d} unexpected {stage} receipt')
        sizes = {f['path']: f['bytes'] for f in r['files']}
        for k in roles:
            src = r['outputs'][k]
            if Path(src).name != p[k].name or sizes[src] != p[k].stat().st_size:
                raise ValueError(f'{d} file mismatch at {p[k]}')
    return ref['lengths'][CHROM]


def _mask(tab, lo, hi):
    keep = bytearray(hi - lo)
    for line in tab.fetch(CHROM, lo, hi):
        _, a, b, *_ = line.split('\t')
        i, j = max(0, int(a) - lo), min(hi - lo, int(b) - lo)
        if j <= i or keep.count(1, i, j):
            raise ValueError('Invalid native assembly mask')
        keep[i:j] = b'\x01' * (j - i)
    if lo <= START and END <= hi:
        if sum(keep[START - lo : END - lo]) != 102716 or sum(keep[HOT - lo : HOT - lo + W]) != 7049:
            raise ValueError('C8861 mask differs from the original benchmark')
    return keep


def _coverage(bam, lo, hi):
    """Difference arrays over aligned bases, counting both mates."""
    high, low, unknown, clipped = [array('i', [0]) * (hi - lo + 1) for _ in range(4)]
    for read in bam.fetch(CHROM, lo, hi):
        if read.flag & 0xF04:  # unmapped, duplicate, secondary, QC-fail, supplementary
            continue
        mq = read.mapping_quality
        dest = unknown if mq == 255 else low if mq < 20 else high
        cigar = read.cigartuples
        clip = cigar[0][0] in (4, 5) or cigar[-1][0] in (4, 5)
        for start, end in read.get_blocks():
            i, j = max(start - lo, 0), min(end - lo, hi - lo)
            if i >= j:
                continue
            dest[i] += 1
            dest[j] -= 1
            if clip:
                clipped[i] += 1
                clipped[j] -= 1
    return high, low, unknown, clipped


def _counts(seq, keep, cov, tab, lo, hi):
    rows = {(scope, s): Counter(dict.fromkeys(FIELDS, 0)) for scope in SCOPES for s in range(lo, hi, W)}
    high, low, unknown, clipped = cov
    h = l = u = c = 0
    for i, base in enumerate(seq):
        if not i % W:
            whole, subset = (rows[scope, lo + i] for scope in SCOPES)
        h += high[i]
        l += low[i]
        u += unknown[i]
        c += clipped[i]
        for row in ((whole, subset) if keep[i] else (whole,)):
            row['ref_bp'] += 1
            if base not in 'ACGT':
                continue
            row['acgt_bp'] += 1
            row['gc_bp'] += base in 'GC'
            row['mapq20_bases'] += h
            row['low_bases'] += l
            row['unknown_bases'] += u
            row['clipped_bases'] += c
            row['q20_zero_bp'] += h == 0
            row['q20_lt10_bp'] += h < 10
    for line in tab.fetch(CHROM, lo, hi):
        name, pos, _, ref, alt, _, filt, _, fmt, sample = line.split('\t')
        i = int(pos) - 1 - lo
        if (
            not 0 <= i < hi - lo
            or len(ref) != 1
            or len(alt) != 1
            or alt == ref
            or ref not in 'ACGT'
            or alt not in 'ACGT'
        ):
            continue
        if name != CHROM or seq[i] != ref:
            raise ValueError(f'VCF reference mismatch at {name} position {pos}')
        call = dict(zip(fmt.split(':'), sample.split(':')))
        gt = call.get('GT', '.').replace('|', '/')
        no = 'NoCall' in filt.split(';')
        ad = call.get('AD', '.').split(',')
        balanced = False
        if (
            no
            and gt in ('.', './.')
            and call.get('DP', '').isdigit()
            and int(call['DP']) >= 40
            and len(ad) == 2
            and all(x.isdigit() for x in ad)
        ):
            r, a = map(int, ad)
            balanced = r + a >= 20 and 3 * (r + a) <= 10 * a <= 7 * (r + a)
        for scope in (SCOPES if keep[i] else SCOPES[:1]):
            row = rows[scope, lo + i // W * W]
            row['snp_records'] += 1
            row['snp_pass_het'] += filt == 'PASS' and gt in ('0/1', '1/0')
            row['snp_nocall'] += no
            row['snp_missing_gt'] += '.' in gt
            row['snp_balanced_nocall40'] += balanced
    return [dict(scope=scope, start=s, end=s + W, **r) for (scope, s), r in rows.items()]


def run(donor, work, threads):
    import pysam

    p = paths(donor)

    def snapshot():
        return {k: (v.stat().st_size, v.stat().st_mtime_ns) for k, v in p.items()}

    stamp = snapshot()
    length = _check(donor, p)
    rows = []
    with pysam.FastaFile(str(p['ref']), filepath_index=str(p['fai'])) as fa, pysam.TabixFile(
        str(p['mask']), index=str(p['mask_idx'])
    ) as mask, pysam.AlignmentFile(
        str(p['bam']),
        'rb',
        require_index=True,
        threads=min(threads, 2),
        index_filename=str(p['bam_index']),
    ) as bam, pysam.TabixFile(
        str(p['vcf']), index=str(p['vcf_index'])
    ) as tab:
        if fa.get_reference_length(CHROM) != length:
            raise ValueError('Reference contig mismatch')
        if (
            bam.get_reference_length(CHROM) != length
            or not bam.check_index()
            or {x.get('SM') for x in bam.header.to_dict()['RG']} != {donor}
        ):
            raise ValueError(f'{donor} unexpected BAM header or missing index')
        if CHROM not in tab.contigs or [
            x.split('\t')[9:] for x in tab.header if x.startswith('#CHROM\t')
        ] != [[donor]]:
            raise ValueError(f'{donor} unexpected VCF contig or sample')
        for lo, hi in RANGES:
            seq = fa.fetch(CHROM, lo, hi).upper()
            if len(seq) != hi - lo:
                raise ValueError('Incomplete FASTA slice')
            keep = _mask(mask, lo, hi)
            cov = _coverage(bam, lo, hi)
            rows.extend(_counts(seq, keep, cov, tab, lo, hi))
    if snapshot() != stamp:
        raise ValueError(f'{donor} inputs changed while scanning')
    return dict(
        donor=donor,
        chrom=CHROM,
        rows=rows,
        inputs={k: str(v) for k, v in p.items()},
        bytes_mtime_ns=stamp,
        pysam=pysam.__version__,
    )


def _ratio(a, b, scale=1):
    return scale * a / b if b and a is not None else None


def _metrics(r):
    n = r['acgt_bp']
    total = r['mapq20_bases'] + r['low_bases'] + r['unknown_bases']
    snps = r['snp_records']
    gaps = []
    if not r['ref_bp']:
        gaps.append('empty_scope')
    if not n:
        gaps.append('no_acgt')
    if not total:
        gaps.append('no_aligned_bases')
    if not snps:
        gaps.append('no_snp_records')
    return dict(
        flags=','.join(gaps) or 'ok',
        gc_pct=_ratio(r['gc_bp'], n, 100),
        depth_all=_ratio(total, n),
        depth_q20=_ratio(r['mapq20_bases'], n),
        low_mq_pct=_ratio(r['low_bases'], total, 100),
        mq_unknown_pct=_ratio(r['unknown_bases'], total, 100),
        clipped_pct=_ratio(r['clipped_bases'], total, 100),
        q20_zero_pct=_ratio(r['q20_zero_bp'], n, 100),
        q20_lt10_pct=_ratio(r['q20_lt10_bp'], n, 100),
        nocall_pct=_ratio(r['snp_nocall'], snps, 100),
        pass_hets_per_100kb=_ratio(r['snp_pass_het'], n, 100000) if total else None,
    )


def _save(path, rows):
    with path.open('w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter='\t', lineterminator='\n')
        w.writeheader()
        for row in rows:
            w.writerow({k: 'NA' if v is None else v for k, v in row.items()})


def _summary(comparisons, name, scope, label):
    peers = [
        x
        for x in comparisons
        if x['donor'] != 'C8861'
        and x['scope'] == scope
        and x['region'] == name
        and x['control'] == 'distal'
    ]

    def stats(k):
        values = [r[k] for r in peers if r[k] is not None]
        if not values:
            return 'unavailable'
        return f'higher in {sum(x>0 for x in values)}/{len(values)} peers (median change {median(values):+.2f} points)'

    return (
        f'{label} compared with distal controls in the other ten donors. '
        f'Low MAPQ fraction was {stats("low_mq_delta_pp")}. '
        f'SNP NoCall fraction was {stats("nocall_delta_pp")}.'
    )


def report(results, out):
    by = {v['donor']: v for v in results}
    if len(results) != len(DONORS) or set(by) != set(DONORS):
        raise ValueError('Expected exactly one locus result for each of the 11 chimp donors')
    windows, regions, comps = [], [], []
    for d in DONORS:
        data = by[d]
        rows = data['rows']
        if data['chrom'] != CHROM or sorted((x['scope'], x['start'], x['end']) for x in rows) != sorted(
            (k, s, s + W) for a, b in RANGES for s in range(a, b, W) for k in SCOPES
        ):
            raise ValueError(f'{d} inconsistent peer windows')
        windows.extend(dict(donor=d, chrom=CHROM, **x, **_metrics(x)) for x in rows)
        for scope in SCOPES:
            agg = {}
            for name, spans in REGIONS.items():
                xs = [
                    r for r in rows if r['scope'] == scope and any(a <= r['start'] < b for a, b in spans)
                ]
                r = {f: sum(x[f] for x in xs) for f in FIELDS}
                agg[name] = _metrics(r)
                regions.append(
                    dict(
                        donor=d,
                        chrom=CHROM,
                        scope=scope,
                        region=name,
                        spans=','.join(f'{a}-{b}' for a, b in spans),
                        **r,
                        **agg[name],
                    )
                )
            for name in ('focal', 'hotspot'):
                for control in ('flanks', 'distal'):
                    x, y = agg[name], agg[control]
                    c = dict(donor=d, scope=scope, region=name, control=control)
                    for key in ('depth_all', 'depth_q20', 'pass_hets_per_100kb'):
                        c[key + '_ratio'] = _ratio(x[key], y[key])
                    for key in ('low_mq', 'clipped', 'q20_lt10', 'nocall'):
                        a, b = x[key + '_pct'], y[key + '_pct']
                        c[key + '_delta_pp'] = None if None in (a, b) else a - b
                    comps.append(c)
    out = Path(out)
    _save(out / 'peer_windows.tsv', windows)
    _plot(windows, out)
    _save(out / 'peer_regions.tsv', regions)
    _save(out / 'peer_comparison.tsv', comps)
    (out / 'peer_methods.md').write_text(METHODS)
    return [
        _summary(comps, 'focal', 'all', 'Full 500 kb locus'),
        _summary(comps, 'hotspot', 'all', 'All ACGT bases at 18.70 to 18.75 Mb'),
        _summary(comps, 'hotspot', 'C8861_mask', 'Barney’s 7,049 callable bases at 18.70 to 18.75 Mb'),
        'The peer screen measures mapping and calling patterns. Other donors lack matched assembly accuracy scores in this test.',
    ]


METHODS = """# Chimpanzee locus comparison

Coordinates are 0-based, end-exclusive on GCA_028858775.2, CM054450.2. Each of 11 donors contributes 50 windows of 50 kb each. The focal 18.5 to 19.0 Mb region has two adjacent flanks of the same length. Distal windows at 10.0 to 10.5 Mb and 23.0 to 23.5 Mb were selected using prior C40670 mapping quality measurements to provide a local contrast beyond the problematic neighboring sequence. Treat the C40670 contrast as descriptive because that donor informed control selection. Contrasts pool each control pair within donor using sums of numerators and denominators. The hotspot at 18.70 to 18.75 Mb is a descriptive subset chosen after seeing Barney’s original missed calls. GC and repeat content may differ between regions.

The all scope uses native reference ACGT. The C8861_mask scope further restricts every donor to coordinates within Barney’s assembly genotype-callable BED. The BED establishes a common set of positions for comparison and does not establish callability for other donors. ref_bp includes ambiguous reference bases in scope, acgt_bp excludes them. Empty scopes and undefined rates are marked. A zero SNP count can reflect absent variation or weak evidence.

Depth counts aligned read bases, excluding secondary, supplementary, unmapped, duplicate and QC-failed alignments. Insertions, deletions, skips and clips add no depth. Mates can both contribute. Low MAPQ is below 20. MAPQ 255 is reported separately and excluded from high-quality depth. Clipped percentage is the fraction of aligned bases from reads with a terminal soft or hard clip. Breadth deficits count ACGT positions with zero or fewer than ten high-MAPQ observations.

SNP counts use normalized production DeepVariant records with exactly one alternate ACGT base. NoCall is the fraction of these records carrying that filter. Missing GT is counted separately. The balanced subset requires a NoCall record, fully missing GT, DP at least 40, AD sum at least 20 and alternate fraction 0.30 to 0.70. Overlaps are retained for these record counts. Heterozygote density counts PASS 0/1 and 1/0 records per 100 kb of ACGT. Missing VCF records cannot be scored as errors. Comparisons report focal or hotspot divided by controls for ratios and focal or hotspot minus controls for percentage-point differences.

These are descriptive observations. Direction counts use positive differences of any size and exclude Barney and undefined rates. Neither shared mapping difficulty nor NoCall enrichment identifies a repeat class, copy-number state or genotype accuracy.
"""


def _plot(windows, out):
    """Native SVG with a shared scale and explicit missing-value category."""
    from html import escape

    doc = [
        '<svg xmlns="http://www.w3.org/2000/svg" width="1320" height="1095" viewBox="0 0 1320 1095">',
        '<title>Mapping and genotype evidence across chimpanzees on CM054450.2</title>',
        '<rect width="100%" height="100%" fill="white"/>',
    ]

    def text(x, y, s, size=15, weight=400, anchor='start', color='#163445'):
        doc.append(
            f'<text x="{x}" y="{y}" font-family="DejaVu Sans,sans-serif" font-size="{size}" '
            f'text-anchor="{anchor}" font-weight="{weight}" fill="{color}">{escape(s)}</text>'
        )

    def box(x, y, w, h, fill, title=''):
        doc.append(
            f'<rect x="{x}" y="{y}" width="{w}" height="{h}" fill="{fill}"><title>{escape(title)}</title></rect>'
        )

    def shade(v):
        if v is None:
            return '#d7d7db'
        a, b = (241, 247, 247), (2, 73, 102)
        return '#%02x%02x%02x' % tuple(round(x + (y - x) * v / 100) for x, y in zip(a, b))

    text(40, 44, 'Where do the other chimpanzees also show mapping or calling difficulties?', 28, 700)
    text(
        41,
        77,
        'CM054450.2   •   50 kb windows   •   Full-depth production reads and DeepVariant records',
        18,
    )
    text(41, 109, 'All reference ACGT positions. These percentages describe evidence quality.', 15)
    for j, v in enumerate([0, 25, 50, 75, 100, None]):
        x = 812 + 76 * j
        box(x, 96, 17, 14, shade(v))
        text(x + 21, 109, 'NA' if v is None else str(v) + '%', 13)
    ix = {(r['donor'], r['start']): r for r in windows if r['scope'] == 'all'}
    donors = ['C8861'] + [d for d in DONORS if d != 'C8861']
    panels = [
        ('low_mq_pct', 'A    Aligned read bases with MAPQ below 20'),
        ('q20_lt10_pct', 'B    Reference positions covered by fewer than ten reads with MAPQ 20 to 254'),
        ('nocall_pct', 'C    Biallelic SNP records marked NoCall'),
    ]
    spans = [10_000_000, 18_000_000, 18_500_000, 19_000_000, 23_000_000]
    for k, (key, label) in enumerate(panels):
        y = 151 + k * 300
        text(40, y, label, 19, 700)
        for j, start in enumerate(spans):
            x = 141 + j * 229
            text(
                x + 105,
                y + 29,
                f'{start/1e6:.1f} to {start/1e6+.5:.1f} Mb',
                15,
                700 if j == 2 else 400,
                'middle',
            )
            if j == 2:
                box(x + 4 * 21 + 4, y + 33, 12, 5, '#bf582f')
            for i, d in enumerate(donors):
                top = y + 40 + i * 19
                if not j:
                    text(42, top + 14, d, 14, 700 if not i else 400)
                for u in range(10):
                    s = start + u * W
                    r = ix[d, s]
                    v = r[key]
                    value = 'NA' if v is None else f'{v:.2f}%'
                    info = f'{d} {CHROM} {s:,} to {s+W:,} bp, {value}. SNP records {r["snp_records"]:,}.'
                    box(x + u * 21, top, 20, 18, shade(v), info)
            if j == 2:
                doc.append(
                    f'<rect x="{x-2}" y="{y+38}" width="213" height="212" fill="none" stroke="#bf582f" stroke-width="2"/>'
                )
    text(
        41,
        1038,
        'Orange outlines mark the focal region. The small orange bar marks 18.70 to 18.75 Mb. Gray indicates no denominator.',
        16,
    )
    text(
        41,
        1068,
        'The outer intervals are distant comparisons. Hover over a tile for its exact value and SNP record count.',
        16,
    )
    doc.append('</svg>')
    (out / 'peer_locus.svg').write_text('\n'.join(doc))
