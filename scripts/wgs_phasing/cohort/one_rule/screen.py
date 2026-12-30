"""Prospective site and window masks. Never read candidate genotypes here."""

import re
import centromeres
import previous
import panel

SIZE = 250000
TILE = 10000
GRIDS = {
    'compare': (27, 63, 84, 13, 44, 73, 32, 57, 93, 19, 49, 79, 9, 39, 69, 89, 22, 54, 34, 16),
    'holdout': (37, 77, 17, 67, 87, 47, 23, 53, 83, 33, 59, 11, 43, 29, 91, 71, 41, 21, 61, 81),
}
# Perfect short tandem repeats, >=12 bases and >=4 copies, plus ambiguous sequence.
SIMPLE = re.compile(
    '[^ACGT]+|'
    + '|'.join(r'([ACGT]{%d})\%d{%d,}' % (i, i, max(4, (12 + i - 1) // i) - 1) for i in range(1, 7))
)


def candidates(kind, length):
    for percent in GRIDS[kind]:
        a = (length * percent // 100 - SIZE // 2) // TILE * TILE
        if a >= 100000 and a + SIZE + 100000 <= length:
            yield a, a + SIZE


def merge(intervals):
    ans = []
    for lo, hi in sorted(intervals):
        if lo >= hi:
            continue
        if ans and lo <= ans[-1][1]:
            ans[-1] = (ans[-1][0], max(hi, ans[-1][1]))
        else:
            ans.append((lo, hi))
    return ans


def span(rows):
    return sum(b - a for a, b in rows)


def coverage(bam, chrom, tiles, work, mq):
    import pysam

    bed = work / 'depth.bed'
    bed.write_text(''.join(f'{chrom}\t{x}\t{y}\n' for x, y in tiles))
    rows = pysam.bedcov('-j', '-G', '0x800', '-Q', str(mq), str(bed), str(bam)).splitlines()
    if len(rows) != len(tiles):
        raise ValueError('Incomplete bedcov output')
    vals = []
    for line, (x, y) in zip(rows, tiles):
        f = line.split('\t')
        if f[:3] != [chrom, str(x), str(y)]:
            raise ValueError('Unexpected bedcov order')
        vals.append(int(f[3]))
    return vals


def check(d, chrom, a, b, p, fa, work, rec):
    import pysam, truth

    if chrom in centromeres.CENTROMERES:
        x, y = centromeres.CENTROMERES[chrom]
        if a < y + 500000 and b > x - 500000:
            return 'centromere_or_flank', []
    if any(a < y + 100000 and b > x - 100000 for x, y in previous.EXCLUDE.get(chrom, ())):
        return 'previous_benchmark', []
    seq = fa.fetch(chrom, a, b).upper()
    if len(seq) != SIZE:
        raise ValueError('Truncated reference')
    rec['acgt'] = sum(seq.count(i) for i in 'ACGT')
    if rec['acgt'] < 0.99 * SIZE:
        return 'reference', []
    if 'asm' in p:
        with pysam.TabixFile(str(p['mask']), index=str(p['mask_idx'])) as tab:
            raw = [(max(a, x), min(b, y)) for x, y, *_ in truth._bed(tab, chrom, a, b, 3).rows]
        rec['assembly_bp'] = span(raw)
        rec['min_50kb'] = min(
            sum(max(0, min(y, z + 50000) - max(x, z)) for x, y in raw) for z in range(a, b, 50000)
        )
        if rec['assembly_bp'] < 0.95 * SIZE or rec['min_50kb'] < 45000:
            return 'assembly_mask', []
        allowed = truth.callable_intervals(p, chrom, a, b)
        if span(allowed) < 0.8 * SIZE:
            return 'assembly_context', []
    else:
        allowed = [(a, b)]
    mean = panel.DONORS[d]['mean']
    tiles = [(x, x + TILE) for x in range(a, b, TILE)]
    total = coverage(p['bam'], chrom, tiles, work, 0)
    good = coverage(p['bam'], chrom, tiles, work, 20)
    rec['mapq20_depth'] = sum(good) / SIZE
    rec['low_mapq_pct'] = 100 * (1 - sum(good) / sum(total)) if sum(total) else None
    if not sum(total) or sum(good) < 0.9 * sum(total):
        return 'mapping', []
    cuts = []
    for (x, y), n, k in zip(tiles, total, good):
        if k < 0.9 * n or not 0.4 * mean <= k / TILE <= 2.0 * mean:
            cuts.append((x, y))
    rec['bad_tiles'] = len(cuts)
    cuts.extend((max(a, a + m.start() - 5), min(b, a + m.end() + 5)) for m in SIMPLE.finditer(seq))
    final = list(truth._subtract(allowed, merge(cuts)))
    rec['eligible_bp'] = span(final)
    if span(final) < 0.8 * SIZE:
        return 'insufficient_clean_sequence', []
    return 'selected', final


def select(kind, d, chrom, length, p, work, n):
    import pysam

    if panel.DONORS[d]['species'] == 'chimp' and centromeres.LENGTHS.get(chrom) != length:
        raise ValueError('Native chimp centromere reference mismatch')
    audit = []
    masks = {}
    with pysam.FastaFile(str(p['ref'])) as fa:
        for a, b in candidates(kind, length):
            rec = dict(donor=d, chrom=chrom, experiment=kind, start=a, end=b, order=len(audit) + 1)
            rec['outcome'], intervals = check(d, chrom, a, b, p, fa, work, rec)
            audit.append(rec)
            if intervals:
                masks[a] = intervals
                if len(masks) == n:
                    break
    return [(a, a + SIZE) for a in sorted(masks)], masks, audit
