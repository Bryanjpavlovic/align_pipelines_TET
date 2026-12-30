"""Deterministic template subsets and descriptive support from withheld reads.

The withheld reads are from the same sequencing material. These counts cannot
establish independent genotype accuracy, phase or donor copy number.
"""

from bisect import bisect_left, bisect_right
from collections import Counter
from contextlib import ExitStack
from hashlib import blake2b
import re

PAD = 40_000
SEED = 'A'
RANGE = 1 << 64
DNA = frozenset('ACGT')


def key(read_group, query_name):
    """Barney's seed A rank. Both ends, secondary and supplementary records agree."""
    if not read_group or not query_name or query_name == '*':
        raise ValueError('Missing template name or read group')
    value = (SEED + '\0' + read_group + '\0' + query_name).encode()
    return int.from_bytes(blake2b(value, digest_size=8).digest(), 'big')


def _ranges(fractions):
    bounds = {}
    for name, (lo, hi) in fractions.items():
        if not re.fullmatch(r'[a-zA-Z0-9][a-zA-Z0-9_-]*', name) or not 0 <= lo < hi <= 1:
            raise ValueError(f'Invalid stream name or probability range for {name}')
        bounds[name] = int(lo * RANGE), int(hi * RANGE)
        if bounds[name][0] >= bounds[name][1]:
            raise ValueError(f'Empty range of template ranks for {name}')
    if not bounds:
        raise ValueError('No requested BAM subsets')
    if 'test' in bounds:
        left, right = bounds['test']
        for name, (lo, hi) in bounds.items():
            if name != 'test' and max(left, lo) < min(right, hi):
                raise ValueError(f'Test ranks overlap {name}')
    return bounds


def _check(source, d, chrom, cores):
    rg = source.header.to_dict().get('RG', [])
    groups = {r.get('ID') for r in rg}
    if not groups or len(groups) != len(rg) or not all(groups) or any(r.get('SM') != d for r in rg):
        raise ValueError(f'{d} missing or ambiguous read groups, or wrong BAM sample')
    length = source.get_reference_length(chrom)
    if not cores:
        raise ValueError('No study cores')
    last = 0
    for a, b in cores:
        if not last <= a < b <= length:
            raise ValueError(f'{chrom} overlapping or invalid core {a}-{b}')
        last = b
    return groups, length


def _identity(read, groups):
    rg = read.get_tag('RG') if read.has_tag('RG') else None
    name = read.query_name
    if rg not in groups or not name or name == '*':
        raise ValueError('Missing read identity or unrecognized RG in BAM')
    return rg, name


def _padded(cores, length):
    spans = []
    for a, b in cores:
        a, b = max(0, a - PAD), min(length, b + PAD)
        if spans and a <= spans[-1][1]:
            a = spans.pop()[0]
        spans.append((a, b))
    return spans


def split(d, chrom, cores, p, work, threads, fractions):
    """Write coordinate-sorted, indexed subsets for half-open template rank ranges.

    Each stream receives all mapped records overlapping the padded targets for
    its selected templates, preserving flags and tags. Off-target mates are
    not separately fetched. Nested training subsets may share templates.
    """
    import pysam

    bounds = _ranges(fractions)
    cores = sorted(cores)
    paths = {k: work / (k + '.bam') for k in bounds}
    if any(path.exists() or path.is_symlink() for path in paths.values()):
        raise FileExistsError('Refusing to overwrite an existing subset BAM')
    io = min(2, max(1, threads // (len(paths) + 1)))
    index = str(p['bai']) if 'bai' in p else None
    with pysam.AlignmentFile(
        str(p['bam']), 'rb', index_filename=index, threads=io, require_index=True
    ) as source:
        groups, length = _check(source, d, chrom, cores)
        ends = [b for a, b in cores]
        seen = {name: set() for name in bounds}
        with ExitStack() as stack:
            outs = [
                (
                    name,
                    *bounds[name],
                    stack.enter_context(
                        pysam.AlignmentFile(str(path), 'wb', template=source, threads=io)
                    ),
                )
                for name, path in paths.items()
            ]
            last_end = -1
            for a, b in _padded(cores, length):
                for read in source.fetch(chrom, a, b):
                    # An alignment spanning disjoint pads is returned in both fetches.
                    if read.is_unmapped or read.reference_start < last_end:
                        continue
                    rank = key(*_identity(read, groups))
                    first = bisect_right(ends, read.reference_start)
                    end = read.reference_end
                    for name, low, high, out in outs:
                        if low <= rank < high:
                            out.write(read)
                            if not read.flag & 0xF04 and end is not None:
                                i = first
                                while i < len(cores) and cores[i][0] < end:
                                    seen[name].add(i)
                                    i += 1
                last_end = b
    for name, path in paths.items():
        if len(seen[name]) != len(cores):
            raise ValueError(f'{d} {chrom} {name} missing primary template evidence in a core')
        pysam.index(str(path))
        with pysam.AlignmentFile(str(path), 'rb', require_index=True) as result:
            result.check_index()
    return paths


def _bases(read, positions, i):
    """Yield high-quality bases at requested positions, accounting for CIGAR gaps."""
    seq, qual = read.query_sequence, read.query_qualities
    if not seq or qual is None:
        return
    r, q = read.reference_start, 0
    for op, size in read.cigartuples or ():
        if op in (0, 7, 8):  # M, =, X
            while i < len(positions) and positions[i] < r + size:
                j = q + positions[i] - r
                if 30 <= qual[j] < 255 and seq[j] in DNA:
                    yield positions[i], seq[j]
                i += 1
            r += size
            q += size
        elif op in (1, 4):  # I, S
            q += size
        elif op in (2, 3):  # D, N
            r += size
            i = bisect_left(positions, r, i)
        elif op not in (5, 6):  # H, P
            raise ValueError(f'Unsupported CIGAR operation {op}')
        if i == len(positions):
            return


def _counts(source, groups, chrom, positions):
    """Count templates once per site without a pileup depth cap or BAQ changes."""
    tables = {pos: {} for pos in positions}
    if not positions:
        return {}
    for read in source.fetch(chrom, positions[0], positions[-1] + 1):
        if (
            read.flag & 0xF0C
            or read.flag & 3 != 3
            or read.is_read1 == read.is_read2
            or read.next_reference_id != read.reference_id
            or read.next_reference_start < 0
            or not 30 <= read.mapping_quality < 255
        ):
            continue
        i = bisect_left(positions, read.reference_start)
        if i == len(positions) or positions[i] >= (read.reference_end or 0):
            continue
        template = _identity(read, groups)
        for pos, base in _bases(read, positions, i):
            table = tables[pos]
            # Once discordant, a template cannot be restored by a third alignment.
            table[template] = base if table.get(template, base) == base else None
    return {pos: Counter(v for v in table.values() if v is not None) for pos, table in tables.items()}


def _support(counts, ref, alt):
    n, m = counts[ref], counts[alt]
    if n + m < 8:
        return 'unassessed'
    if sum(counts.values()) == n + m:
        if min(n, m) >= 2:
            return 'supported'
        if min(n, m) == 0 and n + m >= 10:
            return 'conflict'
    return 'uncertain'


def _hets(records, start, end, allowed):
    rights = [b for a, b in allowed]
    alleles = Counter(pos for pos, ref, alt in records if start <= pos < end)
    result = set()
    for variant, gt in records.items():
        pos, ref, alt = variant
        if (
            gt not in ((0, 1), (1, 0))
            or alleles[pos] != 1
            or ref not in DNA
            or alt not in DNA
            or ref == alt
        ):
            continue
        i = bisect_right(rights, pos)
        if i < len(allowed) and allowed[i][0] <= pos:
            result.add(variant)
    return result


def validate(d, chrom, cores, test_bam, calls, masks):
    """Aggregate held-out support for eligible heterozygous SNPs relative to dv.

    Gain/loss compares (position, REF, ALT) membership, including changes in
    zygosity. Scores are reused on identical sites across all methods.
    """
    import pysam

    cores = sorted(cores)
    rows = []
    if 'dv' not in calls:
        raise ValueError('Missing dv comparator')
    with pysam.AlignmentFile(str(test_bam), 'rb', require_index=True) as source:
        groups, _ = _check(source, d, chrom, cores)
        for a, b in cores:
            allowed = sorted(masks[a])
            last = a
            for left, right in allowed:
                if not last <= left < right <= b:
                    raise ValueError(f'{chrom} invalid mask for core {a}-{b}')
                last = right
            sites = {k: _hets(records, a, b, allowed) for k, records in calls.items()}
            variants = set().union(*sites.values())
            counts = _counts(source, groups, chrom, sorted({v[0] for v in variants}))
            scores = {v: _support(counts[v[0]], *v[1:]) for v in variants}
            for method, current in sites.items():
                row = dict(donor=d, chrom=chrom, start=a, end=b, method=method, hets=len(current))
                for prefix, subset in [
                    ('', current),
                    ('gained_', current - sites['dv']),
                    ('lost_', sites['dv'] - current),
                ]:
                    c = Counter(scores[v] for v in subset)
                    row[prefix + 'assessed'] = len(subset) - c['unassessed']
                    row[prefix + 'supported'] = c['supported']
                    row[prefix + 'conflict'] = c['conflict']
                    if not prefix:
                        row.update(uncertain=c['uncertain'], unassessed=c['unassessed'])
                rows.append(row)
    return rows
