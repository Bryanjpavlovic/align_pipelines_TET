"""Directional allele skew in disjoint marker sets within each final PS and window.

The test statistic is heldout_major / heldout_total when the latter is positive.
The numerator counts votes for the haplotype favored in training. It may be below
half. The reverse split reuses the observations and is a sensitivity check only.
Caller ascertainment and phase use this same WGS. This is descriptive evidence,
with neither independent phase truth nor a calibrated copy-number interpretation.
"""
from bisect import bisect_left
from collections import Counter, defaultdict
import csv
from hashlib import blake2b
from itertools import groupby
from pathlib import Path
from typing import NamedTuple


WINDOW = 250_000
SPACING = 1_000
SOURCES = ('read', 'read_linked', 'population', 'family', 'hic', 'hic_linked', 'assembly')
KEY = ('donor', 'chrom', 'start0', 'end0')
SCORES = ('heldout_snps', 'heldout_major', 'heldout_total', 'swap_major', 'swap_total')
FIELDS = (*KEY, 'phased_snps', 'spaced_snps', 'usable_snps', 'ref', 'alt', 'other',
          'phase_sets', 'oriented_sets', *SCORES, 'unphased_snps',
          *('phs_' + s for s in SOURCES), 'phs_unknown')
BLOCK_FIELDS = (*KEY, 'ps', 'usable_snps', 'matched_pairs', 'train_h1', 'train_h2',
                'test_h1', 'test_h2', *SCORES)


class Marker(NamedTuple):
    pos0: int
    ps: int
    ref: str
    alt: str
    first_gt: int


def _markers(records, chrom, start, sequence, counts):
    """Thin on position alone before consulting any BAM alleles."""
    edge = SPACING // 2
    next_start = start + edge
    stop = start + len(sequence)
    for pos, group in groupby(records, key=lambda r: r.start):
        r = next(group)
        if pos < start or next(group, None) is not None:
            continue
        if list(r.filter) != ['PASS'] or not r.alts or len(r.alts) != 1:
            continue
        ref, alt = r.ref.upper(), r.alts[0].upper()
        if len(ref) != 1 or len(alt) != 1 or ref == alt or ref not in 'ACGT' or alt not in 'ACGT':
            continue
        call = r.samples[0]
        gt = call.get('GT')
        if gt not in ((0, 1), (1, 0)) or (call.get('GQ') or 0) < 20:
            continue
        if sequence[pos - start] != ref:
            raise ValueError(f'{chrom}:{pos + 1} REF differs from FASTA')
        ps = call.get('PS')
        if not call.phased or ps is None:
            counts['unphased_snps'] += 1
            continue
        # The writer retains an existing caller PS declaration if present.
        if isinstance(ps, str) and ps.isdecimal():
            ps = int(ps)
        if not isinstance(ps, int) or not 0 < ps <= pos + 1:
            raise ValueError(f'{chrom}:{pos + 1} invalid final PS {ps}')
        source = str(call.get('PHS') or '').lower()
        counts['phased_snps'] += 1
        counts['phs_' + (source if source in SOURCES else 'unknown')] += 1
        # Margins keep adjacent windows independent of the requested subset.
        if next_start <= pos < stop - edge:
            counts['spaced_snps'] += 1
            yield Marker(pos, ps, ref, alt, gt[0])
            next_start = pos + SPACING


def _base(read, pos):
    """Return the high-quality aligned base, excluding gaps and missing qualities."""
    if read.cigarstring == f'{read.query_length}M':
        q = pos - read.reference_start
    else:
        q = next((i for i, r in read.get_aligned_pairs(matches_only=True) if r == pos), None)
    if q is None:
        return None
    quals = read.query_qualities
    if quals is None or not 30 <= quals[q] < 255:
        return None
    return read.query_sequence[q]


def _evidence(source, groups, chrom, markers):
    """Single interval scan. No accepted template can cover two spaced SNPs."""
    if not markers:
        return
    positions = [m.pos0 for m in markers]
    tables = [{} for _ in markers]
    for read in source.fetch(chrom, positions[0], positions[-1] + 1):
        if read.flag & 3852 or read.flag & 3 != 3 or not 30 <= read.mapping_quality < 255:
            continue
        start = read.reference_start
        i = bisect_left(positions, start)
        end = read.reference_end
        if i == len(positions) or end is None or positions[i] >= end:
            continue
        # Require a proper same-contig pair consistent with its reported span.
        mate, size = read.next_reference_start, abs(read.template_length)
        if (read.next_reference_id != read.reference_id or mate < 0 or not 0 < size <= SPACING
                or max(end, mate + 1) > min(start, mate) + size):
            continue
        base = _base(read, positions[i])
        if base is None:
            continue
        rg = read.get_tag('RG') if read.has_tag('RG') else None
        if rg not in groups or not read.query_name or read.query_name == '*':
            raise ValueError(f'{chrom}:{positions[i]+1} missing template identity or invalid RG')
        key = (rg, read.query_name)
        table = tables[i]
        # Discordance of two passing ends vetoes this fragment, even on replay.
        if len(table) <= 150:
            table[key] = base if table.get(key, base) == base else None

    for marker, table in zip(markers, tables):
        # Cap all distinct high-quality templates, including conflicting mates.
        if len(table) > 150:
            continue
        votes = []
        other = 0
        for (rg, name), base in table.items():
            if base is None:
                continue
            if base not in (marker.ref, marker.alt):
                other += 1
                continue
            # Rank without using sequence, base quality, GT or input order.
            rank = blake2b((rg + '\0' + name).encode(), digest_size=16).digest()
            votes.append((rank, int(base == marker.alt)))
        if len(votes) >= 10 and other * 20 <= len(votes) + other:
            votes.sort(key=lambda x: x[0])
            yield marker, bytes(a for _, a in votes), other


def _block(ps, sets):
    """One pair contains a 0|1 and a 1|0 site with equal selected depths."""
    ref_first, alt_first = sets
    n = min(len(ref_first), len(alt_first))
    train, test = [0, 0], [0, 0]
    for i, (a, b) in enumerate(zip(ref_first, alt_first)):
        fold = train if i % 2 == 0 else test
        depth = min(len(a), len(b))
        # At a the first haplotype carries REF. At b it carries ALT.
        h1 = a.count(0, 0, depth) + b.count(1, 0, depth)
        fold[0] += h1
        fold[1] += 2 * depth - h1
    row = dict(ps=ps, usable_snps=len(ref_first) + len(alt_first), matched_pairs=n,
               train_h1=train[0], train_h2=train[1], test_h1=test[0], test_h2=test[1],
               **dict.fromkeys(SCORES, 0))
    if n >= 2 and train[0] != train[1]:
        row.update(heldout_snps=2 * (n // 2), heldout_major=test[int(train[1] > train[0])],
                   heldout_total=sum(test))
    if n >= 2 and test[0] != test[1]:
        row.update(swap_major=train[int(test[1] > test[0])], swap_total=sum(train))
    return row


def _write(path, fields, rows):
    with path.open('x', newline='', encoding='utf-8') as stream:
        writer = csv.DictWriter(stream, fieldnames=fields, delimiter='\t', lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)


def run(donor: str, chrom: str, windows: list[int], bam: Path, vcf: Path,
        fasta: Path, out: Path) -> None:
    """Write alleles.tsv and phase_sets.tsv to a fresh per-donor, per-contig directory."""
    import pysam

    fai = Path(str(fasta) + '.fai')
    bai, csi = Path(str(bam) + '.bai'), Path(str(vcf) + '.csi')
    for index in (fai, bai, csi):
        if not index.is_file():
            raise FileNotFoundError(index)  # Never build or substitute production indexes.
    summary, details = [], []
    with (pysam.FastaFile(str(fasta), filepath_index=str(fai)) as reference,
          pysam.AlignmentFile(str(bam), 'rb', index_filename=str(bai), require_index=True) as source,
          pysam.VariantFile(str(vcf), index_filename=str(csi)) as variants):
        length = reference.get_reference_length(chrom)
        if (source.get_reference_length(chrom) != length or chrom not in variants.header.contigs
                or variants.header.contigs[chrom].length not in (None, length)):
            raise ValueError(f'{chrom} dictionary mismatch')
        rg = source.header.to_dict().get('RG', [])
        groups = {r['ID'] for r in rg}
        if (not groups or len(groups) != len(rg) or any(r.get('SM') != donor for r in rg)
                or list(variants.header.samples) != [donor]):
            raise ValueError(f'{donor} sample or read group mismatch')
        if not {'GT', 'GQ', 'PS'}.issubset(variants.header.formats):
            raise ValueError('Expected final VCF with GT, GQ and PS FORMAT fields')
        prev_stop = 0
        for start in windows:
            if not prev_stop <= start < length:
                raise ValueError(f'Invalid or overlapping {chrom} window at {start}')
            stop = prev_stop = min(start + WINDOW, length)
            key = dict(donor=donor, chrom=chrom, start0=start, end0=stop)
            counts = Counter(dict.fromkeys(FIELDS[len(KEY):], 0))
            sequence = reference.fetch(chrom, start, stop).upper()
            if len(sequence) != stop - start:
                raise ValueError(f'Truncated reference at {chrom}:{start+1}-{stop}')
            records = variants.fetch(chrom, start, stop)
            markers = list(_markers(records, chrom, start, sequence, counts))
            blocks = defaultdict(lambda: ([], []))
            for marker, votes, other in _evidence(source, groups, chrom, markers):
                counts['usable_snps'] += 1
                counts['ref'] += votes.count(0)
                counts['alt'] += votes.count(1)
                counts['other'] += other
                blocks[marker.ps][marker.first_gt].append(votes)
            counts['phase_sets'] = len(blocks)
            for ps, sets in sorted(blocks.items()):
                row = _block(ps, sets)
                details.append({**key, **row})
                counts['oriented_sets'] += int(row['heldout_total'] > 0)
                counts.update({k: row[k] for k in SCORES})
            summary.append({**key, **counts})
    _write(out / 'phase_sets.tsv', BLOCK_FIELDS, details)
    _write(out / 'alleles.tsv', FIELDS, summary)
