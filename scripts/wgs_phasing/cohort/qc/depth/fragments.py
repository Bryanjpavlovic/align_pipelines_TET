"""Fixed-window read-start and paired-fragment diagnostics, independent of calls.

The unit for read filters is one mapped primary QC-pass alignment. A fragment
is assigned once, by its leftmost aligned start. Identical outer coordinates
across read groups are a proxy for duplicate molecules and can also coincide
by chance. MAPQ and alternative-alignment tags measure aligner confidence.
They cannot establish genome-wide uniqueness.
"""

import csv
from pathlib import Path

WIDTH = 250_000
MAX_SPAN = 4096
LONG_SPAN = 350


def _strict(read, cigar, nm):
    """Require a long, end-to-end, high-MAPQ alignment with at most one edit."""
    return (
        nm in (0, 1)
        and read.mapping_quality >= 60  # MAPQ 255 already excluded
        and read.query_length >= 100
        and all(op in (0, 7, 8) for op, _ in cigar)
        and not read.has_tag("XA")
        and not read.has_tag("SA")
        and (not read.has_tag("NH") or read.get_tag("NH") == 1)
    )


def _scan(bam, chrom, start, length, groups):
    end = start + WIDTH
    raw = duplicates = low = unknown = q40 = clipped = 0
    missing = nm_sum = nm_bases = 0
    pairs = strict_pairs = exact_pairs = short = span_sum = 0
    pending = {}
    endpoints = set()

    # Only the right flank is needed to rescue a mate of a leftmost read.
    # Fetch both records directly. A mate MAPQ tag or TLEN alone does not
    # establish the mate's filter status or the outer aligned endpoints.
    for read in bam.fetch(chrom, start, min(length, end + MAX_SPAN)):
        flag = read.flag
        pos = read.reference_start
        if flag & 0xB04 or pos < start:  # unmapped, secondary, QC-fail, supplementary
            continue
        mate = read.next_reference_start
        inside = pos < end
        if not inside and not start <= mate < end:
            continue
        if inside:
            raw += 1
        if flag & 0x400:
            duplicates += inside
            continue

        rg = read.get_tag("RG")
        if rg not in groups:
            raise ValueError("fragment read has undeclared RG")
        mq = read.mapping_quality
        cigar = read.cigartuples
        if not cigar:
            raise ValueError("mapped read lacks CIGAR")
        nm = read.get_tag("NM") if read.has_tag("NM") else None
        if nm is not None and (not isinstance(nm, int) or nm < 0):
            raise ValueError("invalid fragment NM tag")
        if inside:
            low += mq < 20
            unknown += mq == 255
            q40 += 40 <= mq < 255
            # Valid soft/hard clips are terminal, including H/S combinations.
            clipped += cigar[0][0] in (4, 5) or cigar[-1][0] in (4, 5)
            if nm is None:
                missing += 1
            else:
                # NM includes indels. Use aligned query bases (including I)
                # from the same reads as the numerator, excluding clipping.
                nm_sum += nm
                nm_bases += read.query_alignment_length

        if (not 40 <= mq < 255 or flag & 3 != 3 or flag & 8
                or flag & 0xC0 not in (0x40, 0x80)
                or read.next_reference_id != read.reference_id
                or mate < start or abs(pos - mate) >= MAX_SPAN):
            continue
        name = read.query_name
        if not name or name == "*":
            raise ValueError("proper pair lacks QNAME")
        key = (rg, name)
        prior = pending.pop(key, None) if mate <= pos else None
        if prior is None:
            if pos <= mate:
                pending[key] = (pos, mate, read.reference_end, flag,
                                _strict(read, cigar, nm), nm)
            continue
        left, expected, first_end, first_flag, first_strict, first_nm = prior
        # Accept either read order and tied starts. Both records must name
        # each other's coordinate, read number and orientation consistently.
        if (mate != left or expected != pos or (first_flag ^ flag) & 0xC0 != 0xC0
                or read.is_reverse != bool(first_flag & 0x20)
                or read.mate_is_reverse != bool(first_flag & 0x10)):
            continue
        right = max(first_end, read.reference_end)
        span = right - left
        if not 0 < span <= MAX_SPAN:
            continue
        pairs += 1
        endpoints.add((left, right))
        short += span < LONG_SPAN
        span_sum += span
        if first_strict and _strict(read, cigar, nm):
            strict_pairs += 1
            exact_pairs += first_nm == nm == 0

    return dict(
        raw_reads=raw, duplicate_reads=duplicates, nondup_reads=raw - duplicates,
        low_mapq_reads=low, unknown_mapq_reads=unknown, q40_reads=q40,
        clipped_reads=clipped, nm_missing_reads=missing, nm_sum=nm_sum,
        nm_bases=nm_bases, pairs=pairs, unique_pairs=len(endpoints),
        strict_pairs=strict_pairs, exact_pairs=exact_pairs, short_pairs=short,
        long_pairs=pairs - short, span_sum=span_sum,
    )


def run(donor, chrom, windows, bam, vcf, fasta, out):
    """Write one row for every requested 0-based, half-open 250 kb window."""
    import pysam

    del vcf  # shared worker interface, no donor variants used for selection
    starts = sorted(windows)
    if (not starts or starts[0] < 0
            or any(b - a < WIDTH for a, b in zip(starts, starts[1:]))):
        raise ValueError("expected nonempty, nonoverlapping fragment windows")
    fai = Path(str(fasta) + ".fai")
    if not fai.is_file():
        raise FileNotFoundError(fai)  # No on-demand indexing in production.
    rows = []
    with pysam.AlignmentFile(str(bam), "rb", index_filename=str(bam) + ".bai",
                             require_index=True, threads=2) as reads, \
            pysam.FastaFile(str(fasta), filepath_index=str(fai)) as ref:
        length = reads.get_reference_length(chrom)
        if (not reads.check_index() or ref.get_reference_length(chrom) != length
                or starts[-1] + WIDTH > length):
            raise ValueError("fragment index, contig or window bounds mismatch")
        header = reads.header.to_dict().get("RG", [])
        groups = {r["ID"] for r in header}
        if len(groups) != len(header) or {r.get("SM") for r in header} != {donor}:
            raise ValueError("fragment donor or read groups mismatch")
        for start in starts:
            end = start + WIDTH
            seq = ref.fetch(chrom, start, end).upper()
            acgt = sum(seq.count(base) for base in "ACGT")
            if len(seq) != WIDTH or acgt < 0.95 * WIDTH:
                raise ValueError("fragment reference window mismatch")
            rows.append(dict(donor=donor, chrom=chrom, start=start, end=end,
                             acgt_bp=acgt, gc=(seq.count("G") + seq.count("C")) / acgt,
                             **_scan(reads, chrom, start, length, groups)))
    with (Path(out) / "fragments.tsv").open("x", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), delimiter="\t",
                                lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    return dict(donor=donor, chrom=chrom, windows=len(rows), pairs=sum(r["pairs"] for r in rows))
