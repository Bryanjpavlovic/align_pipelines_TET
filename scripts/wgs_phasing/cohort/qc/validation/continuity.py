"""Read-only continuity and field audit of one native nuclear phase gather.

run(sample, Path(".../nuclear/candidate.vcf.gz"), fresh_output_dir) -> dict.
Only the compact audit is published. No genotypes leave the worker.
"""
from array import array
from collections import Counter
from functools import lru_cache
import gzip
import hashlib
import json
import math
from pathlib import Path
import re
import tempfile

import numpy as np


LIMITS = (100, 500, 1000, 5000, 10000, 50000, 100000, 500000, 1000000, 5000000)
ASSIGNED = frozenset((b'READ', b'READ_LINKED', b'POPULATION', b'FAMILY',
                      b'HIC', b'HIC_LINKED', b'ASSEMBLY'))
DNA = re.compile(b'[aAcCgGtT]+')


def _pair_counts(x):
    """Exhaustive unordered pair counts in disjoint distance bands, no sampling."""
    n = len(x)
    if n < 2:
        return np.zeros(len(LIMITS), dtype=np.int64)
    # The right insertion point minus (i+1) counts eligible partners to the right.
    previous = 0
    out = []
    for high in LIMITS:
        count = int(np.searchsorted(x, x + high, side='right').sum(dtype=np.int64))
        count -= n * (n + 1) // 2
        out.append(count - previous)
        previous = count
    return np.asarray(out, dtype=np.int64)


def _connect(positions, phase_sets, chrom):
    """Keep interleaving PS distinct. Zero marks an eligible unphased site."""
    pairs = _pair_counts(positions)
    order = np.argsort(phase_sets, kind='stable')
    ordered = phase_sets[order]
    begin = np.searchsorted(ordered, 1)
    ps = ordered[begin:]
    x = positions[order[begin:]]
    if len(x) == 0:
        return pairs, np.zeros_like(pairs), x, x
    first = np.r_[True, ps[1:] != ps[:-1]]
    starts = np.flatnonzero(first)
    sizes = np.diff(np.r_[starts, len(x)])
    if np.any(sizes < 2):
        raise ValueError(f'{chrom} contains a singleton phase set')
    if not np.array_equal(ps[starts], x[starts]):
        raise ValueError(f'{chrom} PS does not identify the leftmost phased site')
    spans = x[starts + sizes - 1] - x[starts] + 1
    # Translate each sorted set intact. Even the closest sites from adjacent
    # groups then differ by more than the largest tested distance.
    stride = int(positions[-1]) + LIMITS[-1] + 1
    if stride * (len(sizes) + 1) > np.iinfo(np.int64).max:
        raise OverflowError(f'{chrom} coordinates exceed int64 range')
    packed = x + (np.cumsum(first, dtype=np.int64) - 1) * stride
    linked = _pair_counts(packed)
    if np.any(linked > pairs) or np.any(linked < 0):
        raise ArithmeticError(f'{chrom} invalid connected pair count')
    return pairs, linked, spans, sizes


def _median(x):
    return float(np.median(x)) if len(x) else None


def _metrics(counts, pairs, linked, spans, sizes, snvs, ab, dp, gq):
    sources = {k.decode('ascii'): int(n) for k, n in counts.items()}
    records = sum(sources.values())
    eligible = records - sources.get('INELIGIBLE', 0)
    phased = eligible - sources.get('UNPHASED', 0)
    if phased != int(sizes.sum()):
        raise ValueError('PHS totals and phase set membership differ')
    n50 = largest = max_sites = None
    if len(spans):
        desc = np.sort(spans)[::-1]
        cumulative = np.cumsum(desc, dtype=np.int64)
        n50 = int(desc[np.searchsorted(cumulative, (int(cumulative[-1]) + 1) // 2)])
        largest, max_sites = int(desc[0]), int(sizes.max())
    distance = []
    for low, high, n, m in zip((0, *LIMITS[:-1]), LIMITS, pairs.tolist(), linked.tolist()):
        distance.append(dict(lo_bp=low + 1, hi_bp=high, pairs=n, same_ps=m,
                             fraction=m/n if n else None))
    qc = dict(sites=snvs, ad_sites=len(ab), median_alt_fraction=_median(ab),
              alt_fraction_q25=float(np.percentile(ab, 25)) if len(ab) else None,
              alt_fraction_q75=float(np.percentile(ab, 75)) if len(ab) else None,
              extreme_ad_sites=int(np.count_nonzero((ab < 0.2) | (ab > 0.8))),
              dp_sites=len(dp), median_dp=_median(dp),
              gq_sites=len(gq), median_gq=_median(gq))
    return dict(records=records, eligible=eligible, phased=phased, blocks=len(spans),
                span_n50_bp=n50, span_median_bp=_median(spans),
                largest_span_bp=largest, largest_block_sites=max_sites,
                sources=sources, distance=distance, snv_qc=qc)


@lru_cache(maxsize=128)
def _format(raw):
    keys = raw.split(b':')
    if len(set(keys)) != len(keys):
        raise ValueError(f'Duplicate FORMAT field in {raw!r}')
    return (len(keys), keys.index(b'GT'), keys.index(b'PS'), keys.index(b'PHS'),
            *(keys.index(k) if k in keys else None for k in (b'AD', b'DP', b'GQ')),
            tuple(keys.index(k) for k in (b'PGT', b'PID', b'HP', b'PQ') if k in keys))


def _chromosome(stream, chrom, expected):
    digest = hashlib.sha256()
    chrom_bytes = chrom.encode()
    positions, groups = array('q'), array('q')
    ad, dp, gq = array('d'), array('q'), array('d')
    counts = Counter()
    last_pos, last_eligible, snvs = 0, False, 0
    for i in range(expected['records']):
        line = stream.readline()
        digest.update(line)
        fields = line[:-1].split(b'\t')
        if len(fields) != 10 or fields[0] != chrom_bytes or not line.endswith(b'\n'):
            raise ValueError(f'{chrom} row {i+1} missing, truncated or out of order')
        pos = int(fields[1])
        nf, ig, ip, ih, ia, idepth, iq, stale = _format(fields[8])
        sample = fields[9].split(b':')
        if len(sample) != nf or any(sample[j] != b'.' for j in stale):
            raise ValueError(f'{chrom}:{pos} invalid FORMAT or stale phase fields')
        gt, raw_ps, source = sample[ig], sample[ip], sample[ih]
        counts[source] += 1
        eligible = source != b'INELIGIBLE'
        if pos < 1 or pos < last_pos or (pos == last_pos and (eligible or last_eligible)):
            raise ValueError(f'{chrom}:{pos} unsorted records or repeated eligible coordinate')
        last_pos, last_eligible = pos, eligible
        if source in ASSIGNED:
            if gt not in (b'0|1', b'1|0') or not raw_ps.isdigit() or not 0 < int(raw_ps) <= pos:
                raise ValueError(f'{chrom}:{pos} invalid phased GT or PS')
            ps = int(raw_ps)
        else:
            if (source not in (b'INELIGIBLE', b'UNPHASED') or raw_ps != b'.' or
                    b'|' in gt or (eligible and gt not in (b'0/1', b'1/0'))):
                raise ValueError(f'{chrom}:{pos} inconsistent GT, PS or PHS')
            ps = 0
        if not eligible:
            continue
        ref, alt = fields[3], fields[4]
        if (fields[6] != b'PASS' or not DNA.fullmatch(ref) or not DNA.fullmatch(alt)
                or ref.upper() == alt.upper()):
            raise ValueError(f'{chrom}:{pos} invalid eligible allele or FILTER')
        positions.append(pos)
        groups.append(ps)
        if len(ref) != 1 or len(alt) != 1:
            continue
        snvs += 1
        if ia is not None and sample[ia] != b'.':
            values = sample[ia].split(b',')
            if len(values) != 2:
                raise ValueError(f'{chrom}:{pos} AD is not a REF,ALT pair')
            if b'.' not in values:
                r, a = map(int, values)
                if min(r, a) < 0:
                    raise ValueError(f'{chrom}:{pos} negative AD')
                if r + a > 0:
                    ad.append(a / (r + a))
        if idepth is not None and sample[idepth] != b'.':
            d = int(sample[idepth])
            if d < 0:
                raise ValueError(f'{chrom}:{pos} negative DP')
            dp.append(d)
        if iq is not None and sample[iq] != b'.':
            q = float(sample[iq])
            if q < 0 or not math.isfinite(q):
                raise ValueError(f'{chrom}:{pos} invalid GQ')
            gq.append(q)
    if digest.hexdigest() != expected['records_sha256']:
        raise ValueError(f'{chrom} sequential record SHA-256 differs from native summary')
    x, ps = (np.frombuffer(a, dtype=np.int64) for a in (positions, groups))
    pairs, linked, spans, sizes = _connect(x, ps, chrom)
    arrays = (spans, sizes, np.frombuffer(ad, dtype=np.float64),
              np.frombuffer(dp, dtype=np.int64), np.frombuffer(gq, dtype=np.float64))
    metrics = _metrics(counts, pairs, linked, spans, sizes, snvs, *arrays[2:])
    if (metrics['sources'] != expected['sources'] or metrics['blocks'] != expected['blocks']
            or metrics['phased'] != expected['phased_sites']
            or metrics['records'] != expected['records']):
        raise ValueError(f'{chrom} counts or PHS disagree with native summary')
    metrics['records_sha256'] = digest.hexdigest()
    return metrics, counts, pairs, linked, snvs, arrays


class _HashingReader:
    """Compute the compressed file digest simultaneously with the VCF scan."""
    def __init__(self, handle):
        self.handle = handle
        self.h = hashlib.sha256()
        self.length = 0

    def read(self, n=-1):
        data = self.handle.read(n)
        self.h.update(data)
        self.length += len(data)
        return data


def run(donor, vcf, output_dir):
    """Audit a complete donor gather. Refuse to publish on any discrepancy."""
    vcf, out = Path(vcf), Path(output_dir)
    if out.resolve() == vcf.parent.resolve() or vcf.parent.resolve() in out.resolve().parents:
        raise ValueError('Write audit results outside the nuclear product folder')
    if (out / 'continuity.json').exists():
        raise FileExistsError(out / 'continuity.json')
    summary = vcf.with_name('summary.json')
    index = vcf.with_name(vcf.name + '.csi')
    receipt = vcf.with_name('receipt.json')
    paths = (vcf, summary, index, receipt)
    def identity():
        values = []
        for path in paths:
            s = path.stat()
            values.append((s.st_dev, s.st_ino, s.st_size, s.st_mtime_ns))
        return values
    before = identity()
    raw_receipt = receipt.read_bytes()
    record = json.loads(raw_receipt)
    raw_summary = summary.read_bytes()
    meta = json.loads(raw_summary)
    order = meta['expected_order']
    if (not order or len(set(order)) != len(order) or not meta['complete_nuclear'] or
            meta['omitted'] or order != meta['published_order'] or
            meta['sample'] != donor or set(meta['contigs']) != set(order) or
            record['request']['spec']['sample'] != donor or
            record['request']['spec']['version'] != meta['version'] or
            record['request']['omitted'] or set(record['request']['units']) != set(order)):
        raise ValueError(f'{donor} gather sample, version, scope or order differs')
    stamps = record['products']
    for path, data in ((summary, raw_summary), (index, index.read_bytes())):
        if [len(data), hashlib.sha256(data).hexdigest()] != stamps[path.name]:
            raise ValueError(f'{path.name} size or SHA-256 differs from native receipt')
    counts, per_chrom, parts = Counter(), {}, []
    pairs = np.zeros(len(LIMITS), dtype=np.int64)
    linked = np.zeros_like(pairs)
    snvs = 0
    with vcf.open('rb') as handle:
        reader = _HashingReader(handle)
        with gzip.GzipFile(fileobj=reader, mode='rb') as stream:
            line = stream.readline()
            while line.startswith(b'##'):
                line = stream.readline()
            if line != b'#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t' + donor.encode() + b'\n':
                raise ValueError(f'{donor} incorrect VCF header or sample column')
            for c in order:
                row, local_counts, p, q, n, arrays = _chromosome(stream, c, meta['contigs'][c])
                per_chrom[c] = row
                counts.update(local_counts)
                pairs += p
                linked += q
                snvs += n
                parts.append(arrays)
            if stream.read(1):
                raise ValueError(f'{donor} extra content after expected records')
        if [reader.length, reader.h.hexdigest()] != stamps[vcf.name]:
            raise ValueError(f'{vcf.name} size or SHA-256 differs from native receipt')
    spans, sizes, ad, dp, gq = (np.concatenate(vals) for vals in zip(*parts))
    parts.clear()
    total = _metrics(counts, pairs, linked, spans, sizes, snvs, ad, dp, gq)
    if (total['records'] != meta['total']['records'] or
            total['phased'] != meta['total']['phased_sites'] or
            total['blocks'] != meta['total']['blocks'] or before != identity()):
        raise ValueError(f'{donor} total mismatch or input changed during scan')
    result = dict(donor=donor, vcf=str(vcf), version=meta['version'], verified=True,
                  native_receipt_verified=True, receipt_sha256=hashlib.sha256(raw_receipt).hexdigest(),
                  products={p.name: stamps[p.name] for p in (vcf, index, summary)},
                  contigs=per_chrom, total=total,
                  definitions=dict(
                      eligible='PHS other than INELIGIBLE, including UNPHASED and small indels',
                      span_n50_bp='Inclusive PS spans on each contig, weighted by span. Overlap retained.',
                      distance='All unordered eligible site pairs on the same contig, both limits inclusive. Numerator requires identical nonmissing PS. Denominator includes unphased sites.',
                      snv_qc='Eligible SNV FORMAT values. Nonmissing DP and GQ. ALT/(REF+ALT) for complete positive-total AD. Extreme AD fraction below 0.2 or above 0.8.',
                      verified='Native gather file hashes and sizes, sample, order, chromosome digests, counts and phase fields. Does not test biological accuracy or exercise index queries.'))
    out.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=out, prefix='.continuity-') as stage:
        temp = Path(stage) / 'continuity.json'
        temp.write_text(json.dumps(result, indent=2, allow_nan=False) + '\n')
        temp.replace(out / temp.name)
    return result
