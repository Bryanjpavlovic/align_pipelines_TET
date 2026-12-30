"""Read-only final VCF audit, one native autosome at a time.

Caller preservation is exact. All comparisons with the previous phase gather
are descriptive. Neither a change of caller nor a phase disagreement determines
which version is correct. The independent assembly scores use screened windows
in verify_prod. This module measures continuity across the complete autosomes.
"""

from array import array
from bisect import bisect_right
from collections import Counter, defaultdict, namedtuple
from contextlib import closing, contextmanager
from functools import lru_cache
import gzip
import hashlib
import json
from pathlib import Path
import re

# Same bins and PS interpretation as the original WGS continuity audit.
LIMITS = (100, 500, 1000, 5000, 10000, 50000, 100000, 500000, 1000000, 5000000)
SOURCES = ('READ', 'POPULATION', 'FAMILY', 'HIC', 'ASSEMBLY', 'RELATIVE')
ASSIGNED = frozenset(SOURCES + tuple(k + '_LINKED' for k in SOURCES))
STALE = frozenset(('PGT', 'PID', 'HP', 'PQ'))
PHASE = STALE | {'GT', 'PS', 'PHS'}
DNA = re.compile('[ACGT]+')
Site = namedtuple('Site', 'pos ref alt kind source epoch bit')
KINDS = ('snp', 'indel', 'other')
ARMS = ('old', 'new')
COUNT_KEYS = (
    tuple(a + '_' + k for a in ARMS for k in ('records', 'blocks', 'eligible', 'phased'))
    + tuple(a + '_' + b + '_' + k for a in ARMS for b in ('eligible', 'phased') for k in KINDS)
    + tuple(a + '_' + k for a in ('lost', 'retained', 'gained') for k in KINDS)
    + (
        'shared_snp_pairs',
        'old_links',
        'new_links',
        'retained_links',
        'lost_links',
        'gained_links',
        'discordant_links',
    )
)
MAX_KEYS = tuple(a + '_' + b for a in ARMS for b in ('largest_span_bp', 'largest_block_sites'))
MAP_KEYS = ('old_sources', 'new_sources', 'lost_sources', 'gained_sources', 'source_transitions')
DEFINITIONS = {
    'scope': 'Whole autosomes, including difficult sequence. Descriptive continuity and allele turnover only.',
    'old': 'Original DeepVariant nuclear phase gather, restricted to staged autosomes.',
    'new': 'Staged GATK autosomal phase gather, checked against every filtered master record.',
    'eligible': 'PASS sequence 0/1 heterozygotes marked eligible by the composer. PHS excludes INELIGIBLE.',
    'indel': 'Simple anchored length change of 1 to 49 bp. Complex and larger events are counted as other.',
    'retained': 'Eligible in both gathers with identical POS, REF and ALT. Representation changes count as loss and gain.',
    'sources': 'PHS counts include all records. Transitions use old>new labels on retained eligible sites only.',
    'links': 'Consecutive shared eligible SNPs per chromosome. Both endpoints must be phased in an uninterrupted PS in that arm. An intervening different PS breaks the link. Unphased intervening markers do not reset an explicit PS.',
    'discordant_links': 'Relative orientations differ among links retained in both arms. Whole-block reversal is equivalent. This is not an error rate.',
    'distance': 'All pairs of eligible markers in each distance band. same_ps counts pairs with the same explicit PS, allowing interleaving. Spans include both endpoints and may overlap.',
    'fractions': 'Rates use pooled counts. Undefined fractions are null. Span N50 is reported separately for each chromosome.',
}


def _header(line, donor, path):
    if line.rstrip('\r\n').split('\t') != [
        '#CHROM',
        'POS',
        'ID',
        'REF',
        'ALT',
        'QUAL',
        'FILTER',
        'INFO',
        'FORMAT',
        donor,
    ]:
        raise ValueError(f'{path} must contain exactly the sample {donor}')


@contextmanager
def _indexed(path, donor, chrom, index=None, order=None):
    import pysam

    if index is None:
        index = next((str(path) + s for s in ('.csi', '.tbi') if Path(str(path) + s).is_file()), None)
    if not index or not Path(index).is_file():
        raise ValueError(f'Missing index for {path}')
    with pysam.TabixFile(str(path), index=str(index)) as tab:
        header = list(tab.header)
        _header(header[-1] if header else '', donor, path)
        if chrom not in tab.contigs or (order is not None and list(tab.contigs) != order):
            raise ValueError(f'Unexpected indexed contig(s) for {donor} {chrom} in {path}')
        yield tab.fetch(chrom)


def _caller(path, donor):
    # Read the original chromosome file in full, independently of its index.
    with gzip.open(path, 'rt', newline='') as f:
        for line in f:
            if not line.startswith('##'):
                _header(line, donor, path)
                break
        else:
            raise ValueError(f'Missing caller header for {donor}')
        for line in f:
            if not line.endswith('\n'):
                raise ValueError(f'Truncated caller record for {donor}')
            yield line[:-1]


@lru_cache(maxsize=256)
def _keys(fmt):
    keys = tuple(fmt.split(':'))
    if 'GT' not in keys or len(set(keys)) != len(keys):
        raise ValueError(f'Missing GT or duplicate FORMAT in {fmt}')
    return keys


def _fields(r, caller=False):
    keys, vals = _keys(r[8]), r[9].split(':')
    if len(vals) > len(keys) or (not caller and len(vals) != len(keys)):
        raise ValueError(f'{r[0]}:{r[1]} invalid FORMAT field count')
    return dict(zip(keys, vals + ['.'] * (len(keys) - len(vals))))


def _check_master(raw, row, fields, label):
    parent = raw.split('\t')
    if len(parent) != 10 or row[:8] != parent[:8]:
        raise ValueError(f'{label} changed record, FILTER, INFO or order')
    orig = _fields(parent, caller=True)
    if orig.keys() - PHASE != fields.keys() - PHASE or any(
        orig[k] != fields[k] for k in orig.keys() - PHASE
    ):
        raise ValueError(f'{label} changed nonphase FORMAT')
    if sorted(orig['GT'].replace('|', '/').split('/')) != sorted(
        fields['GT'].replace('|', '/').split('/')
    ):
        raise ValueError(f'{label} changed genotype or ploidy')


def _kind(pos, ref, alt):
    if len(ref) == len(alt) == 1:
        return 'snp'
    if (
        min(len(ref), len(alt)) == 1
        and abs(len(ref) - len(alt)) <= 49
        and (ref[0] == alt[0] or (pos == 1 and ref[-1] == alt[-1]))
    ):
        return 'indel'
    return 'other'


def _bins(positions):
    """Count every pair once, using only the ordered vector of positions."""
    if len(positions) < 2:
        return [0] * len(LIMITS)
    below = len(positions) * (len(positions) + 1) // 2
    bands = []
    for high in LIMITS:
        upto = sum(bisect_right(positions, pos + high, i + 1) for i, pos in enumerate(positions))
        bands.append(upto - below)
        below = upto
    return bands


def _continuity(positions, blocks):
    # Translate each phased set intact into one packed vector, with a gap
    # larger than the last bin. A PS may be interrupted by other PS values.
    spans, packed = [], array('q')
    offset = 0
    for ps, markers in blocks.items():
        if len(markers) < 2:
            raise ValueError(f'Singleton phase set {ps}')
        span = markers[-1] - ps + 1
        spans.append(span)
        packed.extend(offset + pos - ps for pos in markers)
        offset += span + LIMITS[-1]
    half, n50 = (sum(spans) + 1) // 2, None
    for span in sorted(spans, reverse=True):
        half -= span
        if half <= 0:
            n50 = span
            break
    all_pairs, linked = _bins(positions), _bins(packed)
    if any(m < 0 or m > n for m, n in zip(linked, all_pairs)):
        raise ValueError('Invalid PS distance counts')
    return dict(
        blocks=len(blocks),
        largest_span_bp=max(spans, default=0),
        largest_block_sites=max(map(len, blocks.values()), default=0),
        span_n50_bp=n50,
        pairs=all_pairs,
        same_ps=linked,
    )


def _sites(chrom, lines, stats, master=None):
    """Yield sorted, uniquely positioned eligible markers, retaining no VCF rows."""
    raw, caller = hashlib.sha256(), hashlib.sha256()
    positions, blocks, counts, sources = array('q'), {}, Counter(), Counter()
    last_pos, last_eligible, last_ps, epoch = 0, False, None, 0
    for line in lines:
        raw.update((line + '\n').encode())
        r = line.split('\t')
        if len(r) != 10 or r[0] != chrom:
            raise ValueError(f'{chrom} unexpected record or sample count')
        pos = int(r[1])
        label = f'{chrom}:{pos}'
        f = _fields(r)
        if any(f.get(k, '.') != '.' for k in STALE) or 'PHS' not in f or 'PS' not in f:
            raise ValueError(f'{label} stale or missing phase fields')
        if master is not None:
            original = next(master, None)
            if original is None:
                raise ValueError(f'{label} extra record in final gather')
            caller.update((original + '\n').encode())
            _check_master(original, r, f, label)
        gt, source, ident = f['GT'], f['PHS'], f['PS']
        eligible, phased = source != 'INELIGIBLE', source in ASSIGNED
        if pos < 1 or pos < last_pos or (pos == last_pos and (last_eligible or eligible)):
            raise ValueError(f'{label} unsorted or repeated eligible coordinate')
        last_pos, last_eligible = pos, eligible
        sources[source] += 1
        counts['records'] += 1
        if phased:
            if gt not in ('0|1', '1|0') or not ident.isdigit():
                raise ValueError(f'{label} invalid phased GT or PS')
            ps = int(ident)
            if ps not in blocks:
                if ps != pos:
                    raise ValueError(f'{label} PS does not start at first marker')
                blocks[ps] = array('q')
            blocks[ps].append(pos)
            if ps != last_ps:
                epoch += 1
                last_ps = ps
        elif (
            source not in ('INELIGIBLE', 'UNPHASED')
            or ident != '.'
            or '|' in gt
            or (eligible and gt not in ('0/1', '1/0'))
        ):
            raise ValueError(f'{label} inconsistent GT, PHS or PS')
        if not eligible:
            continue
        ref, alt = r[3].upper(), r[4].upper()
        if r[6] != 'PASS' or not DNA.fullmatch(ref) or not DNA.fullmatch(alt) or ref == alt:
            raise ValueError(f'{label} invalid eligible allele or FILTER')
        kind = _kind(pos, ref, alt)
        counts['eligible'] += 1
        counts['eligible_' + kind] += 1
        if phased:
            counts['phased'] += 1
            counts['phased_' + kind] += 1
        positions.append(pos)
        yield Site(pos, ref, alt, kind, source, epoch if phased else 0, int(gt[0]))
    if master is not None and next(master, None) is not None:
        raise ValueError(f'{chrom} missing caller record in final gather')
    if not counts['records']:
        raise ValueError(f'No records on {chrom}')
    stats.update(counts)
    stats.update(_continuity(positions, blocks))
    stats.update(sources=dict(sources), records_sha256=raw.hexdigest())
    if master is not None:
        stats['caller_records_sha256'] = caller.hexdigest()


def _compare(old, new):
    counts, lost, gained, transitions = Counter(), Counter(), Counter(), Counter()
    prev = None
    a, b = next(old, None), next(new, None)
    while a is not None or b is not None:
        if b is None or (a is not None and a[:3] < b[:3]):
            counts['lost_' + a.kind] += 1
            lost[a.source] += 1
            a = next(old, None)
            continue
        if a is None or b[:3] < a[:3]:
            counts['gained_' + b.kind] += 1
            gained[b.source] += 1
            b = next(new, None)
            continue
        counts['retained_' + a.kind] += 1
        transitions[a.source + '>' + b.source] += 1
        if a.kind == 'snp':
            if prev is not None:
                p, q = prev
                before = a.epoch != 0 and p.epoch == a.epoch
                after = b.epoch != 0 and q.epoch == b.epoch
                counts['shared_snp_pairs'] += 1
                counts['old_links'] += int(before)
                counts['new_links'] += int(after)
                if before and after:
                    counts['retained_links'] += 1
                    counts['discordant_links'] += int((a.bit ^ p.bit) != (b.bit ^ q.bit))
                elif before:
                    counts['lost_links'] += 1
                elif after:
                    counts['gained_links'] += 1
            prev = a, b
        a, b = next(old, None), next(new, None)
    return dict(
        counts,
        lost_sources=dict(lost),
        gained_sources=dict(gained),
        source_transitions=dict(transitions),
    )


def _fraction(n, d):
    return n / d if d else None


def _rates(record):
    for a in ARMS:
        for k in ('', '_snp', '_indel', '_other'):
            record[a + '_phased_fraction' + k] = _fraction(
                record[a + '_phased' + k], record[a + '_eligible' + k]
            )
    for k in KINDS:
        record['retained_fraction_' + k] = _fraction(
            record['retained_' + k], record['old_eligible_' + k]
        )
    record['discordant_link_fraction'] = _fraction(record['discordant_links'], record['retained_links'])
    return record


def _distance(rows):
    bins = []
    for i, (lo, hi) in enumerate(zip((0, *LIMITS), LIMITS)):
        band = dict(lo_bp=lo + 1, hi_bp=hi)
        for a in ARMS:
            x, y = (sum(r[a + '_' + k][i] for r in rows) for k in ('pairs', 'same_ps'))
            band.update({a + '_pairs': x, a + '_same_ps': y, a + '_fraction': _fraction(y, x)})
        bins.append(band)
    return bins


def run(row, chrom, out, threads, call, final):
    """QC reads only. The worker persists this return value in its own receipt."""
    donor = row['donor']
    order = row['native_autosomes']
    order = order.split(',') if isinstance(order, str) else list(order)
    if chrom not in order or len(set(order)) != len(order) or row.get('policy') != 'STAGE_GATK_FULL':
        raise ValueError(f'Outside staged scope for {donor} {chrom}')
    paths = [Path(p) for p in (row['baseline_for_comparison'], call['vcf'], final['vcf'])]
    if len(set(p.resolve() for p in paths)) != 3:
        raise ValueError('Expected three separate baseline, caller and staged VCFs')
    summary = json.loads(Path(final['summary']).read_text())
    published = summary['published_order']
    if (
        summary['sample'] != donor
        or ('version' in row and summary.get('version') != row['version'])
        or len(published) != len(order)
        or set(published) != set(order)
        or set(summary['contigs']) != set(order)
        or summary['complete_nuclear']
    ):
        raise ValueError(f'{donor} incorrect staged sample or autosome scope')
    old, new = {}, {}
    with _indexed(paths[0], donor, chrom) as prev, _indexed(
        paths[2], donor, chrom, final.get('csi'), published
    ) as stage:
        with closing(_caller(paths[1], donor)) as caller:
            compared = _compare(_sites(chrom, prev, old), _sites(chrom, stage, new, caller))
    expected = summary['contigs'][chrom]
    for key in (
        'records',
        'sources',
        'phased_sites',
        'blocks',
        'records_sha256',
        'caller_records_sha256',
    ):
        if expected[key] != new.get('phased' if key == 'phased_sites' else key, 0):
            raise ValueError(f'{donor} {chrom} inconsistent gather summary for {key}')
    metrics = {k: 0 for k in COUNT_KEYS}
    metrics.update(compared)
    for arm, values in zip(ARMS, (old, new)):
        metrics.update({arm + '_' + k: v for k, v in values.items()})
    for k in KINDS:
        if (
            metrics['retained_' + k] + metrics['lost_' + k] != metrics['old_eligible_' + k]
            or metrics['retained_' + k] + metrics['gained_' + k] != metrics['new_eligible_' + k]
        ):
            raise ValueError(f'{donor} {chrom} {k} retention accounting error')
    return dict(
        _rates(metrics),
        donor=donor,
        chrom=chrom,
        native_autosomes=order,
        genotype_records_checked=metrics['new_records'],
        passed=True,
    )


def summarize(results):
    """Pool numerators and denominators within each donor, never across chromosomes for links."""
    grouped, donors, reasons, warnings = defaultdict(dict), {}, [], []
    if not results:
        reasons.append('No final autosome audits')
    for (donor, chrom), data in sorted(results.items()):
        if (data.get('donor'), data.get('chrom'), data.get('passed')) != (donor, chrom, True):
            reasons.append(f'{donor} {chrom} missing or mismatched final audit')
            continue
        grouped[donor][chrom] = data
    for donor, group in sorted(grouped.items()):
        rows = list(group.values())
        order = rows[0]['native_autosomes']
        if set(order) != set(group) or any(r['native_autosomes'] != order for r in rows):
            reasons.append(f'{donor} final audit chromosome set incomplete or inconsistent')
            continue
        d = {k: sum(r[k] for r in rows) for k in COUNT_KEYS + ('genotype_records_checked',)}
        if d['genotype_records_checked'] != d['new_records']:
            reasons.append(f'{donor} incomplete genotype check')
        d.update({k: max(r[k] for r in rows) for k in MAX_KEYS})
        for k in MAP_KEYS:
            combined = Counter()
            for r in rows:
                combined.update(r[k])
            d[k] = dict(combined)
        d['autosomes'] = len(rows)
        d['distance'] = _distance(rows)
        donors[donor] = _rates(d)
        for source in SOURCES:
            a, b = (
                sum(d[arm + '_sources'].get(tag, 0) for tag in (source, source + '_LINKED'))
                for arm in ARMS
            )
            if a and not b:
                warnings.append(f'{donor} {source} phase assignments fell from {a} to zero')
        for k in ('eligible_snp', 'eligible_indel', 'phased_snp', 'phased_indel', 'links'):
            if d['new_' + k] < d['old_' + k]:
                warnings.append(f"{donor} {k} decreased from {d['old_' + k]} to {d['new_' + k]}")
    return dict(
        passed=not reasons, reasons=reasons, warnings=warnings, donors=donors, definitions=DEFINITIONS
    )
