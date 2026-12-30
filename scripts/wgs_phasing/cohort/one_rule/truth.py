"""Score normalized candidates against a matched native qualified assembly.

Coordinates are zero-based half-open. Score strict representation and unordered
diploid genotype matches for simple biallelic SNPs and anchored 1–49 bp indels.
An unmatched call may be haplotype equivalent under another representation.
The primary counts use heterozygous targets. all_* also includes hom-alt.
For each method, shared_* uses just its linked pairs also linked by dv.

Use the same callable bases for every method. A record's entire REF and a
pair's entire span must fit one unbroken eligible segment of one core.
No caller outcome defines a mask or changes the assembly denominator.
"""

from collections import Counter
from contextlib import ExitStack
from cmp_alleles import Continuity, DNA, Intervals, row, with_overlap

KINDS = ('snp', 'indel')


def _kind(v):
    if len(v.alleles) != 2 or not all(DNA.fullmatch(a) for a in v.alleles):
        return None
    ref, alt = v.alleles
    if ref == alt or min(len(ref), len(alt)) != 1:
        return None
    if len(ref) == len(alt):
        return 'snp'
    anchored = ref[0] == alt[0] or (v.pos == 0 and ref[-1] == alt[-1])
    return 'indel' if anchored and abs(len(ref) - len(alt)) <= 49 else None


def _key(v):
    return (v.pos, *v.alleles, tuple(sorted(v.gt)))


def _fetch(tab, chrom, a, b):
    if chrom not in tab.contigs:
        return ()
    return tab.fetch(chrom, a, b)


def _bed(tab, chrom, a, b, columns):
    end = 0
    rows = []
    for line in _fetch(tab, chrom, a, b):
        fields = line.split('\t')
        lo, hi = map(int, fields[1:3])
        if len(fields) < columns or fields[0] != chrom or not end <= lo < hi:
            raise ValueError('Malformed, overlapping or unsorted assembly BED at ' + line)
        rows.append((lo, hi, *fields[3:]))
        end = hi
    return Intervals(rows)


def _vcf(tab, chrom, a, b, assembly=False):
    for fields, overlap in with_overlap(_fetch(tab, chrom, a, b)):
        v = row(fields, 9)
        if (
            overlap
            or fields[0] != chrom
            or v.gt is None
            or v.filt != 'PASS'
            or (not assembly and (len(v.alleles) != 2 or not any(v.gt)))
        ):
            raise ValueError(
                'Invalid comparison input at %s:%d in %s' % (chrom, v.pos + 1, tab.filename)
            )
        yield v


def _open(stack, path, index, chrom, donor=None, optional=False):
    import pysam

    t = stack.enter_context(pysam.TabixFile(str(path), index=str(index)))
    if donor is not None:
        if [h.split('\t')[9:] for h in t.header if h.startswith('#CHROM\t')] != [[donor]]:
            raise ValueError('Expected single %s sample in %s' % (donor, path))
    if not optional and chrom not in t.contigs:
        raise ValueError('Missing %s in %s' % (chrom, path))
    return t


def _assembly_tabs(stack, p, chrom, donor=None):
    keys = ('mask', 'context') if donor is None else ('mask', 'context', 'asm', 'phase')
    return {
        k: _open(
            stack,
            p[k],
            p.get(k + '_idx', str(p[k]) + '.csi'),
            chrom,
            donor if k == 'asm' else None,
            k == 'context',
        )
        for k in keys
    }


def _subtract(rows, cuts):
    """Both lists are sorted and disjoint. Preserve original segment boundaries."""
    j = 0
    for a, b in rows:
        while j < len(cuts) and cuts[j][1] <= a:
            j += 1
        while j < len(cuts) and cuts[j][0] < b:
            lo, hi = cuts[j]
            if lo > a:
                yield a, lo
            a = max(a, hi)
            if a >= b:
                break
            j += 1
        if a < b:
            yield a, b


def _allowed(tabs, chrom, a, b, supplied=None):
    if a < 0 or a >= b:
        raise ValueError('Invalid core')
    mask = _bed(tabs['mask'], chrom, a, b, 3)
    context = _bed(tabs['context'], chrom, a, b, 4)
    clipped = [(max(a, x), min(b, y)) for x, y, *_ in mask.rows]
    # Both matched bundles use comma-separated SIMPLE_REPEAT / CONSENSUS_SV.
    # Conservatively exclude any additional flagged context as well.
    cuts = []
    for lo, hi, labels, *_ in context.rows:
        tags = set(labels.split(','))
        if tags - {'NONE'}:
            cuts.append((lo, hi))
    allowed = list(_subtract(clipped, cuts))
    if supplied is not None:
        previous = a
        gaps = []
        for x, y in sorted(supplied):
            if not previous <= x < y <= b:
                raise ValueError('Scoring mask outside core or overlapping')
            if x > previous:
                gaps.append((previous, x))
            previous = y
        if previous < b:
            gaps.append((previous, b))
        allowed = list(_subtract(allowed, gaps))
    return mask, allowed


def callable_intervals(p, chrom, start, end):
    """Prescreen intervals after excluding difficult assembly contexts."""
    with ExitStack() as stack:
        tabs = _assembly_tabs(stack, p, chrom)
        return _allowed(tabs, chrom, start, end)[1]


def _reference(tabs, chrom, a, b, supplied):
    mask, allowed = _allowed(tabs, chrom, a, b, supplied)
    prescreen = Intervals(allowed)
    spans = {}
    for lo, hi, ps, n, *_ in _bed(tabs['phase'], chrom, a, b, 5).rows:
        if int(ps) != lo + 1 or int(n) < 2:
            raise ValueError('Invalid supported assembly phase block')
        spans['PS:' + ps] = (lo, hi)
    targets = {}
    ambiguous = []
    for v in _vcf(tabs['asm'], chrom, a, b, assembly=True):
        if not mask.contains(v.pos, v.end):
            raise ValueError('Qualified record outside genotype-callable mask')
        if v.phased:
            lo, hi = spans.get(v.block, (-1, -1))
            if not (lo <= v.pos < v.end <= hi and v.gt[0] != v.gt[1]):
                raise ValueError('Phased record inconsistent with assembly BED')
        if not prescreen.contains(v.pos, v.end) or _kind(v) is None:
            # Do not count a smaller candidate on the unmasked part of a
            # partially excluded assembly allele as a false positive.
            ambiguous.append((v.pos, v.end))
        elif any(v.gt):
            targets[_key(v)] = v
    return Intervals(_subtract(allowed, ambiguous)), targets


def _candidate(calls, phased, chrom, a, b, mask):
    observed = {}
    expected = set()
    for v in _vcf(calls, chrom, a, b):
        k = _key(v)
        expected.add(k)
        if _kind(v) and mask.contains(v.pos, v.end):
            observed[k] = v
    epochs = {}
    continuity = Continuity()
    for v in _vcf(phased, chrom, a, b):
        k = _key(v)
        if k not in expected:
            raise ValueError('Phasing introduced or changed a genotype at %s:%d' % (chrom, v.pos + 1))
        expected.remove(k)
        epoch = continuity.observe(v)
        if epoch and v.block and v.block.startswith('PS:') and k in observed:
            epochs[k] = (epoch, v.gt)
    if expected:
        raise ValueError('Phasing dropped %d genotypes on %s' % (len(expected), chrom))
    return observed, epochs


def _phase_counts(targets, phases, mask):
    """Link consecutive eligible assembly hets of one kind and supported PS."""
    names = (
        'phase_pairs',
        'linked',
        'discordant',
        'shared_linked',
        'shared_discordant',
        'dv_shared_discordant',
    )
    counts = {(kind, m): Counter(dict.fromkeys(names, 0)) for kind in KINDS for m in phases}
    last = {}
    for key, v in targets.items():
        if not v.phased:
            continue
        kind = _kind(v)
        prior = last.get((v.block, kind))
        last[v.block, kind] = key
        if prior is None or not mask.contains(prior[0], v.end):
            continue
        linked = {}
        for m, epochs in phases.items():
            p, q = epochs.get(prior), epochs.get(key)
            if p and q and p[0] == q[0]:
                linked[m] = int((p[1] != targets[prior].gt) != (q[1] != v.gt))
        for m in phases:
            stats = counts[kind, m]
            stats['phase_pairs'] += 1
            if m in linked:
                stats['linked'] += 1
                stats['discordant'] += linked[m]
                if 'dv' in linked:
                    stats['shared_linked'] += 1
                    stats['shared_discordant'] += linked[m]
                    stats['dv_shared_discordant'] += linked['dv']
    return counts


def _metrics(truth, calls, prefix):
    return {
        prefix + 'truth': len(truth),
        prefix + 'tp': len(truth & calls),
        prefix + 'fp': len(calls - truth),
        prefix + 'fn': len(truth - calls),
    }


def _core(tabs, queries, chrom, a, b, supplied):
    mask, targets = _reference(tabs, chrom, a, b, supplied)
    bp = sum(y - x for x, y in mask.rows)
    candidates = {'assembly': targets}
    phases = {}
    for m, (calls, phased) in queries.items():
        candidates[m], phases[m] = _candidate(calls, phased, chrom, a, b, mask)
    counts = _phase_counts(targets, phases, mask)
    for kind in KINDS:
        variants = {
            m: {k for k, v in rows.items() if _kind(v) == kind} for m, rows in candidates.items()
        }
        het = {m: {k for k in keys if k[-1] == (0, 1)} for m, keys in variants.items()}
        truth, dv = het['assembly'], het['dv']
        for m in queries:
            pred = het[m]
            yield dict(
                chrom=chrom,
                start=a,
                end=b,
                method=m,
                kind=kind,
                callable_bp=bp,
                gained=len((pred - dv) & truth),
                lost=len((dv - pred) & truth),
                new_fp=len(pred - dv - truth),
                removed_fp=len(dv - pred - truth),
                **_metrics(truth, pred, ''),
                **_metrics(variants['assembly'], variants[m], 'all_'),
                **counts[kind, m]
            )


def evaluate(donor, chrom, cores, p, vcfs, phases, masks):
    """Return additive counts by core, kind and method for one donor and contig.

    Inputs require the matching reference and qualified bundle, and normalized
    single-sample candidate VCFs before and after phasing. callable_bp repeats
    per method and kind. Empty candidate files count as all false negatives.
    """
    if 'dv' not in vcfs or 'assembly' in vcfs or set(vcfs) != set(phases):
        raise ValueError('Need dv and matching candidate and phase file sets')
    cores = sorted(cores)
    if not cores or any(
        a < 0 or b <= a or (i and a < cores[i - 1][1]) for i, (a, b) in enumerate(cores)
    ):
        raise ValueError('Need disjoint cores')
    if any(masks.get(a) is None for a, _ in cores):
        raise ValueError('Missing core mask')
    with ExitStack() as stack:
        tabs = _assembly_tabs(stack, p, chrom, donor)
        queries = {}
        for m in vcfs:
            pair = tuple(
                _open(stack, path, str(path) + '.tbi', chrom, donor, True)
                for path in (vcfs[m], phases[m])
            )
            if any(t.contigs and chrom not in t.contigs for t in pair):
                raise ValueError('Wrong candidate contig for ' + m)
            queries[m] = pair
        return [r for a, b in cores for r in _core(tabs, queries, chrom, a, b, masks[a])]
