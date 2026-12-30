"""Compare finalized Barney candidates with the independent qualified assembly.

Work in native zero-based half-open intervals. All inputs must already be
normalized against the same reference. Keys include position, REF, ALT and
unordered diploid genotype. Measure simple biallelic SNPs and anchored indels
of 1 to 49 bp. This is strict representation concordance. Equivalent complex
haplotypes can disagree here. An FP means unsupported by the assembly under
these rules. It need not be a biological error.

A record must fit entirely inside a core and one genotype-callable interval.
Complex assembly loci mask their REF spans for all three methods. Complex
query records do not remove any assembly targets. Count each variant once
by its left anchor. No truth means recall is undefined. No queries means
support is undefined. Primary counts use het genotypes only. The all_ counts
also include homozygous alternatives. Context tags are descriptive only.

Within each core, pair successive eligible phased assembly hets of the same
kind and PS. Missing predictions cannot change this denominator. Assign each
pair to its right anchor's block, including links across block boundaries.
Require both exact het calls and one continuous explicit candidate PS.
A global reversal of a phase set is immaterial. These are read-phasing links,
not the final cohort phase sets. This module has no role in selecting regions,
routing calls, filtering candidates or updating production.
"""

from bisect import bisect_right
from collections import Counter
from contextlib import ExitStack
from pathlib import Path

from cmp_alleles import Continuity, DNA, Intervals, row, with_overlap

BLOCK = 50000
KINDS = ('snp', 'indel')
METHODS = ('dv', 'gatk', 'regional')
HET = (0, 1)
DIFFICULT = {'SIMPLE_REPEAT', 'CONSENSUS_SV'}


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
            raise ValueError('Invalid comparison input at %s:%d in %s' % (chrom, v.pos + 1, tab.filename))
        yield v


def _reference(tabs, chrom, a, b):
    mask = _bed(tabs['callable'], chrom, a, b, 3)
    context = _bed(tabs['context'], chrom, a, b, 4)
    spans = {}
    for lo, hi, ps, n, *_ in _bed(tabs['phase'], chrom, a, b, 5).rows:
        if int(ps) != lo + 1 or int(n) < 2:
            raise ValueError('Invalid supported assembly phase block')
        spans['PS:' + ps] = (lo, hi)
    targets = {}
    ambiguous = []
    for v in _vcf(tabs['qualified'], chrom, a, b, assembly=True):
        if not mask.contains(v.pos, v.end):
            raise ValueError('Qualified record outside genotype-callable mask')
        if v.phased:
            lo, hi = spans.get(v.block, (-1, -1))
            if not (lo <= v.pos < v.end <= hi and v.gt[0] != v.gt[1]):
                raise ValueError('Phased record inconsistent with assembly BED')
        if v.pos < a or v.end > b or _kind(v) is None:
            ambiguous.append((v.pos, v.end))
        elif any(v.gt):
            targets[_key(v)] = v
    return mask, context, Intervals(ambiguous), targets


def _candidate(calls, phased, chrom, a, b, mask, ambiguous, skipped):
    observed = {}
    expected = set()
    for v in _vcf(calls, chrom, a, b):
        k = _key(v)
        expected.add(k)
        kind = _kind(v)
        if not kind or v.pos < a or v.end > b:
            continue
        stats = skipped[(v.pos - a) // BLOCK, kind]
        i = bisect_right(ambiguous.ends, v.pos)
        if not mask.contains(v.pos, v.end):
            stats['outside_mask'] += 1
        elif i < len(ambiguous.rows) and ambiguous.rows[i][0] < v.end:
            stats['excluded_ambiguous'] += 1
        else:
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


def _phase_counts(targets, phases, a, counts, changes=()):
    last = {}
    for key, v in targets.items():
        if not v.phased:
            continue
        kind = _kind(v)
        prior = last.get((v.block, kind))
        last[v.block, kind] = key
        if prior is None:
            continue
        block = (v.pos - a) // BLOCK
        crosses = (prior[0] - a) // BLOCK != block
        switch = any(prior[0] < pos <= v.pos for pos in changes)
        linked = {}
        for method in METHODS:
            p = phases[method].get(prior)
            q = phases[method].get(key)
            if p and q and p[0] == q[0]:
                linked[method] = int((p[1] != targets[prior].gt) != (q[1] != v.gt))
        for method in METHODS:
            stats = counts[block, kind, method]
            stats['phase_pairs'] += 1
            stats['switch_pairs'] += int(switch)
            stats['cross_block_pairs'] += int(crosses)
            if method in linked:
                stats['linked'] += 1
                stats['switch_linked'] += int(switch)
                stats['switch_discordant'] += int(switch) * linked[method]
                stats['discordant'] += linked[method]
                stats['cross_block_linked'] += int(crosses)
                stats['cross_block_discordant'] += int(crosses) * linked[method]
                if 'dv' in linked:
                    stats['shared_linked'] += 1
                    stats['shared_discordant'] += linked[method]
                    stats['dv_shared_discordant'] += linked['dv']


def _metrics(truth, calls, prefix):
    return {
        prefix + 'truth': len(truth),
        prefix + 'tp': len(truth & calls),
        prefix + 'fp': len(calls - truth),
        prefix + 'fn': len(truth - calls),
    }


def _core(tabs, chrom, a, b, changes, locus=None):
    mask, context, ambiguous, targets = _reference(tabs, chrom, a, b)
    calls = {'assembly': targets}
    phases = {}
    fields = (
        'switch_pairs switch_linked switch_discordant phase_pairs linked discordant shared_linked shared_discordant '
        'dv_shared_discordant cross_block_pairs cross_block_linked '
        'cross_block_discordant outside_mask excluded_ambiguous'
    ).split()
    groups = [(i, kind) for i in range((b - a) // BLOCK) for kind in KINDS]
    counts = {
        (i, kind, method): Counter(dict.fromkeys(fields, 0)) for i, kind in groups for method in METHODS
    }
    for method in METHODS:
        skipped = {(i, kind): counts[i, kind, method] for i, kind in groups}
        calls[method], phases[method] = _candidate(
            tabs[method], tabs[method + '_phased'], chrom, a, b, mask, ambiguous, skipped
        )
    if locus is not None and chrom == 'CM054450.2' and a == 18500000:
        for k, v in targets.items():
            if _kind(v) == 'snp' and k[-1] == HET:
                locus.append(dict(start=v.pos, **{m: int(k in calls[m]) for m in METHODS}))
    _phase_counts(targets, phases, a, counts, changes)

    difficult = set()
    per_group = {g: {name: set() for name in calls} for g in groups}
    for name, rows in calls.items():
        for key, v in rows.items():
            per_group[(v.pos - a) // BLOCK, _kind(v)][name].add(key)
            if DIFFICULT.intersection(context.labels(v.pos, v.end)):
                difficult.add(key)

    for (i, kind), variants in per_group.items():
        lo = a + i * BLOCK
        hi = lo + BLOCK
        bp = sum(max(0, min(hi, y) - max(lo, x)) for x, y, *_ in mask.rows)
        het = {m: {k for k in keys if k[-1] == HET} for m, keys in variants.items()}
        truth, dv = het['assembly'], het['dv']
        for method in METHODS:
            pred = het[method]
            yield dict(
                chrom=chrom,
                start=lo,
                end=hi,
                method=method,
                kind=kind,
                callable_bp=bp,
                gained=len((pred - dv) & truth),
                lost=len((dv - pred) & truth),
                new_fp=len(pred - dv - truth),
                removed_fp=len(dv - pred - truth),
                **_metrics(truth, pred, ''),
                **_metrics(variants['assembly'], variants[method], 'all_'),
                **_metrics(truth & difficult, pred & difficult, 'difficult_'),
                **counts[i, kind, method]
            )


def evaluate(chrom, regions, asm_dir, inputs, phases, changes=(), locus=None):
    """Return additive counts by 50 kb block, method and kind on a single contig.

    callable_bp is raw assembly genotype-callable extent. It repeats in every
    method and kind for that block. shared_* compares links to DeepVariant.
    The caller must verify the assembly and reference bundle identity before
    invoking this scorer. Absence from a valid variant-only query means no call.
    """
    import pysam

    cores = sorted(regions)
    if set(inputs) != set(METHODS) or set(phases) != set(METHODS):
        raise ValueError('Expected dv, gatk, regional input and phase paths')
    if not cores or any(
        a < 0 or a >= b or (b - a) % BLOCK or (i and a < cores[i - 1][1])
        for i, (a, b) in enumerate(cores)
    ):
        raise ValueError('Need nonoverlapping cores with lengths divisible by 50 kb')
    with ExitStack() as stack:

        def tab(path, suffix, required=True):
            t = stack.enter_context(pysam.TabixFile(str(path), index=str(path) + suffix))
            if str(path).endswith('.vcf.gz'):
                if [h.split('\t')[9:] for h in t.header if h.startswith('#CHROM\t')] != [['C8861']]:
                    raise ValueError('Expected single C8861 sample in ' + str(path))
            if chrom not in t.contigs and (required or (suffix == '.tbi' and t.contigs)):
                raise ValueError('Missing %s in %s' % (chrom, path))
            return t

        base = Path(asm_dir)
        tabs = dict(
            qualified=tab(base / 'qualified.vcf.gz', '.csi'),
            callable=tab(base / 'genotype_callable.bed.gz', '.csi'),
            phase=tab(base / 'supported_phase.bed.gz', '.csi'),
            context=tab(base / 'context.bed.gz', '.csi', False),
        )
        for method in METHODS:
            tabs[method] = tab(inputs[method], '.tbi', False)
            tabs[method + '_phased'] = tab(phases[method], '.tbi', False)
        return [item for a, b in cores for item in _core(tabs, chrom, a, b, changes, locus)]
