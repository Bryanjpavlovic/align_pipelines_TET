"""Same-mask assembly scores with consistent explicit-PS semantics.

Local pairs are consecutive eligible assembly heterozygotes of one kind and
truth PS with a continuously callable connecting span. Distance pairs require
eligible endpoints in one truth PS and window; masked intervening bases may
occur. Neither denominator depends on a candidate. Explicit PS A/B/A links
the A endpoints in both primary scores. Historical uninterrupted-run scores
are returned separately and must not be mixed into primary decisions.

Maps: one-based (POS, REF, ALT) -> (PS, first GT allele, provenance). All maps,
including source-only arms, overlay existing GATK genotypes. Callers handle
reference/hash replay checks; new phase scores never equal old epoch scores
by assertion. No archived scores or fitted thresholds are required here.
"""

from collections import Counter, defaultdict

import panel_score_counts as fixed
import panel_truth as truth
from panel_alleles import Continuity

WINDOW_BP = 250000
SEMANTICS = "explicit_ps_v1"


def _require(condition, message):
    if not condition:
        raise ValueError(message)


def observe(tab, chrom, start, end, mask, override=None):
    """Return genotype keys, explicit phases and historical run phases.

    Phased records without explicit PS remain unassessed. Overlaying a hom-ref,
    hom-alt, no-call, multiallelic or filtered record is an error, not a genotype
    conversion. Source maps cannot add calls or alleles absent from GATK.
    """
    calls, phases, runs, seen = set(), {}, {}, set()
    continuity = Continuity()
    for fields, overlap in truth.with_overlap(tab.fetch(chrom, max(0, start - 5500), end + 5500)):
        v = truth.row(fields, 9)
        if v.pos < start or v.end > end:
            continue
        native_key = (v.pos + 1, fields[3].upper(), fields[4].upper())
        seen.add(native_key)
        if override is not None:
            alt = override.get(native_key)
            if alt is None:
                v = v._replace(phased=False, block=None)
            else:
                ps, bit, _ = alt
                _require(
                    v.gt is not None
                    and tuple(sorted(v.gt)) == (0, 1)
                    and len(v.alleles) == 2
                    and v.filt == "PASS",
                    "Phase overlay would change eligible genotype at " + str(native_key),
                )
                _require(
                    type(bit) is int and bit in (0, 1) and ps not in (None, "", "."),
                    "Invalid phase overlay at " + str(native_key),
                )
                v = v._replace(phased=True, block="PS:" + str(ps), gt=(bit, 1 - bit))
        epoch = continuity.observe(v)
        if (
            overlap
            or not v.gt
            or tuple(sorted(v.gt)) != (0, 1)
            or v.filt != "PASS"
            or not mask.contains(v.pos, v.end)
            or truth._kind(v) is None
        ):
            continue
        key = truth._key(v)
        calls.add(key)
        if epoch and v.block and v.block.startswith("PS:"):
            phases[key] = (v.block, v.gt)
            runs[key] = (epoch, v.gt)
    if override is not None:
        unmatched = [
            k for k in override if start <= k[0] - 1 and k[0] - 1 + len(k[1]) <= end and k not in seen
        ]
        _require(not unmatched, "Phase overlay contains absent GATK alleles: " + str(unmatched[:3]))
    return calls, phases, runs


def local_pairs(targets, mask, kind="snp"):
    """Yield the fixed, genotype-qualified truth denominator in coordinate order."""
    last = {}
    for key, v in sorted(targets.items()):
        if not v.phased or truth._kind(v) != kind or key[-1] != (0, 1):
            continue
        prior = last.get(v.block)
        last[v.block] = key
        if prior is not None and mask.contains(prior[0], v.end):
            yield prior, key


def pair_state(observed, targets, left, right):
    calls, phases = observed
    if left not in calls or right not in calls:
        return "missing_het"
    x, y = phases.get(left), phases.get(right)
    if x is None or y is None:
        return "unphased"
    if x[0] != y[0]:
        if isinstance(x[0], tuple) and isinstance(y[0], tuple) and x[0][0] == y[0][0]:
            return "interrupted_ps"
        return "different_ps"
    wrong = (x[1][0] != targets[left].gt[0]) != (y[1][0] != targets[right].gt[0])
    return "wrong" if wrong else "correct"


def _metrics(targets, observed, mask):
    metrics = {}
    for kind in truth.KINDS:
        ref = {k for k, v in targets.items() if truth._kind(v) == kind and k[-1] == (0, 1)}
        pairs = list(local_pairs(targets, mask, kind))
        states = {m: [pair_state(value, targets, l, r) for l, r in pairs] for m, value in observed.items()}
        metrics[kind] = {}
        for method, (calls, _) in observed.items():
            hits = {k for k in calls if ("snp" if len(k[1]) == len(k[2]) == 1 else "indel") == kind}
            s = states[method]
            common = [
                (x, y)
                for x, y in zip(s, states.get("dv", []))
                if x in ("correct", "wrong") and y in ("correct", "wrong")
            ]
            metrics[kind][method] = dict(
                truth._metrics(ref, hits, ""),
                phase_pairs=len(pairs),
                linked=sum(x in ("correct", "wrong") for x in s),
                correct=s.count("correct"),
                discordant=s.count("wrong"),
                shared_linked=len(common),
                shared_discordant=sum(x == "wrong" for x, y in common),
                dv_shared_discordant=sum(y == "wrong" for x, y in common),
            )
    return metrics


def distance_scores(targets, observed):
    """Return pooled and per-truth-block endpoint counts with fixed denominators.

    Pairs share variants and are not independent trials. The outer caller adds
    chromosome/window identifiers when pooling these per-window records.
    """
    groups = defaultdict(dict)
    for k, v in targets.items():
        if v.phased and truth._kind(v) == "snp" and k[-1] == (0, 1):
            groups[v.block][k] = v
    aggregate = {
        (m, j): Counter(eligible=0, linked=0, correct=0, wrong=0)
        for m in observed
        for j in range(len(fixed.BANDS))
    }
    by_block = []
    for block, eligible in sorted(groups.items()):
        den = [0] * len(fixed.BANDS)
        fixed._counts(sorted(k[0] for k in eligible), den)
        for method, (_, phases) in observed.items():
            linked_groups, oriented_groups = defaultdict(list), defaultdict(list)
            for k, v in eligible.items():
                if k not in phases:
                    continue
                ps, gt = phases[k]
                linked_groups[ps].append(k[0])
                oriented_groups[ps, int(gt[0] != v.gt[0])].append(k[0])
            linked, correct = [0] * len(den), [0] * len(den)
            for pos in linked_groups.values():
                fixed._counts(sorted(pos), linked)
            for pos in oriented_groups.values():
                fixed._counts(sorted(pos), correct)
            for j, (lo, hi) in enumerate(fixed.BANDS):
                counts = dict(
                    eligible=den[j], linked=linked[j], correct=correct[j], wrong=linked[j] - correct[j]
                )
                by_block.append(dict(truth_block=block, method=method, lower_bp=lo, upper_bp=hi, **counts))
                aggregate[method, j].update(counts)
    pooled = [
        dict(method=m, lower_bp=lo, upper_bp=hi, **aggregate[m, j])
        for m in observed
        for j, (lo, hi) in enumerate(fixed.BANDS)
    ]
    return pooled, by_block


def _truth_blocks(assembly, chrom, start, end, targets):
    eligible = defaultdict(list)
    for k, v in targets.items():
        if v.phased and truth._kind(v) == "snp" and k[-1] == (0, 1):
            eligible[v.block].append(k[0])
    rows = []
    for lo, hi, ps, n, *metadata in truth._bed(assembly["phase"], chrom, start, end, 5).rows:
        block = "PS:" + ps
        positions = sorted(eligible.get(block, []))
        rows.append(
            dict(
                truth_block=block,
                block_start0=lo,
                block_end0=hi,
                block_span_bp=hi - lo,
                supported_anchor_count=int(n),
                window_overlap_bp=max(0, min(end, hi) - max(start, lo)),
                eligible_snps=len(positions),
                first_eligible_snp0=positions[0] if positions else None,
                last_eligible_snp0=positions[-1] if positions else None,
                max_eligible_snp_separation_bp=positions[-1] - positions[0] if len(positions) > 1 else 0,
                qualification_fields=metadata,
            )
        )
    return rows
