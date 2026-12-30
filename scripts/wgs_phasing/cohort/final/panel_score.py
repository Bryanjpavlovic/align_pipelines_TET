"""Assembly scoring for local integration, with exact matched-pair contrasts.

Eligibility is fixed by qualified assembly variants and the frozen mask, never
by a candidate. Explicit PS has its ordinary VCF meaning even when phase sets
interleave. The distance comparisons count the SAME endpoint pairs in both
methods; they do not compare error fractions from different linked subsets.
Pairs are correlated. This module returns counts, not binomial confidence
intervals or an assertion of chromosome-wide accuracy.
"""

from collections import Counter, defaultdict

import panel_score_counts as fixed
import panel_score_base as base
import panel_truth as truth

SEMANTICS = base.SEMANTICS
WINDOW_BP = base.WINDOW_BP
COMPARISONS = (
    ("core_masked", "local"),
    ("legacy_masked", "local"),
    ("cap", "local"),
    ("dv", "local"),
    ("source_reads", "local"),
    ("source_population", "local"),
    ("source_family_repaired", "local"),
    ("legacy_masked", "core_masked"),
    ("core_masked", "cap"),
)
COUNT_FIELDS = (
    "eligible",
    "first_linked",
    "first_correct",
    "first_wrong",
    "second_linked",
    "second_correct",
    "second_wrong",
    "shared",
    "both_correct",
    "both_wrong",
    "corrected",
    "new_errors",
    "first_wrong_shared",
    "second_wrong_shared",
    "lost_correct",
    "removed_wrong",
    "added_correct",
    "added_wrong",
    "neither_linked",
    "correct_change",
    "wrong_change",
    "shared_wrong_change",
)


def _comparisons(observed, comparisons):
    pairs = []
    seen = set()
    for first, second in comparisons:
        if first in observed and second in observed:
            base._require(
                first != second and (first, second) not in seen, "Duplicate or self method comparison"
            )
            seen.add((first, second))
            pairs.append((first, second))
    return pairs


def _count_groups(groups):
    result = [0] * len(fixed.BANDS)
    for positions in groups.values():
        fixed._counts(sorted(positions), result)
    return result


def _contrast(eligible, first, second, shared, first_correct_shared, second_correct_shared, both_correct):
    """Partition every eligible pair into nine disjoint outcome classes."""
    fl, fc, fw = first["linked"], first["correct"], first["wrong"]
    sl, sc, sw = second["linked"], second["correct"], second["wrong"]
    out = dict(
        eligible=eligible,
        first_linked=fl,
        first_correct=fc,
        first_wrong=fw,
        second_linked=sl,
        second_correct=sc,
        second_wrong=sw,
        shared=shared,
        both_correct=both_correct,
        both_wrong=shared - first_correct_shared - second_correct_shared + both_correct,
        corrected=second_correct_shared - both_correct,
        new_errors=first_correct_shared - both_correct,
        first_wrong_shared=shared - first_correct_shared,
        second_wrong_shared=shared - second_correct_shared,
        lost_correct=fc - first_correct_shared,
        removed_wrong=fw - (shared - first_correct_shared),
        added_correct=sc - second_correct_shared,
        added_wrong=sw - (shared - second_correct_shared),
        neither_linked=eligible - fl - sl + shared,
        correct_change=sc - fc,
        wrong_change=sw - fw,
        shared_wrong_change=first_correct_shared - second_correct_shared,
    )
    nonnegative = set(COUNT_FIELDS) - {"correct_change", "wrong_change", "shared_wrong_change"}
    base._require(all(out[k] >= 0 for k in nonnegative), "Negative matched-endpoint count: " + str(out))
    base._require(
        out["both_correct"]
        + out["both_wrong"]
        + out["corrected"]
        + out["new_errors"]
        + out["lost_correct"]
        + out["removed_wrong"]
        + out["added_correct"]
        + out["added_wrong"]
        + out["neither_linked"]
        == eligible,
        "Matched-endpoint partition does not equal its fixed denominator",
    )
    base._require(
        out["correct_change"]
        == out["added_correct"] - out["lost_correct"] + out["corrected"] - out["new_errors"],
        "Correct-link contrast does not reconcile",
    )
    base._require(
        out["wrong_change"]
        == out["added_wrong"] - out["removed_wrong"] + out["new_errors"] - out["corrected"],
        "Wrong-link contrast does not reconcile",
    )
    return out


def distance_comparisons(targets, observed, comparisons=COMPARISONS, method_by_block=None):
    """Return pooled/per-truth-block exact SNP distance contrasts.

    For each truth block, pairs linked by both methods must share the joint label
    (PS_first, PS_second). Parity subgroups count correctness in each method and
    their intersection. Sorted-position counting avoids enumerating the quadratic
    number of endpoint pairs. Endpoints may cross small masked intervals, exactly
    as in base.distance_scores; distinct truth blocks never share a denominator.
    """
    comparisons = _comparisons(observed, comparisons)
    if method_by_block is None:
        _, method_by_block = base.distance_scores(targets, observed)
    stats = {(r["truth_block"], r["method"], r["lower_bp"], r["upper_bp"]): r for r in method_by_block}
    groups = defaultdict(dict)
    for key, variant in targets.items():
        if variant.phased and truth._kind(variant) == "snp" and key[-1] == (0, 1):
            groups[variant.block][key] = variant
    pooled = {
        (a, b, j): Counter({k: 0 for k in COUNT_FIELDS})
        for a, b in comparisons
        for j in range(len(fixed.BANDS))
    }
    rows = []
    for block, eligible in sorted(groups.items()):
        for first, second in comparisons:
            fa, fb = observed[first][1], observed[second][1]
            joint, correct_a, correct_b, correct_both = (defaultdict(list) for _ in range(4))
            for key, variant in eligible.items():
                if key not in fa or key not in fb:
                    continue
                pa, ga = fa[key]
                pb, gb = fb[key]
                ea = int(ga[0] != variant.gt[0])
                eb = int(gb[0] != variant.gt[0])
                joint[pa, pb].append(key[0])
                correct_a[pa, pb, ea].append(key[0])
                correct_b[pa, pb, eb].append(key[0])
                correct_both[pa, pb, ea, eb].append(key[0])
            s, ca, cb, cc = map(_count_groups, (joint, correct_a, correct_b, correct_both))
            for j, (lo, hi) in enumerate(fixed.BANDS):
                a = stats[block, first, lo, hi]
                b = stats[block, second, lo, hi]
                base._require(a["eligible"] == b["eligible"], "Method-dependent distance denominator")
                counts = _contrast(a["eligible"], a, b, s[j], ca[j], cb[j], cc[j])
                rows.append(
                    dict(truth_block=block, first=first, second=second, lower_bp=lo, upper_bp=hi, **counts)
                )
                pooled[first, second, j].update(counts)
    aggregate = [
        dict(first=a, second=b, lower_bp=lo, upper_bp=hi, **pooled[a, b, j])
        for a, b in comparisons
        for j, (lo, hi) in enumerate(fixed.BANDS)
    ]
    return aggregate, rows


def local_comparisons(targets, observed, mask, comparisons=COMPARISONS):
    """Exact consecutive SNP AND indel transitions, using fixed truth pairs."""
    comparisons = _comparisons(observed, comparisons)
    transitions, shared, contrasts = [], [], []
    pairs_by_kind, states_by_kind = {}, {}
    for kind in truth.KINDS:
        pairs = list(base.local_pairs(targets, mask, kind))
        states = {
            m: [base.pair_state(value, targets, left, right) for left, right in pairs]
            for m, value in observed.items()
        }
        pairs_by_kind[kind], states_by_kind[kind] = pairs, states
        for first, second in comparisons:
            outcomes = Counter(zip(states[first], states[second]))
            transitions.extend(
                dict(kind=kind, first=first, second=second, first_state=a, second_state=b, pairs=n)
                for (a, b), n in sorted(outcomes.items())
            )
            both = {
                k: n
                for k, n in outcomes.items()
                if k[0] in ("correct", "wrong") and k[1] in ("correct", "wrong")
            }
            nshared = sum(both.values())
            acorrect = sum(n for (a, b), n in both.items() if a == "correct")
            bcorrect = sum(n for (a, b), n in both.items() if b == "correct")
            shared.append(
                dict(
                    kind=kind,
                    first=first,
                    second=second,
                    shared=nshared,
                    first_wrong=nshared - acorrect,
                    second_wrong=nshared - bcorrect,
                    corrected=outcomes["wrong", "correct"],
                    new_errors=outcomes["correct", "wrong"],
                )
            )
            counts = []
            for method in (first, second):
                sc = Counter(states[method])
                counts.append(
                    dict(linked=sc["correct"] + sc["wrong"], correct=sc["correct"], wrong=sc["wrong"])
                )
            contrasts.append(
                dict(
                    kind=kind,
                    first=first,
                    second=second,
                    **_contrast(
                        len(pairs), *counts, nshared, acorrect, bcorrect, outcomes["correct", "correct"]
                    )
                )
            )
    return transitions, shared, contrasts, pairs_by_kind, states_by_kind


def score_window(assembly, tabs, maps, chrom, start, intervals, evidence):
    """Drop-in window scorer, with local and distance matched-pair evidence.

    Method ``local`` is the candidate. Every phase-only arm overlays the same
    existing GATK heterozygous genotype set. It cannot manufacture a genotype.
    Independent assembly truth is used only here, after candidate inference.
    """
    base._require("gatk" in tabs, "GATK genotype tab required")
    overlays = dict(maps)
    for name, phase in evidence.items():
        method = "source_" + name
        base._require(method not in overlays and method not in tabs, "Duplicate method " + method)
        overlays[method] = phase
    base._require(not set(tabs).intersection(overlays), "Tab and map method names overlap")
    end = start + WINDOW_BP
    mask, targets = truth._reference(assembly, chrom, start, end, intervals)
    full = {m: base.observe(tab, chrom, start, end, mask) for m, tab in tabs.items()}
    for method, phase in overlays.items():
        full[method] = base.observe(tabs["gatk"], chrom, start, end, mask, phase)
        base._require(full[method][0] == full["gatk"][0], "Changed genotypes in " + method)
    observed = {m: (v[0], v[1]) for m, v in full.items()}
    runs = {m: (v[0], v[2]) for m, v in full.items()}
    transitions, shared, contrasts, pairs, states = local_comparisons(
        targets, observed, mask, comparisons=COMPARISONS
    )
    errors, supports = [], []
    for kind, values in pairs.items():
        for i, (left, right) in enumerate(values):
            row = dict(
                kind=kind,
                left_pos=left[0] + 1,
                right_pos=right[0] + 1,
                left_ref=left[1],
                left_alt=left[2],
                right_ref=right[1],
                right_alt=right[2],
                **{m: states[kind][m][i] for m in observed}
            )
            if any(states[kind][m][i] == "wrong" for m in observed):
                errors.append(dict(row))
            detail = dict(
                row,
                truth_block=targets[left].block,
                assembly_orientation=targets[left].gt[0] ^ targets[right].gt[0],
            )
            for source, phase in evidence.items():
                x = phase.get((left[0] + 1, left[1], left[2]))
                y = phase.get((right[0] + 1, right[1], right[2]))
                detail[source + "_left_block"] = str(x[0]) if x else ""
                detail[source + "_right_block"] = str(y[0]) if y else ""
                detail[source + "_orientation"] = x[1] ^ y[1] if x and y and x[0] == y[0] else ""
            supports.append(detail)
    distance, by_block = base.distance_scores(targets, observed)
    distance_contrasts, distance_contrasts_by_block = distance_comparisons(
        targets, observed, comparisons=COMPARISONS, method_by_block=by_block
    )
    run_distance, _ = base.distance_scores(targets, runs)
    return dict(
        metrics=base._metrics(targets, observed, mask),
        transitions=transitions,
        shared=shared,
        local_comparisons=contrasts,
        errors=errors,
        supports=supports,
        distance=distance,
        distance_comparisons=distance_contrasts,
        distance_comparisons_by_truth_block=distance_contrasts_by_block,
        bp=sum(b - a for a, b in mask.rows),
        methods=list(observed),
        semantics=SEMANTICS,
        distance_by_truth_block=by_block,
        truth_blocks=base._truth_blocks(assembly, chrom, start, end, targets),
        interrupted_run=dict(
            semantics="historical_uninterrupted_run",
            metrics=base._metrics(targets, runs, mask),
            distance=run_distance,
        ),
    )
