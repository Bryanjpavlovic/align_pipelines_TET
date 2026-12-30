"""Baseline QC and the optional, clearly separated historical evidence appendix."""
from collections import defaultdict
from math import ceil, floor, isfinite, log10
from statistics import quantiles

from .drawing import (
    SC, add, blue, body, box, dot, end, gray, headers, legend, line, navy,
    new, note, num, old, pale, pct, plum, read, rule, rust, scaler, sig, start,
    strip, stripe, sub, text, white,
)


def _batches(rows, maximum, stem):
    """Balance the last two sheets and keep the first bookmark stable."""
    if not rows:
        return
    n = ceil(len(rows) / maximum)
    size = ceil(len(rows) / n)
    for index, first in enumerate(range(0, len(rows), size), 1):
        key = stem if index == 1 else f"{stem}_{index}"
        suffix = f"    /    {index} of {n}" if n > 1 else ""
        yield key, suffix, rows[first:first + size]


def _finite(value):
    return isinstance(value, (int, float)) and isfinite(value)


def _percent(numerator, denominator, digits=2):
    return pct(100 * numerator / denominator, digits) if denominator else "NA"


def _x_depth(rows):
    sub(551, 128, "X depth relative to mean autosomal depth")
    if not rows:
        note(551, 171, "Source coverage", "No X-to-autosome ratios were supplied. "
             "The peer comparison uses autosomes with a matched species group.", 407)
        return
    groups = defaultdict(list)
    for row in rows:
        sex = str(row.get("sex") or "Unknown").strip().lower()
        groups[sex if sex in ("male", "female") else "Unknown"].append(row)
    minimum = floor(min(0.4, min(q["X_ratio"] for q in rows)) * 10) / 10
    maximum = ceil(max(1.1, max(q["X_ratio"] for q in rows)) * 10) / 10
    step = max(1, ceil((maximum - minimum) / 0.81)) / 10
    scale = scaler(660, 950, minimum, maximum)
    for i in range(round((maximum - minimum) / step) + 1):
        val = minimum + i * step
        if val > maximum + 1e-8:
            break
        x = scale(val)
        line(x, 147, x, 243)
        text(x, 260, f"{val:.1f}", 10, gray, False, "c")
    for i, (label, members) in enumerate(groups.items()):
        y = 147 + (i + 0.5) * 96 / len(groups)
        text(552, y + 4, f"{label.title()} ({len(members)})", 12, navy, True, lim=99)
        for j, q in enumerate(members):
            dot(scale(q["X_ratio"]), y + ((j * 5) % 7 - 3) * 3.6, 3.3,
                SC.get(q["species"], gray), white, 0.4)
    text(551, 285, f"{len(rows)} donors with measured X ratios, grouped by recorded sex.",
         11.6, gray, lim=412)


def _peer_depth(panel):
    dc = defaultdict(list)
    for row in read("autosomal_contigs"):
        if _finite(row.get("depth_diff_pct")):
            dc[row["donor"]].append(row)
    comparable = [q for q in panel if dc.get(q["donor"])]
    ratios = [q for q in panel if _finite(q.get("X_ratio"))]
    if not comparable:
        if ratios:
            _x_only(ratios)
        return
    peak = max(abs(row["depth_diff_pct"]) for q in comparable for row in dc[q["donor"]])
    limit = max(5, 5 * ceil(peak / 5))
    # Use one scale across all pages of a large cohort.
    scale = scaler(149, 479, -limit, limit)
    for stem, suffix, donors in _batches(comparable, 25, "depth"):
        start(stem, "Source WGS    /    Chromosome depth" + suffix,
              "Autosomal depth relative to species peers",
              "Each chromosome’s depth is divided by its donor’s autosomal mean and then by the corresponding median among other donors of that species.")
        sub(38, 128, "Relative depth per chromosome")
        species = list(dict.fromkeys(q["species"] for q in donors))
        if len(species) <= 2 and all(s in SC for s in species):
            labels = {"human": "Human", "chimp": "Chimpanzee", "chinobo": "Chinobo"}
            legend(322, 128, [(SC[s], labels.get(s, s.title())) for s in species], 13)
        else:
            text(514, 128, f"{len(donors)} donors on this page", 11, gray, False, "r")
        for val in (-limit, -limit / 2, 0, limit / 2, limit):
            x = scale(val)
            line(x, 144, x, 521, gray if val == 0 else rule)
            text(x, 538, f"{val:g}%", 10.5, gray, False, "c")
        worst = []
        for i, q in enumerate(donors):
            name = q["donor"]
            color = SC.get(q["species"], gray)
            y = 149 + (i + 0.5) * 370 / len(donors)
            values = sorted(r["depth_diff_pct"] for r in dc[name])
            text(39, y + 3.6, name, 10.7, color, True, lim=100)
            if len(values) > 1:
                lo, mid, hi = quantiles(values, n=4, method="inclusive")
                pad = 1.5 * (hi - lo)
                whiskers = [v for v in values if lo - pad <= v <= hi + pad]
                line(scale(min(whiskers)), y, scale(max(whiskers)), y, color)
                box(scale(lo), y - 5, scale(hi) - scale(lo), 10, "#D8E5ED")
                line(scale(mid), y - 5, scale(mid), y + 5, navy, 1)
            for j, v in enumerate(values):
                outlier = abs(v) >= 10
                dot(scale(v), y + ((j * 7) % 5 - 2) * 1.55,
                    2.4 if outlier else 1.45, rust if outlier else color)
            worst.extend(dc[name])
        text(314, 556, "Difference from the peer median", 10.5, body, True, "c")
        line(529, 120, 529, 552)
        _x_depth(ratios)
        line(551, 304, 969, 304)
        sub(551, 330, "Largest absolute differences on this page")
        for x, label in [(552, "Donor"), (674, "Contig"), (895, "Difference")]:
            text(x, 357, label, 11, gray, True)
        worst.sort(key=lambda r: abs(r["depth_diff_pct"]), reverse=True)
        for j, row in enumerate(worst[:5]):
            y = 380 + j * 23
            if not j % 2:
                box(550, y - 15, 420, 22, pale)
            text(552, y, row["donor"], 12, navy, True, lim=112)
            text(674, y, row["chrom"], 12, body, lim=209)
            value = row["depth_diff_pct"]
            text(963, y, f"{value:+.1f}%", 12, rust if abs(value) >= 10 else navy, True, "r")
        text(551, 509, "Orange marks absolute differences of at least 10%.", 11.8, rust, True)
        text(551, 532, "Read mapping and local sequence can affect these ratios.", 11.8, body)
        end("Source depth describes the input alignments. Only donors with comparable autosomes appear in the left plot.",
            "Boxes span the middle 50%. Whiskers extend to observed values within 1.5 interquartile ranges. Depth alone cannot establish copy number.",
            "Source coverage by native chromosome    /    The peer median excludes the focal donor")


def _x_only(ratios):
    """A small panel can have X coverage but no valid leave-one-out group."""
    right = max(1.1, max(q["X_ratio"] for q in ratios))
    for stem, suffix, donors in _batches(ratios, 18, "depth"):
        start(stem, "Source WGS    /    Chromosome depth" + suffix,
              "X depth relative to mean autosomal depth",
              "These donors have measured X ratios. No matched species group was available for an autosomal peer comparison.")
        headers(134, ["Donor", "Recorded sex", "X / autosomal depth", "Ratio"],
                [43, 240, 412, 959], (0, 1, 2))
        for i, q in enumerate(donors):
            y = 161 + i * 21
            stripe(i, y, 20)
            text(43, y + 4, q["donor"], 12, navy, True, lim=185)
            text(240, y + 4, str(q.get("sex") or "Unknown"), 12, body, lim=155)
            strip(412, y, 435, 10, q["X_ratio"] / right, SC.get(q["species"], gray))
            text(959, y + 4, f"{q['X_ratio']:.3f}", 12, navy, True, "r")
        end(f"Bars range from 0 to {right:.2f}. Each value is measured in the original source alignments.",
            "Coverage can reflect mapping and library effects. A depth ratio alone cannot establish copy number.",
            "Source coverage by native chromosome")


def _core():
    data = list(read("previous_core"))
    if not data:
        return
    data.sort(key=lambda q: q["delta_pct"] if _finite(q.get("delta_pct")) else float("inf"))
    values = [r["delta_pct"] for r in data if _finite(r.get("delta_pct"))]
    # Use readable axis divisions even for small changes and imbalanced distributions.
    span = max([0] + values) - min([0] + values)
    magnitude = 10 ** floor(log10((span or 1) / 5))
    tick = next(k * magnitude for k in (1, 2, 2.5, 5, 10) if k * magnitude >= span / 5)
    left = min(-1, floor(min([0] + values) / tick)) * tick
    right = max(1, ceil(max([0] + values) / tick)) * tick
    scale = scaler(489, 868, left, right)
    for stem, suffix, batch in _batches(data, 16, "saved_core"):
        start(stem, "Baseline integration    /    Nuclear calls" + suffix,
              "How integration affected phased sites and potential links",
              "Each row compares one donor’s final nuclear file with its own saved core, before the original workflow integrated additional evidence.")
        sub(38, 128, "Final minus core for donors with both products")
        legend(721, 128, [(blue, "More pairs"), (rust, "Fewer pairs")], 14)
        xx = [43, 234, 342, 453, 488, 962]
        headers(159, ["Donor", "Phased sites", "Phase sets", "Net pairs",
                      "Change relative to core pair count", "Change"], xx, (0, 4))
        for i, q in enumerate(batch):
            y = 171 + (i + 0.5) * 330 / len(batch)
            stripe(i, y, min(34, 330 / len(batch) - 0.5))
            text(43, y + 4, q["donor"], 11.8, navy, True, lim=102)
            for x, key in zip(xx[1:], ("delta_phased", "delta_blocks", "delta_pairs")):
                text(x, y + 4, sig(q[key]), 11.8, navy, key == "delta_pairs", "r", lim=92)
            value = q.get("delta_pct")
            if not _finite(value):
                text(962, y + 4, "NA", 11.5, gray, True, "r")
                continue
            color = blue if value > 0 else rust if value < 0 else gray
            if value:
                box(min(scale(0), scale(value)), y - 5, abs(scale(value) - scale(0)), 10, color)
            label = f"{value:+.3g}%" if 0 < abs(value) < 0.1 else f"{value:+.2f}%" if value else "0%"
            text(962, y + 4, label, 11.5, color, True, "r", lim=88)
        for tick_index in range(round(left / tick), round(right / tick) + 1):
            v = tick_index * tick
            line(scale(v), 171, scale(v), 501, gray if not v else rule, 0.8)
            text(scale(v), 518, f"{v:.3g}%", 10, gray, False, "c")
        extra = sum(r["delta_phased"] > 0 and r["delta_pairs"] < 0 for r in data)
        text(38, 548, f"Across all matched products, {extra} of {len(data)} donors gained phased sites but lost potential pairs.",
             12.5, navy, True, lim=920)
        end("A set of n sites has n − 1 consecutive pairs. Total potential pairs equal phased sites minus chromosome-specific phase sets.",
            "The two files can contain different site lists. These totals do not identify which links changed or how accurately they were phased.",
            "Original nuclear core and final summaries    /    A zero baseline pair count gives no relative rate")


def _family_hic():
    """Reproduce the archived family and Hi-C experiments only when included."""
    family = read("history_family")
    hic = read("history_hic")
    if not family or not hic:
        return
    start("family_hic", "Historical evidence    /    Original integration",
          "Family transmission and Hi-C identity checks",
          "These archived experiments describe the original workflow. Their measurements apply only to the listed samples and experiments.")
    sub(38, 128, "Four parent–offspring pairs and two trios across 23 chimpanzee autosomes")
    xx = [43, 135, 280, 512, 638, 769, 846, 965]
    headers(157, ["Donor", "Relatives", "Jointly callable", "Share", "Joint calls",
                  "Incompatible", "Rate", "Family labels"], xx, (0, 1, 2))
    for i, q in enumerate(family):
        y = 180 + 23 * i
        stripe(i, y, 22)
        strip(280, y, 165, 10, q["callable_pct"] / 100, plum if "+" in q["relatives"] else blue)
        values = [q["donor"], q["relatives"], "", pct(q["callable_pct"], 1),
                  num(q["jointly_callable"]), num(q["incompatible"]),
                  pct(q["incompatible_pct"], 3), num(q["family_labels"])]
        for j, value in enumerate(values):
            text(xx[j], y + 4, value, 11.6, navy, j in (0, 3), "l" if j < 3 else "r")
    text(38, 324, "The two trios share a father, Amos. Both had their highest incompatibility on CM054454.2. "
         "Fewer than 35% of sites were jointly callable.", 12, body, lim=925)
    line(38, 343, 969, 343)
    sub(38, 368, "Hi-C agreement at homozygous markers")
    for x, label, align in [(43, "Donor", "l"), (140, "Majority matches (%)", "l"),
                             (433, "Matched / callable", "r"), (549, "Rate", "r")]:
        text(x, 391, label, 10.6, gray, True, align)
    scale = scaler(141, 315, 99.5, 100)
    for i, q in enumerate(hic):
        y = 411 + 19 * i
        text(43, y + 4, q["donor"], 11.4, navy, True)
        line(141, y, 315, y, rule, 1.3)
        dot(scale(q["matched_pct"]), y, 3.7, blue)
        text(433, y + 4, f"{num(q['matched'])} / {num(q['callable'])}", 11.5, body, False, "r")
        text(549, y + 4, pct(q["matched_pct"]), 11.5, navy, True, "r")
    for value in (99.5, 99.75, 100):
        text(scale(value), 549, value, 10, gray, False, "c")
    line(573, 374, 573, 543)
    note(595, 391, "All seven experiments exceeded 99.5%",
         "At each callable marker the screen checked whether the majority of Hi-C observations supported the expected donor allele.", 367)
    note(595, 482, "How to use these results",
         "High agreement supports donor identity. Homozygous sites cannot resolve which haplotype carries a heterozygous allele.", 367)
    end("The incompatibility rate uses jointly callable sites. A parent–offspring pair constrains fewer genotypes than a trio. Missing calls remain unknown.",
        "Family labels count original phased sites assigned to family evidence. A zero incompatibility count cannot rule out switches in phase.",
        "Historical evidence    /    Family recheck of 138 donor-autosomes and seven archived Hi-C experiments")


def _other_donors():
    panels = read("history_panel")
    hybrid = read("history_chinobo")
    orangutan = read("history_orangutan")
    if not panels or not hybrid or not orangutan:
        return
    start("other_donors", "Historical evidence    /    Other donors",
          "One bonobo, one hybrid and one orangutan",
          "CongoA4B used population evidence. His daughter Chinobo used paternal transmission. JOS3C1 used her own assembly haplotypes.")
    sub(38, 129, "CongoA4B   /   Panel comparison on seven reserved autosomes")
    legend(630, 129, [(old, "Published 13"), (blue, "Joint panel")])
    text(38, 153, "Each row measures disagreement with read phase on pairs both panels linked. Lower values mean closer agreement.", 12, body)
    xx = [43, 197, 657, 811, 965]
    headers(184, ["Joint panel", "Disagreement with reads   /   0 to 3%", "Shared pairs",
                  "Pairs gained", "Pairs lost"], xx, (0, 1))
    for i, q in enumerate(panels):
        y = 219 + i * 50
        stripe(i, y, 49)
        text(43, y + 4, f"{q['joint_size']} individuals", 12.5, navy, True)
        for j, (key, color) in enumerate([("published_pct", old), ("joint_pct", blue)]):
            value = q[key]
            yy = y - 7 + 14 * j
            box(197, yy - 5.5, value * 100, 11, color)
            text(203 + value * 100, yy + 3.5, pct(value), 11.2, color, True)
        for x, key in zip(xx[2:], ("shared", "gained", "lost")):
            text(x, y + 4, num(q[key]), 12.4, navy, True, "r")
    box(38, 360, 932, 41, pale)
    text(50, 385, "The original rule allowed no lost baseline links. The published 13 stayed in use, "
         "even though the 21-donor option gained 62,766 and lost 15.", 12.2, navy, True, lim=905)
    q, j = hybrid[0], orangutan[0]
    note(38, 444, "Chinobo   /   Chimpanzee–bonobo hybrid",
         f"At {num(q['sites'])} informative sites, {num(q['paternal'])} of {num(q['observations'])} observations "
         f"supported the paternal allele at MAPQ ≥{q['min_mapq']} ({pct(q['paternal_pct'], 3)}). "
         "The test only covers called heterozygous SNPs. It cannot detect alleles lost before calling.", 426)
    line(491, 426, 491, 548)
    note(515, 444, "JOS3C1   /   Orangutan",
         f"Assembly integration added a net {num(j['phased_delta'])} phased sites and reduced the number "
         f"of phase sets by {num(-j['blocks_delta'])}. Rechecking the same assembly anchors would measure "
         "internal agreement. An independent accuracy estimate would require separate evidence.", 440)
    end("The original workflow used a bonobo reference for both CongoA4B and Chinobo. Paternal evidence flowed from father to daughter.",
        "Read agreement, paternal balance and assembly contribution answer different questions. None gives a genome-wide phase error rate for these donors.",
        "Historical evidence    /    Session03 population comparison and paternal marker counts    /    Session04 assembly integration")


def _prior_models(prior, revised):
    """Top half of the opt-in historical assembly page."""
    sub(38, 129, "Earlier read and combined methods")
    sub(510, 129, "C8861 models on six reserved autosomes")
    legend(39, 155, [(old, "Reads alone"), (blue, "Combined")])
    for i, q in enumerate(prior):
        y = 180 + 75 * i
        text(39, y, f"{q['donor']}    /    {num(q['shared'])} shared pairs", 12, navy, True)
        for j, (key, color) in enumerate([("reads_pct", old), ("combined_pct", blue)]):
            value = q[key]
            yy = y + 14 + 16 * j
            box(39, yy - 5, value / 1.5 * 348, 10, color)
            text(45 + value / 1.5 * 348, yy + 4, pct(value, 3), 11, color, True)
    text(38, 317, "Assembly disagreement among shared pairs   /   0 to 1.5%", 11.2, gray)
    line(480, 120, 480, 333)
    for x, label in [(510, "Panel"), (625, "Discordance   /   0 to 1.5%"), (898, "Support")]:
        text(x, 157, label, 10.8, gray, True)
    for i, q in enumerate(revised):
        y = 183 + i * 32
        color = new if q["panel"] == "15 + Kevin" else blue
        text(510, y + 4, q["panel"], 12, navy, True)
        strip(625, y, 168, 11, q["discordant_pct"] / 1.5, color)
        text(859, y + 4, pct(q["discordant_pct"], 3), 11.6, color, True, "r")
        text(964, y + 4, pct(q["support_pct"]), 11.6, color, True, "r")
    q = revised[0]
    text(510, 315, f"{num(q['shared'])} shared pairs for error and {num(q['fixed'])} fixed pairs for support.", 11.1, gray)
    line(38, 337, 970, 337)


def _assembly_table(rows, top, step):
    xx = [43, 238, 377, 511, 663, 813, 962]
    headers(top, ["Donor", "Autosomes", "Fixed pairs", "Linked", "Support",
                  "Discordant", "Among linked"], xx)
    for i, q in enumerate(rows):
        y = top + 8 + step * (i + 0.5)
        stripe(i, y, step - 0.8)
        values = [q["donor"], q["observed_chromosomes"], num(q["fixed"]), num(q["supported"]),
                  _percent(q["supported"], q["fixed"]), num(q["discordant"]),
                  _percent(q["discordant"], q["supported"], 3)]
        for j, value in enumerate(values):
            text(xx[j], y + 4, value, 12.3, navy, j in (0, 4, 6), "r" if j else "l",
                 lim=xx[j] - xx[j - 1] - 12 if j else 117)


def _assembly_rates(rows):
    """Give a small set of matched donors a visual comparison below the counts."""
    peak = max((q["discordant"] / q["supported"] for q in rows if q["supported"]), default=0)
    limit = max(1, ceil(100 * peak)) / 100
    line(38, 305, 970, 305)
    sub(38, 332, "Share of fixed pairs linked")
    sub(535, 332, "Disagreement among linked pairs")
    text(38, 354, "The denominator includes unlinked assembly pairs. Scale 0–100%.", 11.8, gray)
    text(535, 354, f"Only linked pairs have a phase to check. Scale 0–{pct(100 * limit, 0)}.", 11.8, gray)
    for i, q in enumerate(rows):
        y = 369 + (i + 0.5) * 175 / len(rows)
        text(43, y + 4, q["donor"], 12, navy, True, lim=96)
        for x, width, numerator, denominator, maximum, color, digits in (
            (149, 270, q["supported"], q["fixed"], 1, blue, 2),
            (535, 357, q["discordant"], q["supported"], limit, rust, 3),
        ):
            if denominator:
                strip(x, y, width, 13, numerator / denominator / maximum, color)
            text(x + width + 70, y + 4, _percent(numerator, denominator, digits),
                 12, color, True, "r")


def _assembly():
    rows = [q for q in read("previous_assembly") if q["split"] == "all"]
    prior = read("history_prior_model")
    revised = read("history_revised_model")
    history = bool(prior and revised)
    shared_page = history and 0 < len(rows) <= 4
    definitions = ("Support divides linked pairs by all fixed pairs. Discordance divides orientation "
                   "disagreements by linked pairs. A whole-block flip preserves relative phase.")
    if history:
        start("assembly_history", "Historical evidence    /    Assembly checks",
              "Comparing phase links with matched assemblies",
              "The charts trace archived model selection. The table below uses the supplied baseline files."
              if shared_page else "These archived model-selection experiments use their original sets of shared and fixed pairs.")
        _prior_models(prior, revised)
        if shared_page:
            sub(38, 365, "Supplied baseline VCFs compared with matched assemblies across autosomes")
            _assembly_table(rows, 394, 30)
            text(39, 548, "A genome-wide comparison and a test in selected windows use different sites. "
                 "Compare methods on the same intervals.", 12.2, body, lim=925)
        else:
            note(38, 380, "How to read the shared pairs",
                 "The earlier comparison measures orientation disagreements only among pairs linked by both methods. "
                 "Each donor has a different set of comparable pairs.", 414)
            note(510, 380, "Why the support column matters",
                 "A panel that links fewer pairs can still have low disagreement on the pairs that remain. "
                 "The fixed set measures how much evidence survives each model.", 443)
        end(definitions,
            "In the archived test, Western 15 plus Kevin linked 43,180 more fixed pairs than Union 26, with 178 additional disagreements on shared pairs.",
            "Archived model comparisons" + ("    /    Supplied baseline assembly checks" if shared_page else ""))
    if shared_page:
        return
    key = "assembly_baseline" if history else "assembly_history"
    for stem, suffix, batch in _batches(rows, 18, key):
        start(stem, "Baseline integration    /    Assembly checks" + suffix,
              "Baseline phase links compared with matched assemblies",
              "Each row pools the observed autosomes for one donor. A low disagreement rate can coexist with few linked pairs.")
        if len(batch) <= 6:
            _assembly_table(batch, 133, min(34, 148 / len(batch)))
            _assembly_rates(batch)
        else:
            _assembly_table(batch, 133, min(32, 375 / len(batch)))
        end(definitions,
            "These percentages describe the supplied assembly comparison. Use identical sites and intervals for a direct comparison between methods.",
            "Supplied baseline assembly checks    /    All-autosome rows")


def _nuclear(panel):
    rows = [dict(q, eligible_unphased=q["phase_eligible_records"] - q["phased_sites"])
            for q in read("previous_nuclear")]
    if not rows:
        return
    order = {q["donor"]: i for i, q in enumerate(panel)}
    rows.sort(key=lambda q: order.get(q["donor"], len(order)))
    xx = [44, 215, 363, 503, 624, 729, 853, 965]
    keys = ("vcf_records", "phase_eligible_records", "phased_sites", "eligible_unphased", "phase_blocks")
    totals = {key: add(rows, key) for key in keys}
    overall = _percent(totals["phased_sites"], totals["phase_eligible_records"])

    def print_row(row, y, total=False):
        phased, count = row["phased_sites"], row["phase_blocks"]
        values = ["All donors" if total else row["donor"], num(row["vcf_records"]),
                  num(row["phase_eligible_records"]), num(phased), num(row["eligible_unphased"]),
                  _percent(phased, row["phase_eligible_records"]), num(count),
                  f"{phased / count:.1f}" if count else "NA"]
        for j, value in enumerate(values):
            text(xx[j], y, value, 11.3 if total else 10.7, blue if total else navy,
                 total or j in (0, 5), "r" if j else "l",
                 lim=xx[j] - xx[j - 1] - 8 if j else 93)

    for stem, suffix, batch in _batches(rows, 28, "nuclear_baseline"):
        title = f"Baseline phase yield across {len(rows)} nuclear VCF{'s' if len(rows) != 1 else ''}"
        if overall != "NA":
            title += f"    /    {overall}"
        start(stem, "Reference table    /    Nuclear totals" + suffix, title,
              "Nuclear counts include eligible sex-chromosome intervals where present. Use autosome-only counts for autosomal comparisons.")
        headers(128, ["Donor", "VCF records", "Eligible", "Phased", "Unphased", "Yield", "Phase sets", "Calls per set"], xx)
        step = min(24, 406 / len(batch))
        for i, q in enumerate(batch):
            y = 137 + step * (i + 0.5)
            stripe(i, y, step - 0.3)
            box(37, y - step / 2, 3, step - 0.4, SC.get(q.get("species"), gray))
            print_row(q, y + 3.6)
        bottom = 139 + step * len(batch)
        line(38, bottom, 970, bottom, rule)
        print_row(totals, bottom + 14, True)
        end("Yield equals phased sites divided by eligible records. The total combines all donors in the supplied nuclear table across every page.",
            "Calls per set divides all phased sites by phase sets. NA indicates a zero denominator. Nuclear totals exclude mitochondrial sequence.",
            "Supplied baseline nuclear VCF summaries")


def render(ctx):
    """Draw whichever reference panels the input tables support."""
    _peer_depth(ctx.panel)
    _core()
    _family_hic()
    _other_donors()
    _assembly()
    _nuclear(ctx.panel)
