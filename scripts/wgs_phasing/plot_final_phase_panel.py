#!/usr/bin/env python3
"""Plot the released panel and Barney comparisons from a final results ZIP."""
import argparse
import csv
import io
import json
import math
import zipfile
from collections import Counter, defaultdict
from pathlib import Path

import matplotlib as mpl
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.figure import Figure

METHODS = {
    "dv": "Original DeepVariant",
    "cap": "40× DeepVariant",
    "gatk": "Staged GATK",
    "core_masked": "GATK without family",
    "local_previous": "Earlier local merge",
    "local": "Final integration",
}
BINS = [(1, 1000), (1001, 10000), (10001, 100000)]
INK, SOFT, LINE = "#142D40", "#465F72", "#D8E3E9"
TEAL, PALE, RUST, TRACK = "#006E68", "#E5F5F1", "#AD431D", "#E9EFF2"
W, H = 648, 846
L, R = 32, W - 32


def load_results(path):
    """Pool counts before division. Check that all methods score the same windows."""
    with zipfile.ZipFile(path) as z:

        def rows(key):
            with z.open(key + ".tsv") as f:
                yield from csv.DictReader(io.TextIOWrapper(f), delimiter="\t")

        manifest = json.loads(z.read("panel_manifest.json"))
        donors = list(rows("donors"))
        if (
            manifest["integrity"] != "verified"
            or len(donors) != len(manifest["donors"])
            or {r["donor"] for r in donors} != set(manifest["donors"])
        ):
            raise ValueError("Missing or unverified donors")
        for d in donors:
            for k in ("old_phased_het_snp", "phased_het_snp", "phased_het_indel", "autosomes"):
                d[k] = int(d[k])
            d["delta"] = d["phased_het_snp"] - d["old_phased_het_snp"]
            if d["action"].startswith("carry_") and d["delta"]:
                raise ValueError("Unexpected change in retained donor " + d["donor"])

        stats = json.loads(z.read("statistics.json"))
        totals = defaultdict(Counter)
        seen = defaultdict(dict)
        for r in rows("genotype_metrics"):
            kind = r["kind"]
            method = r["method"]
            key = r["chrom"], r["start"], r["end"]
            if key in seen[kind, method]:
                raise ValueError("Duplicate benchmark window")
            seen[kind, method][key] = int(r["truth"]), int(r["phase_pairs"])
            totals[kind, method].update(
                {
                    k: int(r[k])
                    for k in ("tp", "fp", "fn", "truth", "phase_pairs", "correct", "linked", "discordant")
                }
            )
        for kind in ("snp", "indel"):
            base = seen[kind, "local"]
            if len(base) != sum(stats["window_counts"].values()) or any(
                seen[kind, m] != base for m in METHODS
            ):
                raise ValueError("Incomplete or inconsistent benchmark windows")
            if totals[kind, "legacy_masked"] != totals[kind, "gatk"]:
                raise ValueError("Legacy and staged scores differ. Display separately.")

        # Each row already contains both comparator and final counts on matched pairs.
        comparisons = {
            (r["lower_bp"], r["upper_bp"], r["first"]): r
            for r in stats["distance_summary"]
            if r["scope"] == "all" and r["second"] == "local"
        }
        for lo, hi in BINS:
            records = [comparisons[lo, hi, m] for m in METHODS if m != "local"]
            if len({(r["eligible"], r["second_correct"], r["second_wrong"]) for r in records}) != 1:
                raise ValueError("Inconsistent final distance counts")
            for k in ("first_correct", "first_wrong", "eligible"):
                if comparisons[lo, hi, "gatk"][k] != comparisons[lo, hi, "legacy_masked"][k]:
                    raise ValueError("Legacy and staged counts differ. Display separately.")
        return donors, stats["window_counts"], totals, comparisons


def text(a, x, y, label, size=9, color=INK, bold=False, align="left"):
    a.text(
        x,
        y,
        label,
        ha=align,
        va="center",
        fontsize=size,
        color=color,
        fontweight="bold" if bold else "normal",
    )


def line(a, left, right, y, color=LINE, width=0.6):
    a.plot([left, right], [y, y], color=color, lw=width, solid_capstyle="butt")


def dot(a, x, y, color=TEAL, size=5, fill=True):
    a.plot(x, y, marker="o", ms=size, mec=color, mew=1, mfc=color if fill else "white", linestyle="none")


def page(label, title, lead, source):
    fig = Figure(figsize=(W / 72, H / 72))
    a = fig.add_axes([0, 0, 1, 1], xlim=(0, W), ylim=(H, 0))
    a.axis("off")
    text(a, L, 30, "TETRAPLOID DONOR PANEL     /     " + label, 8.5, TEAL, True)
    line(a, L, R, 44, TEAL, 1.2)
    text(a, L, 70, title, 20, INK, True)
    for i, s in enumerate(lead):
        text(a, L, 97 + 15 * i, s, 10.1, SOFT)
    line(a, L, R, 806)
    text(a, L, 821, source, 8.4, SOFT)
    text(a, R, 821, "Native autosomes", 8.4, SOFT, False, "right")
    return a


def donor_plot(donors):
    rebuilt = [d for d in donors if d["action"] == "reintegrate_existing_gatk_autosomes"]
    held = [d for d in donors if d["action"].startswith("carry_")]
    if len(held) > 6 or len(rebuilt) > 22 or len(held) + len(rebuilt) != len(donors):
        raise ValueError("Unexpected roster for the donor layout")
    old, new = [sum(d[k] for d in rebuilt) for k in ("old_phased_het_snp", "phased_het_snp")]
    n = sum(d["delta"] > 0 for d in rebuilt)
    a = page(
        "PHASED VARIANTS",
        "Phased heterozygous variants by donor",
        [
            f"Across {len(rebuilt)} updated donors, phased SNP counts changed from {old:,} to {new:,} ({new/old-1:+.1%}).",
            f"Counts rose in {n} donors and fell in {sum(d['delta'] < 0 for d in rebuilt)}. The remaining {len(held)} donors kept their existing calls and phase sets.",
        ],
        "Source   donors.tsv     /     Counts include autosomal PASS heterozygotes with a phase set.",
    )
    dot(a, L + 4, 142, SOFT, 6, False)
    text(a, L + 14, 142, "Original SNPs")
    dot(a, L + 104, 142)
    text(a, L + 114, 142, "Final SNPs")
    text(a, R, 142, "Changes in counts alone cannot establish accuracy.", 9, SOFT, False, "right")
    x0, x1 = 115, 311
    low = math.floor(min(min(d["old_phased_het_snp"], d["phased_het_snp"]) for d in rebuilt) / 1e6)
    high = math.ceil(max(max(d["old_phased_het_snp"], d["phased_het_snp"]) for d in rebuilt) / 1e6)

    def axis(value):
        return x0 + (x1 - x0) * (value / 1e6 - low) / (high - low)

    for x, label in [(L, "Donor"), (382, "Original"), (458, "Final"), (523, "Change"), (R, "Non-SNPs")]:
        text(a, x, 170, label, 8.7, SOFT, True, "left" if x == L else "right")
    for tick in range(low, high + 1):
        text(a, axis(tick * 1e6), 170, f"{tick}M", 8.5, SOFT, False, "center")
    y = 191
    for species, name in [("chimp", "Chimpanzee"), ("human", "Human")]:
        group = [d for d in rebuilt if d["species"] == species]
        text(a, L, y, name, 10, TEAL, True)
        line(a, 114, R, y)
        y += 18
        for t in range(low, high + 1):
            xx = axis(t * 1e6)
            a.plot([xx, xx], [y - 7, y + 17 * (len(group) - 1) + 7], lw=0.6, color=LINE)
        for d in sorted(group, key=lambda r: -r["delta"] / r["old_phased_het_snp"]):
            before, after = d["old_phased_het_snp"], d["phased_het_snp"]
            text(a, L, y, d["donor"], 9.5, INK, True)
            line(a, axis(before), axis(after), y, SOFT, 1)
            dot(a, axis(before), y, SOFT, 6.6, False)
            dot(a, axis(after), y, TEAL, 3.6)
            text(a, 382, y, f"{before:,}", 9, SOFT, False, "right")
            text(a, 458, y, f"{after:,}", 9, INK, True, "right")
            text(a, 523, y, f"{after/before-1:+.2%}", 9, TEAL if after >= before else RUST, False, "right")
            text(a, R, y, f"{d['phased_het_indel']:,}", 9, SOFT, False, "right")
            y += 17
        y += 6
    line(a, L, R, y)
    text(a, L, y + 19, "Retained donors", 10, TEAL, True)
    for x, label in [(150, "Species"), (320, "Reason"), (523, "SNPs"), (R, "Non-SNPs")]:
        text(a, x, y + 19, label, 8.7, SOFT, True, "left" if x < 500 else "right")
    y += 39
    for d in sorted(held, key=lambda r: r["species"] != "human"):
        text(a, L, y, d["donor"], 9.3, INK, True)
        text(a, 150, y, "Chimpanzee × bonobo" if d["species"] == "chinobo" else d["species"].capitalize())
        text(a, 320, y, "Excluded from update" if d["species"] == "human" else "Species-specific workflow")
        text(a, 523, y, f"{d['phased_het_snp']:,}", 9, INK, True, "right")
        text(a, R, y, f"{d['phased_het_indel']:,}", 9, SOFT, False, "right")
        y += 17
    text(
        a,
        L,
        784,
        "The final non-SNP counts include indels and any other phased heterozygotes with longer alleles.",
        9,
        SOFT,
    )
    return a.figure


def distance_plot(windows, comparisons):
    cap = comparisons[10001, 100000, "cap"]
    a = page(
        "BARNEY  /  C8861",
        "SNP phase accuracy by distance",
        [
            f"At 10,001 to 100,000 bp, the error rate was {cap['second_wrong_percent']:.2f}% for the final panel and {cap['first_wrong_percent']:.2f}% for 40× DeepVariant.",
            "Bars divide all eligible pairs by outcome. Error measures the share of linked pairs with incorrect phase.",
        ],
        "Source   distance_summary.tsv     /     No eligible pairs above 100 kb. Chromosome-wide accuracy remains unknown.",
    )
    x0, x1 = 166, 405
    for x, color, label in [(L, TEAL, "Correct"), (108, RUST, "Wrong"), (180, TRACK, "Unlinked")]:
        line(a, x, x + 14, 142, color, 7)
        text(a, x + 20, 142, label, 9)
    text(
        a,
        R,
        142,
        f"Barney’s assembly   /   {sum(windows.values())} reused windows on 23 autosomes",
        9,
        SOFT,
        False,
        "right",
    )
    for i, (lo, hi) in enumerate(reversed(BINS)):
        y = 174 + i * 175
        ref = comparisons[lo, hi, "gatk"]
        n = ref["eligible"]
        text(a, L, y, f"{lo:,} to {hi:,} bp", 11.2, INK, True)
        text(a, x0 + 19, y, f"{n:,} eligible SNP pairs", 9.3, SOFT)
        for x, name in [(483, "Correct"), (553, "Wrong"), (R, "Error")]:
            text(a, x, y, name, 9, SOFT, True, "right")
        line(a, L, R, y + 12)
        for j, (m, label) in enumerate(METHODS.items()):
            final = m == "local"
            row = ref if final else comparisons[lo, hi, m]
            prefix = "second_" if final else "first_"
            correct, wrong = [row[prefix + k] for k in ("correct", "wrong")]
            yy = y + 28 + j * 23
            if final:
                line(a, L - 5, R + 5, yy, PALE, 21)
            text(a, L, yy, label, 9.35, TEAL if final else INK, final)
            if n:
                xc = x0 + (x1 - x0) * correct / n
                xl = x0 + (x1 - x0) * (correct + wrong) / n
                for left, right, color in [(x0, xc, TEAL), (xc, xl, RUST), (xl, x1, TRACK)]:
                    line(a, left, right, yy, color, 10)
            error = f"{wrong/(correct+wrong):.2%}" if correct + wrong else "NA"
            for x, value in [(483, f"{correct:,}"), (553, f"{wrong:,}"), (R, error)]:
                text(a, x, yy, value, 9.3, INK, final, "right")
    text(a, L, 702, "How to read the comparison", 10.5, TEAL, True)
    for i, s in enumerate(
        [
            "Eligible endpoints share one assembly phase block and one 250 kb window. The span may cross masked sites.",
            "A method links a pair when it calls both matching heterozygotes in one explicit phase set.",
            "Unlinked pairs include missing genotypes and pairs in separate phase sets.",
            "Staged GATK and masked legacy use the same input. GATK without family uses the physical",
            "scaffold and population evidence. Both local merges also use repaired family evidence.",
        ]
    ):
        text(a, L, 722 + 15 * i, s, 9.1, SOFT)
    return a.figure


def tradeoffs_plot(totals, comparisons):
    a = page(
        "BARNEY  /  C8861",
        "Genotype agreement and local phasing",
        [
            "Genotype F1 combines precision and recall for heterozygotes. Local links connect consecutive eligible",
            "variants of the same type in one assembly phase block, with a continuously callable span between them.",
        ],
        "Sources   genotype_metrics.tsv and distance_summary.tsv     /     Reused windows, with correlated pairs.",
    )
    for i, (kind, title) in enumerate([("snp", "SNPs"), ("indel", "Indels up to 49 bp")]):
        y = 139 + i * 171
        ref = totals[kind, "local"]
        text(a, L, y, title, 11.2, INK, True)
        text(
            a,
            169,
            y,
            f"{ref['truth']:,} assembly heterozygotes     /     {ref['phase_pairs']:,} eligible local pairs",
            9.3,
            SOFT,
        )
        for x, label in [
            (L, "Method"),
            (214, "F1"),
            (249, "Correct / eligible"),
            (470, "Correct"),
            (535, "Wrong"),
            (R, "Link error"),
        ]:
            text(a, x, y + 21, label, 8.8, SOFT, True, "left" if x in (L, 249) else "right")
        line(a, L, R, y + 31)
        for j, (m, label) in enumerate(METHODS.items()):
            r = totals[kind, m]
            yy = y + 44 + j * 19.5
            final = m == "local"
            if final:
                line(a, L - 5, R + 5, yy, PALE, 18)
            text(a, L, yy, label, 9.35, TEAL if final else INK, final)
            f1 = 2 * r["tp"] / (2 * r["tp"] + r["fp"] + r["fn"])
            frac = r["correct"] / r["phase_pairs"]
            x = 241 + frac * 104
            line(a, 241, 345, yy, LINE, 1.2)
            dot(a, x, yy, TEAL if final else SOFT, 5 if final else 4)
            error = f"{r['discordant']/r['linked']:.2%}" if r["linked"] else "NA"
            for x, v in [
                (214, f"{f1:.2%}"),
                (396, f"{frac:.2%}"),
                (470, f"{r['correct']:,}"),
                (535, f"{r['discordant']:,}"),
                (R, error),
            ]:
                text(a, x, yy, v, 9.3, INK, final, "right")
    text(a, L, 486, "Net change in SNP links at 10,001 to 100,000 bp", 13, INK, True)
    text(
        a,
        L,
        507,
        "Each point gives the final count minus the comparator. Lines show paired 95% chromosome bootstrap",
        9.5,
        SOFT,
    )
    text(
        a,
        L,
        521,
        "intervals from 10,000 draws. Intervals that cross zero leave the direction uncertain.",
        9.5,
        SOFT,
    )
    ref = {m: comparisons[10001, 100000, m] for m in METHODS if m != "local"}
    text(a, L, 544, "Comparator", 9.3, SOFT, True)
    for j, (m, row) in enumerate(ref.items()):
        text(a, L, 571 + 22 * j, METHODS[m], 9.3)
    for key, x0, end, color in [("correct", 161, 381, TEAL), ("wrong", 402, R, RUST)]:
        text(a, x0, 544, f"Change in {key} links", 9.3, color, True)
        ci = key + "_change_chromosome_bootstrap_95"
        low = min(0, min(r[ci][0] for r in ref.values()))
        high = max(0, max(r[ci][1] for r in ref.values()))

        def pos(v):
            return x0 + (v - low) * (end - x0 - 74) / (high - low)

        a.plot([pos(0)] * 2, [556, 672], color=SOFT, lw=0.8, ls="--")
        for t in [0, 1000000, 2000000] if key == "correct" else [-400000, -200000, 0]:
            if low <= t <= high:
                label = "0" if not t else (f"{t/1e6:+.0f}M" if key == "correct" else f"{t/1e3:+.0f}k")
                if t:
                    a.plot([pos(t)] * 2, [556, 672], color=LINE, lw=0.6, zorder=0)
                text(a, pos(t), 684, label, 8.4, SOFT, False, "center")
        for j, row in enumerate(ref.values()):
            value = row[key + "_change"]
            y = 571 + 22 * j
            line(a, pos(row[ci][0]), pos(row[ci][1]), y, color, 1.4)
            dot(a, pos(value), y, color, 5)
            text(a, end, y, f"{value:+,}", 9.2, INK, False, "right")
    line(a, L, R, 704)
    prior = ref["local_previous"]
    added = prior["added_correct"] + prior["added_wrong"]
    text(a, L, 725, "What changed from the earlier local merge?", 10.5, TEAL, True)
    rate = f" ({prior['added_wrong']/added:.2%})" if added else ""
    text(
        a,
        L,
        747,
        f"Of {added:,} newly linked pairs, {prior['added_correct']:,} agreed with the assembly and {prior['added_wrong']:,}{rate} disagreed.",
        9.4,
    )
    shared_note = (
        "All shared pairs kept the same relative phase."
        if not prior["corrected"] + prior["new_errors"]
        else f"The final method corrected {prior['corrected']:,} errors and introduced {prior['new_errors']:,}."
    )
    text(a, L, 764, f"Both versions linked {prior['shared']:,} pairs. {shared_note}", 9.4)
    text(
        a,
        L,
        785,
        "These results describe Barney’s existing windows. Accuracy for the other donors remains unmeasured here.",
        9.1,
        SOFT,
    )
    return a.figure


def caller_history():
    """Two dated tests on different masks, kept separate from later regression metrics."""
    path = Path(__file__).resolve().parent / "cohort/final/caller_comparisons.tsv"
    with path.open(encoding="utf-8") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    early = [r for r in rows if r["source"].startswith("Tet_Barney_")]
    rule = [r for r in rows if r["source"].startswith("Tet_One_Rule_")]
    if (len(early), len(rule)) != (9, 6):
        raise ValueError("Incomplete historical caller comparison")
    a = page(
        "CALLER BENCHMARKS     /     16 DEC 2026",
        "Why full-input GATK was selected",
        [
            "Reducing the input depth recovered many heterozygotes in Barney. Full-input GATK gave",
            "similar results to 40× DeepVariant in a separate screen and kept the full calling input.",
        ],
        "Archived caller screens    /    Tet_Barney_Results.zip  and  Tet_One_Rule_Results.zip",
    )

    def table(y, data):
        for x, title in [
            (L, "Donor"),
            (103, "Method"),
            (239, "Input"),
            (316, "SNP F1"),
            (405, "Indel F1"),
            (R, "Correct SNP links / eligible"),
        ]:
            text(a, x, y, title, 9, SOFT, True, "left" if x < 220 else "right")
        line(a, L, R, y + 12)
        for i, r in enumerate(data):
            pos = y + 26 + 23 * i
            if i and i % 3 == 0:
                line(a, L, R, pos - 12)
            picked = r["method"] == "GATK" and r["input"] == "full"
            if picked:
                a.axhspan(pos - 10, pos + 10, xmin=L / W, xmax=R / W, color=PALE, lw=0)
            color = TEAL if picked else INK
            n, total = int(r["correct"]), int(r["eligible"])
            depth = "Full" if r["input"] == "full" else r["input"] + "×"
            for x, value in [
                (L + 3, r["donor"]),
                (103, r["method"]),
                (239, depth),
                (316, f"{float(r['snp_f1_pct']):.2f}%"),
                (405, f"{float(r['indel_f1_pct']):.2f}%"),
                (R - 3, f"{n:,} / {total:,}"),
            ]:
                text(a, x, pos, value, 9.4, color, picked, "left" if x < 220 else "right")
            line(a, 422, 502, pos, LINE, 3)
            line(a, 422, 422 + 80 * n / total, pos, TEAL if picked else SOFT, 3)

    text(a, L, 149, "First depth comparison on Barney", 12, INK, True)
    text(
        a,
        L,
        169,
        "These original windows include a centromeric locus. This comparison is shown for historical context.",
        9.1,
        SOFT,
    )
    table(197, early)
    text(
        a,
        L,
        438,
        "Selective repair filled targeted DeepVariant SNP gaps with GATK. It fell short on correct-link yield.",
        9.3,
    )
    line(a, L, R, 459, TEAL)
    text(a, L, 482, "Two matched assemblies in the eight-donor screen", 12, INK, True)
    text(
        a,
        L,
        503,
        "Each assembly contributed 24 screened windows. All arms used the original eligible reads for phasing.",
        9.1,
        SOFT,
    )
    table(531, rule)
    line(a, L, R, 704)
    text(a, L, 725, "The caller decision preceded the final merge", 10.5, TEAL, True)
    text(
        a,
        L,
        747,
        "Both alternatives passed. Differences fell within the preset tie margins, so retaining all input decided the tie.",
        9.3,
    )
    text(
        a,
        L,
        765,
        "Bars show correct links as a share of eligible pairs. F1 measures heterozygote agreement with each assembly.",
        9.3,
    )
    text(
        a,
        L,
        783,
        "The windows and phase methods changed across studies. Compare rows within each study and donor.",
        9.2,
        SOFT,
    )
    return a.figure


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("results", type=Path, help="Tet_Final_Phase_Panel_Results.zip")
    parser.add_argument("output", type=Path, nargs="?", default=Path("Tet_Phase_Panel.pdf"))
    parser.add_argument(
        "--history", action="store_true", help="Append the archived December 2026 caller comparisons"
    )
    args = parser.parse_args()
    if args.output.suffix.lower() != ".pdf" or args.output.resolve() == args.results.resolve():
        parser.error("Specify a separate .pdf output path")
    donors, windows, totals, comparisons = load_results(args.results)
    mpl.rcParams.update({"font.family": "DejaVu Sans", "pdf.fonttype": 42})
    figures = [donor_plot(donors), distance_plot(windows, comparisons), tradeoffs_plot(totals, comparisons)]
    if args.history:
        figures.append(caller_history())
    for i, fig in enumerate(figures, 1):
        text(fig.axes[0], R, 30, f"{i:02}   /   {len(figures):02}", 9, SOFT, True, "right")
    with PdfPages(args.output, metadata={"Title": "Tetraploid donor panel | Native autosomal phase"}) as pdf:
        for fig in figures:
            pdf.savefig(fig)
    print(args.output)


if __name__ == "__main__":
    main()
