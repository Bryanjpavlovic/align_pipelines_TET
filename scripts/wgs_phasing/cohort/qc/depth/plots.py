"""Write the two matched-window diagnostics as a static, self-contained SVG."""
import math
import xml.etree.ElementTree as ET

# Keys follow the read-start and paired-fragment counts in fragments.py.
FILTERS = {
    "prior": "Previous depth estimate",
    "raw_reads": "Primary QC-pass reads",
    "nondup_reads": "Nonduplicate reads",
    "q40_reads": "Reads with MAPQ ≥ 40",
    "pairs": "Proper pairs, MAPQ ≥ 40",
    "unique_pairs": "Distinct endpoint pairs",
    "strict_pairs": "Strict read pairs",
    "exact_pairs": "Strict pairs, no edits",
    "short_pairs": "Pair span < 350 bp",
    "long_pairs": "Pair span ≥ 350 bp",
}
DONORS = ("C40670", "C3624", "C8919", "C4955", "C3651")
INK, DIM = "#112D43", "#455E6F"
PRIMARY, SECONDARY = "#006C68", "#A84A09"
GRID, LIGHT = "#D5E0E4", "#F4F7F8"
LEFT, RIGHT = 52, 1228
PLOT_L, PLOT_R = 337, 784
COUNT, MAIN, CHECK = 979, 1099, RIGHT
ROW = 37


def _scale(values, reference):
    """Choose a readable linear axis containing the reference and both series."""
    # Compute in percentage points for allele fractions.
    factor = 100 if reference == 0.5 else 1
    upper = 100 if factor == 100 else math.inf
    base = reference * factor
    minimum = 0.5 if factor == 100 else 0.05
    data = [v * factor for v in values if v is not None]
    lo, hi = min(data + [base - minimum]), max(data + [base + minimum])
    span = hi - lo
    power = 10 ** math.floor(math.log10(span / 6))
    step = next(k * power for k in (1, 2, 2.5, 5, 10) if k * power >= span / 6)
    begin = math.floor((lo - base) / step + 1e-8)
    end = math.ceil((hi - base) / step - 1e-8)
    # Clip the outer grid lines to the physical bounds of the measurement.
    ticks = [min(upper, max(0, round(base + i * step, 8))) for i in range(begin, end + 1)]

    def position(v):
        return PLOT_L + (v * factor - ticks[0]) * (PLOT_R - PLOT_L) / (ticks[-1] - ticks[0])

    return position, [v / factor for v in ticks]


def draw(out, ratios, alleles):
    """Render medians and held-out fractions without recomputing any estimates."""
    by_filter = {r["metric"]: r for r in ratios}
    by_region = {(r["donor"], r["region"]): r for r in alleles}
    svg = ET.Element("svg", xmlns="http://www.w3.org/2000/svg", width="1280",
                     height="1378", viewBox="0 0 1280 1378", role="img",
                     **{"aria-labelledby": "title desc"})
    ET.SubElement(svg, "title", id="title").text = "C40670 coverage and phased allele balance"
    ET.SubElement(svg, "desc", id="desc").text = (
        "The first panel shows peer-adjusted target-to-control ratios by read or fragment "
        "filter. The second shows held-out haplotype support in each donor and region. "
        "Each row includes estimates and a sensitivity analysis. NA means unavailable.")
    body = ET.SubElement(svg, "g", **{"font-family": "Arial, Liberation Sans, sans-serif"})

    def shape(tag, **attrs):
        return ET.SubElement(body, tag, {k.replace("_", "-"): str(v) for k, v in attrs.items()})

    def label(x, y, value, size=18, color=INK, bold=False, anchor="start"):
        shape("text", x=x, y=y, fill=color, font_size=size, text_anchor=anchor,
              font_weight="bold" if bold else "normal").text = str(value)

    def band(y, h, fill):
        shape("rect", x=LEFT - 12, y=y, width=RIGHT - LEFT + 24, height=h, fill=fill)

    def marker(x, y, second):
        if second:
            shape("path", d=f"M{x:.2f} {y-6.3}l6.3 6.3 -6.3 6.3 -6.3 -6.3Z", fill=SECONDARY)
        else:
            shape("circle", cx=round(x, 2), cy=y, r=5.4, fill=PRIMARY)

    def panel(y, letter, heading, line1, line2):
        label(LEFT, y, letter, 27, PRIMARY, True)
        label(LEFT + 40, y, heading, 27, INK, True)
        label(LEFT, y + 34, line1, 19, DIM)
        label(LEFT, y + 60, line2, 19, DIM)

    def table(y, rows, fields, ref):
        first = ref == 1
        values = [row.get(k) for row in rows for k in fields]
        position, ticks = _scale(values, ref)
        top, bottom = y - ROW / 2, y + (len(rows) - 0.5) * ROW
        header = y - 33
        if first:
            label(LEFT, header, "Read or fragment filter", 17, DIM, True)
            for i in range(1, len(rows), 2):
                band(top + i * ROW, ROW, LIGHT)
        else:
            label(LEFT, header, "Donor", 17, DIM, True)
            label(194, header, "Region", 17, DIM, True)
            for i in range(0, len(rows), 4):
                band(top + i * ROW, 2 * ROW, "#E5F4F1" if i == 0 else LIGHT)
        label(COUNT, header, "Valid pairs" if first else "Test fragments", 17, DIM, True, "end")
        marker(MAIN - (86 if first else 97), header - 6, False)
        marker(CHECK - (88 if first else 105), header - 6, True)
        label(MAIN, header, "Overall" if first else "Held out", 17, PRIMARY, True, "end")
        label(CHECK, header, "Stricter" if first else "Reversed", 17, SECONDARY, True, "end")

        decimals = 3 if any(round(t, 2) != t for t in ticks) else 2
        for tick in ticks:
            x = round(position(tick), 2)
            baseline = tick == ref
            txt = f"{tick:.{decimals}f}" if first else f"{round(tick * 100, 2):g}%"
            label(x, header, txt, 16, INK if baseline else DIM, baseline, "middle")
            shape("line", x1=x, x2=x, y1=top, y2=bottom, stroke=INK if baseline else GRID,
                  stroke_width=1.8 if baseline else 1, stroke_dasharray="5 4" if baseline else "none")
        for edge in (top, bottom):
            band(edge, 1.5, GRID)

        for i, row in enumerate(rows):
            cy = y + i * ROW
            if first:
                label(LEFT, cy + 6, FILTERS[row["metric"]])
            else:
                if i % 2 == 0:
                    label(LEFT, cy + ROW / 2 + 6, row["donor"], 19, INK, True)
                label(194, cy + 6, row["region"].capitalize(), 18, INK)
            count = row.get("n" if first else "total")
            label(COUNT, cy + 6, "NA" if count is None else f"{count:,}", 18, DIM, False, "end")
            for j, field in enumerate(fields):
                v = row.get(field)
                txt = "NA"
                if v is not None:
                    marker(position(v), cy + (6 if j else -6), j)
                    txt = f"{v:.3f}" if first else f"{v:.2%}"
                label(CHECK if j else MAIN, cy + 6, txt, 18,
                      (SECONDARY if j else PRIMARY) if v is not None else DIM, True, "end")

    shape("rect", x=0, y=0, width=1280, height=1378, fill="#FFFFFF")
    label(LEFT, 48, "WHOLE GENOME SEQUENCING", 16, PRIMARY, True)
    label(RIGHT, 48, "CM054449.2     /     18 to 103.75 Mb     /     250 kb windows", 17, DIM, True, "end")
    label(LEFT, 102, "C40670 coverage and phased allele balance", 43, INK, True)
    band(128, 2, INK)

    panel(173, "A", "Target enrichment across filters",
          "Each target-to-control ratio for C40670 is divided by the four peers’ median for that pair. A value of 1.00 means parity.",
          "Medians use up to 338 window pairs overall. The 136 stricter pairs meet tighter GC and mapping quality thresholds.")
    table(308, [by_filter.get(k, {"metric": k}) for k in FILTERS],
          ("ratio", "tight_ratio"), 1.0)

    panel(722, "B", "Haplotype support at held-out sites",
          "Within each phase set and window, one set of SNPs identifies the favored haplotype. Other SNPs test its support.",
          "Equal support is 50%. Reversing the split reuses the same data. Fragment counts refer to the original test set.")
    table(857, [by_region.get((d, r), {"donor": d, "region": r})
                for d in DONORS for r in ("target", "control")], ("fraction", "swap"), 0.5)

    label(LEFT, 1272, "Interpretation", 20, INK, True)
    label(RIGHT, 1272, "NA indicates an unavailable estimate", 16, DIM, False, "end")
    label(LEFT, 1305, "Depth, variant calls and phasing share reads from one C40670 WGS library. Nearby windows can be correlated.", 18, DIM)
    label(LEFT, 1333, "These summaries cannot establish a copy number change or distinguish it from library or mapping effects.", 18, DIM)
    ET.indent(svg)
    ET.ElementTree(svg).write(out / "diagnostic.svg", encoding="utf-8", xml_declaration=True)
