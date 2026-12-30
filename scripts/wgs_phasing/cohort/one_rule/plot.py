"""Panel overview as a standalone, printable SVG. No plotting dependencies."""

import math
from pathlib import Path
import xml.etree.ElementTree as ET

INK, MUTED, RULE = '#152c40', '#486074', '#ccd9e1'
POLICIES = {
    'dv': ('DV', 'DeepVariant', '#425b72'),
    'gatk': ('HC', 'GATK HaplotypeCaller', '#006961'),
    'cap': ('DV40', 'DeepVariant with a 40× target', '#9d4306'),
}


def _number(row, key):
    v = row.get(key)
    if v is None or v == 'NA':
        return None
    v = float(v)
    return v if math.isfinite(v) else None


def _percent(value):
    return 'NA' if value is None else f'{value:.2f}'


def draw(out, verdict, assembly, donors):
    """Draw one row per donor, with missing comparisons shown explicitly."""

    def by_donor(rows):
        result = {}
        for row in rows:
            if row['method'] in POLICIES:
                result.setdefault(row['donor'], {})[row['method']] = row
        return result

    matched, panel = by_donor(assembly), by_donor(donors)
    for donor in ('C8861', 'H20961'):
        matched.setdefault(donor, {})

    def depth(d):
        for row in panel[d].values():
            v = _number(row, 'mean')
            if v is not None:
                return v
        return None

    order = sorted(panel, key=lambda d: (-(depth(d) or 0), d))
    width = 1376
    section_y = 240 + 100 * len(matched)
    first_y = section_y + 126
    foot_y = first_y + 32 * len(order) + 20
    height = foot_y + 91
    svg = ET.Element(
        'svg',
        xmlns='http://www.w3.org/2000/svg',
        width=str(width),
        height=str(height),
        viewBox=f'0 0 {width} {height}',
        role='img',
    )
    ET.SubElement(svg, 'title').text = 'Autosomal variant calling across the donor panel'
    ET.SubElement(svg, 'desc').text = (
        'Matched assembly scores followed by donor-level SNP retention, recovery and '
        'evidence from withheld reads. Percentages are reported separately for each policy.'
    )
    ET.SubElement(svg, 'style').text = (
        'text{font-family:Arial,"Liberation Sans",sans-serif;font-variant-numeric:tabular-nums}'
    )

    def rect(x, y, w, h, color):
        ET.SubElement(svg, 'rect', x=str(x), y=str(y), width=str(w), height=str(h), fill=color)

    def label(x, y, s, size=16, tint=INK, bold=False, align='start'):
        args = {
            'x': str(x),
            'y': str(y),
            'fill': tint,
            'font-size': str(size),
            'font-weight': '700' if bold else '400',
            'text-anchor': align,
        }
        ET.SubElement(svg, 'text', args).text = str(s)

    rect(0, 0, width, height, '#ffffff')
    label(37, 47, 'Eight-donor caller benchmark', 32, bold=True)
    label(1338, 22, 'STUDY DECISION', 13, MUTED, True, 'end')
    label(1338, 48, verdict, 23, INK, True, 'end')
    for x, (short, name, color) in zip((37, 366, 825), POLICIES.values()):
        rect(x, 76, 12, 12, color)
        label(x + 21, 88, short, 17, color, True)
        label(x + 81, 88, name, 17)
    rect(37, 108, 1302, 1, RULE)
    label(37, 144, 'Matched assemblies', 23, bold=True)
    label(
        37,
        170,
        'Heterozygous variants in screened regions. Correct links use all eligible SNP pairs as the denominator. Each bar spans 0 to 100%.',
        16,
        MUTED,
    )
    measures = (
        ('snp_f1', 'SNP F1 (%)'),
        ('indel_f1', 'Indel F1 (%)'),
        ('correct_links', 'Correct phase links (%)'),
    )
    for j, (_, title) in enumerate(measures):
        label(223 + 379 * j, 206, title, 17, INK, True)
    for i, (donor, rows) in enumerate(sorted(matched.items())):
        y = 215 + i * 100
        rect(37, y, 1302, 1, RULE)
        label(42, y + 54, donor, 20, bold=True)
        for k, (method, (short, _, color)) in enumerate(POLICIES.items()):
            line = y + 25 + k * 26
            label(151, line, short, 15, color, True)
            for j, (key, _) in enumerate(measures):
                x = 223 + 379 * j
                v = _number(rows.get(method, {}), key)
                if v is not None:
                    rect(x, line - 12, 266, 12, '#e5edf1')
                    rect(x, line - 12, 266 * min(100, max(0, v)) / 100, 12, color)
                label(x + 349, line, _percent(v), 17, color, True, 'end')

    label(37, section_y, 'Heterozygous SNPs by donor', 23, bold=True)
    label(
        1338, section_y, f'{len(order)} donors sorted by mean autosomal depth', 16, MUTED, False, 'end'
    )
    # The first two columns of statistics use the original full-read calls as the reference.
    # The last three use fresh calls made without the test templates.
    groups = [
        ('retained', 'Retained (%)', ('gatk', 'cap')),
        ('recovered', 'Recovered (%)', ('gatk', 'cap')),
        ('support', 'Supported (%)', tuple(POLICIES)),
        ('conflict', 'Conflicting (%)', tuple(POLICIES)),
        ('assessed', 'Assessed SNPs', tuple(POLICIES)),
    ]
    cell = 80
    y = section_y + 17
    rect(292, y, 320, 29, '#e3f1ef')
    rect(612, y, 720, 29, '#e7eff6')
    label(452, y + 20, 'Compared with production', 16, INK, True, 'middle')
    label(972, y + 20, 'Checks with withheld reads', 16, INK, True, 'middle')
    label(42, y + 76, 'Donor', 16, bold=True)
    label(162, y + 76, 'Depth', 16, bold=True)
    x = 292
    for key, title, methods in groups:
        label(x + len(methods) * cell / 2, y + 54, title, 16, INK, True, 'middle')
        for method in methods:
            short, _, color = POLICIES[method]
            label(x + cell - 11, y + 76, short, 15, color, True, 'end')
            x += cell
    rect(37, first_y - 23, 1302, 1, RULE)
    for i, donor in enumerate(order):
        line = first_y + i * 32
        if i % 2 == 0:
            rect(37, line - 22, 1302, 32, '#f3f7fa')
        label(42, line, donor, 16, bold=True)
        v = depth(donor)
        label(222, line, 'NA' if v is None else f'{v:.1f}×', 16, MUTED, False, 'end')
        if v is not None:
            rect(234, line - 10, min(53, 53 * v / 120), 8, '#87a5b8')
        x = 292
        for key, _, methods in groups:
            rect(x, line - 22, 1, 32, RULE)
            for method in methods:
                value = _number(panel[donor].get(method, {}), key)
                s = _percent(value)
                if key == 'assessed' and value is not None:
                    s = f'{int(value):,}'
                label(
                    x + cell - 11,
                    line,
                    s,
                    16,
                    '#647989' if value is None else POLICIES[method][2],
                    False,
                    'end',
                )
                x += cell

    rect(37, foot_y - 22, 1302, 1, RULE)
    label(
        37,
        foot_y + 5,
        'Retained measures the share of production heterozygous SNPs kept. Recovered measures balanced no-calls at DP 40 to 119 called heterozygous.',
        16,
        MUTED,
    )
    label(
        37,
        foot_y + 32,
        'Support and conflict use assessed SNPs from fresh calls made without the test reads. Uncertain sites account for the remainder. NA means unavailable.',
        16,
        MUTED,
    )
    label(
        37,
        foot_y + 59,
        'Withheld reads come from the same sequencing data and measure consistency. H20961 and C8861 use matched assemblies instead.',
        16,
        MUTED,
    )
    path = Path(out) / 'overview.svg'
    ET.ElementTree(svg).write(path, encoding='utf-8', xml_declaration=True)
    return path
