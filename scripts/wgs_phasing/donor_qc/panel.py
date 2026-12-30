"""Panel overview, sortable donor profiles and evidence composition."""
from math import ceil, floor, log10

from .drawing import (
    H, SC, EC, add, aqua, blue, body, box, by, dot, end, evidence, gray, headers, legend,
    line, names, navy, new, note, num, old, pale, para, pct, pdfmetrics, read, rust,
    scaler, sig, sky, stack, start, stripe, sub, tag, text, white,
)


def _yield_axis(rows):
    values = [r[k] for r in rows for k in ('yield_pct', 'old_yield_pct') if r[k] is not None]
    low = min(values + [88])
    step = next(s for s in [2, 4, 5, 10, 20] if (100 - low) <= 6 * s)
    return list(range(100 - ceil((100 - low) / step) * step, 101, step))


def _scatter(ctx, updated):
    rows = ctx.panel
    sub(38, 127, f'Source depth and phase yield across {len(rows)} donors')
    legend(40, 150, [(color, name) for (key, color), name in zip(SC.items(), names)
                     if any(q['species'] == key for q in rows)], 16)
    axis = _yield_axis(rows)
    maxdepth = max([q['source_x'] or 0 for q in rows] + [1])
    unit = 10 ** floor(log10(maxdepth / 5))
    step = next(s * unit for s in (1, 2, 2.5, 5, 10) if s * unit >= maxdepth / 6)
    xmax = maxdepth * 1.06
    X, Y = scaler(84, 621, 0, xmax), scaler(457, 175, axis[0], 100)
    for v in axis:
        line(84, Y(v), 621, Y(v))
        text(74, Y(v) + 3, str(v) + '%', 10, gray, False, 'r')
    for i in range(int(xmax / step) + 1):
        x = X(i * step)
        line(x, 175, x, 457, pale)
        text(x, 474, f'{i*step:g}', 10.5, gray, False, 'c')
    text(352, 496, 'Original mean autosomal depth (×)', 11.8, body, True, 'c')
    page = ctx.canvas
    page.saveState()
    page.translate(44, H - 314)
    page.rotate(90)
    text(0, H, 'Eligible heterozygotes phased', 11.5, body, True, 'c')
    page.restoreState()
    occupied, candidates = [], []
    for q in rows:
        if q['source_x'] is None or q['yield_pct'] is None:
            continue
        d, c = q['donor'], SC[q['species']]
        x, y = X(q['source_x']), Y(q['yield_pct'])
        if d in updated and q['old_yield_pct'] is not None:
            y0 = Y(q['old_yield_pct'])
            line(x, y0, x, y, new, 1.7)
            dot(x, y0, 4.5, white, old, 1.5)
            occupied.append((x-4, min(y,y0)-4, x+4, max(y,y0)+4))
        dot(x, y, 5.2 if d in updated else 4.2, c, white, .7)
        occupied.append((x-6, y-6, x+6, y+6))
        priority = (d not in updated, q['species'] in ('human', 'chimp'), q['yield_pct'])
        candidates.append((priority, d, x, y, c))
    # Prefer changed and low-yield donors. Omit crowded labels instead of drawing over points.
    for _, d, x, y, c in sorted(candidates)[:12]:
        w = pdfmetrics.stringWidth(d, 'B', 10.6)
        for dy in (3, -6, 12, -14, 20):
            for a, b in [(x+8, x+8+w), (x-8-w, x-8)]:
                top, bottom = y+dy-10, y+dy+3
                if a < 83 or b > 633 or top < 161 or bottom > 462:
                    continue
                if any(a < r and b > l and top < v and bottom > u for l,u,r,v in occupied):
                    continue
                text(a, y+dy, d, 10.6, c, True)
                occupied.append((a-2, top, b+2, bottom))
                break
            else:
                continue
            break
    if updated:
        dot(58, 526, 4, white, old, 1.5)
        line(63, 526, 82, 526, new, 1.5)
        dot(86, 526, 4, new)
        text(100, 530, 'Open circles show original yields. Filled points show the selected panel.', 11, gray)
    else:
        text(84, 530, 'Each point represents one donor with a measured depth and phase yield.', 11, gray)


def _overview(ctx, paired):
    rows = ctx.panel
    total, n = add(rows, 'phased'), add(rows, 'eligible')
    prior, pn = add(rows, 'old_phased'), add(rows, 'old_eligible')
    fmt = lambda a, b: pct(100*a/b if b else None)
    if paired:
        delta = add(paired, 'new_phased_snp') - add(paired, 'old_phased_snp')
        title = f'{ctx.label}   /   {sig(delta)} phased heterozygous SNPs across updated donors'
        deck = (f'{len(paired)} of {len(rows)} donors have paired comparisons. '
                f'The other {len(rows)-len(paired)} retain the original calls. All panel comparisons use autosomes.')
    else:
        title = f'{num(total)} phased heterozygous sites in the original panel'
        deck = f'Original validation across {len(rows)} donors and {num(add(rows,"autosomes"))} donor-autosomes.'
    start('overview', 'Autosomal panel', title, deck)
    _scatter(ctx, by(paired))
    line(644, 119, 644, 546)
    tag(666, 133, 'Original and updated yield' if paired else 'Autosomal phase yield', new)
    text(666, 171, fmt(prior, pn), 26, old if paired else new, True)
    if paired:
        text(784, 169, 'to', 16, gray, True)
        text(818, 171, fmt(total, n), 26, new, True)
    para(666, 193, f'{num(total)} of {num(n)} eligible sites are phased, including indels. '
         'The pooled yield weights donors by their eligible site counts.', 296, 12.4, 16)
    line(666, 252, 967, 252)
    if paired:
        key = lambda r: r['new_phased_snp'] - r['old_phased_snp']
        q = max(paired, key=lambda r: abs(key(r)))
        z = by(rows)[q['donor']]
        note(666, 274, 'Largest absolute count change',
             f"{q['donor']}   /   {sig(key(q))} phased SNPs. Yield across eligible variants went "
             f"from {pct(z['old_yield_pct'])} to {pct(z['yield_pct'])}.", 293)
        warnings = len(read('update_warnings'))
        alert = f' See the {warnings} entries in update_warnings.tsv.' if warnings else ''
        text(666, 376, ctx.status, 14, rust if ctx.hold else new, True, lim=293)
        para(666, 398, f"{num(add(paired,'genotype_records_checked'))} genotype records checked. "
             f'Counts alone cannot establish accuracy.{alert}', 293, 12.4, 16)
    else:
        note(666, 274, 'Denominator', 'Eligible sites are called heterozygotes. Missed heterozygotes do not enter the denominator.', 293)
        note(666, 376, 'How to compare', 'Supply a completed update archive to compare the same autosomes against this baseline.', 293)
    box(665, 473, 305, 71, pale)
    for j, (k, (a,b,ref)) in enumerate(ctx.index.items()):
        label = dict(panel='Overview and donor profiles', comparison=f'Original versus {ctx.label}',
                     reference='Original data and supporting checks')[k]
        y = 490+20*j
        text(676, y, f'{a:02d}–{b:02d}' if a != b else f'{a:02d}', 11, blue, True)
        text(725, y, label, 11.3, navy, True, lim=237)
        if not ctx.individual:
            ctx.canvas.linkRect('', ref, (666, H-y-4, 964, H-y+12), relative=0, thickness=0)
    method = {'dv40':'DV40 uses DeepVariant with a 40× target for calling and full-depth reads plus population evidence for phasing.',
              'gatk':'GATK uses the staged full-depth calls and the final audited autosomal phase evidence.'}
    end(method.get(ctx.mode, 'Source depth and breadth refer to the original inputs. Yield includes all eligible variant classes.'),
        'Original nuclear totals may include sex chromosomes. This report reads summary files and leaves every VCF unchanged.',
        f'Validation and chromosome counts   /   {num(add(rows,"autosomes"))} donor-autosomes, including {num(add(paired,"autosomes"))} paired comparisons')


def _profiles(ctx, group, stem, title, updated):
    for offset in range(0, len(group), 14):
        rows = group[offset:offset+14]
        selected = sum(q['donor'] in updated for q in rows)
        suffix = f'_{offset//14+1}' if offset else ''
        description = (f'{selected} highlighted rows use {ctx.label}.' if selected else 'All rows use the original calls.')
        start(stem+suffix, title, 'Source coverage and phasing by donor',
              f'{title}   /   {description} Yield includes all eligible heterozygous variant classes.')
        legend(38, 122, [(sky, 'At least 10×'), (blue, 'At least 20×')], 21)
        if selected:
            legend(325, 122, [(aqua, ctx.label+' rows')])
        text(969, 122, 'Rows ordered by source depth within group', 11, gray, False, 'r')
        xx = [43,186,204,449,514,541,747,856,965]
        headers(149, ['Donor','Depth','Autosomal breadth','≥10×','≥20×','Phased share','Yield','Eligible','Unphased'], xx, (0,2,5))
        axis = _yield_axis(ctx.panel)
        breadth, share = scaler(205,386,0,100), scaler(542,682,axis[0],100)
        for i,q in enumerate(rows):
            y, d, col = 171+i*25, q['donor'], SC[q['species']]
            stripe(i, y, 24, d in updated)
            box(37, y-12, 3, 24, col)
            text(45, y+4, d, 12.1, navy, True, lim=72)
            text(186, y+4, f"{q['source_x']:.2f}×" if q['source_x'] is not None else 'NA', 11.6, body, False, 'r')
            box(205, y-6, 181, 12, '#E0E8EF')
            for x,k,h,fill in [(449,'source_10x',12,sky), (514,'source_20x',6.8,blue)]:
                v = q[k]
                if v is not None:
                    box(205, y-h/2, 181*v, h, fill)
                text(x, y+4, pct(100*v,1 if v>.01 else 3) if v is not None else 'NA', 11.3, body, False, 'r')
            line(542, y, 682, y, '#C7D5DE', 1.4)
            if d in updated and q['old_yield_pct'] is not None:
                dot(share(q['old_yield_pct']), y, 4.5, white, old, 1)
            if q['yield_pct'] is not None:
                dot(share(q['yield_pct']), y, 3.8, col)
            text(747, y+4, pct(q['yield_pct']), 11.6, navy, True, 'r')
            text(856, y+4, num(q['eligible']), 11.6, body, False, 'r')
            text(965, y+4, num(q['UNPHASED']), 11.6, body, False, 'r')
        for v in [0,25,50,75,100]:
            text(breadth(v), 527, str(v)+'%', 10, gray, False, 'c')
        for v in axis[::2] + ([100] if len(axis)%2 == 0 else []):
            text(share(v), 527, str(v)+'%', 10, gray, False, 'c')
        caption = 'Open circles show the original yields. ' if selected else ''
        text(38, 551, caption+'Depth and breadth describe the full source data before any subsampling.', 12, blue, True)
        end('The inner bar shows bases covered at least 20×. Low breadth may hide heterozygotes that never enter the yield denominator.',
            'Chinobo is a chimpanzee–bonobo hybrid. The hybrid and bonobo use the same native reference.' if any(q['species']=='chinobo' for q in rows)
            else 'A high fraction phased does not establish genotype accuracy or long-range continuity.',
            f'{title}   /   {num(add(rows,"autosomes"))} donor-autosomes on this page')


def _evidence(ctx, updated):
    for off in range(0, len(ctx.panel), 28):
        suffix = f'_{off//28+1}' if off else ''
        start('phase_sources'+suffix, 'Autosomal phase evidence', 'How each donor’s heterozygotes were phased',
              'Bars show the evidence labels on phased autosomal records.' + (f' Highlighted rows use {ctx.label}.' if updated else ''))
        legend(39, 120, list(zip(EC, ['Reads','Population','Family','Hi-C','Assembly'])))
        headers(143, ['Donor','Share of phased records','Phased calls','Phase sets','Calls per set'], [42,147,730,852,965], (0,1))
        for i,q in enumerate(ctx.panel[off:off+28]):
            y, d = 158+i*14.1, q['donor']
            stripe(i, y, 14, d in updated)
            text(43, y+3.4, d, 10.8, new if d in updated else navy, True, lim=99)
            stack(148, y, 456, 11.3, evidence(q), True)
            avg = f"{q['phased']/q['blocks']:.1f}" if q['blocks'] else 'NA'
            for x,v in [(730,num(q['phased'])),(852,num(q['blocks'])),(965,avg)]:
                text(x, y+3.4, v, 10.8, body, False, 'r')
        for i in range(5):
            text(148+i*114, 558, str(25*i)+'%', 9.8, gray, False, 'c')
        end('Reads and Hi-C include their linked labels. Unphased and ineligible records are excluded. A phase set belongs to one donor and chromosome.',
            'Calls per set measures average marker count. It does not measure physical span or the accuracy of allele order.',
            'Original validation and selected autosomal phase-source counts  /  PHS and PS fields')


def render(ctx):
    paired = read('paired_donors')
    updated = by(paired)
    _overview(ctx, paired)
    _profiles(ctx, [q for q in ctx.panel if q['species']=='human'], 'human', 'Human autosomes', updated)
    _profiles(ctx, [q for q in ctx.panel if q['species']!='human'], 'primates', 'Other primate autosomes', updated)
    _evidence(ctx, updated)
