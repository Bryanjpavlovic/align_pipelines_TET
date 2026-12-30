"""Paired autosomal QC. Counts use each run's markers, turnover uses their intersection."""

import math
from collections import defaultdict

from reportlab.lib.colors import Color

from .drawing import (
    EC, add, blue, body, box, by, color, dot, end, gray, headers, legend, line,
    navy, new, note, num, old, pale, pct, plum, read, rule, rust, scaler, sig,
    start, strip, stripe, sub, text, white,
)


def _chunks(rows, size):
    return [rows[i:i + size] for i in range(0, len(rows), size)]


def _start(stem, section, title, deck, page, total):
    suffix = f'_{page}' if page > 1 else ''
    part = f'    /    {page} of {total}' if total > 1 else ''
    start(stem + suffix, 'Paired comparison    /    ' + section + part, title, deck)


def _value(v):
    return isinstance(v, (int, float)) and math.isfinite(v)


def _ratio(a, b):
    return a / b if _value(a) and _value(b) and b > 0 else None


def _percent(a, b, decimals=2):
    r = _ratio(a, b)
    return pct(100 * r, decimals) if r is not None else '—'


def _count(v):
    return num(v) if _value(v) else '—'


def _delta(a, b, digits=2):
    if not (_value(a) and _value(b)):
        return '—'
    diff = round(b - a, digits)
    return f'{diff:+.{digits}f} pp' if diff else '0 pp'


def _signed(v):
    if v is None:
        return '—'
    if not v:
        return '0'
    return f'{v:+.1f}' if abs(v) >= .1 else f'{v:+.2g}'


def _headline(label, a, b):
    if a == b:
        return f'{label} held at {num(a)}'
    direction = 'rose' if b > a else 'fell'
    return f'{label} {direction} from {num(a)} to {num(b)}'


def _scale(peak):
    """Round the upper bound up, keeping the same scale across pages."""
    unit = 10 ** (math.floor(math.log10(peak)) - 1) if peak > 0 else 1
    return max(unit, math.ceil(peak / unit) * unit)


def _row(xpositions, y, values, accents=(), size=12):
    for j, (x, v) in enumerate(zip(xpositions, values)):
        width = 86 if not j else min(115, x - xpositions[j-1] - 7)
        text(x, y+4, v, size, accents.get(j, navy) if accents else navy,
             j == 0 or j in accents, 'r' if j else 'l', lim=width)


def _bars(x, y, w, h, peak, a, b, fmt=num):
    for v, dy, col in ((a, -h-1, old), (b, 1, new)):
        length = w * v / peak if _value(v) else 0
        box(x, y+dy, length, h, col)
        text(x+length+5, y+dy+h/2+3.5, fmt(v) if _value(v) else '—',
             11, col, True, lim=66)


def _counts(ctx, rows):
    groups = _chunks(rows, 5)
    maxima = {k: _scale(max(r[a+k] for r in rows for a in ('old_', 'new_')))
              for k in ('phased_snp', 'phased_indel')}
    for page, cohort in enumerate(groups, 1):
        a, b = (add(cohort, arm + '_phased_snp') for arm in ('old', 'new'))
        _start('phased_counts', 'Variant counts',
               _headline('Phased heterozygous SNPs', a, b),
               'Totals cover the donors on this page. Each version uses its own eligible heterozygotes on the same autosomes.',
               page, len(groups))
        legend(38, 124, [(old, ctx.baseline), (new, ctx.label)])
        text(968, 124, f'{ctx.baseline} above, {ctx.label} below', 11, gray, False, 'r')
        headers(151, ['Donor', 'Phased SNPs   /   0 to ' + num(maxima['phased_snp']),
                      'Net change', 'Phased indels   /   0 to ' + num(maxima['phased_indel']),
                      'Net change'], [43, 136, 554, 584, 965], (0, 1, 3))
        step = 205 / len(cohort)
        for i, q in enumerate(cohort):
            y = 160 + step * (i + .5)
            stripe(i, y, step-1)
            text(43, y+4, q['donor'], 13, navy, True, lim=85)
            for x, w, k, right in ((136, 255, 'phased_snp', 554), (584, 213, 'phased_indel', 965)):
                u, v = q['old_'+k], q['new_'+k]
                _bars(x, y, w, 14, maxima[k], u, v)
                text(right, y-2, sig(v-u), 12, navy, True, 'r', lim=85)
                change = _signed((v-u)*100/u) + '%' if u else '—'
                text(right, y+13, change, 11, new if v >= u else rust, True, 'r', lim=85)
        sub(38, 390, 'Eligibility and phase yield across all variant types')
        xx = [43, 209, 327, 444, 559, 684, 815, 965]
        headers(413, ['Donor', 'Old eligible', 'New eligible', 'Old yield', 'New yield',
                      'Old unphased', 'New unphased', 'Unphased change'], xx)
        step = 127 / len(cohort)
        for i, q in enumerate(cohort):
            y = 423 + step * (i + .5)
            stripe(i, y, step-1)
            u, v = q['old_eligible'], q['new_eligible']
            p0, p1 = q['old_phased'], q['new_phased']
            diff = (v-p1) - (u-p0)
            _row(xx, y, [q['donor'], num(u), num(v), _percent(p0, u), _percent(p1, v),
                         num(u-p0), num(v-p1), sig(diff)],
                 {2: new, 4: new, 6: new, 7: rust if diff > 0 else navy})
        end('Yield divides phased records by eligible records in each version. Higher counts or yield alone cannot establish accuracy.',
            'Indels include simple 1–49 bp changes. A dash marks an undefined percentage, including relative change from a zero baseline.',
            f'{ctx.baseline} and {ctx.label}  /  counts pooled across native autosomes for each donor')


def _nocall(ctx, rows):
    recovery = by([q for q in read('screened_recovery') if q['kind'] == 'snp'])
    have_rates = all(_value(q.get(arm+'_nocall_records')) for q in rows for arm in ('old', 'new'))
    if not have_rates and not recovery:
        return
    groups = _chunks(rows, 5)
    peak = _scale(max((_ratio(q[a+'_nocall_records'], q[a+'_records']) or 0)
                      for q in rows for a in ('old', 'new'))) if have_rates else 1
    for page, cohort in enumerate(groups, 1):
        title = 'Recovery of previously missing SNPs in screened windows'
        if have_rates:
            a, b = (add(cohort, arm+'_nocall_records') for arm in ('old', 'new'))
            title = _headline('NoCall records', a, b)
        _start('nocall', 'Missing genotypes', title,
               'The upper table covers the same autosomes for each donor. Screened recovery uses a subset of previously missing sites.'
               if recovery else 'NoCall counts and rates cover each donor’s autosomal VCF. The two versions can have different numbers of records.',
               page, len(groups))
        sub(38, 126, 'NoCall records as a share of each VCF' if have_rates else 'Eligible SNPs in the paired autosomes')
        legend(700, 126, [(old, ctx.baseline), (new, ctx.label)])
        if have_rates:
            xx = [42, 194, 311, 339, 778, 872, 964]
            headers(152, ['Donor', 'Source depth', 'Reads retained',
                          'NoCall rate   /   0 to ' + pct(peak*100, 1), 'Old count', 'New count', 'Change'], xx, (0, 3))
        else:
            xx = [42, 250, 390, 530, 670, 810, 964]
            headers(152, ['Donor', 'Old SNPs', 'New SNPs', 'Kept', 'Lost', 'Gained', 'Net change'], xx)
        step = (168 if recovery else 334) / len(cohort)
        for i, q in enumerate(cohort):
            y = 161 + step * (i + .5)
            stripe(i, y, step-1)
            if have_rates:
                a, b = (q[arm+'_nocall_records'] for arm in ('old', 'new'))
                u, v = _ratio(a, q['old_records']), _ratio(b, q['new_records'])
                _bars(339, y, 287, 12, peak, u, v, lambda z: pct(z*100))
                depth, frac = q.get('source_x'), q.get('observed_fraction')
                vals = [q['donor'], f'{depth:.2f}×' if _value(depth) else '—',
                        pct(frac*100) if _value(frac) else '—', '', num(a), num(b),
                        _delta(100*u, 100*v) if u is not None and v is not None else '—']
            else:
                a, b = q['old_eligible_snp'], q['new_eligible_snp']
                vals = [q['donor'], num(a), num(b), num(q['retained_snp']), num(q['lost_snp']),
                        num(q['gained_snp']), sig(b-a)]
            _row(xx, y, vals, {5: new, 6: navy}, 11.6)
        if recovery:
            sub(38, 358, 'Which previously missing SNPs became heterozygous calls?')
            text(38, 378, 'The screen required a missing genotype, 30–70% alternate reads and no overlapping variant. A recovery requires matching alleles.',
                 12.1, body, lim=930)
            headers(404, ['Donor', 'Test windows', 'Original DP 40–119', 'Recovered', 'Rate',
                          'Original DP ≥120', 'Recovered', 'Rate'], [42, 198, 235, 540, 604, 649, 897, 965], (0, 2, 5))
            step = 137 / len(cohort)
            for i, row in enumerate(cohort):
                y = 414 + step * (i + .5)
                stripe(i, y, step-1)
                q = recovery.get(row['donor'], {})
                text(42, y+4, row['donor'], 12, navy, True, lim=86)
                text(198, y+4, _count(q.get('windows')), 12, body, False, 'r')
                for prefix, x, w, right, edge in [('', 235, 170, 540, 604), ('high_', 649, 117, 897, 965)]:
                    n, a = q.get(prefix+'targets'), q.get(prefix+'rescued')
                    fraction = _ratio(a, n)
                    if fraction is not None:
                        strip(x, y, w, 11, fraction, new, '#EDCDBB')
                    text(right, y+4, f'{_count(a)} / {_count(n)}', 12, navy, True, 'r', lim=124)
                    text(edge, y+4, _percent(a, n), 11.4, new, True, 'r')
        end('NoCall rate counts FILTER=NoCall among all autosomal variant records. A dash marks missing evidence or a zero denominator.'
            if have_rates else 'The upper table compares eligible SNP counts across autosomes. Screened windows below use the original site depth.',
            'Recovery requires a PASS heterozygote at a screened biallelic SNP. These rates apply only within the tested windows.'
            if recovery else 'Site-level recovery was unavailable for this run. Changes in record counts alone cannot establish which sites were recovered.',
            f'{ctx.baseline} and {ctx.label}  /  pp = percentage points  /  DP = read depth  /  retention uses mapped read counts')


def _shade(hex_color, strength):
    z = color(hex_color)
    return Color(*[1-(1-a)*strength for a in [z.red, z.green, z.blue]])


def _chromosomes(ctx, donors):
    rows = read('paired_chromosomes')
    if not rows:
        return
    def relative(r):
        n = r['old_phased_snp']
        return _ratio(100*(r['new_phased_snp']-n), n)

    def links(r):
        return _ratio(100*(r['new_links']-r['old_links']), r['shared_snp_pairs'])

    have_rates = all(_value(q.get(a+'_nocall_records')) for q in rows for a in ('old', 'new'))
    def rates(r):
        keys = ('_nocall_records', '_records') if have_rates else ('_phased', '_eligible')
        a, b = (_ratio(r[arm+keys[0]], r[arm+keys[1]]) for arm in ('old', 'new'))
        if a is not None and b is not None:
            return 100*(a-b if have_rates else b-a)
        return None

    metrics = [('Phased SNP change (%)', relative, blue),
               ('NoCall decrease (pp)' if have_rates else 'Phase yield change (pp)', rates, new),
               ('Linked pair change (pp)', links, plum)]
    maxima = [_scale(max(abs(f(r) or 0) for r in rows)) for _, f, _ in metrics]
    lookup = {(r['donor'], r['chrom']): r for r in rows}
    contigs = defaultdict(list)
    # Use native manifest order even when audits are stored in scheduler order.
    for r in read('autosomal_contigs'):
        if (r['donor'], r['chrom']) in lookup:
            contigs[r['donor']].append(r['chrom'])
    sets = defaultdict(list)
    for donor in donors:
        if contigs[donor]:
            sets[frozenset(contigs[donor])].append(donor)
    groups = [(ds, chroms) for matched in sets.values() for ds in _chunks(matched, 3)
              for chroms in _chunks(contigs[matched[0]], 23)]
    for page, (ds, chroms) in enumerate(groups, 1):
        _start('chromosomes', 'Chromosome detail',
               'Autosomal changes in phased SNPs, missing calls and links' if have_rates
               else 'Autosomal changes in phased SNPs, phase yield and links',
               'Each cell compares the same donor and native contig. Rust indicates a negative value. Darker shades show a larger absolute change.',
               page, len(groups))
        text(39, 145, 'Native contig', 11, gray, True)
        step = min(33, 384 / len(chroms))
        for i, c in enumerate(chroms):
            text(40, 154 + step*(i+.5)+3.5, c, 10.7, navy, True, lim=116)
        for j, (title, calc, col) in enumerate(metrics):
            x, w, top = 164 + 272*j, 249 / len(ds), maxima[j]
            text(x+124, 123, title, 13.6, col, True, 'c')
            for k, donor in enumerate(ds):
                center = x + w*(k+.5)
                text(center, 145, donor, 11.4, navy, True, 'c', lim=w-4)
                for i, c in enumerate(chroms):
                    v = calc(lookup[donor, c])
                    strength = abs(v or 0) / top
                    y = 154 + step*(i+.5)
                    fill = _shade(rust if (v or 0) < 0 else col, strength) if v is not None else pale
                    box(x+k*w, y-step/2, w-1, step-1, fill)
                    label = _signed(v)
                    text(center, y+3.5, label, 10.6, white if strength > .67 else navy, True, 'c', lim=w-4)
            for i in range(60):
                box(x+37+i*2.91, 546, 3, 6, _shade(col, i/59))
            text(x+29, 553, '0', 9.8, gray, False, 'r')
            text(x+219, 553, f'{top:g}', 9.8, gray)
        end('SNP change is relative to the original phased SNP count. ' +
            ('The NoCall decrease is the old rate minus the new rate in percentage points (pp).' if have_rates else
             'Phase yield change is the new yield minus the old yield in percentage points (pp).'),
            'Link change uses the same consecutive shared eligible SNPs in both versions. Whole-autosome counts include difficult regions.',
            f'{ctx.baseline} and {ctx.label}  /  scale bars show absolute change  /  a dash marks a zero denominator')


def _turnover(ctx, rows):
    groups = _chunks(rows, 5)
    for page, cohort in enumerate(groups, 1):
        a, b = (add(cohort, arm+'_links') for arm in ('old', 'new'))
        _start('site_and_link_turnover', 'Shared alleles',
               _headline('Linked pairs', a, b) + ' on the same SNPs',
               'Shared SNPs are eligible in both versions and have matching chromosome, position, REF and ALT. This holds the pair list fixed.',
               page, len(groups))
        sub(38, 124, 'Consecutive shared SNP pairs linked within one uninterrupted phase set')
        legend(38, 146, [(old, ctx.baseline), (new, ctx.label)])
        xx = [43, 225, 248, 692, 779, 862, 966]
        headers(169, ['Donor', 'Fixed pairs', 'Fraction linked   /   0 to 100%',
                      'Retained', 'Lost', 'Gained', 'Net change'], xx, (0, 2))
        step = 162 / len(cohort)
        for i, q in enumerate(cohort):
            y = 178 + step*(i+.5)
            stripe(i, y, step-1)
            n = q['shared_snp_pairs']
            a, b = q['old_links'], q['new_links']
            _bars(248, y, 310, 11, 1, _ratio(a, n), _ratio(b, n), lambda z: pct(100*z))
            _row(xx, y, [q['donor'], num(n), '', num(q['retained_links']), num(q['lost_links']),
                         num(q['gained_links']), sig(b-a)], {6: rust if b < a else new})
        sub(38, 365, 'Eligible SNP turnover and orientation on retained links')
        xx = [43, 217, 354, 486, 670, 839, 961]
        headers(389, ['Donor', 'Old SNPs lost', 'SNPs retained', 'New SNPs gained',
                      'Retained links', 'Orientation changes', 'Changed (%)'], xx)
        step = 126 / len(cohort)
        for i, q in enumerate(cohort):
            y = 398 + step*(i+.5)
            stripe(i, y, step-1)
            _row(xx, y, [q['donor'], num(q['lost_snp']), num(q['retained_snp']),
                         num(q['gained_snp']), num(q['retained_links']), num(q['discordant_links']),
                         _percent(q['discordant_links'], q['retained_links'])], {6: rust})
        text(38, 550, 'An orientation change means the files disagree about whether two alternate alleles lie on the same chromosome copy. Either file may be right.',
             12.2, body, lim=931)
        end('SNP turnover includes unphased eligible calls. A different allele representation can count as both a loss and a gain.',
            'A different intervening phase set breaks a link. Unphased intervening sites alone do not. Reversing a whole block preserves relative orientation.',
            f'{ctx.baseline} and {ctx.label}  /  same candidate pairs per donor  /  a dash marks a zero denominator')


def _bp(n):
    for scale, suffix in [(1_000_000, 'M'), (1000, 'k')]:
        if n and n % scale == 0:
            return f'{n//scale:g}{suffix}'
    return num(n)


def _curve(x, width, bands, donor):
    text(x+width/2, 154, donor, 13, navy, True, 'c', lim=width)
    Y = scaler(316, 171, 0, 1)
    for v in [0, .25, .5, .75, 1]:
        line(x, Y(v), x+width, Y(v))
        text(x-6, Y(v)+3, pct(v*100, 0), 9.1, gray, False, 'r')
    if not bands:
        text(x+width/2, 228, 'No distance data', 11, gray, True, 'c')
        return
    spacing = width / max(len(bands)-1, 1)
    estimates = []
    for arm, col in [('old', old), ('new', new)]:
        last = None
        for i, q in enumerate(bands):
            fraction = _ratio(q[arm+'_same_ps'], q[arm+'_pairs'])
            point = (x+i*spacing, Y(fraction)) if fraction is not None else None
            if last and point and q['lo_bp'] == bands[i-1]['hi_bp'] + 1:
                line(*last, *point, col, 1.9)
            if point:
                dot(*point, 3.2, col, white, .6)
            last = point
        if last:
            estimates.append((last[1], pct(100*fraction, 1), col))
    # Keep last-bin labels legible even with identical rates.
    estimates.sort(key=lambda e: e[0])
    y_prev = 0
    for y, label, col in estimates:
        y_prev = max(y, y_prev+11)
        text(x+width+4, y_prev+3, label, 9.4, col, True, lim=32)
    for i, q in enumerate(bands):
        text(x+i*spacing, 338, _bp(q['hi_bp']), 9.1, gray, False, 'c', lim=spacing-1)


def _sources(q, arm):
    # Preserve all assigned PHS categories, including *_LINKED when present.
    return [sum(q.get(arm+'_'+code+suffix) or 0 for suffix in ('', '_LINKED'))
            for code in ('READ', 'POPULATION', 'FAMILY', 'HIC', 'ASSEMBLY', 'RELATIVE')]


def _continuity(ctx, rows):
    distance = defaultdict(list)
    for q in read('linkage_distance'):
        distance[q['donor']].append(q)
    names = ['Reads', 'Population', 'Family', 'Hi-C', 'Assembly', 'Relative']
    cols = [*EC, '#496372']
    groups = _chunks(rows, 3)
    for page, cohort in enumerate(groups, 1):
        _start('phase_continuity', 'Distance and evidence', 'Phase continuity by genomic distance',
               'Each point uses all eligible heterozygote pairs within that distance band. The two versions can contain different markers.',
               page, len(groups))
        sub(38, 126, 'Fraction of pairs in the same phase set')
        legend(700, 126, [(old, ctx.baseline), (new, ctx.label)])
        w = 936 / len(cohort)
        for j, q in enumerate(cohort):
            bands = sorted(distance[q['donor']], key=lambda b: b['hi_bp'])
            _curve(76+w*j, w-81, bands, q['donor'])
        text(505, 359, 'Upper distance limit in base pairs   •   Each band starts above the previous limit. Gaps indicate missing bins or no eligible pairs.',
             11, gray, False, 'c')
        sub(38, 389, 'Phase sources among phased calls')
        labels = [(cols[i], name) for i, name in enumerate(names)
                  if any(_sources(q, arm)[i] for q in cohort for arm in ('old', 'new'))]
        legend(416, 389, labels, 16)
        headers(413, ['Donor', f'{ctx.baseline} above, {ctx.label} below',
                      'Phase sets', 'Calls per set'], [43, 156, 827, 965], (0, 1))
        step = 130 / len(cohort)
        for i, q in enumerate(cohort):
            y = 422 + step*(i+.5)
            stripe(i, y, step-1)
            text(43, y+4, q['donor'], 12, navy, True, lim=104)
            for arm, dy, col in [('old', -8, old), ('new', 8, new)]:
                x = 156
                vals = _sources(q, arm)
                n = q[arm+'_phased']
                if not n or sum(vals) != n:
                    text(x, y+dy+3, 'No phased calls' if not n else 'Incomplete source breakdown', 10.8, gray)
                else:
                    for j, v in enumerate(vals):
                        length = 533*v/n
                        box(x, y+dy-6.85, length, 13.7, cols[j])
                        if length > 36:
                            text(x+length/2, y+dy+3.1, _percent(v, n, 1), 9, navy if j in (1, 2) else white, True, 'c')
                        x += length
                blocks = q[arm+'_blocks']
                text(827, y+dy+3.5, num(blocks), 11.4, col, True, 'r')
                text(965, y+dy+3.5, f'{n/blocks:.1f}' if blocks else '—', 11.4, col, True, 'r')
        end('Matching phase-set identifiers count even when different phase sets interleave. Longer blocks can still contain errors in allele order.',
            'Bars group direct and linked assignments by source. Each run uses its own eligible markers and can use different sources of phasing evidence.',
            f'{ctx.baseline} and {ctx.label}  /  PS = phase set  /  PHS = source of phase  /  k = thousand  /  M = million')


def _shared_orientation(staged, windows):
    if windows and all(_value(q.get(k)) for q in windows
                       for k in ('shared_linked', 'dv_shared_discordant', 'shared_discordant')):
        return tuple(add(windows, k) for k in ('shared_linked', 'dv_shared_discordant', 'shared_discordant'))
    return (staged.get('shared_pairs', staged.get('shared')), staged.get('shared_original_discordant'),
            staged.get('shared_staged_discordant'))


def _scores(ctx, a, b):
    fields = [('snp_precision', 'SNP precision'), ('snp_recall', 'SNP recall'), ('snp_f1', 'SNP F1'),
              ('indel_precision', 'Indel precision'), ('indel_recall', 'Indel recall'), ('indel_f1', 'Indel F1')]
    values = [r[k] for r in (a, b) for k, _ in fields if _value(r.get(k))]
    floor = max(0, min(90, math.floor(min(values, default=0) / 5)*5 - 5))
    sub(38, 128, 'Heterozygous calls compared with the assembly')
    legend(700, 128, [(old, ctx.baseline), (new, ctx.label)])
    headers(153, ['Metric', f'Score   /   {floor}% to 100%', ctx.baseline, ctx.label, 'Difference'],
            [42, 228, 666, 820, 962], (0, 1))
    X = scaler(229, 568, floor, 100)
    for i, (key, label) in enumerate(fields):
        y = 177 + i*26
        stripe(i, y, 25)
        text(43, y+4, label, 12.4, navy, key.endswith('f1'))
        line(229, y, 568, y, rule, 1.5)
        u, v = a.get(key), b.get(key)
        if _value(u) and _value(v):
            line(X(u), y, X(v), y, '#79B6B1', 3.2)
        if _value(u):
            dot(X(u), y, 5.2, white, old, 1.7)
        if _value(v):
            dot(X(v), y, 3.7, new)
        text(666, y+4, pct(u) if _value(u) else '—', 12, old, True, 'r')
        text(820, y+4, pct(v) if _value(v) else '—', 12, new, True, 'r')
        text(962, y+4, _delta(u, v), 12, navy, True, 'r')
    tick = 5 if floor >= 70 else 10 if floor >= 30 else 20
    for t in [floor] + list(range(100 - tick*((99-floor)//tick), 101, tick)):
        text(X(t), 331, pct(t, 0), 9.7, gray, False, 'c')
    text(966, 331, f"{_count(a.get('snp_truth'))} assembly SNPs   /   {_count(a.get('indel_truth'))} assembly indels",
         11, gray, False, 'r')


def _assembly(ctx, donors):
    methods = defaultdict(dict)
    for row in read('barney_assembly'):
        methods[row['donor']][row['method']] = row
    windows = defaultdict(list)
    for q in read('barney_windows'):
        if q['kind'] == 'snp':
            windows[q['donor'], q['method']].append(q)
    method = {'dv40': 'cap', 'gatk': 'gatk'}.get(ctx.mode, ctx.label.lower())
    matches = [d for d in donors if 'dv' in methods[d] and method in methods[d]]
    for page, donor in enumerate(matches, 1):
        a, b = methods[donor]['dv'], methods[donor][method]
        w = windows[donor, method]
        detail = [f"{_count(a.get('callable_bp'))} callable bases"]
        n = len(w) or b.get('windows')
        if n:
            detail.append(f'{num(n)} screened windows')
        title = f'{donor} compared with its matched assembly'
        if _value(a.get('snp_recall')) and _value(b.get('snp_recall')):
            title = f"{donor} SNP recall went from {pct(a['snp_recall'])} to {pct(b['snp_recall'])}"
        _start('matched_assembly', 'Matched assembly', title,
               '   •   '.join(detail) + '   •   These results apply to the tested sequence in this donor.',
               page, len(matches))
        _scores(ctx, a, b)
        sub(38, 367, f"Orientation of {_count(a.get('pairs'))} fixed assembly SNP pairs")
        legend(655, 367, [(new, 'Correct'), (rust, 'Discordant'), ('#DDE6EB', 'Unlinked')], 15)
        for j, (label, q) in enumerate(((ctx.baseline, a), (ctx.label, b))):
            y = 397 + j*33
            text(43, y+4, label, 12, navy, True, lim=100)
            n, linked, correct = q.get('pairs'), q.get('linked'), q.get('correct')
            if _ratio(linked, n) is not None and _value(correct):
                strip(154, y, 505, 17, linked/n, rust, '#DDE6EB')
                box(154, y-8.5, 505*correct/n, 17, new)
            else:
                text(154, y+4, 'No scorable pairs', 11.7, gray)
            text(680, y+4, f'{_count(correct)} correct  ({_percent(correct, n)})', 12.2, navy, True, lim=155)
            text(964, y+4, _count(q.get('discordant'))+' discordant', 11.7, rust, True, 'r', lim=125)
        line(38, 459, 970, 459)
        sub(38, 485, 'Discordance among pairs linked in each file')
        for i, (label, q) in enumerate(((ctx.baseline, a), (ctx.label, b))):
            errors, linked = q.get('discordant'), q.get('linked')
            text(38, 508+i*18, f'{label}   {_count(errors)} / {_count(linked)}   ({_percent(errors, linked)})',
                 12.5, old if i == 0 else new, True, lim=426)
        n, original, staged = _shared_orientation(b, w)
        explanation = 'No orientation comparison on shared links was available.'
        if _value(n) and n and _value(original) and _value(staged):
            explanation = (f'Both files linked {num(n)} assembly pairs. {ctx.baseline} disagreed with the assembly on '
                           f'{num(original)} of these pairs and {ctx.label} on {num(staged)}.')
        note(513, 485, 'Orientation of the same pairs in both files', explanation, 448)
        end('F1 combines precision and recall. A dash marks missing evidence or a zero denominator. Link percentages use all eligible assembly pairs.',
            'Each file can link a different number of pairs. The screened windows do not establish genome-wide accuracy or accuracy in other donors.',
            f'{ctx.baseline} and {ctx.label}  /  final phased VCFs in screened windows  /  pp = percentage points')


def render(ctx):
    """Draw available comparisons in report order without inferring an unsupplied result."""
    rows = read('paired_donors')
    if not rows:
        return
    donors = [q['donor'] for q in rows]
    _counts(ctx, rows)
    _nocall(ctx, rows)
    _chromosomes(ctx, donors)
    _turnover(ctx, rows)
    _continuity(ctx, rows)
    _assembly(ctx, donors)
