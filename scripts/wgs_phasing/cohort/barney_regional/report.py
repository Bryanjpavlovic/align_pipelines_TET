'Full-depth regional caller benchmark on C8861.'

from collections import defaultdict
import json, csv
import inputs, archived, benchmark, peer_locus
from score import METHODS, KINDS, BLOCK

FIELDS = (
    'truth tp fp fn all_truth all_tp all_fp all_fn phase_pairs linked discordant '
    'gained lost new_fp removed_fp shared_linked shared_discordant dv_shared_discordant '
    'cross_block_pairs cross_block_linked cross_block_discordant difficult_truth difficult_tp '
    'difficult_fp difficult_fn outside_mask excluded_ambiguous callable_bp'
).split()


FIELDS += ['switch_pairs', 'switch_linked', 'switch_discordant']


def pct(n, d):
    return 100 * n / d if d else None


def fmt(x):
    return 'NA' if x is None else f'{x:.3f}'


def tsv(path, rows):
    with path.open('w', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter='\t', lineterminator='\n')
        writer.writeheader()
        for row in rows:
            writer.writerow(
                {
                    k: 'NA' if v is None else round(v, 6) if isinstance(v, float) else v
                    for k, v in row.items()
                }
            )


def metric(rows):
    c = {k: sum(r[k] for r in rows) for k in FIELDS}
    for pre in ('', 'all_', 'difficult_'):
        tp, fp, fn = (c[pre + k] for k in ('tp', 'fp', 'fn'))
        c[pre + 'recall_pct'] = pct(tp, tp + fn)
        c[pre + 'support_pct'] = pct(tp, tp + fp)
        c[pre + 'F1_pct'] = pct(2 * tp, 2 * tp + fp + fn)
    c.update(
        correct_links=c['linked'] - c['discordant'],
        discordance_pct=pct(c['discordant'], c['linked']),
        correct_link_yield_pct=pct(c['linked'] - c['discordant'], c['phase_pairs']),
        new_support_pct=pct(c['gained'], c['gained'] + c['new_fp']),
    )
    c.update(
        switch_correct=c['switch_linked'] - c['switch_discordant'],
        switch_correct_pct=pct(c['switch_linked'] - c['switch_discordant'], c['switch_pairs']),
    )
    return c


def audit(records):
    if sorted(r['chrom'] for r in records) != sorted(inputs.CHROMS):
        raise ValueError('Missing or duplicate benchmark units')
    if len({json.dumps(r['versions'], sort_keys=True) for r in records}) != 1:
        raise ValueError('Different tool versions across workers')
    baseline = {}
    for r in records:
        c, d = r['chrom'], 'full'
        slots = {s for a, b in inputs.regions(c) for s in range(a, b, BLOCK)}
        blocks = {z['start']: z for z in r['blocks']}
        cells = {(z['start'], z['kind'], z['method']): z for z in r['scores']}
        if (
            set(blocks) != slots
            or len(blocks) != len(r['blocks'])
            or len(cells) != len(r['scores'])
            or set(cells) != {(s, k, m) for s in slots for k in KINDS for m in METHODS}
        ):
            raise ValueError('Incomplete scoring for ' + c + ' ' + d)
        for (s, k, m), z in cells.items():
            if (
                z['chrom'] != c
                or z['end'] != s + BLOCK
                or any(type(z[x]) is not int or z[x] < 0 for x in FIELDS)
                or any(z[p + 'tp'] + z[p + 'fn'] != z[p + 'truth'] for p in ('', 'all_', 'difficult_'))
                or not 0 <= z['discordant'] <= z['linked'] <= z['phase_pairs']
                or z['shared_linked'] > z['linked']
            ):
                raise ValueError('Invalid scoring counts')
            denom = (z['truth'], z['all_truth'], z['phase_pairs'], z['callable_bp'], z['switch_pairs'])
            if baseline.setdefault((c, s, k), denom) != denom:
                raise ValueError('Assembly target denominator changed')
            dv = cells[s, k, 'dv']
            if (
                z['tp'] - dv['tp'] != z['gained'] - z['lost']
                or z['fp'] - dv['fp'] != z['new_fp'] - z['removed_fp']
            ):
                raise ValueError('Inconsistent paired comparison counts')
            if (
                not 0
                <= z['switch_discordant']
                <= z['switch_linked']
                <= z['switch_pairs']
                <= z['cross_block_pairs']
            ):
                raise ValueError('Invalid switch count')
        expected, changes, _, ranges = benchmark.plan(
            inputs.regions(c), {s: t['depth_bases'] for s, t in blocks.items()}
        )
        if (
            r['changes'] != changes
            or list(map(tuple, r['intervals'])) != ranges
            or list(map(tuple, r['full_intervals'])) != inputs.regions(c, inputs.CALL_PAD)
        ):
            raise ValueError('Unexpected caller intervals')
        for x in expected:
            v = blocks[x['start']]
            if (
                any(v[k] != a for k, a in x.items())
                or inputs.panel(c, v['core']) != v['cohort']
                or v['regional_selected'] != v['dv_kept'] + v['gatk_kept']
                or v['dv_kept' if v['owner'] == 'gatk' else 'gatk_kept']
            ):
                raise ValueError('Wrong caller or accounting')


def assess(results, costs, out):
    checks = []

    def test(category, name, x, threshold, lower=True):
        ok = x is not None and (x >= threshold - 1e-8 if lower else x <= threshold + 1e-8)
        checks.append(
            dict(
                category=category,
                test=name,
                observed=x,
                rule='>=' if lower else '<=',
                threshold=threshold,
                result='PASS' if ok else 'FAIL',
            )
        )

    def diff(a, b):
        return None if a is None or b is None else a - b

    prior = [z for z in archived.PRIOR if z['kind'] == 'snp']
    old = next(z for z in prior if z['method'] == 'dv' and z['depth'] == 'full')
    for g in ('confirmation', 'new_fixed', 'new_transition'):
        s, d, h = [results[g, m, 'snp'] for m in ('regional', 'dv', 'gatk')]
        i, ih = [results[g, m, 'indel'] for m in ('regional', 'gatk')]
        test(
            g,
            'SNP F1 gain over production (pp)',
            diff(s['F1_pct'], d['F1_pct']),
            1 if g == 'confirmation' else 0,
        )
        test(g, 'SNP F1 loss vs GATK (pp)', diff(h['F1_pct'], s['F1_pct']), 0.5, False)
        test(g, 'Indel F1 loss vs GATK (pp)', diff(ih['F1_pct'], i['F1_pct']), 0.5, False)
        test(
            g,
            'Correct SNP link yield loss vs GATK (pp)',
            diff(h['correct_link_yield_pct'], s['correct_link_yield_pct']),
            1,
            False,
        )
        test(
            g,
            'Extra discordance vs production on common links (pp)',
            pct(s['shared_discordant'] - s['dv_shared_discordant'], s['shared_linked']),
            0.2,
            False,
        )
        test(
            g,
            'Extra discordance vs production on all linked SNPs (pp)',
            diff(s['discordance_pct'], d['discordance_pct']),
            0.2,
            False,
        )
        if g == 'confirmation':
            test(
                g,
                'Original DeepVariant counts reproduced',
                int(
                    all(
                        old[k] == d[k]
                        for k in ('truth', 'tp', 'fp', 'fn', 'phase_pairs', 'correct_links', 'discordant')
                    )
                ),
                1,
            )
            for k, limit in [('F1_pct', 0.5), ('correct_link_yield_pct', 1)]:
                test(
                    g,
                    'SNP ' + k + ' gap vs best archived arm (pp)',
                    diff(max(z[k] for z in prior), s[k]),
                    limit,
                    False,
                )
    w = results['new_all', 'regional', 'snp']
    test(
        'boundaries', 'Eligible SNP links crossing a caller change in new regions', w['switch_pairs'], 20
    )
    test(
        'boundaries',
        'Correct SNP links retained vs GATK across changes',
        w['switch_correct'] - results['new_all', 'gatk', 'snp']['switch_correct'],
        0,
    )
    test('boundaries', 'Correct SNP links across changes', w['switch_correct'], 1)
    test(
        'boundaries',
        'Extra discordant SNP links across changes vs GATK',
        w['switch_discordant'] - results['new_all', 'gatk', 'snp']['switch_discordant'],
        0,
        False,
    )
    cs = [c for c in costs if c['chrom'] in inputs.HOLDOUT]
    asked = pct(sum(c['requested_bp'] for c in cs), sum(c['all_bp'] for c in cs))
    test('cost', 'Padded GATK bp relative to full comparator (%)', asked, 50, False)
    t = pct(sum(c['gatk_regional_cpu'] for c in cs), sum(c['gatk_all_cpu'] for c in cs))
    test('cost', 'GATK and normalization CPU relative to full comparator (%)', t, 99, False)
    tsv(out / 'criteria.tsv', checks)
    failed = sorted(set(x['category'] for x in checks if x['result'] == 'FAIL'))
    return [
        ('NO' if failed else 'YES')
        + ' | Advance this 50x rule as a cost-saving candidate for wider validation?',
        'Failed checks by group: '
        + (', '.join(failed) or 'none')
        + '. See criteria.tsv. Keep production unchanged.',
        f'Original confirmation regions. Padded GATK bases {fmt(asked)}% of all-window GATK. Caller CPU {fmt(t)}%.',
        f"New regions. Across caller changes, {w['switch_correct']} correct SNP links, {w['switch_discordant']} discordant, {w['switch_pairs']} eligible.",
    ]


def build(calls, peers, graph, out):
    audit(calls)
    pools = defaultdict(list)
    route, blocks, costs, chroms, details, conflicts = [], [], [], [], [], []
    for r in calls:
        c = r['chrom']
        b = {z['start']: z for z in r['blocks']}
        route.extend(dict(chrom=c, **v) for v in b.values())
        conflicts.extend(dict(chrom=c, **v) for v in r['conflicts'])
        costs.append(
            dict(
                chrom=c,
                node=r['node'],
                job=r['job'],
                n_gatk=sum(x['owner'] == 'gatk' for x in b.values()),
                n_switches=len(r['changes']),
                conflicts=len(r['conflicts']),
                padded_call_differences=sum(x['partial_vs_all'] for x in b.values()),
                requested_bp=sum(y - x for x, y in r['intervals']),
                all_bp=sum(y - x for x, y in r['full_intervals']),
                shared_request=r['shared_request'],
                **r['seconds'],
            )
        )
        for z in r['scores']:
            x = b[z['start']]
            g = x['cohort']
            blocks.append(dict(panel=g, owner=x['owner'], core=x['core'], **z))
            labels = [g, 'all', g + '_' + x['owner']]
            if g.startswith('new_'):
                labels += ['new_all', 'new_all_' + x['owner']]
            if g == 'confirmation':
                if c == peer_locus.CHROM and x['core'] == peer_locus.START:
                    labels.append('locus')
                    if z['start'] == peer_locus.HOT:
                        labels.append('hotspot')
                else:
                    labels.append('confirmation_without_locus')
            for group in labels:
                pools[group, z['method'], z['kind']].append(z)
        for m in METHODS:
            for k in KINDS:
                rows = [z for z in r['scores'] if z['method'] == m and z['kind'] == k]
                chroms.append(dict(chrom=c, method=m, kind=k, **metric(rows)))
                for a, _ in inputs.regions(c):
                    xs = [x for x in rows if b[x['start']]['core'] == a]
                    details.append(
                        dict(
                            panel=inputs.panel(c, a),
                            chrom=c,
                            start=a,
                            end=a + inputs.SIZE,
                            method=m,
                            kind=k,
                            **metric(xs),
                        )
                    )
    res = {key: metric(v) for key, v in pools.items()}
    tsv(out / 'scores.tsv', [dict(panel=p, method=m, kind=k, **res[p, m, k]) for p, m, k in sorted(res)])
    for name, rows in [
        ('blocks', blocks),
        ('routing', route),
        ('work', costs),
        ('chromosomes', chroms),
        ('windows', details),
        ('previous_9_arms', archived.PRIOR),
        ('retrospective', archived.REPLAY),
        ('retrospective_windows', archived.REPLAY_WINDOWS),
    ]:
        tsv(out / (name + '.tsv'), rows)
    if conflicts:
        tsv(out / 'collisions.tsv', conflicts)
    for name in ('intervals', 'full_intervals'):
        (out / (name + '.bed')).write_text(
            ''.join(f"{r['chrom']}\t{a}\t{b}\n" for r in calls for a, b in r[name])
        )
    (out / 'run.json').write_text(
        json.dumps(
            [{k: v for k, v in r.items() if k not in ('blocks', 'scores', 'locus')} for r in calls],
            indent=2,
        )
    )
    (out / 'graph.json').write_text(json.dumps(graph, indent=2))
    site_overlap(next(r for r in calls if r['chrom'] == peer_locus.CHROM)['locus'], res, graph, out)
    msg = assess(res, costs, out)
    msg += ['', 'Full depth. Each row reports heterozygous SNP F1, indel F1 and correct SNP phase links.']
    for p in (
        'confirmation',
        'confirmation_without_locus',
        'new_fixed',
        'new_transition',
        'locus',
        'hotspot',
    ):
        msg.append(p)
        for m in METHODS:
            z, i = res[p, m, 'snp'], res[p, m, 'indel']
            msg.append(
                f"  {m:<9} {fmt(z['F1_pct'])}%   {fmt(i['F1_pct'])}%   {z['correct_links']:,} / {z['phase_pairs']:,}   SNPs {z['tp']:,} / {z['truth']:,}"
            )
    msg += (
        ['', 'Peer observations']
        + peer_locus.report(peers, out)
        + ['', 'Graph and annotation evidence | ' + graph['status']]
        + graph['summary']
    )
    if graph['errors']:
        msg += [
            'See graph.json for missing tracks and causes. Use launch --refresh-graph after restoring a missing resource.'
        ]
    (out / 'DECISION.txt').write_text('\n'.join(msg) + '\n')


def site_overlap(sites, res, graph, out):
    """Count missed SNPs on each measured track. Never classify unmapped projections as outside."""
    from bisect import bisect_right
    from locus_graph import merge
    import gzip

    by_track = defaultdict(list)
    with gzip.open(out / 'graph_features.tsv.gz', 'rt') as src:
        for r in csv.DictReader(src, delimiter='\t'):
            by_track[r['track']].append((int(r['start']), int(r['end'])))
    union = {name: merge(v) for name, v in by_track.items()}

    def covered(name, pos):
        xs = union.get(name, ())
        j = bisect_right(xs, (pos, float('inf')))
        return j > 0 and xs[j - 1][1] > pos

    rows = []
    for group, region, a, b in [
        ('locus', 'window', 18500000, 19000000),
        ('hotspot', 'focus', 18700000, 18750000),
    ]:
        target = [r for r in sites if a <= r['start'] < b]
        for m in METHODS:
            counts = res[group, m, 'snp']
            if len(target) != counts['truth'] or sum(s[m] for s in target) != counts['tp']:
                raise ValueError('Inconsistent locus SNP totals')
            for name, detail in graph[region].items():
                aligned = name.split('_')[0] + '_aligned'
                tags = defaultdict(list)
                for site in target:
                    pos = site['start']
                    if (
                        name.startswith(('Anc1_', 'hs1_'))
                        and name != aligned
                        and not covered(aligned, pos)
                    ):
                        k = 'unaligned'
                    else:
                        k = 'inside' if covered(name, pos) else 'outside'
                    tags[k].append(site[m])
                n = detail['overlapping_het_snps']
                if n is not None and len(tags['inside']) != n:
                    raise ValueError('Assembly and annotation count disagreement ' + name)
                for scope, z in sorted(tags.items()):
                    if z:
                        rows.append(
                            dict(
                                region=group,
                                track=name,
                                method=m,
                                scope=scope,
                                truth=len(z),
                                matches=sum(z),
                                missed=len(z) - sum(z),
                                recall_pct=pct(sum(z), len(z)),
                            )
                        )
    if rows:
        tsv(out / 'locus_snp_overlap.tsv', rows)
