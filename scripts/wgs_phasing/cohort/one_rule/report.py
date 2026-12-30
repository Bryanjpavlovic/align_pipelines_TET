"""Prespecified panel decision. This program never edits production."""

from collections import Counter, defaultdict
import csv
import json
from pathlib import Path
import math
import statistics
import panel
import study
import plot

METHODS = study.POLICIES
CANDIDATES = METHODS[1:]
LABEL = {
    'dv': 'DeepVariant full depth',
    'cap': 'DeepVariant 40x target',
    'gatk': 'GATK full depth',
    'repeat': 'DeepVariant full replay',
}


def pct(a, b):
    return 100 * a / b if b else None


def delta(x, y):
    return None if x is None or y is None else x - y


def fmt(x):
    if x is None:
        return 'NA'
    if isinstance(x, float):
        return f'{x:.5f}'
    return str(x)


def write(out, name, rows):
    rows = list(rows)
    keys = list(dict.fromkeys(key for row in rows for key in row))
    with (out / (name + '.tsv')).open('w', newline='') as f:
        writer = csv.writer(f, delimiter='\t', lineterminator='\n')
        writer.writerow(keys)
        for row in rows:
            writer.writerow([fmt(row.get(key)) for key in keys])


def totals(rows, group):
    result = defaultdict(Counter)
    for row in rows:
        c = result[tuple(row[k] for k in group)]
        for k, v in row.items():
            if k not in ('start', 'end') and isinstance(v, (int, float)):
                c[k] += v
    return result


def f1(c, prefix=''):
    t = c[prefix + 'tp']
    return pct(2 * t, 2 * t + c[prefix + 'fp'] + c[prefix + 'fn'])


def assembly_summary(rows, group=('donor', 'method')):
    table = totals(rows, (*group, 'kind'))
    ans = []
    for key in sorted(set(k[:-1] for k in table)):
        s = table[(*key, 'snp')]
        i = table[(*key, 'indel')]
        ans.append(
            dict(
                zip(group, key),
                snp_f1=f1(s),
                indel_f1=f1(i),
                correct_links=pct(s['linked'] - s['discordant'], s['phase_pairs']),
                link_error=pct(s['discordant'], s['linked']),
                shared_error_change=pct(
                    s['shared_discordant'] - s['dv_shared_discordant'], s['shared_linked']
                ),
                snp_truth=s['truth'],
                indel_truth=i['truth'],
                pairs=s['phase_pairs'],
                linked=s['linked'],
                shared=s['shared_linked'],
                discordant=s['discordant'],
                correct=s['linked'] - s['discordant'],
                snp_precision=pct(s['tp'], s['tp'] + s['fp']),
                snp_recall=pct(s['tp'], s['truth']),
                indel_precision=pct(i['tp'], i['tp'] + i['fp']),
                indel_recall=pct(i['tp'], i['truth']),
                all_snp_f1=f1(s, 'all_'),
                all_indel_f1=f1(i, 'all_'),
                callable_bp=s['callable_bp'],
            )
        )
    return ans


def donor_summary(rows, holds):
    c = totals(rows, ('donor', 'method', 'kind'))
    h = totals(holds, ('donor', 'method'))
    ans = []
    for d, info in sorted(panel.DONORS.items()):
        for m in METHODS + (('repeat',) if d in study.REPEAT else ()):
            s = c[d, m, 'snp']
            i = c[d, m, 'indel']
            a = h[d, m]
            has_holdout = d not in study.ASSEMBLIES and m in METHODS
            ans.append(
                dict(
                    donor=d,
                    method=m,
                    mean=info['mean'],
                    species=info['label'],
                    retained=pct(s['kept'], s['baseline']),
                    baseline=s['baseline'],
                    hets=s['hets'],
                    kept=s['kept'],
                    gained=s['gained'],
                    lost=s['lost'],
                    agreement_f1=pct(2 * s['kept'], s['hets'] + s['baseline']),
                    recovered=pct(s['rescued'], s['targets']),
                    rescued=s['rescued'],
                    targets=s['targets'],
                    high_recovered=pct(s['high_rescued'], s['high_targets']),
                    high_rescued=s['high_rescued'],
                    high_targets=s['high_targets'],
                    retained_indels=pct(i['kept'], i['baseline']),
                    indels=i['hets'],
                    baseline_indels=i['baseline'],
                    holdout_hets=a['hets'] if has_holdout else None,
                    assessed=a['assessed'] if has_holdout else None,
                    unassessed=a['unassessed'] if has_holdout else None,
                    supported=a['supported'] if has_holdout else None,
                    uncertain=a['uncertain'] if has_holdout else None,
                    conflicts=a['conflict'] if has_holdout else None,
                    support=pct(a['supported'], a['assessed']),
                    conflict=pct(a['conflict'], a['assessed']),
                    gained_assessed=a['gained_assessed'] if has_holdout else None,
                    gained_supported=a['gained_supported'] if has_holdout else None,
                    gained_conflict=a['gained_conflict'] if has_holdout else None,
                    lost_assessed=a['lost_assessed'] if has_holdout else None,
                    lost_supported=a['lost_supported'] if has_holdout else None,
                    lost_conflict=a['lost_conflict'] if has_holdout else None,
                )
            )
    return ans


def index(rows):
    return {(r['donor'], r['method']): r for r in rows}


def choose(eligible, mat):
    """Pick exactly one policy. Near ties favor use of all available reads."""
    if not eligible:
        return 'dv', 'Neither replacement passed all checks.'
    if len(eligible) == 1:
        return eligible[0], 'Only one replacement passed all checks.'
    for k, gap in [('snp_f1', 0.5), ('indel_f1', 1.0), ('correct_links', 1.0)]:
        lead = statistics.mean(mat[d, 'gatk'][k] - mat[d, 'cap'][k] for d in study.ASSEMBLIES)
        if abs(lead) >= gap:
            return (
                ('gatk' if lead > 0 else 'cap'),
                f'First material difference was {k}, {abs(lead):.2f} points averaged equally across donors.',
            )
    return 'gatk', 'Both passed and differences fell within the tie margins. Prefer full input.'


def decision(results, matched, donors, truth_rows):
    mat = index(matched)
    by = index(donors)
    checks = []

    def gate(m, d, metric, value, relation, limit):
        ok = (
            value is not None
            and math.isfinite(value)
            and (value >= limit if relation == '>=' else value <= limit)
        )
        checks.append(
            dict(
                method=m,
                scope=d,
                metric=metric,
                observed=value,
                relation=relation,
                limit=limit,
                result='pass' if ok else ('missing' if value is None else 'fail'),
            )
        )

    def floor(m, d, k, x, y):
        gate(m, d, k, x, '>=', y)

    def ceil(m, d, k, x, y):
        gate(m, d, k, x, '<=', y)

    for d, info in panel.DONORS.items():
        jobs = [r for (k, s, c), r in results.items() if s == d and k == 'compare']
        floor(
            'all',
            d,
            'screened_chromosomes',
            sum(r['cores'] > 0 for r in jobs),
            6 if d in study.ASSEMBLIES else 2,
        )
        floor(
            'all',
            d,
            'screened_windows',
            sum(r['cores'] for r in jobs),
            math.ceil(0.75 * sum(r['requested'] for r in jobs)),
        )
        floor('all', d, 'production_het_snps', by[d, 'dv']['baseline'], 100)
        if d in study.REPEAT:
            floor('all', d, 'full_replay_het_snp_agreement_f1', by[d, 'repeat']['agreement_f1'], 98)
        if d in study.HIGH:
            floor('all', d, 'balanced_NoCall_40_119', by[d, 'dv']['targets'], 50)
        if d not in study.ASSEMBLIES:
            test_jobs = [r for (k, s, c), r in results.items() if s == d and k == 'holdout']
            floor(
                'all',
                d,
                'withheld_windows',
                sum(r['cores'] for r in test_jobs),
                math.ceil(0.75 * sum(r['requested'] for r in test_jobs)),
            )
            floor('all', d, 'heldout_assessed_baseline', by[d, 'dv']['assessed'], 30)
        for m in CANDIDATES:
            r = by[d, m]
            base = by[d, 'dv']
            # Retention is a change-control threshold. No assumption that all old calls are correct.
            floor(m, d, 'retained_het_snps_pct', r['retained'], 95)
            if d in study.HIGH:
                floor(m, d, 'balanced_NoCall_recovery_40_119_pct', r['recovered'], 90)
                floor(m, d, 'assessed_gains', r['gained_assessed'], 30)
                floor(m, d, 'gain_support_pct', pct(r['gained_supported'], r['gained_assessed']), 80.0)
                if r['high_targets'] >= 50:
                    floor(m, d, 'balanced_NoCall_recovery_120plus_pct', r['high_recovered'], 90)
            if d in study.ASSEMBLIES:
                continue
            floor(m, d, 'heldout_assessed', r['assessed'], 30)
            ceil(m, d, 'heldout_excess_conflicts_pp', delta(r['conflict'], base['conflict']), 2.0)
            floor(
                m,
                d,
                'heldout_supported_count_vs_baseline_pct',
                pct(r['supported'], base['supported']),
                93,
            )
            if r['gained_assessed'] >= 50:
                ceil(
                    m,
                    d,
                    'conflicting_among_assessed_gains_pct',
                    pct(r['gained_conflict'], r['gained_assessed']),
                    3.0,
                )
    for m in CANDIDATES:
        gains = [by[d, m] for d in study.HIGH]
        n = sum(r['gained_assessed'] for r in gains)
        floor(m, 'C40280+C3649', 'heldout_gains_assessed', n, 100)
        floor(
            m,
            'C40280+C3649',
            'heldout_gain_support_pct',
            pct(sum(r['gained_supported'] for r in gains), n),
            80.0,
        )
        ceil(
            m,
            'C40280+C3649',
            'heldout_gain_conflict_pct',
            pct(sum(r['gained_conflict'] for r in gains), n),
            1.0,
        )
    for d in study.ASSEMBLIES:
        base = mat.get((d, 'dv'), {})
        for k, t in [('snp_truth', 1000), ('indel_truth', 100), ('pairs', 250)]:
            floor('all', d, k, base.get(k), t)
        for m in CANDIDATES:
            r = mat.get((d, m), {})
            for k, limit in [
                ('snp_f1', 2 if d == 'C8861' else -0.5),
                ('indel_f1', -1),
                ('correct_links', 2 if d == 'C8861' else -1),
                ('snp_precision', -0.5),
                ('all_snp_f1', -0.5),
                ('all_indel_f1', -1),
            ]:
                floor(m, d, k + '_change_pp', delta(r.get(k), base.get(k)), limit)
            floor(m, d, 'shared_links', r.get('shared'), 100)
            ceil(m, d, 'shared_error_change_pp', r.get('shared_error_change'), 0.5)
            ceil(
                m, d, 'linked_error_change_pp', delta(r.get('link_error'), base.get('link_error')), 0.5
            )
    # Paired sensitivity analysis, one omitted chromosome at a time.
    stability = []
    for d in study.ASSEMBLIES:
        subset = [r for r in truth_rows if r['donor'] == d]
        for c in sorted({r['chrom'] for r in subset}):
            z = index(assembly_summary([r for r in subset if r['chrom'] != c]))
            for m in CANDIDATES:
                stability.append(
                    dict(
                        donor=d,
                        method=m,
                        omitted=c,
                        **{
                            k: delta(z.get((d, m), {}).get(k), z.get((d, 'dv'), {}).get(k))
                            for k in ['snp_f1', 'indel_f1', 'correct_links']
                        },
                    )
                )
        for m in CANDIDATES:
            values = [r['snp_f1'] for r in stability if r['donor'] == d and r['method'] == m]
            floor(
                m,
                d,
                'lowest_snp_f1_change_omit_one_chrom_pp',
                min(values) if values and None not in values else None,
                0 if d == 'C8861' else -1,
            )
    failed = [r for r in checks if r['result'] != 'pass']
    eligible = [m for m in CANDIDATES if not any(r['method'] in ('all', m) for r in failed)]
    winner, why = choose(eligible, mat)
    if any(r['method'] == 'all' for r in failed):
        why = (
            'Evidence or replay requirements failed. Keep production while those checks are unresolved.'
        )
    return winner, why, checks, stability


def c40670_check(rows, holds):
    """Display a local comparison without a special policy for chromosome 15."""
    d = 'C40670'
    focal = 'CM054449.2'
    for tag in ('native_chr15', 'other_sampled_autosomes'):

        def keep(row):
            return row['donor'] == d and (row['chrom'] == focal) == (tag == 'native_chr15')

        aa = [r for r in rows if keep(r)]
        bb = [r for r in holds if keep(r)]
        for r in donor_summary(aa, bb):
            if r['donor'] == d:
                yield dict(
                    group=tag,
                    production_comparison_windows=sum(
                        x['method'] == r['method'] and x['kind'] == 'snp' for x in aa
                    ),
                    withheld_read_windows=sum(x['method'] == r['method'] for x in bb),
                    **r,
                )


def validate(results):
    if set(results) != set(study.TASKS):
        raise ValueError('Unexpected, missing or unidentified study units')
    for task, r in results.items():
        exp, d, c = task
        if (r['experiment'], r['donor'], r['chrom']) != task or r['requested'] != study.requested(task):
            raise ValueError('Wrong study unit or screen plan')
        selected = [x['start'] for x in r['screen'] if x['outcome'] == 'selected']
        if (
            len(selected) != r['cores']
            or len(set(selected)) != len(selected)
            or len(selected) > r['requested']
        ):
            raise ValueError('Wrong number of selected cores')
        methods = METHODS + (('repeat',) if exp == 'compare' and d in study.REPEAT else ())
        for key, needed in [
            ('counts', exp == 'compare'),
            ('truth', exp == 'compare' and d in study.ASSEMBLIES),
            ('holdout', exp == 'holdout'),
        ]:
            kinds = ('snp', 'indel') if key != 'holdout' else ('snp',)
            expected = (
                Counter((a, m, k) for a in selected for m in methods for k in kinds)
                if needed
                else Counter()
            )
            observed = Counter((x['start'], x['method'], x.get('kind', 'snp')) for x in r[key])
            if expected != observed or any(x['donor'] != d or x['chrom'] != c for x in r[key]):
                raise ValueError(f'Incomplete or duplicated {key} rows in {d} {c}')
        for x in r['truth']:
            if (
                x['tp'] + x['fn'] != x['truth']
                or not 0 <= x['discordant'] <= x['linked'] <= x['phase_pairs']
                or x['all_tp'] + x['all_fn'] != x['all_truth']
            ):
                raise ValueError('Inconsistent assembly counts')
        for a in selected:
            for k in ('snp', 'indel'):
                same = {
                    (x['callable_bp'], x['truth'], x['all_truth'], x['phase_pairs'])
                    for x in r['truth']
                    if x['start'] == a and x['kind'] == k
                }
                if len(same) > 1:
                    raise ValueError('Assembly masks or denominators differ')
        for x in r['counts']:
            if x['kept'] + x['gained'] != x['hets'] or x['kept'] + x['lost'] != x['baseline']:
                raise ValueError('Inconsistent retained counts')
        for x in r['holdout']:
            if (
                x['assessed'] + x['unassessed'] != x['hets']
                or x['supported'] + x['conflict'] + x['uncertain'] != x['assessed']
            ):
                raise ValueError('Inconsistent held-out counts')


def build(results, out):
    validate(results)
    out.mkdir(exist_ok=True)
    tables = {}
    for key in ['depth', 'timings', 'screen', 'truth', 'counts', 'holdout']:
        tables[key] = [row for task in study.TASKS for row in results[task][key]]
        write(out, key, tables[key])
    write(
        out,
        'tasks',
        (
            {k: v for k, v in results[t].items() if k not in tables and k != 'masks'}
            for t in study.TASKS
        ),
    )
    matched = assembly_summary(tables['truth'])
    donors = donor_summary(tables['counts'], tables['holdout'])
    winner, why, gates, stability = decision(results, matched, donors, tables['truth'])
    failed = [r for r in gates if r['result'] != 'pass']
    write(out, 'design', study.design_rows())
    write(out, 'assembly', matched)
    write(out, 'assembly_chromosomes', assembly_summary(tables['truth'], ('donor', 'chrom', 'method')))
    write(out, 'donors', donors)
    write(out, 'C40670', c40670_check(tables['counts'], tables['holdout']))
    write(out, 'criteria', gates)
    write(out, 'sensitivity', stability)
    costs = totals(tables['timings'], ('experiment', 'step'))
    write(out, 'costs', [dict(experiment=k[0], step=k[1], **v) for k, v in sorted(costs.items())])
    evidence_missing = any(r['method'] == 'all' for r in failed)
    outcome = 'Keep production' if winner == 'dv' else LABEL[winner]
    plot.draw(out, outcome, matched, donors)
    (out / 'decision.json').write_text(
        json.dumps(
            dict(
                advance=winner != 'dv',
                selected=winner,
                explanation=why,
                failed=failed,
                evidence_gate_passed=not evidence_missing,
                production_changed=False,
            ),
            indent=2,
            allow_nan=False,
        )
        + '\n'
    )

    def rate(x):
        return 'NA' if x is None else f'{x:.2f}%'

    def issues(m):
        return [r for r in failed if r['method'] == m]

    lines = [
        (
            'NO | Keep production unchanged.'
            if winner == 'dv'
            else 'YES | Recommend one autosomal policy for the eligible panel. ' + LABEL[winner] + '.'
        ),
        why,
        'This is a benchmark recommendation only. No production files were changed.',
        f"{sum(r['cores'] for r in results.values())} / {sum(r['requested'] for r in results.values())} screened windows used.",
        '',
    ]
    for m in ('all', *CANDIDATES):
        bad = issues(m)
        label = LABEL.get(m, 'Common evidence checks')
        if not bad:
            lines.append(label + ' | checks passed')
        else:
            lines.append(
                label
                + ' | '
                + str(len(bad))
                + ' unmet | '
                + ', '.join(r['scope'] + ' ' + r['metric'] for r in bad[:3])
            )
    lines += [
        '',
        'Matched assemblies | heterozygous SNP F1, indel F1, correct local SNP links / eligible',
    ]
    for r in matched:
        lines.append(
            f"{r['donor']:8s} {r['method']:6s}  {rate(r['snp_f1']):>8s}  {rate(r['indel_f1']):>8s}  {r['correct']:,}/{r['pairs']:,}  {rate(r['correct_links'])}"
        )
    lines += [
        '',
        'Balanced production NoCall SNPs at DP 40 to 119 called heterozygous | within-library support is separate',
    ]
    for d in study.HIGH:
        for r in donors:
            if r['donor'] == d and r['method'] in CANDIDATES:
                lines.append(
                    f"{d} {r['method']:5s}  {r['rescued']:,}/{r['targets']:,}  {rate(r['recovered'])}  |  gained het SNPs supported by withheld reads {r['gained_supported']:,}/{r['gained_assessed']:,} assessed"
                )
    lines += [
        '',
        'Eight donors were sampled. Only H20961 and C8861 have assembly scores.',
        'The other six use withheld reads as a consistency check. Untested donors have no scores.',
        'C40670 stays under the same rule. See C40670.tsv for the native chr15 check.',
        'H1, H9 and KOLF were excluded. Keep their existing results unchanged.',
        'See overview.svg, donors.tsv and criteria.tsv for denominators and limits.',
    ]
    (out / 'DECISION.txt').write_text('\n'.join(lines) + '\n')
