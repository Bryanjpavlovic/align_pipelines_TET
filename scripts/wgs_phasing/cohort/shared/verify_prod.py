"""Regression check for production-sized calls at frozen benchmark intervals.

This reuses the six sampled human/chimp comparison arms without repeating
variant calling or withheld-read tests. Both call sets are locally rephased
under identical conditions for donors with matched assemblies. A pass
permits staging more chromosomes. Final phase requires its own checks.
"""

import functools
import json
from pathlib import Path
import sys
import tempfile

# The original benchmark zipapp imports its sibling modules by bare name.
# Avoid changing the import search path of the legacy production workflow.
_BENCH = str(Path(__file__).parent / 'bench')
sys.path.insert(0, _BENCH)
try:
    import panel
    import study
    import callers
    import truth
    import report
finally:
    sys.path.pop(0)

TASKS = [
    (d, c)
    for k, d, c in study.TASKS
    if k == 'compare' and panel.DONORS[d]['species'] in ('human', 'chimp')
]
DONORS = sorted({d for d, _ in TASKS})


@functools.lru_cache(maxsize=1)
def _frozen():
    path = Path(__file__).with_name('qc_windows.json')
    data = path.read_bytes() if path.is_file() else __loader__.get_data(str(path))
    archive = json.loads(data)
    windows = archive['windows']
    if set(windows) != {d + '/' + c for d, c in TASKS} or len(TASKS) != 28:
        raise ValueError('Unexpected benchmark task plan')
    for d, c in TASKS:
        spec = windows[d + '/' + c]
        starts = {int(a) for a in spec['masks']}
        want = {(a, k) for a in starts for k in truth.KINDS}
        for table in ('counts', 'truth'):
            expected = want if table == 'counts' or d in study.ASSEMBLIES else set()
            if {(r['start'], r['kind']) for r in spec[table]} != expected or len(spec[table]) != len(
                expected
            ):
                raise ValueError(f'Missing or duplicate benchmark anchors in {path} for {d} {c}')
        if (
            len(starts) != study.requested(('compare', d, c))
            or sum(study.screen.span(rows) for rows in spec['masks'].values()) != spec['bp']
        ):
            raise ValueError(f'Incomplete comparison intervals for {d} {c} in {path}')
        for start, rows in spec['masks'].items():
            prev = int(start)
            for a, b in rows:
                if not prev <= a < b <= int(start) + study.screen.SIZE:
                    raise ValueError(f'Invalid benchmark interval in {path} for {d} {c}')
                prev = b
    return archive


def _plan(d, chrom):
    spec = _frozen()['windows'][d + '/' + chrom]
    masks = {int(a): rows for a, rows in spec['masks'].items()}
    cores = [(a, a + study.screen.SIZE) for a in sorted(masks)]
    return cores, masks


def run(row, chrom, out, threads, call):
    """Read final filtered normalized calls and return additive per-window rows."""
    d = row['donor']
    if (d, chrom) not in TASKS:
        raise ValueError(f'Unscheduled verification {d} {chrom}')
    p, length = panel.check(d, chrom)
    for k, field in [
        ('bam', 'input_donor_bam'),
        ('bai', 'input_bam_index'),
        ('baseline', 'baseline_for_comparison'),
        ('ref', 'native_fasta'),
        ('manifest', 'reference_manifest'),
    ]:
        if Path(row[field]).resolve() != p[k].resolve():
            raise ValueError(f'Wrong benchmark {field} for {d} {chrom} at {row[field]}')
    cores, masks = _plan(d, chrom)
    candidate = Path(call['vcf'])
    # The benchmark parameter is_dv=True means consume explicit PASS only.
    # Reapply its GATK QC separately so a mislabeled PASS cannot earn credit.
    calls = {
        'dv': callers.collect(d, chrom, cores, p['baseline'], True),
        'gatk': callers.collect(d, chrom, cores, candidate, True),
    }
    if calls['gatk'] != callers.collect(d, chrom, cores, candidate, False, recheck=True):
        raise ValueError(
            f'Explicit FILTER and benchmark GATK QC disagree for {d} {chrom} in {candidate}'
        )
    counts = list(study.compare_counts(d, chrom, p, cores, calls, masks))
    assembly = []
    if d in study.ASSEMBLIES:
        with tempfile.TemporaryDirectory(prefix='verify_', dir=out) as temp:
            vcfs, phases = callers.phase_calls(d, chrom, length, cores, calls, p, Path(temp), threads)
            assembly = [
                dict(r, donor=d) for r in truth.evaluate(d, chrom, cores, p, vcfs, phases, masks)
            ]
    result = dict(
        donor=d,
        chrom=chrom,
        counts=counts,
        truth=assembly,
        cores=len(cores),
        requested=study.requested(('compare', d, chrom)),
        bp=sum(study.screen.span(x) for x in masks.values()),
    )
    _validate(d, chrom, result)
    return result


def _require(ok, message):
    if not ok:
        raise ValueError(message)


def _validate(d, c, unit, fields=('counts', 'truth')):
    spec = _frozen()['windows'][d + '/' + c]
    n = len(spec['masks'])
    label = f'{d} {c}'
    _require(
        (unit['donor'], unit['chrom'], unit['cores'], unit['requested'], unit['bp'])
        == (d, c, n, study.requested(('compare', d, c)), spec['bp']),
        f'{label} incorrect donor, chromosome or screened intervals',
    )
    for field in fields:
        expected = {(x['start'], x['kind']): x for x in spec[field]}
        seen = {}
        for x in unit[field]:
            key = x['start'], x['kind']
            method = x['method']
            _require(
                key in expected and method in ('dv', 'gatk') and (key, method) not in seen,
                f'{label} duplicate or unexpected {field} row',
            )
            base = expected[key]
            msg = f"{label} {x['start']} {x['kind']} {method} {field}"
            _require(
                set(x) == set(base)
                and all(x[k] == base[k] for k in ('donor', 'chrom', 'end'))
                and all(type(x[k]) is int and x[k] >= 0 for k in base if type(base[k]) is int),
                f'{msg} invalid fields',
            )
            if field == 'counts':
                fixed = ('baseline', 'targets', 'high_targets')
                ok = (
                    x['kept'] + x['lost'] == x['baseline']
                    and x['kept'] + x['gained'] == x['hets']
                    and x.get('rescued', 0) <= x.get('targets', 0)
                    and x.get('high_rescued', 0) <= x.get('high_targets', 0)
                )
                if method == 'dv':
                    _require(x == base, f'{msg} production counts changed')
            else:
                fixed = ('truth', 'all_truth', 'phase_pairs', 'callable_bp')
                ok = (
                    x['tp'] + x['fn'] == x['truth'] <= x['all_truth']
                    and x['all_tp'] + x['all_fn'] == x['all_truth']
                    and x['tp'] == base['tp'] + x['gained'] - x['lost']
                    and x['fp'] == base['fp'] + x['new_fp'] - x['removed_fp']
                    and x['shared_discordant'] <= x['discordant'] <= x['linked'] <= x['phase_pairs']
                    and x['shared_discordant'] <= x['shared_linked'] <= x['linked']
                    and x['dv_shared_discordant'] <= x['shared_linked']
                )
                if method == 'dv':
                    # Allow local phasing ties to differ but never change genotype scores.
                    fixed += ('tp', 'fp', 'fn', 'all_tp', 'all_fp', 'all_fn')
            _require(
                ok and all(x[k] == base[k] for k in fixed if k in base),
                f'{msg} inconsistent counts or changed denominator',
            )
            seen[key, method] = x
        _require(len(seen) == 2 * len(expected), f'{label} missing {field} rows')
        if field == 'truth':
            for key in expected:
                dv, gatk = (seen[key, method] for method in ('dv', 'gatk'))
                _require(
                    gatk['shared_linked'] <= dv['linked']
                    and gatk['dv_shared_discordant'] <= dv['discordant'],
                    f'{label} invalid shared link counts',
                )


_COMMON = {'screened_chromosomes', 'screened_windows', 'production_het_snps', 'retained_het_snps_pct'}
_HIGH = {'balanced_NoCall_40_119', 'balanced_NoCall_recovery_40_119_pct'}
_ASSEMBLY = {
    'snp_truth',
    'indel_truth',
    'pairs',
    'snp_f1_change_pp',
    'indel_f1_change_pp',
    'correct_links_change_pp',
    'snp_precision_change_pp',
    'all_snp_f1_change_pp',
    'all_indel_f1_change_pp',
    'shared_links',
    'shared_error_change_pp',
    'linked_error_change_pp',
    'lowest_snp_f1_change_omit_one_chrom_pp',
}


def _gates(results, counts, assembly):
    # Use exactly the benchmark's aggregation, omission tests and thresholds.
    # Do not use its winner selection here. Replay, capped calls and holdout
    # tests belong to the original study and have no new measurements here.
    units = {('compare', d, c): r for (d, c), r in results.items()}
    matched = report.assembly_summary(assembly)
    summaries = report.donor_summary(counts, [])
    _, _, checks, omission = report.decision(units, matched, summaries, assembly)
    wanted = {(d, k) for d in DONORS for k in _COMMON}
    wanted |= {(d, k) for d in study.HIGH for k in _HIGH}
    wanted |= {(d, k) for d in study.ASSEMBLIES for k in _ASSEMBLY}
    for d in study.HIGH:
        if _frozen()['benchmark'][d]['high_targets'] >= 50:
            wanted.add((d, 'balanced_NoCall_recovery_120plus_pct'))
    applied = [
        x for x in checks if x['method'] in ('all', 'gatk') and (x['scope'], x['metric']) in wanted
    ]
    _require(
        len(applied) == len(wanted) == 55 and {(x['scope'], x['metric']) for x in applied} == wanted,
        'Incomplete production regression criteria',
    )
    return applied, report.index(matched), [x for x in omission if x['method'] == 'gatk']


def _retention(counts, d):
    totals = report.totals(counts, ('donor', 'method', 'kind'))
    result = {}
    for kind in ('snp', 'indel'):
        s = totals[d, 'gatk', kind]
        r = dict(s, retained_pct=report.pct(s['kept'], s['baseline']))
        if kind == 'snp':
            r.update(
                recovered_pct=report.pct(s['rescued'], s['targets']),
                high_recovered_pct=report.pct(s['high_rescued'], s['high_targets']),
            )
        result[kind] = r
    return result


def decide(results):
    """Return a single fail-closed staging decision. Percentages are 0 to 100."""
    failed, warnings, donors = [], [], {}
    ans = dict(
        passed=False,
        reasons=failed,
        warnings=warnings,
        donors=donors,
        checks=[],
        scope='Production-sized calls, same benchmark windows and local read phase',
    )
    try:
        missing, extra = set(TASKS) - set(results), set(results) - set(TASKS)
        if missing or extra:
            failed.append(
                f'Unexpected verification plan. Missing {sorted(missing)}, extra {list(extra)}'
            )
            return ans
        for d, c in TASKS:
            _validate(d, c, results[d, c])
        counts = [x for t in TASKS for x in results[t]['counts']]
        assembly = [x for t in TASKS for x in results[t]['truth']]
        checks, matched, stability = _gates(results, counts, assembly)
        archive = _frozen()
        ans.update(
            checks=checks,
            omitted_chromosome_deltas_pp=stability,
            benchmark_sha256=archive['sha256'],
            tasks=len(TASKS),
            windows=sum(r['cores'] for r in results.values()),
            screened_bp=sum(r['bp'] for r in results.values()),
        )
        for x in checks:
            if x['result'] != 'pass':
                failed.append(
                    "{scope} {metric} observed {observed}, required {relation} {limit}".format(**x)
                )
        for d in DONORS:
            r = donors[d] = _retention(counts, d)
            old = archive['benchmark'][d]
            r['benchmark_gatk'] = old
            r['mean_input_depth'] = panel.DONORS[d]['mean']
            r['chromosomes'] = [c for s, c in TASKS if s == d]
            r['windows'] = sum(results[d, c]['cores'] for c in r['chromosomes'])
            if d in study.ASSEMBLIES:
                r['assembly'] = {m: matched[d, m] for m in ('dv', 'gatk')}
            if d == 'C40670':
                r['native_chr15'] = _retention(results[d, 'CM054449.2']['counts'], d)
            for kind, name in [('snp', 'retained'), ('indel', 'retained_indels')]:
                s = r[kind]
                if s['hets'] < s['baseline']:
                    label = 'SNPs' if kind == 'snp' else 'indels'
                    warnings.append(f"{d} net loss of {s['lost'] - s['gained']} heterozygous {label}")
                if s['retained_pct'] is None or s['retained_pct'] < old[name]:
                    warnings.append(f"{d} {kind} retention below the original window benchmark")
                if s['hets'] == 0 and s['baseline']:
                    failed.append(f'{d} no heterozygous {kind} calls survived in the entire comparison')
    except (ValueError, TypeError, KeyError, IndexError, ArithmeticError) as exc:
        failed.append(f'Invalid verification evidence ({exc})')
    ans['passed'] = not failed
    return ans
