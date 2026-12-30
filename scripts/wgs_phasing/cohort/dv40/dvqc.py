"""End-to-end local audit of 40x-target DeepVariant autosomes.

Whole-chromosome integrity and old/new differences use the actual delivered
phase. Matched-assembly and recovery checks reuse frozen One Rule masks.
No new holdouts, retraining, rephasing, or rescreening of windows.
"""
from contextlib import closing, ExitStack
import json
from math import isclose
from pathlib import Path

import final_qc as whole
import final_truth
import verify_prod as frozen
from verify_prod import panel, callers, study, report, truth


DONORS = ('C40280', 'C8861', 'C3649')
PHASE_SOURCES = frozenset({'INELIGIBLE', 'UNPHASED', 'READ', 'READ_LINKED', 'POPULATION'})


def _scope(row):
    d = row['donor']
    order = row['native_autosomes']
    order = order.split(',') if isinstance(order, str) else list(order)
    if (d not in DONORS or row['policy'] != 'TEMP_DV40' or row['species'] != 'chimp'
            or row['version'] != panel.VERSION or len(order) != 23
            or set(order) != set(panel.DONORS[d]['autosomes'])):
        raise ValueError(f'Invalid temporary donor or native autosome roster for {d}')
    return d, order


def _sampling(d, chrom, stats):
    mean = panel.DONORS[d]['mean']
    n, k = stats['source_mapped'], stats['retained_mapped']
    if ((stats['donor'], stats['chrom'], stats['seed']) != (d, chrom, 'A')
            or stats['target_mean_x'] != study.TARGET or not 0 < k < n
            or not isclose(stats['source_mean_x'], mean)
            or not isclose(stats['fraction'], study.TARGET / mean)
            or not isclose(stats['observed_fraction'], k / n)):
        raise ValueError(f'{d} {chrom} invalid template sample receipt')


def _stream(lines, info):
    info['nocall_records'] = 0
    for line in lines:
        if '\tNoCall\t' in line and line.split('\t', 7)[6] == 'NoCall':
            info['nocall_records'] += 1
        yield line


def _integrity(row, chrom, call, final):
    d, order = _scope(row)
    if chrom not in order:
        raise ValueError(f'{d} unexpected contig {chrom}')
    paths = [Path(p).resolve() for p in
             (row['baseline_for_comparison'], call['vcf'], final['vcf'])]
    if len(set(paths)) != 3 or paths[0] != panel.paths(d, chrom)['baseline'].resolve():
        raise ValueError(f'{d} requires distinct production, caller and temporary phase VCFs')
    gather = json.loads(Path(final['summary']).read_text())
    published = gather['published_order']
    if (gather['sample'] != d or gather['version'] != row['version']
            or len(published) != len(order) or set(published) != set(order)
            or set(gather['contigs']) != set(order) or gather['complete_nuclear']):
        raise ValueError(f'{d} incorrect sample or autosomal gather')
    old, new = {}, {}
    with whole._indexed(paths[0], d, chrom, panel.paths(d, chrom)['idx']) as prev, \
            whole._indexed(paths[2], d, chrom, final['index'], published) as stage, \
            closing(whole._caller(paths[1], d)) as caller:
        # Sequentially compare every normalized call to the indexed delivery.
        # GT can be reordered for phase, but both alleles and ploidy must survive.
        changes = whole._compare(
            whole._sites(chrom, _stream(prev, old), old),
            whole._sites(chrom, _stream(stage, new), new, caller))
    expected = gather['contigs'][chrom]
    for k in ('records', 'sources', 'phased_sites', 'blocks',
              'records_sha256', 'caller_records_sha256'):
        if expected[k] != new.get('phased' if k == 'phased_sites' else k, 0):
            raise ValueError(f'{d} {chrom} inconsistent gathered {k}')
    if set(new['sources']) - PHASE_SOURCES or not new.get('phased_snp'):
        raise ValueError(f'{d} {chrom} expected local read and population phase only')
    counts = dict.fromkeys(whole.COUNT_KEYS, 0)
    counts.update(changes)
    for arm, info in [('old', old), ('new', new)]:
        counts.update({arm + '_' + k: v for k, v in info.items()})
    for k in whole.KINDS:
        if (counts['retained_' + k] + counts['lost_' + k] != counts['old_eligible_' + k]
                or counts['retained_' + k] + counts['gained_' + k] != counts['new_eligible_' + k]):
            raise ValueError(f'{d} {chrom} failed {k} retention accounting')
    return dict(whole._rates(counts), genotype_records_checked=new['records'],
                native_autosomes=order, donor=d, chrom=chrom, passed=True)


def _validate_windows(d, c, unit):
    # The archived two-arm schema names its second arm 'gatk'. Map labels
    # only inside this structural validator. No GATK genotype rule is used.
    check = dict(unit)
    for key in ('counts', 'truth'):
        check[key] = [dict(r, method={'dv': 'dv', 'cap': 'gatk'}[r['method']])
                      for r in unit[key]]
    frozen._validate(d, c, check)


def _windows(row, chrom, call, final):
    d = row['donor']
    p, _ = panel.check(d, chrom)
    for k, field in [('bam', 'input_donor_bam'), ('bai', 'input_bam_index'),
                     ('baseline', 'baseline_for_comparison'), ('ref', 'native_fasta'),
                     ('manifest', 'reference_manifest')]:
        if Path(row[field]).resolve() != p[k].resolve():
            raise ValueError(f'{d} {chrom} wrong {field}')
    cores, masks = frozen._plan(d, chrom)
    # Use only explicit DeepVariant PASS for both arms. NoCall targets come
    # from the old production VCF, independent of whether they are rescued.
    calls = {'dv': callers.collect(d, chrom, cores, p['baseline'], True),
             'cap': callers.collect(d, chrom, cores, final['vcf'], True)}
    counts = list(study.compare_counts(d, chrom, p, cores, calls, masks))
    assembly_rows = []
    if d == 'C8861':
        with ExitStack() as stack:
            assembly = truth._assembly_tabs(stack, p, chrom, d)
            old = truth._open(stack, p['baseline'], p['idx'], chrom, d)
            new = truth._open(stack, final['vcf'], final['index'], chrom, d)
            master = truth._open(stack, call['vcf'], str(call['vcf']) + '.tbi', chrom, d)
            # _score uses the archived second-arm label to check against
            # the supplied master. The actual data are the temporary DV VCF.
            for a, b in cores:
                for scored in final_truth._score(d, chrom, a, b, masks[a], assembly,
                                                 {'dv': old, 'gatk': new}, master):
                    if scored['method'] == 'gatk':
                        scored['method'] = 'cap'
                    assembly_rows.append(scored)
    unit = dict(donor=d, chrom=chrom, cores=len(cores),
                requested=study.requested(('compare', d, chrom)),
                bp=sum(study.screen.span(x) for x in masks.values()),
                counts=counts, truth=assembly_rows)
    _validate_windows(d, chrom, unit)
    return unit


def run(row, chrom, out, threads, call, final):
    """One immutable autosome against its own DV master and the previous delivery."""
    d, _ = _scope(row)
    _sampling(d, chrom, call['sample_stats'])
    result = _integrity(row, chrom, call, final)
    result['sample_stats'] = call['sample_stats']
    if (d, chrom) in frozen.TASKS:
        result['screened'] = _windows(row, chrom, call, final)
    return result


def _regression(d, selected):
    """Apply only the original, measurable gates for this particular donor."""
    if set(selected) != {c for s, c in frozen.TASKS if s == d}:
        raise ValueError(f'{d} frozen chromosome checks missing or duplicated')
    for c, unit in selected.items():
        _validate_windows(d, c, unit)
    units = {('compare', d, c): item for c, item in selected.items()}
    rows = [x for unit in selected.values() for x in unit['counts']]
    assembly = [x for unit in selected.values() for x in unit['truth']]
    same = report.donor_summary(rows, [])
    matched = report.assembly_summary(assembly)
    _, _, all_checks, stability = report.decision(units, matched, same, assembly)
    wanted = set(frozen._COMMON)
    if d in study.HIGH:
        wanted.update(frozen._HIGH)
        if frozen._frozen()['benchmark'][d]['high_targets'] >= 50:
            wanted.add('balanced_NoCall_recovery_120plus_pct')
    if d == 'C8861':
        wanted.update(frozen._ASSEMBLY)
    checks = [x for x in all_checks if x['method'] in ('all', 'cap')
              and x['scope'] == d and x['metric'] in wanted]
    if {x['metric'] for x in checks} != wanted or len(checks) != len(wanted):
        raise ValueError(f'{d} missing or duplicate regression criteria')
    totals = report.totals(rows, ('method', 'kind'))
    result = dict(checks=checks, windows=sum(x['cores'] for x in selected.values()),
                  screened_bp=sum(x['bp'] for x in selected.values()),
                  benchmark_sha256=frozen._frozen()['sha256'],
                  het_snp=dict(totals['cap', 'snp']), het_indel=dict(totals['cap', 'indel']))
    if d == 'C8861':
        result.update(assembly={r['method']: r for r in matched},
                      omit_one_chromosome=[r for r in stability
                                           if r['donor'] == d and r['method'] == 'cap'])
    return result


def summarize(row, metrics):
    """Retain the per-donor QC decision separately from packaging success."""
    d, order = _scope(row)
    if set(metrics) != set(order):
        raise ValueError(f'{d} needs an audit of every native autosome')
    for c, info in metrics.items():
        _sampling(d, c, info['sample_stats'])
        if (info['native_autosomes'] != order or set(info['new_sources']) - PHASE_SOURCES
                or info['genotype_records_checked'] != info['new_records']
                or not info['new_phased_snp']):
            raise ValueError(f'{d} {c} invalid chromosome audit')
    pooled = whole.summarize({(d, c): m for c, m in metrics.items()})
    if not pooled['passed']:
        raise ValueError(', '.join(pooled['reasons']))
    all_sites = pooled['donors'][d]
    for arm in ('old', 'new'):
        k = arm + '_nocall_records'
        all_sites[k] = sum(m[k] for m in metrics.values())
        all_sites[arm + '_nocall_fraction'] = all_sites[k] / all_sites[arm + '_records']
    screened = _regression(d, {c: m['screened'] for c, m in metrics.items() if 'screened' in m})
    failures = [g['metric'] for g in screened['checks'] if g['result'] != 'pass']
    if not all_sites['new_links']:
        failures.append('no retained or gained phased links on shared SNPs')
    s = screened['het_snp']
    if d == 'C8861':
        a = screened['assembly']['cap']
        detail = (f"assembly het SNP F1 {a['snp_f1']:.2f}%   correct SNP links "
                  f"{a['correct']:,}/{a['pairs']:,}") if a['snp_f1'] is not None else 'No assembly F1'
    else:
        detail = (f"balanced NoCall SNPs recovered at DP 40-119 {s['rescued']:,}/{s['targets']:,}"
                  f"   DP 120+ {s['high_rescued']:,}/{s['high_targets']:,}")
    state = 'HOLD' if failures else 'PRELIMINARY LOCAL USE ONLY'
    summary = (f"{d}   {state}   {len(order)} autosomes   "
               f"{all_sites['genotype_records_checked']:,} genotypes checked   "
               f"phased het SNPs {all_sites['old_phased_snp']:,} -> {all_sites['new_phased_snp']:,}   "
               f"{screened['windows']} screened windows   {detail}")
    if failures:
        summary += '   Review ' + ', '.join(failures)
    return dict(
        pass_qc=not failures, summary=summary, donor=d, status=state, reasons=failures,
        whole_autosomes=all_sites, screened=screened,
        warnings=[w for w in pooled['warnings'] if not any(
            f' {a} phase assignments ' in w for a in ('HIC', 'FAMILY'))],
        interpretation=[
            'Original phase includes its prior evidence. Temporary phase uses reads and population only.',
            'Whole-autosome differences are descriptive. Shared-link disagreement is not an error rate.',
            'Use explicit phase sets locally. Never assume matching haplotype direction across phase sets.',
            'Only C8861 has matched assembly scores. NoCall recoveries alone do not establish accuracy.',
            'These checks reuse previous masks and thresholds on the delivered phase. No new holdouts.',
        ])
