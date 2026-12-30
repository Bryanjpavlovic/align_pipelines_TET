#!/usr/bin/env python3
"""Join HG002 truth evidence with native donor retention and phase diagnostics.

This report proposes reviewable policies; it never edits or exports filtered
donor genotypes, predicts chimp accuracy, or promotes a policy automatically.
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import csv
import hashlib
import json
from pathlib import Path
import shutil
import sys

import calibration_features as feature_module
from calibration_features import FEATURE_DEFINITIONS, POLICIES

SCHEMA = 'cross_species_calibration_report_v1'
SAMPLES = {'H20961': 'human', 'C8861': 'chimp'}
TYPE_ORDER = ('ALL', 'SNV', 'INDEL', 'MNP', 'OTHER')
RETENTION_FIELDS = ('sample', 'species', 'policy', 'variant_type', 'genotype_class',
                    'axis', 'stratum', 'input_pass', 'retained', 'removed', 'retention_fraction')
PHASE_COUNTS = ('baseline_edges', 'baseline_discordant_edges', 'retained_edges',
                'retained_discordant_edges')
CONTEXT_SUPPORT_MINIMUM = 100


def required(path):
    path = Path(path).resolve()
    if not path.is_file() or not path.stat().st_size:
        raise ValueError(f'Missing or empty input: {path}')
    return path


def load(path):
    return json.loads(required(path).read_text())


def atomic_json(path, value):
    partial = path.with_name(path.name + '.partial')
    partial.write_text(json.dumps(value, indent=2, allow_nan=False) + '\n')
    partial.replace(path)


def write_tsv(path, rows, fields):
    with path.open('w', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter='\t', extrasaction='ignore')
        writer.writeheader()
        for row in rows:
            writer.writerow({k: 'NA' if row.get(k) is None else row.get(k) for k in fields})


def integer(value, name):
    if isinstance(value, bool) or not isinstance(value, int) or value < 0:
        raise ValueError(f'Expected a nonnegative integer for {name}: {value!r}')
    return value


def divide(numerator, denominator):
    return numerator / denominator if denominator else None


def percentage(value):
    return 'NA' if value is None else f'{100 * value:.3f}%'


def file_identity(path):
    path = required(path)
    return {'path': str(path), 'bytes': path.stat().st_size,
            'sha256': hashlib.sha256(path.read_bytes()).hexdigest()}


def read_giab(directory):
    directory = Path(directory)
    path = directory if directory.is_file() else directory / 'summary.json'
    result = load(path)
    if result.get('schema') != 'giab_rtg_comparison_v3' or result.get('sample') != 'HG002' or result.get('status') != 'complete':
        raise ValueError('A complete version-3 HG002 common-scope benchmark is required')
    if len(result.get('chromosomes', [])) != 22 or set(result['chromosomes']) != {f'chr{i}' for i in range(1, 23)}:
        raise ValueError('HG002 report must contain every autosome exactly once')
    rows = result.get('metrics', [])
    groups = ('all_selected_autosomes', 'chr1_19', 'chr20_22')
    metrics = {}
    for row in rows:
        key = (row['region_group'], row['policy'], row['variant_type'])
        if key in metrics:
            raise ValueError(f'Duplicate HG002 metric: {key}')
        for name in ('query_tp', 'query_fp', 'truth_tp', 'truth_fn'):
            integer(row[name], 'HG002 ' + name)
        metrics[key] = row
    for group in groups:
        for policy in POLICIES:
            for kind in TYPE_ORDER:
                if (group, policy, kind) not in metrics:
                    raise ValueError(f'Missing HG002 metric: {(group, policy, kind)}')
    if not result.get('context_metrics') or not result.get('threshold_deltas'):
        raise ValueError('HG002 report lacks context metrics or threshold deltas')
    feature_hash = hashlib.sha256(Path(feature_module.__file__).read_bytes()).hexdigest()
    chromosomes = result.get('chromosome_results', {})
    if set(chromosomes) != set(result['chromosomes']) or any(item.get('inputs', {}).get('features_sha256') != feature_hash for item in chromosomes.values()):
        raise ValueError('HG002 chromosomes do not share the current calibration feature definitions')
    scope_fields = ('original_benchmark_bases', 'excluded_benchmark_bases', 'common_benchmark_bases')
    totals = Counter()
    for chrom, item in chromosomes.items():
        scope = item.get('evaluation_scope', {})
        if scope.get('status') != 'common_scope_verified' or scope.get('method') != 'rtg_rescored_shared_bed':
            raise ValueError(f'HG002 {chrom} lacks verified common evaluation scope')
        for name in scope_fields:
            totals[name] += integer(scope.get(name), f'{chrom} {name}')
        if scope['original_benchmark_bases'] != scope['excluded_benchmark_bases'] + scope['common_benchmark_bases']:
            raise ValueError(f'HG002 {chrom} evaluation-scope base counts do not reconcile')
        truth_records = integer(scope.get('truth_records'), f'{chrom} common truth records')
        digest = scope.get('truth_records_sha256', '')
        if not truth_records or not isinstance(digest, str) or len(digest) != 64 or set(digest) - set('0123456789abcdef'):
            raise ValueError(f'HG002 {chrom} lacks a nonempty verified truth-record identity')
        all_rows = [row for row in item.get('metrics', []) if row.get('variant_type') == 'ALL']
        if len(all_rows) != len(POLICIES) or {row.get('policy') for row in all_rows} != set(POLICIES):
            raise ValueError(f'HG002 {chrom} lacks complete common-scope policy counts')
        if any(integer(row.get('truth_tp'), f'{chrom} truth_tp') + integer(row.get('truth_fn'), f'{chrom} truth_fn') != truth_records for row in all_rows):
            raise ValueError(f'HG002 {chrom} policy truth denominators differ from the verified truth set')
    aggregate_scope = result.get('evaluation_scope', {})
    if aggregate_scope.get('status') != 'common_scope_verified' or aggregate_scope.get('method') != 'rtg_rescored_shared_bed':
        raise ValueError('HG002 aggregate report lacks verified common evaluation scope')
    if any(integer(aggregate_scope.get(name), name) != totals[name] for name in scope_fields):
        raise ValueError('HG002 aggregate evaluation scope differs from its chromosome results')
    return result, metrics, path


def aggregate_rows(inputs, field):
    counts = defaultdict(Counter)
    for item in inputs:
        seen = set()
        strata = defaultdict(dict)
        for row in item[field]:
            if row['policy'] not in POLICIES:
                raise ValueError(f'Unknown donor policy: {row["policy"]}')
            key = tuple(row[name] for name in ('policy', 'variant_type', 'genotype_class', 'axis', 'stratum'))
            if key in seen:
                raise ValueError(f'Duplicate donor retention row on {item["chromosome"]}: {key}')
            seen.add(key)
            strata[key[1:]][key[0]] = row
            for name in ('input_pass', 'retained', 'removed'):
                integer(row[name], name)
            if row['retained'] + row['removed'] != row['input_pass']:
                raise ValueError(f'Donor retention denominator differs: {key}')
            counts[key].update({name: row[name] for name in ('input_pass', 'retained', 'removed')})
        for key, policies in strata.items():
            if set(policies) != set(POLICIES) or len({r['input_pass'] for r in policies.values()}) != 1:
                raise ValueError(f'Incomplete or changing donor policy denominator: {key}')
            if policies['PASS']['removed'] or policies['PASS']['retained'] != policies['PASS']['input_pass']:
                raise ValueError('Baseline PASS unexpectedly removes donor records')
        baseline_total = sum(row['input_pass'] for row in item[field] if row['policy'] == 'PASS' and
                             (field == 'panel_rows' or (row['axis'] == 'overall' and row['stratum'] == 'all')))
        if baseline_total != item['source_counts'].get('PASS_records', 0):
            raise ValueError(f'Donor {field} does not cover all PASS source records on {item["chromosome"]}')
    rows = []
    first = inputs[0]
    for key in sorted(counts):
        row = dict(zip(('policy', 'variant_type', 'genotype_class', 'axis', 'stratum'), key))
        row.update(sample=first['sample'], species=first['species'], **counts[key])
        row['retention_fraction'] = divide(row['retained'], row['input_pass'])
        rows.append(row)
    return rows


def read_donors(paths):
    donors, sources = defaultdict(dict), []
    for source in paths:
        source = Path(source)
        path = source if source.is_file() else source / 'donor_metrics.json'
        item = load(path)
        if item.get('schema') != 'calibration_donor_v1' or item.get('status') != 'complete':
            raise ValueError(f'Incomplete donor calibration: {path}')
        sample, species, chrom = item['sample'], item['species'], item['chromosome']
        if SAMPLES.get(sample) != species:
            raise ValueError(f'Unexpected donor/species: {sample}/{species}')
        if chrom in donors[sample] or chrom not in item['autosomes']:
            raise ValueError(f'Duplicate or nonautosomal donor chromosome: {sample}/{chrom}')
        if set(item['policies']) != set(POLICIES):
            raise ValueError(f'Donor policies differ: {path}')
        feature_hash = hashlib.sha256(Path(feature_module.__file__).read_bytes()).hexdigest()
        if item.get('provenance', {}).get('features_sha256') != feature_hash or item['provenance'].get('policies') != POLICIES:
            raise ValueError(f'Donor feature definitions differ from this report: {path}')
        donors[sample][chrom] = item
        sources.append((path, item))
    if set(donors) != set(SAMPLES):
        raise ValueError('Complete H20961 and C8861 donor audits are both required')
    for sample, chromosomes in donors.items():
        expected = next(iter(chromosomes.values()))['autosomes']
        if len(expected) != len(set(expected)) or set(chromosomes) != set(expected):
            raise ValueError(f'Incomplete donor autosomes for {sample}: expected {expected}, observed {list(chromosomes)}')
        if any(item['autosomes'] != expected for item in chromosomes.values()):
            raise ValueError(f'Donor reference autosome lists differ: {sample}')
        if len(expected) != (22 if SAMPLES[sample] == 'human' else 23):
            raise ValueError(f'Unexpected autosome count for {sample}')
        first = next(iter(chromosomes.values()))
        for key in ('reference', 'reference_manifest'):
            if any(item['provenance']['inputs'][key] != first['provenance']['inputs'][key] for item in chromosomes.values()):
                raise ValueError(f'Donor reference provenance differs across chromosomes: {sample}')
        if len({item['provenance']['script_sha256'] for item in chromosomes.values()}) != 1:
            raise ValueError(f'Donor audits mix script versions: {sample}')
    return donors, sources


def aggregate_phase(items):
    counts = defaultdict(Counter)
    for item in items:
        rows = item['phase']['edge_rows']
        if len(rows) != len(POLICIES) or {r['policy'] for r in rows} != set(POLICIES):
            raise ValueError(f'Incomplete phase policies: {item["sample"]}/{item["chromosome"]}')
        if len({(r['baseline_edges'], r['baseline_discordant_edges']) for r in rows}) != 1:
            raise ValueError('Phase comparisons do not preserve the same baseline edges')
        for row in rows:
            for name in PHASE_COUNTS:
                integer(row[name], name)
            if not (row['retained_discordant_edges'] <= row['retained_edges'] <= row['baseline_edges'] and
                    row['baseline_discordant_edges'] <= row['baseline_edges'] and
                    row['retained_discordant_edges'] <= row['baseline_discordant_edges']):
                raise ValueError('Invalid phase edge counts')
            counts[row['policy']].update({name: row[name] for name in PHASE_COUNTS})
    return [dict(sample=items[0]['sample'], species=items[0]['species'], policy=policy,
                 **counts[policy], retained_fraction=divide(counts[policy]['retained_edges'], counts[policy]['baseline_edges']),
                 discordant_fraction=divide(counts[policy]['retained_discordant_edges'], counts[policy]['retained_edges']))
            for policy in POLICIES]


def summed_retention(rows, policy, kind, *, heterozygous=False):
    selected = [r for r in rows if r['policy'] == policy and r['axis'] == 'overall' and r['stratum'] == 'all'
                and (kind == 'ALL' or r['variant_type'] == kind)
                and (not heterozygous or r['genotype_class'] == 'diploid_het')]
    return Counter({name: sum(r[name] for r in selected) for name in ('input_pass', 'retained', 'removed')})


def pareto_status(metrics, group, policy, kind):
    current = metrics[(group, policy, kind)]
    dominators = []
    ties = []
    for other in POLICIES:
        if other == policy:
            continue
        row = metrics[(group, other, kind)]
        if row['query_fp'] == current['query_fp'] and row['truth_fn'] == current['truth_fn']:
            ties.append(other)
        elif row['query_fp'] <= current['query_fp'] and row['truth_fn'] <= current['truth_fn']:
            dominators.append(other)
    return ('dominated' if dominators else 'tied_nondominated' if ties else 'nondominated'), dominators, ties


def context_support(giab, retention):
    index = {}
    for row in giab['context_metrics']:
        if row['region_group'] == 'all_selected_autosomes' and row['policy'] == 'PASS' and row['side'] == 'query':
            key = (row['variant_type'], row['axis'], row['stratum'])
            if key in index:
                raise ValueError(f'Duplicate HG002 query context: {key}')
            index[key] = row
    grouped = defaultdict(Counter)
    for row in retention:
        if row['axis'] == 'overall':
            continue
        key = (row['sample'], row['species'], row['policy'], row['variant_type'], row['axis'], row['stratum'])
        grouped[key].update({name: row[name] for name in ('input_pass', 'retained', 'removed')})
    result = []
    for key, counts in sorted(grouped.items()):
        sample, species, policy, kind, axis, stratum = key
        evidence = index.get((kind, axis, stratum))
        denominator = evidence['denominator'] if evidence else 0
        support = 'unrepresented' if denominator == 0 else 'limited' if denominator < CONTEXT_SUPPORT_MINIMUM else 'represented'
        result.append(dict(sample=sample, species=species, policy=policy, variant_type=kind,
                           axis=axis, stratum=stratum, **counts,
                           hg002_assessed_pass_queries=denominator, hg002_query_false_positives=evidence['failures'] if evidence else 0,
                           hg002_query_precision=evidence['rate'] if evidence else None,
                           support=support, interpretation='HG002 context exposure only; not donor error probability'))
    return result


def proposal_rows(metrics, retention, phase):
    result = []
    phase_index = {(r['sample'], r['policy']): r for r in phase}
    for sample, species in SAMPLES.items():
        sample_rows = [r for r in retention if r['sample'] == sample]
        for policy in POLICIES:
            for kind in ('ALL', 'SNV', 'INDEL'):
                base = metrics[('all_selected_autosomes', 'PASS', kind)]
                row = metrics[('all_selected_autosomes', policy, kind)]
                chr20_base = metrics[('chr20_22', 'PASS', kind)]
                chr20_row = metrics[('chr20_22', policy, kind)]
                donor, het = summed_retention(sample_rows, policy, kind), summed_retention(sample_rows, policy, kind, heterozygous=True)
                state, dominators, ties = pareto_status(metrics, 'all_selected_autosomes', policy, kind)
                edge = phase_index[(sample, policy)]
                result.append(dict(sample=sample, species=species, policy=policy, variant_type=kind,
                    donor_pass_calls=donor['input_pass'], donor_retained_calls=donor['retained'], donor_removed_calls=donor['removed'],
                    donor_pass_hets=het['input_pass'], donor_retained_hets=het['retained'], donor_removed_hets=het['removed'],
                    donor_het_retention=divide(het['retained'], het['input_pass']),
                    hg002_precision=row['precision'], hg002_recall=row['recall'],
                    hg002_query_false_positives_reduced=base['query_fp']-row['query_fp'],
                    hg002_additional_truth_false_negatives=row['truth_fn']-base['truth_fn'],
                    hg002_chr20_22_precision=chr20_row['precision'], hg002_chr20_22_recall=chr20_row['recall'],
                    hg002_chr20_22_query_false_positives_reduced=chr20_base['query_fp']-chr20_row['query_fp'],
                    hg002_chr20_22_additional_truth_false_negatives=chr20_row['truth_fn']-chr20_base['truth_fn'],
                    hg002_pareto_status=state, hg002_dominating_policies=','.join(dominators), hg002_tied_policies=','.join(ties),
                    phase_retained_edges=edge['retained_edges'], phase_retained_fraction=edge['retained_fraction'],
                    phase_retained_discordant_edges=edge['retained_discordant_edges'], phase_discordant_fraction=edge['discordant_fraction'],
                    diagnostic_only=bool(POLICIES[policy].get('diagnostic_only')), automatically_applied=False))
    return result


def action_findings(metrics, decisions, contexts):
    actions = []
    for cutoff in (20, 30):
        global_policy, targeted = f'PASS_GQ{cutoff}', f'PASS_INDEL_GQ{cutoff}'
        full_indel, only_indel = [metrics[('all_selected_autosomes', p, 'INDEL')] for p in (global_policy, targeted)]
        full_snv, only_snv = [metrics[('all_selected_autosomes', p, 'SNV')] for p in (global_policy, targeted)]
        same_indel = (full_indel['query_fp'], full_indel['truth_fn']) == (only_indel['query_fp'], only_indel['truth_fn'])
        actions.append({'question': f'Is an indel-only GQ{cutoff} filter preferable to filtering every variant?',
                        'targeted_policy': targeted, 'comparison_policy': global_policy,
                        'same_hg002_indel_fp_fn': same_indel,
                        'targeted_extra_snv_false_positives': only_snv['query_fp']-full_snv['query_fp'],
                        'targeted_snv_false_negatives_avoided': full_snv['truth_fn']-only_snv['truth_fn'],
                        'action': 'Compare the measured SNP error tradeoff against donor SNP/heterozygote retention; apply a targeted indel policy only if that tradeoff fits the analysis.'})
    ab_policy = 'PASS_HET_INDEL_GQ20_AB20_80'
    baseline = metrics[('all_selected_autosomes', 'PASS_INDEL_GQ20', 'INDEL')]
    ab = metrics[('all_selected_autosomes', ab_policy, 'INDEL')]
    actions.append({'question': 'Does an allele-balance restriction add value beyond indel GQ20?',
                    'policy': ab_policy, 'hg002_additional_fp_removed': baseline['query_fp']-ab['query_fp'],
                    'hg002_additional_fn': ab['truth_fn']-baseline['truth_fn'],
                    'action': 'Keep this diagnostic-only until its lost true calls and donor imbalance/missing-AD losses are reviewed; allelic imbalance can be biological.'})
    actions.append({'question': 'Which error mechanisms require a caller or mapping change?',
                    'action': 'Inspect the bounded HG002 FP/FN loci and error rates by repeat proxy, indel length and variant density, then inspect donor loci in those same contexts. Dense-region false negatives motivate candidate-generation checks; low mapping confidence motivates alignment review. These data locate follow-up tests and do not themselves prove a specific caller setting is faulty.'})
    actions.append({'question': 'Can the candidate policy be used across the full species panel?',
                    'action': 'Use donor_retention, donor_population, same-edge phase counts and context_support for each species; prioritize nondominated HG002 policies, preserve rare/private variants in the master callset, and review chimp policy transfer separately. No HG002 error rate is converted into chimp accuracy.'})
    return actions


def review_flags(donors, giab):
    flags = []
    for sample, chromosomes in donors.items():
        for chrom, item in chromosomes.items():
            phase = item['phase']
            if not item['source_counts'].get('PASS_records', 0):
                flags.append({'sample': sample, 'chromosome': chrom, 'finding': 'no_PASS_source_calls',
                              'action': 'No donor filter-retention evidence is available on this chromosome; inspect calling and callable coverage.'})
            if phase['status'] != 'complete':
                flags.append({'sample': sample, 'chromosome': chrom, 'finding': 'incomplete_phase_evidence',
                              'detail': phase['status'], 'action': 'Resolve missing or ambiguous phase records before interpreting this chromosome as complete.'})
            baseline = next(r for r in phase['edge_rows'] if r['policy'] == 'PASS')
            if baseline['baseline_edges'] == 0:
                flags.append({'sample': sample, 'chromosome': chrom, 'finding': 'no_phase_comparison_edges',
                              'action': 'No read/population phase consistency estimate is available on this chromosome.'})
            long_blocks = phase['read_blocks_summary'].get('blocks_over_1Mb', 0)
            if long_blocks:
                flags.append({'sample': sample, 'chromosome': chrom, 'finding': 'read_phase_blocks_over_1Mb', 'count': long_blocks,
                              'action': 'Inspect physical linking evidence; span alone neither proves accuracy nor establishes an error.'})
    for chrom, item in giab.get('chromosome_results', {}).items():
        count = item.get('input_eligibility', {}).get('query_PASS', {}).get('counts', {}).get('potentially_unsupported_overlapping_bed', 0)
        if count:
            flags.append({'sample': 'HG002', 'chromosome': chrom, 'finding': 'potentially_unsupported_query_records', 'count': count,
                          'action': 'Review the comparator eligibility/log records; these sites are not established as correct by assessed-query precision.'})
    return flags


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--giab-report', required=True, type=Path)
    parser.add_argument('--donor-inputs', nargs='+', required=True, type=Path)
    parser.add_argument('--output', required=True, type=Path)
    parser.add_argument('--quality-summary', type=Path)
    args = parser.parse_args(argv)
    try:
        giab, metrics, giab_path = read_giab(args.giab_report)
        donors, sources = read_donors(args.donor_inputs)
        retention, population, phase, panel_sources, phase_integrity = [], [], [], {}, {}
        for sample, chromosome_items in donors.items():
            items = list(chromosome_items.values())
            retention += aggregate_rows(items, 'retention_rows')
            population += aggregate_rows(items, 'panel_rows')
            phase += aggregate_phase(items)
            panel_sources[sample] = {chrom: item['panel_summary'] for chrom, item in chromosome_items.items()}
            phase_integrity[sample] = {chrom: {'status': item['phase']['status'], 'counts': item['phase']['counts'],
                                               'read_blocks_summary': item['phase']['read_blocks_summary']}
                                       for chrom, item in chromosome_items.items()}
        decisions = proposal_rows(metrics, retention, phase)
        contexts = context_support(giab, retention)
        actions = action_findings(metrics, decisions, contexts)
        flags = review_flags(donors, giab)
        output = args.output.resolve()
        input_paths = [required(giab_path), *[required(path) for path, _ in sources]]
        if args.quality_summary:
            input_paths.append(required(args.quality_summary))
        if any(path == output or output in path.parents for path in input_paths):
            raise ValueError('Report output must not contain its input files')
        output.mkdir(parents=True, exist_ok=True)
        marker = output / 'ownership.json'
        identity = {'schema': SCHEMA, 'inputs': [file_identity(path) for path in input_paths]}
        if marker.exists() and load(marker) != identity:
            raise ValueError('Existing report output belongs to different inputs')
        if not marker.exists() and any(output.iterdir()):
            raise ValueError('Refusing an existing nonempty unowned report directory')
        atomic_json(marker, identity)
        write_tsv(output / 'donor_retention.tsv', retention, RETENTION_FIELDS)
        write_tsv(output / 'donor_population.tsv', population, RETENTION_FIELDS)
        write_tsv(output / 'donor_phase_edges.tsv', phase,
                  ('sample', 'species', 'policy', *PHASE_COUNTS, 'retained_fraction', 'discordant_fraction'))
        write_tsv(output / 'decision_table.tsv', decisions, list(decisions[0]))
        context_fields = ('sample', 'species', 'policy', 'variant_type', 'axis', 'stratum', 'input_pass', 'retained', 'removed',
                          'hg002_assessed_pass_queries', 'hg002_query_false_positives', 'hg002_query_precision', 'support', 'interpretation')
        write_tsv(output / 'context_support.tsv', contexts, context_fields)
        examples = output / 'examples'
        examples.mkdir(exist_ok=True)
        for number, (path, item) in enumerate(sources):
            candidate = path.parent / 'examples.tsv'
            if candidate.is_file():
                shutil.copyfile(candidate, examples / f'{item["sample"]}_{number:03d}.tsv')
        if giab.get('error_examples'):
            atomic_json(examples / 'HG002_error_examples.json', giab['error_examples'])
        qc = {'status': 'not_supplied'}
        if args.quality_summary:
            quality = load(args.quality_summary)
            if set(SAMPLES) - set(quality.get('samples', {})):
                raise ValueError('Existing quality summary lacks one of the two donor samples')
            shutil.copyfile(args.quality_summary, output / 'existing_quality_summary.json')
            qc = {'status': 'retained_for_context', 'source': file_identity(args.quality_summary),
                  'interpretation': 'Existing identity, contamination and mapping QC remain part of the review; this report does not impose new acceptance thresholds.'}
        proposal = {'schema': SCHEMA, 'status': 'candidates_for_review', 'automatically_applied': False,
                    'selected_policy': {'human': None, 'chimp': None}, 'baseline_policy': 'PASS',
                    'hg002_evaluation_scope': giab['evaluation_scope'],
                    'candidate_definitions': POLICIES, 'decisions': decisions, 'actions': actions, 'review_flags': flags,
                    'master_callset_policy': 'Keep complete native calls/gVCFs unchanged. Adopt any selected confidence tier as a separate downstream mask/subset; low-confidence/no-call is never converted into reference for HAL projection or haplotype construction.'}
        atomic_json(output / 'candidate_policies.json', proposal)
        summary = {'schema': SCHEMA, 'status': 'complete', 'donors': {s: {'species': SAMPLES[s], 'chromosomes': list(rows)} for s, rows in donors.items()},
                   'giab_source': file_identity(giab_path), 'candidate_definitions': POLICIES,
                   'hg002_evaluation_scope': giab['evaluation_scope'],
                   'decisions': decisions, 'actions': actions, 'review_flags': flags, 'phase': phase, 'phase_integrity': phase_integrity, 'panel_sources': panel_sources,
                   'quality_context': qc, 'feature_definitions': FEATURE_DEFINITIONS,
                   'context_support_definition': 'The number of assessed PASS HG002 query records in the same one-dimensional type/context stratum. Zero=unrepresented; 1–99=limited; >=100=represented. This visibility threshold is not a confidence or acceptance threshold. Axes overlap and cannot be summed across axes. Donor error rates are not estimated.',
                   'limitations': ['GIAB v5.0q is a draft small-variant benchmark; review representative discordant loci before changing the caller.',
                                   giab.get('training_note', ''),
                                   'HG002 nominal35x PCR-free reads do not reproduce all donor library/depth/ancestry properties; context distributions expose differences but do not remove them.',
                                   'Human global and western-chimp panels differ in size and ascertainment. Released-panel absence is not evidence that a donor variant is false; SNP-panel comparisons do not evaluate donor indels.',
                                   'Read/population phase adjacency disagreements are internal consistency evidence, not independently measured switch error. Filtering can remove useful phase/ASE markers.',
                                   'HG002 policy comparisons use a shared evaluation BED after excluding the union of RTG complexity-skipped intervals across policies. Excluded sequence is unevaluated, not counted as correct or used to rank policies. Original RTG summaries and exclusion audits are retained.',
                                   'Human truth accuracy is measured only within the resulting common evaluable benchmark scope. Neither excluded/unbenchmarked sequence nor chimp accuracy is established by an HG002 result.'],
                   'master_callset_policy': proposal['master_callset_policy']}
        lines = ['# Variant calibration for H20961 and C8861', '',
                 'The report joins measured HG002 truth errors to the actual filtering and phase-marker costs in both donors; no source VCF or genotype is changed.', '',
                 f'All HG002 policies are compared on the same verified evaluation scope: {giab["evaluation_scope"]["common_benchmark_bases"]:,} of {giab["evaluation_scope"]["original_benchmark_bases"]:,} benchmark bases remain after {giab["evaluation_scope"]["excluded_benchmark_bases"]:,} bases are excluded because RTG could not evaluate one or more policies there. Excluded regions remain unevaluated; these metrics do not establish their accuracy. Original RTG results, the shared BED, and exclusion audits are retained in the HG002 report.', '',
                 '| Donor | Policy | HG002 indel FP removed | HG002 indel FN added | Donor indel hets retained | Donor phase edges retained | HG002 indel candidate |',
                 '|---|---|---:|---:|---:|---:|---|']
        for row in decisions:
            if row['variant_type'] == 'INDEL':
                lines.append(f'| {row["sample"]} | {row["policy"]} | {row["hg002_query_false_positives_reduced"]:,} | {row["hg002_additional_truth_false_negatives"]:,} | {percentage(row["donor_het_retention"])} | {percentage(row["phase_retained_fraction"])} | {row["hg002_pareto_status"]} |')
        lines += ['', '**How to use the result**', '',
                  '1. Use `decision_table.tsv` to compare FP removal against additional missed true variants, separately for SNPs and indels; a nondominated policy is a candidate, not an automatic winner.',
                  '2. Check each donor’s heterozygote losses, native-panel AC/AN strata and phase-edge losses in `donor_retention.tsv`, `donor_population.tsv` and `donor_phase_edges.tsv`. An allele absent from a small chimp SNP panel remains a possible real/private allele.',
                  '3. Use `context_support.tsv` and the HG002 context error tables to locate high-depth, indel-length, repeat-proxy or dense-variant contexts needing targeted review; examine the bounded loci in `examples/` before changing calling or alignment parameters.',
                  '4. Record a separately reviewed policy for each species in a downstream configuration; the proposed definitions are in `candidate_policies.json`. Keep the full native callsets/gVCFs and carry confidence/no-call status into both ancestral projections.', '',
                  'The same baseline read/population phase edges are used for every filter: a lower disagreement fraction must be interpreted with its retained-edge denominator. These are internal phase checks, not phase truth.', '',
                  'Context support is descriptive: `<100` assessed HG002 queries marks a limited stratum for review, not a pass/fail threshold. Human error rates are never multiplied by chimp counts to invent chimp accuracy.', '',
                  'GIAB v5.0q is draft; HG002 also overlaps DeepVariant training. Nominal35x PCR-free HG002 does not match every property of the donor libraries. `chr20_22` is reported separately in the HG002 output without claiming complete model independence.', '',
                  '**Next action from the tables**', '']
        for action in actions:
            lines.append('- ' + action['question'] + ' ' + action['action'])
        if flags:
            lines += ['', f'**Additional evidence checks:** {len(flags)} chromosome-level findings require review; details and actions are in `summary.json` → `review_flags`.']
        lines += ['', 'Detailed machine-readable evidence: `summary.json`; policy proposals: `candidate_policies.json`; prior identity/contamination evidence, when supplied: `existing_quality_summary.json`.', '',
                  'Methods: [GA4GH small-variant benchmarking](https://pmc.ncbi.nlm.nih.gov/articles/PMC6699627/), '
                  '[DeepVariant FAQ](https://github.com/google/deepvariant/blob/r1.10/docs/FAQ.md), '
                  '[GIAB v5.0q instructions](https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/AshkenazimTrio/HG002_NA24385_son/v5.0q/NIST_HG002_v5.0q_variant-benchmarksets_README.md).', '']
        (output / 'summary.md').write_text('\n'.join(lines))
        atomic_json(output / 'summary.json', summary)
        print(f'Calibration report: {output / "summary.md"}')
        print('Candidate policies are reviewable proposals; donor callsets remain unchanged.')
        return 0
    except (OSError, ValueError, KeyError, TypeError, json.JSONDecodeError) as error:
        print(f'Calibration report stopped: {error}', file=sys.stderr)
        return 1


if __name__ == '__main__':
    raise SystemExit(main())
