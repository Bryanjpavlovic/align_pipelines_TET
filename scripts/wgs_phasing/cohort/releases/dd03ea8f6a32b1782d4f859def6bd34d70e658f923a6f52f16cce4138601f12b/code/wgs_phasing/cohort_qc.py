#!/usr/bin/env python3
"""Coverage, lane identity, broad ancestry and contamination QC on one marked BAM.

This worker never installs software, remaps reads, chooses a population subset,
or rejects a sample on an arbitrary biological threshold. Missing resources or
failed executables are errors; a scientifically uninformative estimate is
reported as such. The input BAM retains its original SM and library tags.
"""
import argparse
import csv
import gzip
import json
import math
import os
from pathlib import Path
import re
import shlex
import subprocess
import sys


EXCLUDE_FLAGS = 3844  # unmapped, secondary, QC-failed, duplicate, supplementary
THRESHOLDS = (1, 10, 20)


def require_file(path):
    path = Path(path)
    if not path.is_file() or path.stat().st_size == 0:
        raise ValueError(f'Required file is absent or empty: {path}')
    return path


def run(command, log, output=None):
    """No shell interpolation; retain tool diagnostics in a single readable log."""
    command = [str(x) for x in command]
    with Path(log).open('a') as err:
        err.write('\n$ ' + shlex.join(command) + '\n')
        err.flush()
        if output is None:
            subprocess.run(command, stdout=err, stderr=err, check=True)
        else:
            with Path(output).open('w') as out:
                subprocess.run(command, stdout=out, stderr=err, check=True)


def table(path):
    """TSV tables emitted by the pinned tools use one optional leading #."""
    with Path(path).open() as handle:
        lines = (line for line in handle if line.strip())
        header = next(lines, '').lstrip('#').rstrip('\n').split('\t')
        return list(csv.DictReader(lines, fieldnames=header, delimiter='\t'))


def number(value):
    try:
        value = float(value)
        return value if math.isfinite(value) else None
    except (TypeError, ValueError):
        return None


def write_json(path, value):
    Path(path).write_text(json.dumps(value, indent=2, allow_nan=False) + '\n')


def reference_lengths(fai):
    lengths = {}
    for line in require_file(fai).read_text().splitlines():
        name, length, *_ = line.split('\t')
        if name in lengths or int(length) <= 0:
            raise ValueError(f'Invalid FASTA index entry: {line}')
        lengths[name] = int(length)
    return lengths


def load_reference_manifest(path, reference):
    """Reference roles are explicit, never inferred from human chromosome names."""
    data = json.loads(require_file(path).read_text())
    lengths = reference_lengths(str(reference) + '.fai')
    if data.get('lengths') != lengths:
        raise ValueError('Reference manifest lengths differ from the selected FASTA index')
    autosomes = data.get('autosomes')
    if (not isinstance(autosomes, list) or not autosomes
            or len(autosomes) != len(set(autosomes))
            or any(contig not in lengths for contig in autosomes)):
        raise ValueError('Reference manifest requires unique, present autosomes')
    if not isinstance(data.get('species'), str) or not data['species']:
        raise ValueError('Reference manifest requires species')
    roles = [data.get(key) for key in ('x_contig', 'y_contig', 'mt_contig')]
    present = [contig for contig in roles if contig is not None]
    if (len(set(present)) != len(present) or any(c not in lengths for c in present)
            or set(present) & set(autosomes)):
        raise ValueError('Sex/mitochondrial contig roles are missing, duplicated or overlap autosomes')
    return data


def coverage(args, prefix, log):
    lengths = reference_lengths(str(args.reference) + '.fai')
    bed = Path(str(prefix) + '.contigs.bed')
    bed.write_text(''.join(f'{c}\t0\t{n}\t{c}\n' for c, n in lengths.items()))
    out = str(prefix) + '.depth'
    os.environ['MOSDEPTH_PRECISION'] = '8'
    # Normal mode retains CIGAR handling and overlapping-mate correction.
    # Threads here are BAM decompression workers in addition to the main thread.
    run([args.mosdepth, '--no-per-base', '--threads', max(0, args.threads - 1),
         '--flag', EXCLUDE_FLAGS, '--mapq', args.mapq, '--by', bed,
         '--thresholds', ','.join(map(str, THRESHOLDS)), out, args.bam], log)
    sums = {row['chrom']: row for row in table(out + '.mosdepth.summary.txt')}
    regions = {}
    with gzip.open(require_file(out + '.thresholds.bed.gz'), 'rt') as handle:
        for row in csv.DictReader(handle, delimiter='\t'):
            contig = row.get('#chrom', row.get('chrom'))
            if contig not in lengths or int(row['start']) != 0 or int(row['end']) != lengths[contig]:
                raise ValueError(f'Unexpected whole-contig mosdepth interval: {row}')
            if contig in regions:
                raise ValueError(f'Duplicate whole-contig mosdepth interval: {contig}')
            # mosdepth omits entirely empty contigs from its summary, while the
            # supplied BED still receives explicit zero threshold counts.
            source = sums.get(contig)
            if source is None:
                if any(int(row[f'{x}X']) != 0 for x in THRESHOLDS):
                    raise ValueError(f'Nonzero coverage has no mosdepth summary: {contig}')
                source = {'length': str(lengths[contig]), 'bases': '0'}
            if int(source['length']) != lengths[contig]:
                raise ValueError(f'Coverage and reference lengths differ for {contig}')
            counts = {str(x): int(row[f'{x}X']) for x in THRESHOLDS}
            if not (lengths[contig] >= counts['1'] >= counts['10'] >= counts['20'] >= 0):
                raise ValueError(f'Invalid coverage threshold counts: {row}')
            regions[contig] = {'region': contig, 'length': lengths[contig],
                               'depth_sum': int(source['bases']), 'bases_at_least': counts}
    if set(regions) != set(lengths):
        raise ValueError('mosdepth did not report every reference contig')

    def aggregate(name, selected):
        rows = [regions[c] for c in selected]
        if not rows:
            return None
        return {'region': name, 'length': sum(r['length'] for r in rows),
                'depth_sum': sum(r['depth_sum'] for r in rows),
                'bases_at_least': {str(x): sum(r['bases_at_least'][str(x)] for r in rows)
                                   for x in THRESHOLDS}}

    autosomes = args.reference_metadata['autosomes']
    rows = list(regions.values()) + [aggregate('ALL_REFERENCE', lengths)]
    auto = aggregate('AUTOSOMES', autosomes)
    if auto:
        rows.append(auto)
    for row in rows:
        row['mean_depth'] = row['depth_sum'] / row['length']
        row['fraction_at_least'] = {str(x): row['bases_at_least'][str(x)] / row['length']
                                    for x in THRESHOLDS}
    output_tsv = str(prefix) + '.coverage.tsv'
    with Path(output_tsv).open('w') as handle:
        writer = csv.writer(handle, delimiter='\t', lineterminator='\n')
        writer.writerow(['region', 'reference_bases', 'aligned_base_depth_sum', 'mean_depth',
                         'bases_ge_1x', 'fraction_ge_1x', 'bases_ge_10x', 'fraction_ge_10x',
                         'bases_ge_20x', 'fraction_ge_20x'])
        for row in rows:
            writer.writerow([row['region'], row['length'], row['depth_sum'],
                             f"{row['mean_depth']:.6f}"] +
                            [item for x in THRESHOLDS for item in
                             [row['bases_at_least'][str(x)], f"{row['fraction_at_least'][str(x)]:.8f}"]])
    ratios = {}
    if auto and auto['mean_depth'] > 0:
        for contig in (args.reference_metadata.get(key) for key in
                       ('x_contig', 'y_contig', 'mt_contig')):
            if contig in regions:
                ratios[contig] = regions[contig]['mean_depth'] / auto['mean_depth']
    # mosdepth's raw "total" can omit empty contigs. Reweight per-contig
    # cumulative distributions against the complete FAI denominator instead.
    weighted = {'ALL_REFERENCE': {0: float(sum(lengths.values()))},
                'AUTOSOMES': {0: float(sum(lengths[c] for c in autosomes))}}
    with require_file(out + '.mosdepth.global.dist.txt').open() as handle:
        for line in handle:
            contig, depth, fraction = line.rstrip().split('\t')
            if contig not in lengths or int(depth) == 0:
                continue
            for group in ('ALL_REFERENCE', 'AUTOSOMES'):
                if group == 'AUTOSOMES' and contig not in autosomes:
                    continue
                count = float(fraction) * lengths[contig]
                weighted[group][int(depth)] = weighted[group].get(int(depth), 0) + count
    distribution = str(prefix) + '.coverage_distribution.tsv'
    with Path(distribution).open('w') as handle:
        handle.write('region\tdepth\tfraction_ge_depth\treference_bases\n')
        for group, values in weighted.items():
            denominator = values[0]
            if denominator:
                for depth in sorted(values, reverse=True):
                    handle.write(f'{group}\t{depth}\t{values[depth] / denominator:.8f}\t{int(denominator)}\n')
    return {'status': 'measured', 'minimum_mapping_quality': args.mapq,
            'excluded_sam_flags': EXCLUDE_FLAGS, 'overlapping_mates_counted_once': True,
            'base_quality_filtered': False,
            'denominator': 'All FASTA positions, including N/masked positions; not an accessible-genome BED.',
            'contig_to_autosomal_mean_ratios': ratios, 'rows': rows,
            'table': output_tsv, 'global_depth_distribution': distribution,
            'distribution_precision': 'Weighted from mosdepth per-contig cumulative fractions rounded to 8 decimals; threshold-table base counts are exact.',
            'raw_mosdepth_distribution': out + '.mosdepth.global.dist.txt'}


def read_groups(args, prefix, log):
    header = str(prefix) + '.bam_header.sam'
    run([args.samtools, 'view', '-H', args.bam], log, header)
    groups, sequences = {}, {}
    for line in Path(header).read_text().splitlines():
        if line.startswith('@SQ\t'):
            tags = dict(field.split(':', 1) for field in line.split('\t')[1:])
            if not tags.get('SN') or tags['SN'] in sequences:
                raise ValueError(f'Missing or duplicate BAM sequence dictionary name: {line}')
            sequences[tags['SN']] = int(tags['LN'])
        if line.startswith('@RG\t'):
            tags = dict(field.split(':', 1) for field in line.split('\t')[1:])
            if 'ID' not in tags or 'SM' not in tags:
                raise ValueError(f'BAM read group requires ID and SM: {line}')
            if tags['ID'] in groups:
                raise ValueError(f'Duplicate BAM read-group ID: {tags["ID"]}')
            groups[tags['ID']] = tags
    if sequences != args.reference_metadata['lengths']:
        raise ValueError('BAM sequence dictionary differs from the selected reference manifest')
    samples = {g['SM'] for g in groups.values()}
    if samples != {args.sample}:
        raise ValueError(f'Expected BAM SM={args.sample}; observed {sorted(samples)}')
    selected = []
    for i, entry in enumerate(args.lane_rg or groups):
        label, rg = entry.split('=', 1) if args.lane_rg else (entry, entry)
        if rg not in groups:
            raise ValueError(f'Requested lane read group absent from BAM: {rg}')
        if not re.fullmatch(r'[A-Za-z0-9_.-]+', label) or label == 'combined':
            raise ValueError(f'Lane label must be a safe unique name other than combined: {label}')
        selected.append({'label': label, 'rg': rg, 'sample_name': label + '__' + args.sample,
                         'directory': f'lane_{i + 1:02d}'})
    if len({r['rg'] for r in selected}) != len(selected) or len({r['label'] for r in selected}) != len(selected):
        raise ValueError('Lane labels and read groups must each be unique')
    if {r['rg'] for r in selected} != set(groups):
        raise ValueError('Lane identity must include every read group in the BAM')
    return selected, groups


def marker_bed(args, prefix, log):
    bed = str(prefix) + '.markers.bed'
    run([args.bcftools, 'query', '-f', '%CHROM\t%POS0\t%POS\n', args.somalier_sites], log, bed)
    require_file(bed)
    return bed


def extract_fingerprint(args, bam, directory, sample_prefix, log):
    directory.mkdir(parents=True, exist_ok=True)
    # --sample-prefix changes the stored name, not the output filename in 0.3.7.
    run([args.somalier, 'extract', '-s', args.somalier_sites, '-f', args.reference,
         '--sample-prefix', sample_prefix, '-d', directory, bam], log)
    return require_file(directory / (args.sample + '.somalier'))


def fingerprints(args, prefix, log):
    lanes = args.selected_lanes
    bed = marker_bed(args, prefix, log)
    directory = Path(str(prefix) + '.fingerprints')
    directory.mkdir(parents=True, exist_ok=True)
    markers = directory / 'combined.markers.bam'
    # One indexed regional scan of the large BAM; the remaining scans are tiny.
    run([args.samtools, 'view', '-@', max(0, args.threads - 1), '-M', '-L', bed,
         '-q', args.mapq, '-F', EXCLUDE_FLAGS, '-b', '-o', markers, args.bam], log)
    run([args.samtools, 'index', '-@', max(0, args.threads - 1), markers], log)
    combined = extract_fingerprint(args, markers, directory / 'combined', 'combined__', log)
    sketches = []
    for lane in lanes:
        lane_dir = directory / lane['directory']
        lane_dir.mkdir(parents=True, exist_ok=True)
        bam = lane_dir / 'markers.bam'
        # -d RG:VALUE requires the tag and its exact value; -r can also include
        # reads without an RG tag in some samtools versions.
        run([args.samtools, 'view', '-b', '-d', 'RG:' + lane['rg'], '-o', bam, markers], log)
        run([args.samtools, 'index', bam], log)
        sketches.append(extract_fingerprint(args, bam, lane_dir, lane['label'] + '__', log))
        bam.unlink()
        Path(str(bam) + '.bai').unlink()
    markers.unlink()
    Path(str(markers) + '.bai').unlink()
    return lanes, combined, sketches


def identity(args, prefix, log, lanes, combined, sketches):
    names = [lane['sample_name'] for lane in lanes] + ['combined__' + args.sample]
    groups = str(prefix) + '.expected_same_sample.csv'
    Path(groups).write_text(','.join(names) + '\n')
    out = str(prefix) + '.identity'
    run([args.somalier, 'relate', '--sites', args.somalier_sites, '--min-depth', 7,
         '--groups', groups, '-o', out, *sketches, combined], log)
    pairs = table(require_file(out + '.pairs.tsv'))
    samples = table(require_file(out + '.samples.tsv'))
    expected = len(names) * (len(names) - 1) // 2
    if len(pairs) != expected or {r['sample_id'] for r in samples} != set(names):
        raise ValueError('Somalier identity output is missing expected samples or pairwise comparisons')
    unavailable = [r for r in pairs if (number(r.get('n')) or 0) == 0 or number(r.get('relatedness')) is None]
    estimates = [number(r['relatedness']) for r in pairs
                 if number(r['relatedness']) is not None and (number(r.get('n')) or 0) > 0]
    counts = [int(number(r.get('n')) or 0) for r in pairs]
    return {'status': 'inconclusive_pairs_present' if unavailable else 'estimates_available',
            'expected_relationship': 'All lanes and the combined BAM represent the same individual; relatedness approximately 1.',
            'minimum_site_depth': 7, 'heterozygote_allele_balance_interval': [0.3, 0.7],
            'lanes': lanes, 'pairs': pairs, 'samples': samples,
            'pairs_without_estimate': len(unavailable),
            'minimum_relatedness': min(estimates) if estimates else None,
            'maximum_relatedness': max(estimates) if estimates else None,
            'minimum_joint_callable_markers': min(counts) if counts else None,
            'maximum_joint_callable_markers': max(counts) if counts else None,
            'interpretation': 'Review relatedness together with joint callable marker count n. Lane depth is lower than combined depth; lack of usable loci is inconclusive, not proof of a sample mismatch. This check does not establish external donor identity.',
            'pairs_table': out + '.pairs.tsv', 'samples_table': out + '.samples.tsv',
            'html': out + '.html'}


def ancestry(args, prefix, log, combined, identity_result):
    references = sorted(Path(args.somalier_reference_dir).glob('*.somalier'))
    if not references:
        raise ValueError(f'No ancestry reference sketches in {args.somalier_reference_dir}')
    out = str(prefix) + '.ancestry'
    query_name = 'combined__' + args.sample
    sample_row = next(r for r in identity_result['samples'] if r['sample_id'] == query_name)
    called = sum(int(number(sample_row.get(k)) or 0) for k in ('n_hom_ref', 'n_het', 'n_hom_alt'))
    result = {'callable_markers_at_depth_7': called,
            'reference_sample_count': len(references),
            'ancestry_minimum_site_depth': 5,
            'panel_selection': 'All 2504 global reference individuals remain the phasing default; this estimate does not select an ancestry subset.',
            'interpretation': 'Broad reference-label classification and PCA, not a measured admixture fraction or a substitute for documented ancestry. Class probabilities are model scores. Custom CHM13 reference sketches use the exact same marker sites as the query.',
            'log': out + '.log'}
    Path(result['log']).write_text('')
    with Path(log).open('a') as handle:
        handle.write(f'\nSomalier ancestry diagnostics: {result["log"]}\n')
    try:
        run([args.somalier, 'ancestry', '--labels', args.ancestry_labels, '--n-pcs', 5,
             '-o', out, *references, '++', combined], result['log'])
    except subprocess.CalledProcessError:
        match = re.search(r'subset from \d+ to (\d+) high call-rate sites',
                          Path(result['log']).read_text())
        # Five PCs cannot be estimated from fewer than five selected markers.
        # Somalier 0.3.7 aborts with a tensor/PCA error in this specific case.
        # Preserve this measured low-information outcome, not an invented label.
        if match and int(match[1]) < 5:
            result.update(status='inconclusive_insufficient_markers_for_five_pcs',
                          query={}, ancestry_selected_markers=int(match[1]),
                          table=None, html=None)
            return result
        raise
    path = require_file(out + '.somalier-ancestry.tsv')
    rows = [r for r in table(path) if r.get('sample_id') == query_name]
    if len(rows) != 1:
        raise ValueError('Somalier ancestry did not return exactly one query result')
    match = re.search(r'subset from \d+ to (\d+) high call-rate sites',
                      Path(result['log']).read_text())
    result.update(status='estimate_available', query=rows[0],
                  ancestry_selected_markers=int(match[1]) if match else None,
                  table=str(path), html=out + '.somalier-ancestry.html')
    return result


def contamination(args, prefix, log):
    for extension in ('.UD', '.mu', '.bed'):
        require_file(str(args.verifybamid_svd_prefix) + extension)
    out = str(prefix) + '.contamination'
    result = {'num_pcs': args.verifybamid_pcs, 'minimum_mapping_quality': args.mapq,
              'minimum_base_quality': 13, 'excluded_sam_flags': EXCLUDE_FLAGS,
              'interpretation': 'Ancestry-aware sequence-mixture estimate at the supplied CHM13 SNP markers; not an estimate of every possible library or biological mixture. No acceptance threshold is imposed.',
              'log': out + '.log'}
    Path(result['log']).write_text('')
    with Path(log).open('a') as handle:
        handle.write(f'\nverifyBamID2 diagnostics: {result["log"]}\n')
    # Default cross-ancestry model is retained; --WithinAncestry is not used.
    try:
        run([args.verifybamid2, '--SVDPrefix', args.verifybamid_svd_prefix,
             '--Reference', args.reference, '--BamFile', args.bam, '--Output', out,
             '--NumPC', args.verifybamid_pcs, '--NumThread', args.threads,
             '--min-MQ', args.mapq, '--min-BQ', 13, '--excl-flags', EXCLUDE_FLAGS], result['log'])
    except subprocess.CalledProcessError:
        if 'Insufficient Available markers' in Path(result['log']).read_text():
            # Upstream's marker sanity check cannot estimate this sample. Do
            # not bypass it with --DisableSanityCheck or invent a zero estimate.
            result.update(status='inconclusive_insufficient_markers', freemix_fraction=None,
                          freemix_percent=None, metrics={}, table=None, ancestry_coordinates=None)
            return result
        raise
    rows = table(require_file(out + '.selfSM'))
    if len(rows) != 1 or 'FREEMIX' not in rows[0]:
        raise ValueError('verifyBamID2 did not return one sample-level FREEMIX result')
    value = number(rows[0]['FREEMIX'])
    if value is not None and not 0 <= value <= 1:
        raise ValueError(f'verifyBamID2 returned an invalid FREEMIX: {value}')
    if rows[0].get('SEQ_ID') != args.sample:
        raise ValueError('verifyBamID2 returned a different sample identifier')
    result.update(status='estimate_available' if value is not None else 'inconclusive',
                  freemix_fraction=value, freemix_percent=100 * value if value is not None else None,
                  metrics=rows[0], table=out + '.selfSM',
                  ancestry_coordinates=str(require_file(out + '.Ancestry')))
    return result


def markdown(result):
    lines = [f"# {result['sample']} sample QC", '',
             'Coordinate duplicates were marked per physical library. No UMI consensus or molecular duplicate correction was used.', '',
             f"Execution: **{result['execution_status']}**. Successful execution is not a biological pass.", '']
    if 'coverage' in result:
        cov = result['coverage']
        special = {result.get('reference_roles', {}).get(k) for k in
                   ('x_contig', 'y_contig', 'mt_contig')}
        lines += ['## Coverage', '',
                  f"MAPQ ≥{cov['minimum_mapping_quality']}; duplicate, secondary, supplementary, QC-failed and unmapped reads excluded. Overlapping mates count once; no base-quality filter. Denominators include masked/N positions.", '',
                  '| Region | Mean depth | ≥10× | ≥20× |', '|---|---:|---:|---:|']
        for row in cov['rows']:
            if row['region'] in special | {'ALL_REFERENCE', 'AUTOSOMES'}:
                lines.append(f"| {row['region']} | {row['mean_depth']:.2f} | {row['fraction_at_least']['10']:.2%} | {row['fraction_at_least']['20']:.2%} |")
        lines += ['', f"Reported sex: {result.get('sex', 'unavailable')}. X/Y depth is a consistency check; it does not establish a normal karyotype.", '']
    for key, title in (('identity', 'Lane identity'), ('ancestry', 'Broad ancestry'),
                       ('contamination', 'Contamination')):
        if key not in result:
            continue
        data = result[key]
        lines += ['## ' + title, '', f"Status: **{data['status']}**.", '',
                  data.get('interpretation', ''), '']
        if key == 'identity' and data.get('pairs'):
            lines += ['| Pair | Relatedness | Joint callable loci | IBS0 |',
                      '|---|---:|---:|---:|']
            for row in data['pairs']:
                lines.append(f"| {row['sample_a']} / {row['sample_b']} | {row['relatedness']} | {row['n']} | {row['ibs0']} |")
            lines += ['']
        elif key == 'ancestry' and data.get('query'):
            lines += [f"Predicted reference label: **{data['query'].get('predicted_ancestry', 'unavailable')}**.",
                      data.get('panel_selection', ''), '']
        elif key == 'contamination' and data.get('freemix_percent') is not None:
            lines += [f"verifyBamID2 FREEMIX: **{data['freemix_percent']:.4f}%**.", '']
    if 'read_groups' in result:
        lines += ['## Read-group metadata', '',
                  'Read-group names and library labels verify input metadata, not genetic donor identity.', '',
                  '| Read group | Sample | Physical library | Platform unit |', '|---|---|---|---|']
        for rg, fields in result['read_groups'].items():
            lines.append(f"| {rg} | {fields.get('SM', '')} | {fields.get('LB', 'unreported')} | {fields.get('PU', 'unreported')} |")
        lines += ['']
    if 'error' in result:
        lines += ['## Execution error', '', result['error'], '']
    lines += ['The JSON and original tool tables retain all measured values; see the tool log for diagnostics.', '']
    return '\n'.join(lines)


def final_report(args):
    inputs = {}
    for key in ('qc', 'calling', 'mitochondria', 'phasing'):
        inputs[key] = json.loads(require_file(getattr(args, key)).read_text())
        sample = inputs[key].get('sample')
        if sample is not None and sample != args.sample:
            raise ValueError(f'{key} summary belongs to {sample}, expected {args.sample}')
        status = inputs[key].get('execution_status', inputs[key].get('status'))
        if status in ('running', 'failed', 'incomplete', 'error'):
            raise ValueError(f'{key} stage is not complete: {status}')
    haplotags = []
    for path in args.haplotag:
        data = json.loads(require_file(path).read_text())
        if data.get('sample') != args.sample:
            raise ValueError(f'Haplotag summary belongs to another sample: {path}')
        if data.get('execution_status', data.get('status')) in ('running', 'failed', 'incomplete', 'error'):
            raise ValueError(f'Haplotag stage is not complete: {path}')
        haplotags.append(data)
    phases = inputs['phasing']
    products = phases.get('products', {})
    chrom_metrics = phases.get('chromosome_metrics', [])
    count_keys = ('input_records', 'input_diploid_heterozygotes')
    counts = {key: sum(c['input_counts'][key] for c in chrom_metrics
                      if key in c.get('input_counts', {})) for key in count_keys}
    counts = {key: value if any(key in c.get('input_counts', {}) for c in chrom_metrics)
              else None for key, value in counts.items()}
    # All raw per-chromosome values remain available in the embedded phase report.
    # No genome-wide N50 is inferred by averaging chromosome N50 values.
    result = {'sample': args.sample, 'qc': inputs['qc'], 'calling': inputs['calling'],
              'mitochondria': inputs['mitochondria'], 'phasing': phases,
              'haplotag': haplotags,
              'source_metrics': {key: str(getattr(args, key)) for key in
                                 ('qc', 'calling', 'mitochondria', 'phasing')},
              'source_haplotag_metrics': [str(path) for path in args.haplotag],
              'phased_chromosome_input_counts': counts,
              'interpretation': 'Execution and completeness metrics are not accuracy against a truth set. Population phase has arbitrary haplotype labels; it does not establish maternal/paternal origin. Read/population disagreements are internal consistency measures, not independently measured switch error.'}
    lines = [f'# {args.sample} calling and phasing summary', '',
             result['interpretation'], '',
             '## Sample QC', '',
             f"Execution status: **{inputs['qc'].get('execution_status', 'not reported')}**.", '']
    cov = inputs['qc'].get('coverage', {})
    for row in cov.get('rows', []):
        if row['region'] == 'AUTOSOMES':
            lines += [f"Postduplicate autosomal mean depth: **{row['mean_depth']:.2f}×**; ≥10×: **{row['fraction_at_least']['10']:.2%}**; ≥20×: **{row['fraction_at_least']['20']:.2%}**. Denominator includes all reference positions; no base-quality filter.", '']
    for key in ('identity', 'ancestry', 'contamination'):
        data = inputs['qc'].get(key, {})
        lines += [f"{key.capitalize()}: **{data.get('status', 'not reported')}**.", '']
    identity_data = inputs['qc'].get('identity', {})
    low_relatedness = identity_data.get('minimum_relatedness')
    if low_relatedness is not None:
        lines += [f"Lane/combined pair relatedness range: **{low_relatedness:.3f}–{identity_data['maximum_relatedness']:.3f}**; joint callable marker counts: **{identity_data['minimum_joint_callable_markers']}–{identity_data['maximum_joint_callable_markers']}**. All pairs are expected to represent the same individual (relatedness near 1).", '']
    con = inputs['qc'].get('contamination', {}).get('freemix_percent')
    if con is not None:
        lines += [f'verifyBamID2 FREEMIX: **{con:.4f}%**.', '']
    anc = inputs['qc'].get('ancestry', {}).get('query', {}).get('predicted_ancestry')
    if anc is not None:
        lines += [f'Broad reference ancestry label: **{anc}**. The global 2504-sample panel remains the default.', '']
    if inputs['qc'].get('species') != 'human':
        lines += ['No qualified population QC panel is configured for this nonhuman sample; unavailable ancestry, contamination and genetic identity estimates are not passing results.', '']
    lines += ['## Nuclear calls and phase', '',
              str(inputs['calling'].get('filtering', 'Call filtering metadata not reported.')), '',
              'Population phasing: **' + str(phases.get('population_phasing', 'not reported')) + '**.', '',
              '| Product | Records | POPULATION | READ | UNPHASED |',
              '|---|---:|---:|---:|---:|']
    for key in ('phased', 'population', 'reads'):
        product = products.get(key, {})
        status = product.get('status_counts', {})
        lines.append(f"| {key} | {product.get('records', 'not reported')} | {status.get('POPULATION', 0) if status else 'not reported'} | {status.get('READ', 0) if status else 'not reported'} | {status.get('UNPHASED', 0) if status else 'not reported'} |")
    lines += ['', 'Other statuses (including homozygous, haploid, filtered, unsupported and missing genotypes) remain in the JSON and VCF. Unphased variants are retained. Counts here describe the reported products; they are not independent measures of accuracy.', '',
              '| Chromosome | Diploid heterozygotes | Population phased | Physical phased | Physical block N50 span (bp) | Discordant overlapping hets after block flip |',
              '|---|---:|---:|---:|---:|---:|']
    for chrom in chrom_metrics:
        comparison = chrom.get('population_read_comparison', {})
        lines.append('| ' + ' | '.join(str(x) for x in (
            chrom.get('chromosome', chrom.get('contig', 'not reported')),
            chrom.get('input_counts', {}).get('input_diploid_heterozygotes', 'not reported'),
            chrom.get('population', {}).get('phased_heterozygotes', 'not reported'),
            chrom.get('read', {}).get('phased_heterozygotes', 'not reported'),
            chrom.get('read', {}).get('block_span_N50_bp', 'not reported'),
            comparison.get('discordant_hets_after_optimal_block_flip', 'not reported'))) + ' |')
    if not chrom_metrics:
        lines += ['| Not reported | Not reported | Not reported | Not reported | Not reported | Not reported |']
    lines += ['', 'Physical-block span crosses intervals between variants and is not equivalent to confidently observed or completely phased sequence. A population chromosome phase set can contain statistical switches; no truth-based switch-error estimate is supplied by these internal metrics.', '',
              '## Read haplotags', '',
              f'{len(haplotags)} completed haplotag metric file(s) are embedded in the JSON. HP labels are local to chromosome and phase set; they are not parental labels. Excluded short-read evidence remains untagged in the complete BAM.', '',
              '## Mitochondria', '',
              f"Caller: {inputs['mitochondria'].get('caller', 'not reported')}; model: {inputs['mitochondria'].get('model', 'not reported')}.", '']
    limitations = inputs['mitochondria'].get('limitations', [])
    lines += [f'- {item}' for item in limitations] if limitations else ['Mitochondrial limitations were not reported by the calling worker.']
    lines += ['', 'Mitochondrial products are separate from nuclear diploid phasing. The JSON records original product paths and all available stage metrics.', '']
    args.output_prefix.parent.mkdir(parents=True, exist_ok=True)
    write_json(str(args.output_prefix) + '.summary.json', result)
    Path(str(args.output_prefix) + '.summary.md').write_text('\n'.join(lines))


def configure_human_assets(args):
    if args.assets is None:
        raise ValueError('Human QC requires --assets with native CHM13 markers, labels and SVD resources')
    assets = args.assets.resolve()
    args.somalier_sites = require_file(assets / 'sites.vcf.gz')
    args.somalier_reference_dir = assets / 'somalier'
    args.ancestry_labels = require_file(assets / 'labels.tsv')
    args.verifybamid_svd_prefix = assets / 'verifybamid2/panel'
    for extension in ('.UD', '.mu', '.bed'):
        require_file(str(args.verifybamid_svd_prefix) + extension)
    if not args.somalier_reference_dir.is_dir():
        raise ValueError(f'Missing Somalier reference directory: {args.somalier_reference_dir}')


def unavailable_species_checks(species):
    reason = ('No qualified native ' + species + ' population QC marker/reference resources are configured. '
              'Human markers and models are not applied to this sample.')
    return {
        'identity': {'status': 'unavailable_no_species_markers', 'pairs': [],
                     'interpretation': reason + ' Read-group metadata are checked separately; genetic lane/donor identity remains unverified.'},
        'ancestry': {'status': 'unavailable_no_species_reference', 'query': {},
                     'interpretation': reason},
        'contamination': {'status': 'unavailable_no_species_reference',
                          'freemix_fraction': None, 'freemix_percent': None,
                          'interpretation': reason + ' Unavailable does not mean zero contamination.'}}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest='command', required=True)
    worker = commands.add_parser('run', help='Measure coverage/read-group QC; add population-based human checks where qualified')
    worker.add_argument('--bam', type=Path, required=True)
    worker.add_argument('--reference', type=Path, required=True)
    worker.add_argument('--reference-manifest', type=Path, required=True)
    worker.add_argument('--assets', type=Path, help='Human-only native CHM13 QC resources')
    worker.add_argument('--output-prefix', type=Path, required=True)
    worker.add_argument('--sample', required=True)
    worker.add_argument('--sex', choices=('male', 'female'), required=True)
    worker.add_argument('--lane-rg', action='append', help='LABEL=RGID; default: all BAM read groups')
    worker.add_argument('--threads', type=int, default=8)
    worker.add_argument('--mapq', type=int, default=20)
    worker.add_argument('--verifybamid-pcs', type=int, default=4)
    worker.add_argument('--samtools', default='samtools')
    worker.add_argument('--bcftools', default='bcftools')
    worker.add_argument('--mosdepth', default='mosdepth')
    worker.add_argument('--somalier', default='somalier')
    worker.add_argument('--verifybamid2', default='VerifyBamID')
    report = commands.add_parser('summary', aliases=['report'], help='Combine stage summaries and haplotag metrics')
    for key in ('qc', 'calling', 'mitochondria', 'phasing', 'output-prefix'):
        report.add_argument('--' + key, type=Path, required=True)
    report.add_argument('--haplotag', type=Path, nargs='+', required=True)
    report.add_argument('--sample', required=True)
    args = parser.parse_args()
    if not re.fullmatch(r'[A-Za-z0-9_.-]+', args.sample):
        parser.error('sample must contain letters, numbers, underscores, dots or hyphens')
    if args.command in ('summary', 'report'):
        return final_report(args)
    if args.threads < 1 or args.mapq < 0 or args.verifybamid_pcs < 1:
        parser.error('threads/PCs must be positive and MAPQ must be nonnegative')
    prefix = args.output_prefix.absolute()
    prefix.parent.mkdir(parents=True, exist_ok=True)
    temporary = prefix.parent / (prefix.name + '.tmp')
    temporary.mkdir(exist_ok=True)
    for key in ('TMPDIR', 'TMP', 'TEMP'):
        os.environ[key] = str(temporary)
    log = str(prefix) + '.tools.log'
    Path(log).write_text('')
    # Numerical libraries used by ancestry use the allocated task threads.
    for key in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
        os.environ[key] = str(args.threads)
    result = {'sample': args.sample, 'sex': args.sex, 'execution_status': 'running',
              'bam': str(args.bam), 'reference_manifest': str(args.reference_manifest),
              'required_checks': ['coverage', 'read_groups'], 'tool_log': log}
    try:
        for path in (args.bam, args.reference):
            require_file(path)
        args.reference_metadata = load_reference_manifest(args.reference_manifest, args.reference)
        result['species'] = args.reference_metadata['species']
        result['reference_roles'] = {key: args.reference_metadata.get(key) for key in
                                     ('autosomes', 'x_contig', 'y_contig', 'mt_contig')}
        # Read metadata before expensive coverage; this is a header-only operation.
        args.selected_lanes, groups = read_groups(args, prefix, log)
        if any(not group.get('LB') for group in groups.values()):
            raise ValueError('Every BAM read group requires its physical-library LB tag')
        result['read_groups'] = groups
        result['physical_libraries'] = sorted({group['LB'] for group in groups.values()})
        result['lanes'] = args.selected_lanes
        if result['species'] == 'human':
            configure_human_assets(args)
            result['required_checks'] += ['lane_identity', 'ancestry', 'contamination']
        elif args.assets is not None:
            raise ValueError('Human --assets must not be applied to a nonhuman reference')
        result['coverage'] = coverage(args, prefix, log)
        if result['species'] == 'human':
            lanes, combined, sketches = fingerprints(args, prefix, log)
            result['identity'] = identity(args, prefix, log, lanes, combined, sketches)
            result['ancestry'] = ancestry(args, prefix, log, combined, result['identity'])
            result['contamination'] = contamination(args, prefix, log)
        else:
            result.update(unavailable_species_checks(result['species']))
        result['execution_status'] = 'complete'
    except (ValueError, OSError, subprocess.CalledProcessError, KeyError) as error:
        result['execution_status'] = 'failed'
        result['error'] = str(error)
        raise
    finally:
        write_json(str(prefix) + '.qc.json', result)
        Path(str(prefix) + '.qc.md').write_text(markdown(result))


if __name__ == '__main__':
    try:
        main()
    except (ValueError, OSError, subprocess.CalledProcessError, KeyError) as error:
        print(f'QC failed: {error}', file=sys.stderr)
        sys.exit(1)
