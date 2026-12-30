#!/usr/bin/env python3
"""Measure candidate-filter impact in native donor calls without changing them.

Panel membership is population context, never a truth label. Phase comparisons
use fixed, original adjacent-marker edges within BOTH independent phase sets;
they are internal consistency measurements, not a measured switch-error rate.
"""
from __future__ import annotations

import argparse
from array import array
from bisect import bisect_left, bisect_right
from collections import Counter, defaultdict
from contextlib import ExitStack
import csv
import gzip
import hashlib
import heapq
import itertools
import json
import os
from pathlib import Path
import shlex
import shutil
import subprocess
import sys

import pysam
from calibration_features import POLICIES, ReferenceContext, record_features, policy_accepts, stratification_keys, variant_density_bin

SCHEMA = 'calibration_donor_v1'


def required(path):
    path = Path(path).resolve()
    if not path.is_file() or not path.stat().st_size:
        raise ValueError(f'Missing or empty input: {path}')
    return path


def identity(path):
    path = required(path)
    stat = path.stat()
    return dict(path=str(path), bytes=stat.st_size, mtime_ns=stat.st_mtime_ns)


def write_json(path, value):
    partial = Path(str(path) + '.writing')
    partial.write_text(json.dumps(value, indent=2, allow_nan=False) + '\n')
    partial.replace(path)


def write_tsv(path, rows, columns):
    with Path(path).open('w') as handle:
        writer = csv.DictWriter(handle, columns, delimiter='\t', extrasaction='ignore')
        writer.writeheader()
        writer.writerows(rows)


def record_key(record):
    return record.ref.upper(), tuple(a.upper() for a in record.alts or ())


def gt(record, sample):
    return tuple(record.samples[sample].get('GT') or ())


def unordered_genotype(record, sample):
    return tuple(sorted(gt(record, sample), key=lambda x: -1 if x is None else x))


def biallelic_snv(record):
    return (len(record.alleles or ()) == 2 and
            all(len(a) == 1 and a.upper() in 'ACGT' for a in record.alleles))


def chromosome_records(reader, chrom, *, allow_unindexed=False):
    if chrom not in reader.header.contigs:
        raise ValueError(f'VCF header lacks chromosome {chrom}')
    try:
        iterator = reader.fetch(chrom)
    except (ValueError, OSError):
        if not allow_unindexed:
            raise ValueError(f'Indexed chromosome access is required: {reader.filename!r}')
        iterator = iter(reader)
    previous = -1
    for record in iterator:
        if record.contig != chrom:
            raise ValueError(f'Unindexed phase file contains {record.contig}; expected only {chrom}')
        if record.pos < previous:
            raise ValueError(f'VCF is not position-sorted on {chrom}')
        previous = record.pos
        yield record


class PositionGroups:
    """Monotone position join with bounded memory, retaining duplicate keys."""
    def __init__(self, records):
        self.groups = itertools.groupby(records, lambda r: r.pos)
        self.current = None
        self.advance()

    def advance(self):
        try:
            position, records = next(self.groups)
            keyed = defaultdict(list)
            for record in records:
                keyed[record_key(record)].append(record)
            self.current = position, keyed
        except StopIteration:
            self.current = None

    def at(self, position):
        while self.current is not None and self.current[0] < position:
            self.advance()
        return self.current[1] if self.current is not None and self.current[0] == position else {}


def prepare_panel(args, output, source, sample, chrom, reference_length):
    """Recompute panel AC/AN natively, only at candidate SNP positions."""
    bed = output / 'tmp/panel_candidate_sites.bed'
    positions = array('I')
    candidates = 0
    with pysam.VariantFile(str(source)) as reader, bed.open('w') as handle:
        if list(reader.header.samples) != [sample]:
            raise ValueError(f'Expected exactly sample {sample} in {source}')
        previous_candidate = previous_pass = -1
        for record in chromosome_records(reader, chrom):
            call = gt(record, sample)
            if tuple(record.filter) != ('PASS',) or not any(a is not None and a > 0 for a in call):
                continue
            if record.pos != previous_pass:
                positions.append(record.pos)
                previous_pass = record.pos
            if biallelic_snv(record) and record.pos != previous_candidate:
                handle.write(f'{chrom}\t{record.pos - 1}\t{record.pos}\n')
                candidates += 1
                previous_candidate = record.pos
    panel = required(args.panel)
    with pysam.VariantFile(str(panel)) as reader:
        names = list(reader.header.samples)
        if not names or len(names) != len(set(names)):
            raise ValueError('Population panel must contain unique named genotyped individuals')
        if chrom not in reader.header.contigs:
            raise ValueError(f'Population panel lacks {chrom}')
        length = reader.header.contigs[chrom].length
        if length is not None and length != reference_length:
            raise ValueError('Panel/reference chromosome lengths differ')
        excluded = sorted(set(names) & {sample, *args.target_panel_alias})
        remaining = [name for name in names if name not in excluded]
        if not remaining:
            raise ValueError('No population individuals remain after excluding target aliases')
        header = reader.header.copy()
    sites = output / 'tmp/panel_sites.bcf'
    commands = []
    version = subprocess.run([args.bcftools, '--version'], check=True, text=True,
                             stdout=subprocess.PIPE, stderr=subprocess.PIPE).stdout.splitlines()[0]
    log = output / 'source_commands.log'
    if candidates:
        commands = [
            [args.bcftools, 'view', '-R', str(bed), '--regions-overlap', '0', '-m2', '-M2',
             '-v', 'snps', '-f', '.,PASS', '-Ou', *(['-s', '^' + ','.join(excluded)] if excluded else []), str(panel)],
            [args.bcftools, '+fill-tags', '-Ou', '--', '-t', 'AC,AN'],
            [args.bcftools, 'view', '-G', '-Ob', '-o', str(sites)],
        ]
        processes = []
        with log.open('w') as handle:
            handle.write(version + '\n' + '\n'.join(shlex.join(command) for command in commands) + '\n')
            handle.flush()
            previous = None
            try:
                for number, command in enumerate(commands):
                    proc = subprocess.Popen(command, stdin=previous, stdout=subprocess.PIPE if number < 2 else handle,
                                            stderr=handle)
                    processes.append(proc)
                    if previous is not None:
                        previous.close()
                    previous = proc.stdout
                codes = [proc.wait() for proc in processes]
                if any(codes):
                    raise ValueError(f'Population AC/AN preparation failed {codes}; inspect {log}')
            finally:
                for proc in processes:
                    if proc.poll() is None:
                        proc.terminate()
                        proc.wait()
    else:
        # Empty candidate set is a valid result; avoid bcftools empty-regions errors.
        header = pysam.VariantHeader()
        header.contigs.add(chrom, length=reference_length)
        with pysam.VariantFile(str(sites), 'wb', header=header):
            pass
        log.write_text(version + '\nNo eligible PASS biallelic SNP candidate positions.\n')
    index_command = [args.bcftools, 'index', '-f', str(sites)]
    with log.open('a') as handle:
        handle.write(shlex.join(index_command) + '\n')
        handle.flush()
        subprocess.run(index_command, check=True, stdout=handle, stderr=handle)
    commands.append(index_command)
    return sites, positions, dict(input_samples=len(names), frequency_samples=len(remaining),
            excluded_target_aliases=excluded, candidate_snp_positions=candidates,
            scope='Exact native-reference biallelic SNP allele matches only; indels are not assessed by this panel audit.',
            frequency_method='bcftools +fill-tags AC,AN recomputed from retained panel genotypes before stripping samples.',
            source=identity(panel), bcftools_version=version, commands=commands,
            independent_membership='Exact supplied target aliases excluded; unknown donor aliases/relatives are not resolved by this audit.')


def scalar_integer(record, field):
    value = record.info.get(field)
    if isinstance(value, (tuple, list)):
        if len(value) != 1:
            raise ValueError(f'Expected scalar {field} at {record.contig}:{record.pos}')
        value = value[0]
    if isinstance(value, bool) or not isinstance(value, int) or value < 0:
        raise ValueError(f'Invalid panel {field} at {record.contig}:{record.pos}: {value!r}')
    return value


def read_accessibility(args, length):
    if args.species == 'chimp' and (not args.panel_accessibility or not args.panel_metadata):
        raise ValueError('Chimp panel context requires the qualified panel metadata and accessibility mask')
    if not args.panel_accessibility:
        return None
    metadata = json.loads(required(args.panel_metadata).read_text()) if args.panel_metadata else {}
    if metadata.get('species', args.species) != args.species:
        raise ValueError('Panel metadata species differs from donor reference')
    if metadata.get('contigs', {args.chrom: length}).get(args.chrom) != length:
        raise ValueError('Panel metadata contig differs from donor reference')
    if args.species == 'chimp' and (metadata.get('schema') != 'chimp_population_panel_v1' or
            metadata.get('coordinate_transform') != 'contig rename only; positions and alleles unchanged'):
        raise ValueError('Chimp accessibility requires the qualified rename-only native panel metadata')
    source_contig = metadata.get('source_contig', args.chrom)
    starts, ends = [], []
    path = required(args.panel_accessibility)
    opener = gzip.open if path.name.endswith('.gz') else open
    with opener(path, 'rt') as handle:
        for line in handle:
            if not line.strip() or line.startswith(('#', 'track', 'browser')):
                continue
            fields = line.split()
            if len(fields) < 3:
                raise ValueError('Malformed panel accessibility BED')
            contig, start, end = fields[0], int(fields[1]), int(fields[2])
            if contig != source_contig or not 0 <= start < end <= length or (ends and start < ends[-1]):
                raise ValueError('Panel accessibility coordinates do not match metadata/reference')
            starts.append(start)
            ends.append(end)
    if not starts:
        raise ValueError('Empty panel accessibility mask')
    return starts, ends


def population_context(record, groups, reference, summary, accessibility=None):
    if not biallelic_snv(record):
        return dict(status='not_assessed_non_biallelic_SNV', ac=None, an=None, af=None)
    if accessibility is not None:
        starts, ends = accessibility
        interval = bisect_right(starts, record.start) - 1
        if interval < 0 or record.stop > ends[interval]:
            return dict(status='outside_panel_accessibility_mask', ac=None, an=None, af=None)
    found = groups.at(record.pos)
    expected_ref = reference.fetch(record.contig, record.start, record.start + 1)
    if any(entry.ref.upper() != expected_ref for entries in found.values() for entry in entries):
        raise ValueError(f'Panel REF differs from native reference at {record.contig}:{record.pos}')
    entries = found.get(record_key(record), [])
    if len(entries) > 1:
        summary['duplicate_exact_panel_records'] += 1
        return dict(status='ambiguous_duplicate_panel_allele', ac=None, an=None, af=None)
    if not entries:
        status = 'same_position_different_panel_allele' if found else 'absent_from_released_panel'
        return dict(status=status, ac=None, an=None, af=None)
    panel_record = entries[0]
    if reference.fetch(record.contig, record.start, record.start + len(record.ref)) != record.ref.upper():
        raise ValueError(f'Exact panel match REF differs from native reference at {record.contig}:{record.pos}')
    ac, an = scalar_integer(panel_record, 'AC'), scalar_integer(panel_record, 'AN')
    if ac > an:
        raise ValueError('Panel AC exceeds AN')
    if an == 0:
        status = 'matched_no_called_panel_genotypes'
    elif ac == 0:
        status = 'matched_ALT_unobserved'
    elif ac == 1:
        status = 'matched_ALT_singleton'
    elif ac / an < 0.01:
        status = 'matched_ALT_frequency_lt_0.01'
    else:
        status = 'matched_ALT_frequency_ge_0.01'
    return dict(status=status, ac=ac, an=an, af=ac / an if an else None)


def phase_value(record, sample, expected_source):
    call = record.samples[sample]
    alleles = gt(record, sample)
    if len(alleles) != 2 or None in alleles or alleles[0] == alleles[1] or not call.phased:
        return None
    source = call.get('PHS')
    if source is not None and source != expected_source:
        return None
    ps = call.get('PS')
    if isinstance(ps, (tuple, list)):
        if len(ps) != 1:
            raise ValueError('Ambiguous phase-set value')
        ps = ps[0]
    if ps is None:
        return None
    return str(ps), alleles[0]


def block_summary(blocks):
    spans = sorted((right - left + 1 for count, left, right in blocks.values()), reverse=True)
    total = sum(spans)
    cumulative, n50 = 0, None
    for span in spans:
        cumulative += span
        if cumulative >= total / 2:
            n50 = span
            break
    long_blocks = [v for v in blocks.values() if v[2] - v[1] + 1 > 1_000_000]
    return dict(blocks=len(blocks), span_n50_bp=n50, max_span_bp=max(spans, default=0),
                blocks_over_1Mb=len(long_blocks), heterozygotes_in_blocks_over_1Mb=sum(v[0] for v in long_blocks),
                interpretation='Original read phase only; spans are not coverage or accuracy. Filtered calls were not rephased.')


def update_block(blocks, ps, position):
    if ps not in blocks:
        blocks[ps] = [1, position, position]
    else:
        blocks[ps][0] += 1
        blocks[ps][2] = position


def audit(args):
    if args.threads < 3:
        raise ValueError('Allocate at least 3 CPUs for the three single-thread panel pipeline processes')
    source, reference_path, manifest_path = map(required, (args.vcf, args.reference, args.reference_manifest))
    manifest = json.loads(manifest_path.read_text())
    if manifest.get('species') != args.species or args.chrom not in manifest.get('autosomes', []):
        raise ValueError('Species/chromosome does not match native-reference autosomal manifest')
    if args.skip_phase and args.sample != 'HG002':
        raise ValueError('Donor audits require both independent read and population phase products')
    if not args.skip_phase and (not args.read_phase or not args.population_phase):
        raise ValueError('Both --read-phase and --population-phase are required')
    paths = dict(vcf=identity(source), reference=identity(reference_path), reference_manifest=identity(manifest_path),
                 panel=identity(args.panel))
    if args.panel_metadata:
        paths['panel_metadata'] = identity(args.panel_metadata)
    if args.panel_accessibility:
        paths['panel_accessibility'] = identity(args.panel_accessibility)
    if not args.skip_phase:
        paths.update(read_phase=identity(args.read_phase), population_phase=identity(args.population_phase))
    script_hash = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    feature_path = Path(__file__).with_name('calibration_features.py')
    provenance = dict(inputs=paths, sample=args.sample, species=args.species, chromosome=args.chrom,
                      script_sha256=script_hash, features_sha256=hashlib.sha256(feature_path.read_bytes()).hexdigest(),
                      policies=POLICIES, target_panel_aliases=args.target_panel_alias)
    output = Path(args.output).resolve()
    if any(Path(value['path']) == output or output in Path(value['path']).parents for value in paths.values()):
        raise ValueError('Audit output may not contain any input')
    marker = output / 'ownership.json'
    if output.exists():
        if not marker.is_file() or json.loads(marker.read_text()) != provenance:
            raise ValueError(f'Refusing existing output with different ownership: {output}')
        complete = output / 'donor_metrics.json'
        if complete.is_file():
            existing = json.loads(complete.read_text())
            if existing.get('status') == 'complete' and existing.get('provenance') == provenance:
                print(f'Reuse completed donor audit: {complete}')
                return
        shutil.rmtree(output)
    output.mkdir(parents=True)
    write_json(marker, provenance)
    (output / 'tmp').mkdir()
    os.environ.update(TMPDIR=str(output / 'tmp'), TMP=str(output / 'tmp'), TEMP=str(output / 'tmp'))
    base_counts, retained_counts, panel_base, panel_retained = Counter(), Counter(), Counter(), Counter()
    source_counts, phase_counts, panel_counts, ac_histogram, an_histogram = Counter(), Counter(), Counter(), Counter(), Counter()
    edges = {policy: Counter() for policy in POLICIES}
    previous_edges, read_blocks = {}, {}
    example_heaps = defaultdict(list)
    with ExitStack() as stack:
        reference = stack.enter_context(ReferenceContext(reference_path))
        expected_length = manifest.get('lengths', {}).get(args.chrom)
        if reference.lengths.get(args.chrom) != expected_length:
            raise ValueError('Reference FASTA length differs from reference manifest')
        accessibility = read_accessibility(args, expected_length)
        sites, positions, panel_summary = prepare_panel(args, output, source, args.sample, args.chrom, expected_length)
        panel_reader = stack.enter_context(pysam.VariantFile(str(sites)))
        panel_groups = PositionGroups(chromosome_records(panel_reader, args.chrom, allow_unindexed=True))
        reader = stack.enter_context(pysam.VariantFile(str(source)))
        phase_groups = {}
        if not args.skip_phase:
            for label, path in (('read', args.read_phase), ('population', args.population_phase)):
                incoming = stack.enter_context(pysam.VariantFile(str(required(path))))
                if list(incoming.header.samples) != [args.sample]:
                    raise ValueError(f'Wrong sample in {label} phase file')
                phase_groups[label] = PositionGroups(chromosome_records(incoming, args.chrom, allow_unindexed=True))
        for record in chromosome_records(reader, args.chrom):
            features = record_features(record, args.sample, reference)
            source_counts['all_records'] += 1
            source_counts['all_' + features['variant_type']] += 1
            source_counts['all_' + features['genotype_class']] += 1
            if not features['is_pass']:
                source_counts['not_PASS'] += 1
                continue
            source_counts['PASS_records'] += 1
            source_counts['PASS_' + features['variant_type']] += 1
            source_counts['PASS_' + features['genotype_class']] += 1
            features['source_variant_density_101bp'] = variant_density_bin(positions, record.pos)
            kind, genotype = features['variant_type'], features['genotype_class']
            accepted = {policy: policy_accepts(record, args.sample, policy, features) for policy in POLICIES}
            strata = [('overall', 'all'), *stratification_keys(features)]
            for axis, stratum in strata:
                key = kind, genotype, axis, stratum
                base_counts[key] += 1
                for policy, keep in accepted.items():
                    if keep:
                        retained_counts[(policy, *key)] += 1
            panel_context = population_context(record, panel_groups, reference, panel_counts, accessibility)
            panel_counts[panel_context['status']] += 1
            if panel_context['ac'] is not None:
                ac_histogram[str(panel_context['ac'])] += 1
                an_histogram[str(panel_context['an'])] += 1
            panel_key = kind, genotype, 'population_status', panel_context['status']
            panel_base[panel_key] += 1
            for policy, keep in accepted.items():
                if keep:
                    panel_retained[(policy, *panel_key)] += 1
                else:
                    # Stable per-policy/type/genotype hash sampling; no genomic-position bias.
                    group = policy, kind, genotype
                    label = f'{args.chrom}:{record.pos}:{record.ref}:{record.alts}:{policy}:{source_counts["all_records"]}'
                    rank = int(hashlib.sha256(label.encode()).hexdigest(), 16)
                    entry = dict(sample=args.sample, chromosome=args.chrom, policy=policy, position=record.pos,
                                 ref=record.ref, alt=','.join(record.alts or ()), genotype='/'.join(map(str, gt(record, args.sample))),
                                 variant_type=kind, genotype_class=genotype, gq=features['gq'], dp=features['dp'],
                                 allele_balance=features['allele_balance'], sequence_context=features['sequence_context'],
                                 panel_status=panel_context['status'], panel_ac=panel_context['ac'], panel_an=panel_context['an'])
                    candidate = (-rank, label, entry)
                    heap = example_heaps[group]
                    if len(heap) < 3:
                        heapq.heappush(heap, candidate)
                    elif rank < -heap[0][0]:
                        heapq.heapreplace(heap, candidate)
            if args.skip_phase or not features['is_diploid_het'] or features['representation'] != 'biallelic':
                continue
            phased = {}
            for name, cursor in phase_groups.items():
                matching = cursor.at(record.pos).get(record_key(record), [])
                if len(matching) != 1:
                    phase_counts[name + '_missing_or_ambiguous_record'] += 1
                    continue
                phase_record = matching[0]
                if unordered_genotype(phase_record, args.sample) != unordered_genotype(record, args.sample):
                    raise ValueError(f'{name} phase product changed genotype at {args.chrom}:{record.pos}')
                value = phase_value(phase_record, args.sample, 'READ' if name == 'read' else 'POPULATION')
                if value:
                    phased[name] = value
                    phase_counts[name + '_phased_heterozygotes'] += 1
                    for policy, keep in accepted.items():
                        if keep:
                            phase_counts[name + '_retained_heterozygotes_' + policy] += 1
            if 'read' in phased:
                update_block(read_blocks, phased['read'][0], record.pos)
            if len(phased) != 2:
                continue
            phase_counts['baseline_overlap_hets'] += 1
            pair = phased['read'][0], phased['population'][0]
            orientation = int(phased['read'][1] != phased['population'][1])
            if pair in previous_edges:
                old_position, old_orientation, old_accepted = previous_edges[pair]
                if old_position != record.pos:
                    discordant = int(old_orientation != orientation)
                    for policy in POLICIES:
                        edges[policy]['baseline_edges'] += 1
                        edges[policy]['baseline_discordant_edges'] += discordant
                        if accepted[policy] and old_accepted[policy]:
                            edges[policy]['retained_edges'] += 1
                            edges[policy]['retained_discordant_edges'] += discordant
            previous_edges[pair] = record.pos, orientation, accepted
    def retention_rows(base, retained):
        rows = []
        for (kind, genotype, axis, stratum), total in sorted(base.items()):
            for policy in POLICIES:
                count = retained[(policy, kind, genotype, axis, stratum)]
                rows.append(dict(sample=args.sample, species=args.species, chromosome=args.chrom, policy=policy,
                                 variant_type=kind, genotype_class=genotype, axis=axis, stratum=stratum,
                                 input_pass=total, retained=count, removed=total - count, retention_fraction=count / total))
        return rows
    rows, panel_rows = retention_rows(base_counts, retained_counts), retention_rows(panel_base, panel_retained)
    edge_rows = []
    for policy, values in edges.items():
        row = {key: values[key] for key in ('baseline_edges', 'baseline_discordant_edges', 'retained_edges', 'retained_discordant_edges')}
        row.update(policy=policy, chromosome=args.chrom, sample=args.sample,
                   retained_fraction=row['retained_edges'] / row['baseline_edges'] if row['baseline_edges'] else None,
                   discordant_fraction=row['retained_discordant_edges'] / row['retained_edges'] if row['retained_edges'] else None)
        edge_rows.append(row)
    phase = dict(status='not_requested' if args.skip_phase else 'complete', counts=dict(phase_counts),
                 baseline_overlap_hets=phase_counts['baseline_overlap_hets'], edge_rows=edge_rows,
                 read_blocks_summary=block_summary(read_blocks),
                 edge_definition='Consecutive original overlapping PASS biallelic diploid heterozygotes within the same read PS AND population PS; only the exact baseline edges whose two endpoints survive each policy are counted. No new edges are created after filtering.',
                 interpretation='Orientation-invariant internal discordance, not independently measured switch error. Existing phase assignments were not recomputed.')
    missing_phase = sum(value for key, value in phase_counts.items() if key.endswith('_missing_or_ambiguous_record'))
    if missing_phase:
        phase['status'] = 'incomplete_phase_record_overlap'
    panel_summary.update(sample_count=panel_summary['input_samples'], counts=dict(panel_counts), matched_AC_histogram=dict(ac_histogram), matched_AN_histogram=dict(an_histogram),
                         missingness_note='AN records called panel alleles. Absent variants lack a released-panel observation; they are not known homozygous reference or errors.',
                         ascertainment_note='Panel size, ancestry and variant ascertainment differ by species; do not compare raw novelty fractions between human and chimp as error rates.',
                         phase_panel_note='Target/known-relative aliases are excluded only from these population-frequency counts. Existing population phase is reused unchanged and may have used those panel individuals; this is not held-out phasing validation.')
    if args.panel_metadata:
        panel_summary['source_metadata'] = json.loads(Path(args.panel_metadata).read_text())
    examples = [item[2] for key in sorted(example_heaps) for item in sorted(example_heaps[key], key=lambda x: x[1])]
    columns = ['sample', 'species', 'chromosome', 'policy', 'variant_type', 'genotype_class', 'axis', 'stratum',
               'input_pass', 'retained', 'removed', 'retention_fraction']
    write_tsv(output / 'retention.tsv', rows, columns)
    write_tsv(output / 'population.tsv', panel_rows, columns)
    write_tsv(output / 'phase_edges.tsv', edge_rows, ['sample', 'chromosome', 'policy', 'baseline_edges',
              'baseline_discordant_edges', 'retained_edges', 'retained_discordant_edges', 'retained_fraction', 'discordant_fraction'])
    write_tsv(output / 'examples.tsv', examples, ['sample', 'chromosome', 'policy', 'position', 'ref', 'alt', 'genotype',
              'variant_type', 'genotype_class', 'gq', 'dp', 'allele_balance', 'sequence_context', 'panel_status', 'panel_ac', 'panel_an'])
    data = dict(schema=SCHEMA, status='complete', sample=args.sample, species=args.species, chromosome=args.chrom,
                autosomes=manifest['autosomes'], policies=list(POLICIES), provenance=provenance,
                source_counts=dict(source_counts), retention_rows=rows, panel_rows=panel_rows,
                panel_summary=panel_summary, phase=phase,
                limitations=['Retention is measured on original donor calls and is not donor precision or recall.',
                             'Population membership/AC/AN is descriptive context, never an error label or filtering criterion.',
                             'Sequence complexity is a local 21bp reference-window proxy, not a complete repeat/mappability annotation.',
                             'Source variant density uses unique PASS nonreference call positions in the original sample callset within +/-50bp; it is not a species-independent truth-density measure.',
                             'All source call/phase/panel files are unchanged; this audit exports no filtered production VCF.'])
    write_json(output / 'donor_metrics.json', data)
    shutil.rmtree(output / 'tmp')
    print(f'Completed donor calibration audit: {output / "donor_metrics.json"}')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('sample', 'species', 'chrom', 'vcf', 'reference', 'reference-manifest', 'panel', 'output'):
        parser.add_argument('--' + name, required=True)
    parser.add_argument('--panel-metadata')
    parser.add_argument('--panel-accessibility')
    parser.add_argument('--read-phase')
    parser.add_argument('--population-phase')
    parser.add_argument('--skip-phase', action='store_true')
    parser.add_argument('--target-panel-alias', action='append', default=[])
    parser.add_argument('--threads', type=int, default=4)
    parser.add_argument('--bcftools', default='bcftools')
    args = parser.parse_args()
    try:
        audit(args)
    except (ValueError, OSError, KeyError, subprocess.CalledProcessError) as error:
        print(f'Donor calibration failed: {error}', file=sys.stderr)
        return 1
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
