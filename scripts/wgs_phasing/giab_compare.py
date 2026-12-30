#!/usr/bin/env python3
"""Compare public HG002 CHM13 calls with GIAB truth using native RTG vcfeval.

This is a variant/genotype benchmark, not a phasing or donor-specific benchmark.
Variant classes are counted AFTER mixed-variant, genotype-aware matching.
"""
from __future__ import annotations

import argparse
from array import array
from bisect import bisect_left, bisect_right
from collections import Counter, OrderedDict, defaultdict
from contextlib import ExitStack
import csv
import hashlib
import heapq
import json
import math
import os
from pathlib import Path
import re
import shlex
import shutil
import subprocess
import sys
import time

import pysam
import calibration_features as features_module
from calibration_features import (POLICIES, ReferenceContext, policy_accepts, record_features,
                                  stratification_keys, variant_density_bin)

SCHEMA = 'giab_rtg_comparison_v3'
TYPES = ('ALL', 'SNV', 'INDEL', 'MNP', 'OTHER')
AUTOSOMES = tuple(f'chr{i}' for i in range(1, 23))
GQ_BINS = ('missing', '0-9', '10-19', '20-29', '30+')
EXAMPLES_PER_CONTEXT = 3
TRAINING_NOTE = (
    'HG002 is represented in DeepVariant 1.10 WGS training. The upstream large-model '
    'documentation excludes chr20-22 from training, but a matching exclusion for the '
    'deployed small model and all tuning has not been established. chr20-22 is therefore '
    'reported separately, without claiming a fully independent held-out benchmark.')


def write_json(path, value):
    path = Path(path)
    partial = path.with_name(path.name + '.partial')
    partial.write_text(json.dumps(value, indent=2, allow_nan=False) + '\n')
    partial.replace(path)


def required(path):
    path = Path(path).resolve()
    if not path.is_file() or not path.stat().st_size:
        raise ValueError(f'Missing or empty file: {path}')
    return path


def file_identity(path):
    path = required(path)
    stat = path.stat()
    return {'path': str(path), 'bytes': stat.st_size, 'mtime_ns': stat.st_mtime_ns}


def run(command, log, env):
    command = list(map(str, command))
    print('+ ' + shlex.join(command), flush=True)
    with Path(log).open('a') as handle:
        handle.write('\n$ ' + shlex.join(command) + '\n')
        handle.flush()
        subprocess.run(command, check=True, stdout=handle, stderr=handle, env=env)


def scalar_gq(value):
    if isinstance(value, (tuple, list)):
        if len(value) != 1:
            return None
        value = value[0]
    if value is None:
        return None
    try:
        value = float(value)
    except (TypeError, ValueError):
        return None
    return value if math.isfinite(value) and value >= 0 else None


def gq_bin(value):
    return ('missing' if value is None else '0-9' if value < 10 else
            '10-19' if value < 20 else '20-29' if value < 30 else '30+')


def record_kind(record, sample):
    """Classify using only alleles actually present in the compared genotype."""
    gt = record.samples[sample].get('GT') or ()
    alt_indexes = {i for i in gt if i is not None and i > 0}
    if not alt_indexes or not record.alleles or max(alt_indexes) >= len(record.alleles):
        return 'OTHER'
    resolved = [record.alleles[i] for i in alt_indexes if record.alleles[i] != '*']
    if not resolved:
        return 'OTHER'
    # '*' denotes a spanning deletion, supported by RTG. Keep its original GT
    # for matching; classify the resolved change on the other haplotype here.
    alleles = [record.ref] + resolved
    if any(not allele or not re.fullmatch('[ACGTNacgtn]+', allele) for allele in alleles):
        return 'OTHER'
    sizes = {len(allele) for allele in alleles}
    if sizes == {1}:
        return 'SNV'
    if len(sizes) > 1:
        return 'INDEL'
    return 'MNP'


def has_called_star(record, sample):
    gt = record.samples[sample].get('GT') or ()
    return any(i is not None and 0 < i < len(record.alleles) and record.alleles[i] == '*'
               for i in gt)


def is_het(record, sample):
    gt = record.samples[sample].get('GT') or ()
    return len(gt) == 2 and None not in gt and gt[0] != gt[1]


class VariantDensity:
    """Unique nearby original-source variant positions, including the focal site.

    Query annotations always use the original PASS query, including comparisons
    of filtered subsets. Truth annotations use truth; these are different
    descriptive axes and are never combined into a precision/recall denominator.
    """
    def __init__(self, source, sample, chrom, *, query=False):
        self.positions = array('I')
        with pysam.VariantFile(str(source)) as reader:
            for record in reader.fetch(chrom):
                if query and tuple(record.filter) != ('PASS',):
                    continue
                gt = record.samples[sample].get('GT') or ()
                if len(gt) == 2 and None not in gt and any(i > 0 for i in gt):
                    if not self.positions or record.pos != self.positions[-1]:
                        self.positions.append(record.pos)

    def bin(self, position):
        return variant_density_bin(self.positions, position)


class CachedReferenceContext(ReferenceContext):
    """Reuse immutable native-sequence annotations across the six RTG policies."""
    def __init__(self, fasta):
        super().__init__(fasta)
        self.annotation_cache = OrderedDict()
        self.annotation_keys = None
        self.max_annotations = 750000

    def annotate(self, record):
        key = (record.contig, record.start, record.ref)
        if key in self.annotation_cache:
            self.annotation_cache.move_to_end(key)
            return dict(zip(self.annotation_keys, self.annotation_cache[key]))
        result = super().annotate(record)
        if self.annotation_keys is None:
            self.annotation_keys = tuple(result)
        self.annotation_cache[key] = tuple(result[name] for name in self.annotation_keys)
        if len(self.annotation_cache) > self.max_annotations:
            self.annotation_cache.popitem(last=False)
        return result


def wilson(success, total):
    """Nominal Wilson interval; clustered genomic errors are not independent."""
    if not total:
        return None, None
    z2, z = 1.959963984540054 ** 2, 1.959963984540054
    value = success / total
    center = (value + z2 / (2 * total)) / (1 + z2 / total)
    radius = z * math.sqrt(value * (1 - value) / total + z2 / (4 * total ** 2)) / (1 + z2 / total)
    return max(0., center - radius), min(1., center + radius)


def bounded_example(heaps, key, record, sample, features, metric):
    """Smallest stable hashes spread examples across the chromosome, not its start."""
    identity = '\t'.join(map(str, (record.contig, record.pos, record.ref, record.alts,
                                  record.samples[sample].get('GT'), metric)))
    score = int.from_bytes(hashlib.sha256(identity.encode()).digest()[:8], 'big')
    item = dict(chromosome=record.contig, position=record.pos, ref=record.ref,
                alt=','.join(record.alts or ()), genotype=('|' if record.samples[sample].phased else '/').join(map(str, record.samples[sample].get('GT') or ())),
                metric=metric, features=features, stable_hash=f'{score:016x}')
    heap = heaps[key]
    if any(entry[1] == identity for entry in heap):
        return
    entry = (-score, identity, item)
    if len(heap) < EXAMPLES_PER_CONTEXT:
        heapq.heappush(heap, entry)
    elif score < -heap[0][0]:
        heapq.heapreplace(heap, entry)


def count_comparison_vcf(path, sample, chrom, *, reference, density, metric, collect_bins=False):
    counts, bins, strata, examples = Counter(), Counter(), Counter(), defaultdict(list)
    query_side = metric.startswith('query_')
    with pysam.VariantFile(str(required(path))) as reader:
        if list(reader.header.samples) != [sample]:
            raise ValueError(f'{path}: expected exactly sample {sample}')
        for record in reader:
            if record.contig != chrom:
                raise ValueError(f'{path}: unexpected chromosome {record.contig}')
            features = record_features(record, sample, reference)
            kind = features['variant_type']
            counts['ALL'] += 1
            counts[kind] += 1
            if has_called_star(record, sample):
                counts['SPANNING_DELETION_CONTEXT'] += 1
            if collect_bins and kind == 'INDEL' and is_het(record, sample):
                bins[gq_bin(scalar_gq(record.samples[sample].get('GQ')))] += 1
            dimensions = dict(stratification_keys(features))
            dimensions['source_variant_density_101bp'] = density.bin(record.pos)
            for axis, value in dimensions.items():
                # Truth FORMAT quality/depth reflect its construction, not this
                # Illumina callset. Never call their categories sensitivity strata.
                if not query_side and axis in {'gq_bin', 'dp_bin', 'depth_bin', 'ab_bin', 'allele_balance_bin', 'ad_status'}:
                    continue
                strata[(kind, axis, str(value))] += 1
            if metric in {'query_fp', 'truth_fn'}:
                key = (kind, dimensions.get('sequence_context', dimensions.get('local_context', 'unclassified')))
                bounded_example(examples, key, record, sample, features, metric)
    examples = [entry[2] for key in sorted(examples) for entry in sorted(examples[key], reverse=True)]
    return counts, bins, strata, examples


def context_rows_for(policy, counts, **labels):
    rows = []
    for side, success_key, failure_key in [('query', 'query_tp', 'query_fp'), ('truth', 'truth_tp', 'truth_fn')]:
        keys = counts[success_key].keys() | counts[failure_key].keys()
        for kind, axis, value in sorted(keys):
            success, failure = counts[success_key][(kind, axis, value)], counts[failure_key][(kind, axis, value)]
            total = success + failure
            low, high = wilson(success, total)
            rows.append(dict(labels, policy=policy, side=side, variant_type=kind, axis=axis, stratum=value,
                             successes=success, failures=failure, denominator=total,
                             rate=success / total if total else None, nominal_ci_low=low, nominal_ci_high=high,
                             rate_name='precision' if side == 'query' else 'recall'))
    return rows


def threshold_deltas(rows, group_key):
    baseline = {(row[group_key], row['variant_type']): row for row in rows if row['policy'] == 'PASS'}
    result = []
    for row in rows:
        base = baseline[(row[group_key], row['variant_type'])]
        result.append({group_key: row[group_key], 'policy': row['policy'], 'variant_type': row['variant_type'],
                       'query_false_positives_reduced': base['query_fp'] - row['query_fp'],
                       'query_true_positives_lost': base['query_tp'] - row['query_tp'],
                       'truth_true_positives_lost': base['truth_tp'] - row['truth_tp'],
                       'additional_truth_false_negatives': row['truth_fn'] - base['truth_fn'],
                       'precision_change': None if base['precision'] is None or row['precision'] is None else row['precision'] - base['precision'],
                       'recall_change': None if base['recall'] is None or row['recall'] is None else row['recall'] - base['recall']})
    return result


CONTEXT_FIELDS = ['policy', 'side', 'variant_type', 'axis', 'stratum', 'successes', 'failures',
                  'denominator', 'rate_name', 'rate', 'nominal_ci_low', 'nominal_ci_high']
DELTA_FIELDS = ['policy', 'variant_type', 'query_false_positives_reduced', 'query_true_positives_lost',
                'truth_true_positives_lost', 'additional_truth_false_negatives', 'precision_change', 'recall_change']


def ratios(values):
    qtp, fp = values['query_tp'], values['query_fp']
    btp, fn = values['truth_tp'], values['truth_fn']
    precision = qtp / (qtp + fp) if qtp + fp else None
    recall = btp / (btp + fn) if btp + fn else None
    f1 = (2 * precision * recall / (precision + recall)
          if precision is not None and recall is not None and precision + recall else
          0.0 if precision == 0 and recall == 0 else None)
    return dict(values, precision=precision, recall=recall, f1=f1)


def write_tsv(path, rows, fields):
    with Path(path).open('w', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter='\t')
        writer.writeheader()
        for row in rows:
            writer.writerow({k: '' if row.get(k) is None else row.get(k, '') for k in fields})


def bed_for_chrom(source, destination, chrom):
    count = bases = 0
    starts, ends = [], []
    previous_end = -1
    with required(source).open() as reader, Path(destination).open('w') as writer:
        for line in reader:
            if not line.strip() or line.startswith(('#', 'track', 'browser')):
                continue
            fields = line.rstrip().split('\t')
            if len(fields) < 3:
                raise ValueError(f'Malformed BED record: {line[:120]}')
            if fields[0] != chrom:
                continue
            start, end = int(fields[1]), int(fields[2])
            if not 0 <= start < end or start < previous_end:
                raise ValueError(f'BED intervals must be sorted, disjoint and nonempty: {line[:120]}')
            previous_end = end
            starts.append(start)
            ends.append(end)
            writer.write(f'{chrom}\t{start}\t{end}\n')
            count += 1
            bases += end - start
    if not count:
        raise ValueError(f'No benchmark intervals for {chrom}')
    return {'intervals': count, 'bases': bases}, starts, ends


def audit_records(source, sample, chrom, starts, ends, *, query=False):
    """Count input eligibility without treating omitted categories as correct calls."""
    counts = Counter()
    reasons_overlap, reasons_contained = Counter(), Counter()
    with pysam.VariantFile(str(source)) as reader:
        for record in reader.fetch(chrom):
            if query and tuple(record.filter) != ('PASS',):
                continue
            counts['records'] += 1
            start, end = record.start, max(record.stop, record.start + 1)
            j = bisect_right(starts, start) - 1
            contained = j >= 0 and end <= ends[j]
            k = bisect_right(ends, start)
            overlaps = k < len(starts) and starts[k] < end
            if overlaps:
                counts['overlapping_bed'] += 1
            if contained:
                counts['fully_contained_in_bed'] += 1
            gt = record.samples[sample].get('GT') or ()
            reasons = []
            if record.alleles and has_called_star(record, sample):
                counts['called_spanning_deletion_context'] += 1
                if overlaps:
                    counts['called_spanning_deletion_context_overlapping_bed'] += 1
                if contained:
                    counts['called_spanning_deletion_context_fully_contained_in_bed'] += 1
            if tuple(record.filter) not in ((), ('PASS',), ('.',)):
                reasons.append('explicit_failed_filter')
            ft = record.samples[sample].get('FT')
            ft_values = ft if isinstance(ft, (tuple, list)) else (ft,)
            if any(v not in (None, '.', 'PASS', '') for v in ft_values):
                reasons.append('explicit_failed_sample_filter')
            if len(gt) != 2 or None in gt:
                reasons.append('missing_or_nondiploid_genotype')
            elif not any(gt):
                reasons.append('reference_genotype')
            if not record.alleles or any(i is not None and (i < 0 or i >= len(record.alleles)) for i in gt):
                reasons.append('invalid_allele_index')
            else:
                # Conservatively inspect all ALT alleles; RTG may reject a record
                # containing an unsupported unused ALT as well as a used ALT.
                alleles = record.alleles
                if (not re.fullmatch('[ACGTNacgtn]+', alleles[0]) or
                        any(a != '*' and (not a or not re.fullmatch('[ACGTNacgtn]+', a))
                            for a in alleles[1:])):
                    reasons.append('symbolic_or_unresolved_allele')
                if any(len(a) > 1000 for a in alleles if a):
                    reasons.append('allele_longer_than_1000_bases')
            if reasons:
                counts['potentially_unsupported_records'] += 1
                if overlaps:
                    counts['potentially_unsupported_overlapping_bed'] += 1
                    reasons_overlap.update(reasons)
                if contained:
                    counts['potentially_unsupported_fully_contained_in_bed'] += 1
                    reasons_contained.update(reasons)
    return {'counts': dict(counts), 'reasons_overlapping_bed': dict(reasons_overlap),
            'reasons_fully_contained_in_bed': dict(reasons_contained),
            'definition': 'Conservative input eligibility audit; one record can have multiple reasons. '
                          'Overlap/containment uses REF span, not only POS. Runtime ignores are retained in RTG logs.'}


def prepare_queries(source, directory, sample, chrom):
    counts = Counter()
    paths = {policy: directory / f'query.{policy}.vcf.gz' for policy in POLICIES}
    with ExitStack() as stack:
        reader = stack.enter_context(pysam.VariantFile(str(required(source))))
        if list(reader.header.samples) != [sample]:
            raise ValueError(f'Query must contain exactly sample {sample}; found {list(reader.header.samples)}')
        if chrom not in reader.header.contigs:
            raise ValueError(f'Query header lacks {chrom}')
        if 'GT' not in reader.header.formats or 'GQ' not in reader.header.formats:
            raise ValueError('Query must declare FORMAT/GT and FORMAT/GQ')
        writers = {policy: stack.enter_context(pysam.VariantFile(str(path), 'wz', header=reader.header))
                   for policy, path in paths.items()}
        # Preserve complete chromosome context, including records outside the truth BED.
        for record in reader.fetch(chrom):
            counts['emitted'] += 1
            if tuple(record.filter) != ('PASS',):
                counts['not_PASS'] += 1
                continue
            features = record_features(record, sample)
            for policy in POLICIES:
                if policy_accepts(record, sample, policy, features):
                    writers[policy].write(record)
                    counts[policy] += 1
    for path in paths.values():
        pysam.tabix_index(str(path), preset='vcf', force=True)
    return paths, {key: counts[key] for key in ('emitted', 'not_PASS', *POLICIES)}


COMPARISON_FILES = {'query_tp': 'tp.vcf.gz', 'query_fp': 'fp.vcf.gz',
                    'truth_tp': 'tp-baseline.vcf.gz', 'truth_fn': 'fn.vcf.gz'}
COMPLEX_REGION = re.compile(
    r'Evaluation too complex .*? at reference region (\S+):(\d+)-(\d+)\. '
    r'Variants in this region will not be included in results\.')


def merge_intervals(intervals):
    result = []
    for start, end in sorted(intervals):
        if not 0 <= start < end:
            raise ValueError(f'Invalid exclusion interval: {start}, {end}')
        if result and start <= result[-1][1]:
            result[-1] = (result[-1][0], max(end, result[-1][1]))
        else:
            result.append((start, end))
    return result


def complexity_intervals(log, chrom, length):
    """Conservative RTG 3.13 displayed coordinates -> zero-based half-open BED.

    PathFinder prints lastSyncPos+1 .. currentMaxPos+2 and skips variants
    with internal start < currentMaxPos+1. Include both displayed endpoints;
    the REF-span closure below also protects insertion anchors/longer records.
    """
    regions = []
    for line in required(log).read_text().splitlines():
        if 'Evaluation too complex' not in line:
            continue
        match = COMPLEX_REGION.search(line)
        if not match or match[1] != chrom:
            raise ValueError(f'Unrecognized RTG complexity diagnostic in {log}: {line}')
        start, end = int(match[2]) - 1, int(match[3])
        if not 0 <= start < length or end <= start or end > length + 1:
            raise ValueError(f'RTG complexity coordinates outside reference: {line}')
        regions.append((start, min(end, length)))
    return regions


def close_exclusions(seeds, sources, sample, chrom):
    """Close overlaps/touches with full REF spans of RTG-eligible input records.

    Complete VCFs are still passed to RTG. Only the *scoring* BED changes.
    Excluding whole overlap components ensures no skipped record still overlaps
    retained evaluation bases. Touching spans conservatively protect insertions.
    This is a sorted sweep, not repeated whole-chromosome rescanning.
    """
    if not seeds:
        return []
    spans = [(start, end, True) for start, end in seeds]
    for source in sources:
        with pysam.VariantFile(str(source)) as reader:
            for record in reader.fetch(chrom):
                gt = record.samples[sample].get('GT') or ()
                if (len(gt) != 2 or None in gt or not any(gt) or not record.alleles
                        or any(i < 0 or i >= len(record.alleles) for i in gt)
                        or tuple(record.filter) not in ((), ('.',), ('PASS',))):
                    continue
                # Same allele-length/symbolic limits as the eligibility audit.
                if (not re.fullmatch('[ACGTNacgtn]+', record.ref)
                        or any(a != '*' and not re.fullmatch('[ACGTNacgtn]+', a or '')
                               for a in record.alleles[1:])
                        or any(len(a) > 1000 for a in record.alleles)):
                    continue
                spans.append((record.start, record.start + len(record.ref), False))
    spans.sort()
    result = []
    start, end, seeded = spans[0]
    for left, right, is_seed in spans[1:]:
        if left <= end:
            end, seeded = max(end, right), seeded or is_seed
        else:
            if seeded:
                result.append((start, end))
            start, end, seeded = left, right, is_seed
    if seeded:
        result.append((start, end))
    return result


def subtract_intervals(original, excluded):
    result, index = [], 0
    for start, end in original:
        while index < len(excluded) and excluded[index][1] <= start:
            index += 1
        position, cursor = start, index
        while cursor < len(excluded) and excluded[cursor][0] < end:
            left, right = excluded[cursor]
            if left > position:
                result.append((position, min(left, end)))
            position = max(position, right)
            if position >= end:
                break
            cursor += 1
        if position < end:
            result.append((position, end))
    return result


def write_bed(path, chrom, intervals):
    with Path(path).open('w') as handle:
        for start, end in intervals:
            handle.write(f'{chrom}\t{start}\t{end}\n')


def basic_result_counts(directory, sample, chrom):
    """Record counts before context annotation; preserve raw diagnostic results."""
    counts = {}
    for metric, filename in COMPARISON_FILES.items():
        values = Counter()
        with pysam.VariantFile(str(required(directory / filename))) as reader:
            if list(reader.header.samples) != [sample]:
                raise ValueError(f'{directory / filename}: unexpected sample')
            for record in reader:
                if record.contig != chrom:
                    raise ValueError(f'{directory / filename}: unexpected chromosome')
                values['ALL'] += 1
                values[record_kind(record, sample)] += 1
        counts[metric] = values
    return counts


def truth_identities(directory, sample):
    """A multiset preserves duplicate record occurrences as well as genotypes."""
    values = Counter()
    for filename in ('tp-baseline.vcf.gz', 'fn.vcf.gz'):
        with pysam.VariantFile(str(required(directory / filename))) as reader:
            for record in reader:
                call = record.samples[sample]
                key = json.dumps([record.contig, record.pos, record.ref, record.alts,
                                  call.get('GT'), call.phased], separators=(',', ':'))
                values[key] += 1
    return values


def verify_truth_scope(result_dirs, sample, output):
    baseline = None
    verified = {}
    for policy, directory in result_dirs.items():
        identities = truth_identities(directory, sample)
        if not identities:
            raise ValueError(f'No truth records remain for {policy}')
        if baseline is None:
            baseline = identities
        elif identities != baseline:
            missing, extra = baseline - identities, identities - baseline
            write_json(output / 'truth_scope_mismatch.json', {
                'policy': policy, 'baseline_policy': next(iter(result_dirs)),
                'missing_occurrences': sum(missing.values()),
                'extra_occurrences': sum(extra.values()),
                'missing_examples': list(missing.items())[:20],
                'extra_examples': list(extra.items())[:20]})
            raise ValueError('Truth identities still differ after shared evaluation BED; '
                             'inspect truth_scope_mismatch.json. No metrics accepted.')
        digest = hashlib.sha256()
        for key, count in sorted(identities.items()):
            digest.update(f'{key}\t{count}\n'.encode())
        verified[policy] = {'records': sum(identities.values()), 'sha256': digest.hexdigest()}
    return verified


def compare(args):
    if args.chrom not in AUTOSOMES or args.threads < 1 or args.heap_gb < 1:
        raise ValueError('Select chr1-22 with positive thread and heap allocations')
    output = Path(args.output).absolute()
    sdf = Path(args.reference_sdf).resolve()
    if not sdf.is_dir():
        raise ValueError(f'Missing RTG reference SDF: {sdf}')
    truth, query, bed, reference = (required(value) for value in (args.truth, args.query, args.bed, args.reference))
    required(str(reference) + '.fai')
    rtg = shutil.which(args.rtg)
    if not rtg:
        raise ValueError(f'RTG executable unavailable: {args.rtg}')
    identity = {'schema': SCHEMA, 'chromosome': args.chrom, 'sample': args.sample,
                'truth': file_identity(truth), 'query': file_identity(query),
                'bed': file_identity(bed), 'reference_sdf': str(sdf),
                'reference': file_identity(reference),
                'rtg': str(Path(rtg).resolve()),
                'script_sha256': hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                'features_sha256': hashlib.sha256(Path(features_module.__file__).read_bytes()).hexdigest()}
    if output.exists():
        marker = output / 'ownership.json'
        if not marker.is_file() or json.loads(marker.read_text()) != identity:
            raise ValueError(f'Refusing to replace unowned or incompatible comparison directory: {output}')
        if (output / 'metrics.json').is_file():
            print(f'Completed comparison retained: {output}', flush=True)
            return
        # A failed invocation owns only this marked directory; inputs are outside it.
        shutil.rmtree(output)
    for path in (truth, query, bed, sdf, reference):
        if path == output.resolve() or output.resolve() in path.parents:
            raise ValueError('Comparison output may not contain any input')
    output.mkdir(parents=True)
    write_json(output / 'ownership.json', identity)
    temporary = output / 'tmp'
    temporary.mkdir()
    env = os.environ.copy()
    env.update(TMPDIR=str(temporary), TMP=str(temporary), TEMP=str(temporary))
    env['JAVA_TOOL_OPTIONS'] = ('-Djava.io.tmpdir=' + str(temporary) +
                               ' -Djava.util.prefs.userRoot=' + str(temporary / 'prefs') +
                               ' -XX:-UsePerfData')
    # RTG's launcher splits JVM options; reject spaces before creating an implicit /tmp fallback.
    if any(character.isspace() for character in str(temporary)):
        raise ValueError('RTG comparison output path must not contain whitespace')
    command_base = [rtg, f'RTG_MEM={args.heap_gb}G']
    version = subprocess.run([rtg, 'RTG_MEM=512M', 'version'], check=True,
                             capture_output=True, text=True, env=env)
    (output / 'rtg.version.txt').write_text(version.stdout + version.stderr)
    if not re.search(r'RTG Tools\s+3\.13(?:\s|$)', version.stdout):
        raise ValueError('This benchmark requires RTG Tools 3.13; see rtg.version.txt')
    with pysam.VariantFile(str(truth)) as reader:
        if list(reader.header.samples) != [args.sample]:
            raise ValueError(f'Truth must contain exactly sample {args.sample}')
        if args.chrom not in reader.header.contigs:
            raise ValueError(f'Truth header lacks {args.chrom}')
    benchmark_bed = output / 'evaluation.bed'
    intervals, starts, ends = bed_for_chrom(bed, benchmark_bed, args.chrom)
    audits = {'truth': audit_records(truth, args.sample, args.chrom, starts, ends),
              'query_PASS': audit_records(query, args.sample, args.chrom, starts, ends, query=True)}
    write_json(output / 'input_eligibility.json', audits)
    if audits['truth']['counts'].get('potentially_unsupported_fully_contained_in_bed', 0):
        raise ValueError('Truth contains unsupported records wholly within benchmark regions; inspect input_eligibility.json before accepting reduced recall denominators')
    queries, query_counts = prepare_queries(query, output, args.sample, args.chrom)
    all_rows, bin_rows, context_rows, commands, elapsed = [], [], [], [], {}
    stratified_rows, error_examples = [], []
    raw_rows, raw_counts, raw_regions = [], {}, {}
    with pysam.FastaFile(str(reference)) as fasta:
        chrom_length = fasta.get_reference_length(args.chrom)

    def evaluate(policy, destination, scoring_bed, label):
        selected_query = queries[policy]
        command = command_base + ['vcfeval', '--baseline', str(truth), '--calls', str(selected_query),
                                  '--template', str(sdf), '--sample', args.sample,
                                  '--sample-ploidy', '2', '--region', args.chrom,
                                  '--evaluation-regions', str(scoring_bed),
                                  '--output-mode', 'split', '--no-roc', '--ref-overlap',
                                  '--threads', str(args.threads), '--output', str(destination)]
        start = time.monotonic()
        run(command, output / (label + '.command.log'), env)
        elapsed[label] = time.monotonic() - start
        commands.append(command)

    # First evaluate each complete policy against the original GIAB BED. RTG
    # may skip different complex regions when calls change; retain this evidence.
    for policy in queries:
        directory = output / policy
        evaluate(policy, directory, benchmark_bed, policy)
        raw_counts[policy] = basic_result_counts(directory, args.sample, args.chrom)
        raw_regions[policy] = complexity_intervals(directory / 'vcfeval.log', args.chrom, chrom_length)
        for kind in TYPES:
            values = {metric: counts[kind] for metric, counts in raw_counts[policy].items()}
            raw_rows.append(dict(chromosome=args.chrom, policy=policy, variant_type=kind, **ratios(values)))
    write_tsv(output / 'raw_metrics.tsv', raw_rows,
              ['chromosome', 'policy', 'variant_type', 'query_tp', 'query_fp', 'truth_tp', 'truth_fn', 'precision', 'recall', 'f1'])
    raw_denominators = {policy: counts['truth_tp']['ALL'] + counts['truth_fn']['ALL']
                        for policy, counts in raw_counts.items()}
    write_json(output / 'raw_summary.json', dict(
        metrics=raw_rows, truth_denominators=raw_denominators,
        complexity_regions={p: [list(v) for v in rows] for p, rows in raw_regions.items()},
        interpretation='Original RTG results have policy-specific skipped regions; '
                       'use metrics.tsv on the verified shared scope for policy decisions.'))

    seeds = merge_intervals([interval for rows in raw_regions.values() for interval in rows])
    excluded = close_exclusions(seeds, (truth, queries['PASS']), args.sample, args.chrom)
    original = list(zip(starts, ends))
    common = subtract_intervals(original, excluded)
    if not common:
        raise ValueError('Complexity exclusions remove the entire benchmark scope')
    common_bed = output / 'common_evaluation.bed'
    write_bed(output / 'complex_exclusions.bed', args.chrom, excluded)
    write_bed(common_bed, args.chrom, common)
    common_bases = sum(end - start for start, end in common)
    scope = dict(status='pending_verification', method='rtg_rescored_shared_bed',
                 original_benchmark_bases=intervals['bases'],
                 excluded_benchmark_bases=intervals['bases'] - common_bases,
                 common_benchmark_bases=common_bases,
                 raw_truth_denominators=raw_denominators,
                 raw_complexity_events={p: len(rows) for p, rows in raw_regions.items()},
                 exclusion_intervals=len(excluded),
                 exclusion_bases_genome_wide=sum(b - a for a, b in excluded),
                 rescored=common != original,
                 coordinate_rule='RTG displayed lo-hi -> BED [lo-1,hi), then closure of '
                                 'overlapping/touching full REF spans of eligible truth/PASS-query records.',
                 interpretation='Difficult excluded loci are unevaluated, never reclassified as correct. '
                                'Complete input VCF context is preserved; only the evaluation BED changes. '
                                'If no exclusions touch the BED, original RTG results already use this scope.')
    write_json(output / 'evaluation_scope.json', scope)
    result_dirs = {}
    if common != original:
        (output / 'common').mkdir()
    for policy in queries:
        directory = output / 'common' / policy if common != original else output / policy
        if common != original:
            evaluate(policy, directory, common_bed, 'common.' + policy)
            # BED changes must not silently introduce a new unmasked skip region.
            new_regions = complexity_intervals(directory / 'vcfeval.log', args.chrom, chrom_length)
            if subtract_intervals(merge_intervals(new_regions), excluded):
                raise ValueError('RTG skipped a region outside the shared exclusion; '
                                 'inspect common comparison logs before accepting metrics')
        result_dirs[policy] = directory
    identities = verify_truth_scope(result_dirs, args.sample, output)
    first_identity = identities['PASS']
    scope.update(status='common_scope_verified', truth_records=first_identity['records'],
                 truth_records_sha256=first_identity['sha256'], truth_identities_by_policy=identities)
    densities = {'query': VariantDensity(query, args.sample, args.chrom, query=True),
                 'truth': VariantDensity(truth, args.sample, args.chrom)}
    native_context = CachedReferenceContext(reference)
    for policy, result_dir in result_dirs.items():
        counts, bins, strata = {}, {}, {}
        for metric, filename in [('query_tp', 'tp'), ('query_fp', 'fp'),
                                 ('truth_tp', 'tp-baseline'), ('truth_fn', 'fn')]:
            counts[metric], bins[metric], strata[metric], examples = count_comparison_vcf(
                result_dir / (filename + '.vcf.gz'), args.sample, args.chrom,
                reference=native_context, density=densities['query' if metric.startswith('query_') else 'truth'], metric=metric,
                collect_bins=policy == 'PASS' and metric.startswith('query_'))
            error_examples.extend(dict(item, policy=policy) for item in examples)
        scope.setdefault('records_removed_from_raw_outputs', {})[policy] = {
            metric: raw_counts[policy][metric]['ALL'] - count['ALL']
            for metric, count in counts.items()}
        stratified_rows.extend(context_rows_for(policy, strata, chromosome=args.chrom))
        for kind in TYPES:
            values = {metric: count[kind] for metric, count in counts.items()}
            all_rows.append(dict(chromosome=args.chrom, policy=policy, variant_type=kind, **ratios(values)))
        context_rows.append(dict(chromosome=args.chrom, policy=policy,
                                 **{metric: count['SPANNING_DELETION_CONTEXT'] for metric, count in counts.items()}))
        if policy == 'PASS':
            for label in GQ_BINS:
                tp, fp = bins['query_tp'][label], bins['query_fp'][label]
                bin_rows.append(dict(chromosome=args.chrom, gq_bin=label, query_tp=tp, query_fp=fp,
                                     precision=tp / (tp + fp) if tp + fp else None))
    native_context.close()
    scope['truth_records_removed_from_raw'] = {
        policy: total - scope['truth_records'] for policy, total in raw_denominators.items()}
    scope['query_records_removed_from_raw'] = {
        policy: removed['query_tp'] + removed['query_fp']
        for policy, removed in scope['records_removed_from_raw_outputs'].items()}
    if any(value < 0 for value in scope['truth_records_removed_from_raw'].values()):
        raise ValueError('Shared scope unexpectedly increased the evaluated truth set')
    write_json(output / 'evaluation_scope.json', scope)
    deltas = threshold_deltas(all_rows, 'chromosome')
    metrics = dict(schema=SCHEMA, status='complete', sample=args.sample, chromosome=args.chrom,
                   inputs=identity, benchmark_intervals=intervals, query_input_counts=query_counts,
                   input_eligibility=audits, evaluation_scope=scope, raw_metrics=raw_rows,
                   metrics=all_rows, query_heterozygous_indel_gq=bin_rows,
                   spanning_deletion_context_counts=context_rows,
                   context_metrics=stratified_rows, threshold_deltas=deltas, error_examples=error_examples,
                   candidate_policies=POLICIES, feature_definitions=features_module.FEATURE_DEFINITIONS,
                   seconds=elapsed, commands=commands, training_note=TRAINING_NOTE,
                   scope='Autosomal small-variant/genotype workflow benchmark; not phase accuracy or donor-specific accuracy.',
                   counting='Record counts after RTG mixed-variant matching on a verified shared evaluation BED with --ref-overlap; truth and query denominators stay separate. '
                            'SNV/INDEL/MNP are classified from resolved non-star alleles used by each record genotype; representation can differ. '
                            'Called spanning-deletion * context is preserved unchanged for matching and counted separately.',
                   limitations=['Truth BED defines evaluable sequence; calls outside it are not counted as false positives.',
                                'The primary scope removes the union of RTG complexity exclusions across all candidate policies, expanded to whole overlapping/touching input REF spans. Matching is repeated on the shared evaluation BED, retaining full VCF context. Excluded loci are unevaluated; raw policy-dependent results are diagnostic only.',
                                'GIAB truth FILTER=. is accepted by RTG; no truth GQ or PASS-only filtering is applied.',
                                'Unresolved symbolic alleles (except supported spanning-deletion *) and alleles longer than RTG default 1000 bases are not evaluated; input eligibility counts and RTG logs retained. Metrics describe assessed records only.',
                                'GQ bins describe precision among assessed PASS heterozygous indel query records, not recall.',
                                'All six candidate policies are separate comparisons against the same unfiltered truth, including lost recall; no policy is applied to donor data here.',
                                'Local sequence context is the reference anchor +/-10bp proxy, not a full tandem-repeat, segmental-duplication or mappability annotation.',
                                'Query GQ/depth/allele-balance strata describe assessed query precision only. Truth recall strata never use truth GQ/depth/allele balance.',
                                'Source-density strata count unique nonreference positions within inclusive +/-50bp, including the focal position if present; original PASS query and truth are separate density sources.',
                                'Context rows are overlapping one-dimensional summaries conditioned on variant type; do not sum across axes. Nominal Wilson intervals do not model correlated genomic errors.',
                                'Error examples are the three smallest stable hashes per chromosome/policy/error type/variant type/sequence context; they are review targets, not a statistical sample of all genome positions.',
                                'No evidence about C8861 chimp accuracy or H20961 donor-specific accuracy is supplied by HG002.'])
    truth_denominators = {sum(r[k] for k in ('truth_tp', 'truth_fn')) for r in all_rows if r['variant_type'] == 'ALL'}
    if truth_denominators != {scope['truth_records']}:
        raise ValueError('Metric counts disagree with the verified shared truth identities')
    write_tsv(output / 'metrics.tsv', all_rows,
              ['chromosome', 'policy', 'variant_type', 'query_tp', 'query_fp', 'truth_tp', 'truth_fn', 'precision', 'recall', 'f1'])
    write_tsv(output / 'query_het_indel_gq.tsv', bin_rows,
              ['chromosome', 'gq_bin', 'query_tp', 'query_fp', 'precision'])
    write_tsv(output / 'spanning_deletion_context.tsv', context_rows,
              ['chromosome', 'policy', 'query_tp', 'query_fp', 'truth_tp', 'truth_fn'])
    write_tsv(output / 'context_metrics.tsv', stratified_rows, ['chromosome', *CONTEXT_FIELDS])
    write_tsv(output / 'threshold_deltas.tsv', deltas, ['chromosome', *DELTA_FIELDS])
    write_json(output / 'error_examples.json', error_examples)
    # Completion is published last; interrupted RTG output is never reusable as complete.
    write_json(output / 'metrics.json', metrics)
    shutil.rmtree(temporary)
    print(f'Completed {args.chrom}: {output / "metrics.json"}', flush=True)


def report(args):
    expected = args.expected_chromosomes or list(AUTOSOMES)
    if not expected or len(expected) != len(set(expected)) or set(expected) - set(AUTOSOMES):
        raise ValueError('Expected chromosomes must be unique autosomes')
    data = {}
    for source in args.inputs:
        source = Path(source)
        path = source if source.is_file() else source / 'metrics.json'
        item = json.loads(required(path).read_text())
        if item.get('schema') != SCHEMA or item.get('status') != 'complete' or item.get('sample') != args.sample:
            raise ValueError(f'Invalid comparison result: {path}')
        chrom = item['chromosome']
        if chrom in data:
            raise ValueError(f'Duplicate comparison result for {chrom}')
        keys = {(r['policy'], r['variant_type']) for r in item['metrics']}
        if len(item['metrics']) != len(POLICIES) * len(TYPES) or keys != {(p, t) for p in POLICIES for t in TYPES}:
            raise ValueError(f'Incomplete threshold/type metrics in {path}')
        scope = item.get('evaluation_scope', {})
        if (scope.get('status') != 'common_scope_verified'
                or scope.get('method') != 'rtg_rescored_shared_bed'
                or scope.get('truth_records', 0) <= 0
                or {r['truth_tp'] + r['truth_fn'] for r in item['metrics']
                    if r['variant_type'] == 'ALL'} != {scope['truth_records']}):
            raise ValueError(f'Unverified common evaluation scope: {path}')
        data[chrom] = item
    if set(data) != set(expected):
        raise ValueError(f'Expected {expected}; observed {list(data)}')
    # Prohibit combining different truth sources, comparator revisions or reference SDFs.
    identity_keys = ('truth', 'reference_sdf', 'reference', 'rtg', 'script_sha256', 'features_sha256')
    first = next(iter(data.values()))
    for item in data.values():
        if any(item['inputs'][key] != first['inputs'][key] for key in identity_keys):
            raise ValueError('Comparison results differ in truth/reference/tool provenance')
    groups = {'all_selected_autosomes': expected,
              'chr1_19': [c for c in expected if int(c[3:]) <= 19],
              'chr20_22': [c for c in expected if int(c[3:]) >= 20]}
    rows, bin_rows, context_rows, stratified_rows = [], [], [], []
    error_examples = [example for chrom in expected for example in data[chrom]['error_examples']]
    for group, chromosomes in groups.items():
        if not chromosomes:
            continue
        totals = defaultdict(Counter)
        bins = defaultdict(Counter)
        context = defaultdict(Counter)
        strata = defaultdict(Counter)
        for chrom in chromosomes:
            for row in data[chrom]['metrics']:
                totals[(row['policy'], row['variant_type'])].update(
                    {key: row[key] for key in ('query_tp', 'query_fp', 'truth_tp', 'truth_fn')})
            for row in data[chrom]['query_heterozygous_indel_gq']:
                bins[row['gq_bin']].update({key: row[key] for key in ('query_tp', 'query_fp')})
            for row in data[chrom]['spanning_deletion_context_counts']:
                context[row['policy']].update({key: row[key] for key in ('query_tp', 'query_fp', 'truth_tp', 'truth_fn')})
            for row in data[chrom]['context_metrics']:
                strata[(row['policy'], row['side'], row['variant_type'], row['axis'], row['stratum'])].update(
                    {key: row[key] for key in ('successes', 'failures')})
        for policy in POLICIES:
            context_rows.append(dict(region_group=group, policy=policy, **context[policy]))
            for kind in TYPES:
                rows.append(dict(region_group=group, policy=policy, variant_type=kind,
                                 **ratios(totals[(policy, kind)])))
        for label in GQ_BINS:
            tp, fp = bins[label]['query_tp'], bins[label]['query_fp']
            bin_rows.append(dict(region_group=group, gq_bin=label, query_tp=tp, query_fp=fp,
                                 precision=tp / (tp + fp) if tp + fp else None))
        for (policy, side, kind, axis, stratum), values in sorted(strata.items()):
            success, failure = values['successes'], values['failures']
            total = success + failure
            low, high = wilson(success, total)
            stratified_rows.append(dict(region_group=group, policy=policy, side=side, variant_type=kind,
                                        axis=axis, stratum=stratum, successes=success, failures=failure,
                                        denominator=total, rate=success / total if total else None,
                                        rate_name='precision' if side == 'query' else 'recall',
                                        nominal_ci_low=low, nominal_ci_high=high))
    deltas = threshold_deltas(rows, 'region_group')
    evaluation_scope = dict(status='common_scope_verified', method='rtg_rescored_shared_bed',
                            **{key: sum(i['evaluation_scope'][key] for i in data.values())
                               for key in ('original_benchmark_bases', 'excluded_benchmark_bases',
                                           'common_benchmark_bases')})
    scope_rows = []
    for chrom in expected:
        scope = data[chrom]['evaluation_scope']
        for policy in POLICIES:
            scope_rows.append(dict(chromosome=chrom, policy=policy,
                                   original_benchmark_bases=scope['original_benchmark_bases'],
                                   excluded_benchmark_bases=scope['excluded_benchmark_bases'],
                                   common_benchmark_bases=scope['common_benchmark_bases'],
                                   raw_truth_records=scope['raw_truth_denominators'][policy],
                                   common_truth_records=scope['truth_records'],
                                   truth_records_removed=scope['truth_records_removed_from_raw'][policy],
                                   query_records_removed=scope['query_records_removed_from_raw'][policy],
                                   raw_complexity_events=scope['raw_complexity_events'][policy]))
    output = Path(args.output).absolute()
    output.mkdir(parents=True, exist_ok=True)
    write_tsv(output / 'evaluation_scope.tsv', scope_rows, list(scope_rows[0]))
    write_json(output / 'evaluation_scope.json', evaluation_scope)
    write_tsv(output / 'metrics.tsv', rows,
              ['region_group', 'policy', 'variant_type', 'query_tp', 'query_fp', 'truth_tp', 'truth_fn', 'precision', 'recall', 'f1'])
    write_tsv(output / 'query_het_indel_gq.tsv', bin_rows,
              ['region_group', 'gq_bin', 'query_tp', 'query_fp', 'precision'])
    write_tsv(output / 'spanning_deletion_context.tsv', context_rows,
              ['region_group', 'policy', 'query_tp', 'query_fp', 'truth_tp', 'truth_fn'])
    write_tsv(output / 'context_metrics.tsv', stratified_rows, ['region_group', *CONTEXT_FIELDS])
    write_tsv(output / 'threshold_deltas.tsv', deltas, ['region_group', *DELTA_FIELDS])
    write_json(output / 'error_examples.json', error_examples)
    write_json(output / 'summary.json', dict(schema=SCHEMA, sample=args.sample, status='complete',
               chromosomes=expected, metrics=rows, query_heterozygous_indel_gq=bin_rows,
               spanning_deletion_context_counts=context_rows,
               context_metrics=stratified_rows, threshold_deltas=deltas, error_examples=error_examples,
               candidate_policies=POLICIES, feature_definitions=features_module.FEATURE_DEFINITIONS,
               benchmark_bases=evaluation_scope['common_benchmark_bases'],
               evaluation_scope=evaluation_scope,
               training_note=TRAINING_NOTE, limitations=first['limitations'],
               counting=first['counting'], chromosome_results=data))
    def percentage(value):
        return 'NA' if value is None else f'{100 * value:.4f}%'
    lines = [f'# {args.sample} CHM13 GIAB variant benchmark', '',
             'Public HG002 35× PCR-free Illumina reads, the cohort mapping/calling workflow, '
             'GIAB v5.0q CHM13 truth and its benchmark regions; native RTG Tools 3.13 with '
             '`--ref-overlap` (the hap.py vcfeval engine setting).', '',
             TRAINING_NOTE, '',
             'This measures genotype-aware small-variant agreement in benchmark regions. '
             'It does not validate phasing or establish H20961/C8861 donor-specific accuracy.', '',
             f'All policies use the same verified truth-record set within each chromosome. '
             f'The shared scope retains {evaluation_scope["common_benchmark_bases"]:,} of '
             f'{evaluation_scope["original_benchmark_bases"]:,} original benchmark bases; '
             f'{evaluation_scope["excluded_benchmark_bases"]:,} bases are excluded by the union '
             'of complexity skips, expanded to whole overlapping/touching input REF spans. '
             'Excluded difficult regions are unevaluated, not correct calls. '
             'Raw RTG metrics are retained separately; decision tables use rescored common-scope metrics.', '',
             '| Region | Query filter | Type | Precision | Recall | F1 |',
             '|---|---|---|---:|---:|---:|']
    for row in rows:
        if row['region_group'] not in ('all_selected_autosomes', 'chr20_22') or row['variant_type'] not in ('SNV', 'INDEL'):
            continue
        lines.append('| ' + ' | '.join([row['region_group'], row['policy'], row['variant_type'],
                                        percentage(row['precision']), percentage(row['recall']), percentage(row['f1'])]) + ' |')
    unsupported_query = sum(item['input_eligibility']['query_PASS']['counts'].get('potentially_unsupported_overlapping_bed', 0) for item in data.values())
    if unsupported_query:
        lines += ['', f'**Input scope warning:** {unsupported_query} PASS query records overlap benchmark regions and have potentially unsupported alleles/genotypes; these are not established as correct by the reported precision. Inspect per-chromosome `input_eligibility.json` and RTG logs.']
    lines += ['', 'GQ filtering can increase precision while losing true calls; the tables retain both effects. '
              'Truth and query record counts are separate because equivalent haplotypes can use different representations.', '',
              'PASS heterozygous indel GQ bins measure precision among assessed query records; '
              'their denominator excludes unassessed sequence and cannot be interpreted as recall.', '',
              'Candidate policy effects relative to PASS are in `threshold_deltas.tsv`: false positives reduced, '
              'true variants lost and additional false negatives are reported separately, with no automatic winner. '
              'The allele-balance policy is a diagnostic candidate, not a default for chimp or human samples.', '',
              'Context-conditioned precision and recall: `context_metrics.tsv`; all rows are also in `summary.json`. '
              'Query GQ/depth/allele-balance strata have precision only; truth recall uses genomic/allelic context. '
              'Local reference sequence windows are proxies, not comprehensive repeat/mappability annotations. '
              'Nominal Wilson intervals describe count uncertainty without modeling genomic clustering.', '',
              'Bounded deterministic FP/FN review targets: `error_examples.json`; a dense-region false negative '
              'does not by itself distinguish mapping, candidate generation and model classification failures.', '',
              'Full counts and per-chromosome provenance: `summary.json` and `metrics.tsv`; '
              'common-scope base/record exclusions: `evaluation_scope.tsv`; '
              'GQ bins: `query_het_indel_gq.tsv`; called spanning-deletion context counts: `spanning_deletion_context.tsv`. Comparator logs and TP/FP/FN VCFs remain in each chromosome comparison directory.', '']
    (output / 'summary.md').write_text('\n'.join(lines))
    print(f'Completed GIAB report: {output / "summary.md"}', flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest='command', required=True)
    compare_parser = sub.add_parser('compare')
    for name in ('truth', 'bed', 'query', 'chrom', 'reference'):
        compare_parser.add_argument('--' + name, required=True)
    compare_parser.add_argument('--reference-sdf', '--sdf', required=True)
    compare_parser.add_argument('--output', '--output-dir', required=True)
    compare_parser.add_argument('--threads', type=int, default=4)
    compare_parser.add_argument('--heap-gb', type=int, default=10)
    compare_parser.add_argument('--sample', default='HG002')
    compare_parser.add_argument('--rtg', default='rtg')
    compare_parser.set_defaults(function=compare)
    report_parser = sub.add_parser('report')
    report_parser.add_argument('--inputs', nargs='+', required=True)
    report_parser.add_argument('--output', '--outdir', required=True)
    report_parser.add_argument('--sample', default='HG002')
    report_parser.add_argument('--expected-chromosomes', nargs='+')
    report_parser.set_defaults(function=report)
    args = parser.parse_args()
    try:
        args.function(args)
    except (OSError, ValueError, KeyError, subprocess.CalledProcessError) as error:
        print(f'GIAB comparison stopped: {error}', file=sys.stderr)
        return 1
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
