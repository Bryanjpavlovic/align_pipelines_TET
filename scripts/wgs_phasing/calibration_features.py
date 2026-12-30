#!/usr/bin/env python3
"""Shared, non-destructive variant features and explicit candidate policies.

Callers restrict records to autosomes from the sample's native-reference manifest.
No chromosome naming convention, population membership, genotype truth, or phase
accuracy is inferred here. Sequence features are bounded local proxies, not a
RepeatMasker/tandem-repeat annotation or a mappability assessment. Alleles and GT
are never rewritten, including the supported spanning-deletion ``*`` allele.
"""
from __future__ import annotations

from bisect import bisect_left, bisect_right
from collections import OrderedDict
import math
from pathlib import Path
import re

SCHEMA = 'cross_species_calibration_features_v1'
POLICIES = {
    'PASS': {'description': 'Existing literal PASS records; no added threshold.'},
    'PASS_GQ20': {'description': 'PASS with finite FORMAT/GQ >=20 for every record.', 'gq': 20},
    'PASS_GQ30': {'description': 'PASS with finite FORMAT/GQ >=30 for every record.', 'gq': 30},
    'PASS_INDEL_GQ20': {'description': 'PASS; require GQ >=20 only when a called resolved ALT changes allele length.', 'indel_gq': 20},
    'PASS_INDEL_GQ30': {'description': 'PASS; require GQ >=30 only when a called resolved ALT changes allele length.', 'indel_gq': 30},
    'PASS_HET_INDEL_GQ20_AB20_80': {
        'description': 'Diagnostic candidate only: PASS; called indels require GQ >=20, and biallelic 0/1 indels require valid AD and ALT/(REF+ALT) within inclusive [0.2,0.8]; other genotypes have no AB requirement.',
        'indel_gq': 20, 'het_indel_ab': [0.2, 0.8], 'diagnostic_only': True},
}

_SEQUENCE = re.compile(r'^[ACGTNacgtn]+$')
_HOMOPOLYMERS = re.compile(r'A+|C+|G+|T+')
_TANDEM = tuple((period, re.compile(r'([ACGT]{%d})\1{2,}' % period))
                for period in range(2, 7))


def numeric(value, *, integer=False):
    """Parse a scalar, rejecting missing, vector, bool, negative or nonfinite data."""
    if isinstance(value, (tuple, list)):
        if len(value) != 1:
            return None
        value = value[0]
    if value is None or isinstance(value, bool):
        return None
    try:
        number = float(value)
    except (TypeError, ValueError, OverflowError):
        return None
    if not math.isfinite(number) or number < 0 or (integer and not number.is_integer()):
        return None
    return int(number) if integer else number


def gq_bin(value):
    return ('missing' if value is None else '0-9' if value < 10 else
            '10-19' if value < 20 else '20-29' if value < 30 else
            '30-59' if value < 60 else '60+')


def depth_bin(value):
    return ('missing' if value is None else '0-9' if value < 10 else
            '10-19' if value < 20 else '20-29' if value < 30 else
            '30-59' if value < 60 else '60-99' if value < 100 else '100+')


def variant_density_bin(positions, position):
    """Unique source positions in inclusive anchor +/-50bp, including the anchor.

    ``positions`` must be sorted and unique; callers construct it once per
    chromosome from qualifying source records. ``position`` uses the same
    coordinate convention as the array. No focal position is subtracted: an
    equivalent output representation can have a different anchor from its source.
    This is source call density, not a measure of true biological variation.
    """
    count = bisect_right(positions, position + 50) - bisect_left(positions, position - 50)
    return ('0' if count == 0 else '1' if count == 1 else '2-3' if count <= 3 else
            '4-9' if count <= 9 else '10+')


def indel_length_bin(length):
    return ('not_indel' if length == 0 else '1' if length == 1 else
            '2-5' if length <= 5 else '6-15' if length <= 15 else
            '16-50' if length <= 50 else '51+')


def genotype_class(gt, allele_count):
    if not gt or all(a is None for a in gt):
        return 'missing'
    if any(a is not None and (not isinstance(a, int) or isinstance(a, bool) or
                              a < 0 or a >= allele_count) for a in gt):
        return 'invalid_allele_index'
    if any(a is None for a in gt):
        return 'partially_missing'
    if len(gt) == 1:
        return 'haploid_ref' if gt[0] == 0 else 'haploid_alt'
    prefix = 'diploid' if len(gt) == 2 else 'polyploid'
    if len(set(gt)) > 1:
        return prefix + '_het'
    return prefix + ('_hom_ref' if gt[0] == 0 else '_hom_alt')


def allele_balance(ad, gt, allele_count):
    """ALT fraction only for biallelic diploid 0/1; reject malformed AD."""
    if allele_count != 2 or len(gt) != 2 or set(gt) != {0, 1}:
        return None, 'not_biallelic_ref_alt_het'
    if ad is None:
        return None, 'missing_ad'
    if not isinstance(ad, (tuple, list)) or len(ad) != 2:
        return None, 'invalid_ad_cardinality'
    depths = [numeric(x, integer=True) for x in ad]
    if any(x is None for x in depths):
        return None, 'invalid_or_missing_ad'
    if sum(depths) == 0:
        return None, 'zero_ad'
    return depths[1] / sum(depths), 'valid'


def balance_bin(value, status):
    if value is None:
        return status
    return ('<0.2' if value < 0.2 else '0.2-0.3' if value < 0.3 else
            '0.3-0.7' if value <= 0.7 else '0.7-0.8' if value <= 0.8 else '>0.8')


class ReferenceContext:
    """Bounded FASTA block cache; accepts a pysam.FastaFile or indexed FASTA path."""
    def __init__(self, fasta, block_size=1024 * 1024, max_blocks=4, flank=10):
        if block_size < 1 or max_blocks < 1 or flank != 10:
            raise ValueError('Positive cache limits and the fixed 10bp flank are required')
        self.owns_fasta = isinstance(fasta, (str, Path))
        if self.owns_fasta:
            import pysam
            fasta = pysam.FastaFile(str(fasta))
        self.fasta = fasta
        self.lengths = dict(zip(fasta.references, fasta.lengths))
        self.block_size, self.max_blocks, self.flank = block_size, max_blocks, flank
        self.cache = OrderedDict()

    def close(self):
        if self.owns_fasta:
            self.fasta.close()

    def __enter__(self):
        return self

    def __exit__(self, *args):
        self.close()

    def fetch(self, contig, start, end):
        if contig not in self.lengths or not 0 <= start <= end <= self.lengths[contig]:
            raise ValueError(f'FASTA bounds/contig mismatch: {contig}:{start}-{end}')
        if start == end:
            return ''
        if end - start > 2 * self.block_size:
            return self.fasta.fetch(contig, start, end).upper()
        parts = []
        for number in range(start // self.block_size, (end - 1) // self.block_size + 1):
            key = (contig, number)
            if key not in self.cache:
                left = number * self.block_size
                self.cache[key] = self.fasta.fetch(contig, left, min(left + self.block_size, self.lengths[contig])).upper()
                if len(self.cache) > self.max_blocks:
                    self.cache.popitem(last=False)
            self.cache.move_to_end(key)
            left = number * self.block_size
            parts.append(self.cache[key][max(0, start - left):min(self.block_size, end - left)])
        return ''.join(parts)

    def annotate(self, record):
        """Reference anchor ±10bp window; clipping/N status is explicit."""
        if record.contig not in self.lengths:
            raise ValueError(f'Variant contig absent from reference: {record.contig}')
        left = max(0, record.start - self.flank)
        right = min(self.lengths[record.contig], record.start + self.flank + 1)
        sequence = self.fetch(record.contig, left, right)
        if not sequence:
            raise ValueError('Empty sequence window for variant')
        if len(record.ref or '') <= 1000 and record.start + len(record.ref or '') <= self.lengths[record.contig]:
            ref_match = self.fetch(record.contig, record.start, record.start + len(record.ref or '')) == (record.ref or '').upper()
            if not ref_match:
                raise ValueError(f'VCF REF mismatch: {record.contig}:{record.pos} {record.ref}')
        else:
            ref_match = None
        max_run = max((len(m.group()) for m in _HOMOPOLYMERS.finditer(sequence)), default=0)
        # Shortest observed motif with >=3 adjacent copies in this bounded window.
        # Mononucleotide runs are handled separately, not mislabelled as STRs.
        period = next((p for p, expression in _TANDEM
                       if any(len(set(m.group(1))) > 1 for m in expression.finditer(sequence))), None)
        ambiguous = bool(set(sequence) - set('ACGT'))
        context = ('ambiguous_reference_window' if ambiguous else
                   'homopolymer_ge6_window' if max_run >= 6 else
                   'short_tandem_repeat_window' if period else 'other_local_window')
        return {'sequence_context': context, 'window_homopolymer_max_run': max_run,
                'window_tandem_period': period, 'window_length': len(sequence),
                'window_clipped': len(sequence) != 2 * self.flank + 1,
                'window_has_ambiguous_base': ambiguous, 'ref_matches': ref_match}


def record_features(record, sample, reference=None):
    """Return JSON-safe features; ``reference`` may be a ReferenceContext instance."""
    call = record.samples[sample]
    gt = tuple(call.get('GT') or ())
    alleles = tuple(record.alleles or ())
    genotype = genotype_class(gt, len(alleles))
    valid_gt = genotype not in ('missing', 'partially_missing', 'invalid_allele_index')
    indexes = sorted({a for a in gt if valid_gt and a > 0})
    called = [alleles[a] for a in indexes]
    resolved = [a for a in called if a != '*']
    canonical = bool(resolved and record.ref and all(_SEQUENCE.fullmatch(a or '') for a in [record.ref] + resolved))
    differences = [len(a) - len(record.ref) for a in resolved] if canonical else []
    has_indel = any(d != 0 for d in differences)
    # Coarse classes match RTG report classes; explicit allele_pattern carries mixed cases.
    kind = ('OTHER' if not canonical else 'INDEL' if has_indel else
            'SNV' if len(record.ref) == 1 and all(len(a) == 1 for a in resolved) else 'MNP')
    allele_pattern = ('no_called_resolved_alt' if not resolved else
                      'unresolved_or_symbolic' if not canonical else
                      'mixed_length_changes' if has_indel and any(d == 0 for d in differences) else
                      'indel_only' if has_indel else 'equal_length')
    gq, dp = numeric(call.get('GQ')), numeric(call.get('DP'), integer=True)
    ab, ab_status = allele_balance(call.get('AD'), gt, len(alleles))
    indel_length = max((abs(d) for d in differences), default=0)
    result = {'variant_type': kind, 'has_indel': has_indel,
              'genotype_class': genotype, 'is_diploid_het': genotype == 'diploid_het',
              'is_called_nonreference': valid_gt and bool(indexes),
              'allele_pattern': allele_pattern, 'allele_count': len(alleles),
              'representation': 'biallelic' if len(alleles) == 2 else 'multiallelic' if len(alleles) > 2 else 'no_alt',
              'called_spanning_deletion': '*' in called,
              'gq': gq, 'gq_bin': gq_bin(gq), 'dp': dp, 'depth_bin': depth_bin(dp),
              'allele_balance': ab, 'allele_balance_status': ab_status,
              'allele_balance_bin': balance_bin(ab, ab_status),
              'indel_length': indel_length, 'indel_length_bin': indel_length_bin(indel_length),
              'is_pass': tuple(record.filter) == ('PASS',)}
    if reference is not None:
        if not isinstance(reference, ReferenceContext):
            raise TypeError('Pass a reusable ReferenceContext, not a bare FASTA handle')
        result.update(reference.annotate(record))
    else:
        result.update(sequence_context='not_measured', window_homopolymer_max_run=None,
                      window_tandem_period=None, window_length=None, window_clipped=None,
                      window_has_ambiguous_base=None, ref_matches=None)
    return result


def policy_accepts(record, sample, policy, features=None):
    """Evaluate a named policy without changing the input VCF record."""
    if policy not in POLICIES:
        raise ValueError(f'Unknown calibration policy: {policy}')
    values = features if features is not None else record_features(record, sample)
    if not values['is_pass']:
        return False
    spec = POLICIES[policy]
    threshold = spec.get('gq', spec.get('indel_gq') if values['has_indel'] else None)
    if threshold is not None and (values['gq'] is None or values['gq'] < threshold):
        return False
    if spec.get('het_indel_ab') and values['has_indel'] and values['is_diploid_het'] and values['allele_count'] == 2:
        low, high = spec['het_indel_ab']
        if values['allele_balance'] is None or not low <= values['allele_balance'] <= high:
            return False
    return True


def stratification_keys(features):
    """One-dimensional, overlapping descriptive strata; do not sum across axes."""
    rows = [('variant_type', features['variant_type']),
            ('genotype_class', features['genotype_class']),
            ('gq_bin', features['gq_bin']), ('depth_bin', features['depth_bin']),
            ('allele_balance_bin', features['allele_balance_bin']),
            ('indel_length_bin', features['indel_length_bin']),
            ('sequence_context', features['sequence_context']),
            ('representation', features['representation']),
            ('allele_pattern', features['allele_pattern']),
            ('spanning_deletion_context', 'present' if features['called_spanning_deletion'] else 'absent')]
    if 'source_variant_density_101bp' in features:
        rows.append(('source_variant_density_101bp', str(features['source_variant_density_101bp'])))
    return rows


FEATURE_DEFINITIONS = {
    'scope': 'Caller restricts to native-reference autosomes; no sex-chromosome, mitochondria, or species-independent contig assumptions.',
    'variant_type': 'Classified from called resolved ALT alleles; any called length difference yields INDEL. MIXED cases are labelled separately in allele_pattern. Genotype and alleles are unchanged.',
    'indel_length': 'Maximum absolute REF/ALT length difference among called resolved ALT alleles; not the full length of a complex haplotype event.',
    'depth': 'VCF FORMAT/DP, not an independently measured pileup or region coverage estimate. Fixed absolute bins are descriptive and are not quality filters.',
    'source_variant_density_101bp': 'Count of unique qualifying source positions within inclusive anchor +/-50bp, including the focal position only if present. Bins: 0, 1, 2-3, 4-9, 10+. Query/donor density uses original PASS called-nonreference records; truth density uses original called-nonreference truth records without PASS-only filtering. Source-specific eligibility and different truth/query representations mean density strata are descriptive, not cross-species truth transfer or matched truth/query denominators.',
    'allele_balance': 'FORMAT/AD ALT/(REF+ALT) only for biallelic diploid 0/1 with valid nonnegative integer AD. No multiallelic AB inference.',
    'sequence_context': 'Native FASTA window centered on VCF anchor with 10bp each side, clipped at contig boundary. Homopolymer >=6 has precedence over 2–6bp motif repeated >=3 times. These are local proxies, not complete repeat or mappability annotations.',
    'policies': 'Candidate policies evaluate existing PASS calls; absent population alleles and high population frequency never determine acceptance. No default winner or automatic source-callset modification.',
    'diagnostic_AB_policy': 'AB20_80 is a sensitivity experiment, not a validated universal threshold. Its missing-AD rejection and retained/lost calls must be reported explicitly.',
    'strata': 'Overlapping one-dimensional categories; type/genotype can be additional table columns. Query GQ/DP/AD strata measure assessed-query precision only; they do not assign a depth or GQ to false negatives.'}
