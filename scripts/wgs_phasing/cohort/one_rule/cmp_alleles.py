"""Frozen scoring primitives from the November 29 Session01 continuation.

Selected routines from assembly_evidence/frozen_score.py, calls.py and
frozen_io.py. Their overlap, allele, callable reference and continuity
logic is retained to make December comparisons on the original terms.
All local coordinates are zero-based half-open.
"""

from bisect import bisect_right
from collections import namedtuple
from itertools import chain
import re


def normalize(pos, alleles, ref):
    """Jointly left-align and parsimoniously trim one non-reference VCF locus."""
    while len({a[-1] for a in alleles}) == 1:
        if min(map(len, alleles)) == 1:
            if not pos:
                break
            anchor = ref[pos - 1 : pos]
            alleles = [anchor + a[:-1] for a in alleles]
            pos -= 1
        else:
            alleles = [a[:-1] for a in alleles]
    while min(map(len, alleles)) > 1 and len({a[0] for a in alleles}) == 1:
        alleles = [a[1:] for a in alleles]
        pos += 1
    return pos, alleles


def with_overlap(source):
    """Flag every record touching another WGS REF span without buffering a whole chromosome."""
    it = iter(source)

    def entry(s):
        f = s.split('\t')
        p = int(f[1]) - 1
        end = p + len(f[3])
        if '<' in f[4]:
            match = re.search(r'(?:^|;)END=(\d+)(?:;|$)', f[7])
            if match:
                end = max(end, int(match[1]))
        return p, end, f

    current = next(it, None)
    if current is None:
        return
    p, e, f = entry(current)
    prior_end = -1
    for s in it:
        q, qe, g = entry(s)
        if q < p:
            raise ValueError('Unsorted source VCF')
        yield f, (prior_end > p or q < e)
        prior_end = max(prior_end, e)
        p, e, f = q, qe, g
    yield f, prior_end > p


Row = namedtuple('Row', 'pos end alleles gt raw_gt block phased filt')
Support = namedtuple('Support', 'kind gt ps agrees context')
DNA = re.compile(r'[ACGT]+\Z')


def row(fields, sample):
    pos = int(fields[1]) - 1
    alleles = (fields[3].upper(), *fields[4].upper().split(','))
    form = dict(zip(fields[8].split(':'), fields[sample].split(':')))
    gt_text = form.get('GT', '.')
    phased = '|' in gt_text and '/' not in gt_text
    tokens = gt_text.split('|' if phased else '/')
    gt = tuple(map(int, tokens)) if len(tokens) == 2 and all(t.isdigit() for t in tokens) else None
    if gt is not None and max(gt) >= len(alleles):
        raise ValueError('Out-of-range GT allele index')
    ps = form.get('PS', '.')
    block = None
    if phased:
        if ps not in ('', '.'):
            block = 'PS:' + ps
        elif form.get('PID', '.') not in ('', '.') and form.get('PGT') == gt_text:
            block = 'PID:' + form['PID']
    return Row(pos, pos + len(alleles[0]), alleles, gt, gt_text, block, phased, fields[6])


class Continuity:
    """Do not link across an observed change of WGS phase block, even at an unscored het."""

    def __init__(self):
        self.label = None
        self.epoch = 0

    def observe(self, r):
        if r.gt is None or r.gt[0] == r.gt[1]:
            return None
        if not r.phased:
            if self.label == 'implicit':
                self.label = None
            return None
        label = r.block or 'implicit'
        if self.label != label:
            self.epoch += 1
            self.label = label
        return (label, self.epoch)


class Intervals:
    def __init__(self, entries):
        self.rows = list(entries)
        self.ends = [r[1] for r in self.rows]

    def contains(self, a, b):
        i = bisect_right(self.ends, a)
        return i < len(self.rows) and self.rows[i][0] <= a and b <= self.ends[i]

    def labels(self, a, b):
        labels = set()
        i = bisect_right(self.ends, a)
        while i < len(self.rows) and self.rows[i][0] < b:
            labels.update(self.rows[i][2].split(','))
            i += 1
        return labels


class Assembly:
    def __init__(self, ref, callable_regions, contexts, sv_status, rows):
        self.ref = ref
        self.callable = Intervals(callable_regions)
        self.contexts = Intervals(contexts)
        self.sv_status = sv_status
        self.calls = list(rows)
        self.ends = [r.end for r in self.calls]
        if any(r.gt is None or (k and self.calls[k - 1].end > r.pos) for k, r in enumerate(self.calls)):
            raise ValueError('Qualified assembly contains a missing or overlapping genotype')

    def evaluate(self, w, overlap):
        if overlap:
            return 'overlapping_wgs_records', None
        if w.gt is None:
            return 'missing_or_nondiploid_gt', None
        if w.filt not in ('PASS', '.'):
            return 'filtered_wgs', None
        if (
            any(not DNA.fullmatch(x) for x in w.alleles)
            or len(set(w.alleles)) != len(w.alleles)
            or any(abs(len(x) - len(w.alleles[0])) > 49 for x in w.alleles[1:])
        ):
            return 'outside_literal_small_alleles', None
        if w.pos < 0 or w.end > len(self.ref) or self.ref[w.pos : w.end] != w.alleles[0].encode():
            return 'native_ref_mismatch', None
        if not self.callable.contains(w.pos, w.end):
            return 'outside_single_callable_segment', None
        labels = self.contexts.labels(w.pos, w.end)
        if self.sv_status != 'compatible':
            labels.add('CONSENSUS_SV_UNAVAILABLE')
        ctx = ','.join(sorted(labels)) or 'NONE'
        i = bisect_right(self.ends, w.pos)
        a = self.calls[i] if i < len(self.calls) and self.calls[i].pos < w.end else None
        if a is None:
            # A shifted repeat indel or padded allele that overlaps a native call is unresolved.
            lo, hi = w.pos, w.end
            if any(len(x) != len(w.alleles[0]) for x in w.alleles[1:]):
                base = w.alleles[0].encode()
                for alt in w.alleles[1:]:
                    p, als = normalize(w.pos, [base, alt.encode()], self.ref)
                    lo, hi = min(lo, p), max(hi, p + len(als[0]))
            k = bisect_right(self.ends, lo)
            if not self.callable.contains(lo, hi) or (k < len(self.calls) and self.calls[k].pos < hi):
                return 'alternative_representation_or_edge', None
            return 'assessed', Support('CALLABLE_REF', (0, 0), None, w.gt == (0, 0), ctx)
        if a.pos != w.pos or a.alleles[0] != w.alleles[0]:
            return 'overlap_different_representation', None
        alleles = [a.alleles[x] for x in a.gt]
        if any(x not in w.alleles for x in alleles):
            if not all(len(x) == 1 for x in chain(a.alleles, w.alleles)):
                return 'nonprojectable_alternate', None
            return 'assessed', Support('SNP_ALT_CONFLICT', None, None, False, ctx)
        ag = tuple(w.alleles.index(x) for x in alleles)
        ps = a.block[3:] if a.phased and a.block and a.block.startswith('PS:') else None
        return 'assessed', Support('EXACT', ag, ps, sorted(ag) == sorted(w.gt), ctx)


def context_union(a, b):
    tags = (set(a.split(',')) | set(b.split(','))) - {'NONE'}
    return ','.join(sorted(tags)) or 'NONE'


def anchor(s, w):
    return bool(s and s.kind == 'EXACT' and s.agrees and s.ps and w.gt[0] != w.gt[1])


def variant_kind(alleles):
    sizes = {len(a) for a in alleles}
    if sizes == {1}:
        return 'SNP'
    return 'MNV' if len(sizes) == 1 else 'INDEL_OR_COMPLEX'
