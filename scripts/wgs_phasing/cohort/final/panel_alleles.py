"""Frozen scoring primitives from the November 29 Session01 continuation.

Selected routines from assembly_evidence/frozen_score.py, calls.py and
frozen_io.py. Their overlap, allele, callable reference and continuity
logic is retained to make December comparisons on the original terms.
All local coordinates are zero-based half-open.
"""

from bisect import bisect_right
from collections import namedtuple
import re


def with_overlap(source):
    """Flag every record touching another WGS REF span without buffering a whole chromosome."""
    it = iter(source)

    def entry(s):
        f = s.split("\t")
        p = int(f[1]) - 1
        end = p + len(f[3])
        if "<" in f[4]:
            match = re.search(r"(?:^|;)END=(\d+)(?:;|$)", f[7])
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
            raise ValueError("Unsorted source VCF")
        yield f, (prior_end > p or q < e)
        prior_end = max(prior_end, e)
        p, e, f = q, qe, g
    yield f, prior_end > p


Row = namedtuple("Row", "pos end alleles gt raw_gt block phased filt")
Support = namedtuple("Support", "kind gt ps agrees context")
DNA = re.compile(r"[ACGT]+\Z")


def row(fields, sample):
    pos = int(fields[1]) - 1
    alleles = (fields[3].upper(), *fields[4].upper().split(","))
    form = dict(zip(fields[8].split(":"), fields[sample].split(":")))
    gt_text = form.get("GT", ".")
    phased = "|" in gt_text and "/" not in gt_text
    tokens = gt_text.split("|" if phased else "/")
    gt = tuple(map(int, tokens)) if len(tokens) == 2 and all(t.isdigit() for t in tokens) else None
    if gt is not None and max(gt) >= len(alleles):
        raise ValueError("Out-of-range GT allele index")
    ps = form.get("PS", ".")
    block = None
    if phased:
        if ps not in ("", "."):
            block = "PS:" + ps
        elif form.get("PID", ".") not in ("", ".") and form.get("PGT") == gt_text:
            block = "PID:" + form["PID"]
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
            if self.label == "implicit":
                self.label = None
            return None
        label = r.block or "implicit"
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
            labels.update(self.rows[i][2].split(","))
            i += 1
        return labels
