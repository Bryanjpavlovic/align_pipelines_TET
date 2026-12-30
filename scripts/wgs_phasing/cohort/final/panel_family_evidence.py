"""Stream caller-aware family evidence without altering child GT or using truth.

GQ20 and positive minimum depth follow the existing GATK reference adapter.
GQ-derived weights are bounded evidence scores, not calibrated phase posteriors.
"""

from collections import Counter
from contextlib import ExitStack
from itertools import groupby
from pathlib import Path
import gzip
import json
import math
import re
import pysam

MIN_GQ = 20
MIN_DEPTH = 1
MAX_LOG10_ODDS = 6.0
DNA = re.compile(r"[ACGT]+", re.I)
SYMBOLIC = {"<*>", "<NON_REF>"}


def number(v):
    return isinstance(v, (int, float)) and not isinstance(v, bool) and math.isfinite(v)


def identity(h, sample, chrom, length):
    if list(h.header.samples) != [sample]:
        raise ValueError("Family sample mismatch: " + sample)
    if chrom not in h.header.contigs or h.header.contigs[chrom].length != length:
        raise ValueError("Family reference dictionary mismatch: " + sample)


def caller(h, spec):
    s = (str(h.header) + str(spec.get("caller", ""))).lower()
    return (
        "DeepVariant"
        if "deepvariant" in s
        else "GATK" if "gatk" in s or "haplotypecaller" in s else "unspecified"
    )


def isblock(r):
    return len(r.alts or ()) == 1 and r.alts[0] in SYMBOLIC


def spans(h, chrom, sequence):
    """Lookahead detects all within-file overlaps, including nested records."""
    it = iter(h.fetch(chrom))
    r = next(it, None)
    prior_start, prior_end = -1, -1
    while r is not None:
        nxt = next(it, None)
        if r.start < prior_start or r.start < 0 or (nxt is not None and nxt.start < r.start):
            raise ValueError("Negative or unsorted record coordinate")
        error = None
        if r.stop <= r.start or r.stop > len(sequence):
            error = "invalid_span"
        elif r.start < prior_end or (nxt is not None and nxt.start < r.stop):
            error = "overlapping_records_within_file"
        elif (
            not r.ref or not DNA.fullmatch(r.ref) or sequence[r.start : r.start + len(r.ref)] != r.ref.upper()
        ):
            error = "reference_allele_mismatch"
        elif isblock(r) and not DNA.fullmatch(sequence[r.start : r.stop]):
            error = "non_ACGT_reference_block"
        prior_start, prior_end = r.start, max(prior_end, r.stop)
        yield r, error
        r = nxt


class IntervalStream:
    def __init__(self, h, chrom, sequence):
        self.it = iter(spans(h, chrom, sequence))
        self.next = next(self.it, None)
        self.active, self.last = [], -1

    def overlapping(self, start, stop):
        if start < 0 or stop <= start or start < self.last:
            raise ValueError("Negative, empty or backwards query")
        self.last = start
        self.active = [(r, e) for r, e in self.active if r.stop > start]
        while self.next is not None and self.next[0].start < stop:
            r, e = self.next
            if r.stop > start:
                self.active.append((r, e))
            self.next = next(self.it, None)
        return [(r, e) for r, e in self.active if r.start < stop and r.stop > start]


def decode(r, sample, kind, target, seq, source):
    g, block = r.samples[sample], isblock(r)
    cls = kind + (
        "_reference_block"
        if block
        else "_explicit_reference" if tuple(r.filter) == ("RefCall",) else "_explicit_variant"
    )
    evidence = dict(
        source=source,
        record_id=[source, r.contig, r.pos, r.stop],
        record_start=r.start,
        record_end=r.stop,
        caller=kind,
        **{"class": cls},
        gt=list(g.get("GT") or ()),
        gq=g.get("GQ"),
        dp=g.get("DP"),
        min_dp=g.get("MIN_DP"),
        pl=g.get("PL"),
        ad=g.get("AD"),
        filter=list(r.filter)
    )

    def reject(reason):
        return None, dict(evidence, reason=reason)

    gt = tuple(g.get("GT") or ())
    if len(gt) != 2 or any(x is None for x in gt):
        return reject("missing_or_nondiploid_GT")
    if any(type(x) is not int or x < 0 or x >= len(r.alleles) for x in gt):
        return reject("invalid_GT_allele")
    if block:
        # END is reserved by pysam; stop alone does not prove END was supplied.
        ends = [x[4:] for x in str(r).split("\t")[7].split(";") if x.startswith("END=")]
        if len(ends) != 1 or not ends[0].isdigit() or int(ends[0]) != r.stop:
            return reject("missing_or_invalid_END")
        if len(r.ref) != 1 or gt != (0, 0) or not (r.start <= target.start and r.stop >= target.stop):
            return reject("invalid_reference_block")
        # Whole-block reference content is validated once by spans(), not
        # rescanned for every child marker sharing this reference block.
        if tuple(r.filter) not in ((), ("PASS",)):
            return reject("filtered_reference_block")
        if not tuple(r.filter) and kind not in ("DeepVariant", "GATK"):
            return reject("unknown_caller_empty_filter")
        if not number(g.get("MIN_DP")) or g["MIN_DP"] < MIN_DEPTH:
            return reject("missing_or_low_MIN_DP")
        if "DP" in r.format and (not number(g.get("DP")) or g["DP"] < MIN_DEPTH):
            return reject("missing_or_low_DP")
    else:
        real = tuple(a for a in r.alleles if a not in SYMBOLIC)
        if any(a in SYMBOLIC for a in r.alleles[:-1]):
            return reject("nonterminal_symbolic_placeholder")
        if len(real) != 2 or any(not DNA.fullmatch(a) for a in real):
            return reject("multiallelic_or_symbolic_variant")
        if r.pos != target.pos or real != tuple(target.alleles) or r.stop != target.stop:
            return reject("overlap_or_representation_mismatch")
        if any(r.alleles[x] in SYMBOLIC for x in gt):
            return reject("symbolic_genotype")
        allowed = tuple(r.filter) == ("PASS",) or (
            kind == "DeepVariant" and tuple(r.filter) == ("RefCall",) and gt == (0, 0)
        )
        if not allowed:
            return reject("filtered_explicit_genotype")
        if not number(g.get("DP")) or g["DP"] < MIN_DEPTH:
            return reject("missing_or_low_DP")
    if not number(g.get("GQ")) or g["GQ"] < MIN_GQ:
        return reject("missing_or_low_GQ")
    pl_error = 0.0
    if "PL" in r.format:
        pl, n = g.get("PL"), len(r.alleles)
        if (
            not isinstance(pl, tuple)
            or len(pl) != n * (n + 1) // 2
            or any(type(x) is not int or x < 0 for x in pl)
            or min(pl) != 0
        ):
            return reject("malformed_PL")
        lo, hi = sorted(gt)
        if pl[hi * (hi + 1) // 2 + lo] != 0 or sum(x == 0 for x in pl) != 1:
            return reject("PL_disagrees_or_ambiguous_GT")
        likelihoods = [10.0 ** (-v / 10.0) for v in pl]
        pl_error = sum(v for i, v in enumerate(likelihoods) if i != hi * (hi + 1) // 2 + lo) / sum(
            likelihoods
        )
        if pl_error > 10.0 ** (-MIN_GQ / 10.0):
            return reject("low_PL_genotype_confidence")
    if "AD" in r.format:
        ad = g.get("AD")
        if (
            not isinstance(ad, tuple)
            or len(ad) != len(r.alleles)
            or any(type(x) is not int or x < 0 for x in ad)
            or sum(ad) < 1
        ):
            return reject("malformed_or_empty_AD")
    return gt, dict(
        evidence,
        reason="accepted",
        genotype_error_bound=max(pl_error, 10.0 ** (-min(float(g["GQ"]), 60.0) / 10.0)),
    )


class GenotypeReader:
    def __init__(self, spec, chrom, reference, sequence, stack):
        if Path(spec["reference"]).resolve() != Path(reference).resolve():
            raise ValueError("Declared family reference mismatch")
        self.sample, self.seq, self.streams, self.counts = spec["sample"], sequence, [], Counter()
        for k in ("vcf", "gvcf"):
            h = stack.enter_context(pysam.VariantFile(str(spec[k])))
            identity(h, self.sample, chrom, len(sequence))
            self.streams.append(
                (str(Path(spec[k]).resolve()), caller(h, spec), IntervalStream(h, chrom, sequence))
            )

    def lookup(self, target):
        candidates = []
        for path, kind, stream in self.streams:
            overlaps = stream.overlapping(target.start, target.stop)
            if len(overlaps) > 1:
                candidates.append(
                    (None, {"reason": "overlapping_records", "class": "conflict", "source": path})
                )
                continue
            for r, error in overlaps:
                candidates.append(
                    (None, {"reason": error, "class": "invalid_record", "source": path})
                    if error
                    else decode(r, self.sample, kind, target, self.seq, path)
                )
        if not candidates:
            result = None, {"reason": "no_record_or_reference_coverage", "class": "missing"}
        elif any(g is None for g, e in candidates):
            result = next(x for x in candidates if x[0] is None)
        elif len(candidates) == 2:
            (g1, e1), (g2, e2) = candidates
            b1, b2 = "reference_block" in e1["class"], "reference_block" in e2["class"]
            if b1 or b2 or sorted(g1) != sorted(g2):
                result = None, {
                    "reason": "conflicting_VCF_gVCF_records",
                    "class": "conflict",
                    "records": [e1, e2],
                }
            else:
                # Native explicit variants occur in both products. They are one
                # observation, not independent evidence; retain the larger error
                # estimate across both GQ and PL, with both provenance IDs.
                result = g1, dict(
                    max((e1, e2), key=lambda e: e["genotype_error_bound"]),
                    corroborating_records=[e1, e2],
                    record_ids=[e1["record_id"], e2["record_id"]],
                )
        else:
            result = candidates[0]
        self.counts[result[1]["class"] + ":" + result[1]["reason"]] += 1
        return result


def transmissions(child, mother=None, father=None):
    if mother is None and father is None:
        return set()
    return {
        (m, f)
        for m in (mother if mother is not None else (0, 1))
        for f in (father if father is not None else (0, 1))
        if sorted((m, f)) == sorted(child)
    }


def build_family(spec, chrom, reference, master, output_dir, *, emit_all_records=True):
    """Return family map, informative anchor details, and source audit metrics.

    Accepts a spec dict or its JSON path. Reference is an indexed FASTA path;
    master must equal the current child VCF. Missing supplied parents stay
    unknown, and unsupported grandparent roles fail rather than becoming parents.
    """
    if isinstance(spec, (str, Path)):
        spec = json.loads(Path(spec).read_text())
    roles = spec["roles"]
    if (
        spec.get("target", "child") != "child"
        or "child" not in roles
        or not set(roles) <= {"child", "mother", "father"}
        or len(roles) < 2
    ):
        raise ValueError("Only declared direct child/mother/father roles supported")
    if len({r["sample"] for r in roles.values()}) != len(roles):
        raise ValueError("Family roles require distinct samples")
    if Path(spec["reference"]).resolve() != Path(reference).resolve():
        raise ValueError("Family reference mismatch")
    if Path(roles["child"]["vcf"]).resolve() != Path(master).resolve():
        raise ValueError("Child VCF must equal unchanged current master")
    outdir = Path(output_dir)
    outdir.mkdir(parents=True, exist_ok=True)
    counts, details, phase = Counter(), {}, {}
    with ExitStack() as stack:
        fa = stack.enter_context(pysam.FastaFile(str(reference)))
        seq = fa.fetch(chrom).upper()
        h = stack.enter_context(pysam.VariantFile(str(master)))
        identity(h, roles["child"]["sample"], chrom, len(seq))
        readers = {role: GenotypeReader(s, chrom, reference, seq, stack) for role, s in roles.items()}
        out = stack.enter_context(gzip.open(outdir / "transmissions.tsv.gz", "wt"))
        out.write(
            "chrom\tpos\tref\talt\tstatus\tmaternal_allele\tpaternal_allele\torientation_error_bound\trole_evidence_json\n"
        )
        previous = -1
        for pos, batch in groupby(h.fetch(chrom), lambda r: r.pos):
            group = list(batch)
            if pos < previous or pos < 1:
                raise ValueError("Negative or unsorted master coordinate")
            previous = pos
            for t in group:
                counts["master_records"] += 1
                evidence, pairs, bound = {}, set(), None
                if (
                    len(group) != 1
                    or len(t.alleles) != 2
                    or t.alleles[0] == t.alleles[1]
                    or any(not DNA.fullmatch(a) for a in t.alleles)
                ):
                    status = "duplicate_or_ineligible_master"
                elif t.stop > len(seq) or seq[t.start : t.start + len(t.ref)] != t.ref.upper():
                    raise ValueError("Master reference allele mismatch")
                else:
                    calls = {}
                    for role, reader in readers.items():
                        calls[role], evidence[role] = reader.lookup(t)
                    if any(v is None for v in calls.values()):
                        status = "unknown_or_rejected_genotype"
                    else:
                        counts["jointly_callable"] += 1
                        pairs = transmissions(calls["child"], calls.get("mother"), calls.get("father"))
                        status = (
                            "inconsistent"
                            if not pairs
                            else "ambiguous" if len(pairs) > 1 else "unique_transmission"
                        )
                        if len(pairs) == 1 and set(calls["child"]) == {0, 1}:
                            m, f = next(iter(pairs))
                            # Union bound does not require independence of GT errors.
                            bound = min(0.5, sum(e["genotype_error_bound"] for e in evidence.values()))
                            score = min(MAX_LOG10_ODDS, math.log10((1.0 - bound) / bound))
                            key = (t.pos, t.ref, t.alts[0])
                            phase[key] = ("FAMILY_REPAIRED:" + chrom, m, "FAMILY_REPAIRED")
                            details[key] = dict(
                                maternal_allele=m,
                                paternal_allele=f,
                                orientation_log10_odds=score,
                                orientation_error_bound=bound,
                                roles=evidence,
                                pedigree="declared_not_genetically_confirmed",
                            )
                            counts["informative_heterozygotes"] += 1
                counts[status] += 1
                pair = next(iter(pairs)) if len(pairs) == 1 else (".", ".")
                if emit_all_records or bound is not None:
                    out.write(
                        "\t".join(
                            map(
                                str,
                                (
                                    chrom,
                                    pos,
                                    t.ref,
                                    ",".join(t.alts or (".",)),
                                    status,
                                    *pair,
                                    bound if bound is not None else ".",
                                    json.dumps(evidence, sort_keys=True, separators=(",", ":")),
                                ),
                            )
                        )
                        + "\n"
                    )
        metrics = dict(
            counts,
            roles={r: dict(v.counts) for r, v in readers.items()},
            assigned_sites=len(phase),
            policy=dict(
                min_gq=MIN_GQ,
                min_depth=MIN_DEPTH,
                maximum_orientation_log10_odds=MAX_LOG10_ODDS,
                basis="Existing GATK reference adapter GQ20 and positive-depth requirements",
            ),
            pedigree="declared_not_genetically_confirmed",
            held_relationships=spec.get("held_relationships", []),
            incompatible_fraction=(
                counts["inconsistent"] / counts["jointly_callable"] if counts["jointly_callable"] else None
            ),
            interpretation="Maternal allele first in child; child genotypes unchanged",
            transmission_export=(
                "all_records" if emit_all_records else "informative_heterozygous_anchors_only"
            ),
            limitations=[
                "No multigeneration inference",
                "GQ bounds are weights, not calibrated phase probabilities",
            ],
        )
        (outdir / "metrics.json").write_text(json.dumps(metrics, indent=2, sort_keys=True) + "\n")
    return phase, details, metrics
