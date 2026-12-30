#!/usr/bin/env python3
"""Stream a native-reference VCF into descriptive, non-destructive QC reports.

Requires pysam and an existing indexed FASTA. No source indexes or data are
created/modified. Findings do not constitute an accuracy benchmark or a
karyotype diagnosis; output flags identify observations needing review.
"""
from __future__ import annotations

import argparse
import bisect
from collections import Counter, OrderedDict
import json
import math
import os
from pathlib import Path
import re
import sys
from datetime import datetime, timezone

import pysam


SCHEMA = "native_variant_audit_v1"
GQ_EDGES = [0, 10, 20, 30, 40, 50, 60, 99]
DP_EDGES = [0, 5, 10, 20, 30, 40, 60, 100, 200, 500]
FRACTION_EDGES = [0, .1, .2, .3, .4, .5, .6, .7, .8, .9, 1.000000001]


def histogram(edges):
    return {"lower_edges": edges, "counts": [0] * len(edges), "missing": 0,
            "invalid": 0, "observed": 0, "sum": 0.0, "min": None, "max": None}


def add_histogram(target, value):
    if value is None:
        target["missing"] += 1
        return
    if isinstance(value, (tuple, list)):
        if len(value) != 1:
            target["invalid"] += 1
            return
        value = value[0]
    if value is None:
        target["missing"] += 1
        return
    if not isinstance(value, (int, float)) or not math.isfinite(value) or value < 0:
        target["invalid"] += 1
        return
    index = bisect.bisect_right(target["lower_edges"], value) - 1
    if index < 0:
        target["invalid"] += 1
        return
    target["counts"][index] += 1
    target["observed"] += 1
    target["sum"] += value
    target["min"] = value if target["min"] is None else min(value, target["min"])
    target["max"] = value if target["max"] is None else max(value, target["max"])


def variant_type(ref, alts):
    if not alts:
        return "NO_ALT"
    if any(a == "*" or a.startswith("<") or "[" in a or "]" in a for a in alts):
        return "SYMBOLIC"
    if any(set(a.upper()) - set("ACGT") for a in (ref,) + tuple(alts)):
        return "NONCANONICAL"
    sizes = [len(a) for a in alts]
    if len(ref) == 1 and all(n == 1 for n in sizes):
        return "SNP"
    if all(n != len(ref) for n in sizes):
        return "INDEL"
    if all(n == len(ref) for n in sizes):
        return "MNV"
    return "MIXED"


def genotype_class(gt, allele_count):
    if gt is None or len(gt) == 0 or all(a is None for a in gt):
        return "missing"
    if any(a is not None and (not isinstance(a, int) or a < 0 or a >= allele_count) for a in gt):
        return "invalid_allele_index"
    if any(a is None for a in gt):
        return "partially_missing"
    if len(gt) == 1:
        return "haploid_ref" if gt[0] == 0 else "haploid_alt"
    prefix = "diploid" if len(gt) == 2 else "polyploid"
    if len(set(gt)) > 1:
        return prefix + "_het"
    return prefix + ("_hom_ref" if gt[0] == 0 else "_hom_alt")


def ad_metrics(ad, gt, allele_count):
    """Return depth fractions using allele indices, including multiallelic GTs."""
    if ad is None:
        return {"status": "missing"}
    if not isinstance(ad, (tuple, list)) or len(ad) != allele_count:
        return {"status": "invalid_cardinality"}
    if any(x is None for x in ad):
        return {"status": "partially_missing"}
    if any(not isinstance(x, int) or x < 0 for x in ad):
        return {"status": "invalid_depth"}
    total = sum(ad)
    if total == 0:
        return {"status": "zero_total"}
    result = {"status": "valid", "total": total, "alternate_fraction": sum(ad[1:]) / total}
    if gt and all(a is not None and isinstance(a, int) and 0 <= a < allele_count for a in gt):
        called = set(gt)
        result["uncalled_allele_fraction"] = sum(n for a, n in enumerate(ad) if a not in called) / total
        if len(gt) == 2 and len(called) == 2:
            pair_depth = sum(ad[a] for a in called)
            if pair_depth:
                result["minor_called_allele_fraction"] = min(ad[a] for a in called) / pair_depth
    return result


class ReferenceCache:
    """A bounded LRU of FASTA sequence blocks; never loads a chromosome."""
    def __init__(self, fasta, block_size=1024 * 1024, max_blocks=4):
        self.fasta = fasta
        self.block_size = block_size
        self.max_blocks = max_blocks
        self.cache = OrderedDict()
        self.lengths = dict(zip(fasta.references, fasta.lengths))

    def fetch(self, contig, start, end):
        if contig not in self.lengths:
            raise KeyError(contig)
        if start < 0 or end > self.lengths[contig] or end < start:
            raise ValueError("Reference coordinates outside FASTA")
        # Long REF alleles already occupy record-sized memory; avoid populating
        # dozens of cached blocks for this uncommon case.
        if end - start > self.block_size * 2:
            return self.fasta.fetch(contig, start, end).upper()
        pieces = []
        for number in range(start // self.block_size, (end - 1) // self.block_size + 1):
            key = (contig, number)
            if key not in self.cache:
                left = number * self.block_size
                self.cache[key] = self.fasta.fetch(contig, left, min(left + self.block_size, self.lengths[contig])).upper()
                if len(self.cache) > self.max_blocks:
                    self.cache.popitem(last=False)
            self.cache.move_to_end(key)
            left = number * self.block_size
            pieces.append(self.cache[key][max(0, start - left):min(self.block_size, end - left)])
        return "".join(pieces)


class PloidyModel:
    def __init__(self, manifest, lengths, sex):
        if manifest.get("coordinate_convention") != "0-based half-open":
            raise ValueError("Reference manifest must declare 0-based half-open coordinates")
        self.sex = sex
        self.x, self.y, self.mt = (manifest[k] for k in ("x_contig", "y_contig", "mt_contig"))
        self.autosomes = set(manifest["autosomes"])
        self.lengths = lengths
        self.pars = manifest["par_intervals"]
        roles = list(self.autosomes) + [self.x, self.y, self.mt]
        if len(set(roles)) != len(roles) or any(c not in lengths for c in roles):
            raise ValueError("Reference contig roles overlap or are absent from FASTA")
        for chrom in (self.x, self.y):
            if chrom not in self.pars:
                raise ValueError("Reference manifest is missing explicit X/Y PAR intervals")
            previous = 0
            for span in self.pars[chrom]:
                if len(span) != 2 or not all(isinstance(x, int) for x in span):
                    raise ValueError("Invalid PAR interval")
                start, end = span
                if not 0 <= start < end <= lengths[chrom] or start < previous:
                    raise ValueError("PAR intervals must be ordered, in bounds, and nonoverlapping")
                previous = end

    def expected(self, record, kind):
        chrom = record.contig
        if chrom not in self.lengths:
            return None, "unknown_contig"
        if chrom in self.autosomes:
            return 2, "autosome"
        if chrom == self.mt:
            return 1, "mitochondria"
        if chrom not in (self.x, self.y):
            return None, "unassigned_contig"
        if self.sex == "female":
            return (2, "female_x") if chrom == self.x else (0, "female_y")
        start, end = record.start, record.start + len(record.ref)
        # A sequence insertion lies after its anchor; include the right flank
        # when deciding whether that insertion touches a PAR boundary.
        if kind in ("INDEL", "MIXED") and any(len(a) > len(record.ref) for a in record.alts or ()):
            end = min(self.lengths[chrom], end + 1)
        if kind == "SYMBOLIC":
            end = max(end, record.stop)
        if any(start < boundary < end for span in self.pars[chrom] for boundary in span):
            return None, "par_boundary_ambiguous"
        within = any(left <= start and end <= right for left, right in self.pars[chrom])
        if within:
            return (2, "male_x_par") if chrom == self.x else (0, "masked_y_par")
        return 1, "male_x_nonpar" if chrom == self.x else "male_y_nonpar"


def ploidy_observation(expected, region, gt, gt_class):
    if expected is None:
        return region
    if gt_class in ("missing", "partially_missing", "invalid_allele_index"):
        return "not_fully_called"
    if expected == 0:
        return "called_in_excluded_region"
    if expected == 1 and len(gt) == 2:
        return "diploid_homozygous_haploid_equivalent" if len(set(gt)) == 1 else "heterozygous_in_haploid_region"
    if len(gt) == expected:
        return "expected_representation"
    return "unexpected_allele_count"


def new_metrics():
    return {"records": 0, "gq": histogram(GQ_EDGES), "dp": histogram(DP_EDGES),
            "ad_status": Counter(), "ad_total": histogram(DP_EDGES),
            "ad_alternate_fraction": histogram(FRACTION_EDGES),
            "ad_minor_called_allele_fraction": histogram(FRACTION_EDGES),
            "ad_uncalled_allele_fraction": histogram(FRACTION_EDGES)}


def fill_metrics(metrics, sample, ad):
    metrics["records"] += 1
    add_histogram(metrics["gq"], sample.get("GQ"))
    add_histogram(metrics["dp"], sample.get("DP"))
    metrics["ad_status"][ad["status"]] += 1
    for key, source in (("ad_total", "total"), ("ad_alternate_fraction", "alternate_fraction"),
                        ("ad_minor_called_allele_fraction", "minor_called_allele_fraction"),
                        ("ad_uncalled_allele_fraction", "uncalled_allele_fraction")):
        add_histogram(metrics[key], ad.get(source))


def new_counts():
    return {"records": 0, "variant_types": Counter(), "filter_status": Counter(),
            "filter_names": Counter(), "genotype_classes": Counter(), "ploidy_observations": Counter(),
            "pass_ploidy_observations": Counter(), "expected_ploidy_regions": Counter(),
            "pass_called_nonreference_biallelic_snp_titv": Counter(), "all_biallelic_snp_titv": Counter()}


def filter_status(record):
    values = set(record.filter.keys())
    if not values:
        return "UNSET"
    if values == {"PASS"}:
        return "PASS"
    return "FILTERED"


def titv(ref, alt):
    if ref == alt:
        return "identical_alleles"
    return "transitions" if (ref, alt) in {("A", "G"), ("G", "A"), ("C", "T"), ("T", "C")} else "transversions"


def update_counts(counts, record, kind, filt, gt_class, region, observation, gt):
    counts["records"] += 1
    counts["variant_types"][kind] += 1
    counts["filter_status"][filt] += 1
    counts["filter_names"].update(record.filter.keys() or ["."])
    counts["genotype_classes"][gt_class] += 1
    counts["expected_ploidy_regions"][region] += 1
    counts["ploidy_observations"][observation] += 1
    if filt == "PASS":
        counts["pass_ploidy_observations"][observation] += 1
    if kind == "SNP" and len(record.alts or ()) == 1:
        change = titv(record.ref.upper(), record.alts[0].upper())
        counts["all_biallelic_snp_titv"][change] += 1
        if filt == "PASS" and gt_class not in ("missing", "partially_missing", "invalid_allele_index") and any(a > 0 for a in gt):
            counts["pass_called_nonreference_biallelic_snp_titv"][change] += 1


def file_info(path):
    p = Path(path).resolve(strict=True)
    st = p.stat()
    return {"path": str(p), "bytes": st.st_size, "mtime_ns": st.st_mtime_ns}


def add_ratios(counts):
    for name in ("all_biallelic_snp_titv", "pass_called_nonreference_biallelic_snp_titv"):
        counts[name]["ratio"] = counts[name].get("transitions", 0) / counts[name]["transversions"] if counts[name].get("transversions", 0) else None


def audit(args):
    if not re.fullmatch(r"[A-Za-z0-9_.-]+", args.sample):
        raise ValueError("Sample must be a filename-safe identifier")
    paths = {key: file_info(getattr(args, key)) for key in ("vcf", "reference", "reference_manifest")}
    reference = Path(paths["reference"]["path"])
    index = Path(str(reference) + ".fai")
    if not index.is_file():
        raise ValueError(f"An existing FASTA index is required; this audit never creates source indexes: {index}")
    paths["reference_index"] = file_info(index)
    if reference.name.endswith((".gz", ".bgz")) and not Path(str(reference) + ".gzi").is_file():
        raise ValueError("Compressed FASTA requires an existing .gzi index")
    manifest_bytes = Path(paths["reference_manifest"]["path"]).read_bytes()
    manifest = json.loads(manifest_bytes)
    result = {"schema": SCHEMA, "sample": args.sample, "sex_for_ploidy": args.sex,
              "species": manifest.get("species"), "assembly": manifest.get("assembly"),
              "started_utc": datetime.now(timezone.utc).isoformat(), "inputs": paths,
              "totals": new_counts(), "per_contig": {}, "all_records_metrics": new_metrics(),
              "pass_biallelic_called_strata": {}, "reference_validation": {
                  "checked_records": 0, "matched_records": 0, "mismatched_records": 0,
                  "unknown_contig_records": 0, "out_of_bounds_records": 0, "examples": []},
              "record_order": {"decreasing_position_records": 0, "revisited_contigs": 0,
                               "adjacent_same_position_records": 0}, "pass_ploidy_examples": [], "flags": [],
              "interpretation": "Descriptive QC, not independent accuracy validation; no variants or genotypes were changed.",
              "metric_definitions": {
                  "filters": "PASS is literal PASS; unset '.' is separate and is never counted as PASS.",
                  "record_type": "Per-record allele classification; multiallelic records are counted once. MIXED has same-length and length-changing ALT alleles; MNV is equal-length substitution longer than one base.",
                  "histograms": "Each bin includes its lower edge and excludes the next edge; last bin is unbounded. Missing/invalid values are separate; no stored individual observations.",
                  "strata": "Only literal PASS, fully called, biallelic sequence SNP/INDEL records; grouped by record type and observed GT class. Hom-ref records are kept separate from nonreference genotypes.",
                  "ad_alternate_fraction": "Sum of all ALT AD divided by total AD; for biallelic records this is AD[1]/sum(AD).",
                  "ad_minor_called_allele_fraction": "For fully called diploid heterozygotes, minimum AD among the two called alleles divided by their summed AD. Multiallelic GT indices are honored; other alleles excluded from this denominator.",
                  "ad_uncalled_allele_fraction": "AD for all allele indices absent from a fully called GT divided by total AD.",
                  "ploidy": "Manifest PAR coordinates, declared sex, and REF span determine expected ploidy. Insertion right flank and symbolic END are included for boundary checks. Boundary-spanning events are ambiguous. Diploid homozygous GT in haploid regions is a haploid-equivalent representation, separately counted rather than called a heterozygous error.",
                  "titv": "Biallelic single-base A/C/G/T records only. Primary group additionally requires PASS, fully called and at least one nonreference allele. All-record Ti/Tv includes filtered/missing/hom-ref records and is labeled separately.",
                  "ref_validation": "Every record REF is compared to indexed FASTA at POS; this does not verify all unvisited reference bases or truth of ALT/genotype."},
              "limitations": ["No truth callset or independent assay is supplied; precision/recall and switch error are not measured.",
                              "No universal QC acceptance thresholds are imposed; flags require investigation rather than automatic sample rejection.",
                              "Aggregate ploidy/coverage observations do not establish karyotype or distinguish biological mosaicism from mapping/calling artifacts.",
                              "No VCF/BAM rewriting, ancestry inference, contamination estimation, or new variant calling is performed.",
                              "AD histograms reflect caller-reported allele depths; no BAM pileup or base-level recalculation is performed."]}
    with pysam.FastaFile(str(reference)) as fasta, pysam.VariantFile(paths["vcf"]["path"]) as vcf:
        if args.sample not in vcf.header.samples:
            raise ValueError(f"Requested sample {args.sample!r} absent from VCF samples {list(vcf.header.samples)}")
        lengths = dict(zip(fasta.references, fasta.lengths))
        if manifest.get("lengths") != lengths:
            raise ValueError("FASTA index contigs/lengths disagree with reference manifest")
        for c in vcf.header.contigs:
            declared = vcf.header.contigs[c].length
            if c in lengths and declared is not None and declared != lengths[c]:
                raise ValueError(f"VCF header/FASTA contig length disagreement: {c}")
        model, cache = PloidyModel(manifest, lengths, args.sex), ReferenceCache(fasta)
        last_chrom, last_pos, seen = None, None, set()
        for record in vcf:
            sample = record.samples[args.sample]
            gt = sample.get("GT")
            kind, filt = variant_type(record.ref, record.alts), filter_status(record)
            gt_class = genotype_class(gt, len(record.alleles))
            expected, region = model.expected(record, kind)
            observation = ploidy_observation(expected, region, gt, gt_class)
            contig_counts = result["per_contig"].setdefault(record.contig, new_counts())
            for counts in (result["totals"], contig_counts):
                update_counts(counts, record, kind, filt, gt_class, region, observation, gt)
            if filt == "PASS" and observation in ("heterozygous_in_haploid_region", "unexpected_allele_count", "called_in_excluded_region") and len(result["pass_ploidy_examples"]) < 20:
                result["pass_ploidy_examples"].append({"contig": record.contig, "position1": record.pos,
                                                       "gt": gt, "expected_ploidy": expected,
                                                       "region": region, "observation": observation})
            ad = ad_metrics(sample.get("AD"), gt, len(record.alleles))
            fill_metrics(result["all_records_metrics"], sample, ad)
            if filt == "PASS" and kind in ("SNP", "INDEL") and len(record.alts or ()) == 1 and gt_class not in ("missing", "partially_missing", "invalid_allele_index"):
                key = f"{kind}:{gt_class}"
                fill_metrics(result["pass_biallelic_called_strata"].setdefault(key, new_metrics()), sample, ad)
            if record.contig == last_chrom:
                result["record_order"]["decreasing_position_records"] += int(record.pos < last_pos)
                result["record_order"]["adjacent_same_position_records"] += int(record.pos == last_pos)
            elif record.contig in seen:
                result["record_order"]["revisited_contigs"] += 1
            seen.add(record.contig)
            last_chrom, last_pos = record.contig, record.pos
            rv = result["reference_validation"]
            issue, observed = None, None
            try:
                observed = cache.fetch(record.contig, record.start, record.start + len(record.ref))
                rv["checked_records"] += 1
                if observed == record.ref.upper():
                    rv["matched_records"] += 1
                else:
                    rv["mismatched_records"] += 1
                    issue = "REF_MISMATCH"
            except KeyError:
                rv["unknown_contig_records"] += 1
                issue = "UNKNOWN_CONTIG"
            except ValueError:
                rv["out_of_bounds_records"] += 1
                issue = "OUT_OF_BOUNDS"
            if issue and len(rv["examples"]) < 20:
                rv["examples"].append({"issue": issue, "contig": record.contig, "position1": record.pos,
                                       "ref_prefix": record.ref[:100], "fasta_prefix": observed[:100] if observed else observed,
                                       "ref_length": len(record.ref)})
            if result["totals"]["records"] % 1000000 == 0:
                print(f"{args.sample}: audited {result['totals']['records']:,} VCF records", file=sys.stderr, flush=True)
    for key, info in paths.items():
        if file_info(info["path"]) != info:
            raise ValueError(f"Input changed during audit: {key}")
    for counts in [result["totals"], *result["per_contig"].values()]:
        add_ratios(counts)
    rv = result["reference_validation"]
    for key in ("mismatched_records", "unknown_contig_records", "out_of_bounds_records"):
        if rv[key]:
            result["flags"].append({"code": "reference_" + key, "count": rv[key], "action": "Resolve reference/VCF compatibility before using this callset."})
    for key in ("heterozygous_in_haploid_region", "unexpected_allele_count", "called_in_excluded_region"):
        count = result["totals"]["pass_ploidy_observations"].get(key, 0)
        if count:
            result["flags"].append({"code": "pass_" + key, "count": count, "action": "Review affected regions and caller ploidy handling; this is not a karyotype diagnosis."})
    for key in ("decreasing_position_records", "revisited_contigs"):
        if result["record_order"][key]:
            result["flags"].append({"code": key, "count": result["record_order"][key], "action": "Review coordinate order before indexed downstream analysis."})
    if result["totals"]["records"] == 0:
        result["flags"].append({"code": "empty_callset", "count": 0, "action": "Confirm the intended callset was supplied."})
    result["finished_utc"] = datetime.now(timezone.utc).isoformat()
    return result


def atomic_text(path, text):
    partial = path.with_name(path.name + f".partial.{os.getpid()}")
    try:
        with partial.open("x") as handle:
            handle.write(text)
            handle.flush()
            os.fsync(handle.fileno())
        os.replace(partial, path)
    finally:
        partial.unlink(missing_ok=True)


def write_reports(result, output_dir):
    out = Path(output_dir).resolve()
    out.mkdir(parents=True, exist_ok=True)
    stem = result["sample"] + ".variant_audit"
    outputs = {suffix: out / (stem + suffix) for suffix in (".json", ".tsv", ".md")}
    protected = {Path(x["path"]) for x in result["inputs"].values()}
    if any(p.resolve() in protected for p in outputs.values()):
        raise ValueError("Report output would replace an input")
    t = result["totals"]
    rows = ["contig\trecords\tPASS\tFILTERED\tUNSET\tSNP\tINDEL\tMNV\tMIXED\tSYMBOLIC\tmissing_GT\tpartial_GT\tPASS_called_SNP_TiTv\tPASS_haploid_heterozygotes\tPASS_haploid_equivalent_diploid_homozygotes"]
    for c, v in [("ALL", t), *result["per_contig"].items()]:
        fields = [c, v["records"], *(v["filter_status"].get(k, 0) for k in ("PASS", "FILTERED", "UNSET")),
                  *(v["variant_types"].get(k, 0) for k in ("SNP", "INDEL", "MNV", "MIXED", "SYMBOLIC")),
                  v["genotype_classes"].get("missing", 0), v["genotype_classes"].get("partially_missing", 0),
                  v["pass_called_nonreference_biallelic_snp_titv"]["ratio"],
                  v["pass_ploidy_observations"].get("heterozygous_in_haploid_region", 0),
                  v["pass_ploidy_observations"].get("diploid_homozygous_haploid_equivalent", 0)]
        rows.append("\t".join("NA" if x is None else str(x) for x in fields))
    rv = result["reference_validation"]
    lines = [f"# {result['sample']} native variant QC", "", "Descriptive QC only; no variants/genotypes were changed and no independent accuracy benchmark was performed.", "",
             f"- Records: {t['records']:,}; literal PASS: {t['filter_status'].get('PASS', 0):,}; filtered: {t['filter_status'].get('FILTERED', 0):,}; unset FILTER: {t['filter_status'].get('UNSET', 0):,}.",
             f"- REF matches: {rv['matched_records']:,}/{rv['checked_records']:,} checked; mismatches: {rv['mismatched_records']:,}; unknown-contig/out-of-bounds records: {rv['unknown_contig_records'] + rv['out_of_bounds_records']:,}.",
             f"- PASS called nonreference biallelic SNP Ti/Tv: {t['pass_called_nonreference_biallelic_snp_titv']['ratio']}.",
             f"- PASS heterozygotes in expected haploid regions: {t['pass_ploidy_observations'].get('heterozygous_in_haploid_region', 0):,}; diploid homozygous haploid-equivalent representations: {t['pass_ploidy_observations'].get('diploid_homozygous_haploid_equivalent', 0):,}.", "",
             "The JSON contains bounded GQ/DP/AD histograms by PASS biallelic SNP/indel genotype class, missing/invalid metric counts, contig-level counts, boundary ambiguities, and input provenance.", "", "## Findings", ""]
    lines.extend(f"- {f['code']}: {f['count']}. {f['action']}" for f in result["flags"])
    if not result["flags"]:
        lines.append("No reference/order/ploidy flag was generated; this does not establish variant accuracy or constitute a universal QC pass.")
    atomic_text(outputs[".json"], json.dumps(result, indent=2, allow_nan=False) + "\n")
    atomic_text(outputs[".tsv"], "\n".join(rows) + "\n")
    atomic_text(outputs[".md"], "\n".join(lines) + "\n")
    return outputs


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("sample", "vcf", "reference", "reference-manifest", "output-dir"):
        parser.add_argument("--" + name, required=True)
    parser.add_argument("--sex", choices=("male", "female"), required=True)
    args = parser.parse_args()
    try:
        result = audit(args)
        for path in write_reports(result, args.output_dir).values():
            print(path, flush=True)
    except (OSError, ValueError, KeyError) as exc:
        raise SystemExit(f"Variant audit stopped: {exc}") from exc


if __name__ == "__main__":
    main()
