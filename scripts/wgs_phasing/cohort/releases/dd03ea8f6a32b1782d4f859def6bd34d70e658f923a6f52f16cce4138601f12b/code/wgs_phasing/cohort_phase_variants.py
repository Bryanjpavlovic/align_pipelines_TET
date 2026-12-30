#!/usr/bin/env python3
"""Phase one normalized chromosome without dropping or re-genotyping its calls.

Population and read phase are independent evidence products. The composite uses
population phase where available and retains relative read phase among remaining
variants only. It does not infer an orientation between those phase sets.

Requires pysam, bcftools, WhatsHap, and (unless --read-only) SHAPEIT5 phase_common.
The input is one sample/one chromosome, normalized against --reference without
splitting multiallelic records. All input records survive in all three outputs.
"""

from __future__ import annotations

import argparse
import bisect
from collections import Counter, defaultdict
import heapq
import itertools
import json
import shutil
from pathlib import Path
import shlex
import subprocess
import sys

import pysam


def cli():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--vcf", required=True, type=Path)
    p.add_argument("--gvcf", type=Path, help="DeepVariant gVCF for observed reference genotypes at auxiliary panel SNPs")
    p.add_argument("--bam", required=True, type=Path)
    p.add_argument("--reference", required=True, type=Path)
    p.add_argument("--reference-manifest", required=True, type=Path)
    p.add_argument("--panel", type=Path)
    p.add_argument("--map", type=Path, dest="genetic_map")
    p.add_argument("--par1-map", type=Path, help="Native PAR1 map; positions in absolute chrX coordinates")
    p.add_argument("--par2-map", type=Path, help="Native PAR2 map; positions in absolute chrX coordinates")
    p.add_argument("--par-bed", type=Path)
    p.add_argument("--contig", required=True)
    p.add_argument("--sample", required=True)
    p.add_argument("--sex", choices=("male", "female"), default="male")
    p.add_argument("--threads", type=int, default=1)
    p.add_argument("--outdir", required=True, type=Path)
    p.add_argument("--read-only", action="store_true",
                   help="No panel phase; use for chrX when no supported panel/map exists, or haploid contigs")
    p.add_argument("--bcftools", default="bcftools")
    p.add_argument("--whatshap", default="whatshap")
    p.add_argument("--phase-common", default="phase_common")
    p.add_argument("--aux-min-gq", type=int, default=20,
                   help="Minimum DeepVariant reference-block GQ for auxiliary 0/0 SNPs; never filters master variants (default: 20)")
    p.add_argument("--aux-min-mac", type=int, default=5,
                   help="Minimum panel minor-allele count for auxiliary 0/0 SNPs only, matching phase_common's PBWT MAC default (default: 5)")
    return p.parse_args()


def key(record):
    return (record.contig, record.pos, record.ref, tuple(record.alts or ()))


def genotype(record, sample):
    return tuple(record.samples[sample].get("GT") or ())


def called_diploid(gt):
    return len(gt) == 2 and all(a is not None for a in gt)


def heterozygous(gt):
    return called_diploid(gt) and gt[0] != gt[1]


def same_genotype(a, b):
    return len(a) == len(b) and sorted(a, key=lambda x: -1 if x is None else x) == sorted(
        b, key=lambda x: -1 if x is None else x)


def phase_header(original, product):
    h = original.copy()
    if "PS" in h.formats and (h.formats["PS"].type != "Integer" or h.formats["PS"].number != 1):
        raise ValueError("Existing FORMAT/PS must be Number=1, Type=Integer")
    if "PS" not in h.formats:
        h.formats.add("PS", 1, "Integer", "Phase set; meaningful only within this chromosome and output product")
    if "PHS" in h.formats:
        raise ValueError("Input already has FORMAT/PHS; use the normalized caller VCF, not a previous phase output")
    h.formats.add("PHS", 1, "String", "Phase source or reason unphased: POPULATION, READ, UNPHASED, HOMOZYGOUS, MISSING, NOT_DIPLOID, FILTERED, UNSUPPORTED, DUPLICATE_POSITION, OUTSIDE_DIPLOID_REGION")
    h.add_meta("WGS_phase_product", value=product)
    h.add_meta("WGS_phase_interpretation", value="GT allele identities and all records retained; independent PS have arbitrary orientation; no parental labels")
    if product == "composite":
        h.add_meta("WGS_phase_policy", value="Population phase takes precedence; remaining read-connected heterozygotes form independent PS only when at least two remain; no anchor-based stitching")
    return h


def clear_phase(record, sample):
    gt = genotype(record, sample)
    record.samples[sample].phased = False
    # Caller phase annotations must not outlive the phase to which they belonged.
    for field in ("PS", "PID", "PGT", "HP", "PQ"):
        if field in record.format:
            record.samples[sample][field] = None
    record.samples[sample]["GT"] = gt
    record.samples[sample].phased = False


POLICY = ("Physical phase and HP/PS assignment use only paired proper-pair primary "
          "mapped alignments with mapped mates, MAPQ>=20 and no duplicate/QC-fail "
          "flag (samtools -f 3 -F 3852 -q 20). Excluded alignments remain in the "
          "complete BAM without HP/PS/PC. This conservative policy also omits "
          "within-read evidence on excluded alignments; no span cutoff is imposed.")


def manifest(path):
    data = json.loads(Path(path).read_text())
    for name in ("species", "nuclear_contigs", "autosomes", "x_contig", "y_contig", "mt_contig", "par_intervals", "lengths"):
        if name not in data:
            raise ValueError(f"Reference manifest lacks {name}: {path}")
    nuclear = data["nuclear_contigs"]
    if len(nuclear) != len(set(nuclear)) or any(c not in data["lengths"] for c in nuclear):
        raise ValueError("Reference manifest has duplicate or unknown nuclear contigs")
    if set(data["autosomes"]) | {data["x_contig"], data["y_contig"]} != set(nuclear):
        raise ValueError("Reference nuclear roles do not cover the declared nuclear contigs")
    if (len(set(data["autosomes"])) != len(data["autosomes"]) or
            set(data["autosomes"]) & {data["x_contig"], data["y_contig"]} or
            data["x_contig"] == data["y_contig"]):
        raise ValueError("Reference nuclear roles overlap")
    if data["mt_contig"] is not None and (
            data["mt_contig"] not in data["lengths"] or data["mt_contig"] in nuclear):
        raise ValueError("Declared reference mitochondrial role is absent or overlaps nuclear contigs")
    for contig, intervals in data["par_intervals"].items():
        if contig not in {data["x_contig"], data["y_contig"]}:
            raise ValueError(f"PAR intervals assigned to non-sex contig {contig}")
        previous = 0
        for start, end in intervals:
            if not 0 <= start < end <= data["lengths"][contig] or start < previous:
                raise ValueError(f"Invalid or overlapping PAR interval on {contig}")
            previous = end
    return data


def read_units(args, length):
    data = manifest(args.reference_manifest)
    if data["lengths"].get(args.contig) != length:
        raise ValueError("Reference manifest and FASTA contig lengths differ")
    if args.contig in {data["y_contig"], data["mt_contig"]}:
        return []
    if args.contig in data["autosomes"] or (args.contig == data["x_contig"] and args.sex == "female"):
        return [(args.contig, 0, length)]
    if args.contig != data["x_contig"]:
        raise ValueError(f"Contig has no supported diploid role: {args.contig}")
    intervals = data["par_intervals"].get(args.contig, [])
    if not intervals:
        raise ValueError("Male X requires qualified assembly-specific PAR intervals")
    # Nonhuman assemblies can have one PAR; human two-PAR geometry is not assumed.
    return [(f"PAR{i + 1}", start, end) for i, (start, end) in enumerate(intervals)]


def unit_of(record, units):
    # An indel crossing a PAR boundary is not silently assigned a ploidy.
    for name, start, end in units:
        if start <= record.start and record.stop <= end:
            return name
    return None


def reason(record, sample, units, duplicate_position=False):
    gt = genotype(record, sample)
    if not gt or any(a is None for a in gt):
        return "MISSING"
    if len(gt) != 2:
        return "NOT_DIPLOID"
    if unit_of(record, units) is None:
        return "OUTSIDE_DIPLOID_REGION"
    if set(record.filter.keys()) != {"PASS"}:
        return "FILTERED"
    if (len(record.alts or ()) != 1 or any(base not in "ACGTacgt" for allele in record.alleles for base in allele)
            or any(a not in (0, 1) for a in gt)):
        return "UNSUPPORTED"
    if duplicate_position:
        return "DUPLICATE_POSITION"
    return "HOMOZYGOUS" if gt[0] == gt[1] else "UNPHASED"


class Commands:
    def __init__(self, path):
        self.path = path
        self.commands = []

    def run(self, command):
        command = [str(x) for x in command]
        self.commands.append(command)
        print("+ " + shlex.join(command), file=sys.stderr, flush=True)
        with self.path.open("a") as log:
            log.write("\n$ " + shlex.join(command) + "\n")
            log.flush()
            subprocess.run(command, check=True, stdout=log, stderr=subprocess.STDOUT)


def index(args, commands, path):
    commands.run([args.bcftools, "index", "--force", "--csi", "--threads", max(0, args.threads - 1), path])


def write_target(args, commands, units, reference):
    counts = Counter(input_records=0, input_diploid_heterozygotes=0)
    expected = {}
    duplicate_positions = set()
    targets = {}
    with pysam.VariantFile(str(args.vcf)) as source:
        if list(source.header.samples) != [args.sample]:
            raise ValueError(f"Expected only sample {args.sample!r}; found {list(source.header.samples)!r}")
        if args.contig not in source.header.contigs:
            raise ValueError(f"Target contig {args.contig!r} absent from VCF header")
        vcf_length = source.header.contigs[args.contig].length
        if vcf_length is not None and vcf_length != reference.get_reference_length(args.contig):
            raise ValueError("VCF/reference contig lengths differ")
        header = phase_header(source.header, "unphased_input")
        # phase_common requires AC/AN even for a single target. These exact
        # counts belong to the derived target only; the complete master keeps
        # its original INFO annotations unchanged.
        if "AC" not in header.info:
            header.info.add("AC", "A", "Integer", "Alternate allele count in this single-sample phasing input")
        if "AN" not in header.info:
            header.info.add("AN", 1, "Integer", "Called allele count in this single-sample phasing input")
        handles = {}
        try:
            for name, start, end in units:
                path = args.outdir / f"{args.sample}.{args.contig}.{name}.eligible.vcf.gz"
                targets[name] = path
                handles[name] = pysam.VariantFile(str(path), "wz", header=header)
            previous = -1
            for position, grouped in itertools.groupby(source, key=lambda r: (r.contig, r.pos)):
                records = list(grouped)
                if position[0] != args.contig:
                    raise ValueError(f"Per-chromosome VCF contains {position[0]!r}, expected {args.contig!r}")
                if position[1] < previous:
                    raise ValueError("VCF is not sorted by position")
                previous = position[1]
                duplicated = len(records) > 1
                if duplicated:
                    duplicate_positions.add(position[1])
                for record in records:
                    counts["input_records"] += 1
                    gt = genotype(record, args.sample)
                    counts["input_diploid_heterozygotes"] += int(heterozygous(gt))
                    if reference.fetch(record.contig, record.start, record.start + len(record.ref)).upper() != record.ref.upper():
                        raise ValueError(f"REF does not match reference at {record.contig}:{record.pos}")
                    status = reason(record, args.sample, units, duplicated)
                    counts[f"eligibility_{status.lower()}"] += 1
                    if status not in {"UNPHASED", "HOMOZYGOUS"}:
                        continue
                    if key(record) in expected:
                        raise ValueError(f"Repeated exact eligible record at {key(record)}")
                    expected[key(record)] = gt
                    name = unit_of(record, units)
                    record.translate(header)
                    clear_phase(record, args.sample)
                    record.info["AC"] = (gt.count(1),)
                    record.info["AN"] = 2
                    record.samples[args.sample]["PHS"] = status
                    handles[name].write(record)
        finally:
            for handle in handles.values():
                handle.close()
    for path in targets.values():
        index(args, commands, path)
    return targets, expected, duplicate_positions, counts


def phased_assignments(path, sample, expected, source, unit, expected_input=None):
    assignments = {}
    counts = Counter()
    previous_position = -1
    comparison = pysam.VariantFile(str(expected_input)) if expected_input is not None else None
    expected_record = next(comparison, None) if comparison is not None else None
    with pysam.VariantFile(str(path)) as handle:
        if list(handle.header.samples) != [sample]:
            raise ValueError(f"{source} output sample differs from target")
        for record in handle:
            k = key(record)
            gt = genotype(record, sample)
            if record.pos <= previous_position:
                raise ValueError(f"{source} repeated a position or emitted unsorted variants: {k}")
            previous_position = record.pos
            if comparison is None:
                expected_gt = expected.get(k)
            else:
                # SHAPEIT may omit sites. Validate every emitted genotype against
                # its actual input by streaming, including auxiliary 0/0 sites.
                while expected_record is not None and key(expected_record) != k and expected_record.pos <= record.pos:
                    expected_record = next(comparison, None)
                expected_gt = genotype(expected_record, sample) if expected_record is not None and key(expected_record) == k else None
            if expected_gt is None or not same_genotype(gt, expected_gt):
                raise ValueError(f"{source} changed a genotype or emitted a foreign allele: {k} {gt}")
            counts["output_records"] += 1
            if not heterozygous(gt) or not record.samples[sample].phased:
                continue
            ps = record.samples[sample].get("PS")
            if source == "READ" and ps is None:
                raise ValueError(f"WhatsHap emitted phased heterozygote without PS at {k}")
            # SHAPEIT phase is scoped to this invocation's chromosome/PAR.
            block = (unit, int(ps)) if source == "READ" else (unit, "population")
            assignments[k] = (gt, block)
    if comparison is not None:
        comparison.close()
    return assignments, counts


def reference_block(record):
    return bool(record.alts) and all(alt in {"<*>", "<NON_REF>"} for alt in record.alts)


def variant_exclusions(args):
    """Both representations matter when normalization moves an indel left."""
    intervals = []
    for path, gvcf in ((args.vcf, False), (args.gvcf, True)):
        with pysam.VariantFile(str(path)) as handle:
            if list(handle.header.samples) != [args.sample]:
                raise ValueError(f"Wrong sample in reference-confidence input {path}")
            previous_start = -1
            for record in handle:
                if record.contig != args.contig:
                    raise ValueError("Per-chromosome gVCF/master contains a foreign chromosome")
                if record.start < previous_start:
                    raise ValueError("gVCF/master must be sorted before reference-block lookup")
                previous_start = record.start
                if not gvcf or not reference_block(record):
                    intervals.append((record.start, record.stop))
    merged = []
    for start, end in sorted(intervals):
        if merged and start <= merged[-1][1]:
            merged[-1] = (merged[-1][0], max(end, merged[-1][1]))
        else:
            merged.append((start, end))
    return merged, [start for start, end in merged]


def population_input(args, commands, eligible, name, start, end, exclusions):
    """Add measured 0/0 panel SNPs without inventing reference calls at no-calls.

    DeepVariant's GQ and MIN_DP are block minima. Restricting auxiliary sites to
    the PBWT minor-allele-count threshold limits work on the rarest panel sites;
    all original shared target variants, including rare ones, remain eligible.
    """
    if args.gvcf is None:
        return eligible, {"enabled": False, "reason": "No gVCF supplied; variant-only reference phasing"}
    intervals, starts = exclusions
    counts = Counter()
    prefix = f"{args.sample}.{args.contig}.{name}"
    aux_path = args.outdir / f"{prefix}.auxiliary_reference.vcf.gz"
    combined = args.outdir / f"{prefix}.population_input.vcf.gz"
    with pysam.VariantFile(str(eligible)) as target:
        header = target.header.copy()
    header.info.add("AUX_REF", 0, "Flag", "Auxiliary panel SNP with observed homozygous-reference genotype in a confident DeepVariant reference block; not a variant call")
    if "MIN_DP" not in header.formats:
        header.formats.add("MIN_DP", 1, "Integer", "Minimum depth over the supporting reference-confidence block")
    if "GQ" not in header.formats:
        header.formats.add("GQ", 1, "Integer", "Minimum genotype quality over the supporting reference-confidence block")
    with pysam.VariantFile(str(args.panel), drop_samples=True) as panel, \
            pysam.VariantFile(str(args.gvcf)) as gvcf, \
            pysam.FastaFile(str(args.reference)) as reference, \
            pysam.VariantFile(str(aux_path), "wz", header=header) as output:
        for field in ("AC", "AN"):
            if field not in panel.header.info:
                raise ValueError(f"Reference panel lacks INFO/{field} required for auxiliary marker selection")
        blocks = gvcf.fetch(args.contig, start, end)
        block = next(blocks, None)
        for position, records in itertools.groupby(panel.fetch(args.contig, start, end), key=lambda r: r.pos):
            records = list(records)
            if len(records) != 1:
                counts["excluded_duplicate_panel_position"] += len(records)
                continue
            record = records[0]
            if len(record.alts or ()) != 1 or len(record.ref) != 1 or len(record.alts[0]) != 1 or any(
                    base not in "ACGT" for base in record.ref.upper() + record.alts[0].upper()):
                counts["excluded_non_snp"] += 1
                continue
            ac = record.info.get("AC")
            an = record.info.get("AN")
            ac = ac[0] if isinstance(ac, tuple) and len(ac) == 1 else ac
            if not isinstance(ac, (int, float)) or not isinstance(an, (int, float)) or an <= 0 or not 0 <= ac <= an:
                counts["excluded_missing_panel_frequency"] += 1
                continue
            if min(ac, an - ac) < args.aux_min_mac:
                counts["excluded_low_panel_mac"] += 1
                continue
            counts["panel_snps_meeting_mac_threshold"] += 1
            pos = record.start
            j = bisect.bisect_right(starts, pos) - 1
            if j >= 0 and pos < intervals[j][1]:
                counts["excluded_variant_span"] += 1
                continue
            while block is not None and block.stop <= pos:
                block = next(blocks, None)
            if block is None or block.start > pos or not reference_block(block):
                counts["excluded_no_reference_block"] += 1
                continue
            sample = block.samples[args.sample]
            if genotype(block, args.sample) != (0, 0):
                counts["excluded_not_called_diploid_reference"] += 1
                continue
            if set(block.filter.keys()) - {"PASS"}:
                counts["excluded_filtered_reference_block"] += 1
                continue
            gq, depth = sample.get("GQ"), sample.get("MIN_DP")
            if gq is None or gq < args.aux_min_gq:
                counts["excluded_missing_or_low_gq"] += 1
                continue
            if depth is None or depth < 1:
                counts["excluded_missing_or_zero_min_depth"] += 1
                continue
            if reference.fetch(args.contig, pos, pos + 1).upper() != record.ref.upper():
                raise ValueError(f"Auxiliary panel REF mismatch at {args.contig}:{record.pos}")
            auxiliary = output.new_record(contig=args.contig, start=pos, stop=pos + 1,
                                          alleles=(record.ref, record.alts[0]), filter="PASS")
            auxiliary.info["AC"] = (0,)
            auxiliary.info["AN"] = 2
            auxiliary.info["AUX_REF"] = True
            auxiliary.samples[args.sample]["GT"] = (0, 0)
            auxiliary.samples[args.sample]["GQ"] = gq
            auxiliary.samples[args.sample]["MIN_DP"] = depth
            auxiliary.samples[args.sample]["PHS"] = "HOMOZYGOUS"
            output.write(auxiliary)
            counts["added_auxiliary_reference_snps"] += 1
    index(args, commands, aux_path)
    with pysam.VariantFile(str(eligible)) as target, pysam.VariantFile(str(aux_path)) as auxiliary, \
            pysam.VariantFile(str(combined), "wz", header=header) as output:
        previous = -1
        for record in heapq.merge(target, auxiliary, key=lambda r: r.pos):
            if record.pos <= previous:
                raise ValueError("Auxiliary reference markers overlap another population-input position")
            previous = record.pos
            record.translate(header)
            output.write(record)
    index(args, commands, combined)
    return combined, {"enabled": True, "gvcf": str(args.gvcf), "auxiliary_vcf": str(aux_path), "counts": dict(counts),
                      "minimum_reference_block_GQ": args.aux_min_gq, "minimum_reference_block_MIN_DP": 1,
                      "minimum_panel_MAC_for_auxiliary_sites_only": args.aux_min_mac,
                      "policy": "Only explicit confident diploid reference blocks; biallelic panel SNPs meeting PBWT minor-allele-count threshold; exclude raw and normalized variant spans; no missing-to-reference fill; auxiliary sites absent from complete final variant products",
                      "nominal_reference_genotype_error_bound": 10 ** (-args.aux_min_gq / 10),
                      "confidence_interpretation": "GQ is modeled confidence under the DeepVariant nonvariant model, not a calibrated accuracy claim or empirically optimal cutoff"}


def block_summary(assignments):
    groups = defaultdict(list)
    for k, (gt, block) in assignments.items():
        groups[block].append(k[1])
    blocks = [{"block": str(block), "heterozygotes": len(pos), "start": min(pos), "end": max(pos),
               "span_bp": max(pos) - min(pos) + 1} for block, pos in groups.items()]
    blocks.sort(key=lambda b: (b["start"], b["end"]))
    total_span = sum(b["span_bp"] for b in blocks)
    cumulative = 0
    n50 = None
    for span in sorted((b["span_bp"] for b in blocks), reverse=True):
        cumulative += span
        if 2 * cumulative >= total_span:
            n50 = span
            break
    return {"phased_heterozygotes": len(assignments), "blocks": len(blocks), "block_span_N50_bp": n50,
            "longest_block_span_bp": max((b["span_bp"] for b in blocks), default=0), "per_block": blocks}


def remove_singletons(assignments):
    sizes = Counter(block for gt, block in assignments.values())
    return {k: value for k, value in assignments.items() if sizes[value[1]] >= 2}


def overlap_summary(population, physical):
    groups = defaultdict(list)
    for k, (gt, block) in physical.items():
        if k in population:
            # Comparison only inside a single population unit and physical PS.
            groups[(population[k][1], block)].append((k[1], gt == population[k][0]))
    minor = comparable = adjacent = switches = informative_blocks = 0
    for observations in groups.values():
        if len(observations) < 2:
            continue
        observations.sort()
        values = [value for pos, value in observations]
        minor += min(sum(values), len(values) - sum(values))
        comparable += len(values)
        informative_blocks += 1
        adjacent += len(values) - 1
        switches += sum(a != b for a, b in zip(values, values[1:]))
    return {"overlap_heterozygotes": sum(len(x) for x in groups.values()),
            "physical_blocks_with_at_least_two_overlap_hets": informative_blocks,
            "overlap_hets_in_informative_blocks": comparable,
            "discordant_hets_after_optimal_block_flip": minor,
            "discordant_het_fraction": minor / comparable if comparable else None,
            "adjacent_overlap_pairs_in_blocks": adjacent,
            "orientation_changes_between_adjacent_overlap_pairs": switches,
            "interpretation": "Agreement between two estimates; neither a truth-based switch error rate nor validation of chromosome-wide phase"}


def emit_product(args, commands, units, duplicate_positions, assignments, product):
    suffix = {"population": "population", "read": "reads", "composite": "phased"}[product]
    path = args.outdir / f"{args.sample}.{args.contig}.{suffix}.vcf.gz"
    block_positions = defaultdict(list)
    for k, (gt, block, source) in assignments.items():
        block_positions[block].append(k[1])
    # Leftmost retained heterozygote is a valid PS identifier. This also avoids
    # collisions when a physical block's original first site now uses panel phase.
    identifiers = {block: min(positions) for block, positions in block_positions.items()}
    if len(set(identifiers.values())) != len(identifiers):
        raise ValueError("Two output phase sets would receive the same PS identifier")
    statuses = Counter()
    seen = set()
    with pysam.VariantFile(str(args.vcf)) as handle:
        header = phase_header(handle.header, product)
        header.add_meta('WGS_phase_contig', value=args.contig)
        with pysam.VariantFile(str(path), "wz", header=header) as output:
            for record in handle:
                original = genotype(record, args.sample)
                k = key(record)
                status = reason(record, args.sample, units, record.pos in duplicate_positions)
                record.translate(header)
                clear_phase(record, args.sample)
                if k in assignments:
                    gt, block, status = assignments[k]
                    if not same_genotype(original, gt):
                        raise ValueError(f"Final output would change GT alleles at {k}")
                    record.samples[args.sample]["GT"] = gt
                    record.samples[args.sample].phased = True
                    record.samples[args.sample]["PS"] = identifiers[block]
                    seen.add(k)
                record.samples[args.sample]["PHS"] = status
                if not same_genotype(original, genotype(record, args.sample)):
                    raise ValueError(f"Final output changed GT alleles at {k}")
                statuses[status] += 1
                output.write(record)
    if seen != set(assignments):
        raise ValueError("Some phase annotations were not applied to the complete master")
    index(args, commands, path)
    return path, dict(statuses)


def main():
    args = cli()
    if args.threads < 1:
        raise ValueError("--threads must be positive")
    if args.aux_min_gq < 0 or args.aux_min_mac < 0:
        raise ValueError("Auxiliary reference-confidence and allele-count minima cannot be negative")
    reference_data = manifest(args.reference_manifest)
    if args.contig not in reference_data["nuclear_contigs"]:
        raise ValueError("Phasing requires a manifest nuclear contig")
    if args.sex == "female" and args.contig == reference_data["y_contig"]:
        raise ValueError("Female calling/phasing does not include Y")
    if not args.read_only and reference_data["species"] != "human":
        raise ValueError("No nonhuman population panel is qualified in this workflow; use --read-only")
    male_x = args.sex == "male" and args.contig == reference_data["x_contig"]
    if not args.read_only and (args.panel is None or
                              (male_x and (args.par1_map is None or args.par2_map is None)) or
                              (not male_x and args.genetic_map is None)):
        raise ValueError("Population phasing requires --panel and --map (male chrX: --par1-map and --par2-map instead)")
    for path in (args.vcf, args.gvcf, args.bam, args.reference, args.reference_manifest, args.panel, args.genetic_map, args.par_bed, args.par1_map, args.par2_map):
        if path is not None and not path.is_file():
            raise ValueError(f"Missing input: {path}")
    if any("/" in value or value in {".", ".."} for value in (args.sample, args.contig)):
        raise ValueError("Sample and contig must be plain identifiers, not paths")
    args.outdir.mkdir(parents=True, exist_ok=True)
    prefix = f"{args.sample}.{args.contig}"
    commands = Commands(args.outdir / f"{prefix}.phase_commands.log")
    with pysam.FastaFile(str(args.reference)) as reference, pysam.AlignmentFile(str(args.bam), "rb") as bam:
        if args.contig not in reference.references or args.contig not in bam.references:
            raise ValueError("Requested contig is absent from the reference or BAM")
        length = reference.get_reference_length(args.contig)
        if bam.get_reference_length(args.contig) != length:
            raise ValueError("BAM/reference contig lengths differ")
        if not bam.has_index():
            raise ValueError("BAM index is required")
        read_groups = bam.header.to_dict().get("RG", [])
        if not read_groups or any(group.get("SM") != args.sample for group in read_groups):
            raise ValueError("All BAM read groups must carry the requested single sample; do not ignore read groups")
        if not args.read_only:
            with pysam.VariantFile(str(args.panel)) as panel:
                if args.contig not in panel.header.contigs:
                    raise ValueError("Requested contig is absent from the reference panel")
                panel_length = panel.header.contigs[args.contig].length
                if panel_length is not None and panel_length != length:
                    raise ValueError("Panel/reference contig lengths differ")
                if args.sample in panel.header.samples:
                    raise ValueError("Target sample name occurs in the reference panel; resolve sample identity before phasing")
        if args.gvcf is not None:
            with pysam.VariantFile(str(args.gvcf)) as gvcf:
                if list(gvcf.header.samples) != [args.sample] or args.contig not in gvcf.header.contigs:
                    raise ValueError("gVCF sample or contig differs from the master")
                gvcf_length = gvcf.header.contigs[args.contig].length
                if gvcf_length is not None and gvcf_length != length:
                    raise ValueError("gVCF/reference contig lengths differ")
        units = read_units(args, length)
        targets, expected, duplicated, counts = write_target(args, commands, units, reference)

    population = {}
    physical = {}
    unit_metrics = []
    exclusions = variant_exclusions(args) if args.gvcf is not None and not args.read_only else None
    for name, start, end in units:
        eligible = targets[name]
        region = f"{args.contig}:{start + 1}-{end}"
        genetic_map = {"PAR1": args.par1_map, "PAR2": args.par2_map}.get(name, args.genetic_map)
        metric = {"unit": name, "region": region, "genetic_map": str(genetic_map) if genetic_map else None}
        with pysam.VariantFile(str(eligible)) as handle:
            target_hets = sum(heterozygous(genotype(r, args.sample)) for r in handle)
        metric["eligible_heterozygotes"] = target_hets
        if target_hets >= 2:
            phased = args.outdir / f"{prefix}.{name}.whatshap.vcf.gz"
            commands.run([args.whatshap, "phase", "--indels", "--reference", args.reference,
                          "--sample", args.sample, "--output", phased, eligible, args.bam])
            index(args, commands, phased)
            assigned, wh_counts = phased_assignments(phased, args.sample, expected, "READ", name)
            physical.update(remove_singletons(assigned))
            metric["whatshap"] = dict(wh_counts)
        else:
            metric["read_phase_skip_reason"] = "fewer than two eligible heterozygotes"

        if args.read_only:
            metric["population_phase_skip_reason"] = "read-only requested; no supported panel/map supplied"
        elif target_hets < 2:
            metric["population_phase_skip_reason"] = "fewer than two eligible heterozygotes"
        else:
            pop_input, aux_metrics = population_input(args, commands, eligible, name, start, end, exclusions)
            metric["auxiliary_reference_markers"] = aux_metrics
            shared = args.outdir / f"{prefix}.{name}.panel_shared.bcf"
            commands.run([args.bcftools, "isec", "--collapse", "none", "--nfiles", "2", "--write", "1",
                          "--regions", region, "--output-type", "b", "--output", shared, pop_input, args.panel])
            index(args, commands, shared)
            with pysam.VariantFile(str(shared)) as handle:
                shared_counts = Counter()
                for record in handle:
                    shared_counts["records"] += 1
                    shared_counts["heterozygotes"] += int(heterozygous(genotype(record, args.sample)))
            metric["exact_panel_intersection"] = dict(shared_counts)
            if shared_counts["heterozygotes"] >= 2:
                phased = args.outdir / f"{prefix}.{name}.shapeit.bcf"
                commands.run([args.phase_common, "--input", shared, "--reference", args.panel,
                              "--map", genetic_map, "--region", region, "--thread", args.threads,
                              "--output", phased, "--log", args.outdir / f"{prefix}.{name}.shapeit.log"])
                index(args, commands, phased)
                assigned, sh_counts = phased_assignments(phased, args.sample, expected, "POPULATION", name, expected_input=shared)
                population.update(remove_singletons(assigned))
                metric["shapeit"] = dict(sh_counts)
            else:
                metric["population_phase_skip_reason"] = "fewer than two exact panel-matching eligible heterozygotes"
        unit_metrics.append(metric)

    residual_reads = remove_singletons({k: value for k, value in physical.items() if k not in population})
    panel_product = {k: (gt, ("POPULATION", block), "POPULATION") for k, (gt, block) in population.items()}
    read_product = {k: (gt, ("READ", block), "READ") for k, (gt, block) in physical.items()}
    composite = dict(panel_product)
    composite.update({k: (gt, ("READ", block), "READ") for k, (gt, block) in residual_reads.items()})
    products = {}
    for product, assignments in (("population", panel_product), ("read", read_product), ("composite", composite)):
        path, statuses = emit_product(args, commands, units, duplicated, assignments, product)
        if sum(statuses.values()) != counts["input_records"]:
            raise ValueError("Complete output record count differs from the input")
        products[product] = {"vcf": str(path), "records": sum(statuses.values()), "status_counts": statuses}
    metrics = {
        "sample": args.sample, "contig": args.contig, "sex_for_ploidy": args.sex,
        "species": reference_data["species"], "reference_manifest": str(args.reference_manifest),
        "population_phase_available": not args.read_only,
        "read_evidence_policy": POLICY,
        "input_vcf": str(args.vcf), "reference": str(args.reference),
        "input_gvcf": str(args.gvcf) if args.gvcf else None,
        "panel": str(args.panel) if not args.read_only else None,
        "genetic_map": str(args.genetic_map) if args.genetic_map and not args.read_only else None,
        "par_maps": {"PAR1": str(args.par1_map), "PAR2": str(args.par2_map)} if male_x and not args.read_only else None,
        "eligibility_policy": "Caller PASS; called diploid; biallelic A/C/G/T sequence alleles; one record per coordinate; expected diploid interval; no custom GQ/DP cutoffs",
        "complete_output_policy": "Every input record and GT allele multiset retained; source/PS annotations cannot confer population phase on private variants",
        "composite_policy": "Population phase at exact shared genotypes; residual read-connected heterozygotes in independent PS only if at least two remain",
        "input_counts": dict(counts), "units": unit_metrics, "products": products,
        "population": block_summary(population), "read": block_summary(physical),
        "composite_read_only": block_summary(residual_reads),
        "read_phased_hets_without_population_phase": sum(k not in population for k in physical),
        "read_phased_hets_left_unphased_in_composite": sum(k not in population and k not in residual_reads for k in physical),
        "population_read_comparison": overlap_summary(population, physical),
        "commands": commands.commands,
        "limitations": ["Statistical phase is an estimate, not experimentally established chromosome-length haplotypes",
                        "Short-read physical phase is local; independent PS have arbitrary orientation",
                        "Private variants linked only to population-assigned sites remain unphased in the composite; their physical links remain in the read-phase VCF",
                        "Multiallelic, symbolic, non-PASS, duplicated-coordinate and non-diploid calls remain in complete outputs without new phase",
                        "No new variant imputation, GT alteration, parental-origin assignment, or truth-based accuracy claim"]}
    (args.outdir / f"{prefix}.phase_metrics.json").write_text(json.dumps(metrics, indent=2) + "\n")
    print(json.dumps({"outputs": products, "metrics": str(args.outdir / f"{prefix}.phase_metrics.json")}, indent=2))
    return 0


def gather():
    p = argparse.ArgumentParser(description="Overlay complete chromosome products onto the complete nuclear master; verify allele/genotype identity")
    p.add_argument("--master", required=True, type=Path)
    p.add_argument("--reference-manifest", required=True, type=Path)
    p.add_argument("--sex", choices=("male", "female"), default="male")
    p.add_argument("--sample", required=True)
    p.add_argument("--outdir", required=True, type=Path)
    p.add_argument("--phased", nargs="+", type=Path, required=True)
    p.add_argument("--population", nargs="+", type=Path, required=True)
    p.add_argument("--reads", nargs="+", type=Path, required=True)
    p.add_argument("--metrics", nargs="*", type=Path, default=[])
    p.add_argument("--threads", type=int, default=1)
    p.add_argument("--bcftools", default="bcftools")
    p.add_argument("--omitted-contigs", type=Path,
                   help="Explicit JSON object of omitted native contigs and reasons")
    args = p.parse_args(sys.argv[2:])
    reference_data = manifest(args.reference_manifest)
    if args.threads < 1:
        raise ValueError("--threads must be positive")
    args.outdir.mkdir(parents=True, exist_ok=True)
    commands = Commands(args.outdir / f"{args.sample}.phase_gather.log")
    summary = {"sample": args.sample, "master": str(args.master), "products": {}, "reference_manifest": str(args.reference_manifest), "species": reference_data["species"], "read_evidence_policy": POLICY,
               "chromosome_metrics": [json.loads(path.read_text()) for path in args.metrics],
               "interpretation": "Independent chromosome and PS orientations; all normalized nuclear calls retained; mitochondrial calls are separate"}
    summary['population_phasing'] = ('population_panel_and_independent_reads'
        if any(row.get('population_phase_available') for row in summary['chromosome_metrics'])
        else 'unavailable_no_species_panel' if reference_data['species'] != 'human'
        else 'read_only_requested')
    metric_contigs = [row['contig'] for row in summary['chromosome_metrics']]
    if len(metric_contigs) != len(set(metric_contigs)) or any(
            row.get('sample') != args.sample for row in summary['chromosome_metrics']):
        raise ValueError('Duplicated or foreign-sample phase metrics')
    allowed_contigs = set(reference_data['nuclear_contigs'])
    if args.sex == 'female':
        allowed_contigs.discard(reference_data['y_contig'])
    omitted = json.loads(args.omitted_contigs.read_text()) if args.omitted_contigs else {}
    if (not isinstance(omitted, dict) or set(omitted)-allowed_contigs
            or any(not isinstance(v, str) or not v.strip() for v in omitted.values())):
        raise ValueError('Omitted contigs require native keys and explicit nonempty reasons')
    allowed_contigs -= set(omitted)
    if not allowed_contigs:
        raise ValueError('No declared nuclear contigs remain for read gathering')
    summary['omitted_contigs'] = omitted
    summary['complete_nuclear'] = not omitted
    summary['interpretation'] = ('Independent chromosome and PS orientations; all normalized calls '
        'within declared contig scope retained; mitochondrial calls are separate')
    if set(metric_contigs) - allowed_contigs:
        raise ValueError('Phase metrics contain a contig outside selected nuclear ploidy')
    expected_phase_contigs = allowed_contigs - {reference_data['y_contig']}
    if set(metric_contigs) - {reference_data['y_contig']} != expected_phase_contigs:
        raise ValueError('Phase gather requires metrics for every expected non-Y nuclear contig, including empty contigs')
    counts_by_contig = {row['contig']: row['input_counts']['input_records'] for row in summary['chromosome_metrics']}
    # Each part is a complete one-chromosome VCF. Open only the currently needed
    # chromosome while streaming the master; genome-size variant dictionaries
    # are unnecessary. Empty parts are also valid for a chromosome with no calls.
    for product, paths in (("phased", args.phased), ("population", args.population), ("reads", args.reads)):
        part_paths = {}
        for path in paths:
            with pysam.VariantFile(str(path)) as handle:
                if list(handle.header.samples) != [args.sample]:
                    raise ValueError(f"Wrong sample in chromosome product {path}")
                declared = [record.value for record in handle.header.records if record.key == 'WGS_phase_contig']
                if len(declared) != 1 or declared[0] not in counts_by_contig:
                    raise ValueError(f'{product} chromosome product must declare one expected WGS_phase_contig: {path}')
                contig = declared[0]
                first = next(handle, None)
                if first is not None and first.contig != contig:
                    raise ValueError(f'Phase product contig declaration disagrees with records: {path}')
                if first is None and counts_by_contig[contig] != 0:
                    raise ValueError(f'Empty phase product for nonempty calling input: {path}')
                if contig in part_paths:
                    raise ValueError(f"Multiple {product} products for {contig}")
                part_paths[contig] = path
        if set(part_paths) != set(metric_contigs):
            raise ValueError(f'Incomplete {product} chromosome products, including empty contigs')
        path = args.outdir / f"{args.sample}.{product}.vcf.gz"
        statuses = Counter()
        copied_without_phase = Counter()
        processed = set()
        part = None
        current = None
        try:
            with pysam.VariantFile(str(args.master)) as master:
                if list(master.header.samples) != [args.sample]:
                    raise ValueError("Nuclear master sample differs from requested sample")
                header = phase_header(master.header, {"phased": "composite", "population": "population", "reads": "read"}[product])
                with pysam.VariantFile(str(path), "wz", header=header) as output:
                    for record in master:
                        if record.contig not in allowed_contigs:
                            raise ValueError(f'Nuclear master contains contig outside selected ploidy: {record.contig}')
                        if record.contig != current:
                            if part is not None:
                                if next(part, None) is not None:
                                    raise ValueError(f"Extra records in {product} chromosome product {current}")
                                part.close()
                                part = None
                            current = record.contig
                            if current in processed:
                                raise ValueError("Master is not sorted by chromosome")
                            processed.add(current)
                            if current in part_paths:
                                part = pysam.VariantFile(str(part_paths[current]))
                            elif current != reference_data["y_contig"]:
                                raise ValueError(f"Missing complete {product} chromosome product for {current}; only Y may be copied without a phasing task")
                        if part is not None:
                            phased = next(part, None)
                            if phased is None or key(phased) != key(record) or not same_genotype(
                                    genotype(phased, args.sample), genotype(record, args.sample)):
                                raise ValueError(f"Complete {product} product does not exactly match master at {key(record)}")
                            phased.translate(header)
                            statuses[phased.samples[args.sample].get("PHS") or "UNPHASED"] += 1
                            output.write(phased)
                        else:
                            record.translate(header)
                            clear_phase(record, args.sample)
                            gt = genotype(record, args.sample)
                            status = "NOT_DIPLOID" if len(gt) != 2 else "UNPHASED"
                            if not gt or any(a is None for a in gt):
                                status = "MISSING"
                            elif len(gt) == 2 and gt[0] == gt[1]:
                                status = "HOMOZYGOUS"
                            record.samples[args.sample]["PHS"] = status
                            statuses[status] += 1
                            copied_without_phase[record.contig] += 1
                            output.write(record)
                    if part is not None and next(part, None) is not None:
                        raise ValueError(f"Extra records in {product} chromosome product {current}")
        finally:
            if part is not None:
                part.close()
        absent_nonempty = {c for c in set(part_paths) - processed if counts_by_contig[c] != 0}
        if absent_nonempty:
            raise ValueError(f"Nonempty chromosome products absent from nuclear master: {sorted(absent_nonempty)}")
        index(args, commands, path)
        summary["products"][product] = {"vcf": str(path), "records": sum(statuses.values()),
                                        "status_counts": dict(statuses),
                                        "uncovered_chromosomes_retained_without_phase": dict(copied_without_phase)}
    if len({v["records"] for v in summary["products"].values()}) != 1:
        raise ValueError("Final products do not have identical complete record counts")
    summary["commands"] = commands.commands
    summary_path = args.outdir / f"{args.sample}.phase_summary.json"
    summary_path.write_text(json.dumps(summary, indent=2) + "\n")
    print(str(summary_path))
    return 0


def write_json(path, value):
    Path(path).write_text(json.dumps(value, indent=2) + '\n')


def indexed_counts(path):
    with pysam.AlignmentFile(str(path), 'rb') as bam:
        if not bam.has_index():
            raise ValueError(f'Missing BAM index: {path}')
        counts = {row.contig: row.mapped + row.unmapped for row in bam.get_index_statistics()}
        counts['NO_COORDINATE'] = bam.nocoordinate
        return counts


def check_sample_bam(path, sample, reference_data=None):
    with pysam.AlignmentFile(str(path), 'rb') as bam:
        groups = bam.header.to_dict().get('RG', [])
        if not groups or any(group.get('SM') != sample for group in groups):
            raise ValueError(f'BAM read groups must all identify sample {sample}')
        if not bam.has_index():
            raise ValueError(f'Missing BAM index: {path}')
        if reference_data is not None and dict(zip(bam.references, bam.lengths)) != reference_data['lengths']:
            raise ValueError('BAM/reference-manifest sequence dictionaries differ')


def evidence():
    p = argparse.ArgumentParser(description='Create proper-pair physical-phase evidence and preserve excluded alignments')
    p.add_argument('--bam', type=Path, required=True)
    p.add_argument('--sample', required=True)
    p.add_argument('--threads', type=int, default=4)
    p.add_argument('--outdir', type=Path, required=True)
    p.add_argument('--samtools', default='samtools')
    args = p.parse_args(sys.argv[2:])
    if args.threads < 1:
        raise ValueError('--threads must be positive')
    check_sample_bam(args.bam, args.sample)
    args.outdir.mkdir(parents=True, exist_ok=True)
    commands = Commands(args.outdir / 'evidence.log')
    selected = args.outdir / 'evidence.bam'
    excluded_raw, excluded = args.outdir / 'excluded.raw.bam', args.outdir / 'excluded.bam'
    commands.run([args.samtools, 'view', '-@', args.threads - 1, '-b', '-f', '3', '-F', '3852', '-q', '20',
                  '-x', 'HP', '-x', 'PS', '-x', 'PC', '-o', selected, '-U', excluded_raw, args.bam])
    # -U can bypass tag removal; strip the rejected stream explicitly.
    commands.run([args.samtools, 'view', '-@', args.threads - 1, '-b', '-x', 'HP', '-x', 'PS', '-x', 'PC',
                  '-o', excluded, excluded_raw])
    for path in (selected, excluded):
        commands.run([args.samtools, 'index', '-@', args.threads - 1, path])
        commands.run([args.samtools, 'quickcheck', '-v', path])
    original, selected_counts, excluded_counts = map(indexed_counts, (args.bam, selected, excluded))
    if (original.keys() != selected_counts.keys() or original.keys() != excluded_counts.keys() or
            any(original[c] != selected_counts[c] + excluded_counts[c] for c in original)):
        raise ValueError('Evidence split changed original per-contig alignment counts')
    if selected_counts['NO_COORDINATE']:
        raise ValueError('Proper-pair evidence contains unplaced alignments')
    write_json(args.outdir / 'evidence.json', {
        'sample': args.sample, 'input_bam': str(args.bam), 'policy': POLICY,
        'original_counts': original, 'selected_counts': selected_counts, 'excluded_counts': excluded_counts,
        'selected_alignments': sum(selected_counts.values()), 'excluded_alignments': sum(excluded_counts.values()),
        'commands': commands.commands})
    excluded_raw.unlink()
    return 0


def haplotag_chrom():
    p = argparse.ArgumentParser(description='Haplotag one chromosome of proper-pair evidence using independent read phase')
    p.add_argument('--vcf', type=Path, required=True)
    p.add_argument('--bam', type=Path, required=True)
    p.add_argument('--reference', type=Path, required=True)
    p.add_argument('--reference-manifest', type=Path, required=True)
    p.add_argument('--sample', required=True)
    p.add_argument('--contig', required=True)
    p.add_argument('--threads', type=int, default=4)
    p.add_argument('--outdir', type=Path, required=True)
    p.add_argument('--whatshap', default='whatshap')
    p.add_argument('--samtools', default='samtools')
    args = p.parse_args(sys.argv[2:])
    if args.threads < 1:
        raise ValueError('--threads must be positive')
    data = manifest(args.reference_manifest)
    if args.contig not in data['lengths']:
        raise ValueError('Haplotag contig absent from reference manifest')
    if any('/' in value or value in {'.', '..'} for value in (args.sample, args.contig)):
        raise ValueError('Sample/contig must be plain identifiers')
    check_sample_bam(args.bam, args.sample, data)
    with pysam.FastaFile(str(args.reference)) as reference:
        if dict(zip(reference.references, reference.lengths)) != data['lengths']:
            raise ValueError('FASTA/reference-manifest sequence dictionaries differ')
    args.outdir.mkdir(parents=True, exist_ok=True)
    prefix = args.sample + '.' + args.contig
    commands = Commands(args.outdir / f'{prefix}.read_haplotag.log')
    sites = args.outdir / f'{prefix}.read_haplotag_sites.vcf.gz'
    n_sites = 0
    with pysam.VariantFile(str(args.vcf)) as handle:
        if list(handle.header.samples) != [args.sample]:
            raise ValueError('Haplotag VCF must contain only requested sample')
        with pysam.VariantFile(str(sites), 'wz', header=handle.header) as output:
            # MT has a separate callset and legitimately has no nuclear phase records.
            records = handle.fetch(args.contig) if args.contig in handle.header.contigs else ()
            for record in records:
                if record.samples[args.sample].phased and heterozygous(genotype(record, args.sample)):
                    if record.samples[args.sample].get('PHS') != 'READ' or record.samples[args.sample].get('PS') is None:
                        raise ValueError('Physical tagging requires READ phase and PS in independent reads VCF')
                    output.write(record)
                    n_sites += 1
    pysam.tabix_index(str(sites), preset='vcf', force=True, csi=True)
    selected = args.outdir / f'{prefix}.selected.bam'
    commands.run([args.samtools, 'view', '-@', args.threads - 1, '-b', '-x', 'HP', '-x', 'PS', '-x', 'PC',
                  '-o', selected, args.bam, args.contig])
    commands.run([args.samtools, 'index', '-@', args.threads - 1, selected])
    expected = indexed_counts(selected)
    if expected['NO_COORDINATE'] or any(count for c, count in expected.items() if c != args.contig):
        raise ValueError('Chromosome tagging selection contains foreign alignments')
    output_bam = args.outdir / f'{prefix}.read_haplotag.bam'
    if n_sites and expected[args.contig]:
        commands.run([args.whatshap, 'haplotag', '--reference', args.reference, '--sample', args.sample,
                      '--output-threads', max(1, args.threads - 1), '--output', output_bam, sites, selected])
    else:
        shutil.copyfile(selected, output_bam)
    commands.run([args.samtools, 'index', '-@', args.threads - 1, output_bam])
    commands.run([args.samtools, 'quickcheck', '-v', output_bam])
    observed = indexed_counts(output_bam)
    if observed != expected:
        raise ValueError('Haplotagging changed per-contig alignment counts')
    write_json(args.outdir / f'{prefix}.read_haplotag.json', {
        'sample': args.sample, 'contig': args.contig, 'output_bam': str(output_bam),
        'physically_phased_diploid_sites': n_sites, 'alignment_counts': observed,
        'haplotag_diploid_sites_vcf': str(sites), 'policy': POLICY, 'commands': commands.commands,
        'interpretation': 'HP labels are local to chromosome plus PS; no global or parental orientation is inferred'})
    selected.unlink()
    Path(str(selected) + '.bai').unlink()
    return 0


def haplotag_gather():
    p = argparse.ArgumentParser(description='Restore full BAM from independently tagged chromosomes and untagged excluded alignments')
    p.add_argument('--bams', type=Path, nargs='+', required=True)
    p.add_argument('--metrics', type=Path, nargs='+', required=True)
    p.add_argument('--excluded', type=Path, required=True)
    p.add_argument('--evidence-metrics', type=Path, required=True)
    p.add_argument('--reference-manifest', type=Path, required=True)
    p.add_argument('--sample', required=True)
    p.add_argument('--threads', type=int, default=4)
    p.add_argument('--outdir', type=Path, required=True)
    p.add_argument('--samtools', default='samtools')
    args = p.parse_args(sys.argv[2:])
    if args.threads < 1:
        raise ValueError('--threads must be positive')
    data = manifest(args.reference_manifest)
    expected = json.loads(args.evidence_metrics.read_text())
    if expected['sample'] != args.sample:
        raise ValueError('Evidence belongs to another sample')
    if len(args.bams) != len(args.metrics) or len(args.bams) != len(data['lengths']):
        raise ValueError('Haplotag gather requires one BAM/metric per reference contig, including MT/Y')
    if len({p.resolve() for p in args.bams}) != len(args.bams):
        raise ValueError('Duplicate chromosome BAM inputs')
    metrics = [json.loads(path.read_text()) for path in args.metrics]
    if (any(row['sample'] != args.sample for row in metrics) or
            len({row['contig'] for row in metrics}) != len(metrics) or
            {row['contig'] for row in metrics} != set(data['lengths'])):
        raise ValueError('Incomplete, duplicated, or foreign-sample chromosome tag metrics')
    # Match actual BAMs to parts by their declared basenames; no positional pairing assumption.
    by_name = {Path(row['output_bam']).name: row for row in metrics}
    if len(by_name) != len(metrics):
        raise ValueError('Duplicated BAM names in tagging metrics')
    total = Counter()
    for bam in args.bams:
        row = by_name.get(bam.name)
        if row is None:
            raise ValueError(f'BAM has no chromosome tag metric: {bam}')
        check_sample_bam(bam, args.sample, data)
        observed = indexed_counts(bam)
        if observed != row['alignment_counts']:
            raise ValueError(f'BAM counts differ from its tagging metric: {bam}')
        if any(count for chrom, count in observed.items() if chrom != row['contig']):
            raise ValueError(f'Unexpected alignments outside tagged contig: {bam}')
        total.update(observed)
    if dict(total) != expected['selected_counts']:
        raise ValueError('Chromosome parts do not reconstruct the selected alignment counts')
    check_sample_bam(args.excluded, args.sample, data)
    if indexed_counts(args.excluded) != expected['excluded_counts']:
        raise ValueError('Excluded BAM does not match evidence split')
    args.outdir.mkdir(parents=True, exist_ok=True)
    commands = Commands(args.outdir / f'{args.sample}.read_haplotag.log')
    final = args.outdir / f'{args.sample}.read_haplotag.bam'
    # All parts are sorted subsequences of the original coordinate-sorted BAM.
    # -c/-p collapse duplicate RG/PG definitions without renaming read groups.
    commands.run([args.samtools, 'merge', '-@', args.threads - 1, '-c', '-p', '-f', '-o', final, *args.bams, args.excluded])
    commands.run([args.samtools, 'index', '-@', args.threads - 1, final])
    commands.run([args.samtools, 'quickcheck', '-v', final])
    counts = indexed_counts(final)
    if counts != expected['original_counts']:
        raise ValueError('Final BAM does not preserve original per-contig alignment counts')
    write_json(args.outdir / f'{args.sample}.read_haplotag.json', {
        'sample': args.sample, 'output_bam': str(final), 'policy': POLICY,
        'full_bam_per_contig_alignment_counts_preserved': True,
        'alignment_counts': counts, 'selected_alignments': expected['selected_alignments'],
        'excluded_alignments_retained_without_haplotags': expected['excluded_alignments'],
        'physically_phased_diploid_sites': sum(row['physically_phased_diploid_sites'] for row in metrics),
        'chromosomes': metrics, 'commands': commands.commands,
        'interpretation': 'HP=1/2 is local to chromosome plus PS; excluded alignments retained untagged; no parental labels'})
    return 0


if __name__ == '__main__':
    try:
        command = sys.argv[1] if len(sys.argv) > 1 else ''
        if command == 'compose':
            from cohort_compose_phase import main as compose
            raise SystemExit(compose(sys.argv[2:]))
        functions = {'gather': gather, 'evidence': evidence,
                     'haplotag-chrom': haplotag_chrom, 'haplotag-gather': haplotag_gather}
        raise SystemExit(functions[command]() if command in functions else main())
    except (ValueError, OSError, subprocess.CalledProcessError) as error:
        print(f'ERROR: {error}', file=sys.stderr)
        raise SystemExit(1)
