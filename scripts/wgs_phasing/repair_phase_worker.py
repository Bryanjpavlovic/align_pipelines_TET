#!/usr/bin/env python3
"""Recompute physical phase while retaining the original calls/population phase.

Invoked by the separately staged repair launcher. No original products change.
"""
from __future__ import annotations

import argparse
from collections import Counter
import copy
import importlib.util
import itertools
import json
from pathlib import Path
import statistics
import subprocess
import sys
from types import SimpleNamespace

import pysam

SAMPLE = "WGS_2"
CHROMOSOMES = [f"chr{i}" for i in range(1, 23)] + ["chrX"]
POLICY = ("Physical phase uses only primary, mapped, nonduplicate, QC-passing "
          "alignments with MAPQ >=20 and proper-pair flag. Discordant mates cannot "
          "join phase sets; their within-read evidence is also omitted by this "
          "conservative policy. Original calls and population phase are reused. "
          "Block spans are not accuracy measurements.")


def helper_module(path):
    spec = importlib.util.spec_from_file_location("original_phase_helper", path)
    if spec is None or spec.loader is None:
        raise ValueError(f"Cannot import phase helper: {path}")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def require_file(path):
    path = Path(path).resolve(strict=True)
    if not path.is_file() or path.stat().st_size == 0:
        raise ValueError(f"Missing/empty input file: {path}")
    return path


def write_json(path, data):
    path = Path(path)
    temporary = path.with_suffix(path.suffix + ".partial")
    temporary.write_text(json.dumps(data, indent=2) + "\n")
    temporary.replace(path)


def resolved_inputs(options):
    data = json.loads(require_file(options.manifest).read_text())
    if Path(data['root']).resolve(strict=True) != options.root.resolve(strict=True):
        raise ValueError('Input manifest belongs to a different root')
    return data['resolved']


def population_assignments(helper, path, master, sample, units, expected, duplicated):
    """Validate all records, retaining each population GT orientation and PS."""
    assignments, counts = {}, Counter()
    with pysam.VariantFile(str(master)) as original, pysam.VariantFile(str(path)) as population:
        if list(population.header.samples) != [sample]:
            raise ValueError("Population VCF must contain exactly the target sample")
        for a, b in itertools.zip_longest(original, population):
            if a is None or b is None or helper.key(a) != helper.key(b):
                raise ValueError("Population VCF records differ from normalized calls")
            if not helper.same_genotype(helper.genotype(a, sample), helper.genotype(b, sample)):
                raise ValueError(f"Population genotype differs from calls: {helper.key(a)}")
            status = b.samples[sample].get("PHS")
            if status is None:
                raise ValueError(f"Missing population PHS at {helper.key(b)}")
            counts[status] += 1
            gt = helper.genotype(b, sample)
            if status == "POPULATION":
                k = helper.key(b)
                unit = helper.unit_of(b, units)
                ps = b.samples[sample].get("PS")
                if (not helper.heterozygous(gt) or not b.samples[sample].phased or
                        ps is None or unit is None or k not in expected or
                        helper.reason(a, sample, units, a.pos in duplicated) != "UNPHASED"):
                    raise ValueError(f"Invalid population phase annotation at {k}")
                assignments[k] = (gt, (unit, int(ps)))
            elif b.samples[sample].phased and helper.heterozygous(gt):
                raise ValueError(f"Nonpopulation phased heterozygote in population VCF: {helper.key(b)}")
    if helper.remove_singletons(assignments) != assignments:
        raise ValueError("Existing population phase contains a singleton phase set")
    # The existing writer uses the first retained variant as PS. Preserve it in
    # the composite, rather than silently renumbering an unfamiliar input.
    first = {}
    for key, (_, block) in assignments.items():
        first[block] = min(first.get(block, key[1]), key[1])
    if any(block[1] != position for block, position in first.items()):
        raise ValueError("Population PS is not the leftmost retained position; cannot preserve PS exactly")
    return assignments, dict(counts)


def verify_population_in_composite(helper, composite, original_population):
    n = 0
    with pysam.VariantFile(str(composite)) as a, pysam.VariantFile(str(original_population)) as b:
        for new, old in itertools.zip_longest(a, b):
            if new is None or old is None or helper.key(new) != helper.key(old):
                raise ValueError("Composite/population records do not match")
            if old.samples[SAMPLE].get("PHS") == "POPULATION":
                x, y = new.samples[SAMPLE], old.samples[SAMPLE]
                if (x.get("PHS") != "POPULATION" or x.get("GT") != y.get("GT") or
                        x.get("PS") != y.get("PS") or not x.phased):
                    raise ValueError(f"Composite changed population phase at {helper.key(old)}")
                n += 1
    return n


def link_existing(source, destination):
    source = require_file(source)
    destination = Path(destination)
    if destination.is_symlink():
        if destination.resolve(strict=True) != source:
            raise ValueError(f"Unexpected existing symlink: {destination}")
    elif destination.exists():
        raise ValueError(f"Refusing to replace existing nonsymlink: {destination}")
    else:
        destination.symlink_to(source)


def simple_stats(summary):
    blocks = summary.get("per_block", [])
    return {
        "phased_heterozygotes": summary["phased_heterozygotes"],
        "blocks": summary["blocks"],
        "median_span_bp": statistics.median(b["span_bp"] for b in blocks) if blocks else None,
        "span_N50_bp": summary["block_span_N50_bp"],
        "longest_span_bp": summary["longest_block_span_bp"],
        "blocks_over_1Mb": sum(b["span_bp"] > 1_000_000 for b in blocks),
        "heterozygotes_in_blocks_over_1Mb": sum(b["heterozygotes"] for b in blocks if b["span_bp"] > 1_000_000),
    }


def phase(options):
    helper = helper_module(require_file(options.helper))
    root = options.root.resolve(strict=True)
    contig = options.contig
    if contig not in CHROMOSOMES:
        raise ValueError(f"Unsupported repair chromosome: {contig}")
    sources = resolved_inputs(options)['chromosomes'][contig]
    vcf = require_file(sources['vcf'])
    population_path = require_file(sources['population'])
    old_metrics_path = require_file(sources['metrics'])
    old = json.loads(old_metrics_path.read_text())
    if old.get("sample") != SAMPLE or old.get("contig") != contig or old.get("sex_for_ploidy") != "male":
        raise ValueError("Original metrics sample, chromosome, or sex does not match the repair")
    options.outdir.mkdir(parents=True, exist_ok=True)
    args = SimpleNamespace(vcf=vcf, sample=SAMPLE, contig=contig, sex="male",
                           par_bed=require_file(options.par_bed),
                           reference=require_file(options.reference), bam=require_file(options.evidence_bam),
                           outdir=options.outdir.resolve(), threads=options.threads,
                           bcftools="bcftools", whatshap="whatshap")
    commands = helper.Commands(args.outdir / f"{SAMPLE}.{contig}.phase_commands.log")
    with pysam.FastaFile(str(args.reference)) as reference, pysam.AlignmentFile(str(args.bam), "rb") as bam:
        if contig not in reference.references or contig not in bam.references or not bam.has_index():
            raise ValueError("Evidence BAM/reference lacks chromosome or BAM index")
        length = reference.get_reference_length(contig)
        if bam.get_reference_length(contig) != length:
            raise ValueError("Evidence BAM and reference chromosome lengths differ")
        groups = bam.header.to_dict().get("RG", [])
        if not groups or any(r.get("SM") != SAMPLE for r in groups):
            raise ValueError("Evidence BAM must contain only the target sample read groups")
        units = helper.read_units(args, length)
        targets, expected, duplicated, counts = helper.write_target(args, commands, units, reference)
    if old["input_counts"]["input_records"] != counts["input_records"]:
        raise ValueError("Normalized call count differs from the original phase metrics")
    population, pop_counts = population_assignments(helper, population_path, args.vcf, SAMPLE, units, expected, duplicated)
    if len(population) != old["population"]["phased_heterozygotes"]:
        raise ValueError("Population assignment count differs from original metrics")
    physical, unit_metrics = {}, []
    old_units = {u["unit"]: u for u in old["units"]}
    for name, start, end in units:
        if name not in old_units:
            raise ValueError(f"Original metrics missing phase unit {name}")
        metric = copy.deepcopy(old_units[name])
        metric.pop("whatshap", None)
        metric.pop("read_phase_skip_reason", None)
        eligible = targets[name]
        with pysam.VariantFile(str(eligible)) as handle:
            n_hets = sum(helper.heterozygous(helper.genotype(r, SAMPLE)) for r in handle)
        if metric["eligible_heterozygotes"] != n_hets:
            raise ValueError(f"Eligible heterozygotes changed for {contig}:{name}")
        if n_hets >= 2:
            phased = args.outdir / f"{SAMPLE}.{contig}.{name}.whatshap.vcf.gz"
            commands.run([args.whatshap, "phase", "--indels", "--reference", args.reference,
                          "--sample", SAMPLE, "--output", phased, eligible, args.bam])
            helper.index(args, commands, phased)
            assigned, wh_counts = helper.phased_assignments(phased, SAMPLE, expected, "READ", name)
            physical.update(helper.remove_singletons(assigned))
            metric["whatshap"] = dict(wh_counts)
        else:
            metric["read_phase_skip_reason"] = "fewer than two eligible heterozygotes"
        metric["population_reused"] = True
        unit_metrics.append(metric)
    residual = helper.remove_singletons({k: v for k, v in physical.items() if k not in population})
    read_product = {k: (gt, ("READ", block), "READ") for k, (gt, block) in physical.items()}
    composite = {k: (gt, ("POPULATION", block), "POPULATION") for k, (gt, block) in population.items()}
    composite.update({k: (gt, ("READ", block), "READ") for k, (gt, block) in residual.items()})
    destination = args.outdir / population_path.name
    link_existing(population_path, destination)
    index_path = next((Path(str(population_path) + suffix) for suffix in (".csi", ".tbi")
                       if Path(str(population_path) + suffix).is_file()), None)
    if index_path is not None:
        link_existing(index_path, Path(str(destination) + index_path.suffix))
    products = {"population": {"vcf": str(destination), "records": sum(pop_counts.values()),
                                "status_counts": pop_counts}}
    for product, assignments in (("read", read_product), ("composite", composite)):
        path, statuses = helper.emit_product(args, commands, units, duplicated, assignments, product)
        if sum(statuses.values()) != counts["input_records"]:
            raise ValueError("Repair product record count differs from normalized calls")
        products[product] = {"vcf": str(path), "records": sum(statuses.values()), "status_counts": statuses}
    n_preserved = verify_population_in_composite(helper, products["composite"]["vcf"], population_path)
    metrics = copy.deepcopy(old)
    metrics.update(input_vcf=str(args.vcf), input_counts=dict(counts), units=unit_metrics, products=products,
                   read=helper.block_summary(physical), composite_read_only=helper.block_summary(residual),
                   read_phased_hets_without_population_phase=sum(k not in population for k in physical),
                   read_phased_hets_left_unphased_in_composite=sum(k not in population and k not in residual for k in physical),
                   population_read_comparison=helper.overlap_summary(population, physical), commands=commands.commands)
    metrics["repair"] = {"policy": POLICY, "original_metrics": str(old_metrics_path),
                         "population_source": str(population_path), "population_reused_without_rephasing": True,
                         "population_assignments_verified_unchanged": n_preserved,
                         "physical_evidence_bam": str(args.bam)}
    metrics.setdefault("limitations", []).append(POLICY)
    comparison = {"chromosome": contig, "before": simple_stats(old["read"]),
                  "after": simple_stats(metrics["read"]), "population_assignments_verified_unchanged": n_preserved,
                  "records": counts["input_records"], "policy": POLICY}
    write_json(args.outdir / f"{SAMPLE}.{contig}.phase_metrics.json", metrics)
    write_json(args.outdir / f"{SAMPLE}.{contig}.repair_comparison.json", comparison)
    print(json.dumps(comparison), flush=True)


def gather(options):
    root = options.root.resolve(strict=True)
    helper = require_file(options.helper)
    directories = {}
    reports = []
    for directory in options.chromosome_dirs:
        directory = directory.resolve(strict=True)
        files = list(directory.glob(f"{SAMPLE}.*.phase_metrics.json"))
        if len(files) != 1:
            raise ValueError(f"Expected one chromosome metric in {directory}")
        metric = json.loads(files[0].read_text())
        contig = metric["contig"]
        if contig not in CHROMOSOMES or contig in directories:
            raise ValueError(f"Unexpected or repeated chromosome {contig}")
        directories[contig] = directory
        reports.append(json.loads(require_file(directory / f"{SAMPLE}.{contig}.repair_comparison.json").read_text()))
    if set(directories) != set(CHROMOSOMES):
        raise ValueError("Gather requires exactly chr1-22 and chrX")
    options.outdir.mkdir(parents=True, exist_ok=True)
    command = [sys.executable, str(helper), "gather", "--master",
               str(require_file(resolved_inputs(options)['master'])),
               "--sample", SAMPLE, "--outdir", str(options.outdir.resolve()), "--threads", str(options.threads)]
    for flag, suffix in (("--phased", "phased.vcf.gz"), ("--population", "population.vcf.gz"),
                         ("--reads", "reads.vcf.gz"), ("--metrics", "phase_metrics.json")):
        command.extend([flag] + [str(require_file(directories[c] / f"{SAMPLE}.{c}.{suffix}")) for c in CHROMOSOMES])
    subprocess.run(command, check=True)
    reports.sort(key=lambda r: CHROMOSOMES.index(r["chromosome"]))
    result = {"sample": SAMPLE, "policy": POLICY, "chromosomes": reports,
              "population_assignments_verified_unchanged": sum(r["population_assignments_verified_unchanged"] for r in reports)}
    for period in ("before", "after"):
        result[period] = {field: sum(r[period][field] for r in reports)
                          for field in ("phased_heterozygotes", "blocks", "blocks_over_1Mb", "heterozygotes_in_blocks_over_1Mb")}
    write_json(options.outdir / "repair_report.json", result)
    lines = ["WGS_2 physical-phase repair", POLICY, "", "Population assignments preserved: " + str(result["population_assignments_verified_unchanged"]),
             "Metric\tBefore\tAfter"]
    lines.extend(f"{field}\t{value}\t{result['after'][field]}" for field, value in result["before"].items())
    lines += ["", "CHROM\tHETS_BEFORE\tHETS_AFTER\tSPAN_N50_BEFORE\tSPAN_N50_AFTER\tLONG_BLOCKS_BEFORE\tLONG_BLOCKS_AFTER"]
    lines.extend("\t".join(map(str, [r["chromosome"], r["before"]["phased_heterozygotes"], r["after"]["phased_heterozygotes"],
                                     r["before"]["span_N50_bp"], r["after"]["span_N50_bp"], r["before"]["blocks_over_1Mb"],
                                     r["after"]["blocks_over_1Mb"]])) for r in reports)
    (options.outdir / "repair_report.txt").write_text("\n".join(lines) + "\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)
    phase_parser = sub.add_parser("phase")
    gather_parser = sub.add_parser("gather")
    for p in (phase_parser, gather_parser):
        p.add_argument("--root", type=Path, required=True)
        p.add_argument("--manifest", type=Path, required=True)
        p.add_argument("--helper", type=Path, required=True)
        p.add_argument("--outdir", type=Path, required=True)
        p.add_argument("--threads", type=int, default=4)
    phase_parser.add_argument("--contig", required=True, choices=CHROMOSOMES)
    phase_parser.add_argument("--evidence-bam", type=Path, required=True)
    phase_parser.add_argument("--reference", type=Path, required=True)
    phase_parser.add_argument("--par-bed", type=Path, required=True)
    gather_parser.add_argument("--chromosome-dirs", nargs="+", type=Path, required=True)
    options = parser.parse_args()
    if options.threads < 1:
        parser.error("--threads must be positive")
    (phase if options.command == "phase" else gather)(options)


if __name__ == "__main__":
    try:
        main()
    except (ValueError, OSError, subprocess.CalledProcessError) as exc:
        raise SystemExit(f"ERROR: {exc}")
