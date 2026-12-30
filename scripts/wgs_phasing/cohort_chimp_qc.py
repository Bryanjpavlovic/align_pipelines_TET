#!/usr/bin/env python3
"""Native chimp lane identity and exploratory small-panel contamination QC.

Reuse completed western-chimp population resources; never remap, change sample
calls, or treat absent panel records as reference genotypes. Native source rules:
https://github.com/Griffan/VerifyBamID/blob/v2.0.3/main.cpp
https://github.com/Griffan/VerifyBamID/blob/v2.0.3/ContaminationEstimator.cpp
https://github.com/Griffan/VerifyBamID#generating-your-own-resource-files
https://github.com/brentp/somalier/blob/v0.3.7/src/somalierpkg/common.nim
https://github.com/brentp/somalier/blob/v0.3.7/src/somalierpkg/findsites.nim

The explicit <1000-reference override permits an exploratory estimate, not a
validated chimp contamination assay. Two and four PCs provide a sensitivity
comparison, not two independent measurements or a truth-based benchmark.
"""
import argparse
from collections import Counter
import itertools
import json
import math
import os
from pathlib import Path
import re
import shlex
import subprocess
import time

import cohort_qc as existing


VERSION = "chimp_qc_addon_v1"
MIN_AF = 0.15
MIN_SPACING = 10000
MAX_MARKERS = 60000
MIN_MARKERS = 5000
ASSEMBLY = "GCA_028858775.2"
POPULATION = "western_chimpanzee"
LIMITATIONS = [
    "Lane/combined concordance checks consistency; no independent donor identity is established.",
    "Eleven western reference donors are below VerifyBamID2's default minimum of 1000; the documented small-panel override is explicit.",
    "FREEMIX is exploratory and is not calibrated for chimpanzee mapping error, small-panel allele-frequency uncertainty, or every possible contaminant species/population.",
    "Two/four-PC agreement is a sensitivity analysis, not proof of accuracy; no automatic clean/pass threshold is imposed.",
    "No new chimp ancestry classification, variant calls, phasing, or remapping is performed.",
]


def file_signature(path):
    path = Path(path).resolve(strict=True)
    stat = path.stat()
    if not path.is_file() or stat.st_size == 0:
        raise ValueError(f"Required nonempty file: {path}")
    return {"path": str(path), "size": stat.st_size, "mtime_ns": stat.st_mtime_ns}


def index_path(path):
    path = Path(path)
    candidates = [Path(str(path) + ".csi"), Path(str(path) + ".tbi"),
                  Path(str(path) + ".bai"), path.with_suffix(".bai")]
    for candidate in candidates:
        if candidate.is_file() and candidate.stat().st_size:
            return candidate
    raise ValueError(f"Required index missing: {path}")


def atomic_json(path, value):
    path = Path(path)
    temporary = path.with_name(path.name + f".partial.{os.getpid()}")
    temporary.write_text(json.dumps(value, indent=2, allow_nan=False) + "\n")
    temporary.replace(path)


def cached_result(path, request):
    """Reuse only a complete current primary result; stale owned work is a miss.

    Source validation is deliberately performed by the caller, outside this
    cache check. An interrupted, edited, or malformed result may be recomputed
    in its existing owned output directory.
    """
    path = Path(path)
    try:
        value = json.loads(path.read_text())
        if (not isinstance(value, dict) or value.get("request") != request
                or value.get("execution_status") != "complete"
                or not isinstance(value.get("output_files"), list)):
            return None
        for signature in value["output_files"]:
            if not isinstance(signature, dict) or file_signature(signature["path"]) != signature:
                return None
    except (OSError, ValueError, TypeError, KeyError):
        return None
    return value


def archive_previous(paths):
    """Retain only explicitly named owned outputs before their regeneration.

    Besides preserving diagnostics, removing previous native outputs ensures
    that a command returning zero without creating fresh products cannot be
    mistaken for a successful new run.
    """
    suffix = f".previous.{time.time_ns()}"
    for path in dict.fromkeys(map(Path, paths)):
        if path.is_file() or path.is_symlink():
            path.replace(path.with_name(path.name + suffix))
        elif path.exists():
            raise ValueError(f"Expected owned output file, found another file type: {path}")


def run_command(command, log, cwd=None):
    command = list(map(str, command))
    with Path(log).open("a") as handle:
        handle.write("\n$ " + shlex.join(command) + "\n")
        handle.flush()
        subprocess.run(command, check=True, stdout=handle, stderr=handle, cwd=cwd)


def configure_output(path, threads):
    out = Path(path).resolve()
    out.mkdir(parents=True, exist_ok=True)
    temporary = out / "tmp"
    temporary.mkdir(exist_ok=True)
    os.environ.update(TMPDIR=str(temporary), TMP=str(temporary), TEMP=str(temporary),
                      OMP_NUM_THREADS=str(threads), OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
    return out


def clean_empty_temp(out):
    try:
        (Path(out) / "tmp").rmdir()
    except OSError:
        pass  # Never remove unrecognized retained diagnostics or input files.


def reference_metadata(args):
    metadata = existing.load_reference_manifest(args.reference_manifest, args.reference)
    if metadata.get("species") != "chimp" or metadata.get("assembly") != ASSEMBLY:
        raise ValueError(f"Expected chimp {ASSEMBLY} manifest")
    return metadata


def panel_sources(panel_root, metadata):
    sources = []
    roster = None
    for contig in metadata["autosomes"]:
        directory = Path(panel_root) / contig
        panel, description = directory / "panel.bcf", directory / "panel.json"
        info = json.loads(existing.require_file(description).read_text())
        if (info.get("schema") != "chimp_population_panel_v1"
                or info.get("species") != "chimp" or info.get("assembly") != ASSEMBLY
                or info.get("selected_population") != POPULATION
                or info.get("contigs") != {contig: metadata["lengths"][contig]}):
            raise ValueError(f"Unexpected native panel metadata: {description}")
        if info.get("accessibility_policy") != "Keep released positive-mask intervals; drop every repeated position and monomorphic marker":
            raise ValueError(f"Panel accessibility/duplicate policy not recognized: {description}")
        samples = info.get("samples", [])
        if len(samples) != 11 or len(set(samples)) != 11:
            raise ValueError(f"Expected eleven distinct western reference donors: {description}")
        if roster is None:
            roster = samples
        if samples != roster:
            raise ValueError(f"Panel sample roster/order differs: {description}")
        sources.append({"contig": contig, "panel": file_signature(panel),
                        "index": file_signature(index_path(panel)),
                        "metadata": file_signature(description), "info": info})
    return sources, roster


def select_markers(sources, samples, reference, spacing=MIN_SPACING, cap=MAX_MARKERS):
    """One streaming pass; evenly retain at most cap of the spaced candidates.

    This deliberately selects from the already-qualified native accessibility
    panel and does not use human-specific find-sites chromosome/PAR heuristics.
    """
    import pysam
    selected = []
    counts = Counter()
    per_contig = {}
    with pysam.FastaFile(str(reference)) as fasta:
        for source in sources:
            contig = source["contig"]
            previous = 0
            last_selected = -spacing
            contig_counts = Counter()
            with pysam.VariantFile(source["panel"]["path"]) as vcf:
                if list(vcf.header.samples) != samples:
                    raise ValueError(f"VCF sample order differs from metadata: {contig}")
                for (chrom, position), group in itertools.groupby(vcf, lambda r: (r.contig, r.pos)):
                    records = list(group)
                    contig_counts["input_records"] += len(records)
                    if chrom != contig or position <= previous:
                        raise ValueError(f"Unsorted or wrong-contig native panel: {contig}:{position}")
                    previous = position
                    if len(records) != 1:
                        contig_counts["excluded_repeated_position"] += len(records)
                        continue
                    record = records[0]
                    if set(record.filter.keys()) - {"PASS"}:
                        contig_counts["excluded_failed_filter"] += 1
                        continue
                    if len(record.alleles or ()) != 2 or any(len(a) != 1 or a not in "ACGT" for a in record.alleles):
                        contig_counts["excluded_not_biallelic_snp"] += 1
                        continue
                    genotypes = tuple(record.samples[s].get("GT") for s in samples)
                    if any(gt is None or len(gt) != 2 or any(a not in (0, 1) for a in gt) for gt in genotypes):
                        raise ValueError(f"Native panel contains missing/non-diploid GT: {contig}:{position}")
                    af = sum(sum(gt) for gt in genotypes) / (2 * len(samples))
                    if not MIN_AF <= af <= 1 - MIN_AF:
                        contig_counts["excluded_uncommon"] += 1
                        continue
                    if position - last_selected < spacing:
                        contig_counts["excluded_spacing"] += 1
                        continue
                    if fasta.fetch(contig, record.start, record.stop).upper() != record.ref:
                        raise ValueError(f"QC marker REF mismatch: {contig}:{position}")
                    selected.append((contig, position, record.ref, record.alts[0], genotypes, af))
                    last_selected = position
                    contig_counts["spaced_candidates"] += 1
            counts.update(contig_counts)
            per_contig[contig] = dict(contig_counts)
    before_cap = len(selected)
    if before_cap > cap:
        selected = [selected[(i * before_cap) // cap] for i in range(cap)]
    retained = Counter(r[0] for r in selected)
    for contig in per_contig:
        per_contig[contig]["retained"] = retained[contig]
    counts["excluded_even_subsample"] = before_cap - len(selected)
    counts["retained"] = len(selected)
    return selected, {"total": dict(counts), "per_contig": per_contig}


def export_markers(markers, samples, metadata, out):
    import pysam
    header = pysam.VariantHeader()
    for contig in metadata["autosomes"]:
        header.contigs.add(contig, length=metadata["lengths"][contig])
    header.add_meta("source", value=VERSION)
    header.add_meta("chimp_qc_policy", value="Derived accessible autosomal biallelic SNPs; all reference GT called; AF0.15-0.85; minimum10kb spacing; at most60000 evenly sampled markers. PASS denotes this resource selection.")
    header.info.add("AF", "A", "Float", "Alternate allele frequency recomputed from eleven reference genotypes")
    header.info.add("AN", 1, "Integer", "Called reference alleles")
    header.info.add("F_MISSING", 1, "Float", "Fraction of missing reference genotypes")
    header.formats.add("GT", 1, "String", "Genotype")
    for sample in samples:
        header.add_sample(sample)
    # Construct a separate sites-only header rather than modifying sample count.
    site_header = pysam.VariantHeader()
    for contig in metadata["autosomes"]:
        site_header.contigs.add(contig, length=metadata["lengths"][contig])
    site_header.info.add("AF", "A", "Float", "Alternate allele frequency in western reference panel")
    panel, sites = out / "panel.vcf.gz", out / "sites.vcf.gz"
    with pysam.VariantFile(str(panel), "wz", header=header) as dest, pysam.VariantFile(str(sites), "wz", header=site_header) as site_dest:
        for contig, position, ref, alt, genotypes, af in markers:
            record = dest.new_record(contig=contig, start=position - 1, alleles=(ref, alt))
            record.filter.add("PASS")
            record.info["AF"] = (af,)
            record.info["AN"] = 2 * len(samples)
            record.info["F_MISSING"] = 0.0
            for sample, gt in zip(samples, genotypes):
                record.samples[sample]["GT"] = gt
            dest.write(record)
            site = site_dest.new_record(contig=contig, start=position - 1, alleles=(ref, alt))
            site.filter.add("PASS")
            site.info["AF"] = (af,)
            site_dest.write(site)
    for path in (panel, sites):
        pysam.tabix_index(str(path), preset="vcf", force=True)
    return panel, sites


def validate_svd(prefix, markers, samples):
    """Validate documented v2.0.3 text products before accepting resources."""
    prefix = str(prefix)
    expected = [(c, str(p - 1), str(p), ref, alt) for c, p, ref, alt, _, _ in markers]
    with Path(prefix + ".bed").open() as handle:
        observed = [tuple(line.split()) for line in handle if line.strip()]
    if observed != expected:
        raise ValueError("VerifyBamID SVD marker coordinates/alleles differ from the selected resource")
    for suffix, width in (("UD", 4), ("mu", 2)):
        count = 0
        with Path(prefix + "." + suffix).open() as handle:
            for count, line in enumerate(handle, start=1):
                fields = line.split()
                if len(fields) != width:
                    raise ValueError(f"Unexpected {suffix} width at row {count}")
                if suffix == "mu":
                    if count > len(markers) or fields[0] != f"{markers[count-1][0]}:{markers[count-1][1]}":
                        raise ValueError("SVD mean marker order differs from selected markers")
                    fields = fields[1:]
                if any(not math.isfinite(float(value)) for value in fields):
                    raise ValueError(f"Nonfinite SVD {suffix} values at row {count}")
        if count != len(markers):
            raise ValueError(f"SVD {suffix} has {count} rows for {len(markers)} markers")
    # v2.0.3 also emits a sample-by-PC matrix; it is useful provenance.
    with Path(prefix + ".V").open() as handle:
        rows = [line.split() for line in handle if line.strip()]
    if [row[0] for row in rows] != samples or any(len(row) != 5 for row in rows):
        raise ValueError("SVD reference sample order/component count differs")
    if any(not math.isfinite(float(value)) for row in rows for value in row[1:]):
        raise ValueError("Nonfinite SVD reference sample coordinates")


def prepare(args):
    out = configure_output(args.output_dir, args.threads)
    metadata = reference_metadata(args)
    sources, samples = panel_sources(args.panel_root, metadata)
    request = {"version": VERSION, "reference": file_signature(args.reference),
               "reference_index": file_signature(str(args.reference) + ".fai"),
               "reference_manifest": file_signature(args.reference_manifest),
               "sources": [{k: v for k, v in s.items() if k != "info"} for s in sources],
               "policy": {"minimum_af": MIN_AF, "maximum_af": 1 - MIN_AF,
                          "minimum_spacing_bp": MIN_SPACING, "maximum_markers": MAX_MARKERS,
                          "minimum_markers": MIN_MARKERS, "svd_pcs": 4},
               "verifybamid": args.verifybamid, "threads": args.threads}
    primary = out / "assets.json"
    cached = cached_result(primary, request)
    if cached:
        clean_empty_temp(out)
        return cached
    markers, counts = select_markers(sources, samples, args.reference, spacing=MIN_SPACING, cap=MAX_MARKERS)
    if not MIN_MARKERS <= len(markers) <= MAX_MARKERS:
        raise ValueError(f"Need {MIN_MARKERS}..{MAX_MARKERS} chimp QC markers; selected {len(markers)}")
    if set(r[0] for r in markers) != set(metadata["autosomes"]):
        raise ValueError("Every declared autosome must contribute QC markers")
    archive_previous([primary])
    panel, sites = export_markers(markers, samples, metadata, out)
    svd = out / "verifybamid2"
    svd.mkdir(exist_ok=True)
    log = out / "prepare.log"
    archive_previous([log, *[Path(str(panel) + "." + ext) for ext in ("UD", "mu", "bed", "V")],
                      *[svd / ("panel." + ext) for ext in ("UD", "mu", "bed", "V")]])
    command = [args.verifybamid, "--RefVCF", panel, "--Reference", Path(args.reference).resolve(),
               "--NumPC", 4, "--NumSVDPCs", 4, "--GramSVD", "--SkipMinSampleCountCheck",
               "--IncludeChr", ",".join(metadata["autosomes"]), "--NumThread", args.threads,
               "--Output", svd / "build"]
    run_command(command, log, cwd=svd)
    svd_outputs = []
    for extension in ("UD", "mu", "bed", "V"):
        source = Path(str(panel) + "." + extension)
        existing.require_file(source)
        destination = svd / ("panel." + extension)
        source.replace(destination)
        svd_outputs.append(destination)
    validate_svd(svd / "panel", markers, samples)
    result = {"schema": "chimp_qc_assets_v1", "execution_status": "complete", "request": request,
              "species": "chimp", "assembly": ASSEMBLY, "population": POPULATION,
              "selected_samples": samples, "marker_counts": counts,
              "policy": request["policy"], "svd_num_pcs": 4,
              "outputs": {"sites": str(sites), "panel": str(panel),
                          "svd_prefix": str(svd / "panel"), "log": str(log)},
              "source_urls": [line for line in __doc__.splitlines() if line.startswith("https://")], "limitations": LIMITATIONS,
              "output_files": [file_signature(p) for p in [panel, str(panel) + ".tbi", sites,
                                                           str(sites) + ".tbi", *svd_outputs]]}
    atomic_json(primary, result)
    clean_empty_temp(out)
    return result


def run_estimate(args, out, pcs, request):
    primary = out / f"{args.sample}.contamination.pc{pcs}.json"
    specific = dict(request, num_pcs=pcs)
    cached = cached_result(primary, specific)
    if cached:
        return cached
    prefix = out / f"{args.sample}.contamination.pc{pcs}"
    log = Path(str(prefix) + ".log")
    archive_previous([primary, log, str(prefix) + ".selfSM", str(prefix) + ".Ancestry"])
    # v2.0.3 ContaminationEstimator::ReadMatrixUD explicitly reads only the
    # first numPC columns; a four-column resource supports both 2 and 4 PCs.
    command = [args.verifybamid, "--SVDPrefix", args.verifybamid_svd_prefix,
               "--Reference", args.reference, "--BamFile", args.bam, "--Output", prefix,
               "--NumPC", pcs, "--NumThread", args.threads, "--Seed", 12345,
               "--min-MQ", 20, "--min-BQ", 13, "--excl-flags", existing.EXCLUDE_FLAGS]
    try:
        run_command(command, log, cwd=out)
    except subprocess.CalledProcessError:
        if "Insufficient Available markers" not in log.read_text():
            raise
        result = {"status": "inconclusive_insufficient_markers", "freemix_fraction": None,
                  "freemix_percent": None, "metrics": {}, "output_files": []}
    else:
        table = existing.require_file(str(prefix) + ".selfSM")
        ancestry = existing.require_file(str(prefix) + ".Ancestry")
        rows = existing.table(table)
        if len(rows) != 1 or rows[0].get("SEQ_ID") != args.sample or "FREEMIX" not in rows[0]:
            raise ValueError(f"Unexpected VerifyBamID sample/result: {table}")
        value = existing.number(rows[0]["FREEMIX"])
        if value is None or not 0 <= value <= 1:
            raise ValueError(f"Invalid FREEMIX: {table}")
        result = {"status": "exploratory_small_panel_estimate", "freemix_fraction": value,
                  "freemix_percent": 100 * value, "metrics": rows[0],
                  "table": str(table), "ancestry_coordinates": str(ancestry),
                  "output_files": [file_signature(table), file_signature(ancestry)]}
    result.update(schema="chimp_contamination_v1", sample=args.sample,
                  execution_status="complete", request=specific, num_pcs=pcs,
                  log=str(log), interpretation=LIMITATIONS[2],
                  minimum_mapping_quality=20, minimum_base_quality=13,
                  excluded_sam_flags=existing.EXCLUDE_FLAGS)
    atomic_json(primary, result)
    return result


def run(args):
    out = configure_output(args.output_dir, args.threads)
    metadata = reference_metadata(args)
    assets_file = Path(args.assets).resolve() / "assets.json"
    assets = json.loads(existing.require_file(assets_file).read_text())
    if (assets.get("schema") != "chimp_qc_assets_v1" or assets.get("execution_status") != "complete"
            or assets.get("assembly") != ASSEMBLY or assets.get("population") != POPULATION):
        raise ValueError(f"Unexpected chimp QC resource: {assets_file}")
    for signature in assets.get("output_files", []):
        if file_signature(signature["path"]) != signature:
            raise ValueError(f"Changed resource: {signature['path']}")
    if assets["request"]["reference"] != file_signature(args.reference):
        raise ValueError("Chimp QC resources and BAM reference are not the same file version")
    args.somalier_sites = Path(assets["outputs"]["sites"])
    args.verifybamid_svd_prefix = Path(assets["outputs"]["svd_prefix"])
    args.reference_metadata, args.mapq, args.lane_rg = metadata, 20, None
    request = {"version": VERSION, "sample": args.sample, "bam": file_signature(args.bam),
               "bam_index": file_signature(index_path(args.bam)),
               "reference": file_signature(args.reference), "reference_manifest": file_signature(args.reference_manifest),
               "assets": file_signature(assets_file), "threads": args.threads,
               "tools": {k: getattr(args, k) for k in ("samtools", "bcftools", "somalier", "verifybamid")},
               "mapq": 20, "baseq": 13, "identity_min_depth": 7,
               "contamination_pcs": [2, 4], "excluded_flags": existing.EXCLUDE_FLAGS}
    primary = out / f"{args.sample}.chimp_qc.json"
    cached = cached_result(primary, request)
    if cached:
        clean_empty_temp(out)
        return cached
    archive_previous([primary])
    identity_path = out / f"{args.sample}.identity.json"
    identity = cached_result(identity_path, request)
    if identity is None:
        prefix, log = out / args.sample, out / f"{args.sample}.identity.tools.log"
        archive_previous([identity_path, log, *[str(prefix) + ".identity." + extension
                                             for extension in ("pairs.tsv", "samples.tsv", "html")]])
        lanes, groups = existing.read_groups(args, prefix, log)
        args.selected_lanes = lanes
        fingerprints_dir = Path(str(prefix) + ".fingerprints")
        archive_previous([fingerprints_dir / "combined" / (args.sample + ".somalier"),
                          *[fingerprints_dir / lane["directory"] / (args.sample + ".somalier")
                            for lane in lanes]])
        lanes, combined, sketches = existing.fingerprints(args, prefix, log)
        result = existing.identity(args, prefix, log, lanes, combined, sketches)
        identity = {"schema": "chimp_identity_v1", "sample": args.sample, "execution_status": "complete",
                    "request": request, "read_groups": groups, "identity": result,
                    "external_donor_identity": "not_established_by_lane_consistency",
                    "output_files": [file_signature(result[k]) for k in ("pairs_table", "samples_table", "html")]}
        atomic_json(identity_path, identity)
    estimates = {f"pc{pcs}": run_estimate(args, out, pcs, request) for pcs in (2, 4)}
    values = [estimates[f"pc{pcs}"]["freemix_percent"] for pcs in (2, 4)]
    estimates["sensitivity"] = {
        "absolute_difference_percentage_points": abs(values[0] - values[1]) if all(v is not None for v in values) else None,
        "interpretation": "Model sensitivity only; not an accuracy estimate or an acceptance threshold."}
    result = {"schema": "chimp_qc_run_v1", "sample": args.sample, "execution_status": "complete", "request": request,
              "identity": identity["identity"], "external_donor_identity": identity["external_donor_identity"],
              "contamination": estimates, "ancestry": {"status": "not_estimated", "population_source": "documented western ancestry; not inferred here"},
              "limitations": LIMITATIONS, "assets": str(assets_file),
              "output_files": [file_signature(p) for p in [identity_path,
                    out / f"{args.sample}.contamination.pc2.json", out / f"{args.sample}.contamination.pc4.json"]]
                    + identity["output_files"] + estimates["pc2"]["output_files"] + estimates["pc4"]["output_files"]}
    atomic_json(primary, result)
    clean_empty_temp(out)
    return result


def cli():
    parser = argparse.ArgumentParser(description=__doc__)
    actions = parser.add_subparsers(dest="action", required=True)
    for name in ("prepare", "run"):
        sub = actions.add_parser(name)
        sub.add_argument("--reference", type=Path, required=True)
        sub.add_argument("--reference-manifest", type=Path, required=True)
        sub.add_argument("--output-dir", type=Path, required=True)
        sub.add_argument("--threads", type=int, default=4)
        sub.add_argument("--verifybamid", default="VerifyBamID")
        if name == "prepare":
            sub.add_argument("--panel-root", type=Path, required=True)
        else:
            sub.add_argument("--sample", required=True)
            sub.add_argument("--bam", type=Path, required=True)
            sub.add_argument("--assets", type=Path, required=True)
            sub.add_argument("--samtools", default="samtools")
            sub.add_argument("--bcftools", default="bcftools")
            sub.add_argument("--somalier", default="somalier")
    args = parser.parse_args()
    if args.threads < 1:
        parser.error("--threads must be positive")
    if getattr(args, "sample", None) and not re.fullmatch(r"[A-Za-z0-9_.-]+", args.sample):
        parser.error("--sample must be a safe sample identifier")
    # Resolve all paths before invoking tools with their task output as cwd.
    for key in ("reference", "reference_manifest", "panel_root", "bam", "assets", "output_dir"):
        if hasattr(args, key):
            setattr(args, key, getattr(args, key).resolve())
    result = prepare(args) if args.action == "prepare" else run(args)
    print(json.dumps({"sample": result.get("sample"), "execution_status": result["execution_status"],
                      "output_directory": str(args.output_dir)}, sort_keys=True))


if __name__ == "__main__":
    cli()
