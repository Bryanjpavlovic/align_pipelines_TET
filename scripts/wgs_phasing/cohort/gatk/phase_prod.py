"""Rebuild independent read and population evidence on a staged GATK autosome.

Reuse the archived requests to identify evidence, maps and panels. The previous
donor calls, old phase and chromosome-specific scores are never phase inputs.
"""

from __future__ import annotations

import hashlib
import heapq
import importlib.util
import json
from pathlib import Path
from types import SimpleNamespace

HERE = Path(__file__).resolve().parent
FROZEN = HERE / "phase_bindings.json"
POLICY = "exclude_overlapping_reference_confidence_spans_v1"
OMISSION = "Autosomal GATK staging only. Retain existing non-autosomal products."


def require(condition, message):
    if not condition:
        raise ValueError(message)


def frozen(jobs, donor, chrom):
    """Scientific design from 16 Dec. Historical receipts are advisory."""
    saved = json.loads(FROZEN.read_text())
    design = saved["donors"][donor]
    unit = saved["units"][donor + "/" + chrom]
    notes = []
    for name in (f"read_{donor}_{chrom}", f"population_{donor}_{chrom}", f"evidence_{donor}"):
        path = jobs / name / "outputs/artifact.json"
        try:
            if hashlib.sha256(path.read_bytes()).hexdigest() != saved["receipt_sha256"][name]:
                notes.append(f"Different original receipt: {name}")
        except OSError:
            notes.append(f"Original receipt unavailable: {name}")
    return design, unit, saved["members"][design["panel_model"]], notes


def requests(row, chrom, call, manifest, design, unit):
    donor, species = row["donor"], row["species"]
    require(
        row["policy"] == "STAGE_GATK_FULL"
        and species in {"human", "chimp"}
        and donor not in {"H1", "H9", "KOLF"},
        "Donor outside GATK staging scope",
    )
    require(
        chrom in manifest["autosomes"]
        and manifest["species"] == species
        and set(row["native_autosomes"].split(",")) == set(manifest["autosomes"]),
        f"Not a staged native autosome: {donor} {chrom}",
    )
    envelope = dict(
        sample=donor,
        version=row["version"],
        sex=row["sex"],
        species=species,
        biological_species=species,
        reference=str(row["native_fasta"]),
        reference_manifest=str(row["reference_manifest"]),
    )
    require(
        all(design[key] == row[key] for key in ("donor", "species", "sex"))
        and design["native_fasta"] == str(row["native_fasta"])
        and design["donor_bam"] == str(row["input_donor_bam"]),
        "Incompatible archived donor or reference",
    )
    expected_model = (
        "human" if species == "human" else ("western_kevin" if donor == "C8861" else "western")
    )
    a = unit["artifacts"]
    require(
        design["panel_model"] == expected_model
        and a["identity_verified"] is True
        and donor in a["target_aliases"],
        "Unexpected original panel binding",
    )
    omitted = {manifest["x_contig"]: OMISSION}
    if row["sex"] == "male":
        omitted[manifest["y_contig"]] = OMISSION
    vcf, gvcf = str(call["vcf"]), str(call["gvcf"])
    req = dict(
        envelope,
        operation="read_phase",
        contig=chrom,
        evidence_bam=design["evidence"],
        vcf=vcf,
        gvcf=gvcf,
        omitted_contigs=omitted,
    )
    pop = dict(envelope, chrom=chrom, caller=vcf, gvcf=gvcf, artifacts=a, panel_model=expected_model)
    return req, pop


def extend(intervals, start, stop):
    """Append to a sorted union of half-open intervals."""
    if start >= stop:
        return
    if intervals and start <= intervals[-1][1]:
        intervals[-1] = intervals[-1][0], max(intervals[-1][1], stop)
    else:
        intervals.append((start, stop))


def confidence(p, args, reference, length, qc):
    """Adapt the Dec 15 overlap sweep to the sanitized, block-only GATK input.

    Raw ERC conflicts and direct caller spans were already subtracted upstream.
    Exclude additional overlapping confidence spans and reapply normalized
    variant exclusions here. Gaps between blocks supply no genotype.
    """
    overlaps = []
    previous, covered_end, count, conflicts = -1, 0, 0, 0
    require(args.gvcf is not None, "Missing staged GATK reference evidence")
    with p.pysam.VariantFile(str(args.gvcf)) as source:
        require(
            list(source.header.samples) == [args.sample]
            and source.header.contigs[args.contig].length == length,
            "Wrong reference-confidence sample or length",
        )
        for v in source:
            start, stop = v.start, v.stop
            sample = v.samples[args.sample]
            if not (
                v.contig == args.contig
                and previous <= start
                and 0 <= start < stop <= length
                and len(v.ref) == 1
                and reference.fetch(v.contig, start, start + 1).upper() == v.ref.upper()
                and v.alts == ("<NON_REF>",)
                and sample.get("GT") == (0, 0)
                and set(v.filter) == {"PASS"}
                and (sample.get("GQ") or 0) >= 20
                and (sample.get("MIN_DP") or 0) >= 1
            ):
                raise ValueError(f"Invalid sanitized GATK confidence block at {v.contig}:{v.pos}")
            if start < covered_end:
                extend(overlaps, start, min(covered_end, stop))
                conflicts += 1
            previous, covered_end = start, max(stop, covered_end)
            count += 1
    require(count > 0, "No usable GATK reference blocks")
    args.excluded_confidence = overlaps
    qc.update(
        policy=POLICY,
        blocks=count,
        overlaps=conflicts,
        ambiguous_intervals=len(overlaps),
        ambiguous_bases=sum(hi - lo for lo, hi in overlaps),
    )


def exclusions(p, args):
    # write_target has just validated sorting and chromosome, sample and REF.
    merged = []
    with p.pysam.VariantFile(str(args.vcf)) as master:
        normalized = ((v.start, v.stop) for v in master)
        for lo, hi in heapq.merge(normalized, args.excluded_confidence):
            extend(merged, lo, hi)
    return merged, [lo for lo, hi in merged]


def producer(qc):
    """Use task-private hooks so no other worker sees a changed legacy module."""
    spec = importlib.util.spec_from_file_location(
        "_gatk_population", HERE / "legacy/production_population.py"
    )
    p = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(p)
    p.core = SimpleNamespace(**vars(p.core))
    restart = p.restart_binding

    def binding(*args):
        current = restart(*args)
        require(
            current["panel_binding_hold"] is None, f"Panel unavailable: {current['panel_binding_hold']}"
        )
        current["population_repair"] = dict(
            policy=POLICY, source_sha256=p.digest(__file__), archived_bindings_sha256=p.digest(FROZEN)
        )
        return current

    p.restart_binding = binding
    p.check_gvcf = lambda args, ref, length: confidence(p, args, ref, length, qc)
    p.core.variant_exclusions = lambda args: exclusions(p, args)
    return p


def audit(read, population, design, frozen_unit, members, chrom):
    require(
        population.get("population_status") == "phased" and not population.get("held_reason"),
        f"Population phasing incomplete for {chrom}: {population.get('held_reason')}",
    )
    panel = population["panel"]
    require(
        all(panel[k] == frozen_unit[k] for k in ("source", "metadata", "catalog"))
        and panel["members"] == members
        and panel["excluded_exact_aliases"] == design["excluded"],
        f"Panel identity, membership or exclusions changed for {chrom}",
    )
    settings = population["settings"]
    require(
        all(settings[key] == value for key, value in design["settings"].items())
        and settings["impute"] is False,
        f"Unexpected population settings for {chrom}",
    )
    (unit,) = population["metrics"]["units"]
    aux = unit["auxiliary"]
    added = aux["counts"].get("added_auxiliary_reference_snps", 0)
    require(
        unit["unit"] == chrom
        and unit["engine"] == design["engine"]
        and aux["enabled"] is True
        and aux["minimum_reference_block_GQ"] == 20
        and aux["minimum_reference_block_MIN_DP"] == 1
        and added > 0
        and aux["minimum_panel_MAC_for_auxiliary_sites_only"] == settings["aux_min_mac"],
        f"Missing or incompatible population reference evidence for {chrom}",
    )
    val = population["validation"]
    reads = read["read"]
    require(
        read["input_counts"] == population["metrics"]["input"]
        and read["input_counts"]["input_records"]
        == read["products"]["read"]["records"]
        == val["records"]
        and val["genotype_changes"] == val["nonphase_record_changes"] == 0
        and reads["phased_heterozygotes"] >= 2
        and val["phased_heterozygotes"] >= 2,
        f"Population and read products disagree or are empty for {chrom}",
    )
    return dict(
        records=val["records"],
        read_phased=reads["phased_heterozygotes"],
        read_blocks=reads["blocks"],
        population_phased=val["phased_heterozygotes"],
        population_blocks=val["phase_blocks"],
        auxiliary_reference_snps=added,
        previous_auxiliary_reference_snps=frozen_unit["aux"],
        engine=unit["engine"],
        model=population["panel_model"],
    )


def run(row, chrom, out, threads, call):
    """One exclusive task directory. Return stable paths only after both checks."""
    from legacy import production_native as native

    jobs = Path(row["jobs"]).resolve()
    out = Path(out).resolve()
    for path in (out, Path(call["vcf"]), Path(call["gvcf"])):
        require(
            path.is_absolute()
            and jobs.parent not in path.resolve().parents
            and path.resolve() != jobs.parent,
            "Expected staging outside production",
        )
    donor = row["donor"]
    design, unit, members, notes = frozen(jobs, donor, chrom)
    if notes:
        print("Archive warning:", ", ".join(notes), flush=True)
    manifest = native.read_json(row["reference_manifest"])
    read_req, pop_req = requests(row, chrom, call, manifest, design, unit)

    pop_qc = {}
    p = producer(pop_qc)
    rd, pd = out / "read", out / "population"
    rd.mkdir(parents=True, exist_ok=True)
    read_path = native.Stage(read_req, rd, threads).execute()
    read = native.read_json(read_path)
    read_metrics = native.read_json(read["outputs"]["phase_metrics"])
    pop = p.run(pop_req, pd, threads)
    qc_path = pd / "reference_blocks.json"
    if pop_qc:
        native.atomic_json(qc_path, pop_qc)
    elif qc_path.exists():
        pop_qc = native.read_json(qc_path)
    else:
        # Interrupted immediately after the native population receipt was written.
        with p.pysam.FastaFile(read_req["reference"]) as fa:
            confidence(
                p,
                SimpleNamespace(contig=chrom, sample=donor, gvcf=read_req["gvcf"]),
                fa,
                manifest["lengths"][chrom],
                pop_qc,
            )
        native.atomic_json(qc_path, pop_qc)
    summary = audit(read_metrics, pop, design, unit, members, chrom)
    return dict(
        read_artifact=str(read_path),
        population_artifact=str(pd / "artifact.json"),
        confidence=pop_qc,
        provenance_warnings=notes,
        **summary,
    )
