"""Read, population and core phase only for the provisional DeepVariant 40x set.

Caller genotypes come from the new template subset. Physical phase uses the
original full-depth proper-pair evidence. Only unambiguous, supported 0/0
blocks can supply temporary panel markers. No pedigree or Hi-C contribution.
"""

from __future__ import annotations

import fcntl
import hashlib
import heapq
import importlib.util
import json
import subprocess
from pathlib import Path
from types import SimpleNamespace

from legacy import production_native as native

HERE = Path(__file__).resolve().parent
FROZEN = HERE / "phase_bindings.json"
POLICY = "exclude_overlapping_reference_confidence_spans_v1"
OMISSION = "Temporary 40x-target autosomal DeepVariant set. Keep all non-autosomal products unchanged."


def require(condition, message):
    if not condition:
        raise ValueError(message)


def frozen(jobs, donor, chrom):
    """Scientific design from 16 Dec. Historical receipts are advisory."""
    saved = json.loads(FROZEN.read_text())
    design = saved["donors"][donor]
    unit = saved["units"][donor + "/" + chrom]
    notes = []
    for name in (
        f"read_{donor}_{chrom}",
        f"population_{donor}_{chrom}",
        f"evidence_{donor}",
    ):
        path = jobs / name / "outputs/artifact.json"
        try:
            if (
                hashlib.sha256(path.read_bytes()).hexdigest()
                != saved["receipt_sha256"][name]
            ):
                notes.append(f"Different original receipt: {name}")
        except OSError:
            notes.append(f"Original receipt unavailable: {name}")
    return design, unit, saved["members"][design["panel_model"]], notes


def requests(row, chrom, call, manifest, design, unit):
    donor, species = row["donor"], row["species"]
    require(
        row["policy"] == "TEMP_DV40"
        and species == "chimp"
        and donor not in {"H1", "H9", "KOLF"},
        "Donor outside temporary DeepVariant staging scope",
    )
    require(
        chrom in manifest["autosomes"]
        and manifest["species"] == species
        and set(row["native_autosomes"].split(",")) == set(manifest["autosomes"]),
        f"Not a staged native autosome: {donor} {chrom}",
    )
    envelope = {
        "sample": donor,
        "version": row["version"],
        "sex": row["sex"],
        "species": species,
        "biological_species": species,
        "reference": str(row["native_fasta"]),
        "reference_manifest": str(row["reference_manifest"]),
    }
    require(
        all(design[key] == row[key] for key in ("donor", "species", "sex"))
        and design["native_fasta"] == str(row["native_fasta"])
        and design["donor_bam"] == str(row["input_donor_bam"]),
        "Incompatible archived donor or reference",
    )
    expected_model = "western_kevin" if donor == "C8861" else "western"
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
    pop = dict(
        envelope,
        chrom=chrom,
        caller=vcf,
        gvcf=gvcf,
        artifacts=a,
        panel_model=expected_model,
    )
    return req, pop


def extend(intervals, start, stop):
    """Append a nonempty half-open interval in start order, merging its union."""
    if start >= stop:
        return
    if intervals and start <= intervals[-1][1]:
        intervals[-1] = (intervals[-1][0], max(intervals[-1][1], stop))
    else:
        intervals.append((start, stop))


def scan_gvcf(records, args, reference, length, is_block):
    # For sorted records these two maxima suffice, even for nested or
    # identical starts. Include block/variant conflicts in either order.
    previous = -1
    covered_end = block_end = 0
    overlaps, variants = [], []
    conflict_records = 0
    for record in records:
        start, stop = record.start, record.stop
        if record.contig != args.contig or start < previous:
            raise ValueError("gVCF must be sorted and chromosome-local")
        previous = start
        if (
            not 0 <= start < stop <= length
            or start + len(record.ref) > stop
            or reference.fetch(args.contig, start, start + len(record.ref)).upper()
            != record.ref.upper()
        ):
            raise ValueError(
                f"gVCF REF/interval differs from native reference at {args.contig}:{record.pos}"
            )
        ref_block = is_block(record)
        end = min(stop, covered_end if ref_block else block_end)
        if start < end:
            extend(overlaps, start, end)
            conflict_records += 1
        if ref_block:
            block_end = max(block_end, stop)
        else:
            extend(variants, start, stop)
        covered_end = max(covered_end, stop)
    args.overlap_qc = {
        "policy": POLICY,
        "coordinate_system": "zero-based half-open",
        "records_overlapping_previous_confidence_or_variant": conflict_records,
        "ambiguous_intervals": len(overlaps),
        "ambiguous_bases": sum(end - start for start, end in overlaps),
        "first_intervals": overlaps[:20],
    }
    args.gvcf_exclusions = list(heapq.merge(variants, overlaps))


def check_gvcf(p, args, reference, length):
    if args.gvcf is None:
        raise p.PopulationHold(
            "gvcf_unavailable_for_validated_observed_reference_route"
        )
    with p.pysam.VariantFile(str(args.gvcf)) as handle:
        if list(handle.header.samples) != [args.sample]:
            raise ValueError("gVCF has a different target sample")
        if (
            args.contig not in handle.header.contigs
            or handle.header.contigs[args.contig].length != length
        ):
            raise ValueError("gVCF/reference contig lengths differ")
        scan_gvcf(handle, args, reference, length, p.core.reference_block)


def variant_exclusions(p, args):
    # write_target already verified the master order, sample, contig and REF.
    # Merge the original normalized variant intervals with all raw variant
    # spans and ambiguous confidence intersections in one ordered pass.
    with p.pysam.VariantFile(str(args.vcf)) as handle:
        normalized = ((v.start, v.stop) for v in handle)
        merged = []
        for start, end in heapq.merge(normalized, args.gvcf_exclusions):
            extend(merged, start, end)
    del args.gvcf_exclusions
    return merged, [start for start, end in merged]


def producer(qc):
    """Use task-private hooks so no other worker sees a changed legacy module."""
    spec = importlib.util.spec_from_file_location(
        "_dv40_population", HERE / "legacy/production_population.py"
    )
    p = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(p)
    p.core = SimpleNamespace(**vars(p.core))
    restart = p.restart_binding

    def binding(*args):
        current = restart(*args)
        require(
            current["panel_binding_hold"] is None,
            f"Panel unavailable: {current['panel_binding_hold']}",
        )
        current["population_repair"] = {
            "policy": POLICY,
            "source_sha256": p.digest(__file__),
            "archived_bindings_sha256": p.digest(FROZEN),
        }
        return current

    p.restart_binding = binding

    def validate_blocks(args, ref, length):
        check_gvcf(p, args, ref, length)
        qc.update(args.overlap_qc)

    p.check_gvcf = validate_blocks
    p.core.variant_exclusions = lambda args: variant_exclusions(p, args)
    return p


def audit(read, population, design, frozen_unit, members, chrom):
    require(
        population.get("population_status") == "phased"
        and not population.get("held_reason"),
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
        and aux["minimum_panel_MAC_for_auxiliary_sites_only"]
        == settings["aux_min_mac"],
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
    return {
        "records": val["records"],
        "read_phased": reads["phased_heterozygotes"],
        "read_blocks": reads["blocks"],
        "population_phased": val["phased_heterozygotes"],
        "population_blocks": val["phase_blocks"],
        "auxiliary_reference_snps": added,
        "previous_auxiliary_reference_snps": frozen_unit["aux"],
        "engine": unit["engine"],
        "model": population["panel_model"],
    }


def check_evidence(row, design):
    """Confirm the selected evidence is bound to the full-depth donor BAM."""
    path = Path(row["jobs"]) / ("evidence_" + row["donor"]) / "outputs/artifact.json"
    artifact = native.read_json(path)
    require(
        artifact["operation"] == "evidence"
        and artifact["status"] == "complete"
        and artifact["sample"] == row["donor"]
        and artifact["version"] == row["version"]
        and artifact["outputs"]["evidence_bam"] == design["evidence"]
        and artifact["outputs"]["evidence_bam_index"] == design["evidence_index"]
        and artifact["reference_manifest_sha256"]
        == native.digest(row["reference_manifest"]),
        f"Unexpected full-depth evidence receipt at {path}",
    )
    for key, paths in [
        (artifact["binding"]["inputs"], [design["donor_bam"]]),
        (artifact["files"], [design["evidence"], design["evidence_index"]]),
    ]:
        records = {item["path"]: item for item in key}
        for name in paths:
            current = native.stamp(name)
            expected = records[str(Path(name).resolve())]
            require(
                all(current[k] == expected[k] for k in current),
                f"Original evidence changed at {name}",
            )


def run(row, chrom, out, threads, call):
    """Phase new calls with fresh independent read and population branches."""
    _, autos, _ = _scope(row, out)
    require(chrom in autos, "Need an autosomal contig")
    jobs, out = Path(row["jobs"]).resolve(), Path(out).resolve()
    for name in ("vcf", "gvcf"):
        path = Path(call[name])
        require(
            path.is_absolute() and jobs.parent.parent not in path.resolve().parents,
            f"Refuse original production calls as staging input: {path}",
        )
    donor = row["donor"]
    design, unit, members, notes = frozen(jobs, donor, chrom)
    check_evidence(row, design)
    if notes:
        print("Archive warning", ", ".join(notes), flush=True)
    manifest = native.read_json(row["reference_manifest"])
    read_req, pop_req = requests(row, chrom, call, manifest, design, unit)
    rd, pd = out / "read", out / "population"
    rd.mkdir(parents=True)
    try:
        read_path = native.Stage(read_req, rd, threads).execute()
    except subprocess.CalledProcessError as exc:
        raise RuntimeError(
            f"Read phasing failed. Inspect {rd / 'work/read_phase.log'}"
        ) from exc
    read = native.read_json(read_path)
    read_metrics = native.read_json(read["outputs"]["phase_metrics"])
    pop_qc = {}
    pop = producer(pop_qc).run(pop_req, pd, threads)
    summary = audit(read_metrics, pop, design, unit, members, chrom)
    require(pop_qc.get("policy") == POLICY, "Missing gVCF overlap audit")
    native.atomic_json(pd / "reference_blocks.json", pop_qc)
    return dict(
        read_artifact=str(read_path),
        population_artifact=str(pd / "artifact.json"),
        confidence=pop_qc,
        provenance_warnings=notes,
        **summary,
    )


def _scope(row, out):
    require(
        row["policy"] == "TEMP_DV40"
        and row["non_autosomal_action"] == "KEEP_CURRENT"
        and row["donor"] not in ("H1", "H9", "KOLF")
        and row["species"] == "chimp"
        and row["sex"] in ("male", "female"),
        "Donor is outside the staged autosomal policy",
    )
    jobs = Path(row["jobs"]).resolve()
    require(
        jobs.name == "jobs"
        and jobs.parent.parent not in Path(out).resolve().parents
        and jobs.parent.parent != Path(out).resolve(),
        "Cannot stage in the production tree",
    )
    manifest = str(row["reference_manifest"])
    ref = native.read_json(manifest)
    roster = row["native_autosomes"].split(",")
    sex_chroms = [ref["x_contig"]] + ([ref["y_contig"]] if row["sex"] == "male" else [])
    order = [
        c
        for c in ref["nuclear_contigs"]
        if not (row["sex"] == "female" and c == ref["y_contig"])
    ]
    autos = [c for c in order if c not in sex_chroms]
    require(
        set(autos) == set(roster) == set(ref["autosomes"])
        and len(autos) == len(roster) == int(row["autosomes_to_stage"])
        and ref["species"] == row["species"]
        and all(row["lengths"][c] == ref["lengths"][c] for c in autos),
        "Roster and native manifest disagree",
    )
    envelope = {
        "sample": row["donor"],
        "version": row["version"],
        "reference": str(row["native_fasta"]),
        "sex": row["sex"],
        "species": row["species"],
        "reference_manifest": manifest,
        "reference_manifest_sha256": native.digest(manifest),
        "omitted_contigs": {c: OMISSION for c in sex_chroms},
    }
    return envelope, autos, order


def _spec(row, env, autos, calls, phases):
    require(
        all(set(group) == set(autos) for group in (calls, phases)),
        "Require calls and both phase sources on all native autosomes",
    )
    owner = {
        k: env[k]
        for k in ("sample", "version", "reference", "reference_manifest_sha256")
    }
    production = Path(row["jobs"]).resolve().parent.parent

    def staged(path):
        p = Path(path)
        require(
            p.is_absolute() and production not in p.resolve().parents and p.is_file(),
            f"Missing or non-staged source {p}",
        )
        return str(p)

    def load(path, chrom, schema):
        data = native.read_json(staged(path))
        require(
            data.get("schema") == schema
            and data.get("status") == "complete"
            and data.get("chrom", data.get("contig")) == chrom
            and all(data.get(k) == v for k, v in owner.items())
            and all(
                data.get(k, env[k]) == env[k]
                for k in ("sex", "species", "reference_manifest")
            ),
            f"Wrong or incomplete phase artifact for {env['sample']} {chrom} at {path}",
        )
        return data

    sources = {
        role: dict(owner, role=role, shards={})
        for role in ("caller", "gvcf", "reads", "population")
    }
    provenance = {}
    for c in autos:
        pair = {k: staged(calls[c][k]) for k in ("vcf", "gvcf")}
        provenance[c] = {
            k: str(phases[c][k]) for k in ("read_artifact", "population_artifact")
        }
        read = load(provenance[c]["read_artifact"], c, "production_native_artifact_v1")
        pop = load(provenance[c]["population_artifact"], c, "production_population_v1")
        require(
            read["operation"] == "read_phase"
            and read["selected_contigs"] == autos
            and all(read["binding"]["request"].get(k) == v for k, v in pair.items())
            and pop["population_status"] == "phased"
            and pop["inputs"]["caller"]["path"] == str(Path(pair["vcf"]).resolve())
            and pop["inputs"]["gvcf"]["path"] == str(Path(pair["gvcf"]).resolve()),
            f"Stale call binding or missing population phase for {c}",
        )
        sources["caller"]["shards"][c] = pair["vcf"]
        sources["gvcf"]["shards"][c] = pair["gvcf"]
        sources["reads"]["shards"][c] = staged(read["outputs"]["reads"])
        sources["population"]["shards"][c] = staged(pop["outputs"]["population"])
    return dict(
        env,
        schema="native_phase_v1",
        sources=sources,
        optional=[],
        policy=row["policy"],
        phase_artifacts=provenance,
    )


def _execute(req, out, threads):
    dest = Path(out).resolve() / "native"
    dest.mkdir(parents=True, exist_ok=True)
    with (dest / ".production.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        try:
            path = native.Stage(req, dest, threads).execute()
        except subprocess.CalledProcessError as exc:
            label = "compose" if req["operation"] == "compose" else "gather_phase"
            log = dest / "work" / (label + ".log")
            raise RuntimeError(f"{label} failed. Inspect {log}") from exc
    return dict(native.read_json(path)["outputs"], artifact=str(path))


def compose(row, chrom, out, threads, calls, phases):
    env, autos, _ = _scope(row, out)
    require(chrom in autos, "Composition accepts a single native autosome")
    spec = _spec(row, env, autos, calls, phases)
    result = _execute(
        dict(env, operation="compose", contig=chrom, spec=spec), out, threads
    )
    metrics = native.read_json(result["metrics"])
    expected = ["population", "reads"]
    require(
        metrics["gvcf_overlap_observed"]
        and metrics["invariants"]["phased_sites"] >= 2
        and all(metrics["source_sites"].get(key, 0) >= 2 for key in expected),
        f"Missing autosomal phase evidence for {chrom}. Inspect {result['metrics']}",
    )
    return result


def gather(row, out, threads, components):
    env, autos, order = _scope(row, out)
    require(
        set(components) == set(autos), "Gather requires exactly the native autosomes"
    )
    files = {c: str(components[c]["artifact"]) for c in autos}
    spec = native.read_json(files[autos[0]])["binding"]["request"]["spec"]
    require(
        spec["policy"] == row["policy"]
        and spec["optional"] == []
        and all(spec[k] == v for k, v in env.items()),
        "Wrong staged specification",
    )
    # Native gather checks every whole-contig identity against this same spec,
    # confirms indexed and sequential hashes, and audits against the new calls.
    req = dict(
        env, operation="gather", kind="phase", spec=spec, compose_artifacts=files
    )
    result = _execute(req, out, threads)
    new = native.read_json(result["summary"])
    require(
        new["expected_order"] == order
        and new["published_order"] == autos
        and new["omitted"] == env["omitted_contigs"]
        and not new["complete_nuclear"],
        "Gathered data do not match the declared autosomal scope",
    )
    return dict(result, index=result["csi"])
