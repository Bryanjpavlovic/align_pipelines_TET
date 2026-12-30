#!/usr/bin/env python3
"""Produce real, optional native FAMILY or HIC phase components for one autosome.

The complete caller stream remains the genotype owner. Held/empty auxiliary
evidence is recorded explicitly and does not require changing ordinary READ phase.
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from contextlib import ExitStack
import csv
import hashlib
from itertools import groupby, zip_longest
import json
from pathlib import Path
import random
import re
import sys

import pysam

CORE = Path(__file__).resolve().parent / "wgs_phasing" / "core"
sys.path.insert(0, str(CORE))
from records import Reference, header, product, target_index, write_candidate, text_open
from optional import hic, emit_component
from family import family_phase, Genotypes, transmissions


class Held(Exception):
    """A specific optional input cannot yet supply production evidence."""


def load(value):
    return json.loads(Path(value).read_text()) if isinstance(value, str) else value


def save(path, value):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    temp = path.with_name(path.name + ".partial")
    temp.write_text(json.dumps(value, indent=2, sort_keys=True) + "\n")
    temp.replace(path)


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def artifact_path(value, request, role):
    obj = load(value)
    if not isinstance(obj, dict):
        raise Held(f"{role} artifact must be an object or a JSON-file path")
    if obj.get("state", obj.get("status", "ready")) not in ("ready", "complete", "completed", "COMPLETE"):
        raise Held(f"{role} artifact is not ready: {obj.get('state')}")
    for k in ("sample", "version", "reference"):
        if obj.get(k) is not None and obj[k] != request[k]:
            raise Held(f"{role} artifact has a different {k}")
    outputs = obj.get("outputs", {})
    aliases = ("reads", "vcf") if role == "reads" else ("vcf", "caller", "normalized")
    path = next((outputs[k] for k in aliases if outputs.get(k)), None)
    path = path or next((obj[k] for k in ("vcf", "path", "complete") if obj.get(k)), None)
    if not path and obj.get("shards"):
        path = obj["shards"].get(request["chrom"])
    if not path or not Path(path).is_file():
        raise Held(f"{role} artifact does not provide an existing VCF for {request.get('chrom', 'the full nuclear target')}")
    return Path(path)


def shard(source, destination, sample, chrom, length):
    """Materialize one native chromosome, retaining caller fields and multiplicity."""
    with pysam.VariantFile(str(source)) as v:
        if list(v.header.samples) != [sample]:
            raise Held(f"VCF sample mismatch: {source}")
        if chrom not in v.header.contigs or v.header.contigs[chrom].length != length:
            raise Held(f"VCF reference dictionary mismatch: {source}")
    meta, columns = header(source, sample)
    index = next((Path(str(source) + suffix) for suffix in (".csi", ".tbi") if Path(str(source) + suffix).is_file()), None)
    with destination.open("w") as out:
        out.writelines(meta)
        out.write(columns)
        if index:
            with pysam.TabixFile(str(source), index=str(index)) as tab:
                if chrom in tab.contigs:
                    for line in tab.fetch(chrom):
                        out.write(line + "\n")
        else:
            with text_open(source) as stream:
                for line in stream:
                    if not line.startswith("#") and line.split("\t", 1)[0] == chrom:
                        out.write(line)
    return destination


def source_rows(request):
    obj = load(request.get("units_manifest", request.get("units", [])))
    rows = obj.get("units", []) if isinstance(obj, dict) else obj
    if not isinstance(rows, list):
        raise Held("Hi-C units must be a list or an object with a units list")
    return [dict(x) for x in rows if x.get("sample", x.get("sequenced_individual")) == request["sample"]]


def accepted_units(request, require_identity=True):
    accepted, held = [], []
    seen_units, seen_files = set(), set()
    for row in source_rows(request):
        reasons = []
        unit = row.get("unit")
        bam = row.get("bam")
        ref = row.get("reference", row.get("reference_fasta"))
        if not unit or not bam:
            reasons.append("missing_unit_or_bam")
        elif unit in seen_units or str(Path(bam).resolve()) in seen_files:
            reasons.append("repeated_source_delivery")
        else:
            seen_units.add(unit)
            seen_files.add(str(Path(bam).resolve()))
        if row.get("role", "public_hic") != "public_hic" or row.get("assay", "HiC") != "HiC":
            reasons.append("not_HiC")
        if ref != request["reference"]:
            reasons.append("reference_mismatch")
        if not row.get("experiment_accession"):
            reasons.append("physical_experiment_unresolved")
        if not row.get("protocol"):
            reasons.append("protocol_unresolved")
        if require_identity and (row.get("identity_qualified") is not True or not row.get("identity_evidence")):
            reasons.append("same_donor_identity_unqualified")
        if bam and not Path(bam).is_file():
            reasons.append("bam_unavailable")
        if reasons:
            held.append(dict(unit=unit, reasons=reasons))
        else:
            accepted.append(row)
    return accepted, held


def prepare_contacts(units, request, work, threads, whole=False):
    """Deduplicate each true experiment across runs, then collate all domains.

    Only primary, mapped, same-autosome paired records are selected. Fetching the
    entire chromosome retains both ends of every eligible cis pair irrespective
    of insert length or proper-pair flag. Different-chromosome contacts cannot
    join two phase blocks on this chromosome and are counted as excluded.
    """
    chrom, sample = request.get("chrom"), request["sample"]
    manifest = load(request["reference_manifest"])
    with pysam.FastaFile(request["reference"]) as reference:
        lengths = dict(zip(reference.references, reference.lengths)) if whole else {chrom: request["length"]}
    refids = {c: i for i, c in enumerate(lengths)}
    allowed = set(manifest["autosomes"]) if whole else {chrom}
    groups = defaultdict(list)
    for unit in units:
        groups[unit["experiment_accession"]].append(unit)
    outputs, reports = [], []
    for group_no, (experiment, rows) in enumerate(sorted(groups.items())):
        if len({r["protocol"] for r in rows}) != 1:
            raise Held(f"Experiment {experiment} has conflicting protocols")
        base = work / f"experiment_{group_no:03d}"
        base.mkdir(parents=True, exist_ok=True)
        unique = base / "unique.bam"
        checkpoint = base / "prepared_group.json"
        cache_key = None
        if whole:
            stamps = []
            for row in rows:
                path = Path(row["bam"]).resolve()
                stat = path.stat()
                stamps.append([row["unit"], str(path), stat.st_size, stat.st_mtime_ns,
                               row.get("bam_sample", sample), row["protocol"]])
            cache_key = hashlib.sha256(json.dumps(dict(sample=sample, experiment=experiment,
                group=group_no, sources=stamps, manifest=digest(request["reference_manifest"]),
                implementation=digest(__file__)), sort_keys=True).encode()).hexdigest()
            if checkpoint.is_file() and unique.is_file() and Path(str(unique) + ".bai").is_file():
                previous = load(str(checkpoint))
                if previous.get("key") == cache_key:
                    reports.append(previous["report"])
                    outputs.append(unique)
                    continue
        h = {"HD": {"VN": "1.6", "SO": "unsorted"},
             "SQ": [{"SN": c, "LN": length} for c, length in lengths.items()], "RG": []}
        inputs = []
        for unit_no, row in enumerate(rows):
            with pysam.AlignmentFile(row["bam"], "rb") as source:
                if not source.has_index():
                    raise Held(f"Hi-C source needs an index: {row['unit']}")
                if any(c not in source.references or source.get_reference_length(c) != lengths[c] for c in allowed):
                    raise Held(f"Hi-C dictionary differs for {row['unit']}")
                rg = source.header.to_dict().get("RG", [])
                if not rg or any(r.get("SM") != row.get("bam_sample", sample) for r in rg):
                    raise Held(f"Hi-C BAM sample differs for {row['unit']}")
                names = {}
                for rg_no, original in enumerate(rg):
                    rid = f"e{group_no}.u{unit_no}.r{rg_no}"
                    names[original["ID"]] = rid
                    h["RG"].append({"ID": rid, "SM": sample, "LB": experiment,
                                    "PL": "ILLUMINA", "PU": row["unit"]})
                inputs.append((row, names))
        counts = Counter()
        selected = base / "selected.bam"
        with pysam.AlignmentFile(str(selected), "wb", header=h) as out:
            for row, names in inputs:
                with pysam.AlignmentFile(row["bam"], "rb") as source:
                    for r in (source.fetch(until_eof=True) if whole else source.fetch(chrom)):
                        counts["selected_chromosome_records_examined"] += 1
                        if r.is_secondary or r.is_supplementary or r.is_unmapped or r.is_qcfail or r.is_duplicate:
                            counts["excluded_alignment_flags"] += 1
                            continue
                        if not r.is_paired or r.is_read1 == r.is_read2 or r.mate_is_unmapped:
                            counts["excluded_unpaired_or_unmapped_mate"] += 1
                            continue
                        native_name, mate_name = r.reference_name, r.next_reference_name
                        if native_name not in allowed or mate_name not in allowed:
                            counts["excluded_outside_autosomal_pair_scope"] += 1
                            continue
                        if not whole and mate_name != chrom:
                            counts["excluded_trans_records"] += 1
                            continue
                        if not r.has_tag("RG") or r.get_tag("RG") not in names:
                            raise Held(f"Unassigned read group in {row['unit']}")
                        rid = names[r.get_tag("RG")]
                        original_name = r.query_name
                        if not original_name:
                            counts["excluded_missing_template_name"] += 1
                            continue
                        name = rid + ":" + original_name
                        if len(name) > 254:
                            r.set_tag("ZQ", original_name, value_type="Z")
                            name = rid + ":" + hashlib.sha256(original_name.encode()).hexdigest()
                        r.query_name = name
                        r.set_tag("RG", rid)
                        r.reference_id = refids[native_name]
                        r.next_reference_id = refids[mate_name]
                        out.write(r)
                        counts["selected_primary_records"] += 1
                        counts["selected_nonproper_records"] += int(not r.is_proper_pair)
        named, fixed = base / "name.bam", base / "fixmate.bam"
        coordinate = base / "coordinate.bam"
        pysam.sort("-n", "-@", str(threads), "-m", "512M", "-T", str(base / "sort_name"), "-o", str(named), str(selected))
        pysam.fixmate("-m", "-@", str(threads), str(named), str(fixed))
        pysam.sort("-@", str(threads), "-m", "512M", "-T", str(base / "sort_coord"), "-o", str(coordinate), str(fixed))
        # One invocation per experiment, deliberately without --use-read-groups:
        # PCR duplicates across sequencing runs of the experiment are one molecule.
        pysam.markdup("-r", "-s", "-f", str(base / "markdup.txt"), "-@", str(threads), str(coordinate), str(unique))
        with pysam.AlignmentFile(str(unique), "rb") as bam:
            counts["retained_records_after_experiment_markdup"] = sum(1 for _ in bam.fetch(until_eof=True))
        outputs.append(unique)
        reports.append(dict(experiment=experiment, units=[r["unit"] for r in rows], bam=str(unique),
                            protocol=rows[0]["protocol"], counts=dict(counts),
                            markdup_report=str(base / "markdup.txt")))
        for p in (selected, named, fixed, coordinate):
            p.unlink()
        if whole:
            pysam.index("-@", str(threads), str(unique))
            save(checkpoint, dict(key=cache_key, report=reports[-1]))
    if whole:
        return reports
    merged = work / "contact_domains.bam"
    pysam.merge("-f", "-@", str(threads), "-o", str(merged), *map(str, outputs))
    collated = work / "contacts.name.bam"
    pysam.sort("-n", "-@", str(threads), "-m", "512M", "-T", str(work / "sort_contacts"), "-o", str(collated), str(merged))
    merged.unlink()
    for p in outputs:
        p.unlink()
    return collated, reports


def fingerprint_markers(request, maximum=2000):
    """Deterministic, chromosome-stratified homozygous-alt SNP identity markers."""
    caller = artifact_path(request["call_artifact"], request, "caller")
    manifest = load(request["reference_manifest"])
    autosomes = manifest["autosomes"]
    quota = max(1, maximum // len(autosomes))
    result = []
    with pysam.VariantFile(str(caller)) as calls, pysam.FastaFile(request["reference"]) as fasta:
        if list(calls.header.samples) != [request["sample"]]:
            raise Held("Identity caller is not the target single-sample callset")
        for chrom in autosomes:
            rng = random.Random("production_hic_identity:" + chrom)
            selected, seen = [], 0
            for _, grouped in groupby(calls.fetch(chrom), lambda r: r.pos):
                batch = list(grouped)
                if len(batch) != 1:
                    continue
                r = batch[0]
                call = r.samples[request["sample"]]
                if (tuple(r.filter) != ("PASS",) or len(r.alleles) != 2 or
                    any(len(a) != 1 or a not in "ACGT" for a in r.alleles) or
                    call.get("GT") != (1, 1) or call.get("GQ", 0) is None or call.get("GQ", 0) < 20):
                    continue
                seen += 1
                row = (chrom, r.pos - 1, r.ref, r.alts[0])
                if len(selected) < quota:
                    selected.append(row)
                else:
                    n = rng.randrange(seen)
                    if n < quota:
                        selected[n] = row
            for row in selected:
                if fasta.fetch(row[0], row[1], row[1] + 1).upper() != row[2]:
                    raise Held("Identity marker reference differs from current native FASTA")
            result.extend(sorted(selected))
    return result


def measure_identity(bam, markers):
    counts = Counter()
    with pysam.AlignmentFile(str(bam), "rb") as stream:
        for chrom, pos, ref, alt in markers:
            votes, seen = Counter(), set()
            for column in stream.pileup(chrom, pos, pos + 1, truncate=True, stepper="nofilter",
                                        min_base_quality=0, max_depth=10000, ignore_overlaps=False):
                if column.reference_pos != pos:
                    continue
                for pileup in column.pileups:
                    r, q = pileup.alignment, pileup.query_position
                    if q is None or r.is_secondary or r.is_supplementary or r.is_duplicate or r.is_qcfail or r.mapping_quality < 30:
                        continue
                    if r.query_sequence is None or r.query_qualities is None or r.query_qualities[q] < 30:
                        continue
                    key = (r.get_tag("RG") if r.has_tag("RG") else "", r.query_name)
                    if key in seen:
                        continue
                    seen.add(key)
                    base = r.query_sequence[q].upper()
                    if base in "ACGT":
                        votes[base] += 1
            depth = sum(votes.values())
            if depth < 3:
                continue
            counts["callable_sites"] += 1
            counts["expected_majority_sites"] += int(votes[alt] > depth / 2)
            counts["expected_bases"] += votes[alt]
            counts["observed_bases"] += depth
    callable_sites = counts["callable_sites"]
    fraction = counts["expected_majority_sites"] / callable_sites if callable_sites else None
    counts["marker_sites"] = len(markers)
    qualified = callable_sites >= 200 and fraction is not None and fraction >= 0.98
    return dict(counts, qualified=qualified, expected_majority_fraction=fraction,
                policy={"marker_GQ": 20, "mapq": 30, "baseq": 30, "minimum_site_molecules": 3,
                        "minimum_callable_sites": 200, "minimum_expected_majority_fraction": 0.98,
                        "maximum_markers": 2000},
                limitation="Bounded expected-donor concordance screen, not independent identity proof or calibrated contamination estimate")


def hic_prepare(request, out, work, threads):
    units, held_units = accepted_units(request, require_identity=False)
    if not units:
        raise Held("No usable native Hi-C source units")
    markers = fingerprint_markers(request)
    if len(markers) < 200:
        raise Held("Fewer than 200 current homozygous-alt SNP identity markers")
    save(out / "identity_markers.json", markers)
    reports = prepare_contacts(units, request, work, threads,whole=True)
    for report in reports:
        report["identity"] = measure_identity(report["bam"], markers)
        report["state"] = "ready" if report["identity"]["qualified"] else "held"
    state = "ready" if any(r["state"] == "ready" for r in reports) else "held"
    prepared = dict(schema="prepared_production_hic_v1", state=state,
                    sample=request["sample"], version=request["version"],
                    reference=request["reference"], reference_manifest=request["reference_manifest"],
                    reference_manifest_sha256=digest(request["reference_manifest"]),
                    caller=str(artifact_path(request["call_artifact"], request, "caller")),
                    experiments=reports, held_units=held_units, units=units,
                    preparation="Full-source pass and per-experiment duplicate marking once; per-chromosome consumers use indexes")
    path = out / "prepared.json"
    save(path, prepared)
    result = dict(schema="production_aux_v1", state=state,
                  status="complete", role="HIC_PREPARE", sample=request["sample"], version=request["version"],
                  reference=request["reference"], outputs={"prepared_hic": str(path)},
                  prepared_hic=str(path), experiments_ready=sum(r["state"] == "ready" for r in reports),
                  experiments_held=sum(r["state"] != "ready" for r in reports), request=request)
    save(out / "artifact.json", result)
    return result


def prepared_contacts(request, work, threads):
    prepared = load(request["prepared_hic"])
    if "outputs" in prepared:
        prepared = load(prepared["outputs"]["prepared_hic"])
    if any(prepared.get(k) != request[k] for k in ("sample", "version", "reference")):
        raise Held("Prepared Hi-C belongs to another donor, version or native reference")
    if prepared.get("reference_manifest_sha256") != digest(request["reference_manifest"]):
        raise Held("Prepared Hi-C reference manifest differs")
    reports = [r for r in prepared["experiments"] if r["state"] == "ready"]
    if not reports:
        return None, prepared
    pieces = []
    for i, row in enumerate(reports):
        path = work / f"prepared_{i}.bam"
        pysam.view("-b", "-o", str(path), row["bam"], request["chrom"], catch_stdout=False)
        pieces.append(path)
    merged = work / "prepared.chromosome.bam"
    pysam.merge("-f", "-@", str(threads), "-o", str(merged), *map(str, pieces))
    name = work / "contacts.name.bam"
    pysam.sort("-n", "-@", str(threads), "-m", "512M", "-T", str(work / "sort_prepared"), "-o", str(name), str(merged))
    merged.unlink()
    for piece in pieces:
        piece.unlink()
    return name, prepared


def hic_component(request, caller, read, reference, target, work, threads):
    units, held_units = accepted_units(request) if not request.get("prepared_hic") else ([], [])
    metrics = {"held_units": held_units, "accepted_units": [r["unit"] for r in units],
               "policy": {"min_independent_contacts": 5, "min_mapq": 30, "min_baseq": 30,
                          "qualification": "conservative initial production criteria; not calibrated defaults"}}
    if not units and not request.get("prepared_hic"):
        return {}, dict(metrics, disposition="no_qualified_contact_units")
    read_phase, read_flags = product(read, request["chrom"], request["sample"], "READ", target, reference, complete=True)
    metrics["read_phase_sites"] = len(read_phase)
    metrics["read_source_lookup_flags"] = len(read_flags)
    if len({v[0] for v in read_phase.values()}) < 2:
        return {}, dict(metrics, disposition="fewer_than_two_physical_blocks")
    if request.get("prepared_hic"):
        bam, prepared = prepared_contacts(request, work, threads)
        metrics["shared_preparation"] = prepared
        if bam is None:
            return {}, dict(metrics, disposition="no_experiment_passed_current_donor_identity")
        preparation = [r for r in prepared["experiments"] if r["state"] == "ready"]
        accepted_ids = {u for r in preparation for u in r["units"]}
        units = [r for r in prepared["units"] if r["unit"] in accepted_ids]
        for r in units:
            r["identity_evidence"] = "Measured current-donor homozygous-SNP concordance in shared preparation"
        metrics["accepted_units"] = sorted(accepted_ids)
    else:
        bam, preparation = prepare_contacts(units, request, work, threads)
    spec = dict(sample=request["sample"], identity_qualified=True,
                identity_evidence=[r["identity_evidence"] for r in units],
                protocol=sorted({r["protocol"] for r in units}),
                accepted_contact_filter="primary mapped cis pairs; no proper-pair restriction; per-experiment markdup; MAPQ30/BQ30",
                library_id=sorted({r["experiment_accession"] for r in units}), assay="HiC",
                min_independent_contacts=5, min_mapq=30, min_baseq=30,
                molecule_deduplication="samtools markdup across all runs of each experiment; separate experiment domains",
                name_collated=True, name_collated_bam=str(bam), length=request["length"])
    data, measured = hic(spec, request["chrom"], read_phase, target[1])
    metrics.update(preparation=preparation, contacts=measured,
                   disposition="qualified_contact_links" if data else "no_qualified_contact_links")
    return data, metrics


def family_component(request, caller, work):
    spec = dict(load(request["family_spec"]))
    if "outputs" in spec:
        spec = dict(load(spec["outputs"]["family_spec"]))
    if spec.get("state", "ready") == "held":
        raise Held(spec.get("reason", "Family specification is held"))
    binding = spec.get("target_binding", {})
    if any(binding.get(k, request[k]) != request[k] for k in ("sample", "version", "reference")):
        raise Held("Family target donor/version/reference binding differs")
    spec.update(reference=request["reference"], reference_manifest=request["reference_manifest"],
                identity_policy=dict(min_callable=1000, max_incompatible_fraction=0.02,
                                     basis="Conservative initial production criteria; not calibrated defaults"))
    target_role = spec.get("target")
    if target_role not in spec.get("roles", {}):
        raise Held("Family target role is unavailable")
    if spec["roles"][target_role].get("sample") != request["sample"]:
        raise Held("Family target is not this donor")
    for role, member in spec["roles"].items():
        if member.get("identity_qualified") is not True or not member.get("identity_evidence"):
            raise Held(f"Family {role} identity is unqualified")
    if not spec.get("relationship_qualified") or not spec.get("relationship_evidence"):
        raise Held("Direct family relationship is unqualified")
    declared = Path(spec["roles"][target_role]["vcf"]).resolve()
    current = artifact_path(request["call_artifact"], request, "caller").resolve()
    if declared != current:
        comparison = shard(declared, work / "family_target_owner.vcf", request["sample"],
                           request["chrom"], request["length"])
        with comparison.open() as original, caller.open() as selected:
            left = (line.rstrip("\n") for line in original if not line.startswith("#"))
            right = (line.rstrip("\n") for line in selected if not line.startswith("#"))
            if any(a != b for a, b in zip_longest(left, right)):
                raise Held("Family target chromosome records differ from current caller artifact")
    spec["roles"] = {k: dict(v) for k, v in spec["roles"].items()}
    spec["roles"][target_role]["vcf"] = str(current)
    data, metrics = family_phase(spec, request["chrom"], work / "transmissions")
    metrics["disposition"] = "qualified_transmissions" if data else "no_qualified_family_links"
    return data, metrics


def call_pair(value):
    """Read a completed native donor-call artifact without imposing target identity."""
    obj = load(value)
    if obj.get("state", obj.get("status", "ready")) not in ("ready", "complete", "completed", "COMPLETE"):
        raise Held("Relative call artifact is not complete")
    outputs = obj.get("outputs", obj)
    vcf = outputs.get("vcf", outputs.get("caller"))
    gvcf = outputs.get("gvcf")
    if not vcf or not gvcf or not Path(vcf).is_file() or not Path(gvcf).is_file():
        raise Held("Family donor needs both existing caller VCF and gVCF")
    with pysam.VariantFile(str(vcf)) as variants, pysam.VariantFile(str(gvcf)) as confidence:
        if len(variants.header.samples) != 1 or list(confidence.header.samples) != list(variants.header.samples):
            raise Held("Family caller/gVCF single-sample identities differ")
        sample = next(iter(variants.header.samples))
    return dict(sample=sample, vcf=str(vcf), gvcf=str(gvcf)), obj


def relationship_rows(value):
    if isinstance(value, str) and value.endswith(".tsv"):
        with open(value) as f:
            return list(csv.DictReader(f, delimiter="\t"))
    obj = load(value)
    return obj.get("relationships", obj.get("rows", [])) if isinstance(obj, dict) else obj


def family_compatibility(spec, manifest):
    """Bounded measured native genotype consistency; no missing-to-reference fill."""
    counts = Counter()
    per_chrom = {}
    roles = spec["roles"]
    for chrom in manifest["autosomes"]:
        observed = Counter()
        with ExitStack() as stack:
            native = dict(reference=spec["reference"], length=manifest["lengths"][chrom])
            readers = {role: Genotypes(member, chrom, stack, native) for role, member in roles.items()}
            target = stack.enter_context(pysam.VariantFile(roles[spec["target"]]["vcf"]))
            for _, grouped in groupby(target.fetch(chrom), lambda r: r.pos):
                batch = list(grouped)
                if len(batch) != 1:
                    continue
                r = batch[0]
                if tuple(r.filter) != ("PASS",) or len(r.alleles) != 2 or any(len(a) != 1 or a not in "ACGT" for a in r.alleles):
                    continue
                observed["examined_sites"] += 1
                calls = {role: reader.lookup(r) for role, reader in readers.items()}
                if all(g is not None for g in calls.values()):
                    observed["jointly_callable"] += 1
                    possibilities = transmissions(calls["child"], calls.get("mother"), calls.get("father"))
                    observed["inconsistent"] += int(not possibilities)
                    observed["unique_transmissions"] += int(len(possibilities) == 1)
                else:
                    observed["unknown_call"] += 1
                if observed["jointly_callable"] >= 1000 or observed["examined_sites"] >= 10000:
                    break
        per_chrom[chrom] = dict(observed)
        counts.update(observed)
    qualified = counts["jointly_callable"] >= 1000 and counts["inconsistent"] <= 0.02 * counts["jointly_callable"]
    return dict(counts, qualified=qualified, per_chromosome=per_chrom,
                policy={"minimum_callable": 1000, "maximum_incompatible_fraction": 0.02,
                        "per_chromosome_callable_cap": 1000, "per_chromosome_examined_cap": 10000},
                limitation="Conservative initial production genotype compatibility gate, not calibrated pedigree identification")


def family_spec_prepare(request, out):
    manifest = load(request["reference_manifest"])
    child, target_artifact = call_pair(request["call_artifact"])
    if child["sample"] != request["sample"]:
        raise Held("Family target caller differs from target sample")
    if any(target_artifact.get(k, request[k]) != request[k] for k in ("sample", "version", "reference")):
        raise Held("Family target caller donor/version/reference binding differs")
    child.update(reference=request["reference"], identity_qualified=True,
                 identity_evidence="Current native target call artifact and declared project donor")
    role_rows = defaultdict(list)
    held = []
    aliases = {request["sample"], *request.get("donor_aliases", [])}
    if request["sample"] == "C4933":
        aliases.add("C8919")  # Recorded Kerri historical cohort alias, not a second donor.
    for row in relationship_rows(request.get("relationships", [])):
        donor = row.get("target_sample_id", row.get("Donor", row.get("donor", row.get("target_donor", row.get("target")))))
        if donor not in aliases:
            continue
        relation = row.get("Relationship", row.get("relationship", "")).strip().lower()
        role = {"dam": "mother", "mother": "mother", "sire": "father", "father": "father"}.get(relation)
        display_name = row.get("Sequenced relative", row.get("relative_sample", row.get("relative", "")))
        relative = row.get("relative_sample_id", display_name)
        evidence = row.get("Identity evidence", row.get("evidence", row.get("identity_evidence", "")))
        if role is None:
            held.append(dict(relative=relative, reason="not_a_direct_parent_of_target", source=row))
            continue
        uncertain = re.search(r"probable|candidate|provisional|inferred archive identity|stock label conflicts|assignment.{0,60}inferred", relative + " " + display_name + " " + evidence, re.I)
        if row.get("relationship_qualified") is False or uncertain:
            held.append(dict(relative=relative, reason="uncertain_relationship_or_archive_identity", source=row))
            continue
        role_rows[role].append((relative, evidence, row))
    relatives = request.get("relative_call_artifacts", {})
    # This relationship was explicitly supplied by the project owner; the old
    # public-family table does not contain this project's father/F1 combination.
    if request["sample"] == "Chinobo" and "CongoA4B" in relatives:
        role_rows["father"].append(("CongoA4B", "Project owner confirms CongoA4B is Chinobo's bonobo father", {}))
    roles = {"child": child}
    accepted = []
    for role, records in role_rows.items():
        names = {r[0] for r in records}
        if len(names) != 1:
            held.append(dict(role=role, reason="multiple_unresolved_parent_identities", relatives=sorted(names)))
            continue
        name = next(iter(names))
        candidates = [name, re.sub(r"\s*\(.*\)", "", name).strip()]
        candidates += [r[2].get("Archive label") for r in records]
        key = next((key for key in candidates if key in relatives), None)
        if key is None:
            held.append(dict(role=role, relative=name, reason="relative_calls_not_provided"))
            continue
        try:
            member, artifact = call_pair(relatives[key])
            if artifact.get("reference", request["reference"]) != request["reference"]:
                raise Held("Relative reference differs from target")
            metadata = request.get("relative_metadata", {}).get(key, {})
            expected_sample = metadata.get("sample", artifact.get("sample", member["sample"]))
            if member["sample"] != expected_sample or member["sample"] == child["sample"]:
                raise Held("Relative caller does not belong to the declared distinct relative")
            sex = metadata.get("sex", artifact.get("sex"))
            if sex and sex != {"mother": "female", "father": "male"}[role]:
                raise Held("Relative sex differs from direct parent role")
            member.update(reference=request["reference"], identity_qualified=True,
                          identity_evidence="Qualified sequenced-relative crosswalk and measured current family genotype compatibility")
            roles[role] = member
            accepted.extend(dict(role=role, relative=name, evidence=e, source=r) for _, e, r in records)
        except Held as exc:
            held.append(dict(role=role, relative=name, reason=str(exc)))
    spec = dict(target="child", roles=roles, reference=request["reference"],
                reference_manifest=request["reference_manifest"], relationship_qualified=False,
                target_binding={k: request[k] for k in ("sample", "version", "reference")},
                relationship_evidence=accepted, held_relationships=held,
                identity_policy=dict(min_callable=1000,max_incompatible_fraction=0.02,
                                     basis="Conservative initial production gate; not calibrated defaults"))
    if len(roles) < 2:
        measured = dict(qualified=False, jointly_callable=0, reason="no_qualified_direct_parent_calls")
    else:
        measured = family_compatibility(spec, manifest)
    spec["compatibility"] = measured
    spec["relationship_qualified"] = bool(measured["qualified"])
    spec["state"] = "ready" if measured["qualified"] else "held"
    spec["reason"] = "current_genotypes_support_declared_direct_family" if measured["qualified"] else measured.get("reason", "current_family_genotypes_below_compatibility_gate")
    path = out / "family_spec.json"
    save(path, spec)
    result = dict(schema="production_aux_v1", state=spec["state"], status="complete", role="FAMILY_SPEC",
                  sample=request["sample"], version=request["version"], reference=request["reference"],
                  outputs={"family_spec": str(path)}, family_spec=str(path), metrics=measured,
                  held_relationships=held, request=request)
    save(out / "artifact.json", result)
    return result


def publish(request, caller, target, data, metrics, out):
    kind = request["kind"].upper()
    data = {k: v for k, v in data.items() if k in target[1]}
    blocks = defaultdict(list)
    for k, (block, bit, _) in data.items():
        blocks[block].append(k[0])
    # A one-site phase annotation supplies no pairwise phase information.
    blocks = {b: p for b, p in blocks.items() if len(p) >= 2}
    assignments = {k: (min(blocks[b]), bit, kind) for k, (b, bit, _) in data.items() if b in blocks}
    plain = out / "component.vcf"
    write_candidate(caller, plain, request["chrom"], request["sample"], assignments, target[1])
    annotated = plain.with_suffix(".header.partial")
    with plain.open() as source, annotated.open("w") as destination:
        for line in source:
            destination.write(f"##WGS_phase_product={kind.lower()}\n" if line == "##WGS_phase_product=anchored_composite\n" else line)
    annotated.replace(plain)
    packed = Path(pysam.tabix_index(str(plain), preset="vcf", force=True, csi=True))
    metrics.update(assigned_sites=len(assignments), assigned_blocks=len(blocks), caller_records=target[4])
    save(out / "metrics.json", metrics)
    state = "ready" if assignments else "held"
    result = dict(schema="production_aux_v1", state=state, status="complete", role=kind,
                  sample=request["sample"], version=request["version"], reference=request["reference"],
                  reference_manifest_sha256=digest(request["reference_manifest"]), chrom=request["chrom"],
                  vcf=str(packed.resolve()), complete=str(packed.resolve()), index=str(packed.resolve()) + ".csi",
                  phase_sites=len(assignments), phase_blocks=len(blocks), metrics=str((out / "metrics.json").resolve()),
                  outputs={"vcf": str(packed.resolve()), "component": str(packed.resolve()), "metrics": str((out / "metrics.json").resolve())},
                  reason=metrics.get("disposition"), request=request,
                  limitation="Autosomal target component; Hi-C joins existing READ blocks. Optional held output supplies no new phase.")
    save(out / "artifact.json", result)
    return result


def run(request, out, threads=4):
    out = Path(out).resolve()
    out.mkdir(parents=True, exist_ok=True)
    work = out / "work"
    work.mkdir(exist_ok=True)
    request = dict(request)
    request["kind"] = request.get("kind", "HIC").upper()
    caller = target = None
    try:
        if request["kind"] == "HIC_PREPARE":
            return hic_prepare(request, out, work, threads)
        if request["kind"] == "FAMILY_SPEC":
            return family_spec_prepare(request, out)
        manifest = load(request["reference_manifest"])
        chrom = request["chrom"]
        request["length"] = manifest["lengths"][chrom]
        caller = shard(artifact_path(request["call_artifact"], request, "caller"), work / "caller.vcf",
                       request["sample"], chrom, request["length"])
        ref = Reference(request["reference"], chrom)
        target = target_index(caller, chrom, ref)
        if chrom not in manifest["autosomes"]:
            return publish(request, caller, target, {},
                           {"disposition": "auxiliary_inference_not_qualified_for_this_contig", "inference_scope": "native_autosomes_only"}, out)
        if request["kind"] == "HIC":
            read = shard(artifact_path(request["reads_artifact"], request, "reads"), work / "reads.vcf",
                         request["sample"], chrom, request["length"])
            data, metrics = hic_component(request, caller, read, ref, target, work, threads)
        elif request["kind"] == "FAMILY":
            data, metrics = family_component(request, caller, work)
        else:
            raise Held("Expected HIC or FAMILY")
        return publish(request, caller, target, data, metrics, out)
    except Held as exc:
        if caller is not None and target is not None:
            return publish(request, caller, target, {}, {"disposition": str(exc)}, out)
        result = dict(schema="production_aux_v1", state="held", status="complete", role=request["kind"],
                      sample=request.get("sample"), version=request.get("version"), chrom=request.get("chrom"),
                      reference=request.get("reference"), phase_sites=0, vcf=None,
                      outputs={}, reason=str(exc), request=request)
        if request["kind"] == "HIC_PREPARE":
            path = out / "prepared.json"
            prepared = dict(schema="prepared_production_hic_v1", state="held", reason=str(exc),
                            sample=request.get("sample"), version=request.get("version"),
                            reference=request.get("reference"), experiments=[], units=[], held_units=[])
            if request.get("reference_manifest") and Path(request["reference_manifest"]).is_file():
                prepared["reference_manifest_sha256"] = digest(request["reference_manifest"])
            save(path, prepared)
            result["outputs"]["prepared_hic"] = str(path)
            result["prepared_hic"] = str(path)
        elif request["kind"] == "FAMILY_SPEC":
            path = out / "family_spec.json"
            save(path, dict(state="held", reason=str(exc), roles={}, relationship_qualified=False,
                            sample=request.get("sample"), version=request.get("version"), reference=request.get("reference")))
            result["outputs"]["family_spec"] = str(path)
            result["family_spec"] = str(path)
        save(out / "artifact.json", result)
        return result


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--request", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--threads", type=int, default=4)
    a = p.parse_args()
    if a.threads < 1:
        p.error("--threads must be positive")
    print(json.dumps(run(load(str(a.request)), a.out, a.threads), sort_keys=True))


if __name__ == "__main__":
    main()
