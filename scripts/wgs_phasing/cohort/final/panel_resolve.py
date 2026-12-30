"""Read-only validation and routing of completed original nuclear panel products.

This module never creates, replaces, indexes or repairs an input. It resolves
locators from the original native gather artifact, validates its receipts, and
returns an explicit per-contig source map. Optional full scans run in Slurm.
"""

from pathlib import Path
from copy import deepcopy
import hashlib
import json
import re
from collections import Counter


def require(ok, message):
    if not ok:
        raise ValueError(message)


def read_json(path):
    with open(path) as fh:
        value = json.load(fh)
    require(isinstance(value, dict), f"Expected JSON object: {path}")
    return value


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def file_stamp(path):
    p = Path(path)
    require(p.is_absolute() and p.is_file(), f"Missing absolute input file: {path}")
    p = p.resolve()
    s = p.stat()
    return dict(path=str(p), inode=s.st_ino, bytes=s.st_size, mtime_ns=s.st_mtime_ns)


def check_stamps(stamps):
    require(isinstance(stamps, list) and stamps, "Missing completed file stamps")
    observed = {}
    for expected in stamps:
        require(isinstance(expected, dict) and "path" in expected, "Invalid file stamp")
        actual = file_stamp(expected["path"])
        require("bytes" in expected and "mtime_ns" in expected, f'Incomplete stamp: {actual["path"]}')
        for k in ("inode", "bytes", "mtime_ns"):
            if k in expected:
                require(actual[k] == expected[k], f'Original input changed ({k}): {actual["path"]}')
        if expected.get("sha256"):
            require(
                sha256(actual["path"]) == expected["sha256"],
                f'Original input digest changed: {actual["path"]}',
            )
        observed[actual["path"]] = actual
    return observed


def read_fai(path):
    result = {}
    with open(path) as fh:
        for line in fh:
            fields = line.rstrip("\n").split("\t")
            require(
                len(fields) >= 2 and fields[0] not in result and int(fields[1]) > 0, f"Invalid FAI: {path}"
            )
            result[fields[0]] = int(fields[1])
    require(result, f"Empty FAI: {path}")
    return result


def inspect_vcf(path, index, scan_contigs=()):
    """Validate existing indexed input; do not create an index."""
    import pysam

    with pysam.VariantFile(str(path), index_filename=str(index)) as fh:
        samples = list(fh.header.samples)
        lengths = {c: fh.header.contigs[c].length for c in fh.header.contigs}
    streams = {}
    with pysam.TabixFile(str(path), index=str(index)) as tab:
        indexed = list(tab.contigs)
        for chrom in scan_contigs:
            h, n, last = hashlib.sha256(), 0, 0
            counts = Counter()
            for line in tab.fetch(chrom) if chrom in indexed else ():
                row = line.split("\t")
                require(
                    len(row) == 10 and row[0] == chrom and int(row[1]) >= last,
                    f"Invalid original indexed record: {path} {chrom}",
                )
                last = int(row[1])
                n += 1
                h.update((line + "\n").encode())
                keys, values = row[8].split(":"), row[9].split(":")
                fmt = dict(zip(keys, values))
                gt, ps = fmt.get("GT", "."), fmt.get("PS", ".")
                if (
                    "|" in gt
                    and ps not in (".", "")
                    and row[6] == "PASS"
                    and sorted(gt.split("|")) == ["0", "1"]
                    and re.fullmatch("[ACGT]+", row[3])
                    and re.fullmatch("[ACGT]+", row[4])
                ):
                    counts["phased_het_snp" if len(row[3]) == len(row[4]) == 1 else "phased_het_indel"] += 1
            streams[chrom] = dict(records=n, records_sha256=h.hexdigest(), counts=dict(counts))
    return dict(samples=samples, lengths=lengths, indexed=indexed, streams=streams)


def _owner(artifact, resolved):
    require(artifact.get("status") == "complete", "Ancillary artifact is not complete")
    for key in ("sample", "version", "reference", "reference_manifest", "reference_manifest_sha256"):
        actual = artifact.get(key, artifact.get("request", {}).get(key))
        require(actual == resolved[key], f"Ancillary artifact has wrong {key}")


def _verified_outputs(artifact):
    stamps = check_stamps(artifact.get("files", []))
    outputs = artifact.get("outputs", {})
    require(isinstance(outputs, dict), "Invalid ancillary outputs")
    for key, value in outputs.items():
        if isinstance(value, str):
            require(Path(value).is_file(), f"Missing ancillary output: {key}: {value}")
            require(str(Path(value).resolve()) in stamps, f"Unstamped ancillary output: {key}")
    return outputs


def _special_routes(config, resolved):
    """Retain species-specific or external assembly products in their own route."""
    donor, result = config["donor"], {}
    if donor == "C6007":
        locator = config["special_products"]["assembly_pair_receipt"]
        receipt = read_json(locator)
        require(
            receipt.get("sample") == donor
            and receipt.get("status") == "available"
            and receipt.get("product") == "inherited_haplotype_assemblies"
            and receipt.get("integrated_into_cohort_vcf") is False,
            "C6007 inherited assemblies are not a verified separate pair",
        )
        hs = receipt.get("haplotypes", [])
        require(
            len(hs) == 2 and {h.get("haplotype") for h in hs} == {1, 2},
            "C6007 requires both inherited haplotypes",
        )
        for h in hs:
            stamp = file_stamp(h["fasta"])
            require(
                [stamp[k] for k in ("inode", "bytes", "mtime_ns")] == h.get("source_stamp"),
                f'C6007 inherited FASTA changed: {h["fasta"]}',
            )
            require(
                stamp["bytes"] == h["bytes"] and h.get("bases", 0) > 0 and h.get("contigs", 0) > 0,
                "C6007 empty inherited FASTA",
            )
        source = receipt.get("source_receipt")
        require(
            source and sha256(source) == receipt.get("source_receipt_sha256"), "C6007 source receipt changed"
        )
        result["inherited_assembly_pair"] = dict(
            receipt=locator,
            sha256=sha256(locator),
            integrated_into_cohort_vcf=False,
            phase_scope=receipt.get("phase_scope"),
            haplotypes=hs,
        )
    policy = config.get("species_specific_policy", {})
    if donor == "CongoA4B":
        locator = policy["selection_artifact"]
        artifact = read_json(locator)
        _owner(artifact, resolved)
        require(artifact.get("operation") == "select_bonobo_population", "Wrong bonobo selection operation")
        outputs = _verified_outputs(artifact)
        decision = read_json(outputs["population_selection"])
        require(
            decision.get("sample") == donor
            and decision.get("version") == resolved["version"]
            and decision.get("scope") == "autosomes_only"
            and decision.get("selected_model") == artifact.get("selected_model"),
            "Bonobo selection decision mismatch",
        )
        require(
            set(decision.get("artifacts", {})) == set(resolved["autosomes"]),
            "Incomplete bonobo selected chromosome routes",
        )
        result["bonobo_population_selection"] = dict(
            artifact=locator,
            sha256=sha256(locator),
            selected_model=decision["selected_model"],
            outputs=outputs,
            scope="autosomes_only",
        )
    if donor == "Chinobo":
        routes = policy["transmission_artifacts"]
        require(set(routes) == set(resolved["autosomes"]), "Incomplete Chinobo paternal chromosome routes")
        verified = {}
        for chrom, locator in routes.items():
            artifact = read_json(locator)
            _owner(artifact, resolved)
            request = artifact.get("request", {})
            require(
                artifact.get("operation") == "PATERNAL_TRANSMISSION"
                and artifact.get("role") == "FAMILY"
                and request.get("sample") == donor
                and request.get("father_sample") == "CongoA4B"
                and request.get("chrom") == chrom
                and request.get("sex") == "female"
                and request.get("father_sex") == "male",
                f"Wrong Chinobo paternal direction: {chrom}",
            )
            verified[chrom] = dict(
                artifact=locator,
                sha256=sha256(locator),
                state=artifact.get("state"),
                outputs=_verified_outputs(artifact),
                limitation=artifact.get("limitation"),
            )
        result["paternal_transmission"] = dict(
            father="CongoA4B",
            child="Chinobo",
            biological_species="chimp-bonobo F1 hybrid",
            chromosomes=verified,
            action="unchanged_existing_conditional_paternal_interpolation",
        )
    if donor == "JOS3C1":
        locator = policy["assembly_genotypes_artifact"]
        artifact = read_json(locator)
        _owner(artifact, resolved)
        require(
            artifact.get("operation") == "gather"
            and set(artifact.get("request", {}).get("shards", {})) == set(resolved["autosomes"]),
            "Incomplete JOS3C1 native assembly genotype gather",
        )
        outputs = _verified_outputs(artifact)
        needed = (
            "assembly_genotypes_vcf",
            "assembly_genotypes_vcf_index",
            "genotype_callable",
            "genotype_callable_index",
            "supported_phase",
            "supported_phase_index",
            "assembly_genotypes_manifest",
        )
        require(
            all(k in outputs and Path(outputs[k]).is_file() for k in needed),
            "Missing JOS3C1 supported assembly products",
        )
        v = inspect_vcf(outputs["assembly_genotypes_vcf"], outputs["assembly_genotypes_vcf_index"])
        require(
            v["samples"] == [donor] and set(v["indexed"]) <= set(resolved["autosomes"]),
            "Wrong JOS3C1 assembly genotype VCF",
        )
        source_config = read_json(artifact["request"]["source_config"])
        require(
            source_config.get("donor") == donor and source_config.get("assembly") == config["assembly"],
            "JOS3C1 qualification source config owner changed",
        )
        bundle_hash = policy["qualified_bundle_sha256"]
        require(
            source_config["products"]["qualified_bundle.json"]["sha256"] == bundle_hash,
            "JOS3C1 qualification source config digest changed",
        )
        candidates = [Path(source_config[k]) / "qualified_bundle.json" for k in ("canonical", "legacy")]
        bundle = next((p for p in candidates if p.is_file() and sha256(p) == bundle_hash), None)
        require(
            bundle is not None,
            "JOS3C1 qualified assembly bundle missing or changed in its recorded locations",
        )
        result["assembly_genotypes"] = dict(
            artifact=locator,
            sha256=sha256(locator),
            outputs=outputs,
            qualified_bundle=str(bundle),
            qualified_bundle_sha256=bundle_hash,
            action="unchanged_existing_native_assembly_route",
        )
    return result


TARGETS = frozenset(("Chinobo", "CongoA4B"))
REPAIR = "bonobo_native_dictionary_order_v1"


def normalized_config(config, registry):
    donor = config["donor"]
    require(
        donor in TARGETS
        and "gatk" not in config
        and config["species"] == "bonobo"
        and config["action"] == "carry_existing_species_specific",
        "Repair is restricted to retained bonobo-coordinate donors",
    )
    artifact = read_json(config["old_final"]["artifact"])
    manifest_path = artifact["reference_manifest"]
    manifest = read_json(manifest_path)
    manifest_hash = sha256(manifest_path)
    require(
        manifest_hash == artifact.get("reference_manifest_sha256"), "Bonobo reference manifest digest changed"
    )
    require(
        manifest.get("species") == "bonobo"
        and manifest.get("assembly") == registry["assembly"] == config["assembly"],
        "Bonobo native assembly differs from the completed panel",
    )
    native = manifest.get("autosomes")
    expected = config["autosomes"]
    pinned = registry["autosomes"]
    for label, contigs in (("native", native), ("configured", expected), ("registry", pinned)):
        require(
            isinstance(contigs, list)
            and len(contigs) == 23
            and all(isinstance(c, str) and c for c in contigs)
            and len(set(contigs)) == 23,
            "Invalid " + label + " bonobo autosomal dictionary",
        )
    missing = sorted(set(expected) - set(native))
    extra = sorted(set(native) - set(expected))
    require(
        set(native) == set(expected) == set(pinned),
        "Bonobo dictionary is not an order-only difference; missing="
        + repr(missing)
        + " extra="
        + repr(extra),
    )
    nuclear = manifest.get("nuclear_contigs")
    require(
        isinstance(nuclear, list)
        and len(nuclear) == len(set(nuclear))
        and set(nuclear) == set(registry["nuclear_lengths"]),
        "Bonobo nuclear dictionary membership differs",
    )
    for key in ("x_contig", "y_contig", "mt_contig"):
        require(manifest.get(key) == registry[key], "Bonobo chromosome role differs: " + key)
    fai = read_fai(artifact["reference"] + ".fai")
    require(
        nuclear == [c for c in fai if c in registry["nuclear_lengths"]],
        "Bonobo nuclear order differs from its FASTA",
    )
    require(
        native == [c for c in nuclear if c in set(pinned)], "Bonobo autosomes are not in native nuclear order"
    )
    require(
        all(
            manifest["lengths"].get(c) == length and fai.get(c) == length
            for c, length in registry["nuclear_lengths"].items()
        ),
        "Bonobo native chromosome lengths differ from pinned assembly",
    )
    fixed = deepcopy(config)
    fixed["autosomes"] = list(native)
    proof = dict(
        repair=REPAIR,
        donor=donor,
        assembly=config["assembly"],
        reference_manifest=str(manifest_path),
        reference_manifest_sha256=manifest_hash,
        configured_autosomes=list(expected),
        native_autosomes=list(native),
        membership_unchanged=True,
        lengths_unchanged=True,
        order_changed=native != expected,
        production_files_changed=False,
    )
    return fixed, proof


def verify_runtime_donor(config, *, verify_streams=False, include_special=True):
    """Resolve and validate one manifest donor without modifying original inputs.

    With verify_streams=True, scan every native nuclear chromosome through the
    existing index and compare record counts/hashes with the completed gather.
    This belongs in a Slurm worker, not a login-node preflight.
    """
    donor = config["donor"]
    reconciliation = None
    if donor in TARGETS:
        from panel_run import manifest as panel_manifest

        config, reconciliation = normalized_config(config, panel_manifest()["references"]["bonobo"])
    artifact_path = config["old_final"]["artifact"]
    artifact = read_json(artifact_path)
    require(
        artifact.get("schema") == "production_native_artifact_v1"
        and artifact.get("status") == "complete"
        and artifact.get("operation") == "gather"
        and artifact.get("kind") == "phase",
        f"Original nuclear product is not complete: {donor}",
    )
    for k in ("sample", "version", "species", "sex"):
        expected = donor if k == "sample" else config[k]
        require(artifact.get(k) == expected, f"Original {donor} has wrong {k}")
    reference, manifest_path = artifact["reference"], artifact["reference_manifest"]
    file_stamp(reference)
    file_stamp(reference + ".fai")
    file_stamp(manifest_path)
    for key, actual in (("reference", reference), ("reference_manifest", manifest_path)):
        if config.get(key):
            require(actual == config[key], f"Original {donor} changed {key}")
    manifest_digest = sha256(manifest_path)
    require(
        manifest_digest == artifact.get("reference_manifest_sha256"),
        f"Original {donor} reference manifest changed",
    )
    if config.get("reference_manifest_sha256"):
        require(
            manifest_digest == config["reference_manifest_sha256"],
            f"Original {donor} manifest differs from snapshot",
        )
    manifest = read_json(manifest_path)
    require(manifest.get("species") == config["species"], f"Wrong native reference species for {donor}")
    autosomes = config["autosomes"]
    require(
        manifest.get("autosomes") == autosomes and len(autosomes) == len(set(autosomes)),
        f"Wrong autosomal dictionary for {donor}",
    )
    nuclear = manifest["nuclear_contigs"]
    order = [c for c in nuclear if not (config["sex"] == "female" and c == manifest.get("y_contig"))]
    require(
        len(order) == len(set(order))
        and artifact.get("selected_contigs") == order
        and not artifact.get("omitted_contigs"),
        f"Original {donor} nuclear set is incomplete",
    )
    lengths = read_fai(reference + ".fai")
    require(
        all(c in lengths and int(manifest["lengths"][c]) == lengths[c] for c in order),
        f"Original {donor} reference lengths differ from native manifest",
    )
    observed = check_stamps(artifact.get("files", []))
    outputs = artifact.get("outputs", {})
    require(
        all(k in outputs for k in ("vcf", "csi", "summary", "receipt")),
        f"Missing original output locators for {donor}",
    )
    for k in ("vcf", "csi", "summary", "receipt"):
        require(str(Path(outputs[k]).resolve()) in observed, f"Unstamped original {donor} {k}")
    for k, key in (("vcf", "vcf"), ("index", "csi")):
        expected = config["old_final"].get(k)
        if expected:
            require(outputs[key] == expected, f"Original {donor} {k} differs from completed snapshot")
    summary = read_json(outputs["summary"])
    require(
        summary.get("sample") == donor
        and summary.get("version") == config["version"]
        and summary.get("complete_nuclear") is True
        and summary.get("published_order") == order
        and summary.get("expected_order") == order
        and not summary.get("omitted")
        and set(summary.get("contigs", {})) == set(order),
        f"Original {donor} gather summary is incomplete",
    )
    receipt = read_json(outputs["receipt"])
    request, products = receipt.get("request", {}), receipt.get("products", {})
    spec = request.get("spec", {})
    for key, expected in (
        ("sample", donor),
        ("version", config["version"]),
        ("species", config["species"]),
        ("sex", config["sex"]),
        ("reference", reference),
        ("reference_manifest", manifest_path),
        ("reference_manifest_sha256", manifest_digest),
    ):
        require(spec.get(key) == expected, f"Original {donor} gather receipt has wrong {key}")
    require(
        not request.get("omitted") and set(request.get("units", {})) == set(order),
        f"Original {donor} gather units are incomplete",
    )
    for key in ("vcf", "csi", "summary"):
        path = outputs[key]
        product = products.get(Path(path).name)
        require(
            isinstance(product, list) and len(product) == 2 and Path(path).stat().st_size == product[0],
            f"Original {donor} product receipt mismatch: {path}",
        )
        if key != "vcf" or verify_streams:
            require(sha256(path) == product[1], f"Original {donor} product checksum mismatch: {path}")
    vcf = inspect_vcf(outputs["vcf"], outputs["csi"], order if verify_streams else ())
    require(
        vcf["samples"] == [donor] and set(vcf["indexed"]) <= set(order),
        f"Original {donor} VCF sample/contigs mismatch",
    )
    require(
        all(vcf["lengths"].get(c) in (None, lengths[c]) for c in order),
        f"Original {donor} VCF reference lengths mismatch",
    )
    if verify_streams:
        for c in order:
            expected = summary["contigs"][c]
            require(
                all(vcf["streams"][c][k] == expected[k] for k in ("records", "records_sha256")),
                f"Original {donor} indexed records differ from summary: {c}",
            )
    for c, expected in config["old_final"].get("non_autosomal_contigs", {}).items():
        require(c in order and c not in autosomes, f"Wrong original retained contig: {donor} {c}")
        for k in ("records", "records_sha256"):
            require(
                summary["contigs"][c][k] == expected[k],
                f"Original {donor} retained contig differs from snapshot: {c}",
            )
    result = dict(
        donor=donor,
        sample=donor,
        version=config["version"],
        species=config["species"],
        biological_species=config.get("biological_species", config["species"]),
        sex=config["sex"],
        reference=reference,
        reference_manifest=manifest_path,
        reference_manifest_sha256=manifest_digest,
        oldvcf=outputs["vcf"],
        old_vcf=outputs["vcf"],
        index=outputs["csi"],
        artifact=artifact_path,
        artifact_sha256=sha256(artifact_path),
        original_outputs=outputs,
        autosomes=autosomes,
        nuclear_order=order,
        record_streams_verified=bool(verify_streams),
        excluded=config["excluded"],
        action=config["action"],
        original_autosomal_counts=(
            dict(
                sum(
                    (
                        Counter(
                            dict(vcf["streams"][c].get("counts", {}), records=vcf["streams"][c]["records"])
                        )
                        for c in autosomes
                    ),
                    Counter(),
                )
            )
            if verify_streams
            else None
        ),
        original_contig_scan=(vcf["streams"] if verify_streams else None),
        phase_count_definition="PASS biallelic ACGT 0|1 or 1|0 with nonmissing PS; SNP means single-base REF and ALT; indel matches emitted non-SNP allele convention",
    )
    result["source_map"] = dict(
        schema="staged_native_sources_v1",
        sample=donor,
        species=config["species"],
        biological_species=result["biological_species"],
        sex=config["sex"],
        version=config["version"],
        reference=reference,
        reference_manifest=manifest_path,
        reference_manifest_sha256=manifest_digest,
        nuclear_order=order,
        scope="native_nuclear_only",
        policy="PRESERVE_ORIGINAL",
        production_changed=False,
        separate_mt=manifest.get("mt_contig"),
        mitochondrial=dict(
            status="unchanged_external_not_included",
            contig=manifest.get("mt_contig"),
            locator=None,
            phased_claim=False,
        ),
        contigs={
            c: dict(
                origin="production",
                vcf=outputs["vcf"],
                csi=outputs["csi"],
                records=summary["contigs"][c]["records"],
                records_sha256=summary["contigs"][c]["records_sha256"],
            )
            for c in order
        },
    )
    result["special_products"] = _special_routes(config, result) if include_special else {}
    check_stamps(artifact["files"])
    if reconciliation is not None:
        require(
            sha256(manifest_path) == reconciliation["reference_manifest_sha256"],
            "Bonobo reference changed during retained-product verification",
        )
        result["dictionary_reconciliation"] = reconciliation
    return result
