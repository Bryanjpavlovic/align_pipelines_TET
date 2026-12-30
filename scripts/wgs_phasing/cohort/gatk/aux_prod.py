"""Recheck previously approved pedigree and contact inputs on the new autosomes.

The old child VCF, previous identity scores and all old phase calls are excluded.
The only reused biological inputs are the qualified relatives' native calls and
the already duplicate-marked native contact alignments. No new crosswalks.
"""

from collections import Counter
from pathlib import Path

# Frozen from the native production family specifications and Hi-C receipts.
PARENTS = {
    "C3624": {"mother": "Leslie"},
    "C3649": {"father": "Rogger"},
    "C40210": {"mother": "Tai", "father": "Amos"},
    "C40280": {"mother": "Barbara"},
    "C8861": {"mother": "Melissa"},
    "C8919": {"mother": "Waga", "father": "Amos"},
}
HIC = {
    "H21792": "SRX5007079",
    "H28126": "SRX5007080",
    "H28834": "SRX5007082",
    "C3624": "SRX5007085",
    "C3649": "SRX5007083",
    "C3651": "SRX5007086",
    "C6007": "SRX3133531",
}


def roles(row):
    """Planning does not require pysam, the legacy code or the input filesystem."""
    if row["policy"] != "STAGE_GATK_FULL":
        return ()
    return tuple(k for k, registry in (("HIC", HIC), ("FAMILY", PARENTS)) if row["donor"] in registry)


def _require(ok, message):
    if not ok:
        raise ValueError(message)


def _binding(row):
    return dict(sample=row["donor"], version=row["version"], reference=str(row["native_fasta"]))


def _inputs(row, a):
    req = dict(_binding(row), reference_manifest=str(row["reference_manifest"]))
    manifest = a.load(req["reference_manifest"])
    autosomes = row["native_autosomes"].split(",")
    _require(
        len(set(autosomes)) == len(autosomes) and set(autosomes) == set(manifest["autosomes"]),
        "Auxiliary reference manifest and staged autosomes disagree",
    )
    return req, manifest


def _hic_source(row, req, manifest, a):
    d = row["donor"]
    source = Path(row["jobs"]) / ("hic_prepare_" + d) / "outputs" / "prepared.json"
    prepared = a.load(str(source))
    _require(
        prepared["schema"] == "prepared_production_hic_v1"
        and prepared["state"] == "ready"
        and all(prepared[k] == v for k, v in req.items())
        and prepared["reference_manifest_sha256"] == a.digest(req["reference_manifest"]),
        f"{d} Hi-C preparation is not bound to this native version",
    )
    (exp,) = prepared["experiments"]
    units = prepared["units"]
    _require(
        exp["state"] == "ready"
        and exp["experiment"] == HIC[d]
        and exp["identity"]["qualified"] is True
        and units
        and sorted(u["unit"] for u in units) == sorted(exp["units"])
        and all(
            u["sample"] == d
            and u["reference"] == req["reference"]
            and u["experiment_accession"] == HIC[d]
            and u["protocol"]
            for u in units
        ),
        f"{d} Hi-C source differs from the vetted experiment",
    )
    bam = Path(exp["bam"])
    _require(
        bam.resolve() == (source.parent / "work/experiment_000/unique.bam").resolve() and bam.is_file(),
        f"Missing or unexpected prepared {d} contacts at {bam}",
    )
    with a.pysam.AlignmentFile(str(bam), "rb", require_index=True) as sam:
        lengths = dict(zip(sam.references, sam.lengths))
        _require(
            all(lengths.get(c) == manifest["lengths"][c] for c in manifest["autosomes"]),
            f"{d} contact BAM does not match the native autosomes",
        )
    # Never carry forward old target VCFs or the previous identity measurement.
    del prepared["caller"], exp["identity"]
    prepared["source_receipt_sha256"] = a.digest(source)
    return prepared


def _parents(row, req, a):
    d = row["donor"]
    source = Path(row["jobs"]) / ("family_spec_" + d) / "outputs" / "family_spec.json"
    old = a.load(str(source))
    expected = dict(PARENTS[d], child=d)
    _require(
        old["target"] == "child"
        and old["state"] == "ready"
        and old["relationship_qualified"] is True
        and old["target_binding"] == _binding(row)
        and old["reference"] == req["reference"]
        and old["reference_manifest"] == req["reference_manifest"]
        and {k: v["sample"] for k, v in old["roles"].items()} == expected
        and {e["role"] for e in old["relationship_evidence"]} == set(PARENTS[d]),
        f"{d} family differs from the approved native pedigree",
    )
    del old["roles"]["child"], old["compatibility"]
    for role, member in old["roles"].items():
        pair, _ = a.call_pair(member)
        base = Path(row["jobs"]) / ("calls_" + member["sample"]) / "outputs/products"
        _require(
            pair["sample"] == expected[role]
            and member["reference"] == req["reference"]
            and member["identity_qualified"] is True
            and member["identity_evidence"]
            and all(Path(pair[k]).resolve().parent == base.resolve() for k in ("vcf", "gvcf")),
            f"Unverified native relative {role} for {d}",
        )
    old.update(source_receipt_sha256=a.digest(source), state="checking", relationship_qualified=False)
    old.pop("reason", None)
    return old


def _call(row, call):
    pair = {k: str(call[k]) for k in ("vcf", "gvcf")}
    _require(
        all(
            Path(p).is_absolute()
            and Path(p).is_file()
            and Path(row["jobs"]).resolve() not in Path(p).resolve().parents
            for p in pair.values()
        ),
        "Expected staged single-autosome VCF and reference-confidence inputs",
    )
    return dict(_binding(row), outputs=pair)


def prepare(row, out, threads, calls):
    """One donor after all new autosomal calls. Only return serializable receipts."""
    if not roles(row):
        return {}
    from legacy import production_aux as a

    out = Path(out).resolve()
    out.mkdir(parents=True, exist_ok=True)
    req, manifest = _inputs(row, a)
    d = row["donor"]
    chroms = manifest["autosomes"]
    _require(set(chroms) == set(calls), f"Missing or extra {d} auxiliary calls")
    staged = {c: _call(row, calls[c]) for c in chroms}
    result = {}
    if "HIC" in roles(row):
        prepared = _hic_source(row, req, manifest, a)
        markers = []
        # Identical quota and per-autosome random seed to the nuclear caller.
        for chrom in chroms:
            one = dict(req, reference_manifest={"autosomes": [chrom]}, call_artifact=staged[chrom])
            markers.extend(a.fingerprint_markers(one, maximum=2000 // len(chroms)))
        a.save(out / "identity_markers.json", markers)
        (exp,) = prepared["experiments"]
        identity = exp["identity"] = a.measure_identity(exp["bam"], markers)
        a.save(out / "identity.json", identity)
        _require(
            identity["qualified"],
            f"{d} remeasured Hi-C concordance failed, inspect {out}/identity.json",
        )
        prepared["caller_shards"] = {c: staged[c]["outputs"]["vcf"] for c in chroms}
        result["prepared_hic"] = str(out / "prepared.json")
        a.save(result["prepared_hic"], prepared)
    if "FAMILY" in roles(row):
        spec = _parents(row, req, a)
        counts = Counter()
        per_chrom, children = {}, {}
        for chrom in chroms:
            child, _ = a.call_pair(staged[chrom])
            _require(child["sample"] == d, f"Wrong staged family target for {d} {chrom}")
            child.update(
                identity_qualified=True,
                reference=req["reference"],
                identity_evidence="New native autosomal call from the declared target donor BAM",
            )
            children[chrom] = child
            one = dict(spec, roles=dict(spec["roles"], child=child))
            check = a.family_compatibility(one, dict(manifest, autosomes=[chrom]))
            per_chrom[chrom] = check["per_chromosome"][chrom]
            counts.update(per_chrom[chrom])
        policy = check["policy"]
        ok = (
            counts["jointly_callable"] >= policy["minimum_callable"]
            and counts["inconsistent"]
            <= policy["maximum_incompatible_fraction"] * counts["jointly_callable"]
        )
        metrics = dict(
            counts,
            per_chromosome=per_chrom,
            policy=policy,
            qualified=ok,
            limitation=check["limitation"],
        )
        a.save(out / "compatibility.json", metrics)
        _require(ok, f"{d} family compatibility failed, inspect {out}/compatibility.json")
        spec.update(
            compatibility=metrics,
            relationship_qualified=True,
            state="ready",
            reason="current_genotypes_support_declared_direct_family",
        )
        result["family_specs"] = {}
        for chrom in chroms:
            path = out / ("family_spec_" + chrom + ".json")
            a.save(path, dict(spec, roles=dict(spec["roles"], child=children[chrom])))
            result["family_specs"][chrom] = str(path)
    return result


def run(row, chrom, out, threads, call, phase, prep):
    """Reinfer contacts and transmissions for one chromosome against staged GTs."""
    if not roles(row):
        return {}
    from legacy import production_aux as a

    req, manifest = _inputs(row, a)
    _require(chrom in manifest["autosomes"], "Only native autosomes allow auxiliary phase")
    staged = _call(row, call)
    req.update(chrom=chrom, call_artifact=staged)
    result = {}
    for role in roles(row):
        dest = Path(out).resolve() / role.lower()
        local = dict(req, kind=role)
        if role == "HIC":
            prepared = a.load(prep["prepared_hic"])
            read = a.load(phase["read_artifact"])
            _require(
                prepared["state"] == "ready"
                and all(e["identity"]["qualified"] for e in prepared["experiments"])
                and prepared["caller_shards"][chrom] == staged["outputs"]["vcf"],
                f"Stale contact preparation for {chrom}",
            )
            _require(
                read["contig"] == chrom
                and read["operation"] == "read_phase"
                and read["status"] == "complete"
                and all(read[k] == v for k, v in _binding(row).items())
                and Path(row["jobs"]).resolve() not in Path(read["outputs"]["reads"]).resolve().parents,
                f"Expected staged READ phase for {chrom}",
            )
            local.update(prepared_hic=prep["prepared_hic"], reads_artifact=phase["read_artifact"])
            qualified = "qualified_contact_links"
        else:
            spec_path = prep["family_specs"][chrom]
            spec = a.load(spec_path)
            _require(
                spec["compatibility"]["qualified"]
                and spec["relationship_qualified"]
                and all(spec["roles"]["child"][k] == v for k, v in staged["outputs"].items()),
                f"Stale family preparation for {chrom}",
            )
            local.update(family_spec=spec_path)
            qualified = "qualified_transmissions"
        artifact = a.run(local, dest, threads)
        _require(
            artifact["status"] == "complete"
            and artifact["state"] == "ready"
            and artifact["reason"] == qualified
            and artifact["phase_sites"] >= 2
            and Path(artifact["outputs"]["vcf"]).is_file()
            and Path(artifact["index"]).is_file(),
            f"{row['donor']} {chrom} {role} requires review: {artifact.get('reason')}",
        )
        # Preserve the transmission audit and metrics. Only remove local intermediates.
        for name in ("caller.vcf", "reads.vcf", "contacts.name.bam"):
            (dest / "work" / name).unlink(missing_ok=True)
        result[role] = str(dest / "artifact.json")
    return result
