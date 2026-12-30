"""Recompose accepted phase sources on immutable GATK autosomal genotypes.

Family donors use the repaired local parent-origin algorithm. Other donors keep
the existing core merge. Qualified Hi-C joins are explicit physical scaffold
constraints and may never split/reverse a READ atom. No calling/alignment here.
"""

from bisect import bisect_right
from collections import Counter, defaultdict
from pathlib import Path
import gzip
import hashlib
import json

import panel_records as records
import panel_blocks as blocks
import panel_local_merge as local_merge
import panel_chimp_centromeres as chimp_centromeres

POLICY = "panel_source_bound_recomposition_v1"
PARENTS = {
    "C3624": {"mother": "Leslie"},
    "C3649": {"father": "Rogger"},
    "C40210": {"mother": "Tai", "father": "Amos"},
    "C40280": {"mother": "Barbara"},
    "C8861": {"mother": "Melissa"},
    "C8919": {"mother": "Waga", "father": "Amos"},
}
HIC_EXPERIMENTS = {
    "H21792": "SRX5007079",
    "H28126": "SRX5007080",
    "H28834": "SRX5007082",
    "C3624": "SRX5007085",
    "C3649": "SRX5007083",
    "C3651": "SRX5007086",
    "C6007": "SRX3133531",
}
EXCLUDED = {"H1", "H9", "KOLF"}


def require(ok, message):
    if not ok:
        raise ValueError(message)


def _load(path):
    return json.loads(Path(path).read_bytes())


def _same(a, b):
    return Path(a).resolve() == Path(b).resolve()


def _digest(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for data in iter(lambda: handle.read(1024 * 1024), b""):
            h.update(data)
    return h.hexdigest()


def _stamp(path):
    p = Path(path).resolve()
    st = p.stat()
    require(p.is_file() and st.st_size > 0, "Missing or empty input: " + str(p))
    return dict(path=str(p), inode=st.st_ino, size=st.st_size, mtime_ns=st.st_mtime_ns)


class NativeMask:
    """Exact reference-bound half-open exclusions; labels complement segments."""

    def __init__(self, spec, length):
        c, species = spec["chrom"], spec["species"]
        declaration = spec.get("mask")
        if declaration is None:
            require(species == "chimp", "Native reference-bound mask required for " + species)
            require(
                c in chimp_centromeres.CENTROMERES and chimp_centromeres.LENGTHS[c] == length,
                "Bundled chimp centromere dictionary mismatch: " + c,
            )
            lo, hi = chimp_centromeres.CENTROMERES[c]
            declaration = dict(
                assembly=chimp_centromeres.ASSEMBLY,
                chrom=c,
                length=length,
                intervals=[[max(0, lo - 500000), min(length, hi + 500000)]],
                source=dict(
                    doi=chimp_centromeres.DOI,
                    sha256=chimp_centromeres.SOURCE_SHA256,
                    flank_bp=500000,
                    coordinates="0-based half-open",
                ),
            )
        require(
            declaration.get("chrom") == c
            and declaration.get("length") == length
            and declaration.get("assembly")
            and declaration.get("source"),
            "Mask lacks native binding",
        )
        if spec.get("assembly"):
            require(declaration["assembly"] == spec["assembly"], "Mask assembly mismatch")
        if species == "chimp":
            require(
                declaration["assembly"] == chimp_centromeres.ASSEMBLY
                and chimp_centromeres.LENGTHS.get(c) == length,
                "Wrong chimp mask reference",
            )
        spans = declaration.get("intervals")
        require(isinstance(spans, list) and spans, "Explicit native exclusion intervals required")
        prior = -1
        for interval in spans:
            require(
                isinstance(interval, (list, tuple))
                and len(interval) == 2
                and all(type(v) is int for v in interval),
                "Invalid exclusion interval",
            )
            lo, hi = interval
            require(0 <= lo < hi <= length and lo >= prior, "Overlapping/unordered native exclusions")
            prior = hi
        self.intervals = tuple(tuple(x) for x in spans)
        self.starts = tuple(x[0] for x in spans)
        self.ends = tuple(x[1] for x in spans)
        self.length, self.declaration = length, declaration

    def segment(self, key):
        pos, ref, _ = key
        require(type(pos) is int and isinstance(ref, str) and ref, "Invalid allele in native mask")
        start, end = pos - 1, pos - 1 + len(ref)
        require(0 <= start < end <= self.length, "Allele outside native chromosome")
        i = bisect_right(self.ends, start)
        if i < len(self.intervals) and end > self.starts[i]:
            return None
        return "segment_" + str(i)


def split_at_mask(data, mask):
    result = {}
    for key, (ps, bit, label) in data.items():
        segment = mask.segment(key)
        if segment is not None:
            result[key] = ((ps, segment), bit, label)
    return result


def assert_constraints(reference, candidate, label):
    groups = defaultdict(list)
    for key, (ps, bit, _) in reference.items():
        groups[ps].append((key, bit))
    for ps, members in groups.items():
        require(all(k in candidate for k, _ in members), label + " phase sites dropped")
        require(len({candidate[k][0] for k, _ in members}) == 1, label + " block split: " + repr(ps))
        require(
            len({candidate[k][1] ^ b for k, b in members}) == 1,
            label + " relative phase changed: " + repr(ps),
        )
    return dict(
        sites=len(reference),
        components=len(groups),
        adjacent_links=sum(max(0, len(v) - 1) for v in groups.values()),
        missing_sites=0,
        split_components=0,
        parity_errors=0,
    )


def physical_scaffold(reads, hic):
    """Reuse only qualified complete-READ-atom Hi-C joins; mismatches stop."""
    hic_keys = set(hic)
    require(hic_keys <= set(reads), "Hi-C contains sites outside bound READ source")
    read_groups = defaultdict(set)
    for key, (ps, _, _) in reads.items():
        read_groups[ps].add(key)
    covered = 0
    for ps, keys in read_groups.items():
        overlap = keys & hic_keys
        if not overlap:
            continue
        require(overlap == keys, "Hi-C has partial READ atom " + repr(ps))
        require(len({hic[k][0] for k in keys}) == 1, "Hi-C splits READ atom " + repr(ps))
        require(len({reads[k][1] ^ hic[k][1] for k in keys}) == 1, "Hi-C reverses READ atom " + repr(ps))
        covered += 1
    result = {
        k: (("HIC", hic[k][0]), hic[k][1], "READ_HIC") if k in hic else (("READ", v[0]), v[1], "READ")
        for k, v in reads.items()
    }
    check = assert_constraints(reads, result, "READ")
    return result, dict(
        read_preservation=check,
        hic_sites=len(hic),
        hic_components=len({v[0] for v in hic.values()}),
        read_components_in_hic=covered,
        scaffold_components=len({v[0] for v in result.values()}),
        policy="Previously qualified contacts join whole READ atoms; completeness/parity conflicts stop",
        accuracy_scope="Barney had no Hi-C and does not validate Hi-C donors",
    )


def core_without_family(population, scaffold):
    candidate, ledger = blocks.integrate(population, scaffold)
    missing = {k: v for k, v in scaffold.items() if k not in candidate}
    groups = defaultdict(list)
    for key, value in missing.items():
        groups[value[0]].append(key)
    for ps, keys in groups.items():
        require(len(keys) == 1, "Core dropped multi-site physical block")
        k = keys[0]
        candidate[k] = (k[0], missing[k][1], missing[k][2])
    assert_constraints(scaffold, candidate, "Physical scaffold")
    ledger = [
        dict(
            kind="core_block",
            source_ps=ps,
            decision=decision,
            sites=n,
            anchor_votes=total,
            votes=[dict(population_ps=k[0], flip=k[1], count=v) for k, v in votes.items()],
        )
        for ps, decision, n, total, votes in ledger
    ]
    return (
        candidate,
        ledger,
        dict(
            algorithm="existing_read_population_core_with_masked_singletons",
            singletons_preserved=len(missing),
            direct_family_anchors=0,
            family_action="No qualified direct family; no parent-origin inference",
        ),
    )


def _check_saved_stamp(saved):
    current = _stamp(saved["path"])
    require(saved.get("exists", True) is True, "Published phase output is declared absent")
    for old, new in [("bytes", "size"), ("size", "size"), ("inode", "inode"), ("mtime_ns", "mtime_ns")]:
        if old in saved:
            require(saved[old] == current[new], "Published source changed: " + saved["path"])
    if saved.get("sha256"):
        require(
            saved["sha256"] == _digest(saved["path"]), "Published source content changed: " + saved["path"]
        )


def _artifact(path, spec, manifest_sha, role):
    a = _load(path)
    require(
        a.get("status") == "complete"
        and a.get("sample") == spec["donor"]
        and a.get("chrom", a.get("contig")) == spec["chrom"]
        and a.get("version") == spec["version"]
        and a.get("reference_manifest_sha256") == manifest_sha
        and _same(a.get("reference", ""), spec["native_fasta"]),
        "Wrong/incomplete " + role + " artifact: " + str(path),
    )
    pair = spec["calls"]
    if role == "READ":
        require(
            a.get("schema") == "production_native_artifact_v1"
            and a.get("operation") == "read_phase"
            and all(_same(a["binding"]["request"][k], pair[k]) for k in ("vcf", "gvcf")),
            "Stale READ call binding",
        )
        output = a["outputs"]["reads"]
    elif role == "POPULATION":
        require(
            a.get("schema") == "production_population_v1"
            and a.get("population_status") == "phased"
            and _same(a["inputs"]["caller"]["path"], pair["vcf"])
            and _same(a["inputs"]["gvcf"]["path"], pair["gvcf"]),
            "Stale population call binding",
        )
        output = a["outputs"]["population"]
    elif role == "HIC":
        require(
            a.get("schema") == "production_aux_v1"
            and a.get("role") == "HIC"
            and (
                (
                    a.get("state") == "ready"
                    and a.get("reason") == "qualified_contact_links"
                    and a.get("phase_sites", 0) >= 2
                )
                or (
                    a.get("state") == "held"
                    and a.get("phase_sites") == 0
                    and a.get("reason")
                    in {
                        "no_qualified_contact_links",
                        "fewer_than_two_physical_blocks",
                        "no_qualified_contact_units",
                        "no_experiment_passed_current_donor_identity",
                    }
                )
            )
            and all(_same(a["request"]["call_artifact"]["outputs"][k], pair[k]) for k in ("vcf", "gvcf"))
            and _same(a["request"]["reads_artifact"], spec["read_artifact"]),
            "Unqualified/stale Hi-C binding",
        )
        output = a["outputs"]["vcf"]
    else:
        raise ValueError("Unsupported phase source " + role)
    require(Path(output).is_absolute(), "Phase output path must be absolute")
    for saved in a.get("files", []):
        _check_saved_stamp(saved)
    for saved in a.get("output_stamps", {}).values():
        _check_saved_stamp(saved)
    if role == "POPULATION":
        for kind in ("caller", "gvcf"):
            saved = a["inputs"][kind]
            if any(k in saved for k in ("bytes", "size", "sha256", "mtime_ns")):
                _check_saved_stamp(saved)
    return a, output


def _family_spec(path, spec, manifest_sha):
    f = _load(path)
    expected = dict(PARENTS[spec["donor"]], child=spec["donor"])
    require(
        f.get("state") == "ready"
        and f.get("target") == "child"
        and f.get("relationship_qualified") is True
        and f.get("compatibility", {}).get("qualified") is True
        and {r: m["sample"] for r, m in f["roles"].items()} == expected
        and _same(f["reference"], spec["native_fasta"])
        and _same(f["reference_manifest"], spec["reference_manifest"]),
        "Family declaration differs from qualified direct-parent registry",
    )
    binding = f.get("target_binding", {})
    require(
        binding.get("sample") == spec["donor"]
        and binding.get("version") == spec["version"]
        and _same(binding.get("reference", ""), spec["native_fasta"]),
        "Wrong family target binding",
    )
    for role, member in f["roles"].items():
        require(
            member.get("identity_qualified") is True
            and member.get("identity_evidence")
            and _same(member["reference"], spec["native_fasta"]),
            "Unqualified family member " + role,
        )
        for kind in ("vcf", "gvcf"):
            _stamp(member[kind])
        if role == "child":
            require(all(_same(member[k], spec["calls"][k]) for k in ("vcf", "gvcf")), "Stale child calls")
    require(_digest(f["reference_manifest"]) == manifest_sha, "Family manifest changed")
    return f


def _hic_qualification(a, spec):
    metrics_path = a["outputs"]["metrics"]
    m = _load(metrics_path)
    p = m.get("policy", {})
    require(
        p.get("min_independent_contacts") == 5 and p.get("min_mapq") == 30 and p.get("min_baseq") == 30,
        "Hi-C qualification differs from accepted native production",
    )
    prepared_path = a["request"].get("prepared_hic")
    require(prepared_path, "Hi-C lacks accepted shared preparation")
    prepared = _load(prepared_path)
    require(
        prepared.get("state") == "ready"
        and prepared.get("sample") == spec["donor"]
        and prepared.get("version") == spec["version"]
        and _same(prepared["reference"], spec["native_fasta"]),
        "Wrong Hi-C preparation",
    )
    ex = prepared.get("experiments", [])
    require(
        len(ex) == 1
        and ex[0].get("state") == "ready"
        and ex[0].get("experiment") == HIC_EXPERIMENTS[spec["donor"]]
        and (ex[0].get("identity", {}).get("qualified") is True or a["state"] == "held"),
        "Hi-C experiment/current-donor identity qualification mismatch",
    )
    require(
        _same(prepared["caller_shards"][spec["chrom"]], spec["calls"]["vcf"]), "Stale Hi-C preparation calls"
    )
    return [metrics_path, prepared_path], dict(
        experiment=ex[0]["experiment"],
        policy=p,
        qualified=a["state"] == "ready",
        state=a["state"],
        reason=a["reason"],
        phase_sites=a["phase_sites"],
        biological_accuracy_retested=False,
    )


def _cache_family(spec, family_spec):
    """Exact completed Barney decoder cache; no repeated VCF/gVCF decoding."""
    import panel_cached_family as cached

    fixed = _load(Path(__file__).with_name("barney_cache_bindings.json"))
    found = [
        (i, s) for i, s in enumerate(fixed) if (s["donor"], s["chrom"]) == (spec["donor"], spec["chrom"])
    ]
    require(len(found) == 1, "No exact completed Barney cache binding")
    index, frozen = found[0]
    r = frozen["replay"]
    require(
        _same(r["master"], spec["calls"]["vcf"])
        and _same(r["gvcf"], spec["calls"]["gvcf"])
        and _same(r["reads"], spec["read_artifact"])
        and _same(r["population"], spec["population_artifact"])
        and r["version"] == spec["version"]
        and r["manifest"] == _digest(spec["reference_manifest"]),
        "Barney inputs differ from completed family repair",
    )
    family_artifact = _load(r["family"])
    require(
        _same(family_artifact["request"]["family_spec"], spec["family_spec"]), "Barney family source changed"
    )
    receipt = _load(cached.ROOT / f"{index}.json")

    def fingerprint(path):
        v = _stamp(path)
        return {k: v[k] for k in ("path", "size", "mtime_ns")}

    stored = receipt["inputs"]
    require(
        isinstance(stored, list) and stored and len({x["path"] for x in stored}) == len(stored),
        "Invalid completed family input manifest",
    )
    required = {
        str(Path(p).resolve())
        for p in [
            r["master"],
            r["gvcf"],
            r["reads"],
            r["population"],
            r["family"],
            spec["family_spec"],
            spec["native_fasta"],
            spec["reference_manifest"],
            *[m[k] for m in family_spec["roles"].values() for k in ("vcf", "gvcf")],
        ]
    }
    require(required <= {x["path"] for x in stored}, "Completed family cache omits required bound inputs")
    refreshed = [fingerprint(x["path"]) for x in stored]
    data, paths, stamps = cached.metadata(frozen, index, refreshed, fingerprint)
    phase, details, metrics = cached.load(paths, spec["chrom"])
    require(
        metrics["assigned_sites"] == data["family_metrics"]["assigned_sites"],
        "Cached family site count changed",
    )
    metrics = dict(metrics, reused_completed_cache=True, cache_receipt=str(cached.ROOT / f"{index}.json"))
    return phase, details, metrics, stamps


def _gz_jsonl(path, values):
    require(not Path(path).exists(), "Will not overwrite phase provenance " + str(path))
    with gzip.open(path, "wt") as handle:
        for value in values:
            handle.write(json.dumps(value, sort_keys=True, separators=(",", ":")) + "\n")


def integrate_sources(spec, out_dir):
    """Return assignments, eligible, read_map, master_path, audit and provenance.

    Required: donor, chrom, species, version, native_fasta, reference_manifest,
    calls{vcf,gvcf}, read_artifact, population_artifact. Registry families require
    family_spec; registry Hi-C donors require hic_artifact. Human requires mask.
    Returned allele keys are original master-record keys, not normalized aliases.
    """
    d, c = spec["donor"], spec["chrom"]
    require(d not in EXCLUDED and spec["species"] in ("human", "chimp"), "Outside GATK autosomal scope")
    require(bool(spec.get("family_spec")) == (d in PARENTS), "Missing/unexpected qualified family for " + d)
    require(
        bool(spec.get("hic_artifact")) == (d in HIC_EXPERIMENTS), "Missing/unexpected qualified Hi-C for " + d
    )
    manifest = _load(spec["reference_manifest"])
    manifest_sha = _digest(spec["reference_manifest"])
    if spec.get("reference_manifest_sha256"):
        require(manifest_sha == spec["reference_manifest_sha256"], "Frozen native manifest content changed")
    require(
        manifest["species"] == spec["species"] and c in manifest["autosomes"], "Wrong native autosomal scope"
    )
    length = manifest["lengths"][c]
    mask = NativeMask(spec, length)
    out = Path(out_dir).resolve()
    if spec.get("panel_root"):
        original_root = Path(spec["panel_root"]).resolve()
        require(
            out != original_root and original_root not in out.parents,
            "Cannot write inside original panel tree",
        )
    out.mkdir(parents=True, exist_ok=True)
    sources = [
        spec["calls"]["vcf"],
        spec["calls"]["gvcf"],
        spec["native_fasta"],
        str(spec["native_fasta"]) + ".fai",
        spec["reference_manifest"],
        spec["read_artifact"],
        spec["population_artifact"],
    ]
    artifacts, paths = {}, {}
    for role, key in [("READ", "read_artifact"), ("POPULATION", "population_artifact")]:
        artifacts[role], paths[role] = _artifact(spec[key], spec, manifest_sha, role)
        sources.append(paths[role])
    hic_receipt = None
    if d in HIC_EXPERIMENTS:
        artifacts["HIC"], paths["HIC"] = _artifact(spec["hic_artifact"], spec, manifest_sha, "HIC")
        extra, hic_receipt = _hic_qualification(artifacts["HIC"], spec)
        sources += [spec["hic_artifact"], paths["HIC"], *extra]
    family_spec = None
    if d in PARENTS:
        family_spec = _family_spec(spec["family_spec"], spec, manifest_sha)
        sources.append(spec["family_spec"])
        sources += [m[k] for m in family_spec["roles"].values() for k in ("vcf", "gvcf")]
    for path in list(sources):
        if str(path).endswith((".vcf.gz", ".bcf")):
            sources.extend(
                str(path) + suffix for suffix in (".csi", ".tbi") if Path(str(path) + suffix).is_file()
            )
    sources = sorted({str(Path(p).resolve()) for p in sources})
    require(all(out != Path(p) and out not in Path(p).parents for p in sources), "Output overlaps input")
    before = [_stamp(p) for p in sources]
    records.header(spec["calls"]["vcf"], d)
    native = records.Reference(spec["native_fasta"], c)
    try:
        require(native.length == length, "Native FASTA/manifest length mismatch")
        target = records.target_index(spec["calls"]["vcf"], c, native)
        loaded, flags = {}, {}
        for role, path in paths.items():
            loaded[role], flag = records.product(path, c, d, role, target, native, check_label=True)
            flags[role] = dict(
                count=len(flag), dispositions=dict(Counter(x for row in flag for x in row["disposition"]))
            )
        if hic_receipt and not hic_receipt["qualified"]:
            require(not loaded.get("HIC"), "Held Hi-C artifact contains phased evidence")
        raw_reads = loaded["READ"]
        _, physical_audit = physical_scaffold(raw_reads, loaded.get("HIC", {}))
        reads = split_at_mask(raw_reads, mask)
        hic = split_at_mask(loaded.get("HIC", {}), mask)
        scaffold, masked_physical_audit = physical_scaffold(reads, hic)
        population = split_at_mask(loaded["POPULATION"], mask)
        family, details, family_metrics, cache_stamps = {}, {}, None, []
        if family_spec:
            if d == "C8861":
                family, details, family_metrics, cache_stamps = _cache_family(spec, family_spec)
            else:
                import panel_family_evidence

                family, details, family_metrics = panel_family_evidence.build_family(
                    family_spec,
                    c,
                    spec["native_fasta"],
                    spec["calls"]["vcf"],
                    out / "family",
                    emit_all_records=False,
                )
            family_metrics = dict(
                family_metrics, excluded_by_existing_child_phase_eligibility=len(set(family) - target[1])
            )
            family = {k: v for k, v in family.items() if k in target[1]}
            details = {k: v for k, v in details.items() if k in family}
            candidate, ledger, merge_audit, origins = local_merge.integrate(
                population, scaffold, family, details, c, segment_for=mask.segment
            )
            mode = "direct_family_local_integration"
        else:
            candidate, ledger, merge_audit = core_without_family(population, scaffold)
            origins = []
            mode = "existing_core_with_qualified_physical_scaffold"
        require(set(candidate) <= target[1], "Candidate phases noneligible master record")
        segments = defaultdict(set)
        for key, value in candidate.items():
            seg = mask.segment(key)
            require(seg is not None, "Candidate phase enters native exclusion")
            segments[value[0]].add(seg)
        require(all(len(v) == 1 for v in segments.values()), "Candidate PS crosses native exclusion")
        read_check = assert_constraints(reads, candidate, "Original READ")
        physical_check = assert_constraints(scaffold, candidate, "Physical scaffold")
        audit = dict(
            policy=POLICY,
            mode=mode,
            donor=d,
            chrom=c,
            genotype_changes=0,
            genotype_audit_scope="Phase map only; independent emitter verifies unchanged genotypes",
            native_reference=spec["native_fasta"],
            reference_manifest_sha256=manifest_sha,
            master_records=target[4],
            eligible_master_sites=len(target[1]),
            input_source_sites={role: len(v) for role, v in loaded.items()},
            candidate_sites=len(candidate),
            candidate_components=len({v[0] for v in candidate.values()}),
            mask=mask.declaration,
            masked_master_eligible_sites=sum(mask.segment(k) is None for k in target[1]),
            original_read_preservation=read_check,
            physical_scaffold_preservation=physical_check,
            physical_scaffold=physical_audit,
            masked_physical_scaffold=masked_physical_audit,
            hic=hic_receipt,
            family=family_metrics,
            merge=merge_audit,
            source_lookup_flags=flags,
            evidence_limits=[
                "Barney regression does not validate other donors biological phase accuracy",
                "READ_HIC denotes reused qualified contact joins, not ordinary short reads",
                "Parent-origin phase is not a matched assembly haplotype label",
            ],
        )
        provenance = dict(
            policy=POLICY,
            inputs=before,
            cache_inputs=cache_stamps,
            source_artifacts=artifacts,
            family_spec=str(spec["family_spec"]) if family_spec else None,
            caller_recomputed=False,
            raw_reads_reprocessed=False,
            originals_changed=False,
            artifact_sha256={
                str(spec[k]): _digest(spec[k])
                for k in ("read_artifact", "population_artifact", "hic_artifact", "family_spec")
                if spec.get(k)
            },
        )
        require([_stamp(p) for p in sources] == before, "Input changed during phase integration")
        for old in cache_stamps:
            current = _stamp(old["path"])
            require(
                all(current[k] == old[k] for k in old), "Completed family cache changed during integration"
            )
        _gz_jsonl(out / "integration_ledger.jsonl.gz", ledger)
        _gz_jsonl(out / "parent_origins.jsonl.gz", origins)
        for name, value in [("integration_audit.json", audit), ("source_provenance.json", provenance)]:
            path = out / name
            require(not path.exists(), "Will not overwrite " + str(path))
            path.write_text(json.dumps(value, indent=2, sort_keys=True) + "\n")
        result = dict(
            assignments=candidate,
            eligible=target[1],
            master_path=spec["calls"]["vcf"],
            read_map=reads,
            audit=audit,
            provenance=provenance,
            products={
                name: str(out / name)
                for name in (
                    "integration_ledger.jsonl.gz",
                    "parent_origins.jsonl.gz",
                    "integration_audit.json",
                    "source_provenance.json",
                )
            },
        )
        if d == "C8861":
            result["maps"] = {"core_masked": core_without_family(population, scaffold)[0], "local": candidate}
            result["evidence_maps"] = {"population": population, "reads": reads, "family": family}
        return result
    finally:
        native.file.close()
        native.chunk.cache_clear()
