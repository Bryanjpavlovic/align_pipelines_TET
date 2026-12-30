"""Final panel tasks reuse completed evidence and write a separate release."""

from pathlib import Path
import hashlib
import json
import os
import tempfile
import gzip
from functools import lru_cache

HERE = Path(__file__).parent
ALGORITHM = "final_panel_source_local_readself_v2"


def load(p):
    return json.loads(Path(p).read_bytes())


def sha(p):
    h = hashlib.sha256()
    with Path(p).open("rb") as fh:
        for b in iter(lambda: fh.read(4 * 1024 * 1024), b""):
            h.update(b)
    return h.hexdigest()


def atomic(p, data):
    p = Path(p)
    p.parent.mkdir(parents=True, exist_ok=True)
    fd, tmp = tempfile.mkstemp(dir=p.parent, prefix="." + p.name)
    try:
        with os.fdopen(fd, "w") as fh:
            json.dump(data, fh, sort_keys=True, allow_nan=False)
            fh.write("\n")
            fh.flush()
            os.fsync(fh.fileno())
        os.replace(tmp, p)
    finally:
        Path(tmp).unlink(missing_ok=True)


def stamp(p):
    p = Path(p).resolve()
    s = p.stat()
    if not p.is_file() or s.st_size == 0:
        raise ValueError("Missing or empty required file: " + str(p))
    r = dict(path=str(p), size=s.st_size, mtime_ns=s.st_mtime_ns)
    if p.suffix == ".json":
        r["sha256"] = sha(p)
    return r


@lru_cache(maxsize=1)
def manifest():
    with gzip.open(HERE / "panel_inputs.json.gz", "rt") as f:
        m = json.load(f)
    d = m["donors"]
    if len(d) != 28 or {k for k, v in d.items() if v["excluded"]} != {"H1", "H9", "KOLF"}:
        raise ValueError("Wrong final panel roster/exclusions")
    if sum(len(v["autosomes"]) for v in d.values() if "gatk" in v) != 495:
        raise ValueError("Wrong GATK chromosome scope")
    return m


def tasks():
    return [(d, c) for d, r in manifest()["donors"].items() if "gatk" in r for c in r["autosomes"]]


def subset(expected, actual):
    if isinstance(expected, dict):
        return isinstance(actual, dict) and all(
            k in actual and subset(v, actual[k]) for k, v in expected.items()
        )
    return expected == actual


def checked_unit(u):
    p = Path(u["receipt"])
    r = load(p)
    if r.get("unit") != u["unit"] or r.get("id") != u["receipt_id"] or not subset(u["data"], r.get("data")):
        raise ValueError("Completed GATK receipt differs from harvested inventory: " + str(p))
    return r


def spec_for(d, c):
    m = manifest()
    r = m["donors"][d]
    g = r["gatk"]
    p = g["phases"][c]["data"]
    a = g["aux"].get(c, {}).get("data", {})
    prep = (g.get("prepare") or {}).get("data", {})
    s = dict(
        donor=d,
        chrom=c,
        species=r["species"],
        native_fasta=r["reference"],
        reference=r["reference"],
        reference_manifest=r["reference_manifest"],
        reference_manifest_sha256=r["reference_manifest_sha256"],
        version=r["version"],
        assembly=r["assembly"],
        calls=g["calls"][c]["data"],
        master=g["calls"][c]["data"]["vcf"],
        gvcf=g["calls"][c]["data"]["gvcf"],
        read_artifact=p["read_artifact"],
        population_artifact=p["population_artifact"],
        family_spec=prep.get("family_specs", {}).get(c),
        family_artifact=a.get("FAMILY"),
        hic_artifact=a.get("HIC"),
        expected_parents=r["qualified_direct_parents"],
        qualified_direct_parents=r["qualified_direct_parents"],
        expected_hic=r["qualified_hic_experiment"],
        length=r["native_lengths"][c],
        original_vcf=r["old_final"]["vcf"],
        original_index=r["old_final"]["index"],
        panel_root=m["roots"]["panel"],
    )
    if r["species"] == "human":
        s["mask"] = load(HERE / "human_masks.json")["chromosomes"][c]
    return s


def input_snapshot(d, c):
    r = manifest()["donors"][d]
    s = spec_for(d, c)
    g = r["gatk"]
    paths = {
        s[k] for k in ("master", "gvcf", "reference", "reference_manifest", "original_vcf", "original_index")
    }
    paths.add(s["reference"] + ".fai")
    for key in ("calls", "phases", "aux"):
        u = g.get(key, {}).get(c)
        if u is None:
            continue
        live = checked_unit(u)
        paths.add(u["receipt"])
        consumed = {v for v in u["data"].values() if isinstance(v, str) and v.startswith("/")}
        for path in consumed:
            paths.add(path)
            if path in live.get("files", {}):
                p = Path(path)
                expected = live["files"][path]
                if [p.stat().st_size, p.stat().st_mtime_ns] != expected:
                    raise ValueError("Changed completed source: " + path)
    for k in ("read_artifact", "population_artifact", "family_artifact", "hic_artifact"):
        if not s[k]:
            continue
        a = load(s[k])
        paths.add(s[k])
        for k, v in a.get("outputs", {}).items():
            if k in ("reads", "population", "vcf", "reads_index", "population_index") and isinstance(v, str):
                paths.add(v)
        if isinstance(a.get("index"), str):
            paths.add(a["index"])
    if s["family_spec"]:
        paths.add(s["family_spec"])
        f = load(s["family_spec"])
        for member in f["roles"].values():
            for k in ("vcf", "gvcf"):
                paths.add(member[k])
    if d == "C8861":
        from panel_validation import validation_inputs

        paths.update(map(str, validation_inputs(s)))
        fr = Path("/mnt/beegfs/home/b/WGS_Phasing_Finalization/family_repair_20261225")
        paths.update(str(fr / "work" / c / "family" / n) for n in ("transmissions.tsv.gz", "metrics.json"))
    for p in list(paths):
        if p.endswith((".vcf.gz", ".bcf")):
            idx = [p + x for x in (".tbi", ".csi") if Path(p + x).is_file()]
            if not idx:
                raise ValueError("Missing variant index: " + p)
            paths.update(idx)
    return [stamp(p) for p in sorted(paths)]


def gather_input_snapshot(donor):
    r = manifest()["donors"][donor]
    paths = [r["old_final"]["artifact"]]
    if "gatk" in r:
        checked_unit(r["gatk"]["gather"])
        paths += [r["gatk"]["gather"]["receipt"], r["gatk"]["gather"]["data"]["source_map"]]
    return [stamp(p) for p in paths]


def run_chromosome(root, i):
    from panel_integrate import integrate_sources
    from panel_products import write_chromosome
    from panel_validation import run as validate

    d, c = tasks()[i]
    s = spec_for(d, c)
    before = input_snapshot(d, c)
    base = Path(root) / "work" / d / c
    base.mkdir(parents=True, exist_ok=True)
    work = Path(tempfile.mkdtemp(prefix="attempt_", dir=base))
    result = integrate_sources(s, work / "integration")
    product = write_chromosome(
        s,
        work / "product",
        result["assignments"],
        result["eligible"],
        read_map=result.get("read_map"),
        algorithm=ALGORITHM,
    )
    metrics = validate(s, product["vcf"], product["csi"], result.get("maps", {}).get("core_masked", {}))
    score_path = work / "benchmark.json.gz"
    with gzip.open(score_path, "wt") as fh:
        json.dump(metrics, fh, allow_nan=False)
    audit_path = work / "integration.json"
    audit = {k: result[k] for k in ("audit", "provenance", "products")}
    atomic(audit_path, audit)
    if before != input_snapshot(d, c):
        raise ValueError("Source changed during integration: " + d + " " + c)
    outputs = [stamp(product["vcf"]), stamp(product["csi"]), stamp(audit_path), stamp(score_path)]
    outputs.extend(stamp(p) for p in (work / "integration").rglob("*") if p.is_file() and p.stat().st_size)
    return dict(
        complete=True,
        kind="chromosome",
        donor=d,
        chrom=c,
        inputs=before,
        outputs=outputs,
        product=product,
        audit=str(audit_path),
        benchmark=str(score_path),
        algorithm=ALGORITHM,
    )


def run_gather(root, donor, chromosome_results):
    from panel_resolve import verify_runtime_donor
    from panel_products import gather_donor

    r = manifest()["donors"][donor]
    before = gather_input_snapshot(donor)
    original = verify_runtime_donor(r, verify_streams=True)
    # Normalize the resolver contract for the product/report APIs. The aliases
    # point to the same validated files; retained donors never get new VCFs.
    original["vcf"] = original["oldvcf"]
    original["csi"] = original["index"]
    original["autosomal_counts"] = original["original_autosomal_counts"]
    if not isinstance(original["autosomal_counts"], dict):
        raise ValueError("Original autosomal counts were not verified: " + donor)

    def referenced_files(value, paths):
        if isinstance(value, dict):
            for item in value.values():
                referenced_files(item, paths)
        elif isinstance(value, (list, tuple)):
            for item in value:
                referenced_files(item, paths)
        elif isinstance(value, str) and value.startswith("/"):
            path = Path(value)
            if not path.exists():
                raise ValueError("Retained source disappeared: " + value)
            if path.is_file():
                paths.add(str(path.resolve()))

    # Persist stamps for original VCFs/indexes, reference and FAI, native
    # metadata, and all separately retained species-specific/assembly sources.
    # These are rechecked on resume and before a later report can reuse them.
    paths = set()
    referenced_files(original, paths)
    paths.add(str(Path(original["reference"] + ".fai").resolve()))
    artifacts = {original["artifact"]}

    def ancillary_artifacts(value):
        if isinstance(value, dict):
            for key, item in value.items():
                if key in ("artifact", "receipt") and isinstance(item, str):
                    artifacts.add(item)
                ancillary_artifacts(item)
        elif isinstance(value, list):
            for item in value:
                ancillary_artifacts(item)

    ancillary_artifacts(original.get("special_products", {}))
    for artifact_path in artifacts:
        payload = load(artifact_path)
        referenced_files(payload.get("files", []), paths)
        referenced_files(payload.get("binding", {}).get("inputs", []), paths)
        if payload.get("product") == "inherited_haplotype_assemblies":
            referenced_files(payload, paths)
        if payload.get("request", {}).get("source_config"):
            paths.add(str(Path(payload["request"]["source_config"]).resolve()))
    retained_before = [stamp(p) for p in sorted(paths)]
    base = Path(root) / "donors" / donor
    base.mkdir(parents=True, exist_ok=True)
    work = Path(tempfile.mkdtemp(prefix="release_", dir=base))
    if "gatk" in r:
        checked_unit(r["gatk"]["gather"])
        source_map_path = r["gatk"]["gather"]["data"]["source_map"]
        sm = load(source_map_path)
        if sm != r["gatk"]["source_map_snapshot"]:
            raise ValueError("GATK source routing changed: " + donor)
        native = original["source_map"]
        if sm.get("reference") != native["reference"] or sm.get("nuclear_order") != native["nuclear_order"]:
            raise ValueError("Staged and original native reference routing differ: " + donor)
        for c in set(native["nuclear_order"]) - set(r["autosomes"]):
            expected = native["contigs"][c]
            actual = sm.get("contigs", {}).get(c, {})
            if any(actual.get(k) != expected[k] for k in ("vcf", "csi", "records", "records_sha256")):
                raise ValueError("Staged retained contig differs from original: " + donor + " " + c)
        # New autosomes replace their routes in gather_donor. Starting with the
        # verified original map keeps sex-contig and explicit MT scope intact.
        product = gather_donor(
            dict(donor=donor, autosomes=r["autosomes"], reference=original["reference"], source_map=native),
            [x["product"] for x in chromosome_results],
            work,
        )
    else:
        if chromosome_results:
            raise ValueError("Retained donor received new chromosome products: " + donor)
        product = dict(original)
        product.update(
            complete=True, donor=donor, carried_unchanged=True, counts=original["autosomal_counts"]
        )
        atomic(work / "retained.json", product)
    atomic(work / "original.json", original)
    if before != gather_input_snapshot(donor) or retained_before != [stamp(p) for p in sorted(paths)]:
        raise ValueError("Original or routing source changed during gather: " + donor)
    return dict(
        complete=True,
        kind="donor",
        donor=donor,
        action=r["action"],
        species=r["biological_species"],
        product=product,
        original=original,
        algorithm=ALGORITHM,
        inputs=before,
        outputs=[stamp(p) for p in work.rglob("*") if p.is_file() and p.stat().st_size],
        retained_references=retained_before,
    )
