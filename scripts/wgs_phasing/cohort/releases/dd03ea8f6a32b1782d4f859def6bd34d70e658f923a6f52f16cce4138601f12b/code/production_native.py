#!/usr/bin/env python3
"""Execute one accepted native-cohort stage; artifact.json is the completion marker.

Scientific work is delegated to the supplied cohort helpers. This runner only
binds inputs, checkpoints the native caller's stages, and publishes actual paths.
"""
from __future__ import annotations

import argparse
import fcntl
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess
import sys
from typing import Callable

HERE = Path(__file__).resolve().parent
HELPERS = HERE / "wgs_phasing"
ENVELOPE = ("sample", "version", "species", "sex", "reference", "reference_manifest")
OPERATIONS = {"aggregate", "call", "evidence", "read_phase", "compose", "gather"}


def read_json(path):
    return json.loads(Path(path).read_text())


def atomic_json(path, value):
    path = Path(path)
    temporary = path.with_name(path.name + f".partial.{os.getpid()}")
    with temporary.open("w") as stream:
        json.dump(value, stream, indent=2, sort_keys=True)
        stream.write("\n")
        stream.flush()
        os.fsync(stream.fileno())
    temporary.replace(path)


def digest(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for part in iter(lambda: stream.read(1024 * 1024), b""):
            h.update(part)
    return h.hexdigest()


def stamp(path):
    p = Path(path).resolve()
    if not p.is_file():
        raise ValueError(f"Required file missing: {p}")
    st = p.stat()
    # BeeGFS mount device IDs can differ between compute nodes.
    return {"path": str(p), "inode": st.st_ino, "bytes": st.st_size,
            "mtime_ns": st.st_mtime_ns}


def check_stamps(files):
    for saved in files:
        if stamp(saved["path"]) != saved:
            raise ValueError(f"File changed since publication: {saved['path']}")


def safe_id(value):
    if not isinstance(value, str) or not re.fullmatch(r"[A-Za-z0-9_][A-Za-z0-9_.-]*", value):
        raise ValueError(f"Invalid sample/version/contig identifier: {value!r}")
    return value


def index_of(path, bam=False):
    path = Path(path)
    candidates = ([Path(str(path) + ".bai"), path.with_suffix(".bai"), Path(str(path) + ".csi")]
                  if bam else [Path(str(path) + ".csi"), Path(str(path) + ".tbi")])
    for index in candidates:
        if index.is_file():
            return index.resolve()
    raise ValueError(f"Required index missing for {path}")


class Stage:
    def __init__(self, request, out, threads):
        self.request = request
        self.out = Path(out).resolve()
        self.threads = threads
        self.inputs = set()
        self.operation = request["operation"]
        if self.operation not in OPERATIONS or threads < 1:
            raise ValueError("Unsupported operation or nonpositive thread count")
        for field in ENVELOPE:
            if not request.get(field):
                raise ValueError(f"Missing request envelope field: {field}")
        safe_id(request["sample"])
        safe_id(request["version"])
        if request["sex"] not in ("male", "female"):
            raise ValueError("Sex must be explicitly male or female")
        self.reference = self.file(request["reference"])
        self.manifest = self.file(request["reference_manifest"])
        self.file(str(self.reference) + ".fai")
        self.manifest_hash = digest(self.manifest)
        if request.get("reference_manifest_sha256", self.manifest_hash) != self.manifest_hash:
            raise ValueError("Reference manifest checksum differs from request")
        m = read_json(self.manifest)
        if m.get("species") != request["species"]:
            raise ValueError("Request species differs from native manifest")
        for key in ("nuclear_contigs", "autosomes", "x_contig", "y_contig", "mt_contig", "lengths"):
            if key not in m:
                raise ValueError(f"Native reference manifest lacks {key}")
        self.native = m
        self.native_order = [c for c in m["nuclear_contigs"]
                             if not (request["sex"] == "female" and c == m["y_contig"])]
        if len(self.native_order) != len(set(self.native_order)):
            raise ValueError("Duplicate native nuclear contigs")
        self.omitted = request.get("omitted_contigs", {})
        if (not isinstance(self.omitted, dict) or set(self.omitted)-set(self.native_order)
                or any(not isinstance(v, str) or not v.strip() for v in self.omitted.values())):
            raise ValueError("Omitted contigs require native contig keys and explicit nonempty reasons")
        self.order = [c for c in self.native_order if c not in self.omitted]
        if not self.order:
            raise ValueError("No native nuclear contigs remain in the declared scope")
        self.contig = request.get("contig")
        if self.contig is not None:
            safe_id(self.contig)
            if self.contig not in self.order:
                raise ValueError("Contig is outside the donor's native nuclear scope")
        self.products = self.out / "products"
        self.work = self.out / "work"
        self.checkpoints = self.out / "checkpoints"
        self.binding = None

    def file(self, path, indexed=False, bam=False):
        p = Path(path)
        if not p.is_absolute():
            raise ValueError(f"Input paths must be absolute: {p}")
        p = p.resolve()
        stamp(p)
        self.inputs.add(p)
        if indexed:
            self.inputs.add(index_of(p, bam))
        return p

    def artifact(self, path, contig=None):
        p = self.file(path)
        data = read_json(p)
        if data.get("status") not in ("complete", "ready", "completed"):
            raise ValueError(f"Upstream artifact is not complete: {p}")
        for field in ("sample", "version", "reference"):
            if data.get(field) != self.request[field]:
                raise ValueError(f"Upstream artifact {field} mismatch: {p}")
        for field in ("species", "sex", "reference_manifest"):
            if field in data and data[field] != self.request[field]:
                raise ValueError(f"Upstream artifact {field} mismatch: {p}")
        if contig is not None and data.get("contig") != contig:
            raise ValueError(f"Upstream chromosome mismatch: {p}")
        if data.get("schema") == "production_native_artifact_v1":
            check_stamps(data["files"])
            if (data.get("operation") in ("call", "read_phase", "compose", "gather")
                    and data.get("omitted_contigs", {}) != self.omitted):
                raise ValueError(f"Upstream declared nuclear scope differs: {p}")
        if not isinstance(data.get("outputs"), dict):
            raise ValueError(f"Upstream artifact has no outputs map: {p}")
        return data

    def output_input(self, data, key, indexed=False, bam=False):
        if not data["outputs"].get(key):
            raise ValueError(f"Upstream output {key} is missing")
        return self.file(data["outputs"][key], indexed=indexed, bam=bam)

    def bam(self):
        r = self.request
        if r.get("aggregate_artifact"):
            return self.output_input(self.artifact(r["aggregate_artifact"]), "bam", True, True)
        return self.file(r["bam"], indexed=True, bam=True)

    def calls(self):
        r = self.request
        if r.get("call_artifact"):
            a = self.artifact(r["call_artifact"], self.contig)
            return self.output_input(a, "vcf", True), self.output_input(a, "gvcf", True)
        return self.file(r["vcf"], True), self.file(r["gvcf"], True)

    def helper(self, name):
        p = HELPERS / name
        if not p.is_file():
            raise ValueError(f"Missing packaged helper: {p}")
        return p

    def run(self, name, args, label):
        argv = [sys.executable, str(self.helper(name)), *map(str, args)]
        atomic_json(self.work / f"{label}.command.json", argv)
        print("RUN " + label, flush=True)
        with (self.work / f"{label}.log").open("a") as log:
            subprocess.run(argv, stdout=log, stderr=subprocess.STDOUT, check=True)

    def caller_args(self):
        r = self.request
        args = ["--reference", self.reference, "--reference-manifest", self.manifest,
                "--sample", r["sample"], "--sex", r["sex"], "--threads", self.threads]
        return args

    def phase_spec(self):
        raw = self.request.get("spec")
        if isinstance(raw, str):
            spec = read_json(self.file(raw))
        elif isinstance(raw, dict):
            spec = raw
        else:
            raise ValueError("Composition/gather requires one shared spec path or JSON object")
        for field in ENVELOPE:
            if spec.get(field) != self.request[field]:
                raise ValueError(f"Phase spec envelope differs: {field}")
        if spec.get("reference_manifest_sha256") != self.manifest_hash:
            raise ValueError("Phase specification reference identity differs")
        if spec.get("omitted_contigs", {}) != self.omitted:
            raise ValueError("Shared phase specification and request omissions differ")
        # All complete sources are bound. For a per-contig source, only its selected
        # shard is opened by the composer; the full declaration remains in the spec.
        for source in [*spec.get("sources", {}).values(), *spec.get("optional", [])]:
            if source is None:
                continue
            if "complete" in source:
                self.file(source["complete"], True)
            elif "shards" in source:
                selected = source["shards"] if self.contig is None else {
                    self.contig: source["shards"].get(self.contig)}
                for path in selected.values():
                    if path is None:
                        raise ValueError("Declared phase source lacks a selected shard")
                    self.file(path)
                    idx = next((Path(str(path)+suffix) for suffix in (".csi", ".tbi")
                                if Path(str(path)+suffix).is_file()), None)
                    if idx:
                        self.file(idx)
        return spec

    def stage_checkpoint(self, name, action: Callable, output_paths: Callable):
        receipt = self.checkpoints / f"{name}.json"
        if receipt.exists():
            old = read_json(receipt)
            if old["binding"] != self.binding:
                raise ValueError(f"Caller checkpoint binding changed: {name}")
            check_stamps(old["files"])
            print("REUSE " + name, flush=True)
            return
        action()
        files = [stamp(p) for p in output_paths()]
        if not files or any(f["bytes"] == 0 for f in files):
            raise ValueError(f"Caller stage produced missing/empty primary outputs: {name}")
        atomic_json(receipt, {"binding": self.binding, "files": files})

    def prepare(self):
        r = self.request
        op = self.operation
        if op in ("call", "read_phase", "compose") and self.contig is None:
            raise ValueError(f"{op} requires a native contig")
        if op == "aggregate":
            if r.get("batch_artifact"):
                owner = self.artifact(r["batch_artifact"])
                batch = read_json(self.output_input(owner, "batch"))
            elif isinstance(r.get("batch"), str):
                batch = read_json(self.file(r["batch"]))
            else:
                batch = r["batch"]
            for field in ("sample", "version", "reference"):
                if batch.get(field) != r[field]:
                    raise ValueError(f"Aggregate batch {field} mismatch")
            if batch.get("assay") not in ("WGS", "FamilyWGS"):
                raise ValueError("Only one donor's WGS or FamilyWGS batch may be aggregated; contact evidence stays separate")
            for unit in batch["units"]:
                self.file(unit["bam"], indexed=True, bam=True)
            def execute():
                path = self.work / "batch.json"
                atomic_json(path, batch)
                self.run("core/aggregate.py", [path, self.products, "--threads", self.threads], "aggregate")
                bam = self.products / batch["sample"] / batch["version"] / "donor.bam"
                return {"bam": bam, "bam_index": index_of(bam, True),
                        "aggregation_json": bam.parent / "aggregation.json"}
            return execute
        if op == "call":
            bam = self.bam()
            prefix = self.work / f"{r['sample']}.{self.contig}"
            args = ["nuclear", *self.caller_args(), "--chrom", self.contig,
                    "--bam", bam, "--output-prefix", prefix]
            if r.get("deepvariant_root"):
                args += ["--deepvariant-root", r["deepvariant_root"]]
            examples = Path(str(prefix)+".examples")
            inference = Path(str(prefix)+".inference.tfrecord.gz")
            vcf, gvcf = Path(str(prefix)+".normalized.vcf.gz"), Path(str(prefix)+".g.vcf.gz")
            raw = Path(str(prefix)+".raw.vcf.gz")
            calling = Path(str(prefix)+".calling.json")
            def execute():
                def example_files():
                    return sorted(p for p in examples.rglob("*") if p.is_file() and
                                  (".tfrecord" in p.name or p.name.endswith("example_info.json")))
                self.stage_checkpoint("examples", lambda: self.run("cohort_call_variants.py",
                    [*args, "--stage", "examples"], "examples"), example_files)
                self.stage_checkpoint("inference", lambda: self.run("cohort_call_variants.py",
                    [*args, "--stage", "inference", "--examples-dir", examples], "inference"), lambda: [inference])
                self.stage_checkpoint("postprocess", lambda: self.run("cohort_call_variants.py",
                    [*args, "--stage", "postprocess", "--examples-dir", examples,
                     "--inference-file", inference], "postprocess"),
                    lambda: [vcf, index_of(vcf), gvcf, index_of(gvcf), raw, index_of(raw), calling])
                return {"vcf": vcf, "vcf_index": index_of(vcf), "gvcf": gvcf,
                        "gvcf_index": index_of(gvcf), "raw_vcf": raw,
                        "raw_vcf_index": index_of(raw), "calling_json": calling}
            return execute
        if op == "evidence":
            bam = self.bam()
            def execute():
                self.run("cohort_phase_variants.py", ["evidence", "--bam", bam,
                    "--sample", r["sample"], "--threads", self.threads,
                    "--outdir", self.products], "evidence")
                selected, excluded = self.products/"evidence.bam", self.products/"excluded.bam"
                return {"evidence_bam": selected, "evidence_bam_index": index_of(selected, True),
                        "excluded_bam": excluded, "excluded_bam_index": index_of(excluded, True),
                        "evidence_json": self.products/"evidence.json"}
            return execute
        if op == "read_phase":
            vcf, gvcf = self.calls()
            if r.get("evidence_artifact"):
                evidence = self.output_input(self.artifact(r["evidence_artifact"]), "evidence_bam", True, True)
            else:
                evidence = self.file(r["evidence_bam"], True, True)
            def execute():
                self.run("cohort_phase_variants.py", ["--vcf", vcf, "--gvcf", gvcf,
                    "--bam", evidence, "--reference", self.reference, "--reference-manifest", self.manifest,
                    "--sample", r["sample"], "--sex", r["sex"], "--contig", self.contig,
                    "--read-only", "--threads", self.threads, "--outdir", self.products], "read_phase")
                prefix = self.products/f"{r['sample']}.{self.contig}"
                result = {"reads": Path(str(prefix)+".reads.vcf.gz"),
                          "population": Path(str(prefix)+".population.vcf.gz"),
                          "legacy_composite": Path(str(prefix)+".phased.vcf.gz"),
                          "phase_metrics": Path(str(prefix)+".phase_metrics.json")}
                for key in ("reads", "population", "legacy_composite"):
                    result[key+"_index"] = index_of(result[key])
                return result
            return execute
        if op == "compose":
            spec = self.phase_spec()
            def execute():
                path = self.work/"phase_spec.json"
                atomic_json(path, spec)
                unit = self.products/"unit"
                args = ["--spec", path, "--contig", self.contig, "--out", unit]
                if r.get("interval") is not None:
                    args += ["--interval", *r["interval"]]
                self.run("cohort_compose_phase.py", args, "compose")
                return {"unit_dir": unit, "vcf": unit/"candidate.vcf.gz", "csi": unit/"candidate.vcf.gz.csi",
                        "metrics": unit/"metrics.json", "receipt": unit/"receipt.json",
                        "source_matches": unit/"source_matches.jsonl.gz",
                        "block_decisions": unit/"block_decisions.tsv.gz"}
            return execute
        return self.prepare_gather()

    def prepare_gather(self):
        r = self.request
        kind = r.get("kind")
        if kind == "calls":
            mapping = r["call_artifacts"]
            if set(mapping) != set(self.order):
                raise ValueError("Call gather needs every selected native nuclear contig exactly once")
            calls = [self.artifact(mapping[c], c) for c in self.order]
            vcfs = [self.output_input(a, "vcf", True) for a in calls]
            gvcfs = [self.output_input(a, "gvcf", True) for a in calls]
            def execute():
                prefix = self.products/f"{r['sample']}.nuclear"
                omission_args = []
                if self.omitted:
                    omission_file = self.work/"omitted_contigs.json"
                    atomic_json(omission_file, self.omitted)
                    omission_args = ["--omitted-contigs", omission_file]
                self.run("cohort_call_variants.py", ["gather", *self.caller_args(),
                    "--vcfs", *vcfs, "--gvcfs", *gvcfs, "--chromosomes", *self.order,
                    "--output-prefix", prefix, *omission_args], "gather_calls")
                vcf, gv = Path(str(prefix)+".normalized.vcf.gz"), Path(str(prefix)+".g.vcf.gz")
                return {"vcf": vcf, "vcf_index": index_of(vcf), "gvcf": gv,
                        "gvcf_index": index_of(gv), "calling_json": Path(str(prefix)+".calling.json")}
            return execute
        if kind == "reads":
            calls = self.artifact(r["call_artifact"])
            master = self.output_input(calls, "vcf", True)
            mapping = r["read_phase_artifacts"]
            required = set(self.order)-{self.native["y_contig"]}
            if set(mapping)-set(self.order) or set(mapping)-{self.native["y_contig"]} != required:
                raise ValueError("Read gather requires every non-Y native nuclear contig")
            parts = [self.artifact(mapping[c], c) for c in self.order if c in mapping]
            by_role = {role: [self.output_input(a, role, role != "phase_metrics") for a in parts]
                       for role in ("reads", "population", "legacy_composite", "phase_metrics")}
            def execute():
                omission_args = []
                if self.omitted:
                    omission_file = self.work/"omitted_contigs.json"
                    atomic_json(omission_file, self.omitted)
                    omission_args = ["--omitted-contigs", omission_file]
                self.run("cohort_phase_variants.py", ["gather", "--master", master,
                    "--reference-manifest", self.manifest, "--sample", r["sample"], "--sex", r["sex"],
                    "--phased", *by_role["legacy_composite"], "--population", *by_role["population"],
                    "--reads", *by_role["reads"], "--metrics", *by_role["phase_metrics"],
                    "--threads", self.threads, "--outdir", self.products, *omission_args], "gather_reads")
                result = {"reads": self.products/f"{r['sample']}.reads.vcf.gz",
                          "population": self.products/f"{r['sample']}.population.vcf.gz",
                          "legacy_composite": self.products/f"{r['sample']}.phased.vcf.gz",
                          "phase_summary": self.products/f"{r['sample']}.phase_summary.json"}
                for key in ("reads", "population", "legacy_composite"):
                    result[key+"_index"] = index_of(result[key])
                return result
            return execute
        if kind == "phase":
            spec = self.phase_spec()
            units = {}
            mapping = r["compose_artifacts"]
            omitted = r.get("omitted", self.omitted)
            if omitted != self.omitted:
                raise ValueError("Final gather omissions must match the shared request/spec scope")
            if set(mapping)&set(omitted) or set(mapping)|set(omitted) != set(self.native_order):
                raise ValueError("Final gather must account for every native nuclear contig")
            for chrom in self.order:
                if chrom not in mapping:
                    continue
                a = self.artifact(mapping[chrom], chrom)
                unit = Path(a["outputs"]["unit_dir"]).resolve()
                for name in ("receipt.json", "metrics.json", "candidate.vcf.gz", "candidate.vcf.gz.csi",
                             "source_matches.jsonl.gz", "block_decisions.tsv.gz"):
                    self.file(unit/name)
                units[chrom] = str(unit)
            def execute():
                sp, um = self.work/"phase_spec.json", self.work/"units.json"
                atomic_json(sp, spec)
                atomic_json(um, {"units": units, "omitted": omitted})
                target = self.products/"nuclear"
                self.run("cohort_gather_native_phase.py", ["--spec", sp, "--units", um,
                    "--out", target], "gather_phase")
                return {"unit_dir": target, "vcf": target/"candidate.vcf.gz", "csi": target/"candidate.vcf.gz.csi",
                        "summary": target/"summary.json", "receipt": target/"receipt.json"}
            return execute
        raise ValueError("Gather kind must be calls, reads, or phase")

    def execute(self):
        action = self.prepare()
        inputs = [stamp(p) for p in sorted(self.inputs)]
        source_files = [Path(__file__).resolve(), *sorted(HELPERS.rglob("*.py"))]
        if len(source_files) == 1:
            raise ValueError("Packaged native helpers are missing")
        code = {str(p.relative_to(HERE)): digest(p) for p in source_files}
        self.binding = {"request": self.request, "threads": self.threads, "inputs": inputs, "code": code}
        published = self.out/"artifact.json"
        if published.exists():
            saved = read_json(published)
            if saved.get("binding") != self.binding or saved.get("status") != "complete":
                raise ValueError("Published stage has a different input/code binding; use a new destination/version")
            check_stamps(saved["files"])
            print(str(published), flush=True)
            return published
        pending = self.out/"binding.json"
        if pending.exists() and read_json(pending) != self.binding:
            raise ValueError("Interrupted stage binding changed; use a new destination/version")
        atomic_json(pending, self.binding)
        for directory in (self.products, self.work, self.checkpoints):
            directory.mkdir(parents=True, exist_ok=True)
        outputs = {k: str(Path(v).resolve()) for k, v in action().items()}
        files = [stamp(p) for p in sorted(set(outputs.values())) if Path(p).is_file()]
        if not files or any(f["bytes"] == 0 for f in files):
            raise ValueError("Stage produced missing/empty output files")
        for key, path in outputs.items():
            if not Path(path).exists():
                raise ValueError(f"Declared output is missing: {key}: {path}")
        check_stamps(inputs)
        artifact = {"schema": "production_native_artifact_v1", "status": "complete",
                    "operation": self.operation, **{k:self.request[k] for k in ENVELOPE},
                    "reference_manifest_sha256": self.manifest_hash,
                    "selected_contigs": self.order, "omitted_contigs": self.omitted,
                    "outputs": outputs, "files": files, "binding": self.binding}
        for key in ("contig", "kind", "interval"):
            if key in self.request:
                artifact[key] = self.request[key]
        atomic_json(published, artifact)
        print(str(published), flush=True)
        return published


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--request", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--threads", type=int, default=1)
    args = parser.parse_args(argv)
    request = read_json(args.request)
    args.out.mkdir(parents=True, exist_ok=True)
    with (args.out/".production.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        Stage(request, args.out, args.threads).execute()
    return 0


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except (ValueError, OSError, KeyError, subprocess.CalledProcessError) as error:
        print(f"ERROR: {error}", file=sys.stderr)
        raise SystemExit(1)
