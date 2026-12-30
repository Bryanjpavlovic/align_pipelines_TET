#!/usr/bin/env python3
"""Report observed production artifacts; never turn planned work into completion.

Run on the filesystem that contains the outputs. This reads only manifests,
controller state, artifact envelopes, file metadata, and declared small JSON
metrics. It does not scan alignments or estimate depth from input yield.
"""
from __future__ import annotations

import argparse
from collections import Counter
import csv
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path

COMPLETE = {"complete", "completed", "ready", "succeeded", "success", "done", "reused"}
ENVELOPE = ("sample", "version", "reference")


def load(value, base):
    if isinstance(value, dict):
        return value, None
    if not isinstance(value, str) or not value:
        raise ValueError("Expected a JSON object or file path")
    path = Path(value)
    if not path.is_absolute():
        path = base / path
    return json.loads(path.read_text()), str(path.resolve())


def output_paths(artifact):
    outputs = dict(artifact.get("outputs") or {})
    if artifact.get("schema") == "production_aux_v1":
        for key in ("vcf", "index", "metrics"):
            if artifact.get(key):
                outputs[key] = artifact[key]
    return outputs


def bonobo_command_binding(task, artifact):
    """The reference preparation is launched by a direct, pinned config command."""
    command = task.get("command")
    bound = artifact.get("binding", {})
    request = artifact.get("request", {})
    if not isinstance(command, list) or len(command) < 2:
        return False
    def argument(flag):
        at = command.index(flag)
        return command[at + 1]
    try:
        config = Path(argument("--config")).resolve()
        output = Path(argument("--output-dir")).resolve()
        script = Path(command[1]).resolve()
        sha = lambda p: hashlib.sha256(p.read_bytes()).hexdigest()
        return (request.get("schema") == "production_bonobo_reference_request_v1"
            and request.get("operation") == "prepare_bonobo_reference"
            and Path(request["config"]).resolve() == config
            and Path(request["output_dir"]).resolve() == output
            and bound.get("request") == request
            and bound.get("config_sha256") == sha(config)
            and bound.get("code_sha256") == sha(script))
    except (OSError, ValueError, IndexError, KeyError, TypeError):
        return False


def inspect_task(task_id, task, base):
    row = {"id": task_id, "controller_state": task.get("state", "unknown"),
           "job_id": task.get("job_id"), "request": task.get("request"),
           "artifact": task.get("artifact"), "issues": [], "outputs": {}}
    try:
        request, request_path = load(task.get("request"), base)
        row.update(sample=request.get("sample"), version=request.get("version"),
                   species=request.get("species"),
                   reference=request.get("reference"), operation=request.get("operation", task.get("engine")),
                   kind=request.get("kind"), contig=request.get("contig", request.get("chrom")),
                   request_path=request_path)
    except (OSError, ValueError, TypeError) as exc:
        row.update(effective_status="invalid_request", sample=None)
        row["issues"].append(str(exc))
        return row, None, None
    # A queued/running task cannot be completed by an old artifact at its path.
    if str(row["controller_state"]).lower() not in COMPLETE | {"held"}:
        row["effective_status"] = str(row["controller_state"]).lower()
        if task.get("reason") or task.get("error"):
            row["issues"].append(str(task.get("reason") or task["error"]))
        return row, request, None
    try:
        artifact, artifact_path = load(task.get("artifact"), base)
        row["artifact_path"] = artifact_path
    except (OSError, ValueError, TypeError) as exc:
        row["effective_status"] = "artifact_unavailable"
        row["issues"].append(str(exc))
        return row, request, None
    for field in ENVELOPE:
        if request.get(field) is not None and artifact.get(field) != request[field]:
            row["issues"].append(f"Artifact {field} differs from current request")
    for field in ("species", "sex", "reference_manifest", "reference_manifest_sha256"):
        if field in request and field in artifact and artifact[field] != request[field]:
            row["issues"].append(f"Artifact {field} differs from current request")
    for field, fallback in (("operation", None), ("kind", "role"), ("contig", "chrom")):
        expected = request.get(field, request.get("chrom") if field == "contig" else None)
        actual = artifact.get(field, artifact.get(fallback) if fallback else None)
        if expected is not None and actual is not None and str(expected).lower() != str(actual).lower():
            row["issues"].append(f"Artifact {field} differs from current request")
    bound = artifact.get("binding", {}).get("request", artifact.get("request"))
    if artifact.get("schema") == "production_bonobo_reference_artifact_v1" and not request:
        changed = not bonobo_command_binding(task, artifact)
        row.update(operation=artifact.get("operation"), species=artifact.get("species"))
    elif artifact.get("schema") == "production_aux_v1" and isinstance(bound, dict):
        # The auxiliary runner adds a resolved contig length and uppercases kind.
        changed = any(bound.get(k) != v and not (k == "kind" and
            str(bound.get(k)).upper() == str(v).upper()) for k, v in request.items())
    else:
        changed = bound is not None and bound != request
    if changed:
        row["issues"].append("Artifact request binding differs from current request")
    if row["issues"]:
        row["effective_status"] = "artifact_mismatch"
        return row, request, artifact
    if not request.get("operation") and artifact.get("operation"):
        row["operation"] = artifact["operation"]
    held = str(row["controller_state"]).lower() == "held" or artifact.get("state") == "held" or artifact.get("population_status") in ("held", "unavailable", "no_shared_phase")
    if held:
        row.update(effective_status="held", auxiliary_role=artifact.get("role", "POPULATION"),
                   hold_reason=artifact.get("held_reason") or artifact.get("reason") or artifact.get("population_status") or task.get("reason") or task.get("error") or "Controller marked this task held")
        return row, request, artifact
    if str(artifact.get("status", artifact.get("state", "unknown"))).lower() not in COMPLETE:
        row["effective_status"] = "artifact_incomplete"
        row["issues"].append("Artifact does not declare completion")
        return row, request, artifact
    outputs = output_paths(artifact)
    if not outputs:
        row["issues"].append("Artifact has no declared outputs")
    for key, value in outputs.items():
        if not isinstance(value, str) or not Path(value).is_absolute() or not Path(value).exists():
            row["issues"].append(f"Missing or nonabsolute output {key}: {value}")
        elif Path(value).is_file() and Path(value).stat().st_size == 0:
            row["issues"].append(f"Empty output {key}: {value}")
    for stamp in artifact.get("files", []):
        if not isinstance(stamp, dict) or not isinstance(stamp.get("path"), str):
            row["issues"].append("Malformed artifact file stamp")
            continue
        path = Path(stamp["path"])
        if not path.is_file():
            row["issues"].append(f"Stamped file missing: {path}")
            continue
        stat = path.stat()
        current = {"bytes": stat.st_size, "mtime_ns": stat.st_mtime_ns, "inode": stat.st_ino}
        if any(stamp[k] != v for k, v in current.items() if k in stamp):
            row["issues"].append(f"Stamped file changed: {path}")
    row["effective_status"] = "invalid_outputs" if row["issues"] else "complete"
    if not row["issues"]:
        row["outputs"] = outputs
        row["omitted_contigs"] = artifact.get("omitted_contigs", request.get("omitted_contigs", {}))
        row["selected_contigs"] = artifact.get("selected_contigs")
    return row, request, artifact


def measured_depth(row, request, artifact, base, accepted_aggregates):
    measurements, issues = [], []
    if row["effective_status"] != "complete":
        return measurements, issues
    for key, path in row["outputs"].items():
        if key not in ("coverage_json", "qc", "qc_json", "coverage") or not path.endswith(".json"):
            continue
        try:
            if Path(path).stat().st_size > 20_000_000:
                raise ValueError("Metric JSON exceeds report's 20 MB safety limit")
            metric = json.loads(Path(path).read_text())
            cov = metric.get("coverage", metric)
            if metric.get("sample") != request.get("sample"):
                raise ValueError("Coverage sample does not match task")
            if metric.get("version", request.get("version")) != request.get("version"):
                raise ValueError("Coverage version does not match task")
            if metric.get("execution_status", "complete") != "complete" or cov.get("status") != "measured":
                raise ValueError("Coverage was not completed/measured")
            flags = int(cov.get("excluded_sam_flags", 0))
            if flags & 3844 != 3844 or int(cov.get("minimum_mapping_quality", -1)) < 20 or not cov.get("overlapping_mates_counted_once"):
                raise ValueError("Coverage lacks the accepted MAPQ20/primary/nonduplicate/overlap-corrected filters")
            aggregate = request.get("aggregate_artifact")
            if not isinstance(aggregate, str):
                raise ValueError("Coverage lacks the duplicate-marked aggregate artifact binding")
            aggregate_path = str((Path(aggregate) if Path(aggregate).is_absolute() else base / aggregate).resolve())
            if aggregate_path not in accepted_aggregates:
                raise ValueError("Coverage aggregate is not a validated completed task in this state")
            owner = accepted_aggregates[aggregate_path]
            if any(owner.get(f) != request.get(f) for f in ENVELOPE):
                raise ValueError("Coverage aggregate sample/version/reference mismatch")
            if metric.get("bam") and metric["bam"] != owner["outputs"].get("bam"):
                raise ValueError("Coverage BAM differs from the validated donor aggregate")
            measurements.append({"task_id": row["id"], "artifact": row.get("artifact_path"),
                "metric_file": path, "aggregate_artifact": aggregate_path,
                "scope": metric.get("scope"), "note": metric.get("note"), "coverage": cov})
        except (OSError, ValueError, TypeError, KeyError) as exc:
            issues.append({"task_id": row["id"], "metric_file": path, "reason": str(exc)})
    return measurements, issues


def stage_status(tasks, final_operation, final_kind=None):
    candidates = [r for r in tasks if r.get("operation") == final_operation and
                  (final_kind is None or r.get("kind") == final_kind)]
    if any(r["effective_status"] == "complete" for r in candidates):
        return "complete_declared_scope"
    if not tasks:
        return "not_started"
    return "incomplete"


def report(manifest, state, base):
    inspected = [inspect_task(str(k), v, base) for k, v in state.get("tasks", {}).items()]
    details = [x[0] for x in inspected]
    accepted_aggregates = {r["artifact_path"]: r for r, _, _ in inspected
        if r["effective_status"] == "complete" and r.get("operation") == "aggregate" and r.get("artifact_path")}
    donors = {}
    for sample_id, source in manifest["samples"].items():
        tasks = [r for r in details if r.get("sample") == sample_id]
        source_holds = [{"unit": r.get("unit"), "role": r.get("role"), "reason": r.get("hold_reason")}
            for r in source.get("mapped_wgs", []) + source.get("hic", []) if r.get("inclusion_status") == "hold"]
        optional = [{"task_id": r["id"], "role": r.get("auxiliary_role", r.get("kind", r.get("operation"))),
                     "contig": r.get("contig"), "reason": r.get("hold_reason") or "; ".join(r["issues"])}
                    for r in tasks if r["effective_status"] == "held"]
        result = {"sample_id": sample_id, "role": source.get("role"), "species": source.get("species"),
            "sex": source.get("sex"), "reference": source.get("reference"),
            "reference_status_basis": "reference is the initial source-manifest declaration; runtime_reference reports current reference qualification/indexing.",
            "source_counts": {"project_libraries": len(source.get("project_libraries", [])),
                "project_pairs": sum(len(x.get("lanes", [])) for x in source.get("project_libraries", [])),
                "mapped_wgs": len(source.get("mapped_wgs", [])), "hic": len(source.get("hic", []))},
            "source_holds": source_holds, "auxiliary_holds": optional,
            "task_counts": dict(Counter(r["effective_status"] for r in tasks)),
            "diagnostics": [{"task_id": r["id"], "operation": r.get("operation"),
                "artifact": r.get("artifact_path"), "outputs": r["outputs"]}
                for r in tasks if r.get("operation") == "f1_qc" and r["effective_status"] == "complete"],
            "usable_depth": {"status": "not_measured", "measurements": [], "unqualified_metrics": []}}
        reference_species = "bonobo" if source.get("species") == "chinobo" else source.get("species")
        reference_tasks = [r for r in details if r.get("operation") == "reference" and r.get("species") == reference_species]
        result["runtime_reference"] = {"species": reference_species,
            "status": "complete" if any(r["effective_status"] == "complete" for r in reference_tasks) else "not_completed",
            "tasks": [{k: r.get(k) for k in ("id", "effective_status", "artifact_path", "outputs", "issues")} for r in reference_tasks]}
        categories = {"mapping": ({"map", "prepare_batch", "aggregate"}, "aggregate", None),
                      "calling": ({"call", "gather"}, "gather", "calls"),
                      "phasing": ({"evidence", "read_phase", "compose", "gather"}, "gather", "phase")}
        for category, (operations, final_op, final_kind) in categories.items():
            selected = [r for r in tasks if r.get("operation") in operations and
                (r.get("operation") != "gather" or r.get("kind") in
                 (("calls",) if category == "calling" else ("reads", "phase")))]
            final_tasks = [r for r in selected if r["id"].startswith("phase_final_")] if category == "phasing" else selected
            final_status = stage_status(final_tasks, final_op, final_kind)
            if category == "phasing" and selected and not final_tasks:
                final_status = "incomplete"
            result[category] = {"status": final_status,
                "completed_outputs": [{k: r.get(k) for k in ("id", "version", "operation", "kind", "contig",
                    "artifact_path", "outputs", "selected_contigs", "omitted_contigs")}
                    for r in selected if r["effective_status"] == "complete"]}
            if category == "phasing":
                core = [r for r in selected if r["id"].startswith("phase_core_")]
                result[category]["core_status"] = stage_status(core, "gather", "phase")
                result[category]["status_policy"] = "Final phase completion requires phase_final_<sample>; phase_core_<sample> remains a separate intermediate."
        for row, request, artifact in inspected:
            if row.get("sample") == sample_id and request is not None:
                found, rejected = measured_depth(row, request, artifact, base, accepted_aggregates)
                result["usable_depth"]["measurements"].extend(found)
                result["usable_depth"]["unqualified_metrics"].extend(rejected)
        if result["usable_depth"]["measurements"]:
            result["usable_depth"]["status"] = "measured"
        donors[sample_id] = result
    return {"schema": "production_cohort_report_v1", "generated_utc": datetime.now(timezone.utc).isoformat(),
        "scope": "Observed controller tasks and validated artifact envelopes/files; completion means declared reference scope only.",
        "depth_policy": "Measured duplicate-excluded donor aggregate depth only; input yields, Hi-C and relatives are not added to target depth.",
        "task_counts": dict(Counter(r["effective_status"] for r in details)),
        "samples": donors, "task_details": details,
        "reference_tasks": [r for r in details if r.get("operation") in ("reference", "prepare_bonobo_reference")],
        "unassigned_task_ids": [r["id"] for r in details if r.get("sample") not in donors],
        "unassigned_inventory": manifest.get("unassigned_inventory", []),
        "held_external_source_units": manifest.get("held_external_source_units", {})}


def write_outputs(result, out):
    out.mkdir(parents=True, exist_ok=True)
    (out / "production_report.json").write_text(json.dumps(result, indent=2) + "\n")
    fields = ["sample", "role", "species", "mapping", "calling", "phasing", "usable_depth", "autosomal_mean_depth",
              "source_holds", "auxiliary_holds", "task_counts"]
    rows = []
    for sample, r in result["samples"].items():
        means = [str(row["mean_depth"]) for m in r["usable_depth"]["measurements"]
                 for row in m["coverage"].get("rows", []) if row.get("region") == "AUTOSOMES"]
        rows.append(dict(sample=sample, role=r["role"], species=r["species"], mapping=r["mapping"]["status"],
            calling=r["calling"]["status"], phasing=r["phasing"]["status"], usable_depth=r["usable_depth"]["status"],
            autosomal_mean_depth=";".join(means), source_holds=len(r["source_holds"]), auxiliary_holds=len(r["auxiliary_holds"]),
            task_counts=json.dumps(r["task_counts"], sort_keys=True)))
    with (out / "production_report.tsv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields, delimiter="\t")
        writer.writeheader(); writer.writerows(rows)
    lines = ["# Production cohort status", "", result["scope"], "", "Task states: `" + json.dumps(result["task_counts"], sort_keys=True) + "`.", "",
        "| Sample | Role | Mapping | Calls | Phase | Autosomal depth | Source/aux holds |",
        "|---|---|---|---|---|---|---|"]
    for r in rows:
        values = [r["sample"], r["role"], r["mapping"], r["calling"], r["phasing"],
                  r["autosomal_mean_depth"] or r["usable_depth"], f'{r["source_holds"]}/{r["auxiliary_holds"]}']
        lines.append("| " + " | ".join(str(v).replace("|", "\\|") for v in values) + " |")
    lines += ["", "Exact output paths, reference omissions, task errors, held-source reasons and raw measured coverage provenance are in production_report.json.", "",
              "No depth value is estimated from source file sizes or sequencing yield. Completed chromosome shards do not establish completed donor call/phase gathers.", ""]
    (out / "production_report.md").write_text("\n".join(lines))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", type=Path, required=True)
    parser.add_argument("--state", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    manifest = json.loads(args.manifest.read_text())
    state = json.loads(args.state.read_text())
    if not isinstance(state.get("tasks", {}), dict):
        raise ValueError("Controller state.tasks must be a dictionary")
    result = report(manifest, state, args.state.resolve().parent)
    result["inputs"] = {"manifest": str(args.manifest.resolve()), "state": str(args.state.resolve())}
    write_outputs(result, args.out)
    print(json.dumps({"samples": len(result["samples"]), "task_counts": result["task_counts"], "out": str(args.out.resolve())}))


if __name__ == "__main__":
    main()
