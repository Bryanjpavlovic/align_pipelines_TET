"""Prepare interrupted native jobs for the original, checkpoint-aware worker."""
import fcntl
import hashlib
import os
from pathlib import Path
import stat
import tempfile
from types import ModuleType


NATIVE_SHA256 = "a70b917e2f982cbfb56b638cc4ae4f05cb8572e67988b8df159b767878a49bb3"


def _producer(release):
    path = Path(release).resolve(strict=True) / "code" / "production_native.py"
    source = path.read_bytes()
    if hashlib.sha256(source).hexdigest() != NATIVE_SHA256:
        raise ValueError(f"Unexpected native producer at {path}")
    module = ModuleType("frozen_native")
    module.__file__ = str(path)
    exec(compile(source, str(path), "exec"), module.__dict__)
    return module


def _kind(path):
    try:
        return path.lstat().st_mode
    except FileNotFoundError:
        return 0


def _verify_binding(p, stage):
    stage.prepare()  # Resolve inputs using the worker without executing its action.
    files = [Path(p.__file__), *sorted(p.HELPERS.rglob("*.py"))]
    expected = {
        "request": stage.request, "threads": stage.threads,
        "inputs": [p.stamp(path) for path in sorted(stage.inputs)],
        "code": {str(path.relative_to(p.HERE)): p.digest(path) for path in files},
    }
    if p.read_json(stage.out / "binding.json") != expected:
        raise ValueError("Live inputs, code, threads or request differ from the original worker binding")
    return expected


def _checkpoint(p, stage, name, binding):
    record = p.read_json(stage.checkpoints / (name + ".json"))
    files = record["files"]
    if record["binding"] != binding or not files or any(f["bytes"] <= 0 for f in files):
        raise ValueError(f"Unusable {name} checkpoint")
    p.check_stamps(files)
    paths = {Path(f["path"]) for f in files}
    if len(paths) != len(files):
        raise ValueError(f"Repeated files in the {name} checkpoint")
    return paths


def _probe_storage(work):
    # Exercise the failing filesystem in the job directory, using only our files.
    payload = os.urandom(32)
    with tempfile.TemporaryDirectory(prefix=".retry-probe-", dir=work) as tmp:
        src, dst = Path(tmp) / "write", Path(tmp) / "published"
        with src.open("xb") as stream:
            stream.write(payload)
            stream.flush()
            os.fsync(stream.fileno())
        src.rename(dst)
        if dst.read_bytes() != payload:
            raise OSError(f"Storage read-back failed in {work}")


def _expected_outputs(p, stage):
    base = f"{stage.request['sample']}.{stage.contig}"
    if stage.operation == "call":
        prefix = stage.work / base
        variant_suffixes = {"vcf": ".normalized.vcf.gz", "gvcf": ".g.vcf.gz", "raw_vcf": ".raw.vcf.gz"}
        outputs = {"calling_json": str(prefix) + ".calling.json"}
    else:
        prefix = stage.products / base
        variant_suffixes = {"reads": ".reads.vcf.gz", "population": ".population.vcf.gz",
                            "legacy_composite": ".phased.vcf.gz"}
        outputs = {"phase_metrics": str(prefix) + ".phase_metrics.json"}
    for name, suffix in variant_suffixes.items():
        path = Path(str(prefix) + suffix)
        outputs[name] = str(path)
        outputs[name + "_index"] = str(p.index_of(path))
    return outputs


def _call_paths(p, stage, binding):
    prefix = stage.work / f"{stage.request['sample']}.{stage.contig}"
    examples = Path(str(prefix) + ".examples")
    required = {
        examples / f"{stem}-{index:05d}-of-{stage.threads:05d}.gz"
        for index in range(stage.threads)
        for stem in ("make_examples.tfrecord", "gvcf.tfrecord")
    }
    saved = _checkpoint(p, stage, "examples", binding)
    if not required.issubset(saved) or any(not path.is_relative_to(examples) for path in saved):
        raise ValueError("Examples checkpoint does not cover the scheduled shard set")
    if _checkpoint(p, stage, "inference", binding) != {Path(str(prefix) + ".inference.tfrecord.gz")}:
        raise ValueError("Inference checkpoint does not bind the scheduled TFRecord")
    if _kind(stage.checkpoints / "postprocess.json"):
        saved = _checkpoint(p, stage, "postprocess", binding)
        if saved != {Path(path) for path in _expected_outputs(p, stage).values()}:
            raise ValueError("Postprocess checkpoint does not cover the scheduled products")
        return [], "Validated all three caller checkpoints; original worker can finish publication"

    # Each of these belongs only to the uncheckpointed stage. In particular the
    # examples directory, inference TFRecord, bindings and upstream logs stay put.
    candidates = []
    for suffix in (".raw.vcf.gz", ".g.vcf.gz", ".normalized.vcf.gz"):
        candidates.extend(Path(str(prefix) + suffix + ext) for ext in ("", ".tbi", ".csi"))
    candidates += [Path(str(prefix) + suffix) for suffix in (".calling.json", ".bcftools.stats.txt")]
    candidates.append(Path(str(prefix) + ".deepvariant_logs") / "postprocess.log")
    return candidates, "Validated examples and inference; original worker resumes at postprocess"


def _archive(out, candidates, job, apply):
    archive = out.parent / "native_retry_history" / job
    moves = []
    for path in candidates:
        mode = _kind(path)
        if not mode:
            continue
        if path.parent.resolve(strict=True) != path.parent:
            raise ValueError(f"Unexpected symlinked retry directory: {path.parent}")
        allowed = stat.S_ISDIR(mode) if path == out / "products" else stat.S_ISREG(mode)
        if not allowed:
            raise ValueError(f"Unexpected partial-output type: {path}")
        target = archive / path.relative_to(out)
        if target.parent.resolve(strict=False) != target.parent or _kind(target):
            raise ValueError(f"Retry archive destination is occupied or redirected: {target}")
        moves.append((path, target))
    if apply:
        for path, target in moves:
            target.parent.mkdir(parents=True, exist_ok=True)
            path.rename(target)
    if not moves:
        return ""
    verb = "Preserved" if apply else "Would preserve"
    return f". {verb} {len(moves)} partial output entries under {archive}"


def prepare_native_retry(task, release, threads, *, apply=True):
    """Call only for an owned failed attempt after terminal Slurm reconciliation.

    With apply=False the procedure only validates and reports. With apply=True
    it also tests storage for calls and archives unpublished data before retry.
    Reopening or submitting the task remains the caller's responsibility.
    """
    request = task["request"]
    if (task.get("state") != "failed" or task.get("engine") != "native" or task.get("command")
            or task.get("imported_from") or task.get("ownership_conflict")):
        raise ValueError("Expected an owned failed native worker")
    operation = request["operation"]
    if operation not in ("call", "read_phase"):
        raise ValueError("Only native call and read_phase workers support this preparation")
    prefix = "call" if operation == "call" else "read"
    task_id = f"{prefix}_{request['sample']}_{request['contig']}"
    job = str(task.get("job_id") or "")
    if task.get("id") != task_id or not job.isascii() or not job.isdigit():
        raise ValueError("Native worker identity or previous Slurm allocation is missing")
    artifact = Path(task["artifact"])
    if (not artifact.is_absolute() or artifact.name != "artifact.json"
            or artifact.parent.name != "outputs" or artifact.parent.parent.name != task_id
            or artifact.parent.resolve(strict=True) != artifact.parent):
        raise ValueError(f"Unexpected native output location for {task_id}")
    out = artifact.parent
    p = _producer(release)
    with (out / ".production.lock").open("rb") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        if p.read_json(out.parent / "request.json") != request:
            raise ValueError(f"On-disk native request differs from {task_id}")
        stage = p.Stage(request, out, threads)
        binding = _verify_binding(p, stage)
        if _kind(artifact):
            published = p.read_json(artifact)
            outputs = _expected_outputs(p, stage)
            if (published.get("status") != "complete" or published.get("binding") != binding
                    or published.get("schema") != "production_native_artifact_v1"
                    or any(published.get(key) != request[key] for key in (*p.ENVELOPE, "contig", "operation"))
                    or published.get("outputs") != outputs
                    or {f["path"] for f in published["files"]} != set(outputs.values())
                    or any(f["bytes"] <= 0 for f in published["files"])):
                raise ValueError("Existing native publication has incompatible metadata, products or binding")
            p.check_stamps(published["files"])
            return "Original native publication already exists and validates; left intact"
        for directory in [stage.work, stage.checkpoints]:
            if not stat.S_ISDIR(_kind(directory)):
                raise ValueError(f"Native task directory missing or redirected: {directory}")
        if operation == "call":
            candidates, message = _call_paths(p, stage, binding)
            if apply and candidates:
                _probe_storage(stage.work)
        else:
            if any(stage.checkpoints.iterdir()):
                raise ValueError("Unexpected read-phase checkpoint; existing files left intact")
            candidates = [stage.products]
            message = "Validated native inputs; restart the uncheckpointed read-phase worker"
        return message + _archive(out, candidates, job, apply)
