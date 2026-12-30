"""Read-only evidence from the four production arms. Stage files are never executed.

The receipt and optional-index checks are metadata screens. A publication candidate
requires the original engine's validation (including its scientific reuse checks).
"""
import json
import os
from pathlib import Path
import re
import stat


STAGES = ("examples", "inference", "postprocess")
ACTIVE = {"PENDING", "RUNNING", "CONFIGURING", "COMPLETING", "SUSPENDED", "RESIZING",
          "REQUEUED", "REQUEUE_FED", "REQUEUE_HOLD", "SIGNALING", "STAGE_OUT"}
SCHEDULER_FAILURE = {"FAILED", "OUT_OF_MEMORY", "TIMEOUT", "NODE_FAIL", "BOOT_FAIL",
                     "CANCELLED", "PREEMPTED", "DEADLINE", "REVOKED", "SPECIAL_EXIT"}
SAFE_ID = re.compile(r"[A-Za-z0-9_-][A-Za-z0-9_.-]*\Z")
MISSING = re.compile(r"""\[Errno 2\][^\n]*?: ['"]([^'"]+)['"]""")
OOM = re.compile(r"out[_ -]of[_ -]memory|oom[_ -]?kill|cannot allocate memory|"
                 r"std::bad_alloc|\bMemoryError\b|\boom error\b", re.I)
NO_OOM = re.compile(r"\b(?:0|zero|no)\s+oom[_ -]?kill|oom[_ -]?kill\s*[:=]\s*0\b", re.I)
STORAGE = re.compile(r"no space left|disk quota exceeded|\b(?:ENOSPC|EDQUOT)\b|\[errno (?:28|122)\]", re.I)
BINDING = re.compile(r"(?:binding|receipt|artifact|input|output|checkpoint|manifest|checksum|digest)"
                     r"[^\n]{0,80}?(?:changed|differs|mismatch|conflict)", re.I)
MISSING_INPUT = re.compile(r"no such file|file not found|filenotfounderror|command not found|"
                           r"(?:artifact output|dependency|input|executable|index|reference) (?:is )?missing", re.I)
DIAGNOSTIC = re.compile(r"\b\w*(?:error|exception)\b|\bfatal\b|\bF\d{4}\b|\[E::|\bkilled\b|"
                        r"signal\s+\d+|segmentation fault|illegal instruction|permission denied|"
                        r"cannot open|check failed|invalid argument|not supported|resource exhausted|"
                        r"failed (?:to|prerequisite)|timed? out|Slurm \w+, completion receipt absent", re.I)
WRAPPER = re.compile(r"returned non-zero|CalledProcessError|parallel: .*job failed|Command .* died with", re.I)
WRAPPER_CODE = re.compile(r"non-zero exit status \d+|died with <Signals?\.[A-Z0-9_: ]+>", re.I)
GENOMIC_FIELD = re.compile(r"(?:\bSEQ|QUAL|QNAME|read[_ ]name|sequence|alleles?|genotype|REF|ALT)"
                           r"\s*[:=]", re.I)
# Do not echo base strings from native exceptions, including mixed case and embedded tokens.
BASES = re.compile(r"[ACGTRYKMSWBDHVNU]{5,}|[acgtunACGTUN]{5,}")
RECEIPT_LIMIT = 4 * 1024 * 1024
LOG_HEAD = 16 * 1024
LOG_TAIL = 48 * 1024


def safe_error(line):
    """Filter one diagnostic line, never a command, table, or sequence record."""
    if not isinstance(line, str) or len(line) > 1500 or not line.isprintable():
        return ""
    line = line.strip()
    if not line or line[0] in "@>#+$" or "\t" in line or " --" in line or GENOMIC_FIELD.search(line):
        return ""
    if WRAPPER.search(line):
        match = WRAPPER_CODE.search(line)
        return match.group() if match else "Worker command failed"
    return BASES.sub("[bases]", line)[:350]


def path_info(path):
    result = {"path": str(path), "state": "missing"}
    try:
        st = path.stat()
    except FileNotFoundError:
        return result
    except (OSError, ValueError) as exc:
        result.update(state="unavailable", detail=type(exc).__name__)
        return result
    kind = ("present" if stat.S_ISREG(st.st_mode) else
            "directory" if stat.S_ISDIR(st.st_mode) else "nonregular")
    result.update(state=kind, mtime_ns=st.st_mtime_ns, bytes=st.st_size)
    return result


def sample_log(path, source):
    row = path_info(path)
    row.update(source=source, lines=[])
    if row["state"] != "present":
        return row
    if path.is_symlink():
        row.update(state="unavailable", detail="redirected log")
        return row
    try:
        with path.open("rb") as stream:
            size = os.fstat(stream.fileno()).st_size
            if size <= LOG_HEAD + LOG_TAIL:
                windows = [stream.read(LOG_HEAD + LOG_TAIL)]
            else:
                head = stream.read(LOG_HEAD).rpartition(b"\n")[0]
                stream.seek(size - LOG_TAIL)
                tail = stream.read(LOG_TAIL).partition(b"\n")[2]
                windows = [head, tail]
    except (OSError, ValueError) as exc:
        row.update(state="unavailable", detail=type(exc).__name__)
        return row
    row["sampled"] = size > LOG_HEAD + LOG_TAIL
    # Retain each specific class even among many cascading wrapper messages.
    matches = {}
    for block in windows:
        for raw in block.splitlines():
            if len(raw) > 1500:
                continue
            line = safe_error(raw.decode("utf-8", "replace"))
            category = signature(line)
            if category:
                matches[category] = line
            elif DIAGNOSTIC.search(line):
                matches["worker_error"] = line
            elif WRAPPER_CODE.search(line) or line == "Worker command failed":
                matches["wrapper"] = line
    row["lines"] = list(matches.values())
    return row


def signature(line):
    if OOM.search(line) and not NO_OOM.search(line):
        return "out_of_memory"
    if STORAGE.search(line):
        return "storage_exhausted"
    if BINDING.search(line):
        return "binding_conflict"
    if MISSING_INPUT.search(line):
        return "missing_input"
    return None


def receipt_doc(path, info):
    if info["state"] != "present":
        return None
    if path.name != "artifact.json" or path.is_symlink():
        info.update(state="unavailable", detail="unexpected or redirected receipt")
        return None
    if info["bytes"] > RECEIPT_LIMIT:
        info.update(state="unavailable", detail="receipt exceeds metadata read limit")
        return None
    try:
        with path.open("rb") as stream:
            raw = stream.read(RECEIPT_LIMIT + 1)
        if len(raw) > RECEIPT_LIMIT:
            info.update(state="unavailable", detail="receipt exceeds metadata read limit")
            return None
        doc = json.loads(raw)
        if not isinstance(doc, dict):
            raise ValueError()
    except (OSError, ValueError, TypeError, RecursionError) as exc:
        info.update(state="invalid" if isinstance(exc, (ValueError, TypeError, RecursionError))
                    else "unavailable", detail=type(exc).__name__)
        return None
    status = doc.get("status", doc.get("state"))
    info.update(status=safe_error(status), schema=safe_error(doc.get("schema")))
    if status not in ("complete", "completed", "ready", "held"):
        info.update(state="invalid", detail="receipt lacks a recognized completion status")
        return None
    return doc


def check_receipt(path, info, task):
    doc = receipt_doc(path, info)
    if doc is None:
        return None
    imported = task.get("imported_from") or {}
    request = imported.get("request", task.get("request")) if isinstance(imported, dict) else None
    binding = doc.get("binding", {})
    outputs = doc.get("outputs", {})
    if not isinstance(binding, dict) or not isinstance(request, dict) or not isinstance(outputs, dict):
        info.update(state="invalid", detail="invalid receipt or task metadata")
        return None
    bound = binding.get("request", doc.get("request"))
    if bound is not None and (not isinstance(bound, dict) or any(bound.get(k) != v for k, v in request.items())):
        info.update(state="mismatch", detail="receipt request differs from scheduled request")
        return None
    for k in ("sample", "version", "reference", "sex", "species", "reference_manifest", "operation"):
        if k in request and (k in ("sample", "version", "reference") or k in doc) and doc.get(k) != request[k]:
            info.update(state="mismatch", detail="receipt differs from scheduled " + k)
            return None
    chrom = request.get("chrom", request.get("contig"))
    if chrom is not None and doc.get("chrom", doc.get("contig")) != chrom:
        info.update(state="mismatch", detail="receipt differs from scheduled chromosome")
        return None
    if task.get("engine") == "population" and (
            doc.get("schema") != "production_population_v1" or
            doc.get("request") != request or binding.get("request") != request or
            any(not isinstance(outputs.get(k), str) or not Path(outputs[k]).is_absolute()
                for k in ("population", "population_index"))):
        info.update(state="invalid", detail="population publication metadata incomplete")
        return None
    for label, value in outputs.items():
        if isinstance(value, str) and value.startswith("/"):
            kind = path_info(Path(value))["state"]
            if kind not in ("present", "directory") or (task.get("engine") == "population" and kind != "present"):
                info.update(state="incomplete", detail="declared output unavailable: " + safe_error(label))
                return None
    info.update(state="candidate", detail="completion status present; producer validation required")
    return doc


def optional_index(task, doc):
    if not doc or task.get("engine") != "population":
        return None
    match = MISSING.search(str(task.get("error") or ""))
    if not match or not match[1].endswith((".csi", ".tbi")):
        return None
    failed = Path(match[1])
    if not failed.is_absolute():
        return None
    sibling = failed.with_suffix(".csi" if failed.suffix == ".tbi" else ".tbi")
    inputs = doc["binding"].get("inputs")
    if not isinstance(inputs, list):
        return None
    rows = {r["path"]: r for r in inputs if isinstance(r, dict) and isinstance(r.get("path"), str)}
    if (rows.get(str(failed), {}).get("exists") is False and
            rows.get(str(sibling), {}).get("exists") is True and
            path_info(failed)["state"] == "missing" and path_info(sibling)["state"] == "present"):
        return {"missing": str(failed), "alternate": str(sibling)}
    return None


def retained_logs(out, request, engine):
    work = out / "work"
    op = request.get("operation")
    sample = str(request.get("sample") or "")
    prefix = sample + "." + str(request.get("contig") or "")
    if engine == "native" and op == "call":
        for stage in STAGES:
            if SAFE_ID.fullmatch(prefix):
                yield work / (prefix + ".deepvariant_logs") / (stage + ".log"), "deepvariant"
            yield work / (stage + ".log"), "native_work"
    elif engine == "native":
        kind = request.get("kind")
        if op == "gather" and kind in ("phase", "calls", "reads"):
            op = "gather_" + kind
        if op in ("aggregate", "evidence", "compose", "read_phase", "gather_phase", "gather_calls", "gather_reads"):
            yield work / (op + ".log"), "native_work"
        if op == "read_phase" and SAFE_ID.fullmatch(prefix):
            yield out / "products" / (prefix + ".phase_commands.log"), "native_tool"
        elif op == "evidence":
            yield out / "products" / "evidence.log", "native_tool"
        elif op == "gather_reads" and SAFE_ID.fullmatch(sample):
            yield out / "products" / (sample + ".phase_gather.log"), "native_tool"
    elif engine == "mapping" and op in ("map", "coverage"):
        yield out / ("coverage.log" if op == "coverage" else "mapping.log"), "worker"
    elif engine in ("population", "bonobo_panel_worker"):
        yield out / "commands.log", "worker"


def inspect_task(root: Path, name: str, task: dict, job_state: str, oom: bool) -> dict:
    """Inspect every failed or unresolved attempt. Return diagnostic hints, never retry authority."""
    state = str(task.get("state") or "unknown").lower()
    sched = (str(job_state or "").upper().split() or [""])[0].rstrip("+")
    raw = task.get("error")
    saved = safe_error(raw)
    if raw and not saved:
        saved = "[saved error omitted]"
    result = dict(classification="not_inspected", saved_error=saved, receipt={}, checks_performed=False,
                  checkpoints=[], work={}, logs=[], oom_evidence=[], optional_index=None, findings=[])
    declared = task.get("artifact")
    path = Path(declared) if isinstance(declared, str) and declared and "\x00" not in declared else None
    if path is not None and not path.is_absolute():
        path = root / path
    info = {"path": str(path) if path else None, "state": "not_checked" if path else "undeclared"}
    result["receipt"] = info
    if state in ("complete", "held"):
        if path is not None:
            info.update(path_info(path))
        if info["state"] != "present":
            result["classification"] = "receipt_unreadable" if info["state"] == "unavailable" else "missing_receipt"
            result["findings"].append(result["classification"])
        return result
    if state in ("pending", "blocked", "watching", "waiting_base") or (state in ("submitted", "submitting") and sched in ACTIVE and not oom):
        return result
    result["checks_performed"] = True
    findings = result["findings"]
    doc = None
    if path is not None:
        info.update(path_info(path))
        doc = check_receipt(path, info, task)
        result["optional_index"] = optional_index(task, doc)
    if doc is not None:
        findings.append("population_optional_index_candidate" if result["optional_index"] else "receipt_validation_candidate")
    elif info["state"] == "mismatch":
        findings.append("binding_conflict")
    elif info["state"] in ("invalid", "incomplete", "unavailable", "nonregular", "directory"):
        findings.append("receipt_unreadable")
    logs = result["logs"]
    job = str(task.get("job_id") or "")
    if SAFE_ID.fullmatch(name):
        if job.isdigit():
            logs.append(sample_log(root / "logs" / f"{name}.{job}.log", "slurm_job"))
        out = root / "jobs" / name / "outputs"
        request = task.get("request")
        request = request if isinstance(request, dict) else {}
        result["work"] = {label: path_info(out / label) for label in ("work", "products", "binding.json")}
        if task.get("engine") == "native" and request.get("operation") == "call":
            result["checkpoints"] = [dict(stage=s, **path_info(out / "checkpoints" / (s + ".json"))) for s in STAGES]
        for log_path, source in retained_logs(out, request, task.get("engine")):
            logs.append(sample_log(log_path, source))
    oom_sources = result["oom_evidence"]
    if oom:
        oom_sources.append("slurm_accounting")
    if sched == "OUT_OF_MEMORY":
        oom_sources.append("slurm_job_state")
    diagnostic = []
    for row in logs:
        diagnostic.extend((row["path"], line) for line in row["lines"])
    diagnostic.insert(0, ("saved_error", saved))
    other = []
    for source, line in diagnostic:
        kind = signature(line)
        if kind == "out_of_memory" and source not in oom_sources:
            oom_sources.append(source)
        if kind and kind not in other:
            other.append(kind)
    if oom_sources and "out_of_memory" not in findings:
        findings.append("out_of_memory")
    findings.extend(k for k in other if k not in findings)
    if any(DIAGNOSTIC.search(line) and "completion receipt absent" not in line.lower()
           for _, line in diagnostic):
        findings.append("worker_error")
    if sched in SCHEDULER_FAILURE or re.search(r"\bSlurm (?:FAILED|OUT_OF_MEMORY|TIMEOUT|CANCELLED|NODE_FAIL|PREEMPTED|BOOT_FAIL|DEADLINE|REVOKED|SPECIAL_EXIT)\b", saved, re.I):
        findings.append("scheduler_failure")
    result["classification"] = findings[0] if findings else "unresolved"
    return result
