"""Resumable final panel staging on scheduler-selected nodes."""

import argparse
from collections import Counter
from contextlib import contextmanager
from datetime import datetime, timezone
import fcntl
import getpass
import json
import os
from pathlib import Path
import re
import subprocess
import tempfile
import zipfile

ORIGINAL = Path("/mnt/beegfs/home/b/WGS_Phasing_Finalization/final_panel_20261228")
ROOT = ORIGINAL.with_name("final_panel_replay")
PACKAGE = "Tet_Final_Phase_Panel.zip"
PARTITION = "foreground_b"
PREAMBLE = r"""#!/bin/bash
set -eo pipefail
umask 077
job_tmp="$(mktemp -d -- "$PWD/tmp/job_${SLURM_JOB_ID:?}.XXXXXXXX")"
readonly job_tmp
trap 'rm -rf -- "$job_tmp"' EXIT
trap 'exit 143' TERM
trap 'exit 130' INT
export TMPDIR="$job_tmp" TMP="$job_tmp" TEMP="$job_tmp"
export XDG_CACHE_HOME="$job_tmp/cache" MPLCONFIGDIR="$job_tmp/mpl" MPLBACKEND=Agg
export PYTHONDONTWRITEBYTECODE=1 PYTHONNOUSERSITE=1 PYTHONUNBUFFERED=1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
unset PYTHONHOME PYTHONPATH
module purge
module load miniforge/3 phasing/1.0
module list 2>&1
command -v python3
python3 -B -c 'import pysam; print(pysam.__version__)'
"""


def require(ok, message):
    if not ok:
        raise ValueError(message)


def _run():
    import panel_run

    return panel_run


def _json(path):
    return json.loads(Path(path).read_bytes())


def _atomic(path, data):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(dir=path.parent, delete=False) as fh:
        temporary = Path(fh.name)
        try:
            fh.write(data)
            fh.flush()
            os.fsync(fh.fileno())
            fh.close()
            os.replace(temporary, path)
        finally:
            temporary.unlink(missing_ok=True)


def _save(path, value):
    _atomic(path, (json.dumps(value, sort_keys=True, allow_nan=False, indent=2) + "\n").encode())


def _sha(path):
    return _run().sha(path)


def signature():
    return _sha(ROOT / PACKAGE)


def _name(kind, sig=None):
    return "tet_panel_" + (sig or signature())[:10] + "_" + kind


def _receipt(kind, key):
    return ROOT / "receipts" / kind / (str(key) + ".json")


def _donors():
    return list(_run().manifest()["donors"])


def _gather_snapshot(donor):
    return _run().gather_input_snapshot(donor)


def _outputs_valid(data):
    rows = data.get("outputs")
    if not isinstance(rows, list) or not rows:
        return False
    try:
        for row in rows:
            path = Path(row["path"]).resolve()
            if ROOT.resolve() not in path.parents or _run().stamp(path) != row:
                return False
        for row in data.get("retained_references", []):
            if _run().stamp(row["path"]) != row:
                return False
    except (OSError, ValueError, KeyError, TypeError):
        return False
    return True


def _merge_valid(i, sig, check_inputs=True):
    try:
        data = _json(_receipt("merge", i))
        donor, chrom = _run().tasks()[i]
        if not (
            data.get("complete") is True
            and data.get("donor") == donor
            and data.get("chrom") == chrom
            and data.get("_package_sha256") == sig
            and data.get("algorithm") == _run().ALGORITHM
            and _outputs_valid(data)
        ):
            return None
        if check_inputs and data["inputs"] != _run().input_snapshot(donor, chrom):
            return None
        return data
    except (OSError, ValueError, KeyError, IndexError, TypeError):
        return None


def _gather_binding(donor):
    return dict(
        chromosome_receipts=[
            dict(task=i, sha256=_sha(_receipt("merge", i)))
            for i, t in enumerate(_run().tasks())
            if t[0] == donor
        ],
        retained_inputs=_gather_snapshot(donor),
    )


def _gather_valid(donor, sig):
    try:
        data = _json(_receipt("gather", donor))
        if (
            data.get("complete") is True
            and data.get("donor") == donor
            and data.get("_package_sha256") == sig
            and data.get("algorithm") == _run().ALGORITHM
            and _outputs_valid(data)
            and data.get("_gather_binding") == _gather_binding(donor)
        ):
            return data
    except (OSError, ValueError, KeyError, TypeError):
        pass
    return None


def inventory(sig, check_inputs=True):
    merges = {i: r for i in range(len(_run().tasks())) if (r := _merge_valid(i, sig, check_inputs))}
    gathers = {
        d: r
        for d in _donors()
        if (r := _gather_valid(d, sig))
        and all(i in merges for i, t in enumerate(_run().tasks()) if t[0] == d)
    }
    return merges, gathers


@contextmanager
def _lock(name):
    path = ROOT / "tmp" / (name + ".lock")
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("a") as fh:
        try:
            fcntl.flock(fh, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            raise ValueError("This task is already active: " + name) from None
        yield


def worker(i):
    tasks = _run().tasks()
    require(0 <= i < len(tasks), "Merge task index out of range")
    with _lock("merge_" + str(i)):
        sig = signature()
        if _merge_valid(i, sig):
            print("Already complete", *tasks[i])
            return
        print("Starting", *tasks[i], flush=True)
        data = _run().run_chromosome(ROOT, i)
        data["_package_sha256"] = sig
        require(
            data.get("complete") is True
            and data.get("donor") == tasks[i][0]
            and data.get("chrom") == tasks[i][1]
            and data.get("algorithm") == _run().ALGORITHM
            and data.get("inputs") == _run().input_snapshot(*tasks[i])
            and _outputs_valid(data),
            "Invalid completed chromosome result",
        )
        _save(_receipt("merge", i), data)
        print("Complete", *tasks[i], flush=True)


def gather_worker(i):
    donors = _donors()
    require(0 <= i < len(donors), "Gather index out of range")
    donor = donors[i]
    with _lock("gather_" + donor):
        sig = signature()
        if _gather_valid(donor, sig):
            print("Already gathered", donor)
            return
        results = []
        for index, task in enumerate(_run().tasks()):
            if task[0] != donor:
                continue
            data = _merge_valid(index, sig)
            require(data is not None, "Missing valid chromosome " + str(task))
            results.append(data)
        binding = _gather_binding(donor)
        print("Gathering", donor, flush=True)
        data = _run().run_gather(ROOT, donor, results)
        data.update(_package_sha256=sig, _gather_binding=binding)
        require(
            data.get("complete") is True
            and data.get("donor") == donor
            and data.get("algorithm") == _run().ALGORITHM
            and _outputs_valid(data)
            and binding == _gather_binding(donor),
            "Invalid gathered donor result",
        )
        _save(_receipt("gather", donor), data)
        print("Gathered", donor, flush=True)


def _report_binding(sig):
    return dict(
        package=sig,
        merges=[_sha(_receipt("merge", i)) for i in range(len(_run().tasks()))],
        gathers=[_sha(_receipt("gather", d)) for d in _donors()],
    )


def report_path(sig, merges=None, gathers=None):
    try:
        if merges is not None and len(merges) != len(_run().tasks()):
            return None
        if gathers is not None and len(gathers) != len(_donors()):
            return None
        r = _json(ROOT / "report_complete.json")
        path = Path(r["path"]).resolve()
        if (
            path.parent == ROOT.resolve()
            and path.is_file()
            and r["binding"] == _report_binding(sig)
            and r["output"] == _run().stamp(path)
        ):
            return path
    except (OSError, ValueError, KeyError, TypeError):
        pass
    return None


def collect():
    with _lock("collect"):
        sig = signature()
        merges, gathers = inventory(sig)
        require(
            len(merges) == len(_run().tasks()) and len(gathers) == len(_donors()),
            "Final report requires every valid chromosome and donor receipt",
        )
        prior = report_path(sig, merges, gathers)
        if prior:
            print("Results", prior)
            return prior
        binding = _report_binding(sig)
        from panel_report import collect as build_report

        path = Path(
            build_report(ROOT, [merges[i] for i in sorted(merges)], [gathers[d] for d in _donors()])
        ).resolve()
        require(path.parent == ROOT.resolve() and path.is_file(), "Report must be under this release root")
        with zipfile.ZipFile(path) as z:
            require(z.testzip() is None, "Damaged results archive")
        require(binding == _report_binding(sig), "Inputs changed during report assembly")
        _save(ROOT / "report_complete.json", dict(binding=binding, path=str(path), output=_run().stamp(path)))
        print("Results", path)
        return path


def scheduler_environment():
    return {k: v for k, v in os.environ.items() if not k.startswith("SBATCH_")}


def live_jobs(sig):
    names = {_name(k, sig) for k in ("merge", "gather", "report")}
    raw = subprocess.check_output(
        ["squeue", "-r", "-h", "-u", getpass.getuser(), "-n", ",".join(sorted(names)), "-o", "%i|%j|%T|%R"],
        text=True,
    )
    jobs = []
    for line in raw.splitlines():
        fields = line.strip().split("|", 3)
        require(len(fields) == 4, "Unexpected squeue output")
        jid, name, state, reason = fields
        require(re.fullmatch(r"\d+(?:_\d+)?", jid) is not None, "Unexpected expanded Slurm job ID")
        if name in names:
            jobs.append(dict(id=jid, name=name, state=state, reason=reason.strip().strip("()")))
    return jobs


def _journal(row):
    with (ROOT / "submissions.jsonl").open("a") as fh:
        fh.write(json.dumps(dict(at=datetime.now(timezone.utc).isoformat(), **row), sort_keys=True) + "\n")
        fh.flush()
        os.fsync(fh.fileno())


def _history():
    p = ROOT / "submissions.jsonl"
    return [json.loads(line) for line in p.read_text().splitlines() if line.strip()] if p.exists() else []


def script(kind):
    require(kind in ("merge", "gather", "report"), "Unknown worker script")
    pre = PREAMBLE
    if kind == "report":
        pre = pre.replace(
            "module load miniforge/3 phasing/1.0", "module load miniforge/3 genomics-base/latest"
        )
        pre = pre.replace(
            "import pysam; print(pysam.__version__)",
            "import pysam,numpy,matplotlib; print(pysam.__version__)",
        )
    command = {
        "merge": '_merge "${SLURM_ARRAY_TASK_ID:?}"',
        "gather": '_gather "${SLURM_ARRAY_TASK_ID:?}"',
        "report": "_collect",
    }[kind]
    return pre + 'python3 -B "$PWD/' + PACKAGE + '" ' + command + "\n"


def submit_job(kind, indices, dependencies, wall, sig):
    cpus, mem = {"merge": (2, "48G"), "gather": (2, "16G"), "report": (1, "8G")}[kind]
    batch = ROOT / (kind + ".sbatch")
    _atomic(batch, script(kind).encode())
    subprocess.run(["bash", "-n", str(batch)], check=True)
    log = ROOT / "logs" / (kind + "-%A_%a.log")
    cmd = [
        "sbatch",
        "--parsable",
        "--job-name=" + _name(kind, sig),
        "--partition=" + PARTITION,
        "--nodes=1",
        "--ntasks=1",
        "--cpus-per-task=" + str(cpus),
        "--mem=" + mem,
        "--time=" + wall,
        "--chdir=" + str(ROOT),
        "--output=" + str(log),
        "--error=" + str(log),
        "--export=ALL",
    ]
    if indices is not None:
        require(
            bool(indices)
            and len(indices) == len(set(indices))
            and all(type(x) is int and x >= 0 for x in indices),
            "Invalid unthrottled task selection",
        )
        cmd.append("--array=" + ",".join(map(str, indices)))
    if dependencies:
        require(all(str(x).isdigit() for x in dependencies), "Invalid dependency job IDs")
        cmd.append("--dependency=afterok:" + ":".join(dict.fromkeys(dependencies)))
    token = "panel_" + sig[:10] + "_" + kind + "_" + datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%f")
    cmd.extend(["--comment=" + token, str(batch)])
    _journal(dict(event="intent", token=token, kind=kind, name=_name(kind, sig), command=cmd))
    try:
        response = subprocess.check_output(cmd, text=True, env=scheduler_environment()).strip()
    except BaseException:
        _journal(dict(event="uncertain", token=token, kind=kind, name=_name(kind, sig)))
        raise
    jid = response.split(";")[0]
    require(jid.isdigit(), "Unexpected sbatch response; check the queue before retrying")
    _journal(dict(event="submitted", token=token, kind=kind, id=jid, name=_name(kind, sig), command=cmd))
    return jid


def _recorded(sig):
    return {
        row["id"]: row
        for row in _history()
        if row.get("event") == "submitted"
        and row.get("name") in {_name(k, sig) for k in ("merge", "gather", "report")}
    }


def _reconcile_uncertain(sig):
    """Never blindly repeat a submission whose acknowledgement was interrupted."""
    history = _history()
    finished = {r["token"] for r in history if r.get("event") == "submitted"}
    intents = [
        r
        for r in history
        if r.get("event") == "intent"
        and r["token"] not in finished
        and r.get("name") in {_name(k, sig) for k in ("merge", "gather", "report")}
    ]
    if not intents:
        return
    start = min(r["at"][:10] for r in intents)
    raw = subprocess.check_output(
        [
            "sacct",
            "-X",
            "-n",
            "-P",
            "-u",
            getpass.getuser(),
            "-S",
            start,
            "--format=JobID%30,JobName%100,Comment%200",
        ],
        text=True,
    )
    rows = [line.split("|") for line in raw.splitlines() if line.strip()]
    for intent in intents:
        ids = {
            r[0].split("_")[0]
            for r in rows
            if len(r) >= 3 and r[1] == intent["name"] and r[2] == intent["token"]
        }
        require(
            len(ids) == 1,
            "Submission acknowledgement is uncertain for "
            + intent["kind"]
            + ". No duplicate was submitted. Check squeue and accounting; retry launch when accounting is available.",
        )
        jid = next(iter(ids))
        require(jid.isdigit(), "Invalid reconciled job ID")
        _journal(
            dict(
                event="submitted",
                token=intent["token"],
                kind=intent["kind"],
                id=jid,
                name=intent["name"],
                command=intent["command"],
                recovered_from_accounting=True,
            )
        )


def _clear_stranded(jobs, sig):
    """Cancel only recorded pending collectors with impossible dependencies."""
    recorded = _recorded(sig)
    stale = [
        j
        for j in jobs
        if j["state"] == "PENDING"
        and j["reason"] == "DependencyNeverSatisfied"
        and j["name"] in (_name("gather", sig), _name("report", sig))
    ]
    parents = {j["id"].split("_")[0] for j in stale}
    for parent in sorted(parents):
        related = [j for j in jobs if j["id"].split("_")[0] == parent]
        require(
            parent in recorded and related and all(j in stale for j in related),
            "Refusing to cancel an active or unrecorded job",
        )
        subprocess.run(["scancel", parent], check=True)
        _journal(dict(event="cancelled_stranded_dependency", id=parent, name=recorded[parent]["name"]))
        print("Removed stranded pending", recorded[parent]["kind"], parent)
    return bool(parents)


def _launch(sig, merges, gathers, jobs, wall):
    if jobs:
        if _clear_stranded(jobs, sig):
            jobs = live_jobs(sig)
            if jobs:
                print(
                    "Remaining jobs are active or cancellation is completing. Completed work is retained; no duplicate jobs submitted."
                )
                return
        else:
            print("Workflow active. No duplicate jobs submitted.")
            return
    _reconcile_uncertain(sig)
    missing = [i for i in range(len(_run().tasks())) if i not in merges]
    donors = _donors()
    affected = {_run().tasks()[i][0] for i in missing}
    missing_d = [i for i, d in enumerate(donors) if d not in gathers or d in affected]
    for i in missing:
        _run().input_snapshot(*_run().tasks()[i])
    for i in missing_d:
        _gather_snapshot(donors[i])
    state = subprocess.check_output(["sinfo", "-h", "-p", PARTITION, "-o", "%a"], text=True)
    require("up" in state.split(), PARTITION + " is not up; nothing submitted")
    deps = []
    if missing:
        jid = submit_job("merge", missing, [], wall, sig)
        deps = [jid]
        print(
            f"Merge array {jid} | {len(missing)} tasks | 2 CPU 48G | no array throttle | {PARTITION} | scheduler placement"
        )
    if missing_d:
        jid = submit_job("gather", missing_d, deps, wall, sig)
        deps = [jid]
        print(
            f"Gather array {jid} | {len(missing_d)} donors | 2 CPU 16G | no array throttle | {PARTITION} | scheduler placement"
        )
    jid = submit_job("report", None, deps, wall, sig)
    print("Report job", jid)


def main(source_package, argv=None):
    global ROOT
    import sys

    os.umask(0o077)
    argv = sys.argv[1:] if argv is None else argv
    if argv and argv[0] in ("_merge", "_gather", "_collect"):
        ROOT = Path(source_package).resolve().parent
        require(os.getenv("SLURM_JOB_ID"), "Workers must run under Slurm")
        require(
            Path(source_package).resolve() == (ROOT / PACKAGE).resolve(), "Worker must use staged package"
        )
        if argv[0] == "_collect":
            require(len(argv) == 1, "Unexpected report arguments")
            collect()
            return
        require(
            len(argv) == 2 and argv[1].isdigit() and argv[1] == os.getenv("SLURM_ARRAY_TASK_ID"),
            "Worker index does not match Slurm array task",
        )
        (worker if argv[0] == "_merge" else gather_worker)(int(argv[1]))
        return
    parser = argparse.ArgumentParser(description="Finalize existing panel phasing in a separate release.")
    parser.add_argument("action", nargs="?", choices=("launch", "status", "harvest"), default="status")
    parser.add_argument("--out", type=Path, default=ROOT, help="Isolated replay directory on shared storage")
    parser.add_argument("--time", default="7-00:00:00")
    args = parser.parse_args(argv)
    require(
        re.fullmatch(r"(?:\d+-)?\d+:\d{2}:\d{2}", args.time) is not None,
        "Use Slurm walltime D-HH:MM:SS or HH:MM:SS",
    )
    ROOT = args.out.resolve()
    for protected in (
        ORIGINAL,
        Path(_run().manifest()["roots"]["panel"]),
        Path(_run().manifest()["roots"]["gatk_stage"]),
    ):
        require(
            ROOT != protected.resolve() and protected.resolve() not in ROOT.parents,
            "Choose a new replay directory outside production and the completed stages",
        )
    print("Final phase panel", ROOT)
    if args.action == "launch":
        for sub in ("tmp", "logs", "receipts/merge", "receipts/gather"):
            (ROOT / sub).mkdir(parents=True, exist_ok=True)
    if not ROOT.is_dir():
        print("No staged release. Run launch first.")
        return
    with _lock("submission"):
        source = Path(source_package).resolve()
        staged = ROOT / PACKAGE
        require(source.is_file(), "Runnable ZIP not found")
        if staged.exists():
            require(
                _sha(source) == _sha(staged),
                "Different package already staged. Preserve this release and use its staged ZIP.",
            )
        elif args.action == "launch":
            _atomic(staged, source.read_bytes())
        else:
            print("No staged package. Run launch first.")
            return
        sig = signature()
        merges, gathers = inventory(sig, check_inputs=True)
        print(f"Chromosomes {len(merges)}/{len(_run().tasks())} | donors {len(gathers)}/{len(_donors())}")
        print("Originals read-only | H1, H9 and KOLF unchanged | no calling or read remapping")
        print("Logs", ROOT / "logs")
        result = report_path(sig, merges, gathers)
        if result:
            if args.action == "harvest":
                destination = result
                with zipfile.ZipFile(result) as z:
                    if "summary.txt" in z.namelist():
                        print(z.read("summary.txt").decode())
                print("Return", destination)
            else:
                print("Results", result)
            return
        jobs = live_jobs(sig)
        if jobs:
            print("Live allocations", dict(Counter(j["state"] for j in jobs)))
        if args.action == "launch":
            _launch(sig, merges, gathers, jobs, args.time)
        elif not jobs:
            print("Run launch to resume missing work or rebuild the final report.")
        else:
            print("Workflow active. No duplicate jobs submitted.")
