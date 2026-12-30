"""Launch or resume a separate provisional 40x DeepVariant set on the native chimp autosomes."""

import argparse
from collections import Counter
import csv
import datetime
import fcntl
import getpass
import hashlib
import io
import json
import os
from pathlib import Path
import re
import shlex
import shutil
import subprocess
import sys
import tempfile
import traceback
import uuid
import zipfile

PARENT = Path("/mnt/beegfs/home/b/WGS_Phasing_Finalization")
DEFAULT = PARENT / "temp_dv40_20261217"
BASE = Path("/mnt/beegfs/genomes_annotations/Tet_panel_Phasing")
RESULT = "Tet_DV40_Temporary_Results.zip"
DONORS = ("C40280", "C8861", "C3649")
CHAR = ("foreground_b", "char")
PIKA = ("background_pika", "pika")
WORKER = "dv40-autosomal-core-v1"
SRC = Path(__file__).resolve().parent
TIERS = {
    "call": (8, "48G"),
    "phase": (8, "64G"),
    "compose": (2, "24G"),
    "gather": (4, "32G"),
    "audit": (1, "8G"),
    "summary": (1, "4G"),
}


def command(argv):
    res = subprocess.run(
        argv, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True
    )
    if res.returncode:
        raise RuntimeError(str(argv) + " " + res.stderr.strip())
    if res.stderr.strip():
        print(res.stderr.strip(), file=sys.stderr)
    return res.stdout.strip()


def label(root):
    return (
        "tdv40_" + hashlib.blake2s(str(root).encode(), digest_size=4).hexdigest() + "_"
    )


def active(root):
    rows = command(
        [
            "squeue",
            "-r",
            "-h",
            "-t",
            "all",
            "-u",
            getpass.getuser(),
            "-o",
            "%i|%j|%T|%P|%R|%Z",
        ]
    ).splitlines()
    terminal = {
        "COMPLETED",
        "FAILED",
        "CANCELLED",
        "TIMEOUT",
        "OUT_OF_MEMORY",
        "PREEMPTED",
        "BOOT_FAIL",
        "DEADLINE",
        "NODE_FAIL",
    }
    prefix = label(root)
    found = []
    for row in rows:
        fields = row.split("|")
        if len(fields) < 4:
            raise RuntimeError(
                "Unexpected squeue output. No jobs submitted. " + row[:160]
            )
        if fields[1].startswith(prefix) and fields[2] not in terminal:
            found.append(row)
    return found


def walltime(value):
    if value.upper() in ("UNLIMITED", "INFINITE"):
        return float("inf")
    days, sep, clock = value.partition("-")
    t = list(map(int, clock.split(":") if sep else days.split(":")))
    if len(t) > 3 or min(t) < 0:
        raise ValueError("Invalid time " + value)
    if sep:
        t = [int(days)] + t + [0] * (3 - len(t))
    elif len(t) == 1:
        t = [0, 0, t[0], 0]
    else:
        t = [0] * (4 - len(t)) + t
    return sum(a * b for a, b in zip(t, (86400, 3600, 60, 1)))


def routing(args):
    allowed = {"idle", "mixed", "allocated", "completing", "planned", "reserved"}
    live = set()
    for raw in command(["sinfo", "-h", "-N", "-o", "%N|%P|%a|%T"]).splitlines():
        n, p, a, s = map(str.strip, raw.split("|"))
        if a.lower() == "up" and s.lower().rstrip("+$") in allowed:
            live.add((p.rstrip("*"), n))
    conf = {}
    for line in command(["scontrol", "-o", "show", "partition"]).splitlines():
        data = dict(v.split("=", 1) for v in line.split() if "=" in v)
        if data.get("PartitionName"):
            conf[data["PartitionName"]] = data
    inherited = ""
    if any(
        c.get("PreemptMode", "").upper() == "CLUSTER"
        for k, c in conf.items()
        if k == "background_pika"
    ):
        config = command(["scontrol", "show", "config"])
        m = re.search(r"(?im)^\s*PreemptMode\s*=\s*(\S+)", config)
        if m:
            inherited = m.group(1).upper()
    requested = walltime(args.time)
    if requested <= 0:
        raise ValueError("Specify a positive wall time")

    def ok(p, n, bg=False):
        info = conf.get(p, {})
        mode = info.get("PreemptMode", "").upper()
        if mode == "CLUSTER":
            mode = inherited
        return (
            (p, n) in live
            and info.get("State", "").upper() == "UP"
            and (not bg or "SUSPEND" in mode.split(","))
            and requested <= walltime(info.get("MaxTime", "UNLIMITED"))
        )

    routes = []
    if ok("foreground_b", "char"):
        routes.append(CHAR)
    if ok("background_pika", "pika", True):
        routes.append(PIKA)
    if args.node:
        routes = [r for r in routes if r[1] == args.node]
    if CHAR not in routes:
        raise RuntimeError(
            "Need foreground_b on char for inference. Check sinfo and --time. Pika is optional and only used through background_pika."
        )
    return routes


def load(path):
    return json.loads(path.read_bytes())


def atomic(path, data):
    with tempfile.NamedTemporaryFile(
        dir=path.parent, prefix="." + path.name + ".", mode="w", delete=False
    ) as out:
        tmp = Path(out.name)
        try:
            json.dump(data, out, allow_nan=False)
            out.flush()
            os.fsync(out.fileno())
        except BaseException:
            tmp.unlink()
            raise
    os.replace(tmp, path)


def chromosomes(r):
    return r["native_autosomes"].split(",")


def key(stage, d="", c=""):
    return "__".join(x for x in (stage, d, c) if x)


def split(unit):
    return tuple((unit.split("__") + ["", ""])[:3])


def proof(root, u):
    return root / "units" / (u + ".json")


def settings(file):
    path = SRC / file
    return load(path) if path.is_file() else load(SRC.parent / "shared" / file)


def roster():
    rows = settings("roster.json")
    if set(rows) != set(DONORS):
        raise ValueError("Wrong temporary scope")
    for d, r in rows.items():
        if (
            r["policy"] != "TEMP_DV40"
            or r["roles"]
            or r["donor"] != d
            or r["species"] != "chimp"
            or len(chromosomes(r)) != len(r["lengths"])
            or len(r["lengths"]) != 23
            or set(chromosomes(r)) != set(r["lengths"])
            or not float(r["mean_autosomal_depth_x"]) > 40
        ):
            raise ValueError("Wrong autosomal roster for " + d)
    return rows


def graph_for(rows):
    graph = {}
    for d, row in rows.items():
        order = sorted(chromosomes(row), key=row["lengths"].get, reverse=True)

        def all_units(s):
            return [key(s, d, c) for c in order]

        for c in order:
            graph[key("call", d, c)] = []
            graph[key("phase", d, c)] = [key("call", d, c)]
        for c in order:
            graph[key("compose", d, c)] = all_units("call") + all_units("phase")
        graph[key("gather", d)] = all_units("compose")
        for c in order:
            graph[key("audit", d, c)] = [key("call", d, c), key("gather", d)]
        graph[key("summary", d)] = [key("gather", d)] + all_units("audit")
    return graph


def needed(stage, data):
    if stage == "call":
        for name in ("vcf", "gvcf", "raw"):
            yield data[name]
            yield data[name] + ".tbi"
        yield data["calling_json"]
        for path, stamp in data["input_stats"].items():
            if [size(path), Path(path).stat().st_mtime_ns] != stamp:
                raise ValueError("Changed caller input " + path)
    elif stage == "phase":
        for role in ("read_artifact", "population_artifact"):
            yield data[role]
            art = load(Path(data[role]))
            if art["status"] != "complete":
                raise ValueError("Incomplete " + data[role])
            for k in (
                "reads",
                "reads_index",
                "population",
                "population_index",
                "phase_metrics",
                "vcf",
            ):
                if k in art["outputs"]:
                    yield art["outputs"][k]
            if isinstance(art.get("index"), str):
                yield art["index"]
    elif stage in ("compose", "gather"):
        fields = ["vcf", "csi", "artifact"] + (
            ["summary"]
            if stage == "gather"
            else ["metrics", "source_matches", "receipt", "block_decisions"]
        )
        for k in fields:
            yield data[k]
    elif stage == "summary":
        yield data["decision_file"]
        yield data["vcf"]
        yield data["index"]


def size(path):
    p = Path(path)
    if not p.is_file() or not os.access(p, os.R_OK) or not p.stat().st_size:
        raise ValueError("Missing or empty required file " + str(p))
    return p.stat().st_size


def files(root, stage, data):
    table = {}
    for f in needed(stage, data):
        p = Path(f)
        if not p.is_absolute() or (root / "staged") not in p.resolve().parents:
            raise ValueError("Output outside temporary tree " + str(f))
        table[str(p)] = [size(p), p.stat().st_mtime_ns]
    return table


def inspect_unit(root, u, parents):
    try:
        rec = load(proof(root, u))
        if (
            rec["unit"] == u
            and rec["schema"] == WORKER
            and rec["id"]
            and rec["parents"] == parents
            and rec["data"]
            and rec["files"] == files(root, split(u)[0], rec["data"])
        ):
            return rec
    except (OSError, ValueError, KeyError, TypeError):
        pass
    return None


def inventory(root, graph):
    done = {}
    for u, deps in graph.items():
        if all(p in done for p in deps):
            rec = inspect_unit(root, u, {p: done[p]["id"] for p in deps})
            if rec:
                done[u] = rec
    return done


def prerequisites(rows, missing):
    sys.path.insert(0, str(SRC.parent / "one_rule"))
    try:
        import panel
    finally:
        sys.path.pop(0)

    bindings = settings("phase_bindings.json")
    paths = set()
    for u in missing:
        stage, d, c = split(u)
        r = rows[d]
        if stage in ("call", "phase", "compose", "gather", "audit"):
            paths.update(
                [r["native_fasta"], r["native_fasta"] + ".fai", r["reference_manifest"]]
            )
        if stage in ("call", "audit"):
            paths.update([r["input_donor_bam"], r["input_bam_index"]])
        if stage == "phase":
            design = bindings["donors"][d]
            unit = bindings["units"][d + "/" + c]
            paths.update(
                [
                    str(Path(r["jobs"]) / ("evidence_" + d) / "outputs/artifact.json"),
                    design["evidence"],
                    design["evidence_index"],
                    unit["source"],
                    unit["metadata"],
                ]
            )
            if not any(
                Path(unit["source"] + ext).is_file() for ext in (".tbi", ".csi")
            ):
                raise ValueError("Missing panel index for " + unit["source"])
            if unit["catalog"]:
                paths.add(unit["catalog"])
        if stage == "audit":
            for qcpath in panel.paths(d, c).values():
                paths.add(str(qcpath))
    for p in sorted(paths):
        size(p)


def compute(u, rows, inputs, out, threads):
    stage, d, c = split(u)
    row = rows[d]

    def data(s, k=""):
        return inputs[key(s, d, k)]["data"]

    def group(s):
        return {k: data(s, k) for k in chromosomes(row)}

    if stage == "call":
        import dvcall

        return dvcall.run(row, c, out, threads)
    if stage in ("phase", "compose", "gather"):
        import dvphase

        if stage == "phase":
            return dvphase.run(row, c, out, threads, data("call", c))
        if stage == "compose":
            return dvphase.compose(row, c, out, threads, group("call"), group("phase"))
        return dvphase.gather(row, out, threads, group("compose"))
    import dvqc

    if stage == "audit":
        return dvqc.run(row, c, out, threads, data("call", c), data("gather"))
    if stage != "summary":
        raise ValueError(u)
    result = dvqc.summarize(row, group("audit"))
    result.update(
        vcf=data("gather")["vcf"],
        index=data("gather")["index"],
        scope="chimp autosomes only, provisional 40x, read and population phase only",
        decision_file=str(out / "decision.json"),
    )
    atomic(out / "decision.json", result)
    print(result["summary"], flush=True)
    return result


def checked_dir(root, path):
    if root != path and root not in path.parents:
        raise ValueError("Not in temporary workspace")
    if path.resolve() != path:
        raise ValueError("Refusing linked directory " + str(path))
    path.mkdir(exist_ok=True, parents=True)
    return path


def worker(manifest, index):
    sys.path[:0] = [str(SRC), str(SRC / "legacy"), str(SRC / "bench")]
    sub = manifest.parent
    root = sub.parent.parent
    rows = roster()
    graph = graph_for(rows)
    u = load(manifest)[index]
    deps = graph[u]
    if sub != SRC.parent or not (root / ".dv40.lock").is_file():
        raise ValueError("Unrecognized working directory")
    stage, d, c = split(u)
    threads = int(os.environ["SLURM_CPUS_PER_TASK"])
    if stage == "call" and (
        os.environ.get("SLURM_JOB_PARTITION") != "foreground_b"
        or os.environ.get("SLURMD_NODENAME", os.environ.get("SLURM_JOB_NODELIST"))
        != "char"
    ):
        raise ValueError("Inference must run in foreground_b on char")
    print("Starting", u, flush=True)
    fail = root / "errors" / (u + ".json")
    out = None
    with (root / "units" / (u + ".lock")).open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        try:
            inputs = {p: load(proof(root, p)) for p in deps}
            for p, v in inputs.items():
                if (
                    v["unit"] != p
                    or v["schema"] != WORKER
                    or v["files"] != files(root, split(p)[0], v["data"])
                ):
                    raise ValueError("Invalid upstream output " + p)
            parents = {p: v["id"] for p, v in inputs.items()}
            if not inspect_unit(root, u, parents):
                base = checked_dir(root, root / "staged" / stage / d / c)
                out = Path(tempfile.mkdtemp(prefix="attempt_", dir=base))
                print("Work", out, flush=True)
                data = compute(u, rows, inputs, out, threads)
                rec = dict(
                    schema=WORKER,
                    unit=u,
                    id=uuid.uuid4().hex,
                    parents=parents,
                    data=data,
                    files=files(root, stage, data),
                    job=os.environ.get("SLURM_JOB_ID"),
                    sub=str(sub),
                )
                atomic(proof(root, u), rec)
            fail.unlink(missing_ok=True)
            print("Complete", u, flush=True)
        except Exception as e:
            atomic(
                fail,
                dict(
                    unit=u,
                    job=os.environ.get("SLURM_JOB_ID"),
                    submission=str(sub),
                    work=str(out),
                    error=str(e),
                    trace=traceback.format_exc()[-4000:],
                ),
            )
            raise


def plan(graph, done, routes):
    """Only matching call and phase arrays use element-wise dependencies."""
    ids = {}
    arrays = {}
    for d in DONORS:
        for stage in TIERS:
            name = d + "_" + stage
            units = [u for u in graph if split(u)[:2] == (stage, d) and u not in done]
            if not units:
                continue
            deps = sorted({ids[x] for u in units for x in graph[u] if x not in done})
            kind = "afterok"
            if stage == "phase" and len(deps) == 1 and len(units) > 1:
                if arrays[deps[0]] == [key("call", d, split(u)[2]) for u in units]:
                    kind = "aftercorr"
            route = PIKA if stage != "call" and PIKA in routes else CHAR
            arrays[name] = units
            ids.update({u: name for u in units})
            yield name, stage, route, units, kind, deps


def script(sub, name, stage):
    q = shlex.quote
    checks = ""
    if stage == "call":
        checks = 'for tool in samtools bcftools parallel run_deepvariant make_examples call_variants postprocess_variants; do command -v "$tool" || exit 1; done'
    if stage == "phase":
        checks = 'for tool in java whatshap bcftools samtools; do command -v "$tool" || exit 1; done'
    return f"""#!/bin/bash
set -eo pipefail
umask 077
cd {q(str(sub))}
task_tmp="$(mktemp -d -- {q(str(sub / "tmp" / "worker.XXXXXXXXXX"))})"
readonly task_tmp
trap 'rm -rf -- "$task_tmp"' EXIT
trap 'exit 143' TERM
export TMPDIR="$task_tmp" TMP="$task_tmp" TEMP="$task_tmp"
export XDG_CACHE_HOME="$TMPDIR/cache" MPLCONFIGDIR="$TMPDIR/mpl" MPLBACKEND=Agg
export PYTHONDONTWRITEBYTECODE=1 PYTHONNOUSERSITE=1 PYTHONUNBUFFERED=1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
unset PYTHONPATH PYTHONHOME
module purge
module load miniforge/3 phasing/1.0
{checks}
module list 2>&1
command -v python3
export TET_PANEL_ROOT={q(str(BASE))}
python3 -c 'import pysam; print(pysam.__version__)'
python3 {q(str(sub / "pkg" / "driver.py"))} _task {q(str(sub / (name + ".json")))} "${{SLURM_ARRAY_TASK_ID:-0}}"
"""


def stage_package(sub):
    sys.path.insert(0, str(SRC.parent / 'shared'))
    try:
        from stage_workers import stage
        stage(SRC, sub / 'pkg', 'dv40')
    finally:
        sys.path.pop(0)


def launch(opt, plans):
    root = opt.out
    sub = Path(
        tempfile.mkdtemp(
            prefix=datetime.datetime.now().strftime("run_%Y%m%d_%H%M%S_"),
            dir=root / "submissions",
        )
    )
    (sub / "logs").mkdir()
    (sub / "tmp").mkdir()
    stage_package(sub)
    print("Logs", sub / "logs")
    print(
        "New work",
        sum(len(p[3]) for p in plans),
        "tasks. GATK continues independently.",
    )
    print("Time", opt.time, "per-array cap", opt.max_concurrent or "none")
    for name, stage, route, units, kind, deps in plans:
        atomic(sub / (name + ".json"), units)
        batch = sub / (name + ".sbatch")
        batch.write_text(script(sub, name, stage))
        command(["bash", "-n", str(batch)])
    jobids = {}
    for name, stage, (part, node), units, kind, deps in plans:
        n = len(units)
        log = str(sub / "logs" / (name + ("-%A_%a.log" if n > 1 else "-%j.log")))
        cpus, mem = TIERS[stage]
        if stage == "call":
            cpus, mem = opt.call_cpus, opt.call_mem
        if stage == "phase":
            mem = opt.phase_mem
        argv = [
            "sbatch",
            "--parsable",
            "--nodes=1",
            "--ntasks=1",
            "--cpus-per-task=" + str(cpus),
            "--mem=" + mem,
            "--time=" + opt.time,
            "--partition=" + part,
            "--nodelist=" + node,
            "--chdir=" + str(sub),
            "--job-name=" + label(root) + name,
            "--output=" + log,
            "--error=" + log,
        ]
        if n > 1:
            cap = "%" + str(opt.max_concurrent) if opt.max_concurrent else ""
            argv.append("--array=0-" + str(n - 1) + cap)
        if deps:
            argv += [
                "--kill-on-invalid-dep=yes",
                "--dependency=" + kind + ":" + ":".join(jobids[k] for k in deps),
            ]
        jid = command(argv + [str(sub / (name + ".sbatch"))]).split(";")[0]
        if not jid.isdigit():
            raise RuntimeError("Unexpected sbatch response " + jid)
        jobids[name] = jid
        with (sub / "submitted.tsv").open("a") as fh:
            print(
                name,
                jid,
                part,
                node,
                log,
                kind if deps else "",
                ",".join(deps),
                sep="\t",
                file=fh,
            )
        print(
            name,
            "job",
            jid,
            n,
            "task(s)",
            cpus,
            "CPU",
            mem,
            part,
            "/",
            node,
            flush=True,
        )
    print(
        "Each donor is checked independently. Use status for paths, harvest for the report."
    )


def describe(root, done, queue):
    print("Temporary 40x DeepVariant | chimp autosomes | reads + population")
    print("Staging", root)
    for d in DONORS:
        counts = Counter(split(u)[0] for u in done if split(u)[1] == d)
        print(
            d,
            " | ".join(
                f"{s} {counts[s]}/{1 if s in ('gather', 'summary') else 23}"
                for s in TIERS
            ),
        )
        if key("summary", d) in done:
            decision = done[key("summary", d)]["data"]
            print(" ", decision["summary"])
            if decision["pass_qc"]:
                print("  VCF", decision["vcf"])
                print("  Index", decision["index"])
            else:
                print("  Withheld. Inspect", decision["decision_file"])
    bystate = Counter()
    for line in queue:
        fields = line.split("|")
        bystate[fields[2], fields[3]] += 1
    for (state, part), n in bystate.items():
        print(part, state, n)
    for line in [
        s for s in queue if "|SUSPENDED|" in s or "DependencyNeverSatisfied" in s
    ][:6]:
        print(line)
    errs = [p for p in (root / "errors").glob("*.json") if p.stem not in done]
    if errs:
        print(len(errs), "task errors under", root / "errors")
        for p in sorted(errs)[:3]:
            e = load(p)
            print(e["unit"], "job", e.get("job"), e["error"][:300])
    if (root / "submissions").exists():
        last = max((root / "submissions").glob("run_*"), default=None)
        if last:
            print("Last logs", last / "logs")
    if queue:
        print("Temporary run active. No duplicate jobs submitted.")
    elif any((root / "submissions").glob("run_*")) and any(
        key("summary", d) not in done for d in DONORS
    ):
        print(
            "Incomplete. Inspect logs or harvest diagnostics. Launch reuses valid results."
        )


def tsv(rows):
    out = io.StringIO()
    writer = csv.writer(out, delimiter="\t", lineterminator="\n")
    writer.writerows(rows)
    return out.getvalue()


def export(root, done):
    ready = [["donor", "status", "temporary_autosomes_vcf", "csi"]]
    progress = [
        [
            "donor",
            "chromosome",
            "source_x",
            "target_x",
            "fraction",
            "source_mapped",
            "retained_mapped",
            "observed_fraction",
        ]
    ]
    lines = [
        "Provisional chimp autosomes for local phase analysis only.",
        "Use only listed passing VCF paths. Keep phase sets separate.",
        "Downsampling applies to genotyping. Physical phase uses full-depth evidence.",
        "No parental or Hi-C phase. Compare against the original before interpreting changes.",
        "No production, GATK, or nonautosomal data were changed.",
        "",
    ]
    complete = True
    for d in DONORS:
        rec = done.get(key("summary", d))
        if rec:
            data = rec["data"]
            lines.append(data["summary"])
            paths = [data["vcf"], data["index"]] if data["pass_qc"] else ["", ""]
            ready.append([d, data["status"]] + paths)
        else:
            complete = False
            lines.append(d + "   INCOMPLETE")
            ready.append([d, "INCOMPLETE", "", ""])
    for u, v in done.items():
        s, d, c = split(u)
        if s == "call":
            a = v["data"]["sample_stats"]
            progress.append(
                [
                    d,
                    c,
                    a["source_mean_x"],
                    a["target_mean_x"],
                    a["fraction"],
                    a["source_mapped"],
                    a["retained_mapped"],
                    a["observed_fraction"],
                ]
            )
    name = RESULT if complete else RESULT.replace("Results", "Diagnostics")
    folder = Path(
        tempfile.mkdtemp(prefix="review_", dir=checked_dir(root, root / "reports"))
    )
    dest = folder / name
    with zipfile.ZipFile(dest, "x", compression=zipfile.ZIP_DEFLATED) as z:
        z.writestr("README.txt", "\n".join(lines) + "\n")
        z.writestr("donors.tsv", tsv(ready))
        z.writestr("sampling.tsv", tsv(progress))
        for u, rec in done.items():
            z.writestr(
                "units/" + u + ".json", json.dumps(rec, allow_nan=False, indent=1)
            )
        for p in (root / "errors").glob("*.json"):
            if p.stem not in done:
                z.write(p, "errors/" + p.name)
        for sub in (root / "submissions").glob("run_*"):
            for p in [sub / "submitted.tsv", *sub.glob("C*.json")]:
                if p.is_file():
                    z.write(p, sub.name + "/" + p.name)
    print("Report", dest)
    target = Path.home() / name
    if target.exists() or target.is_symlink():
        target = target.with_name(target.stem + "_" + folder.name + ".zip")
    with target.open("xb") as out, dest.open("rb") as source:
        shutil.copyfileobj(source, out)
    print("Return", target)


def run(opt):
    os.environ["TET_PANEL_ROOT"] = str(BASE)
    rows = roster()
    graph = graph_for(rows)
    if opt.action == "plan":
        for d, r in rows.items():
            print(d, r["mean_autosomal_depth_x"] + "x to 40x target | 23 autosomes")
        routes = [CHAR] if opt.node else [CHAR, PIKA]
        print(
            "Planned tasks assuming requested nodes are available. No jobs submitted."
        )
        for name, stage, route, units, kind, deps in plan(graph, {}, routes):
            print(name, len(units), *route, kind if deps else "-", ",".join(deps))
        return
    root = opt.out = opt.out.expanduser().absolute()
    if (
        root.resolve().parent != PARENT.resolve()
        or root.resolve() != root
        or not re.fullmatch("temp_dv40_[a-zA-Z0-9_.-]+", root.name)
    ):
        raise ValueError(
            "Expected a separate temp_dv40_* directory under " + str(PARENT)
        )
    if opt.action != "launch":
        done = inventory(root, graph)
        queue = active(root) if shutil.which("squeue") else []
        describe(root, done, queue)
        if opt.action == "harvest":
            if not (root / ".dv40.lock").is_file():
                raise ValueError("No temporary launch to harvest")
            export(root, done)
        return
    if not all(shutil.which(k) for k in ("sbatch", "squeue", "sinfo", "scontrol")):
        raise RuntimeError("Run launch on ash with Slurm and shared BeeGFS.")
    if (
        opt.max_concurrent < 0
        or opt.call_cpus < 1
        or not all(
            re.fullmatch("[1-9][0-9]*[GgMm]", s) for s in (opt.call_mem, opt.phase_mem)
        )
    ):
        raise ValueError("Invalid resource request")
    if not PARENT.is_dir():
        raise ValueError("Shared work parent missing " + str(PARENT))
    root.mkdir(exist_ok=True)
    lockpath = root / ".dv40.lock"
    if lockpath.is_symlink() or (not lockpath.exists() and any(root.iterdir())):
        raise ValueError("Expected a fresh directory or a previous DV40 run")
    with lockpath.open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        for folder in ("units", "errors", "submissions", "staged"):
            checked_dir(root, root / folder)
        queue = active(root)
        done = inventory(root, graph)
        describe(root, done, queue)
        if queue:
            return
        if len(done) == len(graph):
            print("All tasks finished. See donor decisions and run harvest.")
            return
        routes = routing(opt)
        if PIKA not in routes:
            print("Using char only for this submission.")
        prerequisites(rows, set(graph) - set(done))
        print(
            "BeeGFS filesystem free GiB (quota may be smaller)",
            shutil.disk_usage(root).free // 2**30,
        )
        plans = list(plan(graph, done, routes))
        scheduled = [u for p in plans for u in p[3]]
        if len(set(scheduled)) != len(scheduled) or set(scheduled) != set(graph) - set(
            done
        ):
            raise RuntimeError("Task plan does not match missing work")
        launch(opt, plans)


def main():
    os.umask(0o077)
    if sys.argv[1:2] == ["_task"]:
        worker(Path(sys.argv[2]).resolve(), int(sys.argv[3]))
        return
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument(
        "action",
        choices=("plan", "status", "launch", "harvest"),
        nargs="?",
        default="status",
    )
    ap.add_argument(
        "--out",
        type=Path,
        default=DEFAULT,
        help="Isolated temp_dv40_* directory in " + str(PARENT),
    )
    ap.add_argument("--time", default="7-00:00:00")
    ap.add_argument(
        "--node", choices=["char"], help="Restrict every stage to foreground_b on char"
    )
    ap.add_argument("--call-cpus", type=int, default=8)
    ap.add_argument("--call-mem", default="48G")
    ap.add_argument("--phase-mem", default="64G")
    ap.add_argument(
        "--max-concurrent",
        type=int,
        default=0,
        help="Optional cap per job array (0 for none)",
    )
    try:
        run(ap.parse_args())
    except (OSError, ValueError, RuntimeError, zipfile.BadZipFile) as e:
        sys.exit("STOP  " + str(e))


if __name__ == "__main__":
    main()
