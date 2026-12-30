#!/usr/bin/env python3
"""Deploy an already compiled native DeepVariant payload; never build software.

This administrator-only operation reads the normal user's BeeGFS build, unpacks
its conda-pack runtime directly into the final prefix, and installs native
wrappers. Actual inference and build-directory cleanup are a separate normal-user
validation step. An incomplete install is retained for a safe retry.
"""
from __future__ import annotations

import argparse
import fcntl
import json
import os
from pathlib import Path
import shlex
import shutil
import socket
import subprocess
import sys
import tarfile

VERSION = "1.10.0"
DEFAULT_STAGING = Path("/mnt/beegfs/home/b/software_setup/phasing/1.0")
DEFAULT_PREFIX = Path("/nvme/software/packages/deepvariant/1.10.0")
DEFAULT_RUNTIME = Path("/nvme/software/envs/deepvariant-1.10.0")
PROGRAMS = ("make_examples", "call_variants", "postprocess_variants")
INCOMPLETE = ".native-install-incomplete.json"


def nonempty(path: Path) -> Path:
    if not path.is_file() or path.stat().st_size == 0:
        raise ValueError(f"Required nonempty file missing: {path}")
    return path


def absolute(value: str | Path, label: str) -> Path:
    path = Path(value).expanduser()
    if not path.is_absolute():
        raise ValueError(f"{label} must be an absolute path: {path}")
    if path.is_symlink():
        raise ValueError(f"{label} must not be a symlink: {path}")
    return path.resolve()


def check_app(app: Path, *, wrappers: bool = False) -> None:
    nonempty(app / "libexec" / "run_deepvariant.py")
    for name in PROGRAMS:
        nonempty(app / "libexec" / name)
        runfiles = app / "libexec" / (name + ".runfiles")
        if not runfiles.is_dir():
            raise ValueError(f"Missing pre-extracted native runfiles: {runfiles}")
        # Catch accidental packaging of build-tree symlinks before installing.
        nonempty(runfiles / "com_google_deepvariant" / "deepvariant" / (name + ".py"))
    model = app / "models" / "wgs"
    nonempty(model / "saved_model.pb")
    metadata = json.loads(nonempty(model / "model.example_info.json").read_text())
    if (metadata.get("version") != VERSION or
            not isinstance(metadata.get("flags_for_calling"), dict)):
        raise ValueError(f"Expected DeepVariant {VERSION} model metadata in {model}")
    nonempty(model / "variables" / "variables.index")
    shards = list((model / "variables").glob("variables.data-*"))
    if not shards:
        raise ValueError(f"SavedModel variable data is missing: {model}")
    for path in shards:
        nonempty(path)
    nonempty(app / "models" / "wgs_small" / "model.keras")
    if wrappers:
        for name in ("run_deepvariant", *PROGRAMS):
            path = nonempty(app / "bin" / name)
            if not os.access(path, os.X_OK):
                raise ValueError(f"Installed wrapper is not executable: {path}")


def check_symlinks(app: Path) -> None:
    for directory, dirs, files in os.walk(app, followlinks=False):
        for name in (*dirs, *files):
            path = Path(directory) / name
            if path.is_symlink():
                target = Path(os.readlink(path))
                if target.is_absolute() or not path.resolve().is_relative_to(app):
                    raise ValueError(f"Native payload contains a nonrelocatable symlink: {path}")


def wrapper_text(app: Path, runtime: Path, program: str) -> str:
    target = "run_deepvariant.py" if program == "run_deepvariant" else program
    return "\n".join([
        "#!/bin/bash",
        "set -eo pipefail",
        "# Explicit task-owned temp is required; never fall back to /tmp.",
        'if [[ -z ${TMPDIR:-} || $TMPDIR != /* || ! -d $TMPDIR ]]; then',
        '    echo "DeepVariant requires an existing absolute task-owned TMPDIR (BeeGFS on this cluster)." >&2',
        "    exit 2",
        "fi",
        'case "$TMPDIR" in /tmp|/tmp/*|/var/tmp|/var/tmp/*|/nvme|/nvme/*)',
        '    echo "DeepVariant temporary writes must use BeeGFS, not OS/local scratch." >&2; exit 2 ;;',
        "esac",
        "unset PYTHONPATH PYTHONHOME RUNFILES_DIR RUNFILES_MANIFEST_FILE RUN_UNDER_RUNFILES",
        "export PYTHONNOUSERSITE=1 PYTHONDONTWRITEBYTECODE=1 TF_USE_LEGACY_KERAS=1",
        'export TMP="$TMPDIR" TEMP="$TMPDIR"',
        'export XDG_CACHE_HOME="$TMPDIR/cache" KERAS_HOME="$TMPDIR/keras"',
        'export TFHUB_CACHE_DIR="$TMPDIR/tfhub" MPLCONFIGDIR="$TMPDIR/matplotlib"',
        'export JAX_COMPILATION_CACHE_DIR="$TMPDIR/jax-cache"',
        "export LD_LIBRARY_PATH=" + shlex.quote(str(runtime / "lib") + ":" +
            str(runtime / "lib/python3.10/site-packages/tensorflow")),
        "export PATH=" + shlex.quote(str(runtime / "bin")) + ':"${PATH:-/usr/bin:/bin}"',
        "exec " + shlex.quote(str(runtime / "bin/python")) + " -B " +
            shlex.quote(str(app / "libexec" / target)) + ' "$@"',
        "",
    ])


def write_wrappers(app: Path, runtime: Path) -> None:
    """Install wrappers for either the user build payload or final deployment."""
    app, runtime = app.resolve(), runtime.resolve()
    (app / "bin").mkdir(parents=True, exist_ok=True)
    for name in ("run_deepvariant", *PROGRAMS):
        destination = app / "bin" / name
        if destination.is_symlink():
            raise ValueError(f"Refusing to replace a wrapper symlink: {destination}")
        destination.write_text(wrapper_text(app, runtime, name))
        destination.chmod(0o755)


def install_marker(path: Path, role: str, prefix: Path, runtime: Path) -> dict:
    return {"kind": "deepvariant-native-deployment", "version": VERSION,
            "role": role, "prefix": str(prefix), "runtime_prefix": str(runtime),
            "directory": str(path)}


def inspect_destination(path: Path, role: str, prefix: Path, runtime: Path) -> bool:
    """Return True for our incomplete install; reject unknown nonempty paths."""
    if path.is_symlink() or (path.exists() and not path.is_dir()):
        raise ValueError(f"Install destination is not an ordinary directory: {path}")
    marker = path / INCOMPLETE
    if marker.is_file():
        observed = json.loads(marker.read_text())
        if observed != install_marker(path, role, prefix, runtime):
            raise ValueError(f"Unrecognized incomplete-install marker: {marker}")
        return True
    if path.is_dir() and any(path.iterdir()):
        raise ValueError(f"Refusing to overwrite a nonempty unrecognized install: {path}")
    return False


def begin_destination(path: Path, role: str, prefix: Path, runtime: Path) -> None:
    ours = inspect_destination(path, role, prefix, runtime)
    if ours:
        # Only this helper's marked, unfinished installation is removed/retried.
        for child in path.iterdir():
            if child.name == INCOMPLETE:
                continue
            if child.is_symlink() or not child.is_dir():
                child.unlink()
            else:
                shutil.rmtree(child)
    path.mkdir(parents=True, exist_ok=True)
    (path / INCOMPLETE).write_text(json.dumps(install_marker(path, role, prefix, runtime),
                                            indent=2) + "\n")


def extract_runtime(archive: Path, runtime: Path) -> None:
    """Extract conda-pack directly into its final prefix, with bounded links."""
    with tarfile.open(archive, "r:gz") as source:
        members = source.getmembers()
        for member in members:
            name = Path(member.name)
            if name.is_absolute() or ".." in name.parts or member.name == INCOMPLETE:
                raise ValueError(f"Unsafe runtime archive member: {member.name}")
            destination = runtime / name
            if not destination.resolve().is_relative_to(runtime):
                raise ValueError(f"Runtime member escapes its prefix: {member.name}")
            if not (member.isfile() or member.isdir() or member.issym() or member.islnk()):
                raise ValueError(f"Unsupported runtime archive member: {member.name}")
            if member.issym() or member.islnk():
                link = Path(member.linkname)
                base = destination.parent if member.issym() else runtime
                if link.is_absolute() or not (base / link).resolve().is_relative_to(runtime):
                    raise ValueError(f"Runtime archive link escapes prefix: {member.name}")
        # Python 3.12's data filter also protects links created by earlier members.
        if hasattr(tarfile, "data_filter"):
            source.extractall(runtime, members=members, filter="data")
        else:
            for member in members:
                destination = runtime / member.name
                if not destination.resolve().is_relative_to(runtime):
                    raise ValueError(f"Runtime extraction traverses external link: {member.name}")
                source.extract(member, runtime)


def runtime_environment(runtime: Path, temporary: Path) -> dict:
    env = os.environ.copy()
    for name in ("PYTHONPATH", "PYTHONHOME", "RUNFILES_DIR", "RUNFILES_MANIFEST_FILE",
                 "RUN_UNDER_RUNFILES"):
        env.pop(name, None)
    env.update(TMPDIR=str(temporary), TMP=str(temporary), TEMP=str(temporary),
               XDG_CACHE_HOME=str(temporary / "cache"), KERAS_HOME=str(temporary / "keras"),
               TFHUB_CACHE_DIR=str(temporary / "tfhub"), MPLCONFIGDIR=str(temporary / "matplotlib"),
               JAX_COMPILATION_CACHE_DIR=str(temporary / "jax-cache"),
               PYTHONNOUSERSITE="1", PYTHONDONTWRITEBYTECODE="1", TF_USE_LEGACY_KERAS="1",
               OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1",
               TF_NUM_INTEROP_THREADS="1", TF_NUM_INTRAOP_THREADS="1",
               LD_LIBRARY_PATH=str(runtime / "lib") + ":" +
                   str(runtime / "lib/python3.10/site-packages/tensorflow"),
               PATH=str(runtime / "bin") + ":" + env.get("PATH", "/usr/bin:/bin"))
    return env


def run_checks(prefix: Path, runtime: Path, temporary: Path) -> None:
    env = runtime_environment(runtime, temporary)
    check = ("import sys, tensorflow as tf, keras, tf_keras; "
             "assert sys.version_info[:2] == (3,10), sys.version; "
             "assert tf.__version__ == '2.16.1', tf.__version__; "
             "assert tf_keras.__version__ == '2.16.0', tf_keras.__version__; "
             "print('Native runtime:', sys.executable, 'TensorFlow', tf.__version__, "
             "'Keras', keras.__version__, 'tf_keras', tf_keras.__version__)")
    subprocess.run([str(runtime / "bin/python"), "-I", "-B", "-c", check],
                   check=True, env=env)
    for name in ("run_deepvariant", *PROGRAMS):
        command = [str(prefix / "bin" / name), "--helpfull"]
        result = subprocess.run(command, text=True, stdout=subprocess.PIPE,
                                stderr=subprocess.STDOUT, env=env)
        expected = "model_type" if name == "run_deepvariant" else "flags"
        if result.returncode not in (0, 1) or expected.lower() not in result.stdout.lower():
            print(result.stdout, file=sys.stderr)
            raise ValueError(f"Native availability check failed: {name} (exit {result.returncode})")
        print(f"Native program available: {prefix / 'bin' / name}", flush=True)
    print("Availability/import checks passed; native inference validation is still required.", flush=True)


def complete_layout(prefix: Path, runtime: Path) -> bool:
    if (prefix / INCOMPLETE).exists() or (runtime / INCOMPLETE).exists():
        return False
    try:
        check_app(prefix, wrappers=True)
        nonempty(runtime / "bin/python")
        for name in ("run_deepvariant", *PROGRAMS):
            # Check the installed runtime/application paths, not a byte identity
            # of our wrapper implementation. Harmless wrapper edits are allowed.
            expected_exec = wrapper_text(prefix, runtime, name).splitlines()[-1]
            if expected_exec not in (prefix / "bin" / name).read_text().splitlines():
                return False
    except (ValueError, OSError, json.JSONDecodeError):
        return False
    return True



def deployment_temporary(staging: Path, prefix: Path, runtime: Path) -> Path:
    # A retry reuses this exact owned directory so success also removes the
    # previous attempt's disposable caches; failed source builds stay separate.
    temporary = staging / "native_deploy_1.10.0"
    marker = temporary / ".deploy-temp-owner.json"
    expected = {"kind": "deepvariant-native-deployment-temp", "version": VERSION,
                "directory": str(temporary), "prefix": str(prefix),
                "runtime_prefix": str(runtime), "uid": os.geteuid()}
    if temporary.is_symlink() or (temporary.exists() and not temporary.is_dir()):
        raise ValueError(f"Deployment temporary directory is not ordinary: {temporary}")
    if marker.is_file():
        if json.loads(marker.read_text()) != expected:
            raise ValueError(f"Unrecognized deployment temp ownership marker: {marker}")
    elif temporary.exists() and any(temporary.iterdir()):
        raise ValueError(f"Refusing to reuse unknown deployment temp contents: {temporary}")
    temporary.mkdir(parents=True, exist_ok=True)
    marker.write_text(json.dumps(expected, indent=2) + "\n")
    return temporary


def deploy(staging: Path, prefix: Path, runtime: Path) -> None:
    work = staging / "deepvariant_1.10.0"
    staging.mkdir(parents=True, exist_ok=True)
    with (staging / "deepvariant_1.10.0.lock").open("a+") as lock:
        try:
            fcntl.flock(lock.fileno(), fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError as exc:
            raise ValueError("Native build/deployment/validation is already running") from exc
        temporary = deployment_temporary(staging, prefix, runtime)
        success = False
        try:
            if complete_layout(prefix, runtime):
                print(f"Reusing existing native installation: {prefix}", flush=True)
                run_checks(prefix, runtime, temporary)
                success = True
                return
            marker = json.loads(nonempty(work / ".setup-owner.json").read_text())
            if (work.is_symlink() or work.resolve() != work or
                    marker.get("kind") != "deepvariant-source-build" or
                    marker.get("version") != VERSION or
                    marker.get("work_dir") != str(work) or
                    not isinstance(marker.get("uid"), int) or marker["uid"] == 0 or
                    work.stat().st_uid != marker["uid"]):
                raise ValueError(f"Invalid normal-user build ownership marker: {work}")
            app, archive = work / "app", nonempty(work / "runtime.tar.gz")
            if app.is_symlink():
                raise ValueError(f"Native app payload must not be a symlink: {app}")
            check_app(app)
            check_symlinks(app)
            if (app / INCOMPLETE).exists():
                raise ValueError(f"Build payload must not contain deployment ownership state: {app}")
            # Inspect both destinations before changing either.
            inspect_destination(prefix, "app", prefix, runtime)
            inspect_destination(runtime, "runtime", prefix, runtime)
            begin_destination(prefix, "app", prefix, runtime)
            begin_destination(runtime, "runtime", prefix, runtime)
            extract_runtime(archive, runtime)
            env = runtime_environment(runtime, temporary)
            subprocess.run([str(nonempty(runtime / "bin/python")), "-I", "-B",
                            str(nonempty(runtime / "bin/conda-unpack"))], check=True, env=env)
            shutil.copytree(app, prefix, symlinks=True, dirs_exist_ok=True)
            write_wrappers(prefix, runtime)
            check_app(prefix, wrappers=True)
            run_checks(prefix, runtime, temporary)
            (prefix / INCOMPLETE).unlink()
            (runtime / INCOMPLETE).unlink()
            success = True
            print(f"Deployed native DeepVariant {VERSION}: {prefix}", flush=True)
            print(f"Isolated Python runtime: {runtime}", flush=True)
            print("Run normal-user native inference validation before cleaning the build tree.", flush=True)
        finally:
            if success:
                shutil.rmtree(temporary)
            else:
                print(f"Deployment failed; retained diagnostics/temp: {temporary}", file=sys.stderr)
                print("The normal-user build and any marked incomplete installation were retained.",
                      file=sys.stderr)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--staging-root", type=Path, default=DEFAULT_STAGING)
    parser.add_argument("--prefix", type=Path, default=DEFAULT_PREFIX)
    parser.add_argument("--runtime-prefix", type=Path, default=DEFAULT_RUNTIME)
    args = parser.parse_args()
    try:
        if os.geteuid() != 0 or socket.gethostname().split(".")[0] != "ash":
            raise ValueError("Run this final deployment in the administrator session on ash")
        if os.environ.get("SLURM_JOB_ID"):
            raise ValueError("Software deployment must not run in a production SLURM job")
        staging = absolute(args.staging_root, "staging root")
        prefix = absolute(args.prefix, "package prefix")
        runtime = absolute(args.runtime_prefix, "runtime prefix")
        if not staging.is_relative_to(Path("/mnt/beegfs")):
            raise ValueError("All deployment temp/cache staging must be on BeeGFS")
        if (prefix == runtime or prefix.is_relative_to(runtime) or runtime.is_relative_to(prefix)
                or staging.is_relative_to(prefix) or prefix.is_relative_to(staging)
                or staging.is_relative_to(runtime) or runtime.is_relative_to(staging)):
            raise ValueError("Staging, package and runtime prefixes must be separate directories")
        for path in (prefix, runtime):
            if not path.is_relative_to(Path("/nvme/software")):
                raise ValueError(f"Final software prefix must be under /nvme/software: {path}")
        deploy(staging, prefix, runtime)
    except (ValueError, OSError, subprocess.CalledProcessError, tarfile.TarError) as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
