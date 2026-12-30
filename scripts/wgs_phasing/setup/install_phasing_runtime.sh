#!/bin/bash
# Separate software deployment on ash. Never invoked by a production workflow.
set -euo pipefail
umask 022

PREFIX=/nvme/software/packages/phasing/1.0
ENV_ROOT=/nvme/software/envs
MODULE_ROOT=/nvme/software/modules/Core
STAGING_ROOT=/mnt/beegfs/home/b/software_setup/phasing/1.0
MAMBA=/nvme/software/packages/miniforge3/bin/mamba
DEEPVARIANT_ROOT=/nvme/software/packages/deepvariant/1.10.0
DEEPVARIANT_RUNTIME=/nvme/software/envs/deepvariant-1.10.0
SETUP_DIR=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)
while (($#)); do
    case "$1" in
        --prefix) PREFIX=$2; shift 2 ;;
        --env-root) ENV_ROOT=$2; shift 2 ;;
        --module-root) MODULE_ROOT=$2; shift 2 ;;
        --staging-root) STAGING_ROOT=$2; shift 2 ;;
        --mamba) MAMBA=$2; shift 2 ;;
        --deepvariant-root) DEEPVARIANT_ROOT=$2; shift 2 ;;
        --deepvariant-runtime) DEEPVARIANT_RUNTIME=$2; shift 2 ;;
        *) echo "Unknown argument: $1" >&2; exit 2 ;;
    esac
done
[[ $EUID == 0 ]] || { echo "Run final shared deployment in the administrator session; run the source build as the normal user first." >&2; exit 2; }
if [[ -n ${SLURM_JOB_ID:-} ]]; then
    echo 'Run this deployment script on ash, outside a production SLURM job.' >&2
    exit 2
fi
if [[ $(hostname -s) != ash ]]; then
    echo 'Shared software is deployed on ash and replicated by the site; run this script on ash.' >&2
    exit 2
fi
for path in "$PREFIX" "$ENV_ROOT" "$MODULE_ROOT" "$STAGING_ROOT" "$MAMBA" "$DEEPVARIANT_ROOT" "$DEEPVARIANT_RUNTIME"; do
    [[ $path == /* ]] || { echo "Absolute path required: $path" >&2; exit 2; }
done
[[ $STAGING_ROOT == /mnt/beegfs/* ]] || { echo 'Setup staging must be on BeeGFS.' >&2; exit 2; }
[[ -x $MAMBA ]] || { echo "Missing documented Miniforge mamba: $MAMBA" >&2; exit 2; }
mkdir -p "$STAGING_ROOT/logs"
exec 8>"$STAGING_ROOT/phasing_tools.lock"
flock -n 8 || { echo 'Phasing tools deployment is already running.' >&2; exit 2; }
SETUP_RUN="$STAGING_ROOT/phasing_tools"
"/nvme/software/packages/miniforge3/bin/python" -I -B - "$SETUP_RUN" <<'PY'
import json, pathlib, sys
work = pathlib.Path(sys.argv[1])
if work.is_symlink():
    raise SystemExit('Phasing setup work must not be a symlink')
marker = work / '.setup-owner.json'
expected = {'kind': 'phasing-tools-deployment', 'version': '1.0', 'work_dir': str(work)}
if marker.is_file():
    if marker.is_symlink() or json.loads(marker.read_text()) != expected:
        raise SystemExit('Phasing setup directory ownership marker does not match')
elif work.exists() and any(work.iterdir()):
    raise SystemExit('Refusing to claim a nonempty unrecognized setup directory')
else:
    work.mkdir(parents=True, exist_ok=True)
    marker.write_text(json.dumps(expected) + '\n')
PY
LOG_DIR=$(mktemp -d -- "$STAGING_ROOT/logs/phasing_tools.XXXXXXXX")
SETUP_LOG="$LOG_DIR/setup.log"
: > "$SETUP_LOG"
exec 3>&1 4>&2
exec > >(tee -a "$SETUP_LOG") 2>&1
LOG_PID=$!
finish() {
    local status=$? log_status=0
    trap - EXIT
    # Close the tee input and wait for all buffered log output before cleanup.
    exec 1>&3 2>&4
    exec 3>&- 4>&-
    wait "$LOG_PID" || log_status=$?
    if ((status == 0 && log_status != 0)); then
        status=$log_status
    fi
    if ((status == 0)); then
        # SETUP_RUN is the validated setup-owned directory, never a shared root.
        if rm -rf -- "$SETUP_RUN"; then
            echo "Removed this setup's temporary files and package caches. Log: $SETUP_LOG"
        else
            status=$?
            echo "Cleanup failed (status $status); inspect $SETUP_RUN; log: $SETUP_LOG" >&2
        fi
    else
        echo "Setup/logging failed (status $status); retained work: $SETUP_RUN; log: $SETUP_LOG" >&2
    fi
    exit "$status"
}
trap finish EXIT
trap 'exit 130' INT
trap 'exit 143' TERM
mkdir -p "$PREFIX/bin" "$PREFIX/libexec" "$SETUP_RUN/tmp" "$MODULE_ROOT/phasing"
export TMPDIR="$SETUP_RUN/tmp"
export TMP="$TMPDIR" TEMP="$TMPDIR"
export XDG_CACHE_HOME="$SETUP_RUN/cache"
export PIP_CACHE_DIR="$SETUP_RUN/pip-cache"
export MAMBA_ROOT_PREFIX="$SETUP_RUN/mamba-root"
export CONDA_PKGS_DIRS="$SETUP_RUN/conda-pkgs"

"/nvme/software/packages/miniforge3/bin/python" -I -B "$SETUP_DIR/deploy_native_deepvariant.py" \
    --staging-root "$STAGING_ROOT" --prefix "$DEEPVARIANT_ROOT" --runtime-prefix "$DEEPVARIANT_RUNTIME"

# Separate ABI environments avoid forcing SHAPEIT5's HTSlib 1.21, Somalier's
# HTSlib 1.25, and the validated mapping-compatible HTSlib 1.20 into one solve.
# No environment activation is used. Every wrapper execs its own absolute binary.
make_env() {
    local name=$1
    shift
    local env="$ENV_ROOT/phasing-1.0-$name"
    if [[ -f $env/conda-meta/history ]]; then
        "$MAMBA" install --yes --prefix "$env" --override-channels --strict-channel-priority -c conda-forge -c bioconda "$@"
    else
        "$MAMBA" create --yes --prefix "$env" --override-channels --strict-channel-priority -c conda-forge -c bioconda "$@"
    fi
}
make_env python 'python=3.11' 'whatshap=2.8' 'pysam=0.24.1'
make_env hts 'samtools=1.20' 'bcftools=1.20' 'htslib=1.20' 'parallel'
make_env shapeit 'shapeit5=5.1.1=h34261f4_2'
make_env somalier 'somalier=0.3.7=h5205c93_0'
make_env verifybamid 'verifybamid2=2.0.3=hc004090_0'
make_env mosdepth 'htslib=1.24'

wrapper() {
    local public_name=$1
    local env_name=$2
    local executable=$3
    local target="$ENV_ROOT/phasing-1.0-$env_name/bin/$executable"
    [[ -x $target ]] || { echo "Expected executable missing after deployment: $target" >&2; exit 1; }
    # %q produces shell quoting, including paths containing whitespace.
    { printf '#!/bin/bash\nunset PYTHONPATH PYTHONHOME\nexport PYTHONNOUSERSITE=1\n'; printf 'exec %q "$@"\n' "$target"; } > "$PREFIX/bin/$public_name"
    chmod 755 "$PREFIX/bin/$public_name"
}
wrapper python python python
wrapper python3 python python
wrapper whatshap python whatshap
wrapper samtools hts samtools
wrapper bcftools hts bcftools
wrapper bgzip hts bgzip
wrapper tabix hts tabix
wrapper parallel hts parallel
wrapper phase_common shapeit SHAPEIT5_phase_common
wrapper phase_rare shapeit SHAPEIT5_phase_rare
wrapper ligate shapeit SHAPEIT5_ligate
wrapper somalier somalier somalier
wrapper VerifyBamID verifybamid verifybamid2

# The current upstream release reduces interval/coverage memory; Bioconda has
# not packaged 0.3.15 yet. Its release binary loads libhts from a private env.
"$ENV_ROOT/phasing-1.0-python/bin/python" - "$PREFIX/libexec/mosdepth-0.3.15" "$SETUP_RUN/mosdepth-0.3.15.download" <<'PY'
import os, pathlib, shutil, sys, urllib.request
target, staging = map(pathlib.Path, sys.argv[1:])
# Download in the setup-owned BeeGFS directory, never the installed software tree.
urllib.request.urlretrieve('https://github.com/brentp/mosdepth/releases/download/v0.3.15/mosdepth', staging)
os.chmod(staging, 0o755)
try:
    shutil.copyfile(staging, target)
    os.chmod(target, 0o755)
except BaseException:
    # Never leave an incomplete installed binary to be reused by a later run.
    target.unlink(missing_ok=True)
    raise
PY
{
    printf '#!/bin/bash\n'
    printf 'export LD_LIBRARY_PATH=%q${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}\n' "$ENV_ROOT/phasing-1.0-mosdepth/lib"
    printf 'exec %q "$@"\n' "$PREFIX/libexec/mosdepth-0.3.15"
} > "$PREFIX/bin/mosdepth"
chmod 755 "$PREFIX/bin/mosdepth"

# Check the native phasing/QC tools. DeepVariant was installed from the normal
# user's compiled payload above; no compilation takes place in this administrator step.
"$ENV_ROOT/phasing-1.0-python/bin/python" - "$PREFIX" "$LOG_DIR" <<'PY'
import pathlib, subprocess, sys
prefix, staging = map(pathlib.Path, sys.argv[1:])
checks = [
    ('shapeit', 'SHAPEIT5', [str(prefix/'bin/phase_common'), '--help']),
    ('somalier', 'somalier', [str(prefix/'bin/somalier'), '--help']),
    ('verifybamid', 'Version:2.0.3', [str(prefix/'bin/VerifyBamID'), '--help']),
]
for name, expected, command in checks:
    result = subprocess.run(command, text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    (staging/f'{name}-help.txt').write_text(result.stdout)
    # Several tools use exit 1 for a successful help request. Require recognizable
    # actual help plus one of these documented CLI conventions, not any failure.
    if result.returncode not in (0, 1) or expected not in result.stdout:
        raise SystemExit(f'{name} runtime check failed ({result.returncode}); inspect {staging}/{name}-help.txt')
PY
"$PREFIX/bin/python" -c 'import pysam, whatshap; print("pysam", pysam.__version__)'
"$PREFIX/bin/bcftools" --version
"$PREFIX/bin/samtools" --version
"$PREFIX/bin/whatshap" --version
"$PREFIX/bin/mosdepth" --version

# Paths are passed through Python's JSON encoder, which is also valid for these
# Lua string values; no shell interpolation of user paths inside Lua code.
"$ENV_ROOT/phasing-1.0-python/bin/python" - "$PREFIX" "$MODULE_ROOT/phasing/1.0.lua" "$DEEPVARIANT_ROOT" <<'PY'
import json, pathlib, sys
prefix, target, deepvariant = sys.argv[1:]
pathlib.Path(target).write_text('''help([[Native variant calling, phasing and QC tools. Separate source build and deployment; no installs in jobs.]])
whatis("Name: phasing")
whatis("Version: 1.0")
prereq("miniforge/3")
local base = ''' + json.dumps(prefix) + '''
prepend_path("PATH", pathJoin(base, "bin"))
local deepvariant = ''' + json.dumps(deepvariant) + '''
prepend_path("PATH", pathJoin(deepvariant, "bin"))
setenv("PHASING_HOME", base)
setenv("DEEPVARIANT_ROOT", deepvariant)
''')
PY
echo 'Deployed native phasing/QC module phasing/1.0.'
echo 'Native DeepVariant deployed from the source-built payload. Run normal-user inference validation/cleanup next.'
echo 'Wait for site lsyncd replication to eligible compute nodes before submitting the workflow.'
