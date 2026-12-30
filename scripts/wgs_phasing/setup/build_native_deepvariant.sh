#!/bin/bash
# Deliberate native software build on ash, as the normal build user.
# Never invoked by a production workflow; deployment is a separate operation.
set -euo pipefail
umask 022

STAGING_ROOT=/mnt/beegfs/home/b/software_setup/phasing/1.0
JOBS=8
MEM_GB=48
MAMBA=/nvme/software/packages/miniforge3/bin/mamba
while (($#)); do
    case "$1" in
        --staging-root) STAGING_ROOT=$2; shift 2 ;;
        --jobs) JOBS=$2; shift 2 ;;
        --mem-gb) MEM_GB=$2; shift 2 ;;
        --mamba) MAMBA=$2; shift 2 ;;
        *) echo "Unknown argument: $1" >&2; exit 2 ;;
    esac
done
[[ $EUID != 0 ]] || { echo 'Compile as the normal build user, not root.' >&2; exit 2; }
[[ -z ${SLURM_JOB_ID:-} ]] || { echo 'This is separate software maintenance, not a production job.' >&2; exit 2; }
[[ $(hostname -s) == ash ]] || { echo 'Build this shared installation on ash.' >&2; exit 2; }
[[ $JOBS =~ ^[1-9][0-9]*$ && $MEM_GB =~ ^[1-9][0-9]*$ ]] || { echo 'Positive integer jobs/memory required.' >&2; exit 2; }
[[ $STAGING_ROOT == /mnt/beegfs/* && $STAGING_ROOT != *[[:space:]]* ]] || { echo 'Build staging must be an absolute BeeGFS path without whitespace.' >&2; exit 2; }
[[ -x $MAMBA ]] || { echo "Missing documented mamba executable: $MAMBA" >&2; exit 2; }
SETUP_DIR=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)
module purge
module load miniforge/3
module list 2>&1
mkdir -p -- "$STAGING_ROOT"
STAGING_ROOT=$(cd -- "$STAGING_ROOT" && pwd -P)
[[ $STAGING_ROOT == /mnt/beegfs/* ]] || { echo 'Resolved staging must remain on BeeGFS.' >&2; exit 2; }
exec 9>"$STAGING_ROOT/deepvariant_1.10.0.lock"
flock -n 9 || { echo 'Another build/deploy/validation is using this setup.' >&2; exit 2; }
WORK="$STAGING_ROOT/deepvariant_1.10.0"
LOG_DIR="$STAGING_ROOT/logs/deepvariant_1.10.0"
mkdir -p -- "$LOG_DIR"
LOG=$(mktemp -- "$LOG_DIR/build.XXXXXXXX.log")
exec 3>&1 4>&2
exec > >(tee -a "$LOG") 2>&1
LOG_PID=$!
finish() {
    local status=$? log_status=0
    trap - EXIT
    exec 1>&3 2>&4
    exec 3>&- 4>&-
    wait "$LOG_PID" || log_status=$?
    if ((status == 0 && log_status != 0)); then status=$log_status; fi
    if ((status)); then
        echo "Build failed ($status). Retained resumable state: $WORK; log: $LOG" >&2
    else
        echo "Build prepared. Retained for deployment/validation: $WORK; log: $LOG"
    fi
    exit "$status"
}
trap finish EXIT
trap 'exit 130' INT
trap 'exit 143' TERM

# This ownership marker authorizes only later cleanup of this one setup tree.
# It is not a workflow receipt, source hash, or data-validation gate.
/nvme/software/packages/miniforge3/bin/python -I -B - "$WORK" <<'PY'
import json, os, pathlib, sys
work = pathlib.Path(sys.argv[1])
if work.is_symlink():
    raise SystemExit('Build directory must not be a symlink')
marker = work / '.setup-owner.json'
expected = dict(kind='deepvariant-source-build', version='1.10.0', uid=os.getuid(), work_dir=str(work))
if marker.is_file():
    if json.loads(marker.read_text()) != expected:
        raise SystemExit('Existing setup belongs to a different path/user/build')
elif work.exists() and any(work.iterdir()):
    raise SystemExit('Refusing to claim a nonempty unrecognized build directory')
else:
    work.mkdir(parents=True, exist_ok=True)
    marker.write_text(json.dumps(expected, indent=2) + '\n')
PY

mkdir -p "$WORK"/{tmp,downloads,cache,config,share,src,build/bin,bazel}
cd -- "$WORK"
export TMPDIR="$WORK/tmp" TMP="$WORK/tmp" TEMP="$WORK/tmp"
export XDG_CACHE_HOME="$WORK/cache" XDG_CONFIG_HOME="$WORK/config" XDG_DATA_HOME="$WORK/share"
export PIP_CACHE_DIR="$WORK/cache/pip" PIP_CONFIG_FILE=/dev/null
export CONDA_PKGS_DIRS="$WORK/cache/conda" MAMBA_ROOT_PREFIX="$WORK/cache/mamba"
export KERAS_HOME="$WORK/cache/keras" TFHUB_CACHE_DIR="$WORK/cache/tfhub"
export JAX_COMPILATION_CACHE_DIR="$WORK/cache/jax" MPLCONFIGDIR="$WORK/cache/matplotlib"
export PYTHONNOUSERSITE=1 PYTHONDONTWRITEBYTECODE=1
unset PYTHONPATH PYTHONHOME LD_LIBRARY_PATH RUNFILES_DIR RUNFILES_MANIFEST_FILE RUN_UNDER_RUNFILES
export JAVA_TOOL_OPTIONS="-Djava.io.tmpdir=$TMPDIR -XX:-UsePerfData"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export TF_NUM_INTEROP_THREADS=1 TF_NUM_INTRAOP_THREADS=1 TF_USE_LEGACY_KERAS=1
RUNTIME="$WORK/runtime_env"
TOOLCHAIN="$WORK/toolchain_env"
make_env() {
    local env=$1; shift
    if [[ -f $env/conda-meta/history ]]; then
        "$MAMBA" install --yes --prefix "$env" --override-channels --strict-channel-priority -c conda-forge "$@"
    else
        "$MAMBA" create --yes --prefix "$env" --override-channels --strict-channel-priority -c conda-forge "$@"
    fi
}
make_env "$RUNTIME" 'python=3.10' pip 'libgcc-ng=12' 'libstdcxx-ng=12' conda-pack zlib bzip2 xz
make_env "$TOOLCHAIN" 'gcc_linux-64=12' 'gxx_linux-64=12' 'libgcc-ng=12' 'libstdcxx-ng=12' \
    'sysroot_linux-64=2.17' 'bazel=6.5.0' 'cmake=3.28' make pkg-config patch unzip zip \
    git curl autoconf automake libtool patchelf zlib bzip2 xz 'libboost-headers=1.85'

"$RUNTIME/bin/python" -m pip install --no-compile --only-binary=:all: --no-binary=intervaltree -r "$SETUP_DIR/deepvariant_runtime_requirements.txt"
"$RUNTIME/bin/python" -m pip install --no-compile --only-binary=:all: -r "$SETUP_DIR/deepvariant_small_model_requirements.txt"
"$RUNTIME/bin/python" "$SETUP_DIR/check_deepvariant_runtime.py"

export PATH="$WORK/build/bin:$RUNTIME/bin:$TOOLCHAIN/bin:/usr/bin:/bin"
export CC="$TOOLCHAIN/bin/x86_64-conda-linux-gnu-gcc"
export CXX="$TOOLCHAIN/bin/x86_64-conda-linux-gnu-g++"
export AR="$TOOLCHAIN/bin/x86_64-conda-linux-gnu-ar"
export RANLIB="$TOOLCHAIN/bin/x86_64-conda-linux-gnu-ranlib"
export GCC_HOST_COMPILER_PATH="$CC"
JAVA_EXECUTABLE=$(readlink -f -- "$TOOLCHAIN/bin/java")
[[ $JAVA_EXECUTABLE == "$TOOLCHAIN/"* && -x $JAVA_EXECUTABLE ]] || { echo "Toolchain Java is missing or resolves outside its environment" >&2; exit 2; }
export JAVA_HOME="$(dirname -- "$(dirname -- "$JAVA_EXECUTABLE")")"
for header in zlib.h bzlib.h lzma.h; do
    [[ -f $TOOLCHAIN/include/$header ]] || { echo "Required native development header missing: $TOOLCHAIN/include/$header" >&2; exit 2; }
done
export C_INCLUDE_PATH="$TOOLCHAIN/include" CPLUS_INCLUDE_PATH="$TOOLCHAIN/include"
export LD_LIBRARY_PATH="$RUNTIME/lib:$RUNTIME/lib/python3.10/site-packages/tensorflow"
for pair in "gcc:$CC" "cc:$CC" "g++:$CXX" "c++:$CXX"; do
    name=${pair%%:*}; target=${pair#*:}
    { printf '#!/bin/bash\n'; printf 'exec %q "$@"\n' "$target"; } > "$WORK/build/bin/$name"
    chmod 755 "$WORK/build/bin/$name"
done
# Intercept even configure-time `bazel version` calls so they cannot create
# a home-directory cache or Java performance files under the OS temp directory.
{
    printf '#!/bin/bash\n'
    printf 'exec %q --batch --nosystem_rc --nohome_rc --output_user_root=%q --output_base=%q --server_javabase=%q --host_jvm_args=%q "$@"\n' \
        "$TOOLCHAIN/bin/bazel" "$WORK/bazel" "$WORK/bazel/output" "$JAVA_HOME" "-Djava.io.tmpdir=$TMPDIR"
} > "$WORK/build/bin/bazel"
chmod 755 "$WORK/build/bin/bazel"
"$RUNTIME/bin/python" "$SETUP_DIR/prepare_deepvariant_source.py" prepare \
    --source-root "$WORK/src" --download-dir "$WORK/downloads" --tmp-dir "$TMPDIR" \
    --python "$RUNTIME/bin/python" --clif-root "$WORK/build/clif_empty"

"$TOOLCHAIN/bin/cmake" -S "$WORK/src/abseil" -B "$WORK/build/abseil" \
    -DCMAKE_C_COMPILER="$CC" -DCMAKE_CXX_COMPILER="$CXX" \
    -DCMAKE_INSTALL_PREFIX="$WORK/build/abseil_install" -DCMAKE_BUILD_TYPE=Release \
    -DCMAKE_POSITION_INDEPENDENT_CODE=ON -DCMAKE_CXX_STANDARD=17 \
    -DABSL_PROPAGATE_CXX_STD=ON -DABSL_BUILD_TESTING=OFF -DBUILD_TESTING=OFF -DBUILD_SHARED_LIBS=OFF
"$TOOLCHAIN/bin/cmake" --build "$WORK/build/abseil" --parallel "$JOBS"
"$TOOLCHAIN/bin/cmake" --install "$WORK/build/abseil"

export PYTHON_BIN_PATH="$RUNTIME/bin/python"
export PYTHON_LIB_PATH="$RUNTIME/lib/python3.10/site-packages"
export USE_DEFAULT_PYTHON_LIB_PATH=1 TF_NEED_CLANG=0 TF_NEED_CUDA=0 TF_NEED_ROCM=0
export TF_NEED_TENSORRT=0 TF_NEED_OPENCL_SYCL=0 TF_NEED_MPI=0 TF_SET_ANDROID_WORKSPACE=0
export TF_CONFIGURE_IOS=0 CC_OPT_FLAGS='-march=corei7' TF_ENABLE_XLA=1
cd -- "$WORK/src/tensorflow"
printf '\n' | ./configure
cd -- "$WORK/src/deepvariant"
TF_CFLAGS_TEXT=$("$RUNTIME/bin/python" -c 'import tensorflow as tf; print("\n".join(tf.sysconfig.get_compile_flags()))')
TF_LFLAGS_TEXT=$("$RUNTIME/bin/python" -c 'import tensorflow as tf; print("\n".join(tf.sysconfig.get_link_flags()))')
mapfile -t TF_CFLAGS <<< "$TF_CFLAGS_TEXT"
mapfile -t TF_LFLAGS <<< "$TF_LFLAGS_TEXT"
"$CXX" -std=c++17 -shared deepvariant/stream_examples_kernel.cc deepvariant/stream_examples_ops.cc \
    -o deepvariant/examples_from_stream.so -fPIC -I. -I"$WORK/build/abseil_install/include" \
    -I"$TOOLCHAIN/include" "${TF_CFLAGS[@]}" "${TF_LFLAGS[@]}" \
    -D_GLIBCXX_USE_CXX11_ABI=1 -DEIGEN_MAX_ALIGN_BYTES=64 -O2

BAZEL_ARGS=(build -c opt --jobs="$JOBS" --local_cpu_resources="$JOBS" --local_ram_resources="$((MEM_GB * 1024))"
    --repository_cache="$WORK/cache/bazel_repositories" --disk_cache= --sandbox_base="$WORK/bazel/sandbox"
    --spawn_strategy=local --genrule_strategy=local --build_python_zip
    --copt=-march=corei7 --copt=-Wno-sign-compare --copt=-Wno-write-strings
    --copt=-I"$TOOLCHAIN/include" --copt=-I"$WORK/build/abseil_install/include"
    --linkopt=-L"$RUNTIME/lib" --java_runtime_version=remotejdk_11)
for name in PATH CC CXX AR RANLIB LD_LIBRARY_PATH C_INCLUDE_PATH CPLUS_INCLUDE_PATH \
    PYTHON_BIN_PATH PYTHON_LIB_PATH PYTHONNOUSERSITE PYTHONDONTWRITEBYTECODE TF_USE_LEGACY_KERAS \
    TMPDIR TMP TEMP XDG_CACHE_HOME XDG_CONFIG_HOME XDG_DATA_HOME JAVA_TOOL_OPTIONS \
    KERAS_HOME TFHUB_CACHE_DIR JAX_COMPILATION_CACHE_DIR MPLCONFIGDIR; do
    BAZEL_ARGS+=("--action_env=$name=${!name}" "--repo_env=$name=${!name}")
done
bazel "${BAZEL_ARGS[@]}" //deepvariant:make_examples //deepvariant:call_variants \
    //deepvariant:postprocess_variants //:licenses_zip
"$RUNTIME/bin/python" "$SETUP_DIR/prepare_deepvariant_source.py" package \
    --source-root "$WORK/src" --app-dir "$WORK/app" --tmp-dir "$TMPDIR" --patchelf "$TOOLCHAIN/bin/patchelf"
"$RUNTIME/bin/python" "$SETUP_DIR/prepare_deepvariant_source.py" models \
    --app-dir "$WORK/app" --download-dir "$WORK/downloads"
"$RUNTIME/bin/python" "$SETUP_DIR/check_deepvariant_runtime.py" --models "$WORK/app/models"
"$RUNTIME/bin/python" - "$SETUP_DIR" "$WORK/app" "$RUNTIME" <<'PY'
import pathlib, subprocess, sys
setup, app, runtime = map(pathlib.Path, sys.argv[1:])
sys.path.insert(0, str(setup))
from deploy_native_deepvariant import write_wrappers
write_wrappers(app, runtime)
for name in ('run_deepvariant', 'make_examples', 'call_variants', 'postprocess_variants'):
    result = subprocess.run([str(app/'bin'/name), '--helpfull'], text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    print(result.stdout)
    if result.returncode not in (0, 1) or '--' not in result.stdout or 'Traceback (most recent call last)' in result.stdout:
        raise SystemExit(f'Native {name} import/help failed ({result.returncode})')
PY
"$RUNTIME/bin/conda-pack" --prefix "$RUNTIME" --output "$WORK/runtime.partial.tar.gz" --force
mv -- "$WORK/runtime.partial.tar.gz" "$WORK/runtime.tar.gz"
echo 'Native source compilation and import checks finished; real installed calling validation is still required.'
echo "Ready for separate administrator deployment from $WORK."
echo 'After deployment, run validate_native_deepvariant.py as the normal build user; successful validation removes this owned build tree.'
