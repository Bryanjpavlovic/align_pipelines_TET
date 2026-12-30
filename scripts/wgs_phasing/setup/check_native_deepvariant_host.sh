#!/bin/bash
# Read-only host inspection, except for creating the requested report directory
# and report. No installation, compilation, activation, sudo, or submission.
set -eo pipefail

DEFAULT_STAGING=/mnt/beegfs/home/b/software_setup/phasing/1.0
OUTPUT_DIR=$DEFAULT_STAGING
while (($#)); do
    case "$1" in
        --output-dir)
            if (($# < 2)); then
                echo 'Missing value for --output-dir' >&2
                exit 2
            fi
            OUTPUT_DIR=$2
            shift 2
            ;;
        -h|--help)
            echo 'Usage: bash check_native_deepvariant_host.sh [--output-dir ABSOLUTE_PATH]'
            echo "Default report: $DEFAULT_STAGING/native_host_report.txt"
            exit 0
            ;;
        *) echo "Unknown argument: $1" >&2; exit 2 ;;
    esac
done
if [[ $OUTPUT_DIR != /* || $OUTPUT_DIR == *$'\n'* || $OUTPUT_DIR == *$'\r'* ]]; then
    echo '--output-dir must be an absolute path without line breaks.' >&2
    exit 2
fi
if ! command -v timeout >/dev/null 2>&1; then
    echo 'Required inspection utility missing: timeout (GNU coreutils).' >&2
    exit 2
fi

# The only writes made by this script are this directory and its report.
mkdir -p -- "$OUTPUT_DIR"
OUTPUT_DIR=$(cd -- "$OUTPUT_DIR" && pwd -P)
export TMPDIR="$OUTPUT_DIR" TMP="$OUTPUT_DIR" TEMP="$OUTPUT_DIR"
REPORT="$OUTPUT_DIR/native_host_report.txt"
PARTIAL=$(mktemp -- "$OUTPUT_DIR/.native_host_report.XXXXXX")
cleanup() { rm -f -- "$PARTIAL"; }
trap cleanup EXIT
trap 'exit 130' INT
trap 'exit 143' TERM

section() { printf '\n%s\n' "$1"; }

# Bound optional version commands and retain failures as diagnostic evidence.
version() {
    local label=$1 result status=0
    shift
    if [[ ! -x $1 ]]; then
        printf '%s: unavailable (%s)\n' "$label" "$1"
        return
    fi
    result=$(timeout 5s "$@" 2>&1) || status=$?
    printf '%s [exit %s]: %s\n' "$label" "$status" "${result%%$'\n'*}"
}

command_path() {
    local name=$1 resolved
    resolved=$(type -P -- "$name") || resolved=''
    if [[ -n $resolved ]]; then
        printf '%s: %s' "$name" "$resolved"
        if [[ -L $resolved ]]; then
            printf ' -> %s' "$(readlink -f -- "$resolved")"
        fi
        printf '\n'
    else
        printf '%s: unavailable on current PATH\n' "$name"
    fi
}

writable_location() {
    local requested=$1 existing=$1
    if [[ $requested == /mnt/beegfs/* && ! -d /mnt/beegfs ]]; then
        printf 'Requested staging: %s\nBeeGFS root /mnt/beegfs: unavailable on this host.\n' "$requested"
        return
    fi
    while [[ ! -e $existing && $existing != / ]]; do
        existing=${existing%/*}
        [[ -n $existing ]] || existing=/
    done
    printf 'Requested staging: %s\nExisting ancestor: %s\n' "$requested" "$existing"
    if [[ -d $existing && -w $existing && -x $existing ]]; then
        echo 'Current-account directory permissions: writable/searchable'
    else
        echo 'Current-account directory permissions: NOT writable/searchable'
    fi
    echo 'Permission inspection does not establish quota or future build capacity.'
    timeout 5s df -hPT -- "$existing" 2>&1 || echo 'Filesystem capacity query unavailable or timed out.'
}

report() {
    echo 'Native DeepVariant host capability report'
    printf 'UTC: %s\nHost: %s\nAccount: %s\n' "$(date -u +%FT%TZ)" "$(hostname -s)" "$(id -un)"
    printf 'Report: %s\n' "$REPORT"
    echo 'Inspection only: no software installation, build, module load, or job submission.'
    echo 'Version availability is evidence for planning; this report is not a build/inference validation.'

    section 'Operating system and hardware'
    if [[ -r /etc/os-release ]]; then
        awk '/^(NAME|VERSION|VERSION_ID|ID|ID_LIKE|PRETTY_NAME)=/' /etc/os-release
    else
        echo '/etc/os-release unavailable'
    fi
    uname -smr
    getconf GNU_LIBC_VERSION 2>&1 || echo 'glibc version unavailable'
    printf 'Current logical CPU allowance: '
    nproc
    if [[ -r /proc/cpuinfo ]]; then
        awk -F ': *' '/^model name/ {print "CPU: " $2; exit}' /proc/cpuinfo
        awk -F ': *' '/^flags/ {n=split($2,a," "); printf "Relevant CPU flags:"; for(i=1;i<=n;i++) if(a[i] ~ /^(avx.*|fma|sse4_1|sse4_2)$/) printf " %s",a[i]; print ""; exit}' /proc/cpuinfo
    fi
    if [[ -r /proc/meminfo ]]; then
        awk '/^(MemTotal|MemAvailable):/ {print}' /proc/meminfo
    fi
    printf 'SLURM_JOB_ID: %s\n' "${SLURM_JOB_ID:-none (login/deployment context)}"

    section 'Compilers and build command availability'
    for tool in gcc g++ clang clang++ cc c++ make cmake pkg-config git curl wget zip unzip patch perl autoconf automake libtool parallel bazel bazelisk java; do
        command_path "$tool"
    done
    for tool in gcc g++ clang clang++; do
        resolved=$(type -P -- "$tool") || resolved=''
        [[ -z $resolved ]] || version "$tool version" "$resolved" --version
    done
    for tool in make cmake pkg-config git parallel; do
        resolved=$(type -P -- "$tool") || resolved=''
        [[ -z $resolved ]] || version "$tool version" "$resolved" --version
    done
    echo 'Bazel/Bazelisk are inspected by path/package only; neither is invoked (avoids implicit downloads/server startup).'
    resolved=$(type -P java) || resolved=''
    [[ -z $resolved ]] || version 'Java version' "$resolved" -XX:-UsePerfData -version

    section 'Installed OS build packages'
    if command -v dpkg-query >/dev/null 2>&1; then
        for package in build-essential gcc g++ clang clang-11 llvm-11 libstdc++-12-dev libgoogle-glog-dev libgtest-dev python3-dev make cmake pkg-config git curl wget zip unzip patch autoconf automake libtool parallel bazel bazel-6.5.0 openjdk-11-jdk openjdk-17-jdk python3.10 python3.10-dev python3.10-venv libboost-graph-dev libssl-dev libcurl4-openssl-dev liblz-dev libbz2-dev liblzma-dev zlib1g-dev; do
            result=$(dpkg-query -W -f='${db:Status-Abbrev} ${Version}' "$package" 2>/dev/null) || result='not installed / unknown to dpkg'
            printf '%s: %s\n' "$package" "$result"
        done
    else
        echo 'dpkg-query unavailable; OS-package inventory skipped.'
    fi
    if command -v pkg-config >/dev/null 2>&1; then
        for package in openssl libcurl zlib liblzma; do
            result=$(timeout 5s pkg-config --modversion "$package" 2>&1) || result="unavailable: ${result%%$'\n'*}"
            printf 'pkg-config %s: %s\n' "$package" "$result"
        done
    fi

    section 'Explicit Miniforge and Python availability'
    version 'Documented mamba' /nvme/software/packages/miniforge3/bin/mamba --version
    version 'Documented Miniforge Python' /nvme/software/packages/miniforge3/bin/python -I -B -c 'import sys; print(sys.version.replace("\n", " ") + "; executable=" + sys.executable)'
    for tool in python python3 python3.10; do
        command_path "$tool"
        resolved=$(type -P -- "$tool") || resolved=''
        [[ -z $resolved ]] || version "$tool runtime" "$resolved" -I -B -c 'import sys; print(sys.version.replace("\n", " ") + "; executable=" + sys.executable)'
    done
    version 'System Python 3.10' /usr/bin/python3.10 -I -B -c 'import sys; print(sys.version.replace("\n", " ") + "; executable=" + sys.executable)'
    echo 'Existing Python 3.10 environment paths (one directory level; not executed):'
    count=0
    for candidate in /nvme/software/envs/*/bin/python3.10; do
        [[ -x $candidate ]] || continue
        printf '  %s\n' "$candidate"
        count=$((count + 1))
        if ((count == 20)); then
            echo '  Path display capped at 20 environments.'
            break
        fi
    done
    ((count > 0)) || echo '  None found.'

    section 'Existing native DeepVariant commands and modules'
    for tool in run_deepvariant make_examples call_variants postprocess_variants; do
        command_path "$tool"
    done
    echo 'Known deployment locations (paths only; no recursive search or execution):'
    count=0
    for candidate in /nvme/software/packages/deepvariant/* /nvme/software/packages/phasing/* /nvme/software/envs/deepvariant* /nvme/software/envs/phasing* /nvme/software/modules/Core/deepvariant/*.lua /nvme/software/modules/Core/phasing/*.lua /nvme/software/modules/Core/wgs2-phase/*.lua; do
        [[ -e $candidate ]] || continue
        printf '  %s\n' "$candidate"
        count=$((count + 1))
        if ((count == 40)); then
            echo '  Path display capped at 40 entries.'
            break
        fi
    done
    ((count > 0)) || echo '  None found.'
    if type module >/dev/null 2>&1; then
        module -t list 2>&1 || echo 'Current module list unavailable.'
        module -t avail deepvariant phasing wgs2-phase 2>&1 || echo 'Selected module listing unavailable.'
    else
        echo 'module command unavailable in this shell; no initialization files sourced.'
    fi

    section 'BeeGFS build staging and report destination'
    writable_location "$DEFAULT_STAGING"
    if [[ $OUTPUT_DIR != "$DEFAULT_STAGING" ]]; then
        printf 'Report override: %s\n' "$OUTPUT_DIR"
    fi
    echo 'Report-directory creation succeeded. No test files were written outside that directory.'
    echo 'Compute-node ABI/CPU compatibility remains to be checked after selecting a native deployment.'
}

report | tee "$PARTIAL"
mv -- "$PARTIAL" "$REPORT"
printf '\nSaved report: %s\n' "$REPORT"
