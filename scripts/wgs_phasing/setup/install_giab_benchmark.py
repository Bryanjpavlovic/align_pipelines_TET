#!/usr/bin/env python3
"""Prepare, then separately deploy the native RTG Tools module on ash.

Run --prepare with a module-provided Python as the normal account. Run --deploy
separately with administrator permissions and the same script. Production jobs
never invoke this installer. No Conda environment or existing module is changed.
"""
from __future__ import annotations

import argparse
from datetime import datetime, timezone
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import urllib.request
import zipfile

VERSION = '3.13'
URL = 'https://github.com/RealTimeGenomics/rtg-tools/releases/download/3.13/rtg-tools-3.13-nojre.zip'
SIZE = 9048648
# SHA256 of the official release bytes fetched on 2026-11-18; not a signature.
SHA256 = 'bc5c6badb07d7e20d1c5c557bd6d571a022bbd9f58fa1e3840bcff9431a18f96'
STAGING = Path('/mnt/beegfs/home/b/software_setup/rtg-tools/3.13')
PREFIX = Path('/nvme/software/packages/rtg-tools/3.13')
MODULE = Path('/nvme/software/modules/Core/rtg-tools/3.13.lua')
OWNER = '.giab_rtg_setup.json'


def atomic_json(path, value):
    partial = path.with_name(path.name + '.partial')
    partial.write_text(json.dumps(value, indent=2) + '\n')
    partial.chmod(0o644)
    partial.replace(path)


def checked_archive(path):
    if path.stat().st_size != SIZE:
        raise ValueError(f'Wrong release size: {path}')
    digest = hashlib.sha256(path.read_bytes()).hexdigest()
    if digest != SHA256:
        raise ValueError(f'Wrong release SHA256: {path}; observed {digest}')


def owned_work(staging, create=False):
    work = staging / 'work'
    marker = work / OWNER
    if work.exists():
        if work.is_symlink() or not marker.is_file():
            raise ValueError(f'Refusing unowned setup directory: {work}')
        if json.loads(marker.read_text()) != {'version': VERSION, 'url': URL}:
            raise ValueError(f'Setup ownership differs: {marker}')
    elif create:
        work.mkdir(parents=True)
        atomic_json(marker, {'version': VERSION, 'url': URL})
    else:
        raise ValueError(f'No prepared setup work: {work}; run --prepare first')
    return work


def environment(temporary):
    temporary.mkdir(parents=True, exist_ok=True)
    env = os.environ.copy()
    env.update(TMPDIR=str(temporary), TMP=str(temporary), TEMP=str(temporary),
               JAVA_TOOL_OPTIONS=f'-XX:-UsePerfData -Djava.io.tmpdir={temporary}',
               GIAB_RTG_MEM='512M', SLURM_CPUS_PER_TASK='1')
    return env


def run(argv, *, env, cwd, log, allowed=(0,)):
    print('+ ' + ' '.join(map(str, argv)), flush=True)
    result = subprocess.run(list(map(str, argv)), env=env, cwd=cwd,
                            text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    with log.open('a') as handle:
        handle.write('$ ' + ' '.join(map(str, argv)) + '\n' + result.stdout + '\n')
    if result.returncode not in allowed:
        raise ValueError(f'Native check failed ({result.returncode}); see {log}\n{result.stdout[-3000:]}')
    return result.stdout


def wrapper_text():
    return '''#!/bin/bash
set -euo pipefail
base=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd -P)
: "${TMPDIR:?Set TMPDIR to an owned BeeGFS task/setup directory before running RTG}"
case "$TMPDIR" in
    /tmp|/tmp/*|/var/tmp|/var/tmp/*) echo "RTG refuses OS temporary storage: $TMPDIR" >&2; exit 2 ;;
    /*) ;;
    *) echo "TMPDIR must be absolute" >&2; exit 2 ;;
esac
if [[ "$TMPDIR" =~ [[:space:]] ]] || [[ ! -d "$TMPDIR" ]]; then
    echo "TMPDIR must exist and contain no whitespace" >&2; exit 2
fi
threads=${SLURM_CPUS_PER_TASK:-1}
[[ "$threads" =~ ^[1-9][0-9]*$ ]] || { echo "Invalid SLURM_CPUS_PER_TASK" >&2; exit 2; }
export TMP="$TMPDIR" TEMP="$TMPDIR"
# Covers the upstream launcher's Java version probe as well as the main JVM.
# Upstream resets RTG_MEM and RTG_JAVA_OPTS, so pass defaults positionally.
export JAVA_TOOL_OPTIONS="${JAVA_TOOL_OPTIONS:+$JAVA_TOOL_OPTIONS }-XX:-UsePerfData -Djava.io.tmpdir=$TMPDIR -Djava.util.prefs.userRoot=$TMPDIR/java-prefs -XX:ActiveProcessorCount=$threads"
exec "$base/release/rtg" "RTG_MEM=${GIAB_RTG_MEM:-4G}" RTG_JAVA=/usr/bin/java \\
    "RTG_JAVA_OPTS=-Djava.io.tmpdir=$TMPDIR -Djava.util.prefs.userRoot=$TMPDIR/java-prefs -XX:ActiveProcessorCount=$threads" "$@"
'''


def module_text(prefix):
    return f'''whatis("Name: RTG Tools")
whatis("Version: {VERSION}")
whatis("Category: Variant benchmarking")
whatis("Description: Native haplotype-aware vcfeval; requires existing Java 11+ and task TMPDIR")
conflict("rtg-tools")
local base = "{prefix}"
prepend_path("PATH", pathJoin(base, "bin"))
setenv("RTG_TOOLS_HOME", base)
'''


def validate(payload, work, log):
    env = environment(work / 'tmp')
    version = run([payload / 'bin/rtg', 'version'], env=env, cwd=work, log=log)
    if not re.search(r'RTG Tools\s+3\.13(?:\s|$)', version):
        raise ValueError(f'Unexpected RTG version; see {log}')
    help_text = run([payload / 'bin/rtg', 'vcfeval', '--help'], env=env, cwd=work, log=log, allowed=(0, 1))
    for flag in ('--evaluation-regions', '--vcf-score-field', '--roc-subset', '--ref-overlap'):
        if flag not in help_text:
            raise ValueError(f'Expected RTG vcfeval option absent: {flag}')
    # Real execution check, not only a version/import check.
    smoke = work / 'smoke'
    if smoke.exists():
        shutil.rmtree(smoke)
    smoke.mkdir()
    (smoke / 'reference.fa').write_text('>chr1\n' + 'A' * 200 + '\n')
    header = '##fileformat=VCFv4.2\n##contig=<ID=chr1,length=200>\n##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tHG002\n'
    for kind, positions in [('truth', [10, 20]), ('query', [10, 30])]:
        text = header + ''.join(f'chr1\t{p}\t.\tA\tC\t60\tPASS\t.\tGT\t0/1\n' for p in positions)
        (smoke / f'{kind}.vcf').write_text(text)
        run([payload / 'bin/rtg', 'bgzip', smoke / f'{kind}.vcf'], env=env, cwd=work, log=log)
        run([payload / 'bin/rtg', 'index', '-f', 'vcf', smoke / f'{kind}.vcf.gz'], env=env, cwd=work, log=log)
    (smoke / 'regions.bed').write_text('chr1\t0\t200\n')
    run([payload / 'bin/rtg', 'format', '-o', smoke / 'reference.sdf', smoke / 'reference.fa'], env=env, cwd=work, log=log)
    run([payload / 'bin/rtg', 'vcfeval', '-b', smoke / 'truth.vcf.gz', '-c', smoke / 'query.vcf.gz', '-t', smoke / 'reference.sdf', '-o', smoke / 'evaluation', '--evaluation-regions', smoke / 'regions.bed', '--threads', '1', '--vcf-score-field', 'QUAL'], env=env, cwd=work, log=log)
    import gzip
    counts = {}
    for name in ('tp', 'tp-baseline', 'fp', 'fn'):
        with gzip.open(smoke / 'evaluation' / f'{name}.vcf.gz', 'rt') as handle:
            counts[name] = sum(not line.startswith('#') for line in handle)
    if counts != {'tp': 1, 'tp-baseline': 1, 'fp': 1, 'fn': 1}:
        raise ValueError(f'Native vcfeval smoke comparison differs: {counts}')
    print('Native vcfeval check passed: 1 TP, 1 FP, 1 FN.', flush=True)
    return {'version_output': version, 'smoke_counts': counts}


def prepare(staging):
    if os.geteuid() == 0:
        raise ValueError('Run --prepare as the normal account; --deploy is the separate administrator action')
    work = owned_work(staging, create=True)
    logs = staging / 'logs'
    logs.mkdir(exist_ok=True)
    log = logs / 'prepare.log'
    archive = work / 'rtg-tools-3.13-nojre.zip'
    if archive.exists():
        checked_archive(archive)
        print('Reuse verified RTG release archive.', flush=True)
    else:
        print(f'Downloading native RTG Tools {VERSION}: {SIZE:,} bytes', flush=True)
        partial = archive.with_suffix('.zip.partial')
        with urllib.request.urlopen(URL, timeout=120) as response, partial.open('wb') as handle:
            shutil.copyfileobj(response, handle, 1024 * 1024)
        checked_archive(partial)
        partial.replace(archive)
    payload = work / 'payload'
    if payload.exists():
        shutil.rmtree(payload)
    (payload / 'release').mkdir(parents=True)
    with zipfile.ZipFile(archive) as source:
        for entry in source.infolist():
            path = Path(entry.filename)
            if path.parts[0] != f'rtg-tools-{VERSION}' or path.is_absolute() or '..' in path.parts:
                raise ValueError(f'Unsafe release archive entry: {entry.filename}')
            relative = Path(*path.parts[1:])
            target = payload / 'release' / relative
            if entry.is_dir():
                target.mkdir(parents=True, exist_ok=True)
            else:
                target.parent.mkdir(parents=True, exist_ok=True)
                with source.open(entry) as incoming, target.open('wb') as outgoing:
                    shutil.copyfileobj(incoming, outgoing)
                target.chmod(0o644)
    license_path = payload / 'release/LICENSE.txt'
    if not license_path.read_text().startswith('BSD'):
        raise ValueError('Unexpected release license; no configuration written')
    (payload / 'release/rtg').chmod(0o755)
    (payload / 'release/rtg.cfg').write_text('RTG_TALKBACK=false\nRTG_USAGE=false\nRTG_DEFAULT_THREADS=1\n')
    (payload / 'bin').mkdir()
    (payload / 'bin/rtg').write_text(wrapper_text())
    (payload / 'bin/rtg').chmod(0o755)
    for directory in [payload, *[p for p in payload.rglob('*') if p.is_dir()]]:
        directory.chmod(0o755)
    results = validate(payload, work, log)
    atomic_json(payload / 'installation.json', {'version': VERSION, 'url': URL,
                'archive_sha256': SHA256, 'prepared_at_utc': datetime.now(timezone.utc).isoformat(),
                'validation': results})
    print(f'Prepared native module payload: {payload}\nDeploy separately with --deploy; logs: {log}', flush=True)


def deploy(staging, prefix, module):
    if os.geteuid() != 0:
        raise ValueError('--deploy requires administrator permissions; preparation never requires them')
    work = owned_work(staging)
    archive = work / 'rtg-tools-3.13-nojre.zip'
    checked_archive(archive)
    payload = work / 'payload'
    receipt = json.loads((payload / 'installation.json').read_text())
    if receipt.get('version') != VERSION or receipt.get('archive_sha256') != SHA256:
        raise ValueError('Prepared payload metadata differs; run --prepare again')
    logs = staging / 'logs'
    logs.mkdir(exist_ok=True)
    log = logs / 'deploy.log'
    # No existing software tree is deleted or overwritten. A completed matching
    # install can be verified again, and a failed private staging copy retained.
    if prefix.exists():
        existing = prefix / 'installation.json'
        if prefix.is_symlink() or not existing.is_file():
            raise ValueError(f'Refusing unrelated existing installation: {prefix}')
        state = json.loads(existing.read_text())
        if state.get('archive_sha256') != SHA256 or state.get('version') != VERSION:
            raise ValueError(f'Refusing different existing installation: {prefix}')
    else:
        prefix.parent.mkdir(parents=True, exist_ok=True)
        pending = prefix.with_name(prefix.name + '.giab_installing')
        if pending.exists():
            if pending.is_symlink() or not (pending / OWNER).is_file():
                raise ValueError(f'Refusing unowned deployment staging: {pending}')
            shutil.rmtree(pending)
        pending.mkdir()
        atomic_json(pending / OWNER, {'version': VERSION, 'url': URL})
        shutil.copytree(payload, pending, dirs_exist_ok=True)
        validate(pending, work, log)
        (pending / OWNER).unlink()
        pending.rename(prefix)
    result = validate(prefix, work, log)
    desired = module_text(prefix)
    if module.exists() and module.read_text() != desired:
        raise ValueError(f'Refusing to overwrite a different module file: {module}')
    module.parent.mkdir(parents=True, exist_ok=True)
    partial = module.with_name(module.name + '.partial')
    partial.write_text(desired)
    partial.chmod(0o644)
    partial.replace(module)
    atomic_json(logs / 'installation.json', {**receipt, 'prefix': str(prefix), 'module': str(module),
                'deployed_at_utc': datetime.now(timezone.utc).isoformat(), 'installed_validation': result})
    # Successful installed execution established: remove only this installer's
    # owned archive, extraction and smoke tree; preserve small durable logs.
    owned_work(staging)
    shutil.rmtree(work)
    print(f'Installed rtg-tools/{VERSION}: {prefix}\nModule: {module}\nRemoved owned setup work; retained logs: {logs}\nCompute jobs require the propagated module for truth preparation and variant comparison.', flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    action = parser.add_mutually_exclusive_group(required=True)
    action.add_argument('--prepare', action='store_true')
    action.add_argument('--deploy', action='store_true')
    parser.add_argument('--staging', type=Path, default=STAGING)
    args = parser.parse_args()
    try:
        staging = args.staging.expanduser().absolute()
        if not str(staging).startswith('/mnt/beegfs/') or any(c.isspace() for c in str(staging)):
            raise ValueError('Setup staging must be beneath /mnt/beegfs/ with no whitespace')
        if os.environ.get('SLURM_JOB_ID'):
            raise ValueError('Run this standalone setup on ash; production jobs never install software')
        if args.prepare:
            prepare(staging)
        else:
            deploy(staging, PREFIX, MODULE)
    except (OSError, ValueError, KeyError, zipfile.BadZipFile) as error:
        print(f'RTG setup stopped: {error}', file=sys.stderr)
        return 1
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
