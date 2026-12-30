#!/usr/bin/env python3
"""Validate deployed native DeepVariant, then clean this setup's owned work.

Run as the ordinary build user after administrator deployment. This is a real
installation execution check, not a WGS_2 accuracy benchmark.
"""
from __future__ import annotations
import argparse
from datetime import datetime, timezone
import fcntl
import gzip
import json
import os
from pathlib import Path
import shlex
import shutil
import struct
import subprocess
import sys
import tempfile
import urllib.request

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from call_variants import native_installation, parse_dry_run, replace_option

DEFAULT_STAGING = Path('/mnt/beegfs/home/b/software_setup/phasing/1.0')
DEFAULT_ROOT = Path('/nvme/software/packages/deepvariant/1.10.0')
FIXTURE_BASE = 'https://storage.googleapis.com/deepvariant/quickstart-testdata/'
FIXTURE_FILES = (
    'NA12878_S1.chr20.10_10p1mb.bam',
    'NA12878_S1.chr20.10_10p1mb.bam.bai',
    'ucsc.hg19.chr20.unittest.fasta',
    'ucsc.hg19.chr20.unittest.fasta.fai',
)


def checked_work(staging):
    supplied = Path(staging).expanduser()
    if not supplied.is_absolute() or not str(supplied).startswith('/mnt/beegfs/'):
        raise ValueError('Setup staging must be an absolute directory under /mnt/beegfs/')
    staging = supplied.resolve()
    if not str(staging).startswith('/mnt/beegfs/'):
        raise ValueError('Resolved setup staging is outside BeeGFS')
    work = staging / 'deepvariant_1.10.0'
    if work.is_symlink() or not work.is_dir() or work.resolve() != work:
        raise ValueError(f'Expected ordinary setup-owned directory: {work}')
    marker = work / '.setup-owner.json'
    if marker.is_symlink() or not marker.is_file():
        raise ValueError(f'Setup ownership marker missing or is a symlink: {marker}')
    owner = json.loads(marker.read_text())
    expected = {'kind': 'deepvariant-source-build', 'version': '1.10.0',
                'uid': os.getuid(), 'work_dir': str(work)}
    if any(owner.get(key) != value for key, value in expected.items()):
        raise ValueError(f'Setup ownership marker does not match this account/directory: {marker}')
    if work.stat().st_uid != os.getuid() or marker.stat().st_uid != os.getuid():
        raise ValueError('Work directory and ownership marker must belong to the current ordinary user')
    return staging, work


def download(name, folder):
    target = folder / name
    if target.is_file() and target.stat().st_size:
        return target
    partial = folder / (name + '.partial')
    with urllib.request.urlopen(FIXTURE_BASE + name, timeout=90) as source, partial.open('wb') as destination:
        shutil.copyfileobj(source, destination, length=1024 * 1024)
    if not partial.stat().st_size:
        raise ValueError(f'Empty fixture download: {name}')
    partial.replace(target)
    return target


def execute(argv, env, cwd, log_path):
    print('+ ' + shlex.join(str(x) for x in argv), flush=True)
    with log_path.open('w') as log:
        log.write('+ ' + shlex.join(str(x) for x in argv) + '\n')
        log.flush()
        with subprocess.Popen([str(x) for x in argv], cwd=cwd, env=env,
                              stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                              text=True) as process:
            for line in process.stdout:
                print(line, end='', flush=True)
                log.write(line)
                log.flush()
            code = process.wait()
            if code:
                raise subprocess.CalledProcessError(code, argv)


def count_records(path):
    count = 0
    with gzip.open(path, 'rb') as stream:
        while True:
            header = stream.read(12)
            if not header:
                break
            if len(header) != 12:
                raise ValueError(f'Truncated TFRecord header: {path}')
            size = struct.unpack('<Q', header[:8])[0]
            if size > 100 * 1024 * 1024:
                raise ValueError(f'Unexpectedly large quick-start TFRecord: {size}')
            if len(stream.read(size + 4)) != size + 4:
                raise ValueError(f'Truncated TFRecord payload: {path}')
            count += 1
    return count


def check_vcf(path):
    header, count = None, 0
    with gzip.open(path, 'rt') as stream:
        for line in stream:
            if line.startswith('#CHROM\t'):
                header = line.rstrip('\n').split('\t')
                if len(header) != 10 or not header[9]:
                    raise ValueError(f'Expected one named sample in {path}')
            elif line and not line.startswith('#'):
                fields = line.rstrip('\n').split('\t')
                if header is None or len(fields) != 10 or fields[0] != 'chr20' or int(fields[1]) < 1:
                    raise ValueError(f'Unexpected quick-start VCF record in {path}')
                count += 1
    if header is None or count == 0:
        raise ValueError(f'Quick-start VCF has no header or records: {path}')
    return {'sample': header[9], 'records': count}


def validate_case(layout, inputs, output, logs, env, threads, force_cnn=False):
    root, binaries, model, metadata, small_model = layout
    output.mkdir()
    logs.mkdir()
    reference = inputs / 'ucsc.hg19.chr20.unittest.fasta'
    bam = inputs / 'NA12878_S1.chr20.10_10p1mb.bam'
    vcf, gvcf = output / 'quickstart.vcf.gz', output / 'quickstart.g.vcf.gz'
    examples = output / 'examples'
    examples.mkdir()
    argv = [binaries['run_deepvariant'], '--model_type=WGS',
            f'--customized_model={model}', f'--customized_model_json={metadata}',
            f'--customized_small_model={small_model}', f'--ref={reference}',
            f'--reads={bam}', '--regions=chr20:10000000-10010000',
            f'--output_vcf={vcf}', f'--output_gvcf={gvcf}',
            f'--intermediate_results_dir={examples}', f'--num_shards={threads}',
            f'--postprocess_cpus={threads}', '--dry_run=true',
            '--runtime_report=false', '--vcf_stats_report=false',
            '--call_variants_extra_args=execution_hardware=cpu,writer_threads=1']
    if force_cnn:
        # Installation test only: still load/run the small model, but require
        # more confidence than its GQ range so candidates also exercise CNN.
        argv.append('--make_examples_extra_args=small_model_snp_gq_threshold=999,small_model_indel_gq_threshold=999')
    result = subprocess.run(argv, cwd=output, env=env, text=True,
                            stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    (logs / 'official_dry_run.stdout.txt').write_text(result.stdout)
    (logs / 'official_dry_run.stderr.txt').write_text(result.stderr)
    result.check_returncode()
    commands = parse_dry_run(result.stdout, binaries, model, metadata, small_model, threads)
    commands[1] = replace_option(commands[1], '--outfile', output / 'inference.tfrecord.gz')
    commands[2] = replace_option(commands[2], '--infile', output / 'inference@1.tfrecord.gz')
    for index, (stage, command) in enumerate(zip(('examples', 'inference', 'postprocess'), commands)):
        stage_env = env.copy()
        stage_env['TF_NUM_INTRAOP_THREADS'] = str(threads if index == 1 else 1)
        execute(['/bin/bash', '-c', 'set -euo pipefail\n' + command],
                stage_env, output, logs / (stage + '.log'))
    cnn = count_records(output / 'inference-00000-of-00001.tfrecord.gz')
    calls, reference_blocks = check_vcf(vcf), check_vcf(gvcf)
    if calls['sample'] != reference_blocks['sample']:
        raise ValueError('VCF/gVCF sample names disagree')
    for path in (vcf, gvcf):
        shutil.copy2(path, logs / path.name)
    return {'cnn_records': cnn, 'vcf': calls, 'gvcf': reference_blocks,
            'small_model_gq_override_for_test': 999 if force_cnn else None}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--staging-root', type=Path, default=DEFAULT_STAGING)
    parser.add_argument('--deepvariant-root', type=Path, default=DEFAULT_ROOT)
    parser.add_argument('--threads', type=int, default=2)
    parser.add_argument('--keep-work', action='store_true',
                        help='Retain setup work even after successful native validation')
    args = parser.parse_args()
    if os.getuid() == 0:
        parser.error('Run native validation as the ordinary build user, not root')
    if args.threads < 1:
        parser.error('--threads must be positive')
    staging, work = checked_work(args.staging_root)
    layout = native_installation(args.deepvariant_root)
    root = layout[0]
    if root == work or work in root.parents:
        raise ValueError('Validate the deployed installation, not the staged build payload')
    installed_paths = [Path(path) for path in layout[1].values()]
    installed_paths += [layout[2], layout[3], layout[4], *layout[2].rglob('*')]
    for path in installed_paths:
        resolved = path.resolve()
        if resolved == work or work in resolved.parents:
            raise ValueError(f'Installed payload still points into disposable build work: {path}')
    for name, binary in layout[1].items():
        # The deployed entry points are small wrappers. A surviving build-prefix
        # reference would make successful execution depend on disposable files.
        if str(work).encode() in Path(binary).read_bytes():
            raise ValueError(f'Installed {name} wrapper still references build work')
    lock_path = staging / 'deepvariant_1.10.0.lock'
    with lock_path.open('a') as lock:
        try:
            fcntl.flock(lock.fileno(), fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            raise ValueError('DeepVariant setup is already in use; no cleanup or validation started')
        staging, work = checked_work(staging)
        stamp = datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%SZ') + '_' + str(os.getpid())
        logs = staging / 'logs' / 'deepvariant_1.10.0' / ('validation_' + stamp)
        logs.mkdir(parents=True, exist_ok=False)
        inputs = work / 'validation' / 'input'
        inputs.mkdir(parents=True, exist_ok=True)
        output = Path(tempfile.mkdtemp(prefix='run.', dir=work / 'validation'))
        tmp = output / 'tmp'
        tmp.mkdir()
        for name in FIXTURE_FILES:
            download(name, inputs)
        env = os.environ.copy()
        for name in ('PYTHONPATH', 'PYTHONHOME', 'LD_LIBRARY_PATH', 'RUNFILES_DIR',
                     'RUNFILES_MANIFEST_FILE', 'RUN_UNDER_RUNFILES', 'PARALLEL'):
            env.pop(name, None)
        env.update({
            'PATH': str(root / 'bin') + ':/usr/bin:/bin',
            'TMPDIR': str(tmp), 'TMP': str(tmp), 'TEMP': str(tmp),
            'XDG_CACHE_HOME': str(tmp / 'cache'), 'KERAS_HOME': str(tmp / 'keras'),
            'TFHUB_CACHE_DIR': str(tmp / 'tfhub'), 'MPLCONFIGDIR': str(tmp / 'matplotlib'),
            'PARALLEL_HOME': str(tmp / 'parallel'),
            'JAX_COMPILATION_CACHE_DIR': str(tmp / 'jax'),
            'PYTHONNOUSERSITE': '1', 'PYTHONDONTWRITEBYTECODE': '1',
            'TF_USE_LEGACY_KERAS': '1', 'OMP_NUM_THREADS': '1',
            'MKL_NUM_THREADS': '1', 'OPENBLAS_NUM_THREADS': '1',
            'TF_NUM_INTEROP_THREADS': '1', 'TF_NUM_INTRAOP_THREADS': '1',
        })
        if shutil.which('parallel', path=env['PATH']) is None:
            raise ValueError('GNU parallel is missing from the native installation/system path')
        cases = {'default': validate_case(layout, inputs, output / 'default',
                                         logs / 'default', env, args.threads)}
        if cases['default']['cnn_records'] == 0:
            cases['cnn_exercise'] = validate_case(layout, inputs, output / 'cnn_exercise',
                                                 logs / 'cnn_exercise', env, args.threads, True)
            if cases['cnn_exercise']['cnn_records'] == 0:
                raise ValueError('Fixture did not exercise CNN inference; native validation is incomplete')
        summary = {'status': 'native_quickstart_passed', 'version': '1.10.0',
                   'installation': str(root), 'region': 'chr20:10000000-10010000',
                   'fixture_url': FIXTURE_BASE, 'cases': cases,
                   'scope': 'Native execution check; not WGS_2 accuracy or full-genome validation',
                   'work_dir': str(work), 'cleanup_requested': not args.keep_work}
        (logs / 'validation.json').write_text(json.dumps(summary, indent=2) + '\n')
        if not args.keep_work:
            checked_work(staging)
            shutil.rmtree(work)
            print(f'Native validation passed; removed owned setup work: {work}')
        else:
            print(f'Native validation passed; retained requested setup work: {work}')
        print(f'Validation logs and small output callsets: {logs}')


if __name__ == '__main__':
    try:
        main()
    except (ValueError, OSError, subprocess.CalledProcessError) as error:
        print(f'ERROR: {error}. Setup work is retained for diagnosis/resumption.', file=sys.stderr)
        raise SystemExit(1)
