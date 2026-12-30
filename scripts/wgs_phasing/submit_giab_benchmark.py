#!/usr/bin/env python3
"""Calibrate the native calling workflow with HG002 and existing human/chimp donors."""
from __future__ import annotations

import argparse
from contextlib import contextmanager
import fcntl
import importlib.util
import json
import os
from pathlib import Path
import re
import shlex
import shutil
import subprocess
import sys

SCRIPTS = Path(__file__).resolve().parent
REPO = SCRIPTS.parents[1]
DEFAULT_ROOT = Path('/mnt/beegfs/home/b/WGS_Cohort/benchmarks/GIAB_HG002_CHM13')
DEFAULT_REFERENCE = Path('/mnt/beegfs/home/b/WGS_Cohort/references/human')
RTG = Path('/nvme/software/packages/rtg-tools/3.13/bin/rtg')
DEPENDENCIES = ('workflows/cohort_mapping.nf', 'workflows/align_dna.nf',
                'scripts/wgs_phasing/cohort_call_variants.py')
BENCHMARK_FILES = ('giab_workflow.nf', 'giab_nextflow.config', 'giab_assets.json',
                   'giab_resources.py', 'giab_compare.py', 'calibration_features.py',
                   'calibration_donors.py', 'calibration_report.py', 'calibration_inputs.py')


def required(path):
    path = Path(path).absolute()
    if not path.is_file() or not path.stat().st_size:
        raise ValueError(f'Required file missing or empty: {path}')
    return path


def shared(path):
    path = Path(path).expanduser().resolve(strict=False)
    if not path.is_relative_to('/mnt/beegfs') or path == Path('/mnt/beegfs'):
        raise ValueError(f'Use a directory beneath /mnt/beegfs/: {path}')
    if any(c in str(path) for c in "\n\r\t '$`\"\\"):
        raise ValueError(f'Unsupported path characters: {path}')
    if 'WGS2_PhasePilot' in str(path) or 'WGS_2' in str(path):
        raise ValueError('The retired independent sample is excluded from this benchmark')
    return path


def load_module(name, path):
    spec = importlib.util.spec_from_file_location(name, required(path))
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


@contextmanager
def lock(path):
    with path.open('a') as handle:
        try:
            fcntl.flock(handle, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            raise ValueError(f'Another controller/launcher owns {path}')
        yield


def run(command, **kwargs):
    result = subprocess.run(list(map(str, command)), text=True,
                            stdout=subprocess.PIPE, stderr=subprocess.PIPE, **kwargs)
    if result.returncode:
        raise ValueError(f'{shlex.join(list(map(str, command)))} failed:\n{result.stderr.strip()}')
    return result.stdout.strip()


def active_job(job):
    result = subprocess.run(['squeue', '-h', '-j', job, '-o', '%T'],
                            text=True, capture_output=True)
    if result.returncode:
        if not result.stdout.strip() and re.search(r'Invalid job id specified', result.stderr, re.I):
            return ''  # Completed job aged out; the Nextflow cache remains usable.
        raise ValueError(f'Cannot inspect previous controller {job}: {result.stderr.strip()}')
    return result.stdout.strip()


def runtime_preflight(reference, deepvariant_root, rtg):
    for name in ('reference.fa', 'reference.fa.fai', 'reference_manifest.json'):
        required(reference / name)
    manifest = json.loads((reference / 'reference_manifest.json').read_text())
    if manifest.get('species') != 'human' or manifest.get('autosomes') != [f'chr{i}' for i in range(1, 23)]:
        raise ValueError('Benchmark needs the prepared human CHM13 reference and chr1–22 manifest')
    calling = load_module('giab_existing_caller', REPO / DEPENDENCIES[2])
    calling.native_installation(str(deepvariant_root))
    for relative in DEPENDENCIES:
        required(REPO / relative)
    for filename in BENCHMARK_FILES:
        required(SCRIPTS / filename)
    for executable in ('nextflow', 'samtools', 'bcftools', 'mosdepth', 'parallel'):
        if shutil.which(executable) is None:
            raise ValueError(f'{executable} is missing; load miniforge/3 phasing/1.0 nextflow/latest')
    required(rtg)
    if not os.access(rtg, os.X_OK):
        raise ValueError(f'RTG is not executable: {rtg}')
    required('/nvme/software/modules/Core/rtg-tools/3.13.lua')
    # Version checks execute below only after all temporary/cache paths are owned.
    import pysam  # noqa: F401


def render_job(plan, launch, runtime_jar, runtime_version, slurm_time):
    q = shlex.quote
    root = Path(plan['output_directory'])
    command = ['nextflow', '-C', str(launch / 'giab_nextflow.config'),
               '-log', str(launch / 'nextflow.log'), 'run', str(launch / 'giab_workflow.nf'),
               '-params-file', str(launch / 'parameters.json'), '-work-dir', str(root / 'work'),
               '-resume', '-with-trace', str(launch / 'trace.tsv'),
               '-with-report', str(launch / 'report.html')]
    # Add the finalized trace only after Nextflow has closed it and published the report.
    pack_execution = '''from pathlib import Path
from zipfile import ZipFile, ZIP_DEFLATED
import sys
root, launch = map(Path, sys.argv[1:])
archive = root / 'WGS_calibration_results.zip'
pending = archive.with_name(archive.name + '.writing')
with ZipFile(archive) as source, ZipFile(pending, 'w', compression=ZIP_DEFLATED) as target:
    for member in source.infolist():
        if not member.filename.startswith('execution/'):
            target.writestr(member, source.read(member))
    for name in ('trace.tsv', 'parameters.json', 'giab_workflow.nf', 'giab_nextflow.config',
                 'giab_resources.py', 'giab_compare.py', 'giab_assets.json',
                 'calibration_features.py', 'calibration_donors.py', 'calibration_report.py',
                 'calibration_inputs.py', 'donor_plan.json', 'workflows/align_dna.nf',
                 'workflows/cohort_mapping.nf', 'scripts/wgs_phasing/cohort_call_variants.py'):
        path = launch / name
        if not path.is_file():
            raise ValueError('Missing completed execution output: ' + str(path))
        target.write(path, 'execution/' + name)
pending.replace(archive)
print('Finished project calibration report: ' + str(archive))'''
    return '\n'.join([
        '#!/bin/bash', '#SBATCH --job-name=GIAB_HG002_benchmark',
        f'#SBATCH --partition={plan["queue"]}', f'#SBATCH --time={slurm_time}',
        '#SBATCH --cpus-per-task=2', '#SBATCH --mem=6G',
        f'#SBATCH --chdir={root}', f'#SBATCH --output={launch}/controller_%j.out',
        f'#SBATCH --error={launch}/controller_%j.err', 'set -euo pipefail',
        'module purge', 'module load miniforge/3 nextflow/latest', 'module list 2>&1',
        f'exec 9>{q(str(launch / ".controller.lock"))}',
        'flock -w 30 9 || { echo "Benchmark controller already running" >&2; exit 1; }',
        f'export NXF_HOME={q(str(root / "nextflow_home"))}',
        f'export NXF_BIN={q(str(runtime_jar))}', f'export NXF_VER={q(runtime_version)}',
        'export NXF_OFFLINE=true', f'export NXF_TEMP={q(str(root / "tmp"))}',
        f'export TMPDIR={q(str(root / "tmp"))}', 'export TMP="$TMPDIR" TEMP="$TMPDIR"',
        f'export XDG_CACHE_HOME={q(str(root / "tmp/cache"))}',
        f'export NXF_OPTS={q("-Xms256m -Xmx3g -XX:-UsePerfData -Djava.io.tmpdir=" + str(root / "tmp"))}',
        f'cd {q(str(root))}', 'nextflow -version', shlex.join(command),
        f'python - {q(str(root))} {q(str(launch))} <<\'GIAB_PACK_EXECUTION\'',
        pack_execution, 'GIAB_PACK_EXECUTION', ''])


def parser():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output-root', type=Path, default=DEFAULT_ROOT)
    p.add_argument('--reference-dir', type=Path, default=DEFAULT_REFERENCE)
    p.add_argument('--cohort-root', type=Path, default=Path('/mnt/beegfs/home/b/WGS_Cohort'))
    p.add_argument('--partition', default='foreground_b')
    p.add_argument('--time', default='7-00:00:00')
    p.add_argument('--max-concurrent', type=int, default=4)
    p.add_argument('--cpus', type=int, default=16)
    p.add_argument('--mem-gb', type=int, default=48)
    p.add_argument('--chunks', type=int, default=8)
    p.add_argument('--markdup-mem-gb', type=int, default=64)
    p.add_argument('--call-cpus', type=int, default=8)
    p.add_argument('--call-mem-gb', type=int, default=48)
    p.add_argument('--deepvariant-root', type=Path,
                   default=Path('/nvme/software/packages/deepvariant/1.10.0'))
    p.add_argument('--splitter', type=Path,
                   default=Path('/nvme/software/packages/align_pipelines/bjp/bin/split_read_files'))
    p.add_argument('--rtg', type=Path, default=RTG)
    p.add_argument('--nextflow-jar', type=Path)
    p.add_argument('--submit', action='store_true')
    return p


def main(argv=None):
    args = parser().parse_args(argv)
    try:
        if not re.fullmatch(r'[A-Za-z0-9_.-]+', args.partition):
            raise ValueError('Invalid partition name')
        if args.cpus < 5 or min(args.max_concurrent, args.mem_gb, args.chunks,
                               args.markdup_mem_gb, args.call_cpus, args.call_mem_gb) < 1:
            raise ValueError('Mapping needs at least 5 CPUs; all other resource values must be positive')
        root, reference = shared(args.output_root), shared(args.reference_dir)
        if root == reference or root in reference.parents or reference in root.parents:
            raise ValueError('Benchmark output must be separate from the reference directory')
        cohort = load_module('giab_existing_launcher', SCRIPTS / 'submit_wgs_cohort.py')
        time_limit = cohort.parse_time(args.time)
        runtime_preflight(reference, args.deepvariant_root, args.rtg)
        inputs = load_module('giab_calibration_inputs', SCRIPTS / 'calibration_inputs.py')
        donor_plan = inputs.build_donor_plan(shared(args.cohort_root), REPO)
        human_reference = Path(next(row['reference'] for row in donor_plan['donors'] if row['species'] == 'human'))
        if human_reference.resolve() != (reference / 'reference.fa').resolve():
            raise ValueError('HG002 must use the same prepared native human reference as H20961')
        required(args.splitter)
        if not os.access(args.splitter, os.X_OK):
            raise ValueError(f'Read splitter is not executable: {args.splitter}')
        engine, version = cohort.nextflow_runtime(args.nextflow_jar)
        launch = root / 'launch'
        for directory in (launch, root / 'tmp/cache', root / 'work', root / 'nextflow_home'):
            directory.mkdir(parents=True, exist_ok=True)
        os.environ.update(TMPDIR=str(root / 'tmp'), TMP=str(root / 'tmp'),
                          TEMP=str(root / 'tmp'), XDG_CACHE_HOME=str(root / 'tmp/cache'))
        rtg_version = run([args.rtg, 'RTG_MEM=1G',
                           f'RTG_JAVA_OPTS=-XX:-UsePerfData -Djava.io.tmpdir={root / "tmp"}', 'version'])
        if not re.search(r'RTG Tools 3\.13(?:\s|$)', rtg_version):
            raise ValueError(f'Expected RTG Tools 3.13, observed:\n{rtg_version}')
        plan = dict(output_directory=str(root), reference_dir=str(reference),
                    assets_manifest=str(launch / 'giab_assets.json'),
                    resources_helper=str(launch / 'giab_resources.py'),
                    compare_helper=str(launch / 'giab_compare.py'),
                    features_helper=str(launch / 'calibration_features.py'),
                    donors_helper=str(launch / 'calibration_donors.py'),
                    bridge_helper=str(launch / 'calibration_report.py'),
                    donor_plan=str(launch / 'donor_plan.json'),
                    quality_summary=donor_plan['quality_summary'],
                    call_helper=str(launch / 'scripts/wgs_phasing/cohort_call_variants.py'),
                    rtg=str(args.rtg.absolute()), splitter=str(args.splitter.absolute()),
                    deepvariant_root=str(args.deepvariant_root.absolute()),
                    queue=args.partition, time_limit=time_limit, max_forks=args.max_concurrent,
                    threads=args.cpus, memgb=args.mem_gb, num_chunks=args.chunks,
                    markdup_memgb=args.markdup_mem_gb,
                    call_threads=args.call_cpus, call_memgb=args.call_mem_gb)
        print('Public HG002: PCR-free NovaSeq 2×151 bp, nominal 35×; GIAB v5.0q CHM13 truth')
        print('Scope: chr1–22 HG002 truth; six all-variant/indel-targeted filtering policies and error contexts')
        print('Donors: H20961 + C8861; reuse native calls, species panels, physical/population phase and completed QC')
        print('Decision report: truth-error tradeoffs, donor heterozygote/phase-marker retention, population/context support')
        print('Same minimap2 + duplicate marking + native DeepVariant 1.10.0 workflow; no donor files modified.')
        print('HG002 was used in model training: this is a workflow benchmark, not independent donor validation.')
        print(f'Download: approximately 61 GB compressed FASTQs; output/work: {root}')
        print(f'Mapping {args.cpus} CPUs/{args.mem_gb} GB; markdup {args.markdup_mem_gb} GB; '
              f'calling {args.call_cpus} CPUs/{args.call_mem_gb} GB; concurrency {args.max_concurrent}')
        if not args.submit:
            print('Preflight passed; add --submit to launch.')
            return 0
        with lock(launch / '.submit.lock'), lock(launch / '.controller.lock'):
            job_file = launch / 'controller_job_id.txt'
            if job_file.exists():
                previous = job_file.read_text().strip()
                if re.fullmatch(r'\d+', previous):
                    state = active_job(previous)
                    if state:
                        print(f'Existing controller {previous}: {state}; no duplicate submitted.')
                        return 0
            for relative in DEPENDENCIES:
                dest = launch / relative
                dest.parent.mkdir(parents=True, exist_ok=True)
                shutil.copy2(REPO / relative, dest)
            for name in BENCHMARK_FILES:
                shutil.copy2(SCRIPTS / name, launch / name)
            for row in donor_plan['donors']:
                if row['panel_accessibility']:
                    source = Path(row['panel_accessibility'])
                    destination = launch / 'accessibility' / (row['chrom'] + '.bed.gz')
                    destination.parent.mkdir(parents=True, exist_ok=True)
                    shutil.copy2(source, destination)
                    row['panel_accessibility_original'] = str(source)
                    row['panel_accessibility'] = str(destination)
            (launch / 'donor_plan.json').write_text(json.dumps(donor_plan, indent=2) + '\n')
            (launch / 'parameters.json').write_text(json.dumps(plan, indent=2) + '\n')
            cached = root / 'nextflow_home/framework' / version / engine.name
            cached.parent.mkdir(parents=True, exist_ok=True)
            if not cached.is_file() or cached.stat().st_size != engine.stat().st_size:
                partial = cached.with_suffix('.jar.partial')
                shutil.copyfile(engine, partial)
                partial.replace(cached)
            script = launch / 'run.sbatch'
            script.write_text(render_job(plan, launch, cached, version, args.time))
            run(['bash', '-n', script])
            # Snapshot paths remain fixed, so a normal re-launch reuses Nextflow work.
            job = run(['sbatch', '--parsable', script]).split(';')[0]
            if not re.fullmatch(r'\d+', job):
                raise ValueError(f'Unexpected sbatch output: {job}')
            job_file.write_text(job + '\n')
        print('Submitted benchmark: ' + job)
        print(f'Check: sacct -j {job} --format=JobID,State,Elapsed,ExitCode')
        print(f'Log: tail -n 30 {launch}/nextflow.log')
        print(f'Resume: rerun the same command; completed Nextflow stages are reused.')
        print(f'Return when complete: {root}/WGS_calibration_results.zip')
        return 0
    except (ValueError, OSError, ImportError, KeyError, TypeError) as error:
        print(f'GIAB launch stopped: {error}', file=sys.stderr)
        return 1


if __name__ == '__main__':
    raise SystemExit(main())
