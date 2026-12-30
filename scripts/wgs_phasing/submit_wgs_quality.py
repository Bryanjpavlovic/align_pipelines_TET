#!/usr/bin/env python3
"""Run native-reference WGS quality checks on completed cohort outputs."""
from __future__ import annotations

import argparse
from contextlib import contextmanager
from datetime import datetime, timezone
import fcntl
import getpass
import json
import os
from pathlib import Path
import re
import shlex
import shutil
import subprocess
import sys
import tempfile
import zipfile

ROOT = Path('/mnt/beegfs/home/b/WGS_Cohort')
SUPPORTED = {'H20961': 'human', 'C8861': 'chimp'}


def read_json(path):
    with Path(path).open() as handle:
        return json.load(handle)


def atomic_json(path, data):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.name + '.partial')
    tmp.write_text(json.dumps(data, indent=2, allow_nan=False) + '\n')
    tmp.replace(path)


def required(path):
    path = Path(path).expanduser().absolute()
    if not path.is_file() or path.stat().st_size == 0:
        raise ValueError(f'Missing or empty input: {path}')
    return path


def index_for(path, suffixes):
    for suffix in suffixes:
        candidate = Path(str(path) + suffix)
        if candidate.is_file() and candidate.stat().st_size:
            return str(candidate)
    raise ValueError(f'Missing index for {path}; expected one of {suffixes}')


def safe_identifier(value):
    if not re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_.-]*', value):
        raise ValueError(f'Invalid identifier: {value!r}')
    return value


def validate_path(path, shared=False):
    path = Path(path).expanduser().absolute()
    if any(ch in str(path) for ch in '\n\r\t'):
        raise ValueError(f'Control character in path: {path!s}')
    if shared and not str(path).startswith('/mnt/beegfs/'):
        raise ValueError(f'Cluster inputs and outputs must be beneath /mnt/beegfs/: {path}')
    if 'WGS2_PhasePilot' in str(path) or re.search(r'(^|[/_.-])WGS_2(?=$|[/_.-])', str(path)):
        raise ValueError('Retired pilot inputs are excluded from cohort quality assessment')
    return path


@contextmanager
def owned_lock(directory):
    directory = Path(directory)
    directory.mkdir(parents=True, exist_ok=True)
    # An advisory lock protects simultaneous writers; its existence is not completion.
    with (directory / '.writer.lock').open('a') as handle:
        try:
            fcntl.flock(handle, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            raise ValueError(f'Another worker is already writing {directory}')
        yield


def run(command, log, output=None):
    command = list(map(str, command))
    print('+ ' + shlex.join(command), flush=True)
    with Path(log).open('a') as err:
        err.write('\n$ ' + shlex.join(command) + '\n')
        err.flush()
        if output is None:
            subprocess.run(command, check=True, stdout=err, stderr=err)
        else:
            with Path(output).open('w') as out:
                subprocess.run(command, check=True, stdout=out, stderr=err)


def build_plan(args):
    root = validate_path(args.cohort_root, shared=True)
    out = validate_path(args.output_root or root / 'quality_assessment', shared=True)
    panel = validate_path(args.chimp_panel_root or root / 'chimp_population/western_chimpanzee/resources/chromosomes', shared=True)
    safe_identifier(args.partition)
    if args.cpus < 1 or args.mem_gb < 1 or (args.max_concurrent is not None and args.max_concurrent < 1):
        raise ValueError('CPU, memory, and concurrency values must be positive')
    if not re.fullmatch(r'(?:\d+-)?\d+:\d{2}:\d{2}', args.time):
        raise ValueError('--time must use D-HH:MM:SS or HH:MM:SS')
    if len(args.samples) != len(set(args.samples)) or not args.samples:
        raise ValueError('Select unique sample IDs')
    samples = []
    for name in args.samples:
        if name not in SUPPORTED:
            raise ValueError(f'This assessment is configured for H20961 and C8861, not {name}; additional donors need their own qualified reference/panel')
        species = SUPPORTED[name]
        base = root / 'samples' / name
        ref = root / 'references' / species
        qc_path = required(base / 'qc' / f'{name}.qc.json')
        qc = read_json(qc_path)
        if qc.get('sample') != name or qc.get('species') != species or qc.get('sex') not in ('male', 'female'):
            raise ValueError(f'Sample/species/sex metadata differ at {qc_path}')
        manifest = required(ref / 'reference_manifest.json')
        meta = read_json(manifest)
        if meta.get('species') != species or not meta.get('autosomes'):
            raise ValueError(f'Reference roles differ at {manifest}')
        data = dict(sample=name, species=species, sex=qc['sex'],
                    bam=str(base / 'mapping' / f'{name}.bam'),
                    vcf=str(base / 'calls' / f'{name}.nuclear.normalized.vcf.gz'),
                    reference=str(ref / 'reference.fa'), reference_manifest=str(manifest),
                    previous_qc=str(qc_path), markdup_dir=str(base / 'mapping' / 'markdup_stats'))
        if args.stage in ('all', 'variants'):
            required(data['vcf']); required(data['bam'])
        if args.stage in ('all', 'chimp') and species == 'chimp':
            required(data['bam']); index_for(data['bam'], ('.bai', '.csi'))
            for chrom in meta['autosomes']:
                required(panel / chrom / 'panel.bcf')
                required(panel / chrom / 'panel.json')
                index_for(panel / chrom / 'panel.bcf', ('.csi', '.tbi'))
        if args.stage != 'report':
            required(data['reference']); required(data['reference'] + '.fai')
        samples.append(data)
    if args.stage == 'chimp' and not any(s['species'] == 'chimp' for s in samples):
        raise ValueError('--stage chimp requires C8861 in --samples')
    files = ['submit_wgs_quality.py']
    if args.stage in ('all', 'variants'):
        files.append('cohort_variant_audit.py')
    if args.stage in ('all', 'chimp') and any(s['species'] == 'chimp' for s in samples):
        files += ['cohort_chimp_qc.py', 'cohort_qc.py']
    scripts = Path(__file__).resolve().parent
    for name in files:
        required(scripts / name)
    return dict(schema='wgs_quality_plan_v1', cohort_root=str(root), output_root=str(out),
                panel_root=str(panel), samples=samples, stage=args.stage,
                cpus=args.cpus, mem_gb=args.mem_gb, partition=args.partition, time=args.time,
                max_concurrent=args.max_concurrent, runtime_files=files,
                independent_benchmark={'status': 'not_run_no_verified_independent_truth',
                    'reason': 'Supplied pair preflight records long_read_inputs=null for both donors; historical Illumina BAMs/ancestral calls are not independent truth.',
                    'needed': 'Matched donor benchmark VCF, confident-region BED, and matching reference; alternatively matched long-read/assembly paths for separately qualified comparison.'})


def render_job(plan, launch, action):
    q = shlex.quote
    script = launch / 'scripts' / 'submit_wgs_quality.py'
    command = ['python', str(script), '--worker', action, '--plan', str(launch / 'plan.json')]
    if action == 'variants':
        worker = shlex.join(command) + ' --task-id "${SLURM_ARRAY_TASK_ID:?}"'
    else:
        worker = shlex.join(command)
    return f'''#!/bin/bash
#SBATCH --job-name=WGS_quality_{action}
#SBATCH --partition={plan['partition']}
#SBATCH --time={plan['time']}
#SBATCH --cpus-per-task={1 if action == 'report' else plan['cpus']}
#SBATCH --mem={4 if action == 'report' else plan['mem_gb']}G
#SBATCH --chdir={q(str(launch))}
#SBATCH --output={q(str(launch / 'logs' / (action + '_%A_%a.out')))}
#SBATCH --error={q(str(launch / 'logs' / (action + '_%A_%a.err')))}
set -eo pipefail
module purge
module load miniforge/3 phasing/1.0
module list 2>&1
cd {q(str(launch))}
mkdir -p {q(str(launch / 'tmp'))}
TASK_TMP=$(mktemp -d -- {q(str(launch / 'tmp' / 'job_'))}"${{SLURM_JOB_ID:?}}.XXXXXX")
export TMPDIR="$TASK_TMP" TMP="$TASK_TMP" TEMP="$TASK_TMP"
export XDG_CACHE_HOME="$TASK_TMP/cache" MPLCONFIGDIR="$TASK_TMP/matplotlib"
export OMP_NUM_THREADS={plan['cpus']} OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1
cleanup() {{ rm -rf -- "$TASK_TMP"; }}
trap cleanup EXIT
trap 'exit 130' INT
trap 'exit 143' TERM
{worker}
'''


def sbatch(script, extra=()):
    command = ['sbatch', '--parsable', *extra, str(script)]
    result = subprocess.run(command, text=True, capture_output=True)
    if result.returncode:
        raise RuntimeError(f'{shlex.join(command)}\n{result.stderr.strip()}')
    job = result.stdout.strip().split(';')[0]
    if not job.isdigit():
        raise RuntimeError(f'Unexpected sbatch response: {result.stdout!r}')
    print(f'Submitted {script.stem}: {job}', flush=True)
    return job


def submit(args):
    plan = build_plan(args)
    root = Path(plan['output_root'])
    print('Samples: ' + ', '.join(s['sample'] for s in plan['samples']))
    print('Checks: native variant quality/mapping metrics; chimp lane consistency and exploratory PC2/PC4 contamination')
    print('Independent accuracy benchmark: unavailable until matched comparator inputs are supplied')
    print(f"Stage: {plan['stage']}; resources: {plan['cpus']} CPUs/{plan['mem_gb']} GB; {plan['time']}; {plan['partition']}")
    print(f'Results: {root}/WGS_quality_results.zip')
    if not args.submit:
        print('No jobs submitted; add --submit to run.')
        return
    ensure_idle(root)
    root.mkdir(parents=True, exist_ok=True)
    launches = root / 'launches'
    launches.mkdir(exist_ok=True)
    stamp = datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%SZ_')
    launch = Path(tempfile.mkdtemp(prefix='quality_' + stamp, dir=launches))
    (launch / 'scripts').mkdir(); (launch / 'logs').mkdir()
    for name in plan['runtime_files']:
        shutil.copy2(Path(__file__).resolve().parent / name, launch / 'scripts' / name)
    atomic_json(launch / 'plan.json', plan)
    jobs = {}
    actions = ['report']
    if plan['stage'] in ('all', 'variants'):
        actions.insert(0, 'variants')
    if plan['stage'] in ('all', 'chimp') and any(s['species'] == 'chimp' for s in plan['samples']):
        actions[0:0] = ['assets', 'chimp']
    for action in actions:
        path = launch / f'{action}.sbatch'
        path.write_text(render_job(plan, launch, action))
        subprocess.run(['bash', '-n', str(path)], check=True)
    try:
        for action in actions:
            extra = []
            if action == 'variants':
                array = f"0-{len(plan['samples']) - 1}"
                if plan['max_concurrent'] is not None:
                    array += f"%{plan['max_concurrent']}"
                extra = ['--array=' + array]
            elif action == 'chimp':
                # Run after a failed preparation too, so the report can harvest errors.
                extra = ['--dependency=afterany:' + jobs['assets']]
            elif action == 'report' and jobs:
                # Report missing/failed work too, while returning failure for incomplete requested checks.
                extra = ['--dependency=afterany:' + ':'.join(jobs.values())]
            jobs[action] = sbatch(launch / f'{action}.sbatch', extra)
            atomic_json(launch / 'submitted_jobs.json', jobs)
    except Exception:
        print('Already submitted jobs: ' + json.dumps(jobs), file=sys.stderr)
        print('Rerun the same launcher after active jobs finish; valid completed primary outputs are reused.', file=sys.stderr)
        raise
    print(f'Logs: {launch}/logs')
    print('Check: sacct -j ' + ','.join(jobs.values()) + ' --format=JobID,State,Elapsed,ExitCode')
    print('Resume: rerun the same command; completed checks are reused.')


def ensure_idle(root):
    result = subprocess.run(['squeue', '--noheader', '--user', getpass.getuser(),
                             '--format=%j|%Z'], text=True, capture_output=True)
    if result.returncode:
        raise RuntimeError(f'Cannot check active quality jobs: {result.stderr.strip()}')
    for line in result.stdout.splitlines():
        name, separator, cwd = line.partition('|')
        if separator and name.strip().startswith('WGS_quality_') and cwd.strip().startswith(str(root / 'launches') + '/'):
            raise ValueError(f'Quality jobs are already active for {root}; wait before resubmitting')


def file_info(path):
    path = Path(path).resolve(strict=True)
    stat = path.stat()
    return {'path': str(path), 'bytes': stat.st_size, 'mtime_ns': stat.st_mtime_ns}


def mapping_request(sample):
    return {'bam': file_info(sample['bam']),
            'markdup': [file_info(p) for p in sorted(Path(sample['markdup_dir']).glob('*.markdup.txt'))]}


def mapping_metrics(sample, directory, threads):
    destination = directory / f"{sample['sample']}.mapping_audit.json"
    request = mapping_request(sample)
    if destination.is_file():
        try:
            old = read_json(destination)
        except (ValueError, OSError):
            old = {}
        if valid_mapping(old, sample):
            return old
    raw = directory / f"{sample['sample']}.flagstat.json"
    partial = raw.with_name(raw.name + '.partial')
    run(['samtools', 'flagstat', '-@', max(0, threads - 1), '-O', 'json', sample['bam']],
        directory / 'mapping.log', partial)
    stats = read_json(partial)
    if not all(k in stats for k in ('QC-passed reads', 'QC-failed reads')):
        raise ValueError('samtools flagstat JSON lacks expected read categories')
    partial.replace(raw)
    markdup = {}
    source = Path(sample['markdup_dir'])
    for path in sorted(source.glob('*.markdup.txt')):
        text = path.read_text()
        markdup[path.name] = text
        (directory / path.name).write_text(text)
    result = {'sample': sample['sample'], 'status': 'complete', 'request': request,
              'flagstat': stats, 'markdup_by_physical_library': markdup,
              'note': 'Flagstat counts alignment records with its documented primary/mapped/duplicate categories; markdup statistics are reused, not recalculated.'}
    atomic_json(destination, result)
    return result


def worker_variants(plan, task, scripts):
    if task is None or not 0 <= task < len(plan['samples']):
        raise ValueError('Invalid sample array task ID')
    sample = plan['samples'][task]
    directory = Path(plan['output_root']) / 'samples' / sample['sample'] / 'variants'
    with owned_lock(directory):
        if not reusable_variant(sample, directory):
            run([sys.executable, scripts / 'cohort_variant_audit.py', '--sample', sample['sample'],
                 '--vcf', sample['vcf'], '--reference', sample['reference'],
                 '--reference-manifest', sample['reference_manifest'], '--sex', sample['sex'],
                 '--output-dir', directory], directory / 'variant_worker.log')
        else:
            print(f"Reuse completed variant audit: {sample['sample']}", flush=True)
        mapping_metrics(sample, directory, plan['cpus'])


def reusable_variant(sample, directory):
    paths = [directory / f"{sample['sample']}.variant_audit{suffix}" for suffix in ('.json', '.tsv', '.md')]
    if not all(p.is_file() and p.stat().st_size for p in paths):
        return False
    try:
        old = read_json(paths[0])
        if (old.get('schema') != 'native_variant_audit_v1' or old.get('sample') != sample['sample']
                or old.get('sex_for_ploidy') != sample['sex'] or not old.get('finished_utc')):
            return False
        for field in ('vcf', 'reference', 'reference_manifest'):
            if old['inputs'][field] != file_info(sample[field]):
                return False
        if old['inputs']['reference_index'] != file_info(sample['reference'] + '.fai'):
            return False
        return True
    except (ValueError, KeyError, OSError, TypeError, AttributeError):
        return False


def valid_mapping(data, sample):
    try:
        return (data.get('sample') == sample['sample'] and data.get('status') == 'complete'
                and data.get('request') == mapping_request(sample)
                and all(isinstance(data['flagstat'][key], dict)
                        for key in ('QC-passed reads', 'QC-failed reads')))
    except (ValueError, KeyError, OSError, TypeError, AttributeError):
        return False


def valid_variant_report(data, sample, directory):
    if not reusable_variant(sample, directory):
        return False
    try:
        totals = data['totals']
        return (isinstance(totals['records'], int)
                and isinstance(totals['filter_status'], dict)
                and isinstance(totals['variant_types'], dict)
                and 'ratio' in totals['pass_called_nonreference_biallelic_snp_titv']
                and isinstance(data['reference_validation']['mismatched_records'], int)
                and isinstance(data['flags'], list)
                and all('code' in flag and 'count' in flag for flag in data['flags']))
    except (KeyError, TypeError, AttributeError):
        return False


def chimp_signature_matches(signature, path=None):
    actual = file_info(path or signature['path'])
    return signature == {'path': actual['path'], 'size': actual['bytes'], 'mtime_ns': actual['mtime_ns']}


def valid_chimp(data, sample, root):
    try:
        if (data.get('schema') != 'chimp_qc_run_v1' or data.get('sample') != sample['sample']
                or data.get('execution_status') != 'complete' or not data.get('output_files')):
            return False
        request = data['request']
        for field in ('bam', 'reference', 'reference_manifest'):
            if not chimp_signature_matches(request[field], sample[field]):
                return False
        index = request['bam_index']
        if index['path'] not in (sample['bam'] + '.bai', sample['bam'] + '.csi', str(Path(sample['bam']).with_suffix('.bai'))):
            return False
        if not chimp_signature_matches(index):
            return False
        if not chimp_signature_matches(request['assets'], root / 'chimp_assets/assets.json'):
            return False
        for signature in data['output_files']:
            if not chimp_signature_matches(signature):
                return False
        if not isinstance(data['identity'], dict) or 'status' not in data['identity']:
            return False
        for key in ('pc2', 'pc4'):
            estimate = data['contamination'][key]
            if (estimate.get('schema') != 'chimp_contamination_v1' or estimate.get('sample') != sample['sample']
                    or estimate.get('execution_status') != 'complete'
                    or estimate.get('status') not in ('exploratory_small_panel_estimate', 'inconclusive_insufficient_markers')):
                return False
        return True
    except (ValueError, KeyError, OSError, TypeError, AttributeError):
        return False


def worker_accounting(launch, expected_variant_tasks=None):
    """Check this launch's terminal scheduler results, not a previous successful JSON."""
    receipt = launch / 'submitted_jobs.json'
    if not receipt.is_file():
        return {'status': 'not_available', 'problems': ['No submitted job receipt for this launch'], 'rows': []}
    jobs = {key: value for key, value in read_json(receipt).items() if key != 'report'}
    if not jobs:
        return {'status': 'report_only', 'problems': [], 'rows': []}
    query = subprocess.run(['sacct', '-X', '--array', '-n', '-P', '-j', ','.join(jobs.values()),
                            '--format=JobID,State,ExitCode'], text=True, capture_output=True)
    if query.returncode:
        return {'status': 'unavailable', 'problems': [query.stderr.strip() or 'sacct failed'], 'rows': []}
    rows, problems, observed = [], [], set()
    for line in query.stdout.splitlines():
        fields = line.strip().split('|')
        if len(fields) < 3:
            continue
        job, state, code = fields[:3]
        base = job.split('_', 1)[0]
        if base not in jobs.values():
            continue
        observed.add(base)
        rows.append({'job': job, 'state': state, 'exit_code': code})
        if state != 'COMPLETED' or code != '0:0':
            problems.append(f'{job}: {state}, exit {code}')
    for name, job in jobs.items():
        if job not in observed:
            problems.append(f'{name} ({job}): accounting result unavailable')
    if 'variants' in jobs and expected_variant_tasks is not None:
        reported = {row['job'] for row in rows}
        for task in range(expected_variant_tasks):
            element = f"{jobs['variants']}_{task}"
            if element not in reported:
                problems.append(f'{element}: array task accounting unavailable')
    return {'status': 'complete' if not problems else 'incomplete', 'problems': problems, 'rows': rows}


def worker_chimp(plan, scripts, prepare):
    samples = [s for s in plan['samples'] if s['species'] == 'chimp']
    if len(samples) != 1:
        raise ValueError('Expected the selected C8861 chimp sample')
    sample = samples[0]
    assets = Path(plan['output_root']) / 'chimp_assets'
    directory = assets if prepare else Path(plan['output_root']) / 'samples' / sample['sample'] / 'chimp'
    command = [sys.executable, scripts / 'cohort_chimp_qc.py', 'prepare' if prepare else 'run',
               '--reference', sample['reference'], '--reference-manifest', sample['reference_manifest'],
               '--output-dir', directory, '--threads', plan['cpus']]
    if prepare:
        command += ['--panel-root', plan['panel_root']]
    else:
        required(assets / 'assets.json')
        command += ['--sample', sample['sample'], '--bam', sample['bam'], '--assets', assets]
    with owned_lock(directory):
        run(command, directory / 'worker.log')


def report(plan, launch):
    root = Path(plan['output_root'])
    accounting = worker_accounting(launch, len(plan['samples']))
    results = {'scope': plan['stage'], 'samples': {}, 'independent_benchmark': plan['independent_benchmark'],
               'missing_checks': [], 'worker_accounting': accounting}
    lines = ['# WGS cohort quality assessment', '',
             'These checks reuse native-reference alignments and calls. They do not rerun mapping, calling, or phasing.', '',
             'Independent variant accuracy benchmarking: **not run — matched independent comparator and confident intervals have not been provided**.', '']
    if accounting['problems']:
        lines += ['**Current launch has failed or unverified worker jobs:**', '']
        lines += ['- ' + item for item in accounting['problems']]
        lines.append('')
    for sample in plan['samples']:
        name = sample['sample']
        row = {'sample': name, 'species': sample['species'], 'previous_qc': read_json(sample['previous_qc'])}
        checks = []
        if plan['stage'] in ('all', 'variants', 'report'):
            checks += [('variants', root / 'samples' / name / 'variants' / f'{name}.variant_audit.json'),
                       ('mapping', root / 'samples' / name / 'variants' / f'{name}.mapping_audit.json')]
        if plan['stage'] in ('all', 'chimp', 'report') and sample['species'] == 'chimp':
            checks += [('chimp', root / 'samples' / name / 'chimp' / f'{name}.chimp_qc.json')]
        lines += [f'## {name}', '']
        for label, path in checks:
            try:
                data = read_json(path)
                if label == 'variants':
                    valid = valid_variant_report(data, sample, path.parent)
                elif label == 'mapping':
                    valid = valid_mapping(data, sample)
                else:
                    valid = valid_chimp(data, sample, root)
            except (ValueError, KeyError, OSError, TypeError, AttributeError):
                valid = False
            if not valid:
                results['missing_checks'].append(str(path))
                lines.append(f'- {label}: **missing, incomplete, or stale**; expected valid current result at `{path}`')
            else:
                row[label] = data
                if label == 'variants':
                    t, ref = data['totals'], data['reference_validation']
                    lines += [f"- Variant records: {t['records']:,}; literal PASS: {t['filter_status'].get('PASS', 0):,}.",
                              f"- All-record SNP/indel counts: {t['variant_types'].get('SNP', 0):,}/{t['variant_types'].get('INDEL', 0):,} (all FILTER states; includes multiallelic records).",
                              f"- PASS called nonreference biallelic SNP Ti/Tv: {t['pass_called_nonreference_biallelic_snp_titv']['ratio']}.",
                              f"- REF mismatches: {ref['mismatched_records']:,}; detailed GQ/DP/allele-balance distributions and ploidy observations are in `{path.name}`."]
                    if data['flags']:
                        lines.append('- **Findings requiring review:** ' + '; '.join(f"{f['code']}={f['count']}" for f in data['flags']) + '.')
                elif label == 'chimp':
                    identity = data['identity']
                    lines.append(f"- Lane identity: {identity.get('status')}; relatedness {identity.get('minimum_relatedness')}–{identity.get('maximum_relatedness')}.")
                    for key in ('pc2', 'pc4'):
                        estimate = data['contamination'][key]
                        lines.append(f"- {key.upper()} contamination: {estimate['status']}; FREEMIX {estimate.get('freemix_percent')}%.")
                else:
                    lines.append(f'- Mapping and original duplicate-marking metrics: `{path.name}`.')
        if sample['species'] == 'human':
            previous = row['previous_qc']
            identity = previous.get('identity', {})
            con = previous.get('contamination', {})
            lines += [f"- Existing human identity: {identity.get('status')}; relatedness range {identity.get('minimum_relatedness')}–{identity.get('maximum_relatedness')}.",
                      f"- Existing human contamination estimate: {con.get('freemix_percent')}%; reused from completed QC."]
        else:
            lines += ['- Chimp lane comparisons establish consistency among sequencing runs, not independently verified donor identity.',
                      '- Chimp contamination estimates use only 11 western reference donors; PC2/PC4 sensitivity is exploratory, not validated absence of contamination.']
        lines.append('')
        results['samples'][name] = row
    results['status'] = 'incomplete' if results['missing_checks'] or accounting['problems'] else 'complete_requested_qc'
    lines += [f"Execution status: **{results['status']}**. Completed execution is not a biological pass.", '']
    lines += ['## Remaining independent evidence', '', plan['independent_benchmark']['needed'], '',
              'No precision, recall, truth-based switch error, or external donor-identity claim is inferred from these QC summaries.', '']
    atomic_json(root / 'WGS_quality_summary.json', results)
    (root / 'WGS_quality_summary.md').write_text('\n'.join(lines))
    target = root / 'WGS_quality_results.zip'
    partial = target.with_name(target.name + '.partial')
    with zipfile.ZipFile(partial, 'w', zipfile.ZIP_DEFLATED) as archive:
        for path in (root / 'WGS_quality_summary.json', root / 'WGS_quality_summary.md'):
            archive.write(path, path.name)
        for sample in plan['samples']:
            directory = root / 'samples' / sample['sample']
            if directory.exists():
                for path in sorted(directory.rglob('*')):
                    if path.is_file() and path.suffix in ('.json', '.tsv', '.txt', '.md', '.log', '.html'):
                        archive.write(path, str(path.relative_to(root)))
        assets = root / 'chimp_assets'
        for filename in ('assets.json', 'prepare.log', 'worker.log'):
            path = assets / filename
            if path.is_file():
                archive.write(path, 'chimp_assets/' + filename)
        for path in sorted((launch / 'logs').glob('*')):
            if path.is_file():
                # Keep bounded stderr/stdout diagnostics in the returned report, not a duplicate of every runtime file.
                with path.open('rb') as handle:
                    handle.seek(max(0, path.stat().st_size - 65536))
                    archive.writestr('job_logs/' + path.name, handle.read())
    partial.replace(target)
    print(f'Quality report: {target}', flush=True)
    if results['status'] == 'incomplete':
        raise ValueError('Requested QC incomplete; report archive includes available results and job logs')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--cohort-root', type=Path, default=ROOT)
    parser.add_argument('--output-root', type=Path)
    parser.add_argument('--chimp-panel-root', type=Path)
    parser.add_argument('--samples', nargs='+', default=list(SUPPORTED))
    parser.add_argument('--stage', choices=('all', 'variants', 'chimp', 'report'), default='all')
    parser.add_argument('--cpus', type=int, default=4)
    parser.add_argument('--mem-gb', type=int, default=16)
    parser.add_argument('--partition', default='foreground_b')
    parser.add_argument('--time', default='7-00:00:00')
    parser.add_argument('--max-concurrent', type=int, default=None)
    parser.add_argument('--submit', action='store_true')
    parser.add_argument('--worker', choices=('assets', 'chimp', 'variants', 'report'), help=argparse.SUPPRESS)
    parser.add_argument('--plan', type=Path, help=argparse.SUPPRESS)
    parser.add_argument('--task-id', type=int, help=argparse.SUPPRESS)
    args = parser.parse_args()
    if not args.worker:
        return submit(args)
    plan = read_json(required(args.plan))
    scripts = Path(__file__).resolve().parent
    if args.worker == 'variants':
        worker_variants(plan, args.task_id, scripts)
    elif args.worker == 'assets':
        worker_chimp(plan, scripts, True)
    elif args.worker == 'chimp':
        worker_chimp(plan, scripts, False)
    else:
        report(plan, args.plan.parent)


if __name__ == '__main__':
    try:
        main()
    except (ValueError, OSError, KeyError, RuntimeError, subprocess.CalledProcessError) as error:
        print(f'WGS quality assessment failed: {error}', file=sys.stderr)
        sys.exit(1)
