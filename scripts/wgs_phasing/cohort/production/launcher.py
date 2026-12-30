"""Stage production dispatch and reconcile one stopped session."""
import argparse
from collections import Counter
from contextlib import contextmanager
from datetime import datetime
import fcntl
import hashlib
import getpass
import json
import os
from pathlib import Path
import re
import shlex
import subprocess
import sys
import tempfile
import time
import uuid

from dispatch import configure, placement
from job_submit import ARMS as SPECIES, PANEL
from reconcile import Deferred, ensure_idle, prepare_state
import routing
from state_recovery import runtime_and_root


RECOVERY = Path('/mnt/beegfs/home/b/WGS_Phasing_Finalization/production_recovery')
PRODUCTION = PANEL / 'production'
PYTHON = '/nvme/software/envs/phasing-1.0-python/bin/python'
MEMBERS = ('launcher.py', 'dispatch.py', 'dispatch_sbatch.py', 'reconcile.py', 'native_retry.py',
           'population.py', 'pop_worker.py', 'scheduler_mode.py',
           'routing.py', 'job_submit.py', 'state_recovery.py')
FINISHED = {'COMPLETED', 'FAILED', 'OUT_OF_MEMORY', 'CANCELLED', 'TIMEOUT', 'NODE_FAIL',
            'BOOT_FAIL', 'DEADLINE', 'PREEMPTED', 'REVOKED', 'SPECIAL_EXIT'}


def root_for(number):
    return PRODUCTION / f'Session{number:02d}_{SPECIES[number-1]}'


def read_state(number):
    return json.loads((root_for(number)/'state.json').read_text())


def write_atomically(dest, payload, mode=0o640):
    with tempfile.NamedTemporaryFile(prefix='.partial-', dir=dest.parent, delete=False) as handle:
        tmp = Path(handle.name)
        try:
            handle.write(payload)
            handle.flush()
            os.fchmod(handle.fileno(), mode)
            os.fsync(handle.fileno())
            os.replace(tmp, dest)
        finally:
            tmp.unlink(missing_ok=True)


def save(dest, data):
    write_atomically(dest, (json.dumps(data, indent=2, sort_keys=True)+'\n').encode())


@contextmanager
def exclusive(path):
    with path.open('a') as handle:
        fcntl.flock(handle, fcntl.LOCK_EX)
        yield


def fingerprint(files):
    h = hashlib.sha256()
    for name, data in sorted(files.items()):
        h.update(name.encode() + b'\0' + hashlib.sha256(data).digest())
    return h.hexdigest()


def stage(plan=None):
    files = {name: Path(__file__).with_name(name).read_bytes() for name in MEMBERS}
    files['bin/sbatch'] = files['dispatch_sbatch.py']
    if plan is not None:
        files['recovery_scope.json'] = json.dumps(plan, sort_keys=True).encode()
    directory = RECOVERY / fingerprint(files)
    if directory.resolve() != directory:
        raise ValueError('Recovery path is redirected')
    directory.mkdir(parents=True, exist_ok=True)
    if directory.is_symlink():
        raise ValueError(f'Redirected package directory {directory}')
    with exclusive(directory/'stage.lock'):
        adapter = directory/'bin'
        if adapter.is_symlink():
            raise ValueError(f'Redirected adapter directory {adapter}')
        adapter.mkdir(exist_ok=True)
        for member, data in files.items():
            path = directory/member
            mode = 0o750 if member == 'bin/sbatch' else 0o640
            if path.is_symlink():
                raise ValueError(f'Redirected staged package member {path}')
            if path.exists():
                if path.read_bytes() != data:
                    raise ValueError(f'Different package contents at {path}')
                if member == 'bin/sbatch' and path.stat().st_mode & 0o777 != mode:
                    path.chmod(mode)
            else:
                write_atomically(path, data, mode)
    return directory


def journal(directory, number):
    return directory / f'preparation-{SPECIES[number-1]}.json'


def _slurm(*args):
    result = subprocess.run(list(args), text=True, capture_output=True, timeout=60, check=True)
    return [line.strip().split('|') for line in result.stdout.splitlines() if line.strip()]


def _state(word):
    return word.split()[0].upper().rstrip('+') if word.split() else ''


def job_state(job):
    """Prefer an active allocation; query exact allocation rows when it leaves the queue."""
    if not str(job).isascii() or not str(job).isdigit():
        return 'UNKNOWN'
    # Query by user, since squeue -j for a retired job may itself exit nonzero.
    user = os.environ.get('USER') or getpass.getuser()
    rows = _slurm('squeue', '--local', '-h', '-u', user, '-o', '%i|%T')
    active = {_state(row[1]) for row in rows if len(row) == 2 and row[0] == str(job)}
    if len(active) == 1:
        return active.pop()
    if active:
        return 'UNKNOWN'
    rows = _slurm('sacct', '-X', '-n', '-P', '-j', str(job), '-o', 'JobIDRaw,State')
    seen = {_state(row[1]) for row in rows if len(row) == 2 and row[0] == str(job)}
    return seen.pop() if len(seen) == 1 else 'UNKNOWN'


def resolve_token(record):
    token = record['token']
    since = datetime.fromtimestamp(record['created_at']-300).strftime('%Y-%m-%dT%H:%M:%S')
    queue = _slurm('squeue', '--local', '-h', '-n', token, '-o', '%i|%j')
    history = _slurm('sacct', '-X', '-n', '-P', '--starttime', since, '--name', token,
                     '-o', 'JobIDRaw,JobName%128')
    found = {row[0] for row in [*queue, *history]
             if len(row) == 2 and row[0].isascii() and row[0].isdigit() and row[1] == token}
    if len(found) > 1:
        raise ValueError(f'Multiple Slurm allocations with preparation token {token}')
    return found.pop() if found else None


def _old_record(directory, number):
    path = journal(directory, number)
    return json.loads(path.read_text()) if path.is_file() else None


def submit_arm(directory, number):
    if number not in range(1, 5):
        raise ValueError('Invalid session')
    species = SPECIES[number-1]
    record_path = journal(directory, number)
    with exclusive(directory/f'submit-{species}.lock'):
        prior = _old_record(directory, number)
        if prior and prior.get('submission') != 'rejected':
            job = prior.get('job_id')
            if not job:
                job = resolve_token(prior)
                if not job:
                    raise Deferred(f"{species} preparation token {prior['token']} awaits scheduler reconciliation")
                prior.update(job_id=job, submission='accepted')
                save(record_path, prior)
            state = job_state(job)
            if state not in FINISHED:
                return f'{species} preparation {job} {state}; log {directory}/prepare-{species}-{job}.log'

        live = read_state(number)
        controller = live.get('controller_job')
        # An intent may already name a different, terminal controller. Only the
        # compute reconciler resolves that handoff while holding the native locks.
        needs_reconciliation = bool(live.get('controller_intent') or
                                    next((root_for(number)/'scheduler_intents').glob('*.json'), None))
        if controller and not live.get('controller_intent'):
            state = job_state(controller)
            if state != 'UNKNOWN' and state not in FINISHED:
                return f'{species} existing controller {controller} {state}; log {root_for(number)}/logs/controller.{controller}.log'
        if not needs_reconciliation and all(t['state'] in ('complete', 'held') for t in live['tasks'].values()):
            return f'{species} all production tasks already complete or held'
        if (prior and not needs_reconciliation and prior.get('result') in ('controller_submitted', 'terminal')
                and all(t['state'] in ('complete', 'held', 'failed', 'blocked') for t in live['tasks'].values())
                and not prior.get('has_issues')):
            counts = Counter(t['state'] for t in live['tasks'].values())
            return (f"{species} has {counts['failed']} failed and {counts['blocked']} blocked tasks after recovery. "
                    f"Inspect the current failures and worker logs; checkpoint {root_for(number)}/state.json")

        route = placement('recovery_'+species, routing.discover())
        script = directory/f'prepare-{species}.sbatch'
        body = ('#!/bin/bash -l\nset -eo pipefail\numask 0002\nmodule purge\n'
                'module load miniforge/3 phasing/1.0\n'
                'export TMPDIR='+shlex.quote(str(directory/'tmp'))+'/prepare-"$SLURM_JOB_ID"\n'
                'mkdir -p "$TMPDIR"\n'
                'export PYTHONDONTWRITEBYTECODE=1 PYTHONUNBUFFERED=1 SLURM_EXPORT_ENV=ALL\n'
                'exec '+shlex.join([PYTHON, '-B', str(directory/'launcher.py'), 'prepare',
                                     '--session', str(number)])+'\n')
        write_atomically(script, body.encode(), 0o740)
        token = f'phase_prep_{species}_{uuid.uuid4().hex[:16]}'
        record = dict(species=species, token=token, created_at=time.time(), submission='submitting',
                      placement=route, job_id=None)
        if prior:
            save(directory/f"{prior['token']}.json", prior)
        save(record_path, record)
        cmd = ['sbatch', '--parsable', '--job-name', token, *route, '--cpus-per-task=1', '--mem=4G',
               '--time=7-00:00:00', '--chdir='+str(directory),
               '--output='+str(directory/f'prepare-{species}-%j.log'), '--export=ALL', str(script)]
        try:
            outcome = subprocess.run(cmd, text=True, capture_output=True, timeout=120)
        except FileNotFoundError as exc:
            record.update(submission='rejected', reason=str(exc))
            save(record_path, record)
            raise
        if outcome.returncode:
            error = (outcome.stderr or outcome.stdout).strip()
            if any(word in error.lower() for word in ('invalid partition', 'invalid account',
                   'invalid qos', 'invalid time limit', 'invalid constraint', 'maxsubmitjob',
                   'job violates accounting/qos policy', 'requested node configuration is not available')):
                record['submission'] = 'rejected'
            record['reason'] = error
            save(record_path, record)
            raise RuntimeError(f'{species} preparation submission {record["submission"]}, token {token}: {error}')
        match = re.fullmatch(r'([0-9]+)(?:;[^\s;]+)?', outcome.stdout.strip())
        if not match:
            raise Deferred(f'{species} sbatch reply {outcome.stdout.strip()!r} requires reconciliation of token {token}')
        job = match.group(1)
        record.update(job_id=job, submission='accepted')
        save(record_path, record)
        return f'{species} preparation {job} {" ".join(route)}; log {directory}/prepare-{species}-{job}.log'


def run_arm(directory, number):
    if number not in range(1, 5):
        raise ValueError('Invalid session')
    species = SPECIES[number-1]
    job = os.environ.get('SLURM_JOB_ID', '')
    token = os.environ.get('SLURM_JOB_NAME', '')
    if not job.isascii() or not job.isdigit():
        raise ValueError('Preparation requires its own Slurm allocation')
    path = journal(directory, number)
    lock = directory/f'submit-{species}.lock'
    with exclusive(lock):
        record = _old_record(directory, number)
        if not record or token != record['token'] or record.get('job_id') not in (None, job):
            raise ValueError(f'Allocation {job} does not own the {species} preparation token')
        record.update(job_id=job, submission='accepted')
        save(path, record)
    summary = directory/f'prepare-{species}-{job}.json'
    report = dict(species=species, job_id=job, token=token)
    try:
        runtime, root = runtime_and_root(number)
        configure(runtime, directory)
        files = {name: (directory / name).read_bytes()
                 for name in (*MEMBERS, 'bin/sbatch', 'recovery_scope.json')}
        if fingerprint(files) != directory.name:
            raise ValueError('Staged sources or inventory changed')
        plan = json.loads(files['recovery_scope.json'])
        with runtime.lock(root/'controller.lock', wait=False), runtime.lock(root/'launch.lock', wait=False):
            state = runtime.load(root/'state.json')
            owner = ensure_idle(runtime, root, state, plan)
            changes = prepare_state(runtime, root, state, plan, ownership=owner)
            counts = Counter(t['state'] for t in state['tasks'].values())
            report.update(changes=changes, result='prepared', has_issues=bool(changes.get('issues')),
                          failed=counts['failed'], blocked=counts['blocked'])
            print(f"{species} adopted {len(changes.get('adopted', []))}, scheduled for retry "
                  f"{len(changes.get('retry', []))}, reopened {len(changes.get('reopened', []))}, "
                  f"issues {len(changes.get('issues', {}))}; current checkpoint has "
                  f"{counts['failed']} failed and {counts['blocked']} blocked tasks", flush=True)
            save(summary, report)
            if any(t['state'] not in runtime.TERMINAL for t in state['tasks'].values()):
                runtime.controller_job(root, str(number), state)
                report.update(result='controller_submitted', controller_job=state['controller_job'])
            else:
                report.update(result='terminal')
    except (Deferred, BlockingIOError) as exc:
        report.update(result='deferred', reason=str(exc))
    except Exception as exc:
        report.update(result='error', reason=str(exc))
        raise
    finally:
        save(summary, report)
        with exclusive(lock):
            latest = _old_record(directory, number)
            if latest and latest['token'] == token:
                latest.update({k:v for k,v in report.items() if k != 'changes'})
                latest['summary'] = str(summary)
                save(path, latest)
        print(f"{species} preparation {job}: {report.get('result')}, "
              f"controller {report.get('controller_job') or '-'}, {report.get('reason', '')} {summary}", flush=True)
    unresolved = report['result'] == 'terminal' and (report.get('failed') or report.get('blocked'))
    return int(bool(unresolved or report['result'] == 'deferred' or report.get('has_issues')))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument('action', choices=['prepare'])
    parser.add_argument('--session', type=int, choices=range(1, 5), required=True)
    args = parser.parse_args()
    directory = Path(__file__).resolve().parent
    if directory.parent != RECOVERY:
        parser.error('Preparation runs from staged source')
    sys.exit(run_arm(directory, args.session))
