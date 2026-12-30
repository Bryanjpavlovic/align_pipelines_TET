"""Reconcile a production inventory against one stopped production checkpoint."""
from collections import Counter
from copy import deepcopy
import csv
import hashlib
import io
import json
import os
import re
from pathlib import Path
import zipfile

import native_retry
from job_submit import ARMS as SPECIES

ARMS = {species:str(i) for i,species in enumerate(SPECIES,1)}
EXPECTED_JOBS = {'adopt': 'COMPLETED', 'population': 'FAILED', 'call': 'FAILED',
                 'read': 'OUT_OF_MEMORY'}


class Deferred(RuntimeError):
    """An existing job or unresolved submission owns this checkpoint."""


def load_plan(path, species):
    """Select only reviewed failure classes. Revalidate every row under lock."""
    actions = {
        ('population','COMPLETED','population_optional_index_candidate',
         'adopt verified population output'): 'adopt',
        ('population','FAILED','worker_error','diagnose worker and retry'): 'population',
        ('call','FAILED','missing_input','resolve missing input or program before retry'): 'call',
        ('read_phase','OUT_OF_MEMORY','out_of_memory','retry with more memory'): 'read',
    }
    scope = {}
    seen = set()
    with zipfile.ZipFile(path) as z, z.open('tasks.tsv') as f:
        fields = {'species', 'task', 'current_job_id', 'workflow_state', 'stage', 'slurm_state',
                  'recovery_action', 'reuse_check', 'requested_memory', 'suggested_retry_memory',
                  'sample', 'contig', 'required_dependencies', 'optional_dependencies', 'evidence_class'}
        reader = csv.DictReader(io.TextIOWrapper(f, encoding='utf8'), delimiter='\t')
        if z.namelist().count('tasks.tsv') != 1 or not fields.issubset(reader.fieldnames or []):
            raise ValueError('Expected one production inventory table with task ownership fields')
        for row in reader:
            if row['species'] != species:
                continue
            name = row['task']
            if name in seen or not re.fullmatch(r'[A-Za-z0-9_.-]+', name) or name in ('.','..'):
                raise ValueError(f'Invalid or duplicate task {name}')
            seen.add(name)
            job = row['current_job_id']
            if (row['workflow_state'] == 'blocked' and not job
                    and row['recovery_action'] == 'resume after prerequisites'):
                action = 'reopen'
            elif row['workflow_state'] == 'failed' and re.fullmatch('[0-9]+', job):
                action = actions.get(tuple(row[k] for k in
                    ('stage','slurm_state','evidence_class','recovery_action')))
                if (not action or (action == 'adopt' and row['reuse_check'] != 'validated')
                        or (action == 'read' and (row['requested_memory'],
                            row['suggested_retry_memory']) != ('32G','64G'))):
                    print(f'Skipping unsupported failure {name}')
                    continue
            else:
                continue
            scope[name] = dict(action=action, job=job, sample=row['sample'],
                               stage=row['stage'], contig=row['contig'],
                               deps=json.loads(row['required_dependencies']),
                               optional_deps=json.loads(row['optional_dependencies']))
    if not seen:
        raise ValueError(f'No inventory for {species}')
    return {species: scope}


def _job(task):
    return str(task.get('job_id') or '')


class Ownership(dict):
    """Observed allocator states plus journal events verified under the same locks."""

    def __init__(self, jobs, events, paths, controller):
        super().__init__(jobs)
        self.events = events
        self.paths = paths
        self.controller = controller


def _resolve(runtime, item, label):
    saved = dict(item)
    saved.pop('job_id', None)
    try:
        runtime.engine.reconcile_intent(saved)
    except Exception as exc:
        raise Deferred(f'{label}: submission token could not be reconciled: {exc}') from exc
    if saved.get('state') != 'submitted' or not _job(saved).isdigit():
        raise Deferred(f'{label}: submission token outcome is unresolved')
    return saved


def _events(runtime, root, state):
    # Prior Slurm-managed controllers write a per-worker receipt before their
    # next full state save. The durable queue can therefore be newer than state.
    directory = root / 'scheduler_intents'
    if directory.is_symlink():
        raise Deferred(f'Redirected submission journal directory: {directory}')
    events, paths = {}, []
    for path in sorted(directory.glob('*.json')):
        name = path.stem
        if name not in state['tasks'] or path.is_symlink() or not path.is_file():
            raise Deferred(f'Unknown or redirected scheduler journal: {path}')
        record = json.loads(path.read_bytes())
        token = record.get('submission_token', '')
        permitted = {'submission_token', 'state', 'job_id', 'intent_at', 'submitted_at',
                     'scheduler_note', 'error'}
        if (set(record) - permitted or not re.fullmatch('phase_s0' + state['session']
                + '_[a-f0-9]{18}', token) or record.get('state') not in
                ('pending', 'failed', 'submitting', 'submitted')):
            raise Deferred(f'Malformed scheduler journal: {path}')
        task = state['tasks'][name]
        paths.append(path)
        if task.get('submission_token') == token and task['state'] in runtime.DONE | {'failed', 'blocked'}:
            continue
        if task['state'] in runtime.DONE or task.get('imported_from') or task.get('ownership_conflict'):
            raise Deferred(f'Unmatched scheduler journal for protected task: {name}')
        # Prefer the full checkpoint when it already records a later disposition
        # of the same intent (e.g. receipt was saved before unlinking its journal).
        if (task.get('submission_token') == token and task['state'] == 'submitted'
                and record['state'] == 'submitting' and _job(task).isdigit()):
            continue
        if (task.get('submission_token') not in (None, token) and
                task['state'] in ('submitted', 'submitting')):
            raise Deferred(f'Two separate submission tokens claim {name}')
        events[name] = record
    for name, task in state['tasks'].items():
        effective = events.get(name, task)
        if effective['state'] == 'submitting':
            events[name] = _resolve(runtime, effective, name)
    return events, paths


def ensure_idle(runtime, root, state, plan):
    """Read-only. Caller holds controller.lock followed by launch.lock through submission."""
    species = state.get('species')
    if (species not in ARMS or species not in plan or state.get('schema') != 'species_production_v1'
            or state.get('session') != ARMS[species] or state.get('release') != str(runtime.RELEASE)
            or state.get('release_hash') != runtime.release_hash() or not state.get('tasks')):
        raise ValueError('Existing species plan does not match the pinned production deployment')
    controller_intent = None
    if state.get('controller_intent'):
        controller_intent = _resolve(runtime, state['controller_intent'], species + ' controller')
    controller = _job(controller_intent) if controller_intent else str(state.get('controller_job') or '')
    if not controller.isdigit():
        raise Deferred(f'{species}: cannot identify the recorded controller allocation')
    required = {controller}
    tasks = state['tasks']
    events, paths = _events(runtime, root, state)
    for name, task in tasks.items():
        effective = events.get(name, task)
        if effective['state'] == 'submitted':
            if not _job(effective).isdigit():
                raise Deferred(f'{species}/{name}: recorded submission has no allocation ID')
            required.add(_job(effective))
    # Old worker IDs remain in checkpoint records after validation failures.
    # Request only IDs we might actually act on, independently of later completions.
    candidates = {row['job'] for name, row in plan[species].items()
                  if row['job'] and name in tasks and _job(tasks[name]) == row['job']
                  and tasks[name]['state'] in ('failed', 'pending', 'blocked')}
    jobs = runtime.scheduler(required | candidates)
    for job in sorted(required):
        status = jobs.get(job)
        if status not in runtime.FINISHED:
            raise Deferred(f'{species}: allocation {job} is {status or "absent from accounting"}')
    return Ownership(jobs, events, paths, controller_intent)


def _backup(root, raw):
    path = root / 'state.json'
    dest = root / f'state.before_inventory_recovery.{hashlib.sha256(raw).hexdigest()}.json'
    try:
        os.link(path, dest)
    except FileExistsError:
        if dest.is_symlink() or dest.read_bytes() != raw:
            raise ValueError(f'Conflicting checkpoint backup at {dest}')
    return str(dest)


def _verify_task(root, name, task, row, species):
    req = task['request']
    stage = req.get('operation') or req.get('kind') or task.get('engine')
    if (task.get('id') != name or req.get('species') != species
            or req.get('sample') != row['sample'] or stage != row['stage']
            or (req.get('contig') or req.get('chrom') or '') != row['contig']
            or task.get('deps') != row['deps'] or task.get('optional_deps') != row['optional_deps']):
        raise ValueError('Live task identity or dependencies differ from inventory')
    if task.get('imported_from') or task.get('ownership_conflict'):
        raise ValueError('Task has imported or conflicting ownership')
    path = root / 'jobs' / name / 'outputs' / 'artifact.json'
    if Path(task['artifact']) != path or path.resolve() != path:
        raise ValueError('Receipt path differs from owned production path')
    if row['action'] != 'reopen':
        expected = ('population', 'population') if row['action'] in ('adopt', 'population') else (
            'native', 'reads' if row['action'] == 'read' else 'call')
        if (task.get('engine'), task.get('resource')) != expected or task.get('command'):
            raise ValueError('Unexpected native worker command or resource binding')
    return path


def _reopen(task, original):
    # The native controller persists the next intent before sbatch returns. A stale
    # ID/token from a prior attempt must never be mistaken for that new submission.
    history = {key: task.pop(key) for key in
               ('job_id', 'submission_token', 'submitted_at', 'intent_at', 'error', 'scheduler_note')
               if key in task}
    task['inventory_recovery'] = {'action': original, 'prior': history}
    task.update(state='watching' if task.get('previous') else 'pending', job_id=None)


def prepare_state(runtime, root, state, plan, *, ownership=None):
    """Under both native locks, validate, back up and atomically update one run.

    runtime.validated must include the patched population publication validator.
    Pass ownership only from ensure_idle called in this same critical section.
    Individual task validation problems are returned under issues.
    """
    root = Path(root)
    jobs = ensure_idle(runtime, root, state, plan) if ownership is None else ownership
    path = root / 'state.json'
    if path.is_symlink():
        raise ValueError(f'Redirected production checkpoint at {path}')
    raw = path.read_bytes()
    if json.loads(raw) != state:
        raise ValueError('Locked checkpoint differs from the state supplied for reconciliation')
    journal_backup = None
    if jobs.events or jobs.paths or jobs.controller:
        # First commit the journal replay by itself. If interrupted after save,
        # replay is idempotent. Remove journals before resetting any old token.
        journal_backup = _backup(root, raw)
        merged = deepcopy(state)
        for name, event in jobs.events.items():
            merged['tasks'][name].update(event)
        if jobs.controller:
            merged['controller_job'] = _job(jobs.controller)
            merged.pop('controller_intent', None)
        if merged != state:
            runtime.save(path, merged)
            state.clear()
            state.update(merged)
            raw = path.read_bytes()
        for journal in jobs.paths:
            journal.unlink()
    species = state['species']
    scope = plan[species]
    staged = deepcopy(state)
    tasks = staged['tasks']
    count = Counter(_job(t) for t in tasks.values() if _job(t) and not t.get('imported_from'))
    result = {'adopted': [], 'retry': [], 'reopened': [], 'issues': {},
              'native_preparation': {}, 'backup': journal_backup}

    def checkpoint_backup():
        if result['backup'] is None:
            result['backup'] = _backup(root, raw)

    eligible = {}
    for name, row in scope.items():
        task = tasks.get(name)
        if task is None:
            result['issues'][name] = 'Inventory task missing from live plan'
            continue
        if task['state'] in runtime.DONE or task['state'] in ('submitted', 'submitting', 'watching'):
            continue
        # A newer attempt, or a prepared checkpoint after a launcher interruption,
        # belongs to the live controller. Never reissue the inventory attempt.
        if (task.get('inventory_recovery') and row['action'] != 'reopen') or _job(task) != row['job']:
            if task['state'] in ('failed', 'blocked') and row['action'] != 'reopen':
                result['issues'][name] = 'A later attempt owns the current failure; see live checkpoint'
            continue
        if row['action'] == 'reopen' and task['state'] != 'blocked':
            continue
        if row['action'] != 'reopen' and task['state'] not in ('failed', 'pending', 'blocked'):
            continue
        try:
            receipt = _verify_task(root, name, task, row, species)
            if row['action'] == 'reopen':
                if receipt.exists():
                    raise ValueError('Unexpected publication for an unsubmitted blocked task')
                eligible[name] = row
                continue
            job = row['job']
            if count[job] != 1 or jobs.get(job) != EXPECTED_JOBS[row['action']]:
                raise ValueError(f'Allocation {job} has ambiguous ownership or unexpected live '
                                 f'state {jobs.get(job) or "unknown"}')
            if not all(dep in tasks for dep in row['deps'] + row['optional_deps']):
                raise ValueError('A required or optional dependency is missing from the live plan')
            threads = runtime.RESOURCES[task['resource']][0]
            if row['action'] == 'population':
                request_path = receipt.parent.parent / 'request.json'
                if request_path.exists() and json.loads(request_path.read_bytes()) != task['request']:
                    raise ValueError('Saved population worker request differs from the live checkpoint')
            if row['action'] in ('call', 'read'):
                checkpoint_backup()
                result['native_preparation'][name] = native_retry.prepare_native_retry(
                    dict(task, state='failed'), runtime.RELEASE, threads, apply=True)
            if receipt.exists() or row['action'] == 'adopt':
                status = runtime.validated(task)
                if status not in runtime.DONE:
                    raise ValueError('No valid published result for the scheduled attempt')
                task['inventory_recovery'] = {'action': 'adopt', 'prior_error': task.pop('error', None)}
                task['state'] = status
                result['adopted'].append(name)
            else:
                _reopen(task, row['action'])
                result['retry'].append(name)
        except Exception as exc:
            # A per-worker mismatch must not prevent independent lineages from advancing.
            result['issues'][name] = str(exc)
            # A prior blanket reset may have set an original failed row pending
            # without validating it. Do not let native poll dispatch it on error.
            if task['state'] == 'pending' and not task.get('ownership_conflict') and not task.get('imported_from'):
                task.update(state='failed', error=f'Inventory recovery: {exc}')

    visiting = set()

    def release_dependents(name):
        task = tasks[name]
        if name not in eligible or task['state'] != 'blocked':
            return task['state'] in runtime.DONE or task['state'] in ('pending', 'watching', 'submitted')
        if name in visiting:
            result['issues'][name] = 'Dependency cycle in live checkpoint'
            return False
        visiting.add(name)
        required = task['deps'] if task.get('allow_failed_optional') else task['deps'] + task['optional_deps']
        if any(d not in tasks for d in task['deps'] + task['optional_deps']):
            result['issues'][name] = 'Live checkpoint lacks a scheduled dependency'
            ready = False
        else:
            ready = all(release_dependents(d) for d in required)
        visiting.remove(name)
        del eligible[name]
        if ready:
            if task.get('inventory_recovery'):
                task['state'] = 'watching' if task.get('previous') else 'pending'
                task.pop('error', None)
            else:
                _reopen(task, 'reopen')
            result['reopened'].append(name)
        return ready

    for name in list(eligible):
        release_dependents(name)
    if staged != state:
        checkpoint_backup()
        runtime.save(path, staged)
        state.clear()
        state.update(staged)
    return result
