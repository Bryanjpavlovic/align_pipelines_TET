"""Reconcile scheduler receipts and dispatch within the session budget."""
from collections import Counter
import re
from pathlib import Path
import subprocess
import time
import uuid


class ValidationDeferred(subprocess.SubprocessError):
    """Production data or the validation runtime is temporarily unavailable."""


def submission_policy(error):
    message = str(error).lower()
    # A detailed Slurm reason may precede its generic one-line explanation.
    if re.search(r'(?:qos|assoc|max)[a-z]*(?:perjoblimit|wall(duration)?perjob)', message):
        return 'rejected'
    if any(term in message for term in (
        'maxsubmitjob', 'maxsubmitpu', 'maximum job count', 'maxjobcount',
        'maximum number of jobs', 'too many submit', 'job submit limit reached',
        'job submission rate limit',
    )):
        return 'queue_limit'
    if 'job violates accounting/qos policy' in message or 'job submit limit' in message:
        return 'ambiguous_policy'
    return None


def restore_intents(runtime, tasks, directory):
    """Replay only submissions made since the last full state checkpoint."""
    paths = list(directory.glob('*.json'))
    for path in paths:
        task = tasks[path.stem]
        event = runtime.load(path)
        if task.get('submission_token') == event['submission_token'] and task['state'] in runtime.TERMINAL:
            continue
        task.update(event)
    return paths


def check_finished(runtime, tasks):
    changed = False
    for task in tasks.values():
        if task['state'] == 'submitting':
            try:
                runtime.engine.reconcile_intent(task)
            except (OSError, ValueError, subprocess.SubprocessError) as exc:
                task['scheduler_note'] = f'Cannot reconcile token {task["submission_token"]}: {exc}'
            changed = True
    submitted = [t for t in tasks.values() if t['state'] == 'submitted']
    states = runtime.scheduler([t['job_id'] for t in submitted])
    for task in submitted:
        slurm = states.get(str(task['job_id']))
        if slurm not in runtime.FINISHED:
            continue
        try:
            result = runtime.validated(task)
            if not result:
                raise ValueError(f'Slurm {slurm}, completion receipt absent')
            task['state'] = result
            task.pop('scheduler_note', None)
        except ValidationDeferred as exc:
            task['scheduler_note'] = f'Awaiting publication validation: {exc}'
        except (OSError, ValueError, KeyError) as exc:
            task.update(state='failed', error=str(exc))
        changed = True
    return changed


def submit_one(runtime, root, session, partition, name, task, journal):
    """Persist one scheduler submission and classify its result."""
    cpus, memory = runtime.RESOURCES[task['resource']]
    out = root/'jobs'/name/'outputs' if task['engine'] == 'bonobo' else Path(task['artifact']).parent
    try:
        out.mkdir(parents=True, exist_ok=True)
        runtime.save(out.parent/'request.json', task['request'])
        argv = runtime.engine.command(task, out, cpus)
    except (OSError, KeyError, ValueError) as exc:
        task.update(state='failed', error=str(exc))
        return 'failed'

    # Atomic, per-task intent preceding sbatch. A crash during the call can only
    # reconcile this unique token; it can never resubmit a second copy blindly.
    token = f'phase_s0{session}_{uuid.uuid4().hex[:18]}'
    event = dict(state='submitting', job_id=None, submission_token=token, intent_at=time.time())
    runtime.save(journal, event)
    try:
        job = runtime.submit(root, name, argv, cpus, memory, partition, token)
    except (OSError, ValueError, RuntimeError, subprocess.SubprocessError) as exc:
        policy = submission_policy(exc)
        if policy in ('queue_limit','ambiguous_policy'):
            # Explicit refusal, no job exists. Recheck next poll and give other
            # requests a turn in case only this request's size is restricted.
            event.update(state='pending', scheduler_note=f'Slurm refused submission: {exc}')
            result = policy
        elif policy == 'rejected' or isinstance(exc, runtime.SubmissionRejected) or str(exc).startswith('Phasing sbatch adapter:'):
            event.update(state='failed', error=str(exc))
            result = 'failed'
        else:
            event['scheduler_note'] = f'Submission outcome uncertain; reconciling token {token}: {exc}'
            result = 'backpressure'
    else:
        event.update(state='submitted', job_id=job, submitted_at=time.time())
        result = 'submitted'
    task.pop('scheduler_note', None)
    task.update(event)
    runtime.save(journal, event)
    return result


def poll(runtime, root, state, session):
    tasks = state['tasks']
    directory = root/'scheduler_intents'
    directory.mkdir(exist_ok=True)
    outstanding = set(restore_intents(runtime, tasks, directory))
    dirty = bool(outstanding)
    if state.get('dispatch_policy') != 'session_budget':
        state['dispatch_policy'] = 'session_budget'
        print('Slurm-managed dispatch: ready tasks are submitted within the session resource budget.', flush=True)
        dirty = True
    with runtime.lock(root/'retry.lock'):
        marker = root/'retry_requested'
        if marker.exists():
            runtime.retry_failed(tasks)
            runtime.save(root/'state.json', state)
            marker.unlink()
            dirty = True
    if any(t['state'] == 'watching' for t in tasks.values()):
        runtime.refresh_watches(tasks)
        dirty = True
    dirty = check_finished(runtime, tasks) or dirty
    ready = []
    for name, task in tasks.items():
        if task['state'] != 'pending':
            continue
        required = task['deps'] if task.get('allow_failed_optional') else task['deps']+task['optional_deps']
        failed = [d for d in required if tasks[d]['state'] in runtime.BAD]
        if failed:
            task.update(state='blocked', error='Failed prerequisite: '+', '.join(failed))
            dirty = True
            continue
        optional = runtime.TERMINAL if task.get('allow_failed_optional') else runtime.DONE
        if all(tasks[d]['state'] in runtime.DONE for d in task['deps']) and all(tasks[d]['state'] in optional for d in task['optional_deps']):
            ready.append(name)
    # A scheduler-enforced submission limit ends this sweep only. Start the
    # next one at the next ready task to avoid head-of-line starvation.
    cursor = state.pop('last_slurm_refusal', None)
    if cursor:
        dirty = True
        if cursor in ready:
            start = ready.index(cursor) + 1
            ready = ready[start:] + ready[:start]
    count = 0
    last_checkpoint = time.monotonic()
    # Generic QOS text cannot by itself distinguish a quota from an
    # impossible request. Isolate these refusals by actual resource shape.
    policies = state.setdefault('scheduler_policy_refusals', {})
    attempted_shapes = set()
    now = time.time()
    settings = state['settings']
    resources = Counter()
    cpus = memory = active = 0
    for name, task in tasks.items():
        if task['state'] in ('submitted', 'submitting'):
            kind = task['resource']
            cpu, mem = runtime.RESOURCES[kind]
            if hasattr(runtime, 'submission_shape'):
                _, cpu, mem = runtime.submission_shape(root, name, cpu, mem)
            resources[kind] += 1
            cpus += cpu
            memory += mem
            active += 1
    for name in ready:
        if active >= settings.get('max_active', float('inf')):
            break
        resource = runtime.RESOURCES[tasks[name]['resource']]
        shape_fields = (state['settings']['partition'], *resource)
        if hasattr(runtime, 'submission_shape'):
            shape_fields = runtime.submission_shape(root, name, *resource)
        _, cpu, mem = shape_fields
        kind = tasks[name]['resource']
        if (resources[kind] >= getattr(runtime, 'CAPS', {}).get(kind, 2)
                or cpus + cpu > settings.get('max_cpus', float('inf'))
                or memory + mem > settings.get('max_memory_gb', float('inf'))):
            continue
        shape = ':'.join(map(str, shape_fields))
        if shape in attempted_shapes:
            continue
        journal = directory/(name+'.json')
        outcome = submit_one(runtime,root,session,state['settings']['partition'],name,tasks[name],journal)
        outstanding.add(journal)
        dirty = True
        if outcome == 'ambiguous_policy':
            attempted_shapes.add(shape)
            item = policies.setdefault(shape, {'since':now, 'sweeps':0})
            item['sweeps'] += 1
            item['reason'] = tasks[name]['scheduler_note']
            print(f'{name}: {item["reason"]}', flush=True)
            continue
        if tasks[name]['state'] in ('submitted', 'submitting'):
            active += 1
            cpus += cpu
            memory += mem
            resources[kind] += 1
        if outcome == 'submitted':
            policies.pop(shape,None)
        if outcome in ('backpressure','queue_limit'):
            state['last_slurm_refusal'] = name
            print(f'{name}: {tasks[name]["scheduler_note"]}', flush=True)
            break
        count += outcome == 'submitted'
        if time.monotonic()-last_checkpoint >= 30:
            runtime.save(root/'state.json',state)
            for path in outstanding:
                path.unlink(missing_ok=True)
            outstanding.clear()
            last_checkpoint=time.monotonic()
    if dirty:
        runtime.save(root/'state.json', state)
        for path in outstanding:
            path.unlink(missing_ok=True)
    if count:
        print(f'Submitted {count} ready {state["species"]} tasks to Slurm.', flush=True)


def controller_exit(state, job):
    if state.get('controller_finished') and job and str(state.get('controller_job'))==str(job):
        failed = sum(t['state']=='failed' for t in state['tasks'].values())
        blocked = sum(t['state']=='blocked' for t in state['tasks'].values())
        print(f'Terminal {state["species"]} controller: {failed} failed and {blocked} blocked stages.',flush=True)
        return int(bool(failed or blocked))
    return 0
