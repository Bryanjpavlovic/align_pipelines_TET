"""Run a verified production session under Slurm."""
import argparse
import errno
from hashlib import sha256
import os
from pathlib import Path
import shutil
import subprocess
import time

import routing
import scheduler_mode
from state_recovery import runtime_and_root


def placement(name, report):
    """Pick a single verified node/partition pair for a named allocation."""
    eligible = []
    if report['routes'].get('pika', {}).get('status') == 'verified':
        eligible.append(('background_pika', 'pika'))
    foreground = report['partitions'].get('foreground_b', {})
    char_up = any(
        row['node'] == 'char' and row['partition'] == 'foreground_b' and
        row['availability'].lower() == 'up' and row['node_state'].lower().rstrip('+') in
        {'idle', 'mixed', 'allocated', 'completing', 'reserved', 'planned'}
        for row in report['membership']
    )
    nodes = foreground.get('Nodes', '')
    if (char_up and foreground.get('State', '').upper() == 'UP'
            and (nodes == 'ALL' or 'char' in nodes.split(',') or '[' in nodes)):
        eligible.append(('foreground_b', 'char'))
    if not eligible:
        raise ValueError('No verified background_pika/pika or foreground_b/char recovery placement')
    slot = int.from_bytes(sha256(name.encode()).digest()[:4], 'big') % len(eligible)
    partition, node = eligible[slot]
    return [f'--partition={partition}', f'--nodelist={node}', '--nodes=1']


def memory_for(root, name, argv, cpus, memory, oom_reads=()):
    if (root.name, name) not in oom_reads:
        return memory
    if (cpus, memory) != (8, 32) or list(map(str, argv[-2:])) != ['--threads', '8']:
        raise ValueError(f'{name}: frozen 8-thread/32G read-phasing contract differs')
    return 64


def check_owner(runtime, root, state, job):
    if not job or not job.isdigit():
        raise ValueError('This controller requires its own Slurm allocation')
    intent = state.get('controller_intent')
    if intent:
        if (os.environ.get('SLURM_JOB_NAME') != intent.get('submission_token')
                or intent['state'] != 'submitting'):
            raise ValueError('Another controller submission owns the current handoff')
        with runtime.lock(root/'launch.lock'):
            # Covers a submitter that died after Slurm accepted this controller
            # and before the controller job ID was written to the checkpoint.
            candidate = dict(intent)
            runtime.engine.reconcile_intent(candidate)
            if not candidate.get('job_id'):
                raise subprocess.SubprocessError('Controller token awaits scheduler visibility')
            if str(candidate['job_id']) != job:
                raise ValueError('Controller token resolves to a different allocation')
            state['controller_job'] = job
            state.pop('controller_intent')
            runtime.save(root/'state.json', state)
    if str(state.get('controller_job')) != job:
        raise ValueError(f'Checkpoint controller {state.get("controller_job")} does not match this allocation {job}')


def configure(runtime, bundle_dir, *, require_route=True):
    """Install process-local hooks before calling runtime.controller_job or worker.

    The external reconciler holds the species controller.lock and launch.lock
    while checking and committing the transition and submitting a controller.
    This function neither reads nor writes production checkpoints.
    """
    folder = Path(bundle_dir).resolve()
    configured = getattr(runtime, '_recovery_dispatch_folder', None)
    if configured == folder:
        return
    if configured is not None:
        raise ValueError('A different repair package already configured this runtime')
    adapter = folder/'bin/sbatch'
    if not adapter.is_file() or not os.access(adapter, os.X_OK):
        raise ValueError(f'Missing executable recovery adapter {adapter}')
    inherited = os.environ.get('TET_PHASING_SBATCH')
    real = Path(inherited or shutil.which('sbatch') or '').resolve()
    if real == adapter.resolve() or not real.is_file() or not os.access(real, os.X_OK):
        raise ValueError('Cannot resolve the real Slurm sbatch')
    os.environ['TET_PHASING_SBATCH'] = str(real)
    os.environ['PATH'] = os.pathsep.join([str(adapter.parent)] + [
        p for p in os.environ['PATH'].split(os.pathsep) if p != str(adapter.parent)])
    os.environ.update(PYTHONDONTWRITEBYTECODE='1', PYTHONUNBUFFERED='1', SLURM_EXPORT_ENV='ALL')

    # Resolve current membership once per minute per controller, never once per
    # ready chromosome. Every actual sbatch is pinned to exactly one pair.
    report = routing.discover()
    if require_route:
        placement('controller', report)
    observed = time.monotonic()
    oom_reads = set()
    submit = runtime.submit
    validate_original = runtime.validated

    def refresh():
        nonlocal report, observed
        if time.monotonic() - observed >= 60:
            report = routing.discover()
            observed = time.monotonic()
        placement('controller', report)

    def routed_submit(root, name, argv, cpus, memory, partition, token):
        try:
            # Refresh before first/rollover controller allocation too. Worker
            # sweeps refreshed immediately before creation of any worker intent.
            if name == 'controller':
                refresh()
            route = placement(root.name+'/'+name, report)
            request = memory_for(root, name, argv, cpus, memory, oom_reads)
        except ValueError as exc:
            raise runtime.SubmissionRejected(str(exc)) from exc
        return submit(root, name, argv, cpus, request, route[0].split('=', 1)[1], token)

    def validate(task):
        import population
        try:
            if (task.get('engine') == 'population' and not task.get('imported_from')
                    and task['request'].get('species') in ('human', 'chimp')):
                import pop_worker
                return pop_worker.validate(task, runtime.RELEASE, runtime.RESOURCES[task['resource']][0])
            return validate_original(task)
        except (population.CheckUnavailable, ImportError) as exc:
            raise scheduler_mode.ValidationDeferred(str(exc)) from exc
        except OSError as exc:
            if exc.errno in {errno.EIO, getattr(errno, 'EREMOTEIO', 121), errno.ESTALE,
                             errno.EAGAIN, errno.ETIMEDOUT, errno.ENOTCONN,
                             errno.EHOSTUNREACH, errno.ENETUNREACH}:
                raise scheduler_mode.ValidationDeferred(str(exc)) from exc
            raise

    def poll(root, state, session):
        check_owner(runtime, root, state, os.environ.get('SLURM_JOB_ID'))
        try:
            refresh()
        except ValueError as exc:
            # The native loop handles temporary scheduler failures and polls again.
            raise subprocess.SubprocessError(str(exc)) from exc
        oom_reads.clear()
        oom_reads.update((root.name, name) for name, task in state['tasks'].items()
                         if (task.get('inventory_recovery') or {}).get('action') == 'read')
        scheduler_mode.poll(runtime, root, state, session)

    def consume_legacy_retry(tasks):
        # The legacy marker has no task IDs or attempt ownership. Only the
        # reconciler reopens work against accounted, validated inventory rows.
        print('Ignoring legacy retry_requested in this targeted recovery controller.', flush=True)

    def submission_shape(root, name, cpus, memory):
        route = placement(root.name+'/'+name, report)
        return (route[0], cpus, 64 if (root.name, name) in oom_reads else memory)

    runtime.submission_shape = submission_shape
    runtime.submit = routed_submit
    runtime.validated = validate
    runtime.poll = poll
    runtime.retry_failed = consume_legacy_retry
    runtime._recovery_dispatch_folder = folder


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('action', choices=['controller'])
    parser.add_argument('--session', required=True, type=int, choices=range(1, 5))
    parser.add_argument('--root', required=True, type=Path)
    args = parser.parse_args()
    folder = Path(__file__).resolve().parent
    runtime, root = runtime_and_root(args.session)
    if root != args.root:
        parser.error(f'Expected existing species checkpoint {root}')
    configure(runtime, folder, require_route=False)
    runtime.worker(root, str(args.session))
    return scheduler_mode.controller_exit(runtime.load(root/'state.json'), os.environ.get('SLURM_JOB_ID'))


if __name__ == '__main__':
    raise SystemExit(main())
