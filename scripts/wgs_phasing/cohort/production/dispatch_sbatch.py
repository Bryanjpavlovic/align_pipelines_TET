#!/usr/bin/env python3
"""Render and submit verified production jobs."""
import os
from pathlib import Path
import shlex
import sys
import tempfile


def render(args, adapter, real, panel=None):
    # bin/sbatch is an executable copy of this file in the staged package.
    folder = adapter.parent.parent
    sys.path.insert(0, str(folder))
    import job_submit

    panel = panel or job_submit.PANEL
    # Validate the six-line native script and generate the module environment
    # using the production allowlist and executable checks.
    source = Path(args[-1])
    path = job_submit.runtime_script(args, adapter, real, panel=panel)
    if path is None:
        raise ValueError('Unexpected submission to the private recovery sbatch')
    partition_index = args.index('--partition') + 1
    partition = args[partition_index]
    nodes = {'background_pika': 'pika', 'foreground_b': 'char'}
    if partition not in nodes or args.count('--partition') != 1:
        raise ValueError('Expected a verified recovery partition')
    if any(a.startswith(('--nodelist', '--nodes', '--exclude', '--partition=')) for a in args):
        raise ValueError('Unexpected additional placement option')

    token = args[args.index('--job-name') + 1]
    session = int(token[len('phase_s0')])
    release = panel/'deployments/wgs_phasing'/job_submit.RELEASE_ID
    command = shlex.split(source.read_text().splitlines()[-1])[1:]
    worker = Path(command[1])
    entry = None
    if session in (1, 2) and worker == release/'code/production_population.py':
        root = source.parent.parent
        out = root/'jobs'/source.stem/'outputs'
        threads = args[args.index('--cpus-per-task')+1]
        expected = ['--request', str(out.parent/'request.json'), '--out', str(out), '--threads', threads]
        if command[2:] != expected or not source.stem.startswith('population_'):
            raise ValueError('Population worker arguments differ from its scheduled request')
        entry = [str(folder/'pop_worker.py'), *expected, '--release', str(release)]
    if entry:
        if not Path(entry[0]).is_file() or Path(entry[0]).is_symlink():
            raise ValueError(f'Recovery entry point unavailable at {entry[0]}')
        lines = path.read_text().splitlines()
        if not lines[-1].startswith('exec "$phase_python" '):
            raise ValueError('Unexpected module-environment worker command')
        lines[-1] = 'exec "$phase_python" ' + shlex.join(entry)
        # Slurm receives an atomically published, per-attempt copy.
        tmp = None
        try:
            with tempfile.NamedTemporaryFile(mode='w', dir=path.parent, delete=False) as out_file:
                tmp = Path(out_file.name)
                out_file.write('\n'.join(lines)+'\n')
                out_file.flush()
                os.fchmod(out_file.fileno(), 0o700)
                os.fsync(out_file.fileno())
            os.replace(tmp, path)
        finally:
            if tmp is not None:
                tmp.unlink(missing_ok=True)
    return [*args[:-1], '--nodes=1', '--nodelist='+nodes[partition], str(path)]


def main():
    adapter = Path(__file__).resolve()
    real = Path(os.environ.get('TET_PHASING_SBATCH', ''))
    if not real.is_absolute() or not os.access(real, os.X_OK) or not real.is_file() or real.samefile(adapter):
        raise ValueError('TET_PHASING_SBATCH must point to the real sbatch executable')
    args = render(sys.argv[1:], adapter, real)
    os.execv(real, [str(real), *args])


if __name__ == '__main__':
    try:
        main()
    except (OSError, ValueError, IndexError) as exc:
        # The pinned native submitter recognizes this as a definitive rejection.
        sys.exit(f'invalid constraint for phasing job submission: {exc}')
