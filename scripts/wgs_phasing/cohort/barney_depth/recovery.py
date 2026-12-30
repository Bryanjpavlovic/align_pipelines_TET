"""Bounded trial retry, scoped to the caller's explicit lost-writer exit."""
import os
from pathlib import Path
import subprocess
import sys
import tempfile


def deepvariant(work, arguments):
    """Keep all files local to each attempt and never adopt partial output."""
    tool = Path(__file__).resolve().with_name('cohort_call_variants.py')
    env = os.environ.copy()
    env['DV_INFERENCE_IDLE_SECONDS'] = '900'
    for attempt in (1, 2):
        directory = Path(tempfile.mkdtemp(prefix=f'dv{attempt}_', dir=work))
        command = [sys.executable, str(tool), 'nuclear', *map(str, arguments),
                   '--output-prefix', str(directory / 'pilot')]
        try:
            subprocess.run(command, cwd=directory, check=True, env=env)
            return directory, attempt
        except subprocess.CalledProcessError as error:
            if error.returncode != 75 or attempt == 2:
                raise
            print('DeepVariant writer watchdog fired. Retrying once in a fresh directory.',
                  file=sys.stderr, flush=True)
