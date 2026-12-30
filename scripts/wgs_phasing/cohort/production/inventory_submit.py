"""Submit a read-only inventory of the production sessions."""
import argparse
from datetime import datetime, timezone
import os
from pathlib import Path
import shlex
import shutil
import subprocess
import sys
import tempfile

from inventory import WORK, run
import routing


def submit(walltime):
    from dispatch import placement
    base = WORK / 'production_recovery_inventory'
    base.mkdir(parents=True,exist_ok=True)
    stamp = datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%SZ')
    directory = Path(tempfile.mkdtemp(prefix=stamp+'_',dir=base))
    staged = directory / 'inventory_submit.py'
    for name in ('inventory_submit.py','inventory.py','accounting.py','evidence.py',
                 'reuse.py','population.py','routing.py'):
        shutil.copyfile(Path(__file__).with_name(name), directory / name)
    output = directory/'Tet_Phasing_Inventory_Result.zip'
    batch = directory/'inventory.sbatch'
    batch.write_text('#!/bin/bash -l\nset -eo pipefail\nmodule purge\nmodule load miniforge/3 phasing/1.0\n'
                     'export PYTHONDONTWRITEBYTECODE=1 PYTHONUNBUFFERED=1\n'
                     'export TMPDIR='+shlex.quote(str(directory/'tmp'))+'\nmkdir -p "$TMPDIR"\n'
                     'python=/nvme/software/envs/phasing-1.0-python/bin/python\n'
                     'if [[ ! -x "$python" ]]; then python=$(command -v python3); fi\n'
                     'exec "$python" -B '+shlex.quote(str(staged))+' collect\n')
    args = placement('inventory', routing.discover())
    submitted = subprocess.run(['sbatch','--parsable','--job-name=tet_phase_inventory',*args,
                                '--cpus-per-task=1','--mem=4G','--time='+walltime,
                                '--chdir='+str(directory),'--output='+str(directory/'inventory-%j.log'),str(batch)],
                               check=True,text=True,stdout=subprocess.PIPE)
    job = submitted.stdout.strip().partition(';')[0]
    print(f"Inventory job {job}  {' '.join(args)}\nLog: {directory}/inventory-{job}.log\nReturn: {output}",flush=True)


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('action',choices=('submit','collect'),nargs='?',default='submit')
    p.add_argument('--time',default='7-00:00:00',help='Slurm time limit for the inventory (default seven days).')
    args=p.parse_args(argv)
    try:
        archive=Path(sys.argv[0]).resolve()
        if args.action=='submit':
            submit(args.time)
        else:
            if not os.environ.get('SLURM_JOB_ID'):
                p.error('Submit the inventory from ash using its default action')
            run(archive.parent)
    except (ValueError,OSError,subprocess.SubprocessError) as exc:
        p.exit(1,f'Phasing inventory: {exc}\n')


if __name__=='__main__':
    main()
