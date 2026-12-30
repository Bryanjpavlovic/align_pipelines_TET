#!/usr/bin/env python3
"""Render the production worker environment and validate its arguments."""
import os
from pathlib import Path
import re
import shlex
import tempfile


PANEL = Path('/mnt/beegfs/genomes_annotations/Tet_panel_Phasing')
RELEASE_ID = 'dd03ea8f6a32b1782d4f859def6bd34d70e658f923a6f52f16cce4138601f12b'
ARMS = ('human','chimp','bonobo','orangutan')
CORE_MODULES = ('miniforge/3','phasing/1.0')
ALIGN_MODULE = 'minimap2/2.28'
BIGBED_MODULE = 'ucsc-tools/latest'
WORKERS = {
    'run_session.py', 'code/production_mapping.py', 'code/production_native.py',
    'code/production_population.py','code/production_aux.py','code/production_f1_qc.py',
    'code/production_bonobo_reference.py','code/session_bonobo.py','code/session_bonobo_select.py',
    'code/production_transmission.py','erin_source_qc.py','production_orangutan.py',
}


def runtime_script(args, adapter, real, panel=PANEL):
    """Return the replacement script path for a production submission, otherwise None."""
    if not args or '--job-name' not in args or args.index('--job-name')+1 >= len(args):
        return None
    token = args[args.index('--job-name')+1]
    match = re.fullmatch(r'phase_s0([1-4])_(?:(ctrl_)[0-9a-f]{14}|[0-9a-f]{18})', token)
    if not match:
        return None
    session = int(match.group(1))
    controller = bool(match.group(2))
    root = panel / 'production' / f'Session{session:02d}_{ARMS[session-1]}'
    path = Path(args[-1])
    if path.parent != root / 'scripts' or path.suffix != '.sbatch':
        return None
    if path.resolve() != path or not re.fullmatch(r'[A-Za-z0-9._-]+', path.stem):
        raise ValueError(f'Unexpected generated script path {path}')
    stage = path.stem
    source = path.read_text().splitlines()
    # Only the version-pinned production submitter emits this six-line script.
    if (len(source) != 6 or source[:3] != ['#!/bin/bash','set -euo pipefail','umask 0002']
            or source[3] != 'export TMPDIR='+shlex.quote(str(root/'tmp'/stage))
            or source[4] != 'mkdir -p "$TMPDIR"' or not source[5].startswith('exec ')):
        raise ValueError(f'Unexpected script generated for {stage}')
    cmd = shlex.split(source[5][5:])
    release = panel / 'deployments/wgs_phasing' / RELEASE_ID
    if (len(cmd)<2 or not Path(cmd[0]).is_absolute()
            or not re.fullmatch(r'python(?:3(?:\.\d+)?)?', Path(cmd[0]).name)
            or source[5] != 'exec '+shlex.join(cmd)):
        raise ValueError(f'Unexpected native exec for {stage}')
    worker = Path(cmd[1])
    if worker not in {release / member for member in WORKERS}:
        raise ValueError(f'Unexpected worker executable path for {stage}')
    if controller != (stage=='controller') or controller != (worker==release/'run_session.py'):
        raise ValueError('Worker identity and controller job name disagree')
    if controller:
        if cmd[2:] != ['controller','--session',str(session),'--root',str(root)]:
            raise ValueError('Unexpected controller arguments, session or output root')
        overlay = adapter.parent.parent / 'dispatch.py'
        if overlay.is_symlink() or not overlay.is_file():
            raise ValueError(f'Controller entry point unavailable at {overlay}')
        args_after_python = shlex.join([str(overlay), *cmd[2:]])
    else:
        args_after_python = source[5][len('exec '+shlex.quote(cmd[0])+' '):]
    text = ['#!/bin/bash -l','set -eo pipefail','module purge','module load '+shlex.join(CORE_MODULES)]
    reference = worker == release/'code/production_mapping.py' and stage.startswith('reference_')
    mapping = worker == release/'code/production_mapping.py' and stage.startswith('map_')
    if reference or mapping:
        text.append('module load '+ALIGN_MODULE)
    text += ['phase_python=$(command -v python3)', 'test -x "$phase_python"']
    bigbed = (worker==release/'code/session_bonobo.py' and re.match(r'panel_bonobo(13_joint|13|18|21)_', stage)
              or worker==release/'erin_source_qc.py' and stage=='prepare_erin_physical')
    if bigbed:
        text += ['if ! "$phase_python" -c "import pyBigWig" >/dev/null 2>&1; then',
                 '    if ! command -v bigBedToBed >/dev/null; then',
                 '        module load '+BIGBED_MODULE, '    fi',
                 '    command -v bigBedToBed', 'fi']
    text += ['module list 2>&1','set -u',
             'export TET_PHASING_SBATCH='+shlex.quote(str(real)),
             'export PATH='+shlex.quote(str(adapter.parent))+':"$PATH"']
    if controller:
        text += ['command -v sbatch','command -v squeue','command -v sacct']
    else:
        text += ['"$phase_python" -c "import pysam"']
    if reference:
        text.append('command -v minimap2')
    if mapping:
        text += ['command -v minimap2','command -v samtools']
    if worker == release/'code/production_bonobo_reference.py':
        text.append('command -v samtools')
    text += source[2:5]
    text.append('exec "$phase_python" '+args_after_python)
    payload = ('\n'.join(text)+'\n').encode()
    directory = root/'scripts/phasing_runtime'
    if directory.is_symlink():
        raise ValueError(f'Unexpected redirect at {directory}')
    directory.mkdir(mode=0o700, exist_ok=True)
    # Slurm submission tokens are already unique per attempt. Publish the rendered
    # script atomically and avoid a second pass over it during submission.
    dest = directory / f'{stage}.{token}.sbatch'
    temporary = None
    try:
        with tempfile.NamedTemporaryFile(dir=directory,prefix='.script-',delete=False) as f:
            temporary = Path(f.name)
            f.write(payload)
            f.flush()
            os.fchmod(f.fileno(),0o700)
            os.fsync(f.fileno())
        os.replace(temporary, dest)
    finally:
        if temporary is not None:
            temporary.unlink(missing_ok=True)
    return dest
