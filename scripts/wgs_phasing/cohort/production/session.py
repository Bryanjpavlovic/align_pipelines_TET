"""Phasing sessions 1 human, 2 chimp, 3 bonobo and Chinobo, 4 orangutan."""
import argparse
import contextlib
import os
from pathlib import Path
import subprocess
import sys
import zipfile

sys.dont_write_bytecode = True
from job_submit import PANEL, ARMS
from state_recovery import runtime_and_root

ACTIONS = ('launch', 'status', 'harvest', 'plan', 'discover', 'inventory', 'resume')


def parse():
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument('action', choices=ACTIONS, help='plan creates a checkpoint, launch starts or continues pending work, resume rechecks inventory failures')
    parser.add_argument('--session', type=int, choices=range(1, 5), help='Required except for inventory')
    parser.add_argument('--inventory', type=Path, help='Inventory result ZIP for targeted resume')
    for name in ('--max-active','--max-cpus','--max-memory-gb'):
        parser.add_argument(name,type=int)
    parser.add_argument('--prior-root',type=Path,action='append',default=[],help='additional historical production state')
    args=parser.parse_args()
    if (args.session is None) != (args.action == 'inventory'):
        parser.error('Select one --session except when taking a panel inventory')
    if (args.inventory is not None) != (args.action == 'resume'):
        parser.error('Only resume requires --inventory')
    settings=('max_active','max_cpus','max_memory_gb')
    if args.action not in ('launch','plan') and any(getattr(args,k) is not None for k in settings):
        parser.error('Use queue settings with plan or launch')
    if args.prior_root and args.action not in ('discover','plan','launch'):
        parser.error('Use --prior-root with discover, plan or launch')
    flags=[]
    for k in settings:
        val=getattr(args,k)
        if isinstance(val,int) and val<=0:
            parser.error('Queue limits must be positive')
        if val is not None:
            flags.extend(['--'+k.replace('_','-'),str(val)])
    for path in args.prior_root:
        flags.extend(['--prior-root',str(path.resolve())])
    return args,flags


def main():
    args, flags = parse()
    action = args.action
    if action == 'inventory':
        from inventory_submit import submit
        return submit('7-00:00:00')
    number = args.session
    runtime, root = runtime_and_root(number, require_state=action in ('resume','status','harvest'))
    directory = runtime.RELEASE
    if action == 'resume':
        from launcher import stage, submit_arm
        from reconcile import load_plan
        plan = load_plan(args.inventory, ARMS[number-1])
        print(submit_arm(stage(plan), number))
        return
    os.chdir(PANEL)
    if action == 'launch':
        from launcher import stage, configure
        configure(runtime, stage())
    recorded_binding = runtime.promoted_inputs
    def use_published_inputs(tasks, run_root, panel):
        mapping_path = panel/'inventory/asset_map.json'
        if not mapping_path.is_file():
            raise ValueError(f'Published asset map unavailable at {mapping_path}')
        recorded_binding(tasks,run_root,panel)
        if number==3:
            from canonical_catalog import bind_catalog
            bind_catalog(tasks,run_root,directory,runtime.load(mapping_path))
    runtime.promoted_inputs = use_published_inputs
    sys.argv=[str(directory/'run_session.py'),action,'--session',str(number),*flags]
    lock = runtime.lock(root/'report.lock') if action in ('status','harvest') else contextlib.nullcontext()
    with lock:
        runtime.main()
        if number==2 and action in ('status','harvest'):
            from clint_products import include
            include(root,directory,PANEL,action)


if __name__=='__main__':
    try:
        main()
    except (OSError,ValueError,RuntimeError,subprocess.SubprocessError,zipfile.BadZipFile) as exc:
        raise SystemExit(f'Production session error: {exc}')
