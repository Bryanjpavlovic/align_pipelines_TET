"""Barney full-depth block switching, graph annotation and donor comparison."""

import argparse
import datetime
import fcntl
import getpass
import hashlib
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

import inputs

DEFAULT = Path('/mnt/beegfs/home/b/WGS_Phasing_Finalization/barney_regional_20261216')
RESULT = 'Tet_Barney_Regional_Results.zip'

import peer_locus

GROUPS = dict(call=inputs.CHROMS, peer=peer_locus.DONORS, graph=['chr16'])
TASKS = [(group, key) for group, keys in GROUPS.items() for key in keys]
RESOURCES = dict(call=(8, '48G'), peer=(2, '4G'), graph=(2, '32G'), bundle=(1, '6G'))


def command(argv):
    res = subprocess.run(argv, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    if res.returncode:
        raise RuntimeError(str(argv) + ' ' + res.stderr.strip())
    if res.stderr.strip():
        print(res.stderr.strip(), file=sys.stderr)
    return res.stdout.strip()


def label(root):
    return 'breg_' + hashlib.blake2s(str(root).encode(), digest_size=4).hexdigest() + '_'


def active(root):
    rows = command(
        ['squeue', '-r', '-h', '-t', 'all', '-u', getpass.getuser(), '-o', '%i|%j|%T|%P|%R|%Z']
    ).splitlines()
    terminal = {
        'COMPLETED',
        'FAILED',
        'CANCELLED',
        'TIMEOUT',
        'OUT_OF_MEMORY',
        'PREEMPTED',
        'BOOT_FAIL',
        'DEADLINE',
        'NODE_FAIL',
    }
    return [
        r
        for r in rows
        if len(r.split('|')) > 2
        and r.split('|')[1].startswith(label(root))
        and r.split('|')[2] not in terminal
    ]


def walltime(value):
    if value.upper() in ('UNLIMITED', 'INFINITE'):
        return float('inf')
    days, sep, clock = value.partition('-')
    t = list(map(int, clock.split(':') if sep else days.split(':')))
    if len(t) > 3 or min(t) < 0:
        raise ValueError('Invalid time ' + value)
    if sep:
        t = [int(days)] + t + [0] * (3 - len(t))
    elif len(t) == 1:
        t = [0, 0, t[0], 0]
    else:
        t = [0] * (4 - len(t)) + t
    return sum(a * b for a, b in zip(t, (86400, 3600, 60, 1)))


def routing(args):
    allowed = {'idle', 'mixed', 'allocated', 'completing', 'planned', 'reserved'}
    live = set()
    for raw in command(['sinfo', '-h', '-N', '-o', '%N|%P|%a|%T']).splitlines():
        n, p, a, s = map(str.strip, raw.split('|'))
        if a.lower() == 'up' and s.lower().rstrip('+$') in allowed:
            live.add((p.rstrip('*'), n))
    conf = {}
    for line in command(['scontrol', '-o', 'show', 'partition']).splitlines():
        data = dict(v.split('=', 1) for v in line.split() if '=' in v)
        if data.get('PartitionName'):
            conf[data['PartitionName']] = data
    inherited = ''
    if any(
        c.get('PreemptMode', '').upper() == 'CLUSTER' for k, c in conf.items() if k == 'background_pika'
    ):
        config = command(['scontrol', 'show', 'config'])
        m = re.search(r'(?im)^\s*PreemptMode\s*=\s*(\S+)', config)
        if m:
            inherited = m.group(1).upper()
    requested = walltime(args.time)
    if requested <= 0:
        raise ValueError('Specify a positive wall time')

    def ok(p, n, bg=False):
        info = conf.get(p, {})
        mode = info.get('PreemptMode', '').upper()
        if mode == 'CLUSTER':
            mode = inherited
        return (
            (p, n) in live
            and info.get('State', '').upper() == 'UP'
            and (not bg or 'SUSPEND' in mode.split(','))
            and requested <= walltime(info.get('MaxTime', 'UNLIMITED'))
        )

    routes = []
    if ok('foreground_b', 'char'):
        routes.append(('foreground_b', 'char'))
    if ok('background_pika', 'pika', True):
        routes.append(('background_pika', 'pika'))
    if args.partition:
        routes = [r for r in routes if r[0] == args.partition]
    if args.node:
        routes = [r for r in routes if r[1] == args.node]
    if not routes:
        raise RuntimeError(
            'No eligible live route. Check sinfo and scontrol show partition. Use --time within MaxTime. Pika requires background_pika with SUSPEND.'
        )
    return routes


def sources():
    here = Path(__file__).resolve().parent
    names = (
        '__main__.py',
        'archived.py',
        'benchmark.py',
        'cmp_alleles.py',
        'hc.py',
        'inputs.py',
        'locus_graph.py',
        'locus_risk.py',
        'peer_locus.py',
        'report.py',
        'score.py',
    )
    shared = {'cmp_alleles.py': 'one_rule', 'hc.py': 'barney_depth'}
    files = {}
    for name in names:
        path = here / name
        if name in shared and not path.is_file():
            path = here.parent / shared[name] / name
        files[name] = path.read_bytes()
    return files


SOURCE = sources()


WORKER = 'regional-c8861-50x-v1'
RELEASE = WORKER + '-report1'


def load(path):
    return json.loads(path.read_bytes())


def atomic(path, data):
    with tempfile.NamedTemporaryFile(
        dir=path.parent, prefix='.' + path.name + '.', mode='w', delete=False
    ) as out:
        tmp = Path(out.name)
        try:
            json.dump(data, out, allow_nan=False)
            out.flush()
            os.fsync(out.fileno())
        except BaseException:
            tmp.unlink()
            raise
    os.replace(tmp, path)


def stamp(task):
    family, key = task
    if family == 'graph':
        return {}
    paths = inputs.paths(key) if family == 'call' else peer_locus.paths(key)
    info = {}
    for k, p in paths.items():
        if k in ('agg', 'aggregate', 'call') and not p.is_file() and family == 'call':
            continue
        st = p.stat()
        if not p.is_file() or not st.st_size or not os.access(p, os.R_OK):
            raise ValueError('Missing or unreadable ' + str(p))
        info[k] = [str(p), st.st_size, st.st_mtime_ns]
    return info


def uid(task):
    return '__'.join(task)


def receipt(root, task):
    return root / 'units' / (uid(task) + '.json')


def record(root, task, stamp_data):
    try:
        state = load(receipt(root, task))
        data = state['metrics']
        if state['code'] != WORKER or tuple(state['key']) != task or state['inputs'] != stamp_data:
            return None
        family, key = task
        if family == 'call' and data['chrom'] != key:
            return None
        if family == 'peer' and data['donor'] != key:
            return None
        if family == 'graph':
            d = root / 'units' / data['work']
            if d.parent != root / 'units' or not d.name.startswith('graph_'):
                return None
            if not all((d / k).is_file() for k in ('graph_context.tsv', 'graph_features.tsv.gz')):
                return None
        return data
    except (OSError, ValueError, KeyError, TypeError):
        return None


def inventory(root):
    checked, valid, missing = {}, {}, []
    for task in TASKS:
        st = checked[uid(task)] = stamp(task)
        row = record(root, task, st)
        if row is None:
            missing.append(task)
        else:
            valid[task] = row
    return checked, valid, missing


def worker(root, task, manifest):
    if task not in TASKS:
        raise ValueError('Unexpected task')
    family, key = task
    threads = RESOURCES[family][0]
    print('Starting', *task, flush=True)
    with (root / 'units' / (uid(task) + '.lock')).open('a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        st = stamp(task)
        if st != manifest['inputs'][uid(task)]:
            raise ValueError('Changed inputs since launch')
        old = record(root, task, st)
        if old is not None and not (
            family == 'graph'
            and manifest['refresh_graph']
            and load(receipt(root, task))['submission'] != manifest['submission']
        ):
            print('Reusing', *task)
            return
        if family == 'graph':
            import locus_graph

            work = Path(tempfile.mkdtemp(dir=root / 'units', prefix='graph_'))
            data = locus_graph.run(work, threads)
            data['work'] = work.name
            print(data['status'], data['errors'], flush=True)
        else:
            import benchmark

            with tempfile.TemporaryDirectory(dir=root / 'work', prefix=uid(task) + '_') as tmp:
                data = (benchmark if family == 'call' else peer_locus).run(key, Path(tmp), threads)
        if st != stamp(task):
            raise ValueError('Changed inputs during job')
        atomic(
            receipt(root, task),
            dict(
                code=WORKER,
                key=task,
                inputs=st,
                metrics=data,
                submission=manifest['submission'],
                job=os.getenv('SLURM_JOB_ID'),
            ),
        )
    print('Complete', *task, flush=True)


def members(root):
    result = {}
    for task in TASKS:
        s = receipt(root, task).stat()
        result[uid(task)] = [s.st_size, s.st_mtime_ns, s.st_ino]
    return result


def pack(root, sub, manifest):
    import report

    checked, records, missing = inventory(root)
    if missing:
        raise RuntimeError('Incomplete comparisons: ' + ', '.join(map(uid, missing)))
    if checked != manifest['inputs']:
        raise RuntimeError('Inputs changed since submission')
    before = members(root)
    out = sub / 'reports'
    out.mkdir(exist_ok=True)
    graph = records['graph', 'chr16']
    if manifest['refresh_graph'] and load(receipt(root, ('graph', 'chr16')))['submission'] != sub.name:
        raise ValueError('Graph refresh incomplete')
    work = root / 'units' / graph['work']
    for name in (
        'graph_context.tsv',
        'graph_features.tsv.gz',
        'locus.bed',
        'Anc1.psl.gz',
        'hs1.psl.gz',
        'halLiftover_help.txt',
    ):
        if (work / name).is_file():
            shutil.copyfile(work / name, out / name)
    report.build(
        [records['call', k] for k in GROUPS['call']],
        [records['peer', k] for k in GROUPS['peer']],
        graph,
        out,
    )
    atomic(
        out / 'provenance.json',
        dict(
            manifest=manifest,
            workers={
                uid(k): {i: v for i, v in load(receipt(root, k)).items() if i in ('job', 'submission')}
                for k in TASKS
            },
        ),
    )
    decision = (out / 'DECISION.txt').read_text().strip()
    if not decision:
        raise ValueError('Missing decision')
    temp = sub / 'report.partial'
    with zipfile.ZipFile(temp, 'w', zipfile.ZIP_DEFLATED) as z:
        for src in sorted(out.rglob('*')):
            if src.is_symlink():
                raise ValueError('Unexpected symlink in reports')
            if src.is_file():
                z.write(src, src.relative_to(out).as_posix())
    with zipfile.ZipFile(temp) as z:
        if z.testzip() or z.read('DECISION.txt').decode().strip() != decision:
            raise ValueError('Corrupt report archive')
    if before != members(root) or any(stamp(t) != checked[uid(t)] for t in TASKS):
        raise ValueError('Results or inputs changed while building report')
    dest = root / RESULT
    os.replace(temp, dest)
    s = dest.stat()
    atomic(
        root / 'result.json',
        dict(
            code=RELEASE, members=before, submission=sub.name, output=[s.st_size, s.st_mtime_ns, s.st_ino]
        ),
    )
    print(decision)
    print('Results', dest)


def show_result(root, sub, harvest):
    src = root / RESULT
    try:
        meta = load(root / 'result.json')
        s = src.stat()
        if (
            meta['code'] != RELEASE
            or meta['submission'] != sub.name
            or meta['members'] != members(root)
            or meta['output'] != [s.st_size, s.st_mtime_ns, s.st_ino]
        ):
            return False
        with zipfile.ZipFile(src) as z:
            if z.testzip():
                return False
            decision = z.read('DECISION.txt').decode().strip()
        if not decision:
            return False
    except (OSError, ValueError, KeyError, TypeError, zipfile.BadZipFile):
        return False
    print(decision)
    print('Results', src)
    if harvest:
        import filecmp

        dest = Path.home() / RESULT
        if dest.exists() and not filecmp.cmp(src, dest, shallow=False):
            dest = dest.with_name(dest.stem + '_' + sub.name + '.zip')
        if not dest.exists():
            with dest.open('xb') as outf, src.open('rb') as inf:
                shutil.copyfileobj(inf, outf)
        if not filecmp.cmp(src, dest, shallow=False):
            raise ValueError('A different file already exists at ' + str(dest))
        print('Return', dest)
    return True


def script(sub, name, family):
    q = shlex.quote
    modules = 'module load miniforge/3 phasing/1.0'
    checks = ''
    if family == 'call':
        modules += '\nmodule load gatk/4.7.0.0'
        checks = 'for tool in gatk whatshap samtools bcftools; do command -v "$tool" || exit 1; done'
    if family == 'graph':
        modules = '''module load miniforge/3
module load CAT2/latest || true
if ! command -v halLiftover || ! command -v halStats; then
    module load hal/latest || true
fi
module load ucsc-tools/latest || true'''
    return f'''#!/bin/bash
set -eo pipefail
umask 077
cd {q(str(sub))}
task_tmp="$(mktemp -d -- {q(str(sub/'tmp'/'worker.XXXXXXXXXX'))})"
readonly task_tmp
trap 'rm -rf -- "$task_tmp"' EXIT
trap 'exit 143' TERM
export TMPDIR="$task_tmp" TMP="$task_tmp" TEMP="$task_tmp"
export XDG_CACHE_HOME="$TMPDIR/cache" MPLCONFIGDIR="$TMPDIR/mpl" MPLBACKEND=Agg
export PYTHONDONTWRITEBYTECODE=1 PYTHONNOUSERSITE=1 PYTHONUNBUFFERED=1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
unset PYTHONPATH PYTHONHOME
module purge
{modules}
module list 2>&1
unset PYTHONPATH PYTHONHOME
py=/nvme/software/envs/phasing-1.0-python/bin/python
"$py" -c 'import pysam; print(pysam.__version__)'
{checks}
"$py" {q(str(sub/'__main__.py'))} _task {q(str(sub/(name+'.json')))} "${{SLURM_ARRAY_TASK_ID:-0}}"
'''


def submit(args, sub, name, route, tasks, family, deps=()):
    bundle = name == 'bundle'
    atomic(sub / (name + '.json'), tasks)
    batch = sub / (name + '.sbatch')
    cpu, mem = RESOURCES[family]
    batch.write_text(script(sub, name, family))
    command(['bash', '-n', str(batch)])
    part, node = route
    log = str(sub / 'logs' / (name + ('-%j.log' if bundle else '-%A_%a.log')))
    argv = [
        'sbatch',
        '--parsable',
        '--nodes=1',
        '--ntasks=1',
        '--cpus-per-task=' + str(cpu),
        '--mem=' + mem,
        '--time=' + args.time,
        '--partition=' + part,
        '--nodelist=' + node,
        '--chdir=' + str(sub),
        '--job-name=' + label(args.out) + name,
        '--output=' + log,
        '--error=' + log,
    ]
    if not bundle:
        argv.append('--array=0-' + str(len(tasks) - 1))
    if deps:
        argv.append('--dependency=afterany:' + ':'.join(deps))
    jid = command(argv + [str(batch)]).split(';')[0]
    if not jid.isdigit():
        raise RuntimeError('Unexpected sbatch output ' + jid)
    with (sub / 'submitted.tsv').open('a') as fh:
        print(name, jid, part, node, log, sep='\t', file=fh)
    print(name, 'job', jid, len(tasks) or 1, 'task(s)', part, '/', node, flush=True)
    return jid


def launch(args, missing, checked):
    routes = routing(args)
    sub = Path(
        tempfile.mkdtemp(
            dir=args.out / 'submissions', prefix=datetime.datetime.now().strftime('run_%Y%m%d_%H%M%S_')
        )
    )
    print('Logs', sub / 'logs', flush=True)
    for f in ['tmp', 'logs']:
        (sub / f).mkdir()
    for name, raw in SOURCE.items():
        (sub / name).write_bytes(raw)
    atomic(
        sub / 'manifest.json',
        dict(code=RELEASE, inputs=checked, refresh_graph=args.refresh_graph, submission=sub.name),
    )
    atomic(args.out / 'latest.json', dict(submission=sub.name))
    deps = []

    for family in ('graph', 'peer', 'call'):
        group = [task for task in missing if task[0] == family]
        for idx, route in enumerate(routes):
            tasks = group[idx :: len(routes)]
            if tasks:
                deps.append(submit(args, sub, family + str(idx), route, tasks, family))
    submit(args, sub, 'bundle', routes[0], [], 'bundle', deps)
    print('Results when complete', args.out / RESULT)


def inspect_run(sub, missing):
    if sub is None or not (sub / 'submitted.tsv').exists():
        return
    lines = (sub / 'submitted.tsv').read_text().splitlines()
    for line in lines:
        name, jid, _, _, template = line.split('\t')
        tasks = load(sub / (name + '.json'))
        for i, task in enumerate(tasks or [None]):
            if task and tuple(task) not in missing:
                continue
            p = Path(template.replace('%A', jid).replace('%a', str(i)).replace('%j', jid))
            print('Inspect', uid(task) if task else name, p)
            if p.is_file():
                with p.open('rb') as f:
                    f.seek(max(0, p.stat().st_size - 2000))
                    print('\n'.join(s[:300] for s in f.read().decode(errors='replace').splitlines()[-3:]))


def from_batch(path, index):
    sub = path.parent
    root = sub.parent.parent
    manifest = load(sub / 'manifest.json')
    if (
        manifest['code'] != RELEASE
        or manifest['submission'] != sub.name
        or load(root / 'latest.json')['submission'] != sub.name
    ):
        raise RuntimeError('Stale or changed submission')
    if path.stem == 'bundle':
        pack(root, sub, manifest)
    else:
        worker(root, tuple(load(path)[index]), manifest)


def run(a):
    root = a.out
    jobs = active(root)
    latest = load(root / 'latest.json') if (root / 'latest.json').exists() else {}
    sub = root / 'submissions' / latest['submission'] if latest else None
    if sub:
        print('Logs', sub / 'logs')
    if not latest and not jobs and a.action != 'launch':
        print('No submission here', root)
        if a.action == 'harvest':
            raise SystemExit('No archive to harvest.')
        return

    checked, valid, missing = inventory(root)
    for family, keys in GROUPS.items():
        print(family, f'{sum(t[0]==family for t in valid)}/{len(keys)}')
    if ('graph', 'chr16') in valid:
        print('Graph evidence', valid['graph', 'chr16']['status'])
    if jobs:
        for line in jobs:
            print(line)
        print('Benchmark active. No duplicate jobs submitted.')
        if a.action == 'harvest':
            raise SystemExit('Use harvest when jobs finish.')
        return
    if sub and not a.refresh_graph and not missing and show_result(root, sub, a.action == 'harvest'):
        return
    if a.action != 'launch':
        inspect_run(sub, missing)
        print('Incomplete. Launch resumes missing or changed comparisons and rebuilds the report.')
        if a.action == 'harvest':
            raise SystemExit('No current complete result.')
        return

    if a.refresh_graph and ('graph', 'chr16') not in missing:
        missing.append(('graph', 'chr16'))
    launch(a, missing, checked)


def main():
    os.umask(0o077)
    if sys.argv[1:2] == ['_task']:
        return from_batch(Path(sys.argv[2]), int(sys.argv[3]))
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('action', choices=['launch', 'status', 'harvest'], nargs='?', default='status')
    ap.add_argument('--time', default='7-00:00:00')
    ap.add_argument('--node', choices=['char', 'pika'])
    ap.add_argument('--partition', choices=['foreground_b', 'background_pika'])
    ap.add_argument('--out', type=Path, default=DEFAULT)
    ap.add_argument(
        '--refresh-graph',
        action='store_true',
        help='Retry graph annotation even with a previous graph report.',
    )
    a = ap.parse_args()
    if a.refresh_graph and a.action != 'launch':
        ap.error('Use --refresh-graph with launch')
    root = a.out = a.out.resolve()
    if Path('/mnt/beegfs/home/b') not in root.parents:
        ap.error('Use a dedicated work folder below /mnt/beegfs/home/b')
    print('Benchmark', root)
    if a.action == 'launch':
        for folder in ('units', 'submissions', 'work'):
            (root / folder).mkdir(parents=True, exist_ok=True)
        with (root / 'submissions' / '.lock').open('a') as lock:
            fcntl.flock(lock, fcntl.LOCK_EX)
            run(a)
    else:
        run(a)


if __name__ == '__main__':
    try:
        main()
    except (OSError, RuntimeError, ValueError) as error:
        raise SystemExit(str(error))
