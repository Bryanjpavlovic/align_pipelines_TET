"""Compare one calling rule across the panel."""

import argparse
from collections import Counter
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

DEFAULT = Path('/mnt/beegfs/home/b/WGS_Phasing_Finalization/one_rule_spot_20261216')
RESULT = 'Tet_One_Rule_Results.zip'
CHAR = ('foreground_b', 'char')
PIKA = ('background_pika', 'pika')
# Bump WORKER for a change to the experiment. Report-only edits can reuse receipts.
WORKER = 'one-rule-spot8-v1'
RELEASE = WORKER + '-report1'


def command(argv):
    res = subprocess.run(argv, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    if res.returncode:
        raise RuntimeError(str(argv) + ' ' + res.stderr.strip())
    if res.stderr.strip():
        print(res.stderr.strip(), file=sys.stderr)
    return res.stdout.strip()


def label(root):
    return 'tone_' + hashlib.blake2s(str(root).encode(), digest_size=4).hexdigest() + '_'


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
    prefix = label(root)
    found = []
    for row in rows:
        fields = row.split('|')
        if len(fields) < 3:
            raise RuntimeError('Unexpected squeue output. No jobs submitted. ' + row[:160])
        if fields[1].startswith(prefix) and fields[2] not in terminal:
            found.append(row)
    return found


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
        routes.append(CHAR)
    if ok('background_pika', 'pika', True):
        routes.append(PIKA)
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
        'callers.py',
        'centromeres.py',
        'cmp_alleles.py',
        'cohort_call_variants.py',
        'hc.py',
        'panel.py',
        'plot.py',
        'previous.py',
        'report.py',
        'screen.py',
        'study.py',
        'templates.py',
        'truth.py',
    )
    return {name: (here / name).read_bytes() for name in names}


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
    info = {}
    for k, p in study.inputs(task).items():
        if p is None or (k in ('agg', 'aggregate', 'call') and not p.is_file()):
            continue
        if not p.is_file() or not os.access(p, os.R_OK) or not (st := p.stat()).st_size:
            raise ValueError(f'{uid(task)} missing, unreadable or empty input {p}')
        info[k] = [str(p), st.st_size]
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

        if isinstance(data, dict) and data:
            if hasattr(study, 'usable') and not study.usable(task, data):
                return None
            return data
    except (OSError, ValueError, KeyError, TypeError):
        pass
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
    if (
        study.needs_dv(task)
        and (os.environ.get('SLURM_JOB_PARTITION'), os.environ.get('SLURM_JOB_NODELIST')) != CHAR
    ):
        raise RuntimeError('A fresh DeepVariant call requires foreground_b on char.')
    print('Starting', *task, flush=True)
    with (root / 'units' / (uid(task) + '.lock')).open('a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        st = stamp(task)
        if st != manifest['inputs'][uid(task)]:
            raise ValueError('Inputs changed since launch for ' + uid(task))
        if record(root, task, st) is not None:
            print('Reusing', *task)
            return
        with tempfile.TemporaryDirectory(dir=root / 'work', prefix=uid(task) + '_') as tmp:
            data = study.run(task, Path(tmp), manifest['cpus'])
        if not isinstance(data, dict) or not data:
            raise ValueError('Missing task metrics for ' + uid(task))
        if hasattr(study, 'usable') and not study.usable(task, data):
            raise ValueError('Invalid task metrics for ' + uid(task))
        if st != stamp(task):
            raise ValueError('Inputs changed during job ' + uid(task))
        atomic(
            receipt(root, task),
            dict(
                code=WORKER,
                key=task,
                inputs=st,
                metrics=data,
                submission=manifest['submission'],
                job=os.getenv('SLURM_JOB_ID'),
                node=os.getenv('SLURM_JOB_NODELIST'),
                partition=os.getenv('SLURM_JOB_PARTITION'),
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

    out = Path(tempfile.mkdtemp(dir=sub, prefix='reports_'))
    report.build(records, out)
    print('Reports', out)
    atomic(out / 'provenance.json', manifest)
    (out / 'code').mkdir(exist_ok=True)
    for name, data in sources().items():
        (out / 'code' / name).write_bytes(data)
    decision = (out / 'DECISION.txt').read_text().strip()
    if not decision:
        raise ValueError('Missing decision')
    temp = sub / 'report.partial'
    with zipfile.ZipFile(temp, 'w', zipfile.ZIP_DEFLATED) as z:
        for task in TASKS:
            src = receipt(root, task)
            z.write(src, 'units/' + src.name)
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
            code=RELEASE,
            members=before,
            submission=sub.name,
            output=[s.st_size, s.st_mtime_ns, s.st_ino],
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


def script(sub, name, base, needs_dv):
    q = shlex.quote
    checks = ''
    if name != 'bundle':
        checks = r'''
module load gatk/4.7.0.0
for tool in java gatk whatshap samtools bcftools; do
    command -v "$tool" || { echo "Missing $tool" >&2; exit 1; }
done
gatk --java-options "-Xmx1g -XX:ActiveProcessorCount=1 -XX:-UsePerfData -Djava.io.tmpdir=$TMPDIR -Duser.home=$TMPDIR" --version 2>&1 | tee "$TMPDIR/version.txt"
grep -Eiq '^(the genome analysis toolkit|gatk).*v?4\.7\.0\.0([^0-9]|$)' "$TMPDIR/version.txt" || { echo 'Expected GATK 4.7.0.0' >&2; exit 1; }
'''
        if needs_dv:
            for exe in (
                'parallel',
                'run_deepvariant',
                'make_examples',
                'call_variants',
                'postprocess_variants',
            ):
                checks += 'command -v ' + exe + '\n'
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
module load miniforge/3 phasing/1.0
{checks}
module list 2>&1
command -v python3
export TET_PANEL_ROOT={q(str(base))}
python3 -c 'import pysam; print(pysam.__version__)'
python3 {q(str(sub/'__main__.py'))} _task {q(str(sub/(name+'.json')))} "${{SLURM_ARRAY_TASK_ID:-0}}"
'''


def submit(args, sub, name, route, tasks, deps=()):
    bundle = name == 'bundle'
    atomic(sub / (name + '.json'), tasks)
    batch = sub / (name + '.sbatch')
    cpu, mem = (1, '6G') if bundle else (args.cpus, args.mem)
    dv = any(study.needs_dv(task) for task in tasks)
    if dv and route != CHAR:
        raise RuntimeError('Refusing background DeepVariant submission.')
    batch.write_text(script(sub, name, args.base, dv))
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
        cap = '%' + str(args.max_concurrent) if args.max_concurrent else ''
        argv.append('--array=0-' + str(len(tasks) - 1) + cap)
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
    # Fresh DeepVariant jobs must avoid the 300 s postprocessing timeout
    # previously observed after suspension. Give Pika the other work first.
    arrays = {route: [] for route in routes}
    free = []
    for task in missing:
        if study.needs_dv(task):
            if CHAR not in routes:
                raise RuntimeError(
                    'Fresh DeepVariant work needs foreground_b on char. Check node, partition and time. No jobs submitted.'
                )
            arrays[CHAR].append(task)
        else:
            free.append(task)
    for task in free:
        route = min(routes, key=lambda r: (len(arrays[r]), r != PIKA))
        arrays[route].append(task)
    print(
        'Worker',
        args.cpus,
        'CPUs',
        args.mem,
        '| report 1 CPU 6G | time',
        args.time,
        '| per-array cap',
        args.max_concurrent or 'none',
    )
    print(
        'Pending work',
        len(missing),
        '| fresh DeepVariant',
        sum(map(study.needs_dv, missing)),
        'on foreground_b / char',
    )
    sub = Path(
        tempfile.mkdtemp(
            dir=args.out / 'submissions',
            prefix=datetime.datetime.now().strftime('run_%Y%m%d_%H%M%S_'),
        )
    )
    print('Logs', sub / 'logs', flush=True)
    for f in ['tmp', 'logs']:
        (sub / f).mkdir()
    for name, raw in sources().items():
        (sub / name).write_bytes(raw)
    atomic(
        sub / 'manifest.json',
        dict(
            code=RELEASE,
            inputs=checked,
            base=str(args.base),
            cpus=args.cpus,
            mem=args.mem,
            time=args.time,
            submission=sub.name,
        ),
    )
    atomic(args.out / 'latest.json', dict(submission=sub.name, base=str(args.base)))
    deps = []
    for route, tasks in arrays.items():
        if tasks:
            deps.append(submit(args, sub, route[1], route, tasks))
    submit(args, sub, 'bundle', routes[0], [], deps)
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
                    print(
                        '\n'.join(s[:300] for s in f.read().decode(errors='replace').splitlines()[-3:])
                    )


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
    route = (os.getenv('SLURM_JOB_PARTITION'), os.getenv('SLURM_JOB_NODELIST'))
    if route not in (CHAR, PIKA):
        raise RuntimeError(f'Unexpected Slurm partition or host {route}')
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

    if a.detail == 'light':
        have = [t for t in TASKS if receipt(root, t).is_file()]
        print('Receipts present, unchecked', len(have), '/', len(TASKS))
        if not jobs:
            print('No active jobs. Use status or harvest to verify.')
            return
    else:
        checked, valid, missing = inventory(root)
        for kind, total in Counter(t[0] for t in TASKS).items():
            print(kind, f'{sum(t[0]==kind for t in valid)}/{total}')
    if jobs:
        print('Active', dict(Counter(j.split('|')[2] for j in jobs)))
        for line in sorted(jobs, key=lambda j: j.split('|')[2] != 'SUSPENDED')[:10]:
            print(line)
        if len(jobs) > 10:
            print('Showing first 10 of', len(jobs), 'jobs')
        print('Study active. No duplicate jobs submitted.')
        if a.action == 'harvest':
            raise SystemExit('Use harvest when jobs finish.')
        return
    if sub and not missing and show_result(root, sub, a.action == 'harvest'):
        return
    if a.action != 'launch':
        inspect_run(sub, missing)
        print('Incomplete. Launch resumes missing or changed tasks and rebuilds the report.')
        if a.action == 'harvest':
            raise SystemExit('No current complete result.')
        return
    launch(a, missing, checked)


def setup(base):
    global study, TASKS
    if base:
        os.environ['TET_PANEL_ROOT'] = str(base)
    import study

    TASKS = list(study.TASKS)
    if not TASKS or len(set(map(uid, TASKS))) != len(TASKS):
        raise RuntimeError('Expected a non-empty roster of unique task keys.')


def main():
    os.umask(0o077)
    if sys.argv[1:2] == ['_task']:
        setup(os.getenv('TET_PANEL_ROOT'))
        return from_batch(Path(sys.argv[2]), int(sys.argv[3]))
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('action', choices=['launch', 'status', 'harvest'], nargs='?', default='status')
    ap.add_argument(
        'detail',
        choices=['light'],
        nargs='?',
        help='status light only counts receipts and active jobs',
    )
    ap.add_argument('--time', default='7-00:00:00')
    ap.add_argument('--node', choices=['char', 'pika'])
    ap.add_argument('--partition', choices=['foreground_b', 'background_pika'])
    ap.add_argument('--out', type=Path, default=DEFAULT)
    ap.add_argument('--base', type=Path, help='Tet_panel_Phasing input directory')
    ap.add_argument('--cpus', type=int, default=8)
    ap.add_argument('--mem', default='48G')
    ap.add_argument('--max-concurrent', type=int, help='Optional per-array cap')
    a = ap.parse_args()
    if a.detail and a.action != 'status':
        ap.error('Use light only after status')
    if a.cpus < 1 or (a.max_concurrent is not None and a.max_concurrent < 1):
        ap.error('CPU count and per-array cap must be positive.')
    root = a.out = a.out.expanduser().resolve()
    if Path('/mnt/beegfs/home/b') not in root.parents or any(ch in str(root) for ch in '%\t\n'):
        ap.error('Use a dedicated work folder below /mnt/beegfs/home/b without %, tabs or line breaks')
    if not a.base and (root / 'latest.json').is_file():
        a.base = Path(load(root / 'latest.json')['base'])
    if not a.base:
        a.base = Path(
            os.environ.get('TET_PANEL_ROOT', '/mnt/beegfs/genomes_annotations/Tet_panel_Phasing')
        )
    a.base = a.base.expanduser().resolve()
    if Path('/mnt/beegfs') not in a.base.parents:
        ap.error('Use a shared BeeGFS input folder')
    setup(a.base)
    print('Study', root)
    print('Inputs', a.base)
    print(len({d for k, d, c in TASKS}), 'donors | H1, H9 and KOLF excluded | production read-only')
    print('Donors', ' '.join(dict.fromkeys(d for k, d, c in TASKS)))
    if hasattr(study, 'requested'):
        print('Window limit', sum(map(study.requested, TASKS)), 'of 250 kb each')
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
