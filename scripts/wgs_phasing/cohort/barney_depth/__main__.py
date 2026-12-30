"""C8861 caller benchmark."""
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

DEFAULT = Path('/mnt/beegfs/home/b/WGS_Phasing_Finalization/barney_benchmark_20261216')
RESULT = 'Tet_Barney_Results.zip'
DEPTHS = ('40', '60', 'full')
TASKS = [(chrom, depth) for depth in DEPTHS for chrom in inputs.CHROMS]
THREADS = 8

def command(argv):
    res=subprocess.run(argv,stdout=subprocess.PIPE,stderr=subprocess.PIPE,text=True)
    if res.returncode: raise RuntimeError(str(argv)+' '+res.stderr.strip())
    if res.stderr.strip(): print(res.stderr.strip(),file=sys.stderr)
    return res.stdout.strip()

def label(root):
    return 'barn_'+hashlib.blake2s(str(root).encode(),digest_size=4).hexdigest()+'_'

def active(root):
    rows=command(['squeue','-r','-h','-t','all','-u',getpass.getuser(),'-o','%i|%j|%T|%P|%R|%Z']).splitlines()
    terminal = {'COMPLETED','FAILED','CANCELLED','TIMEOUT','OUT_OF_MEMORY',
                'PREEMPTED','BOOT_FAIL','DEADLINE','NODE_FAIL'}
    return [r for r in rows if len(r.split('|'))>2 and r.split('|')[1].startswith(label(root))
            and r.split('|')[2] not in terminal]

def walltime(value):
    if value.upper() in ('UNLIMITED','INFINITE'):return float('inf')
    days,sep,clock=value.partition('-')
    t=list(map(int,clock.split(':') if sep else days.split(':')))
    if len(t)>3 or min(t)<0: raise ValueError('Invalid time '+value)
    if sep: t=[int(days)]+t+[0]*(3-len(t))
    elif len(t)==1:t=[0,0,t[0],0]
    else:t=[0]*(4-len(t))+t
    return sum(a*b for a,b in zip(t,(86400,3600,60,1)))

def routing(args):
    allowed={'idle','mixed','allocated','completing','planned','reserved'}
    live=set()
    for raw in command(['sinfo','-h','-N','-o','%N|%P|%a|%T']).splitlines():
        n,p,a,s=map(str.strip,raw.split('|'))
        if a.lower()=='up' and s.lower().rstrip('+$') in allowed: live.add((p.rstrip('*'),n))
    conf={}
    for line in command(['scontrol','-o','show','partition']).splitlines():
        data=dict(v.split('=',1) for v in line.split() if '=' in v)
        if data.get('PartitionName'): conf[data['PartitionName']]=data
    inherited=''
    if any(c.get('PreemptMode','').upper()=='CLUSTER' for k,c in conf.items() if k=='background_pika'):
        config=command(['scontrol','show','config'])
        m=re.search(r'(?im)^\s*PreemptMode\s*=\s*(\S+)',config)
        if m:inherited=m.group(1).upper()
    requested=walltime(args.time)
    if requested<=0:raise ValueError('Specify a positive wall time')
    def ok(p,n,bg=False):
        info=conf.get(p,{})
        mode=info.get('PreemptMode','').upper()
        if mode=='CLUSTER':mode=inherited
        return ((p,n) in live and info.get('State','').upper()=='UP' and
                (not bg or 'SUSPEND' in mode.split(',')) and requested<=walltime(info.get('MaxTime','UNLIMITED')))
    routes=[]
    if ok('foreground_b','char'):
        routes.append(('foreground_b','char'))
    if ok('background_pika','pika',True):
        routes.append(('background_pika','pika'))
    if args.partition: routes=[r for r in routes if r[0]==args.partition]
    if args.node: routes=[r for r in routes if r[1]==args.node]
    if not routes: raise RuntimeError('No eligible live route. Check sinfo and scontrol show partition. Use --time within MaxTime. Pika requires background_pika with SUSPEND.')
    return routes


def sources():
    here = Path(__file__).resolve().parent
    names = (
        '__main__.py',
        'benchmark.py',
        'cmp_alleles.py',
        'cohort_call_variants.py',
        'hc.py',
        'inputs.py',
        'recovery.py',
        'report.py',
        'score.py',
    )
    shared = {'cmp_alleles.py': 'one_rule'}
    files = {}
    for name in names:
        path = here / name
        if name in shared and not path.is_file():
            path = here.parent / shared[name] / name
        files[name] = path.read_bytes()
    return files


SOURCE = sources()


# Increment for changes to selected comparisons or metrics. Report-only
# changes can reuse all completed comparisons.
WORKER = 'barney-c8861-comparisons-v1'
RELEASE = WORKER + '-report1'


def load(path):
    return json.loads(path.read_bytes())


def atomic(path, data):
    with tempfile.NamedTemporaryFile(dir=path.parent, prefix='.'+path.name+'.',
                                     mode='w', delete=False) as out:
        tmp = Path(out.name)
        try:
            json.dump(data, out, allow_nan=False)
            out.flush()
            os.fsync(out.fileno())
        except BaseException:
            tmp.unlink()
            raise
    os.replace(tmp, path)


def stamp(chrom):
    info = {}
    for key, path in inputs.paths(chrom).items():
        if key in ('agg', 'call') and not path.is_file():
            continue
        s = path.stat()
        if not path.is_file() or not os.access(path, os.R_OK):
            raise ValueError('Unreadable input '+str(path))
        if not s.st_size:
            raise ValueError('Empty input '+str(path))
        info[key] = [str(path), s.st_size, s.st_mtime_ns]
    return info


def uid(task):
    return '__'.join(task)


def receipt(root, task):
    return root/'units'/(uid(task)+'.json')


def load_record(root, task, checked, module):
    try:
        entry = load(receipt(root, task))
        data = entry['metrics']
        if (entry['code'] == WORKER and entry['inputs'] == checked
                and entry['gatk'] == module and tuple(entry['key']) == task
                and isinstance(data, dict) and (data.get('chrom'), data.get('depth')) == task):
            return data
    except (OSError, ValueError, KeyError, TypeError):
        pass
    return None


def worker(root, task, manifest):
    import benchmark
    if task not in TASKS:
        raise ValueError('Invalid worker task')
    chrom, depth = task
    print('Starting', *task, flush=True)
    with (root/'units'/(uid(task)+'.lock')).open('a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        current = stamp(chrom)
        if current != manifest['inputs'][chrom]:
            raise ValueError('Inputs changed since launch for '+chrom)
        if load_record(root, task, current, manifest['gatk']) is not None:
            print('Already complete', *task)
            return
        with tempfile.TemporaryDirectory(dir=root/'work', prefix=uid(task)+'_') as tmp:
            data = benchmark.run(chrom, depth, Path(tmp), THREADS)
            if (data['chrom'], data['depth']) != task:
                raise ValueError('Wrong task result')
            if stamp(chrom) != current:
                raise ValueError('Inputs changed while processing '+chrom)
            atomic(receipt(root, task), dict(code=WORKER, key=task, inputs=current,
                   gatk=manifest['gatk'], metrics=data, job=os.environ.get('SLURM_JOB_ID'),
                   submission=manifest['submission']))
    print('Complete', *task, flush=True)


def inventory(root, module):
    stamps = {c: stamp(c) for c in inputs.CHROMS}
    records = {}
    missing = []
    for task in TASKS:
        row = load_record(root, task, stamps[task[0]], module)
        if row is None:
            missing.append(task)
        else:
            records[task] = row
    return stamps, records, missing


def members(root):
    result = {}
    for task in TASKS:
        s = receipt(root, task).stat()
        result[uid(task)] = [s.st_size, s.st_mtime_ns, s.st_ino]
    return result


def pack(root, sub, manifest):
    import report
    checked, records, missing = inventory(root, manifest['gatk'])
    if missing:
        raise RuntimeError('Incomplete comparisons: '+', '.join(map(uid, missing)))
    if checked != manifest['inputs']:
        raise RuntimeError('Inputs changed since submission')
    before = members(root)
    out = sub/'reports'
    out.mkdir()
    report.build([records[k] for k in TASKS], out)
    decision = (out/'DECISION.txt').read_text().strip()
    if not decision:
        raise ValueError('Missing decision')
    temp = sub/'report.partial'
    with zipfile.ZipFile(temp, 'w', zipfile.ZIP_DEFLATED) as z:
        for src in sorted(out.rglob('*')):
            if src.is_symlink():
                raise ValueError('Unexpected symlink in reports')
            if src.is_file():
                z.write(src, src.relative_to(out).as_posix())
    with zipfile.ZipFile(temp) as z:
        if z.testzip() or z.read('DECISION.txt').decode().strip() != decision:
            raise ValueError('Corrupt report archive')
    if before != members(root) or any(stamp(c) != checked[c] for c in inputs.CHROMS):
        raise ValueError('Results or inputs changed while building report')
    dest = root/RESULT
    os.replace(temp, dest)
    s = dest.stat()
    atomic(root/'result.json', dict(code=RELEASE, members=before, submission=sub.name,
           output=[s.st_size, s.st_mtime_ns, s.st_ino]))
    print(decision)
    print('Results', dest)


def show_result(root, sub, harvest):
    src = root/RESULT
    try:
        meta = load(root/'result.json')
        s = src.stat()
        if (meta['code'] != RELEASE or meta['submission'] != sub.name
                or meta['members'] != members(root)
                or meta['output'] != [s.st_size, s.st_mtime_ns, s.st_ino]):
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
        dest = Path.home()/RESULT
        if dest.exists() and not filecmp.cmp(src, dest, shallow=False):
            dest = dest.with_name(dest.stem+'_'+sub.name+'.zip')
        if not dest.exists():
            with dest.open('xb') as outf, src.open('rb') as inf:
                shutil.copyfileobj(inf, outf)
        if not filecmp.cmp(src, dest, shallow=False):
            raise ValueError('A different file already exists at '+str(dest))
        print('Return', dest)
    return True


def script(sub, name, module, needs_dv):
    q = shlex.quote
    checks = ''
    modules = ''
    if name != 'bundle':
        directory, gatk = module
        if directory:
            modules += 'module use '+q(directory)+'\n'
        modules += 'module load '+q(gatk)+'\n'
        if directory:
            prefix = Path(directory).parent
            checks += 'command -v '+q(str(prefix/'jre/bin/java'))+'\n'
            checks += '[[ $(command -v gatk) == '+q(str(prefix/'bin/gatk'))+' ]]\n'
        else:
            checks += 'command -v java\n'
        checks += r'''
for tool in gatk whatshap samtools bcftools parallel; do
    command -v "$tool" || { echo "Missing $tool" >&2; exit 1; }
done
python3 -c 'import pysam; print(pysam.__version__)'
gatk --java-options "-Xmx1g -XX:ActiveProcessorCount=1 -XX:-UsePerfData -Djava.io.tmpdir=$TMPDIR -Duser.home=$TMPDIR" --version 2>&1 | tee "$TMPDIR/version.txt"
grep -Eiq '^(the genome analysis toolkit|gatk).*v?4\.7\.0\.0([^0-9]|$)' "$TMPDIR/version.txt" || { echo 'Expected GATK 4.7.0.0' >&2; exit 1; }
'''
        if needs_dv:
            for exe in ('run_deepvariant','make_examples','call_variants','postprocess_variants'):
                checks += 'command -v '+exe+'\n'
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
{modules}module list 2>&1
command -v python3
{checks}
python3 {q(str(sub/'__main__.py'))} _task {q(str(sub/(name+'.json')))} "${{SLURM_ARRAY_TASK_ID:-0}}"
'''


def submit(args, sub, name, route, tasks, module, deps=()):
    bundle = name == 'bundle'
    atomic(sub/(name+'.json'), tasks)
    batch = sub/(name+'.sbatch')
    needs_dv = any(d != 'full' for _, d in tasks)
    batch.write_text(script(sub, name, module, needs_dv))
    command(['bash', '-n', str(batch)])
    part, node = route
    log = str(sub/'logs'/(name+('-%j.log' if bundle else '-%A_%a.log')))
    argv = ['sbatch', '--parsable', '--nodes=1', '--ntasks=1',
            '--cpus-per-task='+str(1 if bundle else THREADS), '--mem='+('6G' if bundle else '48G'),
            '--time='+args.time, '--partition='+part, '--nodelist='+node,
            '--chdir='+str(sub), '--job-name='+label(args.out)+name,
            '--output='+log, '--error='+log]
    if not bundle:
        argv.append('--array=0-'+str(len(tasks)-1))
    if deps:
        argv.append('--dependency=afterany:'+':'.join(deps))
    jid = command(argv+[str(batch)]).split(';')[0]
    if not jid.isdigit():
        raise RuntimeError('Unexpected sbatch output '+jid)
    with (sub/'submitted.tsv').open('a') as fh:
        print(name, jid, part, node, log, sep='\t', file=fh)
    print(name, 'job', jid, len(tasks) or 1, 'task(s)', part, '/', node, flush=True)
    return jid


def launch(args, missing, checked, module):
    routes = routing(args)
    sub = Path(tempfile.mkdtemp(dir=args.out/'submissions',
              prefix=datetime.datetime.now().strftime('run_%Y%m%d_%H%M%S_')))
    print('Logs', sub/'logs', flush=True)
    for f in ['tmp','logs']:
        (sub/f).mkdir()
    for name, raw in SOURCE.items():
        (sub/name).write_bytes(raw)
    atomic(sub/'manifest.json', dict(code=RELEASE, inputs=checked, gatk=module, submission=sub.name))
    atomic(args.out/'latest.json', dict(submission=sub.name, gatk=module))
    deps = []
    for route in routes:
        node = route[1]
        tasks = [t for t in missing if len(routes)==1 or ((node == 'pika') == (t[1]=='full'))]
        if tasks:
            deps.append(submit(args, sub, node, route, tasks, module))
    submit(args, sub, 'bundle', routes[0], [], module, deps)
    print('Results when complete', args.out/RESULT)


def inspect_run(sub, missing):
    if sub is None or not (sub/'submitted.tsv').exists():
        return
    lines = (sub/'submitted.tsv').read_text().splitlines()
    for line in lines:
        name, jid, _, _, template = line.split('\t')
        tasks = load(sub/(name+'.json'))
        for i, task in enumerate(tasks or [None]):
            if task and tuple(task) not in missing:
                continue
            p = Path(template.replace('%A', jid).replace('%a', str(i)).replace('%j', jid))
            print('Inspect', uid(task) if task else name, p)
            if p.is_file():
                with p.open('rb') as f:
                    f.seek(max(0, p.stat().st_size-2000))
                    print('\n'.join(s[:300] for s in f.read().decode(errors='replace').splitlines()[-3:]))


def from_batch(path, index):
    sub = path.parent
    root = sub.parent.parent
    manifest = load(sub/'manifest.json')
    if (manifest['code'] != RELEASE or manifest['submission'] != sub.name or
            load(root/'latest.json')['submission'] != sub.name):
        raise RuntimeError('Stale or changed submission')
    if path.stem == 'bundle':
        pack(root, sub, manifest)
    else:
        worker(root, tuple(load(path)[index]), manifest)


def run(a):
    root = a.out
    jobs = active(root)
    latest = load(root/'latest.json') if (root/'latest.json').exists() else {}
    sub = root/'submissions'/latest['submission'] if latest else None
    if sub:
        print('Logs', sub/'logs')
    if not latest and not jobs and a.action != 'launch':
        print('No submission here', root)
        if a.action == 'harvest':
            raise SystemExit('No archive to harvest.')
        return
    module = latest.get('gatk')
    checked, valid, missing = inventory(root, module)
    for depth in DEPTHS:
        print('Coverage', depth, f'{sum(t[1]==depth for t in valid)}/{len(inputs.CHROMS)}')
    if jobs:
        for line in jobs:
            print(line)
        print('Benchmark active. No duplicate jobs submitted.')
        if a.action == 'harvest':
            raise SystemExit('Use harvest when jobs finish.')
        return
    if sub and not missing and show_result(root, sub, a.action=='harvest'):
        return
    if a.action != 'launch':
        inspect_run(sub, missing)
        print('Incomplete. Launch resumes missing or changed comparisons and rebuilds the report.')
        if a.action == 'harvest':
            raise SystemExit('No current complete result.')
        return
    if missing:
        selection = ['', 'gatk/4.7.0.0']
        if selection != module:
            module = selection
            checked, valid, missing = inventory(root, module)
        print('GATK module', *module)
    launch(a, missing, checked, module)


def main():
    os.umask(0o077)
    if sys.argv[1:2] == ['_task']:
        return from_batch(Path(sys.argv[2]), int(sys.argv[3]))
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('action', choices=['launch','status','harvest'], nargs='?', default='status')
    ap.add_argument('--time', default='7-00:00:00')
    ap.add_argument('--node', choices=['char','pika'])
    ap.add_argument('--partition', choices=['foreground_b','background_pika'])
    ap.add_argument('--out', type=Path, default=DEFAULT)
    a = ap.parse_args()
    root = a.out = a.out.resolve()
    if Path('/mnt/beegfs/home/b') not in root.parents:
        ap.error('Use a dedicated work folder below /mnt/beegfs/home/b')
    print('Benchmark', root)
    if a.action == 'launch':
        for chrom in inputs.CHROMS:
            stamp(chrom)
        for folder in ('units','submissions','work'):
            (root/folder).mkdir(parents=True, exist_ok=True)
        with (root/'submissions'/'.lock').open('a') as lock:
            fcntl.flock(lock, fcntl.LOCK_EX)
            run(a)
    else:
        run(a)


if __name__ == '__main__':
    try:
        main()
    except (OSError, RuntimeError, ValueError) as error:
        raise SystemExit(str(error))
