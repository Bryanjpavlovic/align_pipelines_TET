"""Shared Slurm routes and staging for the cohort QC commands."""
import json
import re
import shlex
import subprocess
import sys
from pathlib import Path


def source_files(here, names):
    """Collect only named files, resolving shared modules before submission."""
    runtime = Path(__file__).resolve()
    files = {runtime.name: runtime.read_bytes()}
    for name in names.split():
        path = here / name
        if name in ('holdout.py', 'compare.py', 'cmp_alleles.py') and here.name == 'chimp_caller':
            path = here.parent / 'validation' / name
        if name == 'cmp_alleles.py' and not path.is_file():
            path = runtime.parent.parent / 'one_rule' / name
        files[name] = path.read_bytes()
    return files


def stamp(paths):
    d={}
    for key,p in paths.items():
        s=Path(p).stat()
        if not s.st_size:raise ValueError('Empty input '+str(p))
        d[key]=[str(p),s.st_size,s.st_mtime_ns]
    return d


def command(argv):
    res=subprocess.run(argv,stdout=subprocess.PIPE,stderr=subprocess.PIPE,text=True)
    if res.returncode: raise RuntimeError(str(argv)+' '+res.stderr.strip())
    if res.stderr.strip(): print(res.stderr.strip(),file=sys.stderr)
    return res.stdout.strip()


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
    if conf.get('background_pika',{}).get('PreemptMode','').upper()=='CLUSTER':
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
    if ok('background_pika','pika',True): routes.append(('background_pika','pika'))
    if ok('foreground_b','char'): routes.append(('foreground_b','char'))
    if args.partition: routes=[r for r in routes if r[0]==args.partition]
    if args.node: routes=[r for r in routes if r[1]==args.node]
    if not routes: raise RuntimeError('No eligible live route. Check sinfo and scontrol show partition. Use --time within MaxTime. Pika requires background_pika with SUSPEND.')
    return routes



def batch_script(sub, table, py, mod, check, extra=''):
    q=shlex.quote
    return f'''#!/bin/bash
set -eo pipefail
umask 077
cd {q(str(sub))}
qc_tmp="$(mktemp -d -- {q(str(sub/'tmp'/'task.XXXXXXXXXX'))})"
readonly qc_tmp
trap 'rm -rf -- "$qc_tmp"' EXIT
trap 'exit 143' TERM
export TMPDIR="$qc_tmp" TMP="$qc_tmp" TEMP="$qc_tmp"
export XDG_CACHE_HOME="$TMPDIR/cache" MPLCONFIGDIR="$TMPDIR/mpl" MPLBACKEND=Agg
export PYTHONDONTWRITEBYTECODE=1 PYTHONNOUSERSITE=1 PYTHONUNBUFFERED=1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
unset PYTHONPATH PYTHONHOME
module purge
module load miniforge/3 {mod}
module list 2>&1
command -v {py}
{py} -c {q(check)}
{extra}
{py} {q(str(sub/'__main__.py'))} _task {q(str(table))} "${{SLURM_ARRAY_TASK_ID:-0}}"
'''


def submit_qc(args, sub, kind, group, route, tasks, deps, *, label, kinds, script):
    if route not in (('background_pika','pika'), ('foreground_b','char')):
        raise ValueError(f'Unexpected Slurm route {route}')
    root=args.out
    cpus,mem=kinds.get(kind,(1,getattr(args,'mem','6G')))
    mem=getattr(args,kind+'_mem',mem)
    name=kind+str(group)
    batch=sub/(name+'.sbatch')
    table=sub/(name+'.json')
    table.write_text(json.dumps(tasks))
    batch.write_text(script(kind,sub,table))
    command(['bash','-n',str(batch)])
    part,node=route
    logs=str(sub/'logs'/(name+('-%j.log' if kind not in kinds else '-%A_%a.log')))
    argv=['sbatch','--parsable','--nodes=1','--ntasks=1','--cpus-per-task='+str(cpus),
          '--chdir='+str(sub),'--job-name='+label(root)+name,'--time='+args.time,
          '--mem='+mem,'--output='+logs,'--error='+logs,'--partition='+part,'--nodelist='+node]
    if kind in kinds:
        spec=f'0-{len(tasks)-1}'
        if args.max_concurrent: spec+='%'+str(args.max_concurrent)
        argv+=['--array='+spec]
    if deps: argv+=['--dependency=afterany:'+':'.join(deps)]
    jid=command(argv+[str(batch)]).split(';')[0]
    if not jid.isdigit(): raise RuntimeError('Unexpected sbatch output '+jid)
    with (sub/'submitted.tsv').open('a') as fh:
        print(name,jid,part,node,len(tasks),logs,sep='\t',file=fh)
    print(f'{name}  job {jid}  {len(tasks)} task(s)  {part} / {node}',flush=True)
    return jid
