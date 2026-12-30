"""C40280 and C40670 follow-up with C8861 and C3649 comparators. Production data are read only."""
import argparse, csv, datetime, fcntl, getpass, hashlib, io
import json, os, shutil, subprocess, sys, tempfile, traceback, zipfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
if not (HERE / 'qc_runtime.py').is_file():
    sys.path.insert(1, str(HERE.parent))
    sys.path.insert(2, str(HERE.parent / 'validation'))
    sys.path.append(str(HERE.parent.parent / 'one_rule'))
from qc_runtime import batch_script, command, routing, source_files, submit_qc, stamp

from functools import partial
import time, recovery
DEFAULT=Path('/mnt/beegfs/home/b/WGS_Phasing_Finalization/chimp_call_investigation_20261216')
REL='chimp-caller-01'
RESULT='Tet_Chimp_Caller_Results.zip'

def label(root):
    return 'dvstudy_'+hashlib.blake2s(str(root).encode(),digest_size=4).hexdigest()+'_'

def active(root):
    rows=command(['squeue','-r','-h','-u',getpass.getuser(),'-o','%i|%j|%T|%P|%R|%Z']).splitlines()
    return [r for r in rows if len(r.split('|'))>1 and r.split('|')[1].startswith(label(root))]


import experiment, holdout, fingerprint, peer, lost
KINDS={'trial':(8,'48G'),'peer':(2,'6G'),'lost':(1,'12G'),'fingerprint':(1,'6G')}
MOD={'trial':experiment,'peer':peer,'lost':lost,'fingerprint':fingerprint}
CHROMS=list(holdout.EXPECTED_EDGES['C8861'])
TASKS={'trial':experiment.TASKS,'peer':peer.TASKS,'lost':[(c,) for c in CHROMS],
       'fingerprint':[(d,c) for c in CHROMS for d in ('C8861','C3649')]}
NAMES={'trial':'Bounded DeepVariant comparisons','peer':'C40670 and four matched peers','lost':'C8861 lost assembly links','fingerprint':'C3649 and C8861 sources'}
assert len(CHROMS)==23 and all(len(set(q))==len(q) for q in TASKS.values())
BUNDLE=source_files(HERE, '__main__.py cmp_alleles.py cohort_call_variants.py compare.py experiment.py fingerprint.py holdout.py lost.py peer.py recovery.py')
def script(kind,sub,table,idle=900):
    py='python3'
    mod='phasing/1.0'
    check='import pysam; print(pysam.__version__)'
    if kind=='bundle':check='import zipfile'
    extra='command -v parallel && command -v samtools && command -v bcftools || exit 1' if kind=='trial' else ''
    if kind=="trial": extra=f"export DV_INFERENCE_IDLE_SECONDS={int(idle)}\n"+extra
    return batch_script(sub, table, py, mod, check, extra)

def submit(args, sub, kind, group, route, tasks, deps=()):
    return submit_qc(args, sub, kind, group, route, tasks, deps,
                     label=label, kinds=KINDS, script=partial(script, idle=args.idle_seconds))


CODE=hashlib.sha256(b''.join(name.encode()+BUNDLE[name] for name in sorted(BUNDLE) if name.endswith('.py'))).hexdigest()
# Reuse verified receipts from the original build and the standalone timeout fix.
ACCEPTED = {CODE, recovery.ORIGINAL_CODE, '8a3c74bd41a954e4cb55d36b0f03f3c62f6917a24cec16bce4d551406b1e450b'}
def uid(t):return '__'.join(t)
def unit(root,k,t):return root/'units'/k/uid(t)
def cached(root,k,t,details=False):
    folder=unit(root,k,t)
    try:
        m=json.loads((folder/'done.json').read_bytes())
        if m['version']!=REL or m['branch']!=k or tuple(m['key'])!=t or m['code'] not in ACCEPTED:return None
        if 'metrics.json' not in m['outputs'] or m['outputs']['metrics.json']<=0:return None
        if not all((folder/f).stat().st_size==v for f,v in m['outputs'].items()):return None
        if m['inputs']!=stamp(MOD[k].paths(*t)):return None
        metrics=json.loads((folder/'metrics.json').read_bytes())
        if not isinstance(metrics,dict) or metrics.get('chrom')!=t[0 if k=='lost' else 1]:return None
        if k!='lost' and metrics.get('donor')!=t[0]:return None
        if k=='trial' and metrics.get('arm')!=t[2]:return None
        if details:return folder,metrics
        return True
    except (OSError,ValueError,KeyError,TypeError):return None
def progress(root):
    return {k:[t for t in tasks if not cached(root,k,t)] for k,tasks in TASKS.items()}
def worker(root,k,t):
    if t not in TASKS[k]:raise ValueError('Unknown worker task')
    mod=MOD[k]
    folder=unit(root,k,t)
    print('Starting',k,t,flush=True)
    with (folder.parent/(uid(t)+'.lock')).open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        if cached(root,k,t,True):
            print('Already complete',t)
            return
        before=stamp(mod.paths(*t))
        with tempfile.TemporaryDirectory(dir=root/'work',prefix=k+'_'+uid(t)+'_') as wd:
            work=Path(wd)
            scratch=work/'run'
            scratch.mkdir()
            previous=Path.cwd()
            os.chdir(scratch)
            try:
                z=mod.run(*t,scratch)
            finally:os.chdir(previous)
            if z.get('chrom')!=t[0 if k=='lost' else 1] or (k!='lost' and z.get('donor')!=t[0]):
                raise ValueError('Wrong donor or chromosome')
            if stamp(mod.paths(*t))!=before:raise ValueError('Inputs changed during this task')
            final=work/'publish'
            final.mkdir()
            (final/'metrics.json').write_text(json.dumps(z,allow_nan=False)+'\n')
            for f in scratch.glob('*.tsv'):
                if f.is_file() and not f.is_symlink():shutil.copyfile(f,final/f.name)
            if k=='trial':
                if t[-1]=='full' and t[0]!='C40670':
                    os.rename(scratch/'support.private',final/'support.private')
                for fname in ('pilot.normalized.vcf.gz','pilot.normalized.vcf.gz.tbi','pilot.executed_command.txt','recovered.private','intervals.bed'):
                    os.rename(scratch/fname,final/fname)
            meta=dict(key=t,branch=k,version=REL,code=CODE,inputs=before,
                      slurm_job_id=os.getenv('SLURM_JOB_ID'),submission=str(Path.cwd()),
                      array_job_id=os.getenv('SLURM_ARRAY_JOB_ID'),array_index=os.getenv('SLURM_ARRAY_TASK_ID'),
                      outputs={f.name:f.stat().st_size for f in final.iterdir()})
            (final/'done.json').write_text(json.dumps(meta)+'\n')
            if folder.exists():os.rename(folder,root/'previous'/work.name)
            os.rename(final,folder)
    print('Complete',k,t,flush=True)
def pack(root,sub):
    report=sub/'reports'
    report.mkdir(exist_ok=True)
    problems=[]
    overview=[]
    receipts={}
    events,checked=recovery.review(root)
    trials=[]
    with zipfile.ZipFile(sub/'return.partial','w',compression=zipfile.ZIP_DEFLATED,compresslevel=5) as arc:
        for k,tasks in TASKS.items():
            entries={}
            for t in tasks:
                item=cached(root,k,t,True)
                if not item:
                    problems.append('Missing '+k+' '+uid(t))
                    continue
                entries[t[0] if k=='lost' else t]=item
                wd=item[0]
                if k=='trial':
                    receipt=json.loads((wd/'done.json').read_bytes())
                    trials.append([*t,item[1].get('node','unknown'),receipt['code'],
                                   receipt.get('slurm_job_id') or 'old receipt'])
                receipts[str(wd.relative_to(root))]=(wd/'done.json').stat().st_mtime_ns
                for f in sorted(wd.iterdir()):
                    if f.suffix in ('.json','.tsv') or f.name=='pilot.executed_command.txt':
                        arc.write(f,f.relative_to(root))
            overview.append(f'{k}   {len(entries)} of {len(tasks)}')
            if entries:
                out=report/k
                out.mkdir(exist_ok=True)
                try:
                    MOD[k].render(entries,out)
                    if not any(f.stat().st_size for f in out.iterdir() if f.is_file()):raise RuntimeError('Empty report')
                except Exception:
                    problems.append('Report failure '+k+'\n'+traceback.format_exc())
                for f in sorted(out.rglob('*')):
                    if f.is_file():arc.write(f,Path('reports')/k/f.relative_to(out))
        # Keep the actual nodes, prior failures and versions with the report.
        matrix=io.StringIO()
        writer=csv.writer(matrix,delimiter='\t',lineterminator='\n')
        writer.writerow(['donor','chrom','arm','node','code','slurm_job_id'])
        writer.writerows(trials)
        arc.writestr('reports/trial/worker_nodes.tsv',matrix.getvalue())
        mixed={}
        for d,c,arm,node,*_ in trials:mixed.setdefault(d+' '+c,set()).add(node)
        log=['Trial logs examined (last 64 KiB per file)  '+str(checked),
             'Logs with writer or silence warnings  '+str(len(events))]
        log.extend(e['job']+'  '+' '.join(e['task'])+'  '+e['symptom']+'  '+e['file'] for e in events)
        log.append('Donor and chromosome groups compared across nodes')
        log.extend(key+'  '+', '.join(sorted(v)) for key,v in sorted(mixed.items()) if len(v)>1)
        arc.writestr('reports/trial/recovery.txt','\n'.join(log)+'\n')
        for f in sorted(BUNDLE):arc.writestr('methods/'+f,BUNDLE[f])
        if (sub/'submitted.tsv').exists():arc.write(sub/'submitted.tsv','submitted.tsv')
        if problems:
            comments=[]
            for p in sorted((sub/'logs').glob('*.log')):
                if p.name.startswith('bundle'):continue
                with p.open('rb') as f:
                    f.seek(max(0,p.stat().st_size-2200))
                    msg=f.read().decode(errors='replace')
                if 'Traceback' in msg or 'Complete ' not in msg:
                    comments.append(p.name+'\n'+msg)
            arc.writestr('errors.txt','\n'.join(comments))
        arc.writestr('coverage.json',json.dumps(dict(code=CODE,receipts=receipts,problems=problems)))
        arc.writestr('PARTIAL.txt' if problems else 'COMPLETE.txt','\n'.join(overview+problems)+'\n')
    dest=sub/'Tet_Chimp_Caller_Partial.zip' if problems else root/RESULT
    os.replace(sub/'return.partial',dest)
    print(*overview,sep='\n')
    print('Reports',report)
    print('Result',dest)
    if problems:raise SystemExit('\n'.join(problems[:6]))
def up_to_date(root,missing):
    if any(missing.values()) or not (root/RESULT).exists():return False
    try:
        with zipfile.ZipFile(root/RESULT) as z:
            m=json.loads(z.read('coverage.json'))
            if ('COMPLETE.txt' not in z.namelist() or 'PARTIAL.txt' in z.namelist()
                    or m['code'] not in ACCEPTED or m['problems'] or z.testzip() is not None):return False
            if any(name+'/done.json' not in z.NameToInfo or name+'/metrics.json' not in z.NameToInfo
                   for name in m['receipts']):return False
            return m['receipts']=={str(unit(root,k,t).relative_to(root)):(unit(root,k,t)/'done.json').stat().st_mtime_ns for k in KINDS for t in TASKS[k]}
    except (OSError,ValueError,KeyError,zipfile.BadZipFile):return False


def show(root):
    events, count = recovery.review(root)
    missing = progress(root)
    for k in KINDS:
        n=len(TASKS[k])
        print(f'{NAMES[k]}   {n-len(missing[k])}/{n}', flush=True)
    if count:print(f'Reviewed {count} trial log tails. Writer or silence warnings in {len(events)} log(s).')
    for e in events:
        unresolved = tuple(e['task']) in missing['trial']
        print(e['job'], *e['task'], e['symptom'], 'incomplete' if unresolved else 'valid receipt now present')
    return missing


def results(root, copy):
    source = root / RESULT
    print('Complete. Results', source)
    if not copy:
        return
    dest = Path.home() / RESULT
    if dest.exists():
        import filecmp
        if filecmp.cmp(source, dest, shallow=False):
            print('Return', dest)
            return
        dest = dest.with_name(dest.stem + '_' + datetime.datetime.now().strftime('%Y%m%d_%H%M%S') + '.zip')
    with dest.open('xb') as out, source.open('rb') as inp:
        shutil.copyfileobj(inp, out)
    print('Return', dest)


def inspect_run(root):
    runs = sorted((root/'submissions').glob('run_*'))
    if runs:
        sub = runs[-1]
        print('Logs',sub/'logs')
        for p in sub.glob('*Partial.zip'):
            print('Partial results',p)
            with zipfile.ZipFile(p) as z:
                print('\n'.join(z.read('PARTIAL.txt').decode().splitlines()[4:10]))
        for log in sorted((sub/'logs').glob('trial*.log')):
            tail=recovery.log_tail(log)
            if 'Complete trial ' not in tail and 'Already complete' not in tail:
                print('Inspect',log)
                print('\n'.join(line[:250] for line in tail.splitlines()[-4:]))


def wait_for_result(root,lock,copy):
    if lock is not None:lock.close()
    print('Waiting for the study. Ctrl+C ends only this display. Use harvest later.',flush=True)
    prior = None
    while True:
        jobs=active(root)
        states=sorted((x.split('|')[0],x.split('|')[2]) for x in jobs)
        if not jobs:
            break
        if states!=prior:
            print('  '.join(' '.join(x) for x in states[:10]),flush=True)
            prior=states
        time.sleep(15)
    missing=show(root)
    if up_to_date(root,missing):
        results(root,copy)
        return
    inspect_run(root)
    raise SystemExit('Study incomplete. No final archive copied. Review the listed logs.')


def foreground(a):
    if a.node not in (None,'char') or a.partition not in (None,'foreground_b'):
        raise ValueError('Run the bounded caller on foreground_b / char. Other stages retain their own routes.')
    args=argparse.Namespace(**vars(a))
    args.partition,args.node='foreground_b','char'
    if ('foreground_b','char') not in routing(args):
        raise ValueError('No eligible foreground_b route on char.')
    return ('foreground_b','char')


def scoped_gaps(missing,root):
    if any(ts for k,ts in missing.items() if k!='trial') or len(missing['trial'])==len(TASKS['trial']):
        raise ValueError('Recover requires the other three branches and at least one valid trial. '
                         'Check input mounts and status before considering a general launch.')
    conflicts=[uid(t) for t in missing['trial'] if (unit(root,'trial',t)/'done.json').exists()]
    for t in missing['trial']:
        stamp(experiment.paths(*t))
    if conflicts:
        raise ValueError('Receipt present but validation failed for '+', '.join(conflicts)+
                         '. Check inputs and files. Recover does not replace invalid receipts.')


def main():
    os.umask(0o077)
    if sys.argv[1:2]==['_task']:
        table=Path(sys.argv[2])
        sub=table.parent
        root=sub.parent.parent
        k,c=json.loads(table.read_text())[int(sys.argv[3])]
        if k=='bundle':
            pack(root,sub)
            return
        try:
            worker(root,k,tuple(c))
        except subprocess.CalledProcessError as error:
            if (k!='trial' or error.returncode!=75 or not isinstance(error.cmd,(list,tuple))
                    or len(error.cmd)<2 or Path(error.cmd[1]).name!='cohort_call_variants.py'):
                raise
            print('Retrying bounded trial in a fresh directory after inference writer failure', c, flush=True)
            worker(root,k,tuple(c))
        return
    ap=argparse.ArgumentParser(prog=f"python3 {HERE}", description=__doc__)
    ap.add_argument('action',choices=['launch','recover','status','harvest'],nargs='?',default='status',help='Default: status (read only)')
    ap.add_argument('--stage',choices=['all',*KINDS,'report'],default='all')
    ap.add_argument('--out',type=Path,default=DEFAULT)
    ap.add_argument('--time',default='7-00:00:00')
    ap.add_argument('--node',choices=['char','pika'])
    ap.add_argument('--partition',choices=['foreground_b','background_pika'])
    ap.add_argument('--max-concurrent',type=int,help='Optional per-array limit, unset by default')
    ap.add_argument('--wait',action='store_true',help='Wait for study jobs. Copy complete results except with status.')
    ap.add_argument('--idle-seconds',default=900,type=int,help='Stop a silent bounded inference process after this many seconds (0 disables)')
    for k,(_,mem) in KINDS.items():ap.add_argument('--'+k+'-mem',default=mem)
    a=ap.parse_args()
    root=a.out=a.out.resolve()
    if Path('/mnt/beegfs/home/b') not in root.parents:ap.error('Use a dedicated work folder below /mnt/beegfs/home/b')
    if a.idle_seconds<0:ap.error('Idle seconds must be nonnegative')
    if a.max_concurrent is not None and a.max_concurrent<1:ap.error('Invalid concurrency')
    fixing=a.action=='recover'
    if fixing and (a.stage not in ('all','trial') or not (root/'submissions').is_dir()):
        ap.error('recover requires an existing study and only retries missing trials.')
    if a.action in ('status','harvest') and a.stage!='all':
        ap.error('--stage is for launch or recover.')
    lock=None
    if a.action in ('launch','recover'):
        for folder in ['work','previous','submissions','reports',*('units/'+k for k in KINDS)]:
            (root/folder).mkdir(parents=True,exist_ok=True)
        lock=(root/'submissions'/'.lock').open('a')
        fcntl.flock(lock,fcntl.LOCK_EX)
    elif not (root/'submissions').is_dir():
        print('No jobs submitted here',root)
        if a.action=='harvest' or a.wait:raise SystemExit('No study found.')
        return
    print('Study',root)
    live=active(root)
    missing=show(root)
    if live:
        for line in live[:12]:print(line)
        print('Study active. No duplicate jobs submitted.')
        if a.action=='harvest' and not a.wait:raise SystemExit('No archive copied. Use harvest --wait or retry later.')
        if a.wait:
            wait_for_result(root,lock,a.action!='status')
        return
    if up_to_date(root,missing) and a.stage!='report':
        results(root,a.action=='harvest' or (a.wait and a.action!='status'))
        return
    if a.action not in ('launch','recover'):
        inspect_run(root)
        print('No active study jobs. Use recover for missing trials or launch for general work.')
        if a.action=='harvest' or a.wait:raise SystemExit('Study incomplete. No final archive copied.')
        return
    if fixing:
        scoped_gaps(missing,root)
        a.stage='trial'
    needs_trial = a.stage in ('all','trial') and bool(missing['trial'])
    caller_route = foreground(a) if fixing or needs_trial else None
    mixed_stages = any(missing[k] for k in KINDS if k!='trial' and a.stage in ('all',k))
    routes = routing(a) if mixed_stages or not caller_route else [caller_route]
    sub=Path(tempfile.mkdtemp(dir=root/'submissions',prefix=datetime.datetime.now().strftime('run_%Y%m%d_%H%M%S_')))
    print('Submission',sub,flush=True)
    (sub/'tmp').mkdir()
    (sub/'logs').mkdir()
    for name,b in BUNDLE.items():(sub/name).write_bytes(b)
    failed=[]
    def put(kind,i,route,tasks,deps=()):
        try:return [submit(a,sub,kind,i,route,tasks,deps)]
        except (OSError,RuntimeError) as error:
            failed.append(kind+str(i))
            print('Submission problem',kind,i,error,flush=True)
            return []
    deps=[]
    for ix,k in enumerate(KINDS):
        if a.stage not in ('all',k) or not missing[k]:continue
        if k=='trial':
            print('Trials on foreground_b / char. Each uses 8 CPUs,',a.trial_mem,'and a',a.time,'limit.')
            print('Inference silence threshold in seconds',a.idle_seconds)
            if len(missing[k])<=10:
                for item in missing[k]:print('Trial',*item)
            deps+=put(k,0,caller_route,[(k,t) for t in missing[k]])
        else:
            batches=[[] for _ in routes]
            for j,t in enumerate(missing[k]):batches[(j+ix)%len(routes)].append((k,t))
            for i,chunk in enumerate(batches):
                if chunk:deps+=put(k,i,routes[i],chunk)
    if deps or not failed:
        put('bundle',0,caller_route or routes[0],[('bundle',[])],deps)
    print('Logs',sub/'logs')
    print('Full results when ready',root/RESULT,flush=True)
    if failed:raise SystemExit('Submission problems for '+', '.join(failed)+'. Other jobs continue. Rerun after they finish.')
    if a.wait:wait_for_result(root,lock,True)

if __name__=='__main__':
    try:main()
    except (OSError,RuntimeError,ValueError) as error:
        raise SystemExit(str(error))
