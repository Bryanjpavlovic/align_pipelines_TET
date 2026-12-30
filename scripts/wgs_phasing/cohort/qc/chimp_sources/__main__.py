"""C40280 sequencing sources, C40670 lanes, caller stages and panel sensitivity. Production data are read only."""
import argparse, csv, datetime, fcntl, getpass, hashlib, io
import json, os, shutil, sys, tempfile, zipfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
if not (HERE / 'qc_runtime.py').is_file():
    sys.path.insert(1, str(HERE.parent))
from qc_runtime import batch_script, command, routing, source_files, submit_qc, stamp

DEFAULT=Path('/mnt/beegfs/home/b/WGS_Phasing_Finalization/chimp_source_audit_20261216')
REL='chimp-audit-v1'
RESULT='Tet_Chimp_Audit_Results.zip'

def label(root):
    return 'twochimp_'+hashlib.blake2s(str(root).encode(),digest_size=4).hexdigest()+'_'

def active(root):
    rows=command(['squeue','-h','-u',getpass.getuser(),'-o','%i|%j|%T|%P|%R']).splitlines()
    return [r for r in rows if len(r.split('|'))>1 and r.split('|')[1].startswith(label(root))]


KINDS={'abby':(1,'8G'),'lane':(1,'8G'),'trace':(1,'6G'),'kevin':(8,'32G')}
NAMES={'abby':'C40280 sources','lane':'C40670 lanes','trace':'Both donors, caller stages','kevin':'C40280 panel sensitivity'}
RENDER={'abby':'abby_report','lane':'lane_report','kevin':'kevin_report','trace':'calltrace'}
BUNDLE=source_files(HERE, '__main__.py abby.py abby_report.py calltrace.py kevin.py kevin_report.py lane.py lane_report.py baseline.tsv')
BASE={r['chrom']:r for r in csv.DictReader(io.StringIO(BUNDLE['baseline.tsv'].decode()),delimiter='\t') if r['donor']=='C40670'}
CHROMS=sorted(BASE,key=lambda c:-int(BASE[c]['length']))
assert len(CHROMS)==23
def unit(root,k,c):return root/'units'/k/c

def cached(root,k,c,detail=False):
    p=unit(root,k,c)
    try:
        z=json.loads((p/'done.json').read_bytes())
        if z['chrom']!=c or z['branch']!=k or z['version']!=REL:return None
        for filename,size in z['outputs'].items():
            if (p/filename).stat().st_size!=size:return None
        if detail:
            info=json.loads((p/'metrics.json').read_bytes())
            if info['chrom']!=c:return None
            return (p,info)
        return True
    except (OSError,ValueError,TypeError,KeyError):return None

def worker(root,k,c):
    import importlib
    print('Starting',NAMES[k],c,flush=True)
    mod=importlib.import_module('calltrace' if k=='trace' else k)
    p=unit(root,k,c)
    with (p.parent/(c+'.lock')).open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        if cached(root,k,c,True):
            print('Already finished',k,c);return
        before=stamp(mod.paths(c))
        with tempfile.TemporaryDirectory(dir=root/'work',prefix=k+'_'+c+'_') as wd:
            work=Path(wd)
            scratch=work/'run'
            scratch.mkdir()
            previous=Path.cwd()
            os.chdir(scratch)
            try:
                z=mod.run(c,scratch)
            finally:os.chdir(previous)
            if z.get('chrom')!=c:raise ValueError('Wrong chromosome in result')
            if stamp(mod.paths(c))!=before:raise ValueError('Inputs changed during this task')
            final=work/'publish'
            final.mkdir()
            (final/'metrics.json').write_text(json.dumps(z,allow_nan=False)+'\n')
            for f in scratch.glob('*.tsv'):
                if f.is_file() and not f.is_symlink():shutil.copyfile(f,final/f.name)
            if k=='lane' and not all((final/n).is_file() for n in ('windows.tsv','balance.tsv')):
                raise ValueError('Missing window or balance table')
            meta=dict(chrom=c,branch=k,version=REL,inputs=before,
                      outputs={f.name:f.stat().st_size for f in final.iterdir()})
            (final/'done.json').write_text(json.dumps(meta)+'\n')
            if p.exists():os.rename(p,root/'previous'/(k+'_'+c+'_'+work.name))
            os.rename(final,p)
    print('Complete',NAMES[k],c,flush=True)
def progress(root):
    return {k:[c for c in CHROMS if not cached(root,k,c)] for k in KINDS}

def render(root,k,sub):
    import importlib
    units={c:cached(root,k,c,True) for c in CHROMS}
    missing=[c for c,v in units.items() if not v]
    units={c:v for c,v in units.items() if v}
    print(k,'completed',len(units),'missing',missing)
    if not units:raise RuntimeError('No completed tasks in '+k)
    temp=Path(tempfile.mkdtemp(dir=root/'work',prefix='figures_'+k+'_'))
    dest=root/'reports'/k
    importlib.import_module(RENDER[k]).render(units,temp)
    if not any(f.is_file() and f.stat().st_size for f in temp.rglob('*')):raise RuntimeError('Empty report')
    (temp/'coverage.json').write_text(json.dumps({'included':list(units),'missing':missing,'run':sub.name})+'\n')
    if dest.exists():os.rename(dest,root/'previous'/temp.name)
    os.rename(temp,dest)
    print('Report ready',dest)
    if missing:raise SystemExit(1)
def fresh(root,k):
    folder=root/'reports'/k
    try:
        f=folder/'coverage.json'
        z=json.loads(f.read_bytes())
        units=[c for c in CHROMS if cached(root,k,c)]
        return bool(units) and z['included']==units and all((unit(root,k,c)/'done.json').stat().st_mtime_ns<=f.stat().st_mtime_ns for c in units) and any(p.is_file() and p.name!='coverage.json' for p in folder.rglob('*'))
    except (OSError,ValueError,KeyError):return False

def make_zip(root,sub):
    missing=progress(root)
    overview=[]
    bad=[]
    tmp=sub/'aggregate.partial'
    with zipfile.ZipFile(tmp,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=5) as archive:
        for k in KINDS:
            valid=fresh(root,k)
            if missing[k] or not valid:bad.append(k)
            overview.append(f'{NAMES[k]}   {23-len(missing[k])}/23   report current {valid}')
            if missing[k]:overview.append('Outstanding   '+' '.join(missing[k]))
            if valid:
                for f in sorted((root/'reports'/k).rglob('*')):
                    if f.is_file(): archive.write(f,f.relative_to(root))
            for c in CHROMS:
                if c in missing[k]:continue
                for f in sorted(unit(root,k,c).iterdir()):
                    if f.is_file() and f.suffix in ('.json','.tsv'):archive.write(f,f.relative_to(root))
        for f in BUNDLE:archive.write(sub/f,'methods/'+f)
        if (sub/'submitted.tsv').is_file():archive.write(sub/'submitted.tsv','submitted.tsv')
        issues=tail_errors(root,sub,missing)
        if issues:archive.writestr('diagnostics.txt','\n'.join(issues))
        archive.writestr('PARTIAL.txt' if bad else 'COMPLETE.txt','\n'.join(overview)+'\n')
    target=root/RESULT if not bad else sub/'Tet_Chimp_Audit_Partial.zip'
    os.replace(tmp,target)
    print('\n'.join(overview))
    print('Return',target)
    if bad:raise SystemExit(1)

def script(kind,sub,table):
    compute=kind in KINDS
    py='python3' if compute else 'python'
    mod='phasing/1.0' if compute else 'genomics-base/latest'
    check='import pysam; print(pysam.__version__)' if compute else 'import numpy, matplotlib; print(matplotlib.__version__)'
    if kind=='bundle':check='import zipfile'
    extra='command -v java && command -v bcftools && java -version && bcftools --version || exit 1' if kind=='kevin' else ''
    return batch_script(sub, table, py, mod, check, extra)

def submit(args, sub, kind, group, route, tasks, deps=()):
    return submit_qc(args, sub, kind, group, route, tasks, deps,
                     label=label, kinds=KINDS, script=script)


def tail_errors(root,sub,missing):
    errors=[]
    tab=sub/'submitted.tsv'
    if not tab.is_file():return errors
    for raw in tab.read_text().splitlines():
        name,jid,part,node,num,log=raw.split('\t')
        tasks=json.loads((sub/(name+'.json')).read_text())
        for i,(k,c) in enumerate(tasks):
            if k=='bundle' or (c and c not in missing[k]) or (not c and fresh(root,k)):continue
            f=Path(log.replace('%A',jid).replace('%j',jid).replace('%a',str(i)))
            if f.is_file():
                with f.open('rb') as handle:
                    handle.seek(max(0,f.stat().st_size-1100))
                    errors.append(str(f)+'\n'+handle.read().decode('utf8','replace').strip())
    return errors
def current(root,missing):
    p=root/RESULT
    if not p.is_file() or any(missing.values()):return False
    if not all(fresh(root,k) and p.stat().st_mtime_ns>=(root/'reports'/k/'coverage.json').stat().st_mtime_ns for k in KINDS):return False
    try:
        with zipfile.ZipFile(p) as z:return 'COMPLETE.txt' in z.namelist()
    except zipfile.BadZipFile:return False

def main():
    os.umask(0o077)
    if sys.argv[1:2]==['_task']:
        table=Path(sys.argv[2])
        sub=table.parent
        root=sub.parent.parent
        k,c=json.loads(table.read_text())[int(sys.argv[3])]
        if k=='bundle':make_zip(root,sub)
        elif c:worker(root,k,c)
        else:render(root,k,sub)
        return
    ap=argparse.ArgumentParser(prog=f"python3 {HERE}", description=__doc__)
    ap.add_argument('action',choices=['launch','status','harvest'],nargs='?',default='status')
    ap.add_argument('--stage',choices=['all',*KINDS,'report'],default='all')
    ap.add_argument('--chrom',nargs='+',choices=CHROMS)
    ap.add_argument('--out',type=Path,default=DEFAULT)
    ap.add_argument('--time',default='7-00:00:00')
    ap.add_argument('--node',choices=['char','pika'])
    ap.add_argument('--partition',choices=['foreground_b','background_pika'])
    ap.add_argument('--max-concurrent',type=int,help='Optional per-array limit, unset by default')
    for k,(_,mem) in KINDS.items():ap.add_argument('--'+k+'-mem',default=mem)
    a=ap.parse_args()
    root=a.out=a.out.resolve()
    if Path('/mnt/beegfs/home/b') not in root.parents:ap.error('Use a dedicated work folder below /mnt/beegfs/home/b')
    if a.max_concurrent is not None and a.max_concurrent<1:ap.error('Invalid concurrency')
    if a.action=='launch':
        for folder in ['work','previous','submissions','reports',*('units/'+k for k in KINDS)]:
            (root/folder).mkdir(parents=True,exist_ok=True)
        lock=(root/'submissions'/'.lock').open('a')
        fcntl.flock(lock,fcntl.LOCK_EX)
    elif not (root/'submissions').is_dir():
        print('No jobs submitted here',root);return
    missing=progress(root)
    for k in KINDS:
        print(f'{NAMES[k]}  {23-len(missing[k])}/23 autosomes',end='   ')
        print('Report '+str(root/'reports'/k) if fresh(root,k) else 'Awaiting report')
    live=active(root)
    if live:
        for line in live[:12]:print(line)
        print('Audit active. No duplicate jobs submitted.')
        return
    if current(root,missing) and a.stage!='report':
        print('Complete. Return',root/RESULT)
        if a.action=='harvest':
            f=Path.home()/RESULT
            if f.exists():print('Existing home copy untouched. Use the path above.');return
            with f.open('xb') as dst,(root/RESULT).open('rb') as src:shutil.copyfileobj(src,dst)
            print('Copied to',f)
        return
    if a.action!='launch':
        runs=sorted((root/'submissions').glob('run_*'))
        if runs:
            sub=runs[-1]
            print('Logs',sub/'logs')
            for e in tail_errors(root,sub,missing)[:4]:print(e)
            for p in sub.glob('*Partial.zip'):print('Partial results',p)
        print('No active audit jobs. Run launch to retry missing work.')
        return

    routes=routing(a)
    selected=[k for k in KINDS if a.stage in ('all','report',k)]
    sub=Path(tempfile.mkdtemp(dir=root/'submissions',prefix=datetime.datetime.now().strftime('run_%Y%m%d_%H%M%S_')))
    print('Submission',sub,flush=True)
    (sub/'tmp').mkdir()
    (sub/'logs').mkdir()
    for name,b in BUNDLE.items():(sub/name).write_bytes(b)
    failed=[]
    def put(kind,i,route,tasks,deps=()):
        try:return [submit(a,sub,kind,i,route,tasks,deps)]
        except (OSError,RuntimeError) as e:
            failed.append(kind+str(i))
            print('Submission problem',kind,i,e,flush=True)
            return []
    branches={k:[] for k in selected}
    for ix,k in enumerate(selected):
        todo=[(k,c) for c in missing[k] if a.stage!='report' and (not a.chrom or c in a.chrom)]
        for i,route in enumerate(routes):
            chunk=todo[(i+ix)%len(routes)::len(routes)]
            if chunk:branches[k]+=put(k,i,route,chunk)
    deps=[]
    for ix,k in enumerate(selected):
        if branches[k] or (len(missing[k])<23 and (a.stage=='report' or not fresh(root,k))):
            ids=put('plot_'+k,0,routes[ix%len(routes)],[(k,'')],branches[k])
            deps+=ids or branches[k]
    if a.stage in ('all','report') or all(not missing[k] or k in selected for k in KINDS):
        put('bundle',0,routes[0],[('bundle','')],deps)
    print('Logs',sub/'logs')
    print('Branch reports',root/'reports')
    print('Full results when ready',root/RESULT)
    if failed:raise SystemExit('Submission problems for '+', '.join(failed)+'. Other jobs continue. Rerun after they finish.')
if __name__=='__main__':main()
