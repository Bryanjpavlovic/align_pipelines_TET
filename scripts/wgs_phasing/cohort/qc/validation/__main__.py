"""Validate 28 production VCFs and 45 assembly comparisons. Production data are read only."""
import argparse, csv, datetime, fcntl, getpass, hashlib, io
import json, os, shutil, sys, tempfile, traceback, zipfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
if not (HERE / 'qc_runtime.py').is_file():
    sys.path.insert(1, str(HERE.parent))
    sys.path.append(str(HERE.parent.parent / 'one_rule'))
from qc_runtime import batch_script, command, routing, source_files, submit_qc

from holdout import EXPECTED_EDGES, is_reserved

DEFAULT=Path('/mnt/beegfs/home/b/WGS_Phasing_Finalization/production_validation_20261216')
REL='dec16-v2'
RESULT='Tet_Phasing_Validation_Results.zip'
def donors():
    raw=(HERE/'donors.tsv').read_bytes()
    return list(csv.DictReader(io.StringIO(raw.decode()),delimiter='\t'))
ROWS=donors()
BYID={r['donor']:r for r in ROWS}
assert len(BYID)==28 and sum(map(len,EXPECTED_EDGES.values()))==45


def stamps(job):
    kind,d,c=job
    v=Path(BYID[d]['final_nuclear_vcf'])
    if kind=='compare':
        import compare
        paths=[v]+[Path(x) for x in compare.paths(d,c).values() if x is not None]
    else: paths=[v,Path(str(v)+'.csi'),v.with_name('receipt.json'),v.with_name('summary.json')]
    out={}
    for p in dict.fromkeys(paths):
        s=p.stat()
        if not s.st_size: raise ValueError(f'Empty required input {p}')
        out[str(p)]=[s.st_size,s.st_mtime_ns]
    if kind=='compare' and is_reserved(d,c):
        from holdout import historical_path
        try:
            opt=historical_path(d,c)
            if opt:
                st=opt.stat()
                out['optional_archive']=[str(opt),st.st_size,st.st_mtime_ns]
        except OSError:
            out['optional_archive']='unreadable'
    return out

def jobs():
    cmp=[('compare',d,c) for d,ct in EXPECTED_EDGES.items() for c in ct]
    qc=[('continuity',r['donor'],'') for r in ROWS]
    return sorted(cmp,key=lambda x:-EXPECTED_EDGES[x[1]][x[2]])+sorted(qc,key=lambda x:-int(BYID[x[1]]['vcf_records']))
ALL=jobs()
def unit(j):return '_'.join(filter(bool,j))
def target(root,j):return root/'metrics'/(unit(j)+'.json')

def expected_sources(row):
    counts={k[:-6].upper():int(v) for k,v in row.items() if k.endswith('_sites') and k!='phased_sites'}
    counts.update(INELIGIBLE=int(row['vcf_records'])-int(row['phase_eligible_records']),
                  UNPHASED=int(row['eligible_unphased']))
    return {k:v for k,v in counts.items() if v}

def seal(z):
    return hashlib.sha256(json.dumps({k:v for k,v in z.items() if k!='_sha256'},sort_keys=True,allow_nan=False,separators=(',',':')).encode()).hexdigest()

def check(j,z):
    kind,d,c=j
    if z['donor']!=d: raise ValueError('Wrong donor')
    if kind=='continuity':
        if not z['verified'] or z['vcf']!=BYID[d]['final_nuclear_vcf'] or list(z['contigs'])!=BYID[d]['contigs'].split(','):
            raise ValueError('Final product mismatch')
        for k,f in [('eligible','phase_eligible_records'),('phased','phased_sites'),('blocks','phase_blocks'),('records','vcf_records')]:
            if z['total'][k]!=int(BYID[d][f]): raise ValueError(f'{d} count mismatch for {k}')
        if z['native_receipt_verified'] is not True or z['version']!='production_20261203_57686cba8e':
            raise ValueError('Wrong production version or unchecked native receipt')
        if {k:v for k,v in z['total']['sources'].items() if v}!=expected_sources(BYID[d]):
            raise ValueError('Phase sources differ from December production')
        for a in [z['total'],*z['contigs'].values()]:
            for key in ('records','eligible','phased','blocks','span_n50_bp','span_median_bp','largest_span_bp','sources'):
                if key not in a: raise ValueError('Missing field '+key)
            if any(k not in a['snv_qc'] for k in ('median_alt_fraction','median_dp','median_gq')):
                raise ValueError('Missing SNV metrics')
            low=1
            limits=(100,500,1000,5000,10000,50000,100000,500000,1000000,5000000)
            if len(a['distance'])!=len(limits): raise ValueError('Missing distance bands')
            for band,high in zip(a['distance'],limits):
                if (band['lo_bp']!=low or band['hi_bp']!=high or not 0<=band['same_ps']<=band['pairs']
                    or band['fraction']!=(band['same_ps']/band['pairs'] if band['pairs'] else None)):
                    raise ValueError('Invalid distance band')
                low=high+1
    else:
        import compare
        p=z['phase']
        keys=compare.template(['final','control','reads']+(['core'] if d=='C8861' else []))
        for k in ('phase','all_phase'):
            if not keys.keys()<=z[k].keys(): raise ValueError('Missing comparison fields')
        for group,bins in compare.PAIR_STRATA.items():
            if set(z[group])!=set(bins) or sum(v['fixed'] for v in z[group].values())!=p['fixed']:
                raise ValueError('Incomplete pair stratification '+group)
        for prefix in ('','control_'):
            g=z[prefix+'genotype']
            if not 0<=g['discordant']<=g['assessed']: raise ValueError('Incorrect genotype count')
            for group,bins in compare.STRATA.items():
                if set(z[prefix+'genotype_strata'][group])!=set(bins):raise ValueError('Missing genotype bins')
        if z['chrom']!=c or z['split']!=('reserved' if is_reserved(d,c) else 'development') or p['fixed']!=EXPECTED_EDGES[d][c]:
            raise ValueError(f'Incorrect assessment set for {d} {c}')
        if not (0<=p['discordant']<=p['supported']<=p['fixed'] and 0<=p['shared']<=min(p['supported'],p['control_supported']) and 0<=p['control_discordant']<=p['control_supported']<=p['fixed']):
            raise ValueError('Inconsistent pair counts')

def load(root,j):
    f=target(root,j)
    if not f.is_file(): return None
    try:
        z=json.loads(f.read_text())
        if z.get('_sha256')!=seal(z): raise ValueError('Result checksum mismatch')
        check(j,z)
        if z.get('_release')!=REL or z.get('_inputs')!=stamps(j): return None
        return z
    except (OSError,ValueError,TypeError,KeyError,AttributeError,IndexError) as e:
        print('Outdated or unusable',f.name,str(e)[:240])
        return None

def worker(root,j):
    kind,d,c=j
    print('Start',unit(j),flush=True)
    if load(root,j) is not None: print('Reused',unit(j));return
    before=stamps(j)
    with tempfile.TemporaryDirectory(dir=root/'work',prefix=unit(j)+'_') as td:
        out=Path(td)
        if kind=='compare':
            import compare
            z=compare.run(d,c,out)
        else:
            import continuity
            z=continuity.run(d,Path(BYID[d]['final_nuclear_vcf']),out)
        check(j,z)
        if stamps(j)!=before: raise ValueError('Input metadata changed during validation')
        z.update(_release=REL,_inputs=before)
        z['_sha256']=seal(z)
        tmp=out/'result.json'
        tmp.write_text(json.dumps(z,allow_nan=False)+'\n')
        os.replace(tmp,target(root,j))
    print('Complete',unit(j),flush=True)

def label(root):
    return 'tetval_'+hashlib.blake2s(str(root).encode(),digest_size=4).hexdigest()+'_'

def active(root):
    rows=command(['squeue','-h','-u',getpass.getuser(),'-o','%i|%j|%T|%P|%R']).splitlines()
    return [r for r in rows if len(r.split('|'))>1 and r.split('|')[1].startswith(label(root))]


def script(kind,sub,table):
    py='python3' if kind=='compare' else 'python'
    mod='phasing/1.0' if kind=='compare' else 'genomics-base/latest'
    check={'compare':'import pysam; print(pysam.__version__)',
             'continuity':'import numpy; print(numpy.__version__)',
             'report':'import matplotlib, numpy; print(matplotlib.__version__)'}[kind]
    return batch_script(sub, table, py, mod, check)

def stage_code(sub):
    for filename, content in source_files(HERE, '__main__.py cmp_alleles.py compare.py continuity.py holdout.py results.py donors.tsv').items():
        (sub / filename).write_bytes(content)


def submit(args, sub, kind, group, route, tasks, deps=()):
    kinds = {k: (1, args.mem) for k in ('compare', 'continuity')}
    return submit_qc(args, sub, kind, group, route, tasks, deps,
                     label=label, kinds=kinds, script=script)

def coverage(root):
    found={j:load(root,j) for j in ALL}
    missing=[j for j in ALL if found[j] is None]
    return found,missing

def show(found):
    for d,ct in EXPECTED_EDGES.items():
        print(f'{d} assembly comparison  {sum(found["compare",d,c] is not None for c in ct)}/{len(ct)} autosomes')
    print('Verified donor VCFs  %d/28'%sum(found['continuity',d,''] is not None for d in BYID))

def current(root,missing):
    f=root/RESULT
    if missing or not f.is_file() or f.stat().st_mtime_ns < max(target(root,j).stat().st_mtime_ns for j in ALL): return False
    try:
        with zipfile.ZipFile(f) as z:
            return ('COMPLETE.txt' in z.namelist() and any(x.endswith('.pdf') and z.getinfo(x).file_size>1000 for x in z.namelist()))
    except (OSError,zipfile.BadZipFile): return False

def problems(sub,missing):
    tab=sub/'submitted.tsv'
    lines=[]
    if not tab.is_file(): return lines
    for x in tab.read_text().splitlines():
        name,jid,part,node,n,log=x.split('\t')
        if name.startswith('report'): continue
        for i,task in enumerate(json.loads((sub/(name+'.json')).read_text())):
            if tuple(task) not in missing:continue
            f=Path(log.replace('%A',jid).replace('%a',str(i)))
            lines.append(unit(task)+'  '+str(f))
            if f.is_file():
                with f.open('rb') as fh:
                    fh.seek(max(0,f.stat().st_size-1800))
                    lines.append(fh.read().decode('utf8','replace').strip())
    return lines


def report(sub,root):
    found,missing=coverage(root)
    show(found)
    with tempfile.TemporaryDirectory(dir=root/'work',prefix='render_') as td:
        out=Path(td)
        vals=[(j,v) for j,v in found.items() if v is not None]
        (out/'metrics').mkdir()
        for j,v in vals: shutil.copyfile(target(root,j),out/'metrics'/target(root,j).name)
        (out/'methods').mkdir()
        for code in sub.glob('*.py'):shutil.copyfile(code,out/'methods'/code.name)
        shutil.copyfile(sub/'donors.tsv',out/'methods'/'donors.tsv')
        (out/'scope.txt').write_text(f'{len(vals)}/73 validated units.\nMissing\n'+'\n'.join(map(unit,missing))+'\n')
        err=''
        try:
            if vals:
                import results
                dest=out/'figures_and_tables'
                dest.mkdir()
                results.run([v for j,v in vals if j[0]=='compare'],[v for j,v in vals if j[0]=='continuity'],ROWS,dest)
                if not any(p.stat().st_size>1000 for p in dest.rglob('*.pdf')): raise ValueError('No rendered PDF')
        except Exception:
            err=traceback.format_exc()
            print(err,flush=True)
        if missing or err:
            (out/'INCOMPLETE.txt').write_text('Incomplete validation. See scope.txt.\n'+err+'\n'+'\n'.join(problems(sub,missing)))
            f=sub/'Tet_Phasing_Validation_Partial.zip'
        else:
            (out/'COMPLETE.txt').write_text('All 45 autosome comparisons and 28 VCF audits finished. Read the PDF before interpreting results.\n')
            f=root/RESULT
        with zipfile.ZipFile(sub/'results.tmp','w',compression=zipfile.ZIP_DEFLATED,compresslevel=5) as z:
            for p in sorted(out.rglob('*')):
                if p.is_file():z.write(p,p.relative_to(out))
        os.replace(sub/'results.tmp',f)
    print('Return file',f)
    if missing or err:raise SystemExit(1)

def main():
    os.umask(0o077)
    if sys.argv[1:2]==['_task']:
        p=Path(sys.argv[2]);sub=p.parent
        root=sub.parent.parent
        if p.name.startswith('report'):report(sub,root)
        else:worker(root,tuple(json.loads(p.read_text())[int(sys.argv[3])]))
        return
    parser=argparse.ArgumentParser(prog=f"python3 {HERE}", description=__doc__)
    parser.add_argument('action',nargs='?',choices=['launch','status','harvest'],default='status')
    parser.add_argument('--stage',choices=['all','compare','continuity','report'],default='all')
    parser.add_argument('--donors',nargs='+',choices=list(BYID))
    parser.add_argument('--out',type=Path,default=DEFAULT)
    parser.add_argument('--mem',default='8G')
    parser.add_argument('--time',default='7-00:00:00')
    parser.add_argument('--node',choices=['char','pika'])
    parser.add_argument('--partition',choices=['background_pika','foreground_b'])
    parser.add_argument('--max-concurrent',type=int,help='Optional per-array limit. Default is unrestricted')
    a=parser.parse_args()
    if a.max_concurrent is not None and a.max_concurrent<1:parser.error('Use a positive limit')
    root=a.out=a.out.resolve()
    if Path('/mnt/beegfs') not in root.parents or Path('/mnt/beegfs/genomes_annotations') in [root,*root.parents]: parser.error('Use a dedicated BeeGFS work folder outside genomes_annotations')
    if a.action!='launch' and not (root/'submissions').is_dir():print('No validation submitted here',root);return
    if a.action=='launch':
        for name in ('submissions','metrics','work'): (root/name).mkdir(parents=True,exist_ok=True)
        lock=open(root/'submissions'/'.launch.lock','a')
        fcntl.flock(lock,fcntl.LOCK_EX)
    live=active(root)
    found,missing=coverage(root)
    show(found)
    done=current(root,missing)
    if live:
        print('Active validation jobs',len(live))
        for row in live[:8]:print(row)
        print('No duplicate jobs submitted.')
        return
    if a.action!='launch':
        if done:
            print('Complete. Return',root/RESULT)
            if a.action=='harvest':
                dest=Path.home()/RESULT
                if dest.exists():raise FileExistsError(f'{dest} exists. Original remains in {root}')
                with (root/RESULT).open('rb') as src,dest.open('xb') as o:shutil.copyfileobj(src,o)
                print('Copied to',dest)
            return
        runs=sorted(x for x in (root/'submissions').glob('run_*') if x.is_dir())
        if runs:
            sub=runs[-1]
            print('Last logs',sub/'logs')
            for m in problems(sub,missing)[:6]:print(m[-450:])
            if (sub/'Tet_Phasing_Validation_Partial.zip').exists():print('Diagnostic ZIP',sub/'Tet_Phasing_Validation_Partial.zip')
            for log in (sub/'logs').glob('report*.log'):
                with log.open('rb') as f:
                    f.seek(max(0,log.stat().st_size-600))
                    print(f.read().decode(errors='replace'))
        print('No active jobs. Rerun launch to complete any missing units or render the report.')
        return
    if done and a.stage!='report':print('Already complete. Return',root/RESULT);return
    todo=[j for j in missing if a.stage in ('all',j[0]) and (not a.donors or j[1] in a.donors)]
    bundle=a.stage=='report' or (a.stage=='all' and not a.donors) or (todo and len(todo)==len(missing))
    if not todo and not bundle:print('Selected work already complete or empty');return
    routes=routing(a)
    sub=Path(tempfile.mkdtemp(dir=root/'submissions',prefix=datetime.datetime.now().strftime('run_%Y%m%d_%H%M%S_')))
    print('Submission',sub,flush=True)
    (sub/'tmp').mkdir()
    (sub/'logs').mkdir()
    stage_code(sub)
    ids=[]
    for kind in ['compare','continuity']:
        tasks=[j for j in todo if j[0]==kind]
        for i,route in enumerate(routes):
            chunk=tasks[i::len(routes)]
            if chunk:ids.append(submit(a,sub,kind,i,route,chunk))
    if bundle:submit(a,sub,'report',0,routes[0],[['report']],ids)
    print('Logs',sub/'logs')
    print('Results when all units pass',root/RESULT)
if __name__=='__main__':main()
