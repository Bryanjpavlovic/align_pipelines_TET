"""C40670 depth and phased fragment diagnostics. Production files are read-only."""
import argparse, csv, datetime, fcntl, getpass, hashlib
import json, os, shutil, sys, tempfile, zipfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
if not (HERE / 'qc_runtime.py').is_file():
    sys.path.insert(1, str(HERE.parent))
from qc_runtime import batch_script, command, routing, source_files, submit_qc, stamp

from collections import Counter
from design import BASE, VERSION, REFERENCE, DONORS, TARGET, PAIRS, W

DEFAULT=Path('/mnt/beegfs/home/b/WGS_Phasing_Finalization/c40670_depth_20261216')
RESULT='Tet_C40670_Depth_Results.zip'
KINDS={'scan':(2,'4G')}

def label(root):
    return 'c40670_'+hashlib.blake2s(str(root).encode(),digest_size=4).hexdigest()+'_'

def active(root):
    rows=command(['squeue','-r','-h','-t','all','-u',getpass.getuser(),'-o','%i|%j|%T|%P|%R|%Z']).splitlines()
    terminal = {'COMPLETED','FAILED','CANCELLED','TIMEOUT','OUT_OF_MEMORY',
                'PREEMPTED','BOOT_FAIL','DEADLINE','NODE_FAIL'}
    return [r for r in rows if len(r.split('|'))>2 and r.split('|')[1].startswith(label(root))
            and r.split('|')[2] not in terminal]


BUNDLE=source_files(HERE, '__main__.py alleles.py design.py fragments.py plots.py report.py')
def script(kind,sub,table):
    py='python3'
    mod='phasing/1.0'
    check='import pysam; print(pysam.__version__)'
    if kind=='bundle':check='import zipfile, statistics'
    return batch_script(sub, table, py, mod, check)

def submit(args, sub, kind, group, route, tasks, deps=()):
    return submit_qc(args, sub, kind, group, route, tasks, deps,
                     label=label, kinds=KINDS, script=script)


SCHEMA='c40670-1'
FILES=('fragments.tsv','alleles.tsv','phase_sets.tsv')
# Measured autosomal depth used only to balance scheduled work.
WEIGHT={'C3624':34.55,'C3651':60.80,'C40670':30.49,'C4955':57.42,'C8919':37.68}


def layout():
    by_chrom={TARGET:[]}
    for x,c,y,ratio,tight in PAIRS:
        by_chrom[TARGET].append(x)
        by_chrom.setdefault(c,[]).append(y)
    units={}
    for donor in DONORS:
        for c,loci in sorted(by_chrom.items()):
            loci=sorted(loci)
            if len(set(loci))!=len(loci):
                raise ValueError('Repeated window on '+c)
            chunks=(len(loci)+59)//60
            for j in range(chunks):
                start=j*len(loci)//chunks
                end=(j+1)*len(loci)//chunks
                units[f'{donor}__{c}__{j:02}']=(donor,c,loci[start:end])
    return units


TASKS=layout()


def inputs(base,d):
    jobs=base/'production/Session02_chimp/jobs'
    agg=jobs/('aggregate_'+d)/'outputs'
    bam=agg/'products'/d/VERSION/'donor.bam'
    vcf=jobs/('phase_final_'+d)/'outputs/products/nuclear/candidate.vcf.gz'
    ref=base/'resources/references/chimp/reference.fa'
    return dict(bam=bam,bai=Path(str(bam)+'.bai'),vcf=vcf,csi=Path(str(vcf)+'.csi'),
                fasta=ref,fai=Path(str(ref)+'.fai'))


def validate_source(d,paths):
    # Check the production receipt if present. Staging copies can lack it.
    agg=paths['bam'].parents[3]/'artifact.json'
    if not agg.is_file():
        print('No aggregate receipt. Checking BAM, FASTA and VCF directly.',d)
        return
    a=json.loads(agg.read_bytes())
    if a.get('sample')!=d or a.get('operation')!='aggregate' or a.get('status')!='complete':
        raise ValueError(f'{d} mismatched aggregate receipt {agg}')
    sizes={f['path']:f['bytes'] for f in a['files']}
    for name,k in (('bam','bam'),('bai','bam_index')):
        p=paths[name]
        if sizes.get(a['outputs'][k])!=p.stat().st_size:
            raise ValueError(f'{d} unexpected input size for {p}, check {agg}')
    if a.get('reference_manifest_sha256')!=REFERENCE:
        print('Reference receipt differs from earlier audit. Checking REF directly.',flush=True)


def valid(root,u,stamps):
    folder=root/'units'/u
    try:
        m=json.loads((folder/'done.json').read_bytes())
        return (m['schema']==SCHEMA and m['unit']==u and m['inputs']==stamps[TASKS[u][0]]
                and m['design']==list(TASKS[u]) and all(
                    0<(folder/f).stat().st_size==m['outputs'][f] for f in FILES))
    except (KeyError,ValueError,TypeError,OSError):
        return False


def readrows(path):
    with path.open(newline='') as f:
        yield from csv.DictReader(f,delimiter='\t')


def worker(root,sub,base,u,expected):
    import pysam, fragments, alleles
    donor,chrom,windows=TASKS[u]
    paths=inputs(base,donor)
    print('Starting',u,len(windows),'windows',flush=True)
    with (root/'work'/(u+'.lock')).open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        before=stamp(paths)
        if before!=expected[donor]:
            raise ValueError('Input changed after submission for '+u)
        if valid(root,u,expected):
            print('Reusing',u)
            return
        validate_source(donor,paths)
        with tempfile.TemporaryDirectory(prefix=u+'.',dir=root/'work') as tmp:
            work=Path(tmp)
            pub=work/'results'
            pub.mkdir()
            for module,file,key in ((fragments,'fragments.tsv','start'),(alleles,'alleles.tsv','start0')):
                module.run(donor,chrom,windows,paths['bam'],paths['vcf'],paths['fasta'],pub)
                obs=[(r['donor'],r['chrom'],int(r[key])) for r in readrows(pub/file)]
                if obs!=[(donor,chrom,x) for x in windows]:
                    raise ValueError('Window identity mismatch in '+file)
                print('Collected',file,flush=True)
            if before!=stamp(paths):raise ValueError('Input changed while scanning '+u)
            m=dict(unit=u,schema=SCHEMA,design=TASKS[u],inputs=before,
                   outputs={f:(pub/f).stat().st_size for f in FILES},
                   sub=str(sub),pysam=pysam.__version__,node=os.uname().nodename,
                   job=os.getenv('SLURM_JOB_ID'),array=os.getenv('SLURM_ARRAY_JOB_ID'),
                   index=os.getenv('SLURM_ARRAY_TASK_ID'))
            (pub/'done.json').write_text(json.dumps(m)+'\n')
            folder=root/'units'/u
            if folder.exists():os.rename(folder,root/'previous'/work.name)
            os.rename(pub,folder)
    print('Complete',u,flush=True)


def versions(root):
    return {u:(root/'units'/u/'done.json').stat().st_mtime_ns for u in TASKS}


def pack(root,sub,base,expected):
    import report
    todo=[u for u in TASKS if not valid(root,u,expected)]
    if todo:
        (sub/'missing.txt').write_text('\n'.join(todo)+'\n')
        raise ValueError(f'{len(todo)} unfinished. See {sub}/missing.txt and {sub}/logs. Use launch to resume.')
    receipts=versions(root)
    dirs=[root/'units'/u for u in TASKS]
    out=sub/'reports'
    out.mkdir(exist_ok=True)
    report.build(dirs,out)
    temp=sub/'return.partial'
    with zipfile.ZipFile(temp,'w',compression=zipfile.ZIP_DEFLATED) as z:
        for f in sorted(out.iterdir()):
            if f.is_file():z.write(f,'reports/'+f.name)
        for u in TASKS:z.write(root/'units'/u/'done.json','receipts/'+u+'.json')
        for name,contents in BUNDLE.items():z.writestr('methods/'+name,contents)
        z.writestr('complete.json',json.dumps(dict(schema=SCHEMA,versions=receipts,base=str(base))))
    if receipts!=versions(root) or expected!={d:stamp(inputs(base,d)) for d in DONORS}:
        raise ValueError('Inputs or work changed before publication')
    with zipfile.ZipFile(temp) as z:
        if z.testzip() is not None:raise ValueError('Output archive failed CRC')
    os.replace(temp,root/RESULT)
    print((out/'SUMMARY.txt').read_text())
    print('Results',root/RESULT)


def result(root,base,take):
    src=root/RESULT
    if not src.is_file():return False
    try:
        with zipfile.ZipFile(src) as z:
            m=json.loads(z.read('complete.json'))
            if m!={'schema':SCHEMA,'base':str(base),'versions':versions(root)}:return False
            if take and z.testzip() is not None:return False
            summary=z.read('reports/SUMMARY.txt').decode()
    except (KeyError,OSError,ValueError,zipfile.BadZipFile):return False
    print(summary)
    print('Complete',src)
    if take:
        dest=Path.home()/RESULT
        if dest.exists() or dest.is_symlink():
            import filecmp
            if not dest.is_symlink() and dest.is_file() and filecmp.cmp(src,dest,shallow=False):
                print('Return',dest)
                return True
            dest=dest.with_name(dest.stem+'_'+str(src.stat().st_mtime_ns)+'.zip')
        if dest.exists() or dest.is_symlink():
            if not dest.is_symlink() and dest.is_file() and filecmp.cmp(src,dest,shallow=False):
                print('Return',dest)
                return True
            dest=dest.with_name(dest.stem+'_'+datetime.datetime.now().strftime('%H%M%S%f')+'.zip')
        with src.open('rb') as a,dest.open('xb') as b:shutil.copyfileobj(a,b)
        print('Return',dest)
    return True


def launch(a,todo,stamps):
    root=a.out
    routes=routing(a)
    sub=Path(tempfile.mkdtemp(dir=root/'submissions',
             prefix=datetime.datetime.now().strftime('run_%Y%m%d_%H%M%S_')))
    print('Logs',sub/'logs')
    for d in ('logs','tmp'):(sub/d).mkdir()
    for name,content in BUNDLE.items():(sub/name).write_bytes(content)
    (sub/'settings.json').write_text(json.dumps(dict(base=str(a.base),inputs=stamps)))
    arrays=[[] for r in routes]
    burden=[0.0 for r in routes]
    def cost(u):
        d,c,loci=TASKS[u]
        return WEIGHT[d]*len(loci)*(1.2 if d==DONORS[0] and c==TARGET else 1.0)
    for u in sorted(todo,key=cost,reverse=True):
        j=burden.index(min(burden))
        arrays[j].append(u)
        burden[j]+=cost(u)
    deps=[]
    for i,group in enumerate(arrays):
        if group:deps.append(submit(a,sub,'scan',i,routes[i],group))
    if a.stage!='scan':
        report_route=next((r for r in routes if r[1]=='char'),routes[0])
        submit(a,sub,'bundle',0,report_route,['bundle'],deps)
        print('Results when complete',root/RESULT)


def main():
    os.umask(0o077)
    if len(sys.argv)>1 and sys.argv[1]=='_task':
        table=Path(sys.argv[2]).resolve()
        sub=table.parent
        root=sub.parent.parent
        if sub!=HERE or sub.parent.name!='submissions':
            raise ValueError('Wrong working folder')
        settings=json.loads((sub/'settings.json').read_bytes())
        base=Path(settings['base'])
        key=json.loads(table.read_bytes())[int(sys.argv[3])]
        if key=='bundle':
            pack(root,sub,base,settings['inputs'])
        else:
            worker(root,sub,base,key,settings['inputs'])
        return
    ap=argparse.ArgumentParser(prog=f"python3 {HERE}", description=__doc__)
    ap.add_argument('action',choices=['launch','status','harvest'],nargs='?',default='status')
    ap.add_argument('--out',type=Path,default=DEFAULT)
    ap.add_argument('--base',type=Path,default=BASE,help='Shared root with production and resources')
    ap.add_argument('--stage',choices=['all','scan','report'],default='all')
    ap.add_argument('--time',default='7-00:00:00')
    ap.add_argument('--node',choices=['pika','char'])
    ap.add_argument('--partition',choices=['foreground_b','background_pika'])
    ap.add_argument('--max-concurrent',type=int,help='Optional cap per array')
    ap.add_argument('--scan-mem',default='4G')
    ap.add_argument('--bundle-mem',default='6G')
    a=ap.parse_args()
    root=a.out=a.out.resolve()
    a.base=a.base.resolve()
    if Path('/mnt/beegfs/home/b') not in root.parents or Path('/mnt/beegfs') not in a.base.parents:
        ap.error('Use shared inputs under BeeGFS and a separate work folder below /mnt/beegfs/home/b')
    if root in (a.base,*a.base.parents) or a.base in root.parents:
        ap.error('Keep input and output trees separate')
    if a.max_concurrent is not None and a.max_concurrent<1:ap.error('Choose a positive array cap')
    if a.action!='launch' and a.stage!='all':ap.error('--stage applies to launch only')
    print('C40670 study',root)
    if a.action=='launch':
        if root.exists() and any(root.iterdir()) and not (root/'submissions'/'.c40670.lock').exists():
            ap.error('Choose an empty, dedicated output directory')
        for d in ('submissions','work','previous','units'):(root/d).mkdir(parents=True,exist_ok=True)
        lock=(root/'submissions'/'.c40670.lock').open('a')
        fcntl.flock(lock,fcntl.LOCK_EX)
    elif not (root/'submissions').is_dir():
        if a.action=='harvest':raise SystemExit('No C40670 study to harvest')
        print('No submissions here yet')
        return
    live=active(root)
    stamps={d:stamp(inputs(a.base,d)) for d in DONORS}
    todo=[u for u in TASKS if not valid(root,u,stamps)]
    print(f'Complete scans {len(TASKS)-len(todo)}/{len(TASKS)}')
    if live:
        print('Active Slurm jobs',dict(Counter(row.split('|')[2] for row in live)))
        for r in live[:8]:print(r)
        if a.action=='harvest':raise SystemExit('Still active. No results copied.')
        print('No duplicate jobs submitted.')
        return
    if not todo and a.stage!='report' and result(root,a.base,a.action=='harvest'):return
    if a.action!='launch':
        subs=sorted((root/'submissions').glob('run_*'),key=lambda p:p.stat().st_mtime_ns)
        if subs:print('Latest logs',subs[-1]/'logs')
        if todo:print('Missing',*todo[:6])
        print('Incomplete. Use launch again to resume.')
        if a.action=='harvest':raise SystemExit('No verified result to copy')
        return
    if a.stage=='report' and todo:ap.error('Use launch to complete the missing scans first')
    if a.stage=='scan' and not todo:
        print('All scans complete')
        return
    print('Stage',a.stage,'using',a.base)
    print('Donors',*DONORS,'| paired windows',len(PAIRS))
    print('Scan 2 CPUs',a.scan_mem,'| report 1 CPU',a.bundle_mem,
          '| time',a.time,'| per-array cap',a.max_concurrent or 'none')
    launch(a,todo,stamps)


if __name__=='__main__':
    try:main()
    except (RuntimeError,ValueError,OSError) as e:
        if len(sys.argv)>1 and sys.argv[1]=='_task':raise
        raise SystemExit('STOP '+str(e))

