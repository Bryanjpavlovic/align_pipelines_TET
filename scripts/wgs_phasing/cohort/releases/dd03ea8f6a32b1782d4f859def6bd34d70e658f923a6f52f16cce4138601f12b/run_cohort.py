#!/usr/bin/env python3
"""Launch/resume the frozen donor cohort using bounded, independent Slurm jobs."""
import argparse
from collections import Counter
import fcntl
import hashlib
import json
import os
from pathlib import Path
import re
import shlex
import shutil
import subprocess
import sys
import time
import zipfile

RELEASE=Path(__file__).resolve().parent
DEFAULT_ROOT='/mnt/beegfs/genomes_annotations/Tet_panel_Phasing/Production_20261203'
RESOURCES={'reference':(8,48),'map':(16,64),'aggregate':(16,160),'call':(16,96),
           'population':(8,32),'reads':(8,32),'aux':(8,48),'compose':(4,32),'small':(2,16),'qc':(8,32)}
CAPS={'reference':2,'map':4,'aggregate':2,'call':4,'population':4,'reads':4,'aux':3,'compose':6,'small':4,'qc':2}
TERMINAL={'complete','held','failed','blocked'}
def load(p): return json.loads(Path(p).read_text())
def save(p,obj):
    p=Path(p);p.parent.mkdir(parents=True,exist_ok=True);t=p.with_name(p.name+'.partial')
    t.write_text(json.dumps(obj,indent=2,sort_keys=True)+'\n');t.replace(p)
def digest(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def ident(s):return re.sub('[^A-Za-z0-9_.-]','_',s)
def package_digest():
    h=hashlib.sha256()
    for p in sorted(RELEASE.rglob('*')):
        if p.is_file() and '__pycache__' not in p.parts and (p.is_relative_to(RELEASE/'code') or p.is_relative_to(RELEASE/'inputs') or p.name in ('README.md','run_cohort.py')):
            h.update(str(p.relative_to(RELEASE)).encode());h.update(bytes.fromhex(digest(p)))
    return h.hexdigest()

class Plan:
    def __init__(self,root,manifest):
        self.root=Path(root).resolve();self.manifest=manifest;self.tasks={}
        self.version='production_20261203_'+hashlib.sha256(json.dumps(manifest,sort_keys=True).encode()).hexdigest()[:10]
    def out(self,k):return self.root/'jobs'/k/'outputs'
    def artifact(self,k):return str(self.out(k)/'artifact.json')
    def add(self,k,engine,request,deps=(),resource='small',optional_deps=(),command=None):
        if k in self.tasks: raise ValueError('Duplicate task '+k)
        self.tasks[k]=dict(id=k,state='pending',engine=engine,request=request,deps=list(dict.fromkeys(deps)),
            optional_deps=list(dict.fromkeys(optional_deps)),resource=resource,artifact=self.artifact(k),job_id=None,command=command)
        return k
    def build(self):
        m=self.manifest; profiles=load(RELEASE/'code/wgs_phasing/cohort_reference_config.json')
        refs={k:dict(v) for k,v in m['cohort_references'].items() if k in ('human','chimp','orangutan')}
        profiles['orangutan']={k:refs['orangutan'][k] for k in ('autosomes','x_contig','y_contig')}
        bc=load(RELEASE/'inputs/bonobo_reference_config.json');profiles['bonobo']=bc
        bonout=self.root/'references'/'bonobo'
        refs['bonobo']={'fasta':str(bonout/'reference.fa'),'manifest':str(bonout/'reference_manifest.json')}
        self.add('prepare_bonobo','bonobo',{},resource='reference',command=[sys.executable,str(RELEASE/'code/production_bonobo_reference.py'),
            '--config',str(RELEASE/'inputs/bonobo_reference_config.json'),'--output-dir',str(bonout)])
        # Bonobo preparation publishes in the reference directory.
        self.tasks['prepare_bonobo']['artifact']=str(bonout/'artifact.json')
        refjobs={}
        for species,ref in refs.items():
            req={'operation':'reference','species':species,'reference':ref['fasta'],'reference_manifest':ref['manifest'],
                 'expected':{k:profiles[species][k] for k in ('autosomes','x_contig','y_contig')}}
            if species=='orangutan':
                req['source_manifest']=ref['manifest'];ref['manifest']=str(self.root/'references/orangutan/reference_manifest.json')
                req['reference_manifest']=ref['manifest']
            refjobs[species]=self.add('reference_'+species,'mapping',req,['prepare_bonobo'] if species=='bonobo' else [],'reference')
        owners={};calls={};allcalls={};reads={};allreads={};aggregates={};populations={};contigs={}
        for sid,s in m['samples'].items():
            species='bonobo' if s['species'] in ('bonobo','chinobo') else s['species']
            ref=refs[species];pr=profiles[species]
            owner=dict(sample=sid,version=self.version,species=species,biological_species=s['species'],sex=s['sex'],
                       reference=ref['fasta'],reference_manifest=ref['manifest'])
            owners[sid]=owner;chroms=list(pr['autosomes'])+[pr['x_contig']]+([pr['y_contig']] if s['sex']=='male' else [])
            contigs[sid]=chroms;units=[];mapdeps=[refjobs[species]]
            for lib in s.get('project_libraries',[]):
                reuse=lib.get('reuse_bam')
                if reuse:
                    units.append(dict(unit='project_'+lib['wgs_id'],bam=reuse['bam'],library_id=lib['library_id'],
                        read_set_ids=[x['r1'] for x in lib['lanes']],identity_evidence='Accepted project workbook and proven native BAM receipt',
                        physical_library_evidence=lib['library_identity_evidence'],coverage_stratum='project_wgs',
                        previous_duplicate_removal=reuse['previous_duplicate_removal']))
                else:
                    for lane in lib['lanes']:
                        k=self.add('map_'+sid+'_'+ident(lane['id']),'mapping',{**owner,'operation':'map','unit':lane['id'],
                            'r1':lane['r1'],'r2':lane['r2'],'read_group_id':sid+'.'+lane['id'],'library_id':lib['library_id'],
                            'reference_artifact':self.artifact(refjobs[species])},[refjobs[species]],'map')
                        mapdeps.append(k);units.append(dict(unit=lane['id'],map_artifact=self.artifact(k),library_id=lib['library_id'],
                            read_set_ids=[lane['r1']],identity_evidence='Canonical donor mapping from accepted project workbook',
                            physical_library_evidence=lib['library_identity_evidence'],coverage_stratum='project_wgs',previous_duplicate_removal='retained'))
            for row in s.get('mapped_wgs',[]):
                if row['inclusion_status']!='include':continue
                units.append(dict(unit=row['unit'],bam=row['bam'],library_id=row['library_id'],read_set_ids=[row['unit']],
                    identity_evidence=row.get('source_identity_qualification','accepted_source_crosswalk'),
                    physical_library_evidence=row['library_identity_evidence'],coverage_stratum=row['coverage_stratum'],
                    previous_duplicate_removal='retained'))
            prep=self.add('batch_'+sid,'mapping',{**owner,'operation':'prepare_batch','assay':'WGS' if s['role']=='target' else 'FamilyWGS',
                'aliases':s['aliases'],'units':units},mapdeps)
            agg=self.add('aggregate_'+sid,'native',{**owner,'operation':'aggregate','batch_artifact':self.artifact(prep)},[prep],'aggregate');aggregates[sid]=agg
            self.add('coverage_'+sid,'mapping',{**owner,'operation':'coverage','aggregate_artifact':self.artifact(agg)},[agg],'qc')
            calls[sid]={}
            for c in chroms:
                k=self.add('call_'+sid+'_'+c,'native',{**owner,'operation':'call','contig':c,'aggregate_artifact':self.artifact(agg)},[agg],'call')
                calls[sid][c]=k
            ac=self.add('calls_'+sid,'native',{**owner,'operation':'gather','kind':'calls',
                'call_artifacts':{c:self.artifact(k) for c,k in calls[sid].items()}},list(calls[sid].values()))
            allcalls[sid]=ac
            if s['role']!='target':continue
            ev=self.add('evidence_'+sid,'native',{**owner,'operation':'evidence','aggregate_artifact':self.artifact(agg)},[agg],'reads')
            reads[sid]={};populations[sid]={}
            for c in chroms:
                ck=calls[sid][c]
                # Y is retained unphased by the complete read gather.
                if c!=pr['y_contig']:
                    rk=self.add('read_'+sid+'_'+c,'native',{**owner,'operation':'read_phase','contig':c,
                        'call_artifact':self.artifact(ck),'evidence_artifact':self.artifact(ev)},[ck,ev],'reads');reads[sid][c]=rk
                if species in ('human','chimp'):
                    panel='human' if species=='human' else ('western_kevin' if sid=='C8861' else 'western')
                    aliases=set(s['aliases'])
                    aliases.update(x['archive_or_source_label'] for x in s.get('mapped_wgs',[]) if x['inclusion_status']=='include' and x.get('archive_or_source_label'))
                    pk=self.add('population_'+sid+'_'+c,'population',{**owner,'chrom':c,'call_artifact':self.artifact(ck),
                        'panel_model':panel,'artifacts':{'target_aliases':sorted(aliases),'identity_verified':True,
                        'identity_basis':'Explicit canonical donor crosswalk; not a claim of genotype-confirmed source identity'}},[ck],'population')
                    populations[sid][c]=pk
            ar=self.add('reads_'+sid,'native',{**owner,'operation':'gather','kind':'reads','call_artifact':self.artifact(ac),
                'read_phase_artifacts':{c:self.artifact(k) for c,k in reads[sid].items()}},[ac,*reads[sid].values()],'reads');allreads[sid]=ar
        # Evidence from relatives and Hi-C is linked only after fresh native calls.
        for sid in m['target_sample_ids']:
            s=m['samples'][sid];owner=owners[sid];aux={};auxjobs=[];chroms=contigs[sid]
            if s.get('hic'):
                up=self.root/'inputs'/('hic_'+sid+'.json')
                rows=[]
                for row in s['hic']:
                    rows.append({**row,'sample':sid,'reference':owner['reference'],'identity_qualified':False,
                        'identity_evidence':'Requires the production genotype concordance screen'})
                save(up,rows)
                hp=self.add('hic_prepare_'+sid,'aux',{**owner,'kind':'HIC_PREPARE','call_artifact':self.artifact(allcalls[sid]),
                    'units_manifest':str(up)},[allcalls[sid]],'aux')
                aux['HIC']={}
                for c in chroms:
                    k=self.add('hic_'+sid+'_'+c,'aux',{**owner,'kind':'HIC','chrom':c,'call_artifact':self.artifact(calls[sid][c]),
                        'reads_artifact':self.artifact(allreads[sid]),'prepared_hic':str(self.out(hp)/'prepared.json')},
                        [calls[sid][c],allreads[sid],hp],'aux');aux['HIC'][c]=self.artifact(k);auxjobs.append(k)
            relations=list(s.get('family_relationships',[]))
            if sid=='Chinobo':relations.append({'target_sample_id':sid,'relative_sample_id':'CongoA4B','Relationship':'Sire',
                'Identity evidence':'User-confirmed bonobo father; shared bonobo reference explicitly approved.'})
            relids=sorted({x['relative_sample_id'] for x in relations if x['target_sample_id']==sid and x['relative_sample_id'] in allcalls})
            if relids:
                fs=self.add('family_spec_'+sid,'aux',{**owner,'kind':'FAMILY_SPEC','call_artifact':self.artifact(allcalls[sid]),
                    'relationships':relations,'relative_call_artifacts':{rid:self.artifact(allcalls[rid]) for rid in relids},
                    'relative_metadata':{rid:owners[rid] for rid in relids}},[allcalls[sid],*[allcalls[x] for x in relids]],'aux')
                aux['FAMILY']={}
                for c in chroms:
                    k=self.add('family_'+sid+'_'+c,'aux',{**owner,'kind':'FAMILY','chrom':c,'call_artifact':self.artifact(allcalls[sid]),
                        'family_spec':str(self.out(fs)/'family_spec.json')},[calls[sid][c],fs],'aux')
                    aux['FAMILY'][c]=self.artifact(k);auxjobs.append(k)
            # Publish a read/population core independently of optional sources.
            # Final composition then incorporates accepted optional components.
            publications=[('core',{},[]),('final',aux,auxjobs)] if aux else [('final',{},[])]
            for label,extra,deps in publications:
                specjob=self.add('spec_'+label+'_'+sid,'mapping',{**owner,'operation':'phase_spec','call_artifact':self.artifact(allcalls[sid]),
                    'reads_artifact':self.artifact(allreads[sid]),'population_artifacts':{c:self.artifact(k) for c,k in populations[sid].items()},
                    'aux_artifacts':extra},[allcalls[sid],allreads[sid],*populations[sid].values()],optional_deps=deps)
                spec=str(self.out(specjob)/'phase_spec.json');parts={}
                for c in chroms:
                    k=self.add('compose_'+label+'_'+sid+'_'+c,'native',{**owner,'operation':'compose','contig':c,'spec':spec},[specjob],'compose');parts[c]=k
                self.add('phase_'+label+'_'+sid,'native',{**owner,'operation':'gather','kind':'phase','spec':spec,
                    'compose_artifacts':{c:self.artifact(k) for c,k in parts.items()}},list(parts.values()),'compose')
            if sid=='Chinobo':
                self.add('bias_Chinobo','f1_qc',{**owner,'father_sample':'CongoA4B','call_artifact':self.artifact(allcalls[sid]),
                    'aggregate_artifact':self.artifact(aggregates[sid]),'father_call_artifact':self.artifact(allcalls['CongoA4B'])},
                    [allcalls[sid],allcalls['CongoA4B'],aggregates[sid]],'qc')
        for task in self.tasks.values():
            if any(d not in self.tasks for d in task['deps']+task['optional_deps']):raise ValueError('Missing dependency')
        return self

def command(task,out,threads):
    if task.get('command'):return task['command']
    scripts={'native':'production_native.py','mapping':'production_mapping.py','population':'production_population.py',
             'aux':'production_aux.py','f1_qc':'production_f1_qc.py'}
    return [sys.executable,str(RELEASE/'code'/scripts[task['engine']]),'--request',str(out.parent/'request.json'),'--out',str(out),'--threads',str(threads)]

def submit_script(root,name,argv,cpus,mem,partition,token=None):
    root=Path(root);(root/'logs').mkdir(parents=True,exist_ok=True);(root/'scripts').mkdir(exist_ok=True)
    path=root/'scripts'/(name+'.sbatch')
    path.write_text('#!/bin/bash\nset -euo pipefail\numask 0002\n'+
        'export TMPDIR='+shlex.quote(str(root/'tmp'/name))+'\nmkdir -p "$TMPDIR"\n'+
        'exec '+shlex.join(list(map(str,argv)))+'\n')
    result=subprocess.check_output(['sbatch','--parsable','--job-name',token or 'wgs_'+name[:100],
        '--partition',partition,'--cpus-per-task',str(cpus),'--mem',str(mem)+'G','--time','7-00:00:00',
        '--output',str(root/'logs'/(name+'.%j.log')),'--export','ALL',str(path)],text=True).strip().split(';')[0]
    if not result.isdigit():raise ValueError('Unexpected sbatch response '+result)
    return result

def live(ids):
    if not ids:return {}
    result={}
    for start in range(0,len(ids),200):
        group=ids[start:start+200]
        q=subprocess.check_output(['squeue','-h','-j',','.join(group),'-o','%i|%T'],text=True)
        for row in q.splitlines():
            fields=row.split('|');result[fields[0]]=fields[1]
        missing=[j for j in group if j not in result]
        if missing:
            q=subprocess.check_output(['sacct','-n','-P','-X','-j',','.join(missing),'--format=JobIDRaw,State'],text=True)
            for row in q.splitlines():
                fields=row.split('|')
                if fields[0] in missing:result[fields[0]]=fields[1].split()[0].rstrip('+')
    return result

def valid_artifact(task):
    p=Path(task['artifact'])
    if not p.is_file():return None
    a=load(p);status=a.get('status',a.get('state'))
    if status not in ('complete','completed','ready','held'):raise ValueError('Invalid artifact status '+str(p))
    for k in ('sample','version','reference'):
        if k in task['request'] and a.get(k)!=task['request'][k]:raise ValueError('Artifact owner mismatch '+k)
    req=task['request']
    bound=a.get('binding',{}).get('request',a.get('request'))
    if isinstance(bound,dict) and any(bound.get(k)!=v for k,v in req.items()):
        raise ValueError('Artifact request differs from scheduled stage')
    for k in ('sex','species','reference_manifest','operation'):
        if k in a and k in req and a[k]!=req[k]:raise ValueError('Artifact stage mismatch '+k)
    chrom=req.get('chrom',req.get('contig'))
    if chrom is not None and a.get('chrom',a.get('contig'))!=chrom:raise ValueError('Artifact chromosome mismatch')
    for k,v in a.get('outputs',{}).items():
        if isinstance(v,str) and v.startswith('/') and not Path(v).exists():raise ValueError('Artifact output missing: '+v)
    if 'reference_manifest_sha256' in a and 'reference_manifest' in req and digest(req['reference_manifest'])!=a['reference_manifest_sha256']:
        raise ValueError('Artifact reference manifest changed')
    for item in [*a.get('files',[]),*a.get('binding',{}).get('inputs',[])]:
        if not isinstance(item,dict) or 'path' not in item:continue
        st=Path(item['path']).stat()
        if item.get('bytes',st.st_size)!=st.st_size or item.get('mtime_ns',st.st_mtime_ns)!=st.st_mtime_ns:raise ValueError('Artifact input/output changed '+item['path'])
    return 'held' if status=='held' else 'complete'

def reconcile_intent(task):
    token=task['submission_token']
    text=subprocess.check_output(['sacct','-n','-P','-X','--starttime',time.strftime('%Y-%m-%dT%H:%M:%S',time.localtime(task['intent_at']-300)),
        '--name',token,'--format=JobIDRaw,JobName%128'],text=True)
    found=set()
    for row in text.splitlines():
        fields=row.split('|')
        if len(fields)>1 and fields[1]==token and fields[0].isdigit():found.add(fields[0])
    text=subprocess.check_output(['squeue','-h','-n',token,'-o','%i|%j'],text=True)
    for row in text.splitlines():
        fields=row.split('|')
        if len(fields)>1 and fields[1]==token:found.add(fields[0])
    if len(found)>1:raise ValueError('Multiple Slurm jobs for one submission token '+token)
    if found:task.update(state='submitted',job_id=found.pop())
    else:task['scheduler_note']='Submission outcome ambiguous; retaining intent without resubmission. Inspect sbatch/accounting before clearing it.'

def report(root,state):
    script=RELEASE/'code/production_report.py'
    if script.exists():
        subprocess.run([sys.executable,str(script),'--manifest',str(root/'inputs/cohort_sources.json'),
            '--state',str(root/'state.json'),'--out',str(root/'report')],check=True)

def controller(root):
    root=Path(root);started=time.monotonic()
    with (root/'controller.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        while True:
            state=load(root/'state.json');tasks=state['tasks'];settings=state['settings']
            if package_digest()!=state['package_sha256']:raise ValueError('Frozen package changed after launch')
            for t in tasks.values():
                if t['state']=='submitting':reconcile_intent(t)
            running={k:t for k,t in tasks.items() if t['state']=='submitted'}
            observed=live([t['job_id'] for t in running.values()])
            for k,t in running.items():
                code=observed.get(t['job_id'])
                if code in ('PENDING','RUNNING','COMPLETING','CONFIGURING','SUSPENDED','RESIZING','REQUEUED'):continue
                if code is None:
                    # Accounting delay or outage is never permission to submit a duplicate.
                    t['scheduler_note']='No current accounting record; preserving submitted job';continue
                try:done=valid_artifact(t)
                except Exception as e:done=None;t['error']=str(e)
                t['scheduler_state']=code
                if done:
                    t['state']=done
                    if code!='COMPLETED':t['scheduler_note']='Validated atomic completion artifact retained despite scheduler state '+code
                else:t['state']='failed';t.setdefault('error','Scheduler '+code+'; no accepted completion artifact')
            for k,t in tasks.items():
                deps=t['deps']+t['optional_deps']
                if t['state']=='pending' and any(tasks[d]['state'] in ('failed','blocked') for d in deps):
                    t['state']='blocked';t['error']='Dependency failed: '+','.join(d for d in deps if tasks[d]['state'] in ('failed','blocked'))+'; independent core publication remains available where scheduled'
            active=[t for t in tasks.values() if t['state'] in ('submitted','submitting')];counts=Counter(t['resource'] for t in active)
            cpus=sum(RESOURCES[t['resource']][0] for t in active);mem=sum(RESOURCES[t['resource']][1] for t in active)
            for k,t in tasks.items():
                if t['state']!='pending' or not all(tasks[d]['state'] in ('complete','held') for d in t['deps']):continue
                if not all(tasks[d]['state'] in TERMINAL for d in t['optional_deps']):continue
                c,g=RESOURCES[t['resource']]
                if len(active)>=settings['max_active'] or counts[t['resource']]>=CAPS[t['resource']] or cpus+c>settings['max_cpus'] or mem+g>settings['max_memory_gb']:continue
                out=Path(t['artifact']).parent
                if t['engine']=='bonobo':out=root/'jobs'/k/'outputs'
                out.mkdir(parents=True,exist_ok=True)
                request=dict(t['request'])
                # Optional job failures leave the core usable. Only completed
                # components are offered to the final composer.
                save(out.parent/'request.json',request)
                t['state']='submitting';t['intent_at']=time.time()
                t['submission_token']='wgsp_'+hashlib.sha256((str(root)+k+str(t['intent_at'])).encode()).hexdigest()[:24]
                save(root/'state.json',state)
                t['job_id']=submit_script(root,k,command({**t,'request':request},out,c),c,g,settings['partition'],t['submission_token'])
                t['state']='submitted';t['submitted_at']=time.time();active.append(t);counts[t['resource']]+=1;cpus+=c;mem+=g
                save(root/'state.json',state)
            save(root/'state.json',state)
            print(time.strftime('%Y-%m-%dT%H:%M:%SZ',time.gmtime()),dict(Counter(t['state'] for t in tasks.values())),flush=True)
            if all(t['state'] in TERMINAL for t in tasks.values()):report(root,state);break
            if time.monotonic()-started>6*86400+20*3600:
                state['controller_job']=submit_script(root,'controller',[sys.executable,str(Path(__file__).resolve()),'controller','--root',str(root)],1,4,settings['partition'])
                save(root/'state.json',state);break
            time.sleep(30)

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('action',choices=('plan','launch','controller','status','harvest'))
    p.add_argument('--root',default=DEFAULT_ROOT);p.add_argument('--partition',default='foreground_b');p.add_argument('--retry-failed',action='store_true')
    p.add_argument('--max-active',type=int,default=12);p.add_argument('--max-cpus',type=int,default=192);p.add_argument('--max-memory-gb',type=int,default=768)
    a=p.parse_args();root=Path(a.root).resolve()
    if a.action=='controller':return controller(root)
    if a.action in ('plan','launch'):
        if a.action=='launch' and not str(root).startswith('/mnt/beegfs/'):
            raise ValueError('Production jobs and temporary files must be on shared BeeGFS')
        root.mkdir(parents=True,exist_ok=True)
        with (root/'launch.lock').open('a') as lock:
            fcntl.flock(lock,fcntl.LOCK_EX)
            path=root/'state.json';pkg=package_digest()
            if path.exists():
                state=load(path)
                if state['package_sha256']!=pkg:raise ValueError('Frozen package changed; deploy changes into a new root')
            else:
                manifest=load(RELEASE/'inputs/cohort_sources.json');plan=Plan(root,manifest).build()
                save(root/'inputs/cohort_sources.json',manifest)
                state={'schema':'cohort_production_v1','version':plan.version,'package_sha256':pkg,'release':str(RELEASE),
                    'settings':{'partition':a.partition,'max_active':a.max_active,'max_cpus':a.max_cpus,'max_memory_gb':a.max_memory_gb},'tasks':plan.tasks}
                save(path,state)
            print('Tasks:',len(state['tasks']),'Version:',state['version'])
            print('Stages:',dict(Counter(t['resource'] for t in state['tasks'].values())))
            if a.action=='plan':return
            missing=[x for x in ('sbatch','squeue','sacct','samtools','bcftools','minimap2','mosdepth','whatshap','phase_common','java','parallel') if not shutil.which(x)]
            if missing:raise ValueError('Required programs absent from the current PATH: '+', '.join(missing))
            __import__('pysam')
            sys.path.insert(0,str(RELEASE/'code/wgs_phasing'))
            from cohort_call_variants import native_installation
            native_installation('/nvme/software/packages/deepvariant/1.10.0')
            old=state.get('controller_job')
            if old and live([old]).get(old) in ('PENDING','RUNNING','CONFIGURING','COMPLETING'):
                print('Controller already active:',old);return
            if a.retry_failed:
                for t in state['tasks'].values():
                    if t['state'] in ('failed','blocked'):
                        try:accepted=valid_artifact(t)
                        except (ValueError,OSError):accepted=None
                        t.update(state=accepted or 'pending',job_id=None);t.pop('error',None)
            state['controller_job']=submit_script(root,'controller',[sys.executable,str(Path(__file__).resolve()),'controller','--root',str(root)],1,4,state['settings']['partition'])
            save(path,state);print('Controller:',state['controller_job'])
    elif a.action=='status':
        state=load(root/'state.json');print('Controller:',state.get('controller_job'));print(dict(Counter(t['state'] for t in state['tasks'].values())))
        for k,t in state['tasks'].items():
            if t['state'] in ('failed','blocked'):print(k,t['state'],t.get('error',''))
        report(root,state);print('Report:',root/'report/production_report.md')
    else:
        state=load(root/'state.json');report(root,state);dest=root/'WGS_Cohort_Production_harvest.zip'
        with zipfile.ZipFile(dest,'w',zipfile.ZIP_DEFLATED) as z:
            files=[root/'state.json',root/'inputs/cohort_sources.json',*list((root/'report').glob('*'))]
            for t in state['tasks'].values():
                out=Path(t['artifact']).parent
                files.extend(x for x in out.glob('*.json') if x.stat().st_size<20_000_000)
                files.extend(x for x in out.glob('*.tsv') if x.stat().st_size<20_000_000)
            for file in dict.fromkeys(files):
                if file.is_file():z.write(file,file.relative_to(root))
        print(dest)
if __name__=='__main__':
    raise SystemExit('Use session.py launch from the appropriate species session archive.')
