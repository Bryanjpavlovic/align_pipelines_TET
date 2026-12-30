#!/usr/bin/env python3
"""Run one species queue against the existing production workers on BeeGFS."""
import argparse
from collections import Counter
import contextlib
import fcntl
import getpass
import hashlib
import json
import os
from pathlib import Path
import shutil
import shlex
import subprocess
import sys
import time
import uuid
import zipfile

import run_cohort as engine

RELEASE = Path(__file__).resolve().parent
PANEL = Path('/mnt/beegfs/genomes_annotations/Tet_panel_Phasing')
SCRATCH = Path('/mnt/beegfs/home/b/WGS_Phasing_Finalization')
ARMS = {
    '1': ('human', 4, 64, 256),
    '2': ('chimp', 4, 64, 192),
    '3': ('bonobo', 2, 32, 160),
    '4': ('orangutan', 2, 32, 160),
}
RESOURCES = {**engine.RESOURCES, 'fetch': (2, 8)}
CAPS = {**engine.CAPS, 'fetch': 1}
DONE = {'complete', 'held'}
BAD = {'failed', 'blocked'}
TERMINAL = DONE | BAD
ACTIVE = {'PENDING','RUNNING','COMPLETING','CONFIGURING','SUSPENDED','REQUEUED','RESIZING','REQUEUE_HOLD','SIGNALING','STAGE_OUT'}
FINISHED = {'COMPLETED','FAILED','TIMEOUT','CANCELLED','NODE_FAIL','PREEMPTED','BOOT_FAIL','DEADLINE','OUT_OF_MEMORY','REVOKED','SPECIAL_EXIT'}
load = engine.load
save = engine.save

@contextlib.contextmanager
def lock(path, wait=True):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open('a') as f:
        fcntl.flock(f, fcntl.LOCK_EX | (0 if wait else fcntl.LOCK_NB))
        yield

def release_hash():
    h = hashlib.sha256()
    for p in sorted(RELEASE.rglob('*')):
        if p.is_file() and '__pycache__' not in p.parts and p.suffix != '.pyc':
            h.update(str(p.relative_to(RELEASE)).encode() + b'\0')
            h.update(bytes.fromhex(engine.digest(p)))
    return h.hexdigest()

def discover(panel, scratch, extras=()):
    """Classify a deployed archive, planned state, prior submission and orphan outputs."""
    roots = [top / name for top in (panel,scratch) for name in ('Production_20261203','Production_20261204')]
    candidates = {}
    for root in dict.fromkeys(Path(x).resolve() for x in [*roots, *extras]):
        if not root.exists():
            continue
        if not root.is_dir():
            raise ValueError(f'Expected a directory at {root}')
        statepath = root/'state.json'
        if not statepath.exists():
            products = {p.name for p in (root/'jobs').glob('*') if p.is_dir()}
            candidates[root] = ('jobs_without_state' if products else 'release_only', products)
            continue
        state = load(statepath)
        if not isinstance(state.get('tasks'), dict) or not state.get('release'):
            raise ValueError(f'Unrecognized prior run state at {statepath}')
        submitted = state.get('controller_job') or any(t.get('job_id') or t.get('state') not in ('pending',None) for t in state['tasks'].values())
        candidates[root] = ('prior_run' if submitted else 'planned', state)
    return candidates

def ownership(manifest, arm):
    return {sid for sid, row in manifest['samples'].items() if row['species']==arm or (arm=='bonobo' and row['species']=='chinobo')}

def closure(tasks, seeds):
    included = set()
    pending = list(seeds)
    while pending:
        name = pending.pop()
        if name in included: continue
        t = tasks[name]
        included.add(name)
        pending.extend([*t['deps'], *t['optional_deps']])
    return included

def build(root, manifest, arm):
    # The planner constructs metadata locally. Only the closed subgraph below
    # acquires a state file or goes to the scheduler.
    old = not hasattr(engine, 'Upgrade')
    if old:
        subset = dict(manifest)
        ids = ownership(manifest, arm)
        subset['samples'] = {s:manifest['samples'][s] for s in manifest['samples'] if s in ids}
        subset['target_sample_ids'] = [s for s in manifest['target_sample_ids'] if s in ids]
        plan = engine.Plan(root, subset)
        plan.version = engine.Plan(root,manifest).version
        plan.build()
        if arm=='bonobo':
            import bonobo_branch, family_branch, erin_branch
            bonobo_branch.add_tasks(plan,RELEASE)
            family_branch.add_tasks(plan,RELEASE)
            erin_branch.add_tasks(plan)
        if arm=='orangutan':
            import orangutan_branch
            orangutan_branch.add_tasks(plan,RELEASE)
    else:
        plan = engine.Plan(root,manifest).build()
    donors = ownership(manifest,arm)
    wanted = {k for k,t in plan.tasks.items() if t['request'].get('sample') in donors or t['request'].get('species')==arm}
    if arm=='bonobo':
        wanted.update(k for k in plan.tasks if 'erin' in k.lower() or 'bonobo' in k.lower())
    included = closure(plan.tasks,wanted)
    tasks = {k:t for k,t in plan.tasks.items() if k in included}
    for k,t in tasks.items():
        if t['request'].get('operation')=='fetch':t['resource']='fetch'
        sample = t['request'].get('sample')
        if sample in manifest['samples'] and sample not in donors:
            raise ValueError(f'{arm} dependency crosses into donor {sample} at {k}')
        if t['resource'] not in RESOURCES:
            raise ValueError(f'Missing resource budget for {t["resource"]}')
    required = {'bonobo':('phase_final_CongoA4B','phase_final_Chinobo'), 'orangutan':('assembly_genotypes_JOS3C1','phase_final_JOS3C1')}.get(arm,())
    for name in required:
        if name not in tasks: raise ValueError(f'Missing required publication {name}')
    return plan.version, tasks

def promoted_inputs(tasks, root, panel):
    """Bind validated resource publications into new biological work once."""
    path = panel/'inventory/asset_map.json'
    if not path.is_file(): return
    from asset_organizer import remap_inputs
    mapping=load(path)
    if mapping.get('schema')!='phasing_asset_map_v1':
        raise ValueError(f'Unrecognized promoted resource map at {path}')
    paths=mapping['paths']
    registry=load(RELEASE/'code/population_support/panel_registry.json')['models']
    resources=Path('/mnt/beegfs/home/b/WGS_Cohort/resources/human')
    clint='/mnt/beegfs/home/b/WGS_Phasing_Finalization/Session02/runs/r09/jobs/clint_panels/outputs/clint_panels.json'
    for t in tasks.values():
        r=remap_inputs(t['request'],paths)
        t['request']=r
        if t['engine']=='population':
            a=r['artifacts'];model=r['panel_model'];c=r['chrom']
            if model=='human':
                for k,v in [('panel_vcf',resources/'panel.bcf'),('genetic_map',resources/'maps'/(c+'.gmap.gz')),('par1_map',resources/'maps/PAR1.gmap.gz'),('par2_map',resources/'maps/PAR2.gmap.gz')]:
                    if str(v) in paths:a[k]=paths[str(v)]
            elif r['sample']=='C6007':
                if clint in paths:a['panel_catalog']=paths[clint]
            else:
                source=registry.get(model,{}).get(c)
                if source in paths:a['panel_metadata']=paths[source]
    # The legacy planner writes these small unit manifests before planning
    # individual chromosome jobs. They must share the remapped donor envelope.
    for side in (root/'inputs').glob('hic_*.json'):
        save(side,remap_inputs(load(side),paths))

def replace_paths(value, substitutions):
    if isinstance(value,dict): return {k:replace_paths(v,substitutions) for k,v in value.items()}
    if isinstance(value,list): return [replace_paths(v,substitutions) for v in value]
    if isinstance(value,str):
        for path, label in substitutions:
            if value==path or value.startswith(path+'/'):
                return label+value[len(path):]
    return value

def alias_core(key):
    for donor in ('CongoA4B','JOS3C1'):
        if key.startswith(('spec_core_'+donor,'compose_core_'+donor,'phase_core_'+donor)):
            return key.replace('_core_'+donor, '_final_'+donor,1)
    return key

def stable_legacy(key,task):
    # New evidence has its own implementation/qualification. Restrict imports to
    # stages inherited from the December production code.
    if task['engine'] not in ('native','mapping','population','aux','f1_qc','bonobo'): return False
    if task['request'].get('panel_model','').startswith('bonobo'):return False
    return not any(key.startswith(p+'_'+d) for d in ('Chinobo','CongoA4B','JOS3C1') for p in ('spec_final','compose_final','phase_final'))

def qualify_candidates(tasks, root, prior_root, prior):
    matches = {}
    for k,t in tasks.items():
        if not stable_legacy(k,t): continue
        old_key = k if k in prior['tasks'] else alias_core(k)
        old = prior['tasks'].get(old_key)
        if not old or old['engine']!=t['engine']: continue
        current = replace_paths(t['request'],[(str(RELEASE),'@release'),(str(root),'@run')])
        previous = replace_paths(old['request'],[(str(prior['release']),'@release'),(str(prior_root),'@run')])
        # Preserve native reference aliases shared with a parent production run.
        for field in ('reference','reference_manifest'):
            if t['request'].get(field) == old['request'].get(field) and field in current:
                current[field]=previous[field]
        if old_key!=k:
            donor=t['request']['sample']
            current=json.loads(json.dumps(current).replace('_core_'+donor,'_final_'+donor))
        if current==previous: matches[k] = old_key
    eligible = set()
    while True:
        next_keys = set()
        for k,old_id in matches.items():
            if k in eligible:continue
            new, old = tasks[k],prior['tasks'][old_id]
            def same(field):
                deps = new[field]
                return all(d in eligible for d in deps) and {matches[d] for d in deps}==set(old[field])
            if same('deps') and same('optional_deps'):next_keys.add(k)
        if not next_keys:break
        eligible.update(next_keys)
    return {k:matches[k] for k in eligible}

def bind_reference(tasks, root, source, arm):
    """Preserve old reference ownership for products that will be imported."""
    ref = 'reference_'+arm
    current = tasks[ref]['request']
    previous = source['tasks'][ref]['request']
    fields=('reference','reference_manifest')
    subs=[(current[k], previous[k]) for k in fields if current[k]!=previous[k]]
    if not subs:return
    for task in tasks.values():
        task['request']=replace_paths(task['request'],subs)
        # prepare_bonobo may only run in the new root. If its published reference
        # resides in a prior root, a receipt must be imported before downstream work.
        if task['id'] in ('prepare_bonobo',ref):
            task['legacy_reference_only']=True

def scheduler(ids):
    ids={str(j) for j in ids if j}
    if not ids:return {}
    # squeue -j can return a fatal "invalid job id" for expired jobs. Query
    # current-user jobs once, then use accounting for missing IDs in batches.
    q = subprocess.check_output(['squeue','-u',getpass.getuser(),'-h','-o','%i|%T'],text=True)
    states={}
    for line in q.splitlines():
        j,sep,code=line.partition('|')
        if sep and j in ids:states[j]=code
    missing=list(ids-states.keys())
    for i in range(0,len(missing),150):
        q=subprocess.check_output(['sacct','-X','-n','-P','-j',','.join(missing[i:i+150]),'-o','JobIDRaw,State'],text=True)
        for line in q.splitlines():
            fields=line.split('|')
            if len(fields)>=2 and fields[0] in ids:states[fields[0]]=fields[1].split()[0].rstrip('+')
    return states

def validated(task):
    if imported:=task.get('imported_from'):
        if engine.digest(task['artifact'])!=imported['sha256']:raise ValueError('Imported receipt changed')
        task={**task,'request':imported['request']}
    return engine.valid_artifact(task)

def import_receipt(t,old,prior_root,prior):
    status=validated(old)
    if not status:return False
    source_path=Path(old['artifact'])
    dest=Path(t['artifact'])
    if source_path.resolve()==dest.resolve():raise ValueError('Cannot overwrite an original receipt')
    dest.parent.mkdir(parents=True,exist_ok=True)
    data=source_path.read_bytes()
    if dest.exists() and dest.read_bytes()!=data:raise ValueError(f'Conflicting existing receipt {dest}')
    obj=json.loads(data)
    for key,name in (('spec','phase_spec.json'),('prepared_hic','prepared.json'),('family_spec','family_spec.json')):
        target=obj.get('outputs',{}).get(key)
        if not target:continue
        side=dest.parent/name
        if side.is_symlink() or side.exists():
            if side.resolve()!=Path(target).resolve():raise ValueError(f'Sidecar conflict {side}')
        else:side.symlink_to(Path(target).resolve())
    if not dest.exists():
        temp=dest.with_suffix('.importing');temp.write_bytes(data);temp.replace(dest)
    t['state']=status
    t['imported_from']={'root':str(prior_root),'task':old['id'],'artifact':str(source_path),
                        'sha256':hashlib.sha256(data).hexdigest(),'request':old.get('imported_from',{}).get('request',old['request']),
                        'package_sha256':prior.get('package_sha256')}
    return True

def attach_history(state, histories, root, manifest, arm):
    tasks=state['tasks']
    runs=[]
    snapshots = {}
    def scoped_inputs(data):
        donors=ownership(data,arm)
        return {'samples':{s:data['samples'][s] for s in donors},
                'target_ids':sorted(set(data['target_sample_ids']) & donors),
                'reference':data['cohort_references'][arm]}
    current_inputs=scoped_inputs(manifest)
    for path,(category,record) in histories.items():
        if category=='jobs_without_state':
            for k,t in tasks.items():
                if k in record or alias_core(k) in record:
                    t.update(state='failed',ownership_conflict=True,
                             error=f'Existing task directory without a recoverable run state at {path}/jobs/{k}. Other donors may proceed.')
            continue
        if category!='prior_run':continue
        # An unrelated donor can change the global manifest hash without
        # changing any biological input consumed by this species.
        prior_targets=set(record['tasks']) & (set(tasks) | {alias_core(k) for k in tasks})
        if not prior_targets:continue
        previous=load(path/'inputs/cohort_sources.json')
        if scoped_inputs(previous)!=current_inputs:
            raise ValueError(f'Prior donor inputs or reference for {arm} differ at {path}; reconcile its prior work before submitting')
        if not record.get('version'):raise ValueError(f'Missing donor version in {path}')
        snapshots[path]=record['version']
        runs.append((path,record))
    versions=set(snapshots.values())
    if len(versions)>1:
        raise ValueError(f'Multiple donor versions own {arm} work in prior production roots: {snapshots}')
    if versions:
        version=versions.pop()
        if version!=state['version']:
            old_version=state['version']
            for t in tasks.values():
                t['request']=replace_paths(t['request'],[(old_version,version)])
            state['version']=version
            state['version_basis']='Preserved prior donor version after matching species reference, donor roster and complete donor input records'
    # A December 4 state can refer to December 3's still-running jobs. Check
    # both sources individually; a chain of waiting_base records is not a job.
    runs.sort(key=lambda x: x[0].name,reverse=True)
    for path,prior in runs:
        if 'reference_'+arm in prior['tasks']:
            bind_reference(tasks,root,prior,arm)
            break
    for path,prior in runs:
        eligible = qualify_candidates(tasks,root,path,prior)
        for name,t in tasks.items():
            oldid=eligible.get(name)
            if oldid:
                t.setdefault('previous',[]).append([str(path),oldid])
            elif (t['resource'] in ('map','aggregate','call') and name in prior['tasks']
                  and prior['tasks'][name]['state'] in ('submitted','submitting','waiting_base','complete','pending')):
                t['state']='failed'
                t['error']=f'Prior {name} at {path} has different inputs; reconcile before repeating this expensive stage'
                t['ownership_conflict']=True
    # A valid completion can be imported without querying Slurm on a login node.
    for t in tasks.values():
        if t.get('ownership_conflict'): continue
        refs=t.get('previous',[])
        t['state']='watching' if refs else 'pending'
        if not refs and t.get('legacy_reference_only'):
            t.update(state='failed',ownership_conflict=True,error='Historical reference requires an identifiable prior preparation receipt')
        for path,oldid in refs:
            prior=dict(runs)[Path(path)]
            old=prior['tasks'][oldid]
            if old['state'] not in DONE:continue
            try:
                if import_receipt(t,old,path,prior):break
            except (ValueError,OSError,KeyError) as e:
                t.update(state='failed',error=f'Prior receipt invalid: {e}')
                break

def refresh_watches(tasks):
    watched=[t for t in tasks.values() if t['state']=='watching']
    prior={}
    unreadable={}
    for path in {p for t in watched for p,k in t['previous']}:
        try:prior[path]=load(Path(path)/'state.json')
        except (OSError,ValueError) as exc:unreadable[path]=str(exc)
    if unreadable:
        usable=[]
        for t in watched:
            problems=[p for p,k in t['previous'] if p in unreadable or k not in prior[p].get('tasks',{})]
            if problems:
                t['scheduler_note']='Unconfirmed prior state; retaining ownership at '+', '.join(problems)
            else:usable.append(t)
        watched=usable
    ids=[state.get('controller_job') for state in prior.values()]
    ids.extend(prior[path]['tasks'][k].get('job_id') for t in watched for path,k in t['previous'])
    active=scheduler(ids)
    for t in watched:
        hold=False
        for path,k in t['previous']:
            st=prior[path];old=st['tasks'][k]
            try:
                if Path(old['artifact']).is_file() and import_receipt(t,old,path,st): break
            except (ValueError,OSError,KeyError) as e:
                t.update(state='failed',error=f'Prior receipt invalid: {e}'); break
            if old['state'] in DONE:
                t.update(state='failed',error='Prior completion receipt missing');break
            cid=st.get('controller_job');jid=old.get('job_id')
            live_controller=bool(cid and active.get(str(cid)) not in FINISHED)
            live_worker=bool(jid and active.get(str(jid)) not in FINISHED)
            hold|=live_worker or (live_controller and old['state'] not in BAD) or (old['state']=='submitting' and not jid)
        else:
            if hold:
                t['scheduler_note']='Watching prior ownership. Active or unconfirmed scheduler IDs: '+', '.join(sorted({str(j) for path,k in t['previous'] for j in (prior[path].get('controller_job'),prior[path]['tasks'][k].get('job_id')) if j and active.get(str(j)) not in FINISHED}))
            else:
                t.pop('scheduler_note',None)
                if t.get('legacy_reference_only'):
                    t.update(state='failed',error='Complete the referenced historical reference preparation before reuse')
                else:t['state']='pending'

def preflight(arm):
    required=['squeue','sacct','sbatch']
    missing=[x for x in required if not shutil.which(x)]
    if missing:raise ValueError('Missing scheduler programs: '+', '.join(missing))
    common=['samtools','bcftools','minimap2','whatshap','mosdepth','parallel']
    additional={'human':['phase_common'],'chimp':['java'],'bonobo':['java'],'orangutan':[]}
    unavailable=[x for x in common+additional[arm] if not shutil.which(x)]
    if unavailable:print('Affected stages require these programs on compute nodes:',', '.join(unavailable),flush=True)

class SubmissionRejected(ValueError):
    pass

def submit(root, name, argv, cpus, memory, partition, token):
    scripts=root/'scripts';logs=root/'logs'
    scripts.mkdir(parents=True,exist_ok=True);logs.mkdir(parents=True,exist_ok=True)
    script=scripts/(name+'.sbatch')
    script.write_text('#!/bin/bash\nset -euo pipefail\numask 0002\nexport TMPDIR='+shlex.quote(str(root/'tmp'/name))+'\nmkdir -p "$TMPDIR"\nexec '+shlex.join(list(map(str,argv)))+'\n')
    result=subprocess.run(['sbatch','--parsable','--job-name',token,'--partition',partition,
                           '--cpus-per-task',str(cpus),'--mem',str(memory)+'G','--time','7-00:00:00',
                           '--output',str(logs/(name+'.%j.log')),'--export','ALL',str(script)],
                          text=True,capture_output=True)
    if result.returncode:
        message=result.stderr.strip()
        if any(mark in message.lower() for mark in ('invalid partition','requested node configuration is not available',
            'invalid account','invalid qos','invalid constraint','invalid time limit','invalid feature','invalid memory',
            'requested time limit is invalid','job violates accounting/qos policy')):
            raise SubmissionRejected(message)
        raise RuntimeError(message or f'sbatch exited {result.returncode} before returning a job ID')
    job=result.stdout.strip().split(';')[0]
    if not job.isdigit():raise RuntimeError('Unrecognized sbatch receipt '+result.stdout.strip())
    return job

def controller_job(root,session,state):
    token='phase_s0'+session+'_ctrl_'+uuid.uuid4().hex[:14]
    intent={'state':'submitting','submission_token':token,'intent_at':time.time()}
    state.pop('controller_finished',None)
    state['controller_intent']=intent;save(root/'state.json',state)
    argv=[sys.executable,str(Path(__file__).resolve()),'controller','--session',session,'--root',str(root)]
    try:
        job=submit(root,'controller',argv,1,4,state['settings']['partition'],token)
    except SubmissionRejected:
        state.pop('controller_intent',None);save(root/'state.json',state);raise
    state['controller_job']=job;state.pop('controller_intent',None);save(root/'state.json',state)
    return job

def retry_failed(tasks):
    for t in tasks.values():
        if t['state'] in BAD and not t.get('ownership_conflict'):
            t['state']='watching' if t.get('previous') else 'pending'
            t.pop('error',None)

def poll(root,state,session):
    tasks=state['tasks'];settings=state['settings']
    with lock(root/'retry.lock'):
        retry=root/'retry_requested'
        if retry.exists():
            retry_failed(tasks);save(root/'state.json',state);retry.unlink()
    refresh_watches(tasks)
    for t in tasks.values():
        if t['state']=='submitting':
            try:engine.reconcile_intent(t)
            except (ValueError,subprocess.SubprocessError) as e:
                t['scheduler_note']=f'Unresolved submission token {t["submission_token"]}: {e}'
    submitted=[t for t in tasks.values() if t['state']=='submitted']
    live=scheduler([t['job_id'] for t in submitted])
    for t in submitted:
        result=live.get(str(t['job_id']))
        if result not in FINISHED:continue
        try:
            receipt=validated(t)
            if not receipt:raise ValueError(f'Slurm {result}, completion receipt absent')
            t.update(state=receipt)
        except (OSError,ValueError,KeyError) as e:t.update(state='failed',error=str(e))
    for t in tasks.values():
        if t['state']=='pending':
            required=t['deps'] if t.get('allow_failed_optional') else t['deps']+t['optional_deps']
            bad=[d for d in required if tasks[d]['state'] in BAD]
            if bad:t.update(state='blocked',error='Failed prerequisite: '+', '.join(bad))
    active=[t for t in tasks.values() if t['state'] in ('submitted','submitting')]
    counts=Counter(t['resource'] for t in active)
    cpus=sum(RESOURCES[t['resource']][0] for t in active)
    memory=sum(RESOURCES[t['resource']][1] for t in active)
    for name,t in tasks.items():
        if t['state']!='pending' or not all(tasks[d]['state'] in DONE for d in t['deps']):continue
        optional_states = TERMINAL if t.get('allow_failed_optional') else DONE
        if not all(tasks[d]['state'] in optional_states for d in t['optional_deps']):continue
        kind=t['resource'];c,g=RESOURCES[kind]
        if counts[kind]>=CAPS.get(kind,2) or len(active)>=settings['max_active'] or cpus+c>settings['max_cpus'] or memory+g>settings['max_memory_gb']:continue
        out=Path(t['artifact']).parent
        if t['engine']=='bonobo':out=root/'jobs'/name/'outputs'
        try:
            out.mkdir(parents=True,exist_ok=True);save(out.parent/'request.json',t['request'])
            argv=engine.command(t,out,c)
        except (OSError,ValueError,KeyError) as e:
            t.update(state='failed',error=str(e));continue
        t.update(state='submitting',intent_at=time.time(),submission_token='phase_s0'+session+'_'+uuid.uuid4().hex[:18])
        save(root/'state.json',state)
        try:
            t['job_id']=submit(root,name,argv,c,g,settings['partition'],t['submission_token'])
            t.update(state='submitted',submitted_at=time.time())
        except SubmissionRejected as e:
            t.update(state='failed',error=str(e));save(root/'state.json',state);continue
        except (OSError,ValueError,RuntimeError,subprocess.SubprocessError) as e:
            t['scheduler_note']=f'Uncertain submission; reconcile token {t["submission_token"]}: {e}'
        active.append(t);cpus+=c;memory+=g;counts[kind]+=1
        save(root/'state.json',state)
    save(root/'state.json',state)

def worker(root, session):
    if not root.is_relative_to('/mnt/beegfs'):raise ValueError('Compute jobs require shared BeeGFS')
    with lock(root/'controller.lock'):
        # Launch writes controller_job after sbatch returns.
        with lock(root/'launch.lock'):pass
        started=time.monotonic()
        while True:
            state=load(root/'state.json')
            if release_hash()!=state['release_hash']:raise ValueError('Pinned release has changed since planning')
            try:poll(root,state,session)
            except subprocess.SubprocessError as e:
                print('Scheduler lookup unavailable; retaining ownership:',e,flush=True)
                time.sleep(30);continue
            if all(t['state'] in TERMINAL for t in state['tasks'].values()):
                with lock(root/'launch.lock'):
                    if (root/'retry_requested').exists():continue
                    state['controller_finished']=True
                    save(root/'state.json',state)
                report(root,state);return
            if time.monotonic()-started>6*86400+20*3600:
                with lock(root/'launch.lock'):controller_job(root,session,state)
                return
            time.sleep(30)

def report(root,state):
    rows=[]
    for name,t in state['tasks'].items():
        outputs={};reason=t.get('error') or t.get('scheduler_note')
        if t['state'] in DONE:
            try:
                artifact=load(t['artifact']);outputs=artifact.get('outputs',{})
                reason=artifact.get('reason') or artifact.get('held_reason') or reason
            except (ValueError,OSError) as e:reason=str(e)
        rows.append({'id':name,'state':t['state'],'sample':t['request'].get('sample'),
                     'job':t.get('job_id'),'reason':reason,'outputs':outputs,
                     'receipt':t['artifact'] if t['state'] in DONE else None,
                     'imported_from':t.get('imported_from',{}).get('artifact')})
    counts=dict(Counter(t['state'] for t in rows))
    save(root/'report/session.json',{'session':state['session'],'species':state['species'],'controller':state.get('controller_job'),'counts':counts,'stages':rows})
    print('Controller:',state.get('controller_job'),'Task states:',counts)
    for t in rows:
        if t['state'] in BAD:print(t['id'],t['state'],t['reason'])
    from session_results import write_report
    write_report(root,state)
    print('Results:',root/'report/session_results.md')

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('action',choices=('discover','plan','launch','controller','status','harvest'))
    p.add_argument('--session',required=True);p.add_argument('--root',type=Path)
    p.add_argument('--panel-root',type=Path,default=PANEL)
    p.add_argument('--prototype-root',type=Path,default=SCRATCH)
    p.add_argument('--prior-root',type=Path,action='append',default=[])
    p.add_argument('--partition')
    p.add_argument('--max-active',type=int);p.add_argument('--max-cpus',type=int);p.add_argument('--max-memory-gb',type=int)
    p.add_argument('--retry-failed',action='store_true')
    a=p.parse_args();session=next((key for key,value in ARMS.items() if a.session.lower() in (key,value[0],'session0'+key)),None)
    if not session:p.error('Choose session 1, 2, 3 or 4')
    species,jobs,cpus,memory=ARMS[session]
    root=(a.root or a.panel_root/'production'/('Session0'+session+'_'+species)).resolve()
    if a.action=='controller':return worker(root,session)
    if a.action in ('plan','discover','launch'):
        for path in a.prior_root:
            if not (path/'state.json').is_file():raise ValueError(f'Explicit prior run has no state: {path}')
        if a.action in ('discover','launch') and a.panel_root==PANEL and not PANEL.is_dir():
            raise ValueError(f'BeeGFS root is unavailable: {PANEL}')
        histories=discover(a.panel_root,a.prototype_root,a.prior_root)
        for path,(kind,data) in histories.items():
            print(path,kind,dict(Counter(t['state'] for t in data['tasks'].values())) if isinstance(data,dict) else '')
        if not histories:
            print('No December run state or job directories at:',', '.join(str(top/name) for top in dict.fromkeys([a.panel_root,a.prototype_root]) for name in ('Production_20261203','Production_20261204')))
        if a.action=='discover' and (root/'state.json').exists():
            current=load(root/'state.json');print('Current session state:',root,'controller',current.get('controller_job'))
        if a.action=='discover':return
        if a.action=='launch':
            if not root.is_relative_to('/mnt/beegfs') or not RELEASE.is_relative_to('/mnt/beegfs'):
                raise ValueError('Launch needs the deployed BeeGFS snapshot and a shared BeeGFS run root')
            preflight(species)
        if any(root==p or root.is_relative_to(p) or p.is_relative_to(root) for p in histories):raise ValueError('Species output root overlaps an earlier run')
        with lock(root/'launch.lock'):
            h=release_hash();statepath=root/'state.json'
            state=load(statepath) if statepath.exists() else None
            if state is not None:
                if state.get('release_hash')!=h or state.get('session')!=session:raise ValueError('Release or session differs from existing run')
                old=set(state['history']); new={str(k) for k,(v,_) in histories.items() if v=='prior_run'}
                if old!=new:
                    if state.get('controller_job') or state.get('controller_intent') or any(t.get('imported_from') or t.get('job_id') for t in state['tasks'].values()):
                        raise ValueError('Prior run ownership changed after submissions/imports; reconcile before starting another controller')
                    print('Prior run ownership changed since the planning-only preview. Refreshing this session before launch.')
                    state=None
            if state is None:
                manifest=load(RELEASE/'inputs/cohort_sources.json');version,tasks=build(root,manifest,species)
                settings={'partition':a.partition or 'foreground_b','max_active':a.max_active or jobs,'max_cpus':a.max_cpus or cpus,'max_memory_gb':a.max_memory_gb or memory}
                if (settings['max_active']<1 or any(RESOURCES[t['resource']][0]>settings['max_cpus'] or RESOURCES[t['resource']][1]>settings['max_memory_gb'] for t in tasks.values())):
                    raise ValueError('Requested queue budget cannot fit a required stage')
                state={'schema':'species_production_v1','session':session,'species':species,'release':str(RELEASE),'release_hash':h,'version':version,'checked_history_roots':[str(p) for p in [a.panel_root/'Production_20261203',a.panel_root/'Production_20261204',a.prototype_root/'Production_20261203',a.prototype_root/'Production_20261204',*a.prior_root]],
                       'settings':settings,'history':[str(k) for k,(v,_) in histories.items() if v=='prior_run'],'tasks':tasks}
                attach_history(state,histories,root,manifest,species)
                if not state['history']:promoted_inputs(tasks,root,a.panel_root)
                save(statepath,state)
                save(root/'inputs/cohort_sources.json',manifest)
            overrides={k:v for k,v in [('partition',a.partition),('max_active',a.max_active),('max_cpus',a.max_cpus),('max_memory_gb',a.max_memory_gb)] if v is not None}
            updates={**state['settings'],**overrides}
            if updates!=state['settings']:
                if state.get('controller_job') or state.get('controller_intent'):
                    raise ValueError('This queue already has recorded submissions and settings')
                if updates['max_active']<1 or any(RESOURCES[t['resource']][0]>updates['max_cpus'] or RESOURCES[t['resource']][1]>updates['max_memory_gb'] for t in state['tasks'].values()):
                    raise ValueError('Requested queue budget cannot fit a required stage')
                state['settings']=updates;save(statepath,state)
            print('Species:',species,'Tasks:',len(state['tasks']),'Queue:',state['settings'])
            print('States:',dict(Counter(t['state'] for t in state['tasks'].values())))
            if a.action=='plan':return
            if intent:=state.get('controller_intent'):
                engine.reconcile_intent(intent)
                if not intent.get('job_id'):raise ValueError('Controller submission outcome is unresolved: '+intent['submission_token'])
                state['controller_job']=intent['job_id'];state.pop('controller_intent');save(statepath,state)
            old=state.get('controller_job')
            if old and not state.get('controller_finished') and scheduler([old]).get(str(old)) not in FINISHED:
                if a.retry_failed:
                    with lock(root/'retry.lock'):(root/'retry_requested').touch()
                    print('Requested failed-stage retries from active controller:',old)
                else:print('Existing controller:',old)
                return
            if a.retry_failed:retry_failed(state['tasks'])
            if all(t['state'] in TERMINAL for t in state['tasks'].values()):
                print('No pending stages. See status, or use --retry-failed after fixing errors.');return
            print('Submitted controller',controller_job(root,session,state))
    else:
        state=load(root/'state.json')
        if state.get('session')!=session:raise ValueError('Selected root belongs to another session')
        report(root,state)
        if a.action=='harvest':
            dest=root/('Session0'+session+'_'+species+'_harvest.zip')
            with zipfile.ZipFile(dest,'w',zipfile.ZIP_DEFLATED) as archive:
                for relative in ('report/session.json','report/session_results.md','report/session_results.json','report/session_results.tsv','state.json','inputs/cohort_sources.json'):
                    archive.write(root/relative,relative)
                # Preserve measured biological decisions (especially Congo's
                # held-out comparison), including their provenance on disk.
                for t in state['tasks'].values():
                    if t['state'] not in DONE:continue
                    out=Path(t['artifact']).parent
                    for f in out.glob('*.json'):
                        if f.stat().st_size<=1_000_000 and f.is_relative_to(root):
                            archive.write(f,f.relative_to(root))
            print(dest)
if __name__=='__main__':
    main()
