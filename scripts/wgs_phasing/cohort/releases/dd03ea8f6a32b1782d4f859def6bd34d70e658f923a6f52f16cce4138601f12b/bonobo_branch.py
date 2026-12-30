"""Construct the independent Congo panel arms against the project native call stream."""
from copy import deepcopy
from pathlib import Path
import json
import sys

MODELS = ('bonobo13','bonobo13_joint','bonobo18','bonobo21')

def add_tasks(plan, release):
    release = Path(release)
    native = json.loads((release/'inputs/bonobo_reference_config.json').read_text())
    chroms = native['autosomes']; sid = 'CongoA4B'
    original = plan.tasks['spec_final_'+sid]
    owner = {k:original['request'][k] for k in ('sample','species','sex','version','reference','reference_manifest')}
    public_cache = str(plan.root.parent.parent/'resources'/'bonobo') if plan.root.parent.name=='production' else '/mnt/beegfs/genomes_annotations/Tet_panel_Phasing/resources/bonobo'
    common = dict(catalog=str(release/'inputs/session_bonobo_catalog.json'), resource_root=public_cache)
    def add(key, request, deps=(), resource='small', script='session_bonobo.py', optional=()):
        cpus={'population':8,'small':2}[resource]
        cmd=[sys.executable,str(release/'code'/script),'--request',str(plan.out(key).parent/'request.json'),'--out',str(plan.out(key)),'--threads',str(cpus)]
        return plan.add(key,'bonobo_panel_worker',request,deps,resource,optional_deps=optional,command=cmd)
    def clone_publication(label, models=None):
        prefix='_'+label+'_'+sid
        for key,t in list(plan.tasks.items()):
            if not (key=='spec_final_'+sid or key=='phase_final_'+sid or key.startswith('compose_final_'+sid+'_')):continue
            replacement=json.loads(json.dumps(t).replace('_final_'+sid,prefix));new=replacement['id'];plan.tasks[new]=replacement
            if new.startswith('spec_') and models:
                replacement['request']['population_artifacts']={c:plan.artifact(models[c]) if c in models else None for c in chroms+[native['x_contig'],native['y_contig']]}
                replacement['deps'].extend(models.values())
    clone_publication('core')
    fetch={}
    for group in ['yoo','panpan',*[f'aarhus_{i}' for i in range(23)]]:
        fetch[group]=add('fetch_bonobo_'+group, dict(common,operation='fetch',group=group))
    jobs={m:{} for m in MODELS}
    for c in chroms:
        for model in MODELS:
            groups=['yoo']+(['panpan'] if model in ('bonobo18','bonobo21') else [])+([f'aarhus_{i}' for i in range(23)] if model=='bonobo21' else [])
            prep=add('panel_'+model+'_'+c,dict(common,operation='prepare',chrom=c,reference=owner['reference'],reference_manifest=owner['reference_manifest'],panel_model=model,receipts={g:plan.artifact(fetch[g]) for g in groups}),['reference_bonobo',*[fetch[g] for g in groups]],'population')
            call='call_'+sid+'_'+c
            jobs[model][c]=add('population_'+model+'_'+sid+'_'+c,dict(owner,operation='population',chrom=c,panel_model=model,call_artifact=plan.artifact(call),artifacts={'panel_artifact':plan.artifact(prep)}),[prep,call],'population')
    clone_publication('baseline13',jobs['bonobo13'])
    selector=add('select_bonobo_'+sid,dict(owner,call_artifact=plan.artifact('calls_'+sid),reads_artifact=plan.artifact('reads_'+sid),population_artifacts={m:{c:plan.artifact(k) for c,k in rows.items()} for m,rows in jobs.items()}),['calls_'+sid,'reads_'+sid,*jobs['bonobo13'].values()], 'population', 'session_bonobo_select.py',optional=[k for m in MODELS[1:] for k in jobs[m].values()]);plan.tasks[selector]['allow_failed_optional']=True
    req=original['request'];req['population_selection_artifact']=plan.artifact(selector)
    original['deps'].append(selector);original['command']=[sys.executable,str(release/'code/session_bonobo.py'),'--request',str(plan.out(original['id']).parent/'request.json'),'--out',str(plan.out(original['id'])),'--threads','2']
