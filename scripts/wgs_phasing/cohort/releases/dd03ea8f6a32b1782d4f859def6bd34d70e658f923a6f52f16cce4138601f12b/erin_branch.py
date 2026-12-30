"""Add same-donor Erin concordance as independent Session 3 jobs."""
import json
from pathlib import Path
import sys


def add_tasks(plan):
    release = Path(__file__).resolve().parent
    config = json.loads((release/'inputs/bonobo_reference_config.json').read_text())
    controls = plan.tasks['spec_final_CongoA4B']['request']
    ref = {k: controls[k] for k in ('reference', 'reference_manifest')}
    def task(key, request, deps=(), resource='small', script=None):
        worker = script or release/'erin_source_qc.py'
        command = [sys.executable, str(worker), '--request', str(plan.out(key).parent/'request.json'), '--out', str(plan.out(key)), '--threads', '2']
        return plan.add(key, 'erin_source', request, deps, resource=resource, command=command)
    fetch = {}
    for role in ('mat', 'pat'):
        fetch[role] = task('fetch_erin_'+role, dict(operation='fetch', group='erin_'+role,
            catalog=str(release/'erin_resources.json'), resource_root='/mnt/beegfs/genomes_annotations/Tet_panel_Phasing/resources/bonobo'),
            script=release/'code/session_bonobo.py')
    prep = task('prepare_erin_physical', dict(ref, operation='prepare', receipts={r:plan.artifact(k) for r,k in fetch.items()},
        aliases=str(release/'inputs/bonobo_reference_assets/mPanPan1_v2.0.alias')),
        ['reference_bonobo', *fetch.values()], resource='reference')
    for chrom in config['autosomes']:
        projection = task('project_erin_'+chrom, dict(ref, operation='project', chrom=chrom, prepared=plan.artifact(prep)), [prep], resource='small')
        for model in ('bonobo18','bonobo21'):
            population = 'population_'+model+'_CongoA4B_'+chrom
            task('compare_erin_'+model+'_'+chrom, dict(ref, operation='compare', chrom=chrom, model=model,
                physical=plan.artifact(projection), population=plan.artifact(population)), [projection, population])
