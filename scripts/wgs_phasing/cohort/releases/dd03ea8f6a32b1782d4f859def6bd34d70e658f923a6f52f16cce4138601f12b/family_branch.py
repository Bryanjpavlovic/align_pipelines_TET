"""Add the father-to-child evidence branch to the December 3 bonobo plan."""
from pathlib import Path
import sys


def add_tasks(plan, release):
    if any(key.startswith('transmission_Chinobo_') for key in plan.tasks):
        return
    final = plan.tasks['spec_final_Chinobo']
    parent = 'phase_final_CongoA4B'
    if parent not in plan.tasks:
        raise ValueError('Missing accepted CongoA4B phase producer')
    original = final['request']['aux_artifacts']['FAMILY']
    replacements = {}
    remove = {'family_spec_Chinobo'}
    for chrom in original:
        old = 'family_Chinobo_' + chrom
        owner = plan.tasks[old]['request']
        request = {k: owner[k] for k in ('sample', 'version', 'species', 'sex', 'reference', 'reference_manifest', 'chrom')}
        request.update(kind='PATERNAL_TRANSMISSION', father_sample='CongoA4B', father_sex='male',
                       relationship='Owner-confirmed CongoA4B sire of Chinobo',
                       call_artifact=plan.artifact('calls_Chinobo'),
                       reads_artifact=plan.artifact('reads_Chinobo'),
                       father_call_artifact=plan.artifact('calls_CongoA4B'),
                       father_phase_artifact=plan.artifact(parent))
        job = 'transmission_Chinobo_' + chrom
        output = plan.out(job)
        plan.add(job, 'transmission', request, ['calls_Chinobo', 'reads_Chinobo', 'calls_CongoA4B', parent], 'aux',
                 command=[sys.executable, str(Path(release)/'code/production_transmission.py'),
                          '--request', str(output.parent/'request.json'), '--out', str(output)])
        replacements[chrom] = plan.artifact(job)
        remove.add(old)
    final['request']['aux_artifacts']['FAMILY'] = replacements
    final['optional_deps'] = [d for d in final['optional_deps'] if d not in remove] + ['transmission_Chinobo_' + chrom for chrom in original]
    for key in remove:
        plan.tasks.pop(key, None)
