#!/usr/bin/env python3
"""Compare population-only Congo phase to independent read links on fixed caller records."""
import argparse
from collections import Counter, defaultdict
from contextlib import ExitStack
from itertools import groupby, zip_longest
import hashlib
import json
import math
from pathlib import Path

MODELS = ('bonobo13', 'bonobo13_joint', 'bonobo18', 'bonobo21')
BASE = MODELS[0]


def read(path):
    return json.loads(Path(path).read_text())


def save(path, value):
    tmp = path.with_suffix('.partial')
    tmp.write_text(json.dumps(value, indent=2) + '\n')
    tmp.replace(path)


def stamp(path):
    path = Path(path).resolve()
    stat = path.stat()
    return dict(path=str(path), bytes=stat.st_size, mtime_ns=stat.st_mtime_ns)


def genotype(record, sample):
    return tuple(sorted(-1 if allele is None else allele for allele in record.samples[sample]['GT']))


def signature(rows, sample):
    return Counter((record.pos, record.alleles, genotype(record, sample)) for record in rows)


def orientation(record, sample, role):
    call = record.samples[sample]
    if tuple(record.filter) != ('PASS',) or len(record.alleles) != 2 or genotype(record, sample) != (0, 1):
        return None
    if not call.phased or call.get('PS') is None:
        return None
    if call.get('PHS') not in (role, role + '_LINKED'):
        raise ValueError(f'Unexpected {role} phase provenance at {record.contig}:{record.pos}')
    return call['PS'], call['GT'][0]


class Comparison:
    def __init__(self):
        self.blocks = defaultdict(lambda: [0, 0])
        self.counts = Counter()
        self.bands = defaultdict(Counter)

    def edge(self, block, distance, baseline, candidate):
        if baseline is None or candidate is None:
            self.counts['lost_baseline_edges'] += baseline is not None
            self.counts['new_edges'] += candidate is not None
            return
        self.counts.update(shared_edges=1, baseline_discordant=baseline, candidate_discordant=candidate)
        self.blocks[block][0] += 1
        self.blocks[block][1] += candidate - baseline
        band = 'through_1kb' if distance <= 1000 else '1kb_through_10kb' if distance <= 10000 else 'above_10kb'
        self.bands[band].update(edges=1, baseline_discordant=baseline, candidate_discordant=candidate)

    def summary(self, request):
        n, groups = self.counts['shared_edges'], len(self.blocks)
        upper = None
        if groups >= 2:
            delta = (self.counts['candidate_discordant'] - self.counts['baseline_discordant']) / n
            se = math.sqrt(groups / (groups - 1) * sum((d - delta*k)**2 for k,d in self.blocks.values())) / n
            upper = delta + 1.96*se + 3/n
        passes = (upper is not None and n >= request.get('min_shared_edges', 1000)
                  and groups >= request.get('min_read_blocks', 20) and not self.counts['lost_baseline_edges']
                  and upper <= request.get('max_discordance_increase', .002))
        return dict(self.counts, read_blocks=groups, upper_guard=upper, passes=passes, distance_bands=self.bands)


def groups(vcf, chrom):
    for pos, records in groupby(vcf.fetch(chrom), key=lambda record: record.pos):
        yield pos, list(records)


def run(request, directory):
    import pysam
    directory.mkdir(parents=True, exist_ok=True)
    sample = request['sample']
    manifest = read(request['reference_manifest'])
    manifest_hash = hashlib.sha256(Path(request['reference_manifest']).read_bytes()).hexdigest()
    if sample != 'CongoA4B' or manifest['species'] != 'bonobo':
        raise ValueError('Expected bonobo father and native reference')
    autosomes = manifest['autosomes']
    panels = request['population_artifacts']
    if set(panels) != set(MODELS) or any(set(m) != set(autosomes) for m in panels.values()):
        raise ValueError('Panel roster or autosomal coverage differs')
    unavailable = {}
    # Only the owning controller's terminal state can excuse an absent expansion.
    # A missing, untracked, truncated or corrupt receipt is a validation failure.
    state_path = directory.parent.parent.parent / 'state.json'
    if state_path.is_file():
        statuses = {str(Path(t['artifact']).resolve()): t['state'] for t in read(state_path)['tasks'].values()}
        for model in MODELS[1:]:
            failed = {c:statuses.get(str(Path(p).resolve())) for c,p in panels[model].items()
                      if statuses.get(str(Path(p).resolve())) in ('failed','blocked')}
            if failed: unavailable[model] = failed
    active_models = [model for model in MODELS if model not in unavailable]
    inputs = {}
    def track(path):
        data = stamp(path)
        inputs.setdefault(data['path'], data)
        return path
    track(request['reference_manifest']); track(request['reference'])
    def load_vcf(stack, path, key, chrom=None, model=None):
        obj = read(track(path))
        if any(obj.get(k) != request[k] for k in ('sample','version','reference')):
            raise ValueError(f'Wrong sample/version/reference in {path}')
        if obj.get('reference_manifest_sha256', manifest_hash) != manifest_hash:
            raise ValueError(f'Reference digest mismatch in {path}')
        if model and (obj.get('panel_model') != model or obj.get('chrom') != chrom):
            raise ValueError('Panel model or chromosome mismatch')
        if obj.get('kind') == 'phase' or obj.get('operation') == 'compose':
            raise ValueError('A composed VCF cannot validate population phase')
        source = track(obj['outputs'][key]); idx = next((source+x for x in ('.csi','.tbi') if Path(source+x).exists()),None)
        if not idx:raise ValueError('Missing index for '+source)
        track(idx)
        vf = stack.enter_context(pysam.VariantFile(source))
        if list(vf.header.samples) != [sample]:raise ValueError('Unexpected VCF sample')
        return vf
    comparisons = {s:{m:Comparison() for m in MODELS[1:]} for s in ('development','held_out')}
    gains = Counter(); coverage={}; available=Counter()
    with ExitStack() as shared:
        calls = load_vcf(shared,request['call_artifact'],'vcf'); reads=load_vcf(shared,request['reads_artifact'],'reads')
        for i,chrom in enumerate(autosomes):
            split = 'held_out' if i%3 == 2 else 'development'
            counts=Counter(); last={}
            with ExitStack() as local:
                variants=[calls,reads]+[load_vcf(local,panels[m][chrom],'population',chrom,m) for m in active_models]
                for entries in zip_longest(*(groups(v,chrom) for v in variants)):
                    if any(x is None for x in entries) or len({x[0] for x in entries}) != 1:raise ValueError('Changed variant positions')
                    pos, originals = entries[0]; master = signature(originals,sample)
                    if any(signature(batch,sample)!=master for _,batch in entries[1:]):raise ValueError('Caller genotype or record multiplicity changed')
                    if len(originals)!=1:continue
                    physical=orientation(entries[1][1][0],sample,'READ')
                    phases={m:orientation(entries[j+2][1][0],sample,'POPULATION') for j,m in enumerate(active_models)}
                    counts.update(m for m,value in phases.items() if value is not None)
                    if physical is None:continue
                    ps,bit=physical
                    if ps in last:
                        start,old_bit,old=last[ps]; errors={}
                        for m in active_models:
                            a,b=old[m],phases[m]
                            errors[m]=None if a is None or b is None or a[0]!=b[0] else int((a[1]^b[1])!=(old_bit^bit))
                        for m in active_models[1:]:comparisons[split][m].edge((chrom,ps),pos-start,errors[BASE],errors[m])
                    last[ps]=(pos,bit,phases)
            coverage[chrom]={'split':split,'phased_hets':counts};available.update(counts)
            if split=='development':gains.update(counts)
    scored={s:{m:item.summary(request) for m,item in values.items()} for s,values in comparisons.items()}
    candidate=next((m for m in ('bonobo21','bonobo18') if scored['development'][m]['passes'] and gains[m]>gains[BASE]),BASE)
    selected=candidate if candidate!=BASE and scored['held_out'][candidate]['passes'] else BASE
    reason=('no_usable_published_population_phase' if not available[BASE] else 'published_baseline_retained') if selected==BASE else 'expanded_panel_passed_held_out_guard'
    if selected==BASE and candidate!=BASE:reason='development_choice_failed_held_out_guard'
    owner={k:request[k] for k in ('sample','version','reference','reference_manifest')}
    decision=dict(owner,reference_manifest_sha256=manifest_hash,selected_model=selected,artifacts=panels[selected],scope='autosomes_only',selection_reason=reason)
    details=dict(reason=reason,selected_model=selected,development_choice=candidate,comparisons=scored,chromosomes=coverage,unavailable_model_chromosomes=unavailable,
        interpretation='Local relative phase at fixed caller genotypes, scored against independent read links on preassigned chromosomes.')
    if any(stamp(x['path'])!=x for x in inputs.values()):raise ValueError('An input changed during selection')
    mp=directory/'selection_metrics.json'; dp=directory/'population_selection.json'; save(mp,details);save(dp,decision)
    save(directory/'artifact.json',dict(owner,reference_manifest_sha256=manifest_hash,operation='select_bonobo_population',status='complete',request=request,
         selected_model=selected,outputs=dict(metrics=str(mp),population_selection=str(dp)),files=[*inputs.values(),stamp(mp),stamp(dp)]))

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--request',required=True);p.add_argument('--out',type=Path,required=True);p.add_argument('--threads',type=int);a=p.parse_args()
    run(read(a.request),a.out.resolve())
