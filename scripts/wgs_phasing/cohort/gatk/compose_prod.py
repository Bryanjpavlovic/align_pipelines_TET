"""Compose staged autosomes with the production engine. Retain original X/Y in place.

The original sample version identifies the biological inputs. Staged calls are
bound to their own paths, code, inputs and policy. Never concatenate GATK with
the old caller's potentially incompatible header definitions.
"""

from __future__ import annotations

import fcntl
import hashlib
from pathlib import Path
import subprocess

import aux_prod
from legacy import production_native as native
from phase_prod import OMISSION, require


def _scope(row, out):
    require(
        row['policy'] == 'STAGE_GATK_FULL'
        and row['non_autosomal_action'] == 'KEEP_CURRENT'
        and row['donor'] not in ('H1', 'H9', 'KOLF')
        and row['species'] in ('human', 'chimp')
        and row['sex'] in ('male', 'female'),
        'Donor is outside the staged autosomal policy',
    )
    jobs = Path(row['jobs']).resolve()
    require(
        jobs.name == 'jobs'
        and jobs.parent.parent not in Path(out).resolve().parents
        and jobs.parent.parent != Path(out).resolve(),
        'Cannot stage in the production tree',
    )
    manifest = str(row['reference_manifest'])
    ref = native.read_json(manifest)
    roster = row['native_autosomes'].split(',')
    sex_chroms = [ref['x_contig']] + ([ref['y_contig']] if row['sex'] == 'male' else [])
    order = [c for c in ref['nuclear_contigs'] if not (row['sex'] == 'female' and c == ref['y_contig'])]
    autos = [c for c in order if c not in sex_chroms]
    require(
        set(autos) == set(roster) == set(ref['autosomes'])
        and len(autos) == len(roster) == int(row['autosomes_to_stage'])
        and ref['species'] == row['species'],
        'Roster and native manifest disagree',
    )
    envelope = dict(
        sample=row['donor'],
        version=row['version'],
        reference=str(row['native_fasta']),
        sex=row['sex'],
        species=row['species'],
        reference_manifest=manifest,
        reference_manifest_sha256=native.digest(manifest),
        omitted_contigs={c: OMISSION for c in sex_chroms},
    )
    return envelope, autos, order


def _spec(row, env, autos, calls, phases, aux):
    roles = sorted(aux_prod.roles(row))  # Native order at dual-source donors is FAMILY, HIC.
    if not roles and not aux:
        aux = {c: {} for c in autos}
    require(
        all(set(group) == set(autos) for group in (calls, phases, aux)),
        'Every donor autosome needs its own staged calls and phase sources',
    )
    owner = {k: env[k] for k in ('sample', 'version', 'reference', 'reference_manifest_sha256')}
    production = Path(row['jobs']).resolve().parent.parent

    def staged(path):
        p = Path(path)
        require(
            p.is_absolute() and production not in p.resolve().parents and p.is_file(),
            f'Missing or non-staged source {p}',
        )
        return str(p)

    def load(path, chrom, schema):
        data = native.read_json(staged(path))
        require(
            data.get('schema') == schema
            and data.get('status') == 'complete'
            and data.get('chrom', data.get('contig')) == chrom
            and all(data.get(k) == v for k, v in owner.items())
            and all(data.get(k, env[k]) == env[k] for k in ('sex', 'species', 'reference_manifest')),
            f'Wrong or incomplete phase artifact for {env["sample"]} {chrom} at {path}',
        )
        return data

    sources = {
        role: dict(owner, role=role, shards={}) for role in ('caller', 'gvcf', 'reads', 'population')
    }
    optional = {role: dict(owner, role=role, shards={}, accepted_evidence={}) for role in roles}
    provenance = {}
    for c in autos:
        pair = {k: staged(calls[c][k]) for k in ('vcf', 'gvcf')}
        provenance[c] = {k: str(phases[c][k]) for k in ('read_artifact', 'population_artifact')}
        read = load(provenance[c]['read_artifact'], c, 'production_native_artifact_v1')
        pop = load(provenance[c]['population_artifact'], c, 'production_population_v1')
        require(
            read['operation'] == 'read_phase'
            and read['selected_contigs'] == autos
            and all(read['binding']['request'].get(k) == v for k, v in pair.items())
            and pop['population_status'] == 'phased'
            and pop['inputs']['caller']['path'] == str(Path(pair['vcf']).resolve())
            and pop['inputs']['gvcf']['path'] == str(Path(pair['gvcf']).resolve()),
            f'Stale call binding or missing population phase for {c}',
        )
        sources['caller']['shards'][c] = pair['vcf']
        sources['gvcf']['shards'][c] = pair['gvcf']
        sources['reads']['shards'][c] = staged(read['outputs']['reads'])
        sources['population']['shards'][c] = staged(pop['outputs']['population'])
        require(set(aux[c]) == set(roles), f'Expected auxiliary phase roles {roles} for {c}')
        for role in roles:
            arm = load(aux[c][role], c, 'production_aux_v1')
            require(
                arm['role'] == role
                and arm['state'] == 'ready'
                and arm['phase_sites'] >= 2
                and arm['request']['call_artifact']['outputs'] == pair
                and (
                    role != 'HIC' or arm['request']['reads_artifact'] == provenance[c]['read_artifact']
                ),
                f'Unqualified or stale {role} artifact for {c}',
            )
            optional[role]['shards'][c] = staged(arm['outputs']['vcf'])
            optional[role]['accepted_evidence'][c] = str(aux[c][role])
    return dict(
        env,
        schema='native_phase_v1',
        sources=sources,
        optional=list(optional.values()),
        policy=row['policy'],
        phase_artifacts=provenance,
    )


def _execute(req, out, threads):
    dest = Path(out).resolve() / 'native'
    dest.mkdir(parents=True, exist_ok=True)
    with (dest / '.production.lock').open('a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        try:
            path = native.Stage(req, dest, threads).execute()
        except subprocess.CalledProcessError as exc:
            label = 'compose' if req['operation'] == 'compose' else 'gather_phase'
            log = dest / 'work' / (label + '.log')
            raise RuntimeError(f'{label} failed. Inspect {log}') from exc
    return dict(native.read_json(path)['outputs'], artifact=str(path))


def compose(row, chrom, out, threads, calls, phases, aux):
    env, autos, _ = _scope(row, out)
    require(chrom in autos, 'Composition accepts a single native autosome')
    spec = _spec(row, env, autos, calls, phases, aux)
    result = _execute(dict(env, operation='compose', contig=chrom, spec=spec), out, threads)
    metrics = native.read_json(result['metrics'])
    expected = ['population', 'reads'] + [f'optional_{i}' for i in range(len(spec['optional']))]
    require(
        metrics['gvcf_overlap_observed']
        and metrics['invariants']['phased_sites'] >= 2
        and all(metrics['source_sites'].get(key, 0) >= 2 for key in expected),
        f'Missing autosomal phase evidence for {chrom}. Inspect {result["metrics"]}',
    )
    return result


def _verify_original(row, env, order):
    """Check original sex-contig text against the immutable production summary."""
    import pysam

    artifact = Path(row['jobs']) / ('phase_final_' + env['sample']) / 'outputs/artifact.json'
    old = native.read_json(artifact)
    require(
        old['schema'] == 'production_native_artifact_v1'
        and old['status'] == 'complete'
        and old['operation'] == 'gather'
        and old['kind'] == 'phase'
        and old['selected_contigs'] == order
        and not old['omitted_contigs']
        and all(old[k] == v for k, v in env.items() if k != 'omitted_contigs'),
        f'Unexpected original donor or reference at {artifact}',
    )
    paths = old['outputs']
    require(
        paths['vcf'] == str(row['baseline_for_comparison'])
        and {paths[k] for k in ('vcf', 'csi', 'summary')} <= {s['path'] for s in old['files']},
        'Original phase paths differ from the declared baseline',
    )
    native.check_stamps(old['files'])
    summary = native.read_json(paths['summary'])
    require(
        summary['sample'] == env['sample']
        and summary['version'] == env['version']
        and summary['complete_nuclear']
        and summary['published_order'] == order,
        'Original nuclear summary does not match donor scope',
    )
    with pysam.TabixFile(paths['vcf'], index=paths['csi']) as tab:
        require(tab.header[-1].split('\t')[9:] == [env['sample']], 'Original donor sample mismatch')
        for c in env['omitted_contigs']:
            stream = hashlib.sha256()
            n = 0
            for line in tab.fetch(c) if c in tab.contigs else ():
                stream.update((line + '\n').encode())
                n += 1
            expected = summary['contigs'][c]
            require(
                n == expected['records'] and stream.hexdigest() == expected['records_sha256'],
                f'Original {c} does not match its production digest',
            )
    native.check_stamps(old['files'])
    return paths, summary


def gather(row, out, threads, components):
    env, autos, order = _scope(row, out)
    require(set(components) == set(autos), 'Gather requires exactly the native autosomes')
    files = {c: str(components[c]['artifact']) for c in autos}
    spec = native.read_json(files[autos[0]])['binding']['request']['spec']
    require(
        spec['policy'] == row['policy'] and all(spec[k] == v for k, v in env.items()),
        'Wrong staged specification',
    )
    # Native gather checks every whole-contig identity against this same spec,
    # confirms indexed and sequential hashes, and audits against GATK genotypes.
    original, old = _verify_original(row, env, order)
    req = dict(env, operation='gather', kind='phase', spec=spec, compose_artifacts=files)
    result = _execute(req, out, threads)
    new = native.read_json(result['summary'])
    require(
        new['expected_order'] == order
        and new['published_order'] == autos
        and new['omitted'] == env['omitted_contigs']
        and not new['complete_nuclear'],
        'Gathered data do not match the declared autosomal scope',
    )
    mapping = dict(
        schema='staged_native_sources_v1',
        sample=env['sample'],
        version=env['version'],
        species=env['species'],
        sex=env['sex'],
        reference=env['reference'],
        reference_manifest_sha256=env['reference_manifest_sha256'],
        policy=row['policy'],
        nuclear_order=order,
        separate_mt=new['separate_mt'],
        production_changed=False,
        note='Use each file only for its assigned contigs. Existing mitochondrial products remain separate.',
        contigs={},
    )
    for c in order:
        paths, summary, origin = (
            (result, new, 'staged_autosomal') if c in autos else (original, old, 'production')
        )
        counts = summary['contigs'][c]
        mapping['contigs'][c] = dict(
            origin=origin,
            vcf=paths['vcf'],
            csi=paths['csi'],
            records=counts['records'],
            records_sha256=counts['records_sha256'],
        )
    path = Path(out).resolve() / 'source_map.json'
    if path.exists():
        require(native.read_json(path) == mapping, 'Existing source map changed')
    else:
        native.atomic_json(path, mapping)
    return dict(result, source_map=str(path))
