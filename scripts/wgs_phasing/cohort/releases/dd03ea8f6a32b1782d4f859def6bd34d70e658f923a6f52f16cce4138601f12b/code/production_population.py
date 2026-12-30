#!/usr/bin/env python3
"""Population phase for one donor/chromosome, without changing caller genotypes.

Run: production_population.py --request request.json --out DIR --threads 4
The output is a complete chromosome product, including when population evidence
is held. Read/assembly composition is deliberately owned by the cohort composer.
"""
from __future__ import annotations

import argparse
from collections import Counter
import hashlib
from itertools import zip_longest
import json
from pathlib import Path
import sys
from types import SimpleNamespace

import pysam
from population_support import phase_helpers as core
from population_support import records

HERE = Path(__file__).resolve().parent
PRIOR = Path('/mnt/beegfs/home/b/WGS_Phasing_Finalization/Session02/runs')
HUMAN = Path('/mnt/beegfs/home/b/WGS_Cohort/resources/human')
JAR_SHA256 = '7319f4af9638be05c18dcc1bfb8fb41a58a09293507ebf0d54617d0e40df5a70'
CLINT = {'c6007', 'c6007b', 'clint', 'c0471', 's006007', 'mpantro1',
         'samn01920540', 'samn01920540_verus_clint'}


class PopulationHold(Exception):
    """A measured limitation of this population branch, not of the donor calls."""


def load(path):
    return json.loads(Path(path).read_text())


def dump(path, value):
    path = Path(path)
    temp = path.with_name(path.name + '.tmp')
    temp.write_text(json.dumps(value, indent=2, sort_keys=True, allow_nan=False) + '\n')
    temp.replace(path)


def file_stamp(path):
    p = Path(path).resolve()
    s = p.stat()
    return {'path': str(p), 'bytes': s.st_size, 'mtime_ns': s.st_mtime_ns}


def digest(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda: stream.read(1024*1024), b''):
            h.update(block)
    return h.hexdigest()


def snapshot_file(path, content=False):
    p = Path(path).resolve()
    if not p.is_file():
        return {'path': str(p), 'exists': False}
    result = {'exists': True, **file_stamp(p)}
    if content:
        result['sha256'] = digest(p)
    return result


def restart_binding(request, resolved, native, binding, held_reason, threads):
    """Bind only this execution's source files; absent resources remain explicit."""
    paths = {}
    def add(path, content=False, indexes=False):
        if path:
            paths[str(Path(path).resolve())] = content
            if indexes:
                for suffix in ('.csi', '.tbi'):
                    paths[str(Path(str(path)+suffix).resolve())] = False
    for field in ('caller', 'gvcf'):
        add(resolved.get(field), indexes=True)
    add(resolved['reference'])
    add(resolved['reference']+'.fai', content=True)
    add(resolved['reference_manifest'], content=True)
    a = resolved.get('artifacts', {})
    add(resolved.get('call_artifact') or a.get('call_artifact'), content=True)
    for field in ('panel_manifest', 'panel_metadata', 'panel_catalog'):
        add(a.get(field), content=True)
    add(a.get('panel_vcf'), indexes=True)
    for field in ('genetic_map', 'par1_map', 'par2_map'):
        add(a.get(field), content=True)
    if resolved.get('panel_model') == 'human':
        add(a.get('panel_vcf') or HUMAN/'panel.bcf', indexes=True)
        add(a.get('genetic_map') or HUMAN/'maps'/f"{resolved['chrom']}.gmap.gz", content=True)
    elif resolved.get('panel_model') in ('western', 'western_kevin'):
        catalog = a.get('panel_catalog')
        metadata = a.get('panel_manifest') or a.get('panel_metadata')
        if aliases_for(resolved) & {'c6007', 'c6007b', 'clint'}:
            catalog = catalog or PRIOR/'r09/jobs/clint_panels/outputs/clint_panels.json'
        if catalog:
            add(catalog, content=True)
            if Path(catalog).is_file():
                entry = load(catalog).get('chromosomes', {}).get(resolved['chrom'], {}).get('panels', {}).get(resolved['panel_model'], {})
                metadata = entry.get('metadata', metadata)
                add(entry.get('vcf'), indexes=True)
        elif not metadata:
            metadata = load(HERE/'population_support/panel_registry.json')['models'].get(resolved['panel_model'], {}).get(resolved['chrom'])
        if metadata:
            add(metadata, content=True)
            if Path(metadata).is_file():
                meta = load(metadata)
                add(meta.get('panel_file') or meta.get('vcf'), indexes=True)
                add(meta.get('genetic_map'), content=True)
    if binding:
        add(binding['panel'], indexes=True)
        add(binding['metadata_path'], content=True)
        add(binding['catalog'], content=True)
        add(binding['genetic_map'], content=True)
        if resolved['species'] == 'human' and resolved['chrom'] == native['x_contig'] and resolved.get('sex') == 'male':
            for name in ('PAR1', 'PAR2'):
                add(a.get(name.lower()+'_map') or HUMAN/'maps'/f'{name}.gmap.gz', content=True)
    if resolved.get('panel_model') in ('western', 'western_kevin'):
        add(a.get('beagle_jar') or HERE/'population_support/beagle/beagle.27Feb25.75f.jar', content=True)
    implementation = [Path(__file__), HERE/'population_support/phase_helpers.py',
                      HERE/'population_support/records.py', HERE/'population_support/panel_registry.json']
    return {'request': request, 'resolved_request': resolved, 'threads': threads,
            'panel_binding_hold': held_reason,
            'inputs': [snapshot_file(p, hashed) for p, hashed in sorted(paths.items())],
            'implementation': {str(p.resolve()): digest(p) for p in implementation}}


def reuse_completed(out, expected):
    saved = load(out/'artifact.json')
    if saved.get('status') != 'complete' or saved.get('binding') != expected or saved.get('request') != expected['request']:
        raise ValueError('Completed population request, inputs or implementation changed; use a new output/version')
    wanted = {'population': str(out/'population.vcf.gz'), 'population_index': str(out/'population.vcf.gz.csi')}
    if saved.get('outputs') != wanted or load(out/'request.json') != expected['resolved_request']:
        raise ValueError('Completed population output/request binding differs')
    if load(out/'population.json') != saved:
        raise ValueError('Completed population receipts disagree')
    observed = {key: snapshot_file(path, content=True) for key, path in wanted.items()}
    if saved.get('output_stamps') != observed or not all(x['exists'] for x in observed.values()):
        raise ValueError('Completed population output or index changed; do not reuse')
    return saved


def native_manifest(path):
    data = load(path)
    if data.get('mt_contig') is not None:
        return core.manifest(path)
    # A qualified nuclear-only FASTA can explicitly lack MT. This does not
    # create a mitochondrial reference or permit a population model for it.
    for name in ('species', 'nuclear_contigs', 'autosomes', 'x_contig', 'y_contig', 'par_intervals', 'lengths'):
        if name not in data:
            raise ValueError(f'Nuclear reference manifest lacks {name}')
    nuclear = data['nuclear_contigs']
    if (len(nuclear) != len(set(nuclear)) or any(c not in data['lengths'] for c in nuclear)
            or set(data['autosomes']) | {data['x_contig'], data['y_contig']} != set(nuclear)
            or len(data['autosomes']) != len(set(data['autosomes']))
            or set(data['autosomes']) & {data['x_contig'], data['y_contig']}
            or data['x_contig'] == data['y_contig']):
        raise ValueError('Invalid nuclear reference roles/dictionary')
    for contig, intervals in data['par_intervals'].items():
        if contig not in {data['x_contig'], data['y_contig']}:
            raise ValueError('PAR interval outside sex chromosomes')
        previous = 0
        for start, end in intervals:
            if not 0 <= start < end <= data['lengths'][contig] or start < previous:
                raise ValueError('Invalid nuclear reference PAR intervals')
            previous = end
    data['mt_contig'] = None
    return data


def path_value(value):
    if isinstance(value, dict):
        value = value.get('path') or value.get('vcf')
    return value


def resolve_calls(request):
    r = dict(request)
    artifact = r.get('call_artifact') or r.get('artifacts', {}).get('call_artifact')
    if artifact:
        doc = load(artifact)
        for field in ('sample', 'version', 'chrom', 'species', 'reference'):
            if doc.get(field) is not None and doc[field] != r[field]:
                raise ValueError(f'Call artifact {field} differs from request')
        if doc.get('reference_manifest_sha256') and doc['reference_manifest_sha256'] != hashlib.sha256(Path(r['reference_manifest']).read_bytes()).hexdigest():
            raise ValueError('Call artifact native reference manifest differs from request')
        out = doc.get('outputs', doc.get('products', {}))
        for field, aliases in [('caller', ('caller', 'normalized', 'vcf')), ('gvcf', ('gvcf',))]:
            if not r.get(field):
                r[field] = next((path_value(out[k]) for k in aliases if out.get(k)), None)
    if not r.get('caller'):
        raise ValueError('Supply caller or a call_artifact with outputs.caller')
    return r


def shard_text(source, chrom, sample, dest):
    """Keep literal caller fields; tabix extraction never reserializes floats."""
    source, dest = Path(source), Path(dest)
    if source.suffix in {'.bcf'}:
        raise ValueError('Caller/gVCF must be VCF, not BCF, to preserve original record text')
    records.header(source, sample)
    indexed = next((Path(str(source) + s) for s in ('.csi', '.tbi')
                    if Path(str(source) + s).is_file()), None)
    with dest.open('w') as out:
        if indexed:
            with pysam.TabixFile(str(source), index=str(indexed)) as tab:
                out.write('\n'.join(tab.header) + '\n')
                if chrom in tab.contigs:
                    for line in tab.fetch(chrom):
                        out.write(line + '\n')
        else:
            with records.text_open(source) as source_handle:
                for line in source_handle:
                    if line.startswith('#') or line.split('\t', 1)[0] == chrom:
                        out.write(line)
    # This also detects an unexpected/missing sample header in an empty shard.
    records.header(dest, sample)
    with pysam.VariantFile(str(dest)) as vf:
        if chrom not in vf.header.contigs:
            raise ValueError(f'Caller/gVCF header lacks native contig {chrom}')


def compress(source, destination):
    pysam.tabix_compress(str(source), str(destination), force=True)
    pysam.tabix_index(str(destination), preset='vcf', force=True, csi=True)


def aliases_for(r):
    a = r.get('artifacts', {})
    aliases = {r['sample'].casefold(), *(str(x).casefold() for x in a.get('target_aliases', []))}
    if aliases & {'c6007', 'c6007b', 'clint'}:
        aliases |= CLINT
    return aliases


def panel_binding(r, native):
    """Resolve explicit bindings or the finite, previously qualified catalog."""
    a, model, chrom = r.get('artifacts', {}), r.get('panel_model'), r['chrom']
    if model in (None, 'none'):
        raise PopulationHold('population_model_not_requested')
    if not a.get('identity_verified'):
        raise PopulationHold('target_alias_exclusion_not_verified')
    if model not in {'western', 'western_kevin', 'human'}:
        raise ValueError(f'Unsupported population model: {model}')
    if (model == 'human') != (r['species'] == 'human') or (model != 'human' and r['species'] != 'chimp'):
        raise ValueError('Population model/species mismatch')
    if model == 'western_kevin' and 'c8861' not in aliases_for(r):
        raise ValueError('western_kevin is the explicitly adopted C8861 policy only')
    if r['species'] == 'chimp' and chrom not in native['autosomes']:
        raise PopulationHold('no_qualified_chimp_population_panel_for_non_autosome')
    if chrom in {native['y_contig'], native['mt_contig']}:
        raise PopulationHold('population_phase_not_applicable_to_haploid_contig')
    if chrom == native['x_contig'] and r.get('sex') not in {'male', 'female'}:
        raise PopulationHold('sex_required_to_select_human_X_diploid_units')
    meta_path = a.get('panel_manifest') or a.get('panel_metadata')
    panel = a.get('panel_vcf')
    catalog_path = a.get('panel_catalog')
    catalog_entry = None
    if aliases_for(r) & {'c6007', 'c6007b', 'clint'}:
        catalog_path = catalog_path or str(PRIOR/'r09/jobs/clint_panels/outputs/clint_panels.json')
    if catalog_path:
        if not Path(catalog_path).is_file():
            raise PopulationHold(f'qualified_panel_catalog_unavailable:{catalog_path}')
        catalog = load(catalog_path)
        if catalog.get('target') and catalog['target'].casefold() not in aliases_for(r):
            raise PopulationHold('catalog_target_identity_mismatch')
        try:
            catalog_entry = catalog['chromosomes'][chrom]['panels'][model]
        except KeyError as e:
            raise PopulationHold('requested_model_or_contig_absent_from_catalog') from e
        panel, meta_path = catalog_entry['vcf'], catalog_entry['metadata']
    if r['species'] == 'chimp' and not meta_path:
        registry = load(HERE/'population_support/panel_registry.json')
        try:
            meta_path = registry['models'][model][chrom]
        except KeyError as e:
            raise PopulationHold('native_chromosome_absent_from_completed_panel_registry') from e
    if meta_path:
        if not Path(meta_path).is_file():
            raise PopulationHold(f'qualified_panel_metadata_unavailable:{meta_path}')
        meta = load(meta_path)
        declared = meta.get('panel_file') or meta.get('vcf')
        if panel and declared and Path(panel).resolve() != Path(declared).resolve():
            raise PopulationHold('panel_path_differs_from_qualified_metadata')
        panel = panel or declared
    else:
        meta = {}
    if r['species'] == 'human':
        panel = panel or str(HUMAN/'panel.bcf')
        genetic_map = a.get('genetic_map') or str(HUMAN/'maps'/f'{chrom}.gmap.gz')
    else:
        genetic_map = meta.get('genetic_map')
        if (meta.get('species') != 'chimp' or meta.get('assembly') != 'GCA_028858775.2'
                or meta.get('map_policy') != 'constant_1cM_per_Mb'
                or meta.get('construction') != 'sudmant_' + model
                or meta.get('contigs', {}).get(chrom) != native['lengths'][chrom]):
            raise PopulationHold('chimp_panel_metadata_not_native_qualified_model')
    if not panel or not Path(panel).is_file():
        raise PopulationHold(f'qualified_panel_unavailable:{panel}')
    if not any(Path(str(panel) + s).is_file() for s in ('.csi', '.tbi')):
        raise PopulationHold(f'qualified_panel_index_unavailable:{panel}')
    return {'panel': Path(panel), 'metadata_path': meta_path, 'metadata': meta,
            'genetic_map': genetic_map, 'catalog': catalog_path, 'catalog_entry': catalog_entry}


def prepare_panel(r, native, binding, out):
    """Check verified identities; remove exact aliases, never their relatives."""
    chrom = r['chrom']
    panel = binding['panel']
    meta = binding['metadata']
    with pysam.VariantFile(str(panel)) as vf:
        members = list(vf.header.samples)
        if len(members) != len(set(members)) or len(members) < 2:
            raise PopulationHold('panel_has_duplicate_or_too_few_individuals')
        if meta.get('samples') is not None and members != meta['samples']:
            raise PopulationHold('panel_header_and_metadata_membership_differ')
        if chrom not in vf.header.contigs or vf.header.contigs[chrom].length != native['lengths'][chrom]:
            raise PopulationHold('panel_header_and_native_contig_lengths_differ')
        if not {'AC', 'AN'} <= set(vf.header.info):
            raise PopulationHold('panel_lacks_AC_AN_for_observed_reference_markers')
    excluded = [name for name in members if name.casefold() in aliases_for(r)]
    kept = [name for name in members if name not in excluded]
    if len(kept) < 2:
        raise PopulationHold('fewer_than_two_panel_donors_after_target_exclusion')
    counts = Counter()
    if excluded:
        panel = out/'target_excluded_panel.vcf.gz'
        with pysam.VariantFile(str(binding['panel'])) as vf:
            vf.subset_samples(kept)
            with pysam.VariantFile(str(panel), 'wz', header=vf.header) as dest:
                for v in vf.fetch(chrom):
                    if len(v.alleles) != 2:
                        counts['nonbiallelic_after_exclusion'] += 1
                        continue
                    ac = an = 0
                    for name in kept:
                        gt = core.genotype(v, name)
                        if len(gt) != 2 or any(x not in (0, 1) for x in gt) or not v.samples[name].phased:
                            raise PopulationHold('retained_panel_contains_missing_or_unphased_genotypes')
                        ac += sum(gt)
                        an += 2
                    if not 0 < ac < an:
                        counts['monomorphic_after_exclusion'] += 1
                        continue
                    v.info['AC'], v.info['AN'] = (ac,), an
                    dest.write(v)
                    counts['retained'] += 1
        pysam.tabix_index(str(panel), preset='vcf', force=True, csi=True)
    return panel, {'source': str(binding['panel']), 'panel': str(panel), 'metadata': binding['metadata_path'],
                   'catalog': binding['catalog'], 'members': kept, 'excluded_exact_aliases': excluded,
                   'identity_source': r.get('artifacts', {}).get('identity_source'),
                   'target_aliases': sorted(aliases_for(r)), 'exclusion_counts': dict(counts),
                   'upstream_limitations': meta.get('limitations', [])}


def check_gvcf(args, reference, length):
    if args.gvcf is None:
        raise PopulationHold('gvcf_unavailable_for_validated_observed_reference_route')
    with pysam.VariantFile(str(args.gvcf)) as vf:
        if list(vf.header.samples) != [args.sample]:
            raise ValueError('gVCF has a different target sample')
        if vf.header.contigs[args.contig].length != length:
            raise ValueError('gVCF/reference contig lengths differ')
        previous = -1
        covered_end = reference_end = 0
        for v in vf:
            if v.contig != args.contig or v.start < previous:
                raise ValueError('gVCF must be sorted and chromosome-local')
            previous = v.start
            block = core.reference_block(v)
            if v.start < reference_end or (block and v.start < covered_end):
                raise ValueError('Ambiguous overlapping gVCF reference-confidence blocks')
            covered_end = max(covered_end, v.stop)
            if block:
                reference_end = max(reference_end, v.stop)
            if v.stop > length or reference.fetch(v.contig, v.start, v.start+len(v.ref)).upper() != v.ref.upper():
                raise ValueError(f'gVCF REF/interval differs from native reference at {v.contig}:{v.pos}')


def native_panel_check(args, reference):
    """Reuse the established chimp per-chromosome reference-panel assertions."""
    counts = Counter()
    previous = 0
    with pysam.VariantFile(str(args.panel)) as vf:
        for v in vf.fetch(args.contig):
            if (v.pos <= previous or len(v.alleles) != 2 or
                    any(len(a) != 1 or a.upper() not in 'ACGT' for a in v.alleles)):
                raise PopulationHold('chimp_panel_not_unique_sorted_biallelic_SNPs')
            previous = v.pos
            if set(v.filter) - {'PASS'} or reference.fetch(v.contig, v.start, v.stop).upper() != v.ref.upper():
                raise PopulationHold('chimp_panel_FILTER_or_native_REF_mismatch')
            ac = 0
            for sample in vf.header.samples:
                gt = core.genotype(v, sample)
                if len(gt) != 2 or any(x not in (0, 1) for x in gt) or not v.samples[sample].phased:
                    raise PopulationHold('chimp_panel_missing_or_unphased_genotypes')
                ac += sum(gt)
            declared = v.info.get('AC')
            if isinstance(declared, tuple):
                declared = declared[0] if len(declared) == 1 else None
            if declared != ac or v.info.get('AN') != len(vf.header.samples) * 2:
                raise PopulationHold('chimp_panel_AC_AN_mismatch')
            counts['markers'] += 1
    if not counts['markers']:
        raise PopulationHold('panel_contains_no_native_markers')
    return dict(counts)


def infer(r, args, native, binding, units, out, commands):
    with pysam.FastaFile(str(args.reference)) as reference:
        check_gvcf(args, reference, native['lengths'][args.contig])
        panel_checks = native_panel_check(args, reference) if r['species'] == 'chimp' else {'reused_qualified_human_panel': True}
        targets, expected, _, inputs = core.write_target(args, commands, units, reference)
    exclusions = core.variant_exclusions(args)
    assigned = {}
    metrics = []
    a = r.get('artifacts', {})
    for name, start, end in units:
        region = f'{args.contig}:{start+1}-{end}'
        pop_input, aux = core.population_input(args, commands, targets[name], name, start, end, exclusions)
        shared = out/f'{name}.shared.bcf'
        commands.run([args.bcftools, 'isec', '--collapse', 'none', '--nfiles', '2', '--write', '1',
                      '--regions', region, '--output-type', 'b', '--output', shared, pop_input, args.panel])
        core.index(args, commands, shared)
        counts = Counter()
        with pysam.VariantFile(str(shared)) as vf:
            for v in vf:
                counts['records'] += 1
                counts['heterozygotes'] += core.heterozygous(core.genotype(v, args.sample))
        metric = {'unit': name, 'region': region, 'shared': dict(counts), 'auxiliary': aux}
        if counts['heterozygotes'] < 2:
            metric['held_reason'] = 'fewer_than_two_exact_panel_matching_heterozygotes'
            metrics.append(metric)
            continue
        if r['species'] == 'chimp':
            jar = Path(a.get('beagle_jar') or HERE/'population_support/beagle/beagle.27Feb25.75f.jar')
            if not jar.is_file():
                raise PopulationHold(f'validated_Beagle_jar_unavailable:{jar}')
            if hashlib.sha256(jar.read_bytes()).hexdigest() != JAR_SHA256:
                raise ValueError('Beagle JAR differs from the validated fixed build')
            gt = out/f'{name}.beagle_input.vcf.gz'
            ref = out/f'{name}.beagle_panel.vcf.gz'
            commands.run([args.bcftools, 'view', '-Oz', '-o', gt, shared])
            commands.run([args.bcftools, 'view', '-r', region, '-Oz', '-o', ref, args.panel])
            genetic_map = out/f'{name}.beagle.map'
            length = native['lengths'][args.contig]
            genetic_map.write_text(f'{args.contig}\tstart\t0\t1\n{args.contig}\tend\t{(length-1)/1e6:.12g}\t{length}\n')
            prefix = out/f'{name}.beagle'
            tmp = out/'java_tmp'
            tmp.mkdir(exist_ok=True)
            commands.run([a.get('java', 'java'), '-Xmx16g', f'-Djava.io.tmpdir={tmp}', '-jar', jar,
                          f'gt={gt}', f'ref={ref}', f'map={genetic_map}', f'chrom={region}', f'out={prefix}',
                          'impute=false', f'nthreads={args.threads}', 'seed=42'])
            phased = Path(str(prefix)+'.vcf.gz')
            metric['engine'] = 'Beagle5.5_27Feb25.75f'
            metric['jar_sha256'] = JAR_SHA256
        else:
            genetic_map = (a.get(name.lower()+'_map') or str(HUMAN/'maps'/f'{name}.gmap.gz')) if name.startswith('PAR') else binding['genetic_map']
            if not genetic_map or not Path(genetic_map).is_file():
                raise PopulationHold(f'qualified_native_human_map_unavailable:{genetic_map}')
            phased = out/f'{name}.shapeit.bcf'
            commands.run([a.get('phase_common', 'phase_common'), '--input', shared, '--reference', args.panel,
                          '--map', genetic_map, '--region', region, '--thread', args.threads,
                          '--output', phased, '--log', out/f'{name}.shapeit.log'])
            metric['engine'] = 'SHAPEIT5_phase_common'
            metric['genetic_map'] = str(genetic_map)
        core.index(args, commands, phased)
        found, qc = core.phased_assignments(phased, args.sample, expected, 'POPULATION', name, expected_input=shared)
        # Auxiliary 0/0 markers are checked above but can never receive phase.
        assigned.update(core.remove_singletons(found))
        metric['inference'] = dict(qc)
        metrics.append(metric)
    return assigned, {'input': dict(inputs), 'panel_checks': panel_checks, 'units': metrics}


def emit(master, destination, chrom, sample, population, target):
    eligible = target[1]
    first = {}
    for key, (_, block) in population.items():
        if (key[1], key[2].upper(), key[3][0].upper()) in eligible:
            first[block] = min(first.get(block, key[1]), key[1])
    assigned = {(k[1], k[2].upper(), k[3][0].upper()): (first[block], gt[0], 'POPULATION')
                for k, (gt, block) in population.items()
                if (k[1], k[2].upper(), k[3][0].upper()) in eligible}
    # Removing equivalent duplicate representations can leave a singleton.
    sizes = Counter(v[0] for v in assigned.values())
    assigned = {k: v for k, v in assigned.items() if sizes[v[0]] >= 2}
    plain = destination.with_suffix('').with_suffix('.vcf')
    records.write_candidate(master, plain, chrom, sample, assigned, eligible)
    temp = plain.with_name('population_header.vcf')
    with plain.open() as src, temp.open('w') as dst:
        for line in src:
            dst.write('##WGS_phase_product=population\n' if line == '##WGS_phase_product=anchored_composite\n' else line)
    temp.replace(plain)
    compress(plain, destination)
    plain.unlink()
    count = 0
    for left, right in zip_longest(records.rows(master, chrom), records.rows(destination, chrom)):
        if left is None or right is None or left[:8] != right[:8]:
            raise ValueError('Population output changed caller record, order, INFO or FILTER')
        lf, rf = records.fmt(left), records.fmt(right)
        if sorted(records.alleles(lf['GT'])) != sorted(records.alleles(rf['GT'])):
            raise ValueError('Population output changed caller genotype/dosage/ploidy/missingness')
        for key in lf:
            if key not in records.PHASE and lf[key] != rf.get(key):
                raise ValueError(f'Population output changed caller FORMAT/{key}')
        count += 1
    return {'records': count, 'phased_heterozygotes': len(assigned), 'phase_blocks': len(set(v[0] for v in assigned.values())),
            'genotype_changes': 0, 'nonphase_record_changes': 0}


def run(request, out, threads):
    r = resolve_calls(request)
    for field in ('sample', 'version', 'species', 'reference', 'reference_manifest', 'chrom'):
        if not r.get(field):
            raise ValueError(f'Request lacks {field}')
    if threads < 1:
        raise ValueError('threads must be positive')
    out = Path(out).resolve()
    out.mkdir(parents=True, exist_ok=True)
    native = native_manifest(r['reference_manifest'])
    chrom = r['chrom']
    if native['species'] != r['species'] or chrom not in native['lengths']:
        raise ValueError('Request species/contig differs from native reference manifest')
    binding, binding_hold = None, None
    try:
        binding = panel_binding(r, native)
    except PopulationHold as exc:
        binding_hold = str(exc)
    initial = restart_binding(request, r, native, binding, binding_hold, threads)
    if (out/'artifact.json').exists():
        return reuse_completed(out, initial)
    dump(out/'request.json', r)
    with pysam.FastaFile(r['reference']) as fasta:
        if dict(zip(fasta.references, fasta.lengths)) != native['lengths']:
            raise ValueError('Reference FASTA and manifest dictionaries differ')
    master = out/'caller.vcf'
    shard_text(r['caller'], chrom, r['sample'], master)
    with pysam.VariantFile(str(master)) as vf:
        if vf.header.contigs[chrom].length != native['lengths'][chrom]:
            raise ValueError('Caller/header and native contig lengths differ')
    ref = records.Reference(r['reference'], chrom)
    try:
        target = records.target_index(master, chrom, ref)
    finally:
        ref.file.close()
    gvcf = None
    if r.get('gvcf'):
        if Path(r['gvcf']).is_file():
            plain = out/'gvcf.vcf'
            shard_text(r['gvcf'], chrom, r['sample'], plain)
            gvcf = out/'gvcf.vcf.gz'
            compress(plain, gvcf)
            plain.unlink()
    a = r.get('artifacts', {})
    args = SimpleNamespace(sample=r['sample'], contig=chrom, reference=Path(r['reference']),
                           reference_manifest=Path(r['reference_manifest']), sex=r.get('sex', 'male'),
                           vcf=master, gvcf=gvcf, outdir=out, threads=threads,
                           bcftools=a.get('bcftools', 'bcftools'), aux_min_gq=20,
                           aux_min_mac=5 if r['species'] == 'human' else 1)
    commands = core.Commands(out/'commands.log')
    phase, metric = {}, {}
    receipt = {k: r.get(k) for k in ('sample', 'version', 'species', 'chrom', 'panel_model')}
    receipt.update(schema='production_population_v1', request=request, status='complete', population_status='unavailable', held_reason=None,
                   reference=r['reference'], reference_manifest=r['reference_manifest'],
                   reference_manifest_sha256=hashlib.sha256(Path(r['reference_manifest']).read_bytes()).hexdigest(),
                   inputs={'caller': file_stamp(r['caller']), 'gvcf': file_stamp(r['gvcf']) if r.get('gvcf') and Path(r['gvcf']).is_file() else None})
    try:
        if binding_hold:
            raise PopulationHold(binding_hold)
        args.panel, receipt['panel'] = prepare_panel(r, native, binding, out)
        units = core.read_units(args, native['lengths'][chrom])
        if not units:
            raise PopulationHold('no_qualified_diploid_population_units')
        phase, metric = infer(r, args, native, binding, units, out, commands)
        receipt['population_status'] = 'phased' if phase else 'no_shared_phase'
    except PopulationHold as exc:
        phase = {}
        receipt['population_status'] = 'held'
        receipt['held_reason'] = str(exc)
    destination = out/'population.vcf.gz'
    receipt['validation'] = emit(master, destination, chrom, r['sample'], phase, target)
    receipt['metrics'] = metric
    receipt['settings'] = {'aux_min_gq': 20, 'aux_min_depth': 1, 'aux_min_mac': args.aux_min_mac,
                           'seed': 42 if r['species'] == 'chimp' else None, 'threads': threads,
                           'impute': False, 'map_policy': 'constant_1cM_per_Mb' if r['species'] == 'chimp' else 'qualified_native_human_maps'}
    receipt['outputs'] = {'population': str(destination), 'population_index': str(destination)+'.csi'}
    receipt['commands'] = commands.commands
    if restart_binding(request, r, native, binding, binding_hold, threads) != initial:
        raise ValueError('Population inputs or implementation changed during execution; output not published')
    receipt['binding'] = initial
    receipt['output_stamps'] = {key: snapshot_file(path, content=True) for key, path in receipt['outputs'].items()}
    dump(out/'population.json', receipt)
    dump(out/'artifact.json', receipt)
    return receipt


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--request', type=Path, required=True)
    p.add_argument('--out', type=Path, required=True)
    p.add_argument('--threads', type=int, default=4)
    args = p.parse_args()
    try:
        result = run(load(args.request), args.out, args.threads)
    except Exception as exc:
        args.out.mkdir(parents=True, exist_ok=True)
        dump(args.out/'population_failure.json', {'status': 'failed', 'error': str(exc), 'type': type(exc).__name__})
        raise
    print(json.dumps({'status': result['status'], 'population_status': result['population_status'],
                      'artifact': str(args.out.resolve()/'artifact.json')}))


if __name__ == '__main__':
    main()
