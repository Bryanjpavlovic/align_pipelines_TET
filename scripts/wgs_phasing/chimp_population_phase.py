#!/usr/bin/env python3
"""Add native chimp autosomal population phase to completed native call products.

The existing physical-phase VCF is verified against the complete caller VCF and
copied unchanged. Neither mapping, calling, physical phasing nor haplotagging is
repeated. Only exact panel-matching genotypes receive statistical phase.
"""
import argparse
from collections import Counter
import itertools
import json
import math
import hashlib
from pathlib import Path
import shutil

import pysam
import cohort_phase_variants as core


def cli():
    p = argparse.ArgumentParser(description=__doc__)
    for name in ('vcf', 'gvcf', 'reads', 'reference', 'reference-manifest',
                 'panel', 'map', 'panel-metadata', 'outdir'):
        p.add_argument('--' + name, type=Path, required=True,
                       dest='genetic_map' if name == 'map' else name.replace('-', '_'))
    p.add_argument('--contig', required=True)
    p.add_argument('--sample', required=True)
    p.add_argument('--sex', choices=('male', 'female'), required=True)
    p.add_argument('--threads', type=int, default=4)
    p.add_argument('--bcftools', default='bcftools')
    p.add_argument('--beagle-jar', type=Path,
                   default=Path(__file__).resolve().parents[2] / 'share/beagle/beagle.27Feb25.75f.jar')
    p.add_argument('--java', default='java')
    p.add_argument('--java-memory-gb', type=int, default=16)
    p.add_argument('--aux-min-gq', type=int, default=20)
    p.add_argument('--aux-min-mac', type=int, default=1,
                   help='Minimum panel minor-allele count for auxiliary observed 0/0 markers; default 1 includes all polymorphic panel SNPs')
    return p.parse_args()


def check_reference_inputs(args, data, reference):
    if dict(zip(reference.references, reference.lengths)) != data['lengths']:
        raise ValueError('FASTA/reference-manifest dictionaries differ')
    if data['species'] != 'chimp' or args.contig not in data['autosomes']:
        raise ValueError('This extension supports native chimp autosomes only; retain existing X/Y products')
    for path in (args.vcf, args.gvcf, args.reads):
        with pysam.VariantFile(str(path)) as vcf:
            if list(vcf.header.samples) != [args.sample]:
                raise ValueError(f'Unexpected sample in {path}')
            if args.contig not in vcf.header.contigs or vcf.header.contigs[args.contig].length != data['lengths'][args.contig]:
                raise ValueError(f'Missing or incompatible native contig length in {path}')
    # gVCF reference anchors must agree with this FASTA before any 0/0 blocks
    # are used; an absent VCF record is never assumed homozygous reference.
    with pysam.VariantFile(str(args.gvcf)) as gvcf:
        previous = -1
        covered_end = reference_end = 0
        for record in gvcf:
            if record.contig != args.contig or record.start < previous:
                raise ValueError('gVCF must contain only the requested chromosome in coordinate order')
            previous = record.start
            is_reference = core.reference_block(record)
            if record.start < reference_end or (is_reference and record.start < covered_end):
                raise ValueError('Overlapping gVCF reference-confidence records are ambiguous')
            covered_end = max(covered_end, record.stop)
            if is_reference:
                reference_end = max(reference_end, record.stop)
            if (record.stop > data['lengths'][args.contig] or
                    reference.fetch(record.contig, record.start, record.start + len(record.ref)).upper() != record.ref.upper()):
                raise ValueError(f'gVCF REF or interval does not match native FASTA at {record.contig}:{record.pos}')


def check_panel(args, data, reference):
    meta = json.loads(args.panel_metadata.read_text())
    if (meta.get('species') != 'chimp' or meta.get('assembly') != 'GCA_028858775.2' or
            meta.get('construction') not in {'four_subspecies_exact_allele_intersection', 'released_subspecies_panel'} or
            meta.get('map_policy') != 'constant_1cM_per_Mb'):
        raise ValueError('Panel metadata does not identify the qualified native chimp construction/map')
    if meta['construction'] == 'released_subspecies_panel' and meta.get('selected_population') not in {
            'western_chimpanzee', 'eastern_chimpanzee', 'central_chimpanzee', 'nigerian_chimpanzee'}:
        raise ValueError('Released subspecies panel lacks a supported population identifier')
    if meta.get('contigs', {}).get(args.contig) != data['lengths'][args.contig]:
        raise ValueError('Panel metadata/native contig lengths differ')
    counts = Counter()
    with pysam.VariantFile(str(args.panel)) as panel:
        samples = list(panel.header.samples)
        if samples != meta.get('samples') or len(samples) != len(set(samples)) or args.sample in samples:
            raise ValueError('Panel samples differ from metadata, are duplicated, or include the target')
        if len(samples) < 2:
            raise ValueError('Panel has fewer than two donors')
        if panel.header.contigs[args.contig].length != data['lengths'][args.contig]:
            raise ValueError('Panel header/native contig lengths differ')
        previous = -1
        for record in panel.fetch(args.contig):
            if (record.pos <= previous or len(record.alleles) != 2 or
                    any(len(a) != 1 or a.upper() not in 'ACGT' for a in record.alleles)):
                raise ValueError('Qualified panel must contain sorted, unique-position, biallelic SNPs')
            previous = record.pos
            if set(record.filter.keys()) - {'PASS'}:
                raise ValueError('Qualified panel contains explicitly failed markers')
            if reference.fetch(args.contig, record.start, record.stop).upper() != record.ref.upper():
                raise ValueError(f'Panel REF mismatch at {args.contig}:{record.pos}')
            ac = 0
            for sample in samples:
                call = record.samples[sample]
                gt = core.genotype(record, sample)
                if len(gt) != 2 or any(a not in (0, 1) for a in gt) or not call.phased:
                    raise ValueError(f'Panel has incomplete/unphased/nonbiallelic GT at {args.contig}:{record.pos}')
                ac += sum(gt)
            declared_ac = record.info.get('AC')
            declared_ac = declared_ac[0] if isinstance(declared_ac, tuple) and len(declared_ac) == 1 else declared_ac
            if record.info.get('AN') != 2 * len(samples) or declared_ac != ac:
                raise ValueError('Panel AC/AN do not match the actual retained genotypes')
            counts['markers'] += 1
            counts['auxiliary_eligible_markers'] += int(min(ac, 2 * len(samples) - ac) >= args.aux_min_mac)
    # These maps are an explicit model assumption, not observed chimp crossovers.
    rows = []
    with args.genetic_map.open() as handle:
        for line in handle:
            fields = line.split()
            if not fields or fields[0].lower() in {'pos', 'position'}:
                continue
            if len(fields) != 3:
                raise ValueError('Expected SHAPEIT map columns: pos chr cM')
            pos, chrom, cm = int(fields[0]), fields[1], float(fields[2])
            if chrom != args.contig or not math.isfinite(cm):
                raise ValueError('Map chromosome or genetic distance invalid')
            rows.append((pos, cm))
    if len(rows) < 2 or rows[0][0] != 1 or rows[-1][0] != data['lengths'][args.contig]:
        raise ValueError('Constant map must cover the full native contig')
    for (p0, c0), (p1, c1) in zip(rows, rows[1:]):
        if p1 <= p0 or not math.isclose(c1 - c0, (p1 - p0) / 1e6, rel_tol=1e-7, abs_tol=1e-8):
            raise ValueError('Map does not implement the declared constant 1cM/Mb model')
    return meta, dict(counts)


def panel_identity(args, shared):
    """Observed concordance only: no genotype imputation and no ancestry claim."""
    counts = {}
    with pysam.VariantFile(str(args.panel)) as panel, pysam.VariantFile(str(shared)) as target:
        counts = {sample: Counter() for sample in panel.header.samples}
        candidates = panel.fetch(args.contig)
        candidate = next(candidates, None)
        for record in target:
            while candidate is not None and candidate.pos < record.pos:
                candidate = next(candidates, None)
            if candidate is None or core.key(candidate) != core.key(record):
                raise ValueError('Identity marker is not an exact member of the qualified panel')
            gt = core.genotype(record, args.sample)
            for sample, row in counts.items():
                ref_gt = core.genotype(candidate, sample)
                row['joint_called_markers'] += 1
                row['matching_genotypes'] += int(core.same_genotype(gt, ref_gt))
                row['ibs0'] += int(not set(gt) & set(ref_gt))
                if core.heterozygous(gt):
                    row['target_heterozygotes'] += 1
                    row['matching_at_target_heterozygotes'] += int(core.same_genotype(gt, ref_gt))
    result = []
    for sample, row in counts.items():
        n, hets = row['joint_called_markers'], row['target_heterozygotes']
        result.append({'reference_sample': sample, **dict(row),
                       'genotype_concordance': row['matching_genotypes'] / n if n else None,
                       'concordance_at_target_heterozygotes': row['matching_at_target_heterozygotes'] / hets if hets else None})
    return {'method': 'Exact shared observed target genotypes, including confident gVCF 0/0 auxiliary markers; unweighted diagnostic, not a calibrated identity or ancestry classifier',
            'reference_comparisons': result}


def physical_assignments(args, expected, units, duplicated):
    """Validate every reused read record; retain only its existing READ phase."""
    assignments, counts = {}, Counter()
    with pysam.VariantFile(str(args.vcf)) as master, pysam.VariantFile(str(args.reads)) as reads:
        declaration = [r.value for r in reads.header.records if r.key == 'WGS_phase_contig']
        if declaration != [args.contig]:
            raise ValueError('Existing read product lacks the requested chromosome declaration')
        for original, record in itertools.zip_longest(master, reads):
            if (original is None or record is None or core.key(original) != core.key(record) or
                    not core.same_genotype(core.genotype(original, args.sample), core.genotype(record, args.sample))):
                raise ValueError('Read-phase input does not exactly match every master record and genotype')
            gt, k = core.genotype(record, args.sample), core.key(record)
            status = record.samples[args.sample].get('PHS')
            counts[status or 'MISSING_PHS'] += 1
            if status is None or status == 'POPULATION':
                raise ValueError('Expected a physical-only product with PHS annotations')
            if status == 'READ':
                ps = record.samples[args.sample].get('PS')
                if (k not in expected or not core.heterozygous(gt) or not record.samples[args.sample].phased or
                        ps is None or core.reason(original, args.sample, units, original.pos in duplicated) != 'UNPHASED'):
                    raise ValueError('Invalid or ineligible READ phase in reused physical product')
                assignments[k] = (gt, (args.contig, int(ps)))
            elif core.heterozygous(gt) and record.samples[args.sample].phased:
                raise ValueError('Unexpected phased heterozygote outside READ status')
    if len(core.remove_singletons(assignments)) != len(assignments):
        raise ValueError('Existing physical product contains singleton phase sets')
    return assignments, dict(counts)


def run(args):
    if args.threads < 1 or args.java_memory_gb < 1 or args.aux_min_gq < 0 or args.aux_min_mac < 1:
        raise ValueError('Invalid thread, genotype-confidence or allele-count setting')
    if any('/' in value or value in {'.', '..'} for value in (args.sample, args.contig)):
        raise ValueError('Sample and chromosome must be plain identifiers')
    for name in ('vcf', 'gvcf', 'reads', 'reference', 'reference_manifest', 'panel', 'genetic_map', 'panel_metadata', 'beagle_jar'):
        if not getattr(args, name).is_file():
            raise ValueError(f'Missing {name}: {getattr(args, name)}')
    inputs = {getattr(args, name).resolve() for name in ('vcf', 'gvcf', 'reads', 'panel')}
    for product in ('phased', 'population', 'reads'):
        if (args.outdir / f'{args.sample}.{args.contig}.{product}.vcf.gz').resolve() in inputs:
            raise ValueError('Output directory must not overwrite input products')
    args.outdir.mkdir(parents=True, exist_ok=True)
    prefix = f'{args.sample}.{args.contig}'
    commands = core.Commands(args.outdir / f'{prefix}.population_commands.log')
    java_tmp = args.outdir.resolve() / 'java_tmp'
    java_tmp.mkdir(exist_ok=True)
    data = core.manifest(args.reference_manifest)
    with pysam.FastaFile(str(args.reference)) as reference:
        check_reference_inputs(args, data, reference)
        panel_meta, panel_counts = check_panel(args, data, reference)
        units = core.read_units(args, reference.get_reference_length(args.contig))
        targets, expected, duplicated, counts = core.write_target(args, commands, units, reference)
    physical, read_statuses = physical_assignments(args, expected, units, duplicated)
    population, unit_metrics = {}, []
    exclusions = core.variant_exclusions(args)
    for name, start, end in units:
        region = f'{args.contig}:{start + 1}-{end}'
        eligible = targets[name]
        pop_input, aux = core.population_input(args, commands, eligible, name, start, end, exclusions)
        aux['policy'] = ('Only explicit confident diploid reference blocks; polymorphic panel SNPs meeting the declared auxiliary MAC minimum; exclude raw and normalized variant spans; no missing-to-reference fill; auxiliary sites absent from complete final variant products')
        shared = args.outdir / f'{prefix}.{name}.panel_shared.bcf'
        commands.run([args.bcftools, 'isec', '--collapse', 'none', '--nfiles', '2', '--write', '1',
                      '--regions', region, '--output-type', 'b', '--output', shared, pop_input, args.panel])
        core.index(args, commands, shared)
        shared_counts = Counter()
        with pysam.VariantFile(str(shared)) as source:
            for record in source:
                shared_counts['records'] += 1
                shared_counts['heterozygotes'] += int(core.heterozygous(core.genotype(record, args.sample)))
        metric = {'unit': name, 'region': region, 'genetic_map': str(args.genetic_map),
                  'exact_panel_intersection': dict(shared_counts), 'auxiliary_reference_markers': aux,
                  'panel_identity_diagnostics': panel_identity(args, shared)}
        if shared_counts['heterozygotes'] >= 2:
            beagle_input = args.outdir / f'{prefix}.{name}.beagle_input.vcf.gz'
            commands.run([args.bcftools, 'view', '-Oz', '-o', beagle_input, shared])
            # Beagle accepts VCF/bref3, not BCF. Retain only this contig and do
            # not use the optional imputation mode to add any unobserved calls.
            beagle_panel = args.outdir / f'{prefix}.{name}.beagle_panel.vcf.gz'
            commands.run([args.bcftools, 'view', '-r', region, '-Oz', '-o', beagle_panel, args.panel])
            beagle_map = args.outdir / f'{prefix}.{name}.beagle.map'
            length = data['lengths'][args.contig]
            beagle_map.write_text(f'{args.contig}\tstart\t0\t1\n{args.contig}\tend\t{(length-1)/1e6:.12g}\t{length}\n')
            beagle_output = args.outdir / f'{prefix}.{name}.beagle'
            phased = Path(str(beagle_output) + '.vcf.gz')
            commands.run([args.java, f'-Xmx{args.java_memory_gb}g', f'-Djava.io.tmpdir={java_tmp}',
                          '-jar', args.beagle_jar, f'gt={beagle_input}', f'ref={beagle_panel}',
                          f'map={beagle_map}', f'chrom={region}', f'out={beagle_output}',
                          'impute=false', f'nthreads={args.threads}', 'seed=42'])
            core.index(args, commands, phased)
            assigned, inferred = core.phased_assignments(phased, args.sample, expected, 'POPULATION', name,
                                                        expected_input=shared)
            population.update(core.remove_singletons(assigned))
            metric['beagle'] = dict(inferred)
        else:
            metric['population_phase_skip_reason'] = 'fewer than two exact panel-matching eligible heterozygotes'
        unit_metrics.append(metric)
    residual = core.remove_singletons({k: v for k, v in physical.items() if k not in population})
    pop_product = {k: (gt, ('POPULATION', block), 'POPULATION') for k, (gt, block) in population.items()}
    composite = dict(pop_product)
    composite.update({k: (gt, ('READ', block), 'READ') for k, (gt, block) in residual.items()})
    products = {}
    for product, assignments in (('population', pop_product), ('composite', composite)):
        path, statuses = core.emit_product(args, commands, units, duplicated, assignments, product)
        if sum(statuses.values()) != counts['input_records']:
            raise ValueError('Output record count differs from master')
        products[product] = {'vcf': str(path), 'records': sum(statuses.values()), 'status_counts': statuses}
    read_output = args.outdir / f'{prefix}.reads.vcf.gz'
    if args.reads.resolve() == read_output.resolve():
        raise ValueError('Output directory must not overwrite input products')
    shutil.copyfile(args.reads, read_output)
    core.index(args, commands, read_output)
    products['read'] = {'vcf': str(read_output), 'records': sum(read_statuses.values()),
                        'status_counts': read_statuses, 'reused_unchanged': True, 'source': str(args.reads)}
    metrics = {'sample': args.sample, 'contig': args.contig, 'species': 'chimp', 'sex_for_ploidy': args.sex,
               'reference_manifest': str(args.reference_manifest), 'reference': str(args.reference),
               'input_vcf': str(args.vcf), 'input_gvcf': str(args.gvcf), 'input_counts': dict(counts),
               'population_phase_available': True, 'population_phase_qualified_scope': 'exact shared autosomal SNPs',
               'panel': str(args.panel), 'panel_metadata': panel_meta, 'panel_counts': panel_counts,
               'genetic_map': str(args.genetic_map), 'map_policy': 'constant_1cM_per_Mb',
               'population_tool': 'Beagle 5.5 beagle.27Feb25.75f.jar',
               'population_tool_jar_sha256': hashlib.sha256(args.beagle_jar.read_bytes()).hexdigest(),
               'population_tool_reason': 'Installed SHAPEIT5 5.1.1 rejects fewer than 50 total samples; native western panel has 11 donors. Beagle supports fixed phased reference inference at this size and was execution-tested with 10 donors plus one held-out target. No comparative accuracy superiority is claimed.',
               'read_evidence_policy': core.POLICY, 'physical_phase_reused_unchanged': str(args.reads),
               'units': unit_metrics, 'products': products, 'population': core.block_summary(population),
               'read': core.block_summary(physical), 'composite_read_only': core.block_summary(residual),
               'population_read_comparison': core.overlap_summary(population, physical),
               'read_phased_hets_without_population_phase': sum(k not in population for k in physical),
               'read_phased_hets_left_unphased_in_composite': sum(k not in population and k not in residual for k in physical),
               'commands': commands.commands,
               'limitations': ['Small published chimp reference; no truth-based accuracy measured',
                               'Constant recombination model is not an empirical chimp genetic map',
                               'Only released panel loci are represented; absent panel records are never reference genotypes',
                               'Population and read phase sets have arbitrary orientation; no parental labels',
                               'No caller GT changes or new imputed variants; physical VCF and haplotagged BAM remain unchanged']}
    payload = json.dumps(metrics, indent=2) + '\n'
    (args.outdir / f'{prefix}.phase_metrics.json').write_text(payload)
    (args.outdir / f'{prefix}.phase.json').write_text(payload)
    return metrics


if __name__ == '__main__':
    run(cli())
