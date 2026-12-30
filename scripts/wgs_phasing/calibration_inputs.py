"""Resolve existing native donor products; inspect headers without scanning BAMs."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path


def required(path):
    path = Path(path).expanduser().resolve()
    if not path.is_file() or not path.stat().st_size:
        raise ValueError(f'Missing calibration input: {path}')
    if not path.is_relative_to('/mnt/beegfs'):
        raise ValueError(f'Calibration data must be on shared BeeGFS: {path}')
    return path


def index_for(path):
    for suffix in ('.csi', '.tbi'):
        candidate = Path(str(path) + suffix)
        if candidate.is_file() and candidate.stat().st_size:
            return required(candidate)
    raise ValueError(f'Missing VCF/BCF index: {path}')


def variant_header(path, sample, chrom, length):
    import pysam
    path = required(path)
    index = index_for(path)
    with pysam.VariantFile(str(path), index_filename=str(index)) as reader:
        if sample is not None and list(reader.header.samples) != [sample]:
            raise ValueError(f'Expected only {sample} in {path}')
        if chrom not in reader.header.contigs:
            raise ValueError(f'Missing {chrom} in header: {path}')
        declared = reader.header.contigs[chrom].length
        if declared is not None and declared != length:
            raise ValueError(f'Reference length differs at {chrom}: {path}')
        if 'GT' not in reader.header.formats:
            raise ValueError(f'Missing GT declaration: {path}')
        # Opening an iterator validates the index without decoding the chromosome.
        reader.fetch(chrom, 0, min(1, length))
        samples = list(reader.header.samples)
    return str(path), str(index), samples


def build_donor_plan(cohort_root, repo):
    root, repo = Path(cohort_root).resolve(), Path(repo).resolve()
    quality = required(root / 'quality_assessment/WGS_quality_summary.json')
    quality_data = json.loads(quality.read_text())
    if quality_data.get('status') != 'complete_requested_qc' or quality_data.get('missing_checks'):
        raise ValueError(f'Existing donor quality assessment is incomplete: {quality}')
    definitions = [('H20961', 'human', 22, ['H20961', '20961']),
                   ('C8861', 'chimp', 23, ['C8861', '8861', 'NS08860', 'NS05224'])]
    rows = []
    for sample, species, expected_count, aliases in definitions:
        entry = quality_data.get('samples', {}).get(sample, {})
        if entry.get('sample') != sample or entry.get('species') != species:
            raise ValueError(f'Quality report does not identify {sample}/{species}')
        reference_dir = root / 'references' / species
        reference = required(reference_dir / 'reference.fa')
        required(str(reference) + '.fai')
        manifest_path = required(reference_dir / 'reference_manifest.json')
        manifest = json.loads(manifest_path.read_text())
        chromosomes = manifest.get('autosomes', [])
        if (manifest.get('species') != species or len(chromosomes) != expected_count or
                len(set(chromosomes)) != expected_count):
            raise ValueError(f'Unexpected reference autosomes: {manifest_path}')
        base = root / 'samples' / sample
        for chrom in chromosomes:
            length = manifest['lengths'][chrom]
            prefix = sample + '.' + chrom
            vcf = base / 'calls/chromosomes' / (prefix + '.normalized.vcf.gz')
            reads = base / 'phasing/chromosomes' / (prefix + '.reads.vcf.gz')
            metadata, mask = None, None
            if species == 'human':
                panel = root / 'resources/human/panel.bcf'
                population = base / 'phasing/chromosomes' / (prefix + '.population.vcf.gz')
            else:
                pop_root = root / 'chimp_population/western_chimpanzee'
                panel = pop_root / 'resources/chromosomes' / chrom / 'panel.bcf'
                metadata = required(panel.parent / 'panel.json')
                panel_meta = json.loads(metadata.read_text())
                if (panel_meta.get('species') != species or panel_meta.get('assembly') != manifest.get('assembly') or
                        panel_meta.get('contigs', {}).get(chrom) != length or
                        panel_meta.get('selected_population') != 'western_chimpanzee' or
                        panel_meta.get('coordinate_transform') != 'contig rename only; positions and alleles unchanged'):
                    raise ValueError(f'Native chimp population reference differs: {metadata}')
                raw_mask = Path(panel_meta['accessibility_mask'])
                candidates = [raw_mask] if raw_mask.is_absolute() else [repo / raw_mask]
                candidates += [repo / 'scripts/wgs_phasing/resources/chimp_accessibility' / raw_mask.name]
                mask_source = next((p for p in candidates if p.is_file()), None)
                if mask_source is None:
                    raise ValueError(f'Missing released chimp accessibility mask: {raw_mask}')
                # Repository resources live on nonshared /home; the launcher snapshots
                # the small mask to shared storage before submitting compute work.
                mask = str(mask_source.resolve())
                population = pop_root / 'samples' / sample / 'phasing/chromosomes' / (prefix + '.population.vcf.gz')
            row = dict(sample=sample, species=species, chrom=chrom, length=length,
                       autosomes=chromosomes, reference=str(reference), reference_manifest=str(manifest_path),
                       panel_metadata=str(metadata) if metadata else None, panel_accessibility=mask,
                       target_panel_aliases=aliases,
                       exclusions_note='NS05224 is a documented first-degree relative of C8861; other names are target identifiers. Human alternative identifiers beyond H20961/20961 are not established.',
                       reference_manifest_sha256=hashlib.sha256(manifest_path.read_bytes()).hexdigest())
            for key, path in [('vcf', vcf), ('read_phase', reads), ('population_phase', population), ('panel', panel)]:
                row[key], row[key + '_index'], sample_ids = variant_header(path, None if key == 'panel' else sample, chrom, length)
                if key == 'panel':
                    row['panel_sample_count'] = len(sample_ids)
                    row['panel_excluded_alias_hits'] = sorted(set(sample_ids) & set(aliases))
                    if not sample_ids or len(sample_ids) != len(set(sample_ids)):
                        raise ValueError(f'Empty or duplicated panel sample identifiers: {path}')
                    if species == 'chimp' and sample_ids != panel_meta.get('samples'):
                        raise ValueError(f'Panel genotype sample names disagree with metadata: {path}')
            rows.append(row)
    return {'schema': 'wgs_calibration_inputs_v1', 'cohort_root': str(root),
            'quality_summary': str(quality), 'donors': rows}
