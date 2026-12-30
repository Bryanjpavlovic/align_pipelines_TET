#!/usr/bin/env python3
"""Prepare the released native mPanTro3 chimp haplotypes, without read remapping.

Each population release is variant-only. Prepare one matched population;
never union these releases with absent records changed to 0|0.
"""
from __future__ import annotations

import argparse
import bisect
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import gzip
import hashlib
import itertools
import json
import os
from pathlib import Path
import shlex
import shutil
import subprocess
import sys
import time
import urllib.request

import pysam


CONFIG = Path(__file__).with_name('chimp_population_sources.json')


def log(message):
    print(message, file=sys.stderr, flush=True)


def run(command):
    log('+ ' + shlex.join(list(map(str, command))))
    subprocess.run(list(map(str, command)), check=True)


def digest(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as f:
        for data in iter(lambda: f.read(1024 * 1024), b''):
            h.update(data)
    return h.hexdigest()


def download_one(asset, output):
    """Task-owned, resumable transfer; validate actual payload, not S3 ETag."""
    final = output / asset['name']
    partial = final.with_name(final.name + '.partial')
    if final.exists():
        if final.stat().st_size != asset['bytes'] or digest(final) != asset['sha256']:
            raise ValueError(f'Existing resource differs from verified release: {final}')
        return
    for attempt in range(3):
        offset = partial.stat().st_size if partial.exists() else 0
        if offset > asset['bytes']:
            raise ValueError(f'Oversized partial download: {partial}')
        try:
            if offset < asset['bytes']:
                request = urllib.request.Request(asset['url'], headers={'Range': f'bytes={offset}-'} if offset else {})
                log(f'Download {asset["name"]} from byte {offset:,}')
                with urllib.request.urlopen(request, timeout=90) as response:
                    if offset and response.status == 206:
                        if not response.headers.get('Content-Range', '').startswith(f'bytes {offset}-'):
                            raise ValueError('Server returned an unexpected resume offset')
                    elif offset:
                        offset = 0  # Server ignored Range: safely restart our partial file.
                    with partial.open('ab' if offset else 'wb') as target:
                        shutil.copyfileobj(response, target, length=1024 * 1024)
            if partial.stat().st_size != asset['bytes']:
                raise OSError(f'Incomplete download: {partial}')
            if digest(partial) != asset['sha256']:
                raise ValueError(f'Download checksum mismatch: {partial}')
            partial.replace(final)
            return
        except (OSError, TimeoutError) as error:
            if attempt == 2:
                raise
            log(f'Download retry: {error}')
            time.sleep(2)


def download(args, config):
    args.output_dir.mkdir(parents=True, exist_ok=True)
    with ThreadPoolExecutor(max_workers=2) as workers:
        list(workers.map(lambda x: download_one(x, args.output_dir), config['files']))
    for pop, spec in config['populations'].items():
        with pysam.VariantFile(str(args.output_dir / spec['file'])) as vcf:
            if list(vcf.header.samples) != spec['samples']:
                raise ValueError(f'Released sample roster differs: {pop}')
            # Exercise the downloaded index; mere sidecar existence is inadequate.
            contig = next(iter(config['aliases']))
            if next(vcf.fetch(contig), None) is None:
                raise ValueError(f'Empty indexed reference chromosome: {pop} {contig}')
    (args.output_dir / 'sources.json').write_text(json.dumps(config, indent=2) + '\n')
    log('All four released panels and matching indexes verified.')


def first_matching(command):
    """Bounded error reporting even if an invalid input matches every record."""
    command = list(map(str, command))
    log('+ ' + shlex.join(command))
    with subprocess.Popen(command, stdout=subprocess.PIPE, text=True) as process:
        first = process.stdout.readline()
        if first:
            process.terminate()
            process.wait()
            return first.rstrip()
        if process.wait() != 0:
            raise subprocess.CalledProcessError(process.returncode, command)
    return None


def chromosome(args, config):
    reference = json.loads(args.reference_manifest.read_text())
    if reference.get('species') != 'chimp':
        raise ValueError('This resource requires the chimp reference manifest')
    match = [(c, x) for c, x in config['aliases'].items() if x['graph_contig'] == args.contig]
    if len(match) != 1 or args.contig not in reference['autosomes']:
        raise ValueError(f'Not a qualified native chimp autosome: {args.contig}')
    source_contig, alias = match[0]
    with pysam.FastaFile(str(args.reference)) as fa:
        if fa.get_reference_length(args.contig) != alias['length']:
            raise ValueError('Native reference length differs from the published panel assembly')
    if args.population not in config['populations']:
        raise ValueError('Select one released population; pooled panels are not qualified')
    populations = [args.population]
    paths, samples, sample_population = [], [], {}
    for pop in populations:
        spec = config['populations'][pop]
        path = args.assets / spec['file']
        with pysam.VariantFile(str(path)) as vcf:
            if list(vcf.header.samples) != spec['samples']:
                raise ValueError(f'Panel roster mismatch: {pop}')
            declared_length = vcf.header.contigs[source_contig].length
            if declared_length is not None and declared_length != alias['length']:
                raise ValueError(f'Panel contig length mismatch: {pop}')
        for sample in spec['samples']:
            if sample in sample_population:
                raise ValueError(f'Repeated donor across reference subpanels: {sample}')
            sample_population[sample] = pop
            samples.append(sample)
        paths.append(path)
    out = args.output_dir
    out.mkdir(parents=True, exist_ok=True)
    bc = args.bcftools
    extra_threads = max(0, args.threads - 1)
    owned = []
    merged = out / 'selected.bcf'
    run([bc, 'view', '-r', source_contig, '-Ob', '-o', merged, '--threads', extra_threads, paths[0]])
    owned.append(merged)
    # Qualify rather than silently discard an invalid released marker.
    invalid = first_matching([bc, 'query', '-i', 'GT="mis" || GT="unphased"',
                              '-f', '%CHROM\t%POS\n', merged])
    if invalid:
        raise ValueError(f'Panel needs fully called phased diploid genotypes; invalid marker: {invalid}')
    renamed = out / 'renamed.bcf'
    aliases = out / 'contig_aliases.tsv'
    aliases.write_text(''.join(f'{c}\t{x["graph_contig"]}\n' for c, x in config['aliases'].items()))
    run([bc, 'annotate', '--rename-chrs', aliases, '-x', 'INFO,^FORMAT/GT',
         '-Ob', '-o', renamed, '--threads', extra_threads, merged])
    owned.append(renamed)
    lengths = out / 'lengths.bcf'
    # Published Beagle VCF headers omit contig lengths. Restore them from the
    # qualified native FASTA dictionary; names alone never establish lengths.
    run([bc, 'reheader', '-f', str(args.reference) + '.fai', '-o', lengths, renamed])
    owned.append(lengths)
    tagged = out / 'tagged.bcf'
    run([bc, '+fill-tags', lengths, '-Ob', '-o', tagged, '--', '-t', 'AC,AN,AF'])
    run([bc, 'index', '-f', tagged])
    owned.append(tagged)
    owned.append(Path(str(tagged) + '.csi'))
    # Positive accessibility mask, converted from the consortium bigBed.
    # Bundled BED bytes avoid installing a new converter in compute jobs.
    mask_path = args.masks / f'{source_contig}.bed.gz'
    starts, ends = [], []
    with gzip.open(mask_path, 'rt') as mask:
        for line in mask:
            c, a, b = line.rstrip().split('\t')[:3]
            a, b = int(a), int(b)
            if c != source_contig or not 0 <= a < b <= alias['length']:
                raise ValueError(f'Invalid accessibility interval: {line.rstrip()}')
            if ends and a < ends[-1]:
                raise ValueError('Accessibility intervals overlap or are not sorted')
            starts.append(a)
            ends.append(b)
    if not starts:
        raise ValueError(f'Empty accessibility mask: {mask_path}')
    filtered = out / 'qualified.bcf'
    owned.append(filtered)
    counts = Counter()
    previous = 0
    with pysam.VariantFile(str(tagged)) as vcf, pysam.VariantFile(str(filtered), 'wb', header=vcf.header) as output:
        for position, group in itertools.groupby(vcf, key=lambda r: r.pos):
            records = list(group)
            counts['input_records'] += len(records)
            if position <= previous or any(r.contig != args.contig for r in records):
                raise ValueError(f'Panel not sorted or contains another chromosome at {position}')
            previous = position
            if len(records) != 1:
                counts['excluded_ambiguous_position_records'] += len(records)
                continue
            record = records[0]
            if len(record.alleles) != 2 or any(len(a) != 1 or a not in 'ACGT' for a in record.alleles):
                raise ValueError(f'Non-biallelic-SNP panel record: {record.contig}:{record.pos}')
            if set(record.filter) - {'PASS'}:
                raise ValueError(f'Explicitly failed reference marker: {record.contig}:{record.pos}')
            an, ac = record.info['AN'], record.info['AC'][0]
            if an != 2 * len(samples) or not 0 <= ac <= an:
                raise ValueError(f'Panel genotype count/ploidy invalid: {record.contig}:{record.pos}')
            j = bisect.bisect_right(starts, record.start) - 1
            if j < 0 or record.start >= ends[j]:
                counts['excluded_outside_accessibility_mask'] += 1
                continue
            if ac == 0 or ac == an:
                counts['excluded_monomorphic'] += 1
                continue
            output.write(record)
            counts['retained'] += 1
    count = counts['retained']
    if count < 2:
        raise ValueError('Fewer than two polymorphic markers available for this chromosome')
    panel = out / 'panel.bcf'
    run([bc, 'norm', '-f', args.reference, '-c', 'e', '-Ob', '-o', panel,
         '--threads', extra_threads, filtered])
    run([bc, 'index', '-f', panel])
    length = alias['length']
    genetic_map = out / 'genetic_map.txt'
    genetic_map.write_text('pos chr cM\n' + f'1 {args.contig} 0\n{length} {args.contig} {(length - 1) / 1e6:.9f}\n')
    metadata = dict(schema='chimp_population_panel_v1', species='chimp', assembly=config['assembly'],
                    assembly_name=config['assembly_name'], samples=samples,
                    sample_population=sample_population, selected_population=args.population,
                    contigs={args.contig: length}, records=count, polymorphic_records=count,
                    filters=dict(counts), accessibility_mask=str(mask_path),
                    accessibility_policy='Keep released positive-mask intervals; drop every repeated position and monomorphic marker',
                    accessibility_release_note='Current released-mask filtering does not reproduce every final-site count in Supplementary Table VII.29; this product records its actual masks and filters',
                    source_contig=source_contig, coordinate_transform='contig rename only; positions and alleles unchanged',
                    construction='released_subspecies_panel',
                    missing_policy='No missing-to-reference fill; all phased reference genotypes are called and diploid',
                    map_policy=config['map_policy'], genetic_map='genetic_map.txt',
                    map_interpretation='Constant 1 cM/Mb modeling assumption, matching the released analysis approach; not an empirical chimp recombination map',
                    source_publication=config['source_publication'], source_files=[x.name for x in paths],
                    source_phasing=config['phasing_source_header'], panel_file='panel.bcf',
                    limitations=['Autosomal biallelic SNP reference only', 'Population phase is inferred, not a measured truth set',
                                 'Distinct subspecies panels omit different sites; absence is not a reference genotype'])
    (out / 'panel.json').write_text(json.dumps(metadata, indent=2) + '\n')
    # Only intermediates made by this task; the original downloaded files remain.
    for path in owned:
        if path.is_dir():
            shutil.rmtree(path)
        else:
            path.unlink()
    log(f'{args.contig}: {count:,} markers, {len(samples)} reference donors, {args.population}')


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--config', type=Path, default=CONFIG)
    sub = p.add_subparsers(dest='command', required=True)
    d = sub.add_parser('download')
    d.add_argument('--output-dir', type=Path, required=True)
    c = sub.add_parser('chromosome')
    c.add_argument('--assets', type=Path, required=True)
    c.add_argument('--reference', type=Path, required=True)
    c.add_argument('--reference-manifest', type=Path, required=True)
    c.add_argument('--contig', required=True)
    c.add_argument('--population', default='western_chimpanzee', choices=['western_chimpanzee', 'central_chimpanzee', 'eastern_chimpanzee', 'nigerian_chimpanzee'])
    c.add_argument('--output-dir', type=Path, required=True)
    c.add_argument('--threads', type=int, default=1)
    c.add_argument('--masks', type=Path, default=Path(__file__).with_name('resources') / 'chimp_accessibility')
    c.add_argument('--bcftools', default='bcftools')
    args = p.parse_args()
    config = json.loads(args.config.read_text())
    if args.command == 'download':
        download(args, config)
    else:
        if args.threads < 1:
            p.error('--threads must be positive')
        chromosome(args, config)


if __name__ == '__main__':
    main()
