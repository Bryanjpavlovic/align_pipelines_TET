#!/usr/bin/env python3
"""Read-only audit of sparse long phase blocks; stage and submit with --submit.

Only indexed VCF/BAM lookups are used. Nothing in the input run is modified.
The overlap evidence is not a reimplementation of WhatsHap realignment or its
read selection. A shared read name alone does not prove a valid phase link.
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import csv
from datetime import datetime, timezone
import hashlib
import json
import os
from pathlib import Path
import shlex
import shutil
from statistics import median
import subprocess
import sys
import tempfile
import zipfile

ROOT = Path('/mnt/beegfs/home/b/WGS2_PhasePilot/no_umi')
READS = ROOT / 'work/06/e8c08bb35218863a6501e9823cf096/phase/WGS_2.reads.vcf.gz'


def write_json(path, value):
    pending = path.with_suffix(path.suffix + '.partial')
    pending.write_text(json.dumps(value, indent=2, allow_nan=False) + '\n')
    pending.replace(path)


def stamp(path):
    path = path.resolve(strict=True)
    stat = path.stat()
    if not path.is_file() or stat.st_size == 0:
        raise ValueError(f'Missing or empty input: {path}')
    return {'path': str(path), 'size': stat.st_size, 'mtime_ns': stat.st_mtime_ns}


def index_path(path, kind):
    candidates = ([Path(str(path) + '.bai'), path.with_suffix('.bai'), Path(str(path) + '.csi')]
                  if kind == 'bam' else [Path(str(path) + '.csi'), Path(str(path) + '.tbi')])
    for candidate in candidates:
        if candidate.is_file():
            return candidate
    raise ValueError(f'No existing index found for {path}; no index will be created by this diagnostic')


def span_n50(blocks):
    spans = sorted((b['span_bp'] for b in blocks), reverse=True)
    threshold, cumulative = sum(spans), 0
    for span in spans:
        cumulative += span
        if cumulative * 2 >= threshold:
            return span
    return None


def base_at(read, position):
    """Jump through CIGAR; never expand long skipped/deleted reference spans."""
    ref, query = read.reference_start, 0
    for op, length in read.cigartuples or ():
        if op in (0, 7, 8):
            if ref <= position < ref + length:
                offset = query + position - ref
                sequence, qualities = read.query_sequence, read.query_qualities
                return (sequence[offset].upper() if sequence else None,
                        int(qualities[offset]) if qualities is not None else None)
            ref += length
            query += length
        elif op in (2, 3):
            if ref <= position < ref + length:
                return None, None
            ref += length
        elif op in (1, 4):
            query += length
        elif op not in (5, 6):
            return None, None
    return None, None


def select_sites(sites, maximum):
    if len(sites) <= maximum:
        return sites
    # Retain endpoints of the largest gaps first; explicitly report partial scope.
    chosen = {0, len(sites) - 1}
    gaps = sorted(range(len(sites) - 1), key=lambda i: sites[i+1]['pos'] - sites[i]['pos'], reverse=True)
    for i in gaps:
        extra = {i, i+1} - chosen
        if len(chosen) + len(extra) <= maximum:
            chosen.update(extra)
        if len(chosen) == maximum:
            break
    return [sites[i] for i in sorted(chosen)]


def block_sites(vcf, sample, block):
    sites = []
    for record in vcf.fetch(block['chromosome'], block['start'] - 1, block['end']):
        call = record.samples[sample]
        # emit_product() renumbers PS to the leftmost retained heterozygote.
        if call.get('PS') != block['start']:
            continue
        gt = call.get('GT')
        if call.get('PHS') != 'READ' or not call.phased or len(gt or ()) != 2 or None in gt or gt[0] == gt[1]:
            raise ValueError(f'Unexpected physical-phase record: {record.contig}:{record.pos}')
        sites.append({'pos': record.pos, 'ref': record.ref, 'alts': list(record.alts or ()), 'gt': list(gt)})
    if (len(sites) != block['heterozygotes'] or not sites or
            sites[0]['pos'] != block['start'] or sites[-1]['pos'] != block['end']):
        raise ValueError(f'VCF/summary block mismatch: {block}; VCF count={len(sites)}')
    return sites


def scan_block(bam, vcf, sample, block, args, rg_samples):
    sites = block_sites(vcf, sample, block)
    chosen = select_sites(sites, args.max_sites)
    alignments = {}
    truncated = []
    scanned_counts = Counter()
    for site_index, site in enumerate(chosen):
        occurrences = Counter()
        snp = len(site['ref']) == 1 and len(site['alts']) == 1 and len(site['alts'][0]) == 1
        for count, read in enumerate(bam.fetch(block['chromosome'], site['pos']-1, site['pos']), 1):
            if scanned_counts['overlapping_alignment_visits'] >= args.max_alignments:
                truncated.extend(s['pos'] for s in chosen[site_index:])
                break
            if count > args.max_alignments_per_site:
                truncated.append(site['pos'])
                break
            scanned_counts['overlapping_alignment_visits'] += 1
            rg = read.get_tag('RG') if read.has_tag('RG') else None
            sm = rg_samples.get(rg)
            eligible = sm == sample and read.mapping_quality >= 20 and not (read.flag & 0xD04)
            # Matches WhatsHap 2.8's default alignment filter, including its
            # acceptance of improper pairs and QC-fail records; allele detection
            # and read selection are NOT reproduced here.
            aid = (read.query_name, read.flag, read.reference_id, read.reference_start,
                   read.cigarstring, rg, read.next_reference_id, read.next_reference_start,
                   read.template_length, read.mapping_quality, read.query_sequence,
                   bytes(read.query_qualities) if read.query_qualities is not None else None,
                   read.get_tag('SA') if read.has_tag('SA') else None)
            # Preserve genuinely repeated identical BAM records, while avoiding
            # double-counting the same records fetched again at adjacent sites.
            occurrences[aid] += 1
            aid = (aid, occurrences[aid])
            if aid not in alignments:
                alignments[aid] = {
                    'qname': read.query_name, 'rg': rg, 'sample': sm, 'flag': read.flag,
                    'reference_id': read.reference_id, 'start_1based': read.reference_start+1,
                    'end_1based': read.reference_end, 'cigar': read.cigarstring,
                    'mapq': read.mapping_quality, 'template_length': read.template_length,
                    'mate_reference_id': read.next_reference_id,
                    'mate_start_1based': read.next_reference_start+1,
                    'read1': read.is_read1, 'read2': read.is_read2,
                    'proper_pair': read.is_proper_pair, 'qcfail': read.is_qcfail,
                    'soft_clipped_bases': sum(n for op, n in read.cigartuples or () if op == 4),
                    'SA': read.get_tag('SA') if read.has_tag('SA') else None,
                    'passes_default_alignment_filter': bool(eligible), 'observations': []}
            base, quality = base_at(read, site['pos']-1)
            alleles = [site['ref'], *site['alts']]
            allele = alleles.index(base) if snp and base in alleles else None
            hap = site['gt'].index(allele) + 1 if allele is not None and allele in site['gt'] else None
            alignments[aid]['observations'].append({
                'position': site['pos'], 'base': base, 'base_quality': quality,
                'allele_index': allele, 'phase_haplotype': hap,
                'assessment': 'SNP_exact_base' if snp else 'indel_or_complex_not_assessed'})
        if scanned_counts['overlapping_alignment_visits'] >= args.max_alignments:
            truncated.extend(s['pos'] for s in chosen[site_index+1:])
            break
    groups = defaultdict(list)
    for row in alignments.values():
        if row['sample'] == sample:
            groups[row['qname']].append(row)
        else:
            scanned_counts['alignments_with_other_or_unknown_sample'] += 1
    candidates = []
    minimum_gap = 1 if block.get('control') else args.link_gap
    for qname, rows in groups.items():
        positions = sorted({o['position'] for r in rows for o in r['observations']})
        if len(positions) < 2 or positions[-1] - positions[0] < minimum_gap:
            continue
        usable = [r for r in rows if r['passes_default_alignment_filter']]
        usable_positions = sorted({o['position'] for r in usable for o in r['observations']})
        allele_positions = sorted({o['position'] for r in usable for o in r['observations']
                                  if o['allele_index'] is not None and (o['base_quality'] or 0) >= 20})
        reciprocal = None
        if len(usable) == 2:
            a, b = usable
            reciprocal = (a['mate_reference_id'] == b['reference_id'] and b['mate_reference_id'] == a['reference_id']
                          and a['mate_start_1based'] == b['start_1based'] and b['mate_start_1based'] == a['start_1based'])
        candidates.append({
            'qname': qname, 'positions': positions, 'span_bp': positions[-1] - positions[0] + 1,
            'usable_positions': usable_positions, 'q20_exact_snp_positions': allele_positions,
            'usable_alignment_count_at_inspected_sites': len(usable),
            'distinct_read_groups': sorted({str(r['rg']) for r in usable}),
            'both_read_ends_present': any(r['read1'] for r in usable) and any(r['read2'] for r in usable),
            'all_usable_alignments_proper_pair': all(r['proper_pair'] for r in usable) if usable else None,
            'reciprocal_mate_coordinates': reciprocal, 'alignments': rows})
    candidates.sort(key=lambda c: c['span_bp'], reverse=True)
    gaps = sorted(zip(sites, sites[1:]), key=lambda pair: pair[1]['pos']-pair[0]['pos'], reverse=True)[:5]
    gaps = [{'left': a['pos'], 'right': b['pos'], 'gap_bp': b['pos']-a['pos'],
             'candidate_names_with_eligible_alignment_overlaps_across_gap': sum(
                 bool(c['usable_positions']) and c['usable_positions'][0] <= a['pos'] and c['usable_positions'][-1] >= b['pos']
                 for c in candidates),
             'candidate_names_with_q20_snp_bases_across_gap': sum(
                 bool(c['q20_exact_snp_positions']) and c['q20_exact_snp_positions'][0] <= a['pos']
                 and c['q20_exact_snp_positions'][-1] >= b['pos'] for c in candidates)} for a, b in gaps]
    return {'block': block, 'vcf_matches_summary': True, 'total_sites': len(sites),
            'candidate_minimum_gap_bp': minimum_gap,
            'inspected_sites': chosen, 'scope_complete_for_block_sites': len(chosen) == len(sites) and not truncated,
            'truncated_or_unvisited_site_positions': sorted(set(truncated)), 'unique_alignments_at_inspected_sites': len(alignments),
            'scan_counts': dict(scanned_counts), 'largest_gaps': gaps, 'candidate_links': candidates,
            'limitation': 'usable_positions records alignment overlaps passing the default alignment filter, including CIGAR skips/deletions. q20_exact_snp_positions requires REF/ALT bases with BQ>=20. Neither proves WhatsHap used the group; indels are not realigned and alignments elsewhere in the BAM are not searched.'}


def provenance(args):
    return {'inputs': {name: stamp(path) for name, path in {
        'summary': args.summary, 'bam': args.bam, 'bam_index': index_path(args.bam, 'bam'),
        'reads_vcf': args.reads_vcf, 'vcf_index': index_path(args.reads_vcf, 'vcf')}.items()},
        'script_sha256': hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        'settings': {key: getattr(args, key) for key in
                     ('sample', 'blocks', 'max_sites', 'max_alignments_per_site', 'max_alignments', 'link_gap', 'long_span')}}


def worker(args):
    import pysam
    args.out.mkdir(parents=True, exist_ok=True)
    expected = provenance(args)
    manifest = args.out / 'inputs.json'
    if manifest.exists() and json.loads(manifest.read_text()) != expected:
        raise ValueError('Inputs or settings changed; use a new output directory instead of reusing these checkpoints')
    write_json(manifest, expected)
    data = json.loads(args.summary.read_text())
    if data['sample'] != args.sample:
        raise ValueError('Summary sample does not match requested sample')
    all_blocks, rows = [], []
    for chrom in data['phasing']['chromosome_metrics']:
        name = chrom.get('chromosome', chrom.get('contig'))
        blocks = chrom['read']['per_block']
        for block in blocks:
            if (block['end']-block['start']+1 != block['span_bp'] or block['heterozygotes'] < 2):
                raise ValueError(f'Invalid block metrics for {name}: {block}')
        n50 = span_n50(blocks)
        if n50 != chrom['read']['block_span_N50_bp']:
            raise ValueError(f'Cannot reproduce reported span N50 for {name}')
        long = [b for b in blocks if b['span_bp'] > args.long_span]
        short = [b for b in blocks if b['span_bp'] <= args.long_span]
        rows.append({'chromosome': name, 'blocks': len(blocks),
                     'median_span_bp': median([b['span_bp'] for b in blocks]) if blocks else None,
                     'span_n50_bp': n50, 'long_blocks': len(long),
                     'hets_in_long_blocks': sum(b['heterozygotes'] for b in long),
                     'span_n50_excluding_long_blocks_for_comparison_only': span_n50(short)})
        all_blocks.extend(dict(b, chromosome=name) for b in blocks)
    selected = sorted((b for b in all_blocks if b['span_bp'] > args.long_span),
                      key=lambda b: (-b['span_bp'], b['chromosome'], b['start']))[:args.blocks]
    # One ordinary block is a comparison; it is not an accuracy truth set.
    controls = [b for b in all_blocks if b['chromosome'] == 'chr1' and 200 <= b['span_bp'] <= 800]
    if controls:
        selected.append(dict(min(controls, key=lambda b: (abs(b['span_bp']-430), b['start'])), control=True))
    del all_blocks
    with (args.out / 'block_distribution.tsv').open('w') as handle:
        if rows:
            writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter='\t')
            writer.writeheader()
            writer.writerows(rows)
    results = []
    with pysam.AlignmentFile(str(args.bam), 'rb', index_filename=str(index_path(args.bam, 'bam'))) as bam, \
            pysam.VariantFile(str(args.reads_vcf), index_filename=str(index_path(args.reads_vcf, 'vcf'))) as vcf:
        if list(vcf.header.samples) != [args.sample]:
            raise ValueError('Read-phase VCF must contain exactly the requested sample')
        rg_samples = {r['ID']: r.get('SM') for r in bam.header.to_dict().get('RG', [])}
        if args.sample not in rg_samples.values():
            raise ValueError('Requested sample is absent from BAM read groups')
        bam.check_index()
        for block in selected:
            chrom = block['chromosome']
            if chrom not in bam.references or chrom not in vcf.header.contigs:
                raise ValueError(f'Selected contig is missing from BAM or VCF: {chrom}')
            length = vcf.header.contigs[chrom].length
            if length is not None and length != bam.get_reference_length(chrom):
                raise ValueError(f'BAM/VCF contig lengths differ: {chrom}')
        for number, block in enumerate(selected, 1):
            print(f"Block {number}/{len(selected)}: {block['chromosome']}:{block['start']}-{block['end']} ({block['heterozygotes']} sites)", flush=True)
            checkpoint = args.out / f'block_{number:02d}.json'
            if checkpoint.exists():
                result = json.loads(checkpoint.read_text())
                if result['block'] != block:
                    raise ValueError('Checkpoint block selection differs')
            else:
                result = scan_block(bam, vcf, args.sample, block, args, rg_samples)
                write_json(checkpoint, result)
            results.append(result)
    report = {'sample': args.sample, 'pysam_version': pysam.__version__, 'block_distribution': rows,
              'selected_block_count': len(results), 'complete_site_scans': all(r['scope_complete_for_block_sites'] for r in results),
              'lane_identity': data['qc']['identity'], 'results': results,
              'interpretation': 'The 1Mb block and 10kb link thresholds select diagnostic examples; they are not proposed biological filters. No phasing or alignment was changed.'}
    write_json(args.out / 'phase_link_diagnostic.json', report)
    lines = [f"{args.sample}: phase-link diagnostic", '',
             f"Inspected {len(results)} blocks (including any ordinary comparison block).",
             f"All selected block sites inspected without truncation: {report['complete_site_scans']}", '',
             'BLOCK\tCONTROL\tHETS\tSPAN_BP\tCANDIDATE_NAMES\tNAMES_WITH_2+_FILTERED_OVERLAPS\tNAMES_WITH_2+_Q20_SNP_BASES\tCROSS_RG_NAMES']
    for r in results:
        b, links = r['block'], r['candidate_links']
        lines.append('\t'.join(map(str, [f"{b['chromosome']}:{b['start']}", bool(b.get('control')), b['heterozygotes'], b['span_bp'], len(links),
                                         sum(len(c['usable_positions']) >= 2 for c in links),
                                         sum(len(c['q20_exact_snp_positions']) >= 2 for c in links),
                                         sum(len(c['distinct_read_groups']) > 1 for c in links)])))
    lines += ['', 'Candidate links require review of SNP observations, mate coordinates, flags and read groups in the JSON.',
              'The ordinary comparison block includes links of any distance; extreme blocks use the configured minimum link gap.',
              'Absence of a candidate does not prove absence of a WhatsHap link, especially for capped scans or indels.',
              'Only indexed input reads were inspected; original BAM/VCFs and workflow caches were not changed.']
    (args.out / 'report.txt').write_text('\n'.join(lines) + '\n')
    with zipfile.ZipFile(args.out / 'WGS2_phase_link_results.zip', 'w', zipfile.ZIP_DEFLATED) as bundle:
        for name in ('report.txt', 'phase_link_diagnostic.json', 'block_distribution.tsv', 'inputs.json'):
            bundle.write(args.out / name, name)
    print('\n'.join(lines), flush=True)
    print(f"RESULTS: {args.out / 'WGS2_phase_link_results.zip'}", flush=True)


def submit(args):
    provenance(args)  # Resolve/check the named inputs before submitting anything.
    root = ROOT / 'diagnostics' if args.out is None else args.out
    root = root.resolve()
    root.mkdir(parents=True, exist_ok=True)
    out = Path(tempfile.mkdtemp(prefix='phase_links_' + datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%SZ_'), dir=root))
    staged = out / Path(__file__).name
    shutil.copyfile(__file__, staged)
    argv = ['python', str(staged), '--out', str(out)]
    for name in ('sample', 'summary', 'bam', 'reads_vcf', 'blocks', 'max_sites', 'max_alignments_per_site', 'max_alignments', 'link_gap', 'long_span'):
        value = getattr(args, name)
        argv += ['--' + name.replace('_', '-'), str(value.resolve() if isinstance(value, Path) else value)]
    script = out / 'run.sbatch'
    script.write_text('\n'.join([
        '#!/bin/bash', '#SBATCH --job-name=WGS2_phase_diagnostic', '#SBATCH --partition=' + args.partition,
        '#SBATCH --time=7-00:00:00', '#SBATCH --cpus-per-task=1', '#SBATCH --mem=8G',
        '#SBATCH --chdir=' + shlex.quote(str(out)), '#SBATCH --output=' + shlex.quote(str(out / 'slurm_%j.out')),
        '#SBATCH --error=' + shlex.quote(str(out / 'slurm_%j.err')), 'set -euo pipefail',
        'module purge', 'module load miniforge/3 phasing/1.0',
        'export PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1',
        'export TMPDIR=' + shlex.quote(str(out / 'tmp')), 'export TMP="$TMPDIR" TEMP="$TMPDIR" XDG_CACHE_HOME="$TMPDIR/cache"',
        'mkdir -p "$TMPDIR/cache"', shlex.join(argv),
        'rm -rf -- "$TMPDIR"', '']))
    answer = subprocess.run(['sbatch', '--parsable', str(script)], check=True, text=True, capture_output=True)
    (out / 'job_id.txt').write_text(answer.stdout)
    print('Submitted: ' + answer.stdout.strip())
    print('Results/logs: ' + str(out))
    print('Return when completed: ' + str(out / 'WGS2_phase_link_results.zip'))
    print('Resume this diagnostic if interrupted: sbatch ' + shlex.quote(str(script)))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--submit', action='store_true')
    p.add_argument('--sample', default='WGS_2')
    p.add_argument('--summary', type=Path, default=ROOT / 'WGS_2.summary.json')
    p.add_argument('--bam', type=Path, default=ROOT / 'WGS_2.bam')
    p.add_argument('--reads-vcf', type=Path, default=READS)
    p.add_argument('--out', type=Path, help='With --submit: parent for a new run; otherwise: exact checkpoint/output directory')
    p.add_argument('--partition', default='foreground_b')
    p.add_argument('--blocks', type=int, default=8)
    p.add_argument('--max-sites', type=int, default=256)
    p.add_argument('--max-alignments-per-site', type=int, default=10000)
    p.add_argument('--max-alignments', type=int, default=100000, help='Maximum overlapping alignment visits per block')
    p.add_argument('--link-gap', type=int, default=10000)
    p.add_argument('--long-span', type=int, default=1000000)
    args = p.parse_args()
    if args.blocks < 1 or args.max_sites < 2 or min(args.max_alignments_per_site, args.max_alignments, args.link_gap, args.long_span) < 1:
        p.error('Counts/thresholds must be positive, and --max-sites must be at least 2')
    if not args.submit and args.out is None:
        p.error('Use --submit, or provide --out to run the diagnostic worker')
    if any('\n' in str(x) or '\r' in str(x) for x in (args.partition, args.out or '')):
        p.error('Newlines are not permitted in submission settings')
    submit(args) if args.submit else worker(args)


if __name__ == '__main__':
    try:
        main()
    except (ValueError, OSError, KeyError, subprocess.CalledProcessError) as error:
        print(f'Diagnostic stopped: {error}', file=sys.stderr, flush=True)
        raise SystemExit(1)
