#!/usr/bin/env python3
"""Bounded read-only input/reference/source inventory for the donor WGS rollout.

No FASTQ records, alignments or variant records are scanned. No indexes or
reference sequences are generated. The only writes are inside the new run root.
"""
from __future__ import annotations

import argparse
import csv
import datetime as dt
import fcntl
import json
import os
from pathlib import Path
import re
import shlex
import shutil
import subprocess
import sys
import uuid
import zipfile

BASE = Path('/mnt/beegfs/genomes_annotations/ancestral_genomes')
GRAPH = BASE / 'Anc1_geno_graph'
ROUND = GRAPH / 'Phase007_Pangenome_Graph_Build/round1_closeout_20260911_v1'
R9 = Path('/mnt/beegfs/home/b/Anc1_AncestralFinishout/AncestralGenome_Core_Repair_20261110_R9')
READ_NAMES = ('BPAP08_230830', 'RMAP07_RM12218', 'RMAP08_RM12217', 'BP14543')
MAX_ENTRIES = 50000
MAX_SMALL_BYTES = 8 * 1024 * 1024
MAX_HEADER_FILES = 50
FASTQ = re.compile(r'^(?P<prefix>.+)_(?P<read>[RI][12])_(?P<chunk>\d+)\.(?:fastq|fq)(?:\.gz)?$', re.I)
WGS = re.compile(r'(?:^|[_-])WGS[_-]?(?P<number>\d+)(?=$|[_-])', re.I)
EXCLUDED_SAMPLE = re.compile(r'(?:^|[._-])WGS[_-]?2(?=$|[._-])', re.I)


def excluded_sample(value):
    """Match the excluded sample token, never a prefix such as WGS_20."""
    return any(EXCLUDED_SAMPLE.search(part) for part in Path(str(value)).parts)


def excluded_path(path):
    if excluded_sample(path):
        return True
    try:
        return excluded_sample(Path(path).resolve())
    except (OSError, RuntimeError):
        return False  # Ordinary metadata/header inspection records the path error.


def utc():
    return dt.datetime.now(dt.timezone.utc).strftime('%Y%m%dT%H%M%SZ')


def absolute(p):
    return str(Path(p).expanduser().resolve())


def info(path):
    p = Path(path)
    out = {'path': str(p), 'symlink': p.is_symlink()}
    try:
        s = p.stat()
        out.update(exists=True, bytes=s.st_size, mtime_ns=s.st_mtime_ns,
                   is_file=p.is_file(), resolved_path=str(p.resolve()))
    except OSError as exc:
        out.update(exists=False, error=str(exc))
    return out


def write_json(path, value):
    p = Path(path)
    p.parent.mkdir(parents=True, exist_ok=True)
    tmp = p.with_name(p.name + '.partial')
    tmp.write_text(json.dumps(value, indent=2) + '\n')
    tmp.replace(p)


def bounded_walk(root, max_depth, max_entries=MAX_ENTRIES):
    """List files, never follow directory symlinks; record every search bound."""
    root = Path(root)
    state = {'root': str(root), 'max_directory_depth': max_depth,
             'max_entries': max_entries, 'entries_seen': 0, 'truncated': False,
             'excluded_sample_entries': 0,
             'skipped_directory_symlinks': [], 'depth_limited_directories': [], 'errors': []}
    files = []
    if excluded_path(root):
        state['excluded_sample_entries'] = 1
        return files, state
    stack = [(root, 0)]
    while stack and not state['truncated']:
        directory, depth = stack.pop()
        try:
            with os.scandir(directory) as iterator:
                for item in iterator:
                    if state['entries_seen'] >= max_entries:
                        state['truncated'] = True
                        break
                    state['entries_seen'] += 1
                    p = Path(item.path)
                    if excluded_sample(p) or (item.is_symlink() and excluded_path(p)):
                        state['excluded_sample_entries'] += 1
                        continue
                    try:
                        if item.is_symlink() and item.is_dir():
                            state['skipped_directory_symlinks'].append(str(p))
                        elif item.is_dir(follow_symlinks=False):
                            if depth < max_depth:
                                stack.append((p, depth + 1))
                            else:
                                state['depth_limited_directories'].append(str(p))
                        elif item.is_file() or item.is_symlink():
                            files.append(p)
                    except OSError as exc:
                        state['errors'].append({'path': str(p), 'error': str(exc)})
        except OSError as exc:
            state['errors'].append({'path': str(directory), 'error': str(exc)})
    return sorted(files), state


def fastq_rows(paths, delivery):
    """Group by delivery+directory+full filename prefix+chunk, not WGS number."""
    groups = {}
    unparsed = []
    for p in paths:
        if excluded_path(p):
            continue
        if not re.search(r'\.(?:fastq|fq)(?:\.gz)?$', p.name, re.I):
            continue
        match = FASTQ.match(p.name)
        if not match:
            unparsed.append(info(p))
            continue
        prefix, chunk = match['prefix'], match['chunk']
        key = (str(p.parent), prefix, chunk)
        token = WGS.search(prefix)
        group = groups.setdefault(key, {'delivery': delivery, 'directory': str(p.parent),
            'filename_prefix': prefix, 'chunk': chunk,
            'wgs_token': 'WGS_' + token['number'] if token else None,
            'donor_identity': None, 'identity_status': 'unresolved_filename_is_not_donor_identity',
            'files': {}})
        group['files'].setdefault(match['read'].upper(), []).append(info(p))
    for group in groups.values():
        counts = {k: len(v) for k, v in group['files'].items()}
        group['pair_status'] = ('one_R1_and_one_R2' if counts.get('R1') == counts.get('R2') == 1
                                else 'missing_or_multiple_genomic_mates')
    return list(groups.values()), unparsed


def read_small(path):
    p = Path(path)
    with p.open('rb') as handle:
        payload = handle.read(MAX_SMALL_BYTES + 1)
    if len(payload) > MAX_SMALL_BYTES:
        raise ValueError(f'Exceeds bounded small-file limit ({MAX_SMALL_BYTES} bytes): {p}')
    return payload


def copy_small(source, destination):
    record = info(source)
    try:
        payload = read_small(source)
        Path(destination).parent.mkdir(parents=True, exist_ok=True)
        Path(destination).write_bytes(payload)
        record['copied_to'] = str(destination)
    except (OSError, ValueError) as exc:
        record['copy_error'] = str(exc)
    return record


def snapshot_repo(repo, destination):
    repo, destination = Path(repo), Path(destination)
    requested = [Path('wgs2_map.nf'),
                 Path('nextflow.config.wgs2_map'), Path('workflows/align_dna.nf'),
                 Path('workflows/wgs2_analysis.nf')]
    helpers = repo / 'scripts/wgs_phasing'
    try:
        requested += [p.relative_to(repo) for p in sorted(helpers.glob('*.py'))[:100]]
    except OSError:
        pass
    records = [copy_small(repo / p, destination / p) for p in requested]
    return {'repo': str(repo), 'policy': 'top-level WGS helpers only, no setup or data; at most 100 helpers',
            'files': records}


def path_value(value):
    if isinstance(value, str):
        return value
    if isinstance(value, dict):
        return value.get('path')
    return None


def default_references():
    native = ROUND / 'graph_inputs/extant_from_cat_hal'
    return {
        'hs1_graph': native / 'hs1.fa',
        'Chimp': native / 'GCA_028858775.2.fa',
        'Bonobo': native / 'GCA_029289425.2.fa',
        'SumatranOrangutan': native / 'GCA_028885655.2.fa',
        'BorneanOrangutan': native / 'GCA_028885625.2.fa',
        'Gorilla': native / 'GCA_029281585.2.fa',
        'hg38': ROUND / '02_graph_pilot_hg38_20261001_v1/minigraph_match_98186/hg38.full.from_8way_HAL.fa',
        'Anc1_graph': GRAPH / 'Phase001_Anc1_Chromosome_Scaffolding/output/Anc1_chromosomal_v2.fa',
        'AncV1_graph': ROUND / 'graph_inputs/AncV1_human_chimp_bonobo.graph.fa',
        'Anc1_assay': GRAPH / 'Phase003_NUMT_Mappability_Masking/output/final_reference/Anc1_reference.fa',
        'AncV1_assay': BASE / 'litterbox/human_chimp_bonobo/human_chimp_bonobo_filt_numtmask.fa.gz',
    }


def inspect_fasta(path, fai=None):
    if excluded_path(path) or (fai and excluded_path(fai)):
        return {'excluded': True, 'reason': 'excluded sample reference; not inspected'}
    record = {'fasta': info(path), 'sequence_identity_verified': False}
    fai = Path(fai or str(path) + '.fai')
    record['fai'] = info(fai)
    try:
        text = read_small(fai).decode()
        contigs = []
        for line in text.splitlines():
            fields = line.split('\t')
            if len(fields) < 2:
                raise ValueError('Malformed FAI line')
            contigs.append({'name': fields[0], 'length': int(fields[1])})
        record['contigs'] = contigs
        record['total_length'] = sum(c['length'] for c in contigs)
    except (OSError, ValueError, UnicodeError) as exc:
        record['fai_error'] = str(exc)
    return record


def probe(command, timeout=90):
    try:
        r = subprocess.run(command, text=True, capture_output=True, timeout=timeout)
        return {'command': command, 'returncode': r.returncode,
                'stdout': r.stdout[:MAX_SMALL_BYTES], 'stderr': r.stderr[:MAX_SMALL_BYTES],
                'output_truncated': len(r.stdout) > MAX_SMALL_BYTES or len(r.stderr) > MAX_SMALL_BYTES}
    except (OSError, subprocess.TimeoutExpired) as exc:
        return {'command': command, 'error': str(exc)}


def inspect_header(path, destination, kind, pysam):
    if excluded_path(path):
        return {'excluded': True, 'reason': 'excluded sample path; header not opened'}
    record = info(path)
    indexes = [str(path) + ext for ext in (('.csi', '.tbi') if kind == 'variant' else ('.bai', '.csi'))]
    if kind != 'variant':
        indexes.append(str(Path(path).with_suffix('.bai')))
    record['index_presence_only_not_validation'] = [info(p) for p in indexes]
    try:
        if kind == 'variant':
            with pysam.VariantFile(str(path), 'r') as handle:
                header = str(handle.header)
                samples = list(handle.header.samples)
                record['samples'] = [s for s in samples if not excluded_sample(s)]
                excluded_count = len(samples) - len(record['samples'])
                record['contigs'] = [{'name': k, 'length': v.length} for k, v in handle.header.contigs.items()]
        else:
            with pysam.AlignmentFile(str(path), 'rb', check_sq=False) as handle:
                header = str(handle.header)
                h = handle.header.to_dict()
                groups = h.get('RG', [])
                record['read_groups'] = [rg for rg in groups if not excluded_sample(rg.get('SM', ''))]
                excluded_count = len(groups) - len(record['read_groups'])
                if not excluded_count:
                    record['programs'] = h.get('PG', [])
                record['contigs'] = h.get('SQ', [])
        if excluded_count:
            record['excluded_sample_header_entries'] = excluded_count
            record['header_copy_omitted'] = 'Contains an excluded sample; only retained sample/read-group metadata reported'
            if not record.get('samples', record.get('read_groups', [])):
                record['excluded'] = True
            return record
        if len(header.encode()) > MAX_SMALL_BYTES:
            raise ValueError('Header exceeds bounded output size')
        Path(destination).parent.mkdir(parents=True, exist_ok=True)
        Path(destination).write_text(header)
        record['header_copy'] = str(destination)
    except Exception as exc:
        record['header_error'] = str(exc)
    return record


def run_inventory(root):
    root = Path(root).resolve()
    config = json.loads((root / 'inventory_config.json').read_text())
    output = root / 'results'
    output.mkdir(exist_ok=True)
    with (root / 'inventory.lock').open('w') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        try:
            import pysam
        except ImportError as exc:
            raise RuntimeError('Load miniforge/3 phasing/1.0; pysam is required for header-only inspection') from exc
        report = {'created_utc': utc(), 'scope': 'bounded read-only metadata/header inventory; no genotype/read scans',
                  'limits': {'max_entries_per_search': MAX_ENTRIES, 'max_header_files_per_type': MAX_HEADER_FILES,
                             'small_file_byte_limit': MAX_SMALL_BYTES},
                  'config': config, 'pysam_version': pysam.__version__, 'searches': [], 'fastq_groups': [],
                  'unparsed_fastqs': [], 'reference_inputs': {}, 'warnings': []}
        print('Listing delivered FASTQs without opening their sequence records...', flush=True)
        for directory in config['read_directories']:
            files, search = bounded_walk(directory, 3)
            report['searches'].append(search)
            groups, unparsed = fastq_rows(files, str(directory))
            report['fastq_groups'] += groups
            report['unparsed_fastqs'] += unparsed
        direct, search = bounded_walk(config['reads_base'], 0)
        report['searches'].append(search)
        groups, unparsed = fastq_rows(direct, config['reads_base'])
        report['fastq_groups'] += groups
        report['unparsed_fastqs'] += unparsed
        with (output / 'fastqs.tsv').open('w', newline='') as stream:
            writer = csv.writer(stream, delimiter='\t')
            writer.writerow(['delivery', 'directory', 'filename_prefix', 'chunk', 'wgs_token', 'pair_status', 'read', 'path', 'bytes', 'exists'])
            for group in report['fastq_groups']:
                for read, rows in sorted(group['files'].items()):
                    for row in rows:
                        writer.writerow([group[k] for k in ('delivery', 'directory', 'filename_prefix', 'chunk', 'wgs_token', 'pair_status')]
                                        + [read, row['path'], row.get('bytes'), row['exists']])
        print('Reading legacy variant and WGS BAM headers only...', flush=True)
        files, search = bounded_walk(config['variants_root'], 2)
        report['searches'].append(search)
        variants = [Path(config['legacy_panel'])] if not excluded_path(config['legacy_panel']) else []
        variants += [p for p in files if re.search(r'\.(?:bcf|vcf)(?:\.gz)?$', p.name, re.I) and p not in variants]
        report['variant_candidates_found'] = len(variants)
        report['variant_header_selection_truncated'] = len(variants) > MAX_HEADER_FILES
        report['variant_headers'] = [inspect_header(p, output / f'headers/variant_{i:03}.txt', 'variant', pysam)
                                     for i, p in enumerate(variants[:MAX_HEADER_FILES])]
        files, search = bounded_walk(config['bam_root'], 2)
        report['searches'].append(search)
        bams = [p for p in files if p.suffix.lower() == '.bam']
        report['bam_candidates_found'] = len(bams)
        report['bam_header_selection_truncated'] = len(bams) > MAX_HEADER_FILES
        report['bam_headers'] = [inspect_header(p, output / f'headers/bam_{i:03}.txt', 'bam', pysam)
                                 for i, p in enumerate(bams[:MAX_HEADER_FILES])]
        print('Inspecting reference registries and existing FASTA indexes...', flush=True)
        refs = default_references()
        hal = ROUND / '03_graph_whole_genome_hg38_20261003_v1/cactus_output/anc1_whole_genome_hg38_20261003_v1.full.hal'
        registry = config['reference_registry']
        report['registry_copy'] = copy_small(registry, output / 'reference_registry/paths.json')
        report['aliases_copy'] = copy_small(config['aliases'], output / 'reference_registry/QUALIFIED_SEQUENCE_ALIASES.json')
        report['legacy_aliases_copy'] = copy_small(config['legacy_aliases'], output / 'reference_registry/confirmed_Anc1_aliases.json')
        try:
            parsed = json.loads(read_small(registry))
            if not isinstance(parsed, dict) or not isinstance(parsed.get('references', {}), dict):
                raise ValueError('Registry and its references entry must be JSON objects')
            configured_hal = path_value(parsed.get('hal'))
            if configured_hal:
                hal = Path(configured_hal)
            for name, value in parsed.get('references', {}).items():
                if not isinstance(value, dict):
                    continue
                fasta = path_value(value.get('fasta'))
                fai = path_value(value.get('fai'))
                if fasta:
                    report['reference_inputs']['registry_' + name] = inspect_fasta(fasta, fai)
        except (OSError, ValueError, TypeError) as exc:
            report['warnings'].append(f'Reference registry could not be parsed: {exc}')
        for name, fasta in refs.items():
            report['reference_inputs']['documented_' + name] = inspect_fasta(fasta)
        report['hal'] = info(hal)
        report['hal_genomes'] = probe(['halStats', '--genomes', str(hal)])
        report['hal_tree'] = probe(['halStats', '--tree', str(hal)])
        try:
            report['source_snapshot'] = json.loads(read_small(root / 'source_snapshot.json'))
        except (OSError, ValueError, TypeError) as exc:
            report['source_snapshot'] = {'error': str(exc)}
        try:
            shutil.copytree(root / 'source_snapshot', output / 'current_source', dirs_exist_ok=True)
        except OSError as exc:
            report['warnings'].append(f'Staged source snapshot could not be copied: {exc}')
        report['candidate_roster'] = copy_small(root / 'cohort_candidate_roster.json', output / 'cohort_candidate_roster.json')
        report['interpretation'] = [
            'WGS filename numbers are not verified donor identities; use independent metadata and header matches.',
            'WGS_2 is excluded; exact sample tokens are skipped before data-file inspection, and excluded header sample entries are omitted.',
            'No conclusion of absence outside these bounded locations; errors and search limits are retained.',
            'FAI names/lengths and file metadata do not prove sequence identity or HAL compatibility.',
            'Index file presence does not establish compatibility; no index was created or repaired.',
            'No reference-panel download, variant calling, phasing, sequence projection, or genotype validation was performed.',
            'Long-read data located elsewhere are not inventoried; technology/identity/coverage remain to be established.'
        ]
        write_json(output / 'inventory.json', report)
        (output / 'SUMMARY.txt').write_text(
            'WGS cohort inventory: metadata only\n'
            f"FASTQ groups: {len(report['fastq_groups'])}; unparsed FASTQs: {len(report['unparsed_fastqs'])}\n"
            f"Variant headers attempted: {len(report['variant_headers'])}; BAM headers attempted: {len(report['bam_headers'])}\n"
            'See inventory.json for missing files, errors, and bounded search coverage.\n'
            'Source sample/donor, library, sex/ploidy and reference compatibility still require reconciliation.\n')
        archive = root / 'WGS_cohort_inventory.zip'
        partial = archive.with_suffix('.zip.partial')
        with zipfile.ZipFile(partial, 'w', zipfile.ZIP_DEFLATED) as bundle:
            for p in sorted(output.rglob('*')):
                if p.is_file():
                    bundle.write(p, p.relative_to(output))
        partial.replace(archive)
        print(f'Return this file: {archive}', flush=True)


def render_job(root, config):
    q = shlex.quote
    root = Path(root)
    return f'''#!/bin/bash
#SBATCH --job-name=WGS_cohort_inventory
#SBATCH --partition={config['partition']}
#SBATCH --time={config['time']}
#SBATCH --cpus-per-task={config['cpus']}
#SBATCH --mem={config['mem']}
#SBATCH --output={root}/inventory_%j.out
#SBATCH --error={root}/inventory_%j.err
set -eo pipefail
module purge
module load miniforge/3 phasing/1.0
if ! module load hal/2.2-phast; then
    printf '%s\\n' 'HAL module unavailable; its probes will be reported as unavailable.' >&2
fi
module list 2>&1
cd {q(str(root))}
mkdir -p {q(str(root / 'tmp'))}
export TMPDIR={q(str(root / 'tmp'))}
export TEMP="$TMPDIR"
export TMP="$TMPDIR"
export PYTHONDONTWRITEBYTECODE=1
python {q(str(root / 'inspect_wgs_cohort.py'))} --worker --run-root {q(str(root))}
rmdir {q(str(root / 'tmp'))} 2>/dev/null || true
'''


def parser():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--submit', action='store_true', help='Stage metadata inventory and submit one SLURM job')
    p.add_argument('--run-root', help='Existing staged run directory (resume with --submit)')
    p.add_argument('--worker', action='store_true', help=argparse.SUPPRESS)
    p.add_argument('--output-root', default='/mnt/beegfs/home/b/WGS_Cohort/inventory')
    p.add_argument('--repo', default=str(Path(__file__).resolve().parents[2]))
    p.add_argument('--reads-base', default='/mnt/beegfs/reads/GenomeSequencing')
    p.add_argument('--read-directory', action='append', help='Replace the four default delivery directories; repeat as needed')
    p.add_argument('--variants-root', default='/mnt/beegfs/genomes_annotations/tetvarcalls')
    p.add_argument('--legacy-panel', default='/mnt/beegfs/genomes_annotations/tetvarcalls/tet.vars.all.use.bcf')
    p.add_argument('--bam-root', default='/mnt/beegfs/reads/GenomeSequencing/mappedbams')
    p.add_argument('--reference-registry', default=str(R9 / 'config/paths.json'))
    p.add_argument('--aliases', default=str(R9 / 'config/QUALIFIED_SEQUENCE_ALIASES.json'))
    p.add_argument('--legacy-aliases', default=str(R9 / 'scripts/confirmed_Anc1_aliases.json'))
    p.add_argument('--candidate-roster', default=str(Path(__file__).resolve().with_name('cohort_candidate_roster.json')),
                   help='Optional provisional roster copied as evidence only; never used to assign donor identity')
    p.add_argument('--partition', default='foreground_b')
    p.add_argument('--time', default='7-00:00:00')
    p.add_argument('--cpus', type=int, default=2)
    p.add_argument('--mem', default='8G')
    return p


def main():
    args = parser().parse_args()
    if args.worker:
        if not args.run_root:
            raise SystemExit('--worker requires --run-root')
        run_inventory(args.run_root)
        return
    if args.cpus < 1 or not all(re.fullmatch(r'[A-Za-z0-9_.,:+-]+', getattr(args, k)) for k in ('partition', 'time', 'mem')):
        raise SystemExit('Invalid resource setting')
    config = vars(args).copy()
    for key in ('repo', 'reads_base', 'variants_root', 'legacy_panel', 'bam_root', 'reference_registry',
                'aliases', 'legacy_aliases', 'candidate_roster', 'output_root'):
        config[key] = absolute(config[key])
    config['read_directories'] = [absolute(x) for x in (args.read_directory or
                                 [Path(config['reads_base']) / x for x in READ_NAMES])]
    if not args.submit:
        print('Read-only bounded inventory; no mapping, calling, projection, or full-file scans.')
        print('Use --submit to stage and submit. Defaults: foreground_b, 2 CPUs, 8G, 7-00:00:00.')
        print('Output root:', config['output_root'])
        return
    if args.run_root:
        root = Path(args.run_root).resolve()
        if not str(root).startswith('/mnt/beegfs/') or any(c.isspace() for c in str(root)):
            raise SystemExit('Submitted run must be on shared /mnt/beegfs/ without whitespace in its path')
        if not (root / 'inventory_config.json').is_file() or not (root / 'run.sbatch').is_file():
            raise SystemExit(f'Not a prepared inventory run: {root}')
        print('Resubmitting existing staged run; its recorded inputs/resources are reused.', flush=True)
    else:
        root = (Path(config['output_root']) / ('inventory_' + utc() + '_' + uuid.uuid4().hex[:8])).resolve()
        if not str(root).startswith('/mnt/beegfs/') or any(c.isspace() for c in str(root)):
            raise SystemExit('Submitted output must be on shared /mnt/beegfs/ without whitespace in its path')
        root.mkdir(parents=True, exist_ok=False)
        shutil.copyfile(Path(__file__).resolve(), root / 'inspect_wgs_cohort.py')
        write_json(root / 'inventory_config.json', config)
        snapshot = snapshot_repo(config['repo'], root / 'source_snapshot')
        (root / 'source_snapshot').mkdir(exist_ok=True)
        write_json(root / 'source_snapshot.json', snapshot)
        copy_small(config['candidate_roster'], root / 'cohort_candidate_roster.json')
        (root / 'run.sbatch').write_text(render_job(root, config))
    subprocess.run(['bash', '-n', str(root / 'run.sbatch')], check=True)
    submitted = subprocess.run(['sbatch', '--parsable', str(root / 'run.sbatch')], text=True,
                               capture_output=True, check=True)
    job = submitted.stdout.strip().split(';')[0]
    print('Submitted inventory:', job)
    print('Run/logs:', root)
    print('Return when completed:', root / 'WGS_cohort_inventory.zip')
    print('Resume if interrupted:', shlex.join(['sbatch', str(root / 'run.sbatch')]))


if __name__ == '__main__':
    main()
