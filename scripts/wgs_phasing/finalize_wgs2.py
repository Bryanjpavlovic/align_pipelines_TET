#!/usr/bin/env python3
"""Copy the completed WGS_2 repair into an independent, verified finished directory."""
from __future__ import annotations

import argparse
import fcntl
import hashlib
import json
import os
from pathlib import Path
import re
import shlex
import shutil
import stat
import subprocess
import sys
import time
from datetime import datetime, timezone
import uuid
import zipfile

VERSION = 1
SAMPLE = 'WGS_2'
ROOT = Path('/mnt/beegfs/home/b/WGS2_PhasePilot/no_umi')
REPAIR_NAME = 'proper_pairs_20261116T203041Z_gv6iyp8h'
REPOSITORY = Path(__file__).resolve().parents[2]
OWNER = 'WGS_2_verified_finalization_v1'
BLOCK = 8 * 1024 * 1024
SOURCE_SUFFIXES = {'.py', '.nf', '.json', '.config', '.sbatch', '.sh', '.tsv', '.txt', '.log', '.html'}


def now():
    return datetime.now(timezone.utc).isoformat()


def dump(path, data):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(path.name + '.writing')
    with temporary.open('w') as stream:
        json.dump(data, stream, indent=2, sort_keys=True)
        stream.write('\n')
        stream.flush()
        os.fsync(stream.fileno())
    temporary.replace(path)


def load(path):
    return json.loads(Path(path).read_text())


def require(path, nonempty=True):
    path = Path(path).absolute()
    if not path.is_file() or (nonempty and path.stat().st_size == 0):
        raise ValueError(f'Missing or empty required file: {path}')
    return path


def signature(path):
    path = Path(path)
    info = path.stat()
    if not stat.S_ISREG(info.st_mode):
        raise ValueError(f'Not a regular source file: {path}')
    return {'realpath': str(path.resolve(strict=True)), 'size': info.st_size,
            'mtime_ns': info.st_mtime_ns, 'ctime_ns': info.st_ctime_ns}


def sha256(path, label=None):
    h = hashlib.sha256()
    count, last = 0, time.monotonic()
    with Path(path).open('rb') as stream:
        while data := stream.read(BLOCK):
            h.update(data)
            count += len(data)
            if label and time.monotonic() - last >= 30:
                print(f'{label}: {count / 2**30:.2f} GiB checked', flush=True)
                last = time.monotonic()
    return h.hexdigest()


def same_file_choices(paths, label):
    found = [Path(p).absolute() for p in paths if Path(p).is_file()]
    if not found:
        raise ValueError(f'Missing {label}; checked: ' + ', '.join(map(str, paths)))
    real = {p.resolve() for p in found}
    if len(real) > 1:
        # Only metadata files use this resolver; directories are handled separately.
        if len({p.stat().st_size for p in found}) > 1 or len({sha256(p) for p in found}) > 1:
            raise ValueError(f'Conflicting {label} copies: ' + ', '.join(map(str, found)))
    return require(found[0])


def safe_relative(value):
    p = Path(value)
    if p.is_absolute() or '..' in p.parts or str(p) in ('', '.'):
        raise ValueError(f'Unsafe destination path: {value}')
    return p


def tree_files(base, maximum=15000):
    """Follow selected published trees only; reject loops and nonregular entries."""
    base = Path(base)
    if not base.is_dir():
        raise ValueError(f'Missing selected results directory: {base}')
    result = []
    def visit(directory, relative, ancestors):
        real = directory.resolve(strict=True)
        if real in ancestors:
            raise ValueError(f'Symlink directory cycle: {directory}')
        if len(relative.parts) > 10:
            raise ValueError(f'Unexpected nested results directory: {directory}')
        for child in sorted(directory.iterdir()):
            rel = relative / child.name
            if child.is_dir():
                visit(child, rel, ancestors | {real})
            elif child.is_file():
                result.append((child, rel))
                if len(result) > maximum:
                    raise ValueError(f'Selected results tree exceeds {maximum} files: {base}')
            else:
                raise ValueError(f'Broken link or nonregular results entry: {child}')
    visit(base, Path(), set())
    return result


def require_index(path):
    options = [Path(str(path) + extension) for extension in ('.csi', '.tbi')]
    if not any(p.is_file() and p.stat().st_size for p in options):
        raise ValueError(f'Missing VCF/BCF index: {path}')


def inventory(args):
    root = args.root.resolve(strict=True)
    repair = (args.repair or root / 'repairs' / REPAIR_NAME).resolve(strict=True)
    destination = args.destination.absolute() if args.destination else root.parent / 'finished' / SAMPLE
    if destination.is_symlink():
        raise ValueError(f'Finished destination must not be a symlink: {destination}')
    destination = destination.parent.resolve() / destination.name
    if destination == root or destination.is_relative_to(root) or root.is_relative_to(destination):
        raise ValueError('Finished destination must be outside the source run directory')
    for product in ('phased', 'population', 'reads'):
        require_index(require(repair / f'results/phase/{SAMPLE}.{product}.vcf.gz'))
    for name in (f'{SAMPLE}.phase_summary.json', 'known_blocks.json', 'repair_report.json'):
        require(repair / 'results/phase' / name)
    for name in (f'{SAMPLE}.read_haplotag.bam', f'{SAMPLE}.read_haplotag.bam.bai',
                 f'{SAMPLE}.read_haplotag.json', f'{SAMPLE}.read_haplotag.log'):
        require(repair / 'results/haplotag' / name)
    require_index(require(repair / f'results/haplotag/{SAMPLE}.read_haplotag_sites.vcf.gz'))
    for suffix in ('normalized.vcf.gz', 'g.vcf.gz'):
        require_index(require(root / f'calls/{SAMPLE}.nuclear.{suffix}'))
    require(root / f'calls/{SAMPLE}.nuclear.calling.json')
    for suffix in ('normalized.vcf.gz', 'raw.vcf.gz', 'pileup.bcf'):
        require_index(require(root / f'calls/mitochondria/{SAMPLE}.chrM.{suffix}'))
    for suffix in ('calling.json', 'read_counts.tsv'):
        require(root / f'calls/mitochondria/{SAMPLE}.chrM.{suffix}')
    qc = same_file_choices([root / f'qc/sample/qc/{SAMPLE}.qc.json',
                            root / f'qc/sample/{SAMPLE}.qc.json'], 'sample QC report')
    for name in (f'{SAMPLE}.stats.txt', f'{SAMPLE}.coverage.tsv'):
        require(root / 'qc' / name)
    rows = {}
    def add(source, relative):
        source = require(source, nonempty=False)
        relative = safe_relative(relative).as_posix()
        if relative in rows:
            if rows[relative]['source'] != str(source):
                raise ValueError(f'Duplicate archive destination: {relative}')
            return
        rows[relative] = {'source': str(source), 'destination': relative, 'source_signature': signature(source)}
    def add_tree(source, relative):
        for path, tail in tree_files(source):
            add(path, Path(relative) / tail)
    for source, target in ((repair / 'results/phase', 'phase'), (repair / 'results/haplotag', 'haplotag'),
                           (root / 'calls', 'calls'), (root / 'qc', 'qc')):
        add_tree(source, target)
    for name in ('reference.fa', 'reference.fa.fai'):
        add(require(root / 'reference' / name), Path('reference') / name)
    par = same_file_choices([root / 'resources/resources/chm13.par.bed',
                            root / 'resources/chm13.par.bed'], 'CHM13 PAR intervals')
    add(par, 'resources/chm13.par.bed')
    map_dirs = [p for p in (root / 'resources/resources/maps', root / 'resources/maps') if p.is_dir()]
    if not map_dirs:
        raise ValueError('Missing genetic-map directory in known published resource layouts')
    if len({p.resolve() for p in map_dirs}) > 1:
        raise ValueError('Both resource map layouts exist; use one unambiguous published map directory')
    add_tree(map_dirs[0], 'resources/maps')
    if (root / 'reference_compatibility').is_dir():
        for path, relative in tree_files(root / 'reference_compatibility'):
            if path.suffix in {'.tsv', '.json', '.md', '.txt', '.log', '.sbatch', '.py'}:
                add(path, Path('reference/compatibility') / relative)
    if (root / f'{SAMPLE}.markdup.txt').is_file():
        add(root / f'{SAMPLE}.markdup.txt', f'qc/{SAMPLE}.markdup.txt')
    for name in ('WGS2_phase_repair_results.zip', 'repair_report.txt'):
        add(require(repair / 'results' / name), Path('provenance/repair') / name)
    for name in ('inputs.json', 'completed.json', 'params.json', 'repair.config', 'workflow.nf',
                 'repair_phase_links.py', 'repair_phase_worker.py', 'phase_variants.py',
                 'diagnosed_blocks.json', 'run.sbatch', 'trace.tsv', 'nextflow.log', 'job_id.txt'):
        p = repair / name
        if p.is_file():
            add(p, Path('provenance/repair') / name)
    for pattern in ('controller_*.out', 'controller_*.err'):
        for p in sorted(repair.glob(pattern)):
            if p.is_file(): add(p, Path('provenance/repair') / p.name)
    # These are the two observed successful WGS_2 executions, not a recursive run search.
    for launch_name in ('mapping_e45fn39x', 'all_s4tuc3sq'):
        launch = root / 'launches' / launch_name
        if not launch.is_dir(): continue
        prefix = Path('provenance/executed') / launch_name
        for p in sorted(launch.iterdir()):
            if p.is_file() and (p.suffix in SOURCE_SUFFIXES or p.name == 'nextflow.config.wgs2_map' or re.match(r'controller_.*\.(out|err)$', p.name)):
                add(p, prefix / p.name)
        for directory in ('scripts', 'workflows'):
            source = launch / directory
            if source.is_dir():
                for p, rel in tree_files(source):
                    if p.suffix in {'.py', '.nf', '.json', '.sh', '.config'} and '__pycache__' not in rel.parts:
                        add(p, prefix / directory / rel)
    current = args.repository.absolute()
    for name in ('wgs2_map.nf', 'workflows/wgs2_analysis.nf', 'workflows/align_dna.nf',
                 'nextflow.config.wgs2_map', 'wgs2_mapping.json'):
        p = current / name
        if p.is_file(): add(p, Path('provenance/current_source') / name)
    for p in sorted((current / 'scripts/wgs_phasing').glob('*.py')):
        if p.is_file(): add(p, Path('provenance/current_source/scripts/wgs_phasing') / p.name)
    plan = {'owner': OWNER, 'version': VERSION, 'sample': SAMPLE, 'root': str(root),
            'repair': str(repair), 'destination': str(destination), 'created_utc': now(),
            'qc_relative': qc.relative_to(root).as_posix(), 'files': sorted(rows.values(), key=lambda x: x['destination'])}
    # Stable identity excludes wall-clock metadata but includes every source fingerprint.
    plan['plan_id'] = hashlib.sha256(json.dumps({k:v for k,v in plan.items() if k != 'created_utc'}, sort_keys=True).encode()).hexdigest()
    return plan


def check_report_sources(plan):
    repair = Path(plan['repair'])
    summary = load(repair / f'results/phase/{SAMPLE}.phase_summary.json')
    comparison = load(repair / 'results/phase/repair_report.json')
    known = load(repair / 'results/phase/known_blocks.json')
    hap = load(repair / f'results/haplotag/{SAMPLE}.read_haplotag.json')
    if summary.get('sample') != SAMPLE or hap.get('sample') != SAMPLE:
        raise ValueError('Repair reports do not describe WGS_2')
    if known.get('all_passed') is not True or not known.get('checks') or not all(x.get('passed') is True for x in known['checks']):
        raise ValueError('Known-block/control repair checks did not pass')
    if hap.get('full_bam_per_contig_alignment_counts_preserved') is not True:
        raise ValueError('Final full BAM count-preservation validation is missing or failed')
    with zipfile.ZipFile(repair / 'results/WGS2_phase_repair_results.zip') as bundle:
        evidence = json.loads(bundle.read('evidence.json'))
    if hap['alignment_counts'] != evidence['original_counts']:
        raise ValueError('Final BAM and original alignment counts disagree')
    if any(evidence['selected_counts'].get(k, -1) + evidence['excluded_counts'].get(k, -1) != n
           for k,n in evidence['original_counts'].items()):
        raise ValueError('Evidence split alignment counts disagree')
    products = summary['products']
    record_totals = []
    for name in ('phased', 'population', 'reads'):
        entry = products[name]
        if entry['records'] != sum(entry['status_counts'].values()):
            raise ValueError(f'{name} variant record/status totals disagree')
        record_totals.append(entry['records'])
    if len(set(record_totals)) != 1 or record_totals[0] <= 0:
        raise ValueError('Complete phase product record totals disagree')
    pop = products['phased']['status_counts'].get('POPULATION', 0)
    if pop != products['population']['status_counts'].get('POPULATION', 0) or pop != comparison['population_assignments_verified_unchanged']:
        raise ValueError('Population preservation totals disagree')
    if products['reads']['status_counts'].get('READ', 0) != comparison['after']['phased_heterozygotes']:
        raise ValueError('Physical phase totals disagree')
    if comparison['after']['blocks_over_1Mb'] != 0:
        raise ValueError('Reviewed long-block anomaly remains')
    return summary, comparison, known, hap


def assert_sources(plan):
    for row in plan['files']:
        if signature(row['source']) != row['source_signature']:
            raise ValueError(f'Source changed since planning: {row["source"]}; do not resume this plan')


def owned_state(path, plan):
    value = load(path)
    if value.get('owner') != OWNER or value.get('plan_id') != plan['plan_id']:
        raise ValueError(f'Foreign or conflicting finalization state: {path}')
    return value


def verify_existing(destination, plan):
    marker = destination / 'COMPLETED.json'
    if not marker.is_file():
        raise ValueError(f'Destination exists without this finalizer completion marker: {destination}')
    completed = owned_state(marker, plan)
    manifest = load(destination / 'manifest.json')
    if sha256(destination / 'manifest.json') != completed['manifest_sha256'] or sha256(destination / 'WGS2_finished_report.zip') != completed['report_sha256']:
        raise ValueError('Finished manifest/report checksum changed')
    if manifest.get('plan_id') != plan['plan_id']:
        raise ValueError('Finished manifest and completion marker disagree')
    for row in manifest['files']:
        target = destination / safe_relative(row['destination'])
        if target.is_symlink() or not target.is_file() or signature(target) != row['destination_signature']:
            raise ValueError(f'Finished file changed: {target}')
    print(f'Already finalized and unchanged: {destination}', flush=True)
    return completed


def copy_file(row, target):
    source = Path(row['source'])
    if signature(source) != row['source_signature']:
        raise ValueError(f'Source changed: {source}')
    target.parent.mkdir(parents=True, exist_ok=True)
    if target.is_symlink():
        raise ValueError(f'Refusing symlink destination file: {target}')
    if target.exists():
        # Recover a crash between the verified-file rename and journal commit.
        source_hash = sha256(source, '  recovering source ' + row['destination'])
        target_hash = sha256(target, '  recovering copy ' + row['destination'])
        if signature(source) != row['source_signature'] or source_hash != target_hash:
            raise ValueError(f'Unjournaled destination differs from source: {target}')
        return {'sha256': target_hash, 'bytes': target.stat().st_size, 'destination_signature': signature(target)}
    partial = target.with_name(target.name + '.copying')
    if partial.is_symlink():
        raise ValueError(f'Refusing symlink copy temporary: {partial}')
    h, count, last = hashlib.sha256(), 0, time.monotonic()
    with source.open('rb') as src, partial.open('wb') as dst:
        while data := src.read(BLOCK):
            dst.write(data); h.update(data); count += len(data)
            if time.monotonic() - last >= 30:
                print(f'  copying {row["destination"]}: {count / 2**30:.2f} GiB', flush=True)
                last = time.monotonic()
        dst.flush(); os.fsync(dst.fileno())
    if signature(source) != row['source_signature'] or count != row['source_signature']['size']:
        raise ValueError(f'Source changed while copying: {source}')
    copied_hash = sha256(partial, '  verifying ' + row['destination'])
    if copied_hash != h.hexdigest():
        raise ValueError(f'Copy checksum mismatch: {target}')
    os.chmod(partial, stat.S_IMODE(source.stat().st_mode) & 0o777)
    partial.replace(target)
    return {'sha256': copied_hash, 'bytes': count, 'destination_signature': signature(target)}


def write_summary(stage, plan, summary, comparison, known, hap):
    status = summary['products']['phased']['status_counts']
    phased = status.get('POPULATION',0) + status.get('READ',0)
    hets = sum(c.get('input_counts',{}).get('input_diploid_heterozygotes',0) for c in summary['chromosome_metrics'])
    products = {'combined_phase_vcf': f'phase/{SAMPLE}.phased.vcf.gz',
                'population_phase_vcf': f'phase/{SAMPLE}.population.vcf.gz',
                'read_phase_vcf': f'phase/{SAMPLE}.reads.vcf.gz',
                'read_haplotag_bam': f'haplotag/{SAMPLE}.read_haplotag.bam',
                'nuclear_calls_vcf': f'calls/{SAMPLE}.nuclear.normalized.vcf.gz',
                'nuclear_gvcf': f'calls/{SAMPLE}.nuclear.g.vcf.gz',
                'mitochondrial_calls_vcf': f'calls/mitochondria/{SAMPLE}.chrM.normalized.vcf.gz',
                'reference': 'reference/reference.fa', 'sample_qc': plan['qc_relative']}
    result = {'sample': SAMPLE, 'archive_owner': OWNER, 'finished_directory': plan['destination'],
              'products': products, 'nuclear_variant_records': summary['products']['phased']['records'],
              'combined_phased_heterozygotes': phased, 'called_diploid_heterozygotes': hets,
              'population_assignments_preserved': comparison['population_assignments_verified_unchanged'],
              'physical_phase_before_after': {k:comparison[k] for k in ('before','after')},
              'known_link_checks_passed': known['all_passed'],
              'full_bam_alignment_count': sum(hap['alignment_counts'].values()),
              'bam_counts_preserved_per_contig': hap['full_bam_per_contig_alignment_counts_preserved'],
              'haplotag_phase_source': products['read_phase_vcf'],
              'interpretation': 'HP/PS use the READ VCF, not composite or population phase; phase-set labels are local, not parental labels. Counts and repair checks are not truth-based accuracy.',
              'archive_scope': 'Independent copies of final repaired phase/BAM, original variant calls and gVCFs, mitochondrial outputs, QC, reference, maps, and provenance. No raw FASTQs, original duplicate BAM, Nextflow work/cache, population-panel payload or installed software/models are duplicated.',
              'source_path_policy': 'Historical absolute paths inside copied JSON/logs remain original provenance. Use the relative products in this file for this finished archive.',
              'current_source_policy': 'provenance/current_source is a snapshot at finalization, not proof that those exact files generated the original data.',
              'source_root': plan['root'], 'repair_root': plan['repair']}
    dump(stage / 'final_results.json', result)
    lines = [f'# {SAMPLE} finished results', '',
             f'Combined phased heterozygotes: **{phased:,} / {hets:,} ({phased / hets:.2%})**.' if hets else f'Combined phased heterozygotes: **{phased:,}**.',
             f'Population assignments unchanged: **{result["population_assignments_preserved"]:,}**.',
             f'Physical-phase heterozygotes: **{comparison["after"]["phased_heterozygotes"]:,}**; blocks over 1 Mb: **{comparison["after"]["blocks_over_1Mb"]}**.',
             f'All **{result["nuclear_variant_records"]:,}** nuclear records retained; final full BAM contains **{result["full_bam_alignment_count"]:,}** alignments with original per-contig counts.', '',
             '## Main products', '', '| Product | Relative path |', '|---|---|']
    lines += [f'| {name.replace("_", " ")} | `{path}` |' for name,path in products.items()]
    qc = load(stage / plan['qc_relative'])
    lines += ['', '## QC', '']
    for row in qc.get('coverage',{}).get('rows',[]):
        if row.get('region') == 'AUTOSOMES':
            lines.append(f'Postduplicate autosomal mean depth: {row["mean_depth"]:.2f}×; ≥10×: {row["fraction_at_least"]["10"]:.2%}; ≥20×: {row["fraction_at_least"]["20"]:.2%}.')
    ancestry = qc.get('ancestry',{}).get('query',{}).get('predicted_ancestry')
    contamination = qc.get('contamination',{}).get('freemix_percent')
    if ancestry is not None: lines.append(f'Broad reference ancestry label: {ancestry}.')
    if contamination is not None: lines.append(f'verifyBamID2 FREEMIX: {contamination:.4f}%.')
    lines += ['', result['interpretation'], '',
              'Every archived data file is a real copy: the finished directory has no dependency on the original work-directory symlinks.',
              'The original run and its work/cache directories are unchanged. Copying results does not make the full analysis rerunnable without its external panel, models, software and input reads.',
              'Copied reports retain historical paths; final_results.json supplies the authoritative relative paths here.', '']
    (stage / f'{SAMPLE}.summary.md').write_text('\n'.join(lines))


def check_stage_contents(stage, plan, complete=False):
    """Only known archive targets and owned progress files may be published."""
    originals = {r['destination'] for r in plan['files']}
    generated = {f'{SAMPLE}.summary.md', 'final_results.json', 'manifest.json', 'SHA256SUMS',
                 'WGS2_finished_report.zip', 'COMPLETED.json', 'finalization_state.json',
                 'provenance/finalization/finalize_wgs2.py', 'provenance/finalization/plan.json'}
    allowed = originals | generated
    if not complete:
        allowed |= {p + '.copying' for p in originals}
        allowed |= {p + '.writing' for p in generated}
    directories = {str(p) for name in allowed for p in Path(name).parents if str(p) != '.'}
    def visit(directory):
        for child in directory.iterdir():
            relative = child.relative_to(stage).as_posix()
            if child.is_symlink():
                raise ValueError(f'Refusing symlink in finalization staging: {child}')
            if child.is_dir():
                if relative not in directories:
                    raise ValueError(f'Unexpected directory in owned staging: {child}')
                visit(child)
            elif child.is_file():
                if relative not in allowed:
                    raise ValueError(f'Unexpected file in owned staging: {child}')
            else:
                raise ValueError(f'Unexpected nonregular staging entry: {child}')
    visit(stage)


def worker(plan_path):
    plan = load(plan_path)
    if plan.get('owner') != OWNER or plan.get('version') != VERSION:
        raise ValueError('Unsupported finalization plan')
    destination = Path(plan['destination'])
    parent = destination.parent
    parent.mkdir(parents=True, exist_ok=True)
    lock_path = parent / ('.' + destination.name + '.finalize.lock')
    if lock_path.is_symlink(): raise ValueError(f'Refusing symlink lock: {lock_path}')
    with lock_path.open('a') as lock:
        try: fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError: raise ValueError('Another finalization is active for this destination')
        if destination.is_symlink():
            raise ValueError(f'Refusing symlink finished destination: {destination}')
        if destination.exists():
            verify_existing(destination, plan)
            return
        stage = parent / ('.' + destination.name + '.partial')
        marker = stage / 'finalization_state.json'
        if stage.is_symlink(): raise ValueError(f'Refusing symlink staging directory: {stage}')
        if stage.exists():
            if not marker.is_file(): raise ValueError(f'Existing unowned staging directory: {stage}')
            state = owned_state(marker, plan)
        else:
            stage.mkdir()
            state = {'owner': OWNER, 'plan_id': plan['plan_id'], 'created_utc': now(), 'verified_files': {}}
            dump(marker, state)
        check_stage_contents(stage, plan)
        # A killed atomic JSON write can leave a disposable .writing sibling.
        for name in ('finalization_state.json', 'final_results.json', 'manifest.json', 'COMPLETED.json'):
            (stage / (name + '.writing')).unlink(missing_ok=True)
        assert_sources(plan)
        reports = check_report_sources(plan)
        total = sum(r['source_signature']['size'] for r in plan['files'])
        remaining = sum(r['source_signature']['size'] for r in plan['files'] if r['destination'] not in state['verified_files'])
        if shutil.disk_usage(parent).free < remaining + 512 * 1024 * 1024:
            raise ValueError('Insufficient reported destination free space for independent copies')
        print(f'Copying {len(plan["files"])} files ({total / 2**30:.2f} GiB); source files remain untouched.', flush=True)
        for number,row in enumerate(plan['files'], 1):
            relative = safe_relative(row['destination'])
            target = stage / relative
            previous = state['verified_files'].get(row['destination'])
            if previous:
                if target.is_symlink() or not target.is_file() or signature(target) != previous['destination_signature']:
                    raise ValueError(f'Previously verified copy changed: {target}')
                print(f'[{number}/{len(plan["files"])}] verified copy reused: {relative}', flush=True)
                continue
            print(f'[{number}/{len(plan["files"])}] {relative} ({row["source_signature"]["size"] / 2**20:.1f} MiB)', flush=True)
            state['verified_files'][row['destination']] = copy_file(row, target)
            dump(marker, state)
        assert_sources(plan)
        write_summary(stage, plan, *reports)
        # The exact submitted finalizer and plan are provenance, independent copies.
        provenance = stage / 'provenance/finalization'
        provenance.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(__file__, provenance / 'finalize_wgs2.py')
        shutil.copyfile(plan_path, provenance / 'plan.json')
        manifest_rows = [{**row, **state['verified_files'][row['destination']]} for row in plan['files']]
        for relative in (f'{SAMPLE}.summary.md', 'final_results.json', 'provenance/finalization/finalize_wgs2.py', 'provenance/finalization/plan.json'):
            p = stage / relative
            manifest_rows.append({'destination': relative, 'source': 'generated_by_finalizer',
                                  'sha256': sha256(p), 'bytes': p.stat().st_size, 'destination_signature': signature(p)})
        # Update realpath strings for the pending atomic directory rename; inode/mtime remain unchanged.
        for row in manifest_rows:
            row['destination_signature']['realpath'] = str(destination / row['destination'])
        manifest = {'owner': OWNER, 'plan_id': plan['plan_id'], 'created_utc': now(),
                    'verification': 'Each copied file was SHA256-compared to source bytes during the copy and a separate destination read. Source fingerprints remained stable. Resume reuses verified unchanged destination files.',
                    'files': manifest_rows}
        dump(stage / 'manifest.json', manifest)
        (stage / 'SHA256SUMS').write_text(''.join(f'{r["sha256"]}  {r["destination"]}\n' for r in manifest_rows))
        report_path = stage / 'WGS2_finished_report.zip'
        with zipfile.ZipFile(report_path, 'w', zipfile.ZIP_DEFLATED) as bundle:
            for relative in (f'{SAMPLE}.summary.md', 'final_results.json', 'manifest.json', 'SHA256SUMS'):
                bundle.write(stage / relative, relative)
            current_source = stage / 'provenance/current_source'
            if current_source.is_dir():
                for source, relative in tree_files(current_source):
                    bundle.write(source, 'current_source/' + relative.as_posix())
        # Reject stale partial files, unexpected entries and any symlink component.
        check_stage_contents(stage, plan, complete=True)
        dump(stage / 'COMPLETED.json', {'owner': OWNER, 'plan_id': plan['plan_id'], 'completed_utc': now(),
              'finished_directory': str(destination), 'verified_copy_files': len(plan['files']),
              'copied_bytes': total, 'report': 'WGS2_finished_report.zip',
              'manifest_sha256': sha256(stage / 'manifest.json'), 'report_sha256': sha256(report_path)})
        if destination.exists(): raise ValueError(f'Destination appeared during finalization: {destination}')
        stage.rename(destination)
        (destination / marker.name).unlink()
        print(f'Finished results: {destination}', flush=True)
        print(f'Return report: {destination / "WGS2_finished_report.zip"}', flush=True)


def submit(args, plan):
    root = Path(plan['root'])
    run_parent = root / 'finalization'
    run_parent.mkdir(exist_ok=True)
    run = run_parent / ('finish_' + datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%SZ_') + uuid.uuid4().hex[:8])
    run.mkdir()
    source = run / 'finalize_wgs2.py'
    shutil.copyfile(__file__, source)
    # Snapshot current repository code on the login node; /home is not shared.
    for row in plan['files']:
        if row['destination'].startswith('provenance/current_source/'):
            snapshot = run / row['destination']
            snapshot.parent.mkdir(parents=True, exist_ok=True)
            if signature(row['source']) != row['source_signature']:
                raise ValueError(f'Current source changed before snapshot: {row["source"]}')
            shutil.copyfile(row['source'], snapshot)
            if signature(row['source']) != row['source_signature'] or sha256(row['source']) != sha256(snapshot):
                raise ValueError(f'Current source changed while snapshotting: {row["source"]}')
            row['original_source'] = row['source']
            row['source'] = str(snapshot)
            row['source_signature'] = signature(snapshot)
    # Staging path changes are not the scientific inventory identity. Existing partial copies
    # resume using the exact staged plan via the printed run.sbatch, not a fresh --submit.
    dump(run / 'plan.json', plan)
    tmp = run / 'tmp'
    tmp.mkdir()
    q = shlex.quote
    lines = ['#!/bin/bash', '#SBATCH --job-name=WGS2_finalize', '#SBATCH --partition=' + args.partition,
             '#SBATCH --time=7-00:00:00', '#SBATCH --cpus-per-task=2', '#SBATCH --mem=4G',
             '#SBATCH --chdir=' + q(str(run)), '#SBATCH --output=' + q(str(run / 'finalize_%j.out')),
             '#SBATCH --error=' + q(str(run / 'finalize_%j.err')), 'set -euo pipefail',
             'module purge', 'module load miniforge/3 phasing/1.0', 'export PYTHONDONTWRITEBYTECODE=1',
             'export TMPDIR=' + q(str(tmp)), 'export TMP="$TMPDIR" TEMP="$TMPDIR" XDG_CACHE_HOME="$TMPDIR/cache"',
             'mkdir -p "$TMPDIR/cache"',
             shlex.join(['python', str(source), '--worker', str(run / 'plan.json')]),
             'rmdir "$TMPDIR/cache" "$TMPDIR" 2>/dev/null || true', '']
    batch = run / 'run.sbatch'
    batch.write_text('\n'.join(lines))
    subprocess.run(['bash', '-n', str(batch)], check=True)
    answer = subprocess.run(['sbatch', '--parsable', str(batch)], text=True, capture_output=True, check=True)
    (run / 'job_id.txt').write_text(answer.stdout)
    print('Submitted finalization: ' + answer.stdout.strip(), flush=True)
    print('Logs: ' + str(run), flush=True)
    print('Finished results: ' + plan['destination'], flush=True)
    print('Return when completed: ' + str(Path(plan['destination']) / 'WGS2_finished_report.zip'), flush=True)
    print('Resume if interrupted: sbatch ' + q(str(batch)), flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root', type=Path, default=ROOT)
    parser.add_argument('--repair', type=Path)
    parser.add_argument('--destination', type=Path)
    parser.add_argument('--repository', type=Path, default=REPOSITORY)
    parser.add_argument('--partition', default='foreground_b')
    parser.add_argument('--submit', action='store_true')
    parser.add_argument('--worker', type=Path, help=argparse.SUPPRESS)
    args = parser.parse_args()
    if args.worker:
        worker(args.worker)
        return
    if not re.fullmatch(r'[A-Za-z0-9_.-]+', args.partition):
        parser.error('Partition must be a plain Slurm partition identifier')
    plan = inventory(args)
    destination = Path(plan['destination'])
    if destination.exists():
        verify_existing(destination, plan)
        return
    partial = destination.parent / ('.' + destination.name + '.partial')
    if partial.exists():
        raise ValueError(f'Existing partial finalization: {partial}. Resume its printed run.sbatch rather than submitting a new plan.')
    print(f'Plan: {len(plan["files"])} files, {sum(r["source_signature"]["size"] for r in plan["files"]) / 2**30:.2f} GiB -> {destination}', flush=True)
    if args.submit:
        submit(args, plan)
    else:
        print('Inspection only; use --submit to copy and verify in Slurm.', flush=True)


if __name__ == '__main__':
    try:
        main()
    except (ValueError, OSError, KeyError, json.JSONDecodeError, subprocess.CalledProcessError, zipfile.BadZipFile) as error:
        print(f'Finalization stopped: {error}', file=sys.stderr, flush=True)
        raise SystemExit(1)
