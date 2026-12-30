#!/usr/bin/env python3
"""Repair WGS_2 read phase using proper-pair evidence; reuse calls/population phase.

All outputs go into a new scoped repair directory. No original files are changed.
Nextflow stages are resumable until success; owned large evidence intermediates
are then removed. The finished full BAM retains excluded alignments without HP/PS.
"""
from __future__ import annotations

import argparse
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import re
import shlex
import shutil
import subprocess
import sys
import tempfile
import zipfile

ROOT = Path('/mnt/beegfs/home/b/WGS2_PhasePilot/no_umi')
HELPER_SHA256 = '3ff8d302b8b653dfdc70b8529b6d33b316249bf4a40000e41f9b279e48825a56'
CHROMS = [f'chr{i}' for i in range(1, 23)] + ['chrX']
POLICY = ('Physical phasing and HP/PS assignment use only paired, proper-pair, '
          'primary mapped alignments with mapped mates, MAPQ>=20, and no '
          'duplicate/QC-fail flag (samtools -f 3 -F 3852 -q 20). '
          'Excluded alignments remain in the final full BAM without HP/PS/PC. '
          'This conservative policy also forgoes within-read links on excluded reads; '
          'no block-span cutoff is applied and no accuracy claim is made.')


def run(cmd):
    cmd = [str(x) for x in cmd]
    print('+ ' + shlex.join(cmd), flush=True)
    subprocess.run(cmd, check=True)


def write_json(path, value):
    Path(path).write_text(json.dumps(value, indent=2) + '\n')


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def require(path):
    path = Path(path).absolute()
    if not path.is_file() or path.stat().st_size == 0:
        raise ValueError(f'Missing or empty input: {path}')
    return path


def resolve_product(candidates, label):
    """Accept only explicit publisher layouts, never guess from a recursive search."""
    found = [Path(p).absolute() for p in candidates if Path(p).is_file() and Path(p).stat().st_size]
    if not found:
        raise ValueError(f'Missing {label}; checked: ' + ', '.join(map(str, candidates)))
    if len(found) > 1 and len({p.resolve() for p in found}) > 1:
        # If a user copied a published product to a flat layout, accept both
        # only when their bytes are identical. Never silently choose a version.
        if len({p.stat().st_size for p in found}) > 1 or len({digest(p) for p in found}) > 1:
            raise ValueError(f'Conflicting {label} copies: ' + ', '.join(map(str, found)))
    return found[0]


def resolve_inputs(root):
    resolved = {'par_bed': str(resolve_product([
        root / 'resources/resources/chm13.par.bed', root / 'resources/chm13.par.bed'], 'PAR BED')),
        'master': str(require(root / 'calls/WGS_2.nuclear.normalized.vcf.gz')), 'chromosomes': {}}
    for c in CHROMS:
        values = {'vcf': str(require(root / f'calls/chromosomes/WGS_2.{c}.normalized.vcf.gz'))}
        for key, suffix in (('population', 'population.vcf.gz'), ('metrics', 'phase_metrics.json')):
            name = f'WGS_2.{c}.{suffix}'
            values[key] = str(resolve_product([
                root / 'phasing/chromosomes/phase' / name,
                root / 'phasing/chromosomes' / name], f'{c} {key}'))
        resolved['chromosomes'][c] = values
    return resolved


def indexed_counts(path):
    import pysam
    with pysam.AlignmentFile(str(path), 'rb') as bam:
        if not bam.has_index():
            raise ValueError(f'Missing index: {path}')
        counts = {s.contig: s.mapped + s.unmapped for s in bam.get_index_statistics()}
        counts['NO_COORDINATE'] = bam.nocoordinate
        return counts


def evidence(args):
    import pysam
    with pysam.AlignmentFile(str(args.bam), 'rb') as bam:
        groups = bam.header.to_dict().get('RG', [])
        if not groups or any(g.get('SM') != 'WGS_2' for g in groups):
            raise ValueError('Expected single-sample WGS_2 BAM read groups')
    run(['samtools', 'view', '-@', args.threads - 1, '-b', '-f', '3', '-F', '3852', '-q', '20',
         '-x', 'HP', '-x', 'PS', '-x', 'PC', '-o', 'evidence.bam', '-U', 'excluded.raw.bam', args.bam])
    # -U can bypass tag removal in some samtools versions; explicitly strip the
    # excluded stream so old haplotags can never survive on unsupported reads.
    run(['samtools', 'view', '-@', args.threads - 1, '-b', '-x', 'HP', '-x', 'PS', '-x', 'PC',
         '-o', 'excluded.bam', 'excluded.raw.bam'])
    for p in ('evidence.bam', 'excluded.bam'):
        run(['samtools', 'index', '-@', args.threads - 1, p])
        run(['samtools', 'quickcheck', '-v', p])
    original = indexed_counts(args.bam)
    selected, excluded = indexed_counts('evidence.bam'), indexed_counts('excluded.bam')
    if any(original[k] != selected[k] + excluded[k] for k in original):
        raise ValueError('Evidence split did not preserve original per-contig alignment counts')
    write_json('evidence.json', {'policy': POLICY, 'original_counts': original,
               'selected_counts': selected, 'excluded_counts': excluded,
               'selected_alignments': sum(selected.values()), 'excluded_alignments': sum(excluded.values()),
               'owned_evidence_directory': str(Path.cwd().resolve())})
    Path('excluded.raw.bam').unlink()


def verify(args):
    import pysam
    checks = json.loads(args.targets.read_text())['checks']
    results = []
    with pysam.VariantFile(str(args.vcf)) as vcf:
        for c in checks:
            values = []
            for pos in (c['left'], c['right']):
                records = [r for r in vcf.fetch(c['chrom'], pos - 1, pos) if r.pos == pos]
                if len(records) != 1:
                    raise ValueError(f'Expected exactly one original diagnostic site: {c["chrom"]}:{pos}')
                s = records[0].samples['WGS_2']
                values.append({'pos': pos, 'gt': s['GT'], 'phased': s.phased,
                               'PS': s.get('PS'), 'PHS': s.get('PHS')})
            linked = all(s['phased'] and s['PHS'] == 'READ' and s['PS'] is not None for s in values) and values[0]['PS'] == values[1]['PS']
            passed = linked if c['control'] else not linked
            results.append({**c, 'sites': values, 'same_read_phase_set': linked, 'passed': passed})
    write_json(args.out, {'all_passed': all(r['passed'] for r in results), 'checks': results})
    if not all(r['passed'] for r in results):
        raise ValueError('Known-block validation failed; inspect known_blocks.json; do not promote outputs')


def haplotag(args):
    run([sys.executable, args.helper, 'haplotag', '--vcf', args.vcf, '--bam', args.bam,
         '--reference', args.reference, '--sample', 'WGS_2', '--threads', args.threads, '--outdir', 'tagged_selected'])
    out = Path('haplotag')
    out.mkdir()
    final = out / 'WGS_2.read_haplotag.bam'
    run(['samtools', 'merge', '-@', args.threads - 1, '-c', '-p', '-o', final,
         'tagged_selected/WGS_2.read_haplotag.bam', args.excluded])
    run(['samtools', 'index', '-@', args.threads - 1, final])
    run(['samtools', 'quickcheck', '-v', final])
    observed = indexed_counts(final)
    expected = json.loads(args.evidence_metrics.read_text())
    if observed != expected['original_counts']:
        raise ValueError('Final BAM alignment counts differ from original BAM')
    tag_metrics = json.loads(Path('tagged_selected/WGS_2.read_haplotag.json').read_text())
    for suffix in ('.vcf.gz', '.vcf.gz.csi'):
        name = 'WGS_2.read_haplotag_sites' + suffix
        shutil.copyfile(Path('tagged_selected') / name, out / name)
    tag_metrics.update({'output_bam': str(final.resolve()), 'policy': POLICY,
                        'haplotag_diploid_sites_vcf': str((out / 'WGS_2.read_haplotag_sites.vcf.gz').resolve()),
                        'input_bam_is_disposable_evidence_view': True,
                        'full_bam_per_contig_alignment_counts_preserved': True,
                        'alignment_counts': observed,
                        'excluded_alignments_retained_without_haplotags': expected['excluded_alignments']})
    write_json(out / 'WGS_2.read_haplotag.json', tag_metrics)
    shutil.copyfile('tagged_selected/WGS_2.read_haplotag.log', out / 'WGS_2.read_haplotag.log')
    # Only this task's disposable proper-pair tagging products; final full BAM exists.
    shutil.rmtree('tagged_selected')


def report(args):
    evidence_metrics = json.loads(args.evidence_metrics.read_text())
    summary = json.loads((args.phase / 'WGS_2.phase_summary.json').read_text())
    known = json.loads((args.phase / 'known_blocks.json').read_text())
    comparison = json.loads((args.phase / 'repair_report.json').read_text())
    counts = summary['products']['phased']['status_counts']
    lines = ['WGS_2 physical-phase repair completed.', POLICY,
             f'Known extreme/control checks passed: {known["all_passed"]}.',
             f'Physical-phase input: {evidence_metrics["selected_alignments"]:,} alignments; '
             f'{evidence_metrics["excluded_alignments"]:,} excluded alignments retained untagged in full BAM.',
             f'Composite status counts: {json.dumps(counts, sort_keys=True)}',
             f'Read-phased heterozygotes before/after: {comparison["before"]["phased_heterozygotes"]:,} / '
             f'{comparison["after"]["phased_heterozygotes"]:,}.',
             f'Physical blocks >1Mb before/after: {comparison["before"]["blocks_over_1Mb"]} / '
             f'{comparison["after"]["blocks_over_1Mb"]}.',
             'Original alignment, variant calls and population phase were reused; original outputs were not overwritten.',
             'Use this repair directory\'s phase VCFs and full haplotag BAM together; earlier read-phase/haplotag products are superseded.',
             'Read-phase completeness may decrease because discordant and other excluded reads no longer supply links.',
             'All-input genotype/record checks and known-block checks are not a truth-based accuracy benchmark.']
    Path('repair_report.txt').write_text('\n'.join(lines) + '\n')
    with zipfile.ZipFile('WGS2_phase_repair_results.zip', 'w', zipfile.ZIP_DEFLATED) as z:
        z.write('repair_report.txt', 'repair_report.txt')
        z.write(args.evidence_metrics, 'evidence.json')
        z.write(args.manifest, 'inputs.json')
        for name in ('WGS_2.phase_summary.json', 'known_blocks.json', 'repair_report.json', 'repair_report.txt'):
            if (args.phase / name).is_file():
                z.write(args.phase / name, 'phase/' + name)
        for name in ('WGS_2.read_haplotag.json', 'WGS_2.read_haplotag.log'):
            z.write(args.haplotag / name, name)
    print('\n'.join(lines))


def fingerprint(paths):
    result = []
    for path in paths:
        path = require(path)
        s = path.stat()
        row = {'path': str(path), 'realpath': str(path.resolve()), 'size': s.st_size, 'mtime_ns': s.st_mtime_ns}
        if s.st_size < 2_000_000:
            row['sha256'] = digest(path)
        result.append(row)
    return result


def preflight(run_dir):
    data = json.loads((run_dir / 'inputs.json').read_text())
    if fingerprint([x['path'] for x in data['files']]) != data['files']:
        raise ValueError('A recorded input changed; do not resume against changed inputs')
    import pysam
    root = Path(data['root'])
    with pysam.AlignmentFile(str(root / 'WGS_2.bam'), 'rb') as bam, pysam.FastaFile(str(root / 'reference/reference.fa')) as ref:
        if not bam.has_index() or any(bam.get_reference_length(c) != ref.get_reference_length(c) for c in CHROMS):
            raise ValueError('BAM/reference contigs or index inconsistent')
    print('Repair input preflight passed.', flush=True)


def cleanup(run_dir):
    bundle = run_dir / 'results/WGS2_phase_repair_results.zip'
    with zipfile.ZipFile(require(bundle)) as z:
        d = json.loads(z.read('evidence.json'))
    owned = Path(d['owned_evidence_directory']).resolve()
    if not owned.is_relative_to((run_dir / 'work').resolve()):
        raise ValueError('Refusing cleanup outside this repair work directory')
    require(run_dir / 'results/haplotag/WGS_2.read_haplotag.bam')
    for name in ('evidence.bam', 'evidence.bam.bai', 'excluded.bam', 'excluded.bam.bai'):
        (owned / name).unlink(missing_ok=True)
    write_json(run_dir / 'completed.json', {'results': str(bundle), 'validated': True,
               'owned_large_evidence_intermediates_removed': True})
    print('Repair complete. Return: ' + str(bundle), flush=True)


def submit(args):
    root = args.root.resolve()
    parent = root / 'repairs'
    parent.mkdir(exist_ok=True)
    helper = require(root / 'launches/all_s4tuc3sq/scripts/wgs_phasing/phase_variants.py')
    if digest(helper) != HELPER_SHA256:
        raise ValueError('Successful-run phase helper differs from tested source; no jobs submitted. Return its SHA256 for review.')
    here = Path(__file__).resolve().parent
    worker = require(here / 'repair_phase_worker.py')
    targets = require(here / 'diagnosed_blocks.json')
    workflow = require(here.parents[1] / 'workflows/wgs2_repair_phase_links.nf')
    jars = sorted((root / 'nextflow_home/framework').glob('*/nextflow-*-one.jar'))
    if args.nextflow_jar:
        jar = require(args.nextflow_jar)
    elif len(jars) == 1:
        jar = jars[0]
    else:
        raise ValueError('Specify --nextflow-jar: expected exactly one previously used cached engine')
    m = re.fullmatch(r'nextflow-(.+)-(one|all)\.jar', jar.name)
    if not m or not zipfile.is_zipfile(jar):
        raise ValueError('Existing Nextflow JAR is invalid')
    resolved = resolve_inputs(root)
    files = [root / n for n in ('WGS_2.bam', 'WGS_2.bam.bai', 'reference/reference.fa', 'reference/reference.fa.fai')]
    files += [Path(resolved['par_bed']), Path(resolved['master'])]
    for values in resolved['chromosomes'].values():
        files += [Path(p) for p in values.values()]
    # Population inputs are streamed, never queried by region; their indices
    # are optional. Final gathered products still receive fresh CSI indices.
    recorded = fingerprint(files)  # Fail before creating a run if any required product is absent.
    run_dir = Path(tempfile.mkdtemp(prefix='proper_pairs_' + datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%SZ_'), dir=parent))
    for path, name in ((Path(__file__), 'repair_phase_links.py'), (worker, worker.name),
                       (targets, targets.name), (helper, 'phase_variants.py'), (workflow, 'workflow.nf')):
        shutil.copyfile(path, run_dir / name)
    staged = [run_dir / n for n in ('repair_phase_links.py', worker.name, targets.name, 'phase_variants.py', 'workflow.nf')]
    write_json(run_dir / 'inputs.json', {'root': str(root), 'policy': POLICY, 'resolved': resolved,
                                       'files': recorded + fingerprint(staged)})
    for n in ('tmp', 'nextflow_home', 'work'):
        (run_dir / n).mkdir()
    cached = run_dir / 'nextflow_home/framework' / m.group(1) / jar.name
    cached.parent.mkdir(parents=True)
    cached.symlink_to(jar.resolve())
    write_json(run_dir / 'params.json', {'root': str(root), 'run': str(run_dir), 'manifest': str(run_dir / 'inputs.json'),
                                       'par_bed': resolved['par_bed']})
    config = '''cleanup = false
conda.enabled = false
process {
    executor = 'slurm'
    queue = %s
    time = '7d'
    shell = ['/bin/bash', '-euo', 'pipefail']
    errorStrategy = 'terminate'
    beforeScript = ''' + "'''" + '''
        module purge
        module load miniforge/3 phasing/1.0
        export PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
        mkdir -p "$PWD/tmp/cache"
        export TMPDIR="$PWD/tmp" TMP="$PWD/tmp" TEMP="$PWD/tmp" XDG_CACHE_HOME="$PWD/tmp/cache"
    ''' + "'''" + '''
}
'''
    # Queue constrained to a plain SLURM identifier before interpolation.
    (run_dir / 'repair.config').write_text(config % ("'" + args.partition + "'"))
    q = shlex.quote
    nf = ['nextflow', '-C', str(run_dir / 'repair.config'), '-log', str(run_dir / 'nextflow.log'),
          'run', str(run_dir / 'workflow.nf'), '-params-file', str(run_dir / 'params.json'),
          '-work-dir', str(run_dir / 'work'), '-resume', '-with-trace', str(run_dir / 'trace.tsv')]
    driver = run_dir / 'repair_phase_links.py'
    lines = ['#!/bin/bash', '#SBATCH --job-name=WGS2_phase_repair', '#SBATCH --partition=' + args.partition,
             '#SBATCH --time=7-00:00:00', '#SBATCH --cpus-per-task=2', '#SBATCH --mem=6G',
             '#SBATCH --chdir=' + q(str(run_dir)), '#SBATCH --output=' + q(str(run_dir / 'controller_%j.out')),
             '#SBATCH --error=' + q(str(run_dir / 'controller_%j.err')), 'set -euo pipefail',
             'exec 9>' + q(str(run_dir / 'controller.lock')), 'flock -n 9 || { echo "Repair already running"; exit 1; }',
             'if [ -f ' + q(str(run_dir / 'completed.json')) + ' ]; then echo "Repair already completed"; exit 0; fi',
             'module purge', 'module load miniforge/3 phasing/1.0 nextflow/latest',
             'export PYTHONDONTWRITEBYTECODE=1',
             'export TMPDIR=' + q(str(run_dir / 'tmp')),
             'export TMP="$TMPDIR" TEMP="$TMPDIR" XDG_CACHE_HOME="$TMPDIR/cache" NXF_TEMP="$TMPDIR"',
             'mkdir -p "$TMPDIR/cache"',
             'export NXF_HOME=' + q(str(run_dir / 'nextflow_home')),
             'export NXF_BIN=' + q(str(cached)), 'export NXF_VER=' + q(m.group(1)), 'export NXF_OFFLINE=true',
             'export NXF_OPTS=' + q('-Xms256m -Xmx3g -Djava.io.tmpdir=' + str(run_dir / 'tmp')),
             shlex.join(['python', str(driver), 'preflight', '--run', str(run_dir)]),
             shlex.join(nf), shlex.join(['python', str(driver), 'cleanup', '--run', str(run_dir)]),
             'rm -rf -- ' + q(str(run_dir / 'tmp')), '']
    batch = run_dir / 'run.sbatch'
    batch.write_text('\n'.join(lines))
    run(['bash', '-n', batch])
    answer = subprocess.run(['sbatch', '--parsable', str(batch)], text=True, capture_output=True, check=True)
    (run_dir / 'job_id.txt').write_text(answer.stdout)
    print('Submitted controller: ' + answer.stdout.strip())
    print('Run/results: ' + str(run_dir))
    print('Return when completed: ' + str(run_dir / 'results/WGS2_phase_repair_results.zip'))
    print('Resume if interrupted: sbatch ' + q(str(batch)))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    # Preserve the established simple front end: repair_phase_links.py --submit.
    if '--submit' in sys.argv:
        p.add_argument('--submit', action='store_true', required=True)
        p.add_argument('--root', type=Path, default=ROOT)
        p.add_argument('--partition', default='foreground_b')
        p.add_argument('--nextflow-jar', type=Path)
        a = p.parse_args()
        if not re.fullmatch(r'[A-Za-z0-9_.-]+', a.partition):
            p.error('Partition must be a plain identifier')
        submit(a)
        return
    sp = p.add_subparsers(dest='command', required=True)
    a = sp.add_parser('evidence'); a.add_argument('--bam', type=Path, required=True); a.add_argument('--threads', type=int, default=4)
    a = sp.add_parser('verify')
    for k in ('vcf', 'targets', 'out'): a.add_argument('--' + k, type=Path, required=True)
    a = sp.add_parser('haplotag')
    for k in ('vcf', 'bam', 'excluded', 'reference', 'helper', 'evidence-metrics'): a.add_argument('--' + k, type=Path, required=True)
    a.add_argument('--threads', type=int, default=4)
    a = sp.add_parser('report')
    for k in ('phase', 'haplotag', 'evidence-metrics', 'manifest'): a.add_argument('--' + k, type=Path, required=True)
    for k in ('preflight', 'cleanup'):
        sp.add_parser(k).add_argument('--run', type=Path, required=True)
    a = p.parse_args()
    if getattr(a, 'threads', 1) < 1: p.error('--threads must be positive')
    if a.command in ('preflight', 'cleanup'):
        globals()[a.command](a.run.resolve())
    else:
        globals()[a.command](a)


if __name__ == '__main__':
    try:
        main()
    except (ValueError, OSError, KeyError, subprocess.CalledProcessError) as e:
        print(f'Repair stopped: {e}', file=sys.stderr, flush=True)
        raise SystemExit(1)
