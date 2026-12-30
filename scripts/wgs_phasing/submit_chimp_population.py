#!/usr/bin/env python3
"""Add native chimpanzee population phase to existing cohort calls and read phase."""
from __future__ import annotations
import argparse
import datetime
import json
import os
from pathlib import Path
import re
import shlex
import shutil
import subprocess
import sys
import tempfile
import zipfile

REPO = Path(__file__).resolve().parents[2]
DEFAULT_COHORT = Path('/mnt/beegfs/home/b/WGS_Cohort')
RUNTIME_FILES = (
    'chimp_population.nf', 'nextflow.config.chimp_population',
    'scripts/wgs_phasing/submit_chimp_population.py',
    'scripts/wgs_phasing/prepare_chimp_panel.py',
    'scripts/wgs_phasing/chimp_population_sources.json',
    'scripts/wgs_phasing/chimp_population_phase.py',
    'scripts/wgs_phasing/cohort_phase_variants.py',
    'scripts/wgs_phasing/cohort_call_variants.py',
)
RUNTIME_DIRS = ('scripts/wgs_phasing/resources',)

def identifier(value, label):
    if not isinstance(value, str) or not re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_.-]*', value):
        raise ValueError(f'{label} must contain only letters, digits, dots, underscores and hyphens')
    return value


def exclude_retired(value):
    value = str(value)
    if (re.search(r'(^|[/_.-])WGS_2(?=$|[/_.-])', value)
            or 'WGS2_PhasePilot' in value):
        raise ValueError('Retired independent pilot data must not be used by this cohort workflow: ' + value)


def absolute_path(value, label, *, shared=False):
    path = Path(value).expanduser()
    if not path.is_absolute():
        raise ValueError(f'{label} must be an absolute path: {path}')
    if any(c in str(path) for c in ('\n', '\r', '\t')):
        raise ValueError(f'{label} contains a control character: {path}')
    exclude_retired(path)
    if shared and (not str(path).startswith('/mnt/beegfs/') or path == Path('/mnt/beegfs')):
        raise ValueError(f'{label} must be beneath shared /mnt/beegfs/: {path}')
    return path


def required_file(value, label, *, shared=False):
    path = absolute_path(value, label, shared=shared)
    if not path.is_file() or path.stat().st_size == 0:
        raise ValueError(f'{label}: missing or empty file: {path}')
    return path


def parse_time(value):
    match = re.fullmatch(r'(?:(\d+)-)?(\d+):(\d{2}):(\d{2})', value)
    if not match:
        raise ValueError('--time must use D-HH:MM:SS or HH:MM:SS')
    day, hour, minute, second = [int(x or 0) for x in match.groups()]
    if minute >= 60 or second >= 60:
        raise ValueError('Invalid minutes/seconds in --time')
    total = day * 86400 + hour * 3600 + minute * 60 + second
    if total < 1:
        raise ValueError('--time must be positive')
    return f'{total}s'


def nextflow_runtime(explicit):
    """Locate an existing engine; never bootstrap software on a compute node."""
    if explicit:
        jar = required_file(explicit, 'Nextflow runtime JAR')
        match = re.fullmatch(r'nextflow-(.+)-(?:one|all)\.jar', jar.name)
        if not match:
            raise ValueError('Use the installed nextflow-VERSION-one.jar or -all.jar filename')
        version = match.group(1)
    else:
        launcher = Path(shutil.which('nextflow') or '/nvme/software/packages/nextflow/nextflow')
        required_file(launcher, 'installed Nextflow launcher')
        match = re.search(r"^NXF_VER=\$\{NXF_VER:-['\"]?([^'\"}\s]+)", launcher.read_text(), re.M)
        version = os.environ.get('NXF_VER') or (match.group(1) if match else None)
        if not version:
            raise ValueError('Cannot determine installed Nextflow version; supply --nextflow-jar')
        homes = [Path(os.environ.get('NXF_HOME', str(Path.home() / '.nextflow'))),
                 Path('/nvme/software/packages/nextflow')]
        dist = [Path(os.environ['NXF_DIST'])] if os.environ.get('NXF_DIST') else []
        dist += [home / 'framework' for home in homes]
        names = [f'nextflow-{version}-{kind}.jar' for kind in ('one', 'all')]
        candidates = [directory / version / name for directory in dist for name in names]
        if os.environ.get('NXF_BIN'):
            candidates.insert(0, Path(os.environ['NXF_BIN']))
        jar = next((path for path in candidates if path.is_file() and path.stat().st_size), None)
        if jar is None:
            raise ValueError('Existing Nextflow runtime JAR not found; supply --nextflow-jar. '
                             'This launcher does not download software.')
    if not zipfile.is_zipfile(jar):
        raise ValueError(f'Nextflow runtime is not a readable JAR: {jar}')
    return jar, version


def parser():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--samples', nargs='+', default=['C8861'])
    p.add_argument('--sex', choices=('male', 'female'),
                   help='Selected samples share this sex; C8861 defaults to male')
    p.add_argument('--population', choices=('western_chimpanzee', 'central_chimpanzee',
                   'eastern_chimpanzee', 'nigerian_chimpanzee'),
                   help='C8861 defaults to documented western origin; other donors require an explicit choice')
    p.add_argument('--cohort-root', type=Path, default=DEFAULT_COHORT)
    p.add_argument('--output-root', type=Path,
                   help='Separate output root; default COHORT_ROOT/chimp_population/POPULATION')
    p.add_argument('--dependency', help='Existing SLURM controller; submit with afterok dependency')
    p.add_argument('--nextflow-jar', type=Path)
    p.add_argument('--beagle-jar', type=Path, help='Override the bundled official Beagle 5.5 JAR')
    p.add_argument('--partition', default='foreground_b')
    p.add_argument('--time', default='7-00:00:00')
    p.add_argument('--cpus', type=int, default=4)
    p.add_argument('--mem-gb', type=int, default=24)
    p.add_argument('--java-memory-gb', type=int, default=16)
    p.add_argument('--max-concurrent', type=int, default=4)
    p.add_argument('--submit', action='store_true')
    # Controller-only commands use the same staged script and module Python.
    p.add_argument('--validate-plan', type=Path, help=argparse.SUPPRESS)
    p.add_argument('--ready-plan', type=Path, help=argparse.SUPPRESS)
    p.add_argument('--report-plan', type=Path, help=argparse.SUPPRESS)
    p.add_argument('--summaries', nargs='*', type=Path, help=argparse.SUPPRESS)
    p.add_argument('--report-dir', type=Path, help=argparse.SUPPRESS)
    return p


def check_vcf(path, sample):
    import pysam
    required_file(path, 'existing variant product', shared=True)
    candidates = [Path(str(path) + ext) for ext in ('.csi', '.tbi')]
    index = next((p for p in candidates if p.is_file() and p.stat().st_size), None)
    if index is None:
        raise ValueError('Missing VCF index: ' + str(path))
    with pysam.VariantFile(str(path)) as handle:
        if list(handle.header.samples) != [sample]:
            raise ValueError(f'Expected only sample {sample} in {path}')
    return str(index)


def ready_plan(plan):
    """Read headers and existing metadata only; never rescan BAM/FASTQ or variants."""
    reference = Path(plan['reference_directory'])
    for name in ('reference.fa', 'reference.fa.fai', 'reference_manifest.json'):
        required_file(reference / name, 'native chimp reference', shared=True)
    info = json.loads((reference / 'reference_manifest.json').read_text())
    if info.get('species') != 'chimp':
        raise ValueError('This add-on requires the prepared chimp reference')
    autosomes = info.get('autosomes', [])
    if len(autosomes) != 23 or len(set(autosomes)) != 23:
        raise ValueError('Prepared chimp reference must declare 23 distinct autosomes')
    if set(info.get('nuclear_contigs', [])) != set(autosomes + [info['x_contig'], info['y_contig']]):
        raise ValueError('Unexpected native chimp nuclear contig declaration')
    result = dict(plan, autosomes=autosomes, x_contig=info['x_contig'], y_contig=info['y_contig'])
    samples = []
    for entry in plan['samples']:
        sample = entry['sample']
        base = Path(plan['cohort_directory']) / 'samples' / sample
        calls = base / 'calls'
        phases = base / 'phasing'
        master = calls / f'{sample}.nuclear.normalized.vcf.gz'
        master_index = check_vcf(master, sample)
        chromosomes = []
        for contig in autosomes:
            prefix = f'{sample}.{contig}'
            vcf = calls / 'chromosomes' / f'{prefix}.normalized.vcf.gz'
            gvcf = calls / 'chromosomes' / f'{prefix}.g.vcf.gz'
            reads = phases / 'chromosomes' / f'{prefix}.reads.vcf.gz'
            chromosomes.append(dict(contig=contig, vcf=str(vcf), vcf_index=check_vcf(vcf, sample),
                                    gvcf=str(gvcf), gvcf_index=check_vcf(gvcf, sample),
                                    reads=str(reads), reads_index=check_vcf(reads, sample)))
        # The original workflow phases X but copies haploid Y from the master.
        x = dict(contig=info['x_contig'])
        for product in ('phased', 'population', 'reads'):
            path = phases / 'chromosomes' / f'{sample}.{info["x_contig"]}.{product}.vcf.gz'
            x[product] = str(path)
            x[product + '_index'] = check_vcf(path, sample)
        metrics = phases / 'chromosomes' / f'{sample}.{info["x_contig"]}.phase_metrics.json'
        required_file(metrics, 'existing X phase metrics', shared=True)
        data = json.loads(metrics.read_text())
        if data.get('sample') != sample or data.get('contig') != info['x_contig']:
            raise ValueError('X phase metrics sample or contig mismatch: ' + str(metrics))
        if data.get('sex_for_ploidy') is not None and data['sex_for_ploidy'] != entry['sex']:
            raise ValueError('Requested sex differs from the existing caller/read-phase ploidy: ' + sample)
        x['metrics'] = str(metrics)
        samples.append(dict(entry, chromosomes=chromosomes, x_products=x,
                            master=str(master), master_index=master_index,
                            source_sample_directory=str(base)))
    result['samples'] = samples
    return result


def build_plan(args):
    cohort = absolute_path(args.cohort_root, 'cohort root', shared=True)
    identifier(args.partition, 'partition')
    if args.dependency and not re.fullmatch(r'[1-9][0-9]*', args.dependency):
        raise ValueError('--dependency must be one existing numeric SLURM job ID')
    if len(set(args.samples)) != len(args.samples) or not args.samples:
        raise ValueError('Select each sample exactly once')
    known_c8861_only = args.samples == ['C8861']
    population = args.population or ('western_chimpanzee' if known_c8861_only else None)
    sex = args.sex or ('male' if known_c8861_only else None)
    if population is None or sex is None:
        raise ValueError('Samples other than C8861 require explicit --population and --sex')
    root = absolute_path(args.output_root or cohort / 'chimp_population' / population,
                         'population output root', shared=True)
    canonical_root, canonical_cohort = root.resolve(), cohort.resolve()
    if (canonical_root == canonical_cohort or canonical_root.is_relative_to(canonical_cohort / 'samples')
            or canonical_root.is_relative_to(canonical_cohort / 'references')):
        raise ValueError('Population outputs must use a separate directory from existing cohort samples/references')
    samples = []
    for sample in args.samples:
        identifier(sample, 'sample')
        exclude_retired(sample)
        samples.append(dict(sample=sample, species='chimp', sex=sex))
    for name in ('cpus', 'mem_gb', 'max_concurrent', 'java_memory_gb'):
        if getattr(args, name) < 1:
            raise ValueError('--' + name.replace('_', '-') + ' must be positive')
    if args.java_memory_gb >= args.mem_gb:
        raise ValueError('--java-memory-gb must be lower than --mem-gb to leave memory for native/runtime overhead')
    beagle = required_file(args.beagle_jar or REPO / 'share/beagle/beagle.27Feb25.75f.jar', 'Beagle 5.5 JAR')
    if not zipfile.is_zipfile(beagle):
        raise ValueError('Beagle JAR is not a readable ZIP/JAR: ' + str(beagle))
    for relative in RUNTIME_FILES:
        required_file(REPO / relative, 'population workflow source')
    for relative in RUNTIME_DIRS:
        directory = REPO / relative
        if not directory.is_dir() or not any(directory.iterdir()):
            raise ValueError('Missing packaged population resource directory: ' + str(directory))
    plan = dict(cohort_directory=str(cohort), output_directory=str(root),
                reference_directory=str(cohort / 'references' / 'chimp'), samples=samples,
                queue=args.partition, time_limit=parse_time(args.time), threads=args.cpus,
                memgb=args.mem_gb, max_forks=args.max_concurrent, dependency=args.dependency,
                population=population, beagle_jar=str(beagle), java_memory_gb=args.java_memory_gb)
    return plan if args.dependency else ready_plan(plan)


def render_job(plan, launch, jar, version, slurm_time):
    root = Path(plan['output_directory'])
    q = shlex.quote
    command = ['nextflow', '-C', str(launch / 'nextflow.config.chimp_population'),
               '-log', str(launch / 'nextflow.log'), 'run', str(launch / 'chimp_population.nf'),
               '-params-file', str(launch / 'ready_parameters.json'), '-work-dir', str(root / 'work'),
               '-resume', '-with-trace', str(launch / 'trace.tsv'), '-with-report', str(launch / 'report.html')]
    lines = ['#!/usr/bin/env bash', '#SBATCH --job-name=chimp_population',
             '#SBATCH --partition=' + plan['queue'], '#SBATCH --time=' + slurm_time,
             '#SBATCH --cpus-per-task=2', '#SBATCH --mem=6G', '#SBATCH --chdir=' + str(root),
             f'#SBATCH --output={launch}/controller_%j.out', f'#SBATCH --error={launch}/controller_%j.err',
             'set -euo pipefail', 'module purge', 'module load miniforge/3 phasing/1.0 nextflow/latest',
             'module list 2>&1', f'export NXF_HOME={q(str(root / "nextflow_home"))}',
             f'export NXF_BIN={q(str(jar))}', f'export NXF_VER={q(version)}', 'export NXF_OFFLINE=true',
             f'export NXF_TEMP={q(str(root / "tmp"))}', f'export TMPDIR={q(str(root / "tmp"))}',
             'export TMP="$TMPDIR" TEMP="$TMPDIR"',
             f'export NXF_OPTS={q("-Xms256m -Xmx3g -Djava.io.tmpdir=" + str(root / "tmp"))}',
             f'cd {q(str(root))}',
             shlex.join(['python', str(launch / 'scripts/wgs_phasing/submit_chimp_population.py'),
                         '--validate-plan', str(launch / 'parameters.json'),
                         '--ready-plan', str(launch / 'ready_parameters.json')]),
             'nextflow -version', 'exec ' + shlex.join(command), '']
    if plan.get('dependency'):
        lines.insert(lines.index('set -euo pipefail'), '#SBATCH --dependency=afterok:' + plan['dependency'])
    return '\n'.join(lines)


def submit(plan, args):
    engine, version = nextflow_runtime(args.nextflow_jar)
    root = Path(plan['output_directory'])
    parent = root / 'launches'
    parent.mkdir(parents=True, exist_ok=True)
    launch = Path(tempfile.mkdtemp(prefix='population_', dir=parent))
    for relative in RUNTIME_FILES:
        destination = launch / relative
        destination.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(REPO / relative, destination)
    for relative in RUNTIME_DIRS:
        shutil.copytree(REPO / relative, launch / relative)
    # Bundle release/license files alongside the selected Java executable. This
    # is source-package staging, not a compute-node installation or download.
    bundled = REPO / 'share' / 'beagle'
    destination = launch / 'share' / 'beagle'
    destination.mkdir(parents=True, exist_ok=True)
    if bundled.is_dir():
        for path in bundled.iterdir():
            if path.is_file() and path.suffix != '.jar':
                shutil.copy2(path, destination / path.name)
    staged_beagle = destination / Path(plan['beagle_jar']).name
    shutil.copy2(plan['beagle_jar'], staged_beagle)
    plan = dict(plan, beagle_jar=str(staged_beagle))
    (launch / 'parameters.json').write_text(json.dumps(plan, indent=2) + '\n')
    for name in ('work', 'tmp', 'nextflow_home'):
        (root / name).mkdir(exist_ok=True)
    cached = root / 'nextflow_home' / 'framework' / version / engine.name
    cached.parent.mkdir(parents=True, exist_ok=True)
    if not cached.is_file() or cached.stat().st_size != engine.stat().st_size:
        partial = cached.with_suffix('.jar.partial')
        shutil.copyfile(engine, partial)
        partial.replace(cached)
    script = launch / 'run.sbatch'
    script.write_text(render_job(plan, launch, cached, version, args.time))
    subprocess.run(['bash', '-n', str(script)], check=True)
    command = ['sbatch', '--parsable']
    if args.dependency:
        command += ['--dependency=afterok:' + args.dependency]
    result = subprocess.run(command + [str(script)], check=True, capture_output=True, text=True)
    job = result.stdout.strip().split(';')[0]
    if not re.fullmatch(r'\d+', job):
        raise ValueError('Unexpected sbatch output: ' + result.stdout.strip())
    print('Submitted controller: ' + job)
    print('Launch/logs: ' + str(launch))
    print('Resume if interrupted: sbatch ' + str(script))
    print('Return when completed: ' + str(root / 'Chimp_population_results.zip'))
    return launch


def report(plan_path, summaries, directory):
    plan = json.loads(plan_path.read_text())
    directory.mkdir(parents=True, exist_ok=True)
    records = [json.loads(path.read_text()) for path in summaries]
    if {row.get('sample') for row in records} != {row['sample'] for row in plan['samples']}:
        raise ValueError('Population report requires one phase summary for every selected sample')
    result = dict(created_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),
                  cohort_directory=plan['cohort_directory'], output_directory=plan['output_directory'],
                  samples=records, reused=[dict(sample=sample['sample'],
                    calls=str(Path(sample['source_sample_directory']) / 'calls'),
                    physical_phase=str(Path(sample['source_sample_directory']) / 'phasing'),
                    mapping=str(Path(sample['source_sample_directory']) / 'mapping')) for sample in plan['samples']],
                  scope='Autosomal statistical population phase added; original variants, independent read phase, X/Y handling and physical haplotags preserved.')
    output = directory / 'Chimp_population_summary.json'
    output.write_text(json.dumps(result, indent=2) + '\n')
    text = ['# Native chimpanzee population phasing', '', result['scope'], '',
            'Population haplotype labels do not establish parental origin; phase completeness is not an accuracy measurement.', '',
            '| Sample | Complete records | Population assignments | Read-only assignments in composite |',
            '|---|---:|---:|---:|']
    for row in records:
        product = row['products']['phased']
        counts = product['status_counts']
        text.append(f'| {row["sample"]} | {product["records"]} | {counts.get("POPULATION", 0)} | {counts.get("READ", 0)} |')
    text += ['', 'New outputs: `' + plan['output_directory'] + '/samples/<sample>/phasing/`.',
             'Unchanged original calls and physical haplotag BAMs: `' + plan['cohort_directory'] + '/samples/<sample>/`.',
             'Panel provenance and map policy: `resources/chromosomes/<contig>/panel.json` under the new output root.', '']
    (directory / 'Chimp_population_summary.md').write_text('\n'.join(text))
    with zipfile.ZipFile(directory / 'Chimp_population_results.zip', 'w', compression=zipfile.ZIP_DEFLATED) as archive:
        for path in sorted(directory.glob('Chimp_population_summary.*')):
            archive.write(path, path.name)
        for path in summaries:
            archive.write(path, 'samples/' + path.name)


def main(argv=None):
    args = parser().parse_args(argv)
    try:
        if args.validate_plan:
            if not args.ready_plan:
                raise ValueError('--ready-plan is required with --validate-plan')
            ready = ready_plan(json.loads(args.validate_plan.read_text()))
            ready['plan_file'] = str(args.ready_plan.resolve())
            payload = json.dumps(ready, indent=2) + '\n'
            # Keep an unchanged task input's mtime stable across controller
            # resumes, so the small final report also remains cacheable.
            if not args.ready_plan.is_file() or args.ready_plan.read_text() != payload:
                partial = args.ready_plan.with_name(args.ready_plan.name + '.partial')
                partial.write_text(payload)
                partial.replace(args.ready_plan)
            print('Existing native calls and independent read phase are ready.')
            return 0
        if args.report_plan:
            if not args.report_dir or not args.summaries:
                raise ValueError('Report requires summaries and output directory')
            report(args.report_plan, args.summaries, args.report_dir)
            return 0
        plan = build_plan(args)
        print('Samples: ' + ', '.join(row['sample'] for row in plan['samples']))
        print('Population reference: ' + plan['population'])
        print('Reuse native calls and independent read phase; add autosomal native-panel statistical phase.')
        print('Output: ' + plan['output_directory'])
        if args.dependency:
            print('After successful controller ' + args.dependency + '; input readiness checked at job start.')
        if args.submit:
            submit(plan, args)
        else:
            print('Plan checked; add --submit to run.')
    except (ValueError, OSError, KeyError, TypeError, subprocess.CalledProcessError) as error:
        print('Chimp population launch stopped: ' + str(error), file=sys.stderr)
        return 1
    return 0


if __name__ == '__main__':
    raise SystemExit(main())


