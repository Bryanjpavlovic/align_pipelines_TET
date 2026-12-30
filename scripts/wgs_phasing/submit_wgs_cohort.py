#!/usr/bin/env python3
"""Submit native-reference WGS mapping, calling and phasing for selected donors."""
from __future__ import annotations

import argparse
import importlib.util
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
DEFAULT_OUTPUT = Path('/mnt/beegfs/home/b/WGS_Cohort')
RUNTIME_FILES = (
    'wgs_cohort.nf', 'nextflow.config.wgs_cohort',
    'workflows/cohort_mapping.nf', 'workflows/align_dna.nf',
    'scripts/wgs_phasing/cohort_reference.py',
    'scripts/wgs_phasing/cohort_reference_config.json',
    'scripts/wgs_phasing/cohort_call_variants.py',
    'scripts/wgs_phasing/cohort_phase_variants.py',
    'scripts/wgs_phasing/cohort_qc.py',
    'scripts/wgs_phasing/cohort_prepare_resources.py',
    'scripts/wgs_phasing/cohort_report.py',
)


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
    p.add_argument('--inputs', type=Path, default=Path(__file__).with_name('wgs_pair_inputs.json'))
    p.add_argument('--samples', nargs='+', default=['H20961', 'C8861'])
    p.add_argument('--stage', choices=('reference', 'mapping', 'all', 'analysis'), default='all')
    p.add_argument('--output-root', type=Path, default=DEFAULT_OUTPUT)
    p.add_argument('--human-graph', type=Path)
    p.add_argument('--chimp-graph', type=Path)
    p.add_argument('--panel', type=Path, help='Optional released native CHM13 panel BCF')
    p.add_argument('--splitter', type=Path, default=Path('/nvme/software/packages/align_pipelines/bjp/bin/split_read_files'))
    p.add_argument('--nextflow-jar', type=Path)
    p.add_argument('--deepvariant-root', type=Path, default=Path('/nvme/software/packages/deepvariant/1.10.0'))
    p.add_argument('--partition', default='foreground_b')
    p.add_argument('--time', default='7-00:00:00')
    p.add_argument('--cpus', type=int, default=16, help='Total CPUs per mapping task')
    p.add_argument('--mem-gb', type=int, default=48, help='GB per mapping task')
    p.add_argument('--chunks', type=int, default=8, help='Read-pair chunks per input lane')
    p.add_argument('--max-concurrent', type=int, default=4, help='Per-process concurrency; initially limits shared-storage pressure')
    p.add_argument('--call-cpus', type=int, default=8)
    p.add_argument('--call-mem-gb', type=int, default=48)
    p.add_argument('--phase-cpus', type=int, default=4)
    p.add_argument('--phase-mem-gb', type=int, default=24)
    p.add_argument('--submit', action='store_true')
    return p


def build_plan(args):
    root = absolute_path(args.output_root, 'output root', shared=True)
    identifier(args.partition, 'partition')
    time_limit = parse_time(args.time)
    for name, minimum in (('cpus', 5), ('mem_gb', 1), ('chunks', 1), ('max_concurrent', 1),
                          ('call_cpus', 1), ('call_mem_gb', 1), ('phase_cpus', 1), ('phase_mem_gb', 1)):
        if getattr(args, name) < minimum:
            raise ValueError(f'--{name.replace("_", "-")} must be >= {minimum}')
    if len(set(args.samples)) != len(args.samples):
        raise ValueError('Each selected sample must be listed once')
    source = required_file(args.inputs, 'sample inputs')
    raw = json.loads(source.read_text())
    entries = raw.get('samples', [])
    roster = {}
    for entry in entries:
        name = entry.get('sample_id') or entry.get('sample')
        if name in roster:
            raise ValueError(f'Duplicate sample in input metadata: {name}')
        roster[name] = entry
    selected, references, used_reads, used_rg = [], {}, set(), set()
    for sample in args.samples:
        identifier(sample, 'sample ID')
        exclude_retired(sample)
        if sample not in roster:
            raise ValueError(f'Selected sample is absent from {source}: {sample}')
        entry = roster[sample]
        species = entry.get('species')
        if species not in ('human', 'chimp'):
            raise ValueError(f'{sample}: a qualified reference/calling configuration is not supplied for {species!r}')
        sex = entry.get('sex')
        if sex not in ('male', 'female'):
            raise ValueError(f'{sample}: explicit sex male/female is required for the selected ploidy model')
        if args.stage != 'reference' and entry.get('umi_mode') != 'none':
            raise ValueError(f'{sample}: this workflow requires explicit umi_mode="none"; '
                             'unknown molecular-barcode layouts cannot be inferred from adapter wells')
        meta = dict(sample=sample, species=species, sex=sex, ref_id=species, lanes=[],
                    umi_mode=entry.get('umi_mode') or 'not_applicable')
        seen_lanes = set()
        for lane in entry.get('lanes', []):
            lane_id = identifier(lane['id'], f'{sample} lane ID')
            if lane_id in seen_lanes:
                raise ValueError(f'{sample}: duplicate lane ID {lane_id}')
            seen_lanes.add(lane_id)
            library = identifier(lane.get('library_id') or entry.get('library_id'), f'{sample}:{lane_id} physical library')
            rg_id = identifier(lane.get('rg_id') or sample + '.' + lane_id, 'read group ID')
            if rg_id in used_rg:
                raise ValueError(f'Duplicate read group ID: {rg_id}')
            used_rg.add(rg_id)
            row = dict(id=lane_id, library_id=library, rg_id=rg_id,
                       rg_pu=identifier(lane.get('rg_pu') or lane_id, 'platform unit'))
            for end in ('r1', 'r2'):
                path = absolute_path(lane[end], f'{sample}:{lane_id}:{end}', shared=True)
                if args.stage in ('mapping', 'all'):
                    required_file(path, f'{sample}:{lane_id}:{end}', shared=True)
                    canonical = path.resolve()
                    if canonical in used_reads:
                        raise ValueError(f'The same FASTQ is assigned more than once: {path}')
                    used_reads.add(canonical)
                row[end] = str(path)
            meta['lanes'].append(row)
        if not meta['lanes']:
            raise ValueError(f'{sample}: no input lanes supplied')
        if args.stage == 'analysis':
            bam = root / 'samples' / sample / 'mapping' / f'{sample}.bam'
            meta['input_bam'] = str(required_file(bam, f'{sample} mapped BAM', shared=True))
            meta['input_bai'] = str(required_file(str(bam) + '.bai', f'{sample} BAM index', shared=True))
        selected.append(meta)
        if species not in references:
            override = getattr(args, species + '_graph')
            configured = raw.get('reference_context', {}).get(species, {}).get('graph_fasta')
            if not override and not configured:
                raise ValueError(f'{species}: graph_fasta is missing from reference_context')
            graph = absolute_path(override or configured, f'{species} graph FASTA', shared=True)
            reference = dict(ref_id=species, species=species, graph_fasta=str(graph))
            if args.stage == 'analysis':
                prepared = root / 'references' / species
                for name in ('reference.fa', 'reference.fa.fai', 'reference_manifest.json'):
                    required_file(prepared / name, f'{species} prepared reference', shared=True)
                reference['prepared_dir'] = str(prepared)
            else:
                required_file(graph, f'{species} graph FASTA', shared=True)
            references[species] = reference
    if args.stage in ('mapping', 'all'):
        splitter = required_file(args.splitter, 'installed read splitter')
        if not os.access(splitter, os.X_OK):
            raise ValueError(f'Read splitter is not executable: {splitter}')
    if args.stage in ('analysis', 'all'):
        helper = REPO / 'scripts/wgs_phasing/cohort_call_variants.py'
        required_file(helper, 'calling helper')
        spec = importlib.util.spec_from_file_location('cohort_native_check', helper)
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
        module.native_installation(str(args.deepvariant_root))
    panel = None
    if args.panel and args.stage in ('analysis', 'all') and any(x['species'] == 'human' for x in selected):
        panel = str(required_file(args.panel, 'CHM13 panel BCF', shared=True))
        required_file(panel + '.csi', 'CHM13 panel index', shared=True)
    for name in RUNTIME_FILES:
        required_file(REPO / name, 'workflow source')
    plan = dict(stage=args.stage, output_directory=str(root), samples=selected,
                references=list(references.values()), splitter=str(args.splitter),
                threads=args.cpus, memgb=args.mem_gb, num_chunks=args.chunks,
                max_forks=args.max_concurrent, queue=args.partition, time_limit=time_limit,
                call_threads=args.call_cpus, call_memgb=args.call_mem_gb,
                phase_threads=args.phase_cpus, phase_memgb=args.phase_mem_gb,
                analysis_module='phasing/1.0', deepvariant_root=str(args.deepvariant_root),
                panel_bcf=panel)
    return plan


def render_job(plan, launch, runtime_jar, runtime_version, slurm_time):
    root = Path(plan['output_directory'])
    q = shlex.quote
    nf = ['nextflow', '-C', str(launch / 'nextflow.config.wgs_cohort'),
          '-log', str(launch / 'nextflow.log'), 'run', str(launch / 'wgs_cohort.nf'),
          '-params-file', str(launch / 'parameters.json'), '-work-dir', str(root / 'work'),
          '-resume', '-with-trace', str(launch / 'trace.tsv'),
          '-with-report', str(launch / 'report.html')]
    return '\n'.join([
        '#!/usr/bin/env bash', f'#SBATCH --job-name=WGS_cohort_{plan["stage"]}',
        f'#SBATCH --partition={plan["queue"]}', f'#SBATCH --time={slurm_time}',
        '#SBATCH --cpus-per-task=2', '#SBATCH --mem=6G',
        f'#SBATCH --chdir={root}', f'#SBATCH --output={launch}/controller_%j.out',
        f'#SBATCH --error={launch}/controller_%j.err',
        'set -euo pipefail', 'module purge', 'module load miniforge/3 nextflow/latest',
        'module list 2>&1',
        f'export NXF_HOME={q(str(root / "nextflow_home"))}',
        f'export NXF_BIN={q(str(runtime_jar))}', f'export NXF_VER={q(runtime_version)}',
        'export NXF_OFFLINE=true', f'export NXF_TEMP={q(str(root / "tmp"))}',
        f'export TMPDIR={q(str(root / "tmp"))}', 'export TMP="$TMPDIR" TEMP="$TMPDIR"',
        f'export NXF_OPTS={q("-Xms256m -Xmx3g -Djava.io.tmpdir=" + str(root / "tmp"))}',
        f'cd {q(str(root))}', 'nextflow -version', 'exec ' + shlex.join(nf), ''
    ])


def submit(plan, args):
    engine, version = nextflow_runtime(args.nextflow_jar)
    root = Path(plan['output_directory'])
    launch_parent = root / 'launches'
    launch_parent.mkdir(parents=True, exist_ok=True)
    launch = Path(tempfile.mkdtemp(prefix='cohort_' + args.stage + '_', dir=launch_parent))
    for relative in RUNTIME_FILES:
        destination = launch / relative
        destination.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(REPO / relative, destination)
    (launch / 'parameters.json').write_text(json.dumps(plan, indent=2) + '\n')
    for name in ('tmp', 'work', 'nextflow_home'):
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
    result = subprocess.run(['sbatch', '--parsable', str(script)], check=True, capture_output=True, text=True)
    job = result.stdout.strip().split(';')[0]
    if not re.fullmatch(r'\d+', job):
        raise ValueError('Unexpected sbatch output: ' + result.stdout.strip())
    print('Submitted controller: ' + job)
    print('Launch/logs: ' + str(launch))
    print('Check: sacct -j ' + job + ' --format=JobID,State,Elapsed,ExitCode')
    print('Log: tail -n 30 ' + str(launch / 'nextflow.log'))
    print('Resume if interrupted: sbatch ' + str(script))
    print('Results: ' + str(root / 'samples'))
    if args.stage in ('all', 'analysis'):
        print('Return when completed: ' + str(root / 'WGS_cohort_results.zip'))
    return launch


def main(argv=None):
    args = parser().parse_args(argv)
    try:
        plan = build_plan(args)
        print('Stage: ' + plan['stage'])
        for sample in plan['samples']:
            libraries = sorted({lane['library_id'] for lane in sample['lanes']})
            print(f'{sample["sample"]}: {sample["species"]}, {sample["sex"]}; '
                  f'{len(sample["lanes"])} lanes; libraries={",".join(libraries)}; UMI={sample["umi_mode"]}')
        print('Output: ' + plan['output_directory'])
        print(f'Partition: {plan["queue"]}; time: {args.time}; per-process concurrency: {plan["max_forks"]}')
        if args.stage in ('mapping', 'all'):
            print(f'Mapping: {plan["num_chunks"]} chunks/lane, {plan["threads"]} CPUs/{plan["memgb"]} GB per task')
        if args.stage in ('analysis', 'all'):
            print(f'Calling: {plan["call_threads"]} CPUs/{plan["call_memgb"]} GB per chromosome stage')
            print('Phasing: human CHM13 panel plus independent proper-pair read phase; chimp read phase')
        print('Completed Nextflow tasks are reused with -resume; retain work and cache directories.')
        if args.submit:
            submit(plan, args)
        else:
            print('Plan checked; add --submit to run.')
    except (ValueError, OSError, KeyError, TypeError, subprocess.CalledProcessError) as error:
        print('Cohort launch stopped: ' + str(error), file=sys.stderr)
        return 1
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
