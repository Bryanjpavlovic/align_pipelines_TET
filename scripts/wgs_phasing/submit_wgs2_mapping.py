#!/usr/bin/env python3
"""Submit WGS_2 mapping, or the complete calling/phasing workflow, without UMIs."""
import argparse
import json
import os
from pathlib import Path
import re
import shlex
import shutil
import subprocess
import tempfile
import zipfile

from call_variants import native_installation


REPO = Path(__file__).resolve().parents[2]
RUNTIME_FILES = (
    'wgs2_map.nf', 'nextflow.config.wgs2_map', 'workflows/align_dna.nf',
    'workflows/wgs2_analysis.nf',
    'scripts/wgs_phasing/call_variants.py',
    'scripts/wgs_phasing/phase_variants.py',
    'scripts/wgs_phasing/prepare_phase_resources.py',
    'scripts/wgs_phasing/wgs2_sample_qc.py',
)


def required_file(value, label):
    path = Path(value)
    if not path.is_absolute() or not path.is_file() or path.stat().st_size == 0:
        raise ValueError(f'{label}: missing, empty, or non-absolute file: {path}')
    return path


def parse_time(value):
    match = re.fullmatch(r'(?:(\d+)-)?(\d+):(\d{2}):(\d{2})', value)
    if not match:
        raise ValueError('--time must use D-HH:MM:SS or HH:MM:SS')
    day, hour, minute, second = [int(x or 0) for x in match.groups()]
    if minute >= 60 or second >= 60:
        raise ValueError('Invalid minutes/seconds in --time')
    total = day*86400 + hour*3600 + minute*60 + second
    if total < 1:
        raise ValueError('--time must be positive')
    return f'{total}s'


def nextflow_runtime(explicit):
    """Locate an existing engine; never bootstrap/download software in a job."""
    if explicit:
        jar = required_file(str(explicit), 'Nextflow runtime JAR')
        match = re.fullmatch(r'nextflow-(.+)-(?:one|all)\.jar', jar.name)
        if not match:
            raise ValueError('Use the original nextflow-VERSION-one.jar runtime filename')
        version = match.group(1)
    else:
        launcher = Path(shutil.which('nextflow') or '/nvme/software/packages/nextflow/nextflow')
        required_file(str(launcher), 'installed Nextflow launcher')
        match = re.search(r"^NXF_VER=\$\{NXF_VER:-['\"]?([^'\"}\s]+)",
                          launcher.read_text(), re.M)
        version = os.environ.get('NXF_VER') or (match.group(1) if match else None)
        if not version:
            raise ValueError('Cannot determine installed Nextflow version; supply --nextflow-jar')
        homes = [Path(os.environ.get('NXF_HOME', str(Path.home()/'.nextflow'))),
                 Path('/nvme/software/packages/nextflow')]
        dist = [Path(os.environ['NXF_DIST'])] if os.environ.get('NXF_DIST') else []
        dist += [home/'framework' for home in homes]
        names = [f'nextflow-{version}-{kind}.jar' for kind in ('one', 'all')]
        candidates = [d/version/name for d in dist for name in names]
        if os.environ.get('NXF_BIN'):
            candidates.insert(0, Path(os.environ['NXF_BIN']))
        jar = next((p for p in candidates if p.is_file() and p.stat().st_size), None)
        if jar is None:
            raise ValueError('Existing Nextflow runtime JAR not found. Supply '
                             '--nextflow-jar /absolute/path/nextflow-VERSION-one.jar. '
                             'No software will be downloaded by this launcher.')
    if not zipfile.is_zipfile(jar):
        raise ValueError(f'Nextflow runtime is not a readable JAR: {jar}')
    return jar, version


def main(default_stage='mapping'):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--config', type=Path, default=REPO/'wgs2_mapping.json')
    parser.add_argument('--output-root', type=Path)
    parser.add_argument('--reference', type=Path, help='Existing complete analysis FASTA; otherwise download in a job')
    parser.add_argument('--splitter', type=Path)
    parser.add_argument('--nextflow-jar', type=Path, help='Existing installed/cached Nextflow engine; no software download')
    parser.add_argument('--stage', choices=('mapping', 'all'), default=default_stage)
    parser.add_argument('--bam', type=Path, help='Resume analysis from an existing duplicate-marked BAM; requires --reference')
    parser.add_argument('--deepvariant-root', type=Path,
                        help='Installed native DeepVariant 1.10.0 root; never installed by this launcher')
    parser.add_argument('--panel', type=Path, help='Existing native CHM13 2504-sample BCF; default downloads the released panel')
    parser.add_argument('--partition')
    parser.add_argument('--threads', type=int)
    parser.add_argument('--mem-gb', type=int)
    parser.add_argument('--chunks', type=int)
    parser.add_argument('--max-concurrent', type=int)
    parser.add_argument('--call-threads', type=int)
    parser.add_argument('--call-mem-gb', type=int)
    parser.add_argument('--phase-threads', type=int)
    parser.add_argument('--phase-mem-gb', type=int)
    parser.add_argument('--analysis-module', help='Installed module providing calling, phasing and QC software')
    parser.add_argument('--time', default='7-00:00:00')
    parser.add_argument('--submit', action='store_true', help='Submit; omission prints the resolved work only')
    args = parser.parse_args()
    config = json.loads(args.config.read_text())
    for key, value in [('output_directory', args.output_root), ('dna_ref', args.reference),
                       ('splitter', args.splitter), ('queue', args.partition),
                       ('threads', args.threads), ('memgb', args.mem_gb),
                       ('num_chunks', args.chunks), ('max_forks', args.max_concurrent),
                       ('input_bam', args.bam),
                       ('deepvariant_root', args.deepvariant_root), ('panel_bcf', args.panel),
                       ('call_threads', args.call_threads), ('call_memgb', args.call_mem_gb),
                       ('phase_threads', args.phase_threads), ('phase_memgb', args.phase_mem_gb),
                       ('analysis_module', args.analysis_module)]:
        if value is not None:
            config[key] = str(value) if isinstance(value, Path) else value
    config['time_limit'] = parse_time(args.time)
    config['analysis_enabled'] = args.stage == 'all'
    supplied_root = Path(config['output_directory'])
    root = supplied_root.resolve()
    if not supplied_root.is_absolute() or not root.is_relative_to('/mnt/beegfs'):
        raise ValueError('Output/work directories must be absolute paths under /mnt/beegfs')
    if any(character.isspace() for character in str(root)):
        raise ValueError('Output root must not contain whitespace (Nextflow Java option parsing)')
    config['output_directory'] = str(root)
    if config.get('umi_mode') != 'none':
        raise ValueError('This entry point implements umi_mode=none only')
    for key, minimum in [('threads', 1 if config.get('input_bam') else 5), ('memgb', 1), ('num_chunks', 1), ('max_forks', 1)]:
        if not isinstance(config.get(key), int) or config[key] < minimum:
            raise ValueError(f'{key} must be an integer >= {minimum}')
    if not re.fullmatch(r'[A-Za-z0-9_.-]+', config['sample_id']):
        raise ValueError('sample_id must contain letters, numbers, underscores, dots or hyphens')
    lanes = config['lanes']
    if not lanes:
        raise ValueError('No lanes selected')
    for field in ('id', 'rg_id', 'rg_pu'):
        vals = [lane[field] for lane in lanes]
        if len(set(vals)) != len(vals):
            raise ValueError(f'Duplicate lane {field}')
    if len({lane['rg_lb'] for lane in lanes}) != 1:
        raise ValueError('This WGS_2 run combines one physical library; all rg_lb values must agree')
    for lane in lanes:
        for key in ('id', 'rg_id', 'rg_pu', 'rg_lb'):
            if not re.fullmatch(r'[A-Za-z0-9_.-]+', lane[key]):
                raise ValueError(f'Invalid {key} in lane {lane["id"]}')
        if not config.get('input_bam'):
            for end in ('r1', 'r2'):
                required_file(lane[end], f'{lane["id"]} {end}')
    read_paths = [Path(lane[end]).resolve() for lane in lanes for end in ('r1', 'r2')]
    if len(set(read_paths)) != len(read_paths):
        raise ValueError('The same FASTQ is listed more than once')
    if config.get('dna_ref'):
        required_file(config['dna_ref'], 'reference')
    if config.get('input_bam'):
        if not config.get('dna_ref'):
            raise ValueError('--bam requires --reference pointing to its exact analysis FASTA')
        required_file(config['input_bam'], 'input duplicate-marked BAM')
        bam_path = Path(config['input_bam'])
        index_candidates = [Path(str(bam_path) + '.bai'), bam_path.with_suffix('.bai')]
        config['input_bai'] = str(next((p for p in index_candidates if p.is_file()), index_candidates[0]))
        required_file(config['input_bai'], 'input BAM index')
    else:
        splitter = required_file(config['splitter'], 'installed split_read_files helper')
        if not os.access(splitter, os.X_OK):
            raise ValueError(f'Not executable: {splitter}')
    if config['analysis_enabled']:
        if config.get('sex') != 'male':
            raise ValueError('This WGS_2 configuration implements the reported male sample only')
        for key in ('call_threads', 'call_memgb', 'phase_threads', 'phase_memgb'):
            if not isinstance(config.get(key), int) or config[key] < 1:
                raise ValueError(f'{key} must be a positive integer')
        native_root, *_ = native_installation(config['deepvariant_root'])
        config['deepvariant_root'] = str(native_root)
        if not re.fullmatch(r'[A-Za-z0-9_./+-]+', config['analysis_module']):
            raise ValueError('Invalid analysis_module name')
        if config.get('panel_bcf'):
            required_file(config['panel_bcf'], 'native CHM13 population panel')
            required_file(config['panel_bcf'] + '.csi', 'population panel CSI')
    for name in RUNTIME_FILES:
        required_file(str(REPO/name), 'workflow source')
    print(f'Sample: {config["sample_id"]}; UMI: none; one physical library', flush=True)
    print(f'Stage: {args.stage}', flush=True)
    if config.get('input_bam'):
        print('Reuse input BAM: '+config['input_bam'], flush=True)
    else:
        print(f'Work: {len(lanes)} lanes, {config["num_chunks"]} mapping chunks per lane', flush=True)
    if not config.get("input_bam"):
        print(f'Mapping: {config["threads"]} total CPUs, {config["memgb"]} GB per task; '
              f'at most {config["max_forks"]} concurrent mapping tasks', flush=True)
    print(f'Partition: {config["queue"]}; time: {args.time}; output: {root}', flush=True)
    print('Reference: '+str(config.get('dna_ref') or config['reference_url']), flush=True)
    if config['analysis_enabled']:
        print(f'Calling: chr1-22/X/Y, {config["call_threads"]} CPUs/{config["call_memgb"]} GB per chromosome; separate chrM calls', flush=True)
        print(f'Phasing: native CHM13 global panel + independent read phase; {config["phase_threads"]} CPUs/{config["phase_memgb"]} GB per chromosome', flush=True)
        print(f'Software: {config["analysis_module"]}; native DeepVariant: {config["deepvariant_root"]}', flush=True)
    print('Reruns use native Nextflow -resume; retain its work and cache directories.', flush=True)
    if not args.submit:
        return

    runtime_jar, runtime_version = nextflow_runtime(args.nextflow_jar)

    # Only small workflow files are staged; source FASTQs remain at their original paths.
    launch_parent = root/'launches'
    launch_parent.mkdir(parents=True, exist_ok=True)
    launch = Path(tempfile.mkdtemp(prefix=args.stage+'_', dir=launch_parent))
    for name in RUNTIME_FILES:
        target = launch/name
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(REPO/name, target)
    config_path = launch/'parameters.json'
    config_path.write_text(json.dumps(config, indent=2)+'\n')
    for name in ('logs', 'tmp', 'nextflow_home', 'work'):
        (root/name).mkdir(exist_ok=True)
    # Stage the existing engine once so the controller does not depend on /home
    # or bootstrap a new software installation on a compute node.
    cached_jar = root/'nextflow_home'/'framework'/runtime_version/runtime_jar.name
    cached_jar.parent.mkdir(parents=True, exist_ok=True)
    if not cached_jar.is_file() or cached_jar.stat().st_size != runtime_jar.stat().st_size:
        temporary_jar = cached_jar.with_suffix('.jar.partial')
        shutil.copyfile(runtime_jar, temporary_jar)
        temporary_jar.replace(cached_jar)
    q = shlex.quote
    nf = ['nextflow', '-C', str(launch/'nextflow.config.wgs2_map'),
          '-log', str(launch/'nextflow.log'), 'run', str(launch/'wgs2_map.nf'),
          '-params-file', str(config_path), '-work-dir', str(root/'work'), '-resume',
          '-with-trace', str(launch/'trace.tsv'), '-with-report', str(launch/'report.html')]
    job = launch/'controller.sbatch'
    job.write_text('\n'.join([
        '#!/usr/bin/env bash', 'set -euo pipefail', 'module purge',
        'module load nextflow/latest', 'module list 2>&1',
        f'export NXF_HOME={q(str(root/"nextflow_home"))}',
        f'export NXF_BIN={q(str(cached_jar))}',
        f'export NXF_VER={q(runtime_version)}',
        'export NXF_OFFLINE=true',
        f'export NXF_TEMP={q(str(root/"tmp"))}',
        f'export TMPDIR={q(str(root/"tmp"))}',
        f'export NXF_OPTS={q("-Xms256m -Xmx3g -Djava.io.tmpdir="+str(root/"tmp"))}',
        f'cd {q(str(root))}', 'nextflow -version',
        # Informational inventory only: missing calling/phasing modules cannot block mapping.
        f'(module -t avail 2>&1 || true) | '
        f'awk \'tolower($0) ~ /phasing|deepvariant|shapeit|whatshap|mosdepth|somalier|verifybam/\' '
        f'> {q(str(launch/"downstream_modules.txt"))}',
        'exec '+shlex.join(nf), ''
    ]))
    subprocess.run(['bash', '-n', str(job)], check=True)
    command = ['sbatch', '--parsable', '--job-name=WGS2_'+args.stage+'_controller',
               f'--partition={config["queue"]}', f'--time={args.time}',
               '--cpus-per-task=2', '--mem=6G', f'--chdir={root}',
               f'--output={launch}/controller_%j.out',
               f'--error={launch}/controller_%j.err', str(job)]
    result = subprocess.run(command, check=True, text=True, capture_output=True)
    print('Submitted controller: '+result.stdout.strip())
    print('Launch/logs: '+str(launch))


if __name__ == '__main__':
    try:
        main()
    except (OSError, ValueError, KeyError, subprocess.CalledProcessError) as exc:
        raise SystemExit(str(exc))
