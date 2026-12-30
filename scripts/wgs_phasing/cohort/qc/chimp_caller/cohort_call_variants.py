#!/usr/bin/env python3
"""Native DeepVariant nuclear calls and separate mitochondrial calls for a donor.

All emitted nuclear calls are retained. The genotype model does not establish
inherited/acquired origin. The mitochondrial branch is not a validated
low-frequency heteroplasmy assay.
"""
from __future__ import annotations
import argparse
import json
import os
from pathlib import Path
import re
import shlex
import shutil
import subprocess
import sys
import tempfile

DEEPVARIANT_ROOT = '/nvme/software/packages/deepvariant/1.10.0'


def required(value):
    path = Path(value).expanduser().resolve()
    if not path.is_file() or path.stat().st_size == 0:
        raise ValueError(f'Required nonempty file not found: {path}')
    return path


def executable(value):
    path = shutil.which(value)
    if not path:
        raise ValueError(f'Executable not found: {value}; install before submitting jobs')
    return str(Path(path).resolve())


def native_installation(value):
    """Check the installed native layout; never install or repair it in a job."""
    supplied = Path(value).expanduser()
    if not supplied.is_absolute():
        raise ValueError('DeepVariant root must be an absolute installed software path')
    root = supplied.resolve()
    binaries = {}
    for name in ('run_deepvariant', 'make_examples', 'call_variants', 'postprocess_variants'):
        path = required(root / 'bin' / name)
        if not os.access(path, os.X_OK):
            raise ValueError(f'Native DeepVariant program is not executable: {path}')
        binaries[name] = str(path)
    model = root / 'models' / 'wgs'
    required(model / 'saved_model.pb')
    metadata_path = required(model / 'model.example_info.json')
    metadata = json.loads(metadata_path.read_text())
    if metadata.get('version') != '1.10.0' or not isinstance(metadata.get('flags_for_calling'), dict):
        raise ValueError(f'Expected DeepVariant 1.10.0 model calling metadata: {metadata_path}')
    required(model / 'variables' / 'variables.index')
    variables = sorted((model / 'variables').glob('variables.data-*'))
    if not variables:
        raise ValueError(f'Native DeepVariant SavedModel variable data missing: {model}')
    shard_names = [re.fullmatch(r'variables\.data-(\d{5})-of-(\d{5})', p.name)
                   for p in variables]
    if (any(match is None for match in shard_names)
            or len({match[2] for match in shard_names}) != 1
            or [int(match[1]) for match in shard_names] != list(range(int(shard_names[0][2])))):
        raise ValueError(f'Native DeepVariant SavedModel variable shards incomplete: {model}')
    for path in variables:
        required(path)
    # The r1.10 small-model loader takes the Keras file itself, not its directory.
    small_model = required(root / 'models' / 'wgs_small' / 'model.keras')
    return root, binaries, model, metadata_path, small_model


def run(argv, *, stdout=None, env=None):
    command = [str(x) for x in argv]
    print('+ ' + shlex.join(command), file=sys.stderr, flush=True)
    result = subprocess.run(command, check=True, text=True,
                            stdout=stdout or subprocess.PIPE, env=env)
    return result.stdout or ''


def output(value):
    path = Path(value).expanduser().absolute()
    path.parent.mkdir(parents=True, exist_ok=True)
    return path


def lengths(reference):
    result = {}
    with required(str(reference) + '.fai').open() as handle:
        for line in handle:
            fields = line.rstrip('\n').split('\t')
            if len(fields) < 5 or fields[0] in result:
                raise ValueError('Malformed or duplicate FASTA index entry')
            result[fields[0]] = int(fields[1])
    return result


def reference_manifest(path, contigs):
    """Read the reference preparation output; never infer roles from names."""
    data = json.loads(required(path).read_text())
    if not isinstance(data, dict) or not isinstance(data.get('species'), str):
        raise ValueError('Reference manifest must be an object with a species name')
    if data.get('lengths') != contigs:
        raise ValueError('Reference manifest and FASTA sequence dictionaries differ')
    nuclear, autosomes = data.get('nuclear_contigs'), data.get('autosomes')
    if (not isinstance(nuclear, list) or not isinstance(autosomes, list)
            or not nuclear or not autosomes
            or any(not isinstance(c, str) for c in nuclear + autosomes)
            or len(nuclear) != len(set(nuclear)) or len(autosomes) != len(set(autosomes))):
        raise ValueError('Manifest needs unique nuclear_contigs and autosomes lists')
    x, y, mt = (data.get(k) for k in ('x_contig', 'y_contig', 'mt_contig'))
    if any(not isinstance(c, str) or c not in contigs for c in (x, y)) or (
            mt is not None and (not isinstance(mt, str) or mt not in contigs)):
        raise ValueError('Manifest X/Y and any declared mitochondrial contig must exist in FASTA')
    if len({x, y, mt}) != 3 or set(nuclear) != set(autosomes) | {x, y}:
        raise ValueError('Nuclear roles must be disjoint autosomes, X and Y')
    if set(autosomes) & {x, y, mt} or mt in nuclear or set(nuclear) - set(contigs):
        raise ValueError('Overlapping or missing nuclear/mitochondrial contig roles')
    if [c for c in contigs if c in set(nuclear)] != nuclear:
        raise ValueError('nuclear_contigs must follow FASTA sequence order')
    par = data.get('par_intervals')
    if not isinstance(par, dict) or set(par) != {x, y}:
        raise ValueError('Manifest PAR intervals must explicitly cover X and Y')
    for chrom, intervals in par.items():
        if not isinstance(intervals, list):
            raise ValueError(f'PAR intervals must be an explicit list for {chrom}')
        previous = -1
        for interval in intervals:
            if (not isinstance(interval, list) or len(interval) != 2
                    or any(type(v) is not int for v in interval)):
                raise ValueError(f'PAR must use integer zero-based half-open intervals: {chrom}')
            start, end = interval
            if not 0 <= start < end <= contigs[chrom] or start < previous:
                raise ValueError(f'Unsorted, overlapping or out-of-bounds PAR interval: {chrom}:{interval}')
            previous = end
    return data


def selected_nuclear(manifest, sex):
    if sex not in ('male', 'female'):
        raise ValueError('Sex must explicitly be male or female for the selected ploidy model')
    return [c for c in manifest['nuclear_contigs']
            if sex == 'male' or c != manifest['y_contig']]


def check_par(path, contigs, manifest):
    observed = {}
    with path.open() as handle:
        for line in handle:
            if not line.strip() or line.startswith(('#', 'track', 'browser')):
                continue
            fields = line.split()
            if len(fields) < 3:
                raise ValueError('Malformed PAR BED line: ' + line.rstrip())
            chrom, start, end = fields[0], int(fields[1]), int(fields[2])
            if chrom not in contigs or not 0 <= start < end <= contigs[chrom]:
                raise ValueError('PAR interval outside reference: ' + line.rstrip())
            observed.setdefault(chrom, []).append((start, end))
    expected = {c: [tuple(pair) for pair in v] for c, v in manifest['par_intervals'].items() if v}
    if {c: sorted(v) for c, v in observed.items()} != expected:
        raise ValueError('PAR BED differs from qualified native-reference manifest')


def prepare_regions(prefix, chrom, manifest, supplied_par=None):
    """Build calling inputs; Y-PAR masking does not imply reference confidence."""
    par_path = Path(str(prefix) + '.par.bed')
    with par_path.open('w') as handle:
        for c in manifest['nuclear_contigs']:
            for start, end in manifest['par_intervals'].get(c, []):
                handle.write(f'{c}\t{start}\t{end}\n')
    if supplied_par:
        check_par(required(supplied_par), manifest['lengths'], manifest)
    # Exclude masked Y PAR entirely, including from emitted reference blocks.
    # Its diploid information is represented by the unmasked X PAR.
    if chrom != manifest['y_contig']:
        return par_path, chrom
    regions = Path(str(prefix) + '.calling_regions.bed')
    cursor, intervals = 0, []
    for start, end in manifest['par_intervals'][chrom]:
        if cursor < start:
            intervals.append((cursor, start))
        cursor = end
    if cursor < manifest['lengths'][chrom]:
        intervals.append((cursor, manifest['lengths'][chrom]))
    if not intervals:
        raise ValueError('No non-PAR Y sequence remains for calling')
    regions.write_text(''.join(f'{chrom}\t{s}\t{e}\n' for s, e in intervals))
    return par_path, str(regions)


def check_bam(bam, reference, sample, samtools):
    if not any(p.is_file() for p in (Path(str(bam) + '.bai'), bam.with_suffix('.bai'),
                                     Path(str(bam) + '.csi'))):
        raise ValueError(f'BAM index not found beside {bam}')
    run([samtools, 'quickcheck', '-v', bam])
    samples, sequences = set(), {}
    for line in run([samtools, 'view', '-H', bam]).splitlines():
        fields = line.split('\t')
        if fields[0] not in ('@SQ', '@RG'):
            continue
        tags = dict(x.split(':', 1) for x in fields[1:] if ':' in x)
        if fields[0] == '@RG':
            if not tags.get('SM'):
                raise ValueError('Every BAM read group must have an SM tag')
            samples.add(tags['SM'])
        else:
            sequences[tags['SN']] = int(tags['LN'])
    if samples != {sample}:
        raise ValueError(f'BAM samples {sorted(samples)!r} differ from requested {sample!r}')
    if sequences != lengths(reference):
        raise ValueError('BAM and selected reference sequence dictionaries differ')


def check_vcf(path, sample, bcftools):
    samples = run([bcftools, 'query', '-l', required(path)]).splitlines()
    if samples != [sample]:
        raise ValueError(f'{path}: samples {samples!r} differ from [{sample!r}]')


def index_vcf(path, bcftools, threads):
    run([bcftools, 'index', '--threads', str(max(0, threads - 1)), '--tbi', '--force', path])


def normalize(input_vcf, reference, output_vcf, sample, bcftools, threads):
    """Preserve multiallelic records/FILTER/GT; fail on REF mismatch, left-align, sort."""
    check_vcf(input_vcf, sample, bcftools)
    output_vcf = output(output_vcf)
    if input_vcf.resolve() == output_vcf.resolve():
        raise ValueError('Normalization output must differ from retained raw input')
    with tempfile.TemporaryDirectory(prefix='normalize.', dir=output_vcf.parent) as temporary:
        intermediate = Path(temporary) / 'normalized.bcf'
        run([bcftools, 'norm', '--fasta-ref', reference, '--check-ref', 'e',
             '--threads', str(max(0, threads - 1)), '-Ob', '-o', intermediate, input_vcf])
        run([bcftools, 'sort', '-T', str(Path(temporary) / 'sort'), '-Oz',
             '-o', output_vcf, intermediate])
    index_vcf(output_vcf, bcftools, threads)
    check_vcf(output_vcf, sample, bcftools)


def write_json(path, data):
    output(path).write_text(json.dumps(data, indent=2) + '\n')


def parse_dry_run(text, binaries, model, metadata, small_model, threads):
    """Parse the explicit command markers in the pinned r1.10 official runner.

    Fail closed if upstream output changes; never guess at commands in log text.
    """
    marker = '***** Running the command:*****'
    blocks = text.split(marker)[1:]
    names = ('make_examples', 'call_variants', 'postprocess_variants')
    if len(blocks) != 3:
        raise ValueError(f'Expected exactly three DeepVariant dry-run commands; got {len(blocks)}')
    commands = []
    for block, name in zip(blocks, names):
        lines = [line.strip() for line in block.strip().splitlines() if line.strip()]
        if len(lines) != 1:
            raise ValueError(f'Unexpected multiline/log content in {name} dry-run command')
        command = lines[0]
        tokens = shlex.split(command)
        binary = '/opt/deepvariant/bin/' + name
        if tokens.count(binary) != 1 or not tokens or tokens[0] != 'time':
            raise ValueError(f'Unexpected executable in official {name} command')
        if name == 'make_examples':
            expected = ['time', 'seq', '0', str(threads - 1), '|', 'parallel',
                        '-q', '--halt', '2', '--line-buffer', binary]
            if tokens[:len(expected)] != expected:
                raise ValueError('Unexpected shell structure in make_examples command')
            executable_index = len(expected) - 1
            expected_models = {'--checkpoint': model, '--checkpoint_json': metadata,
                               '--trained_small_model_path': small_model}
        else:
            if len(tokens) < 2 or tokens[1] != binary:
                raise ValueError(f'Unexpected shell structure in {name} command')
            executable_index = 1
            expected_models = ({'--checkpoint': model} if name == 'call_variants'
                               else {'--checkpoint_json': metadata})
        if small_model is None and name=='make_examples':
            del expected_models['--trained_small_model_path']
            if any(t.split('=')[0]=='--trained_small_model_path' for t in tokens):
                raise ValueError('Unexpected small model in the CNN-only trial')
        for option, path in expected_models.items():
            if tokens.count(option) != 1 or tokens.index(option) + 1 >= len(tokens):
                raise ValueError(f'Missing/ambiguous native model argument {option} in {name}')
            if tokens[tokens.index(option) + 1] != str(path):
                raise ValueError(f'Official {name} command did not select native {option}')
        # Relocate only the known executable token. Never globally replace /opt,
        # edit trained model metadata, or create host-level /opt symlinks.
        tokens[executable_index] = binaries[name]
        if name == 'make_examples':
            commands.append('time seq 0 ' + str(threads - 1) + ' | ' + shlex.join(tokens[5:]))
        else:
            commands.append('time ' + shlex.join(tokens[1:]))
    return commands


def replace_option(command, option, value):
    """Change one path in a simple official command; preserve every model option."""
    tokens = shlex.split(command)
    if tokens.count(option) != 1:
        raise ValueError(f'Expected exactly one {option} in official command')
    index = tokens.index(option)
    if index + 1 >= len(tokens):
        raise ValueError(f'No value for official option {option}')
    tokens[index + 1] = str(value)
    # `time` remains a Bash keyword, with argv safely re-quoted thereafter.
    return 'time ' + shlex.join(tokens[1:])


def check_shards(directory, threads):
    # Exit status + native Nextflow task completion establishes completeness.
    # These required primary outputs catch unexpected output naming changes.
    for stem in ('make_examples.tfrecord', 'gvcf.tfrecord'):
        for number in range(threads):
            required(directory / f'{stem}-{number:05d}-of-{threads:05d}.gz')


def autosome_intervals(path, chrom, manifest):
    """Limit a matched-control call to an explicitly declared native autosome BED."""
    bed = required(path)
    if chrom not in manifest['autosomes']:
        raise ValueError('Bounded control requires a native autosome')
    last_end = -1
    for line in bed.read_text().splitlines():
        fields = line.split('\t')
        if len(fields) != 3 or fields[0] != chrom:
            raise ValueError(f'Unexpected control BED entry: {line}')
        start, end = map(int, fields[1:])
        if not (last_end <= start < end <= manifest['lengths'][chrom]) or start < 0:
            raise ValueError(f'Invalid control BED interval: {line}')
        last_end = end
    if last_end < 0:
        raise ValueError('Empty control BED')
    return str(bed)


class WriterFailure(RuntimeError):
    pass


def run_stage(argv, stage_env, log, stage):
    """Tee a native stage. Guard inference in these bounded trials against a lost writer."""
    import codecs
    import io
    import os
    import selectors
    import signal
    import subprocess
    import sys
    import threading
    import time

    inference = stage == 'inference'
    idle = int(stage_env.get('DV_INFERENCE_IDLE_SECONDS', '900')) if inference else 0
    if idle < 0:
        raise ValueError('DV_INFERENCE_IDLE_SECONDS must be nonnegative (0 disables)')
    fatal = '_queue.Empty'
    tail = ''
    decoder = io.IncrementalNewlineDecoder(codecs.getincrementaldecoder('utf-8')('replace'), True)

    def cancelled(signum, frame):
        raise SystemExit(128 + signum)

    # Keep the shell and its workers in a private process group. A scheduler
    # cancellation of the wrapper must also stop this newly isolated group.
    with selectors.DefaultSelector() as streams, subprocess.Popen(
            argv, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
            env=stage_env, start_new_session=True, bufsize=0) as process:
        old_term = None
        try:
            if threading.current_thread() is threading.main_thread():
                old_term = signal.signal(signal.SIGTERM, cancelled)
            streams.register(process.stdout, selectors.EVENT_READ)
            deadline = time.monotonic() + idle
            while True:
                remaining = max(0, deadline - time.monotonic()) if idle else None
                if not streams.select(remaining):
                    raise WriterFailure(f'Inference silent for {idle}s (DV_INFERENCE_IDLE_SECONDS)')
                # readline() could block indefinitely on a partial line.
                block = os.read(process.stdout.fileno(), 65536)
                text = decoder.decode(block, final=not block)
                sys.stdout.write(text)
                sys.stdout.flush()
                log.write(text)
                log.flush()
                combined = tail + text
                if inference and fatal in combined:
                    raise WriterFailure('DeepVariant inference writer failed (_queue.Empty)')
                tail = combined[-(len(fatal) - 1):]
                if not block:
                    break
                deadline = time.monotonic() + idle
            # A process can close both descriptors before it actually exits.
            try:
                code = process.wait(timeout=max(0, deadline - time.monotonic()) if idle else None)
            except subprocess.TimeoutExpired:
                raise WriterFailure(f'Inference silent for {idle}s (DV_INFERENCE_IDLE_SECONDS)') from None
            if code:
                raise subprocess.CalledProcessError(code, argv)
        finally:
            try:
                if process.returncode is None:
                    # Hold the leader PID until both signals have been sent. A
                    # shell may exit on TERM while a worker survives or hangs.
                    try:
                        os.killpg(process.pid, signal.SIGTERM)
                        time.sleep(1)
                        os.killpg(process.pid, signal.SIGKILL)
                    except ProcessLookupError:
                        pass
            finally:
                if old_term is not None:
                    signal.signal(signal.SIGTERM, old_term)


def nuclear(args):
    reference, bam = required(args.reference), required(args.bam)
    contigs = lengths(reference)
    manifest = reference_manifest(args.reference_manifest, contigs)
    if args.chrom not in selected_nuclear(manifest, args.sex):
        raise ValueError(f'Unsupported nuclear chromosome for {args.sex}: {args.chrom}')
    # PAR qualification is required for male sex-chromosome ploidy, not for
    # autosomes or female X. Preserve empty, explicitly unqualified native PAR
    # lists instead of importing another species' coordinates.
    if (args.sex == 'male' and args.chrom in (manifest['x_contig'], manifest['y_contig'])
            and not manifest['par_intervals'][args.chrom]):
        raise ValueError(f'Male {args.chrom} requires qualified native PAR intervals')
    prefix = output(args.output_prefix)
    par_bed, regions = prepare_regions(prefix, args.chrom, manifest, args.par_bed)
    if getattr(args, 'autosome_bed', None):
        regions = autosome_intervals(args.autosome_bed, args.chrom, manifest)
    native_root, binaries, model, model_json, small_model = native_installation(args.deepvariant_root)
    samtools, bcftools = map(executable, (args.samtools, args.bcftools))
    if args.stage in ('all', 'examples'):
        executable('parallel')
    if args.stage in ('all', 'examples'):
        check_bam(bam, reference, args.sample, samtools)
    raw, gvcf = Path(str(prefix) + '.raw.vcf.gz'), Path(str(prefix) + '.g.vcf.gz')
    normalized = Path(str(prefix) + '.normalized.vcf.gz')
    if args.stage in ('inference', 'postprocess'):
        if not args.examples_dir:
            raise ValueError('--examples-dir is required for inference/postprocess')
        examples = Path(args.examples_dir).resolve()
        if not examples.is_dir():
            raise ValueError(f'Examples directory not found: {examples}')
        check_shards(examples, args.threads)
    else:
        examples = Path(str(prefix) + '.examples')
        examples.mkdir(parents=True, exist_ok=True)
    inference = Path(str(prefix) + '.inference.tfrecord.gz')
    if args.stage == 'postprocess':
        if not args.inference_file:
            raise ValueError('--inference-file is required for postprocess')
        inference = required(args.inference_file)
    logs, temporary = Path(str(prefix) + '.deepvariant_logs'), Path(str(prefix) + '.tmp')
    for directory in (logs, temporary, temporary / 'cache'):
        directory.mkdir(parents=True, exist_ok=True)
    # The official runner interpolates double-quoted shell arguments in dry-run
    # output. Reject expansion characters before requesting those commands.
    for value in [args.sample, args.chrom, *(str(p) for p in (reference, bam, par_bed, regions, native_root,
                  model, model_json, small_model, prefix, examples, inference))]:
        if any(character in value for character in (',', ':', '$', '`', '"', '\\', '\n', '\r')):
            raise ValueError('Paths/sample contain characters unsafe in the official shell command')
    command = [binaries['run_deepvariant'], '--model_type=WGS',
               f'--customized_model={model}', f'--customized_model_json={model_json}',
               f'--customized_small_model={small_model}',
               f'--ref={reference}', f'--reads={bam}', f'--regions={regions}',
               f'--sample_name={args.sample}', f'--output_vcf={raw}',
               f'--output_gvcf={gvcf}', f'--num_shards={args.threads}',
               f'--postprocess_cpus={args.threads}', f'--intermediate_results_dir={examples}',
               f'--logging_dir={logs}', '--dry_run=true', '--runtime_report=false',
               '--vcf_stats_report=false',
               '--call_variants_extra_args=execution_hardware=cpu,writer_threads=1']
    if args.cnn_only:
        command.remove(f'--customized_small_model={small_model}')
        command.append('--disable_small_model=true')
        small_model=None
    if args.sex == 'male':
        command += [f'--haploid_contigs={manifest["x_contig"]},{manifest["y_contig"]}',
                    f'--par_regions_bed={par_bed}']
    env = os.environ.copy()
    for name, value in {'OMP_NUM_THREADS': '1', 'OPENBLAS_NUM_THREADS': '1',
                        'MKL_NUM_THREADS': '1', 'TF_NUM_INTEROP_THREADS': '1',
                        'TF_NUM_INTRAOP_THREADS': '1', 'TMPDIR': str(temporary),
                        'TMP': str(temporary), 'TEMP': str(temporary),
                        'XDG_CACHE_HOME': str(temporary / 'cache'),
                        'KERAS_HOME': str(temporary / 'keras'),
                        'JAX_COMPILATION_CACHE_DIR': str(temporary / 'jax-cache'),
                        'PARALLEL_HOME': str(temporary / 'parallel'),
                        'TFHUB_CACHE_DIR': str(temporary / 'tfhub'),
                        'MPLCONFIGDIR': str(temporary / 'matplotlib')}.items():
        env[name] = value
    env['TF_USE_LEGACY_KERAS'] = '1'  # Official r1.10 settings.sh runtime setting.
    env['PYTHONNOUSERSITE'] = '1'
    for name in ('PYTHONPATH', 'PYTHONHOME', 'PARALLEL'):
        env.pop(name, None)
    dry_run = run(command, env=env)
    Path(str(prefix) + '.deepvariant.dry_run.txt').write_text(dry_run)
    commands = parse_dry_run(dry_run, binaries, model, model_json, small_model, args.threads)
    commands[1] = replace_option(commands[1], '--outfile', inference)
    # r1.10 postprocess expects a shard specification, even for one CVO file.
    # Expose the immutable Nextflow input under an explicit one-shard spec in
    # this task. The symlink is local metadata; no TFRecords are copied/rewritten.
    if args.stage in ('all', 'postprocess'):
        input_directory = Path(str(prefix) + '.postprocess_input')
        input_directory.mkdir(parents=True, exist_ok=True)
        input_link = input_directory / 'calls-00000-of-00001.tfrecord.gz'
        if input_link.is_symlink():
            input_link.unlink()
        if input_link.exists():
            raise ValueError(f'Refusing to replace unexpected regular file: {input_link}')
        input_link.symlink_to(inference)
        commands[2] = replace_option(commands[2], '--infile', input_directory / 'calls@1.tfrecord.gz')
    stages = ('examples', 'inference', 'postprocess')
    selected = range(3) if args.stage == 'all' else [stages.index(args.stage)]
    executed = []
    for index in selected:
        stage_env = env.copy()
        # make_examples has N independent workers; inference is one TensorFlow
        # process and can use N threads. Postprocessing has its own N process pool.
        stage_env['TF_NUM_INTRAOP_THREADS'] = str(args.threads if index == 1 else 1)
        executed.append(commands[index])
        Path(str(prefix) + '.executed_command.txt').write_text('\n\n'.join(executed) + '\n')
        with (logs / (stages[index] + '.log')).open('w') as log:
            # tee-like streaming retains the tool log and the Nextflow task log.
            argv = ['/bin/bash', '-c', 'set -euo pipefail\n' + commands[index]]
            print('+ ' + shlex.join(argv), file=sys.stderr, flush=True)
            run_stage(argv, stage_env, log, stages[index])
        if index == 0:
            check_shards(examples, args.threads)
        elif index == 1:
            # r1.10 call_variants dynamically shards even with writer_threads=1.
            # Give Nextflow one stable primary path after the writer exits cleanly;
            # this is a rename of the complete compressed TFRecord, not a rewrite.
            actual = Path(str(inference).replace('.tfrecord.gz', '-00000-of-00001.tfrecord.gz'))
            required(actual).replace(inference)
            required(inference)
    if args.stage in ('examples', 'inference'):
        return
    for path in (raw, gvcf):
        check_vcf(path, args.sample, bcftools)
        index_vcf(path, bcftools, args.threads)
    normalize(raw, reference, normalized, args.sample, bcftools, args.threads)
    with Path(str(prefix) + '.bcftools.stats.txt').open('w') as handle:
        run([bcftools, 'stats', '-s', '-', normalized], stdout=handle)
    write_json(Path(str(prefix) + '.calling.json'), {
        'sample': args.sample, 'species': manifest['species'],
        'chromosome': args.chrom, 'caller': 'DeepVariant',
        'required_version': '1.10.0', 'model': 'WGS', 'reference': str(reference),
        'native_deepvariant_root': str(native_root), 'model_directory': str(model),
        'model_metadata': str(model_json), 'small_model_file': str(small_model) if small_model else None,
        'reference_manifest': str(required(args.reference_manifest)),
        'par_bed': str(par_bed), 'calling_regions': regions,
        'raw_vcf': str(raw), 'gvcf': str(gvcf),
        'normalized_vcf': str(normalized), 'official_dry_run_command': [str(x) for x in command],
        'filtering': 'All emitted calls/FILTER values retained; no GQ/DP threshold',
        'sex_for_ploidy': args.sex,
        'ploidy': ('Autosomes and X PAR diploid model; X/Y non-PAR haploid '
                   'genotype-probability reweighting. Raw GT/PL representation retained. '
                   'Homozygous diploid-format GT does not establish two biological copies.'
                   if args.sex == 'male' else 'Autosomes and X diploid model; Y not called.'),
        'assumption': 'Reported sex determines the XX/XY model, not measured karyotype or CNV. '
                      'Y PAR is masked and excluded from calling; use X PAR for this sequence.',
        'model_scope': ('Human-trained DeepVariant WGS model; accuracy for this nonhuman '
                        'reference/specimen has not been established by this run.'
                        if manifest['species'] != 'human' else
                        'Human-trained DeepVariant WGS model; execution is not a truth-set accuracy test.'),
        'scope': 'The genotype model does not determine inherited versus acquired origin.',
        'restart_boundary': (
            'Standalone all mode has no internal resume; use the workflow launcher for '
            'separate cached stages.' if args.stage == 'all' else
            'Separate Nextflow make_examples, inference and postprocess tasks per chromosome; '
            'completed upstream primary artifacts are reused. An interrupted individual stage '
            'restarts that stage; partial TFRecord files are never treated as completed outputs.')})


def gather(args):
    reference, bcftools = required(args.reference), executable(args.bcftools)
    contigs = lengths(reference)
    manifest = reference_manifest(args.reference_manifest, contigs)
    native = selected_nuclear(manifest, args.sex)
    omitted = (json.loads(required(args.omitted_contigs).read_text())
               if getattr(args, 'omitted_contigs', None) else {})
    if (not isinstance(omitted, dict) or set(omitted)-set(native)
            or any(not isinstance(v, str) or not v.strip() for v in omitted.values())):
        raise ValueError('Omitted contigs require native keys and explicit nonempty reasons')
    expected = [c for c in native if c not in omitted]
    if not expected:
        raise ValueError('No declared nuclear contigs remain for call gathering')
    if args.chromosomes and args.chromosomes != expected:
        raise ValueError('--chromosomes must match the declared manifest/sex scope exactly and in order')
    if len(set(expected)) != len(expected) or any(c not in contigs for c in expected):
        raise ValueError('Gather contigs must be unique and present in reference')
    if len(args.vcfs) != len(expected) or len(args.gvcfs) != len(expected):
        raise ValueError(f'Gather requires {len(expected)} VCFs and gVCFs in native FASTA order')
    prefix, products = output(args.output_prefix), {}
    for kind, inputs, suffix in (('normalized', args.vcfs, '.normalized.vcf.gz'),
                                 ('gvcf', args.gvcfs, '.g.vcf.gz')):
        paths = [required(value) for value in inputs]
        if len(set(paths)) != len(paths):
            raise ValueError(f'Duplicate inputs in {kind} gather')
        for chrom, path in zip(expected, paths):
            check_vcf(path, args.sample, bcftools)
            stats = run([bcftools, 'index', '--stats', path])
            observed = {line.split('\t')[0] for line in stats.splitlines() if line.strip()}
            if observed - {chrom}:
                raise ValueError(f'{path}: expected only {chrom}, observed {sorted(observed)}')
        merged = Path(str(prefix) + suffix)
        run([bcftools, 'concat', '--threads', str(max(0, args.threads - 1)),
             '-Oz', '-o', merged, *paths])
        index_vcf(merged, bcftools, args.threads)
        check_vcf(merged, args.sample, bcftools)
        products[kind] = str(merged)
    write_json(Path(str(prefix) + '.calling.json'), {
        'sample': args.sample, 'species': manifest['species'], 'sex_for_ploidy': args.sex,
        'reference_manifest': str(required(args.reference_manifest)),
        'chromosomes': expected, 'outputs': products,
        'expected_nuclear_contigs': native, 'omitted_contigs': omitted,
        'complete_nuclear': not omitted,
        'filtering': 'Complete emitted calls within declared contig scope; no PASS/GQ/DP/biallelic subset',
        'gvcf': 'Original DeepVariant chromosome gVCFs concatenated without allele rewriting',
        'mitochondria': 'Separate output; a different genotype model is used'})


def mitochondria(args):
    reference, bam = required(args.reference), required(args.bam)
    bcftools, samtools = executable(args.bcftools), executable(args.samtools)
    manifest = reference_manifest(args.reference_manifest, lengths(reference))
    contig = manifest['mt_contig']
    if contig is None:
        raise ValueError('This native reference has no declared mitochondrial sequence')
    check_bam(bam, reference, args.sample, samtools)
    prefix = output(args.output_prefix)
    evidence = Path(str(prefix) + '.pileup.bcf')
    raw, normalized = Path(str(prefix) + '.raw.vcf.gz'), Path(str(prefix) + '.normalized.vcf.gz')
    run([bcftools, 'mpileup', '--threads', str(max(0, args.threads - 1)),
         '--fasta-ref', reference, '--regions', contig, '--max-depth', str(args.max_depth),
         '--min-MQ', '20', '--min-BQ', '20',
         '--annotate', 'FORMAT/AD,FORMAT/ADF,FORMAT/ADR,FORMAT/DP', '-Ob', '-o', evidence, bam])
    run([bcftools, 'index', '--force', evidence])
    run([bcftools, 'call', '--threads', str(max(0, args.threads - 1)), '--multiallelic-caller',
         '--ploidy', '1', '--variants-only', '-Oz', '-o', raw, evidence])
    index_vcf(raw, bcftools, args.threads)
    normalize(raw, reference, normalized, args.sample, bcftools, args.threads)
    table = Path(str(prefix) + '.read_counts.tsv')
    with table.open('w') as handle:
        handle.write('CHROM\tPOS\tREF\tALT\tDP\tAD\tADF\tADR\tALT_AD_FRACTION\n')
        # The mitochondrial table is bounded. This is a read-count fraction,
        # not a posterior heteroplasmy estimate or genotype-derived AF.
        rows = run([bcftools, 'query', '-f', '%CHROM\t%POS\t%REF\t%ALT[\t%DP\t%AD\t%ADF\t%ADR]\n',
                    evidence])
        for row in rows.splitlines():
            fields = row.split('\t')
            try:
                depths = [int(value) for value in fields[5].split(',')]
                total = sum(depths)
                fractions = ','.join(f'{depth / total:.8g}' for depth in depths[1:]) if total else '.'
            except (ValueError, IndexError):
                fractions = '.'
            handle.write(row + '\t' + (fractions or '.') + '\n')
    write_json(Path(str(prefix) + '.calling.json'), {
        'sample': args.sample, 'species': manifest['species'], 'chromosome': contig,
        'reference_manifest': str(required(args.reference_manifest)),
        'caller': 'bcftools mpileup/call',
        'model': 'Haploid small-variant genotype model for dominant mitochondrial sequence',
        'outputs': {'pileup_bcf': str(evidence), 'raw_vcf': str(raw),
                    'normalized_vcf': str(normalized), 'read_counts': str(table)},
        'read_filter': 'MAPQ>=20; base quality>=20; default bcftools BAQ and flag filters '
                       '(UNMAP,SECONDARY,QCFAIL,DUP). Counts reflect these evidence filters.',
        'max_depth_per_input': args.max_depth,
        'allele_fraction': 'ALT_AD_FRACTION=alternate AD divided by sum(AD), in ALT order; '
                           'a filtered read-count summary, not a heteroplasmy posterior. '
                           'Symbolic <*> is not a resolved variant allele.',
        'limitations': [
            'Not a validated heteroplasmy assay; minority alleles are not fully described by '
            'haploid GT. Raw pileup alleles and strand-specific AD remain available.',
            'No claimed minimum detectable allele fraction, error correction, or UMI evidence.',
            'Uses whole-genome linear-reference alignment; no shifted-reference rescue of '
            'the circular mitochondrial boundary. Boundary-spanning calls can be missed.',
            'MAPQ filtering reduces ambiguous alignments but does not establish freedom from NUMTs.',
            'No mtDNA gVCF or chromosome-wide phase is claimed.']})


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest='command', required=True)
    def common(name):
        command = sub.add_parser(name)
        command.add_argument('--reference', required=True)
        command.add_argument('--sample', required=True)
        command.add_argument('--bcftools', default='bcftools')
        command.add_argument('--threads', type=int, default=1)
        return command
    call = common('nuclear')
    call.add_argument('--chrom', required=True)
    call.add_argument('--cnn-only',action='store_true',help='Test the WGS CNN without the optional small model')
    call.add_argument('--autosome-bed', help='Optional bounded evaluation on a native autosome, BED coordinates')
    call.add_argument('--bam', required=True)
    call.add_argument('--reference-manifest', required=True)
    call.add_argument('--sex', required=True, choices=('male', 'female'))
    call.add_argument('--par-bed', help='Optional BED; must agree exactly with reference manifest')
    call.add_argument('--deepvariant-root', default=DEEPVARIANT_ROOT,
                      help='Installed native DeepVariant 1.10.0 programs and official WGS models')
    call.add_argument('--samtools', default='samtools')
    call.add_argument('--output-prefix', required=True)
    call.add_argument('--stage', choices=('all', 'examples', 'inference', 'postprocess'), default='all')
    call.add_argument('--examples-dir')
    call.add_argument('--inference-file')
    call.set_defaults(function=nuclear)
    norm = common('normalize')
    norm.add_argument('--input-vcf', required=True)
    norm.add_argument('--output-vcf', required=True)
    norm.set_defaults(function=lambda a: normalize(required(a.input_vcf), required(a.reference),
                      output(a.output_vcf), a.sample, executable(a.bcftools), a.threads))
    merge = common('gather')
    merge.add_argument('--reference-manifest', required=True)
    merge.add_argument('--sex', required=True, choices=('male', 'female'))
    merge.add_argument('--vcfs', nargs='+', required=True)
    merge.add_argument('--gvcfs', nargs='+', required=True)
    merge.add_argument('--chromosomes', nargs='+', help='Optional explicit native order; must equal manifest/sex order')
    merge.add_argument('--omitted-contigs', help='Explicit JSON object of omitted native contigs and reasons')
    merge.add_argument('--output-prefix', required=True)
    merge.set_defaults(function=gather)
    mt = common('mitochondria')
    mt.add_argument('--reference-manifest', required=True)
    mt.add_argument('--bam', required=True)
    mt.add_argument('--samtools', default='samtools')
    mt.add_argument('--output-prefix', required=True)
    mt.add_argument('--max-depth', type=int, default=1000000)
    mt.set_defaults(function=mitochondria)
    args = parser.parse_args()
    if args.threads < 1 or (hasattr(args, 'max_depth') and args.max_depth < 1):
        parser.error('Thread count and depth limit must be positive')
    try:
        args.function(args)
    except WriterFailure as error:
        print(f'ERROR: {error}', file=sys.stderr)
        return 75
    except (ValueError, OSError, subprocess.CalledProcessError) as error:
        print(f'ERROR: {error}', file=sys.stderr)
        return 1
    return 0

if __name__ == '__main__':
    raise SystemExit(main())
