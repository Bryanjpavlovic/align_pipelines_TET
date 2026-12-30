#!/usr/bin/env python3
"""Bounded FASTQ layout check for H20961 and C8861; no mapping or UMI inference."""
from __future__ import annotations

import argparse
from collections import Counter
from contextlib import ExitStack
import datetime as dt
import fcntl
import gzip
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
import zlib

VERSION = 1
READS = ('r1', 'r2', 'i1', 'i2')
EXCLUDED = re.compile(r'(?:^|[._-])WGS[_-]?2(?=$|[._-])', re.I)
MAX_LINE = 65536


def excluded(value):
    return any(EXCLUDED.search(p) for p in Path(str(value)).parts)


def write_json(path, value):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    partial = path.with_name(path.name + '.partial')
    partial.write_text(json.dumps(value, indent=2) + '\n')
    partial.replace(path)


def shared_path(value):
    path = Path(value).expanduser().resolve()
    if not path.is_relative_to('/mnt/beegfs') or path == Path('/mnt/beegfs'):
        raise ValueError('Submitted inputs/output must be below /mnt/beegfs')
    if any(c.isspace() for c in str(path)):
        raise ValueError('Submitted paths must not contain whitespace')
    if excluded(path):
        raise ValueError('Excluded sample path is not allowed')
    return path


def validate_manifest(data, shared=False):
    samples = data.get('samples')
    if (not isinstance(samples, list) or not all(isinstance(s, dict) for s in samples)
            or {s.get('sample_id') for s in samples} != {'H20961', 'C8861'} or len(samples) != 2):
        raise ValueError('Manifest must contain exactly H20961 and C8861')
    seen = set()
    for sample in samples:
        if not sample.get('lanes'):
            raise ValueError('Each sample needs at least one lane')
        ids = set()
        for lane in sample['lanes']:
            lane_id = lane.get('id', '')
            if not re.fullmatch(r'[A-Za-z0-9_.-]+', lane_id) or lane_id in ids:
                raise ValueError('Each sample needs unique, simple lane IDs')
            ids.add(lane_id)
            if excluded(lane_id):
                raise ValueError('Excluded sample lane is not allowed')
            for read in READS:
                raw = Path(lane[read])
                if not raw.is_absolute() or excluded(raw) or excluded(raw.resolve()):
                    raise ValueError('Read paths must be absolute and must not name the excluded sample')
                path = shared_path(raw) if shared else raw.resolve()
                if path in seen:
                    raise ValueError('A FASTQ is listed more than once')
                seen.add(path)
                size = lane.get('expected_bytes', {}).get(read)
                if not isinstance(size, int) or isinstance(size, bool) or size <= 0:
                    raise ValueError('Every FASTQ needs a positive expected_bytes value from inventory')
    return data


def fingerprint(lane, records):
    files = {}
    for read in READS:
        path = Path(lane[read])
        if excluded(path) or excluded(path.resolve()):
            raise ValueError('Excluded sample path is not allowed')
        stat = path.stat()
        if not path.is_file():
            raise ValueError(f'{read}: input is not an ordinary file')
        if stat.st_size != lane['expected_bytes'][read]:
            raise ValueError(f'{read}: file size changed from inventory ({stat.st_size} bytes)')
        files[read] = {'path': str(path), 'resolved_path': str(path.resolve()),
                       'bytes': stat.st_size, 'mtime_ns': stat.st_mtime_ns,
                       'device': stat.st_dev, 'inode': stat.st_ino}
    return {'probe_version': VERSION, 'max_records': records, 'files': files}


def fastq_record(handle):
    header = handle.readline(MAX_LINE + 1)
    if not header:
        return None
    lines = [header] + [handle.readline(MAX_LINE + 1) for _ in range(3)]
    if any(not line or len(line) > MAX_LINE for line in lines):
        raise ValueError('Truncated record or excessive FASTQ line length')
    header, seq, plus, qual = [line.rstrip(b'\r\n') for line in lines]
    if not header.startswith(b'@') or not plus.startswith(b'+'):
        raise ValueError('Malformed FASTQ header/separator')
    if not seq or len(seq) != len(qual):
        raise ValueError('Empty sequence or sequence/quality length mismatch')
    if any(c < 33 or c > 126 for c in qual):
        raise ValueError('Quality contains a non-printable/non-Phred ASCII character')
    fields = header[1:].split()
    if not fields:
        raise ValueError('Empty read name')
    name = re.sub(rb'/[12]$', b'', fields[0])
    if not name:
        raise ValueError('Empty normalized read name')
    if len(plus) > 1:
        repeated_fields = plus[1:].split()
        if not repeated_fields:
            raise ValueError('FASTQ separator has an empty repeated name')
        repeated = repeated_fields[0].lstrip(b'@')
        if re.sub(rb'/[12]$', b'', repeated) != name:
            raise ValueError('FASTQ separator repeats a different read name')
    return name, fields[1:], seq


def probe_lane(sample_id, lane, records):
    result = {'sample_id': sample_id, 'lane_id': lane['id'], 'status': 'failed',
              'records_sampled': 0, 'prefix_only': True, 'end_of_file_observed': False}
    lengths = {read: Counter() for read in READS}
    tags = {read: {tag: Counter() for tag in ('RX', 'UR', 'UMI')} for read in READS}
    indexes = {read: Counter() for read in READS}
    bases = {read: Counter() for read in ('i1', 'i2')}
    try:
        result['fingerprint'] = fingerprint(lane, records)
        with ExitStack() as stack:
            handles = {read: stack.enter_context(gzip.open(lane[read], 'rb')) for read in READS}
            for n in range(records):
                current = {}
                for read in READS:
                    try:
                        current[read] = fastq_record(handles[read])
                    except ValueError as exc:
                        raise ValueError(f'{read}, sampled record {n + 1}: {exc}') from exc
                    except (OSError, EOFError, zlib.error) as exc:
                        raise ValueError(f'{read}, sampled record {n + 1}: compressed FASTQ could not be read') from exc
                if all(value is None for value in current.values()):
                    result['end_of_file_observed'] = True
                    break
                if any(value is None for value in current.values()):
                    raise ValueError(f'Stream lengths differ within sampled prefix at record {n + 1}')
                if len({value[0] for value in current.values()}) != 1:
                    raise ValueError(f'Read/index names differ at sampled record {n + 1}')
                for read, (_, fields, seq) in current.items():
                    lengths[read][len(seq)] += 1
                    if read in bases:
                        bases[read][seq.decode('ascii')] += 1
                    for field in fields:
                        for tag in tags[read]:
                            match = re.fullmatch(tag.encode() + rb'(?::Z:|=)([^\s]+)', field, re.I)
                            if match:
                                tags[read][tag][len(match.group(1))] += 1
                    if fields:
                        casava = fields[0].split(b':', 3)
                        if len(casava) == 4 and casava[0] in (b'1', b'2') and casava[1] in (b'Y', b'N'):
                            key = '+'.join(str(len(part)) for part in casava[3].split(b'+'))
                            indexes[read][key] += 1
                result['records_sampled'] += 1
        if not result['records_sampled']:
            raise ValueError('No FASTQ records found')
        after = fingerprint(lane, records)
        if result['fingerprint'] != after:
            raise ValueError('Input changed while its prefix was being read')
        result['status'] = 'passed'
    except (ValueError, OSError, EOFError, UnicodeError) as exc:
        result['error'] = str(exc)
    result['read_length_histograms'] = lengths
    result['named_header_tag_length_histograms'] = tags
    result['casava_index_component_length_histograms'] = indexes
    result['index_sequence_top10'] = {
        read: [{'sequence': seq, 'count': count} for seq, count in counter.most_common(10)]
        for read, counter in bases.items()}
    return result


def run_worker(root):
    root = Path(root)
    config = json.loads((root / 'probe_config.json').read_text())
    manifest = validate_manifest(json.loads((root / 'wgs_pair_inputs.json').read_text()))
    results_dir = root / 'results'
    results_dir.mkdir(exist_ok=True)
    checkpoints = root / 'checkpoints'
    checkpoints.mkdir(exist_ok=True)
    rows = []
    with (root / 'probe.lock').open('w') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        for sample in manifest['samples']:
            for lane in sample['lanes']:
                checkpoint = checkpoints / f"{sample['sample_id']}.{lane['id']}.json"
                row = None
                if checkpoint.exists():
                    try:
                        previous = json.loads(checkpoint.read_text())
                        if previous.get('status') == 'passed' and previous.get('fingerprint') == fingerprint(lane, config['records']):
                            row = previous
                            row['checkpoint_reused'] = True
                    except (OSError, ValueError, EOFError):
                        pass
                if row is None:
                    row = probe_lane(sample['sample_id'], lane, config['records'])
                    row['checkpoint_reused'] = False
                    write_json(checkpoint, row)
                rows.append(row)
                print(f"{sample['sample_id']} {lane['id']}: {row['status']}; {row['records_sampled']} records sampled", flush=True)
        failed = sum(row['status'] != 'passed' for row in rows)
        report = {'probe_version': VERSION, 'max_records_per_lane': config['records'],
                  'status': 'failed' if failed else 'passed', 'failed_lanes': failed,
                  'scope': 'Bounded prefix layout/synchronization check; not full FASTQ integrity or sample identity validation',
                  'limitations': ['Index length and named tags alone do not establish UMI presence, absence, or usable UMI layout.',
                                 'Physical-library identity requires preparation records or user confirmation.',
                                 'No alignments, variant records, genomic read sequences or read names are exported.',
                                 'The first records are a prefix sample, not a random whole-file sample.'], 'lanes': rows}
        write_json(results_dir / 'read_layout.json', report)
        shutil.copyfile(root / 'wgs_pair_inputs.json', results_dir / 'wgs_pair_inputs.json')
        (results_dir / 'SUMMARY.txt').write_text(
            f"H20961 / C8861 read-layout check: {report['status']}\n"
            f"Lanes: {len(rows)}; failed: {failed}; up to {config['records']} synchronized records per lane.\n"
            'See read_layout.json for per-lane evidence and errors.\n'
            'UMI interpretation and physical-library grouping remain metadata decisions. No mapping/calling performed.\n')
        target = root / 'WGS_pair_preflight.zip'
        partial = target.with_suffix('.zip.partial')
        with zipfile.ZipFile(partial, 'w', zipfile.ZIP_DEFLATED) as bundle:
            for name in ('read_layout.json', 'wgs_pair_inputs.json', 'SUMMARY.txt'):
                bundle.write(results_dir / name, name)
        partial.replace(target)
        print(f'Return this file: {target}', flush=True)
        return 1 if failed else 0


def render_job(root, partition):
    q = shlex.quote
    return f'''#!/bin/bash
#SBATCH --job-name=WGS_pair_preflight
#SBATCH --partition={partition}
#SBATCH --time=7-00:00:00
#SBATCH --cpus-per-task=2
#SBATCH --mem=4G
#SBATCH --output={root}/preflight_%j.out
#SBATCH --error={root}/preflight_%j.err
set -eo pipefail
module purge
module load miniforge/3 phasing/1.0
cd {q(str(root))}
mkdir -p {q(str(root / 'tmp'))}
export TMPDIR={q(str(root / 'tmp'))}
export TMP="$TMPDIR"
export TEMP="$TMPDIR"
export PYTHONDONTWRITEBYTECODE=1
trap 'rmdir "$TMPDIR" 2>/dev/null || true' EXIT
python {q(str(root / 'probe_wgs_pair.py'))} --worker --run-root {q(str(root))}
'''


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--manifest', default=str(Path(__file__).resolve().with_name('wgs_pair_inputs.json')))
    parser.add_argument('--submit', action='store_true')
    parser.add_argument('--worker', action='store_true', help=argparse.SUPPRESS)
    parser.add_argument('--run-root', help='Resume an already staged run using its recorded manifest/settings')
    parser.add_argument('--output-root', default='/mnt/beegfs/home/b/WGS_Cohort/preflight')
    parser.add_argument('--partition', default='foreground_b')
    parser.add_argument('--records', type=int, default=10000)
    args = parser.parse_args(argv)
    if args.worker:
        if not args.run_root:
            parser.error('--worker requires --run-root')
        return run_worker(shared_path(args.run_root))
    if not 1 <= args.records <= 100000:
        parser.error('--records must be between 1 and 100000')
    if not re.fullmatch(r'[A-Za-z0-9_.-]+', args.partition):
        parser.error('Invalid partition')
    if not args.submit:
        print('Use --submit for the bounded read-layout check; default 10000 records per lane.')
        print('No mapping, calling, full FASTQ scan or library/UMI assumptions.')
        return 0
    if args.run_root:
        root = shared_path(args.run_root)
        for name in ('run.sbatch', 'probe_config.json', 'wgs_pair_inputs.json', 'probe_wgs_pair.py'):
            if not (root / name).is_file():
                raise ValueError(f'Incomplete staged run: missing {name}')
    else:
        manifest = validate_manifest(json.loads(Path(args.manifest).read_text()), shared=True)
        root = shared_path(Path(args.output_root) / ('pair_' + dt.datetime.now(dt.timezone.utc).strftime('%Y%m%dT%H%M%SZ') + '_' + uuid.uuid4().hex[:8]))
        root.mkdir(parents=True, exist_ok=False)
        shutil.copyfile(Path(__file__).resolve(), root / 'probe_wgs_pair.py')
        write_json(root / 'wgs_pair_inputs.json', manifest)
        write_json(root / 'probe_config.json', {'records': args.records, 'partition': args.partition, 'probe_version': VERSION})
        (root / 'run.sbatch').write_text(render_job(root, args.partition))
    subprocess.run(['bash', '-n', str(root / 'run.sbatch')], check=True)
    result = subprocess.run(['sbatch', '--parsable', str(root / 'run.sbatch')], check=True, text=True, capture_output=True)
    job_id = result.stdout.strip().split(';')[0]
    if not job_id.isdigit():
        raise ValueError('sbatch returned an unexpected job ID; inspect the queue before resubmitting')
    print(f'Submitted pair preflight: {job_id}\nRun/logs: {root}')
    print(f'Check: sacct -j {job_id} --format=JobID,State,Elapsed,ExitCode')
    print(f'Return when completed: {root / "WGS_pair_preflight.zip"}')
    print(f'Resume if interrupted: sbatch {root / "run.sbatch"}')
    return 0


if __name__ == '__main__':
    try:
        sys.exit(main())
    except (ValueError, OSError, subprocess.CalledProcessError) as exc:
        print(f'Preflight stopped: {exc}', file=sys.stderr)
        sys.exit(1)
