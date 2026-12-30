#!/usr/bin/env python3
"""Recover a chromosome population publication using the original frozen panel and caller."""
from argparse import ArgumentParser
from functools import lru_cache
from pathlib import Path
from types import ModuleType, SimpleNamespace
import fcntl
import gzip
import heapq
import json
import os

import population


POLICY = 'exclude_overlapping_reference_confidence_spans_v1'
REGISTRY_SHA256 = '20e3e8227001f2f4666252b05ca3846025a77a986b469da1718aee21d9188d47'


def extend(intervals, start, stop):
    """Append a nonempty half-open interval in start order, merging its union."""
    if start >= stop:
        return
    if intervals and start <= intervals[-1][1]:
        intervals[-1] = (intervals[-1][0], max(intervals[-1][1], stop))
    else:
        intervals.append((start, stop))


def scan_gvcf(records, args, reference, length, is_block):
    # For sorted records these two maxima suffice, even for nested or
    # identical starts. Include block/variant conflicts in either order.
    previous = -1
    covered_end = block_end = 0
    overlaps, variants = [], []
    conflict_records = 0
    for record in records:
        start, stop = record.start, record.stop
        if record.contig != args.contig or start < previous:
            raise ValueError('gVCF must be sorted and chromosome-local')
        previous = start
        if (not 0 <= start < stop <= length or start + len(record.ref) > stop
                or reference.fetch(args.contig, start, start + len(record.ref)).upper() != record.ref.upper()):
            raise ValueError(f'gVCF REF/interval differs from native reference at {args.contig}:{record.pos}')
        ref_block = is_block(record)
        end = min(stop, covered_end if ref_block else block_end)
        if start < end:
            extend(overlaps, start, end)
            conflict_records += 1
        if ref_block:
            block_end = max(block_end, stop)
        else:
            extend(variants, start, stop)
        covered_end = max(covered_end, stop)
    args.overlap_qc = {
        'policy': POLICY, 'coordinate_system': 'zero-based half-open',
        'records_overlapping_previous_confidence_or_variant': conflict_records,
        'ambiguous_intervals': len(overlaps),
        'ambiguous_bases': sum(end - start for start, end in overlaps),
        'first_intervals': overlaps[:20],
    }
    args.gvcf_exclusions = list(heapq.merge(variants, overlaps))


def check_gvcf(p, args, reference, length):
    if args.gvcf is None:
        raise p.PopulationHold('gvcf_unavailable_for_validated_observed_reference_route')
    with p.pysam.VariantFile(str(args.gvcf)) as handle:
        if list(handle.header.samples) != [args.sample]:
            raise ValueError('gVCF has a different target sample')
        if args.contig not in handle.header.contigs or handle.header.contigs[args.contig].length != length:
            raise ValueError('gVCF/reference contig lengths differ')
        scan_gvcf(handle, args, reference, length, p.core.reference_block)


def variant_exclusions(p, args):
    # write_target already verified the master order, sample, contig and REF.
    # Merge the original normalized variant intervals with all raw variant
    # spans and ambiguous confidence intersections in one ordered pass.
    with p.pysam.VariantFile(str(args.vcf)) as handle:
        normalized = ((v.start, v.stop) for v in handle)
        merged = []
        for start, end in heapq.merge(normalized, args.gvcf_exclusions):
            extend(merged, start, end)
    del args.gvcf_exclusions
    return merged, [start for start, end in merged]


@lru_cache(maxsize=4)
def repaired_producer(release):
    # Load a private copy of the pinned modules. Their real __file__/HERE
    # continue to resolve the registry and Beagle JAR in the official release.
    support = ModuleType('population_support')
    support.phase_helpers = population._module(release, 'code/population_support/phase_helpers.py')
    support.records = population._module(release, 'code/population_support/records.py')
    p = population._with_dependency(release, 'code/production_population.py', support)
    if p.digest(p.HERE/'population_support/panel_registry.json') != REGISTRY_SHA256:
        raise population.CheckUnavailable('Installed population registry differs from the frozen release')
    original_binding = p.restart_binding

    def restart_binding(*args):
        binding = original_binding(*args)
        binding['population_repair'] = {
            'policy': POLICY,
            'source_sha256': p.digest(__file__),
            'loader_sha256': p.digest(population.__file__),
        }
        return binding

    p.restart_binding = restart_binding
    p.check_gvcf = lambda args, reference, length: check_gvcf(p, args, reference, length)
    p.core.variant_exclusions = lambda args: variant_exclusions(p, args)
    return p


def validate(task, release, threads):
    path = Path(task['artifact'])
    try:
        data = path.read_text()
    except FileNotFoundError:
        return None
    try:
        saved = json.loads(data)
        release = Path(release).resolve()
        producer = repaired_producer(release) if 'population_repair' in saved['binding'] else None
        population.inspect_population(task, release, threads, producer=producer)
    except (TypeError, KeyError, AttributeError, IndexError) as exc:
        raise ValueError(f'Malformed population receipt or required binding for {path}: {exc}') from exc
    return 'complete'


def source_files(p, request, r, work):
    call_path = request.get('call_artifact') or request.get('artifacts', {}).get('call_artifact')
    call = p.load(call_path) if call_path else {}
    if call.get('schema') == 'production_native_artifact_v1':
        # Production already emitted indexed chromosome shards. Bind and stream
        # those very files, without writing a decompressed copy or reindexing.
        if (call.get('status') != 'complete' or call.get('operation') != 'call'
                or call.get('contig') != r['chrom']):
            raise ValueError('Native population input requires the completed matching chromosome call')
        for field in ('sample', 'version', 'species', 'reference', 'reference_manifest'):
            if call.get(field) != r[field]:
                raise ValueError(f'Native call differs from the population request at {field}')
        if call.get('reference_manifest_sha256') != p.digest(r['reference_manifest']):
            raise ValueError('Native call reference manifest digest differs')
        files = {item['path']: item for item in call['files']}
        for source, key in [('caller', 'vcf'), ('gvcf', 'gvcf')]:
            path = Path(r[source]).resolve()
            if (path != Path(call['outputs'][key]).resolve() or path.suffix not in ('.gz', '.bgz')
                    or path.name.lower().endswith('.bcf.gz')):
                raise ValueError(f'Native {key} source differs from declared chromosome VCF')
            index = Path(call['outputs'][key + '_index']).resolve()
            if index not in (Path(str(path) + '.tbi'), Path(str(path) + '.csi')):
                raise ValueError(f'Unexpected native {key} index')
            for item in (path, index):
                saved = files[str(item)]
                stat = item.stat()
                if (stat.st_ino, stat.st_size, stat.st_mtime_ns) != (saved['inode'], saved['bytes'], saved['mtime_ns']):
                    raise ValueError(f'Published native chromosome file changed: {item}')
        return Path(r['caller']), Path(r['gvcf'])

    # Legacy inputs can span multiple contigs. Retain the producer's
    # indexed, chromosome-only extraction and exact literal caller fields.
    master = work/'caller.vcf'
    p.shard_text(r['caller'], r['chrom'], r['sample'], master)
    gvcf = None
    if r.get('gvcf') and Path(r['gvcf']).is_file():
        plain = work/'gvcf.vcf'
        p.shard_text(r['gvcf'], r['chrom'], r['sample'], plain)
        gvcf = work/'gvcf.vcf.gz'
        p.compress(plain, gvcf)
        plain.unlink()
    return master, gvcf


def save_inference(p, work, binding, phase, detail):
    """Commit inference before full-stream reconstruction. Receipt is written last."""
    data = work/'phase_assignments.jsonl.gz'
    tmp = data.with_name(data.name + '.partial')
    with gzip.open(tmp, 'wt', compresslevel=1) as output:
        for key, (gt, block) in phase.items():
            output.write(json.dumps([key, gt, block], separators=(',', ':')) + '\n')
    os.replace(tmp, data)
    p.dump(work/'inference.json', {'binding': binding, 'assignments': p.snapshot_file(data, True),
                                   'count': len(phase), 'detail': detail})


def restore_inference(p, work, binding):
    saved = p.load(work/'inference.json')
    data = work/'phase_assignments.jsonl.gz'
    if saved['binding'] != binding or saved['assignments'] != p.snapshot_file(data, True):
        raise ValueError('Population inference checkpoint binding or assignment digest differs')
    phase = {}
    with gzip.open(data, 'rt') as src:
        for line in src:
            (chrom, pos, ref, alts), gt, block = json.loads(line)
            phase[(chrom, pos, ref, tuple(alts))] = (tuple(gt), tuple(block))
    if len(phase) != saved['count']:
        raise ValueError('Population inference checkpoint assignment count differs')
    return phase, saved['detail']


def run(p, request, out, threads):
    r = p.resolve_calls(request)
    if threads < 1 or r['species'] not in ('human', 'chimp'):
        raise ValueError('Expected native human/chimp population task with positive threads')
    chrom, sample = r['chrom'], r['sample']
    native = p.native_manifest(r['reference_manifest'])
    if native['species'] != r['species'] or chrom not in native['lengths']:
        raise ValueError('Population request differs from native reference manifest')
    panel, hold = None, None
    try:
        panel = p.panel_binding(r, native)
    except p.PopulationHold as exc:
        hold = str(exc)
    def binding():
        return p.restart_binding(request, r, native, panel, hold, threads)
    initial = binding()
    work = out/'population_recovery'
    work.mkdir(exist_ok=True)
    p.dump(out/'request.json', r)
    with p.pysam.FastaFile(r['reference']) as ref:
        if dict(zip(ref.references, ref.lengths)) != native['lengths']:
            raise ValueError('Reference FASTA and manifest dictionaries differ')
    master, gvcf = source_files(p, request, r, work)
    p.records.header(master, sample)
    with p.pysam.VariantFile(str(master)) as vf:
        if vf.header.contigs[chrom].length != native['lengths'][chrom]:
            raise ValueError('Caller/header and native contig lengths differ')
    a = r.get('artifacts', {})
    args = SimpleNamespace(sample=sample, contig=chrom, reference=Path(r['reference']),
                           reference_manifest=Path(r['reference_manifest']), sex=r.get('sex', 'male'),
                           vcf=master, gvcf=gvcf, outdir=work, threads=threads,
                           bcftools=a.get('bcftools', 'bcftools'), aux_min_gq=20,
                           aux_min_mac=5 if r['species'] == 'human' else 1)
    if (work/'inference.json').is_file():
        phase, detail = restore_inference(p, work, initial)
        print('REUSE validated population inference checkpoint', flush=True)
    else:
        print('START chromosome population inference', sample, chrom, flush=True)
        commands = p.core.Commands(work/'commands.log')
        phase = {}
        detail = {'metrics': {}, 'held_reason': None}
        try:
            if hold:
                raise p.PopulationHold(hold)
            args.panel, detail['panel'] = p.prepare_panel(r, native, panel, work)
            units = p.core.read_units(args, native['lengths'][chrom])
            if not units:
                raise p.PopulationHold('no_qualified_diploid_population_units')
            phase, detail['metrics'] = p.infer(r, args, native, panel, units, work, commands)
            detail['population_status'] = 'phased' if phase else 'no_shared_phase'
        except p.PopulationHold as exc:
            detail.update(population_status='held', held_reason=str(exc))
        if hasattr(args, 'overlap_qc'):
            detail['metrics']['reference_confidence_overlaps'] = args.overlap_qc
        detail['commands'] = commands.commands
        if binding() != initial:
            raise ValueError('Population inputs changed during inference')
        save_inference(p, work, initial, phase, detail)

    print('START full caller record and genotype validation', sample, chrom, flush=True)
    ref = p.records.Reference(r['reference'], chrom)
    try:
        target = p.records.target_index(master, chrom, ref)
    finally:
        ref.file.close()
    dest = out/'population.vcf.gz'
    qc = p.emit(master, dest, chrom, sample, phase, target)
    receipt = {k: r[k] for k in ('sample', 'version', 'species', 'reference', 'reference_manifest', 'chrom', 'panel_model')}
    receipt.update(detail)
    receipt.update(schema='production_population_v1', status='complete', request=request, binding=initial,
                   reference_manifest_sha256=p.digest(r['reference_manifest']), validation=qc,
                   inputs={'caller': p.file_stamp(r['caller']), 'gvcf': p.file_stamp(r['gvcf']) if gvcf else None},
                   settings={'aux_min_gq': 20, 'aux_min_depth': 1, 'aux_min_mac': args.aux_min_mac,
                             'seed': 42 if r['species'] == 'chimp' else None, 'threads': threads,
                             'impute': False, 'overlap_policy': POLICY,
                             'map_policy': 'constant_1cM_per_Mb' if r['species']=='chimp' else 'qualified_native_human_maps'},
                   outputs={'population': str(dest), 'population_index': str(dest) + '.csi'})
    receipt['output_stamps'] = {k: p.snapshot_file(v, True) for k, v in receipt['outputs'].items()}
    if binding() != initial:
        raise ValueError('Population inputs changed before publication')
    p.dump(out/'population.json', receipt)
    p.dump(out/'artifact.json', receipt)
    return receipt


def execute(release, request_path, out, threads):
    release, out = Path(release).resolve(), Path(out).resolve()
    if Path(request_path).resolve() != out.parent/'request.json':
        raise ValueError('Expected the request beside its owned output directory')
    request = json.loads(Path(request_path).read_text())
    out.mkdir(parents=True, exist_ok=True)
    with (out/'population_recovery.lock').open('a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        task = {'engine': 'population', 'request': request, 'artifact': str(out/'artifact.json')}
        if validate(task, release, threads):
            print('REUSE validated completed population publication', flush=True)
            return json.loads(Path(task['artifact']).read_text())
        p = repaired_producer(release)
        try:
            return run(p, request, out, threads)
        except Exception as exc:
            p.dump(out/'population_recovery_failure.json', {'status':'failed', 'error':str(exc), 'type':type(exc).__name__})
            raise


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--release', type=Path, required=True)
    parser.add_argument('--request', type=Path, required=True)
    parser.add_argument('--out', type=Path, required=True)
    parser.add_argument('--threads', type=int, required=True)
    args = parser.parse_args()
    receipt = execute(args.release, args.request, args.out, args.threads)
    print(json.dumps({'status': receipt['status'], 'population_status': receipt['population_status'],
                      'artifact': str(args.out.resolve()/'artifact.json')}))
