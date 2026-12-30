"""Stage autosomal GATK calls, rephase and audit. Production is always read-only."""

import argparse
from collections import Counter
import datetime
import fcntl
import getpass
import hashlib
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

DEFAULT = Path('/mnt/beegfs/home/b/WGS_Phasing_Finalization/gatk_autosomes_20261216')
RESULT = 'Tet_GATK_Rollout_Results.zip'
CHAR = ('foreground_b', 'char')
PIKA = ('background_pika', 'pika')
import csv
import io
import traceback
import uuid

BASE = Path('/mnt/beegfs/genomes_annotations/Tet_panel_Phasing')
WORKER = 'autosomal-hc47-v1'
SRC = Path(__file__).resolve().parent
# Conservative per-array limits. Several independent groups can run at once.
CAPS = {
    'live': 1, 'pilot': 1, 'evaluate': 1, 'phase': 1, 'prepare': 1,
    'aux': 1, 'compose': 3, 'gather': 1, 'audit': 6, 'report': 1,
}
TIERS = {
    'live': (2, '24G'),
    'pilot': (8, '96G'),
    'evaluate': (1, '6G'),
    'phase': (8, '96G'),
    'prepare': (4, '48G'),
    'aux': (6, '48G'),
    'compose': (2, '24G'),
    'gather': (4, '32G'),
    'audit': (1, '8G'),
    'report': (1, '6G'),
}


def command(argv):
    res = subprocess.run(argv, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    if res.returncode:
        raise RuntimeError(str(argv) + ' ' + res.stderr.strip())
    if res.stderr.strip():
        print(res.stderr.strip(), file=sys.stderr)
    return res.stdout.strip()


def label(root):
    return 'tghc_' + hashlib.blake2s(str(root).encode(), digest_size=4).hexdigest() + '_'


def active(root):
    rows = command(
        ['squeue', '-r', '-h', '-t', 'all', '-u', getpass.getuser(), '-o', '%i|%j|%T|%P|%R|%Z']
    ).splitlines()
    terminal = {
        'COMPLETED',
        'FAILED',
        'CANCELLED',
        'TIMEOUT',
        'OUT_OF_MEMORY',
        'PREEMPTED',
        'BOOT_FAIL',
        'DEADLINE',
        'NODE_FAIL',
    }
    prefix = label(root)
    found = []
    for row in rows:
        fields = row.split('|')
        if len(fields) < 3:
            raise RuntimeError('Unexpected squeue output. No jobs submitted. ' + row[:160])
        if fields[1].startswith(prefix) and fields[2] not in terminal:
            found.append(row)
    return found


def walltime(value):
    if value.upper() in ('UNLIMITED', 'INFINITE'):
        return float('inf')
    days, sep, clock = value.partition('-')
    t = list(map(int, clock.split(':') if sep else days.split(':')))
    if len(t) > 3 or min(t) < 0:
        raise ValueError('Invalid time ' + value)
    if sep:
        t = [int(days)] + t + [0] * (3 - len(t))
    elif len(t) == 1:
        t = [0, 0, t[0], 0]
    else:
        t = [0] * (4 - len(t)) + t
    return sum(a * b for a, b in zip(t, (86400, 3600, 60, 1)))


def routing(args):
    allowed = {'idle', 'mixed', 'allocated', 'completing', 'planned', 'reserved'}
    live = set()
    for raw in command(['sinfo', '-h', '-N', '-o', '%N|%P|%a|%T']).splitlines():
        n, p, a, s = map(str.strip, raw.split('|'))
        if a.lower() == 'up' and s.lower().rstrip('+$') in allowed:
            live.add((p.rstrip('*'), n))
    conf = {}
    for line in command(['scontrol', '-o', 'show', 'partition']).splitlines():
        data = dict(v.split('=', 1) for v in line.split() if '=' in v)
        if data.get('PartitionName'):
            conf[data['PartitionName']] = data
    inherited = ''
    if any(
        c.get('PreemptMode', '').upper() == 'CLUSTER' for k, c in conf.items() if k == 'background_pika'
    ):
        config = command(['scontrol', 'show', 'config'])
        m = re.search(r'(?im)^\s*PreemptMode\s*=\s*(\S+)', config)
        if m:
            inherited = m.group(1).upper()
    requested = walltime(args.time)
    if requested <= 0:
        raise ValueError('Specify a positive wall time')

    def ok(p, n, bg=False):
        info = conf.get(p, {})
        mode = info.get('PreemptMode', '').upper()
        if mode == 'CLUSTER':
            mode = inherited
        return (
            (p, n) in live
            and info.get('State', '').upper() == 'UP'
            and (not bg or 'SUSPEND' in mode.split(','))
            and requested <= walltime(info.get('MaxTime', 'UNLIMITED'))
        )

    routes = []
    if ok('foreground_b', 'char'):
        routes.append(CHAR)
    if ok('background_pika', 'pika', True):
        routes.append(PIKA)
    if args.partition:
        routes = [r for r in routes if r[0] == args.partition]
    if args.node:
        routes = [r for r in routes if r[1] == args.node]
    if not routes:
        raise RuntimeError(
            'No eligible live route. Check sinfo and scontrol show partition. Use --time within MaxTime. Pika requires background_pika with SUSPEND.'
        )
    return routes


def load(path):
    return json.loads(path.read_bytes())


def atomic(path, data):
    with tempfile.NamedTemporaryFile(
        dir=path.parent, prefix='.' + path.name + '.', mode='w', delete=False
    ) as out:
        tmp = Path(out.name)
        try:
            json.dump(data, out, allow_nan=False)
            out.flush()
            os.fsync(out.fileno())
        except BaseException:
            tmp.unlink()
            raise
    os.replace(tmp, path)


def roster():
    cfg = load(SRC / 'roster.json')
    rows = cfg['rows']
    pairs = [tuple(x) for x in cfg['anchors']]
    if (
        len(rows) != 22
        or len(set(pairs)) != len(pairs)
        or len(pairs) != 28
        or Counter(x['species'] for x in rows.values()) != {'human': 11, 'chimp': 11}
        or set(rows) & {'H1', 'H9', 'KOLF', 'Chinobo', 'JOS3C1', 'CongoA4B'}
    ):
        raise ValueError('Wrong staging scope')
    for d, r in rows.items():
        chroms = r['native_autosomes'].split(',')
        if (
            r['policy'] != 'STAGE_GATK_FULL'
            or r['donor'] != d
            or len(set(chroms)) != (22 if r['species'] == 'human' else 23)
            or set(chroms) != set(r['lengths'])
            or set(chroms) & {'chrX', 'chrY', 'chrM', 'CM054457.2', 'CM054458.2'}
        ):
            raise ValueError('Wrong autosomes for ' + d)
    if any(c not in rows[d]['lengths'] for d, c in pairs):
        raise ValueError('Wrong verification plan')
    return rows, pairs


def chromosomes(r):
    return r['native_autosomes'].split(',')


def key(stage, d='', c=''):
    return '__'.join(x for x in (stage, d, c) if x)


def split(unit):
    return (unit.split('__') + ['', ''])[:3]


def proof(root, u):
    return root / 'units' / (u + '.json')


def needed(stage, data):
    if stage == 'call':
        yield from [data[k] for k in ('vcf', 'gvcf', 'vcf_index', 'gvcf_index')]
        for name in ('raw_vcf', 'raw_gvcf'):
            if name in data:
                yield data[name]
                yield data[name] + '.tbi'
        for path, stamp in data.get('input_stats', {}).items():
            if [size(path), Path(path).stat().st_mtime_ns] != stamp:
                raise ValueError('Changed caller input ' + str(path))
    if stage in ('phase', 'aux'):
        for k in (('read_artifact', 'population_artifact') if stage == 'phase' else tuple(data)):
            yield data[k]
            art = load(Path(data[k]))
            if art['status'] != 'complete':
                raise ValueError(data[k] + ' is incomplete')
            for role in (
                'reads',
                'population',
                'vcf',
                'phase_metrics',
                'reads_index',
                'population_index',
            ):
                if role in art['outputs']:
                    yield art['outputs'][role]
            if isinstance(art.get('index'), str):
                yield art['index']
    if stage == 'prepare':
        if 'prepared_hic' in data:
            yield data['prepared_hic']
        yield from data.get('family_specs', {}).values()
    if stage in ('compose', 'gather'):
        fields = ['vcf', 'csi', 'artifact'] + (
            ['summary', 'source_map']
            if stage == 'gather'
            else ['metrics', 'source_matches', 'receipt', 'block_decisions']
        )
        yield from [data[k] for k in fields]


def size(path):
    p = Path(path)
    if not p.is_file() or not os.access(p, os.R_OK) or not p.stat().st_size:
        raise ValueError('Missing or empty input ' + str(p))
    return p.stat().st_size


def files(stage, data):
    return {str(p): [size(p), Path(p).stat().st_mtime_ns] for p in needed(stage, data)}


def inspect_unit(root, unit, parents):
    try:
        record = load(proof(root, unit))
        if (
            record['unit'] != unit
            or record['schema'] != WORKER
            or record['parents'] != parents
            or not record['id']
            or not record['data']
        ):
            return None
        if record['files'] != files(split(unit)[0], record['data']):
            return None
        return record
    except (KeyError, TypeError, OSError, ValueError):
        return None


def jobs_for(rows, anchors, opt):
    # Each chain is one allocation with separate checkpoints between operations.
    batches, dependencies = [], {}

    def add(stage, d='', c='', deps=()):
        u = key(stage, d, c)
        dependencies[u] = list(dict.fromkeys(deps))
        return u

    def blocks(stage, group, chains):
        if chains:
            batches.append((stage, group, chains))

    def estimate(pair):
        d, c = pair
        return rows[d]['lengths'][c] * float(rows[d]['mean_autosomal_depth_x'])

    def first(d, c):
        a = add('call', d, c)
        return [a, add('verify', d, c, [a]), add('phase', d, c, [a])]

    pilot = [first(d, c) for d, c in sorted(anchors, key=estimate, reverse=True)]
    blocks('pilot', '', pilot)
    evaluate = add('evaluate', deps=[u for chain in pilot for u in chain])
    blocks('evaluate', '', [[evaluate]])
    if opt.through == 'pilot':
        return batches, dependencies
    final = [evaluate]
    select = opt.donors or list(rows)
    for use_aux in (True, False):
        ds = [d for d in select if bool(rows[d]['roles']) == use_aux]
        for start in range(0, len(ds), 4):
            group = ds[start : start + 4]
            name = ('a' if use_aux else 'b') + str(start // 4)
            pairs = [(d, c) for d in group for c in chromosomes(rows[d])]
            pairs.sort(key=estimate, reverse=True)
            todo = []
            for d, c in pairs:
                if (d, c) not in anchors:
                    a = add('call', d, c)
                    todo.append([a, add('phase', d, c, [a])])
            blocks('phase', name, todo)
            if opt.through == 'phase':
                continue

            def allchr(stage, d):
                return [key(stage, d, c) for c in chromosomes(rows[d])]

            if use_aux:
                blocks('prepare', name, [[add('prepare', d, deps=allchr('call', d))] for d in group])
                blocks(
                    'aux',
                    name,
                    [
                        [add('aux', d, c, [key('call', d, c), key('phase', d, c), key('prepare', d)])]
                        for d, c in pairs
                    ],
                )
            blocks(
                'compose',
                name,
                [
                    [
                        add(
                            'compose',
                            d,
                            c,
                            allchr('call', d)
                            + allchr('phase', d)
                            + (allchr('aux', d) if use_aux else []),
                        )
                    ]
                    for d, c in pairs
                ],
            )
            blocks('gather', name, [[add('gather', d, deps=allchr('compose', d))] for d in group])
            if opt.through == 'gather':
                continue
            blocks(
                'audit',
                name,
                [[add('audit', d, c, [key('call', d, c), key('gather', d)])] for d, c in pairs],
            )
            for d in group:
                for stage in ('gather', 'call', 'phase', 'audit'):
                    final.extend([key(stage, d)] if stage == 'gather' else allchr(stage, d))
    if opt.through == 'all' and len(select) == len(rows):
        blocks('report', '', [[add('report', deps=final)]])
    return batches, dependencies


def inventory(root, graph):
    done = {}
    if not (root / 'units').is_dir():
        return done
    for u, deps in graph.items():
        if all(p in done for p in deps):
            rec = inspect_unit(root, u, {p: done[p]['id'] for p in deps})
            if rec:
                done[u] = rec
    return done


def describe(root, graph, done):
    totals = Counter(split(x)[0] for x in graph)
    ok = Counter(split(x)[0] for x in done)
    print('Stage', root)
    recent = sorted((root / 'submissions').glob('run_*'))
    if recent:
        print('Latest logs', recent[-1] / 'logs')
        for p in sorted(recent[-1].glob('*live*/results.json')):
            info = load(p)
            if info.get('error'):
                print('Node check failed', p.parent.name, info['error'][:400])
    print(' | '.join(f'{k} {ok[k]}/{n}' for k, n in totals.items()))
    for name in ('evaluate', 'report'):
        if name in done:
            r = done[name]['data']
            print(r['decision'])
            for line in r['reasons'][:10]:
                print('STOP', line)
            if r['warnings']:
                print(len(r['warnings']), 'observations for review. See the results archive.')
    errors = [
        p for p in sorted((root / 'errors').glob('*.json')) if p.stem in graph and p.stem not in done
    ]
    for path in errors[:8]:
        print('Last error', path.stem, load(path)['error'][:400])
    if len(errors) > 8:
        print(len(errors) - 8, 'more errors in', root / 'errors')


def data_for(inputs, stage, d='', c=''):
    return inputs[key(stage, d, c)]['data']


def compute(u, rows, anchors, inputs, out, threads):
    s, d, c = split(u)
    row = rows.get(d)

    def get(stage):
        return data_for(inputs, stage, d, c)

    def group(stage):
        return {t: data_for(inputs, stage, d, t) for t in chromosomes(row)}

    if s == 'call':
        import gatk_call

        return gatk_call.run(row, c, out, threads)
    if s == 'verify':
        import verify_prod

        return verify_prod.run(row, c, out, threads, get('call'))
    if s == 'phase':
        import phase_prod

        return phase_prod.run(row, c, out, threads, get('call'))
    if s == 'evaluate':
        import verify_prod

        if set(verify_prod.TASKS) != set(anchors):
            raise ValueError('Incorrect prespecified comparison set')
        verdict = verify_prod.decide({p: data_for(inputs, 'verify', *p) for p in anchors})
        summaries = {key(*p): data_for(inputs, 'phase', *p) for p in anchors}
        verdict['phase'] = summaries
        verdict['calls'] = {key(*p): data_for(inputs, 'call', *p)['summary'] for p in anchors}
        if not all(
            x['auxiliary_reference_snps'] > 0 and x['population_phased'] > 0 and x['read_phased'] > 0
            for x in summaries.values()
        ):
            verdict['passed'] = False
            verdict['reasons'].append('Incomplete population, reference or read evidence')
        verdict['decision'] = (
            'PASS | Proceed with staging'
            if verdict['passed']
            else 'HOLD | First-batch verification failed'
        )
        return verdict
    if s in ('prepare', 'aux'):
        import aux_prod

        if sorted(row['roles']) != sorted(aux_prod.roles(row)):
            raise ValueError('Incorrect auxiliary role assignment for ' + d)
        if s == 'prepare':
            return aux_prod.prepare(row, out, threads, group('call'))
        return aux_prod.run(
            row, c, out, threads, get('call'), get('phase'), data_for(inputs, 'prepare', d)
        )
    if s in ('compose', 'gather'):
        import compose_prod

        if s == 'compose':
            return compose_prod.compose(
                row,
                c,
                out,
                threads,
                group('call'),
                group('phase'),
                group('aux') if row['roles'] else {},
            )
        return compose_prod.gather(row, out, threads, group('compose'))
    if s == 'audit':
        import final_qc

        final = data_for(inputs, 'gather', d)
        result = final_qc.run(row, c, out, threads, get('call'), final)
        if (d, c) in anchors and d in ('H20961', 'C8861'):
            import final_truth

            result['truth'] = final_truth.run(row, c, out, threads, get('call'), final)
        return result
    if s == 'report':
        import final_qc, final_truth

        results = {
            (donor, t): data_for(inputs, 'audit', donor, t)
            for donor, r in rows.items()
            for t in chromosomes(r)
        }
        summary = final_qc.summarize(results)
        if set(summary['donors']) != set(rows) or len(results) != 495:
            raise ValueError('Missing chromosomes or donors in final comparison')
        matched = final_truth.summarize(
            {p: results[p]['truth'] for p in anchors if p[0] in ('H20961', 'C8861')}
        )
        summary['matched'] = matched
        summary['warnings'].extend(matched['warnings'])
        summary['reasons'].extend(matched['reasons'])
        summary['passed'] = (
            summary['passed'] and matched['passed'] and data_for(inputs, 'evaluate')['passed']
        )
        summary['decision'] = (
            'STAGED | Final checks completed. Review before release.'
            if summary['passed']
            else 'HOLD | Review the final comparison. Keep the originals.'
        )
        return summary
    raise ValueError('Unknown stage ' + s)


def sheet(rows):
    io_buf = io.StringIO()
    fields = list(dict.fromkeys(k for row in rows for k in row if not isinstance(row[k], (dict, list))))
    w = csv.DictWriter(
        io_buf, delimiter='\t', lineterminator='\n', fieldnames=fields, extrasaction='ignore'
    )
    w.writeheader()
    w.writerows(rows)
    return io_buf.getvalue()


def export(root, rows, done, dest):
    # The bundle contains QC and paths, no alignments or VCF payloads.
    def record(name, value):
        z.writestr(name, json.dumps(value, indent=2, allow_nan=False) + '\n')

    with tempfile.NamedTemporaryFile(dir=dest.parent, delete=False) as f:
        temp = Path(f.name)
    try:
        with zipfile.ZipFile(temp, 'w', compression=zipfile.ZIP_DEFLATED) as z:
            status = 'INCOMPLETE | Inspect progress and logs.'
            if 'report' in done:
                r = data_for(done, 'report')
                status = r['decision']
                record('final.json', r)
                record('assembly.json', r['matched'])
                z.writestr('donors.tsv', sheet([dict(donor=d, **v) for d, v in r['donors'].items()]))
            if 'evaluate' in done:
                e = data_for(done, 'evaluate')
                record('first_batch.json', e)
                z.writestr('checks.tsv', sheet(e['checks']))
                if not e['passed']:
                    status = e['decision']
            z.writestr(
                'README.txt',
                status + '\nCandidates are staged autosomes only. No promotion or production changes.\n'
                'First-batch checks use frozen, screened benchmark windows. Assembly accuracy is measured only in the two matched donors.\n'
                'Final agreement against the prior calls measures change. See final.json for metric definitions, limitations and warnings.\n',
            )
            for s in ('audit', 'phase', 'call', 'verify', 'gather', 'aux', 'prepare'):
                section = {u: v['data'] for u, v in done.items() if split(u)[0] == s}
                if section:
                    record(s + '.json', section)
                    if s == 'audit':
                        z.writestr('chromosomes.tsv', sheet(list(section.values())))
            for d in rows:
                if key('gather', d) in done:
                    z.write(data_for(done, 'gather', d)['source_map'], 'sources/' + d + '.json')
            record('progress.json', {k: v['id'] for k, v in done.items()})
            for p in (root / 'errors').glob('*.json'):
                if p.stem not in done:
                    z.write(p, 'errors/' + p.name)
            for sub in sorted((root / 'submissions').glob('run_*'))[-3:]:
                for p in ('submitted.tsv', 'options.json', 'live0/results.json', 'live1/results.json',
                          'rx_live0/results.json', 'rx_live1/results.json'):
                    if (sub / p).is_file():
                        z.write(sub / p, sub.name + '/' + p)
        with zipfile.ZipFile(temp) as z:
            if z.testzip():
                raise RuntimeError('Corrupt results archive')
        os.replace(temp, dest)
    finally:
        temp.unlink(missing_ok=True)
    print('Results', dest)


def worker(manifest, index):
    sys.path[:0] = [str(SRC), str(SRC / 'legacy'), str(SRC / 'bench')]
    sub = manifest.parent
    root = sub.parent.parent
    rows, anchors = roster()
    entry = load(manifest)[index]
    threads = int(os.environ['SLURM_CPUS_PER_TASK'])
    if entry.get('full_audit_gate'):
        check_final(root, rows, anchors, entry)
    if entry.get('live'):
        import live_check

        check_dir = sub / manifest.stem
        check_dir.mkdir(exist_ok=True)
        try:
            atomic(
                check_dir / 'results.json',
                live_check.run(Path(tempfile.mkdtemp(dir=check_dir)), threads),
            )
        except Exception as exc:
            atomic(
                check_dir / 'results.json', dict(error=str(exc), trace=traceback.format_exc()[-6000:])
            )
            raise
        return
    if entry['gate']:
        if not load(proof(root, 'evaluate'))['data']['passed']:
            raise RuntimeError('First-batch decision has not passed')
    for u, deps in entry['chain']:
        stage, d, c = split(u)
        print('Starting', u, flush=True)
        fail = root / 'errors' / (u + '.json')
        out = None
        try:
            with (root / 'units' / (u + '.lock')).open('a') as lock:
                fcntl.flock(lock, fcntl.LOCK_EX)
                inputs = {p: load(proof(root, p)) for p in deps}
                for p, v in inputs.items():
                    if v['unit'] != p or v['schema'] != WORKER:
                        raise ValueError('Mismatched upstream unit ' + p)
                parents = {p: v['id'] for p, v in inputs.items()}
                rec = inspect_unit(root, u, parents)
                if not rec:
                    base = root / 'staged' / stage / d / c
                    base.mkdir(exist_ok=True, parents=True)
                    if base.is_symlink() or not base.resolve().is_relative_to(root.resolve()):
                        raise ValueError('Unsafe staging workspace ' + str(base))
                    if stage == 'call':
                        # The caller selects its heap by directory name. An interrupted
                        # pass can resume here. Stale receipts get an isolated attempt.
                        if proof(root, u).exists():
                            base = Path(tempfile.mkdtemp(prefix='attempt_', dir=base))
                        out = base / f'hc{threads}_heap64'
                        if out.is_symlink():
                            raise ValueError('Unsafe call workspace ' + str(out))
                        out.mkdir(exist_ok=True)
                    else:
                        out = Path(tempfile.mkdtemp(prefix='attempt_', dir=base))
                    print('Work', out, flush=True)
                    data = compute(u, rows, anchors, inputs, out, threads)
                    rec = dict(
                        schema=WORKER,
                        unit=u,
                        id=uuid.uuid4().hex,
                        parents=parents,
                        data=data,
                        files=files(stage, data),
                        job=os.getenv('SLURM_JOB_ID'),
                        sub=str(sub),
                    )
                    if stage == 'report':
                        export(root, rows, dict(inputs, report=rec), root / RESULT)
                    atomic(proof(root, u), rec)
                fail.unlink(missing_ok=True)
                if stage in ('evaluate', 'report'):
                    print(rec['data']['decision'], *rec['data']['reasons'], sep='\n')
                    if not rec['data']['passed']:
                        raise RuntimeError('Review required. Run harvest before continuing.')
                print('Complete', u, flush=True)
        except Exception as exc:
            atomic(
                fail,
                dict(
                    unit=u,
                    job=os.getenv('SLURM_JOB_ID'),
                    submission=str(sub),
                    work=str(out),
                    error=str(exc),
                    trace=traceback.format_exc()[-6000:],
                ),
            )
            raise


def prerequisites(rows, missing):
    bindings = load(SRC.parent / 'shared' / 'phase_bindings.json')
    for d in {split(u)[1] for u in missing} - {''}:
        row = rows[d]
        stages = {split(u)[0] for u in missing if split(u)[1] == d}
        if stages & {'call', 'phase', 'verify', 'compose', 'gather', 'aux', 'prepare', 'audit'}:
            size(row['native_fasta'])
            size(row['native_fasta'] + '.fai')
            size(row['reference_manifest'])
        if stages & {'verify', 'gather', 'audit'}:
            size(row['baseline_for_comparison'])
            size(row['baseline_for_comparison'] + '.csi')
        if stages & {'verify', 'call'}:
            size(row['input_donor_bam'])
            size(row['input_bam_index'])
        if 'phase' in stages:
            bam = Path(bindings['donors'][d]['evidence'])
            size(bam)
            if not any(
                p.is_file() and p.stat().st_size
                for p in (bam.with_suffix('.bai'), Path(str(bam) + '.bai'), Path(str(bam) + '.csi'))
            ):
                raise ValueError('Missing read phasing BAM index ' + str(bam))
        if 'gather' in stages:
            size(Path(row['jobs']) / ('phase_final_' + d) / 'outputs/artifact.json')
        if 'prepare' in stages:
            for role in row['roles']:
                name, leaf = (
                    ('hic_prepare_', 'prepared.json')
                    if role == 'HIC'
                    else ('family_spec_', 'family_spec.json')
                )
                size(Path(row['jobs']) / (name + d) / 'outputs' / leaf)


def resource(opt, stage):
    cpus, mem = TIERS[stage]
    if stage in ('pilot', 'phase'):
        return (opt.cpus or cpus, opt.mem or mem)
    return cpus, mem


def plan(batches, graph, done, routes):
    ids = {}
    live = {}
    for stage, group, chains in batches:
        chains = [[u for u in chain if u not in done] for chain in chains]
        todo = [chain for chain in chains if chain]
        for i, route in enumerate(routes):
            tasks = []
            deps = set()
            name = stage + group + str(i)
            gate = stage not in ('pilot', 'evaluate')
            if gate and 'evaluate' not in done:
                deps.add(ids['evaluate'])
            for chain in todo[i :: len(routes)]:
                entry = dict(gate=gate, chain=[[u, graph[u]] for u in chain])
                if any(split(u)[0] == 'call' for u in chain):
                    entry['heap64'] = True
                if stage == 'report':
                    entry['full_audit_gate'] = True
                tasks.append(entry)
                for u in chain:
                    for p in graph[u]:
                        if p not in done and p not in chain:
                            deps.add(ids[p])
                    ids[u] = name
            if tasks:
                if stage in ('pilot', 'phase') and any(
                    split(u)[0] == 'call' for job in tasks for u, _ in job['chain']
                ):
                    if route not in live:
                        live[route] = 'live' + str(i)
                        yield ('live', live[route], route, [dict(live=True, chain=[])], [])
                    deps.add(live[route])
                yield (stage, name, route, tasks, sorted(deps))


def script(sub, name, base, calling):
    q = shlex.quote
    checks = ''
    if calling:
        checks = r'''
module load gatk/4.7.0.0
for tool in java gatk whatshap samtools bcftools phase_common; do
    command -v "$tool" || { echo "Missing $tool" >&2; exit 1; }
done
gatk --java-options "-Xmx1g -XX:ActiveProcessorCount=1 -XX:-UsePerfData -Djava.io.tmpdir=$TMPDIR -Duser.home=$TMPDIR" --version 2>&1 | tee "$TMPDIR/version.txt"
grep -Eiq '^(the genome analysis toolkit|gatk).*v?4\.7\.0\.0([^0-9]|$)' "$TMPDIR/version.txt" || { echo 'Expected GATK 4.7.0.0' >&2; exit 1; }
'''
    return f'''#!/bin/bash
set -eo pipefail
umask 077
cd {q(str(sub))}
task_tmp="$(mktemp -d -- {q(str(sub/'tmp'/'worker.XXXXXXXXXX'))})"
readonly task_tmp
trap 'rm -rf -- "$task_tmp"' EXIT
trap 'exit 143' TERM
export TMPDIR="$task_tmp" TMP="$task_tmp" TEMP="$task_tmp"
export XDG_CACHE_HOME="$TMPDIR/cache" MPLCONFIGDIR="$TMPDIR/mpl" MPLBACKEND=Agg
export PYTHONDONTWRITEBYTECODE=1 PYTHONNOUSERSITE=1 PYTHONUNBUFFERED=1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
unset PYTHONPATH PYTHONHOME
module purge
module load miniforge/3 phasing/1.0
{checks}
module list 2>&1
command -v python3
export TET_PANEL_ROOT={q(str(base))}
python3 -c 'import pysam; print(pysam.__version__)'
python3 {q(str(sub/'src'/'driver.py'))} _task {q(str(sub/(name+'.json')))} "${{SLURM_ARRAY_TASK_ID:-0}}"
'''


def stage_package(sub):
    sys.path.insert(0, str(SRC.parent / 'shared'))
    try:
        from stage_workers import stage
        stage(SRC, sub / 'src', 'gatk')
    finally:
        sys.path.pop(0)


def check_final(root, rows, anchors, entry):
    # A waiting job may be released by a cancellation. Require actual
    # success receipts and the correct parent IDs before running the report.
    _, graph = jobs_for(rows, anchors, argparse.Namespace(through='all', donors=None))
    chain = entry['chain']
    if (len(chain) != 1 or chain[0][0] != 'report'
            or sorted(chain[0][1]) != sorted(graph['report'])):
        raise ValueError('Expected full report inputs')
    verified = inventory(root, graph)
    missing = [u for u in graph if u != 'report' and u not in verified]
    if missing or not data_for(verified, 'evaluate').get('passed'):
        print('Report blocked. Missing by stage', dict(Counter(split(u)[0] for u in missing)))
        raise RuntimeError('Incomplete rollout. Check status. First missing units ' +
                           ', '.join(missing[:8]))


def cap_for(stage, opt):
    limit = CAPS[stage]
    return min(limit, opt.max_concurrent) if opt.max_concurrent else limit


def launch(opt, rows, missing, plans):
    root = opt.out
    sub = Path(
        tempfile.mkdtemp(
            prefix=datetime.datetime.now().strftime('run_%Y%m%d_%H%M%S_'), dir=root / 'submissions'
        )
    )
    (sub / 'logs').mkdir()
    (sub / 'tmp').mkdir()
    stage_package(sub)
    atomic(sub / 'options.json', dict(vars(opt), out=str(root), inputs=str(BASE)))
    print('Inputs', BASE, '\nScope', opt.through, ', '.join(opt.donors or rows), '\nLogs', sub / 'logs')
    print(
        len(missing),
        'remaining steps in',
        sum(len(p[3]) for p in plans),
        'allocations including live format tests',
    )
    print('Time', opt.time, 'per-array caps',
          {s: cap_for(s, opt) for s, _, _, tasks, _ in plans if len(tasks) > 1})
    print('Dependent work runs only after a passing first-batch decision. Production stays read-only.')
    for stage, name, route, tasks, deps in plans:
        atomic(sub / (name + '.json'), tasks)
        batch = sub / (name + '.sbatch')
        batch.write_text(script(sub, name, BASE, stage in {'live', 'pilot', 'phase'}))
        command(['bash', '-n', str(batch)])
    jobids = {}
    for stage, name, (part, node), tasks, deps in plans:
        n = len(tasks)
        log = str(sub / 'logs' / (name + ('-%A_%a.log' if n > 1 else '-%j.log')))
        cpu, mem = resource(opt, stage)
        argv = [
            'sbatch',
            '--parsable',
            '--nodes=1',
            '--ntasks=1',
            '--cpus-per-task=' + str(cpu),
            '--mem=' + mem,
            '--time=' + opt.time,
            '--partition=' + part,
            '--nodelist=' + node,
            '--chdir=' + str(sub),
            '--job-name=' + label(root) + name,
            '--output=' + log,
            '--error=' + log,
        ]
        if n > 1:
            argv.append(f'--array=0-{n - 1}%{cap_for(stage, opt)}')
        if deps:
            argv += [
                '--kill-on-invalid-dep=yes',
                '--dependency=afterok:' + ':'.join(jobids[k] for k in deps),
            ]
        jid = command(argv + [str(sub / (name + '.sbatch'))]).split(';')[0]
        if not jid.isdigit():
            raise RuntimeError('Unexpected sbatch response ' + jid)
        jobids[name] = jid
        with (sub / 'submitted.tsv').open('a') as fh:
            print(name, jid, part, node, log, ','.join(deps), sep='\t', file=fh)
        print(name, 'job', jid, n, 'task(s)', cpu, 'CPU', mem, part, '/', node, flush=True)
    print('Results when staged', root / RESULT)


def show_queue(queue):
    bystate = Counter()
    for line in queue:
        fields = line.split('|')
        bystate[fields[2], fields[3]] += 1
    for (state, part), n in bystate.items():
        print(part, state, n)
    examples = [l for l in queue if '|SUSPENDED|' in l or 'DependencyNeverSatisfied' in l]
    for line in examples[:12]:
        print(line)


def run(opt):
    rows, anchors = roster()
    root = opt.out = opt.out.expanduser().resolve()
    if opt.donors and (len(set(opt.donors)) != len(opt.donors) or set(opt.donors) - set(rows)):
        raise ValueError('Select unique, eligible donors only')
    if opt.max_concurrent < 0 or (opt.cpus is not None and opt.cpus < 1) or walltime(opt.time) <= 0:
        raise ValueError('Invalid resource request')
    if opt.mem:
        match = re.fullmatch(r'([1-9]\d*)([KMGT]?)', opt.mem.upper())
        if not match:
            raise ValueError('Invalid memory request')
        unit = match[2] or 'M'
        if int(match[1]) * 1024 ** 'KMGT'.index(unit) < 96 * 1024 ** 2:
            raise ValueError('The 64 GiB caller heap profile needs a 96G or larger allocation')
    if DEFAULT.parent.resolve() not in root.parents or any(
        part.isspace() or part in '%\n' for part in str(root)
    ):
        raise ValueError('Use a new staging directory under ' + str(DEFAULT.parent))
    batches, graph = jobs_for(rows, anchors, opt)
    if opt.action == 'launch' and not shutil.which('sbatch'):
        raise RuntimeError('Run launch on ash with Slurm commands and the shared BeeGFS mounted.')
    if opt.action != 'launch':
        done = inventory(root, graph)
        describe(root, graph, done)
        queue = active(root) if shutil.which('squeue') else []
        show_queue(queue)
        if queue:
            print('Workflow active. No duplicate jobs submitted.')
        elif len(done) != len(graph):
            print('Incomplete. Check the last submission logs before attempting recovery.')
        if opt.action == 'harvest':
            if not root.is_dir():
                raise ValueError('No staging directory yet')
            name = RESULT if 'report' in done else RESULT.replace('Results', 'Diagnostics')
            export(root, rows, done, root / name)
            target = Path.home() / name
            if target != root / name:
                if target.exists() and not target.is_file():
                    raise ValueError('Invalid destination ' + str(target))
                with tempfile.NamedTemporaryFile(dir=target.parent, delete=False) as tmp:
                    with (root / name).open('rb') as src:
                        shutil.copyfileobj(src, tmp)
                os.replace(tmp.name, target)
            print('Return', target)
        return done
    new = not root.exists()
    if new:
        prerequisites(rows, graph)
        root.mkdir(parents=True, exist_ok=True)
    if any(root.iterdir()) and not (root / '.gatk-autosomes.lock').is_file():
        raise ValueError('Use an empty output root or an existing GATK staging directory')
    with (root / '.gatk-autosomes.lock').open('a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        queue = active(root)
        if queue:
            show_queue(queue)
            print('Workflow active. No duplicate jobs submitted.')
            return
        done = inventory(root, graph)
        describe(root, graph, done)
        if 'evaluate' in done and not data_for(done, 'evaluate')['passed']:
            raise ValueError('First-batch decision on hold. Run harvest for the comparison.')
        missing = set(graph) - set(done)
        if not missing:
            print('Selected work is complete. Run harvest for results.')
            return
        if not new:
            prerequisites(rows, missing)
        routes = routing(opt)
        plans = list(plan(batches, graph, done, routes))
        for folder in ('units', 'staged', 'errors', 'submissions'):
            p = root / folder
            if p.is_symlink():
                raise ValueError('Expected a real staging directory ' + str(p))
            p.mkdir(exist_ok=True)
        launch(opt, rows, missing, plans)


def main():
    os.umask(0o077)
    if sys.argv[1:2] == ['_task']:
        worker(Path(sys.argv[2]).resolve(), int(sys.argv[3]))
        return
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('action', choices=('launch', 'status', 'harvest'), nargs='?', default='status')
    ap.add_argument('--through', choices=('pilot', 'phase', 'gather', 'all'), default='all')
    ap.add_argument('--donors', nargs='+', help='Limit work after the required six-donor first batch')
    ap.add_argument('--out', type=Path, default=DEFAULT)
    ap.add_argument('--node', '--nodelist', choices=('pika', 'char'))
    ap.add_argument('--partition', choices=('background_pika', 'foreground_b'))
    ap.add_argument('--max-concurrent', type=int, default=0, help='Tighten stage caps per array. Zero keeps defaults of 1, 3 for compose, 6 for audit.')
    ap.add_argument(
        '--cpus', type=int, help='CPUs per chromosome calling and read/population phase worker'
    )
    ap.add_argument('--mem', help='Memory per chromosome worker (default 96G, minimum 96G)')
    ap.add_argument('--time', default='7-00:00:00')
    try:
        run(ap.parse_args())
    except (OSError, RuntimeError, ValueError, KeyError) as exc:
        raise SystemExit('STOP ' + str(exc))


if __name__ == '__main__':
    main()
