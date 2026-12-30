"""Read-only accounting of individual production allocations."""
import json
from pathlib import Path
import re
import shlex
import subprocess
from collections import defaultdict


ARMS = ('human', 'chimp', 'bonobo', 'orangutan')
ERIN_NAME = re.compile(r'erin_(prepare|reconcile)(?:_[A-Za-z0-9_-]+)?\Z')
PRODUCTION = Path('/mnt/beegfs/genomes_annotations/Tet_panel_Phasing/production')
FINALIZATION = Path('/mnt/beegfs/home/b/WGS_Phasing_Finalization')
RECOVERY = FINALIZATION / 'production_recovery'
ERIN = FINALIZATION / 'erin_alias_repair'
TOKEN = re.compile(r'phase_s0([1-4])_(ctrl_[a-f0-9]{14}|[a-f0-9]{18})\Z')
STAGE = re.compile(r'[A-Za-z0-9_][A-Za-z0-9_.-]*\Z')
WORKER_LOG = re.compile(r'([A-Za-z0-9_][A-Za-z0-9_.-]*)\.([1-9][0-9]*)\.log\Z')
AUX_LOG = re.compile(r'(prepare-(?:human|chimp|bonobo|orangutan)|prepare|reconcile|resume|retry)-([1-9][0-9]*)\.log\Z')
SUMMARY = ('JobIDRaw', 'JobName', 'State', 'Submit', 'WorkDir')
DETAIL = ('JobIDRaw', 'JobName', 'State', 'ExitCode', 'Elapsed', 'AllocCPUS', 'ReqMem',
          'MaxRSS', 'NodeList', 'Submit', 'Start', 'End', 'Partition')
EXTRA = ('Reason', 'DerivedExitCode', 'Timelimit', 'Restarts', 'SLUID')
FAILURES = {'FAILED', 'OUT_OF_MEMORY', 'CANCELLED', 'TIMEOUT', 'NODE_FAIL', 'BOOT_FAIL',
            'DEADLINE', 'PREEMPTED', 'REVOKED', 'SPECIAL_EXIT', 'LAUNCH_FAILED'}


def _command(args):
    result = subprocess.run(args, text=True, errors='replace', capture_output=True,
                            timeout=120, check=False)
    if result.returncode:
        message = result.stderr.strip().splitlines()
        raise RuntimeError(message[-1][:320] if message else f'exit {result.returncode}')
    return result.stdout


def _field_spec(fields):
    # parsable output normally ignores display widths. Avoid truncated states on older Slurm.
    widths = {'JobName': 180, 'State': 70, 'WorkDir': 1024, 'StdOut': 1024, 'Reason': 160}
    return ','.join(f'{f}%{widths[f]}' if f in widths else f for f in fields)


def _records(raw, fields, diagnostics, source):
    bad = 0
    for line in raw.splitlines():
        if not line.strip():
            continue
        parts = line.split('|', len(fields) - 1)
        if len(parts) != len(fields):
            bad += 1
            continue
        yield dict(zip(fields, (p.strip() for p in parts)))
    if bad:
        diagnostics.append(f'{source}: {bad} malformed rows skipped')


def normalized(value):
    return value.split()[0].rstrip('+').upper() if value and value.strip() else ''


def _read_json(path, diagnostics):
    try:
        with path.open() as handle:
            value = json.load(handle)
        if not isinstance(value, dict):
            raise ValueError('expected JSON object')
        return value
    except (ValueError, OSError) as exc:
        diagnostics.append(f'Cannot read {path}: {exc}')
        return {}


def _list(path, diagnostics, required=False):
    try:
        return list(path.iterdir())
    except FileNotFoundError:
        if required:
            diagnostics.append(f'Missing directory {path}')
    except OSError as exc:
        diagnostics.append(f'Cannot enumerate {path}: {exc}')
    return []


class _Index:
    def __init__(self, production, recovery, erin, diagnostics):
        self.arms = {arm: production / f'Session{i:02d}_{arm}' for i, arm in enumerate(ARMS, 1)}
        self.recovery = recovery
        self.erin = erin
        self.by_id = defaultdict(lambda: defaultdict(set))
        self.by_token = defaultdict(set)
        self.logs = {}
        self.root_only = {}
        self.diagnostics = diagnostics

    def record(self, identity, job, token, source, path=None):
        job = str(job or '')
        if re.fullmatch('[1-9][0-9]*', job):
            self.by_id[job][identity].add(source)
            if path is not None:
                self.logs[(job, identity)] = str(path)
        if isinstance(token, str) and TOKEN.fullmatch(token):
            self.by_token[token].add(identity)

    def stage(self, arm, name):
        return arm, name, 'controller' if name == 'controller' else 'worker'

    def checkpoint(self, arm, state, source):
        controller = self.stage(arm, 'controller')
        self.record(controller, state.get('controller_job'), None, source)
        intent = state.get('controller_intent') or {}
        if isinstance(intent, dict):
            self.record(controller, intent.get('job_id'), intent.get('submission_token'), source)
        tasks = state.get('tasks')
        if not isinstance(tasks, dict):
            self.diagnostics.append(f'{arm} {source}: missing or invalid tasks')
            return
        for name, task in tasks.items():
            if isinstance(task, dict) and STAGE.fullmatch(name):
                self.record(self.stage(arm, name), task.get('job_id'), task.get('submission_token'), source)

    def scan(self, states):
        for arm, root in self.arms.items():
            state = states.get(arm) if states is not None else None
            if state is None:
                state = _read_json(root / 'state.json', self.diagnostics)
            if state:
                self.checkpoint(arm, state, 'checkpoint')
            for path in _list(root, self.diagnostics):
                if path.name.startswith('state.') and path.name.endswith('.json'):
                    self.checkpoint(arm, _read_json(path, self.diagnostics), path.name)
            for path in _list(root / 'scheduler_intents', self.diagnostics):
                if path.suffix == '.json' and STAGE.fullmatch(path.stem):
                    event = _read_json(path, self.diagnostics)
                    self.record(self.stage(arm, path.stem), event.get('job_id'),
                                event.get('submission_token'), 'scheduler intent')
            for path in _list(root / 'logs', self.diagnostics, required=True):
                match = WORKER_LOG.fullmatch(path.name)
                if match:
                    self.record(self.stage(arm, match[1]), match[2], None, 'job log', path)
            for path in _list(root / 'scripts/phasing_runtime', self.diagnostics):
                if path.suffix == '.sbatch' and '.' in path.stem:
                    name, token = path.stem.rsplit('.', 1)
                    if STAGE.fullmatch(name) and TOKEN.fullmatch(token):
                        self.record(self.stage(arm, name), None, token, 'runtime script')
        for directory in (self.recovery, self.erin):
            entries = _list(directory, self.diagnostics, required=True)
            # Both launchers stage their run in a package-digest directory.
            paths = entries + [item for child in entries if re.fullmatch(r'[a-f0-9]{64}', child.name)
                               for item in _list(child, self.diagnostics)]
            for path in paths:
                match = AUX_LOG.fullmatch(path.name)
                if match:
                    identity = self.aux_identity(path, match[1])
                    if identity:
                        self.record(identity, match[2], None, 'job log', path)

    def aux_identity(self, path, name):
        if name.startswith('prepare-') and name[8:] in ARMS and self.recovery in path.parents:
            return (name[8:], 'prepare', 'recovery')
        if name in ('resume', 'retry') and self.recovery in path.parents:
            return ('all', 'resume', 'recovery')
        if name in ('prepare', 'reconcile') and self.erin in path.parents:
            return ('bonobo', name, 'repair')
        return None

    def path_identity(self, path, job, token):
        # Parse only paths issued as log outputs or submitted scripts.
        p = Path(path.replace('%j', job).replace('%A', job))
        if not p.is_absolute() or '..' in p.parts:
            return None
        for arm, root in self.arms.items():
            if p.parent == root / 'logs':
                match = WORKER_LOG.fullmatch(p.name)
                if match and match[2] == job:
                    return self.stage(arm, match[1]), str(p)
            elif p.parent == root / 'scripts' and p.suffix == '.sbatch' and STAGE.fullmatch(p.stem):
                return self.stage(arm, p.stem), ''
            elif p.parent == root / 'scripts/phasing_runtime' and token and p.name.endswith('.'+token+'.sbatch'):
                name = p.name[:-len('.'+token+'.sbatch')]
                if STAGE.fullmatch(name):
                    return self.stage(arm, name), ''
        match = AUX_LOG.fullmatch(p.name)
        name = match[1] if match and match[2] == job else ''
        if not name and p.suffix in ('.sh', '.sbatch'):
            name = p.stem
        identity = self.aux_identity(p, name)
        return (identity, str(p) if match else '') if identity else None

    def scheduler_identity(self, row):
        job, token = row.get('JobIDRaw', ''), row.get('JobName', '')
        if not re.fullmatch('[1-9][0-9]*', job):
            return
        match = TOKEN.fullmatch(token)
        if token.lower().startswith('seqdup'):
            if job in self.by_id:
                self.diagnostics.append(f'{job}: seqdup job name conflicts with local phasing ID; excluded')
                self.by_id.pop(job)
            self.root_only.pop(job, None)
            return
        for identity in self.by_token.get(token, ()):
            self.record(identity, job, None, 'submission token')
        # For the original submitter, session scripts and explicit --output live under the
        # session even when Slurm records ash/home or the recovery directory as WorkDir.
        paths = [row.get('StdOut', ''), row.get('Command', '')]
        line = row.get('SubmitLine', '')
        if line and line not in ('Unknown', 'None'):
            try:
                args = shlex.split(line)
            except ValueError:
                args = []
            if args:
                paths.append(args[-1])
            for i, arg in enumerate(args[:-1]):
                if arg in ('--output', '-o'):
                    paths.append(args[i+1])
            paths.extend(arg.partition('=')[2] for arg in args if arg.startswith('--output='))
        for path in filter(None, paths):
            found = self.path_identity(path, job, token)
            if found:
                identity, log = found
                if identity[2] in ('worker', 'controller') and (not match or
                        identity[0] != ARMS[int(match[1])-1] or
                        (identity[2] == 'controller') != match[2].startswith('ctrl_')):
                    continue
                self.record(identity, job, None, 'scheduler path', log or None)
        wd = Path(row.get('WorkDir', ''))
        if match and '..' not in wd.parts:
            arm = ARMS[int(match[1])-1]
            root = self.arms[arm]
            if wd == root or root in wd.parents or wd == self.recovery or self.recovery in wd.parents:
                name = 'controller' if match[2].startswith('ctrl_') else token
                self.root_only[job] = self.stage(arm, name)
        prep = re.fullmatch(r'phase_prep_(human|chimp|bonobo|orangutan)_[a-f0-9]{16}', token)
        if prep and self.recovery in wd.parents:
            self.record((prep[1], 'prepare', 'recovery'), job, token, 'production preparation')
        if token == 'tet_phase_resume' and (wd == self.recovery or self.recovery in wd.parents):
            self.record(('all', 'resume', 'recovery'), job, None, 'wrapper working directory')
        repair = ERIN_NAME.fullmatch(token)
        if repair and (wd == self.erin or self.erin in wd.parents):
            self.record(('bonobo', repair[1], 'repair'), job, None, 'Erin repair working directory')


def _peak_rss(rows):
    values = [r.get('MaxRSS') for r in rows if r.get('MaxRSS')]
    def kib(value):
        m = re.fullmatch(r'([0-9.]+)([KMGTPE]?)(?:i?B)?', value, re.I)
        if not m:
            return -1
        # Slurm prints unsuffixed numeric MaxRSS in KiB.
        try:
            return float(m[1]) * 1024 ** max(0, ' KMGTPE'.index(m[2].upper() or ' ') - 1)
        except ValueError:
            return -1
    return max(values, key=kib, default='')


def _instances(job, rows):
    # With --duplicates sacct emits an allocation followed by its steps for each
    # accounting instance. Retain the emitted boundaries instead of pooling RSS/OOM.
    groups = []
    for row in rows:
        if not groups or (row['JobIDRaw'] == job and any(r['JobIDRaw'] == job for r in groups[-1])):
            groups.append([])
        groups[-1].append(row)
    return groups or [[]]


def _assemble(index, summary, queue, details):
    attempts = []
    requeue_gaps = []
    for job in sorted(index.by_id, key=int):
        identities = index.by_id[job]
        if len(identities) != 1:
            index.diagnostics.append(f'{job}: conflicting local task identities {sorted(identities)}; excluded')
            continue
        identity, sources = next(iter(identities.items()))
        arm, name, role = identity
        groups = _instances(job, details.get(job, []))
        groups.sort(key=lambda rows: next(
            ((r.get('Submit') or '', r.get('Start') or '') for r in rows if r['JobIDRaw'] == job), ('', '')))
        for instance, rows in enumerate(groups, 1):
            alloc = next((r for r in rows if r['JobIDRaw'] == job), {})
            alloc = dict(summary.get(job, {}), **alloc)
            batch = next((r for r in rows if r['JobIDRaw'] == job+'.batch'), {})
            queue_row = queue.get(job, {}) if instance == len(groups) else {}
            alloc_state, batch_state = normalized(alloc.get('State')), normalized(batch.get('State'))
            states = [normalized(r.get('State')) for r in rows]
            oom = 'OUT_OF_MEMORY' in (states + [alloc_state])
            failure_step = next((s for s in states if s in FAILURES), '')
            effective = (('OUT_OF_MEMORY' if oom else '') or (alloc_state if alloc_state in FAILURES else '')
                         or failure_step or normalized(queue_row.get('State')) or alloc_state or batch_state or 'UNKNOWN')
            steps = [dict(r) for r in rows if r['JobIDRaw'] != job]
            log = index.logs.get((job, identity), '')
            if not log and role in ('worker', 'controller') and not TOKEN.fullmatch(name):
                log = str(index.arms[arm] / 'logs' / f'{name}.{job}.log')
            reason = next((v for v in (queue_row.get('Reason'), alloc.get('Reason'))
                           if v and v not in ('None', 'Unknown', '(null)')), '')
            restarts = alloc.get('Restarts') or ''
            if restarts.isdigit() and int(restarts) >= len(groups) and instance == len(groups):
                requeue_gaps.append(f"{job} ({restarts} restarts, {len(groups)} visible instances)")
            attempts.append(dict(accounting_instance=f'{instance}/{len(groups)}', restarts=alloc.get('Restarts', ''),
                                 shared_job_log=len(groups) > 1 or (restarts.isdigit() and int(restarts) > 0),
                                 sluid=alloc.get('SLUID', ''), allocation_state_raw=alloc.get('State', ''),
                                 job_id=job, species=arm, task=name, role=role, source=', '.join(sorted(sources)),
                                 log=log, state=effective, allocation_state=alloc_state, batch_state=batch_state,
                                 oom=oom, queue_state=normalized(queue_row.get('State')), reason=reason,
                                 exit_code=alloc.get('ExitCode', ''), batch_exit_code=batch.get('ExitCode', ''),
                                 derived_exit_code=alloc.get('DerivedExitCode', ''), elapsed=alloc.get('Elapsed', ''),
                                 alloc_cpus=alloc.get('AllocCPUS', ''), req_mem=alloc.get('ReqMem', ''),
                                 max_rss=_peak_rss(rows), node_list=alloc.get('NodeList', ''), steps=steps,
                                 submit=alloc.get('Submit', ''), start=alloc.get('Start', ''), end=alloc.get('End', ''),
                                 partition=alloc.get('Partition', ''), time_limit=alloc.get('Timelimit', ''),
                                 job_name=alloc.get('JobName') or queue_row.get('JobName', '')))
    if requeue_gaps:
        index.diagnostics.append('Some requeue instances are absent from accounting: ' + ', '.join(requeue_gaps))
    return attempts


def collect(production_root=PRODUCTION, recovery_root=RECOVERY, erin_root=ERIN, user='b',
            since='2026-12-10', states=None, run=_command):
    """Return (attempts, diagnostics). Read each allocation, including all its accounted steps."""
    diagnostics = []
    index = _Index(Path(production_root), Path(recovery_root), Path(erin_root), diagnostics)
    index.scan(states)
    base = ['sacct', '-n', '-P', '--duplicates', '-u', user, '-S', since]
    summary = {}
    queue = {}
    details = defaultdict(list)
    errors = (OSError, RuntimeError, subprocess.SubprocessError)
    try:
        available = set(run(['sacct', '--helpformat']).lower().split())
    except errors:
        available = set()
    fields = SUMMARY + tuple(f for f in ('StdOut', 'SubmitLine') if f.lower() in available)
    try:
        raw = run(base + ['-X', '-o', _field_spec(fields)])
        unbound = []
        for row in _records(raw, fields, diagnostics, 'allocation history'):
            job = row['JobIDRaw']
            index.scheduler_identity(row)
            if job in index.by_id or job in index.root_only:
                summary[job] = row
            elif (TOKEN.fullmatch(row['JobName']) or ERIN_NAME.fullmatch(row['JobName'])
                  or row['JobName'] == 'tet_phase_resume'):
                unbound.append(job)
    except errors as exc:
        diagnostics.append(f'User accounting discovery failed for {user} since {since}: {exc}')
        unbound = []
    try:
        qfields = ('JobIDRaw', 'State', 'JobName', 'WorkDir', 'Reason', 'Command')
        raw = run(['squeue', '-h', '-u', user, '-o', '%i|%T|%j|%Z|%r|%o'])
        for row in _records(raw, qfields, diagnostics, 'live queue'):
            job = row['JobIDRaw']
            index.scheduler_identity(row)
            if job in index.by_id or job in index.root_only:
                queue[job] = row
            elif (TOKEN.fullmatch(row['JobName']) or ERIN_NAME.fullmatch(row['JobName'])
                  or row['JobName'] == 'tet_phase_resume'):
                unbound.append(job)
    except errors as exc:
        diagnostics.append(f'Live queue unavailable: {exc}')
    missing_tasks = []
    for job, identity in index.root_only.items():
        if job not in index.by_id:
            index.record(identity, job, None, 'phasing token and run working directory')
            if TOKEN.fullmatch(identity[1]):
                missing_tasks.append(job)
    if missing_tasks:
        diagnostics.append('Run-owned jobs with no surviving task-name mapping (reported by token): '
                           + ', '.join(missing_tasks))
    unresolved = sorted(set(unbound) - index.by_id.keys())
    if unresolved:
        diagnostics.append('Phasing-named allocations without evidence linking them to these run roots '
                           f'({len(unresolved)}); excluded: ' + ', '.join(unresolved))
    fields = DETAIL + tuple(f for f in EXTRA if f.lower() in available)
    jobs = sorted(index.by_id, key=int)
    for i in range(0, len(jobs), 200):
        group = jobs[i:i+200]
        try:
            raw = run(base + ['-j', ','.join(group), '-o', _field_spec(fields)])
            for row in _records(raw, fields, diagnostics, 'allocation/step details'):
                job = row['JobIDRaw'].partition('.')[0]
                if job in index.by_id:
                    details[job].append(row)
        except errors as exc:
            diagnostics.append(f'Allocation/step detail failed for {len(group)} jobs ({group[0]}..{group[-1]}): {exc}')
    attempts = _assemble(index, summary, queue, details)
    missing = [r['job_id'] for r in attempts if not details.get(r['job_id'])]
    set_missing = set(missing)
    incomplete = [r['job_id'] for r in attempts if r['allocation_state'] in {'COMPLETED', 'FAILED', 'OUT_OF_MEMORY', 'TIMEOUT'}
                  and not r['batch_state'] and r['job_id'] not in set_missing]
    if incomplete:
        diagnostics.append(f'{len(incomplete)} terminal allocations have no .batch record; step-level OOM/RSS '
                           'may be unavailable: ' + ', '.join(incomplete))
    if missing:
        diagnostics.append(f'{len(missing)} owned jobs have no detailed accounting rows: ' + ', '.join(missing))
    return attempts, diagnostics
