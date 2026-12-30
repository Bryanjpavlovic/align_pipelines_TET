"""Inventory all four production sessions against their checkpoints and Slurm history."""
from collections import Counter, defaultdict
import csv
from datetime import datetime, timezone
from functools import lru_cache
import io
import json
import os
from pathlib import Path
import re
import tempfile
import zipfile

import accounting
import evidence
import reuse
import routing

ARMS = accounting.ARMS
DEFAULT_PROD = accounting.PRODUCTION
WORK = accounting.FINALIZATION
DONE = {'complete', 'held'}
ACTIVE = {'PENDING', 'RUNNING', 'SUSPENDED', 'COMPLETING', 'CONFIGURING', 'REQUEUED',
          'REQUEUE_HOLD', 'RESIZING', 'SIGNALING', 'STAGE_OUT'}
TERMINAL = {'COMPLETED', 'FAILED', 'OUT_OF_MEMORY', 'CANCELLED', 'TIMEOUT', 'NODE_FAIL',
            'BOOT_FAIL', 'DEADLINE', 'PREEMPTED', 'REVOKED', 'SPECIAL_EXIT'}
TASK_COLS = ('species','task','sample','contig','stage','workflow_state','current_job_id','slurm_state',
             'job_history','receipt_path','receipt_state','evidence_class','recovery_action','reuse_check',
             'reuse_reason','requested_memory','max_rss','suggested_retry_memory','required_dependencies',
             'optional_dependencies','root_blockers','workflow_error')
ATTEMPT_COLS = ('job_id','species','task','role','checkpoint_relation','accounting_instance',
                'job_name','allocation_state','batch_state','state','queue_state','oom','reason','exit_code',
                'elapsed','alloc_cpus','req_mem','max_rss','node_list','partition','submit','start','end',
                'source','log','allocation_state_raw','batch_exit_code','derived_exit_code','shared_job_log',
                'restarts','time_limit','steps')


def tsv(rows, columns):
    out = io.StringIO(newline='')
    w = csv.DictWriter(out, fieldnames=columns, delimiter='\t', lineterminator='\n', extrasaction='ignore')
    w.writeheader()
    for row in rows:
        w.writerow({key: json.dumps(v, ensure_ascii=False, separators=(',', ':'))
                    if isinstance(v, (list,dict,tuple)) else v for key,v in row.items()})
    return out.getvalue()


def normal(value):
    return str(value or '').upper().split(' ', 1)[0].rstrip('+')


def latest_attempt(task, history):
    uid = str(task.get('job_id') or '')
    if not uid:
        return {}
    matches = [a for a in history if str(a['job_id']) == uid]
    def chronological(a):
        instance = str(a.get('accounting_instance') or '1').split('/')[0]
        return (int(instance) if instance.isdigit() else 1, a.get('submit') or '', a.get('start') or '')
    return max(matches, key=chronological, default={})


def roots_for(tasks):
    @lru_cache(maxsize=None)
    def blocked(name):
        task = tasks[name]
        state = task['state']
        if state in DONE:
            return ()
        if state == 'failed' or task.get('ownership_conflict'):
            return (name,)
        if state not in {'pending', 'blocked'}:
            return ()
        required = list(task.get('deps') or [])
        if not task.get('allow_failed_optional'):
            required.extend(task.get('optional_deps') or [])
        endpoints = set()
        for d in required:
            if d not in tasks:
                endpoints.add('missing task ' + d)
            elif tasks[d].get('state') not in DONE:
                endpoints.update(blocked(d))
        return tuple(sorted(endpoints))
    return blocked


def memory_proposal(a):
    match = re.fullmatch(r'(\d+(?:\.\d+)?)([KMGT]?)([nc]?)', str(a.get('req_mem') or ''), re.I)
    if not match:
        return ''
    amount, unit, basis = match.groups()
    # Slurm reports unqualified sizes in MiB. Every production worker uses one node.
    amount = float(amount) * {'K':1/1048576, '':1/1024, 'M':1/1024, 'G':1, 'T':1024}[unit.upper()]
    if basis.lower() == 'c':
        try:
            amount *= int(a['alloc_cpus'])
        except (ValueError, KeyError, TypeError):
            return ''
    import math
    return f'{math.ceil(2 * amount)}G' if amount > 0 else ''


def decide(task, state, slurm, detail, reuse_status, failed_prereqs):
    kind = detail['classification']
    if task.get('ownership_conflict'):
        return 'resolve task ownership'
    if slurm in ACTIVE or state in {'watching','submitting'}:
        return 'track existing job or submission'
    if state in DONE:
        if kind in {'missing_receipt','receipt_unreadable'}:
            return 'inspect unavailable completion receipt'
        return 'retain recorded result'
    if state == 'blocked':
        return 'resume after prerequisites' if failed_prereqs else 'reconcile blocked state'
    if state == 'pending':
        return 'resume after prerequisites' if failed_prereqs else 'resume through controller'
    if state == 'submitted' and slurm not in TERMINAL:
        return 'resolve scheduler ownership'
    if reuse_status == 'validated':
        if slurm not in TERMINAL:
            return 'confirm terminal ownership of validated output'
        return 'adopt verified population output'
    if reuse_status == 'invalid':
        return 'resolve population output mismatch'
    if kind == 'population_optional_index_candidate' or reuse_status == 'unavailable':
        return 'verify existing population output'
    if kind == 'receipt_validation_candidate':
        return 'validate existing output'
    oom = detail.get('oom_evidence') or []
    current_logs = {row['path'] for row in detail.get('logs', []) if row.get('source') == 'slurm_job'}
    if slurm == 'OUT_OF_MEMORY' or any(src in current_logs or src in
            {'slurm_accounting','slurm_job_state','saved_error'} for src in oom):
        return 'retry with more memory'
    if oom:
        return 'review memory error in retained logs'
    if kind == 'storage_exhausted':
        return 'resolve storage error before retry'
    if kind == 'missing_input':
        return 'resolve missing input or program before retry'
    if kind == 'binding_conflict':
        return 'resolve input or output mismatch before retry'
    if slurm in {'PREEMPTED','NODE_FAIL','BOOT_FAIL','TIMEOUT','CANCELLED','DEADLINE','REVOKED'}:
        return 'review interruption and resume from checkpoint'
    return 'diagnose worker and retry'


def run(directory, production=DEFAULT_PROD, work=WORK, user=None):
    import getpass
    user = user or getpass.getuser()
    states, roots, warnings, mtimes = {}, {}, [], {}
    fingerprint = {}
    for num, arm in enumerate(ARMS,1):
        root = production / f'Session{num:02d}_{arm}'
        path = root/'state.json'
        roots[arm] = root
        try:
            with path.open('r') as fp:
                stat = os.fstat(fp.fileno())
                s = json.load(fp)
            if not isinstance(s.get('tasks'),dict) or not s['tasks'] or s.get('species') != arm:
                raise ValueError('no matching production task dictionary')
            states[arm] = s
            fingerprint[arm] = (stat.st_ino, stat.st_size, stat.st_mtime_ns)
            mtimes[arm] = datetime.fromtimestamp(stat.st_mtime,timezone.utc).isoformat()
        except (OSError, ValueError, KeyError, TypeError) as exc:
            warnings.append(f'{arm} checkpoint unavailable: {exc}')
    if not states:
        raise ValueError(f'No readable phasing checkpoints under {production}')
    print(f'Read {len(states)} species checkpoints. Looking up their Slurm attempts.', flush=True)
    attempts, notes = accounting.collect(production,work/'production_recovery',work/'erin_alias_repair',
                                         user=user, since='2026-12-10', states=states)
    warnings.extend(notes)
    routes = routing.discover()
    warnings.extend(routes['warnings'])
    by_task, by_id = defaultdict(list), defaultdict(list)
    for a in attempts:
        arm, name, job = a.get('species'), a.get('task'), str(a['job_id'])
        by_id[job].append(a)
        tasks = states.get(arm, {}).get('tasks', {})
        if name in tasks and a.get('role') == 'worker':
            by_task[(arm,name)].append(a)
            relation = 'current ID' if job == str(tasks[name].get('job_id') or '') else 'historical attempt'
        elif a.get('role') == 'controller':
            relation = 'current controller ID' if job == str(states.get(arm,{}).get('controller_job') or '') else 'historical controller'
        else:
            relation = 'job-level evidence only'
        a['checkpoint_relation'] = relation
    rows, issues = [], {}
    for arm, state in states.items():
        print(f"Inspecting {arm}: {len(state['tasks'])} tasks.",flush=True)
        failed_roots = roots_for(state['tasks'])
        for name, task in sorted(state['tasks'].items()):
            req = task.get('request') or {}
            jid = str(task.get('job_id') or '')
            history = by_task[(arm,name)]
            # A checkpoint job ID connects a task even when its worker log is missing.
            a = latest_attempt(task, history or [])
            if not a and jid:
                scoped = [a for a in by_id[jid] if a.get('species') in (None,'',arm)
                          and a.get('task') in (None,'',name)]
                a = latest_attempt(task, scoped)
            sched = normal(a.get('queue_state'))
            if sched not in ACTIVE:
                sched = normal(a.get('state') or a.get('allocation_state'))
            tstate = task.get('state', 'unknown')
            try:
                detail = evidence.inspect_task(roots[arm],name,task,sched,bool(a.get('oom')))
            except Exception as exc:
                detail = {'classification':'inspection_error', 'saved_error':str(task.get('error') or ''),
                          'receipt':{},'error':str(exc)}
            reuse_status, why = '', ''
            if (task.get('engine') == 'population' and tstate == 'failed' and
                    sched not in ACTIVE and not task.get('ownership_conflict') and
                    detail.get('receipt',{}).get('state') not in {'missing','absent'}):
                try:
                    expected = roots[arm]/'jobs'/name/'outputs'/'artifact.json'
                    actual = Path(task['artifact'])
                    if actual != expected or actual.resolve() != expected:
                        reuse_status, why = 'unavailable','Receipt path differs from the owned production output'
                    elif any(normal(r.get('queue_state')) in ACTIVE for r in history):
                        reuse_status, why = 'unavailable','Another owned attempt is still active'
                    else:
                        reuse_status, why = reuse.check_reuse(task,state)
                except Exception as exc:
                    reuse_status, why = 'unavailable', str(exc)
            try:
                blockers = failed_roots(name) if tstate in {'blocked','pending'} else ()
            except (RecursionError, KeyError, TypeError) as exc:
                blockers = ('dependency graph unresolved',)
                warnings.append(f'{arm}/{name}: {exc}')
            action = decide(task,tstate,sched,detail,reuse_status,blockers)
            if detail['classification'] == 'inspection_error':
                action = 'resolve inventory error'
            job_history = sorted({str(x['job_id']) for x in history} | ({jid} if jid else set()))
            receipt = detail.get('receipt') or {}
            rows.append(dict(species=arm,task=name,sample=req.get('sample',''),
                    contig=req.get('contig') or req.get('chrom',''),stage=req.get('operation') or req.get('kind') or task.get('engine'),
                    workflow_state=tstate,current_job_id=jid,slurm_state=sched,job_history=job_history,
                    receipt_path=task.get('artifact'),receipt_state=receipt.get('state'),
                    evidence_class=detail['classification'],recovery_action=action,reuse_check=reuse_status,
                    reuse_reason=why,requested_memory=a.get('req_mem'),max_rss=a.get('max_rss'),
                    suggested_retry_memory=memory_proposal(a) if action=='retry with more memory' else '',
                    required_dependencies=task.get('deps',[]),optional_dependencies=task.get('optional_deps',[]),
                    root_blockers=blockers,workflow_error=detail.get('saved_error')))
            if detail['classification'] != 'not_inspected' or tstate == 'failed':
                issues[arm+'/'+name] = detail
    for arm in states:
        try:
            st = (roots[arm]/'state.json').stat()
            if fingerprint[arm] != (st.st_ino, st.st_size, st.st_mtime_ns):
                warnings.append(f'{arm}: checkpoint changed during inventory; task rows describe the initial snapshot.')
        except OSError as exc:
            warnings.append(f'{arm} checkpoint after inventory: {exc}')
    stamp = datetime.now(timezone.utc).isoformat()
    lines = [f'Phasing recovery inventory   {stamp}', '',
             'Species     Planned  Failed  Blocked   OOM retries  Verified for adoption  Final donors complete']
    for arm in ARMS:
        if arm not in states:
            lines.append(f'{arm}: checkpoint unavailable')
            continue
        one = [r for r in rows if r['species'] == arm]
        stat = Counter(r['workflow_state'] for r in one)
        final = [r for r in one if r['task'].startswith('phase_final_')]
        nfinal = sum(r['workflow_state']=='complete' and r['recovery_action']=='retain recorded result' for r in final)
        lines.append(f"{arm:<11} {len(one):>7} {stat['failed']:>7} {stat['blocked']:>8} "
                     f"{sum(r['recovery_action']=='retry with more memory' for r in one):>13} "
                     f"{sum(r['reuse_check']=='validated' for r in one):>22} {nfinal}/{len(final):<3}")
    lines.extend(['', 'Current task decisions'])
    for action,n in Counter(r['recovery_action'] for r in rows).most_common():
        lines.append(f'  {n:5d}  {action}')
    failures = [a for a in attempts if normal(a.get('state')) in accounting.FAILURES]
    lines.extend(['', 'Unsuccessful Slurm attempts by role and state'])
    for (arm,role,code),n in sorted(Counter((a['species'],a['role'],a['state']) for a in failures).items()):
        lines.append(f'  {arm:<10} {role:<12} {code:<15} {n}')
    lines.extend(['', 'Live partition checks'])
    for node, rule in routes['routes'].items():
        lines.append(f"  {node}  {rule['partition']}  {rule['status']}  {rule['reason']}")
    lines.extend(['',f'Checkpoint tasks: {len(rows)}. Historical allocation records: {len(attempts)}.',
                  'attempts.tsv includes superseded attempts and controller jobs. tasks.tsv gives the current recovery decision.',
                  'The memory suggestion doubles the previous confirmed OOM allocation. It is an initial estimate.',
                  'Final donor counts use recorded final tasks and receipt presence. Population adoption counts use the producer reuse check.'])
    lines.append(f'Coverage notes: {len(warnings)}. See details.json for all notes and the timestamp of each checkpoint.')
    for warning in warnings[:5]:
        lines.append('  '+warning)
    control_logs = []
    for a in attempts:
        if not a.get('log') or a['role'] not in {'controller', 'repair', 'recovery'}:
            continue
        log = Path(a['log'])
        tail = []
        try:
            with log.open('rb') as f:
                size = os.fstat(f.fileno()).st_size
                f.seek(max(0,size-16000))
                text = f.read(16000).decode(errors='replace')
            for raw in text.splitlines():
                line = evidence.safe_error(raw)
                if line and re.search(r'failed|blocked|complete|held|adopt|unblock|defer|reconcil|controller|error', line, re.I):
                    tail.append(line)
        except OSError as exc:
            tail = [str(exc)]
        control_logs.append(dict(job=a['job_id'],role=a['role'],task=a['task'],path=str(log),tail=tail[-6:]))
    summary = '\n'.join(lines)+'\n'
    directory = Path(directory)
    destination = directory/'Tet_Phasing_Inventory_Result.zip'
    with tempfile.NamedTemporaryFile(dir=directory, prefix='.inventory-', suffix='.zip', delete=False) as f:
        temporary = Path(f.name)
    try:
        with zipfile.ZipFile(temporary,'w',zipfile.ZIP_DEFLATED) as archive:
            archive.writestr('summary.txt',summary)
            archive.writestr('tasks.tsv',tsv(rows,TASK_COLS))
            archive.writestr('attempts.tsv',tsv(attempts,ATTEMPT_COLS))
            archive.writestr('failed_attempts.tsv',tsv(failures,ATTEMPT_COLS))
            archive.writestr('recovery.tsv',tsv([r for r in rows if r['recovery_action'] != 'retain recorded result'],TASK_COLS))
            archive.writestr('details.json',json.dumps(dict(created=stamp,checkpoints=mtimes,notes=warnings,
                                                          routing=routes,task_evidence=issues,controllers_and_repairs=control_logs),indent=1))
        os.replace(temporary,destination)
    finally:
        temporary.unlink(missing_ok=True)
    print(summary,flush=True)
    print(f'Return {destination}',flush=True)
    return destination
