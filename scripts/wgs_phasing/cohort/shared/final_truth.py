"""Compare *delivered* autosomal PS fields on the original matched assemblies.

The benchmark read-only phasing test isolates caller performance. This second
measurement instead uses the actual phase after read, population, auxiliary
and composition stages. Reuse the same assembly masks and pair denominators.
"""

from contextlib import ExitStack
from pathlib import Path

import verify_prod as qc
from verify_prod import report, study, truth

TASKS = [(d, c) for d, c in qc.TASKS if d in study.ASSEMBLIES]


def _observe(tab, chrom, a, b, mask):
    """Observe every phase-set change, then restrict the scored markers."""
    epochs, calls = {}, {}
    continuity = truth.Continuity()
    flank = qc.callers.FLANK + 500
    for fields, overlap in truth.with_overlap(tab.fetch(chrom, max(0, a - flank), b + flank)):
        v = truth.row(fields, 9)
        if v.pos < a or v.end > b:
            continue
        tags = dict(zip(fields[8].split(':'), fields[9].split(':')))
        if tags.get('PHS') in {'ASSEMBLY', 'ASSEMBLY_LINKED'}:
            raise ValueError(
                f'Assembly-derived phase invalidates independent scoring at {chrom} {v.pos+1}'
            )
        epoch = continuity.observe(v)
        if (
            overlap
            or not v.gt
            or not any(v.gt)
            or v.filt != 'PASS'
            or not mask.contains(v.pos, v.end)
            or truth._kind(v) is None
        ):
            continue
        k = truth._key(v)
        calls[k] = v
        if epoch and v.block and v.block.startswith('PS:'):
            epochs[k] = (epoch, v.gt)
    return calls, epochs


def _score(d, chrom, a, b, intervals, assembly, vcfs, master):
    mask, targets = truth._reference(assembly, chrom, a, b, intervals)
    calls, phases = {'assembly': targets}, {}
    for m, tab in vcfs.items():
        calls[m], phases[m] = _observe(tab, chrom, a, b, mask)
    if set(calls['gatk']) != set(_observe(master, chrom, a, b, mask)[0]):
        raise ValueError(f'{d} {chrom} {a} screened genotypes differ from the staged caller')
    links = truth._phase_counts(targets, phases, mask)
    for kind in truth.KINDS:
        allele_sets = {
            m: {k for k, v in sites.items() if truth._kind(v) == kind} for m, sites in calls.items()
        }
        hets = {m: {k for k in keys if k[-1] == (0, 1)} for m, keys in allele_sets.items()}
        ref, old = hets['assembly'], hets['dv']
        for m in vcfs:
            x = hets[m]
            yield dict(
                donor=d,
                chrom=chrom,
                start=a,
                end=b,
                kind=kind,
                method=m,
                callable_bp=study.screen.span(mask.rows),
                gained=len((x - old) & ref),
                lost=len((old - x) & ref),
                new_fp=len(x - old - ref),
                removed_fp=len(old - x - ref),
                **truth._metrics(ref, x, ''),
                **truth._metrics(allele_sets['assembly'], allele_sets[m], 'all_'),
                **links[kind, m],
            )


def run(row, chrom, out, threads, call, final):
    """Read indexed windows only. Do not create a VCF or run another phaser."""
    d = row['donor']
    if (d, chrom) not in TASKS or row['policy'] != 'STAGE_GATK_FULL':
        raise ValueError(f'No matched final assembly check scheduled for {d} {chrom}')
    p, _ = qc.panel.check(d, chrom)
    if (
        Path(row['baseline_for_comparison']).resolve() != p['baseline'].resolve()
        or len({Path(x).resolve() for x in (call['vcf'], final['vcf'], p['baseline'])}) != 3
    ):
        raise ValueError(f'{d} {chrom} requires distinct original, caller and final products')
    cores, masks = qc._plan(d, chrom)
    rows = []
    with ExitStack() as stack:
        assembly = truth._assembly_tabs(stack, p, chrom, d)
        old = truth._open(stack, p['baseline'], p['idx'], chrom, d)
        new = truth._open(stack, final['vcf'], final['csi'], chrom, d)
        idx = next(
            (
                str(call['vcf']) + ext
                for ext in ('.tbi', '.csi')
                if Path(str(call['vcf']) + ext).is_file()
            ),
            None,
        )
        if not idx:
            raise ValueError(f"Missing caller index for {call['vcf']}")
        master = truth._open(stack, call['vcf'], idx, chrom, d)
        for a, b in cores:
            rows.extend(_score(d, chrom, a, b, masks[a], assembly, {'dv': old, 'gatk': new}, master))
    result = dict(
        donor=d,
        chrom=chrom,
        cores=len(cores),
        truth=rows,
        phase_source='final_gather',
        requested=study.requested(('compare', d, chrom)),
        bp=sum(study.screen.span(x) for x in masks.values()),
    )
    qc._validate(d, chrom, result, fields=('truth',))
    return result


def _summary(rows, d):
    mat = report.index(report.assembly_summary(rows))
    a, b = mat[d, 'dv'], mat[d, 'gatk']
    pairs = report.totals(rows, ('method', 'kind'))['gatk', 'snp']
    delta = {k: report.delta(b[k], a[k]) for k in ('snp_f1', 'indel_f1', 'correct_links', 'link_error')}
    delta['error_on_shared_links'] = b['shared_error_change']
    return dict(
        original=a,
        staged=b,
        delta_pp=delta,
        shared=pairs['shared_linked'],
        shared_original_discordant=pairs['dv_shared_discordant'],
        shared_staged_discordant=pairs['shared_discordant'],
    )


def summarize(results):
    """Pool counts separately for each donor. No averaging over windows."""
    reasons, warnings, donors = [], [], {}
    answer = dict(
        passed=False,
        status='incomplete',
        reasons=reasons,
        warnings=warnings,
        donors=donors,
        scope='Final phase versus matched assemblies on the original 48 screened windows',
        definitions=dict(
            correct_links='Percent of eligible assembly SNP pairs linked correctly',
            link_error='Percent of linked assembly SNP pairs in discordant phase',
            delta_pp='Staged minus original, in percentage points',
            comparison='A whole-block reversal preserves relative orientation',
        ),
    )
    try:
        if set(results) != set(TASKS):
            reasons.append(
                f'Expected all 16 final assembly checks. Missing {sorted(set(TASKS) - set(results))}, '
                f'extra {list(set(results) - set(TASKS))}'
            )
            return answer
        for d, c in TASKS:
            if results[d, c]['phase_source'] != 'final_gather':
                raise ValueError(f'Expected final assembled phase for {d} {c}')
            qc._validate(d, c, results[d, c], fields=('truth',))
        for d in study.ASSEMBLIES:
            subset = {c: results[s, c] for s, c in TASKS if s == d}
            rows = [r for unit in subset.values() for r in unit['truth']]
            info = donors[d] = _summary(rows, d)
            info['windows'] = sum(unit['cores'] for unit in subset.values())
            info['chromosomes'] = {c: _summary(unit['truth'], d) for c, unit in subset.items()}
            if any(m['pairs'] == 0 or m['linked'] == 0 for m in (info['original'], info['staged'])):
                reasons.append(f'{d} requires eligible SNP pairs and observed final phase in both arms')
            if not info['shared']:
                reasons.append(f'{d} no shared final assembly links')
            for metric, change in info['delta_pp'].items():
                is_error = metric in ('link_error', 'error_on_shared_links')
                if change is None:
                    reasons.append(f'{d} no denominator for {metric}')
                elif change > 0 if is_error else change < 0:
                    reasons.append(f'{d} review {metric} change {change:+.5f} percentage points')
            for c, block in info['chromosomes'].items():
                shift = block['delta_pp']
                declines = [
                    k
                    for k, x in shift.items()
                    if x is not None
                    and (x > 0 if k in ('link_error', 'error_on_shared_links') else x < 0)
                ]
                if declines:
                    warnings.append(f"{d} {c} review {', '.join(declines)}")
        answer['status'] = 'review' if reasons else 'pass'
    except (ValueError, KeyError, IndexError, TypeError, ArithmeticError) as exc:
        reasons.append(f'Invalid final assembly results ({exc})')
    answer['passed'] = not reasons
    return answer
