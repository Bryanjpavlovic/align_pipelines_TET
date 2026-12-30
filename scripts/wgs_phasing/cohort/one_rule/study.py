"""One fixed panel, three possible global autosomal policies."""

import os
import time
import panel
import screen

ASSEMBLIES = ('C8861', 'H20961')
HIGH = ('C40280', 'C3649')
REPEAT = ASSEMBLIES + HIGH
POLICIES = ('dv', 'gatk', 'cap')
TARGET = 40.0

# Indices into native autosomes. The two grids use disjoint windows on a shared chromosome.
# Each entry is main autosomes, withheld-read autosomes, cores per autosome, motivation.
DESIGN = {
    'C8861': (
        (0, 13, 7, 3, 5, 10, 1, 15),
        (),
        3,
        'Chimp assembly, high depth and known loss of heterozygotes',
    ),
    'H20961': (
        (0, 13, 7, 3, 5, 10, 1, 15),
        (),
        3,
        'Human assembly, protect existing genotype and phase accuracy',
    ),
    'C40280': (
        (0, 13, 7, 3, 5),
        (4, 9, 15),
        3,
        'Four sources, 38.58% missing among emitted autosomal records',
    ),
    'C3649': (
        (0, 13, 7),
        (4, 9),
        3,
        'Highest depth, 33.36% missing among balanced SNP records at DP 40 to 119',
    ),
    'C40670': ((0, 13), (13, 4), 2, 'Lower depth chimp, include native chromosome 15 for comparison'),
    'H27322': ((0, 13), (4,), 2, 'Lowest mean depth among included human donors'),
    'Chinobo': ((0, 13), (4,), 2, 'Hybrid with high heterozygosity on the bonobo reference'),
    'JOS3C1': ((0, 13), (4,), 2, 'Lowest mean depth in scope and only orangutan reference'),
}

if set(DESIGN) != set(panel.DONORS):
    raise RuntimeError('The study design and input inventory must match exactly.')


def plan():
    # Prioritize the larger assembly and high-depth jobs when assigning array indices.
    for d, (main, held, _, _) in DESIGN.items():
        chrom = panel.DONORS[d]['autosomes']
        for kind, indices in [('compare', main), ('holdout', held)]:
            for i in indices:
                yield kind, d, chrom[i]


TASKS = list(plan())


def requested(task):
    return DESIGN[task[1]][2]


def design_rows():
    for d, (main, held, n, reason) in DESIGN.items():
        info = panel.DONORS[d]
        yield dict(
            donor=d,
            mean_depth=info['mean'],
            role=reason,
            main_windows=len(main) * n,
            heldout_windows=len(held) * n,
            main_autosomes=','.join(info['autosomes'][i] for i in main),
            heldout_autosomes=','.join(info['autosomes'][i] for i in held),
        )


def needs_dv(task):
    kind, d, _ = task
    return kind == 'holdout' or panel.DONORS[d]['mean'] > TARGET or d in REPEAT


def inputs(task):
    return panel.paths(task[1], task[2])


def fractions(kind, mean):
    held = min(0.35, 12.0 / mean) if kind == 'holdout' else 0.0
    train = 1.0 - held
    cap = min(train, TARGET / mean)
    arms = {'train': (0.0, train)} if held else {}
    if held:
        arms['test'] = (train, 1.0)
    if cap < train:
        arms['cap'] = (0.0, cap)
    return train, cap, arms


def targets(p, chrom, a, b, mask):
    from cmp_alleles import with_overlap, row
    import pysam

    bins = [set(), set()]
    with pysam.TabixFile(str(p['baseline']), index=str(p['idx'])) as tab:
        for f, overlap in with_overlap(tab.fetch(chrom, max(0, a - 500), b + 500)):
            v = row(f, 9)
            if overlap or v.filt != 'NoCall' or v.gt is not None or v.raw_gt not in ('.', './.', '.|.'):
                continue
            if len(v.alleles) != 2 or any(x not in ('A', 'C', 'T', 'G') for x in v.alleles):
                continue
            if not mask.contains(v.pos, v.end):
                continue
            fm = dict(zip(f[8].split(':'), f[9].split(':')))
            ad = fm.get('AD', '').split(',')
            if not fm.get('DP', '').isdigit() or len(ad) != 2 or not all(k.isdigit() for k in ad):
                continue
            dp = int(fm['DP'])
            r, t = map(int, ad)
            if dp >= 40 and r + t > 0 and 0.3 <= t / (r + t) <= 0.7:
                bins[int(dp >= 120)].add((v.pos, *v.alleles))
    return bins


def compare_counts(d, chrom, p, cores, calls, masks):
    from cmp_alleles import Intervals

    for a, b in cores:
        mask = Intervals(masks[a])
        regular, extreme = targets(p, chrom, a, b, mask)
        for k in ('snp', 'indel'):
            sets = {
                m: {
                    key
                    for key, g in cs.items()
                    if g == (0, 1)
                    and (len(key[1]) == len(key[2]) == 1) == (k == 'snp')
                    and mask.contains(key[0], key[0] + len(key[1]))
                }
                for m, cs in calls.items()
            }
            base = sets['dv']
            for m, s in sets.items():
                r = dict(
                    donor=d,
                    chrom=chrom,
                    start=a,
                    end=b,
                    method=m,
                    kind=k,
                    hets=len(s),
                    baseline=len(base),
                    kept=len(s & base),
                    gained=len(s - base),
                    lost=len(base - s),
                )
                if k == 'snp':
                    r.update(
                        targets=len(regular),
                        rescued=len(regular & s),
                        high_targets=len(extreme),
                        high_rescued=len(extreme & s),
                    )
                yield r


def _cpu():
    t = os.times()
    return t.user + t.system + t.children_user + t.children_system


def run(task, work, threads):
    import truth, templates, callers

    kind, d, chrom = task
    p, length = panel.check(d, chrom)
    mean = panel.DONORS[d]['mean']
    train, cap, ranges = fractions(kind, mean)
    metrics = dict(
        experiment=kind,
        donor=d,
        chrom=chrom,
        mean=mean,
        train_fraction=train,
        cap_fraction=cap,
        requested=requested(task),
        timings=[],
        counts=[],
        truth=[],
        holdout=[],
        depth=[],
    )

    def folder(name):
        x = work / name
        x.mkdir()
        return x

    def timed(name, fn, *args):
        start = time.monotonic()
        cpu = _cpu()
        result = fn(*args)
        metrics['timings'].append(
            dict(
                donor=d,
                chrom=chrom,
                experiment=kind,
                step=name,
                wall_s=time.monotonic() - start,
                cpu_s=_cpu() - cpu,
            )
        )
        return result

    cores, masks, screening = timed(
        'select', screen.select, kind, d, chrom, length, p, work, requested(task)
    )
    metrics.update(
        screen=screening,
        cores=len(cores),
        bp=sum(screen.span(x) for x in masks.values()),
        masks={str(a): x for a, x in masks.items()},
    )
    print('Cores', cores, 'train fraction', train, 'cap fraction', cap, flush=True)
    if not cores:
        return metrics
    samples = (
        timed('split', templates.split, d, chrom, cores, p, folder('split'), threads, ranges)
        if ranges
        else {}
    )
    full = samples.get('train', p['bam'])
    for arm, bam in dict(full=full, **{k: v for k, v in samples.items() if k != 'train'}).items():
        vals = screen.coverage(bam, chrom, cores, work, 20)
        for (a, b), n in zip(cores, vals):
            metrics['depth'].append(
                dict(
                    experiment=kind,
                    donor=d,
                    chrom=chrom,
                    start=a,
                    end=b,
                    arm=arm,
                    mapq20_depth=n / (b - a),
                )
            )

    def fresh(name, bam):
        fn = callers.haplotype if name == 'gatk' else callers.deepvariant
        path = timed(name, fn, d, chrom, cores, p, bam, folder(name), threads)
        return callers.collect(d, chrom, cores, path, name != 'gatk')

    if kind == 'holdout':
        baseline = fresh('dv', full)
    else:
        baseline = callers.collect(d, chrom, cores, p['baseline'], True)
    calls = {
        'dv': baseline,
        'gatk': fresh('gatk', full),
        'cap': fresh('cap', samples['cap']) if 'cap' in samples else baseline,
    }
    if kind == 'holdout':
        metrics['holdout'] = timed(
            'read_check', templates.validate, d, chrom, cores, samples['test'], calls, masks
        )
    else:
        if d in REPEAT:
            calls['repeat'] = fresh('repeat', full)
        metrics['counts'] = list(compare_counts(d, chrom, p, cores, calls, masks))
        if d in ASSEMBLIES:
            vcfs, phases = timed(
                'phase',
                callers.phase_calls,
                d,
                chrom,
                length,
                cores,
                calls,
                p,
                folder('phase'),
                threads,
            )
            metrics['truth'] = [
                dict(r, donor=d) for r in truth.evaluate(d, chrom, cores, p, vcfs, phases, masks)
            ]
    return metrics


def usable(task, data):
    k, d, c = task
    if (data.get('experiment'), data.get('donor'), data.get('chrom')) != task:
        return False
    n = data['cores']
    if data.get('requested') != requested(task) or not 0 <= n <= requested(task):
        return False
    if not data['screen'] or n != sum(x['outcome'] == 'selected' for x in data['screen']):
        return False
    m = 3 + int(d in REPEAT)
    if len(data['counts']) != (2 * m * n if k == 'compare' else 0):
        return False
    if len(data['truth']) != (2 * m * n if k == 'compare' and d in ASSEMBLIES else 0):
        return False
    if len(data['holdout']) != (3 * n if k == 'holdout' else 0):
        return False
    return bool(data['timings']) and len(data['depth']) >= n and len(data['masks']) == n
