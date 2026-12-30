"""Frozen criterion for advancing the full-depth selective patch on Barney."""
from collections import defaultdict
import csv
import html
import json
import inputs
from score import METHODS, KINDS, BLOCK

DEPTHS = ('40','60','full')
NAMES = {'dv':'DeepVariant','gatk':'GATK','hybrid':'Combined'}
DSET = ('confirmation','development')
FIELDS = ('truth tp fp fn all_truth all_tp all_fp all_fn phase_pairs linked discordant '
          'gained lost new_fp removed_fp shared_linked shared_discordant dv_shared_discordant '
          'cross_block_pairs cross_block_linked cross_block_discordant difficult_truth difficult_tp '
          'difficult_fp difficult_fn outside_mask excluded_ambiguous callable_bp').split()


def pct(n,d):
    return 100*n/d if d else None


def fmt(x):
    return 'NA' if x is None else f'{x:.3f}'


def tsv(path, rows):
    with path.open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t',lineterminator='\n')
        writer.writeheader()
        for row in rows:
            writer.writerow({k:'NA' if v is None else round(v,6) if isinstance(v,float) else v
                              for k,v in row.items()})


def metric(rows):
    c = {k:sum(r[k] for r in rows) for k in FIELDS}
    for pre in ('','all_','difficult_'):
        tp,fp,fn = (c[pre+k] for k in ('tp','fp','fn'))
        c[pre+'recall_pct'] = pct(tp,tp+fn)
        c[pre+'support_pct'] = pct(tp,tp+fp)
        c[pre+'F1_pct'] = pct(2*tp,2*tp+fp+fn)
    c.update(correct_links=c['linked']-c['discordant'],
             discordance_pct=pct(c['discordant'],c['linked']),
             correct_link_yield_pct=pct(c['linked']-c['discordant'],c['phase_pairs']),
             new_support_pct=pct(c['gained'],c['gained']+c['new_fp']))
    return c


def audit(records):
    if len(records)!=len(inputs.CHROMS)*3 or {(r['chrom'],r['depth']) for r in records} != {
            (c,d) for c in inputs.CHROMS for d in DEPTHS}:
        raise ValueError('Missing or duplicate benchmark units')
    if len({json.dumps(r['versions'],sort_keys=True) for r in records})!=1:
        raise ValueError('Different tool versions across workers')
    baseline = {}
    for r in records:
        c,d = r['chrom'],r['depth']
        if r['comparison'] != ('confirmation' if c in inputs.HOLDOUT else 'development'):
            raise ValueError('Changed confirmation set')
        slots = {s for a,b in inputs.regions(c) for s in range(a,b,BLOCK)}
        blocks = {z['start']:z for z in r['blocks']}
        cells = {(z['start'],z['kind'],z['method']):z for z in r['scores']}
        if (set(blocks)!=slots or len(blocks)!=len(r['blocks']) or len(cells)!=len(r['scores'])
            or set(cells)!={(s,k,m) for s in slots for k in KINDS for m in METHODS}):
            raise ValueError('Incomplete scoring for '+c+' '+d)
        for (s,k,m), z in cells.items():
            if (z['chrom']!=c or z['end']!=s+BLOCK or
                    any(type(z[x]) is not int or z[x]<0 for x in FIELDS) or
                    any(z[p+'tp']+z[p+'fn']!=z[p+'truth'] for p in ('','all_','difficult_')) or
                    not 0<=z['discordant']<=z['linked']<=z['phase_pairs'] or
                    z['shared_linked']>z['linked']):
                raise ValueError('Invalid scoring counts')
            denom = (z['truth'],z['all_truth'],z['phase_pairs'],z['callable_bp'])
            if baseline.setdefault((c,s,k),denom)!=denom:
                raise ValueError('Assembly target denominator changed')
            dv = cells[s,k,'dv']
            if z['tp']-dv['tp']!=z['gained']-z['lost'] or z['fp']-dv['fp']!=z['new_fp']-z['removed_fp']:
                raise ValueError('Inconsistent paired comparison counts')
            if m=='hybrid' and (z['lost'] or z['removed_fp'] or
                    z['gained']+z['new_fp']>(blocks[s]['added'] if k=='snp' else 0)):
                raise ValueError('Unexpected changes in the combined call set')
        if any(z['added']>z['targets'] or z['end']!=s+BLOCK for s,z in blocks.items()):
            raise ValueError('Invalid target accounting')


def cost(r):
    blocks,t = r['blocks'],r['time']
    def bp(k):
        return sum(b-a for a,b in r[k])
    return dict(comparison=r['comparison'],chrom=r['chrom'],depth=r['depth'],node=r['node'],job=r['job'],
                measured_x=sum(z['depth_bases'] for z in blocks)/(BLOCK*len(blocks)),
                triggers=sum(z['targets'] for z in blocks),added=sum(z['added'] for z in blocks),
                hc_target_disagreements=sum(z['either_arm_disagrees'] for z in blocks),
                intervals=len(r['intervals']),selective_bp=bp('intervals'),comparator_bp=bp('full_intervals'),
                requested_pct=pct(bp('intervals'),bp('full_intervals')),
                dv_reused=r['metadata']['dv_reused'],dv_s=r['metadata']['dv_seconds'],
                sampling_s=r['metadata']['sampling_seconds'],plan_s=t['plan'],
                selective_s=t['selective'],gatk_s=t['gatk'],
                incremental_cpu_s=t['incremental_cpu_s'],gatk_cpu_s=t['gatk_cpu_s'],
                phase_dv_s=t['phase']['dv'],phase_gatk_s=t['phase']['gatk'],
                phase_combined_s=t['phase']['hybrid'],worker_s=t['worker'])


def decide(a, chroms, costs):
    """Tolerances in percentage points. Missing evidence cannot pass."""
    h,b = a['full','hybrid','snp'],a['full','dv','snp']
    checks = []
    def test(label,actual,limit,minimum=True):
        passed = actual is not None and (actual>=limit-1e-9 if minimum else actual<=limit+1e-9)
        checks.append(dict(check='PASS' if passed else 'FAIL',test=label,value=actual,
                           rule=('>=' if minimum else '<='),limit=limit))
    def delta(x,y):
        return x-y if x is not None and y is not None else None
    snps = [z for (d,m,k),z in a.items() if k=='snp']
    def best(field):
        v=[z[field] for z in snps]
        return None if None in v else max(v)
    wins = sum((delta(chroms[c,'hybrid']['F1_pct'],chroms[c,'dv']['F1_pct']) or 0)>0
               for c in inputs.HOLDOUT)
    test('Chromosomes with a higher SNP F1 than production',wins,len(inputs.HOLDOUT))
    test('SNP F1 improvement over production (pp)',delta(h['F1_pct'],b['F1_pct']),1.0)
    test('Gap to best SNP F1 across all nine comparisons (pp)',delta(best('F1_pct'),h['F1_pct']),0.5,False)
    test('Scorable new heterozygous SNPs',h['gained']+h['new_fp'],500)
    test('Assembly support for new calls (%)',h['new_support_pct'],99)
    test('Correctly linked SNP pairs gained',h['correct_links']-b['correct_links'],1)
    test('Gap to best correct SNP link yield (pp)',
         delta(best('correct_link_yield_pct'),h['correct_link_yield_pct']),1.0,False)
    test('Rise in discordance on common SNP links (pp)',
         pct(h['shared_discordant']-h['dv_shared_discordant'],h['shared_linked']),0.2,False)
    test('Rise in discordance on all linked SNP pairs (pp)',
         delta(h['discordance_pct'],b['discordance_pct']),0.2,False)
    indel, prior = a['full','hybrid','indel'],a['full','dv','indel']
    test('Correct indel link yield loss (pp)',
         delta(prior['correct_link_yield_pct'],indel['correct_link_yield_pct']),1,False)
    def ratio(x,y):
        return pct(sum(r[x] for r in costs),sum(r[y] for r in costs))
    test('Requested GATK bases relative to all windows (%)',ratio('selective_bp','comparator_bp'),50,False)
    test('Incremental CPU relative to all-window GATK (%)',ratio('incremental_cpu_s','gatk_cpu_s'),99,False)
    return checks


def build(records,out):
    audit(records)
    pooled = defaultdict(list)
    scores,regions,chrom_rows = [],[],[]
    by_chrom = {}
    for r in records:
        c,d,group = r['chrom'],r['depth'],r['comparison']
        for b in r['blocks']:
            regions.append(dict(comparison=group,depth=d,chrom=c,measured_x=b['depth_bases']/BLOCK,**b))
        here = defaultdict(list)
        for z in r['scores']:
            m,k = z['method'],z['kind']
            scores.append(dict(comparison=group,depth=d,**z))
            pooled[group,d,m,k].append(z)
            here[m,k].append(z)
        for (m,k),rows in here.items():
            summary = metric(rows)
            if d=='full' and k=='snp':
                by_chrom[c,m]=summary
            chrom_rows.append(dict(comparison=group,depth=d,chrom=c,method=m,kind=k,**summary))
    tsv(out/'blocks.tsv',scores)
    tsv(out/'routing.tsv',regions)
    tsv(out/'chromosomes.tsv',chrom_rows)
    summaries = [dict(comparison=g,depth=d,method=m,kind=k,**metric(pooled[g,d,m,k]))
                 for g in DSET for d in DEPTHS for m in METHODS for k in KINDS]
    tsv(out/'scores.tsv',summaries)
    costs = [cost(r) for r in records]
    tsv(out/'work.tsv',costs)
    (out/'run.json').write_text(json.dumps([{k:v for k,v in r.items() if k not in (
        'scores','blocks','intervals','full_intervals')} for r in records],indent=2)+'\n')
    for d in DEPTHS:
        (out/f'requested_{d}.bed').write_text(''.join(f"{r['chrom']}\t{x}\t{y}\n"
            for r in sorted(records,key=lambda z:inputs.CHROMS.index(z['chrom']))
            if r['depth']==d for x,y in r['intervals']))
    a = {(z['depth'],z['method'],z['kind']):z for z in summaries if z['comparison']=='confirmation'}
    measured = [r for r in costs if r['comparison']=='confirmation' and r['depth']=='full']
    checks = decide(a,by_chrom,measured)
    tsv(out/'criteria.tsv',checks)
    fail = [t for t in checks if t['check']=='FAIL']
    verdict = 'NO' if fail else 'YES'
    h,b = a['full','hybrid','snp'],a['full','dv','snp']
    msg = [verdict + ' | Advance full-depth selective GATK repair to a wider Barney test?',
           f"Confirmation SNP F1 {fmt(b['F1_pct'])}% to {fmt(h['F1_pct'])}%. "
           f"Correct phase links {b['correct_links']:,} to {h['correct_links']:,}.",
           f"New SNPs supported {h['gained']:,} of {h['gained']+h['new_fp']:,} scorable. "
           f"Requested bases {fmt(checks[-2]['value'])}%. CPU {fmt(checks[-1]['value'])}% of all-window GATK."]
    for field,name in [('F1_pct','SNP F1'),('correct_link_yield_pct','correct SNP link yield')]:
        observed = [(z[field],NAMES[m]+' '+(d+'x' if d!='full' else d))
                    for (d,m,k),z in a.items() if k=='snp' and z[field] is not None]
        if observed:
            top=max(v for v,_ in observed)
            msg.append('Highest '+name+' '+fmt(top)+'% with '+', '.join(n for v,n in observed if v==top)+'.')
    for t in fail:
        msg.append(f"FAIL  {t['test']}   {fmt(t['value'])}   required {t['rule']} {t['limit']}")
    msg.append('Keep production unchanged.' if fail else 'Advance on Barney only. Production stays unchanged.')
    (out/'DECISION.txt').write_text('\n'.join(msg)+'\n')
    render(out,a,checks,msg,verdict)


def render(out,a,checks,msg,verdict):
    """Offline report. All plotted percentages share 0 to 100 axes."""
    green = '#096252' if verdict=='YES' else '#9f3425'
    page = ['''<!doctype html><html lang="en"><meta charset="utf-8">
<title>Barney | Caller comparison</title>
<style>
body{max-width:1040px;margin:40px auto;padding:0 2em;color:#122f41;background:white;
font:16px/1.45 system-ui,sans-serif} h1,h2{letter-spacing:-.03em;line-height:1.2}
h2{margin:1.4em 0 .6em} small,p{color:#435a69}
table{width:100%;font-variant-numeric:tabular-nums;border-collapse:collapse;font-size:14px}
th,td{text-align:right;padding:.43em .6em;border-bottom:1px solid #dce3e7}
tr.group td{border-top:2px solid #9bb0ba} th{color:#435a69}
td:first-child,th:first-child{text-align:left} tr{break-inside:avoid}
b{font-variant-numeric:tabular-nums} h1{font-size:30px} strong{color:#096252}
.fail{color:#9f3425} .focus{background:#e5f6f2}
.bar{display:inline-block;width:85px;margin-right:.8em;background:#e4eaec;text-align:left}
.bar i{display:block;height:8px;background:#276a9d}
@media print{body{margin:0;font-size:11pt}table{font-size:10pt}h2{break-after:avoid}}
</style><body><small>C8861 &nbsp; / &nbsp; BARNEY &nbsp; / &nbsp; CONFIRMATION REGIONS</small>''',
            f'<h1 style="color:{green}">{html.escape(msg[0])}</h1>',
            '<p>'+html.escape(msg[1])+'<br>'+html.escape(msg[2])+'</p>']
    def cell(x):
        if x is None:
            return '<td>NA</td>'
        return f'<td><span class="bar"><i style="width:{x:.3f}%"></i></span>{fmt(x)}</td>'
    for kind,title in [('snp','SNPs'),('indel','Short indels')]:
        page.append(f'<h2>Heterozygous {title}</h2><table><thead><tr><th>Caller</th><th>Depth</th>'
                    '<th>Recall %</th><th>Support %</th><th>F1 %</th><th>Correct links %</th>'
                    '<th>Discordant / linked</th></tr></thead><tbody>')
        for d in DEPTHS:
            for m in METHODS:
                z = a[d,m,kind]
                css = 'focus' if d=='full' and m=='hybrid' else 'group' if m=='dv' else ''
                page.append(f'<tr class="{css}"><td>{NAMES[m]}</td><td>{d}</td>'
                            f'<td>{fmt(z["recall_pct"])}</td><td>{fmt(z["support_pct"])}</td>'
                            +cell(z['F1_pct'])+cell(z['correct_link_yield_pct'])
                            +f'<td>{z["discordant"]:,} / {z["linked"]:,}</td></tr>')
        page.append('</tbody></table>')
    page.append('''<p>Each row uses the same 18 windows and assembly comparison mask.
    Recall counts the fraction of assembly heterozygotes recovered. Support counts
    the fraction of calls matching the assembly. F1 is their harmonic mean.
    Correct links are correctly oriented read-backed pairs divided by all eligible assembly pairs.
    Bars span 0 to 100%. The combined method preserves every eligible DeepVariant genotype
    and adds only supported missing SNPs. Indel genotypes stay fixed.</p>
    <h2>Decision criteria</h2><p>All conditions must pass. A missing denominator fails that condition.
    Differences marked pp are percentage points.</p>
    <table><tr><th>Full-depth combined approach</th><th>Measured</th><th>Required</th><th>Result</th></tr>''')
    for t in checks:
        css='fail' if t['check']=='FAIL' else 'pass'
        page.append(f'<tr><td>{html.escape(t["test"])}</td><td>{fmt(t["value"])}</td>'
                    f'<td>{html.escape(t["rule"])} {t["limit"]}</td>'
                    f'<td><strong class="{css}">{t["check"]}</strong></td></tr>')
    page.append('''</table><p>Limited to Barney on these autosomal windows. Strict representation
    differences can count as disagreements. Phase scores describe the physical read comparison.
    The requested base count includes padding. Measured CPU excludes downstream phasing.
    See work.tsv for elapsed time and scores.tsv for development and confirmation results.</p></body></html>''')
    (out/'Barney.html').write_text('\n'.join(page))

