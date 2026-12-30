"""C40280 panel sensitivity. Freeze Western-15, test the qualified Western+Kevin
reference with the same production inference helpers. The output is research
QC only. No change to deployment policy, source identities or donor products.
"""
import csv
import hashlib
import json
import shutil
import sys
import tempfile
from itertools import zip_longest
from pathlib import Path
from types import SimpleNamespace

ROOT = Path('/mnt/beegfs/genomes_annotations/Tet_panel_Phasing')
DEPLOYMENT = 'dd03ea8f6a32b1782d4f859def6bd34d70e658f923a6f52f16cce4138601f12b'
W15 = ('PR01227 PR01223 PR00512 PR01225 PR01228 PR01100 AG18357_3 AG18358_4 '
       'AG18354_5 AG18359_7 AG18355_8 AG18353_9 AG18361_10 AG18360_11 AG06939_13').split()
PLUS = W15 + ['AG16618_12']
SETTINGS = dict(aux_min_depth=1, aux_min_mac=1, aux_min_gq=20, impute=False,
                map_policy='constant_1cM_per_Mb', seed=42, threads=8)
HASHES = {
    'population': 'fe7ed9f9b696c8f5448a4b05cbc7a9acb83cfbd6e96313ce1c0c5cdcb1839e1c',
    'helpers': '28c8ecbd80d283d233c5ddf18190e908343eb3a0c0ff516f7fb064547b0600e3',
    'records': '143130a3b0bd3583fae66017a89c9075cbe049ba0ea2a6f82baf6ccf6a6cd83a',
    'jar': '7319f4af9638be05c18dcc1bfb8fb41a58a09293507ebf0d54617d0e40df5a70',
}


def ensure(test, message):
    if not test:
        raise ValueError('C40280 panel sensitivity: ' + message)


def paths(chrom):
    jobs = ROOT/'production/Session02_chimp/jobs'
    ref = ROOT/'resources/references/chimp'
    code = ROOT/'deployments/wgs_phasing'/DEPLOYMENT/'code'
    support = code/'population_support'
    base = jobs/f'population_C40280_{chrom}/outputs'
    reads = jobs/f'read_C40280_{chrom}/outputs'
    call = jobs/f'call_C40280_{chrom}/outputs'
    files = dict(reference=ref/'reference.fa', fai=ref/'reference.fa.fai',
                 manifest=ref/'reference_manifest.json', population=code/'production_population.py',
                 helpers=support/'phase_helpers.py', records=support/'records.py',
                 jar=support/'beagle/beagle.27Feb25.75f.jar',
                 baseline=base/'population.vcf.gz', west_receipt=base/'artifact.json',
                 plus_receipt=jobs/f'population_C8861_{chrom}/outputs/artifact.json',
                 reads=reads/f'products/C40280.{chrom}.reads.vcf.gz', read_receipt=reads/'artifact.json',
                 caller=call/f'work/C40280.{chrom}.normalized.vcf.gz',
                 gvcf=call/f'work/C40280.{chrom}.g.vcf.gz', call_receipt=call/'artifact.json')
    for arm, panel in [('west', 'western'), ('plus', 'western_kevin')]:
        p = ROOT/'resources/panels/chimp'/panel/chrom
        files[arm+'_panel'] = p/'panel.vcf.gz'
        files[arm+'_meta'] = p/'panel.json'
        files[arm+'_index'] = p/'panel.vcf.gz.csi'
    return files


def sha(path):
    h = hashlib.sha256()
    with path.open('rb') as stream:
        for data in iter(lambda: stream.read(1 << 20), b''):
            h.update(data)
    return h.hexdigest()


def producer(files):
    for k, expected in HASHES.items():
        ensure(sha(files[k]) == expected, 'frozen deployment changed: '+k)
    sys.dont_write_bytecode = True
    sys.path.insert(0, str(files['population'].parent))
    try:
        import production_population as p
    finally:
        sys.path.pop(0)
    for label, module in [('population', p), ('helpers', p.core), ('records', p.records)]:
        ensure(Path(module.__file__).resolve() == files[label].resolve(), 'unexpected imported '+label)
    return p


def check_stamp(path, entry):
    st = path.stat()
    ensure(entry['path'] == str(path) and entry['bytes'] == st.st_size and entry['mtime_ns'] == st.st_mtime_ns,
           'file differs from production receipt: '+str(path))
    if 'sha256' in entry:
        ensure(sha(path) == entry['sha256'], 'digest mismatch: '+str(path))


def verify(p, f, chrom):
    w, k, r = [p.load(f[key+'_receipt']) for key in ('west','plus','read')]
    reference_hash = sha(f['manifest'])
    for d, sample in [(w,'C40280'),(k,'C8861'),(r,'C40280')]:
        ensure((d['status'], d['sample'], d['species'], d.get('chrom',d.get('contig')), d['reference_manifest_sha256']) ==
               ('complete',sample,'chimp',chrom,reference_hash), 'inconsistent production identity or reference')
    ensure(r['operation']=='read_phase' and r['outputs']['reads']==str(f['reads']), 'wrong reads product')
    check_stamp(f['reads'], {row['path']:row for row in r['files']}[str(f['reads'])])
    ensure(w['outputs']['population']==str(f['baseline']), 'wrong baseline')
    check_stamp(f['baseline'], w['output_stamps']['population'])
    for name, path in [('caller',f['caller']), ('gvcf',f['gvcf'])]:
        check_stamp(path,w['inputs'][name])
    ensure('population_repair' not in w['binding'], 'different gVCF overlap policy')
    for d, arm, model, roster in [(w,'west','western',W15),(k,'plus','western_kevin',PLUS)]:
        ensure(d['population_status']=='phased' and d['panel_model']==model and d['settings']==SETTINGS
               and d['panel']['members']==roster and d['panel']['panel']==str(f[arm+'_panel']),
               'qualified panel, roster or settings mismatch')
        stamps = {row['path']:row for row in d['binding']['inputs']}
        for key in [arm+'_meta',arm+'_panel',arm+'_index','reference','fai']:
            check_stamp(f[key],stamps[str(f[key])])
        with p.pysam.VariantFile(str(f[arm+'_panel'])) as panel:
            ensure(list(panel.header.samples)==roster, 'incorrect header membership')
    native = p.native_manifest(f['manifest'])
    ensure(chrom in native['autosomes'] and native['species']=='chimp','wrong chromosome or species')
    # Resolve the already-qualified reference catalog entry only. No other
    # donor's calls, reads or identity aliases are passed to target inference.
    binding = p.panel_binding(k['request'], native)
    ensure(binding['panel']==f['plus_panel'] and binding['metadata_path']==str(f['plus_meta']),
           'unexpected Kevin panel binding')
    target = p.resolve_calls(w['request'])
    for key, expected in dict(sample='C40280', chrom=chrom, species='chimp', sex='female', caller=str(f['caller']),
                              gvcf=str(f['gvcf']), reference=str(f['reference']), reference_manifest=str(f['manifest']),
                              call_artifact=str(f['call_receipt'])).items():
        ensure(target[key]==expected,'unexpected target '+key)
    aliases = p.aliases_for(target)
    ensure(target['artifacts']['identity_verified'] and {'c40280','c40280l','ns05083','wgs_18'} <= aliases
           and not aliases.intersection(m.casefold() for m in PLUS), 'target aliases not excluded')
    return w, native, binding, target


def phase_of(row, label):
    if row.get('PHS') != label:
        return None
    ensure(row.get('PS') not in (None,'.') and row.get('GT') in ('0|1','1|0'), 'invalid '+label+' phase')
    return row['PS'], int(row['GT'][0])


def discord(prev, cur, truth):
    if prev is None or cur is None or prev[0] != cur[0]:
        return None
    return int((prev[1] ^ cur[1]) != truth)


def measure(p, chrom, f, candidate, expected):
    # The fixed denominator is adjacent phased heterozygotes per read phase
    # set in the READ-only product, including unscorable pairs. Never use
    # the composed donor VCF as truth. Global haplotype flips are irrelevant.
    c = dict.fromkeys(('eligible read_eligible west_phased plus_phased gained lost read_edges west_scored plus_scored shared '
                       'west_discordant_shared plus_discordant_shared plus_only plus_only_discordant '
                       'west_only west_only_discordant shared_resolved shared_new_discordant').split(), 0)
    # Compare panel fractions on the population eligibility denominator.
    # READ eligibility can differ at duplicate coordinates.
    c['eligible'] = expected['eligible']
    rec = p.records
    sources = [f['baseline'],candidate,f['reads']]
    for path in sources:
        rec.header(path,'C40280')
    last = {}
    n = 0
    for group in zip_longest(*(rec.rows(path,chrom) for path in sources)):
        ensure(None not in group,'different record counts')
        n += 1
        a,b,h = group
        ensure(rec.key(a)==rec.key(b)==rec.key(h) and a[:8]==b[:8], 'record mismatch at row '+str(n))
        af,bf,hf = map(rec.fmt,group)
        ensure(sorted(rec.alleles(af['GT']))==sorted(rec.alleles(bf['GT']))==sorted(rec.alleles(hf['GT'])),
               'genotype mismatch at row '+str(n))
        west, plus = phase_of(af,'POPULATION'),phase_of(bf,'POPULATION')
        c['west_phased'] += west is not None
        c['plus_phased'] += plus is not None
        c['gained'] += west is None and plus is not None
        c['lost'] += west is not None and plus is None
        c['read_eligible'] += hf.get('PHS') in ('READ','UNPHASED')
        read = phase_of(hf,'READ')
        if read is None:
            continue
        ps, bit = read
        if ps in last:
            prev, pw, pp = last[ps]
            truth = prev ^ bit
            e1,e2 = discord(pw,west,truth),discord(pp,plus,truth)
            c['read_edges'] += 1
            c['west_scored'] += e1 is not None
            c['plus_scored'] += e2 is not None
            if e1 is not None and e2 is not None:
                c['shared'] += 1
                c['west_discordant_shared'] += e1
                c['plus_discordant_shared'] += e2
                c['shared_resolved'] += e1 > e2
                c['shared_new_discordant'] += e2 > e1
            elif e1 is not None:
                c['west_only'] += 1
                c['west_only_discordant'] += e1
            elif e2 is not None:
                c['plus_only'] += 1
                c['plus_only_discordant'] += e2
        last[ps] = bit,west,plus
    ensure(n==expected['records'] and 0<c['eligible']<=n and c['west_phased']==expected['west']
           and c['plus_phased']==expected['plus'] and max(c['west_phased'],c['plus_phased'])<=c['eligible'] and c['read_edges']>0,
           'unexpected denominators or phase counts: '+str((n,c,expected)))
    return dict(chrom=chrom,**c)


def run(chrom, out):
    f = paths(chrom)
    for exe in ('java', 'bcftools'):
        ensure(shutil.which(exe), 'missing worker executable '+exe)
    p = producer(f)
    w, native, binding, target = verify(p, f, chrom)
    out = Path(out).resolve()
    before = {k:(v.stat().st_size, v.stat().st_mtime_ns) for k,v in f.items()}
    with tempfile.TemporaryDirectory(prefix='experiment_', dir=out) as tmp:
        work = Path(tmp)
        # Experimental inference only. Do not call or alter production
        # enrollment, present Abby as Barney, or install this trial upstream.
        trial = dict(target, panel_model='western_kevin', artifacts={
            'identity_verified': True, 'target_aliases': target['artifacts']['target_aliases'],
            'panel_metadata':str(f['plus_meta'])})
        panel, info = p.prepare_panel(trial,native,binding,work)
        ensure(info['members']==PLUS and not info['excluded_exact_aliases'], 'wrong trial panel')
        master = work/'caller.vcf'
        p.shard_text(f['caller'],chrom,'C40280',master)
        p.shard_text(f['gvcf'],chrom,'C40280',work/'gvcf.vcf')
        p.compress(work/'gvcf.vcf',work/'gvcf.vcf.gz')
        args = SimpleNamespace(sample='C40280',contig=chrom,reference=f['reference'],reference_manifest=f['manifest'],
                               sex='female',vcf=master,gvcf=work/'gvcf.vcf.gz',outdir=work,threads=8,
                               bcftools='bcftools',aux_min_gq=20,aux_min_mac=1,panel=panel)
        units = p.core.read_units(args,native['lengths'][chrom])
        commands = p.core.Commands(out/'beagle.log')
        assignments, stats = p.infer(trial,args,native,binding,units,work,commands)
        ensure(stats['input']==w['metrics']['input'] and assignments, 'input counts changed or no phase')
        ref = p.records.Reference(f['reference'],chrom)
        try:
            targets = p.records.target_index(master,chrom,ref)
        finally:
            ref.file.close()
        candidate = work/'trial.vcf.gz'
        validation = p.emit(master,candidate,chrom,'C40280',assignments,targets)
        expected = dict(records=w['validation']['records'], eligible=stats['input']['eligibility_unphased'],
                        west=w['validation']['phased_heterozygotes'],plus=validation['phased_heterozygotes'])
        row = measure(p,chrom,f,candidate,expected)
    ensure(before=={k:(v.stat().st_size,v.stat().st_mtime_ns) for k,v in f.items()},'inputs changed during run')
    with (out/'kevin.tsv').open('w',newline='') as report:
        writer = csv.DictWriter(report,fieldnames=list(row),delimiter='\t',lineterminator='\n')
        writer.writeheader()
        writer.writerow(row)
    return row
