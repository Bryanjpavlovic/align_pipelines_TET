"""Audit exact December native products against the original assembly comparators.

One autosome per run. Counters sum over chromosomes. A denominator of zero
means unassessed. Historical and December callsets may differ in both pool
and evidence. Same-pool read and core controls must match the final calls.
"""
from collections import Counter, namedtuple
import hashlib
import json
from pathlib import Path
import holdout
from cmp_alleles import Assembly, Continuity, anchor, context_union, row, variant_kind, with_overlap

BASE = Path('/mnt/beegfs/genomes_annotations/Tet_panel_Phasing')
TARGETS = {
    'H20961': ('Session01_human', 'human', 'qualified_r08', 'CHM13v2.0_maskedY_rCRS'),
    'C8861': ('Session02_chimp', 'chimp', 'qualified_r10', 'GCA_028858775.2'),
}
# November Session01 qualified bundle per-contig counts, Session03 r12
# summary contigs and December 16 final artifact reference and VCF size.
LOCKS = {'C8861': {'baseline': 'deee2b380ad8617abb50a08b081acc57aee4036fec6cc9eb0ce34f5ee6336ba2',
           'final_bytes': 202970176,
           'mask': 'cda6cecc5105aed6bbbe4722e22262c9250ac3ca500ad65dbf828954cc3c134f',
           'reference': '038a267b01639f7f97dd42ee0102fc0ed1a5f4284e1789460ac09221c3cde194'},
 'H20961': {'baseline': 'd1cc05ce378a63877a6438fbc284a5a0051352dd6c168a5f374041dec5391da3',
            'final_bytes': 111936367,
            'mask': 'a7b8d95d69f3229d085f0f5863882b160634b5d2aa22e4259951a8e2470c027e',
            'reference': 'f022d8a9e224c6e9c2d45f0acc2734f3c16540f6686e726fd6d95ca1e7f91cb6'}}


def paths(donor, chrom):
    """Required inputs. Old absolute paths in the assembly bundles are obsolete."""
    arm, species, q, _ = TARGETS[donor]
    holdout.expected_edges(donor, chrom)
    resource = BASE / 'resources'
    ref = resource / 'references' / species
    asm = resource / 'assemblies' / donor / q
    old = resource / 'historical' / 'Session03' / donor / 'r12' / f'{donor}_nuclear' / 'retained_native_baseline'
    jobs = BASE / 'production' / arm / 'jobs'
    reads = jobs / f'read_{donor}_{chrom}' / 'outputs'
    files = dict(
        fasta=ref / 'reference.fa', fai=ref / 'reference.fa.fai',
        manifest=ref / 'reference_manifest.json',
        bundle=asm / 'qualified_bundle.json', qualified=asm / 'qualified.vcf.gz',
        callable=asm / 'genotype_callable.bed.gz', phase=asm / 'supported_phase.bed.gz',
        context=asm / 'context.bed.gz',
        control=old / 'candidate.vcf.gz', control_summary=old / 'summary.json',
        reads=reads / 'products' / f'{donor}.{chrom}.reads.vcf.gz',
        reads_artifact=reads / 'artifact.json',
    )
    for key in (('final', 'core') if donor == 'C8861' else ('final',)):
        gathered = jobs / f'phase_{key}_{donor}' / 'outputs'
        current = gathered / 'products' / 'nuclear'
        files[key] = current / 'candidate.vcf.gz'
        files[key+'_summary'] = current / 'summary.json'
        files[key+'_artifact'] = gathered / 'artifact.json'
    for key, p in list(files.items()):
        if p.name.endswith('.gz'):
            files[key+'_csi'] = Path(str(p)+'.csi')
    return files


def require(ok, why):
    if not ok:
        raise ValueError(why)


def fingerprint(value):
    return hashlib.sha256(json.dumps(value, sort_keys=True, separators=(',', ':')).encode()).hexdigest()


def validate_inputs(files, donor, chrom):
    _, species, _, accession = TARGETS[donor]
    locks = LOCKS[donor]
    meta = {key: json.loads(path.read_bytes()) for key, path in files.items()
            if key == 'bundle' or key.endswith(('_artifact', '_summary'))}
    b = meta['bundle']
    require(b['donor'] == donor and b['reference']['assembly'] == accession
            and b['reference']['species'] == species and chrom in b['reference']['autosomes'],
            'Assembly bundle donor or reference mismatch')
    counts = {c: v['counts'] for c, v in b['by_contig'].items()}
    require(fingerprint(counts) == locks['mask'], 'Assembly mask differs from historical counts')
    require(fingerprint(meta['control_summary']['contigs']) == locks['baseline'],
            'Pre-pooling control differs from November Session03 r12 summary')
    require(hashlib.sha256(files['manifest'].read_bytes()).hexdigest() == locks['reference'],
            'Reference manifest differs from December harvest')
    for key in ('control', 'final', 'reads', 'core'):
        if key not in files:
            continue
        if key != 'reads':
            s = meta[key+'_summary']
            require(s['sample'] == donor and s['complete_nuclear'] and chrom in s['contigs'],
                    f'Missing chromosome or wrong donor in {key}')
        if key == 'control':
            continue
        a = meta[key+'_artifact']
        op, role = ('read_phase', 'reads') if key == 'reads' else ('gather', 'vcf')
        require(a['status'] == 'complete' and a['operation'] == op
                and a['sample'] == donor and a['species'] == species
                and a['reference_manifest_sha256'] == locks['reference']
                and Path(a['reference']) == files['fasta'] and Path(a['outputs'][role]) == files[key]
                and (key != 'reads' or a['contig'] == chrom), f'Wrong production artifact for {key}')
        sizes = {Path(item['path']): item['bytes'] for item in a['files']}
        for suffix in (('', '_csi') if key == 'reads' else ('', '_csi', '_summary')):
            f = files[key+suffix]
            require(f.stat().st_size == sizes[f], f'Artifact size mismatch for {f}')
    require(files['final'].stat().st_size == locks['final_bytes'], 'Unexpected final VCF size')
    return meta


def records(files, key, chrom, donor=None):
    """Fetch raw indexed lines for consistency with the native gather SHA-256."""
    import pysam
    with pysam.TabixFile(str(files[key]), index=str(files[key+'_csi'])) as tab:
        if donor is not None:
            samples = [h.split('\t')[9:] for h in tab.header if h.startswith('#CHROM\t')]
            require(samples == [[donor]], f'Unexpected sample in {files[key]}')
        if chrom not in tab.contigs:
            require(key == 'context', f'Missing {chrom} in {files[key]}')
            return
        for line in tab.fetch(chrom):
            require(line.startswith(chrom+'\t'), f'Unexpected chromosome in {files[key]}')
            yield line


def bed(files, key, chrom, length):
    intervals = []
    end = 0
    for line in records(files, key, chrom):
        f = line.split('\t')
        a, b = int(f[1]), int(f[2])
        require(end <= a < b <= length, f'Overlapping, unsorted or out-of-range {key} BED')
        end = b
        intervals.append((a, b, *f[3:]))
    return intervals


def load_assembly(files, bundle, donor, chrom):
    import pysam
    with pysam.FastaFile(str(files['fasta'])) as fasta:
        seq = fasta.fetch(chrom).upper().encode()
    m = bundle['by_contig'][chrom]
    old = m['counts']
    require(len(seq) == bundle['reference']['lengths'][chrom] == old['autosomal_bp'], 'FASTA length')
    masks = bed(files, 'callable', chrom, len(seq))
    contexts = bed(files, 'context', chrom, len(seq))
    phase = bed(files, 'phase', chrom, len(seq))
    require(sum(b-a for a, b, *_ in masks) == old['genotype_bp'], 'Genotype mask size')
    require(sum(b-a for a, b, *_ in phase) == old['phase_bp'], 'Assembly phase mask size')
    blocks = {int(ps): (a, b, int(n)) for a, b, ps, n, *_ in phase}
    require(len(blocks) == len(phase) == old['phase_blocks'], 'Assembly phase block count')
    sv = m['consensus_sv']['status']
    require(sv == 'compatible', 'Consensus SV annotation unavailable')
    calls = (row(s.split('\t'), 9) for s in records(files, 'qualified', chrom, donor))
    assembly = Assembly(seq, masks, contexts, sv, calls)
    require(len(assembly.calls) == old['qualified_variants'], 'Assembly variant count')
    assembly.phase_spans = {ps:b-a for ps,(a,b,_) in blocks.items()}
    observed = {}
    for v in assembly.calls:
        require(v.filt == 'PASS' and seq[v.pos:v.end] == v.alleles[0].encode()
                and assembly.callable.contains(v.pos, v.end), f'Invalid assembly record at {v.pos+1}')
        if not v.phased:
            continue
        require(v.block and v.block.startswith('PS:') and v.gt[0] != v.gt[1], 'Bad assembly anchor')
        ps = int(v.block[3:])
        start, end, n = blocks[ps]
        require(start <= v.pos < v.end <= end and ps == start+1 and n >= 2, 'Anchor outside BED block')
        first, _, count = observed.get(ps, (v.pos, v.end, 0))
        observed[ps] = (first, v.end, count+1)
    require(observed == blocks and sum(r[2] for r in observed.values()) == old['phase_anchors'],
            'Assembly phase BED and VCF disagree')
    return assembly


DISTANCE = ('1-100', '101-1000', '1001-10000', '10001-100000', '>100000')
DEPTH = ('<10', '10-19', '20-39', '40-79', '80+', 'unknown')
VARIANT = ('SNP', 'MNV', 'INDEL_OR_COMPLEX')
CONTEXT = ('NONE', 'SIMPLE_REPEAT', 'CONSENSUS_SV', 'CONSENSUS_SV,SIMPLE_REPEAT')
GENOTYPE = ('assessed', 'discordant')
STRATA = {'variant': VARIANT, 'depth': DEPTH, 'context': CONTEXT}
PAIR_STRATA = dict(STRATA, distance=DISTANCE, interval_context=CONTEXT)
Endpoint = namedtuple('Endpoint', 'epoch flipped dp source')


def depth(value):
    if value is None:
        return 'unknown'
    return DEPTH[0 if value < 10 else 1 if value < 20 else 2 if value < 40 else 3 if value < 80 else 4]


def distance(d):
    return DISTANCE[0 if d <= 100 else 1 if d <= 1000 else 2 if d <= 10000 else 3 if d <= 100000 else 4]


def context(tags):
    return ','.join(sorted({'SIMPLE_REPEAT', 'CONSENSUS_SV'}.intersection(tags))) or 'NONE'


def add_genotype(t, discordant):
    t['assessed'] += 1
    t['discordant'] += int(discordant)


def score(stream, assembly, expected=None):
    """Project WGS to assembly genotypes using the historical frozen scoring rules."""
    stats = dict.fromkeys(GENOTYPE, 0)
    strata = {k: {t: dict.fromkeys(GENOTYPE, 0) for t in tags} for k, tags in STRATA.items()}
    exclude = Counter()
    evidence = Counter()
    ends = {}
    continuity = Continuity()
    checksum = hashlib.sha256()
    calls = hashlib.sha256()
    sources = Counter()
    n = 0

    def hashed_lines():
        for line in stream:
            checksum.update((line+'\n').encode())
            yield line

    for fields, overlap in with_overlap(hashed_lines()):
        require(len(fields) == 10, 'Expected one sample')
        n += 1
        w = row(fields, 9)
        fmt = dict(zip(fields[8].split(':'), fields[9].split(':')))
        src = fmt.get('PHS', '.')
        sources[src] += 1
        # Link the independent read-only control and phase core to the production
        # caller without relying on PS, PHS or ordered GT.
        unordered = '/'.join(sorted(w.raw_gt.replace('|', '/').split('/')))
        calls.update(('\t'.join([fields[1], fields[3], fields[4], fields[6], unordered])+'\n').encode())
        block = continuity.observe(w)
        disposition, s = assembly.evaluate(w, overlap)
        if s is None:
            exclude[disposition] += 1
            continue
        dpstr = fmt.get('DP', '.')
        dp = int(dpstr) if dpstr.isdigit() else None
        add_genotype(stats, not s.agrees)
        evidence[s.kind] += 1
        for key, label in (('variant', variant_kind(w.alleles)), ('depth', depth(dp)),
                           ('context', context(s.context.split(',')))):
            add_genotype(strata[key][label], not s.agrees)
        if anchor(s, w):
            # Any intervening change of phase block interrupts an epoch, even
            # if the WGS heterozygote causing the change was excluded.
            ends[w.pos] = Endpoint(block if w.block else None, w.gt != s.gt, dp, src)
    require(not exclude['native_ref_mismatch'], 'Native WGS REF mismatch')
    require(stats['assessed'] > 0 and stats['assessed'] + sum(exclude.values()) == n,
            'No assessed genotypes or incomplete WGS partition')
    if expected is not None:
        require(expected['records'] == n and expected['records_sha256'] == checksum.hexdigest(),
                'VCF chromosome counts or record SHA differ from gathered summary')
        require(sources == Counter(expected['sources']), 'VCF phase source totals differ from summary')
    info = dict(genotype=stats, genotype_strata=strata, excluded=dict(exclude), evidence=dict(evidence),
                records=n, records_sha256=checksum.hexdigest(), caller_key_sha256=calls.hexdigest(),
                matched_anchors=len(ends), explicit_anchors=sum(v.epoch is not None for v in ends.values()))
    return ends, info


def link(calls, left, right):
    a, b = calls.get(left), calls.get(right)
    if not a or not b:
        return None, 'missing_matching_genotype'
    if not a.epoch or not b.epoch:
        return None, 'no_explicit_phase'
    if a.epoch != b.epoch:
        return None, 'different_phase_run'
    return int(a.flipped != b.flipped), 'linked'


def template(arms):
    t = dict(fixed=0, supported=0, discordant=0)
    for arm in arms:
        if arm == 'final':
            continue
        prefix = '' if arm == 'control' else arm+'_'
        for name in (arm+'_supported', arm+'_discordant', prefix+'shared',
                     arm+'_shared_discordant', prefix+'both_discordant',
                     'final_shared_discordant' if not prefix else 'final_on_'+prefix+'shared_discordant'):
            t[name] = 0
    return t


def increments(outcomes):
    """Sparse unit contributions. The denominator includes unsupported pairs."""
    yield 'fixed'
    f = outcomes['final']
    if f is not None:
        yield 'supported'
        if f:
            yield 'discordant'
    for name, value in outcomes.items():
        if name == 'final' or value is None:
            continue
        yield name+'_supported'
        if value:
            yield name+'_discordant'
        if f is None:
            continue
        prefix = '' if name == 'control' else name+'_'
        yield prefix+'shared'
        if value:
            yield name+'_shared_discordant'
        if f:
            yield 'final_shared_discordant' if not prefix else 'final_on_'+prefix+'shared_discordant'
            if value:
                yield prefix+'both_discordant'


def accumulate(t, updates):
    for key in updates:
        t[key] += 1


def pairs(assembly, arms, assessment, historical=None):
    """No shortcuts across missing or unphased reference endpoints.

    Distance is the difference of native leftmost positions. Class is the most
    complex comparator allele class at either end, not conditional on WGS calls.
    Depth is min FORMAT/DP across final matched endpoint genotypes, unknown
    whenever either endpoint is missing, incompatible or lacks DP.
    """
    zero = template(arms)
    total, primary = zero.copy(), zero.copy()
    extra = template(('final', 'control')) if historical is not None else None
    strata = {k: {t: zero.copy() for t in tags} for k, tags in PAIR_STRATA.items()}
    status = {k: Counter() for k in arms}
    origins = {}
    prev = None
    last_tag = None
    for v in assembly.calls:
        if not v.phased:
            continue
        ps = int(v.block[3:])
        label = context(assembly.contexts.labels(v.pos, v.end))
        u, old_tag = prev, last_tag
        prev, last_tag = v, label
        if u is None or u.block != v.block:
            continue
        outcomes = {a: link(c, u.pos, v.pos) for a, c in arms.items()}
        changes = tuple(increments({a: x for a, (x, _) in outcomes.items()}))
        accumulate(total, changes)
        if assessment is not None and ps not in assessment:
            continue
        if extra is not None:
            k = (ps, u.pos+1, v.pos+1)
            if k in historical:
                accumulate(extra, increments(dict(final=outcomes['final'][0], control=historical[k])))
            else:
                extra = None
        accumulate(primary, changes)
        for a, (_, state) in outcomes.items():
            status[a][state] += 1
        a, b = arms['final'].get(u.pos), arms['final'].get(v.pos)
        dp = min(a.dp, b.dp) if a and b and a.dp is not None and b.dp is not None else None
        source = '+'.join(sorted(r.source if r else 'MISSING_MATCH' for r in (a, b)))
        if source not in origins:
            origins[source] = zero.copy()
        accumulate(origins[source], changes)
        kind = max(variant_kind(u.alleles), variant_kind(v.alleles), key=VARIANT.index)
        labels = {
            'distance': distance(v.pos-u.pos), 'depth': depth(dp), 'variant': kind,
            'context': context_union(old_tag, label),
            'interval_context': context(assembly.contexts.labels(u.pos, v.end)),
        }
        for k, tag in labels.items():
            accumulate(strata[k][tag], changes)
    for k, bins in dict(strata, source=origins).items():
        for key in primary:
            require(sum(t[key] for t in bins.values()) == primary[key], f'Incomplete partition {k}/{key}')
    for a, stat in status.items():
        require(sum(stat.values()) == primary['fixed'] and
                stat['linked'] == primary['supported' if a == 'final' else a+'_supported'],
                f'Unclassified pair state for {a}')
    if extra is not None and extra['fixed'] != len(historical):
        extra = None
    return dict(phase=primary, all_phase=total, pair_status=status, source=origins,
                historical_phase=extra, **strata)


def run(donor, chrom, output_dir):
    """Return additive autosomal QC counts and write comparison.json on success."""
    files = paths(donor, chrom)

    def stamps():
        out = {}
        for name, path in files.items():
            st = path.stat()
            require(st.st_size > 0, f'Empty input {path}')
            out[name] = dict(path=str(path), bytes=st.st_size, mtime_ns=st.st_mtime_ns)
        return out

    initial = stamps()
    meta = validate_inputs(files, donor, chrom)
    bundle = meta['bundle']
    selected = holdout.assessment_blocks(donor, chrom, files['phase'])
    asm = load_assembly(files, bundle, donor, chrom)
    reserved = holdout.is_reserved(donor, chrom)
    arms, info = {}, {}
    for name in ('final', 'control', 'reads', 'core'):
        if name not in files:
            continue
        stream = records(files, name, chrom, donor)
        expected = None if name == 'reads' else meta[name+'_summary']['contigs'][chrom]
        arms[name], info[name] = score(stream, asm, expected)
        if name in ('reads', 'core'):
            require(info['final']['caller_key_sha256'] == info[name]['caller_key_sha256'],
                    f'Same-pool {name} differs in calls from final VCF at {chrom}')
    warnings = []
    historical = None
    if reserved:
        try:
            historical = holdout.historical_edges(donor, chrom)
        except ValueError as err:
            warnings.append(str(err))
        if historical is None and not warnings:
            warnings.append('Optional archived pair table unavailable')
    data = pairs(asm, arms, selected, historical)
    if historical is not None and data['historical_phase'] is None:
        warnings.append('Optional historical pair table and assembly key sets differ')
    old = bundle['by_contig'][chrom]['counts']
    require(data['phase']['fixed'] == holdout.expected_edges(donor, chrom), 'Wrong assessment pair set')
    require(data['all_phase']['fixed'] == old['phase_pairs'], 'Wrong full assembly pair set')
    require(initial == stamps(), 'Required input changed during audit')
    selected_span = sum(bp for ps,bp in asm.phase_spans.items() if selected is None or ps in selected)
    require(0 < selected_span <= old['phase_bp'], 'Invalid physical assessment span')
    data.update(
        donor=donor, chrom=chrom, split='reserved' if reserved else 'development', control='combined',
        genotype=info['final']['genotype'], control_genotype=info['control']['genotype'],
        genotype_strata=info['final']['genotype_strata'], control_genotype_strata=info['control']['genotype_strata'],
        comparator=dict(assembly=TARGETS[donor][2], native_reference=TARGETS[donor][3],
                        inventory=old, selected_span_bp=selected_span, selected_blocks=old['phase_blocks'] if selected is None else len(selected)),
        inputs=initial, details=info, warnings=warnings,
        historical_control='tested_core_r09' if donor == 'H20961' else 'corrected/western_kevin',
        definitions={
            'genotype': 'Assessable WGS records in callable mask across chromosome, no PS restriction. '
                        'Unordered GT, callable reference inferred in qualified variant gaps.',
            'phase': 'Consecutive qualified assembly het pairs in one assembly PS, assessment blocks only. '
                     'Matched endpoints require projected alleles, unordered GT and an explicit WGS PS run. '
                     'A discordance is a change in orientation across the two endpoints.',
            'shared': 'The subset supported by both final and r12 pre-pool control. '
                      'reads_shared and core_shared use the corresponding same-pool comparator.',
            'all_phase': 'All qualified assembly PS on this chromosome, including development material.',
            'historical_phase': 'Optional original reserved evaluation. Its control keys refer only '
                                'to historical_control, distinct from the r12 baseline.',
            'depth': 'Pair depth is min final FORMAT/DP across both matched genotypes, else unknown. '
                     'Genotype depth is the individual call DP of that arm.',
            'variant': 'Genotype uses WGS alleles. Pair uses the most complex comparator endpoint, '
                       'indel or complex before MNV before SNP.',
            'context': 'Union of simple-repeat and consensus-SV labels intersecting endpoint REF spans. '
                       'interval_context also checks the entire intervening sequence.',
            'distance': 'Position difference in bp. Qualified assembly anchor gaps cannot exceed 50 kb.',
        })
    output = Path(output_dir)
    output.mkdir(parents=True, exist_ok=True)
    with (output / 'comparison.json').open('x') as fh:
        json.dump(data, fh, sort_keys=True, indent=2)
        fh.write('\n')
    return data
