"""Fixed C8861 cores, matched nested read subsets and native DeepVariant controls."""
from collections import Counter
import hashlib
import json
import os
from pathlib import Path
import tempfile
from time import monotonic

import recovery

BASE = Path(os.environ.get('BARNEY_INPUT_ROOT', '/mnt/beegfs/genomes_annotations/Tet_panel_Phasing')).expanduser().absolute()
VERSION = 'production_20261203_57686cba8e'
DONOR = 'C8861'
# Preserve the previous matched assembly comparison's native reference and
# qualified per-contig counts. These are small JSON inputs, never BAM/VCF hashes.
REFERENCE = '038a267b01639f7f97dd42ee0102fc0ed1a5f4284e1789460ac09221c3cde194'
MASK_COUNTS = 'cda6cecc5105aed6bbbe4722e22262c9250ac3ca500ad65dbf828954cc3c134f'
SIZE = 500_000
EXTRACT_PAD = 40_000
CALL_PAD = 20_000
SEED = 'A'
# The same twelve development cores as the previous bounded study.
STARTS = {
    'CM054434.2': (44_000_000, 113_500_000, 180_500_000),
    'CM054439.2': (34_750_000, 90_000_000, 143_250_000),
    'CM054444.2': (26_750_000, 68_750_000, 109_500_000),
    'CM054449.2': (20_000_000, 51_250_000, 81_750_000),
}
# Six previously reserved chromosomes. Start at 20%, 50% and 80% of
# December production reference length, rounded down to a 500 kb boundary.
RESERVED_LENGTHS = {'CM054438.2': 178_964_043, 'CM054442.2': 146_288_486,
                    'CM054446.2': 122_853_238, 'CM054450.2': 93_846_347,
                    'CM054454.2': 68_087_067, 'CM068906.1': 59_520_411}
HOLDOUT = tuple(RESERVED_LENGTHS)
STARTS.update({c: tuple(length * i // (10 * SIZE) * SIZE for i in (2, 5, 8))
               for c, length in RESERVED_LENGTHS.items()})
CHROMS = list(STARTS)


def regions(chrom, pad=0):
    """Return BED coordinates, 0-based and end-exclusive."""
    return [(s - pad, s + SIZE + pad) for s in STARTS[chrom]]


def paths(chrom):
    if chrom not in STARTS:
        raise ValueError(f'Unrecognized Barney chromosome {chrom}')
    jobs = BASE / 'production/Session02_chimp/jobs'
    ref = BASE / 'resources/references/chimp'
    asm = BASE / 'resources/assemblies/C8861/qualified_r10'
    agg = jobs / 'aggregate_C8861/outputs'
    call = jobs / f'call_C8861_{chrom}/outputs'
    p = dict(bam=agg / 'products' / DONOR / VERSION / 'donor.bam',
             agg=agg / 'artifact.json', call=call / 'artifact.json',
             batch=jobs / 'batch_C8861/outputs/batch.json',
             coverage=jobs / 'coverage_C8861/outputs/coverage.json',
             baseline=call / 'work' / f'C8861.{chrom}.normalized.vcf.gz',
             ref=ref / 'reference.fa', fai=ref / 'reference.fa.fai',
             manifest=ref / 'reference_manifest.json',
             bundle=asm / 'qualified_bundle.json', asm=asm / 'qualified.vcf.gz',
             mask=asm / 'genotype_callable.bed.gz', phase=asm / 'supported_phase.bed.gz',
             context=asm / 'context.bed.gz')
    p['bai'] = Path(str(p['bam']) + '.bai')
    p['idx'] = Path(str(p['baseline']) + '.tbi')
    for k in ('asm', 'mask', 'phase', 'context'):
        p[k + '_idx'] = Path(str(p[k]) + '.csi')
    return p


def load(p):
    return json.loads(p.read_bytes())


def require(ok, message):
    if not ok:
        raise ValueError(f'Barney inputs - {message}')


def check_inputs(p, chrom):
    ref_bytes = p['manifest'].read_bytes()
    require(hashlib.sha256(ref_bytes).hexdigest() == REFERENCE,
            f'Different native reference manifest {p["manifest"]}')
    ref = json.loads(ref_bytes)
    require(ref['species'] == 'chimp' and chrom in ref['autosomes'],
            f'Wrong reference or chromosome {chrom} in {p["manifest"]}')
    length = ref['lengths'][chrom]
    require(RESERVED_LENGTHS.get(chrom, length) == length and
            all(0 <= a < b <= length for a, b in regions(chrom, EXTRACT_PAD)),
            f'Incompatible {chrom} length in {p["manifest"]}')
    bundle = load(p['bundle'])
    require(bundle['donor'] == DONOR and bundle['reference']['assembly'] == 'GCA_028858775.2'
            and bundle['reference']['species'] == 'chimp'
            and chrom in bundle['reference']['autosomes'], f'Wrong comparator {p["bundle"]}')
    counts = {c: v['counts'] for c, v in bundle['by_contig'].items()}
    packed = json.dumps(counts, sort_keys=True, separators=(',', ':')).encode()
    require(hashlib.sha256(packed).hexdigest() == MASK_COUNTS,
            f'Different qualified assembly counts {p["bundle"]}')
    batch = load(p['batch'])
    coverage = load(p['coverage'])
    for k, meta in [('batch', batch), ('coverage', coverage)]:
        require(meta['sample'] == DONOR and meta['version'] == VERSION, f'Wrong input {p[k]}')
    libraries = {rg: lib for unit in batch['units'] for rg, lib in unit['rg_libraries'].items()}
    require(libraries and len(libraries) == sum(len(x['rg_libraries']) for x in batch['units']),
            f'Missing or duplicate read groups in {p["batch"]}')
    means = [float(r['mean_depth']) for r in coverage['coverage']['rows'] if r['region'] == 'AUTOSOMES']
    require(len(means) == 1 and means[0] > 60, f'Expected sufficient autosomal coverage in {p["coverage"]}')
    # Compare the selected products with recorded production provenance where available.
    for k, operation, files in [('agg', 'aggregate', {'bam': 'bam', 'bai': 'bam_index'}),
                                ('call', 'call', {'baseline': 'vcf', 'idx': 'vcf_index'})]:
        if not p[k].is_file():
            continue
        meta = load(p[k])
        require(meta['sample'] == DONOR and meta['species'] == 'chimp' and meta['status'] == 'complete'
                and meta['sex'] == 'male' and meta['version'] == VERSION and meta['operation'] == operation
                and (k != 'call' or meta['contig'] == chrom), f'Incompatible production input {p[k]}')
        require(meta['reference_manifest_sha256'] == REFERENCE, f'Wrong reference in {p[k]}')
        sizes = {f['path']: f['bytes'] for f in meta['files']}
        for key, role in files.items():
            original = meta['outputs'][role]
            require(Path(original).name == p[key].name and sizes[original] == p[key].stat().st_size,
                    f'Unexpected production file or size {p[key]}')
    return libraries, means[0], ref['lengths']


def key(read_group, query_name):
    """Stable 64-bit rank shared by both mates and both subset depths."""
    require(query_name and query_name != '*', 'Cannot subsample an unnamed read')
    value = (SEED + '\0' + read_group + '\0' + query_name).encode()
    return int.from_bytes(hashlib.blake2b(value, digest_size=8).digest(), 'big')


def select(p, chrom, depth, folder, threads, libraries, mean, lengths):
    import pysam
    full = depth == 'full'
    probability = 1.0 if full else int(depth) / mean
    info = dict(seed=None if full else SEED, probability=probability, autosomal_mean=mean,
                nominal_depth=depth, extract_pad_bp=None if full else EXTRACT_PAD)
    io_threads = max(1, min(2, threads // 2))
    with pysam.AlignmentFile(str(p['bam']), 'rb', threads=io_threads, require_index=True) as source:
        groups = source.header.to_dict()['RG']
        require(len(groups) == len(libraries) and {x['ID'] for x in groups} == set(libraries)
                and all(x['SM'] == DONOR for x in groups), f'Wrong BAM sample or read groups {p["bam"]}')
        require(dict(zip(source.references, source.lengths)) == lengths,
                f'BAM and reference sequence dictionaries differ for {p["bam"]}')
        if full:
            return p['bam'], info
        selected = folder / 'subset.bam'
        cutoff = int(probability * 2**64)
        counts = Counter()
        with pysam.AlignmentFile(str(selected), 'wb', template=source, threads=io_threads) as dest:
            previous_end = -1
            for a, b in regions(chrom, EXTRACT_PAD):
                for read in source.fetch(chrom, a, b):
                    # Skip an alignment already emitted from an earlier padded interval.
                    if read.is_unmapped or read.reference_start < previous_end:
                        continue
                    rg = read.get_tag('RG')
                    if key(rg, read.query_name) >= cutoff:
                        continue
                    # Preserve all alignment flags and tags. The filters below are
                    # descriptive only, applied solely to the library support tally.
                    dest.write(read)
                    if not (read.flag & 3844) and read.mapping_quality >= 20:
                        counts[libraries[rg]] += read.query_alignment_length or 0
                previous_end = b
    require(all(counts[lib] > 0 for lib in libraries.values()), f'Missing library evidence in {selected}')
    pysam.index(str(selected))
    info.update(bases_by_library=dict(counts), cutoff_64bit=cutoff)
    return selected, info


def prepare(chrom, depth, work, threads):
    """Return a shared BAM, normalized DV VCF and JSON-ready method/timing details."""
    import pysam
    require(depth in ('40', '60', 'full') and type(threads) is int and threads > 0,
            f'Unexpected depth {depth} or CPU request {threads}')
    p = paths(chrom)
    libs, mean, lengths = check_inputs(p, chrom)
    root = Path(work).absolute()
    root.mkdir(parents=True, exist_ok=True)
    folder = Path(tempfile.mkdtemp(prefix='inputs_', dir=root))
    started = monotonic()
    bam, sampling = select(p, chrom, depth, folder, threads, libs, mean, lengths)
    meta = dict(sampling=sampling, sampling_seconds=monotonic() - started, dv_seconds=0.0,
                dv_attempts=0, dv_reused=depth == 'full', dv_version='1.10.0', donor=DONOR)
    if depth == 'full':
        vcf = p['baseline']
        meta['dv_source'] = str(vcf)
    else:
        bed = folder / 'intervals.bed'
        bed.write_text(''.join(f'{chrom}\t{a}\t{b}\n' for a, b in regions(chrom, CALL_PAD)))
        args = ['--sample', DONOR, '--sex', 'male', '--chrom', chrom,
                '--reference', p['ref'], '--reference-manifest', p['manifest'],
                '--autosome-bed', bed, '--bam', bam, '--threads', threads]
        started = monotonic()
        run, attempts = recovery.deepvariant(folder, args)
        vcf = run / 'pilot.normalized.vcf.gz'
        meta.update(dv_seconds=monotonic() - started, dv_attempts=attempts, dv_pad_bp=CALL_PAD,
                    invocation=load(run / 'pilot.calling.json')['official_dry_run_command'])
    with pysam.VariantFile(str(vcf)) as variants:
        require(list(variants.header.samples) == [DONOR] and chrom in variants.header.contigs,
                f'Wrong sample or contig in {vcf}')
        # Exercise the tabix index without requiring a variant at a specific locus.
        next(variants.fetch(chrom, *regions(chrom)[0]), None)
    return bam, vcf, meta
