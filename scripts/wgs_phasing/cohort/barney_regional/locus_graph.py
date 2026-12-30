"""BED0 on the Chimp path of the Round 1 nine-input HAL."""

import csv, gzip, hashlib, shutil, subprocess
from collections import defaultdict, Counter
from urllib.parse import unquote

from pathlib import Path

WORK = Path('/mnt/beegfs/home/b/Anc1_AncestralFinishout')
BASE = Path('/mnt/beegfs/genomes_annotations/ancestral_genomes/Anc1_geno_graph')
CLOSE = BASE / 'Phase007_Pangenome_Graph_Build/round1_closeout_20260911_v1'
GRAPH = CLOSE / '03_graph_whole_genome_hg38_20261003_v1'
NAME = 'anc1_whole_genome_hg38_20261003_v1'
CORE = WORK / 'runs/core_completion_20261108_v1'

HAL = GRAPH / 'cactus_output' / (NAME + '.full.hal')


def decode_named_hal_psl(line, source_sizes, target_sizes):
    row = line.rstrip('\n').split('\t')
    if len(row) != 22:
        raise ValueError('Expected BED name followed by 21 PSL fields')
    query_id, p = row[0], row[1:]
    strand = p[8]
    if len(strand) != 2 or any(c not in '+-' for c in strand):
        raise ValueError('Unexpected HAL PSL strand encoding')
    qc, tc = p[9], p[13]
    qlen, tlen, n = int(p[10]), int(p[14]), int(p[17])
    if source_sizes.get(qc) != qlen or target_sizes.get(tc) != tlen:
        raise ValueError('PSL/FASTA dictionary mismatch')
    widths = [int(x) for x in p[18].rstrip(',').split(',')]
    qstarts = [int(x) for x in p[19].rstrip(',').split(',')]
    tstarts = [int(x) for x in p[20].rstrip(',').split(',')]
    if not n == len(widths) == len(qstarts) == len(tstarts):
        raise ValueError('PSL block-count mismatch')
    for width, q, t in zip(widths, qstarts, tstarts):
        if strand[0] == '-':
            q = qlen - q - width
        if strand[1] == '-':
            t = tlen - t - width
        if width <= 0 or min(q, t) < 0 or q + width > qlen or t + width > tlen:
            raise ValueError('Invalid block bounds')
        yield (query_id, qc, q, q + width, tc, t, t + width, '+' if strand[0] == strand[1] else '-')


CHR = 'CM054450.2'
SIZE = 93846347
A, B = 18500000, 19000000
L, R = 18000000, 19500000
F, G = 18700000, 18750000
REFS = {
    'Chimp': (
        CLOSE / 'graph_inputs/extant_from_cat_hal/GCA_028858775.2.fa',
        '32d47e6090ee33eda4fe0d001fdf369c973614f8ac82152eda190ecaabb97d79',
    ),
    'Anc1': (
        BASE / 'Phase001_Anc1_Chromosome_Scaffolding/output/Anc1_chromosomal_v2.fa',
        '265361690835c453eb5a82a5165107f9aaa078442fa0722155a9be5003123eb9',
    ),
    'hs1': (
        CLOSE / 'graph_inputs/extant_from_cat_hal/hs1.fa',
        '19bc13462f1f8126918fe401ce66ceb817ab99256fd15707e76cee29b5225d27',
    ),
}
TRACKS = {
    'Chimp': {
        'CAT_genes': 't_cfd512acdeb4',
        'lineage_SD': 'project_yoo_lineage_SD_Chimp_Chimp',
        'structural_divergence': 'project_yoo_sdr_Chimp',
        'inversions': 'project_yoo_inversion_Chimp_Chimp',
        'mobile_elements': 'project_yoo_mei_Chimp',
        'ERV': 'project_yoo_erv_Chimp',
        'satellite_arrays': 'agx_struct_yoo_satellites_chimp',
    },
    'Anc1': {
        'accepted_genes': 'Anc1_accepted_genes',
        'low_mappability': 't_953feddf6fda',
        'NUMT': 't_bd6ac6bc3556',
    },
    'hs1': {'RepeatMasker': 't_ec6c57a476a8', 'SD': 't_bf98128757c0', 'CenSat': 't_021be233887c'},
}
SAT = (
    WORK
    / 'FoursessionFinalization/Session1/published/struct-20261119T080845Z-ea1730aea2/results/yoo/agx_struct_yoo_satellites_chimp.gff3.gz'
)
BINS = [('window', A, B), ('left', L, A), ('right', B, R)] + [
    ('focus' if a == F else 'bin', a, a + 50000) for a in range(A, B, 50000)
]


def require(ok, msg):
    if not ok:
        raise ValueError(msg)


def merge(rows, gap=0):
    result = []
    for a, b in sorted(rows):
        if result and a <= result[-1][1] + gap:
            result[-1] = result[-1][0], max(b, result[-1][1])
        elif a < b:
            result.append((a, b))
    return result


def intersect(xs, ys):
    i, j = 0, 0
    while i < len(xs) and j < len(ys):
        a, b = xs[i]
        c, d = ys[j]
        if min(b, d) > max(a, c):
            yield max(a, c), min(b, d)
        i += b <= d
        j += d <= b


def span(xs):
    return sum(b - a for a, b in xs)


def dictionary(name, files):
    fasta, digest = REFS[name]
    fai = Path(str(fasta) + '.fai')
    data = fai.read_bytes()
    files.add(fai)
    require(hashlib.sha256(data).hexdigest() == digest, 'Unexpected graph index ' + str(fai))
    return {x.split()[0]: int(x.split()[1]) for x in data.decode().splitlines()}


def project(work, target, files, tools):
    require(HAL.stat().st_size == 13987989929, 'Unexpected Round 1 HAL size')
    files.add(HAL)
    stats, lift = tools['halStats'], tools['halLiftover']
    require(stats and lift, 'HAL tools missing')
    source = dictionary('Chimp', files)
    sizes = dictionary(target, files)
    for name, s in [('Chimp', source), (target, sizes)]:
        out = subprocess.check_output([stats, str(HAL), '--chromSizes', name], text=True)
        require(
            {x.split()[0]: int(x.split()[1]) for x in out.splitlines() if x.strip()} == s,
            'HAL dictionary mismatch ' + name,
        )
    raw, bed = work / (target + '.psl'), work / 'locus.bed'
    if not (work / 'halLiftover_help.txt').exists():
        version = subprocess.run([lift, '--help'], capture_output=True, text=True)
        (work / 'halLiftover_help.txt').write_text(version.stdout + version.stderr)
    bed.write_text(f'{CHR}\t{A}\t{B}\tbarney\t0\t+\n')
    cmd = [lift, str(HAL), 'Chimp', str(bed), target, str(raw), '--bedType', '6', '--outPSLWithName']
    p = subprocess.run(cmd, capture_output=True, text=True)
    require(p.returncode == 0, 'HAL liftover failed ' + p.stderr[-500:])
    blocks = set()
    with raw.open() as stream, gzip.open(str(raw) + '.gz', 'wt') as archive:
        for line in stream:
            if line.strip():
                archive.write(line)
                for name, ch, q, e, tc, t, u, st in decode_named_hal_psl(line, source, sizes):
                    require(name == 'barney' and ch == CHR and A <= q < e <= B, 'Unexpected HAL source')
                    blocks.add((tc, t, u, q, e, st))
    raw.unlink()
    return sorted(blocks)


def ambiguity(blocks):
    by_line = defaultdict(list)
    for chrom, t, u, q, e, strand in blocks:
        by_line[chrom, strand, t - q if strand == '+' else u + q].append((q, e))
    counts = Counter()
    for rows in by_line.values():
        for a, b in merge(rows):
            counts[a] += 1
            counts[b] -= 1
    coverage = 0
    prev = A
    for pos in sorted(counts):
        if coverage > 1 and prev < pos:
            yield prev, pos
        coverage += counts[pos]
        prev = pos


def anchor(block, left, right):
    _, a, b, q, e, strand = block
    start, end = max(a, left), min(b, right)
    require(start < end, 'No intersection')
    return (q + start - a, q + end - a) if strand == '+' else (q + b - end, q + b - start)


def tabix(path, files):
    import pysam

    for suffix in ('.tbi', '.csi'):
        index = Path(str(path) + suffix)
        if index.is_file():
            files.update([path, index])
            return pysam.TabixFile(str(path), index=str(index))
    raise FileNotFoundError('Missing tabix data or index for ' + str(path))


def features(path, blocks, files, genome):
    by_chrom = defaultdict(list)
    for block in blocks:
        by_chrom[block[0]].append(block)
    spans = []
    with tabix(path, files) as tab:
        sizes = dictionary(genome, files)
        require(tab.contigs and set(tab.contigs) & set(sizes), 'GFF dictionary mismatch')
        for chrom, parts in by_chrom.items():
            parts.sort(key=lambda x: x[1])
            if chrom not in tab.contigs:
                require(set(tab.contigs) <= set(sizes), 'Missing or ambiguous track chromosome')
                continue
            windows = merge([(a, b) for _, a, b, *_ in parts], gap=50000)
            records = set()
            for lo, hi in windows:
                for row in tab.fetch(chrom, lo, hi):
                    f = row.split('\t')
                    require(len(f) == 9 and f[0] == chrom, 'Unexpected GFF3 row')
                    a, b = int(f[3]) - 1, int(f[4])
                    require(0 <= a < b <= sizes[chrom], 'Invalid GFF3 coordinates')
                    at = dict(kv.split('=', 1) for kv in f[8].split(';') if '=' in kv)
                    label = next(
                        (
                            unquote(at[k])
                            for k in ('gene_name', 'geneName', 'Name', 'gene_id', 'gene', 'ID', 'Parent')
                            if at.get(k)
                        ),
                        f[2],
                    )
                    records.add((a, b, label, f[2], f[8]))
            idx = 0
            for a, b, label, kind, attr in sorted(records):
                while idx < len(parts) and parts[idx][2] <= a:
                    idx += 1
                j = idx
                fragments = []
                while j < len(parts) and parts[j][1] < b:
                    if parts[j][2] > a:
                        fragments.append(anchor(parts[j], a, b))
                    j += 1
                for lo, hi in merge(fragments):
                    spans.append((lo, hi, label, kind, chrom, a, b, attr))
    return spans


def native_data(files):
    import pysam, inputs

    p = inputs.paths(CHR)
    refs = []
    for x in (p['ref'], REFS['Chimp'][0]):
        fai = Path(str(x) + '.fai')
        require(fai.is_file(), 'Missing FAI ' + str(fai))
        files.update([x, fai])
        with pysam.FastaFile(str(x), filepath_index=str(fai)) as h:
            require(h.get_reference_length(CHR) == SIZE, 'Native sequence length changed')
            refs.append(h.fetch(CHR, L, R).upper())
    require(
        dictionary('Chimp', files)[CHR] == SIZE and refs[0] == refs[1] and len(refs[0]) == R - L,
        'Native reference and Chimp graph input DNA differ',
    )
    return hashlib.sha256(refs[0].encode()).hexdigest()


def masks(files):
    import inputs, score
    from contextlib import ExitStack

    paths = inputs.paths(CHR)
    with ExitStack() as stack:
        tabs = {
            k: stack.enter_context(tabix(paths[v], files))
            for k, v in [
                ('callable', 'mask'),
                ('phase', 'phase'),
                ('qualified', 'asm'),
                ('context', 'context'),
            ]
        }
        _, _, _, truth = score._reference(tabs, CHR, A, B)
        tags = {'genotype_callable': [], 'SIMPLE_REPEAT': [], 'CONSENSUS_SV': []}
        for key in ('callable', 'context'):
            for row in tabs[key].fetch(CHR, L, R):
                r = row.split('\t')
                for tag in (['genotype_callable'] if key == 'callable' else r[3].split(',')):
                    if tag in tags:
                        tags[tag].append((max(L, int(r[1])), min(R, int(r[2]))))
    valid = merge(tags['genotype_callable'])
    require(
        span(intersect(valid, [(F, G)])) == 7049 and span(intersect(valid, [(A, B)])) == 102716,
        'Callable mask differs from the scored Barney study',
    )
    sites = sorted(
        (v.pos, v.end)
        for v in truth.values()
        if score._kind(v) == 'snp' and tuple(sorted(v.gt)) == (0, 1)
    )
    require(len(sites) == 365 and span(intersect(sites, [(F, G)])) == 132, 'Assembly SNP count mismatch')
    return valid, sites, tags


def run(work: Path, threads: int) -> dict:
    import locus_risk

    work = Path(work)
    files, errors = set(), {}
    tracks, align, genes = {}, {}, {}
    tools = {x: shutil.which(x) for x in ('halStats', 'halLiftover')}
    lines = [
        'CM054450.2 corresponds to mPanTro3_chr16_hap_1_hsa15. Yoo et al. Table II.7, row 33 gives SF1 centromere boundaries of 18,528,495 and 20,942,929. They cover about 94.3% of the window and all of 18.70 to 18.75 Mb.'
    ]
    result = dict(
        chrom=CHR,
        start=A,
        end=B,
        summary=lines,
        errors=errors,
        tools=tools,
        genes=genes,
        graph='Full nine-input HAL. Default paralogy search. Aligned blocks only. Multiplicity does not establish copy number.',
        citation='Yoo et al. supplementary workbook, sheet 7 row 33, pCen and qCen. Boundary difference equals reported size. BED0 convention for overlap.',
    )
    try:
        result['path_sequence_sha256_18_19_5Mb'] = native_data(files)
    except Exception as err:
        errors['Chimp_path'] = str(err)
    valid = sites = None
    try:
        valid, sites, tags = masks(files)
        for key, rows in tags.items():
            tracks['Barney_' + key] = [(a, b, key) for a, b in rows]
    except Exception as err:
        errors['assembly'] = str(err)
    tracks['Chimp_Yoo_SF1_centromere'] = [(18528495, R, 'SF1')]
    for name, rows, error in locus_risk.native_tracks(files):
        if error:
            errors[name] = error
        else:
            tracks[name] = rows
    if 'Chimp_path' not in errors:
        for genome, group in TRACKS.items():
            if genome == 'Chimp':
                blocks = [(CHR, L, R, L, R, '+')]
            else:
                try:
                    blocks = project(work, genome, files, tools)
                    mapped = merge([(q, e) for ch, t, u, q, e, st in blocks])
                    align[genome] = mapped
                    tracks[genome + '_aligned'] = [(a, b, 'aligned') for a, b in mapped]
                    tracks[genome + '_multi'] = [(a, b, 'multi') for a, b in ambiguity(blocks)]
                    lines.append(
                        f'{genome} HAL alignment covers {span(mapped):,} / 500,000 bp and {span(intersect(mapped,[(F,G)])):,} / 50,000 bp in the focus bin.'
                    )
                    if not mapped:
                        errors[genome] = 'No aligned bases for target annotations'
                        continue
                except Exception as err:
                    errors[genome] = str(err)
                    continue
            for key, trackid in group.items():
                name = genome + '_' + key
                path = (
                    SAT
                    if key == 'satellite_arrays'
                    else CORE / 'browser_candidate/browser/tracks' / trackid / 'features.gff3.gz'
                )
                try:
                    rows = features(path, blocks, files, genome)
                    tracks[name] = rows
                    if key.endswith('genes'):
                        labels = sorted(
                            {
                                r[2]
                                for r in rows
                                if r[0] < B and A < r[1] and r[3].lower() in ('gene', 'pseudogene')
                            }
                        )
                        genes[genome] = labels
                        body = ', '.join(labels[:12]) if labels else 'no explicit gene features'
                        lines.append(
                            f'{genome} gene records overlapping the study window include ' + body + '.'
                            if labels
                            else f'{genome} has {body} in the queried intervals.'
                        )
                        if not labels and any(r[0] < B and A < r[1] for r in rows):
                            lines.append('Other gene-track features are listed in graph_features.tsv.gz.')
                except Exception as err:
                    errors[name] = str(err)
    result['files'] = sorted(map(str, files))
    stats = []
    with gzip.open(work / 'graph_features.tsv.gz', 'wt') as out:
        writer = csv.writer(out, delimiter='\t', lineterminator='\n')
        writer.writerow(
            'track chrom start end label feature source_chrom source_start source_end attributes'.split()
        )
        for key, rows in tracks.items():
            for a, b, label, *detail in rows:
                writer.writerow([key, CHR, a, b, label, *(detail or ['.'] * 5)])
            genome = key.split('_')[0]
            spans = merge([(a, b) for a, b, *_ in rows])
            for binname, a, b in BINS:
                if genome in align and binname in ('left', 'right'):
                    continue
                view = [(a, b)]
                within = list(intersect(spans, view))
                callable_bin = list(intersect(valid, view)) if valid is not None else []
                site_bin = list(intersect(sites, view)) if sites is not None and A <= a < b <= B else None
                mapped_bp = span(intersect(align[genome], view)) if genome in align else None
                measurable = mapped_bp != 0 or key.endswith('_aligned')
                stats.append(
                    dict(
                        track=key,
                        region=binname,
                        chrom=CHR,
                        start=a,
                        end=b,
                        aligned_bp=mapped_bp,
                        overlap_bp=span(within) if measurable else None,
                        callable_bp=span(callable_bin) if valid is not None else None,
                        overlap_callable_bp=(
                            span(intersect(callable_bin, within))
                            if measurable and valid is not None
                            else None
                        ),
                        assembly_het_snps=len(site_bin) if site_bin is not None else None,
                        overlapping_het_snps=(
                            span(intersect(site_bin, within))
                            if measurable and site_bin is not None
                            else None
                        ),
                    )
                )
    with (work / 'graph_context.tsv').open('w') as out:
        w = csv.DictWriter(out, fieldnames=list(stats[0]), delimiter='\t', lineterminator='\n')
        w.writeheader()
        w.writerows(stats)
    result['focus'] = {r['track']: r for r in stats if r['region'] == 'focus'}
    result['window'] = {r['track']: r for r in stats if r['region'] == 'window'}
    for key in [
        'Chimp_Yoo_SF1_centromere',
        'Chimp_RepeatMasker',
        'Chimp_CenSat',
        'Chimp_SD',
        'Chimp_satellite_arrays',
        'Barney_SIMPLE_REPEAT',
        'Barney_CONSENSUS_SV',
    ]:
        if key in result['focus']:
            r = result['focus'][key]
            note = f"{key} covers {result['window'][key]['overlap_bp']:,} bp of the window and {r['overlap_bp']:,} bp of the focus bin"
            if valid is not None:
                note += f", including {r['overlap_callable_bp']:,} / 7,049 callable bp and {r['overlapping_het_snps']} / 132 assembly SNPs"
            lines.append(note + '.')
    if align:
        lines.append(
            'Anc1 and hs1 annotations cover only HAL-aligned bases. Unaligned sequence remains unassessed. Multiple matches cannot establish donor copy number.'
        )
    if errors:
        lines.append(
            'Unavailable evidence is unknown. Check the track errors for '
            + ', '.join(sorted(errors))
            + '.'
        )
    result['status'] = 'partial' if errors else 'complete'
    return result
