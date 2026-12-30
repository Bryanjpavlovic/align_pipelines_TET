#!/usr/bin/env python3
"""Prepare native CHM13 phasing/QC resources; no population read remapping.

Downloads are resumable .partial files; completed native files are Nextflow
outputs. This worker installs no software and creates no provenance gate files.
"""
import argparse
import concurrent.futures
import gzip
import json
import math
import os
from pathlib import Path
import subprocess
import sys
import time
import urllib.error
import urllib.request

BASE = 'https://s3-us-west-2.amazonaws.com/human-pangenomics/T2T/CHM13/assemblies/'
PANEL_URL = (BASE + 'variants/1000_Genomes_Project/chm13v2.0/Phased_SHAPEIT5_v1.1/'
             '1KGP.CHM13v2.0.whole_genome.recalibrated.snp_indel.pass.phased.native_maps.biallelic.2504.bcf.gz')
MAP_BASE = ('https://raw.githubusercontent.com/JosephLalli/phasing_T2T/'
            '2650aee3b591669f98490e9c96e533a8b7697651/resources/recombination_maps/t2t_native_scaled_maps/')
SITES_URL = 'https://github.com/brentp/somalier/files/9954286/sites.chm13v2.T2T.vcf.gz'
LABELS_URL = 'https://raw.githubusercontent.com/brentp/somalier/v0.3.7/scripts/ancestry-labels-1kg.tsv'
AUTOSOMES = [f'chr{i}' for i in range(1, 23)]


def run(command, stdout=None):
    print('+ ' + ' '.join(map(str, command)), file=sys.stderr, flush=True)
    subprocess.run(list(map(str, command)), check=True, stdout=stdout)


def capture(command):
    return subprocess.check_output(list(map(str, command)), text=True)


def download(url, destination):
    """Resume HTTP ranges, restarting safely if the server ignores Range."""
    destination = Path(destination)
    destination.parent.mkdir(parents=True, exist_ok=True)
    if destination.is_file() and destination.stat().st_size:
        return destination
    part = destination.with_name(destination.name + '.partial')
    for attempt in range(5):
        offset = part.stat().st_size if part.exists() else 0
        headers = {'User-Agent': 'WGS-cohort-resources/1.0'}
        if offset:
            headers['Range'] = f'bytes={offset}-'
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers=headers), timeout=90) as response:
                append = offset > 0 and response.status == 206
                if append and not response.headers.get('Content-Range', '').startswith(f'bytes {offset}-'):
                    raise ValueError(f'Unexpected Content-Range for {url}')
                expected = response.headers.get('Content-Length')
                received = 0
                with part.open('ab' if append else 'wb') as handle:
                    while block := response.read(4 * 1024 * 1024):
                        handle.write(block)
                        received += len(block)
                if expected is not None and received != int(expected):
                    raise IOError(f'Incomplete response for {url}: {received}/{expected}')
            if not part.stat().st_size:
                raise IOError(f'Empty download: {url}')
            part.replace(destination)
            return destination
        except urllib.error.HTTPError as exc:
            if exc.code == 416 and offset:
                # Server says the complete remote object is already in .partial.
                size = exc.headers.get('Content-Range', '').split('/')[-1]
                if size.isdigit() and int(size) == offset:
                    part.replace(destination)
                    return destination
            if attempt == 4:
                raise
        except (OSError, ValueError):
            if attempt == 4:
                raise
        time.sleep(min(2 ** attempt, 16))
    raise RuntimeError(f'Download failed: {url}')


def prepare_panel(args):
    out = Path(args.output_dir).resolve()
    out.mkdir(parents=True, exist_ok=True)
    if args.panel:
        source = Path(args.panel).resolve(strict=True)
        source_index = Path(str(source) + '.csi')
        if not source.is_file() or not source.stat().st_size or not source_index.is_file() or not source_index.stat().st_size:
            raise ValueError(f'Required native human panel and CSI index are missing: {source}')
        for source_path, name in ((source, 'panel.bcf'), (source_index, 'panel.bcf.csi')):
            destination = out / name
            if destination.exists() or destination.is_symlink():
                if destination.resolve() != source_path:
                    raise ValueError(f'Refusing to replace existing panel product: {destination}')
            else:
                destination.symlink_to(source_path)
        panel = out / 'panel.bcf'
    else:
        panel = download(PANEL_URL, out / 'panel.bcf')
        download(PANEL_URL + '.csi', out / 'panel.bcf.csi')
    samples = capture([args.bcftools, 'query', '-l', panel]).splitlines()
    if len(samples) != 2504 or len(set(samples)) != 2504:
        raise ValueError(f'Expected the released 2504-sample panel; found {len(samples)}')
    counts = capture([args.bcftools, 'index', '-s', panel])
    available = {line.split('\t')[0]: int(line.split('\t')[2]) for line in counts.splitlines()}
    if any(available.get(chrom, 0) == 0 for chrom in AUTOSOMES + ['chrX']):
        raise ValueError('Panel is missing variants on an expected autosome or chrX')
    (out / 'panel.contigs.tsv').write_text(counts)
    return panel


def validate_map(path):
    previous_pos = -1
    previous_cm = -1.0
    records = 0
    first_pos = None
    with gzip.open(path, 'rt') as handle:
        header = handle.readline().split()
        if header != ['pos', 'cM/Mb', 'cM']:
            raise ValueError(f'Unexpected native map header: {path}: {header}')
        for line in handle:
            fields = line.split()
            if not fields or not fields[0].isdigit():
                continue
            position, cm = int(fields[0]), float(fields[2])
            if first_pos is None:
                first_pos = position
            if position <= previous_pos or cm < previous_cm:
                raise ValueError(f'Nonmonotone genetic map: {path}')
            previous_pos, previous_cm = position, cm
            records += 1
    if records < 2:
        raise ValueError(f'Empty genetic map or Git symlink text instead of gzip: {path}')
    if path.name == 'PAR1.gmap.gz' and not (0 < first_pos < previous_pos <= 2394410):
        raise ValueError('PAR1 map is outside native CHM13 chrX PAR1 coordinates')
    if path.name == 'PAR2.gmap.gz' and not (153925834 <= first_pos < previous_pos <= 154259566):
        raise ValueError('PAR2 map must retain absolute native CHM13 chrX coordinates')


def prepare_maps(args):
    out = Path(args.output_dir).resolve()
    par = download(BASE + 'analysis_set/chm13v2.0_PAR.bed', out / 'chm13.par.bed')
    expected = [('chrX', 0, 2394410), ('chrX', 153925834, 154259566),
                ('chrY', 0, 2458320), ('chrY', 62122809, 62460029)]
    observed = [(x[0], int(x[1]), int(x[2])) for x in
                (line.split() for line in par.read_text().splitlines()) if x]
    if observed != expected:
        raise ValueError('Official CHM13v2 PAR intervals changed; inspect before use')
    def one(chrom):
        # Plain PAR1/PAR2 in the source tree are Git symlinks, not gzip files.
        source = 'chr' + chrom if chrom.startswith('PAR') else chrom
        path = download(MAP_BASE + source + '.t2t.scaled.gmap.gz', out / 'maps' / f'{chrom}.gmap.gz')
        validate_map(path)
    with concurrent.futures.ThreadPoolExecutor(max_workers=min(args.threads, 4)) as pool:
        list(pool.map(one, AUTOSOMES + ['chrX', 'PAR1', 'PAR2']))


def single_info_number(record, tag):
    """Read one numeric INFO value across scalar and singleton-vector headers.

    pysam follows the VCF Number declaration: Number=1 produces a scalar,
    while Number=A or Number=. can produce a tuple even for one value.
    In particular, bcftools 1.20 +fill-tags emits F_MISSING with Number=.
    Do not silently choose among multiple values or accept missing/NaN values.
    """
    value = record.info.get(tag)
    if isinstance(value, (tuple, list)):
        if len(value) != 1:
            raise ValueError(f'Expected one {tag} value at {record.contig}:{record.pos}; '
                             f'observed {value!r}')
        value = value[0]
    if (isinstance(value, bool) or not isinstance(value, (int, float))
            or not math.isfinite(value)):
        raise ValueError(f'Expected finite numeric {tag} at {record.contig}:{record.pos}; '
                         f'observed {value!r}')
    return value


def write_verifybamid_reference(source, destination):
    """Export selected QC markers with the literal PASS required by VerifyBamID.

    PASS describes this derived marker set's QC, not a restored upstream label.
    The input panel and Somalier resources keep their original FILTER values.
    """
    import pysam
    autosomes = set(AUTOSOMES)
    counts = {'records': 0, 'unset_filters_normalized': 0,
              'excluded_missingness_ge_0_2': 0}
    with pysam.VariantFile(str(source)) as incoming:
        header = incoming.header.copy()
        header.add_meta('phasing_qc_verifybamid_filter', value=(
            'PASS denotes derived QC marker selection: exact Somalier allele match; '
            'reference-checked biallelic autosomal SNP; polymorphic; F_MISSING<0.2. '
            'Unset upstream FILTER is normalized only in this VerifyBamID resource.'))
        with pysam.VariantFile(str(destination), 'wz', header=header) as outgoing:
            for record in incoming:
                if record.contig not in autosomes:
                    continue
                filters = set(record.filter.keys())
                if filters - {'PASS'}:
                    raise ValueError(f'Failed marker cannot be relabelled PASS: '
                                     f'{record.contig}:{record.pos}: {sorted(filters)}')
                if (len(record.alleles or ()) != 2 or
                        any(len(a) != 1 or a not in 'ACGT' for a in record.alleles)):
                    raise ValueError(f'VerifyBamID marker is not a biallelic SNP: '
                                     f'{record.contig}:{record.pos}')
                af = single_info_number(record, 'AF')
                if not 0 < af < 1 or 'GT' not in record.format:
                    raise ValueError(f'VerifyBamID marker needs polymorphic AF and GT: '
                                     f'{record.contig}:{record.pos}')
                missing = single_info_number(record, 'F_MISSING')
                if not 0 <= missing <= 1:
                    raise ValueError(f'Invalid F_MISSING at {record.contig}:{record.pos}')
                if missing >= 0.2:
                    counts['excluded_missingness_ge_0_2'] += 1
                    continue
                counts['unset_filters_normalized'] += int(not filters)
                record.translate(header)
                record.filter.clear()
                record.filter.add('PASS')
                outgoing.write(record)
                counts['records'] += 1
    return counts


def prepare_qc(args):
    import pysam
    out = Path(args.output_dir).resolve()
    out.mkdir(parents=True, exist_ok=True)
    reference, panel = Path(args.reference).resolve(), Path(args.panel).resolve()
    upstream = download(SITES_URL, out / 'upstream.sites.vcf.gz')
    labels_source = download(LABELS_URL, out / 'upstream.labels.tsv')
    sorted_sites = out / 'upstream.sorted.vcf.gz'
    run([args.bcftools, 'sort', '-T', out / 'sort', '-Oz', '-o', sorted_sites, upstream])
    run([args.bcftools, 'index', '-ft', sorted_sites])
    subset, annotated, matched = [out / name for name in ['panel.subset.bcf', 'panel.annotated.bcf', 'panel.markers.bcf']]
    # The released, prefiltered SHAPEIT panel stores FILTER="."; requiring
    # literal PASS here removes its records. Accept unset or PASS panel FILTER,
    # while retaining the exclusion of explicitly failed records. This policy
    # applies only to reference QC markers, not to the sample's variant calls.
    run([args.bcftools, 'view', '-R', sorted_sites, '--regions-overlap', '0', '-m2', '-M2',
         '-v', 'snps', '-f', '.,PASS', '-Ob', '-o', subset, '--threads', max(0, args.threads - 1), panel])
    run([args.bcftools, '+fill-tags', subset, '-Ob', '-o', annotated, '--', '-t', 'AF,F_MISSING'])
    run([args.bcftools, 'index', '-f', annotated])
    run([args.bcftools, 'isec', '-c', 'none', '-n=2', '-w1', '-Ob', '-o', matched, annotated, sorted_sites])
    clean = out / 'panel.qc.bcf'
    run([args.bcftools, 'view', '-i', 'INFO/AF>0 && INFO/AF<1',
         '-Ob', '-o', clean, matched])
    run([args.bcftools, 'index', '-f', clean])
    sites = out / 'sites.vcf.gz'
    run([args.bcftools, 'view', '-G', '-Oz', '-o', sites, clean])
    run([args.bcftools, 'index', '-ft', sites])
    counts = {}
    with pysam.FastaFile(str(reference)) as fasta, pysam.VariantFile(str(sites)) as vcf:
        for record in vcf:
            if record.contig not in fasta.references:
                raise ValueError(f'QC marker contig absent from reference: {record.contig}')
            if fasta.fetch(record.contig, record.start, record.stop).upper() != record.ref.upper():
                raise ValueError(f'QC marker REF mismatch: {record.contig}:{record.pos}')
            counts[record.contig] = counts.get(record.contig, 0) + 1
    autosomal_count = sum(counts.get(chrom, 0) for chrom in AUTOSOMES)
    if not 0 < autosomal_count < 65536:
        raise ValueError(f'Somalier needs 1..65535 autosomal markers; observed {autosomal_count}')
    samples = capture([args.bcftools, 'query', '-l', clean]).splitlines()
    label_map = {}
    for line in labels_source.read_text().splitlines():
        if line and not line.startswith('#'):
            sample, population, *_ = line.split('\t')
            label_map[sample] = population
    missing = set(samples) - set(label_map)
    if missing:
        raise ValueError(f'Missing population labels for {sorted(missing)}')
    (out / 'labels.tsv').write_text('#sample\tsuperpop\n' + ''.join(f'{s}\t{label_map[s]}\n' for s in samples))
    sketches = out / 'somalier'
    sketches.mkdir(exist_ok=True)
    run([args.somalier, 'extract', '--sites', sites, '-f', reference, '-d', sketches, clean])
    if len(list(sketches.glob('*.somalier'))) != len(samples):
        raise ValueError('Somalier did not produce one sketch for every reference sample')
    svd = out / 'verifybamid2'
    svd.mkdir(exist_ok=True)
    ref_vcf = svd / 'panel.vcf.gz'
    # These are VerifyBamID2's documented custom-resource requirements, not
    # extra sample-call quality thresholds or ancestry classification cutoffs.
    # VerifyBamID 2.0.3 rejects FILTER="." even after upstream selection.
    # Mark only this derived, QC-passing resource as PASS; never modify the panel.
    svd_export = write_verifybamid_reference(clean, ref_vcf)
    run([args.bcftools, 'index', '-ft', ref_vcf])
    svd_count = int(capture([args.bcftools, 'index', '-n', ref_vcf]).strip())
    if svd_count < 5000:
        raise ValueError(f'VerifyBamID2 requires at least 5000 custom SVD markers; found {svd_count}')
    run([args.verifybamid, '--RefVCF', ref_vcf, '--Reference', reference,
         '--NumPC', '4', '--NumSVDPCs', '4', '--GramSVD', '--NumThread', args.threads])
    for suffix in ['UD', 'mu', 'bed']:
        source = Path(str(ref_vcf) + '.' + suffix)
        if not source.is_file() or not source.stat().st_size:
            raise ValueError(f'VerifyBamID2 did not create {source}')
        source.replace(svd / ('panel.' + suffix))
    optional_v = Path(str(ref_vcf) + '.V')
    if optional_v.exists():
        optional_v.replace(svd / 'panel.V')
    (out / 'marker_counts.json').write_text(json.dumps({'per_contig': counts,
        'autosomal_svd_markers': svd_count, 'reference_samples': len(samples),
        'svd_num_pc': 4, 'verifybamid_export': svd_export}, indent=2) + '\n')
    # Keep only the compact, reused native products, not intermediate genotype copies.
    for path in [subset, annotated, matched, clean, sorted_sites, upstream, labels_source, ref_vcf]:
        path.unlink(missing_ok=True)
        for extension in ['.csi', '.tbi']:
            Path(str(path) + extension).unlink(missing_ok=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('action', choices=['panel', 'maps', 'qc-assets', 'all'])
    parser.add_argument('--output-dir', required=True)
    parser.add_argument('--panel', help='Existing native CHM13 panel for panel/all reuse or QC-asset input')
    parser.add_argument('--reference')
    parser.add_argument('--threads', type=int, default=2)
    parser.add_argument('--bcftools', default='bcftools')
    parser.add_argument('--somalier', default='somalier')
    parser.add_argument('--verifybamid', default='VerifyBamID')
    args = parser.parse_args()
    if args.threads < 1:
        parser.error('--threads must be positive')
    if args.action in ['qc-assets', 'all'] and not args.reference:
        parser.error('--reference is required for QC assets')
    if args.action == 'qc-assets' and not args.panel:
        parser.error('--panel is required for qc-assets')
    out = Path(args.output_dir).resolve()
    out.mkdir(parents=True, exist_ok=True)
    os.environ['TMPDIR'] = str(out / 'tmp')
    os.environ['OMP_NUM_THREADS'] = str(args.threads)
    os.environ['OPENBLAS_NUM_THREADS'] = '1'
    os.environ['MKL_NUM_THREADS'] = '1'
    Path(os.environ['TMPDIR']).mkdir(exist_ok=True)
    if args.action in ['panel', 'all']:
        args.panel = str(prepare_panel(args))
    if args.action in ['maps', 'all']:
        prepare_maps(args)
    if args.action in ['qc-assets', 'all']:
        if args.action == 'all':
            args.output_dir = str(out / 'qc_assets')
        prepare_qc(args)


if __name__ == '__main__':
    main()
