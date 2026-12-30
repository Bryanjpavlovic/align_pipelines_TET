#!/usr/bin/env python3
"""Prepare GCA_029289425.2 from the local graph FASTA and pinned small assets.

No genome download and no source mutation. Emit the existing cohort analysis
reference schema, with explicit callability when exact-version PARs are absent.
"""
from __future__ import annotations
import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess


def require(ok, message):
    if not ok:
        raise ValueError(message)


def sha_file(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda: stream.read(4 * 1024 * 1024), b''):
            h.update(block)
    return h.hexdigest()


def digest(sequence):
    return hashlib.sha256(sequence).hexdigest()


def stamp(path):
    path = Path(path).resolve(strict=True)
    st = path.stat()
    return {'path': str(path), 'bytes': st.st_size, 'mtime_ns': st.st_mtime_ns}


def fasta_records(path):
    name, parts = None, []
    with Path(path).open('rb') as stream:
        for line in stream:
            if line.startswith(b'>'):
                if name is not None:
                    yield name, b''.join(parts).upper()
                name, parts = line[1:].split()[0].decode('ascii'), []
            elif line.strip():
                require(name is not None, 'Sequence before FASTA header')
                parts.append(line.strip())
    if name is not None:
        yield name, b''.join(parts).upper()


def fasta_index(path):
    result = {}
    with Path(path).open() as stream:
        for line in stream:
            cols = line.rstrip('\n').split('\t')
            require(len(cols) == 5 and cols[0] not in result, 'Malformed or duplicate FASTA index row')
            result[cols[0]] = int(cols[1])
    return result


def write_record(stream, name, sequence):
    stream.write(b'>' + name.encode('ascii') + b'\n')
    for start in range(0, len(sequence), 800000):
        block = sequence[start:start + 800000]
        stream.write(b'\n'.join(block[i:i + 80] for i in range(0, len(block), 80)) + b'\n')


def asset(config_path, entry):
    path = (config_path.parent / entry['file']).resolve(strict=True)
    require(sha_file(path) == entry['sha256'], 'Packaged reference asset checksum mismatch: ' + str(path))
    return path


def check_metadata(config, report):
    text = report.read_text()
    require(any(line.startswith('# GenBank assembly accession:') and
                line.split(':', 1)[1].strip().split()[0] == config['assembly'] for line in text.splitlines()),
            'Assembly report belongs to a different version')
    require(any(line.startswith('# Assembly name:') and line.split(':', 1)[1].strip() == config['assembly_name']
                for line in text.splitlines()), 'Assembly report name differs')
    observed, chromosomes = {}, {}
    for line in text.splitlines():
        if not line or line.startswith('#'):
            continue
        cols = line.split('\t')
        require(len(cols) >= 9, 'Malformed assembly report row')
        name, role, chrom, location, genbank, relationship, refseq, unit, length = cols[:9]
        if genbank == 'na':
            continue
        require(genbank not in observed, 'Duplicate GenBank accession in assembly metadata')
        observed[genbank] = int(length)
        if role == 'assembled-molecule' and location == 'Chromosome':
            chromosomes[genbank] = chrom
    require(observed == config['source_lengths'], 'Source dictionary differs from exact assembly report')
    require(set(chromosomes) == set(config['nuclear_lengths']), 'Primary chromosome role mismatch')
    require(chromosomes[config['x_contig']] == 'X' and chromosomes[config['y_contig']] == 'Y', 'X/Y role mismatch')
    require(set(config['autosomes']) == {c for c, role in chromosomes.items() if role not in ('X', 'Y')}, 'Autosome role mismatch')
    return chromosomes


def check_intervals(config):
    x, y = config['x_contig'], config['y_contig']
    pars = config['par_intervals']
    require(set(pars) == {x, y}, 'PAR mapping must explicitly include X and Y')
    qualified = config['par_status'] == 'qualified'
    require(qualified or config['par_status'] == 'unqualified', 'Unknown PAR qualification state')
    for chrom, spans in pars.items():
        require(bool(spans) == qualified, 'Unqualified PAR boundaries must not be populated')
        previous = 0
        for pair in spans:
            require(len(pair) == 2 and all(type(n) is int for n in pair), 'PAR requires integer start/end')
            start, end = pair
            require(previous <= start < end <= config['source_lengths'][chrom], 'Invalid PAR coordinates')
            previous = end
    return qualified


def write_policy(out, config, lengths, nuclear, autosomes, qualified):
    x, y, mt = (config[k] for k in ('x_contig', 'y_contig', 'mt_contig'))
    pars = config['par_intervals']
    for name, selected in [('par.bed', (x, y)), ('par_x.bed', (x,)), ('masked_y.bed', (y,))]:
        (out / name).write_text(''.join(f'{c}\t{s}\t{e}\n' for c in selected for s, e in pars[c]))
    (out / 'nuclear_contigs.txt').write_text('\n'.join(nuclear) + '\n')
    (out / 'autosomes.txt').write_text('\n'.join(autosomes) + '\n')
    callability = {
        'male': {'allowed_nuclear_contigs': nuclear if qualified else autosomes, 'held_contigs': [] if qualified else [x, y]},
        'female': {'allowed_nuclear_contigs': [c for c in nuclear if c != y], 'held_contigs': [y]},
        'mitochondria': {'allowed_contig': mt, 'ploidy': 1},
        'unplaced': {'mapping_only': config['unplaced_contigs']},
        'par_status': config['par_status'], 'hold_reason': None if qualified else config['sex_chromosome_hold_reason'],
    }
    rows = []
    for sex in ('male', 'female'):
        for chrom in nuclear + [mt]:
            if chrom in autosomes or (sex == 'female' and chrom == x):
                rows.append(f'{sex}\t{chrom}\t0\t{lengths[chrom]}\t2\tcall\n')
            elif chrom == mt:
                rows.append(f'{sex}\t{chrom}\t0\t{lengths[chrom]}\t1\tcall\n')
            elif sex == 'female' or not qualified:
                rows.append(f'{sex}\t{chrom}\t0\t{lengths[chrom]}\t.\thold\n')
            else:
                cursor = 0
                for start, end in pars[chrom]:
                    if cursor < start:
                        rows.append(f'{sex}\t{chrom}\t{cursor}\t{start}\t1\tcall\n')
                    rows.append(f'{sex}\t{chrom}\t{start}\t{end}\t{2 if chrom == x else 0}\t{("call" if chrom == x else "masked")}\n')
                    cursor = end
                if cursor < lengths[chrom]:
                    rows.append(f'{sex}\t{chrom}\t{cursor}\t{lengths[chrom]}\t1\tcall\n')
    # Preserve the existing four-column caller-reference profile; sex-specific
    # authorization and held-contig reasons live in the explicit JSON receipt.
    for sex, name in [('male', 'calling_ploidy.tsv'), ('female', 'calling_ploidy.female.tsv')]:
        data = [line.rstrip('\n').split('\t') for line in rows]
        profile = ['\t'.join(row[1:5]) + '\n' for row in data if row[0] == sex and row[5] != 'hold']
        (out / name).write_text('contig\tstart0\tend\tploidy\n' + ''.join(profile))
    (out / 'callability.json').write_text(json.dumps(callability, indent=2) + '\n')
    return callability


def prepare(args):
    config_path = Path(args.config).resolve(strict=True)
    config = json.loads(config_path.read_text())
    require(config['schema'] == 'bonobo_analysis_reference_config_v1', 'Unexpected bonobo config schema')
    require(config['assembly'] == 'GCA_029289425.2' and config['species'] == 'bonobo', 'Wrong native assembly')
    source = Path(args.source_fasta or config['source_fasta']).resolve(strict=True)
    source_fai = Path(str(source) + '.fai')
    source_stamp = stamp(source)
    require(source_stamp['bytes'] == config['source_fasta_bytes'], 'Source FASTA size differs from registry')
    if not args.source_fasta:
        require(source_stamp['mtime_ns'] == config['source_fasta_mtime_ns'], 'Source FASTA modification time differs from registry')
    require(sha_file(source_fai) == config['source_fai_sha256'], 'Source FAI differs from qualified registry')
    source_lengths = fasta_index(source_fai)
    require(source_lengths == config['source_lengths'], 'Source sequence dictionary differs')
    report = asset(config_path, config['assembly_report'])
    chromosome_roles = check_metadata(config, report)
    mt_config = config['mitochondrial_reference']
    mt_file = asset(config_path, mt_config)
    mt_rows = list(fasta_records(mt_file))
    require(len(mt_rows) == 1 and mt_rows[0][0] == mt_config['accession'], 'Wrong mitochondrial accession')
    mt_sequence = mt_rows[0][1]
    require(len(mt_sequence) == mt_config['length'] and digest(mt_sequence) == mt_config['sequence_sha256'], 'Mitochondrial identity mismatch')
    require(set(mt_sequence) <= set(b'ACGTN'), 'Unexpected mitochondrial nucleotide alphabet')
    qualified = check_intervals(config)
    par_receipt = None
    if qualified:
        par_receipt = asset(config_path, config['par_qualification'])
        annotation = json.loads(par_receipt.read_text())
        require(annotation['assembly'] == config['assembly'] and annotation['par_intervals'] == config['par_intervals'], 'PAR receipt/config differ')
        par_assets = {name: asset(config_path, item) for name, item in config['par_qualification']['assets'].items()}
        alias_lines = par_assets['mPanPan1_v2.0.alias'].read_text().splitlines()
        sizes = dict(line.split('\t') for line in par_assets['mPanPan1_v2.0.sizes'].read_text().splitlines())
        bed_lines = par_assets['mPanPan1_v2.0.GenomeFeature_v1.0.bed'].read_text().splitlines()
        for chrom in (config['x_contig'], config['y_contig']):
            native = config['source_aliases'][chrom]
            matching = [line for line in alias_lines if line.split('\t')[0] == native and chrom in line.split('\t')]
            require(len(matching) == 1 and int(sizes[native]) == config['source_lengths'][chrom], 'PAR exact-version alias/length mismatch')
            observed = sorted([int(row[1]), int(row[2])] for line in bed_lines
                              if (row := line.split('\t'))[0] == native and row[3].startswith('PAR'))
            require(observed == config['par_intervals'][chrom], 'Published PAR feature rows differ from configured boundaries')
    out = Path(args.output_dir).resolve()
    require(source.parent != out, 'Output must be private, not the source reference directory')
    out.mkdir(parents=True, exist_ok=True)
    request = {'schema': 'production_bonobo_reference_request_v1', 'operation': 'prepare_bonobo_reference',
               'config': str(config_path), 'source_fasta': str(source), 'output_dir': str(out), 'samtools': args.samtools}
    binding = {'request': request, 'config_sha256': sha_file(config_path),
               'code_sha256': sha_file(__file__), 'source_identity': source_stamp,
               'source_fai_sha256': config['source_fai_sha256']}
    artifact_path = out / 'artifact.json'
    if artifact_path.exists():
        saved = json.loads(artifact_path.read_text())
        require(saved['status'] == 'complete' and saved['binding'] == binding, 'Completed reference binding differs')
        require(all(stamp(item['path']) == item for item in saved['files']), 'Completed reference outputs changed')
        print(str(artifact_path))
        return
    require(not (out / 'reference_manifest.json').exists(), 'Completed output exists; resume its completed task or use a new directory')
    x, y, mt = (config[k] for k in ('x_contig', 'y_contig', 'mt_contig'))
    require(mt not in source_lengths, 'Mitochondrial output name overlaps source dictionary')
    partial, final = out / 'reference.fa.partial', out / 'reference.fa'
    hashes, lengths, graph_hashes = {}, {}, {}
    with partial.open('wb') as stream:
        for name, sequence in fasta_records(source):
            require(name not in hashes and source_lengths.get(name) == len(sequence), 'Unexpected source FASTA record: ' + name)
            require(set(sequence) <= set(b'ACGTN'), 'Unexpected source nucleotide alphabet: ' + name)
            graph_hashes[name] = digest(sequence)
            if qualified and name == y:
                edited = bytearray(sequence)
                for start, end in config['par_intervals'][y]:
                    edited[start:end] = b'N' * (end - start)
                sequence = bytes(edited)
            write_record(stream, name, sequence)
            hashes[name], lengths[name] = digest(sequence), len(sequence)
        require(lengths == source_lengths, 'Incomplete source FASTA scan')
        write_record(stream, mt, mt_sequence)
        hashes[mt], lengths[mt] = digest(mt_sequence), len(mt_sequence)
    require(stamp(source) == source_stamp and sha_file(source_fai) == config['source_fai_sha256'], 'Source changed during qualification')
    os.replace(partial, final)
    if args.samtools == 'pysam':
        import pysam
        pysam.faidx(str(final))
    else:
        subprocess.run([args.samtools, 'faidx', str(final)], check=True)
    require(fasta_index(str(final) + '.fai') == lengths, 'Generated FASTA/FAI dictionaries differ')
    nuclear = [c for c in lengths if c in config['nuclear_lengths']]
    autosomes = [c for c in nuclear if c in config['autosomes']]
    callability = write_policy(out, config, lengths, nuclear, autosomes, qualified)
    manifest = {
        'schema': 'cohort_analysis_reference_v1', 'status': 'validated',
        'species': config['species'], 'assembly': config['assembly'],
        'reference_fasta': str(final), 'graph_fasta': str(source),
        'config_sha256': sha_file(config_path), 'source_identity': source_stamp, 'source_fai_sha256': config['source_fai_sha256'],
        'nuclear_contigs': nuclear, 'autosomes': autosomes, 'x_contig': x, 'y_contig': y, 'mt_contig': mt,
        'par_intervals': config['par_intervals'], 'par_status': config['par_status'],
        'coordinate_convention': '0-based half-open', 'lengths': lengths,
        'sequence_sha256': hashes, 'graph_sequence_sha256': graph_hashes, 'graph_lengths': source_lengths,
        'nuclear_coordinate_preservation': 'Source names and lengths retained; only qualified Y PARs are N-masked.',
        'mitochondrial_reference': dict(mt_config, ancestral_projection='Separate mitochondrial reference; not a graph nuclear coordinate'),
        'qualification': {'assembly_report': dict(config['assembly_report'], verified_path=str(report)),
                          'chromosome_roles': chromosome_roles, 'source_registry': config['source_metadata'],
                          'scope': config['qualification_scope'], 'par_receipt': str(par_receipt) if par_receipt else None},
        'par_bed': str(out / 'par.bed'), 'par_x_bed': str(out / 'par_x.bed'),
        'masked_y_bed': str(out / 'masked_y.bed'), 'ploidy_tsv': str(out / 'calling_ploidy.tsv'),
        'female_ploidy_tsv': str(out / 'calling_ploidy.female.tsv'),
        'ploidy_policy': 'Autosomes diploid; female X diploid and Y excluded; male X/Y require qualified PAR boundaries; haploid dominant-mt route.',
        'sex_ploidy_assumption': 'Sample sex is explicit; preparation does not establish karyotype.',
        'callability': callability, 'configuration': config,
    }
    temporary = out / 'reference_manifest.json.partial'
    temporary.write_text(json.dumps(manifest, indent=2) + '\n')
    os.replace(temporary, out / 'reference_manifest.json')
    outputs = {'reference': str(final), 'reference_manifest': str(out / 'reference_manifest.json'),
               'reference_fai': str(final) + '.fai', 'par_bed': str(out / 'par.bed'),
               'callability': str(out / 'callability.json')}
    artifact = {'schema': 'production_bonobo_reference_artifact_v1', 'status': 'complete',
                'operation': request['operation'], 'species': 'bonobo', 'assembly': config['assembly'],
                'request': request, 'binding': binding, 'outputs': outputs,
                'files': [stamp(path) for path in outputs.values()]}
    pending = out / 'artifact.json.partial'
    pending.write_text(json.dumps(artifact, indent=2) + '\n')
    os.replace(pending, artifact_path)
    print(json.dumps({'reference': str(final), 'manifest': str(out / 'reference_manifest.json'), 'callability': callability}, indent=2))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--request', help='JSON production_bonobo_reference_request_v1 (optional alternative to direct arguments)')
    parser.add_argument('--config')
    parser.add_argument('--source-fasta', help='Same pinned native FASTA at an alternate local path')
    parser.add_argument('--output-dir', '--out', dest='output_dir')
    parser.add_argument('--threads', type=int, default=1, help='Reserved task budget; reference preparation is serial')
    parser.add_argument('--samtools', help='samtools executable, or pysam for its faidx')
    args = parser.parse_args()
    try:
        if args.request:
            request = json.loads(Path(args.request).read_text())
            require(request.get('schema') == 'production_bonobo_reference_request_v1', 'Unexpected request schema')
            require(request.get('operation', 'prepare_bonobo_reference') == 'prepare_bonobo_reference', 'Unsupported reference operation')
            for field in ('config', 'source_fasta', 'output_dir', 'samtools'):
                if getattr(args, field) is None:
                    setattr(args, field, request.get(field))
        args.config = args.config or str(Path(__file__).resolve().parent.parent / 'inputs/bonobo_reference_config.json')
        args.samtools = args.samtools or 'samtools'
        require(args.output_dir and args.threads > 0, 'Output directory and positive thread budget are required')
        prepare(args)
    except (OSError, ValueError, KeyError, subprocess.CalledProcessError) as exc:
        parser.exit(1, f'Bonobo reference preparation stopped: {exc}\n')


if __name__ == '__main__':
    main()
