"""Compose previously accepted native target phase on one nuclear contig or interval."""
import argparse
from collections import Counter
import fcntl
import gzip
import hashlib
import json
from pathlib import Path
import re
import sys
import tempfile
from types import SimpleNamespace

import pysam

sys.path.insert(0, str(Path(__file__).resolve().parent / 'core'))
from blocks import comparison, integrate, private_edges
from evaluate import diagnostic, invariant
from records import Reference, header, key, product, rows, target_index, write_candidate
from cohort_phase_variants import manifest, read_units

CORE = ('caller', 'gvcf', 'reads', 'population')
LABELS = {'caller': 'CALLER', 'reads': 'READ', 'population': 'POPULATION'}
OPTIONAL = {'ASSEMBLY', 'FAMILY', 'RELATIVE', 'HIC'}


def digest(path):
    h = hashlib.sha256()
    with open(path, 'rb') as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b''):
            h.update(block)
    return h.hexdigest()


def stamp(path):
    st = Path(path).stat()
    # BeeGFS mount device numbers are node-local. Keep the slot for schema
    # compatibility, and bind the resolved name, inode, size and mtime.
    return [str(Path(path).resolve()), 0, st.st_ino, st.st_size, st.st_mtime_ns]


def save(path, value):
    path.write_text(json.dumps(value, indent=2, sort_keys=True) + '\n')


def index_path(path):
    return next((Path(str(path) + suffix) for suffix in ('.csi', '.tbi')
                 if Path(str(path) + suffix).is_file()), None)


def envelope(spec):
    return {k: spec[k] for k in ('sample', 'version', 'reference', 'reference_manifest_sha256')}


def source_for(spec, role, src, chrom):
    if not isinstance(src, dict) or any(src.get(k) != v for k, v in envelope(spec).items()) or src.get('role') != role:
        raise ValueError(f'{role}: source target/version/reference/role mismatch')
    if ('complete' in src) == ('shards' in src):
        raise ValueError(f'{role}: declare either a complete file or native shards')
    full = 'complete' in src
    name = src['complete'] if full else src['shards'].get(chrom)
    if not name:
        raise ValueError(f'{role}: missing declared unit {chrom}')
    path = Path(name)
    if not path.is_absolute() or not path.is_file():
        raise ValueError(f'{role}: missing declared file {path}')
    idx = index_path(path)
    if full and not idx:
        raise ValueError(f'{role}: complete source requires an index {path}')
    return path, idx, full


def check_header(path, sample, chrom, length, role):
    meta, col = header(path, sample)
    sizes = []
    for line in meta:
        if line.startswith('##contig=<'):
            name = re.search(r'(?:<|,)ID=([^,>]+)', line)
            size = re.search(r'(?:<|,)length=(\d+)', line, re.I)
            if name and name[1] == chrom:
                sizes.append(int(size[1]) if size else None)
    if sizes != [length]:
        raise ValueError(f'{role}: native dictionary mismatch in {path} for {chrom}')
    products = {line.split('=', 1)[1].strip() for line in meta if line.startswith('##WGS_phase_product=')}
    formats = {m[1] for line in meta if (m := re.match('##FORMAT=<ID=([^,>]+)', line))}
    if role in ('caller', 'gvcf') and ('PHS' in formats or products):
        raise ValueError(f'{role}: expected original calls at {path}')
    if role == 'gvcf' and not any('ID=END,' in line and line.startswith('##INFO=') for line in meta):
        raise ValueError(f'gvcf: missing confidence-block END declaration in {path}')
    if role == 'caller' and any(line.startswith(('##ALT=<ID=NON_REF,','##ALT=<ID=*,'))
                                for line in meta) and path.name.endswith('.g.vcf.gz'):
        raise ValueError(f'caller: gVCF given as variant owner {path}')
    if role not in ('caller', 'gvcf'):
        if not {'PHS', 'PS'} <= formats:
            raise ValueError(f'{role}: expected target phase component at {path}')
        expected = {'reads': {'read', 'reads'}, 'population': {'population'}}.get(role)
        if expected and products and not products <= expected:
            raise ValueError(f'{role}: unexpected phase product {products} at {path}')
    return meta, col


def record_span(row):
    start = int(row[1]) - 1
    end = start + len(row[3])
    for tag in row[7].split(';'):
        if tag.startswith('END=') and tag != 'END=.':
            end = max(end, int(tag[4:]))
    return start, end


def selected(source, chrom, bounds, overlap=False):
    """Tabix preserves text. Plain shards use the same record membership rule."""
    path, idx, full = source
    lo, hi = bounds
    if idx:
        with pysam.TabixFile(str(path), index=str(idx)) as tab:
            if chrom not in tab.contigs:
                if not full and any(c != chrom for c in tab.contigs):
                    raise ValueError(f'Incorrect indexed shard: {path}')
                return
            for line in tab.fetch(chrom, lo, hi):
                row = line.split('\t')
                if lo <= int(row[1]) - 1 < hi or (overlap and record_span(row)[1] > lo):
                    yield line
    else:
        for row in rows(path, chrom):
            start = int(row[1]) - 1
            if start >= hi:
                break
            if start >= lo or (overlap and record_span(row)[1] > lo):
                yield '\t'.join(row)


def materialize(source, hdr, chrom, bounds, out):
    with out.open('w') as f:
        f.writelines(hdr[0])
        f.write(hdr[1])
        for line in selected(source, chrom, bounds):
            f.write(line + '\n')
    return out


def product_stamps(root):
    return {p.name: [p.stat().st_size, digest(p)] for p in sorted(root.iterdir())
            if p.is_file() and p.name != 'receipt.json'}


def unit(spec, chrom, bounds, out):
    if spec.get('schema') != 'native_phase_v1' or not all(envelope(spec).values()):
        raise ValueError('Expected a fixed donor, version and reference in native_phase_v1')
    ref, mr = Path(spec['reference']), Path(spec['reference_manifest'])
    if not ref.is_absolute() or not mr.is_absolute() or digest(mr) != spec['reference_manifest_sha256']:
        raise ValueError('Native reference manifest identity mismatch')
    m = manifest(mr)
    if spec['sex'] not in ('male', 'female') or spec['species'] != m['species']:
        raise ValueError('Invalid sex or native species')
    if chrom == m['y_contig'] and spec['sex'] == 'female':
        raise ValueError('Female Y is outside the native sample scope')
    if chrom not in m['nuclear_contigs']:
        raise ValueError(f'Outside nuclear scope: {chrom}')
    length = m['lengths'][chrom]
    if not ref.is_file() or not Path(str(ref)+'.fai').is_file():
        raise ValueError('Native FASTA and its existing FAI are required')
    with pysam.FastaFile(str(ref), filepath_index=str(ref)+'.fai') as fasta:
        if fasta.get_reference_length(chrom) != length:
            raise ValueError('Native FASTA/manifest lengths differ')
    routes = read_units(SimpleNamespace(reference_manifest=mr, contig=chrom, sex=spec['sex']), length)
    bounds = tuple(bounds or (0, length))
    if not 0 <= bounds[0] < bounds[1] <= length:
        raise ValueError('Invalid 0-based half-open interval')
    if set(spec['sources']) != set(CORE):
        raise ValueError('Specify caller, gvcf, reads and population explicitly')
    sources = {}
    labels = dict(LABELS)
    declarations = dict(spec['sources'])
    for role in CORE:
        src = spec['sources'][role]
        if src is None and role in ('reads', 'population'):
            continue
        sources[role] = source_for(spec, role, src, chrom)
    if sources['caller'][0].samefile(sources['gvcf'][0]):
        raise ValueError('Caller and gVCF must be separate owners')
    extras = []
    for i, arm in enumerate(spec.get('optional', [])):
        role = arm['role']
        if role not in OPTIONAL or not arm.get('accepted_evidence'):
            raise ValueError('Optional evidence requires an accepted target phase component and qualification')
        name = f'optional_{i}'
        extras.append(name)
        labels[name] = role
        declarations[name] = arm
        sources[name] = source_for(spec, role, arm, chrom)
    for name, (path, idx, full) in sources.items():
        if idx:
            with pysam.TabixFile(str(path), index=str(idx)) as tab:
                contigs = set(tab.contigs)
            if not full and contigs - {chrom}:
                raise ValueError(f'{name}: shard contains other contigs at {path}')
            if chrom not in contigs and not declarations[name].get('verified_empty', {}).get(chrom):
                raise ValueError(f'{name}: index has no records for declared unit {chrom} at {path}')
    hdr = {n: check_header(src[0], spec['sample'], chrom, length, labels[n] if n in extras else n)
           for n, src in sources.items()}
    paths = {ref, Path(str(ref)+'.fai'), mr}
    for path, idx, _ in sources.values():
        paths.add(path)
        if idx:
            paths.add(idx)
    def snapshots():
        return [stamp(p) for p in sorted(paths)]
    here = Path(__file__).resolve()
    engine = {p.name: digest(p) for p in [here, here.with_name('cohort_phase_variants.py'),
              *(here.parent/'core'/name for name in ('records.py', 'blocks.py', 'evaluate.py'))]}
    before = snapshots()
    identity = dict(spec=spec, chrom=chrom, bounds=list(bounds), inputs=before, implementation=engine)
    out = out.resolve()
    if any(out == p.resolve() or out in p.resolve().parents for p in paths):
        raise ValueError('Output overlaps an input')
    out.parent.mkdir(parents=True, exist_ok=True)
    with (out.parent / (out.name + '.lock')).open('a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        if out.exists():
            receipt = json.loads((out/'receipt.json').read_text())
            if receipt['identity'] != identity or receipt['products'] != product_stamps(out) or snapshots() != before:
                raise ValueError(f'Incompatible or changed published unit {out}')
            return 'reused'
        with tempfile.TemporaryDirectory(dir=out.parent, prefix='.compose-') as temp:
            scratch = Path(temp)
            pub = scratch/'publish'
            pub.mkdir()
            confidence = next(selected(sources['gvcf'], chrom, bounds, overlap=True), None)
            # Confidence is a separate owner. A VCF with incidental INFO/END cannot stand in for it.
            gmeta = hdr['gvcf'][0]
            if not any(line.startswith(('##ALT=<ID=NON_REF,', '##ALT=<ID=*,')) for line in gmeta):
                if confidence is not None:
                    confidence_seen = any(set(line.split('\t',5)[4].split(',')) & {'<*>','<NON_REF>'}
                                          for line in selected(sources['gvcf'], chrom, bounds, overlap=True))
                    if not confidence_seen:
                        raise ValueError('gVCF has neither a confidence allele declaration nor observed confidence alleles')
            native = Reference(ref, chrom)
            try:
                local = {k: materialize(v, hdr[k], chrom, bounds, scratch/(k+'.vcf'))
                         for k, v in sources.items() if k != 'gvcf'}
                metrics = compose(chrom, spec['sample'], native, routes, local, labels, extras, pub, scratch)
            finally:
                native.file.close()
            if (not metrics['invariants']['records'] and bounds == (0, length)
                    and not declarations['caller'].get('verified_empty', {}).get(chrom)):
                raise ValueError('Whole-contig caller is empty without a declared verified empty unit')
            if metrics['invariants']['records'] and confidence is None:
                raise ValueError('No gVCF evidence for a nonempty caller unit')
            metrics.update(scope=dict(contig=chrom, interval=list(bounds), diploid_routes=routes),
                           gvcf_owner=str(sources['gvcf'][0]), gvcf_overlap_observed=confidence is not None,
                           omissions=[k for k in CORE if k not in sources])
            save(pub/'metrics.json', metrics)
            if snapshots() != before:
                raise ValueError('A declared input changed during composition')
            save(pub/'receipt.json', dict(identity=identity, products=product_stamps(pub)))
            pub.rename(out)
    return 'published'


def compose(chrom, sample, native, routes, paths, labels, extras, pub, scratch):
    master = paths['caller']
    target = target_index(master, chrom, native)
    limited = routes != [(chrom, 0, native.length)]
    def route(row):
        start, end = record_span(row)
        return next((name for name, a, b in routes if a <= start and end <= b), None)
    destinations = {}
    if limited:
        for row in rows(master, chrom):
            k = key(row)
            if k in target[1] and (name := route(row)) is not None:
                destinations[k] = name
        target = (target[0], set(destinations), *target[2:])
    phase, flags, names = {}, [], {'CALLER': master}
    for n, p in paths.items():
        if n == 'caller':
            continue
        data, seen = product(p, chrom, sample, labels[n], target, native, route=route if limited else None,
                             destination_routes=destinations, check_label=True)
        label = n if n in extras else labels[n]
        names[label] = p
        for item in seen:
            item['product'] = label
        flags.extend(seen)
        phase[n] = {k: (n+':'+v[0], v[1], v[2]) for k, v in data.items()} if n in extras else data
    calls, joins = integrate(phase.get('population', {}), phase.get('reads', {}), [phase[n] for n in extras])
    plain = scratch/'candidate.vcf'
    write_candidate(master, plain, chrom, sample, calls, target[1])
    compressed = pub/'candidate.vcf.gz'
    pysam.tabix_compress(str(plain), str(compressed))
    pysam.tabix_index(str(compressed), preset='vcf', csi=True)
    checked, decoded = invariant(master, compressed, chrom, sample, allow_empty=True)
    if decoded != calls:
        raise ValueError('Published phase differs from composite assignments')
    fetched = sum(1 for _ in selected((compressed, index_path(compressed), True), chrom, (0, native.length)))
    if fetched != checked['records']:
        raise ValueError('Published CSI did not return every record')
    with gzip.open(pub/'source_matches.jsonl.gz', 'wt') as f:
        for entry in diagnostic(chrom, sample, names, flags):
            f.write(json.dumps(entry, separators=(',', ':')) + '\n')
    with gzip.open(pub/'block_decisions.tsv.gz', 'wt') as f:
        f.write('source\tblock\tdecision\tsites\tanchors\tdestination_flip_votes\n')
        joined = {block:(decision,sites,anchors,votes) for block,decision,sites,anchors,votes in joins}
        for name in ('population', *extras, 'reads'):
            sizes = Counter(v[0] for v in phase.get(name, {}).values())
            for block, sites in sorted(sizes.items()):
                if name=='population' or sites==1:
                    decision = 'singleton_removed' if sites==1 else 'population_base'
                    anchors, votes = 0, {}
                else:
                    decision, _, anchors, votes = joined[block]
                f.write(f'{name}\t{block}\t{decision}\t{sites}\t{anchors}\t'+json.dumps(
                    [[dest, flip, cnt] for (dest, flip), cnt in sorted(votes.items())])+'\n')
    private = private_edges(phase.get('reads', {}), phase.get('population', {}), {}, calls)
    read_private = {name: {k:v for k,v in counts.items() if not k.startswith('control_')}
                    for name, counts in private.items()}
    return dict(invariants=checked, eligible=len(target[1]), audited_het_records=sum(target[0].values()),
                source_exceptions=len(flags), read_private_edges=read_private,
                decisions=dict(Counter(row[1] for row in joins)),
                source_sites={k: len(v) for k, v in phase.items()},
                source_edges={k: comparison(v, calls) for k, v in phase.items()})


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--spec', type=Path, required=True)
    parser.add_argument('--contig', required=True)
    parser.add_argument('--interval', type=int, nargs=2, metavar=('START0', 'END0'))
    parser.add_argument('--out', type=Path, required=True)
    a = parser.parse_args(argv)
    print(unit(json.loads(a.spec.read_text()), a.contig, a.interval, a.out), flush=True)
    return 0


if __name__ == '__main__':
    sys.exit(main())
