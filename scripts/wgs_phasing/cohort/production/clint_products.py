"""Publish the two inherited, contig-phased Clint assemblies in the chimp report."""
import hashlib
import json
import os
from pathlib import Path
import shutil
import stat
import tempfile
import zipfile


MEMBER = 'report/C6007_assembly_haplotypes.json'
STAMP_FIELDS = ['inode', 'bytes', 'mtime_ns']


def unique(records, field, value):
    found = [record for record in records if record.get(field) == value]
    if len(found) != 1:
        raise ValueError(f'Expected one record for {field}={value}, found {len(found)}')
    return found[0]


def resolve_products(release, panel):
    ledger = json.loads((release / 'inputs/cohort_sources.json').read_bytes())
    mapping = json.loads((panel / 'inventory/asset_map.json').read_bytes())
    if mapping['schema'] != 'phasing_asset_map_v1':
        raise ValueError('Unknown asset map')
    directory = panel / 'resources/assemblies/C6007/haplotypes'

    def promoted(source):
        path = Path(mapping['paths'][source])
        if path != directory / Path(source).name or not path.is_file():
            raise ValueError(f'Expected canonical assembly input for {source} in {directory}')
        return path

    pair = unique(ledger['assembly_pairs'], 'donor', 'C6007')
    if (pair['sample'], pair['unit'], pair['status']) != ('S006007', 'Clint_pair', 'assembly_pair_ready'):
        raise ValueError('Frozen assembly identity or qualification differs')
    original = unique(ledger['source_receipts'], 'unit', pair['unit'])
    receipt_path = promoted(original['receipt'])
    source_bytes = receipt_path.read_bytes()
    if original['status'] != pair['status'] or json.loads(source_bytes) != pair:
        raise ValueError('Published assembly receipt differs from the frozen source record')
    products = []
    owners = set()
    for product in pair['products']:
        source, inode, size, mtime_ns = product['file']
        path = promoted(source)
        haplotype = {f'Clint_PTR.hifiasm.bp.hap{n}.p_ctg.fasta': n for n in (1, 2)}.get(path.name)
        if not haplotype or haplotype in owners or product['phase_scope'] != 'local; preserve supported contig/block boundaries':
            raise ValueError(f'Unexpected haplotype identity or phase scope for {path.name}')
        st = path.stat()
        if (not stat.S_ISREG(st.st_mode) or size != product['bytes']
                or (st.st_ino, st.st_size, st.st_mtime_ns) != (inode, size, mtime_ns)):
            raise ValueError(f'Assembly file differs from the accepted file stamp: {path}')
        products.append(dict(haplotype=haplotype, fasta=str(path), bases=product['bases'],
                             contigs=product['contigs'], bytes=size, source_stamp=product['file'][1:],
                             phase_scope=product['phase_scope']))
        owners.add(haplotype)
    if owners != {1, 2}:
        raise ValueError('Both recorded assembly haplotypes are required')
    return dict(status='available', assembly_sample=pair['sample'], source_receipt=str(receipt_path),
                source_receipt_sha256=hashlib.sha256(source_bytes).hexdigest(), stamp_fields=STAMP_FIELDS,
                haplotypes=sorted(products, key=lambda row: row['haplotype']))


def add_to_harvest(harvest, content):
    with zipfile.ZipFile(harvest) as current:
        present = current.namelist().count(MEMBER)
        if present == 1 and current.read(MEMBER) == content:
            return
    with tempfile.NamedTemporaryFile(dir=harvest.parent, delete=False) as tmp:
        working = Path(tmp.name)
    try:
        if present:
            with zipfile.ZipFile(harvest) as source, zipfile.ZipFile(working, 'w') as out:
                for item in source.infolist():
                    if item.filename != MEMBER:
                        with source.open(item) as src, out.open(item, 'w') as dst:
                            shutil.copyfileobj(src, dst)
                out.writestr(MEMBER, content, compress_type=zipfile.ZIP_DEFLATED)
        else:
            shutil.copyfile(harvest, working)
            with zipfile.ZipFile(working, 'a', zipfile.ZIP_DEFLATED) as out:
                out.writestr(MEMBER, content)
        shutil.copymode(harvest, working)
        os.replace(working, harvest)
    finally:
        working.unlink(missing_ok=True)


def include(root, release, panel, action):
    if action not in ('status', 'harvest'):
        raise ValueError('Expected a chimp status or harvest action')
    root, release, panel = map(Path, (root, release, panel))
    report = dict(sample='C6007', product='inherited_haplotype_assemblies',
                  phase_scope='Local to the supported contig or block',
                  cohort_vcf_task='phase_final_C6007', integrated_into_cohort_vcf=False)
    try:
        report.update(resolve_products(release, panel))
    except (ValueError, OSError, TypeError, KeyError) as exc:
        report.update(status='unavailable', reason=str(exc), haplotypes=[])
    path = root / MEMBER
    content = (json.dumps(report, indent=2, sort_keys=True)+'\n').encode()
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(dir=path.parent, delete=False) as tmp:
        working = Path(tmp.name)
        try:
            tmp.write(content)
            tmp.flush()
            os.fchmod(tmp.fileno(), 0o640)
            os.replace(working, path)
        finally:
            working.unlink(missing_ok=True)
    if action == 'harvest':
        add_to_harvest(root / 'Session02_chimp_harvest.zip', content)
    print(f'C6007 inherited assembly pair {report["status"]}. See {path}.', flush=True)
    return report
