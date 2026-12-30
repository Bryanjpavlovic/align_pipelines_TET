"""Native mPanTro3 annotations, with local, read-only access to qualified LocusRisk sources.

GenomeArk bigRmsk spans include unaligned consensus sequence in the visualization.
Use only aligned genomic blocks, following UCSC's bigRmskBed.as schema.
https://genome.ucsc.edu/goldenPath/help/examples/bigRmskBed.as
"""

import csv
import gzip
import json
import subprocess
from pathlib import Path

ROOT = Path('/mnt/beegfs/home/b/Anc1_AncestralFinishout/LocusRisk/runs/resource_v1')
UCSC = Path('/nvme/software/packages/ucsc-tools/latest/bin')
CHROM = 'CM054450.2'
ALIASES = (CHROM, 'chr16_hap1_hsa15', 'mPanTro3#1#chr16_hap1_hsa15')
LEFT, RIGHT, LENGTH = 18_000_000, 19_500_000, 93_846_347
URL = 'https://genomeark.s3.amazonaws.com/species/Pan_troglodytes/mPanTro3/assembly_curated/'
# Frozen settings and successful native imports from LocusRisk audit 149336.
# Columns: track, source, original relative path, cache fingerprint, task directory, imported rows.
TRACKS = (
    (
        'Chimp_CenSat',
        'Chimp_censatAnn',
        'repeats/mPanTro3_v2.0_CenSat_v2.0.bb',
        '2fc8b2c8d8ebf30451ec3670',
        'native_import_source_842c3f584406383eee91ca11/13216537c18788f45e09',
        3421,
    ),
    (
        'Chimp_RepeatMasker',
        'Chimp_rmsk',
        'repeats/mPanTro3_v2.0.RepeatMasker_v1.2.bb',
        '1de458f3a57fc249fc7591a4',
        'native_import_source_d24aacca4fdca40faec3dfca/bb0f5ee158efcbca9764',
        4574958,
    ),
    (
        'Chimp_SD',
        'Chimp_segDups',
        'repeats/mPanTro3_v2.0.SD_v1.0.bb',
        '6a459eabd6c165e557f3aa17',
        'native_import_source_f547faf8eaf6ea265a938ecc/79b338b6a78d158df077',
        64902,
    ),
    (
        'Chimp_STR',
        'Chimp_nonBstr',
        'repeats/mPanTro3_v2.0.nonB_STR.bb',
        '532625aec3c5a41361361a7f',
        'native_import_source_614fae5b613d17d0bb7e5151/300d6cc54ccf556c084e',
        3609972,
    ),
    (
        'Chimp_NUMT',
        'Chimp_numt',
        'repeats/mPanTro3_v2.0.numts_v1.0.bb',
        '46aa6e1f12fe688d07de36fa',
        'native_import_source_5d2f047e00756e9553f842de/286a634093d421aa9fde',
        820,
    ),
    (
        'Chimp_AssemblyFeatures',
        'Chimp_feature',
        'pattern/mPanTro3_v2.0.GenomeFeature_v0.9.bb',
        '461ba350007c9076c80f452e',
        'native_import_source_54707c5cf4bf44ff4a1b41aa/dc32b5b1991aface0a58',
        120,
    ),
    (
        'Chimp_HiFiIssues',
        'Chimp_issuesHiFi',
        'issues/mPanTro3_v2.0.dip.HiFi.pri.issues.bb',
        '19e56fe9a3cb24e3cb3a4003',
        'native_import_source_21cf0518bf7d6ee0e6eb8d90/7193afc51048874279c9',
        217,
    ),
    (
        'Chimp_ONTIssues',
        'Chimp_issuesONT',
        'issues/mPanTro3_v2.0.dip.ONT.pri.issues.bb',
        'a017a07fd094596f79b6ee9b',
        'native_import_source_da361b880b9eda900c11352e/f39970bcca411b1530bb',
        128,
    ),
    (
        'Chimp_AssemblyIssues',
        'Chimp_issues',
        'issues/mPanTro3_v2.0.issues_v1.0.bb',
        '2d13d764171809bac7547b5f',
        'native_import_source_579a78e81093b5117cd705d7/2fe03e3e9fdc918f02c2',
        72,
    ),
)


def _intervals(fields, name):
    if len(fields) < 3 or fields[0] not in ALIASES:
        raise ValueError('Unqualified source chromosome')
    a, b = map(int, fields[1:3])
    if not 0 <= a < b <= LENGTH:
        raise ValueError('Invalid source interval')
    if a >= RIGHT or b <= LEFT:
        return
    label = fields[3] if len(fields) >= 4 and fields[3] else name
    if name != 'Chimp_RepeatMasker':
        yield max(a, LEFT), min(b, RIGHT), label
        return
    if len(fields) < 12:
        raise ValueError('Missing bigRmsk block geometry')
    lo, hi = map(int, fields[6:8])
    sizes, offsets = ([int(x) for x in f.rstrip(',').split(',')] for f in fields[10:12])
    if not (len(sizes) == len(offsets) == int(fields[9]) and a <= lo < hi <= b):
        raise ValueError('Malformed bigRmsk interval')
    # Consensus-only blocks have a negative start. Never treat these as aligned.
    blocks = [(a + off, a + off + n) for off, n in zip(offsets, sizes) if off >= 0 and n > 0]
    if not blocks or min(x for x, y in blocks) != lo or max(y for x, y in blocks) != hi:
        raise ValueError('bigRmsk blocks disagree with aligned endpoints')
    for x, y in blocks:
        if x < RIGHT and y > LEFT:
            yield max(x, LEFT), min(y, RIGHT), label


def _command(binary, *args):
    return subprocess.run(
        [str(UCSC / binary), *map(str, args)],
        check=True,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
        timeout=90,
    ).stdout


def _indexed(files, track):
    name, sid, url, key, _, _ = track
    path = ROOT / 'source_cache' / (key + '_' + Path(url).name)
    meta = Path(str(path) + '.json')
    if not (path.is_file() and meta.is_file()):
        raise FileNotFoundError('Missing cached bigBed or metadata for ' + sid)
    files.update([path, meta])
    detail = json.loads(meta.read_text())
    if detail.get('url') != URL + url or detail.get('bytes') != path.stat().st_size:
        raise ValueError('Cache identity mismatch')
    names = []
    for line in _command('bigBedInfo', '-chroms', path).splitlines():
        f = line.split()
        if len(f) >= 2 and f[0] in ALIASES:
            if int(f[-1].replace(',', '')) != LENGTH:
                raise ValueError('Wrong chromosome length')
            names.append(f[0])
    if len(names) != 1:
        raise ValueError('Missing or ambiguous bigBed chromosome')
    rows = _command(
        'bigBedToBed', '-chrom=' + names[0], '-start=' + str(LEFT), '-end=' + str(RIGHT), path, 'stdout'
    ).splitlines()
    return [iv for row in rows for iv in _intervals(row.split('\t'), name)]


def _evidence(files, track):
    # If the cached bigBed or UCSC binaries are absent, consult the frozen native
    # evidence table. Verify the entire row count, decode attributes only for hits.
    name, sid, url, _, task, expected = track
    folder = ROOT / 'tasks' / task
    table, meta = folder / 'evidence.tsv.gz', folder / 'provenance.json'
    if not (table.is_file() and meta.is_file()):
        raise FileNotFoundError('Missing native evidence or metadata for ' + sid)
    files.update([table, meta])
    provenance = json.loads(meta.read_text())
    source = provenance['source']
    if (
        source['id'] != sid
        or source['reference'] != 'Chimp'
        or source['url'] != URL + url
        or provenance['coordinate_system'] != 'zero_based_half_open'
        or provenance['counts']['evidence_records'] != expected
    ):
        raise ValueError('Unqualified LocusRisk product')
    result, n, bound = [], 0, False
    with gzip.open(table, 'rb') as f:
        header = f.readline().decode().strip().split('\t')
        if (
            header[:5] != ['record_id', 'reference', 'contig', 'start', 'end']
            or header[-1] != 'attributes_json'
        ):
            raise ValueError('Wrong native evidence schema')
        token = ('\tChimp\t' + CHROM + '\t').encode()
        for n, line in enumerate(f, 1):
            if token not in line:
                continue
            columns = line.split(b'\t', 5)
            if columns[1:3] != [b'Chimp', CHROM.encode()]:
                continue
            bound = True
            a, b = map(int, columns[3:5])
            if a >= RIGHT or b <= LEFT:
                continue
            row = dict(zip(header, next(csv.reader([line.decode()], delimiter='\t'))))
            raw = json.loads(row['attributes_json'])['raw_fields']
            if row['source_id'] != sid or tuple(map(int, raw[1:3])) != (a, b):
                raise ValueError('Native interval mismatch')
            result.extend(_intervals(raw, name))
    if n != expected or not bound:
        raise ValueError('Incomplete or unbound native evidence')
    return result


def native_tracks(files):
    """Expose measured overlaps only. Missing source evidence stays unknown."""
    for track in TRACKS:
        errors = []
        for reader in (_indexed, _evidence):
            try:
                result = reader(files, track)
                yield track[0], sorted(result), None
                break
            except (
                OSError,
                ValueError,
                KeyError,
                TypeError,
                IndexError,
                csv.Error,
                EOFError,
                subprocess.SubprocessError,
            ) as exc:
                errors.append(str(exc)[:300])
        else:
            yield track[0], [], ' | '.join(errors)
