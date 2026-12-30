"""Read-only, diploid autosome inputs for the eight benchmark donors.

Inventory taken from Tet_Phasing_Final_Check_20261216_084349.zip. The final
nuclear candidates preserve the caller's alleles, genotypes and filters. Their
phase was added downstream and must not be treated as independent truth.
Autosomes follow native FASTA order, excluding sex and unplaced sequence.
"""

import warnings
import json
import os
from pathlib import Path

DEFAULT_ROOT = Path('/mnt/beegfs/genomes_annotations/Tet_panel_Phasing')
VERSION = 'production_20261203_57686cba8e'

# Native session, reference and SHA-256 of the exact production manifest.
_REFERENCES = {
    'human': (
        'Session01_human',
        'CHM13v2.0_maskedY_rCRS',
        'f022d8a9e224c6e9c2d45f0acc2734f3c16540f6686e726fd6d95ca1e7f91cb6',
    ),
    'chimp': (
        'Session02_chimp',
        'GCA_028858775.2',
        '038a267b01639f7f97dd42ee0102fc0ed1a5f4284e1789460ac09221c3cde194',
    ),
    'bonobo': (
        'Session03_bonobo',
        'GCA_029289425.2',
        '34de3b4e836650a7e124064816fc8a0400eab48ae2bf716be652d9c5cd3c1d1a',
    ),
    'orangutan': (
        'Session04_orangutan',
        'GCA_028885655.2',
        '10c16a108358e963a3dd4a01af6ef6fc725f25372cae6c895891e1b3ce5c83b2',
    ),
}

# Native autosome lengths from jobs/coverage_*/outputs/coverage.json.
_LENGTHS = {
    'human': {
        'chr1': 248387328,
        'chr2': 242696752,
        'chr3': 201105948,
        'chr4': 193574945,
        'chr5': 182045439,
        'chr6': 172126628,
        'chr7': 160567428,
        'chr8': 146259331,
        'chr9': 150617247,
        'chr10': 134758134,
        'chr11': 135127769,
        'chr12': 133324548,
        'chr13': 113566686,
        'chr14': 101161492,
        'chr15': 99753195,
        'chr16': 96330374,
        'chr17': 84276897,
        'chr18': 80542538,
        'chr19': 61707364,
        'chr20': 66210255,
        'chr21': 45090682,
        'chr22': 51324926,
    },
    'chimp': {
        'CM054434.2': 231299448,
        'CM054437.2': 191670129,
        'CM054438.2': 178964043,
        'CM054439.2': 183320697,
        'CM054440.2': 174648847,
        'CM054441.2': 155691389,
        'CM054442.2': 146288486,
        'CM054443.2': 136991367,
        'CM054444.2': 140160335,
        'CM054445.2': 118863153,
        'CM054446.2': 122853238,
        'CM054447.2': 144476839,
        'CM054448.2': 120149342,
        'CM054449.2': 104701121,
        'CM054450.2': 93846347,
        'CM054451.2': 90695042,
        'CM054452.2': 94528409,
        'CM054453.2': 99595324,
        'CM054454.2': 68087067,
        'CM054455.2': 78115444,
        'CM054456.2': 51350302,
        'CM068905.1': 201579334,
        'CM068906.1': 59520411,
    },
    'bonobo': {
        'CM055472.2': 227705052,
        'CM055475.2': 188614375,
        'CM055476.2': 176551333,
        'CM055477.2': 191151712,
        'CM055478.2': 196309857,
        'CM055479.2': 162793952,
        'CM055480.2': 147028407,
        'CM055481.2': 135750398,
        'CM055482.2': 141815175,
        'CM055483.2': 124758961,
        'CM055484.2': 126551469,
        'CM055485.2': 144872268,
        'CM055486.2': 116126430,
        'CM055487.2': 108452746,
        'CM055488.2': 91859929,
        'CM055489.2': 98270466,
        'CM055490.2': 100427192,
        'CM055491.2': 100792412,
        'CM055492.2': 70721293,
        'CM055493.2': 76791327,
        'CM055494.2': 48483276,
        'CM068944.1': 196431891,
        'CM068945.1': 65052380,
    },
    'orangutan': {
        'CM054679.2': 233795519,
        'CM068843.1': 209544987,
        'CM054682.2': 212916775,
        'CM054683.2': 190378904,
        'CM054684.2': 172605363,
        'CM054685.2': 156966991,
        'CM054686.2': 161631396,
        'CM054687.2': 140854135,
        'CM054688.2': 138471021,
        'CM054689.2': 132281717,
        'CM054690.2': 146197178,
        'CM054691.2': 133183124,
        'CM054692.2': 129618170,
        'CM054693.2': 120579848,
        'CM054694.2': 111741659,
        'CM054695.2': 105333845,
        'CM054696.2': 95460129,
        'CM054697.2': 89553113,
        'CM054698.2': 98669288,
        'CM054699.2': 65400147,
        'CM054700.2': 68750668,
        'CM054701.2': 57143103,
        'CM068844.1': 57593421,
    },
}

# Donor, native reference species, sex, autosomal depth, file sizes in bytes.
# Sizes in order are aggregate BAM, BAI, gathered VCF and CSI.
_INVENTORY = {
    'H20961': ('human', 'male', 53.48233073394862, (111877794107, 9638960, 111936367, 1567871)),
    'H27322': ('human', 'female', 25.879376489080503, (42155700876, 9239792, 114478408, 1532920)),
    'C3649': ('chimp', 'male', 109.39882040430344, (204401276728, 10398760, 149173165, 1622938)),
    'C40280': ('chimp', 'female', 77.86123301993423, (152711272539, 9987720, 226972958, 1645261)),
    'C40670': ('chimp', 'male', 30.489299784568175, (51115564884, 9583968, 208450702, 1632377)),
    'C8861': ('chimp', 'male', 81.70160215720225, (164882681422, 10184248, 202970176, 1656701)),
    'Chinobo': ('bonobo', 'female', 57.715540114292644, (99026730442, 10023944, 371887971, 1710139)),
    'JOS3C1': ('orangutan', 'female', 23.3249760383888, (37635166883, 9597176, 276236914, 1662360)),
}

# Qualified bundles and canonical per-contig count digests from the validation run.
_QUALIFIED = {
    'H20961': ('qualified_r08', 'a7b8d95d69f3229d085f0f5863882b160634b5d2aa22e4259951a8e2470c027e'),
    'C8861': ('qualified_r10', 'cda6cecc5105aed6bbbe4722e22262c9250ac3ca500ad65dbf828954cc3c134f'),
}

DONORS = {
    d: dict(
        species=s,
        label='chinobo' if d == 'Chinobo' else s,
        sex=sex,
        mean=mean,
        session=_REFERENCES[s][0],
        reference=_REFERENCES[s][1],
        autosomes=list(_LENGTHS[s]),
        lengths=_LENGTHS[s],
    )
    for d, (s, sex, mean, _) in _INVENTORY.items()
}


if set(DONORS) != {'C8861', 'H20961', 'C40280', 'C3649', 'C40670', 'H27322', 'Chinobo', 'JOS3C1'}:
    raise RuntimeError("Unexpected donor in the eight-donor benchmark roster.")


def paths(d, chrom):
    """Return exact production input paths without dereferencing any links."""
    if d not in DONORS or chrom not in DONORS[d]['autosomes']:
        raise ValueError(f'Unknown donor or non-autosomal target {d} {chrom}')
    root = Path(os.environ.get('TET_PANEL_ROOT', DEFAULT_ROOT)).expanduser().absolute()
    species = DONORS[d]['species']
    session = root / 'production' / DONORS[d]['session']
    jobs = session / 'jobs'
    # Orangutan used the shared FASTA but a session-specific manifest.
    # Both bonobo-reference donors used session-local paths for both inputs.
    resources = root / 'resources'
    ref = (session if species == 'bonobo' else resources) / 'references' / species
    meta = (session if species in ('bonobo', 'orangutan') else resources) / 'references' / species
    bam = jobs / f'aggregate_{d}' / 'outputs/products' / d / VERSION / 'donor.bam'
    vcf = jobs / f'phase_final_{d}' / 'outputs/products/nuclear/candidate.vcf.gz'
    p = dict(
        bam=bam,
        bai=Path(str(bam) + '.bai'),
        baseline=vcf,
        idx=Path(str(vcf) + '.csi'),
        ref=ref / 'reference.fa',
        fai=ref / 'reference.fa.fai',
        manifest=meta / 'reference_manifest.json',
    )
    if d in _QUALIFIED:
        folder = resources / 'assemblies' / d / _QUALIFIED[d][0]
        p.update(
            bundle=folder / 'qualified_bundle.json',
            asm=folder / 'qualified.vcf.gz',
            mask=folder / 'genotype_callable.bed.gz',
            phase=folder / 'supported_phase.bed.gz',
            context=folder / 'context.bed.gz',
        )
        for k in ('asm', 'mask', 'phase', 'context'):
            p[k + '_idx'] = Path(str(p[k]) + '.csi')
    return p


def _require(ok, why, path):
    if not ok:
        raise ValueError(f'{why} in {path}')


def _comparator(p, d, chrom):
    import pysam

    b = json.loads(p['bundle'].read_bytes())
    ref = b['reference']
    _require(
        b['donor'] == d
        and ref['species'] == DONORS[d]['species']
        and ref['assembly'] == DONORS[d]['reference']
        and chrom in ref['autosomes']
        and ref['lengths'][chrom] == DONORS[d]['lengths'][chrom],
        f'Wrong assembly comparator for {d} {chrom}',
        p['bundle'],
    )
    _require(
        b['by_contig'][chrom].get('consensus_sv', {}).get('status') == 'compatible',
        f'Missing compatible consensus SV annotation for {chrom}',
        p['bundle'],
    )
    for k in ('asm', 'mask', 'phase', 'context'):
        with pysam.TabixFile(str(p[k]), index=str(p[k + '_idx'])) as tab:
            _require(k == 'context' or chrom in tab.contigs, f'Missing {chrom}', p[k])
            if k == 'asm':
                names = [h.split('\t')[9:] for h in tab.header if h.startswith('#CHROM\t')]
                _require(names == [[d]], f'Expected one assembly donor {d}', p[k])


def check(d, chrom):
    """Check the small metadata, file sizes, sample headers and indexes. No genome-wide scans."""
    import pysam

    p = paths(d, chrom)
    for path in p.values():
        if not path.is_file() or not path.stat().st_size:
            raise FileNotFoundError(f'Missing or empty input for {d} {chrom}: {path}')
    for k, size in zip(('bam', 'bai', 'baseline', 'idx'), _INVENTORY[d][3]):
        if p[k].stat().st_size != size:
            warnings.warn(f'Archived size differs for {p[k]}. Checking current files.')
    info = DONORS[d]
    m = json.loads(p['manifest'].read_bytes())
    length = info['lengths'][chrom]
    _require(
        m.get('species') == info['species']
        and chrom in m.get('autosomes', [])
        and m['lengths'][chrom] == length,
        f'Wrong reference manifest for {d} {chrom}',
        p['manifest'],
    )
    with pysam.FastaFile(str(p['ref']), filepath_index=str(p['fai'])) as fa:
        _require(
            dict(zip(fa.references, fa.lengths)) == m['lengths'], 'FASTA dictionary mismatch', p['ref']
        )
    with pysam.AlignmentFile(
        str(p['bam']), 'rb', index_filename=str(p['bai']), require_index=True
    ) as bam:
        _require(
            dict(zip(bam.references, bam.lengths)) == m['lengths'], 'BAM dictionary mismatch', p['bam']
        )
        _require(
            {rg.get('SM') for rg in bam.header.to_dict().get('RG', [])} == {d},
            f'Expected BAM sample {d}',
            p['bam'],
        )
    with pysam.VariantFile(str(p['baseline']), index_filename=str(p['idx'])) as v:
        _require(
            list(v.header.samples) == [d]
            and chrom in v.header.contigs
            and v.header.contigs[chrom].length in (None, length),
            f'Wrong baseline sample or reference for {d} {chrom}',
            p['baseline'],
        )
        _require(
            next(v.fetch(chrom), None) is not None, f'No baseline records for {chrom}', p['baseline']
        )
    if d in _QUALIFIED:
        _comparator(p, d, chrom)
    return p, length
