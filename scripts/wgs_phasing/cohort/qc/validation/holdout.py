"""Reproduce the pre-existing local assembly evaluation sets.

H20961 uses the November Session01 r11 physical split on the r08 mask.
SHA-256 checks are over the original split_parents.tsv.gz rows per
chromosome in the archived order, without a header, including LF.
The original compressed table was verified at build time against its seal
de5f1e6e7f29f1332315aa6f39c5ec210ad42713aa5a87adecb01070bc3472d1.
C8861 uses the November Session02 r12 selection.json and all supported
r10 blocks. Fixed edges count consecutive assembly heterozygotes inside PS
before looking at the production genotypes. No pairing across omissions.
"""
import gzip
import hashlib
import json
from functools import lru_cache
from pathlib import Path

RESERVED = {'H20961': ('chr2', 'chr6', 'chr10', 'chr14', 'chr18', 'chr22'),
 'C8861': ('CM054438.2', 'CM054442.2', 'CM054446.2', 'CM054450.2', 'CM054454.2', 'CM068906.1')}

EXPECTED_EDGES = {'H20961': {'chr1': 54232,
            'chr2': 64605,
            'chr3': 51695,
            'chr4': 46787,
            'chr5': 39610,
            'chr6': 38615,
            'chr7': 40847,
            'chr8': 38143,
            'chr9': 34522,
            'chr10': 37970,
            'chr11': 34313,
            'chr12': 31055,
            'chr13': 24131,
            'chr14': 25877,
            'chr15': 20650,
            'chr16': 23064,
            'chr17': 20809,
            'chr18': 25340,
            'chr19': 16492,
            'chr20': 15360,
            'chr21': 8243,
            'chr22': 15332},
 'C8861': {'CM054434.2': 269974,
           'CM054437.2': 328885,
           'CM054438.2': 329929,
           'CM054439.2': 329000,
           'CM054440.2': 361246,
           'CM054441.2': 180323,
           'CM054442.2': 156589,
           'CM054443.2': 230154,
           'CM054444.2': 303764,
           'CM054445.2': 251311,
           'CM054446.2': 93537,
           'CM054447.2': 239805,
           'CM054448.2': 111452,
           'CM054449.2': 200942,
           'CM054450.2': 189986,
           'CM054451.2': 74242,
           'CM054452.2': 163822,
           'CM054453.2': 64481,
           'CM054454.2': 50585,
           'CM054455.2': 122033,
           'CM054456.2': 47714,
           'CM068905.1': 320359,
           'CM068906.1': 32410}}

_PARENT_SHA256 = {'chr1': 'ee093e21b357225d1ceb21cd4c23d3146227a506cae313e004e2c8410989d6f3',
 'chr10': '635e08c78f3dab0cb5eabb5b8669e4c26a58ab0fdbf4863eaaae2a7839db5e1f',
 'chr11': '5156d5269b1d874d8c7a1e2f5d1b4731b8fbfd54055984c23ad589475e30cd28',
 'chr12': '3782373adef323a1aa20ec6f066016230cc2b4428cbba88cdec714a5634d3992',
 'chr13': 'ef48bd7639d6e45d649835862dfd4d014c1f9c99197b020686821b11e94708ee',
 'chr14': 'cb22d715fd3dbac3da39eea3fe092c32b1c05de67f61d1476f92e651a69389bd',
 'chr15': '20d6907fee65ef03f47f74f237d99b67f13158e25b7b7ac28bbf9d9ada95faa3',
 'chr16': '8ce7331b5eb86b04691f92c16c5fae132945c7e17f5a3980a65399189ff61863',
 'chr17': 'c92ee884dca59b3720c28ef4223409f862c38561b26c000f8256d65c5cfb7604',
 'chr18': 'e1228ce5f1170e1194a4cdf4dc9f28081d6e3f524e011ed2ca8ea9f5f0396a9a',
 'chr19': '5e3e706c45435e2258b4fb83bce4c0a832d53d7d91be69c181d62a4a052b1da1',
 'chr2': 'b9a9b04fc5f985d9565549b1ef32f6d4424251ef18f46822b2fe50491e9ffb01',
 'chr20': '7f28a99aadad8a4e04bc4794322af6e296a6ade028182639119dbbb793ba9c99',
 'chr21': 'e2d290e03583620956038960569fd7b811b0788501ef6000aac4e04ec6a21e04',
 'chr22': 'a3d6aac3c75ef21f0e83ed4544014b04f46e0ac72f6c040c46da4641c25fbeba',
 'chr3': '05e2c9b0c70a13ce0cf40d47891b00985c963007a019136187d064f39fad5567',
 'chr4': '092564bddae4388bfe4396146cd460567a8dcc3d18a8ecb8e55e9cc5ff88c149',
 'chr5': '168b24475c6fa47e99a1f1d6cca9c44b03add572464d20fd4d4ba235e2845de4',
 'chr6': 'c3105bc9d2719b3fb979355b448dd1d9b617e82eddfaf77d0184116312dbd0da',
 'chr7': 'a61bf4eb57552c239e345e42f38ba762ff246d60af60b886f57f297f405e9eb3',
 'chr8': '27788c1dbf7676224f7f31d17887ddf3e07114eb2ff94f7d675357a78b934f11',
 'chr9': '8971ffe58b77d64856b9d7c4e91b1e2d641f33d1b7068257d53da711d0eedbde'}

_SEED = 'H20961_assembly_holdout_20261129_v1'

_CHIMP_BED_SHA256 = 'd89ee73f3e6d420f96f9f2cc5eb1e966d0906a239caed68044e3e17d15f82859'

_HUMAN_BED = Path('/mnt/beegfs/genomes_annotations/Tet_panel_Phasing/resources/assemblies/H20961/qualified_r08/supported_phase.bed.gz')


def is_reserved(donor, chrom):
    """Whether this chromosome was in the historical outer split."""
    return chrom in RESERVED[donor]


def expected_edges(donor, chrom):
    """Fixed adjacent assembly pair count for the primary subset on this autosome."""
    return EXPECTED_EDGES[donor][chrom]


@lru_cache(maxsize=2)
def _human_selection(path, size, modified_ns):
    del size, modified_ns  # Part of the cache identity
    groups = {}
    selected = {chrom: set() for chrom in _PARENT_SHA256}
    counts = dict.fromkeys(selected, 0)
    previous = dict.fromkeys(selected, 0)
    with gzip.open(path, 'rt', encoding='utf-8') as src:
        for line in src:
            chrom, start, end, ps, n, parent, q1, s1, q2, s2 = line.rstrip('\r\n').split('\t')
            start, end, ps, n = map(int, (start, end, ps, n))
            if (chrom not in selected or not previous[chrom] <= start < end or ps != start + 1
                    or n < 2 or not parent.isdigit() or not 0 < int(parent) <= ps):
                raise ValueError(f'Invalid H20961 phase BED at {chrom} PS {ps}')
            previous[chrom] = end
            fields = ('H20961', chrom, parent, q1, s1, q2, s2)
            if fields not in groups:
                encoded = json.dumps(fields, ensure_ascii=True, separators=(',', ':')).encode()
                key = hashlib.sha256(_SEED.encode() + b'\n' + encoded).hexdigest()
                role = 'withheld_assessment' if int(key, 16) % 3 == 0 else 'incorporation_eligible'
                partition = 'outer' if is_reserved('H20961', chrom) else 'development'
                groups[fields] = [key, role, partition, 0, 0, start, end]
            record = groups[fields]
            record[3] += 1
            record[4] += n
            record[6] = end
            if record[1] == 'withheld_assessment':
                selected[chrom].add(ps)
                counts[chrom] += n - 1
    digests = {chrom: hashlib.sha256() for chrom in selected}
    for fields, record in sorted(groups.items()):
        line = '\t'.join(map(str, (*fields, *record))) + '\n'
        digests[fields[1]].update(line.encode())
    for chrom in selected:
        if digests[chrom].hexdigest() != _PARENT_SHA256[chrom] or counts[chrom] != expected_edges('H20961', chrom):
            raise ValueError(f'H20961 {chrom} physical groups or pair counts differ from the r11 seal')
    return {chrom: frozenset(blocks) for chrom, blocks in selected.items()}


@lru_cache(maxsize=2)
def _verify_chimp_bed(path, size, modified_ns):
    del size, modified_ns
    digest = hashlib.sha256()
    with path.open('rb') as src:
        for chunk in iter(lambda: src.read(1024 * 1024), b''):
            digest.update(chunk)
    if digest.hexdigest() != _CHIMP_BED_SHA256:
        raise ValueError('C8861 supported phase BED differs from the r10 qualified mask')


def assessment_blocks(donor, chrom, bed_path=None):
    """Return H20961 local integer PS set, or None for all C8861 blocks.

    Supply the original qualified supported_phase.bed.gz (whole file).
    For C8861 an explicit path also verifies the archived r10 file hash.
    """
    expected_edges(donor, chrom)  # Refuse out-of-scope donors and contigs
    if donor == 'C8861' and bed_path is None:
        return None
    path = Path(bed_path) if bed_path is not None else _HUMAN_BED
    stat = path.stat()
    if donor == 'C8861':
        _verify_chimp_bed(path, stat.st_size, stat.st_mtime_ns)
        return None
    return _human_selection(path, stat.st_size, stat.st_mtime_ns)[chrom]


# Relative path, archived size, supported count and discordant count.
# H20961 from r13 resource_paths.tsv and outer_*/outer.json.gz.
# C8861 from r12 bulk_paths.tsv and chromosomes/confirm_*.json.
_HISTORICAL = {
    "H20961": {
        "chr2": ("Session01/continuations/20261129/runs/r13/jobs/outer_1/checkpoints/assessment_chr2/withheld_pairs.tsv.gz",
                        702412, 61049, 216),
        "chr6": ("Session01/continuations/20261129/runs/r13/jobs/outer_2/checkpoints/assessment_chr6/withheld_pairs.tsv.gz",
                        419123, 36578, 142),
        "chr10": ("Session01/continuations/20261129/runs/r13/jobs/outer_3/checkpoints/assessment_chr10/withheld_pairs.tsv.gz",
                        410490, 35640, 127),
        "chr14": ("Session01/continuations/20261129/runs/r13/jobs/outer_3/checkpoints/assessment_chr14/withheld_pairs.tsv.gz",
                        273908, 18458, 76),
        "chr18": ("Session01/continuations/20261129/runs/r13/jobs/outer_2/checkpoints/assessment_chr18/withheld_pairs.tsv.gz",
                        272099, 21295, 75),
        "chr22": ("Session01/continuations/20261129/runs/r13/jobs/outer_1/checkpoints/assessment_chr22/withheld_pairs.tsv.gz",
                        159356, 8551, 56),
    },
    "C8861": {
        "CM054438.2": ("Session02/continuations/20261129/runs/r12/jobs/confirm_CM054438_2/outputs/reference_pairs.tsv.gz",
                        4735032, 275088, 1941),
        "CM054442.2": ("Session02/continuations/20261129/runs/r12/jobs/confirm_CM054442_2/outputs/reference_pairs.tsv.gz",
                        2290953, 134570, 902),
        "CM054446.2": ("Session02/continuations/20261129/runs/r12/jobs/confirm_CM054446_2/outputs/reference_pairs.tsv.gz",
                        1384435, 79073, 590),
        "CM054450.2": ("Session02/continuations/20261129/runs/r12/jobs/confirm_CM054450_2/outputs/reference_pairs.tsv.gz",
                        2664570, 152723, 1305),
        "CM054454.2": ("Session02/continuations/20261129/runs/r12/jobs/confirm_CM054454_2/outputs/reference_pairs.tsv.gz",
                        744578, 39893, 383),
        "CM068906.1": ("Session02/continuations/20261129/runs/r12/jobs/confirm_CM068906_1/outputs/reference_pairs.tsv.gz",
                        482050, 27174, 234),
    },
}
_ARCHIVE_ROOTS = (
    Path('/mnt/beegfs/home/b/WGS_Phasing_Finalization/archive/from_resource_root'),
    Path('/mnt/beegfs/genomes_annotations/Tet_panel_Phasing'),
)

_HUMAN_COLUMNS = ('chrom left1 right1 local_PS parent_sha256 distance context '
                  'original_reads original_combined tested_core_r09 assembly_READ_last').split()
_CHIMP_COLUMNS = ('chrom asm_ps left_assembly_key right_assembly_key span_bp '
                  'left_compatible right_compatible supported_method_mask switch_method_mask').split()
_STATES = {'concordant': 0, 'switch': 1, 'missing_compatible_endpoint': None,
           'no_explicit_endpoint': None, 'disconnected': None}
_KEVIN = 1 << 11  # zero-based corrected/western_kevin in all six archived method_order arrays


def historical_path(donor, chrom):
    if is_reserved(donor, chrom):
        relative = _HISTORICAL[donor][chrom][0]
        return next((root / relative for root in _ARCHIVE_ROOTS if (root / relative).is_file()), None)
    return None


def historical_edges(donor, chrom):
    """Look up earlier support for the same reserved assembly adjacencies.

    Return None if nonreserved or absent. Otherwise return a dict indexed by
    (integer assembly PS, left 1-based position, right 1-based position).
    Values are 0 for concordant, 1 for discordant, None for unsupported.
    Validate the full key set against the current assembly before comparing.
    This lookup never reads the original genotypes or any other chromosome.
    """
    if not is_reserved(donor, chrom):
        return None
    relative, size, supported, discordant = _HISTORICAL[donor][chrom]
    table = {}
    human = donor == 'H20961'
    try:
        path = historical_path(donor, chrom)
        if path is None:
            return None
        if path.stat().st_size != size:
            raise ValueError(f'Archived byte size differs for {path}')
        with gzip.open(path, 'rt', encoding='utf-8') as src:
            columns = src.readline().rstrip('\r\n').split('\t')
            if columns != (_HUMAN_COLUMNS if human else _CHIMP_COLUMNS):
                raise ValueError(f'Unexpected historical pair header in {path}')
            for line in src:
                f = line.rstrip('\r\n').split('\t')
                if len(f) != len(columns) or f[0] != chrom:
                    raise ValueError(f'Wrong row length or chromosome in {path}')
                if human:
                    ps, left, right = int(f[3]), int(f[1]), int(f[2])
                    value = _STATES[f[9]]
                else:
                    ps = int(f[1])
                    left, right = (int(x.split(':', 1)[0]) for x in f[2:4])
                    support, errors = int(f[7], 16), int(f[8], 16)
                    if errors & ~support or support < 0 or support >= (1 << 13):
                        raise ValueError(f'Invalid historical flags in {path}')
                    value = int(bool(errors & _KEVIN)) if support & _KEVIN else None
                key = (ps, left, right)
                if not 0 < ps <= left < right or key in table:
                    raise ValueError(f'Invalid historical edge {key} in {path}')
                table[key] = value
    except (OSError, EOFError, KeyError, UnicodeError) as error:
        raise ValueError(f'Cannot read historical {relative} ({error})') from error
    if (len(table) != expected_edges(donor, chrom)
            or sum(v is not None for v in table.values()) != supported
            or sum(v == 1 for v in table.values()) != discordant):
        raise ValueError(f'Historical fixed-pair counts differ from archived totals for {donor} {chrom}')
    return table
