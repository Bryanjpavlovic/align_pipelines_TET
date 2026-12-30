"""On-node format check with the synthetic 48-read installation test."""

import json
from pathlib import Path
import random
from types import SimpleNamespace


def fixture(work):
    import pysam

    rng = random.Random(32)
    bases = ''.join(rng.choice('ACGT') for _ in range(1000))
    bases = bases[:500] + 'C' + bases[501:]
    fasta = work / 'ref.fa'
    bam = work / 'donor.bam'
    manifest = work / 'reference_manifest.json'
    lengths = {'synthetic': 1000, 'X': 120, 'Y': 120}
    fasta.write_text('>synthetic\n' + bases + '\n>X\n' + 'T' * 120 + '\n>Y\n' + 'G' * 120 + '\n')
    pysam.faidx(str(fasta))
    manifest.write_text(
        json.dumps(
            dict(
                species='human',
                lengths=lengths,
                nuclear_contigs=list(lengths),
                x_contig='X',
                y_contig='Y',
                autosomes=['synthetic'],
                par_intervals={'X': [], 'Y': []},
            )
        )
    )
    header = dict(
        HD={'VN': '1.6', 'SO': 'coordinate'},
        SQ=[dict(SN=c, LN=n) for c, n in lengths.items()],
        RG=[dict(ID='rg1', SM='SiteTest', LB='lib1', PL='ILLUMINA', PU='unit1')],
    )
    with pysam.AlignmentFile(str(bam), 'wb', header=header) as stream:
        for i in range(48):
            start = 400 + i
            read = bases[start : start + 151]
            alt = i % 2
            offset = 500 - start
            rec = pysam.AlignedSegment(stream.header)
            rec.query_name = 'read' + str(i)
            rec.flag = 16 if i % 4 >= 2 else 0
            rec.reference_id = 0
            rec.reference_start = start
            rec.mapping_quality = 60
            rec.cigarstring = '151M'
            rec.query_sequence = read[:offset] + 'T' + read[offset + 1 :] if alt else read
            rec.query_qualities = pysam.qualitystring_to_array('I' * 151)
            rec.set_tags(
                [('RG', 'rg1'), ('NM', alt), ('MD', f'{offset}C{150-offset}' if alt else '151')]
            )
            stream.write(rec)
    pysam.index(str(bam))
    return dict(
        policy='STAGE_GATK_FULL',
        species='human',
        donor='SiteTest',
        native_autosomes='synthetic',
        input_donor_bam=str(bam),
        input_bam_index=str(bam) + '.bai',
        native_fasta=str(fasta),
        reference_manifest=str(manifest),
        version='test',
    )


def run(out, threads):
    import gatk_call, phase_prod, pysam

    row = fixture(Path(out))
    call = gatk_call.run(row, 'synthetic', out, threads)
    with pysam.VariantFile(call['vcf']) as v:
        sites = [(s.pos, s.ref, s.alts, s.samples['SiteTest']['GT']) for s in v if 'PASS' in s.filter]
        if sites != [(501, 'C', ('T',), (0, 1))]:
            raise RuntimeError(f'Unexpected synthetic GATK call {sites}')
    summary = call['summary']
    qc = summary['verified_blocks'] = {}
    api = phase_prod.producer(qc)
    args = SimpleNamespace(contig='synthetic', sample='SiteTest', gvcf=call['gvcf'])
    with pysam.FastaFile(row['native_fasta']) as ref:
        phase_prod.confidence(api, args, ref, 1000, qc)
    with pysam.VariantFile(call['gvcf']) as v:
        if any(s.start <= 500 < s.stop for s in v):
            raise RuntimeError('Reference confidence covers the known variant')
    print('On-node GATK and reference confidence check passed', summary)
    return summary
