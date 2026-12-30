#!/usr/bin/env python3
"""Sample one native autosome by template, using the DV40 seed and donor-wide mean.

Use the same mean and target across autosomes. Mapped records retain their flags
and tags. Off-contig mates receive the same rank when their contig is processed.
The target is an expected mean, not a per-site depth cap.
"""
import argparse
from hashlib import blake2b
import json
import math
import os
from pathlib import Path
from tempfile import TemporaryDirectory


def key(read_group, query_name):
    if not read_group or not query_name or query_name == '*':
        raise ValueError('Missing read group or template name')
    value = ('A\0' + read_group + '\0' + query_name).encode()
    return int.from_bytes(blake2b(value, digest_size=8).digest(), 'big')


def sample(bam, out, donor, chrom, reference_manifest, mean_depth, target_depth=40.0):
    if not (math.isfinite(mean_depth) and 0 < target_depth < mean_depth):
        raise ValueError('Expected a positive target below the finite donor mean depth')
    fraction = target_depth / mean_depth
    limit = int(fraction * (1 << 64))
    manifest = json.loads(Path(reference_manifest).read_text())
    if not isinstance(manifest, dict):
        raise ValueError('Expected a JSON reference manifest object')
    autosomes = manifest.get('autosomes')
    if (not isinstance(autosomes, list) or chrom not in autosomes or
            chrom in {manifest.get(k) for k in ('x_contig', 'y_contig', 'mt_contig')}):
        raise ValueError(f'{chrom} is not a native autosome in the reference manifest')
    out = Path(out)
    if out.suffix != '.bam':
        raise ValueError('Use a .bam output path')
    for suffix in ('.bam', '.bam.bai', '.bam.csi', '.bai', '.csi'):
        if os.path.lexists(out.with_suffix(suffix)):
            raise FileExistsError(out.with_suffix(suffix))

    import pysam
    total = kept = primary = 0
    with TemporaryDirectory(dir=out.parent) as temp:
        subset = Path(temp) / 'subset.bam'
        with pysam.AlignmentFile(str(bam), 'rb', require_index=True) as src:
            contigs = dict(zip(src.references, src.lengths))
            if chrom not in contigs or manifest.get('lengths') != contigs:
                raise ValueError('BAM and native reference dictionaries differ')
            rg = src.header.to_dict().get('RG', [])
            groups = {r.get('ID') for r in rg}
            if (not groups or not all(groups) or len(groups) != len(rg)
                    or any(r.get('SM') != donor for r in rg)):
                raise ValueError(f'Expected unique read groups for {donor} only')
            with pysam.AlignmentFile(str(subset), 'wb', template=src) as dst:
                for read in src.fetch(chrom, 0, contigs[chrom]):
                    if read.is_unmapped:
                        continue
                    group = read.get_tag('RG') if read.has_tag('RG') else None
                    if group not in groups:
                        raise ValueError('Missing or unrecognized read group')
                    total += 1
                    if key(group, read.query_name) < limit:
                        dst.write(read)
                        kept += 1
                        if not read.flag & 0xF04 and (read.reference_end or 0) > 0:
                            primary += 1
            if {r.contig: r.mapped for r in src.get_index_statistics()}.get(chrom) != total:
                raise ValueError('Inconsistent source alignment count')
        if not primary or not 0 < kept < total:
            raise ValueError('No usable downsample with primary template evidence')
        pysam.index(str(subset))
        with pysam.AlignmentFile(str(subset), 'rb', require_index=True) as check:
            check.check_index()
            if {r.contig: r.mapped for r in check.get_index_statistics() if r.mapped} != {chrom: kept}:
                raise ValueError('Output index disagrees with the sampled alignments')

        # Publish the validated BAM last. Hard links fail if a destination exists.
        index = out.with_suffix('.bam.bai')
        os.link(subset.with_suffix('.bam.bai'), index)
        try:
            os.link(subset, out)
        except OSError:
            if index.samefile(subset.with_suffix('.bam.bai')):
                index.unlink()
            raise
    return dict(donor=donor, chrom=chrom, source_mean_x=mean_depth, target_mean_x=target_depth,
                fraction=fraction, source_mapped=total, retained_mapped=kept,
                observed_fraction=kept / total, seed='A', rank_limit_exclusive=limit)


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument('--bam', required=True, type=Path, help='Indexed donor BAM')
    parser.add_argument('--out', required=True, type=Path, help='New BAM in an existing directory')
    parser.add_argument('--reference-manifest', required=True, type=Path, metavar='JSON')
    parser.add_argument('--donor', '--sample', required=True)
    parser.add_argument('--chrom', required=True)
    parser.add_argument('--mean-depth', required=True, type=float, help='Original donor-wide autosomal mean')
    parser.add_argument('--target-depth', type=float, default=40.0, help='Expected mean depth (default 40)')
    try:
        print(json.dumps(sample(**vars(parser.parse_args())), sort_keys=True))
    except (OSError, ValueError, ImportError) as error:
        parser.error(str(error))


if __name__ == '__main__':
    main()
