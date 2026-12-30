#!/usr/bin/env bash
#SBATCH --job-name=WGS2_reference_check
#SBATCH --partition=foreground_b
#SBATCH --time=7-00:00:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --chdir=/mnt/beegfs/home/b
#SBATCH --output=/mnt/beegfs/home/b/WGS2_PhasePilot/no_umi/reference_check_%j.out
#SBATCH --error=/mnt/beegfs/home/b/WGS2_PhasePilot/no_umi/reference_check_%j.err
set -euo pipefail
module purge
module load miniforge/3 htslib/1.20 samtools/1.20
python3 - "$@" <<'PY'
"""Read-only comparison of the mapping FASTA with the registered graph hs1 input."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import subprocess

p = argparse.ArgumentParser(description=__doc__)
p.add_argument('--mapping-reference', type=Path, default=Path('/mnt/beegfs/home/b/WGS2_PhasePilot/no_umi/reference/reference.fa'))
p.add_argument('--graph-reference', type=Path, default=Path('/mnt/beegfs/genomes_annotations/ancestral_genomes/Anc1_geno_graph/Phase007_Pangenome_Graph_Build/round1_closeout_20260911_v1/graph_inputs/extant_from_cat_hal/hs1.fa'))
p.add_argument('--output-dir', type=Path, default=Path('/mnt/beegfs/home/b/WGS2_PhasePilot/no_umi/reference_compatibility'))
p.add_argument('--samtools', default='samtools')
a = p.parse_args()
for path in (a.mapping_reference, a.graph_reference):
    if not path.is_absolute() or not path.is_file() or not path.stat().st_size:
        raise SystemExit(f'Reference is not available yet: {path}. This is not evidence of a mismatch.')
    if not Path(str(path) + '.fai').is_file():
        raise SystemExit(f'Reference index is not available yet: {path}.fai. Wait for reference preparation/publication.')
if not a.output_dir.is_absolute():
    raise SystemExit('--output-dir must be absolute')
a.output_dir.mkdir(parents=True, exist_ok=True)


def dictionary(path, name):
    before = (path.stat().st_size, path.stat().st_mtime_ns)
    dest = a.output_dir / (name + '.dict')
    subprocess.run([a.samtools, 'dict', '-o', str(dest), str(path)], check=True)
    after = (path.stat().st_size, path.stat().st_mtime_ns)
    if before != after:
        raise SystemExit(f'{path} changed while being read; wait for publication to finish and rerun.')
    records = {}
    with dest.open() as handle:
        for line in handle:
            if line.startswith('@SQ\t'):
                tags = dict(field.split(':', 1) for field in line.rstrip('\n').split('\t')[1:])
                if tags['SN'] in records:
                    raise SystemExit(f'Duplicate sequence name in {path}: {tags["SN"]}')
                records[tags['SN']] = {'length': int(tags['LN']), 'md5': tags['M5']}
    expected = {}
    with Path(str(path) + '.fai').open() as handle:
        for line in handle:
            fields = line.split('\t')
            expected[fields[0]] = int(fields[1])
    if {name: rec['length'] for name, rec in records.items()} != expected:
        raise SystemExit(f'{path} does not match its own FAI lengths/inventory; it may still be publishing. No graph compatibility conclusion was made.')
    return records


def region_digest(path, region):
    process = subprocess.Popen([a.samtools, 'faidx', '-n', '1000000', str(path), region], stdout=subprocess.PIPE)
    digest, length, non_n = hashlib.sha256(), 0, 0
    try:
        if not process.stdout.readline().startswith(b'>'):
            raise ValueError(f'No FASTA header for {region}')
        while True:
            block = process.stdout.read(1024 * 1024)
            if not block:
                break
            sequence = b''.join(block.split()).upper()
            digest.update(sequence)
            length += len(sequence)
            non_n += len(sequence) - sequence.count(b'N')
    finally:
        process.stdout.close()
    if process.wait():
        raise SystemExit(f'samtools faidx failed: {path} {region}')
    return digest.hexdigest(), length, non_n


mapping = dictionary(a.mapping_reference, 'mapping')
graph = dictionary(a.graph_reference, 'graph_hs1')
rows, used_graph = [], set()
for name, entry in mapping.items():
    graph_name = name if name in graph else None
    if graph_name is None:
        aliases = [n for n, other in graph.items() if other == entry]
        if len(aliases) == 1:
            graph_name = aliases[0]
            status = 'IDENTICAL_SEQUENCE_DIFFERENT_NAME'
        else:
            status = 'AMBIGUOUS_IDENTICAL_SEQUENCES' if aliases else 'MAPPING_ONLY'
    else:
        other = graph[graph_name]
        status = ('LENGTH_DIFFERENCE' if other['length'] != entry['length'] else
                  'IDENTICAL_SEQUENCE' if other['md5'] == entry['md5'] else 'SEQUENCE_DIFFERENCE')
    if graph_name is not None:
        used_graph.add(graph_name)
    if name == 'chrY' and graph_name == 'chrY' and status == 'SEQUENCE_DIFFERENCE' and entry['length'] == 62460029:
        # Official CHM13 Y PARs: [0,2458320), [62122809,62460029).
        # Position-preserving masking is established only after actual sequence comparison.
        interval = 'chrY:2458321-62122809'
        outside_mapping = region_digest(a.mapping_reference, interval)
        outside_graph = region_digest(a.graph_reference, interval)
        par1 = region_digest(a.mapping_reference, 'chrY:1-2458320')
        par2 = region_digest(a.mapping_reference, 'chrY:62122810-62460029')
        if outside_mapping[:2] == outside_graph[:2] and outside_mapping[1] == 59664489 and par1[1:] == (2458320, 0) and par2[1:] == (337220, 0):
            status = 'Y_PAR_MASK_ONLY'
    rows.append({'mapping_contig': name, 'graph_contig': graph_name or '',
                 'mapping_length': entry['length'],
                 'graph_length': graph[graph_name]['length'] if graph_name else '',
                 'relationship': status})
for name in graph.keys() - used_graph:
    rows.append({'mapping_contig': '', 'graph_contig': name, 'mapping_length': '',
                 'graph_length': graph[name]['length'], 'relationship': 'GRAPH_ONLY'})
report = a.output_dir / 'reference_comparison.tsv'
with report.open('w') as handle:
    writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter='\t')
    writer.writeheader()
    writer.writerows(rows)
expected = [f'chr{i}' for i in range(1, 23)] + ['chrX']
by_name = {row['mapping_contig']: row for row in rows if row['mapping_contig']}
good = {'IDENTICAL_SEQUENCE', 'IDENTICAL_SEQUENCE_DIFFERENT_NAME'}
unresolved = [name for name in expected if by_name.get(name, {}).get('relationship') not in good]
summary = {
    'mapping_reference': str(a.mapping_reference), 'graph_reference': str(a.graph_reference),
    'autosomes_and_X_identical': len(expected) - len(unresolved), 'expected_autosomes_and_X': len(expected),
    'unresolved_autosomes_and_X': unresolved,
    'sex_and_mitochondrial_records': [row for row in rows if row['mapping_contig'] in ('chrX', 'chrY', 'chrM')],
    'comparison': 'samtools sequence M5 compares bases independent of FASTA wrapping and letter case; names and lengths are checked separately.',
    'scope': 'Comparison to the graph hs1 FASTA identified in the project handoff; no new HAL extraction and no changes to mapping inputs, indexes, BAMs or jobs.',
    'interpretation': 'Identical sequences support direct source-coordinate use in the registered hs1 HAL frame, with explicit aliasing if names differ. Y_PAR_MASK_ONLY preserves positions outside the intentionally masked PARs. Other differences, missing contigs and mitochondrial replacements require explicit reconciliation; matching length alone is insufficient. This does not certify graph clipping, liftover uniqueness, or biological call accuracy.'
}
(a.output_dir / 'reference_comparison.json').write_text(json.dumps(summary, indent=2) + '\n')
print(f'Autosomes + X: {summary["autosomes_and_X_identical"]}/23 exact sequence matches (ignoring letter case).')
for row in rows:
    if row['relationship'] != 'IDENTICAL_SEQUENCE' or row['mapping_contig'] in ('chrX', 'chrY', 'chrM'):
        print('\t'.join(str(row[k]) for k in row))
print(f'Report: {report}')
print('No mapping job, reference or alignment was modified.')
PY
