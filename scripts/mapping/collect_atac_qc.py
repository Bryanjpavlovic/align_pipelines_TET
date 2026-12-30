#!/usr/bin/env python3
"""
ATAC-seq QC Statistics Collection - V5

Collects QC metrics from ATAC-seq BAM and fragment files with proper filtering:
- Uses RNA-seq filtered barcodes as the valid cell list
- Analyzes with and without mitochondrial reads
- Reports metrics for all 4 combinations
- Counts primary read ends and assigned pairs separately
- Includes zero-count RNA-called cells in per-cell medians
- Samples fragment sizes throughout the file for each slice

Usage:
  python collect_atac_qc.py --generate-test-sbatch --library 1
  python collect_atac_qc.py --generate-all-sbatch --submit
  python collect_atac_qc.py --run --library 1 --ramdisk /dev/shm/atac_qc_12345
"""

import os
import sys
import re
import json
import subprocess
import gzip
import argparse
import hashlib
import shutil
import shlex
import tempfile
import time
from pathlib import Path
from collections import defaultdict
import numpy as np

# ============================================================================
# CONFIGURATION
# ============================================================================

ATAC_BASE_PATH = "/mnt/beegfs/tetraploid_multiome_cis_trans/ATAC/mapping_output"
RNA_BASE_PATH = "/mnt/beegfs/tetraploid_multiome_cis_trans/3P/mapping_output"
STATS_DIR = "/mnt/beegfs/tetraploid_multiome_cis_trans/ATAC/qc/atac_qc_stats"
QC_SCHEMA_VERSION = 5
SCRIPT_PATH = str(Path(__file__).resolve())

MITO_CHROM = "chrM"

# Number of fragment sizes to sample PER SLICE
# We sample throughout the file, not just first N lines
FRAG_SIZE_SAMPLE_TARGET = 500000

# ============================================================================
# SBATCH TEMPLATE
# ============================================================================

SBATCH_TEMPLATE = """#!/bin/bash
#SBATCH --job-name=atac_qc_{lib_num}
#SBATCH --output={stats_dir}/logs/atac_qc_lib{lib_num}_%j.out
#SBATCH --error={stats_dir}/logs/atac_qc_lib{lib_num}_%j.err
#SBATCH --time=6:00:00
#SBATCH --cpus-per-task={cpus}
#SBATCH --mem={mem}
#SBATCH --partition={partition}
#SBATCH --nodes=1
#SBATCH --exclude=squirtle
{exclusive}

echo "=========================================="
echo "ATAC QC Collection: Library {lib_num}"
echo "Started at: $(date)"
echo "Running on: $(hostname)"
echo "=========================================="

set -euo pipefail

module purge
module load miniforge/3
module load htslib/1.20
module load samtools/1.20
module load genomics-base

ATAC_DIR="{atac_base}/{atac_lib_name}"
RNA_DIR="{rna_base}/{rna_lib_name}"

BAM_ORIG="${{ATAC_DIR}}/atac.bam"
FRAG_ORIG="${{ATAC_DIR}}/atac_fragments.tsv.gz"
BARCODES_ORIG="${{RNA_DIR}}/filtered/barcodes.tsv.gz"

for f in "$BAM_ORIG" "$FRAG_ORIG" "$BARCODES_ORIG"; do
    if [ ! -f "$f" ]; then
        echo "ERROR: File not found: $f" >&2
        exit 1
    fi
done

echo "Running QC directly from the source files..."
python3 "{script_path}" --run --library {lib_num} --threads "$SLURM_CPUS_PER_TASK" \
    --bam "$BAM_ORIG" --fragments "$FRAG_ORIG" --barcodes "$BARCODES_ORIG" \
    --stats-dir "{stats_dir}" {extra_args}

echo "COMPLETED: Library {lib_num}"
"""


# ============================================================================
# HELPER FUNCTIONS
# ============================================================================

def get_lib_names(lib_num):
    atac_name = f"Tet_2025_Multiome-ATAC_{lib_num}"
    rna_name = f"Tet_2025_Multiome-RNA_{lib_num}"
    return atac_name, rna_name


def get_all_library_numbers():
    base = Path(ATAC_BASE_PATH)
    nums = []
    for d in base.iterdir():
        if d.is_dir() and d.name.startswith('Tet_2025_Multiome-ATAC_'):
            match = re.search(r'ATAC_(\d+)$', d.name)
            if match:
                nums.append(int(match.group(1)))
    return sorted(nums)


def get_smallest_library():
    base = Path(ATAC_BASE_PATH)
    smallest_num = None
    smallest_size = float('inf')
    for lib_num in get_all_library_numbers():
        atac_name, _ = get_lib_names(lib_num)
        bam = base / atac_name / "atac.bam"
        if bam.exists():
            size = bam.stat().st_size
            if size < smallest_size:
                smallest_size = size
                smallest_num = lib_num
    return smallest_num, smallest_size


def load_rna_barcodes(barcode_file):
    barcodes = set()
    opener = gzip.open if str(barcode_file).endswith('.gz') else open
    with opener(barcode_file, 'rt') as f:
        for line in f:
            bc = line.strip()
            if bc:
                barcodes.add(bc)
    return barcodes


def resolve_bam_qc_helper(helper=None):
    prefix = Path(__file__).resolve().parents[2]
    candidates = [Path(helper)] if helper else [prefix / 'bin' / 'atac_bam_qc', prefix / 'atac_bam_qc']
    if not helper:
        found = shutil.which('atac_bam_qc')
        if found:
            candidates.append(Path(found))
    for candidate in candidates:
        if candidate.is_file() and os.access(candidate, os.X_OK):
            return candidate.resolve()
    raise FileNotFoundError('atac_bam_qc is not installed; build/install the ATAC helpers or set --bam-qc-helper')


def _file_sha256(path, decompressed=False):
    digest = hashlib.sha256()
    opener = gzip.open if decompressed and str(path).endswith('.gz') else open
    with opener(path, 'rb') as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b''):
            digest.update(block)
    return digest.hexdigest()


def _file_identity(path):
    path = Path(path).resolve()
    try:
        info = path.stat()
    except FileNotFoundError:
        return {'path': str(path), 'exists': False}
    return {'path': str(path), 'size': info.st_size, 'mtime_ns': info.st_mtime_ns,
            'ctime_ns': info.st_ctime_ns}


def build_qc_identity(bam_path, frag_path, barcode_path, *, raw_input_provenance=None,
                      bam_qc_helper=None):
    """Fingerprint original sources and small implementation/roster files, not BAM contents."""
    helper = resolve_bam_qc_helper(bam_qc_helper)
    identity = {
        'schema': QC_SCHEMA_VERSION,
        'bam': _file_identity(bam_path),
        'fragments': _file_identity(frag_path),
        'rna_barcodes': {'path': str(Path(barcode_path).resolve()),
                         'content_sha256': _file_sha256(barcode_path, decompressed=True)},
        'collector_sha256': _file_sha256(__file__),
        'native_helper': {'path': str(helper), 'sha256': _file_sha256(helper), 'protocol': 1},
        'fragment_sample_target': FRAG_SIZE_SAMPLE_TARGET,
        'mitochondrial_contig': MITO_CHROM,
    }
    if raw_input_provenance is not None:
        identity['raw_input_provenance'] = raw_input_provenance
    return identity


def qc_outputs_current(stats_path, per_cell_path, expected_identity):
    try:
        with open(stats_path) as handle:
            stats = json.load(handle)
        return (stats.get('qc_schema_version') == QC_SCHEMA_VERSION
                and stats.get('qc_identity') == expected_identity
                and Path(per_cell_path).is_file()
                and stats.get('per_cell_table') == _file_identity(per_cell_path))
    except (OSError, ValueError):
        return False


def write_per_cell_table(path, lib_num, valid_barcodes, counts):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    columns = ('primary_read_ends', 'nonmito_primary_read_ends', 'assigned_pairs',
               'nonmito_assigned_pairs', 'unique_fragments', 'nonmito_unique_fragments')
    barcodes = set(valid_barcodes)
    for values in counts.values():
        barcodes.update(values)
    temporary = path.with_name(path.name + f'.tmp.{os.getpid()}')
    try:
        with gzip.open(temporary, 'wt') as handle:
            handle.write('library_number\tbarcode\trna_called\t' + '\t'.join(columns) + '\n')
            for barcode in sorted(barcodes):
                values = (str(counts.get(column, {}).get(barcode, 0)) for column in columns)
                handle.write(f'{lib_num}\t{barcode}\t{int(barcode in valid_barcodes)}\t'
                             + '\t'.join(values) + '\n')
        os.replace(temporary, path)
    finally:
        if temporary.exists():
            temporary.unlink()
    return _file_identity(path)


# ============================================================================
# BAM ANALYSIS
# ============================================================================

def analyze_bam(bam_path, valid_barcodes, threads=4, *, barcode_counts=None, bam_qc_helper=None):
    print(f"  Analyzing BAM file...")
    print(f"    Valid barcodes from RNA: {len(valid_barcodes):,}")
    
    barcode_reads_all = defaultdict(int)
    barcode_reads_no_mito = defaultdict(int)
    barcode_pairs_all = defaultdict(int)
    barcode_pairs_no_mito = defaultdict(int)
    
    cmd = [str(resolve_bam_qc_helper(bam_qc_helper)), '--bam', str(bam_path),
           '--threads', str(threads)]
    process = subprocess.Popen(cmd, stdout=subprocess.PIPE, text=True)
    totals = None
    try:
        if process.stdout.readline().rstrip('\n') != 'ATAC_BAM_QC\t1':
            raise RuntimeError('Unexpected atac_bam_qc output protocol')
        for line in process.stdout:
            fields = line.rstrip('\n').split('\t')
            if fields[0] == 'totals' and len(fields) == 9 and totals is None:
                totals = [int(value) for value in fields[1:]]
            elif fields[0] == 'barcode' and len(fields) == 6:
                bc = fields[1]
                values = [int(value) for value in fields[2:]]
                for counts, value in zip((barcode_reads_all, barcode_reads_no_mito,
                                           barcode_pairs_all, barcode_pairs_no_mito), values):
                    # Zero entries must not change the all-barcode populations.
                    if value:
                        counts[bc] = value
            else:
                raise RuntimeError('Malformed atac_bam_qc summary row')
        returncode = process.wait()
    except BaseException:
        process.kill()
        process.wait()
        raise
    finally:
        process.stdout.close()
    if returncode != 0 or totals is None:
        raise RuntimeError(f'atac_bam_qc failed for {bam_path} (exit {returncode})')
    (total_reads, mapped_reads, duplicate_reads, mito_reads, total_read_pairs,
     mapped_read_pairs, mito_read_pairs, nonprimary_alignments) = totals

    print(f"    Total reads: {total_reads:,}")
    print(f"    Mapped reads: {mapped_reads:,}")
    
    stats = {
        'qc_schema_version': QC_SCHEMA_VERSION,
        'read_count_unit': 'primary_read_ends_in_barcode_assigned_BAM_including_duplicates_and_unmapped',
        'read_pair_count_unit': 'primary_read1_records_in_barcode_assigned_BAM_including_duplicates_and_unmapped',
        'mapped_read_pair_definition': 'at_least_one_mapped_mate',
        'no_mito_read_pair_definition': 'neither_mapped_mate_on_chrM;_unmapped_pairs_retained',
        'called_cell_median_population': 'all_paired_RNA_called_cells_including_zero_counts',
        'total_reads': total_reads,
        'mapped_reads': mapped_reads,
        'duplicate_reads': duplicate_reads,
        'mito_reads': mito_reads,
        'total_read_pairs': total_read_pairs,
        'mapped_read_pairs': mapped_read_pairs,
        'mito_read_pairs': mito_read_pairs,
        'nonprimary_alignments': nonprimary_alignments,
        'pair_mapping_rate': (mapped_read_pairs / total_read_pairs * 100) if total_read_pairs else 0,
        'mapping_rate': (mapped_reads / total_reads * 100) if total_reads > 0 else 0,
        'duplicate_rate': (duplicate_reads / total_reads * 100) if total_reads > 0 else 0,
        'mito_fraction': (mito_reads / mapped_reads * 100) if mapped_reads > 0 else 0,
        'total_barcodes_in_bam': len(barcode_reads_all),
    }
    
    slices = {
        'all_bc_all_reads': (set(barcode_reads_all.keys()), barcode_reads_all),
        'all_bc_no_mito': (set(barcode_reads_no_mito.keys()), barcode_reads_no_mito),
        'valid_bc_all_reads': (valid_barcodes, {bc: barcode_reads_all.get(bc, 0) for bc in valid_barcodes}),
        'valid_bc_no_mito': (valid_barcodes, {bc: barcode_reads_no_mito.get(bc, 0) for bc in valid_barcodes}),
    }
    
    for slice_name, (bc_set, reads_dict) in slices.items():
        read_counts = [reads_dict.get(bc, 0) for bc in bc_set]
        stats[f'{slice_name}_num_cells_with_reads'] = sum(count > 0 for count in read_counts)
        if read_counts:
            stats[f'{slice_name}_num_cells'] = len(read_counts)
            stats[f'{slice_name}_total_reads'] = sum(read_counts)
            stats[f'{slice_name}_median_reads_per_cell'] = float(np.median(read_counts))
            stats[f'{slice_name}_mean_reads_per_cell'] = float(np.mean(read_counts))
            stats[f'{slice_name}_frac_reads'] = (sum(read_counts) / total_reads * 100) if total_reads > 0 else 0
        else:
            for suffix in ['_num_cells', '_total_reads', '_median_reads_per_cell', '_mean_reads_per_cell', '_frac_reads']:
                stats[f'{slice_name}{suffix}'] = 0

    pair_slices = {
        'all_bc_all_reads': (set(barcode_pairs_all), barcode_pairs_all),
        'all_bc_no_mito': (set(barcode_pairs_no_mito), barcode_pairs_no_mito),
        'valid_bc_all_reads': (valid_barcodes, barcode_pairs_all),
        'valid_bc_no_mito': (valid_barcodes, barcode_pairs_no_mito),
    }
    for slice_name, (bc_set, pairs_dict) in pair_slices.items():
        pair_counts = [pairs_dict.get(bc, 0) for bc in bc_set]
        stats[f'{slice_name}_num_cells_with_read_pairs'] = sum(count > 0 for count in pair_counts)
        stats[f'{slice_name}_total_read_pairs'] = sum(pair_counts)
        stats[f'{slice_name}_median_read_pairs_per_cell'] = float(np.median(pair_counts)) if pair_counts else 0
        stats[f'{slice_name}_mean_read_pairs_per_cell'] = float(np.mean(pair_counts)) if pair_counts else 0
        stats[f'{slice_name}_frac_read_pairs'] = (sum(pair_counts) / total_read_pairs * 100) if total_read_pairs else 0
    
    if barcode_counts is not None:
        barcode_counts.update(primary_read_ends=barcode_reads_all,
                              nonmito_primary_read_ends=barcode_reads_no_mito,
                              assigned_pairs=barcode_pairs_all,
                              nonmito_assigned_pairs=barcode_pairs_no_mito)
    return stats


# ============================================================================
# FRAGMENT FILE ANALYSIS - FIXED SAMPLING
# ============================================================================

def analyze_fragments(frag_path, valid_barcodes, *, barcode_counts=None):
    """
    Analyze fragment file with proper sampling for all slices.
    
    KEY FIX: We now collect fragment sizes for each slice separately,
    sampling throughout the entire file rather than just first N lines.
    """
    print(f"  Analyzing fragment file...")
    print(f"    Valid barcodes from RNA: {len(valid_barcodes):,}")
    
    bc_frags_all = defaultdict(int)
    bc_frags_no_mito = defaultdict(int)
    
    # Collect fragment sizes for each slice separately
    # We'll use reservoir sampling to get a representative sample
    frag_sizes = {
        'all_bc_all_reads': [],
        'all_bc_no_mito': [],
        'valid_bc_all_reads': [],
        'valid_bc_no_mito': [],
    }
    
    total_fragments = 0
    mito_fragments = 0
    
    # Count totals for each slice (for reservoir sampling)
    slice_counts = {k: 0 for k in frag_sizes.keys()}
    
    opener = gzip.open if str(frag_path).endswith('.gz') else open
    
    # First pass: count fragments and do reservoir sampling
    np.random.seed(42)  # Reproducibility
    
    with opener(frag_path, 'rt') as f:
        for i, line in enumerate(f):
            if i % 10000000 == 0 and i > 0:
                print(f"      Processed {i:,} fragments...")
            
            parts = line.strip().split('\t')
            if len(parts) < 4:
                continue
            
            chrom, start, end, barcode = parts[0], int(parts[1]), int(parts[2]), parts[3]
            frag_size = end - start
            
            total_fragments += 1
            is_mito = (chrom == MITO_CHROM)
            is_valid = (barcode in valid_barcodes)
            
            if is_mito:
                mito_fragments += 1
            
            bc_frags_all[barcode] += 1
            if not is_mito:
                bc_frags_no_mito[barcode] += 1
            
            # Reservoir sampling for each slice
            def reservoir_sample(slice_key, should_include):
                if not should_include:
                    return
                slice_counts[slice_key] += 1
                n = slice_counts[slice_key]
                
                if len(frag_sizes[slice_key]) < FRAG_SIZE_SAMPLE_TARGET:
                    frag_sizes[slice_key].append(frag_size)
                else:
                    # Reservoir sampling: replace with probability target/n
                    j = np.random.randint(0, n)
                    if j < FRAG_SIZE_SAMPLE_TARGET:
                        frag_sizes[slice_key][j] = frag_size
            
            reservoir_sample('all_bc_all_reads', True)
            reservoir_sample('all_bc_no_mito', not is_mito)
            reservoir_sample('valid_bc_all_reads', is_valid)
            reservoir_sample('valid_bc_no_mito', is_valid and not is_mito)
    
    print(f"    Total fragments: {total_fragments:,}")
    print(f"    Mitochondrial fragments: {mito_fragments:,}")
    print(f"    Fragment sizes sampled per slice:")
    for k, v in frag_sizes.items():
        print(f"      {k}: {len(v):,}")
    
    stats = {
        'total_fragments': total_fragments,
        'mito_fragments': mito_fragments,
        'mito_fragment_fraction': (mito_fragments / total_fragments * 100) if total_fragments > 0 else 0,
        'total_barcodes_in_frags': len(bc_frags_all),
    }
    
    # Calculate per-slice statistics
    slice_data = {
        'all_bc_all_reads': (set(bc_frags_all.keys()), bc_frags_all),
        'all_bc_no_mito': (set(bc_frags_no_mito.keys()), bc_frags_no_mito),
        'valid_bc_all_reads': (valid_barcodes, {bc: bc_frags_all.get(bc, 0) for bc in valid_barcodes}),
        'valid_bc_no_mito': (valid_barcodes, {bc: bc_frags_no_mito.get(bc, 0) for bc in valid_barcodes}),
    }
    
    for slice_name, (bc_set, frags_dict) in slice_data.items():
        frag_counts = [frags_dict.get(bc, 0) for bc in bc_set]
        stats[f'{slice_name}_num_cells_with_frags'] = sum(count > 0 for count in frag_counts)
        sizes = frag_sizes[slice_name]
        
        if frag_counts:
            stats[f'{slice_name}_total_frags'] = sum(frag_counts)
            stats[f'{slice_name}_median_frags_per_cell'] = float(np.median(frag_counts))
            stats[f'{slice_name}_mean_frags_per_cell'] = float(np.mean(frag_counts))
            stats[f'{slice_name}_frac_frags'] = (sum(frag_counts) / total_fragments * 100) if total_fragments > 0 else 0
        else:
            for suffix in ['_total_frags', '_median_frags_per_cell', '_mean_frags_per_cell', '_frac_frags']:
                stats[f'{slice_name}{suffix}'] = 0
        
        if sizes:
            stats[f'{slice_name}_median_frag_size'] = float(np.median(sizes))
            stats[f'{slice_name}_mean_frag_size'] = float(np.mean(sizes))
            
            n_frags = len(sizes)
            stats[f'{slice_name}_nfr_fraction'] = sum(1 for s in sizes if s < 147) / n_frags * 100
            stats[f'{slice_name}_mono_nuc_fraction'] = sum(1 for s in sizes if 147 <= s < 294) / n_frags * 100
            stats[f'{slice_name}_di_nuc_fraction'] = sum(1 for s in sizes if 294 <= s < 441) / n_frags * 100
            
            hist, _ = np.histogram(sizes, bins=np.arange(0, 1001, 5))
            stats[f'{slice_name}_frag_size_hist'] = hist.tolist()
    
    stats['frag_size_bins'] = np.arange(0, 1001, 5)[:-1].tolist()
    
    if barcode_counts is not None:
        barcode_counts.update(unique_fragments=bc_frags_all,
                              nonmito_unique_fragments=bc_frags_no_mito)
    return stats


# ============================================================================
# MAIN COLLECTION
# ============================================================================

def collect_library_stats(lib_num, ramdisk=None, threads=4, *, bam_path=None, frag_path=None,
                          barcode_path=None, per_cell_path=None, raw_input_provenance=None,
                          bam_qc_helper=None):
    print(f"\n{'='*60}")
    print(f"Collecting stats for Library {lib_num}")
    print(f"{'='*60}")
    
    started = time.perf_counter()
    phases = {}
    counts = {}
    atac_name, rna_name = get_lib_names(lib_num)
    input_dir = Path(ramdisk) if ramdisk is not None else Path(ATAC_BASE_PATH) / atac_name
    bam_path = Path(bam_path) if bam_path is not None else input_dir / 'atac.bam'
    frag_path = Path(frag_path) if frag_path is not None else input_dir / 'atac_fragments.tsv.gz'
    barcode_path = Path(barcode_path) if barcode_path is not None else (
        input_dir / 'barcodes.tsv.gz' if ramdisk is not None else
        Path(RNA_BASE_PATH) / rna_name / 'filtered' / 'barcodes.tsv.gz')

    stats = {
        'qc_schema_version': QC_SCHEMA_VERSION,
        'library_number': lib_num,
        'atac_library': atac_name,
        'rna_library': rna_name,
    }
    
    print(f"\nLoading RNA-seq filtered barcodes...")
    phase_start = time.perf_counter()
    valid_barcodes = load_rna_barcodes(barcode_path)
    phases['rna_barcodes'] = time.perf_counter() - phase_start
    stats['rna_filtered_cells'] = len(valid_barcodes)
    print(f"  Loaded {len(valid_barcodes):,} valid barcodes")
    
    if bam_path.exists():
        print(f"\nBAM Analysis:")
        phase_start = time.perf_counter()
        bam_stats = analyze_bam(bam_path, valid_barcodes, threads, barcode_counts=counts,
                                bam_qc_helper=bam_qc_helper)
        phases['bam'] = time.perf_counter() - phase_start
        stats.update(bam_stats)
    
    if frag_path.exists():
        print(f"\nFragment Analysis:")
        phase_start = time.perf_counter()
        frag_stats = analyze_fragments(frag_path, valid_barcodes, barcode_counts=counts)
        phases['fragments'] = time.perf_counter() - phase_start
        stats.update(frag_stats)
        # Compatibility alias for a fragment-only collection. In valid-cell
        # slices the population is the RNA roster, including zero-count cells.
        for slice_name in ('all_bc_all_reads', 'all_bc_no_mito', 'valid_bc_all_reads', 'valid_bc_no_mito'):
            stats.setdefault(f'{slice_name}_num_cells', len(valid_barcodes) if slice_name.startswith('valid_')
                             else stats[f'{slice_name}_num_cells_with_frags'])
    
    if per_cell_path is not None:
        phase_start = time.perf_counter()
        stats['per_cell_table'] = write_per_cell_table(per_cell_path, lib_num, valid_barcodes, counts)
        phases['per_cell_export'] = time.perf_counter() - phase_start
    if raw_input_provenance is not None:
        stats['raw_input_provenance'] = raw_input_provenance
    phases['total_collection'] = time.perf_counter() - started
    stats['phase_wall_seconds'] = phases
    rates = {}
    if phases.get('bam', 0) > 0:
        rates['bam_alignment_records'] = (stats['total_reads'] + stats['nonprimary_alignments']) / phases['bam']
    if phases.get('fragments', 0) > 0:
        rates['fragment_rows'] = stats['total_fragments'] / phases['fragments']
    stats['phase_records_per_second'] = rates
    for phase, seconds in phases.items():
        print(f'  {phase}: {seconds:.3f} seconds')
    for phase, rate in rates.items():
        print(f'  {phase}: {rate:,.1f} records/second')

    # Summary
    prefix = 'valid_bc_no_mito'
    print(f"\n{'='*60}")
    print(f"SUMMARY for Library {lib_num}")
    print(f"{'='*60}")
    print(f"  RNA-filtered cells: {stats.get('rna_filtered_cells', 0):,}")
    print(f"  Mapping rate: {stats.get('mapping_rate', 0):.1f}%")
    print(f"  Duplicate rate: {stats.get('duplicate_rate', 0):.1f}%")
    print(f"  Mito fraction: {stats.get('mito_fraction', 0):.1f}%")
    print(f"  Valid cells (no mito):")
    print(f"    Cells with ATAC fragments: {stats.get(f'{prefix}_num_cells_with_frags', 0):,}")
    print(f"    Median assigned pairs/cell: {stats.get(f'{prefix}_median_read_pairs_per_cell', 0):,.1f}")
    print(f"    Median frags/cell: {stats.get(f'{prefix}_median_frags_per_cell', 0):,.0f}")
    print(f"    Frac assigned pairs in cells: {stats.get(f'{prefix}_frac_read_pairs', 0):.1f}%")
    
    return stats


def save_stats(stats, lib_num, stats_dir=None):
    stats_dir = Path(stats_dir) if stats_dir is not None else Path(STATS_DIR)
    stats_dir.mkdir(parents=True, exist_ok=True)
    output_file = stats_dir / f"library_{lib_num}_stats.json"
    temporary = output_file.with_name(output_file.name + f'.tmp.{os.getpid()}')
    try:
        with open(temporary, 'w') as handle:
            json.dump(stats, handle, indent=2)
            handle.write('\n')
        os.replace(temporary, output_file)
    finally:
        if temporary.exists():
            temporary.unlink()
    print(f"\nSaved stats to: {output_file}")
    return output_file


def collect_library_outputs(lib_num, bam_path, frag_path, barcode_path, stats_dir, threads=4,
                            *, work_dir=None, copy_inputs=False, raw_input_provenance=None,
                            bam_qc_helper=None, force=False):
    original = [Path(path).resolve() for path in (bam_path, frag_path, barcode_path)]
    stats_dir = Path(stats_dir)
    stats_path = stats_dir / f'library_{lib_num}_stats.json'
    per_cell_path = stats_dir / f'library_{lib_num}_per_cell.tsv.gz'
    identity = build_qc_identity(*original, raw_input_provenance=raw_input_provenance,
                                 bam_qc_helper=bam_qc_helper)
    if not force and qc_outputs_current(stats_path, per_cell_path, identity):
        print(f'Library {lib_num}: QC JSON and per-cell table match current inputs; reusing')
        with open(stats_path) as handle:
            return json.load(handle)

    def collect(paths):
        return collect_library_stats(lib_num, threads=threads, bam_path=paths[0], frag_path=paths[1],
                                     barcode_path=paths[2], per_cell_path=per_cell_path,
                                     raw_input_provenance=raw_input_provenance,
                                     bam_qc_helper=bam_qc_helper)

    if copy_inputs:
        if work_dir is None:
            raise ValueError('copy_inputs requires an explicit work_dir on BeeGFS or RAM')
        Path(work_dir).mkdir(parents=True, exist_ok=True)
        with tempfile.TemporaryDirectory(prefix=f'library_{lib_num}_', dir=work_dir) as directory:
            names = ('atac.bam', 'atac_fragments.tsv' + ('.gz' if str(original[1]).endswith('.gz') else ''),
                     'barcodes.tsv' + ('.gz' if str(original[2]).endswith('.gz') else ''))
            staged = [Path(directory) / name for name in names]
            for source, target in zip(original, staged):
                if source.exists():
                    shutil.copy2(source, target)
            stats = collect(staged)
    else:
        stats = collect(original)
    if identity != build_qc_identity(*original, raw_input_provenance=raw_input_provenance,
                                      bam_qc_helper=bam_qc_helper):
        raise RuntimeError('QC inputs or implementation changed during collection; results were not committed')
    stats['qc_identity'] = identity
    # Commit JSON last; it records the identity of the completed per-cell table.
    save_stats(stats, lib_num, stats_dir)
    return stats


# ============================================================================
# SBATCH GENERATION
# ============================================================================

# Libraries that need more time/resources
SLOW_LIBRARIES = {1, 2, 3, 4, 30, 32, 38}

def safe_partition(value):
    if not re.fullmatch(r'[A-Za-z0-9_.-]+(?:,[A-Za-z0-9_.-]+)*', value):
        raise argparse.ArgumentTypeError('partition must be a name or comma-separated names')
    return value


def generate_sbatch_script(lib_num, test_mode=False, *, bam_qc_helper=None, force=False,
                           raw_input_provenance=None, partition='compute'):
    partition = safe_partition(partition)
    atac_name, rna_name = get_lib_names(lib_num)
    
    is_slow = lib_num in SLOW_LIBRARIES
    
    cpus = 4
    # Preserve the existing memory ceilings until full-library native QC is measured.
    mem = "500G" if test_mode else ("300G" if is_slow else "250G")
    time = "4:00:00" if test_mode else ("12:00:00" if is_slow else "6:00:00")
    exclusive = ""

    logs_dir = Path(STATS_DIR) / "logs"
    logs_dir.mkdir(parents=True, exist_ok=True)
    sbatch_dir = Path(STATS_DIR) / "sbatch"
    sbatch_dir.mkdir(parents=True, exist_ok=True)
    
    # Update template with time
    template = SBATCH_TEMPLATE.replace("#SBATCH --time=6:00:00", f"#SBATCH --time={time}")
    
    script_content = template.format(
        lib_num=lib_num, atac_lib_name=atac_name, rna_lib_name=rna_name,
        atac_base=ATAC_BASE_PATH, rna_base=RNA_BASE_PATH,
        stats_dir=STATS_DIR, script_path=SCRIPT_PATH,
        cpus=cpus, mem=mem, exclusive=exclusive, partition=partition,
        extra_args=' '.join((['--bam-qc-helper', shlex.quote(str(bam_qc_helper))] if bam_qc_helper else [])
                            + (['--force'] if force else [])
                            + (['--raw-input-provenance', shlex.quote(str(raw_input_provenance))]
                               if raw_input_provenance else []))
    )
    
    script_path = sbatch_dir / f"collect_qc_lib{lib_num}.sbatch"
    with open(script_path, 'w') as f:
        f.write(script_content)
    os.chmod(script_path, 0o755)
    return script_path, is_slow


# ============================================================================
# MAIN
# ============================================================================

def main():
    global STATS_DIR
    parser = argparse.ArgumentParser(description='ATAC-seq QC Statistics Collection V5')
    parser.add_argument('--generate-test-sbatch', action='store_true')
    parser.add_argument('--generate-all-sbatch', action='store_true')
    parser.add_argument('--library', type=int)
    parser.add_argument('--submit', action='store_true')
    parser.add_argument('--partition', type=safe_partition, default='compute',
                        help='Partition(s) for generated QC jobs, comma-separated (default: compute)')
    parser.add_argument('--list-libraries', action='store_true')
    parser.add_argument('--run', action='store_true', help=argparse.SUPPRESS)
    parser.add_argument('--ramdisk', type=str, help=argparse.SUPPRESS)
    parser.add_argument('--threads', type=int, default=4, help='Total native BAM QC thread budget')
    parser.add_argument('--bam', type=Path)
    parser.add_argument('--fragments', type=Path)
    parser.add_argument('--barcodes', type=Path)
    parser.add_argument('--stats-dir', type=Path, default=Path(STATS_DIR))
    parser.add_argument('--bam-qc-helper', type=Path)
    parser.add_argument('--raw-input-provenance', type=Path, help='Optional JSON describing the raw source inputs')
    parser.add_argument('--force', action='store_true', help='Recollect even when both QC outputs match inputs')
    
    args = parser.parse_args()
    STATS_DIR = str(args.stats_dir)
    provenance = None
    if args.raw_input_provenance:
        with open(args.raw_input_provenance) as handle:
            provenance = json.load(handle)
    
    if args.list_libraries:
        print(f"\nLibraries:\n")
        for lib_num in get_all_library_numbers():
            atac_name, rna_name = get_lib_names(lib_num)
            bam = Path(ATAC_BASE_PATH) / atac_name / "atac.bam"
            bc = Path(RNA_BASE_PATH) / rna_name / "filtered" / "barcodes.tsv.gz"
            bam_size = f"{bam.stat().st_size / (1024**3):.1f} GB" if bam.exists() else "missing"
            bc_status = "OK" if bc.exists() else "MISSING"
            print(f"  {lib_num:2d}: ATAC {bam_size:>10s} | RNA barcodes: {bc_status}")
        return
    
    if args.run:
        if args.library is None:
            parser.error('--run requires --library')
        atac_name, rna_name = get_lib_names(args.library)
        directory = Path(args.ramdisk) if args.ramdisk else Path(ATAC_BASE_PATH) / atac_name
        bam = args.bam or directory / 'atac.bam'
        fragments = args.fragments or directory / 'atac_fragments.tsv.gz'
        barcodes = args.barcodes or (directory / 'barcodes.tsv.gz' if args.ramdisk else
                    Path(RNA_BASE_PATH) / rna_name / 'filtered' / 'barcodes.tsv.gz')
        collect_library_outputs(args.library, bam, fragments, barcodes, args.stats_dir, args.threads,
                                bam_qc_helper=args.bam_qc_helper, raw_input_provenance=provenance,
                                force=args.force)
        return

    if args.generate_test_sbatch:
        lib_num = args.library if args.library else get_smallest_library()[0]
        if lib_num is None:
            print("ERROR: No libraries found")
            sys.exit(1)
        script, is_slow = generate_sbatch_script(lib_num, test_mode=True, bam_qc_helper=args.bam_qc_helper,
                                                 force=args.force, raw_input_provenance=args.raw_input_provenance,
                                                 partition=args.partition)
        print(f"Generated: {script}")
        if args.submit:
            result = subprocess.run(['sbatch', str(script)], capture_output=True, text=True)
            print(f"Submitted: {result.stdout.strip()}" if result.returncode == 0 else f"Failed: {result.stderr}")
        return
    
    if args.generate_all_sbatch:
        lib_nums = get_all_library_numbers()
        print(f"\nGenerating sbatch scripts for {len(lib_nums)} libraries...")
        print(f"Libraries using a 12-hour wall limit: {sorted(SLOW_LIBRARIES)}")
        
        normal_scripts = []
        slow_scripts = []
        
        for lib_num in lib_nums:
            atac_name, rna_name = get_lib_names(lib_num)
            identity = build_qc_identity(Path(ATAC_BASE_PATH) / atac_name / 'atac.bam',
                                         Path(ATAC_BASE_PATH) / atac_name / 'atac_fragments.tsv.gz',
                                         Path(RNA_BASE_PATH) / rna_name / 'filtered' / 'barcodes.tsv.gz',
                                         bam_qc_helper=args.bam_qc_helper, raw_input_provenance=provenance)
            if not args.force and qc_outputs_current(
                    Path(STATS_DIR) / f'library_{lib_num}_stats.json',
                    Path(STATS_DIR) / f'library_{lib_num}_per_cell.tsv.gz', identity):
                print(f'  Skipping Library {lib_num} (QC outputs match current inputs)')
                continue
            script, is_slow = generate_sbatch_script(lib_num, test_mode=False, bam_qc_helper=args.bam_qc_helper,
                                                     force=args.force, raw_input_provenance=args.raw_input_provenance,
                                                     partition=args.partition)
            if is_slow:
                slow_scripts.append(script)
                print(f"  Generated: {script.name} [12-hour limit]")
            else:
                normal_scripts.append(script)
                print(f"  Generated: {script.name}")
        
        print(f"\nGenerated {len(normal_scripts)} normal + {len(slow_scripts)} slow scripts")
        
        if args.submit:
            print("\nSubmitting normal jobs first...")
            for script in normal_scripts:
                result = subprocess.run(['sbatch', str(script)], capture_output=True, text=True)
                print(f"  {script.name}: {result.stdout.strip()}" if result.returncode == 0 else f"  FAILED: {result.stderr}")
            
            print("\nSubmitting slow jobs (will queue behind normal jobs)...")
            for script in slow_scripts:
                result = subprocess.run(['sbatch', str(script)], capture_output=True, text=True)
                print(f"  {script.name}: {result.stdout.strip()}" if result.returncode == 0 else f"  FAILED: {result.stderr}")
        return
    
    parser.print_help()


if __name__ == "__main__":
    main()
