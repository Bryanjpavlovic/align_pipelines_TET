#!/usr/bin/env python3
"""
Integrated Mapping Pipeline for 10X Multiome ATAC-seq Data - V3

Changes from V2:
  - Symlinks now include run tags: LibName_S##_L##__RunTag__R#_001.fastq.gz
    Run numbering is per-library (Run001, Run002...), ordered by folder age
  - Collision-safe: no symlink can ever overwrite another, script aborts if it would
  - Manifest file records original path -> symlinked name for every file
  - --libraries flag to process a subset by number (e.g. --libraries 3 5 12 34)
  - --consolidate mode called from sbatch for run-tagged symlinking
  - Separate controller and worker wall-time budgets

Usage:
  python3 integrated_atac_map_pipeline_V3.py \
    --input-dirs /mnt/beegfs/reads/10X_ATAC_multiome/BP12957 \
                 /mnt/beegfs/reads/10X_ATAC_multiome/BP14536B \
    --output-base /mnt/beegfs/tetmultiome_atac/ \
    --libraries 3 5 12 34 \
    --submit-jobs
"""

import argparse
import glob
import gzip
import hashlib
import json
import os
import shlex
import subprocess
import sys
import uuid
from pathlib import Path
from datetime import datetime
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor, as_completed
from contextlib import ExitStack
from itertools import zip_longest
from tempfile import TemporaryDirectory
import re


RELEASE = "2026-10-16-v17-atac-targeted-recovery"
EXPORT_SELECTION_VERSION = 2
ALIGN_PIPELINES_ROOT = Path(__file__).resolve().parents[2]
DEFAULT_ATAC_WORKFLOW = str(ALIGN_PIPELINES_ROOT / "workflows" / "align_atac.nf")
DEFAULT_ATAC_LIB_PREFIX = "Tet_2025_Multiome-ATAC_"


# ============================================================================
# HELPER FUNCTIONS
# ============================================================================

def get_file_size(filepath):
    """Get file size in bytes, following symlinks."""
    try:
        return os.path.getsize(filepath)
    except OSError:
        return 0


def find_fastq_triplets(input_dir):
    """Return (genomic R1, barcode read, genomic mate 2) for each raw set.

    Detect legacy R1/R2/R3 and current R1/I2/R2 layouts independently for
    each filename stem. I1 is the sample index and is not needed for mapping.
    Read length does not determine layout: PE50 and PE151 sets can coexist.
    """
    triplets = []
    for suffix in ("fastq.gz", "fq.gz"):
        for r1_file in glob.glob(os.path.join(input_dir, f"*_R1_*.{suffix}")):
            stem, tail = os.path.basename(r1_file).rsplit('_R1_', 1)
            mates = {
                role: os.path.join(input_dir, f"{stem}_{role}_{tail}")
                for role in ('R2', 'R3', 'I2')
            }
            if not os.path.isfile(mates['R2']):
                continue
            has_r3 = os.path.isfile(mates['R3'])
            has_i2 = os.path.isfile(mates['I2'])
            if has_r3 and has_i2:
                raise ValueError(
                    f"Ambiguous ATAC FASTQ set: {r1_file} has both R3 and I2. "
                    "The shared R2 cannot be assigned both barcode and genomic roles; "
                    "keep the separate exports in their original input directories."
                )
            if has_r3:
                triplets.append((r1_file, mates['R2'], mates['R3']))
            elif has_i2:
                triplets.append((r1_file, mates['I2'], mates['R2']))
    return sorted(set(triplets))


def extract_library_name(fastq_file, prefix=DEFAULT_ATAC_LIB_PREFIX):
    """Extract a canonical library name from legacy or annotated FASTQs."""
    basename = os.path.basename(fastq_file)
    match = re.match(r'(.+?)_S\d+_L\d+', basename)
    if match:
        candidate = match.group(1)
    else:
        candidate = re.sub(r'_(?:R[123]|I2)_.*', '', basename)
    if prefix:
        prefixed = re.match(rf'({re.escape(prefix)}\d+)(?:_|$)', candidate)
        if prefixed:
            return prefixed.group(1)
    return re.sub(r'(?:_L\d+)+$', '', candidate)


def insert_run_tag(basename, run_tag):
    """
    Insert __RunTag before the R1, R2, R3, or I2 read-role token.
    
    Tet_2025_Multiome-ATAC_3_S3_L002_R3_001.fastq.gz
    -> Tet_2025_Multiome-ATAC_3_S3_L002__Run001_R3_001.fastq.gz
    
    All biological reads in a set retain the same run-tagged filename stem.
    """
    m = re.match(r'^(.+_S\d+_L\d+)(_(?:R[123]|I2)_.+)$', basename)
    if m:
        return f"{m.group(1)}__{run_tag}{m.group(2)}"
    # Fallback: insert before the read-role token.
    m = re.match(r'^(.+?)(_(?:R[123]|I2)_.+)$', basename)
    if m:
        return f"{m.group(1)}__{run_tag}{m.group(2)}"
    # Last resort
    return f"{basename}__{run_tag}"


def get_folder_sort_key(folder_path):
    """Sort key for input folders: by modification time (oldest first), name as tiebreaker."""
    try:
        mtime = os.path.getmtime(folder_path)
    except OSError:
        mtime = 0
    return (mtime, os.path.basename(folder_path))


def extract_flowcell_lane(fastq_path):
    """
    Extract flowcell ID and lane number from the first read header of a FASTQ.
    
    Read header format: @InstrumentID:RunNum:FlowcellID:Lane:...
    e.g. @A01535:265:HW5MYDRX3:2:1101:5327:1000 1:N:0:ACGTATCA
    
    Returns (flowcell, lane_num) e.g. ('HW5MYDRX3', '2')
    Returns ('unknown', '0') if extraction fails.
    """
    import gzip
    try:
        with gzip.open(fastq_path, 'rt') as f:
            header = f.readline().strip()
        fields = header.split(':')
        if len(fields) >= 4:
            flowcell = fields[2]
            lane_num = fields[3]
            return (flowcell, lane_num)
    except Exception as e:
        print(f"    WARNING: Could not extract flowcell/lane from {fastq_path}: {e}")
    return ('unknown', '0')


def extract_sample_lane(fastq_basename):
    """
    Extract S# and L### from a FASTQ basename.
    e.g. Tet_2025_Multiome-ATAC_3_S3_L002_R1_001.fastq.gz -> ('S3', 'L002')
    """
    m = re.search(r'_(S\d+)_(L\d+)', fastq_basename)
    if m:
        return (m.group(1), m.group(2))
    return ('S0', 'L000')


def library_nums_to_names(lib_nums, prefix=DEFAULT_ATAC_LIB_PREFIX):
    """Convert library numbers like [3, 5, 12] to full names."""
    return {f"{prefix}{n}" for n in lib_nums}


def cluster_name(header):
    """Physical cluster identity, excluding read numbers and appended barcodes."""
    name = re.sub(br'/[1234]$', b'', header.split()[0].lstrip(b'@'))
    fields = name.split(b':')
    if len(fields) >= 7 and all(fields[i].lstrip(b'-').isdigit()
                                for i in (1, 3, 4, 5, 6)):
        return b':'.join(fields[:7])
    return name


def export_records(entries):
    """Stream synchronized biological read roles across an export's chunks."""
    def chunk_key(entry):
        match = re.search(r'_R1_(\d+)\.', os.path.basename(entry[1]))
        return (int(match.group(1)) if match else 0, entry[1])

    for _, r1, barcode, mate2 in sorted(entries, key=chunk_key):
        with ExitStack() as stack:
            handles = [stack.enter_context(gzip.open(path, 'rb'))
                       for path in (r1, barcode, mate2)]
            while True:
                records = [[handle.readline() for _ in range(4)] for handle in handles]
                if not any(record[0] for record in records):
                    break
                if any(not record[0].startswith(b'@') or not record[2].startswith(b'+')
                       or not record[1].strip()
                       or len(record[1].rstrip()) != len(record[3].rstrip())
                       for record in records):
                    raise ValueError(f"Incomplete FASTQ record while comparing exports: {r1}")
                names = [cluster_name(record[0]) for record in records]
                if len(set(names)) != 1:
                    raise ValueError(f"Unsynchronized ATAC export: {r1}")
                yield (names[0], records[0][1].rstrip(),
                       records[1][1].rstrip()[-16:], records[2][1].rstrip())


def preferred_export(left, right):
    """Choose a complete equal/longer reexport; None requests a disjointness check."""
    left_extends = right_extends = True
    count = 0
    with ExitStack() as stack:
        left_records = export_records(left)
        right_records = export_records(right)
        stack.callback(left_records.close)
        stack.callback(right_records.close)
        for a, b in zip_longest(left_records, right_records):
            if count == 0 and a is not None and b is not None and a[0] != b[0]:
                # Separate index bins can share a sequencing lane. Different first
                # clusters alone cannot establish whether their full sets overlap.
                return None
            if a is None or b is None or a[0] != b[0] or a[2] != b[2]:
                raise ValueError(
                    "Potentially overlapping ATAC exports have different cluster membership, "
                    "order, or cell barcodes: " + left[0][1] + " and " + right[0][1] +
                    ". Supply one complete export for this sequencing unit; "
                    "partial or reordered replacements cannot be combined automatically."
                )
            left_extends &= a[1].startswith(b[1]) and a[3].startswith(b[3])
            right_extends &= b[1].startswith(a[1]) and b[3].startswith(a[3])
            count += 1
    if not count or not (left_extends or right_extends):
        raise ValueError(
            "ATAC reexports do not provide one consistent equal/longer genomic pair: "
            + left[0][1] + " and " + right[0][1]
        )
    # Equal reads need only one copy; prefer the I2 export when both are equivalent.
    if right_extends and (not left_extends or '_I2_' in os.path.basename(right[0][2])):
        return right
    return left


def exports_are_disjoint(left, right, directory, indexes):
    """Prove disjoint physical clusters using bounded-memory, R1-only sorting."""
    paths = []
    for entries in (left, right):
        key = tuple(entry[1] for entry in entries)
        if key not in indexes:
            path = Path(directory) / f'clusters_{len(indexes)}.txt'
            with path.open('wb') as output:
                for r1 in key:
                    with gzip.open(r1, 'rb') as handle:
                        while True:
                            header = handle.readline()
                            if not header:
                                break
                            sequence, plus, quality = (handle.readline() for _ in range(3))
                            if (not header.startswith(b'@') or not plus.startswith(b'+')
                                    or not sequence.strip()
                                    or len(sequence.rstrip()) != len(quality.rstrip())):
                                raise ValueError(f'Incomplete FASTQ record while checking clusters: {r1}')
                            output.write(cluster_name(header) + b'\n')
                if output.tell() == 0:
                    raise ValueError(f'Empty ATAC export: {key[0]}')
            subprocess.run(
                ['sort', '-u', '--parallel=1', '-S', '256M', '-T', str(directory),
                 '-o', str(path), str(path)],
                env={**os.environ, 'LC_ALL': 'C'}, check=True,
            )
            indexes[key] = path
        paths.append(indexes[key])
    with paths[0].open('rb') as a, paths[1].open('rb') as b:
        first, second = a.readline(), b.readline()
        while first and second:
            if first == second:
                return False
            if first < second:
                first = a.readline()
            else:
                second = b.readline()
    return True


def select_sequencing_exports(entries, scratch_dir=None):
    """Retain independent runs and replace verified duplicate exports only.

    Full scans occur only for ambiguous same-lane exports, during the compute job's
    consolidation. Folder names, sample numbers and PE length alone never
    decide whether an independent PE50 dataset is discarded.
    """
    groups = defaultdict(lambda: defaultdict(list))
    seen_sources = set()
    for entry in entries:
        folder, r1, barcode, mate2 = entry
        sources = tuple(os.path.realpath(path) for path in (r1, barcode, mate2))
        if sources in seen_sources:
            continue
        seen_sources.add(sources)
        with gzip.open(r1, 'rb') as handle:
            header = handle.readline()
        fields = cluster_name(header).split(b':') if header.startswith(b'@') else []
        # Non-Illumina names cannot establish cross-export identity.
        unit = tuple(fields[:4]) if len(fields) >= 7 else sources
        layout = 'I2' if '_I2_' in os.path.basename(barcode) else 'R3'
        stem = os.path.basename(r1).rsplit('_R1_', 1)[0]
        groups[unit][(os.path.realpath(folder), layout, stem)].append(entry)

    selected = []
    for exports in groups.values():
        candidates = list(exports.values())
        retained = [candidates[0]]
        with ExitStack() as stack:
            check_dir = None
            indexes = {}
            for candidate in candidates[1:]:
                for i, prior in enumerate(retained):
                    print(f"    Comparing same-lane exports: {prior[0][1]} and {candidate[0][1]}", flush=True)
                    chosen = preferred_export(prior, candidate)
                    if chosen is None:
                        if check_dir is None:
                            check_dir = stack.enter_context(TemporaryDirectory(
                                prefix='atac_export_', dir=scratch_dir or os.getcwd()))
                        print('    Checking complete physical-cluster sets for overlap (R1 only)...', flush=True)
                        if not exports_are_disjoint(prior, candidate, check_dir, indexes):
                            raise ValueError(
                                'Overlapping ATAC exports are not complete ordered replacements: '
                                + prior[0][1] + ' and ' + candidate[0][1]
                                + '. Partial or reordered replacements cannot be combined automatically.'
                            )
                        print('    Verified disjoint cluster sets; retaining both exports.', flush=True)
                        continue
                    omitted = candidate if chosen is prior else prior
                    print(f"    Using {chosen[0][1]}; equivalent shorter/equal export omitted: {omitted[0][1]}")
                    retained[i] = chosen
                    break
                else:
                    retained.append(candidate)
        for candidate in retained:
            selected.extend(candidate)
    selected_set = set(selected)
    return list(dict.fromkeys(entry for entry in entries if entry in selected_set))


def export_candidate_identity(entries):
    """Small resume identity; no FASTQ content hashing or repeated full scans."""
    candidates = []
    for entry in entries:
        sources = []
        for path in entry[1:]:
            realpath = os.path.realpath(path)
            stat = os.stat(realpath)
            sources.append([realpath, stat.st_size, stat.st_mtime_ns, stat.st_ctime_ns])
        candidates.append({'entry': list(entry), 'sources': sources})
    return candidates


def select_cached_exports(libraries, project_dir, workers=2):
    """Compare uncached libraries on the controller's two allocated CPUs.

    Only the parent writes successful selections to the atomic resume cache.
    Full comparisons occur here in the scheduled consolidation, not planning.
    """
    cache_path = Path(project_dir) / 'export_selection_cache.json'
    cache = {}
    if cache_path.is_file():
        try:
            saved = json.loads(cache_path.read_text())
            if saved.get('version') == EXPORT_SELECTION_VERSION:
                cache = saved.get('libraries', {})
        except (OSError, ValueError):
            print('  Export-selection cache unreadable; rechecking input exports')
    selections = {}
    updated = dict(cache)
    pending = {}
    for library, entries in libraries.items():
        identity = export_candidate_identity(entries)
        prior = cache.get(library, {})
        selected = [tuple(entry) for entry in prior.get('selected', [])]
        if prior.get('candidates') == identity and selected and set(selected).issubset(entries):
            print(f'  Reusing verified export selection for {library}')
            selections[library] = selected
        else:
            pending[library] = (entries, identity)

    failures = {}
    if pending:
        with ProcessPoolExecutor(max_workers=min(workers, 2, len(pending))) as pool:
            futures = {
                pool.submit(select_sequencing_exports, entries, project_dir): library
                for library, (entries, _) in pending.items()
            }
            for future in as_completed(futures):
                library = futures[future]
                entries, identity = pending[library]
                try:
                    selected = future.result()
                    if export_candidate_identity(entries) != identity:
                        raise ValueError(f'FASTQ sources changed during export comparison: {library}')
                except Exception as exc:
                    failures[library] = exc
                    continue
                selections[library] = selected
                updated[library] = {'candidates': identity, 'selected': selected}
                # Persist each completion, including successes beside a failed library.
                temporary = cache_path.with_name(f'.{cache_path.name}.{os.getpid()}.tmp')
                try:
                    temporary.write_text(json.dumps({'version': EXPORT_SELECTION_VERSION, 'libraries': updated}, indent=2) + '\n')
                    os.replace(temporary, cache_path)
                finally:
                    temporary.unlink(missing_ok=True)
    if failures:
        raise failures[next(library for library in libraries if library in failures)]
    # Completion order must not alter run numbering or staged source order.
    return {library: selections[library] for library in libraries}


# ============================================================================
# CONSOLIDATION
# ============================================================================

def consolidate_inputs(input_dirs, consolidated_dir, project_dir,
                       filter_lib_names=None, lib_prefix=DEFAULT_ATAC_LIB_PREFIX):
    """
    Create run-tagged symlinks for all FASTQ triplets.
    
    Every file gets a run tag inserted: __Run001__, __Run002__, etc.
    Run numbering is per-library, ordered by source folder age (oldest first),
    with name sort as tiebreaker for same-age folders.
    
    Reuses only an existing symlink to the exact same source and aborts if any
    target would collide or if unrelated FASTQs are already staged.
    Writes manifest and run assignment files for full traceability.
    """
    os.makedirs(consolidated_dir, exist_ok=True)
    os.makedirs(project_dir, exist_ok=True)
    
    # -------------------------------------------------------------------------
    # Step 1: Scan all input dirs, group triplets by library
    # -------------------------------------------------------------------------
    # Sort input dirs by age (oldest first), name as tiebreaker
    sorted_dirs = sorted(input_dirs, key=get_folder_sort_key)
    
    # lib_name -> [(folder_path, genomic_r1, barcode, genomic_r2), ...]
    lib_folder_triplets = defaultdict(list)
    
    for input_dir in sorted_dirs:
        if not os.path.isdir(input_dir):
            print(f"  WARNING: {input_dir} not found, skipping")
            continue
        
        run_id = os.path.basename(input_dir)
        triplets = find_fastq_triplets(input_dir)
        
        if not triplets:
            print(f"  WARNING: No ATAC triplets found in {run_id}")
            continue
        
        print(f"  Scanned {run_id}: {len(triplets)} triplets")
        
        for r1, r2, r3 in triplets:
            lib_name = extract_library_name(r1, lib_prefix)
            if filter_lib_names is not None and lib_name not in filter_lib_names:
                continue
            lib_folder_triplets[lib_name].append((input_dir, r1, r2, r3))
    
    if not lib_folder_triplets:
        print("  ERROR: No libraries found to consolidate!")
        sys.exit(1)

    lib_folder_triplets = select_cached_exports(lib_folder_triplets, project_dir)
    
    # -------------------------------------------------------------------------
    # Step 2: Assign per-library run numbers
    # -------------------------------------------------------------------------
    # For each library, unique folders in order of appearance (age-sorted).
    # Each folder gets Run001, Run002, etc for that library.
    
    # lib_name -> {folder_path: "Run001"}
    lib_run_tags = {}
    
    for lib_name, entries in lib_folder_triplets.items():
        seen_folders = []
        for folder_path, _, _, _ in entries:
            if folder_path not in seen_folders:
                seen_folders.append(folder_path)
        
        run_map = {}
        for idx, folder_path in enumerate(seen_folders):
            run_map[folder_path] = f"Run{idx + 1:03d}"
        
        lib_run_tags[lib_name] = run_map
    
    # -------------------------------------------------------------------------
    # Step 3: Create symlinks with collision checking + extract RG metadata
    # -------------------------------------------------------------------------
    symlink_registry = {}  # symlink_basename -> original_full_path
    manifest = []
    rg_metadata = []  # (fnbase, library, bp_id, sample_idx, lane, flowcell, flowcell_lane)
    total_triplets = 0
    
    print(f"\n  Creating run-tagged symlinks and extracting RG metadata...")
    
    for lib_name in sorted(lib_folder_triplets.keys()):
        entries = lib_folder_triplets[lib_name]
        run_map = lib_run_tags[lib_name]
        
        lib_triplet_count = 0
        lib_runs_seen = []
        
        for folder_path, r1, r2, r3 in entries:
            run_tag = run_map[folder_path]
            folder_name = os.path.basename(folder_path)
            
            if folder_name not in [x[1] for x in lib_runs_seen]:
                lib_runs_seen.append((run_tag, folder_name))
            
            # Extract flowcell and lane from R1 header (once per triplet)
            flowcell, lane_num = extract_flowcell_lane(r1)
            sample_idx, lane_id = extract_sample_lane(os.path.basename(r1))
            
            # R1 identifies the common stem for both raw read layouts.
            r1_new_base = insert_run_tag(os.path.basename(r1), run_tag)
            fnbase = r1_new_base.rsplit('_R1_', 1)[0]
            source_chunk = r1_new_base.rsplit('_R1_', 1)[1].split('.', 1)[0]
            if source_chunk != '001':
                fnbase += f"__Part{source_chunk}"
            
            # Build the full RG string that NF will use in minimap2 -R
            # Single \t in the file — Groovy interpolation doesn't re-escape,
            # so minimap2 receives literal \t and converts to tab internally
            rg_id = f"{lib_name}_{folder_name}_{sample_idx}_{lane_id}"
            pu = f"{flowcell}.{lane_num}"
            bs = chr(92)  # single backslash
            sep = bs + "t"  # \t in the file
            rg_string = f"@RG{sep}ID:{rg_id}{sep}SM:{lib_name}{sep}PL:Illumina{sep}PU:{pu}{sep}DS:{folder_name}"
            
            rg_metadata.append((fnbase, lib_name, folder_name, sample_idx, lane_id,
                               flowcell, lane_num, pu, rg_id, rg_string))
            
            for src in [r1, r2, r3]:
                orig_base = os.path.basename(src)
                new_base = insert_run_tag(orig_base, run_tag)
                
                # COLLISION CHECK: registry
                if new_base in symlink_registry:
                    existing_src = symlink_registry[new_base]
                    print(f"\n  !! FATAL COLLISION DETECTED !!")
                    print(f"     Symlink name:  {new_base}")
                    print(f"     Already from:  {existing_src}")
                    print(f"     New source:    {src}")
                    print(f"     Aborting to prevent data loss.")
                    sys.exit(1)
                
                dst = os.path.join(consolidated_dir, new_base)
                
                # COLLISION CHECK: filesystem.  A failed downstream Nextflow
                # run may be safely resumed: reuse only an existing symlink
                # that resolves to this exact source.  Everything else is a
                # hard failure, so no file can be silently replaced.
                if os.path.lexists(dst):
                    if os.path.islink(dst) and os.path.realpath(dst) == os.path.realpath(src):
                        pass
                    else:
                        print(f"\n  !! FATAL: Target already exists on disk !!")
                        print(f"     {dst}")
                        print(f"     Existing target is not the expected source: {src}")
                        print(f"     Aborting to prevent data loss.")
                        sys.exit(1)
                else:
                    os.symlink(src, dst)
                symlink_registry[new_base] = src
                manifest.append((src, new_base, lib_name, run_tag, folder_name))
            
            lib_triplet_count += 1
            total_triplets += 1
        
        run_str = ", ".join(f"{t}={f}" for t, f in lib_runs_seen)
        print(f"    {lib_name}: {lib_triplet_count} triplets, {len(run_map)} run(s) [{run_str}]")
    
    # -------------------------------------------------------------------------
    # Step 4: Reject stale inputs and verify counts
    # -------------------------------------------------------------------------
    unexpected_existing = sorted(
        path for suffix in ('fastq.gz', 'fq.gz')
        for path in glob.glob(os.path.join(consolidated_dir, f'*.{suffix}'))
        if os.path.basename(path) not in symlink_registry
    )
    if unexpected_existing:
        print("\n  !! FATAL: Unrelated FASTQs already exist in mapping_input !!")
        for path in unexpected_existing[:5]:
            print(f"     {path}")
        print("     Refusing to mix staged runs; use a new orchestrator --run-name.")
        sys.exit(1)

    staged_triplets = find_fastq_triplets(consolidated_dir)
    num_legacy = sum('_R3_' in os.path.basename(mate2)
                     for _, _, mate2 in staged_triplets)
    num_current = len(staged_triplets) - num_legacy
    
    print(f"\n  Consolidation summary:")
    print(f"    Libraries:      {len(lib_folder_triplets)}")
    print(f"    Total triplets: {total_triplets}")
    print(f"    R1/R2/R3 sets:  {num_legacy}")
    print(f"    R1/I2/R2 sets:  {num_current}")
    print(f"    Total symlinks: {len(symlink_registry)}")
    
    if len(staged_triplets) != total_triplets or len(symlink_registry) != 3 * total_triplets:
        print("    ERROR: Staged biological read sets do not match the selected inputs!")
        sys.exit(1)
    
    # -------------------------------------------------------------------------
    # Step 5: Write manifest, run assignments, and RG metadata
    # -------------------------------------------------------------------------
    manifest_path = os.path.join(project_dir, 'symlink_manifest.tsv')
    with open(manifest_path, 'w') as f:
        f.write("original_path\tsymlink_name\tlibrary\trun_tag\tsource_folder\n")
        for orig, sym, lib, tag, folder in manifest:
            f.write(f"{orig}\t{sym}\t{lib}\t{tag}\t{folder}\n")
    print(f"    Manifest:        {manifest_path}")
    
    run_summary_path = os.path.join(project_dir, 'run_assignments.tsv')
    with open(run_summary_path, 'w') as f:
        f.write("library\trun_tag\tfolder_name\tfolder_path\n")
        for lib_name in sorted(lib_run_tags.keys()):
            run_map = lib_run_tags[lib_name]
            for folder_path, run_tag in run_map.items():
                f.write(f"{lib_name}\t{run_tag}\t{os.path.basename(folder_path)}\t{folder_path}\n")
    print(f"    Run assignments: {run_summary_path}")
    
    rg_metadata_path = os.path.join(project_dir, 'rg_metadata.tsv')
    with open(rg_metadata_path, 'w') as f:
        f.write("fnbase\tlibrary\tbp_id\tsample_idx\tlane\tflowcell\tlane_num\tpu\trg_id\trg_string\n")
        for entry in rg_metadata:
            f.write('\t'.join(str(x) for x in entry) + '\n')
    print(f"    RG metadata:     {rg_metadata_path}")
    
    return total_triplets


# ============================================================================
# LIBS FILE GENERATION
# ============================================================================

def generate_libs_file(libraries, output_base):
    """Generate libs.txt file with library names."""
    libs_file = os.path.join(output_base, 'libs.txt')
    with open(libs_file, 'w') as f:
        for lib in sorted(libraries):
            f.write(f"{lib}\n")
    return libs_file


# ============================================================================
# SBATCH GENERATION
# ============================================================================

def load_recovery_plan(plan_path, project_dir, workflow_file):
    """Bind an opt-in recovery to its existing project, software and session."""
    plan_path = Path(plan_path).expanduser()
    if not plan_path.is_absolute():
        raise ValueError('--recovery-plan must be an absolute path')
    plan = json.loads(plan_path.read_text())
    if plan.get('schema') != 1 or plan.get('nextflow_version') != '25.04.7':
        raise ValueError('Recovery requires plan schema 1 and Nextflow 25.04.7')
    for key in ('project_dir', 'config_path', 'runner_path'):
        if not isinstance(plan.get(key), str) or not Path(plan[key]).is_absolute():
            raise ValueError(f'Recovery plan requires an absolute {key}')
    if Path(plan['project_dir']).resolve() != Path(project_dir).resolve():
        raise ValueError('Recovery plan belongs to a different mapping project')
    if str(uuid.UUID(plan['session_id'])) != plan['session_id']:
        raise ValueError('Recovery plan session_id must be a canonical UUID')
    for key in ('config_path', 'runner_path'):
        if not Path(plan[key]).is_file():
            raise ValueError(f'Recovery plan file is missing: {plan[key]}')
    workflow = Path(workflow_file).resolve()
    for key, path in (
        ('workflow_sha256', workflow),
        ('main_workflow_sha256', workflow.parent.parent / 'align_pipelines.nf'),
    ):
        if hashlib.sha256(path.read_bytes()).hexdigest() != plan.get(key):
            raise ValueError(f'Recovery workflow has changed: {path}')
    return plan


def generate_mapping_script(output_base, input_dirs, libs_file, atac_ref,
                           rna_whitelist, atac_whitelist, memgb, threads,
                           num_chunks, workflow_file, filter_lib_nums=None,
                           lib_prefix=DEFAULT_ATAC_LIB_PREFIX,
                           controller_hours=576, worker_hours=168,
                           partition='compute', markdup_memgb=250,
                           markdup_max_memgb=1000, recovery_plan=None):
    """Generate SLURM script for ATAC mapping via Nextflow."""
    partition = safe_partition(partition)
    
    project_dir = os.path.join(output_base, 'mapping_project')
    recovery_setup = ''
    resume_options = '-resume'
    if recovery_plan is not None:
        plan = load_recovery_plan(recovery_plan, project_dir, workflow_file)
        recovery_setup = (
            '\nexport NXF_VER=25.04.7\n'
            f"python3 {shlex.quote(plan['runner_path'])} check-ready "
            f"--plan {shlex.quote(str(Path(recovery_plan).resolve()))}\n"
            'if [[ "$(sha256sum "${ALIGN_PIPELINES_HOME}/align_pipelines.nf" '
            "| awk '{print $1}')\" != "
            f"{shlex.quote(plan['main_workflow_sha256'])} ]]; then\n"
            '    echo "ERROR: installed main workflow differs from the recovery plan" >&2\n'
            '    exit 1\n'
            'fi'
        )
        resume_options = (
            f"-resume {shlex.quote(plan['session_id'])} "
            f"-c {shlex.quote(plan['config_path'])}"
        )
    os.makedirs(project_dir, exist_ok=True)
    
    script_name = os.path.join(output_base, 'run_atac_mapping.sbatch')
    consolidated_dir = os.path.join(output_base, 'mapping_input')
    output_dir = os.path.join(output_base, 'mapping_output')
    script_path = os.path.abspath(__file__)
    workflow_file = os.path.abspath(workflow_file)
    with open(workflow_file, 'rb') as workflow_handle:
        workflow_sha256 = hashlib.sha256(workflow_handle.read()).hexdigest()
    input_dirs_str = ' '.join([f'"{d}"' for d in input_dirs])
    
    # Build the consolidate command
    consolidate_cmd = f'python3 {script_path} --consolidate \\\n'
    consolidate_cmd += f'    --input-dirs {input_dirs_str} \\\n'
    consolidate_cmd += f'    --output-base {output_base} \\\n'
    consolidate_cmd += f'    --lib-prefix {lib_prefix}'
    if filter_lib_nums:
        lib_nums_str = ' '.join(str(n) for n in filter_lib_nums)
        consolidate_cmd += f' \\\n    --libraries {lib_nums_str}'
    
    script_content = f'''#!/bin/bash
#SBATCH --job-name=atac_mapping
#SBATCH --output={project_dir}/mapping_%j.out
#SBATCH --error={project_dir}/mapping_%j.err
#SBATCH --partition=compute
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time={controller_hours}:00:00
#SBATCH --exclude=squirtle
#SBATCH --chdir={project_dir}

# ==============================================================================
# MULTIOME ATAC-SEQ MAPPING PIPELINE - V3
# ==============================================================================

set -euo pipefail

echo "========================================================================"
echo "MULTIOME ATAC-SEQ MAPPING PIPELINE - V3"
echo "========================================================================"
echo "Started at: $(date)"
echo "Running on: $(hostname)"
echo ""

mkdir -p {project_dir}/logs
mkdir -p {consolidated_dir}
mkdir -p {output_dir}

module purge
module load miniforge/3 nextflow/latest align_pipelines/bjp{recovery_setup}

echo "ALIGN_PIPELINES_HOME: ${{ALIGN_PIPELINES_HOME:-NOT SET}}"

# The RG-aware ATAC workflow is owned by the align_pipelines/bjp module.
WORKFLOW_SHA256={workflow_sha256!r}
if [[ -z "${{ALIGN_PIPELINES_HOME:-}}" || ! -f "${{ALIGN_PIPELINES_HOME}}/align_pipelines.nf" ]]; then
    echo "ERROR: align_pipelines/bjp did not provide ALIGN_PIPELINES_HOME"
    exit 1
fi
MODULE_WORKFLOW="${{ALIGN_PIPELINES_HOME}}/workflows/align_atac.nf"
if [[ ! -f "${{MODULE_WORKFLOW}}" ]]; then
    echo "ERROR: align_pipelines/bjp ATAC workflow is missing: ${{MODULE_WORKFLOW}}"
    exit 1
fi
if [[ "$(sha256sum "${{MODULE_WORKFLOW}}" | awk '{{print $1}}')" != "${{WORKFLOW_SHA256}}" ]]; then
    echo "ERROR: installed align_pipelines/bjp align_atac.nf differs from the requested workflow; deploy the requested workflow before mapping" >&2
    exit 1
fi
if ! command -v atac_fq_preprocess &> /dev/null; then
    echo "ERROR: atac_fq_preprocess not found in PATH"
    exit 1
fi

cd {project_dir}

# ==============================================================================
# STEP 1: CONSOLIDATE INPUT FILES (collision-safe, run-tagged)
# ==============================================================================
echo ""
echo "Step 1: Consolidating input files with run tags..."
echo ""

{consolidate_cmd}

CONSOLIDATE_EXIT=$?
if [ $CONSOLIDATE_EXIT -ne 0 ]; then
    echo "ERROR: Consolidation failed with exit code $CONSOLIDATE_EXIT"
    exit $CONSOLIDATE_EXIT
fi

# Consolidation validated complete biological read sets in both naming layouts.

echo ""

# ==============================================================================
# STEP 2: CREATE NEXTFLOW CONFIGURATION
# ==============================================================================
echo "Step 2: Creating Nextflow configuration..."

cat > params_atac.yml << EOF
libs: '{libs_file}'
output_directory: '{output_dir}'
memgb: '{memgb}'
threads: {threads}
num_chunks: {num_chunks}
atac_dir: '{consolidated_dir}'
atac_ref: '{atac_ref}'
rna_whitelist: '{rna_whitelist}'
atac_whitelist: '{atac_whitelist}'
rg_metadata: '{project_dir}/rg_metadata.tsv'
multiome: true
EOF

echo "params_atac.yml:"
cat params_atac.yml
echo ""

cat > nextflow.config << 'NFCONFIG'
process {{
    executor = 'slurm'
    queue = '{partition}'
    clusterOptions = '--exclude=squirtle'
    beforeScript = 'module purge && module load miniforge/3 nextflow/latest align_pipelines/bjp && module load htslib/1.20 samtools/1.20 minimap2/2.28 && command -v minimap2 >/dev/null && command -v samtools >/dev/null && command -v bgzip >/dev/null && command -v tabix >/dev/null && sinto --help >/dev/null'
    
    cpus = 1
    memory = '32 GB'
    time = '{worker_hours} h'
    errorStrategy = 'finish'
    
    // Kill/termination exit codes do not uniquely identify the cause.
    // Bound time increases for all retried terminations; 137 also permits more memory.
    withName: 'preproc_atac_files(_multiome)?' {{
        cpus = 1
        memory = {{ 32.GB * (task.exitStatus == 137 ? Math.min(task.attempt, 2) : 1) }}
        time = {{ {worker_hours}.hour * (task.exitStatus in [137, 140, 143] ? Math.min(task.attempt, 2) : 1) }}
        errorStrategy = {{ task.exitStatus in [137, 140, 143] ? 'retry' : 'finish' }}
        maxRetries = 2
    }}
    withName: 'split_reads_atac' {{
        cpus = 1
        memory = {{ 32.GB * (task.exitStatus == 137 ? Math.min(task.attempt, 2) : 1) }}
        time = {{ {worker_hours}.hour * (task.exitStatus in [137, 140, 143] ? Math.min(task.attempt, 2) : 1) }}
        errorStrategy = {{ task.exitStatus in [137, 140, 143] ? 'retry' : 'finish' }}
        maxRetries = 2
    }}
    withName: 'align_atac_files' {{
        cpus = {threads + 4}
        memory = {{ {memgb}.GB * (task.exitStatus == 137 ? Math.min(task.attempt, 2) : 1) }}
        time = {{ {worker_hours}.hour * (task.exitStatus in [137, 140, 143] ? Math.min(task.attempt, 2) : 1) }}
        errorStrategy = {{ task.exitStatus in [137, 140, 143] ? 'retry' : 'finish' }}
        maxRetries = 2
    }}
    withName: 'cat_atac_bams' {{
        cpus = {threads}
        memory = {{ {memgb}.GB * (task.exitStatus == 137 ? Math.min(task.attempt, 2) : 1) }}
        time = {{ {worker_hours}.hour * (task.exitStatus in [137, 140, 143] ? Math.min(task.attempt, 2) : 1) }}
        errorStrategy = {{ task.exitStatus in [137, 140, 143] ? 'retry' : 'finish' }}
        maxRetries = 2
    }}
    withName: 'atac_mkdup' {{
        cpus = {threads}
        // Per-library estimate: twice the compressed BAM size, rounded up to 25 GiB.
        // File size is a proxy, not a bound on markdup's buffered-record memory.
        memory = {{
            def cap = {markdup_max_memgb}.GB
            if (task.attempt > 1) {{
                def previous = task.previousTrace.memory
                def requested = previous * (task.exitStatus == 137 ? 2 : 1)
                return Math.min(requested, cap.toBytes())
            }}
            def estimatedGb = 25L * Math.ceil(2.0 * bam.size() / (1024L * 1024 * 1024) / 25).longValue()
            return Math.min({markdup_max_memgb}L, Math.max({markdup_memgb}L, estimatedGb)).GB
        }}
        time = {{ {worker_hours}.hour * (task.exitStatus in [137, 140, 143] ? Math.min(task.attempt, 2) : 1) }}
        errorStrategy = {{
            if (task.exitStatus == 137)
                return task.previousTrace.memory < {markdup_max_memgb}.GB.toBytes() ? 'retry' : 'finish'
            return task.exitStatus in [140, 143] ? 'retry' : 'finish'
        }}
        // Escalate only failed tasks; do not repeat an OOM at the memory ceiling.
        maxRetries = 2
    }}
    withName: 'atac_namesort' {{
        cpus = {threads}
        memory = {{ 100.GB * (task.exitStatus == 137 ? Math.min(task.attempt, 2) : 1) }}
        time = {{ {worker_hours}.hour * (task.exitStatus in [137, 140, 143] ? Math.min(task.attempt, 2) : 1) }}
        errorStrategy = {{ task.exitStatus in [137, 140, 143] ? 'retry' : 'finish' }}
        maxRetries = 2
    }}
    withName: 'atac_fragments' {{
        cpus = {threads}
        memory = {{ 100.GB * (task.exitStatus == 137 ? Math.min(task.attempt, 2) : 1) }}
        time = {{ {worker_hours}.hour * (task.exitStatus in [137, 140, 143] ? Math.min(task.attempt, 2) : 1) }}
        errorStrategy = {{ task.exitStatus in [137, 140, 143] ? 'retry' : 'finish' }}
        maxRetries = 2
    }}
    withName: 'atac_publish' {{
        cpus = 1
        memory = '1 GB'
        time = {{ {worker_hours}.hour * (task.exitStatus in [137, 140, 143] ? Math.min(task.attempt, 2) : 1) }}
        errorStrategy = {{ task.exitStatus in [137, 140, 143] ? 'retry' : 'finish' }}
        maxRetries = 2
    }}
}}

workDir = "./work"
resume = true

executor {{
    name = 'slurm'
    queueSize = 30
    submitRateLimit = '10/1min'
    pollInterval = '30 sec'
    exitReadTimeout = '10 min'
}}
NFCONFIG

echo "nextflow.config created"
echo ""

# ==============================================================================
# STEP 3: RUN ATAC MAPPING PIPELINE
# ==============================================================================
echo "========================================================================"
echo "Step 3: Running ATAC alignment pipeline"
echo "========================================================================"
echo "Working directory: {project_dir}"
echo "Output directory: {output_dir}"
echo ""
echo "Processing libraries:"
cat {libs_file}
echo ""

# Nextflow refuses to overwrite existing reports by default. Preserve them
# before a resumed launch, leaving the task cache and work directory intact.
if [[ -e trace.txt || -e report.html || -e timeline.html ]]; then
    REPORT_ARCHIVE=$(mktemp -d reports_before_resume.XXXXXXXX)
    for REPORT_FILE in trace.txt report.html timeline.html; do
        if [[ -f "$REPORT_FILE" ]]; then
            mv -- "$REPORT_FILE" "$REPORT_ARCHIVE/"
        fi
    done
    echo "Previous Nextflow reports preserved in: $PWD/$REPORT_ARCHIVE"
fi

nextflow run "${{ALIGN_PIPELINES_HOME}}/align_pipelines.nf" \\
    -params-file params_atac.yml \\
    {resume_options} \\
    -with-report report.html \\
    -with-trace trace.txt \\
    -with-timeline timeline.html \\
    -ansi-log false

NF_EXIT=$?

if [ $NF_EXIT -eq 0 ]; then
    echo ""
    echo "========================================================================"
    echo "SUCCESS: Pipeline completed at $(date)"
    echo "========================================================================"
    echo "Results: {output_dir}"
else
    echo ""
    echo "========================================================================"
    echo "ERROR: Pipeline failed at $(date) with exit code $NF_EXIT"
    echo "========================================================================"
    echo "To resume: resubmit this staged wrapper; it uses ${{ALIGN_PIPELINES_HOME}}/align_pipelines.nf"
    exit $NF_EXIT
fi
'''
    
    with open(script_name, 'w') as f:
        f.write(script_content)
    
    os.chmod(script_name, 0o755)
    return script_name


# ============================================================================
# MAIN
# ============================================================================

def safe_partition(value):
    if not re.fullmatch(r'[A-Za-z0-9_.-]+(?:,[A-Za-z0-9_.-]+)*', value):
        raise argparse.ArgumentTypeError('partition must be a name or comma-separated names')
    return value


def main():
    parser = argparse.ArgumentParser(
        description='Integrated ATAC-seq mapping pipeline for 10X Multiome data - V3',
        formatter_class=argparse.RawDescriptionHelpFormatter)
    
    parser.add_argument('--input-dirs', '-i', required=True, nargs='+',
                       help='Input directories containing ATAC FASTQ triplets')
    parser.add_argument('--output-base', '-o', required=True,
                       help='Base output directory')
    parser.add_argument('--libraries', nargs='+', type=int, default=None,
                       help='Library numbers to process (e.g. --libraries 3 5 12 34)')
    parser.add_argument('--lib-prefix', default=DEFAULT_ATAC_LIB_PREFIX,
                       help='Prefix before the numeric ATAC library ID')
    parser.add_argument('--atac-ref',
                       default='/mnt/beegfs/genomes_annotations/ancestral_genomes/litterbox/human_chimp_bonobo/human_chimp_bonobo.mm2',
                       help='Path to minimap2 index')
    parser.add_argument('--rna-whitelist',
                       default='/mnt/beegfs/genomes_annotations/white_lists_adapters/cellranger_10x/RNA-737K-arc-v1.txt.gz',
                       help='Path to RNA barcode whitelist')
    parser.add_argument('--atac-whitelist',
                       default='/mnt/beegfs/genomes_annotations/white_lists_adapters/cellranger_10x/ATAC-737K-arc-v1.txt.gz',
                       help='Path to ATAC barcode whitelist')
    parser.add_argument('--filter-libs', '-f', default=None,
                       help='Path to file with library names to process')
    parser.add_argument('--workflow-file',
                       default=DEFAULT_ATAC_WORKFLOW,
                       help='ATAC workflow in this align_pipelines repository/package')
    parser.add_argument('--memgb', default='100',
                       help='Memory in GB for alignment jobs (default: 100)')
    parser.add_argument('--markdup-memgb', type=int, default=250,
                       help='Minimum duplicate-marking memory in GiB; each BAM starts at twice its size, rounded up to 25 GiB (default: 250)')
    parser.add_argument('--markdup-max-memgb', type=int, default=1000,
                       help='Maximum duplicate-marking memory in GiB, including up to two exit-137 retries (default: 1000)')
    parser.add_argument('--threads', type=int, default=8,
                       help='Mapper threads; alignment reserves four additional pipeline CPUs (default: 8)')
    parser.add_argument('--num-chunks', type=int, default=4,
                       help='Number of chunks for parallel alignment (default: 4)')
    parser.add_argument('--controller-hours', type=int, default=576,
                       help='Wall-time budget for the entire Nextflow controller (default: 576 hours)')
    parser.add_argument('--worker-hours', type=int, default=168,
                       help='Initial per-task wall time; termination retries may use twice this value (default: 168 hours)')
    parser.add_argument('--partition', type=safe_partition, default='compute',
                       help='Worker partition(s), comma-separated; controller stays on compute (default: compute)')
    parser.add_argument('--recovery-plan', type=Path, default=None,
                       help='Verified targeted-recovery plan; pins the existing Nextflow session and cache guards')
    parser.add_argument('--submit-jobs', action='store_true',
                       help='Automatically submit jobs to SLURM')
    parser.add_argument('--test-run', action='store_true',
                       help='Test mode: only process smallest library')
    parser.add_argument('--consolidate', action='store_true',
                       help='Run consolidation only (called by sbatch)')
    
    args = parser.parse_args()
    args.output_base = args.output_base.rstrip('/')
    if min(args.threads, args.num_chunks, args.controller_hours, args.worker_hours) < 1:
        parser.error('threads, chunks and wall-time hours must be positive')
    if not 1 <= args.markdup_memgb <= args.markdup_max_memgb:
        parser.error('markdup memory must satisfy 1 <= minimum <= maximum')
    if args.recovery_plan is not None:
        if args.consolidate or args.test_run:
            parser.error('--recovery-plan cannot be combined with --consolidate or --test-run')
        try:
            plan = load_recovery_plan(
                args.recovery_plan,
                Path(args.output_base) / 'mapping_project',
                args.workflow_file,
            )
            subprocess.run(
                [sys.executable, plan['runner_path'], 'check-ready',
                 '--plan', str(args.recovery_plan.resolve())], check=True,
            )
        except (OSError, ValueError, KeyError, TypeError, subprocess.CalledProcessError) as exc:
            parser.error(f'Recovery preflight failed: {exc}')
    
    # Build filter set from --libraries and/or --filter-libs
    filter_lib_names = None
    if args.libraries:
        filter_lib_names = library_nums_to_names(args.libraries, args.lib_prefix)
    if args.filter_libs:
        from_file = set()
        with open(args.filter_libs, 'r') as f:
            from_file = set(line.strip() for line in f if line.strip())
        if filter_lib_names:
            filter_lib_names = filter_lib_names | from_file
        else:
            filter_lib_names = from_file
    
    # Handle --consolidate mode (called from within sbatch)
    if args.consolidate:
        consolidated_dir = os.path.join(args.output_base, 'mapping_input')
        project_dir = os.path.join(args.output_base, 'mapping_project')
        print(f"Consolidating FASTQs from {len(args.input_dirs)} runs into {consolidated_dir}")
        if filter_lib_names:
            print(f"Filtering to libraries: {sorted(filter_lib_names)}")
        consolidate_inputs(
            args.input_dirs,
            consolidated_dir,
            project_dir,
            filter_lib_names,
            args.lib_prefix,
        )
        return 0
    
    # Validate inputs
    for input_dir in args.input_dirs:
        if not os.path.isdir(input_dir):
            print(f"ERROR: Input directory not found: {input_dir}")
            return 1
    
    if not os.path.isfile(args.atac_ref):
        print(f"ERROR: ATAC reference not found: {args.atac_ref}")
        return 1
    if not os.path.isfile(args.rna_whitelist):
        print(f"ERROR: RNA whitelist not found: {args.rna_whitelist}")
        return 1
    if not os.path.isfile(args.atac_whitelist):
        print(f"ERROR: ATAC whitelist not found: {args.atac_whitelist}")
        return 1
    if not os.path.isfile(args.workflow_file):
        print(f"ERROR: ATAC Nextflow workflow not found: {args.workflow_file}")
        return 1
    
    os.makedirs(args.output_base, exist_ok=True)
    
    print("\n" + "="*70)
    print("INTEGRATED ATAC-SEQ MAPPING PIPELINE - V3")
    print("="*70)
    print(f"\nInput directories: {len(args.input_dirs)}")
    for d in args.input_dirs:
        print(f"  - {d}")
    print(f"\nOutput base: {args.output_base}")
    if args.libraries:
        print(f"Libraries: {args.libraries}")
    
    # Identify libraries
    print("\n" + "="*70)
    print("STEP 1: IDENTIFYING LIBRARIES")
    print("="*70)
    
    print("\nScanning input directories for ATAC triplets...")
    all_libraries = set()
    library_sizes = defaultdict(int)
    library_triplets = defaultdict(list)
    total_triplets = 0
    
    for input_dir in args.input_dirs:
        triplets = find_fastq_triplets(input_dir)
        run_id = os.path.basename(input_dir)
        
        if not triplets:
            print(f"\n  WARNING: No ATAC triplets found in {run_id}")
            continue
        
        print(f"\n  {run_id}: {len(triplets)} triplets found")
        
        for r1, r2, r3 in triplets:
            lib_name = extract_library_name(r1, args.lib_prefix)
            if filter_lib_names is None or lib_name in filter_lib_names:
                all_libraries.add(lib_name)
                total_triplets += 1
                triplet_size = get_file_size(r1) + get_file_size(r2) + get_file_size(r3)
                library_sizes[lib_name] += triplet_size
                library_triplets[lib_name].append((r1, r2, r3))
    
    libraries = sorted(list(all_libraries))
    
    if len(libraries) == 0:
        print("\n  ERROR: No libraries found to process!")
        return 1
    
    print(f"\n  Found {len(libraries)} unique libraries ({total_triplets} total triplets)")
    
    # Test-run mode
    if args.test_run:
        print("\n" + "-"*70)
        print("TEST-RUN MODE: Selecting smallest library")
        smallest_lib = min(library_sizes.keys(), key=lambda x: library_sizes[x])
        smallest_size = library_sizes[smallest_lib]
        size_str = f"{smallest_size/1e9:.2f} GB" if smallest_size > 1e9 else f"{smallest_size/1e6:.2f} MB"
        print(f"  Smallest library: {smallest_lib} ({size_str})")
        libraries = [smallest_lib]
        print("-"*70)
    
    # Generate libs file
    print("\n" + "="*70)
    print("STEP 2: GENERATING CONFIGURATION")
    print("="*70)
    
    libs_file = generate_libs_file(libraries, args.output_base)
    print(f"\n  Created: {libs_file}")
    
    print(f"\nLibraries to be mapped:")
    for lib in sorted(libraries):
        print(f"  - {lib}")
    
    consolidated_dir = os.path.join(args.output_base, 'mapping_input')
    os.makedirs(consolidated_dir, exist_ok=True)
    
    # Generate mapping script
    print("\n" + "="*70)
    print("STEP 3: GENERATING MAPPING SCRIPT")
    print("="*70)
    
    mapping_script = generate_mapping_script(
        args.output_base, args.input_dirs, libs_file,
        args.atac_ref, args.rna_whitelist, args.atac_whitelist,
        args.memgb, args.threads, args.num_chunks, args.workflow_file,
        filter_lib_nums=args.libraries, lib_prefix=args.lib_prefix,
        controller_hours=args.controller_hours, worker_hours=args.worker_hours,
        partition=args.partition, markdup_memgb=args.markdup_memgb,
        markdup_max_memgb=args.markdup_max_memgb, recovery_plan=args.recovery_plan
    )
    print(f"\n  Generated: {mapping_script}")
    
    if args.submit_jobs:
        result = subprocess.run(['sbatch', mapping_script],
                              capture_output=True, text=True)
        if result.returncode == 0:
            job_id = result.stdout.strip().split()[-1]
            print(f"  Submitted: Job ID {job_id}")
        else:
            print(f"  Failed to submit: {result.stderr}")
    else:
        print(f"  To submit: sbatch {mapping_script}")
    
    print("\n" + "="*70)
    print("PIPELINE SETUP COMPLETE")
    print("="*70)
    print(f"\nOutput directories:")
    print(f"  - Consolidated input: {args.output_base}/mapping_input/")
    print(f"  - Nextflow work: {args.output_base}/mapping_project/")
    print(f"  - Final results: {args.output_base}/mapping_output/")
    
    if args.submit_jobs:
        print(f"\nMonitor with: squeue -u $USER")
    
    print("\n" + "="*70 + "\n")
    return 0


if __name__ == '__main__':
    sys.exit(main())
