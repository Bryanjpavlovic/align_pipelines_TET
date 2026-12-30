#!/usr/bin/env python3
"""Replay existing 10X 3' alignments through a STAR 2.7.11b soloFromBAM fork.

Uses saved corrected CB and raw UR, then STAR's unchanged Gene UMI processing
and Velocyto counting. The original STAR annotation index is required. This is
not the former Python velocyto adapter. Existing cell calls are preserved.
"""
from __future__ import annotations

import argparse
import collections
import gzip
import hashlib
import json
import logging
import os
from pathlib import Path
import shutil
import subprocess
import tempfile

RELEASE = "2026-11-05-star-native-bam-v3-layout"
LAYERS = ("spliced", "unspliced", "ambiguous")
INDEX_FILES = ("geneInfo.tab", "transcriptInfo.tab", "exonInfo.tab",
               "chrName.txt", "chrStart.txt", "chrLength.txt")

def open_text(path):
    return gzip.open(path, "rt") if str(path).endswith(".gz") else open(path)

def barcodes(path):
    with open_text(path) as handle:
        values = [line.strip().split("\t")[0] for line in handle if line.strip()]
    canonical = [s[:-2] if len(s) == 18 and s.endswith("-1") else s for s in values]
    if not values or len(set(canonical)) != len(canonical):
        raise ValueError(f"Empty/duplicate barcode roster: {path}")
    if any(len(s) != 16 or set(s) - set("ACGT") for s in canonical):
        raise ValueError("This 3' entry point requires 16-base A/C/G/T cell barcodes")
    return values, canonical

def identity(path):
    p = Path(path).resolve(); s = p.stat()
    return {"path": str(p), "size": s.st_size, "mtime_ns": s.st_mtime_ns}

def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()

def write_json(path, value):
    temp = Path(str(path) + ".partial")
    temp.write_text(json.dumps(value, indent=2) + "\n")
    temp.replace(path)

def audit_bam(path, called, limit=50000):
    import pysam
    counts = collections.Counter()
    with pysam.AlignmentFile(path, "rb") as bam:
        for i, read in enumerate(bam):
            if i >= limit: break
            counts["sampled_records"] += 1
            if read.is_paired:
                raise ValueError("Native BAM entry point currently supports single genomic reads (3' cDNA), not paired-end BAMs")
            if read.is_supplementary:
                raise ValueError("Supplementary/chimeric alignments require separate conversion validation")
            if not read.is_unmapped:
                counts["mapped_records"] += 1
                if not read.has_tag("NH"):
                    raise ValueError("Mapped BAM record lacks NH; cannot reconstruct complete native read groups")
                if not read.has_tag("UR"):
                    raise ValueError("BAM lacks raw UR; GeneFull-corrected UB cannot substitute for native Gene UMI processing")
                counts["raw_UR_present"] += 1
            cb = read.get_tag("CB") if read.has_tag("CB") else ""
            cb = cb[:-2] if len(cb) == 18 and cb.endswith("-1") else cb
            counts["saved_CB_present" if cb and cb != "-" else "saved_CB_absent_or_unassigned"] += 1
            if cb in called: counts["selected_cell_records"] += 1
    return dict(counts)

def write_matrix_directory(destination, layers, gene_ids, gene_names, roster):
    import numpy as np
    from scipy.io import mmwrite
    from threadpoolctl import threadpool_limits
    destination.mkdir(parents=True)
    with gzip.open(destination / "features.tsv.gz", "wt", compresslevel=1) as out:
        for gene, name in zip(gene_ids, gene_names): out.write(f"{gene}\t{name or gene}\tGene Expression\n")
    with gzip.open(destination / "barcodes.tsv.gz", "wt", compresslevel=1) as out:
        out.write("\n".join(roster) + "\n")
    for name, matrix in layers.items():
        matrix = matrix.T.tocoo().astype(np.int64)
        with gzip.open(destination / f"{name}.mtx.gz", "wb", compresslevel=1) as out:
            if matrix.nnz:
                with threadpool_limits(limits=1): mmwrite(out, matrix, field="integer", symmetry="general")
            else:
                out.write(("%%MatrixMarket matrix coordinate integer general\n%\n"
                           f"{matrix.shape[0]} {matrix.shape[1]} 0\n").encode())

def run(args):
    samtools = shutil.which("samtools")
    star = shutil.which(str(args.star))
    if not samtools or not star:
        raise ValueError("samtools and the STAR soloFromBAM fork must be available; use --star for its absolute path")
    capability = subprocess.run([star, "--help"], text=True, stdout=subprocess.PIPE,
                                stderr=subprocess.STDOUT, check=True)
    if "soloFromBAM" not in capability.stdout:
        raise ValueError("Selected STAR lacks soloFromBAM; choose the fork before collating the BAM")
    original, called = barcodes(args.barcodes)
    raw_original, selected = barcodes(args.raw_barcodes) if args.raw_barcodes else (original, called)
    if not set(called).issubset(selected): raise ValueError("Raw roster must contain all called cells")
    inputs = {"bam": identity(args.bam), "called_roster_sha256": digest(args.barcodes),
              "raw_roster_sha256": digest(args.raw_barcodes) if args.raw_barcodes else None,
              "index": {name: identity(args.genome_dir / name) for name in INDEX_FILES},
              "strand": args.strand, "method": "STAR_2.7.11b_native_CB_replay_raw_UR"}
    signature = hashlib.sha256(json.dumps(inputs, sort_keys=True).encode()).hexdigest()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    summary_file = args.output_dir / "counts_summary.json"
    matrix_root = args.matrix_output_dir or args.output_dir
    names = ["splicing_filtered"] + (["splicing_raw"] if args.raw_barcodes else [])
    required = [args.output_dir / "splicing.h5ad", summary_file]
    required += [matrix_root / directory / f for directory in names for f in
                 ("features.tsv.gz", "barcodes.tsv.gz", "spliced.mtx.gz", "unspliced.mtx.gz", "ambiguous.mtx.gz")]
    if all(p.is_file() and p.stat().st_size for p in required):
        old = json.loads(summary_file.read_text())
        if old.get("input_signature") != signature: raise ValueError("Existing outputs have different scientific inputs; choose a new output directory")
        print("SKIP: native splicing products already complete", flush=True); return
    if any(p.exists() for p in [args.output_dir / "splicing.h5ad", *[matrix_root / n for n in names]]):
        raise ValueError("Partial/different published outputs exist; choose a new output directory")
    audit = audit_bam(args.bam, set(called))
    write_json(args.output_dir / "input_audit.json", audit)
    if args.audit_only:
        print(json.dumps(audit, indent=2), flush=True); return
    import numpy as np
    import pandas as pd
    import anndata as ad
    from scipy.io import mmread
    from threadpoolctl import threadpool_limits
    work = (args.work_dir or args.output_dir.parent / "splicing_work") / signature[:20]
    work.mkdir(parents=True, exist_ok=True)
    collated = work / "collated.bam"
    collate_marker = work / "collation_complete.json"
    if not (collated.is_file() and collate_marker.is_file()):
        print("PHASE: group alignments by read name; preserving secondary alignments", flush=True)
        partial = work / "collated.partial.bam"
        subprocess.run([samtools, "collate", "-@", str(max(0, args.threads-1)), "-l", "1",
                        "-o", str(partial), "-T", str(work / "collate"), str(args.bam)], check=True)
        partial.replace(collated)
        write_json(collate_marker, {"input_signature": signature})
    else: print("REUSE: completed read-name collation", flush=True)
    native = work / "native"
    complete = work / "native_complete.json"
    if not complete.is_file():
        if native.exists(): shutil.rmtree(native)  # owned, unpublished failed attempt only
        native.mkdir()
        whitelist = work / "selected_barcodes.txt"; whitelist.write_text("\n".join(selected) + "\n")
        command = [star, "--runMode", "soloFromBAM", "--inputBAMfile", str(collated),
                   "--genomeDir", str(args.genome_dir), "--runThreadN", str(args.threads),
                   "--outFileNamePrefix", str(native) + "/", "--outSAMtype", "None",
                   "--soloType", "CB_UMI_Simple", "--soloCBstart", "1", "--soloCBlen", "16",
                   "--soloUMIstart", "17", "--soloUMIlen", "12", "--soloCBwhitelist", str(whitelist),
                   "--soloInputSAMattrBarcodeSeq", "CB", "UR", "--soloCBmatchWLtype", "Exact",
                   "--soloUMIdedup", "1MM_CR", "--soloUMIfiltering", "MultiGeneUMI_CR",
                   "--soloFeatures", "Gene", "Velocyto", "--soloMultiMappers", "EM",
                   "--soloCellFilter", "None", "--soloStrand", "Forward" if args.strand == "forward" else "Reverse"]
        write_json(work / "native_command.json", command)
        print(f"PHASE: native STARsolo counting; detailed log: {native / 'Log.out'}", flush=True)
        subprocess.run(command, check=True)
        if "aligner invoked=false" not in (native / "Log.out").read_text():
            raise ValueError("Native no-alignment completion record missing")
        write_json(complete, {"input_signature": signature})
    else: print("REUSE: completed native STARsolo counts", flush=True)
    counts = native / "Solo.out" / "Velocyto" / "raw"
    native_roster = (counts / "barcodes.tsv").read_text().splitlines()
    native_index = {value: i for i, value in enumerate(native_roster)}
    positions = [native_index[value] for value in selected]
    rows = [line.split("\t") for line in (counts / "features.tsv").read_text().splitlines()]
    gene_ids = [r[0] for r in rows]; gene_names = [r[1] if len(r)>1 else r[0] for r in rows]
    with threadpool_limits(limits=args.threads):
        all_layers = {name: mmread(counts / f"{name}.mtx").T.tocsr()[positions] for name in LAYERS}
    selected_index = {value: i for i, value in enumerate(selected)}
    called_rows = [selected_index[value] for value in called]
    layers = {name: matrix[called_rows].tocsr().astype(np.uint32) for name, matrix in all_layers.items()}
    totals = {name: int(matrix.sum(dtype=np.uint64)) for name, matrix in layers.items()}
    if not sum(totals.values()): raise ValueError("No selected-cell native splicing molecules; inspect input_audit.json and native Log.out")
    summary = {"release": RELEASE, "backend": "native STAR 2.7.11b Gene + Velocyto",
               "input_signature": signature, "inputs": inputs, "sample_id": args.sample_id,
               "barcode_policy": "replay saved corrected CB; no barcode recorrection or new cell calling",
               "UMI_policy": "raw UR through native Gene 1MM_CR + MultiGeneUMI_CR; existing UB unused",
               "splicing_policy": "unmodified STAR 2.7.11b transcript classification and countVelocyto",
               "remapped": False, "cells": len(called), "genes": len(gene_ids), "molecules": totals,
               "called_barcodes": str(args.barcodes), "raw_barcodes": str(args.raw_barcodes) if args.raw_barcodes else None,
               "cell_calling": "existing supplied roster", "input_audit": audit, "star_binary": identity(star),
               "strand": args.strand, "X_definition": "spliced; original expression matrix is separate"}
    obs = pd.DataFrame({"barcode": original, "library": args.sample_id}, index=[f"{args.sample_id}:{b}" for b in original])
    obs.index.name = "cell_id"
    var = pd.DataFrame({"gene_name": gene_names}, index=gene_ids); var.index.name = "gene_id"
    data = ad.AnnData(X=layers["spliced"].copy(), obs=obs, var=var, layers=layers)
    # AnnData 0.9 does not encode nested None values reliably; retain the full
    # provenance as JSON and put stable scalars in the H5AD metadata.
    data.uns["splicing"] = {k: summary[k] for k in ("release", "backend", "input_signature", "remapped", "barcode_policy", "UMI_policy", "splicing_policy", "X_definition")}
    matrix_root.mkdir(parents=True, exist_ok=True)
    stage = Path(tempfile.mkdtemp(prefix="export_", dir=work))
    write_matrix_directory(stage / "splicing_filtered", layers, gene_ids, gene_names, original)
    if args.raw_barcodes: write_matrix_directory(stage / "splicing_raw", all_layers, gene_ids, gene_names, raw_original)
    data.write_h5ad(stage / "splicing.h5ad", compression="gzip")
    for name in names: (stage / name).replace(matrix_root / name)
    (stage / "splicing.h5ad").replace(args.output_dir / "splicing.h5ad")
    shutil.copy(native / "Log.out", args.output_dir / "STAR_native_Log.out")
    shutil.copy(work / "native_command.json", args.output_dir / "STAR_native_command.json")
    write_json(summary_file, summary)
    if not args.keep_work:
        shutil.rmtree(work)
        try:
            work.parent.rmdir()  # only remove an empty work directory
        except OSError:
            pass
    print(f"COMPLETE: {args.output_dir / 'splicing.h5ad'}", flush=True)

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("bam", "barcodes", "output-dir", "genome-dir"):
        parser.add_argument("--" + name, type=Path, required=True)
    parser.add_argument("--sample-id", required=True)
    parser.add_argument("--raw-barcodes", type=Path)
    parser.add_argument("--matrix-output-dir", type=Path)
    parser.add_argument("--work-dir", type=Path)
    parser.add_argument("--star", default="STAR", help="Path to the STAR 2.7.11b soloFromBAM fork")
    parser.add_argument("--strand", choices=("forward", "reverse"), default="forward")
    parser.add_argument("--threads", type=int, default=8)
    parser.add_argument("--audit-only", action="store_true")
    parser.add_argument("--keep-work", action="store_true")
    parser.add_argument("--version", action="version", version=RELEASE)
    args = parser.parse_args()
    if args.threads < 2: parser.error("--threads must be at least 2")
    for name in ("bam", "barcodes", "output_dir", "genome_dir", "raw_barcodes", "matrix_output_dir", "work_dir"):
        value = getattr(args, name)
        if value is not None: setattr(args, name, value.expanduser().resolve())
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
    try: run(args)
    except (ValueError, OSError, ImportError, subprocess.CalledProcessError) as exc:
        logging.error("%s", exc); return 1
    return 0

if __name__ == "__main__": raise SystemExit(main())
