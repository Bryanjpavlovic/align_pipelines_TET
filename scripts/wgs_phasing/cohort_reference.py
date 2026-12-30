#!/usr/bin/env python3
"""Prepare male human/chimp analysis references without changing nuclear coordinates.

The chimp PAR intervals are transferred from the published v1 annotations using
unique exact 10-kb boundary contexts.  Whole v2 PARs plus 5-kb flanks are checked
against pinned, versioned NCBI sequences before any Y masking is accepted.
Only paths under --output-dir are written; no source FASTA/index is modified.
"""
from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import time
import urllib.request


def log(message):
    print(message, file=sys.stderr, flush=True)


def digest(data):
    return hashlib.sha256(data).hexdigest()


def file_digest(path, algorithm="sha256"):
    h = hashlib.new(algorithm)
    with Path(path).open("rb") as f:
        while chunk := f.read(1024 * 1024):
            h.update(chunk)
    return h.hexdigest()


def download(url, path, checksum=None, algorithm="sha256"):
    """Atomic task-owned download; an interrupted .partial file is replaceable."""
    path = Path(path)
    if path.is_file():
        if checksum and file_digest(path, algorithm) != checksum:
            raise ValueError(f"Cached reference checksum mismatch: {path}")
        log(f"Reuse reference asset: {path.name}")
        return path
    path.parent.mkdir(parents=True, exist_ok=True)
    partial = path.with_name(path.name + ".partial")
    for attempt in range(3):
        try:
            log(f"Download reference asset: {url}")
            count = 0
            last_report = 0
            with urllib.request.urlopen(url, timeout=90) as source, partial.open("wb") as out:
                while data := source.read(1024 * 1024):
                    out.write(data)
                    count += len(data)
                    if count - last_report >= 256 * 1024 * 1024:
                        log(f"  {path.name}: {count / 1024**3:.2f} GiB received")
                        last_report = count
            if checksum and file_digest(partial, algorithm) != checksum:
                raise ValueError(f"Downloaded reference checksum mismatch: {url}")
            os.replace(partial, path)
            return path
        except (OSError, TimeoutError) as exc:
            if attempt == 2:
                raise
            log(f"Download retry {attempt + 1}/2: {exc}")
            time.sleep(2)
    raise AssertionError("Unreachable download state")


def fasta_records(path):
    """Yield upper-case (identifier, sequence) pairs, one chromosome in memory."""
    with Path(path).open("rb") as raw:
        compressed = raw.read(2) == b"\x1f\x8b"
    opener = gzip.open if compressed else open
    with opener(path, "rb") as source:
        name = None
        parts = []
        for line in source:
            if line.startswith(b">"):
                if name is not None:
                    yield name, b"".join(parts).upper()
                name = line[1:].split()[0].decode("ascii")
                parts = []
            else:
                value = line.strip()
                if value:
                    if name is None:
                        raise ValueError(f"Sequence before FASTA header: {path}")
                    parts.append(value)
        if name is not None:
            yield name, b"".join(parts).upper()


def one_sequence(path, expected_length, expected_sha256):
    records = list(fasta_records(path))
    if len(records) != 1:
        raise ValueError(f"Expected one reference sequence: {path}")
    name, sequence = records[0]
    if len(sequence) != expected_length or digest(sequence) != expected_sha256:
        raise ValueError(f"Versioned sequence identity mismatch: {path}")
    if not set(sequence) <= set(b"ACGTN"):
        raise ValueError(f"Unexpected nucleotide alphabet: {path}")
    return name, sequence


def write_record(out, name, sequence):
    out.write(b">" + name.encode("ascii") + b"\n")
    for start in range(0, len(sequence), 800000):
        block = sequence[start:start + 800000]
        out.write(b"\n".join(block[i:i + 80] for i in range(0, len(block), 80)) + b"\n")


def reverse_complement(sequence):
    return sequence.translate(bytes.maketrans(b"ACGTN", b"TGCAN"))[::-1]


def require_unique_boundary(target, guard, flank, expected_boundary, strand):
    needle = guard if strand == "+" else reverse_complement(guard)
    position = target.find(needle)
    if position < 0 or target.find(needle, position + 1) >= 0:
        raise ValueError("Published PAR boundary context is absent or duplicated in graph chromosome")
    opposite = reverse_complement(needle)
    if opposite != needle and target.find(opposite) >= 0:
        raise ValueError("PAR boundary context also occurs in the opposite orientation")
    boundary = position + flank
    if boundary != expected_boundary:
        raise ValueError(f"PAR boundary changed: expected {expected_boundary}, observed {boundary}")
    return boundary


def qualify_chimp_par(sequence, spec, downloads):
    """Prove each boundary separately; never assume a chromosome-wide offset."""
    chrom = spec["target_contig"]
    flank = spec["guard_flank"]
    source_file = download(spec["source_context_url"], downloads / f"{chrom}.v1_PAR_context.fa")
    target_file = download(spec["target_context_url"], downloads / f"{chrom}.v2_PAR_context.fa")
    _, original = one_sequence(source_file, spec["source_context_length"],
                               spec["source_context_sequence_sha256"])
    target_name, official = one_sequence(target_file, spec["target_context_length"],
                                        spec["target_context_sequence_sha256"])
    if target_name.split(":")[0] != chrom:
        raise ValueError(f"Unexpected accession for {chrom}: {target_name}")
    start, end = spec["target_par"]
    if sequence[start - flank:end + flank] != official:
        raise ValueError(f"Entire published v2 PAR and flanks differ from graph: {chrom}")
    source_start, source_end = spec["source_par"]
    if len(original) != source_end - source_start + 2 * flank:
        raise ValueError(f"Invalid source PAR context coordinates: {chrom}")
    boundaries = [start, end] if spec["strand"] == "+" else [end, start]
    for guard, expected in zip((original[:2 * flank], original[-2 * flank:]), boundaries):
        require_unique_boundary(sequence, guard, flank, expected, spec["strand"])
    return {
        "target_contig": chrom, "target_par": [start, end],
        "source_accession": spec["source_accession"], "source_par": spec["source_par"],
        "orientation": spec["strand"], "unique_exact_boundary_guard_bp": 2 * flank,
        "whole_v2_par_plus_flanks_sequence_sha256": digest(official),
        "whole_v2_par_plus_flanks_exact_graph_match": True,
        "source_context_url": spec["source_context_url"],
        "target_context_url": spec["target_context_url"],
        "development_alignment": spec["development_alignment"],
    }


def check_intervals(intervals, lengths):
    for chrom, spans in intervals.items():
        previous = 0
        for start, end in spans:
            if not 0 <= start < end <= lengths[chrom] or start < previous:
                raise ValueError(f"Invalid or overlapping PAR intervals: {chrom}:{start}-{end}")
            previous = end


def mask_sequence(sequence, intervals):
    result = bytearray(sequence)
    for start, end in intervals:
        result[start:end] = b"N" * (end - start)
    return bytes(result)


def check_human_y(graph, analysis, intervals):
    if len(graph) != len(analysis):
        raise ValueError("Human graph/analysis Y lengths differ")
    offset = 0
    for start, end in intervals:
        if graph[offset:start] != analysis[offset:start]:
            raise ValueError("Human graph/analysis Y differs outside masked PARs")
        if analysis[start:end] != b"N" * (end - start):
            raise ValueError("Human analysis Y PAR is not fully N masked")
        offset = end
    if graph[offset:] != analysis[offset:]:
        raise ValueError("Human graph/analysis Y differs outside masked PARs")


def write_intervals(out, config, lengths, nuclear_order):
    x, y, mt = (config[k] for k in ("x_contig", "y_contig", "mt_contig"))
    pars = config["par_intervals"]
    for name, chromosome in (("par_x.bed", x), ("masked_y.bed", y)):
        (out / name).write_text("".join(f"{chromosome}\t{s}\t{e}\n" for s, e in pars[chromosome]))
    (out / "par.bed").write_text("".join(
        f"{c}\t{s}\t{e}\n" for c in (x, y) for s, e in pars[c]))
    rows = []
    for chrom in nuclear_order + [mt]:
        if chrom not in (x, y):
            rows.append((chrom, 0, lengths[chrom], 1 if chrom == mt else 2))
            continue
        offset = 0
        for start, end in pars[chrom]:
            if offset < start:
                rows.append((chrom, offset, start, 1))
            rows.append((chrom, start, end, 2 if chrom == x else 0))
            offset = end
        if offset < lengths[chrom]:
            rows.append((chrom, offset, lengths[chrom], 1))
    (out / "calling_ploidy.tsv").write_text(
        "contig\tstart0\tend\tploidy\n" + "".join("\t".join(map(str, r)) + "\n" for r in rows))
    (out / "nuclear_contigs.txt").write_text("\n".join(nuclear_order) + "\n")


def prepare(args):
    config_path = Path(args.config).resolve()
    config_bytes = config_path.read_bytes()
    config = json.loads(config_bytes)[args.species]
    graph_path = Path(args.graph_fasta).resolve(strict=True)
    out = Path(args.output_dir).resolve()
    if graph_path in (out / "reference.fa", out / "reference.fa.partial"):
        raise ValueError("Output reference must not replace the source graph FASTA")
    out.mkdir(parents=True, exist_ok=True)
    if (out / "reference_manifest.json").exists():
        raise ValueError("Output already contains a completed reference manifest; use Nextflow resume or a new output directory")
    downloads = out / "downloads"
    downloads.mkdir(exist_ok=True)
    expected = config["nuclear_lengths"]
    check_intervals(config["par_intervals"], expected)
    x, y, mt = (config[k] for k in ("x_contig", "y_contig", "mt_contig"))
    nuclear_order, graph_hashes, graph_lengths = [], {}, {}
    output_hashes, output_lengths, qualification = {}, {}, []
    partial = out / "reference.fa.partial"
    final = out / "reference.fa"

    if args.species == "human":
        source = download(config["analysis_url"], downloads / "chm13v2.0_maskedY_rCRS.fa.gz",
                          config["analysis_compressed_md5"], "md5")
        bed = download(config["par_bed_url"], downloads / "chm13v2.0_PAR.bed",
                       config["par_bed_sha256"])
        observed_par = {}
        for line in bed.read_text().splitlines():
            if line and not line.startswith("#"):
                c, s, e = line.split()[:3]
                observed_par.setdefault(c, []).append([int(s), int(e)])
        if observed_par != config["par_intervals"]:
            raise ValueError("Official human PAR BED differs from configured coordinates")
        graph_y = None
        for name, sequence in fasta_records(graph_path):
            if name in graph_hashes:
                raise ValueError(f"Repeated graph FASTA identifier: {name}")
            graph_hashes[name], graph_lengths[name] = digest(sequence), len(sequence)
            if name == mt:
                continue
            if name not in expected or len(sequence) != expected[name]:
                raise ValueError(f"Unexpected human graph sequence/length: {name}, {len(sequence)}")
            nuclear_order.append(name)
            if name == y:
                graph_y = sequence
        if set(nuclear_order) != set(expected):
            raise ValueError("Human graph nuclear sequence set differs from expected CHM13v2.0")
        with partial.open("wb") as handle:
            for name, sequence in fasta_records(source):
                if name in output_hashes:
                    raise ValueError(f"Repeated analysis FASTA identifier: {name}")
                if name == y:
                    check_human_y(graph_y, sequence, config["par_intervals"][y])
                elif name == mt:
                    if len(sequence) != config["mt_length"]:
                        raise ValueError("Unexpected rCRS length")
                elif name not in expected or digest(sequence) != graph_hashes[name]:
                    raise ValueError(f"Human analysis/graph nuclear sequence differs: {name}")
                write_record(handle, name, sequence)
                output_hashes[name], output_lengths[name] = digest(sequence), len(sequence)
        if set(output_hashes) != set(expected) | {mt}:
            raise ValueError("Human analysis reference has unexpected contigs")
        # The verified official source order becomes the output/reference order.
        nuclear_order = [name for name in output_hashes if name != mt]
        qualification.append({"autosomes_and_X": "IDENTICAL_SEQUENCE",
                              "Y": "IDENTICAL_OUTSIDE_DECLARED_N_MASKED_PARS",
                              "analysis_source_compressed_md5": config["analysis_compressed_md5"]})
    else:
        download(config["par_annotation_url"], downloads / "published_v1_sequence_classes.bb",
                 config["par_annotation_sha256"])
        mt_path = download(config["mt_url"], downloads / (config["mt_accession"] + ".fa"))
        mt_name, mt_sequence = one_sequence(mt_path, config["mt_length"], config["mt_sequence_sha256"])
        if mt_name != config["mt_accession"]:
            raise ValueError(f"Unexpected mitochondrial accession: {mt_name}")
        specs = {spec["target_contig"]: spec for spec in config["par_qualification"]}
        with partial.open("wb") as handle:
            for name, sequence in fasta_records(graph_path):
                if name in graph_hashes:
                    raise ValueError(f"Repeated graph FASTA identifier: {name}")
                if name not in expected or len(sequence) != expected[name]:
                    raise ValueError(f"Unexpected chimp graph sequence/length: {name}, {len(sequence)}")
                graph_hashes[name], graph_lengths[name] = digest(sequence), len(sequence)
                nuclear_order.append(name)
                if name in specs:
                    if graph_hashes[name] != config["sex_chromosome_sequence_sha256"][name]:
                        raise ValueError(f"Complete chimp sex chromosome differs from versioned NCBI sequence: {name}")
                    qualification.append(qualify_chimp_par(sequence, specs[name], downloads))
                if name == y:
                    sequence = mask_sequence(sequence, config["par_intervals"][y])
                write_record(handle, name, sequence)
                output_hashes[name], output_lengths[name] = digest(sequence), len(sequence)
            if set(nuclear_order) != set(expected):
                raise ValueError("Chimp graph nuclear sequence set differs from GCA_028858775.2")
            write_record(handle, mt, mt_sequence)
            output_hashes[mt], output_lengths[mt] = digest(mt_sequence), len(mt_sequence)
    os.replace(partial, final)
    subprocess.run([args.samtools, "faidx", str(final)], check=True)
    observed_index = {}
    for line in final.with_name(final.name + ".fai").read_text().splitlines():
        fields = line.split("\t")
        observed_index[fields[0]] = int(fields[1])
    if observed_index != output_lengths:
        raise ValueError("Generated reference FASTA index disagrees with verified sequences")
    write_intervals(out, config, output_lengths, nuclear_order)
    manifest = {
        "schema": "cohort_analysis_reference_v1", "status": "validated",
        "species": args.species, "assembly": config["assembly"],
        "sex_ploidy_assumption": "reference supports male/female calling; supplied ploidy TSV is a male XY template and does not establish sample sex or karyotype",
        "reference_fasta": str(final),
        "graph_fasta": str(graph_path), "config_sha256": digest(config_bytes),
        "nuclear_contigs": nuclear_order, "autosomes": [n for n in nuclear_order if n in config["autosomes"]],
        "x_contig": x, "y_contig": y, "mt_contig": mt,
        "par_intervals": config["par_intervals"], "coordinate_convention": "0-based half-open",
        "lengths": output_lengths, "sequence_sha256": output_hashes,
        "graph_sequence_sha256": graph_hashes, "graph_lengths": graph_lengths,
        "nuclear_coordinate_preservation": "all nuclear names and lengths retained; only declared Y PAR sequence N masked",
        "mitochondrial_reference": {"accession": config["mt_accession"], "output_contig": mt,
                                    "length": config["mt_length"], "sequence_sha256": output_hashes[mt],
                                    "ancestral_projection": "separate mitochondrial reference; not a graph nuclear coordinate"},
        "qualification": qualification,
        "par_x_bed": str(out / "par_x.bed"), "masked_y_bed": str(out / "masked_y.bed"),
        "par_bed": str(out / "par.bed"), "ploidy_tsv": str(out / "calling_ploidy.tsv"),
        "ploidy_policy": "male XY template: diploid autosomes and retained X PAR; haploid non-PAR X/Y; exclude masked Y PAR; separate haploid dominant-mt model. Caller sample sex controls actual ploidy; female X is diploid and Y is excluded.",
        "configuration": config,
    }
    manifest_path = out / "reference_manifest.json"
    tmp = out / "reference_manifest.json.partial"
    if args.species == "human":
        # This exact task-owned archive has been checksum-verified and expanded;
        # retaining a second genome-sized payload in published results is needless.
        source.unlink()
    tmp.write_text(json.dumps(manifest, indent=2) + "\n")
    os.replace(tmp, manifest_path)
    log(f"Validated {args.species} analysis reference: {final}")
    log(f"Manifest: {manifest_path}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    command = commands.add_parser("prepare", help="qualify and prepare a native male analysis reference")
    command.add_argument("--species", choices=("human", "chimp"), required=True)
    command.add_argument("--graph-fasta", required=True)
    command.add_argument("--output-dir", required=True)
    command.add_argument("--config", default=str(Path(__file__).with_name("cohort_reference_config.json")))
    command.add_argument("--threads", type=int, default=1, help="reserved resource budget; FASTA qualification is serial")
    command.add_argument("--samtools", default="samtools")
    args = parser.parse_args()
    if args.threads < 1:
        parser.error("--threads must be positive")
    try:
        prepare(args)
    except (OSError, ValueError, subprocess.CalledProcessError) as exc:
        parser.exit(1, f"Reference preparation stopped: {exc}\n")


if __name__ == "__main__":
    main()
