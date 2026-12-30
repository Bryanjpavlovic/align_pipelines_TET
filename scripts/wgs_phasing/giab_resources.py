#!/usr/bin/env python3
"""Acquire pinned HG002 assets and qualify the existing native human reference.

Run inside scheduled tasks using the phasing module's Python. Only explicit output
directories are written. Download interruption leaves an owned resumable partial;
the original donor FASTA, calls and reads are never modified.
"""
from __future__ import annotations

import argparse
from contextlib import contextmanager
from datetime import datetime, timezone
import fcntl
import gzip
import hashlib
import http.client
import json
import os
from pathlib import Path
import re
import shlex
import shutil
import subprocess
import sys
import time
import urllib.error
import urllib.request

CHUNK = 4 * 1024 * 1024


def log(message):
    print(message, file=sys.stderr, flush=True)


def now():
    return datetime.now(timezone.utc).isoformat()


def atomic_json(path, value):
    path = Path(path)
    pending = path.with_name(path.name + ".writing")
    with pending.open("w") as out:
        json.dump(value, out, indent=2, sort_keys=True)
        out.write("\n")
        out.flush()
        os.fsync(out.fileno())
    os.replace(pending, path)


def read_json(path):
    return json.loads(Path(path).read_text())


def fingerprint(path):
    path = Path(path).resolve(strict=True)
    st = path.stat()
    if not path.is_file():
        raise ValueError(f"Expected regular file: {path}")
    return {"path": str(path), "size": st.st_size, "mtime_ns": st.st_mtime_ns,
            "ctime_ns": st.st_ctime_ns, "inode": st.st_ino, "device": st.st_dev}


def hash_file(path, algorithm="sha256"):
    h = hashlib.new(algorithm)
    with Path(path).open("rb") as handle:
        while chunk := handle.read(CHUNK):
            h.update(chunk)
    return h.hexdigest()


def load_manifest(path):
    m = read_json(path)
    if m.get("schema") != "giab_hg002_chm13_assets_v1" or m.get("sample") != "HG002":
        raise ValueError("Unexpected GIAB manifest schema or donor")
    return m


def asset_identity(asset):
    return {k: asset[k] for k in ("url", "size", "checksum")}


def verified_asset(path, asset):
    """Check a complete file; reuse only a matching digest+file-state receipt."""
    path = Path(path).resolve(strict=True)
    if path.stat().st_size != asset["size"]:
        raise ValueError(f"Incorrect size for {path}")
    receipt = path.with_name(path.name + ".verified.json")
    current = fingerprint(path)
    expected = asset_identity(asset)
    if receipt.is_file():
        prior = read_json(receipt)
        if prior.get("asset") == expected and prior.get("file") == current and prior.get("status") == "verified":
            return prior
    log(f"Verify published {asset['checksum']['algorithm']}: {path.name}")
    if hash_file(path, asset["checksum"]["algorithm"]) != asset["checksum"]["value"]:
        raise ValueError(f"Published checksum mismatch: {path}")
    if fingerprint(path) != current:
        raise ValueError(f"File changed during verification: {path}")
    # A staged input can be read-only: returning the verified identity is sufficient.
    return {"status": "verified", "asset": expected, "file": current,
            "verified_utc": now()}


@contextmanager
def locked(path):
    with Path(path).open("a") as handle:
        fcntl.flock(handle.fileno(), fcntl.LOCK_EX | fcntl.LOCK_NB)
        yield


def download(args):
    manifest = load_manifest(args.manifest)
    asset = manifest["assets"][args.key]
    target = Path(args.output).absolute()
    target.parent.mkdir(parents=True, exist_ok=True)
    identity = asset_identity(asset)
    partial = target.with_name(target.name + ".partial")
    owner = target.with_name(target.name + ".download.json")
    receipt = target.with_name(target.name + ".verified.json")
    with locked(target.with_name(target.name + ".lock")):
        if target.exists():
            result = verified_asset(target, asset)
            atomic_json(receipt, result)
            log(f"Reuse verified {target.name}")
            return
        if owner.exists():
            if read_json(owner).get("asset") != identity:
                raise ValueError(f"Existing partial belongs to different input: {owner}")
        elif partial.exists():
            raise ValueError(f"Refusing unowned partial: {partial}")
        else:
            atomic_json(owner, {"asset": identity, "started_utc": now()})
        for attempt in range(4):
            try:
                offset = partial.stat().st_size if partial.exists() else 0
                if offset > asset["size"]:
                    raise ValueError(f"Partial exceeds expected size: {partial}")
                h = hashlib.new(asset["checksum"]["algorithm"])
                if offset:
                    log(f"Verify/hash resumable prefix {target.name}: {offset:,} bytes")
                    with partial.open("rb") as previous:
                        while chunk := previous.read(CHUNK):
                            h.update(chunk)
                if offset < asset["size"]:
                    headers = {"Accept-Encoding": "identity", "User-Agent": "GIAB-native-benchmark/1"}
                    if offset:
                        headers["Range"] = f"bytes={offset}-"
                    request = urllib.request.Request(asset["url"], headers=headers)
                    with urllib.request.urlopen(request, timeout=90) as source:
                        response = {"url": source.url, "status": source.status,
                                    "etag": source.headers.get("ETag"),
                                    "last_modified": source.headers.get("Last-Modified")}
                        if source.status == 206:
                            match = re.fullmatch(r"bytes (\d+)-(\d+)/(\d+)", source.headers.get("Content-Range", ""))
                            if not match or tuple(map(int, match.groups())) != (offset, asset["size"] - 1, asset["size"]):
                                raise ValueError(f"Unexpected Content-Range: {source.headers.get('Content-Range')}")
                        elif source.status == 200:
                            if offset:
                                log("Server ignored Range; restart this owned partial from byte zero")
                                offset = 0
                                h = hashlib.new(asset["checksum"]["algorithm"])
                        else:
                            raise ValueError(f"Unexpected HTTP status {source.status}")
                        declared = source.headers.get("Content-Length")
                        if declared is not None and int(declared) != asset["size"] - offset:
                            raise ValueError(f"HTTP length disagrees with published size: {declared}")
                        count, last = offset, time.monotonic()
                        log(f"Download {target.name}: {offset:,}/{asset['size']:,} bytes")
                        with partial.open("ab" if offset else "wb") as out:
                            while chunk := source.read(CHUNK):
                                count += len(chunk)
                                if count > asset["size"]:
                                    raise ValueError("HTTP body exceeds published asset size")
                                out.write(chunk)
                                h.update(chunk)
                                if time.monotonic() - last >= 30:
                                    log(f"  {target.name}: {count:,}/{asset['size']:,} bytes ({100*count/asset['size']:.1f}%)")
                                    last = time.monotonic()
                            out.flush()
                            os.fsync(out.fileno())
                        if count != asset["size"]:
                            raise OSError(f"Truncated download: {count}/{asset['size']} bytes")
                else:
                    response = {"resumed_complete_partial": True}
                if h.hexdigest() != asset["checksum"]["value"]:
                    # Only our marker-owned partial is discarded. Next retry starts fresh.
                    partial.unlink()
                    raise OSError("Downloaded checksum mismatch; discarded owned corrupt partial")
                os.replace(partial, target)
                result = {"status": "verified", "asset": identity, "file": fingerprint(target),
                          "verified_utc": now(), "response": response,
                          "source_manifest_sha256": hash_file(args.manifest)}
                atomic_json(receipt, result)
                owner.unlink()
                log(f"Downloaded and verified {target.name}")
                return
            except (OSError, TimeoutError, urllib.error.URLError, http.client.IncompleteRead) as exc:
                if attempt == 3:
                    raise
                log(f"Retry {attempt+1}/3; retained owned partial: {exc}")
                time.sleep(2)


def read_fastq(handle, mate, index):
    lines = [handle.readline().rstrip(b"\r\n") for _ in range(4)]
    if not lines[0]:
        raise ValueError(f"FASTQ{mate} ends before probe record {index}")
    name, sequence, plus, qualities = lines
    if not name.startswith(b"@") or not plus.startswith(b"+") or len(sequence) != 151 or len(qualities) != 151:
        raise ValueError(f"Malformed or non-151bp FASTQ{mate} record {index}")
    fields = name[1:].split()
    token = fields[0]
    if token.endswith((b"/1", b"/2")):
        if not token.endswith(f"/{mate}".encode()):
            raise ValueError(f"Mate suffix mismatch in FASTQ{mate}")
        token = token[:-2]
    if len(fields) > 1 and fields[1][:2] in (b"1:", b"2:") and fields[1][:1] != str(mate).encode():
        raise ValueError(f"Illumina mate header mismatch in FASTQ{mate}")
    return token


def check_pair(args):
    before = [fingerprint(args.r1), fingerprint(args.r2)]
    with gzip.open(args.r1, "rb") as r1, gzip.open(args.r2, "rb") as r2:
        for i in range(args.records):
            if read_fastq(r1, 1, i+1) != read_fastq(r2, 2, i+1):
                raise ValueError(f"FASTQ pair mismatch at record {i+1}")
    if before != [fingerprint(args.r1), fingerprint(args.r2)]:
        raise ValueError("FASTQ changed during pair probe")
    result = {"status": "pass", "sample": "HG002", "records_probed": args.records,
              "read_length": 151, "files": before, "completed_utc": now(),
              "scope": "Bounded structure/pairing probe; published whole-file digests are checked by download tasks."}
    atomic_json(args.output, result)
    log(f"Paired FASTQ probe passed: {args.records:,} pairs of 151bp reads")


def run(command, env=None):
    log("+ " + shlex.join(list(map(str, command))))
    subprocess.run(list(map(str, command)), env=env, check=True)


def validate_reference(directory, manifest):
    """Check the existing producer manifest/index; bcftools checks truth REF bases."""
    directory = Path(directory).resolve(strict=True)
    path = directory / "reference.fa"
    provenance = directory / "reference_manifest.json"
    m = read_json(provenance)
    if m.get("schema") != "cohort_analysis_reference_v1" or m.get("status") != "validated" or m.get("species") != "human" or m.get("assembly") != "CHM13v2.0_maskedY_rCRS":
        raise ValueError(f"Expected validated cohort CHM13 human reference: {provenance}")
    expected = manifest["autosome_lengths"]
    if set(m.get("autosomes", [])) != set(expected) or any(m.get("lengths", {}).get(c) != n for c, n in expected.items()):
        raise ValueError("Cohort manifest autosomes differ from pinned CHM13 benchmark")
    index = {}
    for line in path.with_name(path.name + ".fai").read_text().splitlines():
        fields = line.split("\t")
        if len(fields) != 5 or fields[0] in index:
            raise ValueError("Malformed/duplicate reference FAI entry")
        index[fields[0]] = int(fields[1])
    if index != m["lengths"]:
        raise ValueError("Reference FAI and producer manifest disagree")
    return path, {"file": fingerprint(path), "manifest_sha256": hash_file(provenance),
                  "assembly": m["assembly"], "sequence_sha256": m["sequence_sha256"],
                  "lengths": index, "verified_utc": now(),
                  "verification_scope": "Producer manifest plus FASTA index lengths; all retained truth REF alleles checked separately against FASTA. Producer whole-contig hashes recorded, not recomputed."}


def prepare_truth(args):
    import pysam
    manifest = load_manifest(args.manifest)
    truth_receipt = verified_asset(args.truth, manifest["assets"]["truth"])
    bed_receipt = verified_asset(args.bed, manifest["assets"]["bed"])
    reference, ref_receipt = validate_reference(args.reference_dir, manifest)
    lengths = {f"chr{i}": manifest["autosome_lengths"][f"chr{i}"] for i in range(1, 23)}
    # Header-only streaming does not require or attempt an input VCF index.
    with Path(args.truth).open("rb") as raw, pysam.VariantFile(raw) as source:
        if list(source.header.samples) != ["HG002"]:
            raise ValueError("Truth donor must be HG002")
        if any(c not in source.header.contigs or source.header.contigs[c].length != n for c,n in lengths.items()):
            raise ValueError("Truth header does not match CHM13 autosomal lengths")
    intervals = {c: [] for c in lengths}
    with Path(args.bed).open() as handle:
        for number, line in enumerate(handle, 1):
            fields = line.rstrip().split("\t")
            if not line.strip() or line.startswith("#"):
                continue
            if len(fields) != 3:
                raise ValueError(f"Non-BED3 benchmark row {number}")
            chrom, start, end = fields[0], int(fields[1]), int(fields[2])
            if chrom not in lengths:
                if chrom not in ("chrX", "chrY"):
                    raise ValueError(f"Unexpected benchmark contig: {chrom}")
                continue
            if not 0 <= start < end <= lengths[chrom]:
                raise ValueError(f"Out-of-bounds benchmark interval: {line.rstrip()}")
            intervals[chrom].append((start, end))
    for chrom, rows in intervals.items():
        if not rows:
            raise ValueError(f"Benchmark has no intervals for {chrom}")
        rows.sort()
        if any(a[1] > b[0] for a,b in zip(rows,rows[1:])):
            raise ValueError(f"Overlapping benchmark intervals: {chrom}")
    out = Path(args.output_dir).absolute()
    identity = {"manifest_sha256": hash_file(args.manifest), "truth": truth_receipt["file"],
                "bed": bed_receipt["file"], "reference": ref_receipt["file"],
                "reference_manifest_sha256": ref_receipt["manifest_sha256"]}
    marker = out / ".giab_prepare_owner.json"
    out.mkdir(parents=True, exist_ok=True)
    if marker.exists():
        if read_json(marker) != identity:
            raise ValueError(f"Existing preparation belongs to different inputs: {out}")
    elif any(out.iterdir()):
        raise ValueError(f"Refusing to write into unowned nonempty directory: {out}")
    else:
        atomic_json(marker, identity)
    if (out / "resources.json").exists():
        raise ValueError("Preparation already completed; reuse its Nextflow task or choose a new output directory")
    temporary = out / "tmp"
    temporary.mkdir(exist_ok=True)
    for name, selected in (("benchmark.bed", lengths), ("benchmark.chr20_22.bed", ["chr20", "chr21", "chr22"])):
        with (out / name).open("w") as handle:
            for chrom in selected:
                for start, end in intervals[chrom]:
                    handle.write(f"{chrom}\t{start}\t{end}\n")
    clean = out / "truth.vcf.gz"
    # Stream input (-t), preserving all truth FILTER states, allele representations,
    # genotypes and outside-BED records. Only autosomal contigs are selected.
    run([args.bcftools, "view", "-t", ",".join(lengths), "-Oz", "--threads", max(0,args.threads-1), "-o", clean, args.truth])
    # The normalized stream is discarded; the saved truth remains unchanged.
    # Do not use -N: bcftools 1.21 then bypasses REF checking for some records.
    run([args.bcftools, "norm", "--check-ref", "e", "-f", reference, "-Ou", "-o", os.devnull, clean])
    run([args.bcftools, "index", "-ft", clean])
    counts_text = subprocess.check_output([args.bcftools, "index", "-s", str(clean)], text=True)
    counts = {fields[0]: int(fields[2]) for fields in (line.split("\t") for line in counts_text.splitlines())}
    if set(counts) != set(lengths) or any(n <= 0 for n in counts.values()):
        raise ValueError("Prepared truth has absent or empty autosomes")
    sdf = out / "reference.sdf"
    if sdf.exists():
        if sdf.is_symlink() or not sdf.is_dir():
            raise ValueError("Refusing unexpected reference.sdf path")
        shutil.rmtree(sdf)  # Only this marked preparation's interrupted RTG output.
    env = os.environ.copy()
    env.update({"TMPDIR": str(temporary), "TMP": str(temporary), "TEMP": str(temporary),
                "JAVA_TOOL_OPTIONS": f"-XX:-UsePerfData -Djava.io.tmpdir={shlex.quote(str(temporary))}"})
    rtg_command = [args.rtg, "RTG_MEM=10G", f"RTG_JAVA_OPTS=-Djava.io.tmpdir={temporary}"]
    run([*rtg_command, "format", "-o", sdf, reference], env=env)
    if not sdf.is_dir() or not any(sdf.iterdir()):
        raise ValueError("RTG format did not produce a reference SDF")
    run([*rtg_command, "sdfstats", sdf], env=env)
    if fingerprint(reference) != ref_receipt["file"]:
        raise ValueError("Reference changed during benchmark preparation")
    result = {"schema": "giab_benchmark_resources_v1", "status": "complete", "sample": "HG002",
              "truth_version": manifest["benchmark_version"], "completed_utc": now(),
              "inputs": identity, "reference": ref_receipt, "autosomes": list(lengths),
              "truth_records_by_chromosome": counts,
              "benchmark_bases_by_chromosome": {c:sum(b-a for a,b in rows) for c,rows in intervals.items()},
              "training_overlap": manifest["training_overlap"],
              "truth_filter_policy": "All upstream FILTER values preserved; use paired benchmark BED.",
              "scope": "Autosomal SNP/small-indel calling benchmark; no donor-specific chimp/human or phase accuracy claim.",
              "tool_versions": {"bcftools": subprocess.check_output([args.bcftools, "--version"],text=True).splitlines()[0],
                                "rtg": subprocess.check_output([*rtg_command, "version"],env=env,text=True).strip()},
              "outputs": {p.name: {"size":p.stat().st_size, "sha256":hash_file(p)} for p in [clean,Path(str(clean)+".tbi"),out/"benchmark.bed",out/"benchmark.chr20_22.bed"]}}
    shutil.rmtree(temporary)
    atomic_json(out / "resources.json", result)
    log(f"Qualified native CHM13 benchmark assets: {out}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)
    dl = sub.add_parser("download")
    dl.add_argument("--manifest", required=True)
    dl.add_argument("--key", required=True, choices=["R1", "R2", "truth", "bed"])
    dl.add_argument("--output", required=True)
    dl.set_defaults(function=download)
    pair = sub.add_parser("check-pair")
    pair.add_argument("--r1", required=True)
    pair.add_argument("--r2", required=True)
    pair.add_argument("--output", default="pair.json")
    pair.add_argument("--records", type=int, default=10000)
    pair.set_defaults(function=check_pair)
    prep = sub.add_parser("prepare-truth")
    prep.add_argument("--manifest", required=True)
    prep.add_argument("--truth", required=True)
    prep.add_argument("--bed", required=True)
    prep.add_argument("--reference-dir", required=True)
    prep.add_argument("--output-dir", default="benchmark_assets")
    prep.add_argument("--threads", type=int, default=4)
    prep.add_argument("--rtg", default="rtg")
    prep.add_argument("--bcftools", default="bcftools")
    prep.set_defaults(function=prepare_truth)
    args = parser.parse_args()
    if getattr(args, "threads", 1) < 1 or getattr(args, "records", 1) < 1:
        parser.error("threads and records must be positive")
    args.function(args)


if __name__ == "__main__":
    try:
        main()
    except (ValueError, OSError, subprocess.CalledProcessError) as error:
        sys.exit(f"GIAB resource preparation stopped: {error}")
