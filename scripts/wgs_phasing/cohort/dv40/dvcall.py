"""One native autosome, deterministic donor-level 40x target, DeepVariant 1.10.0."""

from __future__ import annotations

import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import warnings

from bench import cohort_call_variants as dv
from bench import panel, templates

DONORS = ("C40280", "C8861", "C3649")
TARGET = 40.0


def _inputs(row, chrom):
    d = row["donor"]
    if d not in DONORS or row["species"] != "chimp" or row["policy"] != "TEMP_DV40":
        raise ValueError("Donor outside the temporary chimp set")
    frozen = panel.DONORS[d]
    if (
        row["sex"] != frozen["sex"]
        or row["lengths"] != frozen["lengths"]
        or chrom not in frozen["autosomes"]
        or round(float(row["mean_autosomal_depth_x"]), 3) != round(frozen["mean"], 3)
    ):
        raise ValueError("Donor sex, depth or chromosome conflicts with the benchmark")
    p = dict(
        bam=Path(row["input_donor_bam"]),
        bai=Path(row["input_bam_index"]),
        ref=Path(row["native_fasta"]),
        manifest=Path(row["reference_manifest"]),
    )
    if not all(x.is_absolute() for x in p.values()) or p["bai"] != Path(
        str(p["bam"]) + ".bai"
    ):
        raise ValueError("Expected absolute input paths with the original BAM index")
    for f, n in zip((p["bam"], p["bai"]), panel._INVENTORY[d][3][:2]):
        if dv.required(f).stat().st_size != n:
            warnings.warn(
                f"File size changed since benchmarking: {f}. Checking current inputs."
            )
    dv.required(p["ref"])
    if (
        hashlib.sha256(p["manifest"].read_bytes()).hexdigest()
        != panel._REFERENCES["chimp"][2]
    ):
        warnings.warn(
            "Manifest digest changed since benchmarking. Checking assembly and dictionary."
        )
    meta = dv.reference_manifest(p["manifest"], dv.lengths(p["ref"]))
    if (
        meta["species"] != "chimp"
        or meta.get("assembly") != "GCA_028858775.2"
        or {c: meta["lengths"][c] for c in meta["autosomes"]} != frozen["lengths"]
    ):
        raise ValueError("Wrong native chimp reference dictionary")
    return p, meta, frozen["mean"]


def _mapped(bam, bai, chrom, contigs, only=False):
    import pysam

    with pysam.AlignmentFile(
        str(bam), "rb", index_filename=str(bai), require_index=True
    ) as handle:
        if dict(zip(handle.references, handle.lengths)) != contigs:
            raise ValueError(f"Dictionary mismatch in {bam}")
        counts = {a.contig: a.mapped for a in handle.get_index_statistics() if a.mapped}
        if chrom not in counts or (only and len(counts) != 1):
            raise ValueError(f"Unexpected mapped contigs for {chrom} in {bam}")
        return counts[chrom]


def _sample(d, chrom, p, contigs, mean, work, threads):
    # Match the benchmark. Templates mapping to two autosomes get the same rank on both.
    fraction = TARGET / mean
    n = _mapped(p["bam"], p["bai"], chrom, contigs)
    subset = templates.split(
        d, chrom, [(0, contigs[chrom])], p, work, threads, {"cap": (0.0, fraction)}
    )["cap"]
    kept = _mapped(subset, str(subset) + ".bai", chrom, contigs, only=True)
    if not 0 < kept < n:
        raise ValueError(f"No usable subsampling for {d} {chrom}")
    stats = dict(
        donor=d,
        chrom=chrom,
        source_mean_x=mean,
        target_mean_x=TARGET,
        fraction=fraction,
        source_mapped=n,
        retained_mapped=kept,
        observed_fraction=kept / n,
        seed=templates.SEED,
        method="BLAKE2b-64 over seed, RG and QNAME, NUL separated",
        rank_limit_exclusive=int(fraction * templates.RANGE),
    )
    print("Template sampling", json.dumps(stats, sort_keys=True), flush=True)
    return subset, stats


def _invoke(row, chrom, p, subset, bed, work, threads):
    args = [
        sys.executable,
        str(Path(dv.__file__).resolve()),
        "nuclear",
        "--sample",
        row["donor"],
        "--sex",
        row["sex"],
        "--chrom",
        chrom,
        "--reference",
        str(p["ref"]),
        "--reference-manifest",
        str(p["manifest"]),
        "--autosome-bed",
        str(bed),
        "--bam",
        str(subset),
        "--threads",
        str(threads),
    ]
    # The original bounded test allowed only 15 minutes of inference silence.
    # A full chromosome has a longer budget. _queue.Empty still aborts immediately.
    env = dict(os.environ, DV_INFERENCE_IDLE_SECONDS="3600")
    for attempt in (1, 2):
        run_dir = work / ("attempt" + str(attempt))
        run_dir.mkdir()
        prefix = run_dir / "call"
        try:
            subprocess.run(
                [*args, "--output-prefix", str(prefix)],
                cwd=run_dir,
                env=env,
                check=True,
            )
            return prefix, attempt
        except subprocess.CalledProcessError as error:
            if error.returncode != 75 or attempt != 1:
                raise
            print("Inference writer failed. Retrying in a fresh directory.", flush=True)
        finally:
            # Regenerable files exclusively owned by this attempt.
            for suffix in (".examples", ".tmp", ".postprocess_input"):
                folder = Path(str(prefix) + suffix)
                if folder.is_dir():
                    shutil.rmtree(folder)
            for f in run_dir.glob("call.inference*.tfrecord.gz"):
                f.unlink()


def _validate(path, donor, chrom):
    import pysam

    dv.required(path)
    dv.required(path + ".tbi")
    with pysam.TabixFile(path) as t:
        samples = [h.split("\t")[9:] for h in t.header if h.startswith("#CHROM\t")]
        if (
            samples != [[donor]]
            or list(t.contigs) != [chrom]
            or next(t.fetch(chrom), None) is None
        ):
            raise ValueError(f"Wrong sample or indexed autosome in {path}")


def run(row, chrom, out, threads):
    out = Path(out).absolute()
    production = Path(row["jobs"]).resolve().parent.parent
    if (
        type(threads) is not int
        or threads <= 0
        or not out.is_dir()
        or out.is_symlink()
        or production in out.resolve().parents
        or production == out.resolve()
    ):
        raise ValueError(
            "Expected a private task directory outside production and a positive CPU count"
        )
    p, meta, mean = _inputs(row, chrom)

    def snapshot():
        stamps = {}
        for path in [*p.values(), Path(str(p["ref"]) + ".fai")]:
            stat = path.stat()
            stamps[str(path)] = [stat.st_size, stat.st_mtime_ns]
        return stamps

    initial = snapshot()
    # Check the native installation before spending time on a full chromosome split.
    dv.native_installation(dv.DEEPVARIANT_ROOT)
    for tool in ("samtools", "bcftools", "parallel"):
        dv.executable(tool)
    dv.run(["samtools", "quickcheck", "-v", p["bam"]])
    work = out / "native_dv"
    work.mkdir()
    bed = work / "autosome.bed"
    bed.write_text(f"{chrom}\t0\t{meta['lengths'][chrom]}\n")
    with tempfile.TemporaryDirectory(dir=work, prefix="subset.") as tmp:
        subset, stats = _sample(
            row["donor"], chrom, p, meta["lengths"], mean, Path(tmp), threads
        )
        prefix, attempts = _invoke(row, chrom, p, subset, bed, work, threads)
    paths = {
        k: str(prefix) + suffix
        for k, suffix in (
            ("vcf", ".normalized.vcf.gz"),
            ("raw", ".raw.vcf.gz"),
            ("gvcf", ".g.vcf.gz"),
        )
    }
    for path in paths.values():
        _validate(path, row["donor"], chrom)
    calling = dv.required(str(prefix) + ".calling.json")
    record = json.loads(calling.read_bytes())
    if (record["sample"], record["chromosome"], record["required_version"]) != (
        row["donor"],
        chrom,
        "1.10.0",
    ):
        raise ValueError("DeepVariant call receipt mismatch")
    if snapshot() != initial:
        raise ValueError("Source BAM, reference or index changed during calling")
    record.update(
        source_bam=str(p["bam"]),
        input_stats=initial,
        sample_stats=stats,
        attempts=attempts,
        subset_retained=False,
        restart_boundary="One complete autosome retry on writer failure",
    )
    dv.write_json(calling, record)
    return dict(
        **paths,
        calling_json=str(calling),
        input_stats=initial,
        sample_stats=stats,
        attempts=attempts,
    )
