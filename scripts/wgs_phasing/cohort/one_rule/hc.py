"""Single-donor diploid interval calls. Input intervals already include caller padding."""

from __future__ import annotations

import os
from pathlib import Path
import shlex
import shutil
import subprocess
import sys
import tempfile


def _required(path):
    if not path.is_file() or not path.stat().st_size:
        raise ValueError(f"Missing or empty file {path}")
    return path


def _check_header(header, contigs, donor):
    sequences = []
    read_groups = set()
    for line in header.splitlines():
        record, *fields = line.split("\t")
        if record not in {"@SQ", "@RG", "@HD"}:
            continue
        tags = dict(item.split(":", 1) for item in fields)
        if record == "@HD" and tags.get("SO") != "coordinate":
            raise ValueError("Expected a coordinate-sorted BAM")
        if record == "@SQ":
            sequences.append((tags["SN"], int(tags["LN"])))
        if record == "@RG":
            if not tags.get("ID") or tags["ID"] in read_groups or tags.get("SM") != donor:
                raise ValueError(f"Expected unique BAM read groups for {donor} only")
            read_groups.add(tags["ID"])
    if not read_groups:
        raise ValueError(f"No {donor} read group found in BAM")
    if sequences != list(contigs.items()):
        raise ValueError("BAM and reference sequence names, order or lengths differ")


def _reference(ref, directory):
    """Use only task-owned sidecars, even if the reference has a dictionary."""
    fasta = directory / "reference.fa"
    fasta.symlink_to(_required(ref))
    fai = directory / "reference.fa.fai"
    shutil.copyfile(_required(Path(str(ref) + ".fai")), fai)
    contigs = {}
    with fai.open() as src, (directory / "reference.dict").open("x") as dest:
        dest.write("@HD\tVN:1.6\tSO:unsorted\n")
        for line in src:
            name, size, offset, bases, width = line.rstrip("\n").split("\t")
            size, offset, bases, width = map(int, (size, offset, bases, width))
            if not name or name in contigs or size < 1 or offset < 0 or not 0 < bases <= width:
                raise ValueError(f"Malformed or duplicate FASTA index entry {name}")
            contigs[name] = size
            dest.write(f"@SQ\tSN:{name}\tLN:{size}\n")
    return fasta, contigs


def call(
    donor: str, bam: Path, ref: Path, chrom: str, intervals, outdir: Path, threads: int
) -> Path:
    """Return an indexed, normalized, unfiltered donor VCF within outdir.

    Use the same settings for every donor. Intervals are sorted
    nonoverlapping BED ranges on one autosome, 0-based and end-exclusive.
    The scoring step owns core boundaries and the interpretation of FILTER=.
    """
    if type(threads) is not int or threads < 1:
        raise ValueError("Expected a positive CPU count")
    bam = _required(Path(bam).absolute())
    if not any(
        path.is_file() and path.stat().st_size
        for suffix in (".bai", ".csi")
        for path in (Path(str(bam) + suffix), bam.with_suffix(suffix))
    ):
        raise ValueError(f"Missing BAM index for {bam}")
    outdir = Path(outdir).absolute()
    outdir.mkdir(parents=True, exist_ok=True)
    work = Path(tempfile.mkdtemp(prefix="hc_", dir=outdir))
    tmp = work / "tmp"
    tmp.mkdir()
    fasta, contigs = _reference(Path(ref).absolute(), work)
    if chrom not in contigs:
        raise ValueError(f"Missing reference contig {chrom}")
    bed = work / "intervals.bed"
    stop = 0
    with bed.open("x") as dest:
        for start, end in intervals:
            if (
                type(start) is not int
                or type(end) is not int
                or not stop <= start < end <= contigs[chrom]
            ):
                raise ValueError(f"Invalid or overlapping interval {chrom} {start} {end}")
            dest.write(f"{chrom}\t{start}\t{end}\n")
            stop = end
    if not stop:
        raise ValueError("No intervals supplied to HaplotypeCaller")

    env = dict(
        os.environ,
        TMPDIR=str(tmp),
        TEMP=str(tmp),
        TMP=str(tmp),
        PYTHONDONTWRITEBYTECODE="1",
        XDG_CACHE_HOME=str(tmp),
        OMP_NUM_THREADS=str(threads),
        OMP_THREAD_LIMIT=str(threads),
    )
    tools = {}
    for tool in ("samtools", "bcftools", "gatk"):
        tools[tool] = shutil.which(tool)
        if not tools[tool]:
            raise FileNotFoundError(f"Missing executable {tool} on PATH")

    def run(tool, *args, capture=False):
        command = [tools[tool], *map(str, args)]
        print("+ " + shlex.join(command), file=sys.stderr, flush=True)
        return subprocess.run(
            command,
            cwd=work,
            env=env,
            check=True,
            text=True,
            stdout=subprocess.PIPE if capture else None,
        ).stdout

    run("samtools", "quickcheck", "-v", bam)
    _check_header(run("samtools", "view", "-H", bam, capture=True), contigs, donor)
    raw = work / "haplotypecaller.vcf"
    bcf = work / "normalized.bcf"
    final = work / "haplotypecaller.normalized.vcf.gz"
    # Native libraries may be extracted under java.io.tmpdir before tool startup.
    java = (
        f"-Xmx16g -XX:ActiveProcessorCount={threads} -XX:+UseSerialGC "
        f"-XX:-UsePerfData -Djava.io.tmpdir={tmp} -Duser.home={work}"
    )
    run(
        "gatk",
        "--java-options",
        java,
        "HaplotypeCaller",
        "-R",
        fasta,
        "-I",
        bam,
        "-L",
        bed,
        "-O",
        raw,
        "--tmp-dir",
        tmp,
        "--sample-ploidy",
        2,
        "--standard-min-confidence-threshold-for-calling",
        "30.0",
        "--max-reads-per-alignment-start",
        0,
        "--native-pair-hmm-threads",
        threads,
        "--create-output-variant-index",
        "false",
    )
    run(
        "bcftools",
        "norm",
        "--fasta-ref",
        fasta,
        "--check-ref",
        "e",
        "--threads",
        threads - 1,
        "-Ob",
        "-o",
        bcf,
        _required(raw),
    )
    run("bcftools", "sort", "-T", tmp / "sort", "-Oz", "-o", final, _required(bcf))
    run("bcftools", "index", "--threads", threads - 1, "--tbi", _required(final))
    _required(Path(str(final) + ".tbi"))
    if run("bcftools", "query", "-l", final, capture=True).splitlines() != [donor]:
        raise ValueError("Unexpected HaplotypeCaller output sample")
    return final
