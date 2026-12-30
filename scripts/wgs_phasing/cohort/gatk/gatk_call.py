"""Benchmark direct calls own all genotypes. A second ERC run supplies sparse
reference blocks for phase only. The raw ERC product is retained separately.
"""

from collections import Counter
import hashlib
import heapq
import json
import os
from pathlib import Path
import re
import shlex
import subprocess
import sys
import tempfile
import time

_BENCH = Path(__file__).resolve().parent / "bench"
sys.path.insert(0, str(_BENCH))
try:
    import hc
    from callers import gatk_filter
    from cmp_alleles import row as variant, with_overlap
    from cohort_call_variants import reference_manifest
    from truth import _kind
finally:
    sys.path.pop(0)

_PHASE = {"PGT", "PID", "PS", "PHS", "HP", "PQ"}
_DNA = re.compile("[ACGT]+")
_VERSION = "4.7.0.0"
_COLS = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"
_EXCLUSION = (
    '##FILTER=<ID=TetExcluded,Description="Outside simple-call scope or failed Tet single-sample QC">'
)


def _stamp(path):
    s = hc._required(path).stat()
    return [s.st_size, s.st_mtime_ns]


def _index(path):
    return Path(str(path) + ".tbi")


def _verify(path, sample, chrom, size):
    """Check native dictionary, exact sample, indexed data and BGZF EOF."""
    import pysam

    hc._required(_index(path))
    with pysam.VariantFile(str(path)) as stream:
        stream.check_truncation()
        if list(stream.header.samples) != [sample] or chrom not in stream.header.contigs:
            raise ValueError(f"Unexpected donor or missing chromosome in {path}")
        if stream.header.contigs[chrom].length != size or next(stream.fetch(chrom), None) is None:
            raise ValueError(f"Empty or incorrect indexed shard {path}")
    with pysam.TabixFile(str(path)) as tab:
        if list(tab.contigs) != [chrom]:
            raise ValueError(f"Unexpected chromosomes in {path}")


def _master(normalized, dest, sample, chrom, ref):
    """Apply the archived benchmark gate to the complete normalized stream."""
    import pysam

    _verify(normalized, sample, chrom, len(ref))
    counts = Counter()
    with pysam.TabixFile(str(normalized)) as tab, pysam.BGZFile(str(dest), "wb") as out:
        for line in tab.header:
            match = re.match(r"##FORMAT=<ID=([^,>]+)", line)
            if match and match[1] in _PHASE:
                continue
            if line.startswith("#CHROM\t"):
                out.write((_EXCLUSION + "\n").encode())
            out.write((line + "\n").encode())
        for f, overlap in with_overlap(tab.fetch(chrom)):
            if len(f) != 10 or f[0] != chrom:
                raise ValueError("Malformed normalized shard")
            v = variant(f, 9)
            if not 0 <= v.pos < v.end <= len(ref) or ref[v.pos : v.end] != v.alleles[0]:
                raise ValueError(f"Bad normalized REF at {chrom}:{f[1]}")
            keys = f[8].split(":")
            values = f[9].split(":")
            fmt = dict(zip(keys, values))
            if "GT" not in fmt or len(set(keys)) != len(keys) or len(values) > len(keys):
                raise ValueError(f"Invalid FORMAT at {chrom}:{f[1]}")
            kind = _kind(v)
            if overlap:
                reason = "overlap"
            elif not v.gt or not any(v.gt):
                reason = "not_called_alt"
            elif kind is None:
                reason = "outside_simple_scope"
            else:
                reason = gatk_filter(f, fmt, kind)
            counts["records"] += 1
            if reason:
                counts["excluded_" + reason] += 1
                f[6] = ("" if f[6] in (".", "PASS") else f[6] + ";") + "TetExcluded"
            else:
                counts["passed"] += 1
                counts["pass_" + ("het_" if v.gt[0] != v.gt[1] else "hom_") + kind] += 1
                f[6] = "PASS"
            # Keep every non-phase annotation and all master rows. Original HC
            # phasing and representations remain in the raw direct call.
            fmt["GT"] = "/".join(map(str, sorted(v.gt))) if v.gt else fmt["GT"].replace("|", "/")
            keep = [key for key in keys if key not in _PHASE]
            f[8] = ":".join(keep)
            f[9] = ":".join(fmt.get(k, ".") for k in keep)
            out.write(("\t".join(f) + "\n").encode())
    if not counts["pass_het_snp"]:
        raise ValueError(f"No passing heterozygous SNPs on {sample}/{chrom}")
    return dict(counts)


def _spans(records, chrom, ref):
    previous = -1
    for r in records:
        a, b = r.start, r.stop
        if r.contig != chrom or a < previous or not 0 <= a < b <= len(ref):
            raise ValueError(f"Wrong chromosome or invalid span at {r.contig}:{r.pos}")
        allele = r.ref.upper()
        if b - a < len(allele) or ref[a : a + len(allele)] != allele:
            raise ValueError(f"Native REF mismatch at {chrom}:{r.pos}")
        previous = a
        yield a, b, r


def _intervals(records, chrom, ref):
    for a, b, _ in _spans(records, chrom, ref):
        yield a, b


def _block_header(contigs, sample):
    return (
        '##fileformat=VCFv4.2\n'
        '##source=Tet_sparse_reference_confidence\n'
        + ''.join(f'##contig=<ID={c},length={size}>\n' for c, size in contigs.items())
        + '##ALT=<ID=NON_REF,Description="Any alternate allele">\n'
        '##INFO=<ID=END,Number=1,Type=Integer,Description="End of reference interval">\n'
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="GATK block genotype quality">\n'
        '##FORMAT=<ID=MIN_DP,Number=1,Type=Integer,Description="Minimum depth in reference block">\n'
        '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="GATK block depth">\n'
        + _COLS
        + sample
        + '\n'
    )


def _blocks(erc, raw, master, dest, sample, chrom, contigs, ref):
    """Three sorted streams with constant lookahead. Never infer 0/0 from absence.

    Drop entire ERC blocks conflicting with any direct call (including
    excluded records in either representation) or with another ERC record.
    Prior max end and next start protect both sides of nested or duplicate spans.
    """
    import pysam

    counts = Counter()
    with (
        pysam.VariantFile(str(erc)) as source,
        pysam.VariantFile(str(raw)) as original,
        pysam.VariantFile(str(master)) as normalized,
        pysam.BGZFile(str(dest), "wb") as out,
    ):
        if list(source.header.samples) != [sample] or source.header.contigs[chrom].length != len(ref):
            raise ValueError("GVCF sample or native dictionary mismatch")
        if (
            not {"GT", "GQ", "MIN_DP", "DP"} <= set(source.header.formats)
            or "END" not in source.header.info
        ):
            raise ValueError("Missing GATK reference confidence annotations")
        # Never accept a pooled band spanning both sides of GQ 20.
        bands = re.findall(r"^##GVCFBlock(\d+)-(\d+)=", str(source.header), re.M)
        if not any(int(lo) == 20 for lo, _ in bands) or any(int(lo) < 20 < int(hi) for lo, hi in bands):
            raise ValueError("Expected reference confidence bands with GQ 20 boundary")
        out.write(_block_header(contigs, sample).encode())
        direct = heapq.merge(_intervals(original, chrom, ref), _intervals(normalized, chrom, ref))
        obstacle = next(direct, None)
        blocks = _spans(source, chrom, ref)
        prior_end = 0
        current = next(blocks, None)
        while current is not None:
            a, b, r = current
            current = next(blocks, None)
            overlaps = a < prior_end or (current is not None and current[0] < b)
            prior_end = max(prior_end, b)
            counts["erc_records"] += 1
            if r.alts != ("<NON_REF>",) or len(r.ref) != 1:
                counts["nonblock_records"] += 1
                continue
            if overlaps:
                counts["conflicting_erc_bp"] += b - a
                continue
            while obstacle is not None and obstacle[1] <= a:
                obstacle = next(direct, None)
            if obstacle is not None and obstacle[0] < b:
                counts["conflicting_direct_bp"] += b - a
                continue
            g = r.samples[sample]
            gq, mindp, dp = g.get("GQ"), g.get("MIN_DP"), g.get("DP")
            if (
                tuple(r.filter) not in ((), ("PASS",))
                or g.get("GT") != (0, 0)
                or (gq or 0) < 20
                or (mindp or 0) < 1
                or (dp or 0) < 1
                or not _DNA.fullmatch(ref, a, b)
            ):
                counts["low_or_ambiguous_bp"] += b - a
                continue
            counts["blocks"] += 1
            counts["reference_bp"] += b - a
            out.write(
                (
                    f"{chrom}\t{a+1}\t.\t{ref[a]}\t<NON_REF>\t.\tPASS\tEND={b}\t"
                    f"GT:GQ:MIN_DP:DP\t0/0:{gq}:{mindp}:{dp}\n"
                ).encode()
            )
        for _ in direct:  # Validate terminal records after the last ERC interval.
            pass
    if not counts["blocks"]:
        raise ValueError(f"No usable reference evidence for {sample}/{chrom}")
    return dict(counts)


def run(row, chrom, out, threads):
    """Compute or resume one autosome in its existing private task directory."""
    import pysam

    sample = row["donor"]
    if (
        row["policy"] != "STAGE_GATK_FULL"
        or row["species"] not in {"chimp", "human"}
        or sample in {"H1", "H9", "KOLF"}
        or chrom not in row["native_autosomes"].split(",")
    ):
        raise ValueError("Outside eligible human/chimp autosomes")
    if type(threads) is not int or threads < 1:
        raise ValueError("Invalid CPU count")
    out = Path(out).absolute()
    if not out.is_dir() or out.is_symlink():
        raise ValueError("Expected an existing task directory")
    if "jobs" in row:
        production = Path(row["jobs"]).resolve().parent.parent
        if out.resolve().is_relative_to(production):
            raise ValueError("Refusing to stage in production")
    bam, index, fasta, manifest = [
        Path(row[key]).absolute()
        for key in ("input_donor_bam", "input_bam_index", "native_fasta", "reference_manifest")
    ]
    if index != Path(str(bam) + ".bai"):
        raise ValueError("Expected the declared donor.bam.bai sidecar")
    inputs = [bam, index, fasta, Path(str(fasta) + ".fai"), manifest]
    stamps = {str(p): _stamp(p) for p in inputs}
    sources = [Path(__file__)] + [
        _BENCH / (module + ".py")
        for module in ("hc", "callers", "cmp_alleles", "cohort_call_variants", "truth")
    ]
    code = {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in sources}
    # Use the larger heap only for the new recovery workspace. The small
    # on-node synthetic control still runs with the original ceiling.
    heap_gib = 64 if out.name == f"hc{threads}_heap64" and chrom != "synthetic" else 16
    frozen = dict(
        java_heap_gib=heap_gib,
        sample=sample,
        chrom=chrom,
        inputs=stamps,
        code=code,
        version=row["version"],
        schema=1,
        gatk=_VERSION,
        threads=threads,
    )

    with tempfile.TemporaryDirectory(prefix=".hc-", dir=out) as workspace:
        work = Path(workspace)
        tmp = work / "tmp"
        tmp.mkdir()
        local, contigs = hc._reference(fasta, work)
        meta = reference_manifest(manifest, contigs)
        if (
            meta["species"] != row["species"]
            or chrom not in meta["autosomes"]
            or set(meta["autosomes"]) != set(row["native_autosomes"].split(","))
        ):
            raise ValueError("Wrong native autosome roster or species")
        size = contigs[chrom]
        if "lengths" in row and row["lengths"] != {k: contigs[k] for k in meta["autosomes"]}:
            raise ValueError("Frozen and current autosomal lengths disagree")
        bed = work / "native.bed"
        bed.write_text(f"{chrom}\t0\t{size}\n")
        env = dict(
            os.environ,
            TMPDIR=str(tmp),
            TMP=str(tmp),
            TEMP=str(tmp),
            XDG_CACHE_HOME=str(tmp),
            PYTHONDONTWRITEBYTECODE="1",
            OMP_NUM_THREADS=str(threads),
            OMP_THREAD_LIMIT=str(threads),
        )

        def cmd(*args, capture=False):
            argv = list(map(str, args))
            print("+ " + shlex.join(argv), file=sys.stderr, flush=True)
            return subprocess.run(
                argv,
                cwd=work,
                env=env,
                check=True,
                text=True,
                stdout=subprocess.PIPE if capture else None,
            ).stdout

        cmd("samtools", "quickcheck", "-v", bam)
        hc._check_header(cmd("samtools", "view", "-H", bam, capture=True), contigs, sample)
        with pysam.AlignmentFile(
            str(bam), "rb", index_filename=str(index), require_index=True
        ) as alignments:
            if not alignments.check_index() or next(alignments.fetch(chrom), None) is None:
                raise ValueError(f"Bad index or no input alignments on {chrom}")
        with pysam.FastaFile(str(local)) as fa:
            ref = fa.fetch(chrom).upper()
        if len(ref) != size:
            raise ValueError(f"Incomplete native sequence on {chrom}")

        def call(path, erc):
            java = (
                f"-Xmx{heap_gib}g -XX:ActiveProcessorCount={threads} -XX:+UseSerialGC "
                f"-XX:-UsePerfData -Djava.io.tmpdir={tmp} -Duser.home={work}"
            )
            mode = (
                ["-ERC", "GVCF"] if erc else ["--standard-min-confidence-threshold-for-calling", "30.0"]
            )
            cmd(
                "gatk",
                "--java-options",
                java,
                "HaplotypeCaller",
                "-R",
                local,
                "-I",
                bam,
                "-L",
                bed,
                "-O",
                path,
                "--tmp-dir",
                tmp,
                "--sample-ploidy",
                2,
                *mode,
                "--max-reads-per-alignment-start",
                0,
                "--native-pair-hmm-threads",
                threads,
                "--create-output-variant-index",
                "false",
            )
            cmd("bcftools", "index", "--threads", threads - 1, "--tbi", hc._required(path))
            _verify(path, sample, chrom, size)
            with pysam.TabixFile(str(path)) as v:
                if not any(
                    line.startswith("##GATKCommandLine=<ID=HaplotypeCaller,")
                    and re.search(r'Version="?4\.7\.0\.0"?(?:,|>)', line)
                    for line in v.header
                ):
                    raise ValueError("Expected GATK HaplotypeCaller 4.7.0.0 provenance")

        old_direct = out.parent / f"hc{threads}" / "direct"
        reuse_direct = (heap_gib == 64 and not (out / "direct").exists() and old_direct.is_dir())

        def stage(name, raw_name, result_name, builder):
            final = out / name
            expected = frozen
            if name == "direct" and reuse_direct:
                if old_direct.resolve() != old_direct or not (old_direct / "stage.json").is_file():
                    raise ValueError("Invalid original direct checkpoint")
                # Only the confidence pass needs to run again. Verify the old
                # direct pass under exactly the original identity and inputs.
                final = old_direct
                expected = dict(frozen, code=dict(frozen["code"]))
                del expected["java_heap_gib"]
                source = Path(__file__).with_name("original_caller.ref")
                expected["code"]["gatk_call.py"] = hashlib.sha256(source.read_bytes()).hexdigest()
                print("Reusing original direct checkpoint after validation", final, flush=True)
            if final.is_symlink():
                raise ValueError(f"Invalid checkpoint directory {final}")
            raw, result = final / raw_name, final / result_name
            files = [raw_name, raw_name + ".tbi", result_name, result_name + ".tbi"]
            if name == "direct" and reuse_direct and not final.exists():
                raise ValueError("Original direct checkpoint disappeared")
            if not final.exists():
                started = time.monotonic()
                with tempfile.TemporaryDirectory(prefix=f".{name}-", dir=out) as temp:
                    folder = Path(temp)
                    metrics = builder(folder / raw_name, folder / result_name)
                    cmd("bcftools", "index", "--threads", threads - 1, "--tbi", folder / result_name)
                    _verify(folder / result_name, sample, chrom, size)
                    if stamps != {str(p): _stamp(p) for p in inputs}:
                        raise ValueError("Input changed during calling")
                    metrics["seconds"] = round(time.monotonic() - started, 3)
                    receipt = dict(
                        identity=frozen,
                        metrics=metrics,
                        products={k: _stamp(folder / k) for k in files},
                    )
                    (folder / "stage.json").write_text(json.dumps(receipt, sort_keys=True) + "\n")
                    folder.rename(final)
            saved = json.loads((final / "stage.json").read_text())
            if (
                saved["identity"] != expected
                or saved["products"] != {k: _stamp(final / k) for k in files}
                or any((final / k).is_symlink() for k in files)
            ):
                raise ValueError(f"Incompatible or modified call stage {final}")
            for path in (raw, result):
                _verify(path, sample, chrom, size)
            return raw, result, saved["metrics"]

        def direct(raw, result):
            call(raw, False)
            bcf, normal = work / "normalized.bcf", work / "normalized.vcf.gz"
            cmd(
                "bcftools",
                "norm",
                "--fasta-ref",
                local,
                "--check-ref",
                "e",
                "--threads",
                threads - 1,
                "-Ob",
                "-o",
                bcf,
                raw,
            )
            cmd("bcftools", "sort", "-T", tmp / "sort", "-Oz", "-o", normal, hc._required(bcf))
            cmd("bcftools", "index", "--threads", threads - 1, "--tbi", normal)
            stats = _master(normal, result, sample, chrom, ref)
            n = int(cmd("bcftools", "index", "-n", raw, capture=True).strip())
            if n != stats["records"]:
                raise ValueError("Record count changed during normalization")
            bcf.unlink()
            _index(normal).unlink()
            normal.unlink()
            return stats

        raw, vcf, counts = stage("direct", "raw.vcf.gz", "master.vcf.gz", direct)

        def confidence(erc, result):
            call(erc, True)
            return _blocks(erc, raw, vcf, result, sample, chrom, contigs, ref)

        erc, gvcf, blocks = stage("confidence", "raw.g.vcf.gz", "reference.g.vcf.gz", confidence)
        return dict(
            input_stats=stamps,
            vcf=str(vcf),
            gvcf=str(gvcf),
            raw_vcf=str(raw),
            raw_gvcf=str(erc),
            vcf_index=str(_index(vcf)),
            gvcf_index=str(_index(gvcf)),
            summary=dict(sample=sample, chrom=chrom, length=size, direct=counts, confidence=blocks,
                         java_heap_gib=heap_gib, direct_java_heap_gib=16 if reuse_direct else heap_gib),
        )
