#!/usr/bin/env python3
"""Call one native human or chimp autosome with GATK 4.7.0.0 at full depth.

Genotypes come from the direct pass. The ERC pass supplies only nonconflicting
reference blocks for phasing. Run in a separate directory per donor and autosome.
Requires pysam, samtools, bcftools and gatk on the executing node.
"""
import argparse
from collections import Counter, namedtuple
import fcntl
import math
import shutil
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

_PHASE = {"PGT", "PID", "PS", "PHS", "HP", "PQ"}
_DNA = re.compile("[ACGT]+")
_VERSION = "4.7.0.0"
_COLS = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"
_EXCLUSION = (
    '##FILTER=<ID=TetExcluded,Description="Outside simple-call scope or failed Tet single-sample QC">'
)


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


def reference_manifest(path, contigs):
    """Read the reference preparation output and check contig roles."""
    data = json.loads(_required(path).read_text())
    if not isinstance(data, dict) or not isinstance(data.get('species'), str):
        raise ValueError('Reference manifest must be an object with a species name')
    if data.get('lengths') != contigs:
        raise ValueError('Reference manifest and FASTA sequence dictionaries differ')
    nuclear, autosomes = data.get('nuclear_contigs'), data.get('autosomes')
    if (
        not isinstance(nuclear, list)
        or not isinstance(autosomes, list)
        or not nuclear
        or not autosomes
        or any(not isinstance(c, str) for c in nuclear + autosomes)
        or len(nuclear) != len(set(nuclear))
        or len(autosomes) != len(set(autosomes))
    ):
        raise ValueError('Manifest needs unique nuclear_contigs and autosomes lists')
    x, y, mt = (data.get(k) for k in ('x_contig', 'y_contig', 'mt_contig'))
    if any(not isinstance(c, str) or c not in contigs for c in (x, y)) or (
        mt is not None and (not isinstance(mt, str) or mt not in contigs)
    ):
        raise ValueError('Manifest X/Y and any declared mitochondrial contig must exist in FASTA')
    if len({x, y, mt}) != 3 or set(nuclear) != set(autosomes) | {x, y}:
        raise ValueError('Nuclear roles must be disjoint autosomes, X and Y')
    if set(autosomes) & {x, y, mt} or mt in nuclear or set(nuclear) - set(contigs):
        raise ValueError('Overlapping or missing nuclear/mitochondrial contig roles')
    if [c for c in contigs if c in set(nuclear)] != nuclear:
        raise ValueError('nuclear_contigs must follow FASTA sequence order')
    par = data.get('par_intervals')
    if not isinstance(par, dict) or set(par) != {x, y}:
        raise ValueError('Manifest PAR intervals must explicitly cover X and Y')
    for chrom, intervals in par.items():
        if not isinstance(intervals, list):
            raise ValueError(f'PAR intervals must be an explicit list for {chrom}')
        previous = -1
        for interval in intervals:
            if (
                not isinstance(interval, list)
                or len(interval) != 2
                or any(type(v) is not int for v in interval)
            ):
                raise ValueError(f'PAR must use integer zero-based half-open intervals: {chrom}')
            start, end = interval
            if not 0 <= start < end <= contigs[chrom] or start < previous:
                raise ValueError(
                    f'Unsorted, overlapping or out-of-bounds PAR interval: {chrom}:{interval}'
                )
            previous = end
    return data


def with_overlap(source):
    """Flag every record touching another WGS REF span without buffering a whole chromosome."""
    it = iter(source)

    def entry(s):
        f = s.split('\t')
        p = int(f[1]) - 1
        end = p + len(f[3])
        if '<' in f[4]:
            match = re.search(r'(?:^|;)END=(\d+)(?:;|$)', f[7])
            if match:
                end = max(end, int(match[1]))
        return p, end, f

    current = next(it, None)
    if current is None:
        return
    p, e, f = entry(current)
    prior_end = -1
    for s in it:
        q, qe, g = entry(s)
        if q < p:
            raise ValueError('Unsorted source VCF')
        yield f, (prior_end > p or q < e)
        prior_end = max(prior_end, e)
        p, e, f = q, qe, g
    yield f, prior_end > p


Variant = namedtuple("Variant", "pos end alleles gt")


def variant(fields, sample):
    pos = int(fields[1]) - 1
    alleles = (fields[3].upper(), *fields[4].upper().split(','))
    fmt = dict(zip(fields[8].split(":"), fields[sample].split(":")))
    tokens = re.split(r"[|/]", fmt.get("GT", "."))
    gt = tuple(map(int, tokens)) if len(tokens) == 2 and all(t.isdigit() for t in tokens) else None
    if gt and max(gt) >= len(alleles):
        raise ValueError("Out-of-range GT allele index")
    return Variant(pos, pos + len(alleles[0]), alleles, gt)


def _kind(v):
    if len(v.alleles) != 2 or not all(_DNA.fullmatch(a) for a in v.alleles):
        return None
    ref, alt = v.alleles
    if ref == alt or min(len(ref), len(alt)) != 1:
        return None
    if len(ref) == len(alt):
        return 'snp'
    anchored = ref[0] == alt[0] or (v.pos == 0 and ref[-1] == alt[-1])
    return 'indel' if anchored and abs(len(ref) - len(alt)) <= 49 else None


def gatk_filter(f, fmt, kind):
    """Fixed single-sample QC from the full-depth Barney benchmark."""
    if f[6] not in ('.', 'PASS'):
        return 'FILTER'
    if f[5] == '.' or not math.isfinite(float(f[5])) or float(f[5]) < 30:
        return 'QUAL'
    if not fmt.get('GQ', '').isdigit() or int(fmt['GQ']) < 20:
        return 'GQ'
    info = dict(t.split('=', 1) for t in f[7].split(';') if '=' in t)
    limits = (
        (
            ('QD', 2, None),
            ('FS', None, 60),
            ('SOR', None, 3),
            ('MQ', 40, None),
            ('MQRankSum', -12.5, None),
            ('ReadPosRankSum', -8, None),
        )
        if kind == 'snp'
        else (('QD', 2, None), ('FS', None, 200), ('ReadPosRankSum', -20, None))
    )
    for key, low, high in limits:
        if info.get(key, '.') == '.':
            if key.endswith('RankSum'):
                continue
            return 'missing_' + key
        x = float(info[key])
        if not math.isfinite(x) or (low is not None and x < low) or (high is not None and x > high):
            return key
    return None


def _stamp(path):
    s = _required(path).stat()
    return [s.st_size, s.st_mtime_ns]


def _index(path):
    return Path(str(path) + ".tbi")


def _verify(path, sample, chrom, size):
    """Check native dictionary, exact sample, indexed data and BGZF EOF."""
    import pysam

    _required(_index(path))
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
    """Compute or resume one autosome in its dedicated task directory."""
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
    source = Path(__file__)
    code = {source.name: hashlib.sha256(source.read_bytes()).hexdigest()}
    heap_gib = 64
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
        local, contigs = _reference(fasta, work)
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
        _check_header(cmd("samtools", "view", "-H", bam, capture=True), contigs, sample)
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
            cmd("bcftools", "index", "--threads", threads - 1, "--tbi", _required(path))
            _verify(path, sample, chrom, size)
            with pysam.TabixFile(str(path)) as v:
                if not any(
                    line.startswith("##GATKCommandLine=<ID=HaplotypeCaller,")
                    and re.search(r'Version="?4\.7\.0\.0"?(?:,|>)', line)
                    for line in v.header
                ):
                    raise ValueError("Expected GATK HaplotypeCaller 4.7.0.0 provenance")

        def stage(name, raw_name, result_name, builder):
            final = out / name
            if final.is_symlink():
                raise ValueError(f"Invalid checkpoint directory {final}")
            raw, result = final / raw_name, final / result_name
            files = [raw_name, raw_name + ".tbi", result_name, result_name + ".tbi"]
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
                saved["identity"] != frozen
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
            cmd("bcftools", "sort", "-T", tmp / "sort", "-Oz", "-o", normal, _required(bcf))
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
                         java_heap_gib=heap_gib, direct_java_heap_gib=heap_gib),
        )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--donor", "--sample", required=True, help="Single BAM sample ID")
    parser.add_argument("--chrom", required=True, help="Native autosome")
    parser.add_argument("--bam", type=Path, required=True, help="Coordinate-sorted BAM with .bam.bai")
    parser.add_argument("--reference", type=Path, required=True, help="Native FASTA with .fai")
    parser.add_argument("--reference-manifest", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True, help="Dedicated staging directory")
    parser.add_argument("--threads", type=int, default=int(os.getenv("SLURM_CPUS_PER_TASK", "8")))
    args = parser.parse_args()
    try:
        if args.threads < 1 or args.threads > int(os.getenv("SLURM_CPUS_PER_TASK", str(args.threads))):
            raise ValueError("Check the CPU allocation against --threads")
        mem = int(os.getenv("SLURM_MEM_PER_NODE", "0"))
        if mem and mem < 96 * 1024:
            raise ValueError("Request 96G per node for the 64 GiB Java heap")
        info = json.loads(args.reference_manifest.read_text())
        row = dict(
            donor=args.donor,
            policy="STAGE_GATK_FULL",
            species=info["species"],
            native_autosomes=",".join(info["autosomes"]),
            version=info.get("version", info.get("assembly")),
            input_donor_bam=str(args.bam),
            input_bam_index=str(args.bam) + ".bai",
            native_fasta=str(args.reference),
            reference_manifest=str(args.reference_manifest),
        )
        production = Path("/mnt/beegfs/genomes_annotations/Tet_panel_Phasing/production")
        if args.out.is_symlink() or args.out.resolve().is_relative_to(production.resolve()):
            raise ValueError("Use a separate staging directory outside production")
        args.out.mkdir(parents=True, exist_ok=True)
        with (args.out / ".call.lock").open("a") as lock:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
            result = run(row, args.chrom, args.out, args.threads)
        print(json.dumps(result, sort_keys=True, allow_nan=False))
    except (OSError, ValueError, TypeError, KeyError, ImportError, subprocess.CalledProcessError) as exc:
        parser.exit(1, f"{args.donor} {args.chrom} call failed — {exc}\n")


if __name__ == "__main__":
    main()
