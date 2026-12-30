"""Immutable autosomal VCF products and explicit retained-contig routing.

The source caller records are never normalized, filtered or re-genotyped here.
Only phase FORMAT values change. Each completed product is independently read
back through its index and compared with the unchanged caller records.
"""

from collections import Counter, defaultdict
from copy import deepcopy
from itertools import groupby, zip_longest
from pathlib import Path
import gzip
import hashlib
import json
import os
import re
import tempfile

PHASE_FIELDS = {"PS", "PHS", "PGT", "PID", "HP", "PQ"}
PS_HEADER = '##FORMAT=<ID=PS,Number=1,Type=Integer,Description="Leftmost assigned heterozygote of this phase component">\n'
PHS_HEADER = '##FORMAT=<ID=PHS,Number=1,Type=String,Description="Input source provenance; relationships are recorded in the integration audit">\n'
SCHEMA = "final_panel_autosomal_product_v1"


def require(ok, message):
    if not ok:
        raise ValueError(message)


def _open(path):
    p = Path(path)
    return gzip.open(p, "rt") if p.suffix in (".gz", ".bgz") else p.open()


def _header(path, donor):
    meta = []
    with _open(path) as fh:
        for line in fh:
            if line.startswith("##"):
                meta.append(line)
            elif line.startswith("#CHROM\t"):
                require(
                    line.rstrip("\r\n").split("\t")
                    == ["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT", donor],
                    f"Wrong single-sample VCF header: {path}",
                )
                require(meta and meta[0].startswith("##fileformat=VCFv"), f"Missing VCF version: {path}")
                return meta, line
            else:
                break
    raise ValueError(f"Invalid VCF header: {path}")


def _rows(path, chrom=None):
    last = 0
    with _open(path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            row = line.rstrip("\r\n").split("\t")
            require(len(row) == 10, f"Expected single-sample VCF record: {path}")
            pos = int(row[1])
            require(
                pos > 0 and (chrom is None or row[0] == chrom),
                f"Wrong contig/coordinate in {path}: {row[:2]}",
            )
            if chrom is not None:
                require(pos >= last, f"Unsorted chromosome shard: {path}")
            last = pos
            yield row


def _fmt(row):
    keys, values = row[8].split(":"), row[9].split(":")
    require(
        len(keys) == len(set(keys)) and len(values) <= len(keys) and "GT" in keys,
        f"Invalid FORMAT at {row[:2]}",
    )
    return dict(zip(keys, values + ["."] * (len(keys) - len(values))))


def _key(row):
    return int(row[1]), row[3].upper(), row[4].upper()


def _gt(gt):
    parts = re.split(r"[/|]", gt)
    require(parts and all(p == "." or p.isdigit() for p in parts), f"Invalid GT: {gt}")
    return tuple(sorted(parts))


def _immutable(row):
    f = _fmt(row)
    keep = [(k, v) for k, v in f.items() if k not in PHASE_FIELDS and k != "GT"]
    return json.dumps([row[:8], _gt(f["GT"]), keep], separators=(",", ":")).encode() + b"\n"


def _hash_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def _file(path):
    p = Path(path).resolve()
    return dict(path=str(p), bytes=p.stat().st_size, sha256=_hash_file(p))


def _save(path, obj):
    path = Path(path)
    require(not path.exists(), f"Refusing to overwrite product: {path}")
    path.write_text(json.dumps(obj, sort_keys=True, indent=2) + "\n")


def _outdir(path, inputs):
    out = Path(path).resolve()
    production = Path("/mnt/beegfs/genomes_annotations/Tet_panel_Phasing").resolve()
    require(
        out != production and production not in out.parents,
        "Production inputs are read-only; choose a new staging directory",
    )
    for raw in inputs:
        if not raw:
            continue
        source = Path(raw).resolve()
        require(
            out != source and source not in out.parents, f"Output must not be inside an input file: {out}"
        )
    out.mkdir(parents=True, exist_ok=True)
    for name in ("candidate.vcf.gz", "candidate.vcf.gz.csi", "receipt.json", "source_map.json"):
        require(not (out / name).exists(), f"Refusing to overwrite product: {out / name}")
    return out


def _check_reads(assignments, eligible, read_map):
    groups = defaultdict(list)
    for key, value in (read_map or {}).items():
        if key in eligible:
            groups[value[0]].append(key)
    for ps, keys in groups.items():
        require(all(k in assignments for k in keys), f"Read phase sites lost in {ps}")
        require(
            len({assignments[k][0] for k in keys}) == 1,
            f"Read component split in {ps}; supply arm-qualified read PS after masks",
        )
        require(
            len({read_map[k][1] ^ assignments[k][1] for k in keys}) == 1,
            f"Read internal parity changed in {ps}",
        )
    return dict(read_components_checked=len(groups), read_sites_checked=sum(map(len, groups.values())))


def _index_and_audit(path, donor, chroms, expected=None):
    import pysam

    pysam.tabix_index(str(path), preset="vcf", force=False, csi=True, min_shift=14)
    index = Path(str(path) + ".csi")
    require(index.is_file() and index.stat().st_size > 0, f"Index missing: {path}")
    counts, record_hashes, invariant_hashes = {}, {}, {}
    with pysam.TabixFile(str(path), index=str(index)) as tab:
        require(set(tab.contigs) <= set(chroms), f"Unexpected indexed contigs in {path}")
        for chrom in chroms:
            h, invariant, count, previous = hashlib.sha256(), hashlib.sha256(), 0, 0
            for line in tab.fetch(chrom) if chrom in tab.contigs else ():
                row = line.split("\t")
                require(
                    len(row) == 10 and row[0] == chrom and int(row[1]) >= previous,
                    f"Invalid index readback: {path} {chrom}",
                )
                previous = int(row[1])
                count += 1
                h.update((line + "\n").encode())
                invariant.update(_immutable(row))
            counts[chrom] = count
            record_hashes[chrom] = h.hexdigest()
            invariant_hashes[chrom] = invariant.hexdigest()
            if expected is not None:
                require(
                    count == expected[chrom]["records"]
                    and h.hexdigest() == expected[chrom]["records_sha256"]
                    and invariant.hexdigest() == expected[chrom]["immutable_sha256"],
                    f"Indexed content differs from emitted VCF: {path} {chrom}",
                )
    # Parse GT/PS with the VCF parser as well as raw tabix text.
    with pysam.VariantFile(str(path), index_filename=str(index)) as vcf:
        require(list(vcf.header.samples) == [donor], f"Sample changed on readback: {path}")
        for chrom in chroms:
            n = sum(1 for _ in vcf.fetch(chrom)) if chrom in vcf.header.contigs else 0
            require(n == counts[chrom], f"VCF/index record count mismatch: {path} {chrom}")
    return dict(
        csi=str(index), counts=counts, records_sha256=record_hashes, immutable_sha256=invariant_hashes
    )


def write_chromosome(
    spec, out_dir, assignments, eligible, read_map=None, algorithm="final_panel_integration_v1"
):
    """Write a new chromosome; keys are original master (POS, REF, ALT) tuples.

    `eligible` must already have canonical duplicates and masked positions removed.
    Optional read_map uses arm-qualified input PS identifiers, so centromere splits
    are expected before this check. Original nonphase data and GT dosage survive.
    """
    import pysam

    donor, chrom = spec["donor"], spec["chrom"]
    master = Path(spec.get("master", spec.get("master_path", ""))).resolve()
    require(master.is_file(), f"Caller VCF missing: {master}")
    require(set(assignments) <= set(eligible), "Assignment outside eligible caller genotype")
    require("\n" not in algorithm and "\r" not in algorithm, "Invalid algorithm identifier")
    read_audit = _check_reads(assignments, eligible, read_map)
    out = _outdir(out_dir, [master, spec.get("gvcf"), spec.get("reference")])
    require(
        out != master.parent and master.parent not in out.parents,
        "New product must be outside the original caller directory",
    )
    target = out / "candidate.vcf.gz"
    meta, columns = _header(master, donor)
    # Replace phase definitions consistently; retain all other original metadata.
    meta = [x for x in meta if not re.match(r"##FORMAT=<ID=(PS|PHS),", x)]
    meta += [PS_HEADER, PHS_HEADER, f"##final_panel_algorithm={algorithm}\n"]
    counter, immutable, raw, used = Counter(), hashlib.sha256(), hashlib.sha256(), set()
    with tempfile.TemporaryDirectory(prefix=".product-", dir=out) as tmp:
        candidate = Path(tmp) / "candidate.vcf.gz"
        with pysam.BGZFile(str(candidate), "wb") as fh:
            fh.write(("".join(meta) + columns).encode())
            for _, group in groupby(_rows(master, chrom), lambda r: int(r[1])):
                batch = list(group)
                for r in batch:
                    counter["records"] += 1
                    immutable.update(_immutable(r))
                    key, f = _key(r), _fmt(r)
                    old_gt = f["GT"]
                    require(
                        all(x == "." or int(x) <= len(r[4].split(",")) for x in _gt(old_gt)),
                        f"GT allele outside ALT: {r[:2]}",
                    )
                    for phase_key in PHASE_FIELDS - {"PS", "PHS"}:
                        if phase_key in f:
                            f[phase_key] = "."
                    f["GT"] = old_gt.replace("|", "/")
                    f["PS"], f["PHS"] = ".", ("UNPHASED" if key in eligible else "INELIGIBLE")
                    if key in assignments:
                        require(
                            len(batch) == 1
                            and r[6] == "PASS"
                            and _gt(old_gt) == ("0", "1")
                            and re.fullmatch("[ACGT]+", key[1])
                            and re.fullmatch("[ACGT]+", key[2])
                            and key[1] != key[2]
                            and key not in used,
                            f"Unsafe assignment to nonunique/biallelic/PASS het: {key}",
                        )
                        ps, bit, label = assignments[key]
                        require(
                            isinstance(ps, int)
                            and not isinstance(ps, bool)
                            and 0 < ps <= key[0]
                            and bit in (0, 1)
                            and isinstance(label, str)
                            and label
                            and not any(ch in label for ch in ":\t\r\n ,"),
                            f"Invalid phase assignment: {key} {assignments[key]}",
                        )
                        f.update(GT=f"{bit}|{1-bit}", PS=str(ps), PHS=label)
                        used.add(key)
                        counter[
                            "phased_het_snp" if len(key[1]) == len(key[2]) == 1 else "phased_het_indel"
                        ] += 1
                    r[8], r[9] = ":".join(f), ":".join(f.values())
                    line = "\t".join(r) + "\n"
                    raw.update(line.encode())
                    fh.write(line.encode())
        require(used == set(assignments), "Some phase assignments do not exist in the master VCF")
        # Independent record-by-record audit cannot conceal a deletion/reordering.
        for before, after in zip_longest(_rows(master, chrom), _rows(candidate, chrom)):
            require(
                before is not None and after is not None and _immutable(before) == _immutable(after),
                f"Nonphase record or genotype changed: {chrom}",
            )
        expected = {
            chrom: dict(
                records=counter["records"],
                records_sha256=raw.hexdigest(),
                immutable_sha256=immutable.hexdigest(),
            )
        }
        validation = _index_and_audit(candidate, donor, [chrom], expected)
        os.replace(candidate, target)
        os.replace(validation["csi"], str(target) + ".csi")
    receipt = dict(
        schema=SCHEMA,
        complete=True,
        donor=donor,
        chrom=chrom,
        algorithm=algorithm,
        vcf=str(target),
        csi=str(target) + ".csi",
        master=str(master),
        gvcf=spec.get("gvcf"),
        reference=spec.get("reference"),
        records=counter["records"],
        records_sha256=raw.hexdigest(),
        immutable_sha256=immutable.hexdigest(),
        counts=dict(counter),
        phased_components=len({v[0] for v in assignments.values()}),
        genotypes_unchanged=True,
        nonphase_records_unchanged=True,
        indexed_readback=True,
        **read_audit,
        files=[_file(target), _file(str(target) + ".csi")],
    )
    _save(out / "receipt.json", receipt)
    return receipt


def _merge_headers(paths, donor):
    all_meta, seen, definitions, fileformat, columns = [], set(), {}, None, None
    for path in paths:
        meta, col = _header(path, donor)
        columns = columns or col
        require(col == columns, "Chromosome sample headers differ")
        for line in meta:
            if line.startswith("##fileformat="):
                fileformat = fileformat or line
                require(line == fileformat, "Chromosome VCF versions differ")
            match = re.match(r"##(INFO|FORMAT|FILTER|contig|ALT)=<ID=([^,>]+)", line)
            if match:
                identity = match.groups()
                require(
                    definitions.setdefault(identity, line) == line,
                    f"Incompatible chromosome header declaration: {identity}",
                )
            if line not in seen:
                seen.add(line)
                all_meta.append(line)
    require(all_meta and all_meta[0] == fileformat, "Invalid gathered VCF version header")
    return all_meta, columns


def _validate_retained(route, chrom, donor):
    """Check the recorded original sex-contig data without writing to that file."""
    import pysam

    path, csi = Path(route["vcf"]), Path(route["csi"])
    require(path.is_file() and csi.is_file(), f"Retained source missing: {chrom}")
    _header(path, donor)
    h, n = hashlib.sha256(), 0
    with pysam.TabixFile(str(path), index=str(csi)) as tab:
        for line in tab.fetch(chrom) if chrom in tab.contigs else ():
            h.update((line + "\n").encode())
            n += 1
    require(
        n == route["records"] and h.hexdigest() == route["records_sha256"],
        f"Retained original content changed: {chrom}",
    )
    return dict(chrom=chrom, records=n, records_sha256=h.hexdigest(), vcf=str(path), csi=str(csi))


def gather_donor(spec, chromosome_receipts, out_dir):
    """Gather only new autosomes and route unchanged original nonautosomal data."""
    import pysam

    donor, chroms = spec["donor"], list(spec["autosomes"])
    require(chroms and len(chroms) == len(set(chroms)), "Autosomal roster is empty or repeated")
    if isinstance(chromosome_receipts, dict):
        receipts = chromosome_receipts
    else:
        receipts = {r["chrom"]: r for r in chromosome_receipts}
        require(len(receipts) == len(chromosome_receipts), "Duplicate chromosome receipts")
    require(set(receipts) == set(chroms), f"Incomplete or extra autosomes for {donor}")
    source_map = spec.get("source_map")
    if source_map is None:
        source_path = spec.get("existing_source_map")
        require(source_path and Path(source_path).is_file(), "Need verified original contig routing")
        source_map = json.loads(Path(source_path).read_bytes())
    require(
        source_map["sample"] == donor
        and set(chroms) <= set(source_map["contigs"])
        and source_map["reference"] == spec["reference"],
        "Wrong original source map",
    )
    nuclear_order = source_map["nuclear_order"]
    require(
        len(nuclear_order) == len(set(nuclear_order)) and set(nuclear_order) == set(source_map["contigs"]),
        "Original nuclear source routing is incomplete",
    )
    # Order must match native reference header/index order, not chromosome lexical order.
    with open(spec["reference"] + ".fai") as fh:
        ref_order = [line.split("\t")[0] for line in fh]
    require(set(chroms) <= set(ref_order), "Autosomes absent from native reference")
    chroms = [c for c in ref_order if c in set(chroms)]
    paths = []
    for chrom in chroms:
        r = receipts[chrom]
        require(
            r.get("schema") == SCHEMA
            and r.get("complete") is True
            and r.get("donor") == donor
            and r.get("chrom") == chrom
            and r.get("genotypes_unchanged") is True
            and r.get("nonphase_records_unchanged") is True
            and r.get("reference") == spec["reference"],
            f"Invalid product receipt: {donor} {chrom}",
        )
        for expected in r["files"]:
            require(_file(expected["path"]) == expected, f'Changed completed product: {expected["path"]}')
        paths.append(r["vcf"])
    retained = {c: v for c, v in source_map["contigs"].items() if c not in chroms}
    retained_checks = [_validate_retained(v, c, donor) for c, v in retained.items()]
    out = _outdir(out_dir, paths + [v["vcf"] for v in retained.values()])
    target = out / "candidate.vcf.gz"
    meta, columns = _merge_headers(paths, donor)
    with tempfile.TemporaryDirectory(prefix=".gather-", dir=out) as tmp:
        candidate = Path(tmp) / "candidate.vcf.gz"
        with pysam.BGZFile(str(candidate), "wb") as fh:
            fh.write(("".join(meta) + columns).encode())
            for chrom in chroms:
                for row in _rows(receipts[chrom]["vcf"], chrom):
                    fh.write(("\t".join(row) + "\n").encode())
        validation = _index_and_audit(candidate, donor, chroms, receipts)
        os.replace(candidate, target)
        os.replace(validation["csi"], str(target) + ".csi")
    routes = deepcopy(source_map)
    routes.update(
        schema="final_panel_native_sources_v1",
        policy="FINAL_PANEL_EXISTING_CALLS",
        production_changed=False,
        note="Use each VCF only for its assigned contigs. The new VCF contains autosomes only. Original sex-contig and separate mitochondrial products remain unchanged.",
    )
    for chrom in chroms:
        routes["contigs"][chrom] = dict(
            vcf=str(target),
            csi=str(target) + ".csi",
            origin="final_panel_autosomal",
            records=receipts[chrom]["records"],
            records_sha256=receipts[chrom]["records_sha256"],
            immutable_sha256=receipts[chrom]["immutable_sha256"],
        )
    _save(out / "source_map.json", routes)
    receipt = dict(
        schema="final_panel_donor_product_v1",
        complete=True,
        donor=donor,
        vcf=str(target),
        csi=str(target) + ".csi",
        source_map=str(out / "source_map.json"),
        autosomes=chroms,
        records=sum(r["records"] for r in receipts.values()),
        counts=dict(sum((Counter(r["counts"]) for r in receipts.values()), Counter())),
        original_nonautosomal_checks=retained_checks,
        genotypes_unchanged=True,
        chromosome_receipts={
            c: dict(vcf=receipts[c]["vcf"], immutable_sha256=receipts[c]["immutable_sha256"]) for c in chroms
        },
        files=[_file(target), _file(str(target) + ".csi"), _file(out / "source_map.json")],
    )
    _save(out / "receipt.json", receipt)
    return receipt
