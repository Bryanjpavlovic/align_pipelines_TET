#!/usr/bin/env python3
"""Publish indexed nuclear BCFs from the completed native panel. No calling or phasing."""

import argparse
import csv
import fcntl
import getpass
import hashlib
import json
import os
import re
import shlex
import shutil
import subprocess
import sys
import tempfile
import zipfile
from contextlib import ExitStack
from functools import lru_cache
from itertools import zip_longest
from pathlib import Path

SOURCE = Path("/mnt/beegfs/home/b/WGS_Phasing_Finalization/final_panel_20261228")
DEST = Path("/mnt/beegfs/genomes_annotations/Tetraploid_Donor_LinePhased")
ARCHIVE = "Tet_Final_Phase_Panel_Results.zip"
REBUILT = "reintegrate_existing_gatk_autosomes"


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def checksum(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(4 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def read_panel(archive):
    with zipfile.ZipFile(archive) as z:
        panel = json.loads(z.read("panel_manifest.json"))
    require(
        panel["schema"] == "tet_final_phase_panel_v1" and panel["integrity"] == "verified",
        "Expected a verified native panel",
    )
    donors = panel["donors"]
    retained = {"H1", "H9", "KOLF", "JOS3C1", "Chinobo", "CongoA4B"}
    require(
        len(donors) == 28
        and {d for d, spec in donors.items() if spec["action"] != REBUILT} == retained
        and sum(len(spec["contigs"]) for spec in donors.values()) == 671,
        "Incomplete panel",
    )
    for d, spec in donors.items():
        routes = spec["contigs"]
        require(
            re.fullmatch("[A-Za-z0-9_-]+", d)
            and spec["scope"] == "native_nuclear_only"
            and spec["separate_mt"] not in routes
            and spec["genotypes_unchanged"],
            f"Invalid scope for {d}",
        )
        auto = {c for c, r in routes.items() if r["origin"] == "final_panel_autosomal"}
        if d in retained:
            require(not auto, f"Unexpected rebuilt contig for {d}")
        else:
            n, x, y = {"chimp": (23, "CM054457.2", "CM054458.2"), "human": (22, "chrX", "chrY")}[
                spec["species"]
            ]
            require(
                len(auto) == n and set(routes) - auto in ({x}, {x, y}) and not auto.intersection({x, y}),
                f"Unexpected autosomal or sex routing for {d}",
            )
        for c, r in routes.items():
            require(
                r["origin"] in ("production", "final_panel_autosomal")
                and r["records"] >= 0
                and r["vcf"] == spec["primary_vcf" if c in auto else "original_vcf"]
                and r["csi"] == r["vcf"] + ".csi",
                f"Invalid source for {d} {c}",
            )
    return panel


FINAL_SCHEMA = "tet_native_bcf_v2"
DV40 = "preliminary_40x"
DV40_COUNTS = {"C40280": 10332177, "C8861": 9173627, "C3649": 6643609}
DV40_SCHEMA = "tet_preliminary_dv40_bcf_v1"
DV40_README = """# Preliminary 40× DeepVariant comparison

Only C40280, C8861 and C3649. Each file contains 23 native chimpanzee autosomes.
Genotyping used a 40× template sampling target. Local depth varies.
Physical phasing used full-depth read evidence with population support, without parents or Hi-C.
Use these BCFs only for local comparisons. Use the parent directory for the final calls.
Never combine phase-set IDs across versions. Compare variants by reference, position and alleles.

    bcftools view -r CM054434.2:1000000-1100000 bcf/C8861.dv40.autosomes.bcf
    sha256sum -c SHA256SUMS

panel.tsv and manifest.json route only this comparison. sources.json lists the original VCFs,
sampling fractions and per-contig stream hashes from the passing December 17, 2026 audit.
"""


def comparison_panel(source, final):
    """Bind the archived 40× VCFs to the published native chimp reference only."""
    require(
        source["target_x"] == 40 and source["donors"].keys() == DV40_COUNTS.keys(),
        "Unexpected 40x comparison set",
    )
    require(final["schema"] == FINAL_SCHEMA, "Expected a published final panel")
    donors = {}
    for d, old in source["donors"].items():
        base = final["donors"][d]
        ref = base["reference"]
        autosomes = {c for c, r in base["contigs"].items() if r["origin"] == "final_panel_autosomal"}
        require(
            base["species"] == "chimp"
            and base["action"] == REBUILT
            and ref == old["reference"]
            and set(old["contigs"]) == autosomes
            and len(autosomes) == 23,
            f"Wrong 40x dictionary for {d}",
        )
        vcf = old["vcf"]
        require(
            Path(vcf).is_absolute()
            and sum(r["records"] for r in old["contigs"].values()) == old["records"] == DV40_COUNTS[d],
            f"Wrong 40x counts for {d}",
        )
        routes = {c: dict(r, vcf=vcf, csi=vcf + ".csi", origin=DV40) for c, r in old["contigs"].items()}
        binding = dict(
            sample=d,
            reference=ref,
            contigs=routes,
            reference_manifest=base["reference_manifest"],
            reference_manifest_sha256=base["reference_manifest_sha256"],
        )
        donors[d] = dict(species="chimp", action=DV40, reference=ref, contigs=routes, source_map=binding)
    return dict(
        donors=donors,
        algorithm="DeepVariant 40x target, full-depth read and population phase",
        scope="preliminary native chimp autosomes only",
        accuracy="Preliminary local comparison only",
    )


def groups(spec):
    return {"dv40.autosomes" if spec["action"] == DV40 else "nuclear": spec["contigs"]}


@lru_cache(maxsize=128)
def phase_indices(fmt):
    parts = fmt.split(":")
    # Unphased and haploid records can omit either phase annotation.
    return (parts.index("GT"), *(parts.index(k) if k in parts else -1 for k in ("PS", "PHS")))


def phase(line):
    _, fmt, sample = line.rstrip("\n").rsplit("\t", 2)
    fields = sample.split(":")
    # VCF permits omission of trailing missing FORMAT values.
    return tuple(fields[i] if 0 <= i < len(fields) else "." for i in phase_indices(fmt))


def merged_header(donor, sources, order, routes, lengths, reference):
    """Give routed records one dictionary, keeping conflicting caller fields distinct."""
    import pysam

    header = pysam.VariantHeader()
    header.add_line("##reference=" + reference)
    for chrom in order:
        header.contigs.add(chrom, length=lengths[chrom], tetOrigin=routes[chrom]["origin"])
    header.add_sample(donor)

    # Header indices are local to each VCF. Resolve fields by section and name only.
    definitions = []
    reserved = set()
    for origin, src in sources.items():
        for record in src.header.records:
            section = record.key
            if section == "final_panel_algorithm" and origin == "final_panel_autosomal":
                header.add_line(str(record).rstrip())
            if section not in {"INFO", "FORMAT", "FILTER", "ALT"}:
                continue
            attrs = dict(record.items())
            name = attrs["ID"]
            if (section, name) == ("FILTER", "PASS"):
                continue  # Provided by VariantHeader.
            reserved.add(name)
            definitions.append((origin, section, name, attrs, str(record).rstrip()))

    aliases = {origin: {} for origin in sources}
    seen = {}
    protected = {"GT", "PS", "PHS", "PGT", "PID", "HP", "PQ"}
    shared_phase = {
        "PS": ("Integer", "Phase set within this sample and contig"),
        "PHS": ("String", "Phase evidence or unphased status as recorded by the source"),
    }
    for origin, section, name, attrs, line in definitions:
        key = section, name
        signature = (attrs.get("Number"), attrs.get("Type"))
        if len(sources) > 1 and section == "FORMAT" and name in shared_phase:
            kind, description = shared_phase[name]
            require(signature == ("1", kind), f"Incompatible FORMAT/{name} definition for {donor}")
            line = f'##FORMAT=<ID={name},Number=1,Type={kind},Description="{description}">'
        if section == "FILTER":
            signature = attrs.get("Description")
        if key in seen:
            if seen[key] == signature:
                continue
            require(
                origin == "production"
                and not (section == "FORMAT" and name in protected)
                and key != ("INFO", "END"),
                f"Incompatible {section}/{name} definitions for {donor}",
            )
            alias = "PROD_" + name
            suffix = 2
            while alias in reserved:
                alias = f"PROD_{name}_{suffix}"
                suffix += 1
            reserved.add(alias)
            aliases[origin].setdefault(section, {})[name] = alias
            line, substitutions = re.subn(
                r"([<,]ID=)" + re.escape(name) + r"(?=[,>])", lambda m: m[1] + alias, line, count=1
            )
            require(substitutions == 1, f"Could not rename {section}/{name}")
        else:
            seen[key] = signature
        header.add_line(line)
    return header, aliases


def rename_fields(line, aliases):
    """Rename keys only. Preserve the original sample, allele order and numeric text."""
    if not aliases:
        return line
    fields = line.split("\t")
    for section, names in aliases.items():
        if section == "INFO":
            items = []
            for item in fields[7].split(";"):
                key, sep, value = item.partition("=")
                items.append(names.get(key, key) + sep + value)
            fields[7] = ";".join(items)
        else:
            column, sep = (8, ":") if section == "FORMAT" else (6, ";")
            fields[column] = sep.join(names.get(k, k) for k in fields[column].split(sep))
    return "\t".join(fields)


def encode(donor, routes, lengths, output, reference):
    """Stream original rows under a reconciled header, then verify every indexed record."""
    import pysam
    import pysam.bcftools

    order = [c for c in lengths if c in routes]
    require(set(order) == set(routes), f"Missing reference contig for {donor}")
    original, decoded, headers, sources, raw_sources = {}, {}, {}, {}, {}
    with ExitStack() as stack:
        # Resolve the new autosomal definitions first, irrespective of input JSON order.
        for origin in sorted(
            {r["origin"] for r in routes.values()}, key=lambda x: x != "final_panel_autosomal"
        ):
            ((vcf, csi),) = {(r["vcf"], r["csi"]) for r in routes.values() if r["origin"] == origin}
            src = stack.enter_context(pysam.VariantFile(vcf, index_filename=csi))
            require(list(src.header.samples) == [donor], f"Wrong sample in {vcf}")
            sources[origin] = src
            raw_sources[origin] = stack.enter_context(pysam.TabixFile(vcf, index=csi))
            # Preserve the complete original declarations, descriptions and command lines.
            headers[origin] = list(raw_sources[origin].header)
        header, aliases = merged_header(donor, sources, order, routes, lengths, reference)
        # Feed the original text directly to HTSlib to avoid rounding floats, rewriting GT
        # or using numeric tag/contig IDs from the wrong dictionary. No intermediate VCF.
        encoder = (
            "import sys, pysam.bcftools as b; "
            'b.view("--no-version", "-Ob", "-o", sys.argv[1], "-", catch_stdout=False)'
        )
        with subprocess.Popen(
            [sys.executable, "-B", "-c", encoder, str(output)], stdin=subprocess.PIPE, bufsize=1 << 20
        ) as writer:
            writer.stdin.write(str(header).encode())
            for c in order:
                route = routes[c]
                origin = route["origin"]
                src, text = sources[origin], raw_sources[origin]
                require(
                    c in src.header.contigs and src.header.contigs[c].length in (None, lengths[c]),
                    f"Invalid source dictionary for {donor} {c}",
                )
                raw, canonical, n = hashlib.sha256(), hashlib.sha256(), 0
                lines = text.fetch(c) if c in text.contigs else ()
                for line, rec in zip_longest(lines, src.fetch(c)):
                    if line is None or rec is None or rec.contig != c or not 1 <= rec.pos <= lengths[c]:
                        raise ValueError(f"Invalid record or CSI for {donor} {c}")
                    raw.update((line + "\n").encode())
                    parsed = str(rec)
                    if phase(line) != phase(parsed):
                        raise ValueError(f"Phase changed during parsing at {donor} {c} {rec.pos}")
                    canonical.update(parsed.encode())
                    writer.stdin.write((rename_fields(line, aliases[origin]) + "\n").encode())
                    n += 1
                require(
                    n == route["records"] and raw.hexdigest() == route["records_sha256"],
                    f"Source differs from the panel receipt for {donor} {c}",
                )
                original[c] = canonical.hexdigest()
            writer.stdin.close()
            require(writer.wait() == 0, f"BCF encoding failed for {donor}")
    pysam.bcftools.index("--csi", str(output))
    with pysam.VariantFile(str(output)) as check:
        require(
            list(check.header.samples) == [donor]
            and list(check.header.contigs) == order
            and all(check.header.contigs[c].length == lengths[c] for c in order),
            f"Wrong BCF sample or dictionary for {donor}",
        )
        for c in order:
            reverse = {
                section: {dst: src for src, dst in fields.items()}
                for section, fields in aliases[routes[c]["origin"]].items()
            }
            seen, n = hashlib.sha256(), 0
            restored = hashlib.sha256() if reverse else seen
            for rec in check.fetch(c):
                line = str(rec)
                seen.update(line.encode())
                if reverse:
                    restored.update(rename_fields(line, reverse).encode())
                n += 1
            require(
                n == routes[c]["records"] and restored.hexdigest() == original[c],
                f"BCF round trip differs for {donor} {c}",
            )
            decoded[c] = seen.hexdigest()
    return decoded, headers, aliases


def convert(work, donor, spec):
    import pysam

    source = spec["source_map"]
    if isinstance(source, str):
        source = json.loads(Path(source).read_bytes())
    require(
        source["sample"] == donor
        and source["reference"] == spec["reference"]
        and source["contigs"] == spec["contigs"],
        f"Source map mismatch for {donor}",
    )
    native = Path(source["reference_manifest"]).read_bytes()
    fingerprint = hashlib.sha256(native).hexdigest()
    require(fingerprint == source["reference_manifest_sha256"], f"Native dictionary changed for {donor}")
    native = json.loads(native)
    with open(spec["reference"] + ".fai") as f:
        lengths = {s[0]: int(s[1]) for s in map(str.split, f)}
    require(
        (spec["action"] == DV40 or [c for c in lengths if c in spec["contigs"]] == source["nuclear_order"])
        and all(lengths[c] == int(native["lengths"][c]) for c in spec["contigs"]),
        f"FASTA index differs from the native dictionary for {donor}",
    )
    routes, files = {}, {}
    with tempfile.TemporaryDirectory(dir=work) as tmp:
        ((role, subset),) = groups(spec).items()
        out = Path(tmp) / f"{donor}.{role}.bcf"
        decoded, headers, aliases = encode(donor, subset, lengths, out, spec["reference"])
        for c, digest in decoded.items():
            r = subset[c]
            routes[c] = dict(
                role=(
                    role
                    if spec["action"] != REBUILT
                    else ("autosomes" if r["origin"] == "final_panel_autosomal" else "sex")
                ),
                bcf="bcf/" + out.name,
                csi="bcf/" + out.name + ".csi",
                records=r["records"],
                origin=r["origin"],
                length=lengths[c],
                source_records_sha256=r["records_sha256"],
                decoded_sha256=digest,
            )
        for path in Path(tmp).iterdir():
            rel = "bcf/" + path.name
            files[rel] = dict(bytes=path.stat().st_size, sha256=checksum(path))
            os.replace(path, work / "pending" / rel)
        record = dict(
            schema=DV40_SCHEMA if spec["action"] == DV40 else FINAL_SCHEMA,
            source_headers=headers,
            field_aliases=aliases,
            contigs=routes,
            action=spec["action"],
            species=spec["species"],
            reference=spec["reference"],
            reference_manifest=source["reference_manifest"],
            reference_manifest_sha256=fingerprint,
            files=files,
            pysam=pysam.__version__,
        )
        receipt = Path(tmp) / "receipt.json"
        receipt.write_text(json.dumps(record))
        os.replace(receipt, work / (donor + ".json"))
    print(donor, "verified", len(routes), "contigs")


def single_file(donor, rec, schema):
    if rec.get("schema") != schema or (rec["action"] == DV40) != (schema == DV40_SCHEMA):
        return False
    role = "dv40.autosomes" if schema == DV40_SCHEMA else "nuclear"
    bcf = f"bcf/{donor}.{role}.bcf"
    return (
        set(rec["files"]) == {bcf, bcf + ".csi"}
        and bool(rec["contigs"])
        and all(r["bcf"] == bcf and r["csi"] == bcf + ".csi" for r in rec["contigs"].values())
    )


def completed(work, donor):
    receipt = work / (donor + ".json")
    if not receipt.is_file():
        return False
    rec = json.loads(receipt.read_bytes())
    if not single_file(donor, rec, DV40_SCHEMA if rec.get("action") == DV40 else FINAL_SCHEMA):
        return False
    for rel, info in rec["files"].items():
        path = work / "pending" / rel
        if not path.is_file() or path.stat().st_size != info["bytes"]:
            return False
    return True


README = """# Native nuclear phase panel

Look up donor and contig in panel.tsv or manifest.json (donors → donor → contigs → native contig).
BCF and CSI paths are relative to this directory. Each BCF has a single sample.
Use bcf/<donor>.nuclear.bcf and its matching .bcf.csi for each of the 28 donors.
Only assigned native nuclear contigs are included, in reference order.
For rebuilt donors the final autosomes and original X and Y where present share one file.
The origin column identifies the source of each chromosome. The donor entry in manifest.json
preserves source_headers and lists any conflicting production tags renamed under field_aliases.
The optional preliminary_40x/ directory has its own manifest and three autosome-only controls.

    bcftools view -r chr1:1000000-1100000 bcf/H20961.nuclear.bcf

Use the GT phase separator and PS within one donor, chromosome and file.
PHS records evidence provenance. Phase order alone does not identify a parent.
Unphased genotypes remain present. An absent call cannot establish reference status.

The results ZIP preserves all original VCF routes, special-product locations and QC.
Reference FASTAs, caller gVCFs, mitochondrial products and assembly FASTAs stay external.
To check this release on a compute node, run `sha256sum -c SHA256SUMS` here.
"""


def check_references(donors):
    """Read each routed reference sequence once. The final VCF headers may omit lengths."""
    import pysam

    refs = {}
    for name in sorted({s["reference"] for s in donors.values()}):
        group = [s for s in donors.values() if s["reference"] == name]
        paths = {(s["reference_manifest"], s["reference_manifest_sha256"]) for s in group}
        ((path, expected),) = paths
        require(checksum(Path(path)) == expected, f"Changed reference dictionary {path}")
        native = json.loads(Path(path).read_bytes())
        digests = {}
        with pysam.FastaFile(name, filepath_index=name + ".fai") as ref:
            for c in sorted({c for s in group for c in s["contigs"]}):
                h = hashlib.sha256()
                length = int(native["lengths"][c])
                for i in range(0, length, 4_000_000):
                    h.update(ref.fetch(c, i, min(i + 4_000_000, length)).upper().encode("ascii"))
                digests[c] = h.hexdigest()
                if c in native.get("sequence_sha256", {}):
                    require(digests[c] == native["sequence_sha256"][c], f"Reference changed for {name} {c}")
        refs[name] = dict(assembly=native["assembly"], sequence_sha256=digests)
    return refs


def publish(work, dest, panel, *, comparison=False):
    pending = work / "pending"
    donors, sums = {}, {}
    for donor, spec in sorted(panel["donors"].items()):
        require(completed(work, donor), f"Incomplete donor {donor}")
        rec = json.loads((work / (donor + ".json")).read_bytes())
        require(
            single_file(donor, rec, DV40_SCHEMA if comparison else FINAL_SCHEMA)
            and rec["action"] == spec["action"]
            and rec["reference"] == spec["reference"]
            and rec["species"] == spec["species"]
            and set(rec["contigs"]) == set(spec["contigs"])
            and all(
                r["origin"] == spec["contigs"][c]["origin"]
                and r["records"] == spec["contigs"][c]["records"]
                and r["source_records_sha256"] == spec["contigs"][c]["records_sha256"]
                for c, r in rec["contigs"].items()
            ),
            f"Stale export receipt for {donor}",
        )
        for rel, info in rec["files"].items():
            if checksum(pending / rel) != info["sha256"]:
                (work / (donor + ".json")).unlink()  # Re-export this donor on the next launch.
                raise ValueError(f"File changed after export. Relaunch to rebuild {rel}")
            sums[rel] = info["sha256"]
        donors[donor] = rec
    require(
        {p.name for p in (pending / "bcf").iterdir()} == {Path(k).name for k in sums},
        "Unexpected files in pending BCF directory",
    )
    manifest = dict(
        schema=DV40_SCHEMA if comparison else FINAL_SCHEMA,
        algorithm=panel["algorithm"],
        scope=panel["scope"],
        accuracy=panel["accuracy"],
        references=check_references(donors),
        donors=donors,
    )
    if comparison:
        primary = json.loads((dest.parent / "manifest.json").read_bytes())
        for d, rec in donors.items():
            ref = rec["reference"]
            require(
                all(
                    primary["references"][ref]["sequence_sha256"][c]
                    == manifest["references"][ref]["sequence_sha256"][c]
                    for c in rec["contigs"]
                ),
                f"Comparison reference differs from final for {d}",
            )
    (pending / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    with (pending / "panel.tsv").open("w", newline="") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(["donor", "species", "chrom", "role", "bcf", "csi", "records", "reference", "origin"])
        for d, spec in donors.items():
            for c, r in spec["contigs"].items():
                writer.writerow(
                    [
                        d,
                        spec["species"],
                        c,
                        r["role"],
                        r["bcf"],
                        r["csi"],
                        r["records"],
                        spec["reference"],
                        r["origin"],
                    ]
                )
    (pending / "README.md").write_text(DV40_README if comparison else README)
    for path in pending.iterdir():
        if path.name not in ("bcf", "SHA256SUMS"):
            sums[path.name] = checksum(path)
    (pending / "SHA256SUMS").write_text("".join(f"{h}  {r}\n" for r, h in sorted(sums.items())))
    require(not os.path.lexists(dest), f"Destination already exists {dest}")
    pending.rename(dest)
    print("Published", len(donors), "donors at", dest)


def batch(work, dest, task):
    args = shlex.join(["python3", "-B", str(work / "export.py"), task, "--destination", str(dest)])
    return f"""#!/bin/bash
set -eo pipefail
umask 077
unset PYTHONPATH PYTHONHOME
export PYTHONNOUSERSITE=1 PYTHONDONTWRITEBYTECODE=1
module purge
module load miniforge/3 phasing/1.0
module list 2>&1
command -v python3
TMPDIR=$(mktemp -d -p "$PWD" export.XXXXXXXX)
export TMPDIR
trap 'rm -rf -- "$TMPDIR"' EXIT
python3 -c 'import pysam, pysam.bcftools'
{args}
"""


def check_published(dest, schema):
    require(dest.is_dir() and not dest.is_symlink(), f"Unexpected publication path {dest}")
    m = json.loads((dest / "manifest.json").read_bytes())
    require(
        m["schema"] == schema and (dest / "SHA256SUMS").is_file(),
        f"Incompatible release at {dest}. Keep it and use a new --destination.",
    )
    if schema == DV40_SCHEMA:
        require(set(m["donors"]) == set(DV40_COUNTS), "Incomplete comparison")
    else:
        require(
            len(m["donors"]) == 28 and sum(len(r["contigs"]) for r in m["donors"].values()) == 671,
            "Incomplete final release",
        )
    expected = {rel for spec in m["donors"].values() for rel in spec["files"]}
    require(
        {f"bcf/{p.name}" for p in (dest / "bcf").iterdir()} == expected, "Unexpected BCF directory contents"
    )
    for donor, spec in m["donors"].items():
        require(single_file(donor, spec, schema), f"Expected one indexed BCF for {donor}")
        for rel, file in spec["files"].items():
            require(
                (dest / rel).is_file() and (dest / rel).stat().st_size == file["bytes"],
                f"Published file size changed {rel}",
            )
    print("Published", len(m["donors"]), "donors. See", dest / "panel.tsv")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "action", choices=["launch", "status", "_convert", "_publish", "_dv40_convert", "_dv40_publish"]
    )
    parser.add_argument("--source", type=Path, default=SOURCE)
    parser.add_argument("--destination", type=Path, default=DEST)
    parser.add_argument("--methods", type=Path, help="Include this methods Markdown in the release")
    parser.add_argument("--figure", type=Path, help="Include this figure PDF in the release")
    parser.add_argument("--partition", default="foreground_b")
    parser.add_argument("--time", default="7-00:00:00")
    parser.add_argument(
        "--with-dv40",
        action="store_true",
        help="Also publish the three comparison BCFs after the final panel",
    )
    a = parser.parse_args()
    dest = a.destination.parent.resolve() / a.destination.name
    work = dest.parent / ("." + dest.name + ".publish")
    pending = work / "pending"
    comparison_dest = dest / DV40
    comparison_work = work / DV40
    comparison_source = comparison_work / "pending" / "sources.json"
    if a.action.startswith("_"):
        comparison = a.action.startswith("_dv40_")
        if comparison:
            require(not dest.is_symlink() and (dest / "SHA256SUMS").is_file(), "Final publication required")
            panel = comparison_panel(
                json.loads(comparison_source.read_bytes()), json.loads((dest / "manifest.json").read_bytes())
            )
            work, dest = comparison_work, comparison_dest
        else:
            panel = read_panel(pending / ARCHIVE)
        if a.action.endswith("_publish"):
            publish(work, dest, panel, comparison=comparison)
        else:
            d = sorted(panel["donors"])[int(os.environ["SLURM_ARRAY_TASK_ID"])]
            convert(work, d, panel["donors"][d])
        return

    status = a.action == "status"
    published = os.path.lexists(dest)
    lock_path = work / "launch.lock"
    if published:
        check_published(dest, FINAL_SCHEMA)
        if os.path.lexists(comparison_dest):
            check_published(comparison_dest, DV40_SCHEMA)
            return
        require(status or a.with_dv40, f"No overwrite. Check status of {dest}")
        if status and not comparison_source.is_file():
            print("No preliminary 40x export staged.")
            return
    else:
        if status and not lock_path.is_file():
            print("No export started for", dest)
            return
        archive = a.source / ARCHIVE
        panel = read_panel(archive)
        require(
            json.loads((a.source / "panel_manifest.json").read_bytes()) == panel,
            "Source manifest and ZIP disagree",
        )
    require(work != dest and not work.is_symlink(), "Unsafe staging path")
    if not status:
        work.mkdir(mode=0o700, exist_ok=True)
    name = "tetbcf_" + hashlib.sha256(str(dest).encode()).hexdigest()[:10]
    # Ignore submit-shell node pins, throttles and queue filters for this workflow.
    env = {k: v for k, v in os.environ.items() if not k.startswith(("SBATCH_", "SQUEUE_"))}
    with lock_path.open("r" if status else "a") as lock:
        fcntl.flock(lock, fcntl.LOCK_SH if status else fcntl.LOCK_EX)
        require(os.path.lexists(dest) == published, "Publication changed while checking. Repeat status.")
        queue = subprocess.check_output(
            [
                "squeue",
                "-h",
                "-u",
                getpass.getuser(),
                "-n",
                name,
                "-t",
                "PENDING,CONFIGURING,RUNNING,SUSPENDED,COMPLETING",
                "-o",
                "%i %T %R",
            ],
            text=True,
            env=env,
        )
        if not published:
            if (pending / ARCHIVE).exists():
                require(
                    read_panel(pending / ARCHIVE) == panel,
                    "Different manifest already staged. Choose a new destination",
                )
            todo = [str(i) for i, d in enumerate(sorted(panel["donors"])) if not completed(work, d)]
            print(
                f'{len(panel["donors"])-len(todo)} final donors ready of {len(panel["donors"])}. Logs in {work}'
            )
        if comparison_source.is_file():
            count = sum(completed(comparison_work, d) for d in DV40_COUNTS)
            print(f"{count}/3 preliminary 40x donors ready. Logs in {work}")
        if queue.strip():
            print(queue.strip())
            return
        if status:
            print(
                "No active export. Use launch to resume"
                + (" with --with-dv40." if comparison_source.exists() else ".")
            )
            return
        layout = work / "layout"
        if layout.exists():
            require(
                layout.read_text().strip() == FINAL_SCHEMA, "Incompatible export. Choose a new --destination."
            )
        else:
            require(
                not (work / "export.py").exists() and not pending.exists(),
                "Older export staged here. Keep it and use a new --destination.",
            )
            layout.write_text(FINAL_SCHEMA + "\n")
        copies = [(Path(__file__), work / "export.py")]
        if not published:
            (pending / "bcf").mkdir(parents=True, exist_ok=True)
            copies.append((archive, pending / ARCHIVE))
            for path, suffix in ((a.methods, ".md"), (a.figure, ".pdf")):
                if path is not None:
                    require(
                        path.suffix.lower() == suffix and path.name.lower() != "readme.md",
                        f"Expected a separate {suffix} file for {path}",
                    )
                    copies.append((path, pending / path.name))
        if a.with_dv40:
            frozen = Path(__file__).resolve().parent / "cohort" / "final" / "preliminary_40x.json"
            require(
                not comparison_work.is_symlink() and not comparison_source.parent.is_symlink(),
                "Unsafe comparison path",
            )
            require(
                not comparison_source.exists() or checksum(comparison_source) == checksum(frozen),
                "Comparison inputs changed",
            )
            (comparison_source.parent / "bcf").mkdir(parents=True, exist_ok=True)
            copies.append((frozen, comparison_source))
        with tempfile.TemporaryDirectory(dir=work) as tmp:
            for path, target in copies:
                os.replace(shutil.copyfile(path, Path(tmp) / "copy"), target)

        def submit(task, *options):
            cmd = [
                "sbatch",
                "--parsable",
                "--job-name",
                name,
                "--chdir",
                str(work),
                "--partition",
                a.partition,
                "--cpus-per-task=2" if task.endswith("_convert") else "--cpus-per-task=1",
                "--mem=4G",
                "--time",
                a.time,
                "--output",
                str(work / (task.lstrip("_") + "-%A_%a.log")),
                *options,
            ]
            job = (
                subprocess.check_output(cmd, input=batch(work, dest, task), text=True, env=env)
                .strip()
                .split(";")[0]
            )
            require(job.isdigit(), f"Unexpected submission response {job}")
            print(task.lstrip("_"), "job", job, flush=True)
            return job

        def after(job):
            return ["--dependency=afterok:" + job, "--kill-on-invalid-dep=yes"] if job else []

        ready = None
        if not published:
            array = submit("_convert", "--array=" + ",".join(todo)) if todo else None
            ready = submit("_publish", *after(array))
        if a.with_dv40:
            todo = [str(i) for i, d in enumerate(sorted(DV40_COUNTS)) if not completed(comparison_work, d)]
            if todo:
                ready = submit("_dv40_convert", "--array=" + ",".join(todo), *after(ready))
            submit("_dv40_publish", *after(ready))


if __name__ == "__main__":
    main()
