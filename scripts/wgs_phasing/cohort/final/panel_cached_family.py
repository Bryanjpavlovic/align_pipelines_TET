"""Read the completed caller-aware family repair, never rebuild caller evidence."""

from collections import Counter
import csv
import gzip
import json
import math
from pathlib import Path

ROOT = Path("/mnt/beegfs/home/b/WGS_Phasing_Finalization/family_repair_20261225")
PACKAGE_SHA256 = "fc371dd66a77612ef02231e9be2dcbd360ba19db32782d2cceecffada9fbccae"
ALGORITHM = "family_decoder_local_join_v1"
MAX_LOG10_ODDS = 6.0


def require(condition, message):
    if not condition:
        raise ValueError(message)


def metadata(spec, index, base_inputs, fingerprint):
    """Validate exact old package, fixed inputs, and the evidence artifacts used."""
    receipt_path = ROOT / f"{index}.json"
    data = json.loads(receipt_path.read_bytes())
    require(
        data.get("complete") is True
        and data.get("replay_matched") is True
        and data.get("algorithm") == ALGORITHM
        and data.get("_package_sha256") == PACKAGE_SHA256
        and (data.get("donor"), data.get("chrom")) == (spec["donor"], spec["chrom"]),
        "Expected the completed, exact Barney family repair: " + str(receipt_path),
    )
    require(
        data.get("inputs") == base_inputs,
        "Existing calls, family evidence or reference differ from the completed family repair",
    )
    chrom = spec["chrom"]
    work = ROOT / "work" / chrom
    paths = dict(
        transmissions=work / "family" / "transmissions.tsv.gz",
        metrics=work / "family" / "metrics.json",
        windows=work / "frozen_windows.json",
    )
    outputs = {row["path"]: row for row in data.get("outputs", [])}
    for path in paths.values():
        resolved = path.resolve()
        require(
            ROOT.resolve() in resolved.parents,
            "Cached family artifact is outside its original run: " + str(path),
        )
        require(
            outputs.get(str(resolved)) == fingerprint(resolved),
            "Missing or changed completed family artifact: " + str(path),
        )
    return data, paths, [fingerprint(receipt_path), *[fingerprint(p) for p in paths.values()]]


def load(paths, chrom):
    """Reconstruct the exact accepted anchor map from saved transmission records.

    Unique transmissions for homozygous children have no error-bound field and
    must NOT become heterozygous anchors. Missing parent calls stay unknown.
    """
    metrics = json.loads(paths["metrics"].read_bytes())
    phase, details, counts = {}, {}, Counter()
    previous = -1
    with gzip.open(paths["transmissions"], "rt") as fh:
        reader = csv.DictReader(fh, delimiter="\t", quoting=csv.QUOTE_NONE)
        require(
            reader.fieldnames
            == [
                "chrom",
                "pos",
                "ref",
                "alt",
                "status",
                "maternal_allele",
                "paternal_allele",
                "orientation_error_bound",
                "role_evidence_json",
            ],
            "Unexpected cached transmission columns",
        )
        for row in reader:
            pos = int(row["pos"])
            require(
                row["chrom"] == chrom and pos >= previous and pos > 0,
                "Wrong chromosome or unsorted cached transmission",
            )
            previous = pos
            counts["master_records"] += 1
            counts[row["status"]] += 1
            if row["orientation_error_bound"] == ".":
                continue
            require(row["status"] == "unique_transmission", "Bound on unaccepted transmission")
            maternal, paternal = int(row["maternal_allele"]), int(row["paternal_allele"])
            require({maternal, paternal} == {0, 1}, "Cached anchor is not heterozygous")
            roles = json.loads(row["role_evidence_json"])
            require(
                set(roles) == {"child", "mother"}
                and sorted(roles["child"]["gt"]) == [0, 1]
                and all(r.get("reason") == "accepted" for r in roles.values()),
                "Cached parent/child genotype was not accepted",
            )
            bound = float(row["orientation_error_bound"])
            expected = min(0.5, sum(r["genotype_error_bound"] for r in roles.values()))
            require(
                math.isfinite(bound)
                and 0 < bound <= 0.5
                and math.isclose(bound, expected, rel_tol=1e-12, abs_tol=1e-15),
                "Cached family confidence differs from the completed decoder",
            )
            key = (pos, row["ref"], row["alt"])
            require(
                key not in phase and all(a and all(b in "ACGT" for b in a.upper()) for a in key[1:]),
                "Duplicate or nonsequence cached family anchor",
            )
            phase[key] = ("FAMILY_REPAIRED:" + chrom, maternal, "FAMILY_REPAIRED")
            details[key] = dict(
                maternal_allele=maternal,
                paternal_allele=paternal,
                orientation_error_bound=bound,
                orientation_log10_odds=min(MAX_LOG10_ODDS, math.log10((1 - bound) / bound)),
                roles=roles,
                pedigree="declared_not_genetically_confirmed",
            )
    require(
        counts["master_records"] == metrics["master_records"]
        and len(phase) == metrics["assigned_sites"] == metrics["informative_heterozygotes"],
        "Cached transmission counts do not match the completed family decoder",
    )
    require(
        all(metrics.get(key, 0) == value for key, value in counts.items()),
        "Cached transmission status counts do not match its metrics",
    )
    return phase, details, metrics
