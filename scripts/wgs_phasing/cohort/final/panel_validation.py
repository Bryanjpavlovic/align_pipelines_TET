"""Regression scores on the already frozen Barney windows, never inference inputs."""

from contextlib import ExitStack
from pathlib import Path
import gzip
import json
import hashlib
import panel_truth as truth
import panel_score as score

HERE = Path(__file__).parent
PREVIOUS = Path("/mnt/beegfs/home/b/WGS_Phasing_Finalization/phase_local_20261228")


def read_json(path):
    return json.loads(Path(path).read_bytes())


def validation_inputs(spec):
    if spec["donor"] != "C8861":
        return []
    c = spec["chrom"]
    p = Path(spec["panel_root"]) / "resources/assemblies/C8861/qualified_r10"
    s = read_json(HERE / "barney_comparators.json")[c]
    paths = [
        p / "qualified_bundle.json",
        PREVIOUS / "phase" / f"{c}.tsv.gz",
        PREVIOUS / "work" / c / "frozen_windows.json",
    ]
    for name in ("qualified.vcf.gz", "genotype_callable.bed.gz", "supported_phase.bed.gz", "context.bed.gz"):
        paths += [p / name, p / (name + ".csi")]
    paths.extend(Path(v) for pair in s["files"].values() for v in pair)
    return list(dict.fromkeys(paths))


def run(spec, vcf, index, core):
    if spec["donor"] != "C8861":
        return {"scope": "no_matched_assembly_scoring_in_this_release", "windows": []}
    c = spec["chrom"]
    s = read_json(HERE / "barney_comparators.json")[c]
    with gzip.open(HERE / "barney_windows.json.gz", "rt") as fh:
        windows = json.load(fh)[c]
    if windows != read_json(PREVIOUS / "work" / c / "frozen_windows.json"):
        raise ValueError("Frozen Barney windows changed: " + c)
    # Previous phase is a comparator, never a source of candidate inference.
    prior = {}
    with gzip.open(PREVIOUS / "phase" / f"{c}.tsv.gz", "rt") as fh:
        import csv

        reader = csv.DictReader(fh, delimiter="\t")
        for r in reader:
            pos = int(r["pos"])
            if any(w["start"] <= pos - 1 < w["end"] for w in windows):
                if r["chrom"] != c:
                    raise ValueError("Wrong prior phase contig")
                k = (pos, r["ref"], r["alt"])
                if k in prior:
                    raise ValueError("Duplicate prior phase allele")
                prior[k] = (r["PS"], int(r["first_allele"]), r["source"])
    folder = Path(spec["panel_root"]) / "resources/assemblies/C8861/qualified_r10"
    bundle = read_json(folder / "qualified_bundle.json")
    ref = bundle["reference"]
    if (
        bundle["donor"] != "C8861"
        or ref["assembly"] != "GCA_028858775.2"
        or ref["lengths"][c] != spec["length"]
        or bundle["by_contig"][c].get("consensus_sv", {}).get("status") != "compatible"
    ):
        raise ValueError("Wrong or incomplete assembly truth bundle")
    p = dict(
        asm=folder / "qualified.vcf.gz",
        mask=folder / "genotype_callable.bed.gz",
        phase=folder / "supported_phase.bed.gz",
        context=folder / "context.bed.gz",
    )
    p.update({k + "_idx": str(v) + ".csi" for k, v in list(p.items())})
    score.COMPARISONS = tuple(
        dict.fromkeys((*score.COMPARISONS, ("local_previous", "local"), ("gatk", "local")))
    )
    result = []
    with ExitStack() as stack:
        assembly = truth._assembly_tabs(stack, p, c, "C8861")
        tabs = {m: truth._open(stack, *pair, c, "C8861") for m, pair in s["files"].items()}
        tabs["dv"] = truth._open(stack, spec["original_vcf"], spec["original_index"], c, "C8861")
        tabs["local"] = truth._open(stack, vcf, index, c, "C8861")
        tabs["legacy_masked"] = tabs["gatk"]
        for w in windows:
            scored = score.score_window(
                assembly,
                tabs,
                {"core_masked": core, "local_previous": prior},
                c,
                w["start"],
                w["intervals"],
                {},
            )
            # Keep denominators, matched endpoints and grouped counts. Whole-chromosome
            # integration ledger and parental evidence are separate output artifacts.
            for key in ("supports", "errors", "interrupted_run"):
                scored.pop(key, None)
            result.append(dict(chrom=c, **{k: v for k, v in w.items() if k != "intervals"}, **scored))
    return {
        "scope": "Barney existing 254 windows; regression, not independent holdout",
        "windows": result,
        "windows_sha256": hashlib.sha256(json.dumps(windows, sort_keys=True).encode()).hexdigest(),
        "accuracy_limit": "supported assembly blocks only; no claim above 100 kb or chromosome-wide accuracy",
    }
