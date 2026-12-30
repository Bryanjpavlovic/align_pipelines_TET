"""One final manifest, concise handoff and measured comparisons from saved work."""

from collections import Counter, defaultdict
from pathlib import Path
import csv, gzip, html, json, os, shutil, tempfile, zipfile
from panel_run import manifest, load, atomic, ALGORITHM


def table(path, rows):
    rows = list(rows)
    keys = list(dict.fromkeys(k for r in rows for k in r))
    with Path(path).open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=keys, delimiter="\t")
        w.writeheader()
        for r in rows:
            w.writerow(
                {
                    k: json.dumps(v, sort_keys=True) if isinstance(v, (dict, list, tuple)) else v
                    for k, v in r.items()
                }
            )


def measurements(chromosomes):
    windows = []
    for r in chromosomes:
        with gzip.open(r["benchmark"], "rt") as f:
            windows.extend(json.load(f)["windows"])
    groups = Counter(w["group"] for w in windows)
    if (
        groups
        != dict(confirmation=46, regression_additional=138, regression_original=24, regression_family=46)
        or len({(w["chrom"], w["start"], w["end"]) for w in windows}) != 254
        or len({w["chrom"] for w in windows}) != 23
    ):
        raise ValueError("Incomplete or duplicate existing Barney regression windows")
    distances = []
    contrasts = []
    local = []
    metrics = []
    for w in windows:
        prefix = {k: w[k] for k in ("chrom", "group", "start", "end")}
        distances += [dict(prefix, **r) for r in w["distance"]]
        contrasts += [dict(prefix, **r) for r in w["distance_comparisons"]]
        local += [dict(prefix, **r) for r in w["local_comparisons"]]
        metrics += [
            dict(prefix, kind=kind, method=method, **values)
            for kind, methods in w["metrics"].items()
            for method, values in methods.items()
        ]
    pooled = defaultdict(Counter)
    bychrom = defaultdict(lambda: defaultdict(Counter))
    for r in contrasts:
        for group in ("all", "confirmation" if r["group"] == "confirmation" else "regression_pooled"):
            key = (group, r["first"], r["second"], r["lower_bp"], r["upper_bp"])
            vals = {
                k: v
                for k, v in r.items()
                if isinstance(v, int) and k not in ("start", "end", "lower_bp", "upper_bp")
            }
            pooled[key].update(vals)
            bychrom[key][r["chrom"]].update(vals)
    summaries = []
    import numpy as np

    rng = np.random.default_rng(20261228)
    for key, counts in sorted(pooled.items()):
        group, first, second, lo, hi = key
        r = dict(scope=group, first=first, second=second, lower_bp=lo, upper_bp=hi, **counts)
        r["first_wrong_percent"] = (
            100 * counts["first_wrong"] / counts["first_linked"] if counts["first_linked"] else None
        )
        r["second_wrong_percent"] = (
            100 * counts["second_wrong"] / counts["second_linked"] if counts["second_linked"] else None
        )
        values = list(bychrom[key].values())
        n = len(values)
        if n > 1 and counts["eligible"]:
            draws = rng.integers(0, n, size=(10000, n))
            for field in ("correct_change", "wrong_change"):
                vals = np.array([v[field] for v in values], dtype=float)
                low, high = np.percentile(vals[draws].sum(axis=1), [2.5, 97.5])
                r[field + "_chromosome_bootstrap_95"] = [float(low), float(high)]
        r["chromosomes"] = n
        r["scope_limit"] = "existing regression windows; correlated pairs; no accuracy claim above 100kb"
        summaries.append(r)
    return dict(
        windows=windows,
        distance_windows=distances,
        distance_matched=contrasts,
        local_matched=local,
        genotype_metrics=metrics,
        distance_summary=summaries,
    )


def collect(root, chromosome_results, donor_results):
    root = Path(root)
    m = manifest()
    roster = m["donors"]
    if len(chromosome_results) != 495 or len(donor_results) != 28:
        raise ValueError("Final report requires all 495 chromosomes and all 28 donors")
    if {(r["donor"], r["chrom"]) for r in chromosome_results} != {
        (d, c) for d, r in roster.items() if "gatk" in r for c in r["autosomes"]
    }:
        raise ValueError("Duplicate or missing final chromosomes")
    if {r["donor"] for r in donor_results} != set(roster):
        raise ValueError("Final panel roster mismatch")
    out = Path(tempfile.mkdtemp(prefix="review_", dir=root))
    rows = []
    routes = []
    warnings = []
    chrom_rows = []
    panel = dict(
        schema="tet_final_phase_panel_v1",
        algorithm=ALGORITHM,
        integrity="verified",
        production_changed=False,
        scope="native nuclear panel; mitochondrial products retained separately",
        donors={},
        accuracy="Barney regression scores only; other donors have input and integrity validation, not independent accuracy scores",
    )
    per_donor = defaultdict(Counter)
    for r in chromosome_results:
        a = load(r["audit"])["audit"]
        p = r["product"]
        d = r["donor"]
        if not p["genotypes_unchanged"] or not p["nonphase_records_unchanged"]:
            raise ValueError("Genotype invariant failed")
        counts = dict(p["counts"])
        per_donor[d].update(counts)
        fam = a.get("family") or {}
        merge = a.get("merge", {})
        chrom_rows.append(
            dict(
                donor=d,
                chrom=r["chrom"],
                **counts,
                phase_components=p["phased_components"],
                protected_read_links=a["original_read_preservation"]["adjacent_links"],
                family_anchors=fam.get("assigned_sites", 0),
                mask_excluded_sites=a["masked_master_eligible_sites"],
                within_read_constraints_rejected=merge.get("incompatible_within_read_constraints", 0),
                integration_audit=r["audit"],
                benchmark=r["benchmark"],
            )
        )
    for r in donor_results:
        d = r["donor"]
        cfg = roster[d]
        p = r["product"]
        original = r["original"]
        source_map = p.get("source_map")
        if isinstance(source_map, str):
            sm = load(source_map)
        elif isinstance(source_map, dict):
            sm = source_map
        else:
            sm = original.get("source_map")
        if not isinstance(sm, dict):
            raise ValueError("No final contig routing for " + d)
        refs = {c: dict(v) for c, v in sm["contigs"].items()}
        panel["donors"][d] = dict(
            species=cfg["biological_species"],
            reference=sm["reference"],
            action=cfg["action"],
            excluded=cfg["excluded"],
            contigs=refs,
            primary_vcf=p.get("vcf"),
            primary_index=p.get("csi", p.get("index")),
            source_map=source_map,
            special_products=original.get("special_products", {}),
            separate_mt=sm.get("separate_mt"),
            mitochondrial=sm.get("mitochondrial"),
            scope=sm.get("scope"),
            original_vcf=original.get("vcf"),
            original_artifact=cfg["old_final"]["artifact"],
            genotypes_unchanged=True,
        )
        old = original.get("autosomal_counts", {})
        row = dict(
            donor=d,
            species=cfg["biological_species"],
            action=cfg["action"],
            autosomes=len(cfg["autosomes"]),
            vcf=p.get("vcf"),
            index=p.get("csi", p.get("index")),
            old_phased_het_snp=old.get("phased_het_snp"),
            **per_donor.get(d, p.get("counts", {})),
        )
        rows.append(row)
        for c, v in refs.items():
            routes.append(dict(donor=d, chrom=c, reference=sm["reference"], **v))
    atomic(out / "panel_manifest.json", panel)
    table(out / "panel_sources.tsv", routes)
    table(out / "donors.tsv", rows)
    table(out / "chromosomes.tsv", chrom_rows)
    stats = measurements(chromosome_results)
    for key in (
        "distance_windows",
        "distance_matched",
        "local_matched",
        "genotype_metrics",
        "distance_summary",
    ):
        table(out / (key + ".tsv"), stats[key])
    atomic(
        out / "statistics.json",
        dict(
            distance_summary=stats["distance_summary"],
            window_counts=dict(Counter(w["group"] for w in stats["windows"])),
            intervals="Paired chromosome bootstrap, 10000 draws, fixed seed; exploratory regression uncertainty",
            unsupported="No measured phase accuracy beyond supported assembly blocks or above 100kb",
        ),
    )
    comparisons = [
        r
        for r in stats["distance_summary"]
        if r["scope"] == "all"
        and r["lower_bp"] == 10001
        and r["upper_bp"] == 100000
        and r["second"] == "local"
        and r["first"] in ("local_previous", "core_masked", "gatk", "cap")
    ]
    for r in comparisons:
        if r["wrong_change"] > 0 or r["correct_change"] < 0:
            warnings.append(
                dict(
                    comparison=r["first"] + " to final",
                    correct_change=r["correct_change"],
                    wrong_change=r["wrong_change"],
                    note="Measured tradeoff in existing Barney regression windows",
                )
            )
    table(out / "review_findings.tsv", warnings)
    notes = [
        "Final native nuclear panel assembled from existing data.",
        "28 donors | 22 GATK autosomal integrations | 3 retained species-specific sets | H1, H9 and KOLF unchanged.",
        "495 chromosome products passed genotype and nonphase-field checks; originals unchanged.",
        "Barney: 254 existing frozen windows rescored. Regression checks, not a new independent holdout.",
        "No assembly accuracy claim above 100 kb or chromosome-wide.",
        "Final contig routing: " + str(root / "panel_manifest.json"),
    ]
    for r in comparisons:
        notes.append(
            f"Barney 10–100 kb {r['first']} -> final: correct {r['first_correct']:,} -> {r['second_correct']:,}; wrong {r['first_wrong']:,} -> {r['second_wrong']:,}; eligible {r['eligible']:,}."
        )
    notes.append(
        f"{len(warnings)} measured tradeoffs listed in review_findings.tsv; no automatic production overwrite."
    )
    (out / "summary.txt").write_text("\n".join(notes) + "\n")
    handoff = (
        (Path(__file__).with_name("handoff_template.md"))
        .read_text()
        .replace("{ROOT}", str(root))
        .replace("{PANEL}", m["roots"]["panel"])
        .replace("{GATK}", m["roots"]["gatk_stage"])
    )
    (out / "HANDOFF.md").write_text(handoff)
    try:
        plot(out, rows, comparisons)
    except Exception as exc:
        (out / "plot_warning.txt").write_text(str(exc) + "\n")
        notes.append("Plot warning; data tables and products complete: " + str(exc))
    (out / "summary.txt").write_text("\n".join(notes) + "\n")
    body = "<h1>Final phase panel</h1>" + "".join("<p>" + html.escape(s) + "</p>" for s in notes)
    if (out / "overview.png").exists():
        import base64

        body += (
            '<img style="max-width:100%" alt="Panel comparisons" src="data:image/png;base64,'
            + base64.b64encode((out / "overview.png").read_bytes()).decode()
            + '">'
        )
    body += '<p><a href="HANDOFF.md">Handoff</a> · <a href="panel_sources.tsv">Contig routes</a> · <a href="donors.tsv">Donor measurements</a> · <a href="statistics.json">Barney statistics</a></p>'
    (out / "report.html").write_text(
        '<!doctype html><meta charset="utf-8"><style>body{font:16px system-ui;max-width:1100px;margin:40px auto;padding:20px}p{line-height:1.5}</style>'
        + body
    )
    atomic(root / "panel_manifest.json", panel)
    (root / "panel_sources.tsv").write_bytes((out / "panel_sources.tsv").read_bytes())
    (root / "HANDOFF.md").write_bytes((out / "HANDOFF.md").read_bytes())
    archive = out / "Tet_Final_Phase_Panel_Results.zip"
    with zipfile.ZipFile(archive, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=6) as z:
        for path in sorted(out.iterdir()):
            if path != archive:
                z.write(path, path.name)
    # Keep the immutable review directory and publish a small results archive at
    # the documented release root; launcher receipts bind this exact file.
    destination = root / archive.name
    fd, tmp = tempfile.mkstemp(prefix="." + archive.name, dir=root)
    try:
        with os.fdopen(fd, "wb") as fh, archive.open("rb") as source:
            shutil.copyfileobj(source, fh)
            fh.flush()
            os.fsync(fh.fileno())
        os.replace(tmp, destination)
    finally:
        Path(tmp).unlink(missing_ok=True)
    print("\n".join(notes), flush=True)
    return destination


def plot(out, donors, comparisons):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np

    fig, (a, b) = plt.subplots(
        1, 2, figsize=(14, 8), gridspec_kw={"width_ratios": [1.2, 1]}, layout="constrained"
    )
    rows = [
        r for r in donors if r.get("old_phased_het_snp") is not None and r.get("phased_het_snp") is not None
    ]
    if rows:
        y = np.arange(len(rows))
        a.barh(
            y - 0.18,
            [r["old_phased_het_snp"] / 1e6 for r in rows],
            height=0.35,
            label="Original",
            color="#8da0b6",
        )
        a.barh(
            y + 0.18, [r["phased_het_snp"] / 1e6 for r in rows], height=0.35, label="Final", color="#007d73"
        )
        a.set_yticks(y, [r["donor"] for r in rows])
        a.invert_yaxis()
        a.legend(frameon=False)
    else:
        a.text(0.5, 0.5, "See donors.tsv for counts", ha="center", transform=a.transAxes)
    a.set_xlabel("Phased heterozygous SNPs (millions)")
    a.set_title("Autosomal phase coverage, not accuracy")
    methods = {r["first"]: (r["first_correct"], r["first_wrong"]) for r in comparisons}
    if comparisons:
        methods["final"] = (comparisons[0]["second_correct"], comparisons[0]["second_wrong"])
    y = np.arange(len(methods))
    vals = list(methods.values())
    b.barh(y, [v[0] for v in vals], label="Correct", color="#007d73")
    b.barh(y, [v[1] for v in vals], left=[v[0] for v in vals], label="Wrong", color="#c75435")
    b.set_yticks(y, list(methods))
    b.invert_yaxis()
    b.legend(frameon=False)
    b.set_xlabel("Linked assembly-eligible SNP pairs")
    b.set_title("Barney: existing 10–100 kb pairs")
    for ax in (a, b):
        ax.spines[["top", "right"]].set_visible(False)
    fig.savefig(out / "overview.png", dpi=160)
    plt.close(fig)
