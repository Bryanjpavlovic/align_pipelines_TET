"""Read validation and staged QC archives directly. No cluster or VCF access is needed."""
import csv
import io
import json
import math
import re
import statistics
from collections import Counter
from pathlib import Path
from zipfile import BadZipFile, ZipFile


TABLES = (
    "autosomal_panel", "autosomal_contigs", "previous_nuclear", "previous_core",
    "paired_donors", "paired_chromosomes", "linkage_distance", "screened_recovery",
    "barney_assembly", "barney_windows", "previous_assembly", "screened_windows",
    "previous_file_manifest", "temporary_file_manifest", "update_warnings",
)
COUNTS = ("records", "eligible", "phased", "blocks")
SOURCES = ("READ", "READ_LINKED", "POPULATION", "FAMILY", "HIC", "HIC_LINKED",
           "ASSEMBLY", "UNPHASED", "INELIGIBLE")
# The validation TSV includes sex chromosomes. These are the X/Y accessions
# on the native panel references. Chinobo uses the bonobo reference.
SEX_PAIRS = (("chrX", "chrY"), ("CM054457.2", "CM054458.2"),
             ("CM055495.2", "CM055496.2"), ("CM054702.2", "CM054703.2"))


def _require(condition, message):
    if not condition:
        raise ValueError(message)


def _unique(rows, key, label):
    result = {}
    for row in rows:
        k = key(row)
        _require(k and k not in result, f"{label}: missing or duplicate {k!r}")
        result[k] = row
    return result


def _number(key, text):
    if text == "":
        return None
    if key in {"donor", "chrom", "chromosome", "contigs", "species", "reference",
               "records_sha256", "split", "sex"}:
        return text
    if text == "NA":
        return None
    if text in ("True", "False"):
        return text == "True"
    if re.fullmatch(r"[+-]?\d+", text):
        return int(text)
    try:
        x = float(text)
    except ValueError:
        return text
    _require(math.isfinite(x), f"{key}: nonfinite value")
    return x


def _tsv(z, path):
    rows = csv.DictReader(io.StringIO(z.read(path).decode("utf-8-sig")), delimiter="\t")
    header = rows.fieldnames
    _require(header and len(set(header)) == len(header), f"{path}: invalid header")
    out = []
    for row in rows:
        _require(None not in row and None not in row.values(), f"{path}: malformed row")
        out.append({k: _number(k, v) for k, v in row.items()})
    return out


def _check_names(z):
    names = z.namelist()
    _require(len(set(names)) == len(names), f"Duplicate archive entries in {z.filename}")
    return set(names)


def _json(z, name):
    def decode(items):
        _require(len(dict(items)) == len(items), f"{name}: duplicate JSON keys")
        return dict(items)

    def invalid(value):
        raise ValueError(f"{name}: nonfinite value {value}")

    return json.loads(z.read(name), object_pairs_hook=decode, parse_constant=invalid)


def _ratio(n, d, scale=1):
    return n * scale / d if d else None


def _check_phase(row, label):
    rec, elig, phased, blocks = (row[k] for k in COUNTS)
    _require(all(type(n) is int and n >= 0 for n in row.values())
             and blocks <= phased <= elig <= rec
             and rec - elig == row["INELIGIBLE"]
             and elig - phased == row["UNPHASED"]
             and sum(v for k, v in row.items() if k not in COUNTS) == rec,
             f"{label}: inconsistent phase counts or sources")


def _old(row):
    counts = {k: row[k] for k in COUNTS}
    sources = {k[7:]: v or 0 for k, v in row.items() if k.startswith("source_")}
    return {**dict.fromkeys(SOURCES, 0), **counts, **sources}


def _phase(row, arm):
    return {**dict.fromkeys(SOURCES, 0), **{k: row[arm + "_" + k] for k in COUNTS},
            **row[arm + "_sources"]}


def _validate_baseline(z, tables):
    names = _check_names(z)
    donors = _unique(_tsv(z, "methods/donors.tsv"), lambda r: r["donor"], "donors")
    _require(donors, "Empty donor manifest")
    contigs = _unique(_tsv(z, "figures_and_tables/phase_continuity.tsv"),
                      lambda r: (r["donor"], r["chrom"]), "continuity")
    _require({d for d, _ in contigs} == set(donors), "Continuity donor set mismatch")
    autosomes = {}
    for d, r in donors.items():
        nuclear = r["contigs"].split(",")
        _require(len(nuclear) == len(set(nuclear)) == r["selected_nuclear_contigs"]
                 and set(nuclear) | {"total"} == {c for name, c in contigs if name == d},
                 f"{d}: incomplete or duplicate nuclear chromosomes")
        sex = [pair for pair in SEX_PAIRS if pair[0] in nuclear]
        _require(len(sex) == 1, f"{d}: unknown sex chromosome IDs, check the reference")
        autosomes[d] = [c for c in nuclear if c not in sex[0]]
        _require(autosomes[d], f"{d}: empty autosome set")
        totals = Counter()
        for c in nuclear + ["total"]:
            q = contigs[d, c]
            _require(q["verified"] is True and q["species"] == r["species"],
                     f"{d} {c}: unverified or inconsistent continuity")
            values = _old(q)
            _check_phase(values, f"{d} {c}")
            if c == "total":
                _require(all(totals[k] == v for k, v in values.items()),
                         f"{d}: chromosome totals disagree with continuity")
            else:
                _require(re.fullmatch("[0-9a-f]{64}", q["records_sha256"] or ""),
                         f"{d} {c}: missing or invalid baseline digest")
                totals.update(values)
        _require(all(totals[k] == r[name] for k, name in zip(
            COUNTS, ("vcf_records", "phase_eligible_records", "phased_sites", "phase_blocks"))),
            f"{d}: continuity totals disagree with donor manifest")
        paths = ("final_nuclear_vcf", "vcf_index", "phase_summary", "contigs")
        tables["previous_file_manifest"].append({
            k: r.get(k) for k in ("donor", "species", "reference", "sex", "vcf_records", *paths)
        })
        tables["previous_nuclear"].append({k: v for k, v in r.items() if k not in paths})
        if r.get("core_phased") is not None and r.get("core_blocks") is not None:
            delta = r["phased_sites"] - r["core_phased"]
            blocks = r["phase_blocks"] - r["core_blocks"]
            tables["previous_core"].append(dict(
                donor=d, delta_phased=delta, delta_blocks=blocks, delta_pairs=delta - blocks,
                delta_pct=_ratio(delta - blocks, r["core_phased"] - r["core_blocks"], 100)))
    path = "figures_and_tables/assembly_summary.tsv"
    if path in names:
        for row in _tsv(z, path):
            if row["donor"] in donors:
                _require(row["observed_chromosomes"] == row["expected_chromosomes"],
                         f"{row['donor']}: incomplete assembly comparison")
                tables["previous_assembly"].append(row)
    return donors, contigs, autosomes


def _coverage(z, donors, autosomes):
    result = {}
    for path in _check_names(z):
        if not path.endswith("_harvest.zip"):
            continue
        with ZipFile(io.BytesIO(z.read(path))) as session:
            for member in _check_names(session):
                found = re.fullmatch(r"jobs/coverage_(.+)/outputs/coverage\.json", member)
                if not found or found[1] not in donors:
                    continue
                d = found[1]
                data = _json(session, member)
                _require(d not in result and data["sample"] == d, f"{d}: duplicate or wrong coverage")
                cv = data["coverage"]
                regions = _unique(cv["rows"], lambda r: r["region"], d)
                all_auto = regions["AUTOSOMES"]
                depth = all_auto["mean_depth"]
                _require(math.isclose(depth, donors[d]["mean_autosomal_depth_x"], abs_tol=0.0005),
                         f"{d}: coverage disagrees with rounded validation depth")
                for key in ("length", "depth_sum"):
                    _require(sum(regions[c][key] for c in autosomes[d]) == all_auto[key],
                             f"{d}: inconsistent autosomal coverage {key}")
                for c in autosomes[d] + ["AUTOSOMES"]:
                    r = regions[c]
                    _require(r["length"] > 0 and math.isclose(
                        r["depth_sum"] / r["length"], r["mean_depth"]),
                        f"{d} {c}: invalid depth")
                for cutoff in ("10", "20"):
                    _require(math.isclose(all_auto["fraction_at_least"][cutoff],
                                          donors[d]["fraction_at_least_" + cutoff]),
                             f"{d}: coverage breadth disagrees with validation")
                ratios = cv["contig_to_autosomal_mean_ratios"]
                x = next(x for x, _ in SEX_PAIRS if x in donors[d]["contigs"].split(","))
                result[d] = (regions, ratios[x])
    _require(result.keys() == donors.keys(), "Missing coverage for " + ", ".join(donors.keys() - result.keys()))
    return result


def _flat(r):
    out = {k: v for k, v in r.items() if k not in ("screened", "truth")
           and (isinstance(v, (int, float, str)) or v is None)}
    for arm in ("old", "new"):
        out.update({arm + "_" + k: v for k, v in _phase(r, arm).items()})
    return out


def _check_rates(r, label):
    def check(key, a, b):
        _require(r[key] == _ratio(r[a], r[b]), f"{label}: inconsistent {key}")

    for arm in ("old_", "new_"):
        for kind in ("", "_snp", "_indel", "_other"):
            check(arm + "phased_fraction" + kind, arm + "phased" + kind, arm + "eligible" + kind)
        if arm + "nocall_fraction" in r:
            check(arm + "nocall_fraction", arm + "nocall_records", arm + "records")
    for kind in ("snp", "indel", "other"):
        check("retained_fraction_" + kind, "retained_" + kind, "old_eligible_" + kind)
    check("discordant_link_fraction", "discordant_links", "retained_links")


def _check_audit(r, old, d, c, autosomes):
    label = f"{d} {c}"
    _require(r["passed"] is True and (r["donor"], r["chrom"]) == (d, c)
             and sorted(r["native_autosomes"]) == sorted(autosomes),
             f"{label}: failed, incomplete or mismatched chromosome audit")
    _require(r["old_records_sha256"] == old["records_sha256"],
             f"{label}: baseline records SHA256 mismatch")
    for name in ("new_records_sha256", "new_caller_records_sha256"):
        _require(re.fullmatch("[0-9a-f]{64}", r[name] or ""), f"{label}: invalid {name}")
    for k in ("span_n50_bp", "largest_block_sites", "largest_span_bp"):
        _require(old[k] == r["old_" + k], f"{label}: original {k} mismatch")
    _require(Counter(_old(old)) == Counter(_phase(r, "old")),
             f"{label}: original counts or phase sources mismatch")
    _require(r["genotype_records_checked"] == r["new_records"],
             f"{label}: incomplete genotype audit")
    _check_rates(r, label)
    for arm, change in (("old", "lost"), ("new", "gained")):
        _check_phase(_phase(r, arm), label + " " + arm)
        kinds = ("snp", "indel", "other")
        for key in ("eligible", "phased"):
            prefix = arm + "_" + key
            _require(sum(r[prefix + "_" + k] for k in kinds) == r[prefix],
                     f"{label}: inconsistent {prefix}")
        for kind in kinds:
            _require(r["retained_" + kind] + r[change + "_" + kind] == r[arm + "_eligible_" + kind],
                     f"{label}: inconsistent {kind} retention")
        _require(r["discordant_links"] <= r["retained_links"] <= r[arm + "_links"] <= r["shared_snp_pairs"]
                 and r["retained_links"] + r[change + "_links"] == r[arm + "_links"],
                 f"{label}: inconsistent phase links")


def _check_pooled(d, summary, rows, tables):
    _require(summary["autosomes"] == len(rows), f"{d}: incomplete autosomal audit")
    _check_rates(summary, d)
    pooled = _flat(summary)
    flat = [_flat(r) for r in rows]
    for k in set(flat[0]) - set(("chrom", "passed", "donor")):
        if k.endswith(("sha256", "span_n50_bp")) or "fraction" in k:
            continue
        if k not in pooled and k not in ("old_nocall_records", "new_nocall_records"):
            continue
        if type(flat[0][k]) is int:
            reducer = max if "largest_" in k else sum
            _require(reducer(r.get(k, 0) for r in flat) == pooled[k], f"{d}: pooled {k} mismatch")
    for arm in ("old", "new"):
        source = arm + "_sources"
        merged = Counter()
        for r in rows:
            merged.update(r[source])
        _require(merged == Counter(summary[source]), f"{d}: {source} mismatch")
        for k in (*COUNTS, "eligible_snp", "phased_snp", "links"):
            _require(arm + "_" + k in pooled, f"{d}: missing pooled {arm} {k}")
    _require(summary["genotype_records_checked"] == summary["new_records"], f"{d}: genotype check mismatch")
    bands = summary.get("distance") or []
    for i, band in enumerate(bands):
        for arm in ("old", "new"):
            for key in ("pairs", "same_ps"):
                name = arm + "_" + key
                _require(all(len(r[name]) == len(bands) for r in rows)
                         and sum(r[name][i] for r in rows) == band[name],
                         f"{d}: distance bin {i} {name} mismatch")
            _require(band[arm + "_fraction"] == _ratio(band[arm + "_same_ps"], band[arm + "_pairs"]),
                     f"{d}: distance bin {i} fraction mismatch")
        tables["linkage_distance"].append(dict(band, donor=d))


def _screened(d, rows, screened, matched, tables):
    counts, truth = [], []
    for r in rows:
        part = r.get("screened") or r.get("truth")
        if not part:
            continue
        if "truth" in r and r["truth"]:
            _require(part["phase_source"] == "final_gather", f"{d}: non-final assembly evidence")
        for key, output in (("counts", counts), ("truth", truth)):
            for w in part.get(key) or []:
                _require((w["donor"], w["chrom"]) == (d, r["chrom"]), f"{d}: mismatched window")
                output.append(w)
    for output in (counts, truth):
        _unique(output, lambda x: (x["chrom"], x["start"], x["end"], x["kind"], x["method"]), d)
    for kind in ("snp", "indel"):
        total = screened.get("het_" + kind)
        if total:
            if counts:
                selected = [w for w in counts if w["kind"] == kind and w["method"] == "cap"]
                _require(len(selected) == screened["windows"] and all(
                    sum(w[k] for w in selected) == n for k, n in total.items()),
                    f"{d}: screened {kind} counts mismatch")
            tables["screened_recovery"].append(dict(
                total, donor=d, kind=kind, windows=screened["windows"], screened_bp=screened["screened_bp"]))
    tables["screened_windows"].extend(counts)
    tables["barney_windows"].extend(truth)
    metrics = screened.get("assembly") or {}
    method = "cap"
    if matched:
        method = "gatk"
        metrics = {"dv": matched["original"], method: matched["staged"]}
    if not metrics:
        return
    shared = {}
    if truth:
        updates = [w for w in truth if w["method"] == method and w["kind"] == "snp"]
        for name, key in (("shared_original_discordant", "dv_shared_discordant"),
                          ("shared_staged_discordant", "shared_discordant"),
                          ("shared_pairs", "shared_linked")):
            shared[name] = sum(w[key] for w in updates)
            if matched:
                _require(shared[name] == matched["shared" if name == "shared_pairs" else name],
                         f"{d}: assembly {name} mismatch")
    for m in ("dv", method):
        metric = metrics[m]
        _require(metric["donor"] == d and metric["method"] == m, f"{d}: wrong assembly comparison")
        if truth:
            snps = [w for w in truth if w["method"] == m and w["kind"] == "snp"]
            for k in ("linked", "discordant", "phase_pairs"):
                _require(sum(w[k] for w in snps) == metric["pairs" if k == "phase_pairs" else k],
                         f"{d}: assembly {m} {k} mismatch")
        tables["barney_assembly"].append(dict(metric, **shared))


def _source_map(source, donor, baseline, staged, vcf):
    """Check GATK's per-contig map, including the unchanged sex chromosomes."""
    d = donor["donor"]
    _require(source["sample"] == d and all(source[k] == donor[k] for k in ("species", "reference", "sex"))
             and set(source["contigs"]) == set(donor["contigs"].split(",")),
             f"{d}: inconsistent source map")
    for c, r in source["contigs"].items():
        if (d, c) in staged:
            expected, prefix = staged[d, c], "new_"
            _require(r["origin"] == "staged_autosomal" and (not vcf or r.get("vcf") == vcf),
                     f"{d} {c}: staged source mismatch")
        else:
            expected, prefix = baseline[d, c], ""
            _require(r["origin"] == "production", f"{d} {c}: unexpected change to sex chromosome")
        for key in ("records", "records_sha256"):
            _require(r[key] == expected[prefix + key], f"{d} {c}: source map {key} mismatch")


def _updates(z, donors, baseline, autosomes, tables):
    names = _check_names(z)
    units = sorted(n for n in names if n.startswith("units/summary__") and n.endswith(".json"))
    _require(bool(units) != bool({"final.json", "audit.json"} & names),
             "Expected one complete DV40 or GATK results archive")
    manifest = _unique(_tsv(z, "donors.tsv"), lambda r: r["donor"], "update") if "donors.tsv" in names else {}
    sampling, matched, gather, staged = {}, {}, {}, {}
    if units:
        version = "DV40"
        summary = _unique((_json(z, n) for n in units), lambda r: r["data"]["donor"], "DV40")
        if "sampling.tsv" in names:
            sampling = _unique(_tsv(z, "sampling.tsv"), lambda r: (r["donor"], r["chromosome"]), "sampling")
        audits = {n[6:-5]: n for n in names if n.startswith("units/audit__") and n.endswith(".json")}
    else:
        version = "GATK"
        _require({"final.json", "audit.json"} <= names, "Incomplete GATK results, final audit required")
        final = _json(z, "final.json")
        summary, audits = final["donors"], _json(z, "audit.json")
        gather = _json(z, "gather.json") if "gather.json" in names else {}
        matched = (final.get("matched") or {}).get("donors", {})
        _require(matched.keys() <= summary.keys(), "Unexpected assembly donor")
        for message in (final.get("warnings") or []) + (final.get("reasons") or []):
            tables["update_warnings"].append(dict(donor="panel", version=version, warning=str(message)))
    _require(summary and summary.keys() <= autosomes.keys(), "Missing or unknown update donors")
    _require("donors.tsv" not in names or manifest.keys() == summary.keys(), "Update donor manifest mismatch")
    expected = {(d, c) for d in summary for c in autosomes[d]}
    _require({f"audit__{d}__{c}" for d, c in expected} == audits.keys(),
             "Incomplete or unexpected update chromosome audits")
    _require("sampling.tsv" not in names or expected == sampling.keys(), "Sampling chromosome set mismatch")
    for d in manifest or summary:
        if units:
            receipt = summary[d]
            _require(receipt["unit"] == "summary__" + d and f"units/summary__{d}.json" in names,
                     f"{d}: wrong summary receipt")
            meta = receipt["data"]
            whole, passed = meta["whole_autosomes"], meta["pass_qc"]
            status = meta["status"]
            path, index = meta.get("vcf"), meta.get("index")
            group = "gather__" + d
            if f"units/{group}.json" in names:
                gathered = _json(z, f"units/{group}.json")
                _require(gathered["unit"] == group and gathered["id"] == receipt["parents"][group]
                         and (not path or path == gathered["data"].get("vcf")),
                         f"{d}: gathered file mismatch")
            col = "temporary_autosomes_vcf"
            for message in (meta.get("warnings") or []) + (meta.get("reasons") or []):
                tables["update_warnings"].append(dict(donor=d, version=version, warning=str(message)))
        else:
            whole, passed = summary[d], final["passed"]
            status = "STAGED ONLY"
            meta = gather.get("gather__" + d, {})
            path, index = meta.get("vcf"), meta.get("csi")
            col = "staged_autosomes_vcf"
        _require(type(passed) is bool, f"{d}: missing final QC decision")
        _require(not path or path != donors[d].get("final_nuclear_vcf"),
                 f"{d}: staged VCF path matches original nuclear VCF")
        if not passed:
            status = "HOLD"
            tables["update_warnings"].append(dict(donor=d, version=version, warning="Final QC did not pass"))
        for key, value in ((col, path), ("csi", index)):
            recorded = manifest.get(d, {}).get(key)
            _require(not recorded or not value or recorded == value, f"{d}: manifest {key} mismatch")
        tables["temporary_file_manifest"].append(
            {"donor": d, "status": status, col: path or manifest.get(d, {}).get(col),
             "csi": index or manifest.get(d, {}).get("csi")})
        rows, sample = [], []
        for c in autosomes[d]:
            key = f"audit__{d}__{c}"
            if units:
                unit = _json(z, audits[key])
                _require(unit["unit"] == key and unit["id"] == receipt["parents"][key],
                         f"{d} {c}: audit receipt ID mismatch")
                r = unit["data"]
            else:
                r = audits[key]
            _check_audit(r, baseline[d, c], d, c, autosomes[d])
            rows.append(r)
            staged[d, c] = r
            row = dict(_flat(r), version=version)
            s = sampling.get((d, c)) or r.get("sample_stats")
            if s:
                stats = r.get("sample_stats") or s
                for k in ("source_mapped", "retained_mapped", "observed_fraction"):
                    _require(s[k] == stats[k], f"{d} {c}: {k} mismatch")
                    row[k] = s[k]
                src, tgt = s.get("source_x", s.get("source_mean_x")), s.get("target_x", s.get("target_mean_x"))
                _require(stats.get("source_mean_x", src) == src and stats.get("target_mean_x", tgt) == tgt
                         and math.isclose(src, donors[d]["mean_autosomal_depth_x"], abs_tol=0.0005)
                         and 0 <= s["retained_mapped"] <= s["source_mapped"]
                         and _ratio(s["retained_mapped"], s["source_mapped"]) == s["observed_fraction"],
                         f"{d} {c}: inconsistent sampling")
                sample.append((src, tgt, s["source_mapped"], s["retained_mapped"]))
            tables["paired_chromosomes"].append(row)
        _check_pooled(d, whole, rows, tables)
        source = f"sources/{d}.json"
        if not units and source in names:
            _source_map(_json(z, source), donors[d], baseline, staged, path)
        _screened(d, rows, meta.get("screened") or {}, matched.get(d), tables)
        q = dict(_flat(whole), donor=d, status=status, version=version, qc_passed=passed,
                 decision=meta["status"] if units else final.get("decision"))
        if sample:
            _require(len(sample) == len(rows) and len({s[:2] for s in sample}) == 1,
                     f"{d}: incomplete or inconsistent sampling")
            src, tgt = sample[0][:2]
            source, kept = sum(s[2] for s in sample), sum(s[3] for s in sample)
            q.update(source_x=src, target_x=tgt, source_mapped=source,
                     retained_mapped=kept, observed_fraction=_ratio(kept, source))
        tables["paired_donors"].append(q)
    return staged


def _panel(donors, baseline, autosomes, depths, staged, tables):
    versions = {r["donor"]: r["version"] for r in tables["paired_donors"]}
    chroms = tables["autosomal_contigs"]
    for d, data in donors.items():
        version = versions.get(d, "previous")
        regions, x_ratio = depths.get(d, ({}, None))
        mean = regions["AUTOSOMES"]["mean_depth"] if regions else data["mean_autosomal_depth_x"]
        q = dict(donor=d, species=data["species"], sex=data["sex"], version=version,
                 autosomes=len(autosomes[d]), source_x=mean, source_10x=data["fraction_at_least_10"],
                 source_20x=data["fraction_at_least_20"], X_ratio=x_ratio)
        old, current = Counter(), Counter()
        for c in autosomes[d]:
            prior = _old(baseline[d, c])
            counts = _phase(staged[d, c], "new") if d in versions else prior
            old.update(prior)
            current.update(counts)
            row = dict(donor=d, species=data["species"], chrom=c, version=version, **counts)
            if regions:
                depth = regions[c]["mean_depth"]
                row.update(source_depth_x=depth, relative_depth=_ratio(depth, mean))
            chroms.append(row)
        q.update(current)
        q.update({"old_" + k: old[k] for k in COUNTS})
        q.update(yield_pct=_ratio(current["phased"], current["eligible"], 100),
                 old_yield_pct=_ratio(old["phased"], old["eligible"], 100))
        tables["autosomal_panel"].append(q)
    # Keep species and reference separate, even when two groups share contig names.
    if depths:
        for row in chroms:
            peers = [r["relative_depth"] for r in chroms if r["donor"] != row["donor"]
                     and r["species"] == row["species"] and r["chrom"] == row["chrom"]
                     and donors[r["donor"]]["reference"] == donors[row["donor"]]["reference"]
                     and r["relative_depth"] is not None]
            if peers and row["relative_depth"] is not None:
                median = statistics.median(peers)
                row.update(peer_median=median, depth_diff_pct=(
                    (row["relative_depth"] / median - 1) * 100 if median else None))


def load_archives(validation: Path, coverage: Path | None = None,
                  update: Path | None = None) -> dict[str, list[dict]]:
    """Build QC tables from completed exports, without extracting or running archive code.

    A missing optional report yields an empty table. A submitted update must
    cover every autosome of each updated donor and match the original record
    hashes. Negative release decisions remain visible when audits are complete.
    """
    tables = {key: [] for key in TABLES}
    try:
        with ZipFile(validation) as z:
            donors, baseline, autosomes = _validate_baseline(z, tables)
        depths, staged = {}, {}
        if coverage is not None:
            with ZipFile(coverage) as z:
                depths = _coverage(z, donors, autosomes)
        if update is not None:
            with ZipFile(update) as z:
                staged = _updates(z, donors, baseline, autosomes, tables)
        _panel(donors, baseline, autosomes, depths, staged, tables)
    except (BadZipFile, KeyError, TypeError, IndexError, AttributeError, csv.Error) as exc:
        raise ValueError(f"Incomplete or malformed QC archive: {exc}") from exc
    return tables
