# Donor phasing figures

Run `scripts/wgs_phasing/plot_donor_qc.py` after harvesting reports. It reads saved results on the machine where you invoke it. It never submits jobs, opens a VCF, runs a caller or changes production files. A report can be built offline.

## One-time setup

Use Python 3.10 or later. The repository includes the plotter and its support files. Both BJP installation targets put the launcher, runtime modules and fonts in `$BJP_PREFIX/bin/wgs_phasing/`. Run the tests from the source checkout.

ReportLab 4 draws all vector figures using the bundled Lato fonts. PNG output also needs the Poppler command `pdftoppm` or the Python package PyMuPDF. Use `--no-png` to run with ReportLab alone. To keep dependencies separate from the phasing environment, run the following from a shell with Python 3.10 or newer.

```bash
repo="$HOME/000_000_repo_staging/align_pipelines_TET"
python3 -m venv "$HOME/.venvs/tet-qc"
"$HOME/.venvs/tet-qc/bin/python" -m pip install -r "$repo/scripts/wgs_phasing/donor_qc/requirements.txt"
if ! command -v pdftoppm >/dev/null; then
    "$HOME/.venvs/tet-qc/bin/python" -m pip install 'PyMuPDF>=1.24'
fi
```

The plotter works independently of the rest of the checkout. Keep the launcher and the entire `donor_qc` directory together. To run the included tests from the checkout, use this command.

```bash
cd "$HOME/000_000_repo_staging/align_pipelines_TET/scripts/wgs_phasing" &&
"$HOME/.venvs/tet-qc/bin/python" -B -m unittest discover -s donor_qc -t . -v
```

## Rebuild the report

These examples use the paths on ash. Point them at the corresponding completed archives for another run. Supply a new output directory each time. Without `--out`, the program creates a timestamped directory in the working directory.

```bash
py="$HOME/.venvs/tet-qc/bin/python"
plot="$HOME/000_000_repo_staging/align_pipelines_TET/scripts/wgs_phasing/plot_donor_qc.py"
validation="$HOME/Tet_Phasing_Validation_Results.zip"
coverage="$HOME/Tet_Phasing_Final_Check_20261216_084349.zip"
```

**Original panel only**

```bash
"$py" "$plot" --validation "$validation" --coverage "$coverage" --out "$HOME/qc_original"
```

**Original versus 40× DeepVariant, including the historical appendix**

```bash
"$py" "$plot" --validation "$validation" --coverage "$coverage" \
  --update "$HOME/Tet_DV40_Temporary_Results.zip" \
  --history "$HOME/Tet_DV40_Figures.zip" --out "$HOME/qc_dv40"
```

For the December 2026 comparison this rebuilds all 16 figures. Without `--history`, the report omits the two historical pages about family and Hi-C evidence and the other primates, and shows the original assembly check without the historical models. The optional appendix uses only the seven archived history tables, verified as a set because the accompanying commentary describes those specific experiments.

**Original versus staged GATK**

After the final report exists, use the completed GATK archive as the update. The example uses the original validation as its baseline. It does not mix in temporary DV40 calls.

```bash
rollout=/mnt/beegfs/home/b/WGS_Phasing_Finalization/gatk_autosomes_20261216
"$py" "$plot" --validation "$validation" --coverage "$coverage" \
  --update "$rollout/Tet_GATK_Rollout_Results.zip" --out "$HOME/qc_gatk"
```

**Replay a figure ZIP when the source reports are unavailable**

```bash
"$py" "$plot" --tables "$HOME/Tet_DV40_Figures.zip" --out "$HOME/qc_replay"
```

This uses the saved `figdata/*.tsv` tables only. It also works on output ZIPs from the new command. Replay checks count consistency. Use the raw validation and update ZIPs for the full record hash and audit checks. The two modes are mutually exclusive.

## Inputs and checks

| Input | Purpose |
| --- | --- |
| `--validation` | Required for fresh analyses. Uses the donor manifest and verified chromosome continuity table. Also reads original assembly comparisons when available. |
| `--coverage` | Optional final-check harvest. Adds chromosome-level source depth, peer comparisons and X/autosome ratios. Without it the panel uses the rounded depth and breadth in validation. |
| `--update` | Optional. Choose one completed 40× DeepVariant or staged GATK report. The archive contents determine the method and the set of updated donors. |
| `--history` | Optional original figure ZIP for fixed historical evidence. No donor measurements are embedded in the repository. |
| `--date YYYY-MM-DD` | Sets the printed report date. Defaults to the current local date. |

The importer expects the Tet panel reference identifiers and report schemas used by the validation, DV40 and GATK workflows. It checks chromosome membership, original record hashes, phase counts, genotype checks and summary totals. It also checks source maps and linked receipts where supplied. A change of reference or archive schema requires reviewing `inputs.py`. The renderer uses the reported groups, keeps Chinobo separate from the bonobo, and paginates over the available donors. All donors outside the update retain their original data.

A partial or mismatched chromosome audit stops the run before it publishes output. When complete chromosome audits have a negative overall QC decision, the report is marked **HOLD** and the command exits with code 2. Check `run.json` and `figdata/update_warnings.tsv` if present. A normal exit means the report rendered. DV40 remains preliminary and GATK remains staged. Neither is promoted.

## Outputs and interpretation

- The bookmarked PDF contains the chosen panel, paired figures where supported and the original reference checks. The first page links to each section.
- `vector/` contains a PDF for each figure. `png/` contains 180 dpi copies by default. Change resolution with `--dpi`.
- `figdata/` holds the underlying TSVs. The original and candidate manifests can contain internal sample identifiers and absolute cluster paths. Keep the results ZIP internal.
- `run.json` records input names and SHA-256 digests, plotting version, denominators, status, warnings and page order. A portable ZIP includes the book, figures, manifest and tables. Use `--no-zip` to omit it.

Phase yield divides phased records by eligible heterozygous records in each file. Pooled percentages use summed counts. A missed heterozygote never enters that denominator. NoCall rates use all VCF records when available. Comparisons use only native autosomes. Original nuclear totals can include eligible sex-chromosome intervals.

Read and Hi-C bars combine each source with its linked category. Phase sets are local to one donor, chromosome and file. Shared-link orientation uses the same SNP pairs in both versions. Changes in observed site counts, link coverage or phase yield alone do not prove improved accuracy. The assembly pages identify the actual donors and windows with a matched comparison. The legacy `barney_assembly` and `barney_windows` table names can also contain other assembly donors, so always use the donor column.

For DV40 the 40× target applies to calling. Full-depth evidence was used for read phasing, followed by population phasing. Family and Hi-C evidence can differ between versions. The comparison measures the combined effect of those changes.

## Extending the figures

- `inputs.py` reads and checks archives. Add new source formats here and preserve the normalized table names.
- `panel.py`, `paired.py` and `reference.py` render the three sections. Add a page to its section's `render(ctx)` function using `start` and `end` from `drawing.py`.
- `cli.py` assembles the report and exports tables. `test_inputs.py` and `test_report.py` use synthetic data only.
- `fonts/OFL.txt` contains the SIL Open Font License for Lato. Keep it with the font files.
