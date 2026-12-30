# H20961 and C8861: native-reference quality assessment

This add-on evaluates the completed H20961 human and C8861 chimpanzee runs. It reuses their existing BAMs, normalized nuclear variant calls, reference manifests, and QC. It does not repeat mapping, variant calling, phasing, or haplotagging, and it does not modify those genomic products. The retired pilot sample is excluded.

## Run

After placing the supplied scripts in `/home/b/align_pipelines_TET/scripts/wgs_phasing/`:

```bash
module purge
module load miniforge/3 phasing/1.0
python /home/b/align_pipelines_TET/scripts/wgs_phasing/submit_wgs_quality.py --submit
```

Without `--submit`, the launcher checks the selected inputs and prints the plan without submitting jobs. It uses the existing module installation and Slurm directly; no new software installation or Nextflow run is required.

Defaults are both samples, all checks, `foreground_b`, four CPUs and 16 GB per analysis task, and a seven-day job time limit. The report task requests one CPU and 4 GB. The time limit is an allocation ceiling, not an estimated runtime. Variant audits run as a two-sample array; chimp resource preparation precedes chimp sample QC. The report is scheduled after the analysis jobs finish, including failures, so diagnostic output can still be collected.

Available selections are `--samples H20961`, `--samples C8861`, and `--stage variants`, `--stage chimp`, or `--stage report`. `--stage report` collects existing results; it does not repair missing analysis results. Analysis resources can be changed with `--cpus`, `--mem-gb`, `--partition`, and `--time`; `--max-concurrent` limits simultaneous variant-array tasks.

## Existing inputs

The default cohort root is `/mnt/beegfs/home/b/WGS_Cohort`. Paths below are relative to that root; `{sample}` is `H20961` or `C8861`, and `{species}` is `human` or `chimp`, respectively.

| Input | Relative path |
|---|---|
| Native alignment | `samples/{sample}/mapping/{sample}.bam` |
| Existing BAM index | Adjacent `.bam.bai` or `.bam.csi` |
| Physical-library duplicate statistics | `samples/{sample}/mapping/markdup_stats/*.markdup.txt` |
| Complete normalized nuclear callset | `samples/{sample}/calls/{sample}.nuclear.normalized.vcf.gz` |
| Completed sample QC | `samples/{sample}/qc/{sample}.qc.json` |
| Native reference and existing FASTA index | `references/{species}/reference.fa` and `reference.fa.fai` |
| Contig roles, lengths, and PAR intervals | `references/{species}/reference_manifest.json` |
| Qualified chimp population chromosomes | `chimp_population/western_chimpanzee/resources/chromosomes/{contig}/panel.bcf`, adjacent index, and `panel.json` |

These paths follow the completed cohort workflow's published output layout. The QC JSON supplies sample, species, and sex metadata; the reference manifest determines contig roles and sex-chromosome/PAR handling. The chimp resource must match its recorded native assembly `GCA_028858775.2`, western population, and eleven-donor roster. Missing panel positions are never invented as homozygous-reference calls.

## What is measured

**Both samples — variant and mapping QC.** The audit streams the existing nuclear VCF and reports record counts, SNP/indel/multiallelic categories, literal PASS versus unset/failed filters, genotype classes, GQ/DP distributions, allele-depth balance, transition/transversion counts, coordinate order, and REF agreement with the indexed native FASTA. Sex-chromosome observations use manifest PAR boundaries and declared sex. Missing genotypes, missing annotation fields, and boundary-ambiguous events are represented explicitly. DP/AD are caller-reported values; they are not fresh BAM pileups or genome-wide coverage measurements. `samtools flagstat` supplies alignment-category counts, and existing duplicate statistics are copied into the assessment.

**H20961 — existing identity and contamination QC.** The completed human QC is included in the report. The add-on does not rerun human ancestry or contamination inference merely to reproduce existing results. Review measured marker counts and estimates in the original QC alongside the new variant audit.

**C8861 — lane consistency.** Somalier compares each sequencing lane and the combined alignment using native chimp markers and the existing cohort QC read-group handling. Review relatedness together with jointly callable marker counts and IBS0. Lane consistency supports the conclusion that runs represent the same genotype; it does not independently prove that this genotype belongs to donor 8861. Lane-versus-combined comparisons also share reads and are not independent replicates.

**C8861 — exploratory contamination estimates.** The add-on selects accessible autosomal biallelic SNPs from the existing eleven-donor western panel, requires complete diploid panel genotypes, recomputes allele frequencies, retains AF 0.15–0.85, spaces selected candidates by at least 10 kb, and evenly subsamples to at most 60,000 markers. At least 5,000 markers are required. Selected REF alleles are checked against the native reference. Derived resource PASS labels describe this explicit resource-selection policy and do not relabel sample calls.

VerifyBamID2 resources use four SVD components and the explicit small-reference-panel override. Sample estimates use two and four PCs, seed 12345, MAPQ at least 20, and base quality at least 13. FREEMIX is retained both as a fraction and a percentage. Two/four-PC agreement is a sensitivity check, not two independent measurements. Eleven donors are a very small reference panel: estimates are exploratory and are not calibrated to establish a clean sample, a universal detection limit, or freedom from every contaminant species/population. Insufficient-marker results remain inconclusive. No new chimp ancestry classification or automatic contamination pass/fail cutoff is imposed.

## Outputs and resumption

All assessment outputs default to:

```text
/mnt/beegfs/home/b/WGS_Cohort/quality_assessment
```

| Product | Relative path beneath assessment output |
|---|---|
| Human-readable overview | `WGS_quality_summary.md` |
| Machine-readable overview | `WGS_quality_summary.json` |
| Small results/diagnostics archive to return | `WGS_quality_results.zip` |
| Variant metrics per sample | `samples/{sample}/variants/{sample}.variant_audit.json`, `.tsv`, `.md` |
| Alignment/duplicate metrics | `samples/{sample}/variants/{sample}.mapping_audit.json` and associated logs/statistics |
| Chimp combined QC | `samples/C8861/chimp/C8861.chimp_qc.json` |
| Chimp lane identity details | `samples/C8861/chimp/C8861.identity.json` and associated Somalier tables/logs |
| Chimp contamination estimates | `samples/C8861/chimp/C8861.contamination.pc2.json`, `C8861.contamination.pc4.json`, and tool outputs |
| Prepared chimp marker/SVD resources | `chimp_assets/` |
| Per-launch plan, script snapshot, job IDs, Slurm logs | `launches/quality_*/` |

The returned ZIP contains reports and bounded job diagnostics, not copies of the BAM/VCF/reference inputs. Keep the assessment directory for reusable intermediate resources. Each launch prints its submitted job IDs and an exact `sacct` command.

After interrupted jobs have stopped, rerun the same launcher command. Valid completed component results can be reused; changed input signatures invalidate relevant cached results. The launcher checks for active quality jobs before resubmission, and worker locks protect concurrent writes. An overall completed report means the requested QC executed, not that the sample is biologically error-free. Inspect incomplete checks, inconclusive estimates, and flags before interpreting measurements.

Job-local temporary files are created in a unique owned directory beneath the launch and cleaned on exit. Retained results, logs, and reusable resources remain under the assessment directory; no temporary work is directed to `/tmp`.

## Independent benchmarking still needed

This add-on performs descriptive quality assessment. **It does not measure variant precision/recall, truth-based switch error, or independently establish donor identity.** Internal read/population agreement and historical calls from the same Illumina reads cannot supply independent truth.

The supplied pair preflight explicitly records `long_read_inputs: null` for both donors. Project documents report collaborator-held long-read/Iso-Seq data pending transfer but give no matched individual IDs, filenames, or usable paths. The earlier bounded inventory searched Illumina delivery/output folders; it does not establish that long-read resources are absent elsewhere. No validated same-donor benchmark VCF plus confidence BED was identified. H20961 must not be equated to an unrelated GIAB or other benchmark donor without provenance.

For quantitative small-variant accuracy benchmarking, supply all of:

1. A donor-matched benchmark VCF/BCF, its existing index, sample ID, version, and provenance showing how its truth status was established independently of these query calls.
2. A benchmark confident-region BED, with its coordinate convention and version, defining where precision/recall can legitimately be evaluated.
3. The exact FASTA reference used for both benchmark and query calls, with index, contig naming, assembly/version, and checksums or sequence-identity evidence. Coordinate conversion needs explicit validation and an evaluation mask; a shared assembly name alone is insufficient.
4. Donor/line matching evidence, relevant stock or clone history, and any caveats such as relatives included in reference resources. Phase accuracy additionally requires reliable truth phase and phase-block boundaries.

If the available independent evidence instead consists of long-read BAM/FASTQ files or two phased haplotype assemblies, provide their exact paths, donor identities, technology, reference/alignment provenance, and approximate coverage/completeness. Those can support a separately qualified comparator and reliable evaluation mask; a FASTA assembly alone is not an already validated benchmark VCF. External donor verification can also use an independently obtained genotype fingerprint with trusted sample provenance.

## Method references

- Existing project implementation: `scripts/wgs_phasing/cohort_qc.py` is reused for lane identity logic.
- [Somalier](https://github.com/brentp/somalier) and its [v0.3.7 site-handling source](https://github.com/brentp/somalier/blob/v0.3.7/src/somalierpkg/common.nim).
- [VerifyBamID2 custom-resource documentation](https://github.com/Griffan/VerifyBamID#generating-your-own-resource-files) and [v2.0.3 option/validation source](https://github.com/Griffan/VerifyBamID/blob/v2.0.3/main.cpp).

This document describes the submitted checks, not observed results from the new cluster run.

## Local validation

49 tests passed using small synthetic BAM/VCF/FASTA fixtures with pysam and mocked scheduler/native executable boundaries. These cover REF checking, multiallelic allele depths, missing fields, PAR boundaries and haploid representations, native chimp marker selection, SVD output contracts, the reused lane-fingerprint helper path, stale-output recovery, generated shell quoting and cleanup, Slurm array accounting, and failed-stage report collection. They do not validate execution of the installed cluster Somalier/VerifyBamID2 binaries or establish biological accuracy; the submitted run is the first execution of this add-on on these production inputs.

The archive adds three scripts, their tests, and this document. It reuses the existing repository's `scripts/wgs_phasing/cohort_qc.py`, which the launcher stages alongside the new workers. No existing pipeline source file is replaced.
