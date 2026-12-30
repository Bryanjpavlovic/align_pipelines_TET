# Native chimp population phasing

## Decision and launch

Use the already mapped, called and population-phased **T2T mPanTro3-v2.0 western chimpanzee panel** for **C8861**. It contains 11 donors / 22 haplotypes, on the same primary assembly used by the current chimp mapping: **GCA_028858775.2, NHGRI_mPanTro3-v2.0_pri**. No human coordinates, population-read remapping, or target remapping are needed.

Extract the archive into `/home/b/align_pipelines_TET/`, preserving its directory structure. Then queue this separate add-on behind the current cohort controller:

```bash
module purge
module load miniforge/3 phasing/1.0 nextflow/latest
python /home/b/align_pipelines_TET/scripts/wgs_phasing/submit_chimp_population.py --dependency 146404 --submit
```

If controller 146404 already finished successfully, `--dependency 146404` can be omitted. The launcher prints its controller ID, launch/log directory, exact resume command and results archive. It checks required cohort products after the predecessor succeeds. An unsuccessful predecessor does not release the dependent job.

The current cohort continues unchanged. This add-on reuses native normalized variants, gVCFs, and completed independent read phasing. It does not repeat mapping, DeepVariant, WhatsHap, or BAM haplotagging. H20961 is unaffected, and the retired WGS_2 sample is not an input.

## Exact population data

Public directory:

https://genomeark.s3.amazonaws.com/species/Pan_troglodytes/mPanTro3/assembly_curated/variants/

Each population has `mPanTro3_v2.0.pri.<population>.t2t.beagle4.biallelic_snps.autosomes.vcf.gz` plus `.tbi`:

| Population token | Donors | Released records | Records after our mask and marker filters |
|---|---:|---:|---:|
| `western_chimpanzee` | 11 | 9,501,610 | 6,844,716 |
| `central_chimpanzee` | 18 | 31,719,812 | 23,798,895 |
| `eastern_chimpanzee` | 19 | 22,843,801 | 16,518,880 |
| `nigerian_chimpanzee` | 9 | 15,563,948 | 11,550,753 |

All four files were fully downloaded and audited: 57 distinct donor names, complete diploid phased genotypes throughout, 23 autosomes, and no X/Y/mitochondrial panel. All released records say PASS, but this does not mean they passed the separately supplied accessibility mask. Variant lists differ across subspecies; absence from one list must not become a reference genotype. Their raw four-way exact-allele intersection has only 2,997,362 records, before accessibility and marker-integrity filtering. Pooled panels are not exposed in this release.

Upstream filenames say `beagle4`; actual VCF headers record **`beagle.22Jul22.46e.jar`**, a Beagle 5.4 release. Exact filenames, URLs, sizes, SHA256 values, rosters and chromosome aliases are pinned in `scripts/wgs_phasing/chimp_population_sources.json`. Download reuse and resumed partial transfers are checksum-verified. The four public releases are cached once for reuse across donors.

C8861 is **NS08860** in Han et al. supplementary Table S5; Tables S2 and S6 support **Pan troglodytes verus**, western chimpanzee. BioSamples are SAMN29543730 / SAMN29543812. Table S2 flags NS05224 as a likely first-degree relative. No exact target/alias hit occurs among the 57 native-panel names; names alone cannot exclude every undocumented biological overlap. See `docs/native_panel_audit/C8861_metadata.json`.

All 57 native sample names and subspecies also match Makova et al. supplementary Table S42; the compact crosswalk is included. For another chimp donor, require explicit `--samples`, `--sex` and `--population` after resolving its metadata. The C8861 default is not a universal chimp ancestry assignment. This implementation does not provide automatic unknown-chimp ancestry inference.

## Reference and marker qualification

The source uses assembly names such as `chr22_hap1_hsa21`; the project uses GenBank accessions, such as `CM054456.2`. The official assembly report and primary FASTA index establish all aliases and lengths. This is a contig-name change only: positions, REF and ALT are unchanged. Preparation restores missing header lengths from the native FASTA and rejects retained SNP REF mismatches with `bcftools norm -c e`.

Apply the positive, zero-based half-open accessibility intervals from `mPanTro3_v2.0.accessibility_mask.bb`. The consortium browser documentation specifies coverage within 25% of the median, mapping quality at least 50, and at least 90% Q20 bases. The ZIP includes portable, losslessly converted BED3 files for the 23 autosomes, with source and output checksums, avoiding another cluster converter installation.

Preparation removes **all records at a repeated position**, including split multiallelic sites, and monomorphic markers. It verifies biallelic A/C/G/T SNPs, complete phased GT, recomputed AC/AN, source rosters, sorted coordinates and mask membership. Independent full-file counts above precede the cluster's final FASTA REF check, which must pass before phasing.

The current released western mask plus these filters retains 6,844,716 markers. It does **not** reproduce the publication supplement's 5,325,379 retained sites; the released resources and that table differ. We record the exact reproducible policy rather than claim exact reproduction of the paper's final filter. See `docs/native_panel_audit/RESOURCE_AUDIT.md`.

## Tools and scientific decisions

| Component | Choice | Concrete reason |
|---|---|---|
| Population phase | Beagle 5.5, `beagle.27Feb25.75f.jar` | Actual SHAPEIT5 5.1.1 execution rejected the small western reference with its fewer-than-50-samples guard. Beagle completed the same real-genotype test and supports fixed phased reference haplotypes. This is compatibility evidence, not a claim of superior chimp accuracy. |
| Panel operations | Existing bcftools/HTSlib 1.20 and pysam | Indexed extraction, REF checking and preserved VCF/BCF semantics; already in `phasing/1.0`. |
| Genetic map | Explicit constant 1 cM/Mb in native coordinates | Matches the released analysis's modeling assumption. No qualified empirical map on this exact T2T assembly was substituted; this is not a measured recombination landscape. |
| Execution | Existing Nextflow and SLURM | Separate launch snapshot, task cache and resumable data acquisition using existing modules. |
| Read evidence | Reuse completed proper-pair physical phase | Population addition does not change read connectivity; another BAM pass is unnecessary. |

The exact official Beagle JAR, matching complete source, GPL license, provenance and optional offline build recipe are under `share/beagle/`. No container, system-Python dependency, module installation or software download occurs in compute jobs. Java comes from the already used Nextflow environment. Source-rebuilt and official JARs produced identical records in the executed comparison.

Beagle receives observed genotypes, fixed reference haplotypes, `impute=false`, seed 42 and explicit CPU/heap allocation. Confident target 0/0 observations come only from qualifying gVCF reference blocks (GQ >=20 and MIN_DP >=1). Missing variant-only records never imply 0/0. Auxiliary markers are removed from final products; every original variant record and genotype allele identity must be preserved. Even with `impute=false`, Beagle can impute missing GT, so missing target genotypes are excluded from its input and retained unchanged in full products.

Population phasing applies to eligible exact-shared autosomal SNP alleles. Private variants, indels, multiallelic and unsupported calls remain present with independent physical phase or explicit unphased status. Existing X products and master Y calls are retained. These panels contain no sex-chromosome reference.

## Files and interpretation

Existing inputs under `/mnt/beegfs/home/b/WGS_Cohort/`:

- `references/chimp/reference.fa`, `.fai`, `reference_manifest.json`.
- `samples/C8861/calls/C8861.nuclear.normalized.vcf.gz` and index.
- `samples/C8861/calls/chromosomes/C8861.<contig>.normalized.vcf.gz` and `.g.vcf.gz`, with indexes.
- `samples/C8861/phasing/chromosomes/C8861.<contig>.reads.vcf.gz` and CSI, plus existing X phase products/metrics.

New output root: `/mnt/beegfs/home/b/WGS_Cohort/chimp_population/western_chimpanzee/`.

| Relative path under new root | Meaning |
|---|---|
| `resources/assets/` | Four verified source VCFs/indexes and source manifest |
| `resources/chromosomes/<contig>/` | Qualified western `panel.bcf`, CSI, map and metadata |
| `samples/C8861/phasing/C8861.phased.vcf.gz` | Complete composite: population assignments where available, residual independent physical phase elsewhere |
| `samples/C8861/phasing/C8861.population.vcf.gz` | Complete population-only phase product |
| `samples/C8861/phasing/C8861.reads.vcf.gz` | Independently read-phased product retained from existing run |
| `samples/C8861/phasing/C8861.phase_summary.json` | Counts, provenance and consistency metrics |
| `samples/C8861/phasing/chromosomes/` | Per-chromosome products and metrics |
| `Chimp_population_results.zip` | Compact report to return for interpretation |
| `launches/`, `work/` | Staged source, logs, trace and task products needed for resume |

VCFs receive CSI indexes. Original outputs are preserved. The existing physical haplotag BAM still refers to **physical phase sets**: its HP tags must not be interpreted as newly inferred chromosome-wide population haplotypes. Physical-only blocks in the composite are not automatically oriented to population haplotypes; phase set and provenance fields matter. Labels do not identify the mother or father.

## Resources, resume and remaining scope

Defaults: 4 CPUs / 24 GB per preparation/phasing task, 16 GB Java heap, four concurrent tasks per process, foreground_b and seven-day limits. Controller: 2 CPUs / 6 GB. Temporary paths and staged code live in owned BeeGFS directories; neither `/tmp` nor nonshared home is used for compute work. Use the printed resume `sbatch` command after interruptions; retain work/cache directories until accepted outputs are archived.

Executed tests cover real public SNPs, actual native sequence, the population worker, invalid inputs and Nextflow scheduling/resume. They do not measure C8861 switch error or establish large human-panel accuracy. Eleven reference donors is a small panel; independent long-read/pedigree validation remains valuable. This add-on has not yet run on the user's cluster.

Projection of native phased variants and callable reference states to **Anc1 and AncV1** remains a separate downstream step, not implemented here. No ancestral-coordinate outputs are claimed. Native calling quality for nonhuman samples is also a separate assessment from population-phasing execution.

## Primary sources

- Population workflow: https://github.com/Lqh09/T2T-Great-Ape-Diversity
- T2T ape publication: https://doi.org/10.1038/s41586-025-08816-3
- Assembly/data catalog: https://github.com/marbl/Primates
- C8861 metadata: https://doi.org/10.1038/s41597-025-06124-z
- Native donor metadata: Makova et al. supplementary Table S42; compact matched records are included.
- Published phasing configuration: https://github.com/aabiddanda/haplotype-phasing/tree/non_human_t2t
- Beagle program/manual: https://faculty.washington.edu/browning/beagle/beagle.html
- Beagle methods: https://doi.org/10.1016/j.ajhg.2021.08.005
- SHAPEIT5: https://odelaneau.github.io/shapeit/docs/documentation/phase_common/
