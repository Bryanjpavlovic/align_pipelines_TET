# Validation performed before delivery

These are local development results, not a completed H20961/C8861 cluster run
or an independent biological accuracy benchmark. No retired tester data were
used by this cohort workflow or its tests.

| Component | Evidence |
|---|---|
| Inputs | All 24 recorded paths per selected donor exactly match the supplied successful pair-preflight report. One confirmed physical library per donor. |
| Reference qualification | Actual versioned chimp X/Y sequences (~190 Mb) passed PAR-boundary qualification, FASTA writing, samtools indexing/retrieval, Y-only masking and mitochondrial append. Altered/duplicated guards rejected. |
| Human reference logic | Synthetic fixtures passed exact autosome/X matching, permitted Y masking, rejection of other changes and owned-download cleanup. Full official human/cluster-graph comparison runs during reference preparation. |
| Calling | 15 tests passed: manifest roles/PARs, male/female selection, Y-PAR exclusion, native DeepVariant command generation, record/genotype preservation, normalization and gather. Real bundled bcftools operations were exercised on synthetic inputs. DeepVariant inference itself was not rerun locally. |
| Phasing | Three compound integration tests passed using actual WhatsHap 2.8 and HTSlib: proper/discordant mates, stale tag removal, retained local phase, all genotype classes, human two-PAR X, chimp one-PAR X, female X, empty contigs, missing-part rejection and complete BAM restoration. SHAPEIT execution was reused from the existing implementation, not independently rerun here. |
| QC | Eight tests passed, covering accession-named autosomes, full coverage denominators, zero-depth contigs, explicit unavailable nonhuman population estimates, scalar/vector INFO handling and human panel FILTER export. |
| Launcher | Nine tests passed: exact input selection, physical-library metadata, duplicate FASTQ/RG rejection, unsupported reference configurations, excluded tester, selected-stage validation and rendered shell syntax. |
| Duplicate scope | Actual samtools test retained independent-library fragments at identical coordinates while marking repeated molecules across lanes within one library. All alignment fields/SM/LB provenance checked. The local bundled samtools version differs from the cluster's 1.20. |
| Nextflow orchestration | The actual cohort DSL completed **112 local tasks** using synthetic inputs and mocked genomic workers: two humans sharing one reference (one female) and one chimp with two physical libraries. The fixture produced two indexes, four library duplicate-marking tasks, 11 nuclear chromosome calls, nine phase tasks and 15 haplotag tasks. |
| Resume | Repeating that exact workflow invocation reused **all 112 tasks from cache**. Deterministic chromosome/library/summary ordering was verified. |
| Analysis continuation | `--stage analysis` successfully reused published BAM/reference paths without executing reference preparation or mapping. Switching stages can change downstream task paths; use the unchanged original invocation for exact cached resume. |
| Cluster configuration | Nextflow parsed the production SLURM config. Native modules, seven-day limits, explicit shared temporary paths and disabled container/Conda execution were inspected. Actual cluster scheduling is still to occur. |

The orchestration fixture verifies task connectivity and output contracts. Its
mocked reference/calling/QC results are not evidence of biological correctness.
The reference tests use official chimp sex-chromosome sequence and synthetic
human sequence; the user's full cluster FASTAs were not mounted here.

The optional ancestral qualification helper has separate synthetic tests and an
independent code review. It remains a bounded SNP/reference-confidence check;
HAL execution on the project alignment and complete ancestral VCF production
are not claimed.
