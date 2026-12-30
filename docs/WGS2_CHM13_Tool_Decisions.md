# WGS_2: implemented choices and reasons

Updated 2026-11-14. This document replaces the earlier UMI/BWA/Picard draft.
It describes the workflow launched by `submit_wgs2_pipeline.py`, not the retired
`wgs2_phase.nf` prototype. WGS_2 is an independent male sample, outside the
tetraploid experiment. Adapter well **B9** is confirmed. One physical library
was sequenced in five lanes across two runs. The delivered UMIs are unavailable;
the user authorized analysis without them. No variant-origin claim follows from
the genotype model.

No available evidence establishes one universally best mapper/caller combination
for this exact sample and reference. The choices below have concrete functional
reasons; where an accuracy comparison has not been performed, that remains an
empirical limitation rather than a claimed advantage.

| Program or resource | Implemented choice and actual reason | Alternative and limit of the decision |
|---|---|---|
| Nextflow | Reuse the existing DNA processes and native task cache. Add analysis processes to the same root workflow so completed mapping stays reusable. The real local upgrade test reused all 20 prior mapping tasks. | A new Python scheduler would duplicate dependency/recovery machinery. No receipt bridge, hash gate, or mandatory dry run is used. |
| `split_read_files` | Keep the existing compiled paired FASTQ splitter and explicit chunk matching. This exposes independently reusable mapping units. | A new Python FASTQ implementation adds work without an established benefit. The splitter's limitation is task-level lane recovery, not mid-file restart. |
| CHM13 analysis FASTA | Official CHM13v2.0 autosomes/X, HG002 Y with Y PAR masking, and rCRS mitochondria. This is the native assembly of the selected panel. [1] | Generic `hs1` FASTAs can differ in Y/mitochondrial content. Graph/ancestral mapping is unnecessary for this native-panel test. No population reads are remapped. |
| minimap2 2.28 | Retain the installed mapper and `-ax sr` path. Build the index with the short-read preset and `-I8G`, avoiding a multipart human index. [2] | BWA-MEM2 is credible, but UMI-tag transport did not establish a reason to replace working minimap2 code. No head-to-head CHM13 accuracy improvement has been measured here. Neither raw CASAVA comments nor artificial UMIs are inserted as SAM tags. |
| samtools 1.20 | Name sort, `fixmate -m`, coordinate sort, merge, then `markdup -m t` once across the entire library. Retain flagged duplicates. One `LB`, five distinct lane `RG`s; no read-group restriction on duplicates. `merge -c` preserves the original RG IDs across chunks. [3] | Picard would add a JVM and an alternate duplicate implementation without available UMIs to exploit. No `RX`, `--barcode-tag`, UMI consensus, or optical-duplicate classification is asserted. Coordinate collisions between distinct molecules remain possible without UMIs. |
| DeepVariant 1.10.0 WGS | Maintained human Illumina small-variant model; raw VCF, gVCF and normalized calls are retained. Official runner generates its own commands; examples, inference and postprocessing are separate cached tasks. No BQSR or separate indel realignment. [4] | FreeBayes and HaplotypeCaller remain valid alternatives. This choice is not proof of superior accuracy on minimap2/CHM13. HaplotypeCaller does not require known sites merely to call variants. This model is not a validated low-frequency mosaic, structural-variant, or copy-number assay. |
| Native DeepVariant source deployment | Compile DeepVariant 1.10.0 as the normal build user; deploy native executables separately and use the official matching model weights. All build/cache/temp files belong in the dedicated BeeGFS setup tree, with scoped cleanup after successful deployment/validation. | This follows the user’s explicit deployment choice. The source-build/deployment scripts use Miniforge-managed environments and the actual ash host report. Both official models and runtime relocation were exercised locally; native compilation/calling on ash remains unexecuted. No accuracy benefit from compilation is claimed. |
| bcftools 1.20 | Reference-checked normalization and sorting, indexed variant operations and concatenation. Preserve multiallelic sites, FILTER, GT allele identities, and the complete emitted callset. [5] | The old blanket GQ30/DP10 variant subset is removed. Normalization does not split multiallelic genotypes or repair mismatched REF alleles silently. |
| Native 1KGP panel | Published CHM13 2504-person unrelated biallelic panel with its CSI. Native scaled maps include separate chrX PAR maps. Data are used directly, without panel FASTQ mapping or GRCh38 liftover. [6] | The 2504 subset is an unrelated subset of the larger family panel, not an intrinsically higher-quality callset. A European-only subset would discard haplotypes without demonstrated improvement; use the global panel and report ancestry fit. |
| SHAPEIT5 5.1.1 `phase_common --reference` | Implements single-target reference-panel phasing using matching alleles and native maps. Keep the pinned release's actual defaults rather than transplanting parameters used to build the reference panel. The tested binary reports automatic PBWT depth/modulo. [7] | `phase_rare` is not a replacement for single-target reference mode. Off-panel target sites are not phased by this route. Beagle/Eagle are reasonable comparisons, but no WGS_2 truth establishes an advantage. |
| Auxiliary reference genotypes | Use explicit DeepVariant gVCF reference blocks to add observed homozygous-reference panel SNPs to the statistical input. Missing variants are never assumed 0/0. Require block GT0/0, GQ≥20 and MIN_DP≥1; omit overlapping variant spans. The auxiliary MAC floor follows SHAPEIT's PBWT marker criterion and is configurable. [4,7] | These are auxiliary markers only; no original variant is removed and they are not added to the final variant-only master. GQ20 is a nominal model-confidence choice, not a measured accuracy guarantee or calibrated optimum. |
| WhatsHap 2.8 | Read-based `phase --indels` supplies independent local phase from paired reads. Its exact sample/RG matching, PS representation, and haplotag implementation are used directly. [8] | The old custom two-anchor stitching rule has no established confidence calibration and is removed. No pseudo-read confidence score is invented. Physical phase remains separately accessible even where the composite prioritizes population phase. |
| Composite output | Population phase at supported original sites; independently oriented physical blocks among remaining supported heterozygotes. A remaining block needs two heterozygotes to express relative phase. Preserve all original records and genotype allele multisets. | Two remaining heterozygotes are a representational minimum, not a statistical confidence threshold. A private site with only population-assigned physical anchors can remain unphased in the composite while its measured local link remains in the separate read-phase VCF. No claim of chromosome-wide physical stitching. |
| mosdepth 0.3.15 | Overlap-corrected paired-read depth, chromosome summaries and ≥10x/≥20x breadth without a Python genome-wide pileup. Current release reduces interval/depth memory use. [9] | Basic samtools alignment depth remains separately labeled; it is not the same evidence unit. The implemented mosdepth MAPQ/flag filters are descriptive QC, not caller filters. No base-quality-filter claim is made for mosdepth. |
| Somalier 0.3.7 | Native CHM13 marker fingerprints compare lanes and place the sample against labeled 1KGP reference genotypes. Only a small indexed marker BAM is extracted, then split by RG. Reference sketches come from existing panel genotypes. [10] | Self-described ancestry does not select a panel subset. Classifier output is not an ancestry-fraction estimate or a fine-scale French/German/English/Czech inference. Low-depth lane fingerprints are reported without an invented pass threshold. |
| verifyBamID2 2.0.3 | Estimate contamination with ancestry adjustment, using custom native-coordinate SVD resources derived from the same existing panel. Its documented custom-resource marker requirements are applied to that SVD input. [11] | GRCh38 SVD coordinates cannot simply be used on CHM13 alignments. Contamination is a model estimate, not a hardcoded biological pass/fail decision. |
| Mitochondrial branch | Separate bcftools haploid small-variant calls plus retained per-position AD/ADF/ADR/DP evidence; high explicit depth cap. This provides a dominant-sequence summary without forcing chrM into the nuclear phasing model. | This is not a dedicated heteroplasmy assay. Linear-reference boundary effects, NUMTs, depth filtering and omitted low-frequency alleles limit interpretation. A circular-aware/heteroplasmy workflow is a different validated analysis. |
| Python/pysam | Connect tools, check small headers, preserve variant/genotype identity, stream final merges and produce compact reports. | Heavy alignment/variant parsing stays in established compiled tools where possible. Python is not a replacement for a whole-genome per-read pileup. |

## Male sex-chromosome handling

The reported male sex sets the initial model; normal XY has not been measured.
DeepVariant haploid support reweights genotype probabilities on non-PAR X/Y;
its VCF encoding can remain diploid-format homozygous. That encoding does not
establish two biological copies. X PARs use the diploid model because Y PARs are
masked in the alignment reference. Statistical phasing runs separately on X
PAR1/PAR2 with their own maps. Non-PAR X and Y need no diploid phasing; their
original calls remain present. A chromosome-wide `--haploids` SHAPEIT invocation
would reimpute heterozygotes and is not used. [1,4,7]

## Sources

1. [T2T analysis-set README](https://s3-us-west-2.amazonaws.com/human-pangenomics/T2T/CHM13/assemblies/analysis_set/README.txt).
2. [minimap2 manual](https://lh3.github.io/minimap2/minimap2.html).
3. [samtools 1.20 markdup](https://www.htslib.org/doc/1.20/samtools-markdup.html) and [merge](https://www.htslib.org/doc/1.20/samtools-merge.html).
4. DeepVariant 1.10 [details](https://github.com/google/deepvariant/blob/r1.10/docs/deepvariant-details.md), [haploid support](https://github.com/google/deepvariant/blob/r1.10/docs/deepvariant-haploid-support.md), [gVCF support](https://github.com/google/deepvariant/blob/r1.10/docs/deepvariant-gvcf-support.md), [official runner](https://github.com/google/deepvariant/blob/r1.10/scripts/run_deepvariant.py).
5. [bcftools documentation](https://samtools.github.io/bcftools/bcftools.html).
6. [Native CHM13 panel study](https://pmc.ncbi.nlm.nih.gov/articles/PMC11888259/), [released panel README](https://s3-us-west-2.amazonaws.com/human-pangenomics/T2T/CHM13/assemblies/variants/1000_Genomes_Project/chm13v2.0/Phased_SHAPEIT5_v1.1/README.txt), [author resources](https://github.com/JosephLalli/phasing_T2T).
7. [SHAPEIT phase_common](https://odelaneau.github.io/shapeit/docs/documentation/phase_common/) and [maintained source](https://github.com/odelaneau/shapeit). Runtime help/logs from 5.1.1 take precedence over older website defaults.
8. [WhatsHap guide](https://whatshap.readthedocs.io/en/latest/guide.html).
9. [mosdepth](https://github.com/brentp/mosdepth) and [0.3.15 release](https://github.com/brentp/mosdepth/releases/tag/v0.3.15).
10. [Somalier](https://github.com/brentp/somalier), [ancestry method](https://github.com/brentp/somalier/wiki/ancestry).
11. [verifyBamID2 README, including custom resource requirements](https://github.com/Griffan/VerifyBamID).
