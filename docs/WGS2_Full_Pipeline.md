# WGS_2: native CHM13 calling and phasing workflow

The implemented workflow covers the supplied five paired FASTQ lanes through reference
indexing, alignment, duplicate marking, nuclear small-variant calling, panel
preparation, population/read phasing, physical haplotagging and QC. It extends
the existing repository; it does not require the retired `wgs2_phase.nf`
prototype, UMI recovery, new sequencing, or population-panel read remapping.

WGS_2 is an independent human male sample, not a tetraploid-panel donor. One
physical library was sequenced across all five lanes. Adapter well B9 is
confirmed. The delivered UMIs are unavailable, and the authorized workflow uses
no UMI extraction or artificial RX tags. Normal karyotype is an assumption, not
a measurement. A diploid/haploid genotype model does not establish whether
variants are inherited or acquired.

## Deploy and run

The archive is cumulative: extract its contents into
`/home/b/align_pipelines_TET`, preserving relative paths. It includes all changes
from the previous mapping-only update plus the downstream workers and setup.
Existing unrelated RNA/ATAC workflow files are not replaced.

**Native source-build deployment is supplied separately from analysis.**
Follow `scripts/wgs_phasing/setup/README.md`: normal-user source build with
Miniforge-managed environments, administrator deployment of `phasing/1.0`,
then normal-user installed inference validation and scoped cleanup. No system
Python or container runtime is used. Full native compilation/calling on ash
remains to be executed using those scripts.

Keep mapping controller 145610 running. After it finishes and software is
installed, resume through the full launcher. Do not run two controllers against
the same output/cache root concurrently. Setup cleanup only removes its own
BeeGFS build/cache/temp tree and retains logs; mapping results and Nextflow work
are preserved. Alternative maintained installations can be selected with
`analysis_module` and `deepvariant_root`.

Once software is deployed, this is the full run command:

```bash
python3 /home/b/align_pipelines_TET/scripts/wgs_phasing/submit_wgs2_pipeline.py --submit
```

That command downloads the reference and population data if not supplied,
builds the minimap2 index, and launches all downstream stages. No second
calling/phasing submission is required. Existing working mapping tasks are
reused through native Nextflow `-resume`. The old
`submit_wgs2_mapping.py --submit` remains mapping-only; the new launcher defaults
to `--stage all`. Both use `wgs2_mapping.json` and the same output/cache root.

Defaults:

- Output/work root: `/mnt/beegfs/home/b/WGS2_PhasePilot/no_umi`.
- Partition: `foreground_b`; controller and every task: seven days.
- Controller: 2 CPUs, 6 GB. Mapping: 16 CPUs, 48 GB, eight chunks per lane.
- Each DeepVariant stage: 8 CPUs, 48 GB; 24 nuclear chromosomes.
- Each phasing task: 4 CPUs, 24 GB; 22 autosomes plus separate PAR units within the X task.
- Sample QC: 8 CPUs, 32 GB. Shared QC-resource construction: 8 CPUs, 64 GB.
- `max_forks=4` limits concurrent tasks **per process**, not total jobs across different stages.

These are configurable initial allocations, not measured full-data resource
requirements or a wall-clock estimate. The trace/report records actual task
runtimes and resources; queue delay is separate. Existing Nextflow engine
binaries are staged to BeeGFS rather than downloaded in the controller.

Supported launcher overrides include `--config`, `--output-root`, `--reference`,
`--panel`, `--deepvariant-root`, `--analysis-module`, `--partition`, `--threads`,
`--mem-gb`, `--chunks`, `--max-concurrent`, `--call-threads`, `--call-mem-gb`,
`--phase-threads`, `--phase-mem-gb`, `--time`, and `--nextflow-jar`.
The JSON additionally exposes QC/resource allocation and auxiliary-reference
marker thresholds. `--panel` requires the native BCF's matching `.csi` beside it.

To enter from an existing duplicate-marked BAM, supply `--bam` together with
`--reference` for its exact FASTA. The BAM must have its matching `.bam.bai` or
`.bai` index beside it and the expected WGS_2 lane/sample metadata. This skips
FASTQ/splitter checks and mapping. It is not necessary when the previous mapping
run's Nextflow work/cache still exists: simply run the full launcher normally.

Omitting `--submit` prints the selected work; preview is optional. Before
submission, selected files and native executable/model paths are checked cheaply. There
is no full-data scan, mandatory pilot, hash comparison or separate validation job.

## What runs

| Step | Work and recovery boundary |
|---|---|
| Reference | Download/decompress the official `chm13v2.0_maskedY_rCRS.fa.gz`, build FAI, then build minimap2 short-read index. |
| Mapping | Existing compiled paired splitter → minimap2 `-ax sr` per chunk → name sort/fixmate/coordinate sort. Explicit paired chunk matching and task-private temporary paths. |
| Library BAM | Merge all chunks, retaining five RG IDs and one LB; mark coordinate duplicates once across all lanes. Retain every duplicate-flagged record. |
| Nuclear calls | For each chr1–22/X/Y: official DeepVariant example generation → inference → postprocessing/normalization, as three separately cached tasks. Keep raw VCF and gVCF. |
| Native resources | Download published 2504-sample CHM13 BCF+CSI, autosomal/native PAR maps and official PAR BED. Prepare small native-coordinate ancestry/contamination assets from those genotypes. |
| Population phase | Normalize/match exact alleles; add eligible observed reference genotypes from gVCF; phase against the global panel with SHAPEIT5. X PAR1/PAR2 use separate invocations/maps. |
| Physical phase | WhatsHap `phase --indels` on eligible diploid biallelic variants and paired reads; retain independent local PS blocks. |
| Final variant views | Stream original calls into population-only, physical-only and conservative composite VCFs; verify original record and genotype-allele preservation. Include unphased Y/non-PAR X. |
| Haplotagging | WhatsHap tags the BAM using only the physical diploid phase sites, with HP+PS. Complete raw/normalized calls remain independent of this site subset. |
| QC | samtools summaries; mosdepth overlap-corrected coverage; five lane/combined Somalier fingerprints and ancestry projection; verifyBamID2 contamination; phase coverage/block/conflict summaries. |
| Mitochondria | Separate dominant-sequence haploid calls plus AD/ADF/ADR/DP/fraction evidence; not a nuclear diploid phasing task. |
| Summary | One Markdown/JSON summary of observed QC, calling scope, phased/unphased counts and phase-block evidence. |

The reference panel is about 11 GB compressed; processing copies and ordinary
BAM/DeepVariant working files add further storage. Do not interpret panel size
as the total run footprint. The full reference and panel stay on BeeGFS and
individual jobs access indexed regions rather than copying population FASTQs.

## Variant and phase semantics

All emitted nuclear calls are retained. Normalization checks REF against the
exact FASTA, left-aligns and sorts while preserving multiallelic representation,
FILTER and genotype allele identities. There is no blanket GQ30/DP10 variant
filter. Phasing eligibility is narrower than calling: PASS, supported biallelic
sequence alleles, called diploid genotype, unique position and diploid region.
Unsupported/multiallelic/filtered/missing calls remain in every final variant view,
with an explicit unphased reason.

Auxiliary reference genotypes are supplied only by explicit DeepVariant
reference blocks: GT0/0, GQ≥20, MIN_DP≥1, PASS or unfiltered reference-block FILTER,
matching REF, and no overlap with either raw or normalized nonreference calls.
Only panel SNPs with MAC≥5 are added by default, matching SHAPEIT's PBWT marker
count criterion. These thresholds are configurable via `aux_min_gq` and
`aux_min_mac`. The GQ criterion is a nominal model-confidence cutoff, not measured
accuracy. All original eligible shared variants remain regardless of panel MAC.
Auxiliary homozygous-reference markers aid the copying model and are not inserted
into the final variant-only master. Absence of a variant record is never used as
evidence of homozygous reference.

The three final nuclear VCFs have different interpretations:

| File suffix | Interpretation |
|---|---|
| `.population.vcf.gz` | SHAPEIT's statistical phase at supported original sites. Off-panel sites remain present, unphased. |
| `.reads.vcf.gz` | WhatsHap physical phase blocks from the reads. Independent blocks have independent orientations. |
| `.phased.vcf.gz` | Population phase where available; independent physical blocks among remaining supported heterozygotes. No invented anchor-based stitching. |

Each has FORMAT/PS and FORMAT/PHS phase source/reason annotations. A private
variant that is read-linked only to population-assigned sites can be unphased in
the composite; the measured relationship is preserved in `.reads.vcf.gz`.
The minimum two remaining heterozygotes in a physical composite block expresses
relative phase, not an accuracy guarantee. A full chromosome statistical PS is
an inferred phase scope, not evidence that one physical molecule spans it.

In the physical haplotag BAM, interpret **CHROM + PS + HP together**. HP1 in one
PS is not necessarily the same chromosome copy as HP1 in another PS. No paternal
or maternal labels are assigned. The code does not build two purportedly complete
haplotype FASTAs from unresolved independent blocks.

Male non-PAR X/Y receive DeepVariant's haploid likelihood adjustment. Their GT
encoding can still have two identical allele indices; it is preserved instead
of rewriting PL fields to pretend a different caller representation. X PARs are
diploid; the Y PAR sequence is masked. This initial model does not test for
mosaicism or copy-number changes, and the presumed normal karyotype is not
converted into an observed QC result.

The separate mitochondrial output is a dominant-allele summary and read-count
resource. It is not validated for heteroplasmy quantification. NUMTs and the
linear-reference circular boundary remain limitations; minority alleles are not
fully represented by a haploid genotype call.

## Main published outputs

All paths below are under `/mnt/beegfs/home/b/WGS2_PhasePilot/no_umi`.

| Location | Contents |
|---|---|
| `reference/` | Prepared FASTA/FAI and minimap2 index |
| `WGS_2.bam`, `WGS_2.bam.bai`, `WGS_2.markdup.txt` | Final combined duplicate-marked BAM, index and duplicate metrics |
| `calls/chromosomes/` | Per-chromosome raw/normalized VCFs, gVCFs and calling metadata |
| `calls/WGS_2.nuclear.normalized.vcf.gz` | Complete normalized nuclear variant master, with TBI |
| `calls/WGS_2.nuclear.g.vcf.gz` | Concatenated original nuclear gVCF, with TBI |
| `calls/mitochondria/` | Separate mitochondrial calls, pileup BCF and read-count table |
| `phasing/WGS_2.phased.vcf.gz` | Conservative complete nuclear composite, with CSI |
| `phasing/WGS_2.population.vcf.gz` | Complete population-only phase view, with CSI |
| `phasing/WGS_2.reads.vcf.gz` | Complete read-only phase view, with CSI |
| `phasing/` | Physical HP/PS-tagged BAM, index, per-chromosome products and phase summary |
| `qc/` | Basic alignment summaries and detailed `qc/sample/` reports |
| `resources/` | Released native panel/maps and derived native QC assets |
| `WGS_2.summary.md`, `WGS_2.summary.json` | Final integrated summary |
| `launches/<launch>/` | Controller stdout/stderr, parameters, Nextflow log, trace and run report |

The final summary waits for haplotagging as well as calling, phasing and sample
QC. Successful Nextflow completion establishes that all requested branches completed. Keep
work/cache files until the run and any desired reruns are complete. Calling
intermediates are durable Nextflow outputs, not auto-deleted scratch.

## Recovery and limits

Run the same launcher command again. Native Nextflow identifies completed tasks
from actual outputs and its cache. If inference fails, completed example
TFRecords remain reusable; if postprocessing fails, completed inference remains
reusable. No partially written TFRecord is accepted as completed output.
An interrupted individual stage restarts that stage. The splitter, merge,
duplicate marking, chromosome phasing and QC also have task-level recovery,
not arbitrary mid-command checkpoints.

Keep the output root, work directory and Nextflow cache. Do not run two
controllers concurrently against the same root. A changed scientific parameter
can correctly recompute affected downstream tasks. Changes to CPU/shard count
can regenerate DeepVariant examples because the shard representation changes.

Population/read phase agreement is an internal comparison, not a WGS_2 switch-
error measurement. No independent phase truth is available for this individual.
The reports quantify what was called/phased and observed evidence; they do not
certify every difficult CHM13 region. Native-to-ancestral HAL projection belongs
to the later coordinate-representation workflow and is not claimed here.

## Validation

Native-runtime correction: the unmodified official r1.10 command generator was
exercised with dependency mocks; all three adapter stages passed with substitute
inference executables and real samtools/bcftools. Explicit model paths, native
executable relocation, intermediate-file handling and launcher missing-runtime
checks passed. This is not a real DeepVariant inference test. The real mapping
fixture still reused all 20 cached tasks after this correction. Installer cleanup
checks verified success removes only owned staging, while ordinary failure and
logging failure retain it and return nonzero. Shell/Python/config syntax passed.

Earlier pipeline validation:

- Real Nextflow, minimap2 and samtools five-lane fixture: correct paired mapping,
  five RGs/one LB, all records retained, expected cross-lane duplicate flags.
- Upgrading to this full workflow reused all 20 completed mapping tasks.
- Full 124-task dependency graph executed with explicitly substituted downstream
  test workers; a repeat cached all 124 tasks. Removing one chromosome's inference
  output recomputed only its dependent branch and final gathers, while all 24
  example tasks and all mapping tasks stayed cached. This verifies orchestration,
  not DeepVariant inference accuracy.
- Real bcftools normalization/gather tests preserve multiallelic and missing
  genotypes and reject REF mismatch. Real mitochondrial pileup/calling exercised.
- Real SHAPEIT5 5.1.1 and WhatsHap 2.8 exercise reference/read phase, private-block
  handling, male PAR behavior, complete-call preservation and physical haplotagging. Auxiliary-marker tests verified inclusion/exclusion
  and that no auxiliary marker leaks into the final variant products.
- Real mosdepth 0.3.15 and Somalier 0.3.7 fixtures verify overlap-aware coverage,
  zero-coverage denominators, five lane fingerprints and ancestry-output parsing.
  Real verifyBamID2 2.0.3 resource construction and contamination estimation passed
  on a controlled unmixed donor fixture; insufficient markers remain inconclusive.
- Python and rendered shell syntax checks pass. Exact software solves/resource
  preparation passed. The earlier phasing/QC dependency solves do not establish the new native
  DeepVariant build or cluster installation.

Native DeepVariant source-build/deployment scripts are now included. Compilation
and installed native calling on ash/WGS_2 have not been executed here.
The earlier tests above validate their stated parts of the workflow; they do
not establish a working native DeepVariant installation. The source build and
actual native inference remain required deployment work.
Tool choice reasons and primary references are in `WGS2_CHM13_Tool_Decisions.md`.
