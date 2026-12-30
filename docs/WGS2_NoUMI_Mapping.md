# WGS_2 mapping without UMIs

## Scope and decisions

Proceed with the five supplied WGS_2 R1/R2 pairs, without UMI extraction,
UMI-aware duplicate marking, or molecular consensus. The user confirmed adapter
well **B9**. The FASTQ probe found 151-base genomic reads, 8-base index reads,
and no expected 12-base header UMI in its sampled prefixes. The subsequent
bounded delivery-folder search found no run metadata. These observations do not
establish what remains in the sequencing archive; recovery is not a prerequisite
for this authorized analysis.

WGS_2 is an independent human male sample outside the tetraploid experiment.
There was one physical library sequenced across five lanes in two runs. Its
karyotype is presumed normal, not measured. This mapping stage makes no claim
about whether future variants are inherited, acquired, clonal, or mosaic.

This update implements **reference preparation, whole-reference mapping, combined
coordinate duplicate marking, and basic alignment/coverage QC**. For the complete calling/phasing workflow, use `submit_wgs2_pipeline.py`;
see `WGS2_Full_Pipeline.md`. The mapping-only launcher retains its original scope. The previous
`wgs2_phase.nf` prototype, receipt bridge, mandatory UMI gates, BWA/Picard pathway,
and custom phase stitching are not used. Do not use the old prototype launcher
for this run.

## Programs and rationale

| Component | Selected implementation | Reason and limit |
|---|---|---|
| Workflow | Existing Nextflow DNA processes, included by `wgs2_map.nf` | Reuses the actual mapping/sort/fixmate/merge/markdup implementation. Native path outputs and `-resume` provide task recovery; no external completion receipt system is needed. |
| Reference | T2T `chm13v2.0_maskedY_rCRS.fa.gz` analysis set | Uses CHM13 autosomes/X, HG002 Y with Y PARs masked, and rCRS mitochondrial sequence. This is an explicit analysis FASTA choice, not a claim that generic hs1 files are interchangeable. The full reference is indexed and mapped, including X/Y/mitochondrial sequence. |
| Reference transfer | `curl`, followed by `gzip` decompression in a compute task | Retrieves the public analysis FASTA when an existing local FASTA is not supplied. Decompression errors and transfer failures stop the task. It downloads reference data, not software. |
| FASTQ subdivision | Existing installed `split_read_files` | Reuses the compiled paired-read streaming helper. Eight chunks per lane is an initial configurable restart/concurrency choice, not a measured optimum. Paired chunk numbers are joined explicitly. |
| Mapper | Installed `minimap2/2.28`, `-ax sr` | Retains the established DNA mapper. UMI transport supplied no reason to replace it with BWA-MEM2. This does not claim minimap2 is universally more accurate. Raw CASAVA comments are not copied into SAM optional fields with `-y`. |
| Reference indexing | `minimap2 -x sr -I 8G` | The indexing preset determines stored minimizer parameters. The complete human reference fits one index part at this bound; multipart indexes have mapping-quality limitations. The existing DNA index process lacked the short-read preset. |
| Mate preparation | `samtools sort -n`, `fixmate -m`, coordinate `sort` | Preserves the established prerequisites for coordinate duplicate marking. Intermediate streams are uncompressed; both sorts receive explicit memory and temporary-file settings. |
| Duplicate marking | Installed `samtools/1.20 markdup -m t` after merging all lanes | Compares paired coordinates/orientation across the complete physical library. No barcode condition and no read-group restriction. Duplicate reads are flagged and retained, not deleted. The optional optical subclassification is not requested; no optical-duplicate count is claimed. |
| Basic QC | `samtools stats` and `samtools coverage` | Native compiled routines supply alignment/insert-size summaries and per-contig alignment depth/breadth. These are distinct outputs, requiring two BAM passes. No genome-wide per-base stream is sent through Python. |
| Submission | Small Python SLURM launcher | Resolves explicit paths, stages only the workflow files required on compute nodes, and submits a two-core Nextflow controller. It does not install or compile analysis programs. |

All five lane read groups have `SM:WGS_2` and the same
`LB:WGS_2.single_NEB_library`. `ID` and `PU` remain distinct for each instrument,
run, flowcell, and lane. Neither I1 nor I2 is an input to this no-UMI workflow.
No artificial RX tags are generated. No adapter or quality trimming is applied
by this baseline.

## Running and recovery

Extract the archive into `/home/b/align_pipelines_TET`, preserving relative paths.
Only changed/new deployable files are included. No software build is required
for this update; it uses the already installed compiled splitter and modules.

```bash
python3 /home/b/align_pipelines_TET/scripts/wgs_phasing/submit_wgs2_mapping.py --submit
```

The defaults are in `wgs2_mapping.json`. The installed splitter path follows
the supplied current Makefile's `install-bjp` destination:
`/nvme/software/packages/align_pipelines/bjp/bin/split_read_files`.
If the actual deployment differs, supply `--splitter /absolute/existing/path`.
Missing selected inputs fail before submission with their exact paths.

The launcher also locates the installed Nextflow wrapper's existing cached
runtime JAR and stages it once under the run root. This avoids depending on
`/home` on compute nodes or downloading a workflow engine inside a job.
`--nextflow-jar /absolute/path/nextflow-VERSION-one.jar` overrides discovery.
If no existing runtime is found, the launcher reports that missing requirement;
it does not install Nextflow.

Useful overrides are `--reference`, `--output-root`, `--partition`, `--threads`,
`--mem-gb`, `--chunks`, `--max-concurrent`, and `--time`. A supplied reference must
be the intended complete analysis FASTA. Changing its biological sequence is a
new reference choice, not merely a filename change. `--config` selects a different
JSON configuration. Omitting `--submit` prints the selected work without creating
run directories; this preview is optional.

The default run root is `/mnt/beegfs/home/b/WGS2_PhasePilot/no_umi`. Work, logs,
temporary files, workflow code needed by compute nodes, and Nextflow state remain
on BeeGFS. The launcher prints its launch/log directory and controller job ID.
The same command uses native Nextflow `-resume`. Preserve the work directory and
Nextflow task cache; published BAMs alone are not a complete Nextflow cache.

Every task and the controller default to seven days. Mapping tasks reserve 16
total CPUs and 48 GB; the mapper's worker count accounts for concurrent I/O,
fixmate, and sorting. At most four mapping tasks run concurrently initially to
bound shared-filesystem sorting pressure; this is adjustable and must be tuned
from the run trace rather than treated as a measured throughput optimum.

Restart boundaries are completed split tasks, mapping chunks, merge, duplicate
marking, and QC tasks. The existing round-robin splitter cannot resume midway
through a lane. Merge, duplicate marking, and QC likewise restart their current
task after interruption. Completed upstream products remain reusable. This is
task-level recovery, not arbitrary mid-command checkpointing.

The reused DNA process interfaces also emit indexes for chunk and merged BAMs.
Those indexing passes are retained in this focused update to preserve the
existing process contracts; the final BAM index is needed by downstream users.

## QC interpretation and downstream work

`samtools coverage` uses MAPQ >=20, base quality >=20, and flag exclusions 3844
(unmapped, secondary, QC-failed, duplicate, supplementary). These are explicit
descriptive QC settings, not new variant-caller filters or pass/fail thresholds.
Its depth is **alignment depth**, not overlap-corrected independent-molecule
depth. Its breadth is bases with at least one eligible observation; it does not
report the fraction at 10x or 20x. The reference-length denominator includes
masked sequence. `samtools stats` retains its broader all-read summary scope.

The legacy splitter checks FASTQ structure, read counts and decompression errors,
but does not validate every paired QNAME. The earlier probe established matching
IDs only in the sampled prefix. No full-input synchronization validation is claimed.

The full calling/phasing extension is now implemented. See
`WGS2_Full_Pipeline.md` for its one-command launcher, separate software setup,
complete outputs, male/PAR handling and conservative phase interpretation.
`WGS2_CHM13_Tool_Decisions.md` records current choices and primary sources.
The old two-anchor stitching rule and UMI-dependent prototype are not used.

## Verification performed

Real local execution used Nextflow 25.10.0, minimap2 2.28, samtools 1.20, and the
repository's compiled splitter on a controlled five-lane paired-read fixture.
Both the existing-FASTA route (20 tasks) and downloaded-gzip route (15 tasks)
completed. All 100 read records were retained; exactly eight records belonging
to four deliberate cross-lane duplicate pairs were marked. The final BAM had
exactly five source read groups, one sample, one library, and no RX tags.

A relaunch from a different staged source/config directory reused all 20 tasks
through native Nextflow caching. Unequal mate counts failed in the splitter.
The rendered controller passed Bash syntax checks and a mocked submission check;
no cluster job was submitted during these tests. Live SLURM/module behavior,
full-data quality, disk use and runtime still require the actual WGS_2 run.

## Sources

- Existing supplied repository: `workflows/align_dna.nf`, thread budgeting in
  `workflows/align_atac.nf`, `src/split_read_files.cpp`, and `Makefile`.
- Current user coding/SLURM/module guides 01-04 supplied with this project.
- [T2T analysis-set README](https://s3-us-west-2.amazonaws.com/human-pangenomics/T2T/CHM13/assemblies/analysis_set/README.txt).
- [minimap2 manual](https://lh3.github.io/minimap2/minimap2.html).
- [samtools 1.20 markdup](https://www.htslib.org/doc/1.20/samtools-markdup.html).
- [samtools 1.20 coverage](https://www.htslib.org/doc/1.20/samtools-coverage.html).
- [Nextflow task caching and resume](https://docs.seqera.io/nextflow/cache-and-resume).
- The prior `WGS2_Methods_Reevaluation_20261113.md` contains the broader comparison
  and its uncertainty limits. This decision supersedes its UMI-dependent baseline
  for WGS_2; it does not adopt its unsupported inherited-only sample-scope wording.
