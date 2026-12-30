# Native-reference WGS workflow: H20961 and C8861

This describes the original two-donor workflow. For the 28-donor release,
use the [final panel methods and export instructions](docs/Tet_Phase_Panel.md).


The two-donor workflow runs reference preparation, indexing, mapping, duplicate marking,
native variant calling, phasing, haplotagging and summaries for the selected pair.
Run the following from the source checkout only when repeating that workflow.

```bash
module purge
module load miniforge/3 phasing/1.0 nextflow/latest
cd /home/b/000_000_repo_staging/align_pipelines_TET
python3 -B scripts/wgs_phasing/submit_wgs_cohort.py --submit
```

The launcher prints the actual job ID, status command, log path, resume command,
and result ZIP. No installation or container is involved. All tasks use the
selected SLURM partition (default `foreground_b`) and a seven-day limit. Workflow
code and the existing Nextflow engine are staged onto shared BeeGFS before job
submission; source FASTQs stay where they are.

## Inputs and library handling

The shipped `scripts/wgs_phasing/wgs_pair_inputs.json` contains the exact 24
FASTQ paths per donor. H20961 uses WGS_10 and physical library `20961`; C8861
uses WGS_24 and physical library `8861`. Both are reported male. Each has four
BPAP08 lanes, one RMAP07 lane and one BP14543 lane. The supplied preflight passed
10,000 synchronized records from each of these 12 lanes. This was a prefix check,
not a full-file integrity or genetic identity test.

Only R1/R2 are mapped. Full 151-base genomic reads are preserved; the observed
8-base I1/I2 sequences are not treated as molecular barcodes. This execution uses
no UMI extraction, consensus or UMI duplicate correction. Read-group SM, LB and
lane provenance are explicit. All resequencing runs from one physical library
are merged before duplicate marking; separate libraries are marked separately
before their final sample merge. Duplicates remain flagged in the output BAM.

The implementation supports multiple libraries per sample. The cohort metadata
also records the requested final Chinobo combination while preserving its two
source libraries. This release's runnable reference configurations are human and
chimp; the two selected donors remain the validation pair. The independent
retired tester and its data directories are excluded.

## Reference preparation

Human: fresh official CHM13v2.0 masked-Y/rCRS analysis FASTA, compared against the
project graph's `hs1.fa`. Nuclear contig names and coordinates are retained;
expected Y-PAR masking and the separately identified mitochondrial sequence are
recorded. No reference is borrowed from the retired tester's output directory.

Chimp: the graph's **GCA_028858775.2 / mPanTro3-v2.0** nuclear FASTA, keeping all
25 accession-named nuclear contigs. The X is `CM054457.2`; the Y is `CM054458.2`.
The published older Y has the opposite orientation: its PAR coordinates must not
be copied directly. The qualified v2 BED0 intervals are:

| Contig | Start (inclusive) | End (exclusive) | Use |
|---|---:|---:|---|
| CM054457.2 | 695967 | 3170188 | Diploid X PAR in males |
| CM054458.2 | 33476384 | 35967700 | Mask Y PAR before mapping |

The reference helper verifies the specified chimp sequences before applying the
mask. The chimp mitochondrial RefSeq `NC_001643.1` is appended with its own
provenance; it is not claimed to be the graph donor's mitochondrial haplotype.
Preparation emits `reference_manifest.json`, which drives all chromosome roles,
PARs and ploidy decisions in downstream code. Male Y-PAR intervals are excluded
from calling rather than being reported as confident reference blocks.

Each species gets one minimap2 short-read index shared by its selected samples.
The reads are mapped once; this run does not remap reads to either ancestor.

## Tools and retained scientific behavior

| Step | Implementation and reason |
|---|---|
| Orchestration | Existing Nextflow/SLURM approach, with separately resumable stages and per-chromosome downstream work. |
| Alignment | Existing minimap2 2.28 `-ax sr` mapping path. No unsupported claim that changing mapper would improve this dataset. |
| Mate/duplicate handling | Existing samtools name sort → fixmate → coordinate sort → per-library markdup. Keeps resequencing duplicates in the correct physical-library domain. |
| Nuclear calls | Installed native DeepVariant 1.10.0 WGS and small models; separate examples/inference/postprocessing tasks. CPU execution, no new software installation. |
| Variant representation | bcftools normalization with REF mismatch as an error. All emitted records, genotypes and FILTER values retained; original gVCFs remain available. |
| Human population phase | Released native CHM13 2504-sample SHAPEIT5 panel and native maps, reused without population-read remapping. Broad ancestry QC does not silently select a reduced panel. |
| Physical phase | WhatsHap with primary, mapped, nonduplicate, QC-passing, proper-pair evidence at MAPQ ≥20. This integrates the observed discordant-pair bridge repair. |
| Chimp phase | Independent physical read phase. No human reference panel or invented chromosome-scale chimp phase. |
| Haplotags | Per-chromosome WhatsHap tagging, followed by a complete BAM merge. Excluded alignments are restored without stale HP/PS/PC tags; alignment counts are checked. |
| Coverage | mosdepth with overlap correction and complete reference denominators, including masked bases. |
| Human QC | Existing Somalier lane comparisons/broad ancestry and verifyBamID2 contamination estimation. |
| Chimp QC | Reference dictionary, SM/LB/read-group checks and coverage. Population ancestry/contamination and genetic lane identity are explicitly unavailable without qualified species resources. |
| Mitochondria | Separate bcftools haploid dominant-sequence calls plus allele-depth table. This is not a validated heteroplasmy assay. |

The DeepVariant WGS model was not retrained for chimp. Execution success and
internal agreement do not establish nonhuman variant-call accuracy. Same-donor
long reads or assemblies, if supplied, provide the next independent comparison;
their locations were not present in the available metadata. Short-read block
counts and spans are not independent truth-based switch-error estimates.

## Outputs and recovery

Default root: `/mnt/beegfs/home/b/WGS_Cohort`.

| Path beneath root | Contents |
|---|---|
| `references/human/` and `references/chimp/` | Qualified analysis FASTA/FAI, reference roles/PARs, short-read index |
| `resources/human/` | Native CHM13 panel, maps and QC assets |
| `samples/H20961/mapping/H20961.bam` | Complete duplicate-marked native BAM/index |
| `samples/C8861/mapping/C8861.bam` | Complete duplicate-marked native BAM/index |
| `samples/<sample>/calls/chromosomes/` | Raw calls, normalized calls, gVCFs and calling metrics per chromosome |
| `samples/<sample>/calls/` | Gathered complete nuclear normalized VCF and gVCF |
| `samples/<sample>/calls/mitochondria/` | Separate mitochondrial calls and read-count evidence |
| `samples/<sample>/phasing/` | Composite, population and independent physical-phase VCFs; complete read-haplotag BAM; metrics |
| `samples/<sample>/qc/` | Coverage, read-group and available population QC reports |
| `samples/<sample>/<sample>.summary.md` | Human-readable sample summary |
| `WGS_cohort_results.zip` | Compact summary bundle to return; large genomic files stay in sample folders |
| `launches/cohort_all_*/` | Actual controller log, trace, report and resumable job script |

Use the same launch command to resume compatible completed Nextflow tasks, or the
exact `sbatch .../run.sbatch` printed by the launcher to resume that staged run.
Do not remove `work/` or Nextflow's cache. `--stage reference`, `--stage mapping`
and `--stage analysis` are supported; analysis reuses the published mapped BAMs
and prepared references. `--samples H20961` selects only that donor. The default
full invocation selects both H20961 and C8861. Resource overrides include
`--cpus`, `--mem-gb`, `--call-cpus`, `--call-mem-gb`, `--phase-cpus`,
`--phase-mem-gb`, `--max-concurrent`, `--partition` and `--time`.

## Scope still requiring qualification

This release produces native-reference calls and phase. It does **not** yet
produce the two final ancestral callsets, and it does not make all other ape
reference configurations or population panels ready. Ancestral representation
must include callable native-reference alleles that differ from the ancestor,
not just lifted variant rows; reference-confidence gVCFs are retained for that
purpose. See the included ancestral projection notes and bounded qualification
tool. Native mapping does not need to be repeated for this later work.

## Primary technical references

- [Primate assembly versions and releases](https://github.com/marbl/Primates).
- [Published T2T primate X/Y annotations](https://cgl.gi.ucsc.edu/data/T2T-primates-chrXY/).
- [Native DeepVariant 1.10 behavior](https://github.com/google/deepvariant/blob/r1.10/README.md).
- [samtools 1.20 filtering/tag handling](https://www.htslib.org/doc/1.20/samtools-view.html).
- [samtools 1.20 duplicate marking](https://www.htslib.org/doc/1.20/samtools-markdup.html).
- [WhatsHap user guide](https://whatshap.readthedocs.io/en/latest/guide.html).
- [Native CHM13 phasing maps](https://github.com/JosephLalli/phasing_T2T).

Local worker and orchestration test results are recorded in `VALIDATION.md`.
They do not represent an executed full-cohort cluster run.
