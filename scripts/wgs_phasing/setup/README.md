# Native phasing software: build, install, validate

The shared module is **`phasing/1.0`**. It uses Miniforge-managed environments
and explicit native executable wrappers. DeepVariant itself is compiled from
source. No system Python, container runtime, or changes to `genomics-base` are
part of this setup.

The supplied ash report establishes Ubuntu 24.04.3, x86-64, glibc 2.39 and the
existing Miniforge/Mamba installation. There is no further host-inspection step.
Extract this archive into `/home/b/align_pipelines_TET`, preserving relative paths.

## 1. Build as b on ash

```bash
bash /home/b/align_pipelines_TET/scripts/wgs_phasing/setup/build_native_deepvariant.sh
```

This loads `miniforge/3`, creates isolated temporary Conda environments, builds
DeepVariant 1.10.0 from its official source and prepares the runtime for
installation. It uses eight build workers and a 48 GB Bazel resource budget by
default; `--jobs` and `--mem-gb` change those settings. These are initial build
allocations, not measured runtime estimates or an OS memory limit.

The builder selects Python 3.10 through Miniforge. It also supplies its own
compiler and Bazel environment; the host's Python and Java versions are not
used as substitutes. It does not run upstream scripts that mix system package
installation and compilation. Matching pretrained WGS weights are downloaded
separately; compiling the caller does not retrain the models.

All build state is under:

`/mnt/beegfs/home/b/software_setup/phasing/1.0/deepvariant_1.10.0`

Build logs are outside that disposable tree, under:

`/mnt/beegfs/home/b/software_setup/phasing/1.0/logs/deepvariant_1.10.0`

If the build fails, its work is retained. Rerun the same command to reuse its
source trees, package cache and Bazel state. No production job invokes this
builder. Do not run it with sudo.

## 2. Install in the separate administrator step

After the build succeeds:

```bash
sudo bash /home/b/align_pipelines_TET/scripts/wgs_phasing/setup/install_phasing_runtime.sh
```

This installs the compiled DeepVariant payload, relocates its packed Python
runtime into its final prefix, installs the other phasing/QC tools and writes
`phasing/1.0`. It performs no DeepVariant compilation. The old
`install_wgs2_phase_runtime.sh` forwards to this generic installer.

| Installed component | Location |
|---|---|
| DeepVariant native programs and models | `/nvme/software/packages/deepvariant/1.10.0` |
| DeepVariant Python environment | `/nvme/software/envs/deepvariant-1.10.0` |
| Other phasing/QC wrappers | `/nvme/software/packages/phasing/1.0` |
| Component environments | `/nvme/software/envs/phasing-1.0-<component>` |
| Module | `/nvme/software/modules/Core/phasing/1.0.lua` |

A failed native deployment retains its marked incomplete installation and owned
staging for retry. An existing unrelated nonempty installation is never silently
overwritten. A completed native install can be reused. Conda environments are
relocated with `conda-pack`/`conda-unpack`, not moved as raw directories.

## 3. Validate the installed caller and clean up, as b

Exit any administrator shell first. Run:

```bash
(
    module purge &&
    module load miniforge/3 phasing/1.0 &&
    python /home/b/align_pipelines_TET/scripts/wgs_phasing/setup/validate_native_deepvariant.py
)
```

This runs the installed native programs on the public DeepVariant quick-start
chr20 fixture, checks the VCF/gVCF and inference output, and then removes only
the setup-owned build directory. It retains the logs and small validation
outputs. If the small model resolves every candidate, a validation-only second
pass forces candidates through the CNN; production calling thresholds remain
unchanged. This checks installation execution, not WGS_2 accuracy.

Successful setup removes its source trees, compiler environment, build outputs,
package/download caches and temporary files. Failed validation retains the
build and reports the error. `--keep-work` is an explicit diagnostic override.
The ownership marker and shared lock protect the one cleanup directory from
accidental broad deletion or concurrent build/deployment/validation.

No build/cache/temp files go into `/tmp`, `/var/tmp`, a home-directory cache,
or node-local scratch. Both ordinary temporary variables and tool-specific
Bazel, Java, Python, Keras, JAX and GNU parallel paths are set explicitly.
Installed software stays under `/nvme/software`; mapping results and Nextflow
work/cache are outside setup cleanup. The setup root retains only reports/logs,
small validation outputs and the lock after successful completion.

## Resume the analysis after deployment

Wait for the site's existing lsyncd replication to eligible compute nodes and
for mapping controller 145610 to finish. Then the existing full launcher is:

```bash
python3 /home/b/align_pipelines_TET/scripts/wgs_phasing/submit_wgs2_pipeline.py --submit
```

It reuses the existing mapping through Nextflow `-resume`. Do not run two
controllers against the same output/cache root concurrently. Neither software
installation nor compilation occurs in analysis jobs.

## Build and runtime choices

| Component | Choice and concrete reason |
|---|---|
| Miniforge/Mamba | Reuse the documented site installation and explicit environments; no system-Python installation or activation in jobs. |
| Python 3.10 | Matches DeepVariant 1.10's build/runtime ABI. Native wrappers always execute the installed environment's absolute interpreter. |
| GCC/G++ 12 and sysroot 2.17 | Isolated C++17 toolchain avoids coupling the compiled extension to ash's GCC 13/system-header defaults. Runtime C++ libraries are also kept on version 12. This does not make every Python wheel compatible with glibc 2.17; notably the selected pysam wheel requires at least 2.24. |
| Bazel 6.5.0 | Version selected by the upstream DeepVariant build configuration; its JDK comes from the compiler environment, with explicit cache/temp paths and worker limits. |
| TensorFlow 2.16.1 / tf-keras 2.16.0 | Upstream WGS model/runtime versions. Source compilation uses matching TensorFlow source and the supplied upstream patch. |
| Keras 3.12.0 / JAX 0.4.35 | Keras version matches the small model's saved metadata; JAX is explicitly selected by upstream small-model inference. Both model branches were executed in the isolated environment. |
| `ml-dtypes` 0.4.1 | JAX 0.4.35 requires at least 0.4, while TensorFlow 2.16.1 declares approximately 0.3.1. Ordered installation retains both upstream framework versions. The runtime checker accepts only that exact package-metadata conflict and verifies actual model execution; it does not suppress arbitrary dependency failures. |
| Conda-pack | Makes the Python runtime relocatable to its final administrator-owned prefix. Relocation plus actual model execution was tested locally. |
| Pre-extracted native runfiles | Uses the compiled outputs while retaining the chosen interpreter and avoiding per-process ZIP extraction. Build-tree library paths are removed before packaging. |
| WhatsHap / pysam | WhatsHap 2.8, Python 3.11, pysam 0.24.1 in a separate phasing environment; preserves the tested physical-phasing implementation. |
| SHAPEIT5 | 5.1.1 build `h34261f4_2`; fixed-panel target phasing using released native-coordinate genotypes. |
| samtools / bcftools / HTSlib | 1.20; preserves mapping-compatible format operations. |
| GNU parallel | Runs the official per-shard example-generation command; its bookkeeping/temp stays in the task directory. |
| Somalier | 0.3.7 build `h5205c93_0`; native panel-based identity and ancestry sketches. |
| VerifyBamID2 | 2.0.3 build `hc004090_0`; native panel-derived contamination resources. |
| mosdepth | 0.3.15 with private HTSlib 1.24; selected overlap-aware coverage implementation. |

Compiler packages are build-only and are removed with successful setup cleanup.
The deployed runtime contains inference dependencies. Training-only packages
such as `tf-models-official` are not needed by the three selected caller targets.
Full scientific tool-choice rationale remains in
`docs/WGS2_CHM13_Tool_Decisions.md`.

## Validation status of this delivery

Passed locally: source preparation and repeat preparation, official model
execution through TensorFlow and JAX, packed-environment relocation and model
execution again, native launcher/runfiles handling, dependency resolution,
script syntax and controlled deployment/cleanup failure cases. The latest
mapping fixture still reused all 20 cached tasks.

**DeepVariant's complete C++ compilation and native genomic calling have not
been executed in this session.** Those are the actual build and installed
validation steps above. A passing model-forward test alone is not a passing
variant-calling pipeline. The scripts retain useful state if a cluster build
or native execution issue occurs.

Sources: [upstream build configuration](https://github.com/google/deepvariant/blob/r1.10/settings.sh),
[build prerequisites](https://github.com/google/deepvariant/blob/r1.10/build-prereq.sh),
[runtime prerequisites](https://github.com/google/deepvariant/blob/r1.10/run-prereq.sh),
[release packaging](https://github.com/google/deepvariant/blob/r1.10/build_release_binaries.sh),
[Conda-pack](https://conda.github.io/conda-pack/).

## Resources and output contract

`prepare_phase_resources.py` is an ordinary workflow worker, **not** a software
installer. `panel`, `maps`, and `qc-assets` can be separate Nextflow processes;
`all` runs the same preparations serially. Every output directory is task-owned.
Downloads use `.partial` recovery, then publish native completed files. There
is no hashes/receipts framework or separate launch gate.

| Action | Inputs | Outputs relative to `--output-dir` |
|---|---|---|
| `panel` | Released native CHM13 2504-sample biallelic BCF and CSI URLs embedded in worker | `panel.bcf`, `panel.bcf.csi`, `panel.contigs.tsv` |
| `maps` | Released native maps and official CHM13 PAR BED | `maps/chr1.gmap.gz` through `chr22.gmap.gz`, `maps/chrX.gmap.gz`, `maps/PAR1.gmap.gz`, `maps/PAR2.gmap.gz`, `chm13.par.bed` |
| `qc-assets` | `--panel panel.bcf --reference reference.fa` with matching indexes | `sites.vcf.gz`, `.tbi`, `labels.tsv`, `somalier/*.somalier`, `verifybamid2/panel.UD`, `.mu`, `.bed`, `.V` when produced; `marker_counts.json` |
| `all` | `--reference reference.fa` | Panel/maps/PAR as above, with QC outputs under `qc_assets/` |

The native 2504 BCF is approximately 11.0 GB compressed. It is the released
3202-sample pedigree-phased panel with duo/trio probands removed, not an assertion
that 2504 samples is always superior to the larger release. Remote BCF/CSI
inspection verified actual records on chr1–22 and chrX, including diploid phased
PAR records. chrX contains 4,072,477 indexed records; chrY and mitochondrial
contigs have no panel records.

The actual PAR map downloads are `chrPAR1.t2t.scaled.gmap.gz` and
`chrPAR2.t2t.scaled.gmap.gz`. The unprefixed repository files are Git symlink text,
so fetching them as gzip would fail. The worker saves the actual gzip data as
`PAR1.gmap.gz` and `PAR2.gmap.gz`. PAR2 keeps its absolute chrX coordinates;
the non-PAR chrX map is not substituted for a PAR map.

Official zero-based, half-open PAR intervals:

| Contig | Start | End |
|---|---:|---:|
| chrX | 0 | 2394410 |
| chrX | 153925834 | 154259566 |
| chrY | 0 | 2458320 |
| chrY | 62122809 | 62460029 |

QC preparation intersects the released Somalier CHM13 marker alleles exactly
with the native panel. It recomputes global INFO/AF from those genotypes and
checks marker REF against the actual FASTA. The same resulting sites are used
for reference sketches and sample sketches. Population labels come from
Somalier's versioned 1000 Genomes label table; reference sketches are generated
from native CHM13 genotypes, not reused on an unverified coordinate system.

Somalier's autosomal marker counter has a 16-bit format limit, so the worker
requires a nonempty set below 65,536 autosomal markers. The VerifyBamID2 SVD
uses the autosomal, biallelic, PASS SNP subset with valid GT and missingness below
20%; its documentation requires at least 5,000 markers. These two bounds have
different purposes. The missingness criterion is applied only to the SVD input.
The SVD's `--GramSVD --NumSVDPCs 4` avoids unnecessarily constructing a full set
of singular vectors; its CPU budget is set through OpenMP.
The four-PC choice follows a published WGS deployment precedent: the All of Us
Q2 2022 genomic quality report explicitly used VerifyBamID2 `NumPC=4` with 1000
Genomes resources. That is a defensible starting configuration, not evidence
that four PCs is uniquely optimal for this native CHM13 marker subset.

## Primary references

- [Native panel release README](https://s3-us-west-2.amazonaws.com/human-pangenomics/T2T/CHM13/assemblies/variants/1000_Genomes_Project/chm13v2.0/Phased_SHAPEIT5_v1.1/README.txt)
- [Native maps at the selected published revision](https://github.com/JosephLalli/phasing_T2T/tree/2650aee3b591669f98490e9c96e533a8b7697651/resources/recombination_maps/t2t_native_scaled_maps)
- [Official CHM13 analysis-set README](https://s3-us-west-2.amazonaws.com/human-pangenomics/T2T/CHM13/assemblies/analysis_set/README.txt)
- [DeepVariant 1.10 documentation](https://github.com/google/deepvariant/tree/r1.10/docs)
- [SHAPEIT5 reference-panel options](https://odelaneau.github.io/shapeit/docs/documentation/phase_common/)
- [WhatsHap documentation](https://whatshap.readthedocs.io/en/stable/guide.html)
- [Somalier 0.3.7 release and CHM13 marker link](https://github.com/brentp/somalier/releases/tag/v0.3.7)
- [Somalier ancestry documentation](https://github.com/brentp/somalier/wiki/ancestry)
- [VerifyBamID2 custom-resource requirements](https://github.com/Griffan/VerifyBamID#customized-resource-files)
- [VerifyBamID2 2.0.3 implementation of SVD options](https://github.com/Griffan/VerifyBamID/blob/v2.0.3/main.cpp)
- [All of Us WGS quality report, including the four-PC VerifyBamID2 configuration](https://researchallofus.org/wp-content/themes/research-hub-wordpress-theme/media/2022/06/All%20Of%20Us%20Q2%202022%20Release%20Genomic%20Quality%20Report.pdf)
- [mosdepth 0.3.15 release](https://github.com/brentp/mosdepth/releases/tag/v0.3.15)
