# Native calls → Anc1 and AncV1: next implementation stage

The supplied cohort workflow produces native-reference calls, gVCFs and phase. It **does not yet produce complete ancestral VCFs**. No additional mapping of the reads is required merely to express those genotypes on each ancestor; native calling must finish first. Production projection still needs an allele-aware local haplotype transformation for indels, overlapping events and structural/duplicated mappings, followed by qualification on the new H20961 and C8861 products.

## Available implementation

`scripts/wgs_phasing/qualify_ancestral_region.py` performs a bounded, executable **autosomal SNP/reference-confidence qualification**, separately for either ancestor. It accepts one native interval of at most 100 kb, maps every base through HAL in both directions, requires unique reciprocal correspondence, and verifies the source and target FASTA sequence against the HAL within the selected intervals. It rejects unresolved bases explicitly.

It consumes the actual native VCF and gVCF. PASS SNP calls require GQ ≥20 and DP ≥10 by default; native-reference genotypes require a unique overlapping gVCF reference block with complete `0/0`, GQ ≥20 and MIN_DP (or DP) ≥10. Thresholds are overrideable. Low-confidence/absent evidence never becomes a reference genotype. Native indels/complex or overlapping calls are excluded from this bounded demonstration.

The output is `qualified.tsv`, `rejected.tsv`, and `qualification.json`, together with forward/reverse BED evidence. It is deliberately not a production VCF or full-cohort completeness result. The TSV keeps source PS and ordered phased GT as evidence but does not assign target PS. A reverse-strand mapping complements alleles; it does **not** exchange haplotype 1 and 2.

| Native reference / donor GT | Target reference | Correct target genotype |
|---|---|---|
| G / G,G with confident reference block | A | A>G, `1/1` |
| G>A / `0|1` | A | A>G, `1|0` |
| G>C / `0|1` | A | A>G,C, `1|2` |
| No confident native genotype | A | Unknown, retained in rejection table |

Local tests exercise those cases, negative strand, multi-mapping, nonreciprocal mapping, target-coordinate collisions, actual synthetic VCF/gVCF parsing, low confidence, and unsupported indels. HAL execution on the project alignment and qualification on the new native donor callsets have **not** been run here.

## Exact inputs

Root of native results: `/mnt/beegfs/home/b/WGS_Cohort`.

| Product | H20961 | C8861 |
|---|---|---|
| Prepared reference | `references/human/reference.fa` | `references/chimp/reference.fa` |
| Reference metadata | `references/human/reference_manifest.json` | `references/chimp/reference_manifest.json` |
| Phased native VCF | `samples/H20961/phasing/H20961.phased.vcf.gz` | `samples/C8861/phasing/C8861.phased.vcf.gz` |
| Native gVCF | `samples/H20961/calls/H20961.nuclear.g.vcf.gz` | `samples/C8861/calls/C8861.nuclear.g.vcf.gz` |
| HAL genome name | `hs1` | `Chimp` |

Use the phased native VCF to retain its existing phase evidence. The normalized native calling VCF is also acceptable for an unphased genotype test. All FASTA/VCF/gVCF indexes must accompany their inputs. The qualification interval must be an autosome listed in the prepared reference metadata; no ploidy is guessed from a chromosome name.

HAL:

`/mnt/beegfs/genomes_annotations/ancestral_genomes/Anc1_geno_graph/Phase007_Pangenome_Graph_Build/round1_closeout_20260911_v1/03_graph_whole_genome_hg38_20261003_v1/cactus_output/anc1_whole_genome_hg38_20261003_v1.full.hal`

| HAL target | Exact graph FASTA |
|---|---|
| Anc1 | `/mnt/beegfs/genomes_annotations/ancestral_genomes/Anc1_geno_graph/Phase001_Anc1_Chromosome_Scaffolding/output/Anc1_chromosomal_v2.fa` |
| AncV1 | `/mnt/beegfs/genomes_annotations/ancestral_genomes/Anc1_geno_graph/Phase007_Pangenome_Graph_Build/round1_closeout_20260911_v1/graph_inputs/AncV1_human_chimp_bonobo.graph.fa` |

Current path registry:

`/mnt/beegfs/home/b/Anc1_AncestralFinishout/AncestralGenome_Core_Repair_20261110_R9/config/paths.json`

If a native FASTA contig has a different HAL sequence name, provide the explicit `--hal-source-contig`; sequence equality is still checked. Do not strip prefixes or guess aliases. For Anc1 unplaced contigs, `--target-aliases` accepts the established direct HAL-name→FASTA-name mapping in:

`/mnt/beegfs/home/b/Anc1_AncestralFinishout/AncestralGenome_Core_Repair_20261110_R9/scripts/confirmed_Anc1_aliases.json`

The script accepts an `aliases` object of string→string mappings; the multispecies `QUALIFIED_SEQUENCE_ALIASES.json` is not that direct format. Unrecognized aliases fail with the exact contig name.

## Worker invocation after native outputs exist

Run in a scheduled job with `miniforge/3 phasing/1.0 hal/2.2-phast`, not as a whole-data login-node action. Stage the worker under the shared run directory before submitting; `/home/b` is not shared. Use the site's seven-day limit and an owned BeeGFS TMPDIR. A 10 kb region is a practical first bounded interval; its successful projection is not presumed in advance.

The worker's explicit interface is:

```text
python /mnt/beegfs/home/b/WGS_Cohort/projection_qualification/qualify_ancestral_region.py \
  --sample H20961 \
  --source-genome hs1 --target-genome Anc1 \
  --hal /mnt/beegfs/genomes_annotations/ancestral_genomes/Anc1_geno_graph/Phase007_Pangenome_Graph_Build/round1_closeout_20260911_v1/03_graph_whole_genome_hg38_20261003_v1/cactus_output/anc1_whole_genome_hg38_20261003_v1.full.hal \
  --source-fasta /mnt/beegfs/home/b/WGS_Cohort/references/human/reference.fa \
  --reference-manifest /mnt/beegfs/home/b/WGS_Cohort/references/human/reference_manifest.json \
  --target-fasta /mnt/beegfs/genomes_annotations/ancestral_genomes/Anc1_geno_graph/Phase001_Anc1_Chromosome_Scaffolding/output/Anc1_chromosomal_v2.fa \
  --native-vcf /mnt/beegfs/home/b/WGS_Cohort/samples/H20961/phasing/H20961.phased.vcf.gz \
  --gvcf /mnt/beegfs/home/b/WGS_Cohort/samples/H20961/calls/H20961.nuclear.g.vcf.gz \
  --region chr1:10000001-10010000 \
  --output-dir /mnt/beegfs/home/b/WGS_Cohort/projection_qualification/H20961_Anc1
```

The example assumes the worker has been staged at the specified shared path. Repeat independently with `--target-genome AncV1` and its matching target FASTA. For C8861, use `Chimp`, the chimp prepared reference and `CM054434.2:10000001-10010000` (if this accession is confirmed in the resulting reference metadata). Do not infer homologous loci from matching numeric coordinates between species. This worker is optional downstream qualification, not a gate on native mapping/calling or part of the current `--stage all` task graph.

## Required production work after the bounded check

1. Generate reusable native→Anc1 and native→AncV1 reference correspondences only for required species/target pairs. Catalogue source-reference versus target-reference differences, including indels; these are not proven fixed species differences.
2. Transform donor alleles together with nearby reference differences. A source indel and target-reference indel cannot safely be represented by independent coordinate shifts. Where local haplotypes cannot be reconstructed from available phase, retain the ambiguity rather than inventing phase.
3. Preserve genotype allele order and allele-indexed fields when REF/ALT changes. Do not carry source AD/PL as if they were target-reference likelihoods without a defined recoding; reference-derived new alleles need explicit provenance.
4. Split target PS at unqualified mapping boundaries, rearrangements and incompatible source phase sets. Target coordinate sorting does not establish global haplotype orientation or parental origin.
5. Emit target calls, callable/reference-confidence intervals and rejected/ambiguous outcomes with complete accounting. Never fill a missing genotype with target reference merely because it is absent from a variant-only VCF.
6. Qualify all representations with fixtures for swaps, new target alleles, reverse orientation, missing confidence, indels/overlap, ambiguity and sex-chromosome ploidy. Compare the reconstructed donor alleles through the alignment and then inspect real H20961/C8861 results.
7. Only after graph-target projection is correct, translate to any separately masked assay FASTA required by downstream tools. Anc1 graph FASTA and Phase003 `Anc1_reference.fa`, and AncV1 graph FASTA and legacy `human_chimp_bonobo_filt_numtmask.fa.gz`, are distinct reference contracts. Qualified aliases, unchanged coordinates and mask handling must be established; ancestral N positions cannot receive ordinary confident nucleotide calls.

`bcftools +liftover` is a candidate component for ordinary allele-aware transfers, but availability in the installed module and applicability to these cross-species mappings remain unverified. It cannot by itself recover confident donor-versus-ancestor variants that arise only from source-reference differences.

Sources: [HAL interval mapping and paralogy](https://github.com/ComparativeGenomicsToolkit/hal), [HAL FASTA extraction flags](https://github.com/ComparativeGenomicsToolkit/hal/blob/master/fasta/hal2fasta.cpp), [Cactus chain export](https://github.com/ComparativeGenomicsToolkit/cactus/blob/master/doc/progressive.md#chains-export), [BCFtools liftover](https://github.com/freeseek/score#liftover-vcfs).
