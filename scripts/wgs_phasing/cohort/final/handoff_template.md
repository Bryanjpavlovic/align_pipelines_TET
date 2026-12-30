# Final phase panel handoff

The manifest routes each donor and native chromosome. New autosomal VCFs reuse the completed GATK genotypes; only phase metadata is rebuilt. Original sex chromosomes and mitochondrial products remain separate and unchanged. Do not concatenate incompatible caller headers or treat a missing VCF record as confident reference. Reference-confidence evidence remains in the existing caller gVCFs.

## Locations

- Final routing: `{ROOT}/panel_manifest.json`
- Per-chromosome routes: `{ROOT}/panel_sources.tsv`
- New products and integrity receipts: `{ROOT}/donors/`
- Integration evidence and ledgers: `{ROOT}/work/`
- Original panel: `{PANEL}/production/`
- Completed GATK calls: `{GATK}/staged/call/`

## Rules applied

Qualified short-read phase is protected. Previously qualified Hi-C joins form a separate physical scaffold and must preserve read relationships. Direct parent evidence uses caller-aware VCF/gVCF decoding with unknown evidence retained as unknown, maternal/paternal roles checked, and contradictory physical components left unoriented. Population constraints cannot contradict a protected read component. Where no qualified direct-parent evidence is available, the existing core policy is retained. No new relatives, callers, raw-read processing, majority-vote thresholds or accuracy-driven region selection were introduced.

Human and chimp integration excludes native centromeres and 500 kb flanks, splits phase sets at exclusions, and retains underlying genotypes unphased. Human coordinates are official CHM13v2.0 acen cytobands (https://github.com/marbl/CHM13); chimp coordinates are Yoo et al., supplementary Table II.7 (https://doi.org/10.1038/s41586-025-08816-3). Exact masks, provenance and reference binding are in chromosome audits. Existing CongoA4B, Chinobo and JOS3C1 products retain their species-specific policies; they did not undergo this new mask/integration treatment.

H1, H9 and KOLF are unchanged. CongoA4B is the bonobo; Chinobo is a chimp–bonobo hybrid with existing paternal-transmission evidence. C6007 inherited assembly FASTAs remain separate, not substituted into its WGS VCF. Qualified assemblies are used only for comparison, never to choose a phase result.

## Using the data

Read `panel_manifest.json`, choose `donors[donor]["contigs"][native_contig]`, and use its `vcf` and `csi` fields with an indexed VCF reader. Restrict queries to that assigned contig. `primary_vcf` for a rebuilt donor contains autosomes only. A `PS` identifies relative phase within one chromosome and source product; its number does not identify the same chromosome copy across donors or phase sets. `PHS` records source provenance, not independent truth. Parent-origin evidence is in the integration ledgers; do not infer maternal origin from every first GT allele.

All old files and intermediate sets remain available. `donors.tsv` and `chromosomes.tsv` report measured counts. `statistics.json`, matched-comparison tables and overview show accuracy/coverage tradeoffs. Only Barney has regression accuracy scores in this release; other donors have provenance and integrity checks. An integrity pass does not assert error-free or chromosome-wide phase. Unsupported accuracy distances remain unassessed. Previously failed statistical benchmark criteria remain historical findings; this release does not relabel those decisions as passes.
