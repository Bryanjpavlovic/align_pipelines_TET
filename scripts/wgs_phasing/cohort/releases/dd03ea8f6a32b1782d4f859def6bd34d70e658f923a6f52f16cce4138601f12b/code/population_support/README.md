# Production population adapter

`../production_population.py` consumes one donor/chromosome request. It changes phase fields only; every caller record, genotype allele multiset, missing allele, ploidy, FILTER, INFO and non-phase FORMAT value survives. Read phase and final composition are separate DAG branches. Assembly evidence does not enter this adapter.

```sh
python production_population.py --request request.json --out /absolute/new/output --threads 4
```

Request fields:

```json
{
  "sample": "C8861",
  "version": "production_v1",
  "species": "chimp",
  "reference": "/native/reference.fa",
  "reference_manifest": "/native/reference_manifest.json",
  "chrom": "CM054434.2",
  "caller": "/calls/normalized.vcf.gz",
  "gvcf": "/calls/confidence.g.vcf.gz",
  "panel_model": "western_kevin",
  "sex": "male",
  "artifacts": {
    "identity_verified": true,
    "identity_source": "coordinator donor registry",
    "target_aliases": ["C8861", "C8861B", "NS08860"]
  }
}
```

`target_aliases` must come from the coordinator's verified identity registry; the example is not an identity discovery mechanism. Only exact aliases are excluded. Related individuals are not removed or claimed as transmitted parental haplotypes. An explicit `call_artifact` can replace `caller` and `gvcf`: it resolves `outputs.caller` (also `normalized` or `vcf`) and `outputs.gvcf`. Present sample/version/chrom/species fields in that artifact must agree with the request. Full indexed nuclear caller/gVCF files or chromosome-local VCFs are accepted; exact textual shards are made locally.

Models:

- `western_kevin`: C8861 only, the coordinator's coverage-oriented production policy. Beagle 5.5 27Feb25.75f, GQ20/MAC1 observed-reference auxiliaries, seed42, impute=false, constant 1 cM/Mb, 16 GiB JVM heap.
- `western`: other qualified Western chimpanzees. Same inference settings, target aliases excluded. Completed r08 panel metadata paths are in `panel_registry.json`. C6007/Clint always resolves the previously self-excluded r09 catalog at `/mnt/beegfs/home/b/WGS_Phasing_Finalization/Session02/runs/r09/jobs/clint_panels/outputs/clint_panels.json`.
- `human`: existing SHAPEIT5 `phase_common` route, GQ20/MAC5 observed-reference auxiliaries and native CHM13 maps. Defaults are `/mnt/beegfs/home/b/WGS_Cohort/resources/human/panel.bcf` and `/mnt/beegfs/home/b/WGS_Cohort/resources/human/maps/{chrom}.gmap.gz`. Male X uses `PAR1.gmap.gz`/`PAR2.gmap.gz` with native manifest intervals. Explicit sex is required for human X. The ancestry/QC subset `panel.qc.bcf` is not used.
- `null` or `"none"`: complete unphased population product; independent read phasing continues.

Optional `artifacts` overrides: `panel_manifest` (alias `panel_metadata`), `panel_catalog`, `panel_vcf`, `genetic_map`, `par1_map`, `par2_map`, `beagle_jar`, `bcftools`, `java`, `phase_common`. A chimp manifest must bind the requested qualified assembly/model/contig and the actual panel file/member header. The Beagle JAR must match the frozen validated build hash. No Sudmant source VCF or new panel grid is prepared. Target removal subsets a qualified reference panel and recalculates AC/AN; it never fills missing genotypes.

Outputs: `population.vcf.gz`, adjacent `.csi`, and identical `artifact.json`/`population.json`. `artifact.outputs.population` and `.population_index` are absolute paths. `status="complete"` means the complete output and invariants passed. `population_status` is `phased`, `no_shared_phase` or `held`; `held_reason` records missing panel, missing identity proof, absent applicable diploid scope or missing map. A held population branch returns exit 0 and a complete unphased output, allowing read phase/composition to proceed. Invalid caller/reference/genotype assertions or engine failures return nonzero and write `population_failure.json`; they are not silently converted into successful inference. Completed output directories are immutable. A retry reuses an output only when the original request, resolved inputs, reference/panel bindings, implementation hashes, receipts and VCF/index stamps still match; changed bindings require a new output/version. The original controller request is stored unchanged as artifact.request; artifact.binding.resolved_request records resolved caller/gVCF paths separately.

Runtime: Python with pysam, bcftools, Java for chimps, and phase_common for humans (the existing `miniforge/3 phasing/1.0` environment). Allocate more than 16 GiB total memory for the chimp JVM plus Python/BCF processing. No donor download, map, call, assembly or sibling-session dependencies are introduced by this script.

Source provenance:

- `phase_helpers.py` is copied unchanged from the final Session03 `code/scripts/wgs_phasing/cohort_phase_variants.py`. Only its population input, genotype validation, diploid-unit, command and indexing helpers are called. Its legacy composite implementation is not called.
- `records.py` is copied unchanged from final Session03 `code/scripts/wgs_phasing/core/records.py`, providing native allele eligibility and caller-text-preserving output. The adapter changes the output product header to `population` after writing.
- Chimp launch/validation follows Session02 r09 `fixed_candidate/sudmant_phase.py`; the packaged JAR and provenance/license are copied from r08. SHA256: `7319f4af9638be05c18dcc1bfb8fb41a58a09293507ebf0d54617d0e40df5a70`.
- `panel_registry.json` was constructed from the 46 completed r08 `western`/`western_kevin` `part.json` receipts and records their exact `selected_panel` paths.

Local verification: `python -m unittest -v test_production_population.py`. Twelve synthetic tests exercise complete caller retention, measured holds, exact alias exclusion and recalculated AC/AN, native reference rejection, nuclear-only reference fallback, C6007 catalog routing, call-artifact resolution, rejection of engine genotype changes, human CLI/BCF adaptation, and an actual run of the packaged Beagle JAR with real bcftools I/O from pysam. All pass. SHAPEIT itself is not installed locally; the human test uses a small CLI fixture and does not claim new human inference validation. Previously executed H20961 results establish the preserved human route. Two additional targeted restart checks pass: validated actual Beagle output is reused without rewriting, while changed requests/source/reference/panel/metadata/output are rejected; call-artifact requests remain unchanged in the published receipt. These are integration checks, not an additional calibration round.
