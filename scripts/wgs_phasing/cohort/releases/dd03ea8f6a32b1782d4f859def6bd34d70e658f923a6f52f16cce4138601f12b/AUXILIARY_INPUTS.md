# Production auxiliary phase inputs

`code/production_aux.py --request REQUEST.json --out OUTPUT_DIRECTORY --threads N`
produces one optional component for one target version and native autosome.
The complete original caller VCF remains the genotype owner. `artifact.json`
reports `ready` only when at least one supported block with two or more sites was
exported; otherwise it reports `held` and zero phase support. A held auxiliary
component must not block ordinary READ phase or be relabeled as accepted.

## Hi-C request

Production runs `kind: "HIC_PREPARE"` once per donor, using `sample`, `version`,
`reference`, `reference_manifest`, the **full nuclear** `call_artifact`, and
`units_manifest`. No chromosome or READ component is needed at this stage. It
rebuilds independent-molecule domains across all runs of each actual SRA
experiment, retains an indexed deduplicated BAM per experiment, and measures
expected-donor concordance against current homozygous-alt SNPs. Its initial gate
uses at most 2,000 chromosome-stratified PASS/GQ20 markers, MAPQ30/BQ30, at least
three distinct molecules per site, at least 200 callable sites, and an expected
allele majority at at least 98% of those sites. This is a conservative bounded
screen, not independent identity proof or a calibrated contamination estimate.

The shared output is `artifact.json` → `outputs.prepared_hic` → `prepared.json`.
Even a biological hold writes that JSON with `state: "held"` and no accepted
experiments. Completed experiment duplicate-marking checkpoints are reused on a
compatible restart. Preparation does not require pre-setting every original
source unit's `identity_qualified` field: it measures the current donor evidence.

Each chromosome request then uses the following shape, with **`prepared_hic`**
pointing to the shared JSON. It only fetches the selected chromosome through BAM
indexes and name-collates it; it does not rescan or deduplicate whole BAMs again.

```json
{
  "kind": "HIC",
  "sample": "C3649",
  "version": "CURRENT_DONOR_VERSION",
  "reference": "/mnt/beegfs/home/b/WGS_Cohort/references/chimp/reference.fa",
  "reference_manifest": "/mnt/beegfs/home/b/WGS_Cohort/references/chimp/reference_manifest.json",
  "chrom": "CM054437.2",
  "call_artifact": {"vcf": "CURRENT_COMPLETE_OR_CHROMOSOME_CALLER_VCF"},
  "reads_artifact": {"vcf": "CURRENT_COMPLETE_OR_CHROMOSOME_READ_PHASE_VCF"},
  "prepared_hic": "SHARED_PREPARED_HIC_JSON"
}
```

The artifact fields accept an inline object or a JSON-file path. VCF paths may
use `vcf`, `path`, `complete`, `shards[chrom]`, `outputs.vcf`, or `outputs.reads`.
Native artifacts with `status: "complete"` are accepted. If sample/version/reference are
provided in an input artifact, they must refer to this target. Requests and
examples must replace the uppercase placeholders before execution.

`inputs/hic_units_source_manifest.json` contains all 24 actual source BAMs and
their seven SRA experiment domains, derived from final Session04 receipts.
`inputs/hic_experiment_domains.tsv` gives the exact grouping. It deliberately
does not assert current donor identity qualification; HIC_PREPARE performs that
measurement. The older direct per-chromosome interface is also available when
an existing source has already been qualified, with `units_manifest` instead of
`prepared_hic`. Such a directly accepted unit needs:

```json
{
  "unit": "SRR8187260",
  "sample": "C3649",
  "bam_sample": "C3649",
  "bam": "SOURCE_COORDINATE_BAM",
  "reference": "MATCHING_NATIVE_FASTA",
  "experiment_accession": "SRX5007083",
  "protocol": "in_situ_MboI_GSE122520",
  "role": "public_hic",
  "assay": "HiC",
  "identity_qualified": true,
  "identity_evidence": "ACTUAL_CURRENT_DONOR_IDENTITY_EVIDENCE"
}
```

The producer selects all primary mapped cis pairs on the requested autosome,
preserving long distances and non-proper pairs. It namespaces names/read groups
by original source, jointly marks duplicates across sequencing runs within each
experiment, retains separate experiment domains, and name-sorts the resulting
contacts. Secondary, supplementary, QC-fail and duplicate records are excluded.
The existing core contact implementation uses MAPQ 30, base quality 30 and at
least five independent concordant contacts to join existing READ blocks;
conflicting orientations/components are withheld. These are explicit initial
production criteria, not experimentally calibrated thresholds. This route does
not assign phase to isolated variants outside existing physical blocks.

Outputs include the complete single-target `component.vcf.gz` and CSI, phase
source `PHS=HIC` only at supported sites, original genotype/non-phase fields,
per-experiment molecule accounting, contact votes, conflict/insufficient-support
counts, source provenance and `artifact.json`. Counts before and after duplicate
marking are recorded; cross-chromosome contacts are excluded from this local
phase-linking route, not interpreted as failed reads.

## Family request

Production first runs `kind: "FAMILY_SPEC"` once per target, with `sample`,
`version`, `reference`, `reference_manifest`, full nuclear `call_artifact`,
`relationships` (the Session04 TSV path or a row list),
`relative_call_artifacts` (relative name → completed native artifact JSON), and
optional `relative_metadata` (relative name → `{ "sex": "female" }` or male).
Normalized relationship rows use `target_sample_id` and `relative_sample_id`;
the original `Sequenced relative` display name and identity evidence still
control uncertainty holds.
Caller artifacts must contain both `outputs.vcf` and `outputs.gvcf`.
Its output is `artifact.json` → `outputs.family_spec` → `family_spec.json`.
The builder accepts only unambiguous direct parent roles, holds provisional
archive identities and grandparents, and permits a single established parent.
It recognizes the documented Kerri C4933/C8919 alias and owner-confirmed
CongoA4B father of Chinobo when those native relative calls are provided.

The builder measures compatibility against current native calls (up to 1,000
jointly callable or 10,000 examined SNP sites per autosome), requiring at least
1,000 jointly callable sites overall and at most 2% incompatibility. Held specs
are still written and consumed as explicit absence of family phase. The actual
chromosome producer checks the complete chromosome evidence again using the
same initial gate. It accepts a full target caller or an exact matching native
chromosome projection from that caller; a file-path difference alone is not a
reason to discard otherwise matching evidence.

Use the same target/reference/caller fields with `kind: "FAMILY"` and
`family_spec` (inline object or JSON file):

```json
{
  "target": "child",
  "relationship_qualified": true,
  "relationship_evidence": "QUALIFIED_DIRECT_PEDIGREE_SOURCE",
  "roles": {
    "child": {
      "sample": "TARGET_SAMPLE",
      "vcf": "EXACT_CURRENT_TARGET_CALLER_VCF",
      "gvcf": "CURRENT_TARGET_GVCF",
      "reference": "MATCHING_NATIVE_FASTA",
      "identity_qualified": true,
      "identity_evidence": "ACTUAL_SAMPLE_EVIDENCE"
    },
    "father": {
      "sample": "FATHER_SAMPLE",
      "vcf": "CURRENT_FATHER_CALLER_VCF",
      "gvcf": "CURRENT_FATHER_GVCF",
      "reference": "MATCHING_NATIVE_FASTA",
      "identity_qualified": true,
      "identity_evidence": "ACTUAL_SAMPLE_EVIDENCE"
    }
  }
}
```

Add `mother` only when the direct relationship is established. Relatives retain
their own genotypes; none of their WGS counts as target depth. Parent-call
production is upstream. The adapter uses real genotype/reference-confidence
evidence with at least 1,000 jointly callable sites and at most 2% incompatible
sites, reporting the measured counts. These conservative initial production
criteria replace the synthetic control settings. Missing calls remain unknown.

Qualified unique child transmissions produce `PHS=FAMILY` with maternal allele
first. For a parent target, transmissions remain per-site observations and the
component is held unless a phase relation is actually established; an offspring's
recombinant gamete does not define an unchanged paternal homologue. The adapter
does not infer IBD segments or accept ambiguous/raw pedigrees.

Both per-chromosome producers emit genotype-preserving zero-phase VCFs when the
selected contig is outside their qualified autosomal inference scope, or when a
biological auxiliary input is held. Ordinary READ inference remains independent.
