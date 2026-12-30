# Executed validation and limits

Checks used local public data and synthetic software fixtures, not C8861 reads or a cluster execution of this add-on.

| Check | Observed result |
|---|---|
| Four complete native releases | 57 unique donor IDs; complete phased diploid GT throughout; counts and hashes included |
| Native donor metadata | 57/57 exact name and subspecies matches to Makova supplementary Table S42 |
| Assembly aliases | All 25 primary reference name/length pairs match the official GCA_028858775.2 report |
| Accessibility conversion | All 23 autosome BEDs checked against source intervals, ordering, bounds and compressed/decoded hashes |
| Full native western chromosome preparation | CM054456.2: 172,220 released records -> 94,049 qualified markers; native FASTA REF checking passed; independent count agrees |
| SHAPEIT5 5.1.1 | Real ten-reference/one-target native SNP test rejected by fewer-than-50-samples guard |
| Beagle 5.5 small test | Same 1,320-record input completed; official and source-rebuilt JAR produced identical records |
| Beagle full chromosome, two windows | 170,148 records / 44,801 target heterozygotes; all records and genotype alleles preserved |
| Full population worker | 2,917 fixture records retained; 1,976 heterozygotes assigned population phase; private/filtered/multiallelic/missing/haploid cases retained; auxiliary gVCF markers exercised; read VCF byte-identical |
| Six invalid-input cases | Foreign assembly, incorrect map, human reference, gVCF REF mismatch, changed read GT and overlapping reference blocks rejected |
| Launcher | Nine tests passed, including actual indexed VCF headers, wrong sample, missing index, explicit metadata, staging, dependency and resource checks |
| Nextflow integration | 23 autosomes x two samples, 73 completed tasks; identical resume cached all 73 tasks |

Workflow fixtures replaced expensive scientific operations with controlled outputs to test channels, staging and caching. Scientific worker checks separately used real native sequence and public chimp genotypes. Neither is a truth-based genome-wide accuracy assessment. Full-chromosome timing is not a C8861 runtime prediction.

Independent review removed the optional pooled-panel route: duplicate-position filtering after intersection can hide split multiallelic positions. Only population-specific sources are supported; every original record at a coordinate is examined before selection.

Remaining production checks: native REF validation on all 23 target chromosomes, completion on the user's cluster, target output counts/consistency and report interpretation. Statistical switch error, small-panel accuracy and parental origin are not established by these software tests.
