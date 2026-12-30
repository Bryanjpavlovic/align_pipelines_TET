# Chimp population resource audit

The preferred resource is the public, already called and population-phased T2T mPanTro3 v2.0 primary collection, published with the T2T ape analyses. Four autosomal biallelic-SNP VCFs represent central (18), eastern (19), Nigeria-Cameroon (9), and western (11) chimpanzees. Actual headers and genotype rows were inspected, rather than inferred from filenames. The header identifies `beagle.22Jul22.46e.jar`; upstream filenames use the label `beagle4`. The files contain 23 autosomal contigs and no X/Y/mitochondrial calls.

Public prefix: https://genomeark.s3.amazonaws.com/species/Pan_troglodytes/mPanTro3/assembly_curated/variants/

Each filename is `mPanTro3_v2.0.pri.{central_chimpanzee,eastern_chimpanzee,nigerian_chimpanzee,western_chimpanzee}.t2t.beagle4.biallelic_snps.autosomes.vcf.gz`, with a corresponding `.tbi`. Full downloads and independently computed SHA256/MD5 hashes are recorded in `downloads_manifest.json`; S3 multipart ETags are not file MD5 values.

The panel contig identifiers are original assembly names such as `chr10_hap1_hsa12`. All 25 original reference contig names/lengths in the GenomeArk primary FASTA index match the official GCA_028858775.2 assembly report; the 23 panel autosomes therefore have authoritative aliases to the graph's GenBank accessions. `native_panel_aliases.json` records those aliases. Coordinate transfer is not required for these aliases. Actual per-site REF compatibility must still be checked against the graph-derived native FASTA during preparation.

The four panels contain population-specific variant lists. Absence of a record in another panel is not evidence of a homozygous-reference genotype. Do not union-merge with missing-to-reference imputation. A combined shared-site panel must use exact-allele intersections, or otherwise retain missing data with an explicit strategy. Shared-site panels lose population-specific variants; matched subpopulation panels retain more such variation.

## Complete-file validation and released accessibility mask

All 57 samples have complete diploid pipe-phased genotypes throughout the downloaded files. All records have FILTER=PASS. Full-record totals are central 31,719,812; eastern 22,843,801; Nigeria-Cameroon 15,563,948; western 9,501,610. These are released-panel counts before the additional accessibility and marker-integrity policy used here; PASS does not establish that a site is inside the released accessibility mask.

The official `mPanTro3_v2.0.accessibility_mask.bb` defines positions to **retain**, as established by its consortium browser track description and the track configuration binding that description to this exact file. It uses coverage within 25% of median autosomal coverage, mapping quality at least 50, and at least 90% Q20 bases. The source BigBed SHA256 is `4093733454064f13c2d09af88eb1aae769ed6e6182af73db19a874c3f063ea33`; it contains 11,111,791 intervals covering 2,289,823,041 bases across 25 nuclear chromosomes. Portable, deterministic gzip BED3 files for the 23 autosomes are supplied with per-file hashes and exact aliases. Coordinates are zero-based, half-open; a SNP passes when `POS-1` lies inside an interval.

The actual western VCF contains 6,953,405 records inside this mask; restricting further to positions represented by exactly one record and polymorphic phased genotypes retains 6,844,716. This **does not reproduce** the paper supplementary Table VII.29 retained total of 5,325,379; the released mask and explicit marker-integrity policy are recorded as a distinct reproducible preparation, without claiming exact paper replication. The paper prose also says less than 1% removed, inconsistent with its table totals, so that prose percentage is not used as validation. Split multiallelic positions occur in these nominally biallelic files; preparation excludes every record at repeated positions rather than choosing an arbitrary alternate allele.

Mask semantics sources pinned to consortium browser revision `603f414e9278545a1c8dcf416f3226e7a3d07e86`:

- https://github.com/marbl/T2T-Browser/blob/603f414e9278545a1c8dcf416f3226e7a3d07e86/T2Tgenomes/html/accessibilityMask.html
- https://github.com/marbl/T2T-Browser/blob/603f414e9278545a1c8dcf416f3226e7a3d07e86/T2Tgenomes/mPanTro3_v2.0/var.trackDb.txt

## Sources

- Consortium reference and data catalog: https://github.com/marbl/Primates
- T2T population calling/phasing code: https://github.com/Lqh09/T2T-Great-Ape-Diversity
- Paper: https://doi.org/10.1038/s41586-025-08816-3
- Versioned assembly report: https://hgdownload.soe.ucsc.edu/hubs/GCA/028/858/775/GCA_028858775.2/GCA_028858775.2_assembly_report.txt
- Primary sequence index: https://genomeark.s3.amazonaws.com/species/Pan_troglodytes/mPanTro3/assembly_curated/mPanTro3.pri.cur.20231122.fasta.gz.fai

## Alternatives checked

- Original Great Ape Genome Project: processed SNP/indel VCFs exist, but its authoritative README explicitly identifies HG18 coordinates, not native chimp coordinates. https://eichlerlab.gs.washington.edu/greatape/data/VCFs/READ_ME.txt
- de Manuel 2016: widely reused 59-chimp/10-bonobo calls mapped to hg19, as documented by later direct users; not a native-T2T panel. https://pmc.ncbi.nlm.nih.gov/articles/PMC6482415/
- Fontserè et al. 2022: 828 noninvasive samples targeted chromosome 21, not complete genomes. https://research-repository.st-andrews.ac.uk/handle/10023/25531
- Ostridge/Fontserè et al. 2025: 828 exomes, 388 post-filtering; not a whole-genome phasing panel. https://doi.org/10.1126/science.adn7954
- Fair et al. 2020: accessible 39-sample native Pan_tro_3.0 FreeBayes callset, ENA ERZ1467239; actual header `##phasing=none`, zero phased genotypes in 43,422 examined records. Useful additional called cohort only after separate phasing/reference conversion. https://ftp.sra.ebi.ac.uk/vol1/analysis/ERZ146/ERZ1467239/ToSubmit.Simplified.norm.vcf.gz
- Genome Variation Map: native Pan_tro_3.0, 80 samples. The web label 'Phased VCF' is plain text without a download link. Actual chr10 calls mix unphased and locally phased heterozygotes, and the complete chr1 SNP download contains only a header, zero records. Not accepted as a complete population-phased panel. https://download.cncb.ac.cn/GVM/Pan_troglodytes/SNP/detail_vcf/

None of these observations measures switch error in the user's donor or establishes a maternal/paternal origin. Upstream population haplotype labels are arbitrary.

This delivery supports individual subspecies panels only. Pooled-panel construction is deliberately unavailable pending additional marker-integrity qualification.
