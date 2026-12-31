# Tetraploid donor panel • Native nuclear phasing

**Release record • 30 December 2026**

Results from `final_panel_20261228`, including the two-donor gather repair. The companion figure is `Tet_Phase_Panel.pdf`. The panel contains individual donor lines before fusion. Each diploid autosome represents two chromosome copies.

[Use and paths](#what-to-use) · [Donor table](#results-by-donor) · [Sources](#original-wgs-panel-and-phasing-methods) · [Calling decision](#how-the-calling-rule-was-chosen) · [Integration](#full-depth-genotype-and-phase-reconstruction) · [Validation](#final-accuracy-comparison-on-barney) · [Export](#export-and-reproduce-the-figure)

## What to use

Use the final donor and native chromosome routes for analyses of phased variants. This panel uses full-input GATK genotypes with the final integration for 22 donors. It carries forward the other six nuclear sets and the original sex chromosomes. All 28 donors passed the final routing checks. The 495 recomposed autosomal products preserved the GATK genotypes and nonphase fields.

**The largest gains were in the three high-depth chimpanzees.** The 22 updated donors went from 56,463,765 to 61,820,612 phased heterozygous SNPs. Fifteen increased and seven decreased. The 5,356,847 net gain includes changes in the calls, masks and integration. A count alone cannot tell whether a particular genotype is correct.

**The strongest phase result was on Barney (C8861) at 10,001–100,000 bp.** Compared with 40× DeepVariant, the final panel had 188,608 more correct pairs and 275,914 fewer wrong pairs. Compared with the earlier local merge, the final algorithm added 136,356 correct and 34,029 wrong pairs. The additional links carry appreciable uncertainty. These are regression results on reused windows. Accuracy outside those regions, beyond 100 kb and in the other final donors remains unmeasured by this comparison.

### Files and coordinates

| Use | Location or file |
|---|---|
| Final, verified VCF routing | `/mnt/beegfs/home/b/WGS_Phasing_Finalization/final_panel_20261228/panel_manifest.json` |
| Final metrics and original VCF paths | `Tet_Final_Phase_Panel_Results.zip` in that directory. It contains tables and paths, without the variant files. |
| Indexed BCF release after export | `/mnt/beegfs/genomes_annotations/Tetraploid_Donor_LinePhased/` |
| BCF lookup | `panel.tsv` or `manifest.json` in the BCF directory. BCF and CSI paths are relative to that directory. |
| Original production, references and evidence | `/mnt/beegfs/genomes_annotations/Tet_panel_Phasing/` |
| GATK direct calls and confidence tracks | `/mnt/beegfs/home/b/WGS_Phasing_Finalization/gatk_autosomes_20261216/staged/call/` |
| Temporary DeepVariant comparison | `/mnt/beegfs/home/b/WGS_Phasing_Finalization/temp_dv40_20261217/` |

The nuclear manifest covers **671 donor–chromosome routes and 178,464,251 records**. Autosomes account for 170,885,709 records and sex chromosomes for 7,578,542. Variant records can be filtered, unphased or homozygous. The BCF export preserves these records, along with genotype and phase fields. It creates independent files without symlinks back to the working directories.

Use **one indexed nuclear BCF per donor**, `bcf/<donor>.nuclear.bcf` and `bcf/<donor>.nuclear.bcf.csi`. The primary directory contains **28 BCFs and 28 indexes**. For the 22 rebuilt donors, each file combines the final autosomes with the original X and, where assigned, Y. The other six donors retain their original nuclear records. Superseded autosomes and mitochondrial records stay out of the export. The original VCFs and separate mitochondrial products remain in place.

Each file contains one sample. Its contigs follow the donor's native FASTA index. The set has four reference coordinate systems. Even a successful lookup of a similarly named contig on another reference does not establish equivalent coordinates.

The optional **preliminary 40× DeepVariant comparison** is a separate release under `preliminary_40x/`. Its own `panel.tsv`, `manifest.json`, `sources.json` and `SHA256SUMS` cover three autosomal BCFs and matching CSI indexes. The primary manifest continues to select the 28 final donors. Use the specific manifest for each analysis instead of recursively collecting BCFs.

| Donor | Comparison file relative to the release root | Autosomal records | Phased heterozygous SNPs |
|---|---|---:|---:|
| C40280 | `preliminary_40x/bcf/C40280.dv40.autosomes.bcf` | 10,332,177 | 4,943,510 |
| C8861 | `preliminary_40x/bcf/C8861.dv40.autosomes.bcf` | 9,173,627 | 4,304,010 |
| C3649 | `preliminary_40x/bcf/C3649.dv40.autosomes.bcf` | 6,643,609 | 2,351,901 |

The three comparison files reproduce the December 17 call sets. The 40× target was applied to genotyping. Phasing used full-depth physical read evidence plus population support, without parental or Hi-C integration. Each donor contributes 23 native chimpanzee autosomes. These files have no sex chromosomes or mitochondrial calls. Match variants by native reference, position and alleles. Keep phase sets separate across versions.

To read Barney on the cluster after publication, select the route explicitly.

```bash
cd /mnt/beegfs/genomes_annotations/Tetraploid_Donor_LinePhased
awk -F '\t' '$1=="C8861" && $3=="CM054434.2"' panel.tsv
bcftools query -r CM054434.2:1000000-1100000 -f '%CHROM\t%POS\t%REF\t%ALT\t%FILTER[\t%GT\t%PS\t%PHS]\n' bcf/C8861.nuclear.bcf
```

In Python, `manifest["donors"][donor]["contigs"][chrom]` gives `bcf` and `csi`. The original VCF manifest uses `vcf` and `csi` at that level. In the BCF manifest (`tet_native_bcf_v2`), every contig for a donor points to the same file. The `origin` field identifies which caller product supplied the record. The `role` column keeps the existing chromosome categories. Before export, the final VCF manifest is the authoritative way to combine autosomes and sex chromosomes. A rebuilt donor's `primary_vcf` alone omits sex chromosomes.

- **For relative phase** require two appropriate heterozygotes with a phased GT separator and the same explicit nonmissing PS within one donor, product and chromosome. Equal PS numbers on separate contigs are unrelated. Different PS values can interleave along the chromosome. A singleton PS cannot establish a pairwise relationship.
- **For parental origin** consult the parent and integration ledgers. `PHS` gives input provenance. A first allele in GT can reflect a local convention. Never interpret all first alleles as maternal or as a particular species.
- **For reference matches** use the caller-specific reference-confidence evidence. An absent variant row, failed genotype or uncalled gap stays unknown. Require PASS and usable alleles for standard variant analyses.
- **For downstream graph analyses** these are native coordinates. They require an explicit, checked projection before use with ancestral or graph coordinates. The nuclear release omits mitochondrial calls, gVCFs, BAMs and separate assembly FASTAs. C6007's two inherited FASTA paths are in the original manifest under `special_products.inherited_assembly_pair`.

## Results by donor

The table counts autosomal records and phased PASS heterozygotes. “Original” is the recovered DeepVariant panel. “Staged” is the full-depth GATK rollout before the final integration. “Final” is the delivered phase policy. Δ compares final with original. Non-SNPs include longer alleles counted in the report's `phased_het_indel` column. A dash indicates that the donor skipped the GATK stage.

| Donor | Records | Original SNPs | Staged SNPs | Final SNPs | Δ SNPs | Final non-SNPs |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| C3624 | 4,880,170 | 2,369,437 | 2,367,143 | 2,343,072 | -26,365 | 470,277 |
| C3647 | 6,084,272 | 3,108,406 | 3,272,483 | 3,204,436 | +96,030 | 594,465 |
| C3649 | 5,135,300 | 1,668,588 | 2,409,275 | 2,385,565 | +716,977 | 506,070 |
| C3651 | 5,279,168 | 2,394,336 | 2,663,816 | 2,607,854 | +213,518 | 490,942 |
| C40210 | 6,883,186 | 3,757,517 | 3,899,442 | 3,872,127 | +114,610 | 737,874 |
| C40280 | 8,353,295 | 2,458,283 | 5,032,881 | 4,943,141 | +2,484,858 | 931,625 |
| C40670 | 7,943,129 | 4,764,486 | 4,728,698 | 4,627,474 | -137,012 | 819,522 |
| C4955 | 4,947,006 | 2,200,490 | 2,382,148 | 2,335,796 | +135,306 | 435,488 |
| C6007 | 4,891,628 | 2,341,894 | 2,370,313 | 2,313,572 | -28,322 | 429,082 |
| C8861 | 7,489,216 | 2,942,836 | 4,367,300 | 4,292,345 | +1,349,509 | 807,144 |
| C8919 | 7,604,456 | 4,391,541 | 4,457,419 | 4,483,913 | +92,372 | 808,448 |
| H20157 | 4,419,355 | 2,215,983 | 2,259,948 | 2,237,581 | +21,598 | 477,373 |
| H20682 | 4,431,301 | 2,206,176 | 2,263,568 | 2,243,314 | +37,138 | 481,777 |
| H20961 | 4,400,518 | 2,223,655 | 2,244,436 | 2,224,455 | +800 | 477,854 |
| H21194 | 4,363,481 | 1,866,991 | 2,199,845 | 2,176,769 | +309,778 | 467,044 |
| H21792 | 4,416,178 | 2,213,707 | 2,252,593 | 2,235,757 | +22,050 | 477,693 |
| H23555 | 4,361,561 | 2,160,053 | 2,227,183 | 2,205,566 | +45,513 | 470,333 |
| H25576 | 4,341,779 | 2,239,857 | 2,237,831 | 2,220,822 | -19,035 | 462,485 |
| H27322 | 4,298,109 | 2,238,775 | 2,219,055 | 2,194,837 | -43,938 | 447,467 |
| H28126 | 4,418,500 | 2,224,138 | 2,261,492 | 2,241,463 | +17,325 | 474,920 |
| H28834 | 4,367,475 | 2,225,259 | 2,219,908 | 2,199,839 | -25,420 | 458,287 |
| H29089 | 4,390,434 | 2,251,357 | 2,253,306 | 2,230,914 | -20,443 | 469,326 |
| CongoA4B | 6,107,920 | 1,596,808 | — | 1,596,808 | 0 | 323,116 |
| Chinobo | 17,825,488 | 10,528,235 | — | 10,528,235 | 0 | 1,657,652 |
| H1 | 4,167,699 | 1,326,533 | — | 1,326,533 | 0 | 238,300 |
| H9 | 4,146,897 | 1,343,115 | — | 1,343,115 | 0 | 237,337 |
| KOLF | 6,466,041 | 1,960,455 | — | 1,960,455 | 0 | 378,226 |
| JOS3C1 | 14,472,147 | 7,367,471 | — | 7,367,471 | 0 | 1,018,921 |

The 11 updated human lines gained 345,366 phased heterozygous SNPs in total. The 11 chimpanzees gained 5,011,481. Across the updated donors the staged set had 62,590,083 phased heterozygous SNPs. Final integration assigned 769,471 fewer than staging. The new exclusion mask and changes to evidence integration occurred together, so this difference cannot be attributed to either alone. Across all 28 donors the final totals were 85,943,229 phased heterozygous SNPs and 16,049,048 phased non-SNPs.

C40280 gained 2,484,858 phased heterozygous SNPs compared with the original. C8861 gained 1,349,509 and C3649 gained 716,977. Together they account for 85.0% of the net gain. The largest decrease was 137,012 in C40670. See the depth analysis below for why this donor retained the common calling rule.

## Original WGS panel and phasing methods

The four original sessions produced nuclear calls for 28 donors. They also called 13 chimpanzee relatives as sources of inheritance evidence. Each donor was mapped and phased in its assigned native reference coordinates. The original files still supply six whole nuclear call sets and the sex chromosome records of all 22 donors whose autosomes were later updated.

### Donor sources and measured coverage

The frozen `inputs/cohort_sources.tsv` records the sample, read unit, physical library, sex model, inclusion decision and source paths. The four project sequencing batches were BP14543, BPAP08_230830, RMAP07_RM12218 and RMAP08_RM12217. Of 132 assigned FASTQ pairs, 120 required mapping. Six pairs each for H20961 and C8861 were already covered by their accepted project BAMs. Each BAM entered its pool once. Four unassigned pairs remained outside the panel.

The table lists project FASTQ pairs, additional Wray deliveries by their recorded SCM labels, accepted external WGS runs and pooled mean autosomal depth. The depth column measures the original input BAMs before any caller comparisons. A FASTQ pair is a pair of files and can represent one lane of a shared library.

| Donor | Sex model | Project pairs | Wray | Accepted external WGS | Depth |
|---|---|---|---|---|---|
| H1 | male | 1 | — | — | 4.43× |
| H20157 | female | 6 | SCM-12 | — | 52.84× |
| H20682 | female | 6 | SCM-6 | — | 53.42× |
| H20961 | male | 6 | SCM-7 | — | 53.48× |
| H21194 | female | 4 | SCM-8 | — | 57.43× |
| H21792 | female | 6 | SCM-9 | — | 54.28× |
| H23555 | male | 6 | SCM-13 | — | 52.06× |
| H25576 | male | 6 | — | — | 30.78× |
| H27322 | female | 6 | — | — | 25.88× |
| H28126 | male | 6 | SCM-10 | — | 51.63× |
| H28834 | female | 6 | — | — | 32.47× |
| H29089 | female | 6 | — | — | 35.29× |
| H9 | female | 1 | — | — | 4.33× |
| KOLF | male | 1 | — | — | 7.81× |
| C3624 | male | 6 | — | — | 34.55× |
| C3647 | female | 2 | SCM-1 | SRR20006707 | 57.52× |
| C3649 | male | 2 | SCM-2 | SRR20006619, SRR20006628, SRR20006630, SRR20006678 | 109.40× |
| C3651 | female | 6 | SCM-3 | SRR20006708 | 60.80× |
| C40210 | female | 6 | — | SRR20006658, SRR20006667 | 65.68× |
| C40280 | female | 4 | SCM-4 | SRR20006656, SRR20006662 | 77.86× |
| C40670 | male | 6 | — | — | 30.49× |
| C4955 | male | 1 | SCM-11 | SRR20006613, SRR20006645 | 57.42× |
| C6007 | male | 5 | — | SRR20006621 | 39.94× |
| C8861 | male | 6 | SCM-5 | SRR20006582, SRR20006600 | 81.70× |
| C8919 | female | 1 | — | SRR11892925 | 37.68× |
| Chinobo | female | 12 | — | — | 57.72× |
| CongoA4B | male | 6 | — | — | 32.48× |
| JOS3C1 | female | 2 | — | — | 23.32× |

Three identity holds excluded specific source runs while retaining accepted WGS for those donors. They were SRR20006636 for C3624, SRR20006629 for C3647 and SRR20006627 for C3651. C40670's six project file pairs represent the same physical library. C40280's inputs combine the project library, SCM-4 and two external runs. No relative or Hi-C data contributed to target depth.

### Mapping, duplicate handling and calling

The workflow mapped paired project reads with minimap2 in short-read mode (`-ax sr`) using explicit read groups. It name-sorted the alignments, ran `samtools fixmate -m`, coordinate-sorted, checked and indexed the BAMs. Previously accepted native BAMs entered at aggregation. The aggregator checked delivery overlap, cleared existing duplicate flags on retained reads, reconstructed mate information by read group and ran `samtools markdup -c -m t` across all lanes of each physical preparation. It retained marked records and checked record counts before pooling libraries. This prevented duplicate decisions across independent preparations.

Mosdepth measured pooled coverage at MAPQ ≥20, excluding unmapped, secondary, supplementary, QC-failed and duplicate reads. Mean depth was the sum of aligned base depths divided by the full autosomal reference length, including zero-depth positions.

The original caller was DeepVariant 1.10.0 with its human-trained WGS model, run by native chromosome. Each task retained the raw VCF and reference-confidence gVCF, normalized calls against the same FASTA using bcftools, sorted and indexed the results. All emitted filter values were retained. Phase eligibility required a unique coordinate, PASS, diploid genotype and a biallelic A/C/G/T sequence variant inside a diploid interval. Only heterozygotes received relative phase. The master calls had no additional blanket depth or genotype-quality cutoff.

### References and chromosome handling

| Donors | Reference | Original population and physical evidence |
|---|---|---|
| 14 humans | T2T-CHM13v2.0 with masked Y PARs and rCRS | SHAPEIT5 `phase_common` with the native 2,504-sample 1000 Genomes Project biallelic panel, release `Phased_SHAPEIT5_v1.1`, and scaled native maps from `JosephLalli/phasing_T2T` commit `2650aee`. All 308 autosomes and 14 X chromosomes had population results. |
| 11 chimpanzees | mPanTro3 v2.0, `GCA_028858775.2` | The 15-member Western Sudmant panel supported 230 autosomes. Barney (C8861) used Western plus Kevin (`AG16618_12`) on 23 autosomes. Clint (C6007) used a panel screened for his aliases. Beagle 5.5 build `27Feb25.75f` used a uniform 1 cM/Mb map, seed 42 and `impute=false`. |
| CongoA4B and Chinobo | mPanPan1 v2.0, `GCA_029289425.2` | Independent WGS calls on the same bonobo reference. CongoA4B supplied paternal evidence for Chinobo. |
| JOS3C1 | Sumatran orangutan, `GCA_028885655.2` | Own WGS reads plus compatible assembly phase on 23 autosomes. |

Autosomes and female X were diploid. Female Y was omitted. In males, DeepVariant reweighted X and Y non-pseudoautosomal genotypes under a haploid model. The original GT and PL representation can still look diploid. The workflow represented pseudoautosomal regions (PARs) on X, excluded masked Y PARs from calling and reference blocks, and confined male X phase to the native PAR intervals. Human male X used separate PAR maps. No chimpanzee population phase was applied to sex chromosomes. Mitochondrial records are outside this nuclear panel.

### Combining original evidence

WhatsHap `phase --indels` used primary properly paired alignments with mapped mates, MAPQ ≥20 and no duplicate or QC-failure flag. Blocks with fewer than two sites were removed. Population inputs could include confident reference SNPs from diploid 0/0 gVCF blocks with GQ ≥20 and MIN_DP ≥1, excluding overlapping variants. The minimum panel minor allele count for these auxiliary markers was five in humans and one in apes. These markers informed phase only. Missing calls remained unknown.

The original composer began with population blocks and added qualified optional evidence, then physical read blocks. It joined an incoming block when all overlapping anchors identified one existing block and one orientation. An unsupported or conflicting incoming block stayed separate, taking precedence at its own sites. The leftmost assigned position identified each final phase set. This order protected physical links but could fragment longer population links.

Hi-C preparation grouped 24 runs by seven SRA experiments and marked duplicates across runs within each experiment. The identity screen used up to 2,000 homozygous alternate PASS SNPs at GQ ≥20, MAPQ and base quality ≥30, at least three independent molecules per site, at least 200 callable sites and expected-allele majorities at ≥98% of sites. At least five concordant independent cis contacts were required to join existing read blocks. Receipts marked all 158 applicable autosomal components ready. A ready component need only contribute some evidence.

| Target | Experiment | Runs |
|---|---|---|
| H21792 | SRX5007079 | SRR8187245 through SRR8187249 |
| H28126 | SRX5007080 | SRR8187250 through SRR8187253 |
| H28834 | SRX5007082 | SRR8187257 through SRR8187259 |
| C3624 | SRX5007085 | SRR8187269 through SRR8187271 |
| C3649 | SRX5007083 | SRR8187260 through SRR8187264 |
| C3651 | SRX5007086 | SRR8187272 through SRR8187274 |
| C6007 | SRX3133531 | SRR5977046 |

The six experiments with SRX5007-prefixed accessions used in situ MboI Hi-C from GSE122520. Clint's separate experiment used DNase Hi-C. His inherited assembly FASTAs remain separate from the WGS-derived VCF.

The original pedigree screen required a documented direct parent, at least 1,000 jointly callable sites and at most 2% incompatible sites. The six qualified target families produced 138 ready autosomal components. Unique transmissions were recorded with the maternal allele first in the family component. Parent-of-origin interpretation requires the supporting evidence for each interval.

| Target | Qualified maternal WGS | Qualified paternal WGS |
|---|---|---|
| C3624 | Leslie, SRR20006671 | — |
| C3649 | — | Rogger, SRR11892913 |
| C40210 | Tai, SRR20006657 | Amos, SRR11892899 and SRR20006579 |
| C40280 | Barbara, SRR11892901 | — |
| C8861 | Melissa, SRR20006653 | — |
| C8919 | Waga, SRR11892928 and SRR20006659 | Amos, SRR11892899 and SRR20006579 |

The auxiliary call inventory also included Azalea_candidate (SRR20006601), Cheeta (SRR11892903), Foxy_probable (SRR20006616 and SRR20006617), Gay_inferred_archive_identity (SRR20006632), Mai (SRR11892902) and Peony (SRR11892934). Their calls did not enter the qualified direct-parent sets. C3647, C3651 and C4955 had explicit holds for lack of qualified direct parent calls.

### Six retained nuclear products

**H1, H9 and KOLF.** These three human lines retained the original human workflow by project decision. Their mean input depths were 4.43×, 4.33× and 7.81×. They were excluded from the autosomal update.

**CongoA4B.** The bonobo father's selected panel was the published Yoo 13-donor GenomeArk resource `mPanPan1_v2.0.pri.bonobo.t2t.beagle4.biallelic_snps.autosomes.vcf.gz`. The selection compared population phase with CongoA4B's own read links on separate development and held-out chromosomes. An expansion needed increased coverage, at least 1,000 shared edges across 20 read blocks, no lost baseline edges and a block-adjusted upper bound on the discordance increase of at most 0.2 percentage points. Joint rephasing of the same 13 donors added no edges. The 18- and 21-donor expansions added 103,185 and 160,981 development edges but lost 47 and 45, respectively. Both failed the strict retention rule despite lower discordance on shared edges. The selection establishes which policy was applied, without proving the baseline was the most accurate option.

**Chinobo.** The female chimpanzee–bonobo hybrid was mapped to the same single bonobo reference as CongoA4B. Paternal inference combined directly informative genotypes, the offspring's physical blocks and the father's accepted phase. Interpolation required consistent flanking evidence in the same paternal phase domain and conditional support of at least 0.999 under sensitivity models of 0.5, 1 and 2 cM/Mb. The original transmission components covered 23 autosomes plus X, totaling 4,660,505 sites in 25 blocks before final composition. The final special-products inventory lists the 23 autosomal components. A shared linear reference leaves possible ancestry-dependent mapping bias unresolved.

**JOS3C1.** Josephine's standalone qualified Eichler r10 assembly product recorded 12,634,237 genotypes, 7,588,810 phased sites and 52,658 local blocks. All 23 autosomal transfer components were ready. The integrated nuclear product retained the donor's WGS genotypes, transferred compatible assembly phase and gave physical reads priority in conflicts. Female X used read evidence alone.

The source records for this section are the frozen production input ledger, the four session harvests in `Tet_Phasing_Final_Check_20261216_084349.zip`, their `report/session_results.tsv` files and chromosome receipts, and the original bonobo `selection_metrics.json`.

## How the calling rule was chosen

### High coverage and difficult loci

The original DeepVariant run completed, but the number of missing genotypes varied widely. In Abby (C40280), 4,125,894 of 10,693,523 emitted autosomal records had missing genotypes (38.58%). C3649 also had 315,265 missing calls among 945,099 balanced SNP records at DP 40–119. The denominators differ. Repeating the full-input analysis, reducing its input and comparing an alternate caller on the same intervals separated a depth-sensitive calling effect from changes in genomic composition. Neither comparison isolates a particular internal model parameter.

For Abby's four input sources, the six pairwise fingerprint comparisons disagreed at 0.0671–0.1424% of joint calls with zero opposite homozygotes. Missing GT counts were identical at raw, normalized and final stages. In four test regions on different autosomes, repeating full-depth DeepVariant recovered zero of 4,894 balanced missing SNPs. Two 35× pooled template samples recovered 4,877 and 4,870, and the 55× sample recovered 4,684. On Barney the two 35× subsets raised assembly recall from 70.24% to 97.72% and 97.85%. This implicates depth sensitivity during calling in these data. It gives no reason to discard an entire Abby source.

A distinct population-panel experiment added Kevin to Abby's original Western panel. The count phased by population evidence alone rose from 1,206,939 to 1,931,468. Disagreements fell from 10,331 to 7,590 on 375,336 shared read pairs. This sensitivity result concerns phase, whereas the missing genotypes already existed at calling. The frozen final population bindings kept the Western panel for Abby and Western plus Kevin for Barney.

The first Barney depth benchmark compared full input, 40× and 60× for DeepVariant, GATK and targeted GATK repair of DeepVariant SNP gaps. Selective repair of the full-depth calls reached 97.183% heterozygous SNP F1 and 6,448 correct links of 9,800. It used 13.011% of the padded bases and 41.007% of all-window GATK CPU. It missed the tolerances versus the best arm by scoring 0.541 percentage points below the best SNP F1 and 1.571 points below the best link yield. The allowed differences were 0.5 and 1 point. The early regions included difficult centromeric sequence. Page 4 of the figure shows this history separately from the screened decision.

A separate 50× regional switch on Barney required 90.329% of the padded bases and 91.296% of the caller CPU time of all-window GATK. It linked none of the 14 eligible cross-caller transition pairs. A transition with no links supplies no error estimate. The combined method failed the cost, boundary and new-transition criteria. One caller across the full autosome avoided these boundaries.

The exceptionally poor window on `CM054450.2` is native chimp chromosome 16, distinct from C40670's chromosome 15 signal. Chimp CenSat covered its entire 500 kb and the Yoo SF1 annotation covered 471,505 bp. All 132 assembly SNPs in the 18.70–18.75 Mb focus interval were inside SF1. Low mapping quality and missing SNP calls increased in all ten peers over the 500 kb window. The ancestral and hs1 alignments covered zero bases there. Those projected annotations were unassessable. The benchmark used native exclusions to keep this region out of the decision.

### C40670 and native chromosome 15

At `CM054449.2`, 338 matched target/control window pairs gave a relative depth ratio of 1.1979 after normalization to the median of C3624, C8919, C4955 and C3651. The tighter 136 pairs gave 1.1990. Removing duplicates (1.1971) and requiring MAPQ 40 (1.1967) preserved most of the signal. Exact pairs reduced it to 1.1607. Held-out markers favored the same copy in 50.53% of target votes and 50.11% of control votes. The simple model putting all excess on one homolog predicted 58.24% after orientation error. The observed data give little support to that simple explanation.

The original scan showed similar deviations across all six lanes (+19.4% to +19.6%). The line has a reported normal karyotype. The cause of the local depth pattern remains unresolved within this library. Retain diploid calling with the common filters and avoid a copy-number label. The screened chromosome 15 test retained 1,047 of 1,052 original heterozygous SNPs. The later four-window rollout comparison across C40670 had 1,231 original and 1,225 GATK SNPs, with 1,223 shared, eight lost and two gained.

### Eight-donor decision experiment

The study used 88 main and 25 separate withheld-read windows of 250 kb across C8861, H20961, C40280, C3649, C40670, H27322, Chinobo and JOS3C1. Of 129 prospective locations, 113 were used. Each matched assembly contributed 24 main windows on eight chromosomes. The other six individuals supplied consistency checks. We extended the policy to 16 additional human and chimpanzee donors without direct benchmark scores.

Window selection preceded scoring. Main requirements included ≥99% ACGT, ≤10% low-MAPQ aligned bases, and for the two matched assemblies ≥95% callable overall and ≥90% callable per 50 kb. The screen removed flagged contexts, ambiguous sequence, repeat tracts and low-quality or abnormal-depth 10 kb tiles. At least 80% of each window had to remain. Earlier chimp windows with 100 kb margins and centromeres with 500 kb flanks were excluded. Candidate calls used 20 kb padding. WhatsHap compared the same original eligible reads across arms with pre-existing phase discarded.

The 40× arm sampled read templates with fraction `min(1, 40 / mean autosomal depth)`. Local depth could still exceed 40. The independent template split for the six consistency checks withheld `min(0.35, 12 / depth)`, grouping mates by read group and name. A SNP needed eight usable reference or alternate votes. Support required at least two votes for each allele and no third allele. At least ten unanimous votes for one allele counted as conflict. This checks internal consistency at reduced training depth. Shared mapping and library biases remain possible.

| Assembly | Calling input | Het SNP F1 | Het indel F1 | Correct read-based SNP links / eligible |
|---|---|---:|---:|---:|
| C8861 | Original DeepVariant | 83.92% | 84.34% | 1,431 / 3,524 |
| C8861 | 40× DeepVariant | 99.67% | 95.66% | 2,800 / 3,524 |
| C8861 | Full GATK | 99.58% | 95.76% | 2,792 / 3,524 |
| H20961 | Original DeepVariant | 99.56% | 97.05% | 1,930 / 2,418 |
| H20961 | 40× DeepVariant | 99.75% | 97.20% | 1,952 / 2,418 |
| H20961 | Full GATK | 99.72% | 98.00% | 1,951 / 2,418 |

| Donor | Full GATK recovered | 40× recovered | GATK gains supported | 40× gains supported |
|---|---:|---:|---:|---:|
| C40280 | 2,759 / 2,764 | 2,758 / 2,764 | 453 / 463 | 455 / 465 |
| C3649 | 143 / 144 | 144 / 144 | 236 / 243 | 235 / 239 |

Recovery required a matching heterozygous call at an original missing biallelic SNP with ALT fraction 0.30–0.70 and DP 40–119. The last two columns come from different windows. They cannot certify the individual recovered sites.

Both replacements passed the predefined quality and retention checks. The strongest requirements included ≥95% original SNP retention per donor, ≥90% recovery for both affected lines, ≥2 percentage points of improvement in SNP F1 and correct-link yield on Barney, and maximum losses of 0.5 and 1 point respectively on H20961. The exact checks and denominators are in `Tet_One_Rule_Results.zip/criteria.tsv`. With equal weight for the two assemblies, GATK minus capped DeepVariant was −0.060, +0.446 and −0.134 points for heterozygous SNP F1, indel F1 and correct-link yield. All 64 paired chromosome omissions remained within the 0.5, 1 and 1 point tie margins. **Keeping the full input decided the tie.** Across both assemblies, GATK had two false positive heterozygous SNPs and 70 missed SNPs. The 40× alternative had ten false positives and 49 missed SNPs.

Temporary 40× autosomes were produced for C40280, C8861 and C3649 while the rollout ran. They were comparison products. The study retained the original special-species sets because CongoA4B supplied parental evidence and was unsampled, and the reduced-depth read test lost a net 12 supported SNPs for Chinobo and 14 for JOS3C1.

## Full-depth genotype and phase reconstruction

### One genotype source and a separate reference-confidence track

1. Run GATK HaplotypeCaller 4.7.0.0 on each original duplicate-marked donor BAM and native FASTA. The direct call used `--sample-ploidy 2`, `--standard-min-confidence-threshold-for-calling 30` and `--max-reads-per-alignment-start 0`. The caller's ordinary read filters still applied. Normalize against the same FASTA, check REF, sort, index and preserve all master records. Remove caller phase tags and unphase the dosage before independent phasing.
2. Admit nonoverlapping, biallelic A/C/G/T SNPs and simple anchored 1–49 bp indels with a called ALT. Require PASS or unfiltered input, QUAL ≥30, GQ ≥20 and QD ≥2. SNPs require FS ≤60, SOR ≤3, MQ ≥40, MQRankSum ≥−12.5 and ReadPosRankSum ≥−8. Indels require FS ≤200 and ReadPosRankSum ≥−20. Rank sums may be absent. Mark excluded rows `TetExcluded` and keep them for audit. Only eligible heterozygotes can receive relative phase.
3. Run the same caller separately with `-ERC GVCF`. Keep explicit, unambiguous `0/0` reference blocks with GQ ≥20 and both DP and MIN_DP ≥1. Reject a whole block for overlap with another confidence record or a direct call before or after normalization. Gaps remain unknown. These filtered blocks supply reference evidence. Joint genotyping would require the raw gVCFs. The direct calls alone determine the variant genotypes.
4. Across 495 donor-autosomes, 108,127,726 of 117,699,517 direct records passed. Those included 64,320,718 heterozygous SNPs and 13,807,375 heterozygous indels. The confidence adapter retained 3,544,987,581 blocks covering 59,059,225,825 donor-bases. These are sums over donors. H21792 chromosome 7 failed at the 16 GiB Java heap limit. Raising the heap to 64 GiB under a 96 GiB allocation resolved it without changing the caller rule.

### Evidence entering the final integration

- **Short reads.** WhatsHap phased SNPs and indels using the full eligible original evidence. Each consistent read block constrains relative allele order. A common flip of a complete block preserves its relationships.
- **Population.** SHAPEIT5 and Beagle used the native panels and maps described above, with the existing donor exclusions. Eligible reference markers helped estimate local phase. The adapter removed auxiliary-only markers before delivery. Population phase could neither add target genotypes nor change dosage.
- **Hi-C.** Reuse required matching donor, reference, experiment, genotype shard and preparation receipt, with the same five-contact and quality gates. A qualified join had to include complete read blocks with consistent orientation. A held artifact could contribute no phased sites. Barney had no Hi-C evidence, so his benchmark cannot validate that branch.
- **Direct relatives.** Use only the documented direct-parent roles in the table above. Decode each exact allele and interval, rejecting ambiguity, overlaps, missing genotypes or conflicting evidence. The decoder accepts a matching PASS genotype or a DeepVariant `RefCall` with `0/0`, and checks explicit gVCF blocks with END and full target coverage. Require GQ ≥20, positive explicit depth, positive MIN_DP for reference blocks and positive block DP when supplied. Validate allele depths and genotype likelihoods when present. PL must uniquely favor the reported genotype with normalized error ≤0.01. Only one possible maternal/paternal transmission through a heterozygous child can anchor orientation. The capped GQ/PL error bounds and summed genotype error bound produce a bounded log-odds score. Its value is uncalibrated. Shared parental records are tracked as reused evidence.

### Integration and masking

Use official [CHM13v2.0 acen bands](https://github.com/marbl/CHM13) for human autosomes and [Yoo et al., Complete sequencing of ape genomes, supplementary Table II.7](https://doi.org/10.1038/s41586-025-08816-3) for native chimpanzee SF1 boundaries. Verify reference identity, contig and length. Extend both ends by 500,000 bp, clip at chromosome bounds and use zero-based half-open coordinates. Remove intersecting sites from the phase evidence and split phase sets by the remaining segments. Keep the underlying genotypes. This rule applies to the 495 rebuilt autosomes. It does not retroactively mask the six retained products or the original sex chromosomes.

1. **Protect read relationships.** Verify each read phase set before and after splitting. Carry through qualified Hi-C joins without splitting or reversing an internal read relationship. Separate these physical constraints from the statistical population links.
2. **Without a qualified direct parent**, start with population blocks. Attach a physical block only if its overlaps agree on one destination and one orientation. Otherwise preserve the physical block independently. Remove unsupported singletons from the block merge and preserve required physical singleton sites left by masking.
3. **With a qualified direct parent**, group physically linked variants together and treat other eligible sites individually. Orient a group only when its informative direct transmissions agree. Isolate a group with conflicting transmissions from family orientation and population joins. Preserve its internal phase. The six donor families contributed 10,674,840 reported anchor sites before the final mask and conflict decisions. Barney reused the verified Melissa transmission cache. His grandmother Tai was excluded from this duo.
4. **Limit population joins by family evidence.** Within each population phase set, use concordant parental anchors as brackets. Leave opposite-bracket interiors and unbounded tails detached from parental orientation. Remove indirect connections that could transmit parental direction to an unbracketed region. A population relation contradicted inside a protected read block is discarded individually. Check remaining connected groups for contradictory relative orientations and reject inconsistent groups of population links. Then join compatible directly oriented groups within the same unmasked segment.
5. **Export phase.** Assign the leftmost position as PS. Record source provenance in PHS. Validate allele membership, unordered GT, every nonphase field, sort order, per-contig record counts and checksums. A centromere split can intentionally sever an earlier link. No genotypes were recalled or reads remapped during this final step.

Across 495 chromosomes the audit reported 1,858,126 phase components, 53,398,437 adjacent read relationships in the preservation check, 1,226,037 eligible sites inside masks and 24,697 incompatible population constraints rejected within physical blocks. The last count describes proposed relationships. It cannot be interpreted as a count of independent biological errors.

## What the integration experiments changed

| Comparison | Measured result | Consequence |
|---|---|---|
| Initial GATK rollout | All 495 chromosome audits completed. In the 24 original C8861 windows, errors on shared links rose from 5 to 6 of 1,609. Across 138 additional windows they were 25 to 25 of 16,094. | Keep the historical HOLD visible. Investigate composition separately from genotype quality. |
| Core versus staged integration | On the additional windows the read and population core gave 33,273 correct local SNP links versus 32,453 staged. Among links correct only in the 40× comparison, 844 were separated by PS in staging, 205 had a missing heterozygote, nine were wrong and one unphased. | Much of the difference arose from how evidence was joined. |
| First merge correction | Added 507 correct and 88 wrong local SNP links with zero previous correct links lost. | Failed the error and distance checks. Increasing links alone was insufficient. |
| Protected core | Rejected 46 conflicting family decisions and added zero sites. | The fallback reproduced the core. This did not imply absent family information. |
| Repaired family decoding | Accepted 5,626,625 parental lookups including 15,310 RefCall records and 922,004 reference blocks. Recovered 1,238,838 informative Barney–Melissa anchors. The conservative overlay added zero local links. | Retain the evidence decoder. Permit statistical relationships to change while protecting read phase. |
| Earlier local integration | In 46 then-new windows the 10–100 kb comparison rose from 349,357 to 394,555 correct and fell from 70,010 to 7,411 wrong. The correct-change interval crossed zero and several shorter-distance criteria failed. | Its decision remained NO. The final revision narrowed rejection of an internally contradictory population relationship to that relationship alone. |
| Final release | Reused existing GATK calls and rebuilt phase for all 495 target chromosomes. | Separate deliverable with measured tradeoffs. It does not supersede the earlier decisions statistically. |

## Final accuracy comparison on Barney

The final assessment rescored 254 existing windows of 250 kb on 23 autosomes. These comprise 24 original, 138 additional, 46 family and 46 previous confirmation windows. The expected benchmark masks, comparator paths and qualified assembly were checked before scoring. All 254 scoring masks avoid centromeres and flanks. The assembly supplies eligible genotypes and relative phase after candidate inference. It never selects output alleles. The final confirmation subset had already informed development.

The six methods below are the original full-input DeepVariant product (`dv`), temporary 40× DeepVariant (`cap`), staged GATK (`gatk`), GATK with masked read and population phase (`core_masked`), earlier local integration (`local_previous`) and final integration (`local`). `legacy_masked` reuses the staged input on this mask. It is counted once. The four GATK methods share the same genotypes. Comparing final with the core tests a change in integration policy as well as incorporation of parental information.

### Genotypes and local links

Heterozygous SNP and indel comparisons require the exact normalized position, alleles and unordered diploid genotype in the callable mask. Flagged assembly contexts, including simple repeats and consensus structural variants, are excluded. F1 is `2 TP / (2 TP + FP + FN)` on pooled counts. Local links connect consecutive eligible variants of the same kind in a supported assembly phase block across a continuously callable span. Relative phase is compared modulo a whole-block flip. An absent, missing or unphased endpoint contributes no correct link. Each row uses 91,747 assembly SNPs, 8,855 indels, 62,703 eligible local SNP pairs and 1,535 eligible local indel pairs.

| Method | SNP F1 | Correct SNP | Wrong SNP | Error | Indel F1 | Correct indel | Wrong indel | Error |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Original DeepVariant | 82.12% | 28,996 | 68 | 0.23% | 80.77% | 565 | 28 | 4.72% |
| 40× DeepVariant | 99.35% | 58,729 | 126 | 0.21% | 93.47% | 1,091 | 23 | 2.06% |
| Staged GATK | 99.21% | 57,066 | 112 | 0.20% | 92.83% | 1,053 | 28 | 2.59% |
| GATK core | 99.21% | 58,561 | 135 | 0.23% | 92.83% | 1,092 | 29 | 2.59% |
| Earlier local | 99.21% | 58,046 | 113 | 0.19% | 92.83% | 1,107 | 28 | 2.47% |
| Final | 99.21% | 58,336 | 132 | 0.23% | 92.83% | 1,121 | 28 | 2.44% |

### Distance-stratified SNP phase

Here the eligible units are all SNP pairs with callable endpoints in the same supported assembly phase block and screened window. Small intervening masked intervals are allowed. The two endpoints must have matching heterozygous genotypes and share explicit PS in the tested method to count as linked. These are overlapping pairs with shared sites. **Yield** divides correct pairs by all eligible pairs. **Error** divides wrong pairs by linked pairs. Unlinked pairs include both missing calls and disconnected phase. Local and distance totals answer different questions.

| Distance (bp) | Method | Eligible | Correct | Wrong | Unlinked | Yield | Error |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 1–1,000 | Original DeepVariant | 272,585 | 101,506 | 452 | 170,627 | 37.24% | 0.44% |
| 1–1,000 | 40× DeepVariant | 272,585 | 258,495 | 694 | 13,396 | 94.83% | 0.27% |
| 1–1,000 | Staged GATK | 272,585 | 254,364 | 681 | 17,540 | 93.32% | 0.27% |
| 1–1,000 | GATK core | 272,585 | 257,728 | 731 | 14,126 | 94.55% | 0.28% |
| 1–1,000 | Earlier local | 272,585 | 256,571 | 677 | 15,337 | 94.13% | 0.26% |
| 1–1,000 | Final | 272,585 | 257,227 | 705 | 14,653 | 94.37% | 0.27% |
| 1,001–10,000 | Original DeepVariant | 1,635,324 | 379,463 | 12,775 | 1,243,086 | 23.20% | 3.26% |
| 1,001–10,000 | 40× DeepVariant | 1,635,324 | 1,221,440 | 40,266 | 373,618 | 74.69% | 3.19% |
| 1,001–10,000 | Staged GATK | 1,635,324 | 919,238 | 22,005 | 694,081 | 56.21% | 2.34% |
| 1,001–10,000 | GATK core | 1,635,324 | 1,236,632 | 34,827 | 363,865 | 75.62% | 2.74% |
| 1,001–10,000 | Earlier local | 1,635,324 | 1,185,164 | 17,849 | 432,311 | 72.47% | 1.48% |
| 1,001–10,000 | Final | 1,635,324 | 1,233,191 | 23,937 | 378,196 | 75.41% | 1.90% |
| 10,001–100,000 | Original DeepVariant | 4,257,778 | 788,199 | 108,419 | 3,361,160 | 18.51% | 12.09% |
| 10,001–100,000 | 40× DeepVariant | 4,257,778 | 2,516,542 | 360,847 | 1,380,389 | 59.10% | 12.54% |
| 10,001–100,000 | Staged GATK | 4,257,778 | 1,534,573 | 170,920 | 2,552,285 | 36.04% | 10.02% |
| 10,001–100,000 | GATK core | 4,257,778 | 2,587,720 | 364,388 | 1,305,670 | 60.78% | 12.34% |
| 10,001–100,000 | Earlier local | 4,257,778 | 2,568,794 | 50,904 | 1,638,080 | 60.33% | 1.94% |
| 10,001–100,000 | Final | 4,257,778 | 2,705,150 | 84,933 | 1,467,695 | 63.53% | 3.04% |

### What changed on identical endpoints at 10,001–100,000 bp

The following deltas are final minus comparator. The corrected and introduced columns use only pairs linked in both methods. The count changes also include added and removed links. The intervals are the 2.5th and 97.5th percentiles from 10,000 paired resamples of chromosome totals with replacement, using NumPy seed 20261228. They measure sensitivity to which chromosomes were included.

| Comparator | Δ correct (95%) | Δ wrong (95%) | Shared | Corrected | Introduced |
| --- | ---: | ---: | ---: | ---: | ---: |
| Original DeepVariant | +1,916,951 (+1,488,220 to +2,368,572) | -23,486 (-61,312 to +14,008) | 692,577 | 65,702 | 16,871 |
| 40× DeepVariant | +188,608 (-48,801 to +452,880) | -275,914 (-397,200 to -166,526) | 2,275,297 | 241,780 | 38,048 |
| Staged GATK | +1,170,577 (+829,950 to +1,555,065) | -85,987 (-135,863 to -40,981) | 1,281,093 | 102,387 | 23,997 |
| GATK core | +117,430 (-159,589 to +419,215) | -279,455 (-408,899 to -164,119) | 2,313,021 | 244,686 | 33,612 |
| Earlier local | +136,356 (+72,736 to +220,268) | +34,029 (+13,206 to +59,292) | 2,619,698 | 0 | 0 |

Relative to 40× DeepVariant, the wrong-count interval lies entirely below zero. The interval for extra correct pairs includes zero. The earlier local method and final method linked 2,619,698 pairs in common with identical relative phase. Of the 170,385 newly linked pairs, 34,029 (19.97%) disagreed with the assembly. That explains why overall error rose from 1.94% to 3.04% versus that more conservative method. The final merge had the highest correct count in this distance band. The 40× comparator still had more correct consecutive SNP links.

**Practical interpretation.** Use the final panel as the documented, consistent donor release. For conclusions driven by one long link, inspect the actual physical or parent-origin evidence. Uncertainty is higher for the added links. There were zero eligible pairs in the reported bands above 100 kb. No result here establishes chromosome-wide phase accuracy, barrier-free continuity through repeats, or a universal maternal/paternal ordering.

## Verification, provenance and recovery

- The original recovery ended with 1,629 human, 2,165 chimpanzee, 569 bonobo-reference and 156 orangutan tasks complete, all 28 donor receipts present and zero failed or blocked units. The bonobo-reference session includes one bonobo and one hybrid.
- GATK finished 495 calls, 28 verification units, 495 phase units, one pilot evaluation, 11 preparations, 250 auxiliary units, 495 compositions, 22 gathers, 495 audits and a report. The initial pilot passed. The later staged comparison recorded a HOLD and 35 observations. This distinction matters when reproducing the history.
- Final merge array 163653 completed 495 tasks. Gather 163654 completed 26 donors. Chinobo and CongoA4B failed an ordering check for the bonobo reference. Recovery 164233 reconciled the autosome order only after checking reference binding, membership, lengths, sex and MT roles against the native dictionary. Report 164234 reused the 495 chromosome receipts and the other 26 donors. All original files remain in place.
- The final archive contains `gather_recovery.json`, the original and repair package hashes, `panel_manifest.json`, `panel_sources.tsv`, `donors.tsv`, `chromosomes.tsv`, `genotype_metrics.tsv`, `local_matched.tsv`, `distance_windows.tsv`, `distance_matched.tsv`, `distance_summary.tsv`, `statistics.json` and `review_findings.tsv`. Follow `chromosomes.tsv` to the exact `integration.json`. The adjacent `integration/` directory contains `integration_ledger.jsonl.gz`, `parent_origins.jsonl.gz`, `integration_audit.json` and `source_provenance.json`.
- Historical evidence comes from the original session harvests, `Tet_Chimp_Audit_Results.zip`, `Tet_Chimp_Caller_Results.zip`, `Tet_C40670_Depth_Results.zip`, `Tet_Barney_Results.zip`, `Tet_Barney_Regional_Results.zip`, `Tet_One_Rule_Results.zip`, `Tet_DV40_Temporary_Results.zip`, `Tet_GATK_Rollout_Results.zip` and the phase-check, merge, protection, family-repair and local result archives. The companion figure's historical page uses the archived `scores.tsv` and `assembly.tsv` extracts. These earlier benchmarks have different masks, donors and phase inputs.

### Export and reproduce the figure

Use the current staging repository on ash. Keep the final directory absent before first launch. The exporter creates an adjacent private staging area. It checks the archived and live VCF manifests, dispatches one conversion per donor and publishes the directory only after successful validation. The default Slurm partition is `foreground_b`, without a node list or array throttle.

```bash
cd /home/b/000_000_repo_staging/align_pipelines_TET
python3 -B scripts/wgs_phasing/publish_phase_panel.py launch --with-dv40 \
  --methods docs/Tet_Phase_Panel.md --figure /home/b/Tet_Phase_Panel.pdf
python3 -B scripts/wgs_phasing/publish_phase_panel.py status
```

With `--with-dv40`, the three comparison conversions depend on successful primary publication. A separate publication step verifies all 69 autosomal streams against the archived 40× audit and compares reference sequence hashes against the final panel. It adds only the comparison subdirectory. If the primary panel already exists, repeat the same command to add missing comparison work. Run `sha256sum -c SHA256SUMS` separately in each release directory. The checksums in the parent directory cover the final panel only.

The converter reads only the chromosome routes in the verified manifest. It checks each source record count and SHA-256 against the original audit. It writes the original allele order, ploidy, genotype separators and phase annotations without calling variants or recomputing phase. `GT`, `PS` and `PHS` keep their names. A phase field with incompatible type or cardinality stops the export. Phase sets remain local to a donor and chromosome.

Each donor's `source_headers` in `manifest.json` retains the source VCF headers by origin. Compatible declarations share a field name. If another INFO or FORMAT declaration has conflicting type or cardinality, or a FILTER has a different definition, the production field receives a `PROD_` prefix with a numeric suffix if needed. `field_aliases` records each rename by origin, section and original ID. The values stay intact. For example, inspect `manifest["donors"]["C8861"]["field_aliases"]` when comparing caller annotations.

The converter reads back each indexed chromosome and checks the full decoded rows against the parsed source after accounting for field aliases. Publication also verifies the FASTA dictionary, sequence digests and file checksums. Each donor must have exactly one BCF and its CSI. An older split release or staging area must be left in place. Use a fresh `--destination` in that case.

Until `status` reports publication, continue using the verified VCF routing. A repeated launch skips completed donors and leaves published releases unchanged. After a failure, inspect `/mnt/beegfs/genomes_annotations/.Tetraploid_Donor_LinePhased.publish/` and repeat the launch after resolving the cause. To recheck archived bytes, run `sha256sum -c SHA256SUMS` from the published directory on a compute node.

For a plot-only refresh on a system with Python and Matplotlib, run from the repository root.

```bash
python3 -B scripts/wgs_phasing/plot_final_phase_panel.py \
  /mnt/beegfs/home/b/WGS_Phasing_Finalization/final_panel_20261228/Tet_Final_Phase_Panel_Results.zip \
  Tet_Phase_Panel.pdf --history
```

Omit `--history` to draw only the three pages calculated from the supplied release. The fourth page is explicitly the December 2026 comparison. The source extract is `scripts/wgs_phasing/cohort/final/caller_comparisons.tsv`.

### Code retained in the repository

The existing `scripts/wgs_phasing/cohort/` tree contains the original production workflow, frozen release, caller benchmarks, GATK and 40× branches. The original release identifier is `dd03ea8f6a32b1782d4f859def6bd34d70e658f923a6f52f16cce4138601f12b`. Its `inputs/cohort_sources.tsv` records library-level provenance. The `final/` directory contains the final merge, family decoder, exclusions, scoring, donor gather with the dictionary repair, and the frozen bindings. Replaying that recipe needs the archived data paths, receipts, Melissa evidence cache, previous phase tables and comparator VCFs. Retain both working trees.

`python3 -B scripts/wgs_phasing/cohort/final status` addresses the separate replay workspace `final_panel_replay`. A replay uses the archived data, reads the final recipe from the repository and stages its own workers. It has no role in exporting this completed panel. Both Makefile installation targets install the panel programs under `bin/wgs_phasing/`. Tests, generated reports and sequence reads stay out of that installation.
