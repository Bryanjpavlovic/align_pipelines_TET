"""Native mPanTro3 haplotype 1 autosomes, accession keyed, zero-based half-open.

Yoo et al. (2025), Complete sequencing of ape genomes, supplementary
Table II.7, workbook sheet 7. The qCen minus pCen boundary difference
equals the reported centromere length on all 23 autosomes. Use the same
boundary convention as the initial locus audit. Each haplotype name and
chromosome length matches the corresponding Yoo_Chimp.alias and .sizes
records used for the native graph. These intervals cover the annotated
centromeres only. Other repeats and assembly gaps require separate checks.
"""

ASSEMBLY = 'GCA_028858775.2'
DOI = '10.1038/s41586-025-08816-3'
SOURCE_SHA256 = {
    'Yoo_supplement.xlsx': '865d4e868568b32dc0d233557c93d308b80b92168fe25d0196b0f5151c6671d1',
    'Yoo_Chimp.alias': '45fd62eda57c4b6d22f91b6393a69c6102891c8a8841451788f5e93fae9050af',
    'Yoo_Chimp.sizes': '334c9328b373d67892f027bb7f78131508b4902afcbadd4c7be400db705830e3',
}

CENTROMERES = {
    'CM054434.2': (101_444_732, 107_354_505),  # row 3, mPanTro3_chr1_hap_1_hsa1, SF3
    'CM068905.1': (94_078_194, 95_618_465),  # row 5, mPanTro3_chr2_hap_1_hsa3, SF1
    'CM054437.2': (78_908_623, 81_195_393),  # row 7, mPanTro3_chr3_hap_1_hsa4, SF1
    'CM054438.2': (64_955_065, 66_788_232),  # row 9, mPanTro3_chr4_hap_1_hsa5, SF5
    'CM054439.2': (63_430_557, 64_762_309),  # row 11, mPanTro3_chr5_hap_1_hsa6, SF3
    'CM054440.2': (66_553_442, 67_753_494),  # row 13, mPanTro3_chr6_hap_1_hsa7, SF1
    'CM054441.2': (60_419_972, 64_018_765),  # row 15, mPanTro3_chr7_hap_1_hsa8, SF1
    'CM054442.2': (53_310_659, 55_072_367),  # row 17, mPanTro3_chr8_hap_1_hsa10, SF1
    'CM054443.2': (54_315_022, 55_881_286),  # row 19, mPanTro3_chr9_hap_1_hsa11, SF3
    'CM054444.2': (57_133_245, 59_330_197),  # row 21, mPanTro3_chr10_hap_1_hsa12, SF1
    'CM054445.2': (53_025_559, 56_260_475),  # row 23, mPanTro3_chr11_hap_1_hsa9, SF2
    'CM054446.2': (34_158_782, 35_197_942),  # row 25, mPanTro3_chr12_hap_1_hsa2a, SF3
    'CM054447.2': (29_591_677, 30_403_278),  # row 27, mPanTro3_chr13_hap_1_hsa2b, SF2
    'CM054448.2': (13_301_495, 14_287_487),  # row 29, mPanTro3_chr14_hap_1_hsa13, SF1
    'CM054449.2': (13_227_263, 15_258_812),  # row 31, mPanTro3_chr15_hap_1_hsa14, SF1
    'CM054450.2': (18_528_495, 20_942_929),  # row 33, mPanTro3_chr16_hap_1_hsa15, SF1
    'CM054451.2': (14_921_569, 17_014_382),  # row 35, mPanTro3_chr17_hap_1_hsa18, SF1
    'CM054452.2': (46_454_580, 48_405_791),  # row 37, mPanTro3_chr18_hap_1_hsa16, SF1
    'CM054453.2': (38_843_157, 42_083_606),  # row 39, mPanTro3_chr19_hap_1_hsa17, SF3
    'CM054454.2': (31_661_692, 35_647_163),  # row 41, mPanTro3_chr20_hap_1_hsa19, SF1
    'CM054455.2': (31_187_779, 34_302_928),  # row 43, mPanTro3_chr21_hap_1_hsa20, SF1
    'CM054456.2': (10_091_522, 11_541_548),  # row 45, mPanTro3_chr22_hap_1_hsa21, SF1
    'CM068906.1': (9_946_886, 12_015_118),  # row 47, mPanTro3_chr23_hap_1_hsa22, SF1
}

LENGTHS = {
    'CM054434.2': 231_299_448,
    'CM068905.1': 201_579_334,
    'CM054437.2': 191_670_129,
    'CM054438.2': 178_964_043,
    'CM054439.2': 183_320_697,
    'CM054440.2': 174_648_847,
    'CM054441.2': 155_691_389,
    'CM054442.2': 146_288_486,
    'CM054443.2': 136_991_367,
    'CM054444.2': 140_160_335,
    'CM054445.2': 118_863_153,
    'CM054446.2': 122_853_238,
    'CM054447.2': 144_476_839,
    'CM054448.2': 120_149_342,
    'CM054449.2': 104_701_121,
    'CM054450.2': 93_846_347,
    'CM054451.2': 90_695_042,
    'CM054452.2': 94_528_409,
    'CM054453.2': 99_595_324,
    'CM054454.2': 68_087_067,
    'CM054455.2': 78_115_444,
    'CM054456.2': 51_350_302,
    'CM068906.1': 59_520_411,
}
