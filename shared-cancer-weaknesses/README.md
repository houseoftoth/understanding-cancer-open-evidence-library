# Shared Weaknesses Across Cancers

*By Sasha Toth. December 27, 2026. Computational research using free public data.*

> **Research only, not medical advice.** This is a computer analysis of public cell-line and patient datasets. Nothing here has been tested in a lab, in animals, or in patients, and nothing here is a proven cure or treatment. The author claims no medical credentials and gives no medication doses. This is not a substitute for care from a qualified doctor or oncologist.

## Question

Some cancer cells survive treatment and can restart the tumor. In lab data, cells with a more mesenchymal gene-expression pattern (high levels of genes such as VIM, ZEB1 and AXL, and low levels of epithelial genes such as CDH1 and EPCAM) share features with these drug-tolerant cells. This study uses that **mesenchymal score** as a stand-in for the treatment-surviving state. It is a proxy, not a direct measurement of cells that survived treatment.

The question: which genetic weaknesses are shared across many cancer types, do mesenchymal-high and mesenchymal-low cells depend on different genes, and do healthy tissues have a backup for those genes?

## Data

| Dataset | Used for | Size |
|---|---|---|
| DepMap 24Q4 CRISPR gene effect | Gene dependencies | 1,178 cancer cell lines; 940 solid tumor lines in 20 cancer types |
| Sanger Project Score | Independent check of dependencies | 315 cell lines overlapping DepMap |
| PRISM 24Q2 drug screen | Drug responses | 6,790 compound entries; 638 solid tumor lines |
| GDSC2 drug screen | Drug responses | 276 drugs; 449 solid tumor lines |
| Human Protein Atlas consensus RNA | Backup genes in healthy tissue | 50 tissues; 6 checked here (brain cortex, heart, liver, kidney, lung, bone marrow) |
| TCGA Pan-Cancer Atlas (cBioPortal) | Patient tumors | 4,619 samples in 10 cancer types |

A line counts as **dependent** on a gene when its CRISPR gene effect is below -0.5. "Mesenchymal-high" means the top 25% of solid tumor lines by mesenchymal score; "mesenchymal-low" means the bottom 25%. Correlations with the score are controlled for cancer type.

## Findings

### 1. Mesenchymal-high and mesenchymal-low cells depend on different genes

![Opposite dependencies along the mesenchymal score](figures/fig1_mesenchymal_axis_and_dependency_unions.png)

| Gene | More essential in | Partial r with mesenchymal score | Dependent: mesenchymal-high lines | Dependent: mesenchymal-low lines |
|---|---|---:|---:|---:|
| CDS2 | mesenchymal-high | -0.46 | 55.7% | 2.1% |
| ITGAV | mesenchymal-high | -0.48 | 87.2% | 37.0% |
| FERMT2 | mesenchymal-high | -0.43 | 87.7% | 26.8% |
| PTK2 (FAK) | mesenchymal-high | -0.41 | 80.0% | 39.2% |
| ELMO2 | mesenchymal-high | -0.48 | 30.2% | 2.1% |
| STX4 | mesenchymal-low | +0.38 | 7.2% | 64.3% |
| KLF5 | mesenchymal-low | +0.29 | 0.9% | 54.9% |

All correlations above have FDR-adjusted q < 1e-15 in DepMap. In Sanger Project Score, the same direction appears for CDS2 (r = +0.39; Sanger scores run in the opposite direction to DepMap), STX4 (r = -0.41) and KLF5 (r = -0.24). The KLF5 replication is weaker.

ELMO2 shows a strong correlation but is strongly required in only 30% of mesenchymal-high lines, so it is a weaker candidate than ITGAV, FERMT2 or PTK2.

**Pairing genes (unions, not tested combinations).** The table below counts lines that are dependent on at least one of the two genes, based on separate CRISPR knockouts. No pair was tested together, and nothing here shows that blocking one gene pushes cells toward the other state.

| Genes | Lines dependent on at least one | Cancer types where at least half of lines are covered |
|---|---:|---:|
| CDS2 or STX4 | 55.7% | 14 of 20 |
| PTK2 or STX4 | 71.9% | 20 of 20 |
| ITGAV or STX4 | 78.5% | 19 of 20 |

For comparison, 28.5% of solid tumor lines depend on CDS2 alone, 59.4% on ITGAV alone and 29.9% on STX4 alone.

### 2. PTK2 knockout and the FAK inhibitor defactinib give very different results

In mesenchymal-high solid tumor lines, CRISPR knockout of PTK2 (FAK) left 80.0% dependent. In the same group in PRISM 24Q2, the FAK kinase inhibitor defactinib reduced the growth signal strongly (log-fold change below -1) in 3.1%, and its response was not related to the mesenchymal score (r = +0.02, p = 0.73).

These are different assays with different cut-offs, so the percentages are not directly comparable. One hypothesis is that FAK supports these cells partly as a scaffold protein, so removing the protein could matter more than blocking its enzyme activity. That has not been tested here. Other explanations, such as drug concentration or incomplete inhibition, are also possible.

### 3. Backup-gene weaknesses and healthy-tissue RNA

In a backup-gene (paralog) weakness, cancer cells that have lost one gene depend on its twin. If healthy cells still have the first gene, they might be spared. Whether that holds depends on the healthy tissue, and RNA levels can only suggest it.

"Very low" below means biomarker RNA below 1 on the log2(TPM+1) scale (TPM below 1). For UXS1, "high" means UGDH in the top 20%.

| Target | Biomarker | Dependent: biomarker-positive lines | Dependent: biomarker-negative lines | Biomarker-positive lines | Sanger r with biomarker |
|---|---|---:|---:|---:|---:|
| RPP25L | RPP25 very low | 93.6% | 2.2% | 236 | +0.69 |
| CDS2 | CDS1 very low | 71.0% | 4.7% | 414 | +0.60 |
| STX4 | STX2 very low | 96.2% | 9.8% | 26 | +0.47 |
| CYB5B | CYB5A very low | 75.4% | 10.5% | 57 | +0.48 |
| UXS1 | UGDH high | 36.7% | 10.1% | 221 | -0.35 |
| PTDSS1 | ZHX3 very low | 32.1% | 13.4% | 28 | +0.24 |

PTDSS1 is included because its backup gene PTDSS2 is often discussed in the literature, but in this screen PTDSS2 RNA was only weakly related to PTDSS1 dependency (r = 0.14). The unbiased search picked ZHX3 instead, also a weak link. So PTDSS1 is not a clear backup-gene weakness in these data.

![Dependency by biomarker and backup-gene RNA in healthy tissues](figures/fig2_biomarker_dependency_and_backup_gene_rna.png)

Backup-gene RNA in healthy tissue (nTPM):

| Backup gene | Brain | Heart | Liver | Kidney | Lung | Bone marrow | Predicted concern |
|---|---:|---:|---:|---:|---:|---:|---|
| CYB5A (for CYB5B) | 33.6 | 80.7 | 2306.7 | 828.0 | 335.8 | 23.8 | Backup present in all six |
| STX2 (for STX4) | 8.2 | 16.0 | 11.9 | 11.8 | 15.9 | 3.1 | Backup present in all six, lowest in marrow |
| PTDSS2 (for PTDSS1) | 19.2 | 23.9 | 13.3 | 20.1 | 12.3 | 2.1 | Backup present, lowest in marrow |
| RPP25 (for RPP25L) | 8.8 | 6.9 | 3.9 | 7.2 | 7.2 | 0.4 | Very low in bone marrow |
| CDS1 (for CDS2) | 12.8 | 0.5 | 0.5 | 13.9 | 10.0 | 0.6 | Very low in heart, liver, bone marrow |
| UGDH (linked to UXS1) | 10.8 | 16.5 | 128.7 | 35.0 | 17.9 | 2.3 | High in liver |

These are **predictions from RNA**, not measured toxicity. Low RNA does not prove a tissue lacks the backup protein, and protein levels, delivery and dose would all matter.

A four-gene set (CDS2, PTDSS1, RPP25L, UXS1) has at least one dependency in 67.0% of the 940 solid tumor lines (630 lines); adding NMNAT1 gives 70.0%. This counts any dependency on these genes, whether or not the line has the matching biomarker. Counting only lines that are dependent **and** have the matching biomarker gives 43.8% (412 lines). It is a union of separate knockouts, not a tested combination, and three of the four genes have a predicted healthy-tissue concern above.

**Trial records.** A ClinicalTrials.gov search on December 27, 2026 for each gene name together with "cancer" (CDS2, RPP25L, UXS1, STX4, PTDSS1, CYB5B, FERMT2 or Kindlin-2, ELMO2) returned 0 records. A keyword search can miss trials listed under other names or drug names, and it does not cover unregistered studies.

### 4. Patient tumors: mesenchymal score and CDS1 RNA

![TCGA CDS1 correlation and statin replicates](figures/fig3_tcga_cds1_and_statin_replicates.png)

In all 10 TCGA cancer types, tumors with a higher mesenchymal score had lower CDS1 RNA. The correlation ranged from -0.19 (glioblastoma) to -0.73 (pancreas), and was below -0.30 in 8 of 10 types. The same pattern is strong in the cell lines (r = -0.81). This is a correlation in bulk tumor RNA, which also includes non-cancer cells. It does not show that the mesenchymal state switches CDS1 off, and the mesenchymal score was not linked to progression-free survival in these cohorts (all log-rank p > 0.07).

### 5. Statins and dasatinib: results depend on the dataset

**Statins.** An earlier version of this analysis reported that pitavastatin strongly affected mesenchymal-high lines while common statins did not. That comparison kept only one replicate per drug, the one with the most cell lines, which mixed PRISM screens. With every replicate shown (Figure 3B):

| Drug | Screen | Lines | Mesenchymal-high lines strongly reduced | Partial r |
|---|---|---:|---:|---:|
| Pitavastatin | REP.1M | 626 | 77.5% | -0.22 |
| Pitavastatin | REP.PRIMARY | 448 | 45.0% | -0.20 |
| Fluvastatin | REP.PRIMARY | 429 | 52.5% | -0.11 |
| Simvastatin | REP.PRIMARY | 423 | 46.2% | -0.17 |
| Simvastatin | REP.PRIMARY | 429 | 18.8% | -0.10 |
| Mevastatin | REP.PRIMARY | 423 | 35.6% | -0.18 |
| Lovastatin | REP.PRIMARY | 447 | 19.4% | -0.12 |
| Atorvastatin | REP.1M | 627 | 5.0% | +0.03 |
| Atorvastatin | REP.PRIMARY | 448 | 21.2% | -0.10 |
| Rosuvastatin | REP.1M | 627 | 5.0% | +0.03 |
| Pravastatin | REP.PRIMARY | 444 | 0.0% | -0.11 |

Pitavastatin showed the same direction in both of its screens, but in the REP.PRIMARY screen its 45.0% is close to fluvastatin (52.5%) and one simvastatin replicate (46.2%). Other statins also affected mesenchymal-high lines more than mesenchymal-low lines in several replicates. So pitavastatin is not clearly set apart from the other statins, and the statin results are not consistent enough to support a treatment lead.

**Dasatinib.** Dasatinib ranked first of 276 drugs in GDSC2 for a stronger effect in mesenchymal-high lines (r = -0.23, p < 1e-5). In PRISM 24Q2 it showed no such selectivity (r = -0.02, p = 0.62), although it did reduce growth in many lines. Because the two screens disagree, dasatinib is not presented as a lead.

## What is known and what is added

Several backup-gene weaknesses used here were reported before in separate studies, including CDS2/CDS1, UXS1/UGDH, PTDSS1/PTDSS2 and RPP25L/RPP25. Dependencies linked to the mesenchymal or focal-adhesion state have also been studied before. This study does not claim to have discovered them.

What this study adds is a side-by-side comparison on the same public datasets: the mesenchymal-high versus mesenchymal-low split across 20 solid tumor types, unions of separate dependencies, backup-gene RNA in six healthy tissues, and checks of drug results across replicates and screens. These are computational comparisons, not new treatments.

## Limitations

- Cell lines grown in dishes are not tumors, and CRISPR knockout is not a drug.
- The mesenchymal score is a proxy for treatment-surviving cells.
- Unions of dependencies are not tested combinations.
- Healthy-tissue safety is predicted from RNA only.
- Bulk tumor RNA includes non-cancer cells.
- Drug results can differ between screens and replicates, as shown for statins and dasatinib.

## Files

- `scripts/`: analysis scripts 01 to 04, figure script 05, and statin replicate table 06.
- `results/`: derived CSV tables.
- `figures/`: the three figures.
- [REPRODUCE.md](REPRODUCE.md): data sources and run order.
