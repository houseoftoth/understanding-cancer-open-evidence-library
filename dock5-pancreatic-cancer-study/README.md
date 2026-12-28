# Is DOCK5 a Real Weak Spot in Pancreatic Cancer?

*A reproducible follow-up investigation using free public lab, patient-tumor, protein-structure, and drug-chemistry datasets.*  
Authored under the **Understanding Cancer: Open Evidence Library** by **Sasha Toth** (December 2026).

> **Educational research only — not medical advice.** This study is a computational analysis of public scientific datasets. It is not medical advice, does not describe a proven treatment or cure, and is not a substitute for care from a qualified oncologist or medical team. The author claims no medical credentials, and this report includes **no medication doses**.

---

## The Bottom Line (Plain English)

In our [previous pancreatic cancer study](../pancreatic-cancer-study/README.md), a little-studied gene called **DOCK5** stood out as the least explored weak spot in pancreatic ductal adenocarcinoma (PDAC): **42.2%** of pancreatic cancer cell lines depended on it to survive, compared with **3.9%** of other cancers.

**We stress-tested DOCK5 from every angle to see if that signal is real or an illusion. Here is the honest verdict:**

1. **The weak spot is real — it is NOT a lab glitch.** When we checked a completely separate gene-silencing technology (Project Achilles shRNA/RNAi, 214 cell lines), **42.9% (6 of 14)** of pancreatic cancer cell lines depended on DOCK5, versus **2.5% (5 of 200)** of other cancers (**Odds Ratio = 29.3, p = 9.4 × 10⁻⁶**). All 6 pancreatic cancer RNAi hits were also confirmed in CRISPR data. An independent Open Targets curation (50 pancreas lines) likewise showed **44.0%** dependency, plus **40.0%** in hepatopancreatic ampulla and **21.6%** in bile-duct cancers.
2. **KRAS G12D pancreatic tumors need DOCK5 the most.** Inside pancreatic cancer (n = 45 cell lines), tumors with the most common mutation (**KRAS G12D**, n = 19) were far more dependent on DOCK5 (**63.2% strongly dependent**, mean score **-0.672**) than **KRAS G12V** lines (**28.6%**, mean **-0.345**, *p* = 0.0083) or all non-G12D lines combined (**26.9%**, *p* = 0.0023). Even after controlling for KRAS mutation and KRAS dependency across 1,103 cell lines, pancreatic lineage (*p* = 3.0 × 10⁻¹⁰) and biliary lineage (*p* = 1.4 × 10⁻⁸) remain independent drivers of DOCK5 vulnerability.
3. **Real human pancreatic tumors actually make the DOCK5 protein complex.** Across **140 real patient PDAC tumors** with mass-spectrometry proteomics (CPTAC-PDAC), DOCK5 protein was detected in **100% (140/140)** of tumors, tracked closely with its RNA (*ρ* = 0.593, *p* = 1.1 × 10⁻¹⁴), and co-expressed with the exact focal-adhesion and Rac1 partner proteins identified in lab screens (**ITGB1** *ρ* = 0.451, **BCAR1/p130Cas** *ρ* = 0.414, **ILK** *ρ* = 0.370, **ELMO2** *ρ* = 0.348). In TCGA-PAAD patient tumors, KRAS-mutant tumors also expressed significantly more DOCK5 RNA than KRAS-wild-type tumors (mean 9.39 vs 8.44, *p* = 3.7 × 10⁻⁷).
4. **Honest negative finding: DOCK5 does NOT predict patient survival.** Across three independent patient cohorts—**TCGA-PAAD KRAS-mutant** (n = 109, Cox HR = 0.94, *p* = 0.56), **CPTAC-PDAC protein** (n = 134, HR = 0.99, *p* = 0.94; mRNA HR = 1.05, *p* = 0.68), and **QCMG-PAAD** (n = 96, HR = 1.22, *p* = 0.14)—patients with higher DOCK5 lived no shorter or longer than those with lower DOCK5. An apparent survival link in unadjusted all-TCGA-PAAD (HR = 1.48, *p* = 0.0015) disappeared completely once KRAS-wild-type / non-PDAC tumors were separated out. (A gene does not need to predict survival on its own to be a valid drug target, but DOCK5 should **not** be claimed as a survival biomarker.)
5. **The biggest barrier is chemistry, not biology.** There are **0 clinical trials** targeting DOCK5, and **no existing repurposed drug** in PRISM 24Q2, GDSC1, or GDSC2 selectively kills DOCK5-dependent cells inside PDAC after multiple-testing correction. Open Targets flags that DOCK5 has **no deep classic small-molecule enzyme pocket**. Existing lab inhibitors in ChEMBL (C21 and 2,7-diazaspiro[4,4]nonane analogs) are weak micromolar tool compounds (best human DOCK5 IC₅₀ = **8,000 nM / 8 µM**)—about **1,000× weaker** than the 8 nM inhibitors already discovered for its close cousin DOCK2. However, experimental 3D cryo-EM structures of human DOCK5 exist (**PDB 7DPA** at 3.8 Å and **PDB 8ZJ2**), and Open Targets flags DOCK5 as amenable to **targeted protein degradation (PROTACs)**.

**Verdict: DOCK5 remains a genuine, under-explored preclinical target for KRAS G12D pancreatic cancer — NOT a ready-to-use treatment.** It warrants a focused wet-lab validation in KRAS G12D PDAC organoids and a dedicated medicinal-chemistry or PROTAC-discovery effort, with careful monitoring for bone (osteoclast) and eye-lens safety signals seen in mouse knockouts.

---

## 1. Does the DOCK5 Dependency Hold Up in Independent Datasets?

Yes. A major concern with any CRISPR screen hit is that it could be a guide-RNA off-target effect or a DNA copy-number cutting artifact (especially because *DOCK5* sits on chromosome **8p21.2**, a region frequently altered in epithelial cancers).

We checked three lines of independent evidence:

| Dataset | Technology | Pancreatic Cancer (PDAC) | Other Cancers | Statistical Evidence |
|---|---|---|---|---|
| **DepMap 24Q4 (Broad/Sanger Chronos)** | CRISPR-Cas9 | **42.2%** (19/45 < -0.5; mean -0.476) | **3.9%** (44/1,133; mean -0.096) | Mann–Whitney *p* = 4.9 × 10⁻¹⁴ |
| **Project Achilles (via Harmonizome)** | **shRNA / RNAi** (independent technology) | **42.9%** (6/14 essential hits) | **2.5%** (5/200 essential hits) | **OR = 29.3**, Fisher *p* = 9.4 × 10⁻⁶ |
| **Open Targets Essentiality** | Curated CRISPR release | **44.0%** (22/50 pancreas, mean -0.508) | **21.6%** bile duct (37), **40.0%** ampulla (5) | Highest-ranked tissue of 29 |

Every single one of the **6 PDAC cell lines** flagged as DOCK5-dependent by shRNA/RNAi (**KP-2, SU.86.86, HPAF-II, AsPC-1, CFPAC-1, Panc 08.13**) was also strongly dependent in DepMap 24Q4 CRISPR (Chronos scores from **-0.58 to -1.17**). This rules out a CRISPR-only artifact.

![DOCK5 replication and KRAS G12D enrichment](figures/fig1_dock5_replication_and_kras_g12d.png)

---

## 2. What Does DOCK5 Do, and Which Tumors Depend on It?

### What DOCK5 does inside a cancer cell
DOCK5 is a large scaffolding and signaling protein (1,870 amino acids) that turns on **Rac1**, a molecular switch controlling how cells grip their surroundings, remodel their internal skeleton, and survive stress.

When we correlated DOCK5's CRISPR profile against all ~18,400 genes across **1,178 cancer cell lines**, an unmistakable biological circuit emerged:
- **Top partners that fail together with DOCK5 (positive co-dependencies, all FDR < 10⁻²⁰):**
  - Focal-adhesion scaffold: **CRKL** (*r* = 0.438), **ILK** (*r* = 0.428), **CRK** (*r* = 0.387), **BCAR1 / p130Cas** (*r* = 0.380), **TLN1 / Talin-1** (*r* = 0.363), **RSU1** (*r* = 0.360), **PTK2 / FAK** (*r* = 0.294).
  - Rac1 / ELMO2 / actin machinery: **NCKAP1** (WAVE complex, *r* = 0.408), **RAC1** (*r* = 0.345), **ELMO2** (*r* = 0.289). Notably, **ELMO2**—not ELMO1—is DOCK5's main functional partner in pancreatic cancer cells (26.7% of PDAC lines depend on ELMO2 vs 0% for ELMO1).
  - Oncogenic and mechanical growth switches: **KRAS** (*r* = 0.424), **TEAD1** (the YAP/TAZ transcription partner, *r* = 0.345), and **SRC** (*r* = 0.322).
- **Tumor suppressors whose loss opposes DOCK5 loss (negative co-dependencies, all FDR < 10⁻¹⁹):** **PRAG1** (*r* = -0.358), **PTPN12** (*r* = -0.337), **TAOK1** (*r* = -0.329), **PDCD10** (*r* = -0.326), **AMOTL2** (*r* = -0.318), **AJUBA** (*r* = -0.314), and **NF2 / Merlin** (*r* = -0.278)—the core **Hippo pathway** that normally keeps YAP/TAZ turned off.

This aligns with a 2025 triple-negative breast cancer study (*Molecular Omics*, PMID: 40353692) showing that DOCK5 links focal-adhesion architecture to YAP/TAZ-driven survival and drug resistance.

### Which pancreatic tumors depend on DOCK5 (Biomarkers)
- **KRAS G12D is the strongest genetic biomarker:** Inside PDAC, **63.2% (12/19)** of KRAS G12D lines depend strongly on DOCK5 (mean Chronos **-0.672**), versus **28.6% (4/14)** of KRAS G12V lines (mean **-0.345**, *p* = 0.0083) and **0% (0/3)** of KRAS-wild-type lines (mean **-0.122**). KRAS dependency itself did not significantly differ between G12D and G12V (*p* = 0.150), suggesting a real G12D-enriched reliance on the DOCK5 axis.
- **DOCK5 minus DOCK1 expression balance:** Higher **DOCK5 mRNA** alone predicts dependency inside PDAC (*ρ* = -0.437, *p* = 0.0034; AUROC = **0.704**). Combining higher DOCK5 with lower **DOCK1** (its closest paralog) improves prediction to **AUROC = 0.770**, though DOCK1 alone did not reach statistical significance (*ρ* = +0.210, *p* = 0.177). (Note: *DOCK1* itself is absent from the DepMap 24Q4 CRISPR matrix, so DOCK1 CRISPR dependency could not be tested directly.)
- **What did NOT predict dependency (honest negatives):** Neither the **Moffitt Classical vs. Basal-like** PDAC transcriptional subtype (*ρ* = -0.150, *p* = 0.338) nor **TP53, SMAD4, CDKN2A, ARID1A, or RNF43** mutations significantly predicted DOCK5 dependency (all *p* > 0.08).

![DOCK5 pathway co-dependencies and biomarkers](figures/fig2_dock5_pathway_and_biomarkers.png)

---

## 3. What Do Real Patient Pancreatic Tumors Show?

Cell lines grown on plastic dishes can behave differently from real tumors in patients. We therefore pulled three independent public patient cohorts from **cBioPortal**:
1. **TCGA-PAAD PanCancer Atlas** (n = 184; mRNA, copy number, mutations, survival)
2. **CPTAC-PDAC (Cell 2021)** (n = 140; **mass-spectrometry proteomics** + mRNA, mutations, survival)
3. **QCMG-PAAD (Nature 2016)** (n = 96 with RNA-seq; mutations, survival)

### What held up in patients
- **DOCK5 is a wild-type (non-mutated) dependency:** Somatic mutations in *DOCK5* are ultra-rare (**0.5%** in TCGA-PAAD, **0.7%** in QCMG-PAAD). Even though 31% of TCGA-PAAD tumors carry heterozygous/homozygous copy loss on chromosome 8p21.2, DOCK5 mRNA stays actively expressed (mean 8.85 vs 9.05 in diploid tumors, *p* = 0.163).
- **The DOCK5 protein complex is intact in 100% of patient PDAC tumors:** In CPTAC-PDAC (n = 140), DOCK5 protein was quantified in **140/140 tumors**, correlated strongly with DOCK5 mRNA (*ρ* = 0.593, *p* = 1.1 × 10⁻¹⁴), and co-expressed at the protein level with **ITGB1** (*ρ* = 0.451, *p* = 2.3 × 10⁻⁸), **BCAR1** (*ρ* = 0.414, *p* = 3.7 × 10⁻⁷), **ILK** (*ρ* = 0.370, *p* = 6.9 × 10⁻⁶), **ELMO2** (*ρ* = 0.348, *p* = 2.5 × 10⁻⁵), **YAP1** (*ρ* = 0.216, *p* = 0.010), and **RAC1** (*ρ* = 0.195, *p* = 0.021).
- **KRAS-mutant patient tumors express higher DOCK5:** In TCGA-PAAD, KRAS-mutant tumors (n = 110) had significantly higher DOCK5 mRNA than KRAS-wild-type tumors (n = 67; mean 9.39 vs 8.44, *p* = 3.7 × 10⁻⁷).

### Honest negative finding: Survival
Across all three cohorts, **DOCK5 expression does not predict overall survival inside KRAS-mutant PDAC**:

| Patient Cohort | Measurement | Patients (Deaths) | Median OS (High vs Low) | Log-Rank *p* | Continuous Cox HR per 1 SD (95% CI) | Cox *p* |
|---|---|---|---|---|---|---|
| TCGA-PAAD (all tumors — *confounded by KRAS-WT*) | mRNA | 176 (92) | 19.8 vs 21.4 mo | 0.116 | **1.48** (1.16–1.89) | **0.0015*** |
| **TCGA-PAAD (KRAS-mutant only)** | mRNA | 109 (67) | 19.7 vs 16.8 mo | 0.312 | **0.94** (0.75–1.17) | 0.564 |
| **CPTAC-PDAC** | **Protein** | 134 (76) | 19.8 vs 19.7 mo | 0.851 | **0.99** (0.80–1.23) | 0.940 |
| **CPTAC-PDAC** | mRNA | 134 (76) | 14.9 vs 23.5 mo | 0.323 | **1.05** (0.84–1.31) | 0.679 |
| **QCMG-PAAD** | mRNA | 96 (60) | 17.7 vs 20.7 mo | 0.775 | **1.22** (0.94–1.58) | 0.137 |

*\*The unadjusted all-TCGA-PAAD signal disappears once KRAS-wild-type / non-PDAC tumors (which have both lower DOCK5 and much longer survival) are separated out.*

![Patient tumor evidence across TCGA-PAAD, CPTAC-PDAC, and QCMG](figures/fig3_patient_tumors_cptac_tcga_qcmg.png)

---

## 4. Can DOCK5 Be Targeted With a Drug? (Structure, Chemistry & Safety)

### Clinical trials & existing drugs
- **ClinicalTrials.gov:** **0 clinical trials** target DOCK5 (or DOCK1, DOCK2, or ELMO1).
- **Drug-response screening (PRISM 24Q2, GDSC1, GDSC2):**
  - **Inside PDAC alone (n = 25–30 cell lines):** **Zero drugs passed FDR < 0.05** in PRISM 24Q2, GDSC1, or GDSC2. No currently screened drug cleanly substitutes for direct DOCK5 loss inside PDAC.
  - **Pan-cancer (n = 536–702 cell lines):** The single top FDR-significant hit in PRISM 24Q2 was **MRTX1133** (a **KRAS G12D inhibitor**, *r* = 0.147, FDR = 0.036), followed by multiple **MEK inhibitors**; in independent Sanger **GDSC1**, the top FDR-significant hits were four **MEK inhibitors** (**PD0325901, Selumetinib, Trametinib, Refametinib**, FDR ≤ 3.6 × 10⁻⁴) and the **SRC inhibitor Dasatinib** (FDR = 0.036). This reinforces that DOCK5 sits directly downstream of KRAS/MEK/SRC signaling and suggests testing **KRAS G12D + DOCK5** (or **FAK/SRC + KRAS**) combinations in the lab.

### Protein structure & druggability reality check
- **3D cryo-EM structures exist:** Human **ELMO1–DOCK5–Rac1** (**PDB 7DPA**, 3.8 Å, *Science Advances* 2021, PMID: 34290093) and **RhoG–DOCK5–ELMO1–Rac1** (**PDB 8ZJ2**, 4.66 Å, 2024, PMID: 38857861) are publicly available.
- **No deep classic enzyme pocket:** Open Targets tractability scores human DOCK5 as `High-Quality Pocket = False` and `Med-Quality Pocket = False` for conventional small molecules, but **positive for PROTAC/degrader feasibility** (`Database Ubiquitination = True`, `Half-life Data = True`, `Small Molecule Binder = True`).
- **Known tool inhibitors are too weak for clinical use (the ~1,000× potency gap):**
  - **C21** (*N*-(3,5-dichlorophenyl)benzenesulfonamide; *Nat Commun* 2015, PMID: 25645278; *Sci Rep* 2017, PMID: 29089502) is an allosteric, non-competitive inhibitor of the DOCK5 DHR-2 catalytic domain that works in mouse osteoporosis models.
  - **2,7-Diazaspiro[4,4]nonane derivatives** (*J Med Chem* 2020, PMID: 33175535; ChEMBL target `CHEMBL4739705`, 21 curated activities) reach a best human DOCK5 DHR-2 IC₅₀ of **8,000 nM (8 µM)** (`CHEMBL4749280`), with most analogs at **20–44 µM**.
  - By contrast, ChEMBL lists **8–31 nM** inhibitors for DOCK5's close paralog **DOCK2** (`CHEMBL4105810`), proving that nanomolar inhibition of the DOCK–Rac1 interface is chemically achievable—but has not yet been achieved for DOCK5.

### Healthy-organ safety profile & mouse knockout watch-outs
- **Healthy human tissues (HPA + GTEx consensus):** DOCK5 RNA is low in healthy pancreas (**4.2 nTPM**), kidney (**3.8**), cerebral cortex (**5.5**), heart muscle (**6.9**), colon (**7.7**), and lung (**8.4**), with higher levels in immune/hematopoietic organs (**spleen 17.7, bone marrow 16.1**) and liver (**13.9**).
- **Important safety watch-outs from mouse genetics:** *Dock5*-knockout mice are **viable and survive to adulthood**, which is encouraging for systemic tolerability. However, published knockout and inhibitor studies document four specific on-target risks that any future drug program would need to monitor:
  1. **Bone remodeling (osteoclasts):** DOCK5 is essential for bone resorption by osteoclasts; blocking it causes increased bone mass / mild osteopetrosis (PMID: 21542010, 25645278).
  2. **Eye lens:** *Dock5* mutant mice develop lens rupture and **cataracts** (Open Targets / MGI phenotype).
  3. **Innate immune cells:** DOCK5 contributes to neutrophil chemotaxis/ROS production alongside DOCK2 (PMID: 25339677) and mast-cell degranulation (PMID: 24913231).
  4. **Metabolism:** Mouse studies link DOCK5 to hepatic insulin sensitivity and mTORC1 signaling (PMID: 31885214).

![Druggability, drug-response signals, and healthy organ safety](figures/fig4_druggability_drugs_and_safety.png)

---

## 5. What Is New vs. Already Known?

- **Already known in published literature:** DOCK5 is a Rac1-activating DOCK-A GEF that pairs with ELMO proteins (cryo-EM structures PDB 7DPA & 8ZJ2), drives osteoclast bone resorption, can be blocked with micromolar tool compounds (C21 and spiro-nonanes), and promotes focal-adhesion/YAP-TAZ drug resistance in triple-negative breast cancer (2025, PMID: 40353692). Its paralog DOCK1 has been studied in RAS-driven cancer macropinocytosis/invasion using the tool inhibitor TBOPP (PMID: 28467910).
- **What this study adds (new synthesis):**
  - Across Europe PMC, **zero dedicated studies** have evaluated DOCK5 as a therapeutic dependency in pancreatic cancer.
  - We show **cross-technology replication** (CRISPR + independent Project Achilles shRNA/RNAi, OR = 29.3), **KRAS-adjusted multivariable independence** (*p* = 3.0 × 10⁻¹⁰ for PDAC lineage), a **KRAS G12D subtype enrichment** inside PDAC (63.2% vs 28.6% in G12V, *p* = 0.0083), **patient-tumor protein-level confirmation** of the DOCK5–ELMO2–ITGB1–BCAR1–ILK module in 140/140 CPTAC-PDAC tumors, and an **honest refutation of DOCK5 as a prognostic survival marker** after correcting for KRAS-WT confounding in TCGA-PAAD.

---

## 6. Limitations & Concrete Next Step

### Limitations
- **2D plastic cell lines vs. 3D human tumors:** Both DepMap CRISPR and Project Achilles RNAi were run in 2D culture, where focal-adhesion genes can sometimes show stronger effects than in 3D stroma-rich tumors (though CPTAC confirms the proteins are strongly co-expressed in real human PDAC).
- **Small PDAC subgroup sizes:** Only 45 PDAC lines had CRISPR data (19 G12D, 14 G12V, 3 WT), 14 had Achilles RNAi data, and 25–30 overlapped PRISM/GDSC drug screens.
- **DOCK1 absent from DepMap 24Q4 CRISPR:** Paralog buffering by DOCK1 could only be evaluated via RNA expression, not DOCK1/DOCK5 double-knockout screens.
- **No wet-lab experiments performed here:** All results are computational and hypothesis-generating.

### Concrete next step for a cancer research lab
1. **3D organoid genetic validation:** Perform CRISPR knockout or inducible shRNA knockdown of **DOCK5** (alone and with **DOCK1** co-depletion) in a panel of **KRAS G12D vs. KRAS G12V patient-derived PDAC organoids** alongside matched normal human pancreatic ductal organoids, measuring growth, Rac1-GTP levels, and YAP/TAZ nuclear localization.
2. **Combination test:** Test whether DOCK5 loss sensitizes KRAS G12D PDAC organoids to **MRTX1133** (or other clinical RAS/MEK/FAK/SRC inhibitors) and delays adaptive resistance.
3. **Chemical probe / PROTAC kickoff:** Test C21 / `CHEMBL4749280` as a starting scaffold for **DOCK5-directed PROTACs** (using the PDB 7DPA/8ZJ2 cryo-EM structures) to bridge the ~1,000× potency gap from micromolar tool compounds to nanomolar degraders.

---

## 7. Technical Summary & Reproducible Files

### Multivariable Pan-Cancer OLS Regression (`n = 1,103`, `R² = 0.282`)
Outcome: `DOCK5_chronos` (more negative = stronger dependency).

| Predictor | Coefficient | Std. Error | *t* | *p*-value |
|---|---:|---:|---:|---:|
| `is_PDAC` | **-0.208** | 0.033 | -6.36 | **3.0 × 10⁻¹⁰** |
| `is_Biliary` | **-0.185** | 0.032 | -5.71 | **1.4 × 10⁻⁸** |
| `KRAS_chronos` | **+0.117** | 0.016 | +7.44 | **2.1 × 10⁻¹³** |
| `DOCK5_expr` | **-0.036** | 0.005 | -7.90 | **7.0 × 10⁻¹⁵** |
| `KRAS_mut` | +0.012 | 0.025 | +0.49 | 0.626 |
| `DOCK1_expr` | +0.002 | 0.004 | +0.39 | 0.698 |
| `ELMO2_expr` | -0.001 | 0.008 | -0.11 | 0.915 |

### Repository Contents
- `scripts/01_dock5_depmap_deep_dive.py` — DepMap 24Q4 CRISPR, expression, mutations, co-dependencies, PRISM 24Q2, and HPA normal-tissue analysis.
- `scripts/02_patient_cohorts_cbioportal.py` — Live cBioPortal API extraction and survival/proteomics analysis for TCGA-PAAD, CPTAC-PDAC, and QCMG-PAAD.
- `scripts/03_independent_validation_and_synthesis.py` — Project Achilles RNAi validation (Harmonizome API), KRAS-controlled multivariable OLS, KRAS codon subtypes, and biomarker AUROC.
- `scripts/04_make_figures.py` — Reproduces all four figures in `figures/`.
- `results/` — Compact summary CSV tables backing every number in this report.
- `REPRODUCE.md` — Exact data sources, licenses, and rerun commands.