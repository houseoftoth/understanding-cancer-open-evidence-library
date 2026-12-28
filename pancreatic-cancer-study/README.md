# Pancreatic Cancer (PDAC): Finding Weak Spots and Candidate Treatments from Public Lab Data

*A plain-language, reproducible computational study.* Maintained by **Sasha Toth**.

> **Educational and research exploration only — not medical advice or a cure.** This study analyzes public laboratory cell-line datasets and patient tumor statistics to prioritize treatment ideas for future laboratory testing. It does **not** prove a cure, does **not** recommend any treatment for patients, claims no medical credentials, and includes **no medication doses**. Never start, stop, or change cancer care based on computer analysis—always work with a qualified oncology team.

---

## The Bottom Line (Plain English)

Pancreatic ductal adenocarcinoma (PDAC) is one of the deadliest and most drug-resistant cancers. We combined **five free public cancer databases**—genetic knockout screens, two independent drug screens, healthy-organ gene expression data, and real patient tumor profiles—to ask a direct question:

> **Which genes do pancreatic cancer cells depend on to survive that healthy organs can live without, and which existing or clinical-stage drugs can hit them?**

### What we found

1. **No single existing pill cures pancreatic cancer—and our data shows why.** Across **6,791 compounds** in Broad's PRISM screen and **664 drug screens** in Sanger's GDSC1/GDSC2 screens, standard chemotherapies (gemcitabine, paclitaxel, oxaliplatin, irinotecan) were actually **less effective** against pancreatic cancer cells than against other cancers (2.3× to 6.5× higher doses needed in GDSC2).
2. **One existing drug class stood out across all three independent drug screens: MEK1/2 inhibitors** (trametinib, PD-0325901, selumetinib, cobimetinib, refametinib). For example, trametinib needed an **8-fold lower dose** in pancreatic cancer than in other cancers in GDSC1 (*FDR* = 0.0009) and ranked #2 in PRISM (*FDR* = 0.017). **However, MEK inhibitors alone already failed in human clinical trials** (such as NCT01231581) because pancreatic cancer cells quickly adapt and route around the block.
3. **Our genetic screen explains *how* pancreatic cancer escapes—and points to three concrete treatment paths plus one major unexplored drug target:**
   - **Path 1 (Broadest reach — ~93% of PDAC is KRAS-mutant; 78% depends on CDK6):** Combine **direct KRAS/pan-RAS or MEK blockade** with **CDK6/CDK4 inhibition** (or RAF1/CRAF blockade). `KRAS` was the #1 genetic weak spot in the entire genome (93.3% of PDAC lines strongly dependent, *FDR* = 2.4×10⁻¹⁰), and `CDK6` was needed by 77.8% of PDAC lines while showing **very low expression in healthy vital organs** (median 3.8 nTPM). Direct pan-RAS inhibitors (daraxonrasib / RMC-6236) have now entered **Phase 3 human trials** for PDAC (NCT07491445, NCT07252232).
   - **Path 2 (Biomarker subgroup — 31% of PDAC cell lines; 22% of real TCGA-PAAD patients):** Target **MTAP-deleted PDAC** with **MTA-cooperative PRMT5 inhibitors**. PDAC cells missing the *MTAP* gene became dramatically more dependent on `PRMT5` (*p* = 0.0003) and its partner `WDR77` (*p* < 0.0001). Because normal cells still have *MTAP*, next-generation MTA-cooperative PRMT5 drugs (BMS-986504/MRTX1719, TNG462/vopimetostat) are designed to spare healthy organs and are now in **Phase 1/2 PDAC trials** (NCT05245500, NCT06922591, NCT07897734)—including a trial pairing TNG462 with a pan-RAS inhibitor.
   - **Path 3 (Biomarker subgroup — 20% of PDAC cell lines vs. 0.5% of other cancers):** Target **Wnt-addicted / FZD5-dependent PDAC** with **PORCN/Wnt inhibitors** (such as LGK-974 / WNT974) or anti-FZD5 therapies. `FZD5` was **38× more frequently essential** in PDAC than in non-pancreatic cancers and had the **cleanest healthy-organ safety profile** of all top hits (median 2.2 nTPM across 51 normal human tissues). In PRISM, LGK-974 selectively killed the FZD5-dependent PDAC lines (*p* = 0.012) while sparing FZD5-independent lines.
   - **Unexplored drug-discovery target:** **`DOCK5`** was strongly needed by **42.2%** of PDAC cell lines vs. only **3.8%** of other cancers (**11× enrichment**, *FDR* = 0.00083 even after controlling for KRAS mutations), with **very low healthy-organ expression** (median 5.5 nTPM; peak vital organ 16.1 nTPM). No approved drug targets DOCK5 yet, making it a strong early-stage drug-discovery candidate.

![Pancreatic Cancer Selective Vulnerabilities and Independent Drug Validation](figures/fig1_pdac_vulnerability_map.png)

*Figure 1: Left (A) shows all 16,067 non-common-essential human genes tested in DepMap 24Q4 CRISPR across 45 PDAC vs. 1,131 non-pancreatic cancer cell lines; 86 genes were selectively needed by PDAC. Right (B) compares 181 drugs shared between Broad PRISM 24Q2 and Sanger GDSC1, confirming strong cross-lab agreement (Pearson r = 0.49, p = 2.5×10⁻¹²): MEK inhibitors are the only existing drug class selectively effective in PDAC in both screens, while standard chemotherapies are more resistant.*

---

## Summary of Candidate Treatment Paths

| Priority Path | Target / Biomarker | Patient Share | Genetic Evidence (DepMap 24Q4) | Drug Evidence (PRISM & GDSC) | Healthy-Organ Safety (HPA + GTEx, 51 tissues) | Current Clinical Trial Status (ClinicalTrials.gov) |
|---|---|---|---|---|---|---|
| **1. Dual MAPK + Cell-Cycle Blockade** | **KRAS / MEK1-2 + CDK6** (or RAF1) | **~90–93%** KRAS-mut (65% in lower-purity TCGA-PAAD); **78%** CDK6-dep | `KRAS` #1 hit (93.3% dep, *FDR* = 2.4×10⁻¹⁰); `CDK6` 77.8% dep (*FDR* = 0.010 after KRAS control); `RAF1` 37.8% dep (*FDR* = 0.0018) | MEK inhibitors (trametinib, PD-0325901, selumetinib) are #1 across PRISM, GDSC1 & GDSC2; single-agent CDK4/6i fails in GDSC2 → **combination required** | `CDK6` very clean (median **3.8 nTPM**, peak 17 in marrow); `KRAS` low (median **9.5 nTPM**); `RAF1` moderate (peak 85 in heart) | Pan-RAS daraxonrasib in **Phase 3** (NCT07491445, NCT07252232); trametinib+gem failed Phase 2 (NCT01231581) |
| **2. MTAP-Deleted Synthetic Lethality** | **PRMT5 / WDR77** in **MTAP-deleted** PDAC | **31.1%** of PDAC lines; **21.9%** of TCGA-PAAD patients | MTAP-low vs. normal PDAC: `WDR77` Δ = −0.68 (*p* < 0.0001); `PRMT5` Δ = −0.43 (*p* = 0.0003) | Classic PRMT5i too toxic to marrow; **MTA-cooperative PRMT5i** selectively hit MTAP-deleted tumors | `PRMT5` broadly expressed (median **29.0 nTPM**), so **MTA-cooperative selectivity** is essential for safety | **Phase 1/2 recruiting** in PDAC: MRTX1719/BMS-986504 (NCT05245500), TNG462 (NCT06922591), TNG462 + pan-RAS ERAS-0015 (NCT07897734) |
| **3. Wnt-Addicted Subgroup** | **FZD5 / PORCN** in **Wnt-addicted** (incl. RNF43-mut) PDAC | **20.0%** of PDAC lines (vs. 0.5% other cancers); **6.1%** RNF43-mut in TCGA | `FZD5` **38× enriched** in PDAC (*FDR* = 0.0082 after KRAS control); 2/3 RNF43-mut lines extremely dependent (−1.97, −1.55) | **LGK-974** (PORCN inhibitor) kills FZD5-dependent PDAC in PRISM (mean LFC −0.75 vs. −0.17, *p* = 0.012) | **Cleanest target in study**: `FZD5` median **2.2 nTPM** (marrow 4.0, peak 21.2 in liver); monitor bone/gut Wnt toxicity | Phase 1 completed for LGK974 (NCT01351103); needs **biomarker selection** beyond RNF43 alone |
| **4. Future Drug-Discovery Targets** | **DOCK5**, **VPS4A** (VPS4B-low), **EFR3A**, **RAB10** | **42%** (DOCK5) to **84%** (RAB10) of PDAC lines | All 4 survive KRAS-mutant control (*FDR* = 0.0008–0.0026); `VPS4A` correlates with low `VPS4B` (*r* = 0.42, *p* = 0.0049) | No approved small-molecule inhibitors yet | `DOCK5` very clean (median **5.5 nTPM**, peak 16.1); `VPS4A` moderate (12.4); `RAB10` higher (42.3) | Preclinical / early drug discovery only |

![Biomarker-Matched Treatment Subgroups and Healthy-Organ Safety Profile](figures/fig2_biomarker_subgroups_and_safety.png)

*Figure 2: Left (A) shows deeper CRISPR killing of PRMT5 and WDR77 in MTAP-deleted/low PDAC lines (31% of cell lines; 22% of TCGA-PAAD patients). Center (B) shows that FZD5-dependent PDAC lines are selectively killed by the PORCN inhibitor LGK-974 in PRISM 24Q2 (p = 0.012). Right (C) shows healthy-organ RNA expression across 51 normal human tissues from Human Protein Atlas + GTEx; lower values indicate a cleaner theoretical safety window.*

---

## Skeptical Check: False Leads We Caught and Rejected

Good computational biology must reject shiny statistical hits that do not hold up under mechanism checks. Two compounds looked statistically exciting in single drug screens—and **both failed our verification**:

- **Belizatinib (PRISM 24Q2):** Showed strong statistical selectivity for PDAC (*FDR* = 0.0043, even within KRAS-mutant lines *p* = 4.6×10⁻⁵). However, its intended targets (`ALK`, `NTRK1`, `NTRK2`, `NTRK3`) are **essentially unexpressed in PDAC** (median log₂(TPM+1) = 0.00–0.07), and no single gene's expression or CRISPR dependency explained its activity (all |*r*| ≤ 0.25). We therefore flag Belizatinib as likely **off-target polypharmacology or a single-dose screen artifact**, not a validated PDAC target.
- **EphB4_9721 (GDSC1):** Showed 3.6-fold lower IC50 in PDAC (*FDR* = 1.3×10⁻⁵). However, `EPHB4` itself has **zero genetic dependency** in PDAC CRISPR (mean Chronos = +0.036), and the preclinical tool compound was not reproduced in PRISM or GDSC2. We therefore rejected it as an unvalidated off-target hit.

---

## Concrete Lab Validation Plan (Next Step for a Wet Lab)

Computer analysis can narrow 18,000 genes and 7,000 drugs down to a handful of hypotheses, but **only physical experiments can prove safety and efficacy**. If collaborating with a pancreatic cancer laboratory, here is the concrete, staged bench plan we propose:

### Stage 1: 3D Patient-Derived Organoid (PDO) Matrix Testing (Weeks 1–8)
- **Models:** Panel of **8–10 human PDAC patient-derived organoids** spanning KRAS G12D, G12V, G12R, and KRAS-WT, annotated for **MTAP deletion** (IHC/DNA), **CDKN2A/RB1 status**, and **RNF43/FZD5 Wnt dependence**, plus **2–3 normal human pancreatic ductal organoids** as healthy-cell safety controls.
- **Arm A (Broad PDAC — Combination Synergy):** Test **pan-RAS (daraxonrasib/RMC-6236) or MEK1/2 (trametinib) + CDK4/6 inhibitor (palbociclib or abemaciclib)** in a 6×6 Bliss/Loewe synergy matrix over 7–14 days, measuring cell death (caspase-3/7), RB phosphorylation, and MAPK rebound (p-ERK, p-AKT). *Go/no-go criterion:* Bliss synergy score > +15 across ≥60% of KRAS-mutant RB1-intact PDOs with ≥5-fold selectivity over normal pancreatic ductal organoids.
- **Arm B (MTAP-Deleted PDAC — 22–31% of patients):** Test an **MTA-cooperative PRMT5 inhibitor** (e.g., BMS-986504/MRTX1719 or TNG462) alone and combined with **pan-RAS or MEK inhibition** in MTAP-deleted vs. isogenic MTAP-restored PDAC organoids. *Go/no-go criterion:* ≥10-fold lower IC50 in MTAP-deleted vs. MTAP-proficient and normal ductal organoids, with durable suppression of SDMA (symmetric dimethylarginine) and no rapid resistance at 21 days.
- **Arm C (Wnt-Addicted PDAC — up to 20% of patients):** Test **LGK-974 (WNT974)** in FZD5-high/Wnt-dependent PDOs (including *RNF43*-wild-type Wnt-addicted lines, not just *RNF43*-mutant) to build a **gene-expression biomarker signature** that catches the full ~20% responder group.

### Stage 2: Target-Discovery Validation for `DOCK5` (Weeks 4–12)
- Perform inducible CRISPR/shRNA knockdown of **DOCK5** in 4 KRAS-mutant PDAC organoids and 2 normal ductal organoids to confirm whether DOCK5 loss causes irreversible cancer-cell death (or sensitizes cells to KRAS/MEK inhibition) while sparing healthy pancreatic cells.

### Stage 3: In Vivo Efficacy & Toxicity (Months 4–9, Only for Stage 1 Winners)
- Advance the top-performing combination or biomarker-matched regimen into **orthotopic patient-derived xenograft (PDX) or KPC immunocompetent mouse models** (which include the dense fibrous stroma and immune microenvironment missing from cell dishes), monitoring tumor regression, survival, weight, blood counts (bone-marrow toxicity), and gut/liver histology.

---

## Limitations (What This Study Cannot Prove)

1. **Cell lines are not whole tumors:** DepMap, PRISM, and GDSC grow cancer cells flat in plastic dishes without PDAC's dense fibrous scar tissue (desmoplasia), poor blood flow, or immune cells. Many drugs that kill PDAC in a dish fail to penetrate real pancreatic tumors.
2. **RNA expression is a proxy for safety, not a toxicology test:** Human Protein Atlas + GTEx normal-tissue RNA levels flag obvious vital-organ risks, but real drug safety depends on protein levels, blood-brain barrier penetration, drug metabolism, and off-target binding.
3. **Sample sizes for rare subgroups are small:** DepMap 24Q4 contains 45 PDAC lines (only 3 are KRAS-wild-type and 3 are RNF43-mutant), so subgroup statistics should be treated as hypothesis-generating until confirmed in larger organoid panels.
4. **No new cure is claimed:** Our strongest clinically actionable paths (pan-RAS + CDK4/6, MTA-cooperative PRMT5 in MTAP-deleted PDAC, and Wnt/FZD5 inhibition) independently converge on active frontiers in modern oncology rather than claiming an undiscovered miracle drug.

---

## Technical Details, Data Sources, Licenses & Reproduction

### Datasets Used (100% Free Public Data)

| Dataset | Source & Version | Size Used in Study | License / Access |
|---|---|---|---|
| **DepMap 24Q4 Public** | Broad Institute ([Figshare 27993248](https://figshare.com/articles/dataset/DepMap_24Q4_Public/27993248)) | 1,178 CRISPR cell lines (45 PAAD/PDAC vs. 1,131 non-pancreatic), 17,916 genes; somatic mutations & log₂(TPM+1) RNA-seq (1,673 lines) | CC BY 4.0 |
| **PRISM Repurposing Public 24Q2** | Broad Institute ([Figshare 25917643](https://figshare.com/articles/dataset/Repurposing_Public_24Q2/25917643)) | 6,791 compound screens × 919 cell lines (41 PDAC vs. 875 non-pancreatic) | Public research use |
| **Sanger GDSC Release 8.5** | Wellcome Sanger Institute ([cancerrxgene.org](https://www.cancerrxgene.org/)) & Cell Model Passports | GDSC1 (378 drugs, 29 PDAC vs. 939 non-pancreatic) & GDSC2 (286 drugs, 29 PDAC vs. 938 non-pancreatic) | Public research use |
| **Human Protein Atlas (HPA + GTEx Consensus)** | Human Protein Atlas (`rna_tissue_consensus.tsv.zip`) | 1,026,292 gene-tissue records across 51 normal human tissues (nTPM) | CC BY-SA 3.0 |
| **TCGA-PAAD PanCancer Atlas** | cBioPortal API (`paad_tcga_pan_can_atlas_2018`) | 184 human PDAC patients (179 sequenced, 183 CNA) | Public open access |
| **ClinicalTrials.gov API v2** | U.S. National Library of Medicine | Live trial verification (queried Dec 27, 2026) | Public domain |

*Note on data redistribution:* Large raw downloaded matrices (~1.5 GB total) are **not** committed to this repository; only our derived summary tables (`results/`), figures (`figures/`), and Python scripts (`scripts/`) are included.

### Statistical Methods
- **Common-essential filtering:** Excluded 1,798 DepMap common essential genes (`CRISPRInferredCommonEssentials.csv` ∪ `AchillesCommonEssentialControls.csv`) plus any gene with non-pancreatic median Chronos < −0.5 or >50% of non-pancreatic lines < −0.5, leaving **16,067 non-broadly-essential genes**.
- **Multiple testing:** Two-sided Welch's *t*-test and Mann-Whitney *U* test with Benjamini-Hochberg false discovery rate (FDR) correction across all tested genes/compounds; hits required **FDR < 0.05 on both tests** plus effect-size thresholds (`ΔChronos < −0.10`, `ΔLFC < −0.30` non-pan-toxic in PRISM, `Δln(IC50) < −0.50` in GDSC).
- **KRAS-status control:** All 86 PDAC-selective CRISPR hits and top drug hits were re-tested strictly within **KRAS-mutant cell lines** (42 KRAS-mutant PDAC vs. 142 KRAS-mutant non-pancreatic lines in CRISPR; 39 vs. 125 in PRISM) to separate true pancreatic-lineage dependencies from generic KRAS-mutant effects.

### How to Reproduce
1. Download the public files listed above into `data/` (paths in `scripts/*.py`).
2. Run in Python 3.10+ with `pandas`, `numpy`, `scipy`, `statsmodels`, `matplotlib`, `openpyxl`, and `requests`:
   ```bash
   python scripts/01_explore_and_crispr.py
   python scripts/02_drugs_and_safety.py
   python scripts/03_deep_dive_validation.py
   python scripts/04_make_figures.py
   ```
