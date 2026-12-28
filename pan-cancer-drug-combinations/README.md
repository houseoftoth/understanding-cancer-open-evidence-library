# Pan-Cancer Drug Combinations: Targeting Both Tumor Bulk and Treatment-Surviving Cells

*By **Sasha Toth** — December 27, 2026.*

> **Research only — not medical advice.** This is an early computational analysis of public cancer cell-line, tissue-expression, and clinical-trial datasets. Nothing here was tested in patients, and most combinations have not yet been tested together in a lab. It is not a proven cure, claims no medical credentials, includes **no medication doses**, and is **not a substitute for care from a qualified doctor or oncologist**.

---

## Plain-English Summary

A first pass focused only on **ITGAV** and **STX4** found no credible new combination that hits both groups of cancer cells while sparing healthy organs: the best ITGAV-tracking drug (**MK-0429**) paired with EGFR/HER2 blockers strongly reduced less than half of dependent lines, and pairing an integrin αv blocker with an EGFR blocker is already well-studied in clinical trials (such as cilengitide plus cetuximab).

This broader second pass widened the search across **2,589,654 solid-tumor combination measurements** (5,234 drug pairs in **NCI ALMANAC**), **6,790 compounds** across **638 solid-tumor cell lines** (**PRISM 24Q2**), **DepMap 24Q4 CRISPR** dependencies (940 solid-tumor lines across 20 cancer types), **Human Protein Atlas / GTEx** healthy-organ RNA expression, and live novelty audits against **ClinicalTrials.gov** and **Europe PMC** (checked December 27, 2026).

**What we found:** **16 distinct, plausibly novel combinations** (all with **0 registered trials** on ClinicalTrials.gov for the exact pairing), ranked strictly by strength of evidence:

- **Tier 1 (5 combinations — Directly Measured Synergy in NCI ALMANAC):** Real two-drug synergy measured across 42–54 solid-tumor cell lines, verified to remain synergistic in **ABCB1-low** cell lines (ruling out pure P-glycoprotein drug-efflux artifacts), with **0 clinical trials**. Strongest hit: **Valrubicin + Vorinostat** (mean ComboScore **+15.33**, **95.9%** net cell killing overall, **100.0%** net killing in 28 ABCB1-low lines, synergistic in both ITGAV-dependent and STX4-dependent lines).
- **Tier 2 (7 combinations — Anti-Correlated Two-State Pairs in PRISM 24Q2, Untested Together):** Pairs where one drug selectively kills mesenchymal/persister-like cells (linked to ITGAV, CDS2, and GPX4) and the second selectively kills epithelial bulk cells (linked to STX4), expanding pan-cancer coverage by **+9.7 to +20.5 percentage points** over the best single drug. Strongest novel dual-checkpoint hit: **UNC2025 (MERTK inhibitor) + MRS-1220 (A3 adenosine antagonist)** (**66.4%** union kill, **0 trials**, **0 papers**, low healthy-organ target expression). Broadest active two-state pharmaceutical pairs: **Pitavastatin + MRS-1220** (**75.6%** union kill) and **Pitavastatin + Neratinib / Sapitinib** (**72.1%–72.3%** union kill, anti-correlated r = **-0.219** for sapitinib).
- **Tier 3 (4 combinations — Untested 3-Part Biomedical, Immunotherapy & Tumor-Selective Delivery Hypotheses):** Multi-modal regimens combining epigenetic priming, metabolic or two-state drug blockade, tumor-targeted nanoparticle or PROTAC delivery (to overcome healthy-organ toxicity), and immune activation (anti-PD-1, IL-15 superagonist/NK-cell stimulation, or a safety-filtered KRAS G12D/G12V neoantigen vaccine).

**What we deliberately excluded:** High-scoring ALMANAC pairs that are already clinically tested or well-established in humans were removed from the novel list, including **Bortezomib + Erlotinib** (7 trials), **Tretinoin + Paclitaxel** (15 trials), **Clofarabine + Bortezomib** (6 trials), **Vorinostat + Exemestane** (4 trials), **Cilengitide + Cetuximab** (CERTO/ADVANTAGE trials), and classic taxane-plus-hormone/P-gp pairs.

---

## Ranked Master Table (16 Distinct Combinations)

*Evidence labels: **Measured Synergy** = tested together in NCI ALMANAC; **Complementary Single-Agent** = each drug tested alone in PRISM 24Q2, untested together; **Untested Hypothesis** = multi-modal biomedical/immunotherapy concept requiring preclinical and clinical testing.*

| Rank | Tier | Combination | Modality | Key Quantitative Evidence | ClinicalTrials.gov | Europe PMC (Title+Abs) | Primary Bottleneck / Delivery Need |
|---|---|---|---|---|---|---|---|
| 1 | Tier 1 | **Valrubicin + Vorinostat** | Pharma + Epigenetic | ALMANAC mean **+15.33** (n=49), **95.9%** net kill; ABCB1-low **+15.30** (**100%** kill); ITGAV **+16.79**, STX4 **+20.17** | 0 | 1 | Valrubicin is intravesical-only; needs systemic nanoparticle/albumin delivery |
| 2 | Tier 1 | **Plicamycin (Mithramycin) + Valrubicin** | Pharma (Persister-Selective) | ALMANAC mean **+9.79** (n=49), **93.9%** net kill; **+15.26** persister vs **+4.83** epithelial (**+10.43** gap); ABCB1-low **+12.32** | 0 | 0 | Mithramycin hepatotoxicity/bleeding risk; needs tumor-targeted delivery or safer analog (e.g., EC-8042) |
| 3 | Tier 1 | **Plicamycin (Mithramycin) + Vismodegib** | Pharma + Hedgehog | ALMANAC mean **+10.34** (n=54), **64.8%** net kill; ABCB1-low **+10.85**; ITGAV **+10.40**, STX4 **+8.29** | 0 | 0 | Mithramycin systemic toxicity; SMO has low normal-organ RNA (median 5.8 nTPM) |
| 4 | Tier 1 | **Plicamycin (Mithramycin) + Gefitinib** | Pharma + EGFR | ALMANAC mean **+10.45** (n=54), **57.4%** net kill; ABCB1-low **+10.88**; ITGAV **+11.47**, STX4 **+13.67** | 0 | 2 | Preclinical NSCLC papers exist, 0 human trials; needs safer mithramycin delivery |
| 5 | Tier 1 | **Valrubicin + Everolimus** | Pharma + mTOR | ALMANAC mean **+8.52** (n=42), **85.7%** net kill; ABCB1-low **+8.94** (87.5% kill); low MTOR normal RNA (6.0 nTPM) | 0 | 0 | Needs systemic tumor-targeted valrubicin formulation |
| 6 | Tier 2 | **Pitavastatin + Sapitinib (AZD8931) or Neratinib** | Two-State Pharma | PRISM union kill **72.1%–72.3%** (n=419–437), **+9.8–10.3 pp** gain; anti-correlated (**r = -0.219** / **-0.110**); persister **75.9%–77.7%**, epi **66.1%** | 0 | 1 | Untested together; HMGCR high in liver (98.8 nTPM), ERBB2 in heart (53.9 nTPM) |
| 7 | Tier 2 | **UNC2025 (MERTK) + MRS-1220 (A3 Adenosine)** | Two-State + Dual Innate Immuno | PRISM union kill **66.4%** (n=384), **+15.9 pp** gain; persister **67.1%**, epi **64.2%**; r = **-0.044**; clean organ RNA (ADORA3 3.3, MERTK 12.2 nTPM) | 0 | 0 | Untested together; both are preclinical/tool compounds needing clinical optimization |
| 8 | Tier 2 | **Pitavastatin (or Simvastatin) + MRS-1220** | Two-State + Adenosine Immuno | PRISM union kill **75.6%** (Pitavastatin, n=438, **+13.7 pp** gain; 79.6% pers / 72.2% epi) or **66.0%** (Simvastatin, +16.4 pp); r = **-0.078** | 0 | 0 | Untested together; MRS-1220 needs clinical-grade A3 antagonist |
| 9 | Tier 2 | **Pemigatinib (FGFR1–3) + MRS-1220** | Two-State + Adenosine Immuno | PRISM union kill **58.0%** (n=433), **+19.9 pp** gain; persister **54.9%**, epi **59.7%**; r = **-0.022** | 0* | 0 | Untested together; FGFR1 high in heart/vessels (57.2/86.3 nTPM) |
| 10 | Tier 2 | **MK-0429 (Integrin αv) + MRS-1220** | Two-State + Adenosine Immuno | PRISM union kill **50.1%** (n=433), **+17.1 pp** gain; **52.6%** of ITGAV/STX4-dep vs **39.5%** neither (**+13.1 pp** selectivity); r = **-0.020** | 0 | 0 | Untested together; ITGAV high in heart (73.1 nTPM) — needs tumor-targeted delivery |
| 11 | Tier 2 | **MK-0429 (Integrin αv) + Taselisib (PI3Kα) or Spironolactone** | Two-State Pharma | PRISM union kill **46.5%** (+20.5 pp, dep 48.6% vs neither 37.5%) / **43.1%** (+16.5 pp, r = **-0.112**, dep 44.8% vs neither 35.9%) | 0 | 0 | Untested together; modest total coverage (~43–47%); ITGAV heart liability |
| 12 | Tier 2 | **BNC105 (Vascular Tubulin) + Neratinib** | Two-State Vascular + ERBB | PRISM union kill **64.0%** (n=411), **+9.7 pp** gain; persister **67.5%**, epi **59.8%**; r = **-0.038** | 0 | 0 | Untested together; vascular-disrupting agents require cardiac monitoring |
| 13 | Tier 3 | **RGD/Albumin Valrubicin Nanoparticle + Vorinostat + IL-15 Superagonist / Anti-PD-1** | 3-Part Delivery + Epigenetic + Immuno | **Untested hypothesis** built on Rank #1 ALMANAC synergy (**+15.33**, 100% ABCB1-low kill) + immunogenic cell death + MHC-I/NKG2D upregulation | 0 | 0† | Requires nanoparticle formulation and immunocompetent in vivo testing |
| 14 | Tier 3 | **Decitabine or Azacitidine + Pitavastatin + Anti-PD-1** | 3-Part Epigenetic + Metabolic + Immuno | **Untested hypothesis** linking solid-tumor hypomethylating agents (underfunded vs checkpoints) + persister mevalonate blockade (62–77% kill) + PD-1 | 0 | 7‡ | Needs in vivo sequencing study (epigenetic priming before checkpoint blockade) |
| 15 | Tier 3 | **UNC2025 (MERTK) + Neratinib or Afatinib + Anti-PD-1** | 3-Part Two-State + Macrophage/T-Cell Immuno | **Untested hypothesis** pairing MERTK persister kill + M2→M1 macrophage reprogramming + epithelial ERBB blockade + CD8 T-cell checkpoint | 0 | 0 | Cell-line screens lack immune cells; requires syngeneic tumor validation |
| 16 | Tier 3 | **Tumor-Targeted GRK2 PROTAC + DOCK5/KRAS G12D-V Safe Neoantigen Vaccine + Anti-PD-1** | 3-Part PDAC Biomedical + Vaccine + Immuno | **Untested hypothesis** covering Classical PDAC (GRK2, 26.7% PDAC essential, r=-0.091 vs DOCK5) + Basal/KRAS complement while excluding KRAS G12R CNS/cardiac self-mimicry | 0 | 0 | Requires GRK2 degrader synthesis (high bone marrow/brain/heart GRK2 RNA = 186/95/48 nTPM) |

*\*ClinicalTrials.gov returned 1 umbrella trial (NCT04591431, ROME trial) mentioning pemigatinib and adenosine generally, not MRS-1220. †Full-text search finds 13 passing co-mentions across broad reviews, 0 trials. ‡7 Europe PMC title/abstract hits for hypomethylating + pitavastatin (mostly leukemia/metabolic contexts), 0 clinical trials for the 3-part solid-tumor + PD-1 regimen.*

---

## Tier 1: Directly Measured Synergy in NCI ALMANAC (Solid Tumors)

In NCI ALMANAC, **ComboScore > 0** means the two drugs inhibit tumor growth more than expected from their individual effects (modified Bliss independence), and **min_growth < 0** means actual net cell death (fewer cells left than at the start of the assay, not merely slower growth).

A common pitfall when mining NCI ALMANAC is **P-glycoprotein (ABCB1/MDR1) efflux confounding**: one drug simply blocks the pump that exports the second drug, which only works in ABCB1-high cells. To rule this out, we joined all NCI-60 solid tumor cell lines to DepMap RNA expression and verified every Tier 1 pair specifically inside **ABCB1-low cell lines (log2(TPM+1) < 1.0)**.

### 1. Valrubicin + Vorinostat *(Strongest Measured Dual-State Synergy)*
- **Data:** Across 49 solid-tumor lines, mean ComboScore is **+15.33** (**63.3%** of lines >= +10), achieving **95.9%** net cell killing. In 28 **ABCB1-low** lines, synergy is virtually identical (**+15.30**) with **100.0% (28/28)** net cell killing.
- **Dual-State Coverage:** Unlike single-state drugs, it synergizes in both **ITGAV-dependent** lines (mean **+16.79**, 96.3% kill) and **STX4-dependent** lines (mean **+20.17**, 100% kill).
- **Why it is overlooked:** Valrubicin is an off-patent lipophilic anthracycline approved only for intravesical bladder cancer, so commercial sponsors have little incentive to develop a systemic solid-tumor formulation with vorinostat (0 clinical trials).
- **Translational requirement:** Systemic use in solid tumors requires a tumor-selective carrier (such as an albumin-bound or integrin-targeted nanoparticle) to concentrate valrubicin in tumors and limit heart and bone-marrow exposure.

### 2. Plicamycin (Mithramycin) + Valrubicin *(Strongest Persister-Selective Synergy)*
- **Data:** Mean ComboScore **+9.79** across 49 solid lines (**93.9%** net kill), with **+12.32** in 30 ABCB1-low lines (**93.3%** kill, vs +7.20 in ABCB1-high — stronger when P-gp is absent).
- **Persister Selectivity:** Mean ComboScore is **+15.26** in high-persister (mesenchymal) lines versus **+4.83** in epithelial lines (**+10.43** advantage), and **+10.21** (92.0% kill) in ITGAV-dependent lines.
- **Novelty & Caveat:** **0 clinical trials, 0 Title+Abstract papers.** Plicamycin (an Sp1 transcription-factor blocker) has historical systemic liver and bleeding toxicity; clinical translation would likely require tumor-targeted nanoparticle encapsulation or a lower-toxicity mithramycin analog (such as EC-8042).

### 3. Plicamycin + Vismodegib & 4. Plicamycin + Gefitinib
- **Plicamycin + Vismodegib (Sp1 + Hedgehog/SMO):** Mean ComboScore **+10.34** across 54 solid lines (**64.8%** net kill; ABCB1-low **+10.85**; ITGAV **+10.40**, STX4 **+8.29**). **0 trials, 0 Title+Abstract papers.** Notably, SMO has very low healthy-organ RNA (median **5.8 nTPM**, bone marrow **0.3 nTPM**).
- **Plicamycin + Gefitinib (Sp1 + EGFR):** Mean ComboScore **+10.45** across 54 solid lines (**57.4%** net kill; ABCB1-low **+10.88**; ITGAV **+11.47**, STX4 **+13.67**). **0 clinical trials** (2 preclinical lung-cancer papers exist: PMIDs 27268079, 29247669).

### 5. Valrubicin + Everolimus *(Lipophilic Anthracycline + mTORC1)*
- **Data:** Mean ComboScore **+8.52** across 42 solid lines (**85.7%** net kill; ABCB1-low **+8.94**, 87.5% kill; ITGAV **+8.93**). **0 trials, 0 Title+Abstract papers.** MTOR has low median healthy-tissue expression (**6.0 nTPM**).

---

## Tier 2: Anti-Correlated Two-State Pairs in PRISM 24Q2 (Untested Together)

*Important caveat:* PRISM 24Q2 tests each drug **alone** across 638 solid-tumor cell lines. Union kill is the percentage of lines strongly reduced (LFC < -1.0) by **Drug A alone OR Drug B alone**. It measures **complementary population coverage**, not proven two-drug synergy, and must be tested together in the lab.

### 6. Pitavastatin + Sapitinib (AZD8931) or Neratinib
- **Mechanism:** Pitavastatin blocks HMGCR (mevalonate/prenylation pathway) and selectively kills mesenchymal/persister-state lines (r_persister = -0.349, tracking CDS2 +0.198 and GPX4 +0.172). Pan-ERBB blockers selectively kill epithelial/STX4-dependent lines (AZD8931 r_STX4 = +0.368, Neratinib r_STX4 = +0.331; EGFR/ERBB selectivity replicates in GDSC2).
- **Coverage:** **Pitavastatin + Neratinib** reaches **72.3%** union kill across 419 lines (+10.3 pp over pitavastatin alone, r_AB = -0.110; **77.7%** persister, **66.1%** epithelial). **Pitavastatin + Sapitinib** reaches **72.1%** across 437 lines with the strongest anti-correlation (**r_AB = -0.219**). *(Note: Pitavastatin + Mobocertinib reached 84.1% union kill across 617 lines, r_AB = -0.173, but mobocertinib was voluntarily withdrawn from the US market in 2023, so Neratinib and Sapitinib are prioritized as active clinical partners.)*
- **Novelty:** **0 clinical trials** on ClinicalTrials.gov; 1 early paper (PMID 19536362).

### 7. UNC2025 (MERTK) + MRS-1220 (A3 Adenosine Receptor Antagonist) *(Best Novel Dual-Checkpoint Pair)*
- **Mechanism:** **UNC2025** is a potent MERTK/FLT3 inhibitor that strongly tracks the persister/CDS2 state (r_persister = -0.320, r_CDS2 = +0.214) *and* blocks MERTK-mediated efferocytosis, which reprograms immunosuppressive M2 tumor macrophages toward an anti-tumor M1 state. **MRS-1220** is an A3 adenosine receptor (ADORA3) antagonist that tracks the epithelial/STX4/UXS1 state (r_persister = +0.279, r_STX4 = +0.210, r_UXS1 = +0.182) while countering adenosine-driven immune suppression in the tumor microenvironment.
- **Coverage & Safety:** **66.4%** union kill across 384 lines (**+15.9 pp** gain; **67.1%** persister, **64.2%** epithelial; r_AB = -0.044). Both targets have some of the cleanest healthy-tissue expression profiles in this entire study (ADORA3 median **3.3 nTPM**, bone marrow **0.2**; MERTK median **12.2 nTPM**, bone marrow **1.5**, heart **6.6**).
- **Novelty:** **0 clinical trials, 0 Europe PMC papers** (both title/abstract and full-text).

### 8. Pitavastatin (or Simvastatin) + MRS-1220 & 9. Pemigatinib + MRS-1220
- **Pitavastatin + MRS-1220:** **75.6%** union kill across 438 lines (**+13.7 pp** gain; **79.6%** persister, **72.2%** epithelial; r_AB = -0.078). **0 trials, 0 Title+Abstract papers.**
- **Pemigatinib (FDA-approved FGFR1–3 inhibitor) + MRS-1220:** **58.0%** union kill across 433 lines (**+19.9 pp** gain; **54.9%** persister, **59.7%** epithelial; r_AB = -0.022). **0 trials testing this pair, 0 Europe PMC papers.**

### 10. MK-0429 + MRS-1220 & 11. MK-0429 + Taselisib / Spironolactone *(Direct ITGAV-Tracking Pairs)*
- **MK-0429** is the #1 drug out of 6,790 PRISM entries for tracking **ITGAV** dependency (r = +0.34). Pairing it with **MRS-1220** reaches **50.1%** union kill (**52.6%** of ITGAV/STX4-dependent lines vs **39.5%** of neither-dependent lines — a **+13.1 pp** selectivity enrichment). Pairing it with **Taselisib** (PI3Kα) reaches **46.5%** (+20.5 pp gain) and with off-patent **Spironolactone** reaches **43.1%** (+16.5 pp gain, r_AB = -0.112). All have **0 trials and 0 Title+Abstract papers**, though total coverage remains lower than pitavastatin- or UNC2025-based pairs and ITGAV carries high heart-muscle RNA (**73.1 nTPM**).

### 12. BNC105 + Neratinib
- **BNC105** (a vascular-disrupting tubulin inhibitor tracking r_persister = -0.235, CDS2 +0.208) paired with **Neratinib** reaches **64.0%** union kill across 411 lines (**67.5%** persister, **59.8%** epithelial, r_AB = -0.038), with **0 clinical trials and 0 Title+Abstract papers**.

---

## Tier 3: Untested 3-Part Biomedical, Immunotherapy & Delivery Hypotheses

Cell-line screens contain **no immune cells and no blood-vessel barriers**, so single-mechanism small molecules rarely eradicate every residual cell in vivo. Each 3-part hypothesis below combines a quantitative cell-line finding with a specific delivery or immune mechanism aimed at preventing recurrence. **All four are untested hypotheses with 0 clinical trials.**

### 13. Tumor-Targeted (RGD/Albumin) Valrubicin Nanoparticle + Vorinostat + IL-15 Superagonist / Anti-PD-1
- **Rationale:** Starts from our #1 directly measured ALMANAC synergy (**Valrubicin + Vorinostat**, +15.33 ComboScore, 100% net kill in ABCB1-low lines across both ITGAV and STX4 states). Encapsulating valrubicin in an albumin-bound or integrin-αv-homing (RGD) nanoparticle solves its intravesical-only limitation while shielding healthy organs. Anthracyclines trigger immunogenic cell death (calreticulin/HMGB1 release), HDAC inhibition upregulates tumor MHC-I and NKG2D stress ligands, and adding an **IL-15 superagonist (NK/CD8 T-cell expansion) + PD-1 blockade** is designed to clear surviving minimal residual disease.

### 14. Decitabine or Azacitidine + Pitavastatin + Anti-PD-1
- **Rationale:** Off-patent DNA hypomethylating agents (decitabine/azacitidine) reactivate silenced tumor-suppressor genes and endogenous retroviral transcripts (viral mimicry), priming cold solid tumors for immunotherapy, yet remain heavily understudied in solid tumors compared with blood cancers. Pairing epigenetic priming with **Pitavastatin** (which hits 62%–77% of mesenchymal/persister lines and enhances dendritic-cell cross-presentation via mevalonate blockade) plus **anti-PD-1** targets both transcriptional silencing and persister escape.

### 15. UNC2025 (MERTK) + Neratinib or Afatinib + Anti-PD-1
- **Rationale:** Combines **two-state tumor killing** (UNC2025 on mesenchymal/persister cells + pan-ERBB blockade on epithelial/STX4 bulk cells) with **dual innate-and-adaptive immune activation** (MERTK blockade shifts tumor macrophages from M2 to M1, enabling CD8+ T cells unleashed by anti-PD-1 to penetrate and clear the tumor).

### 16. Pancreatic Cancer (PDAC) Cure-Oriented Architecture: Tumor-Targeted GRK2 PROTAC + DOCK5/KRAS G12D-V Safe Neoantigen Vaccine + Anti-PD-1
- **Rationale:** Integrates three prior computational findings in PDAC:
  1. **GRK2** is essential in 26.7% of PDAC lines (Classical epithelial subtype) and completely independent of **DOCK5** (r = -0.091), but has high healthy-tissue RNA in bone marrow (**186.2 nTPM**), brain (**94.6 nTPM**), and heart (**47.9 nTPM**) — requiring a **tumor-selective PROTAC or LNP-targeted degrader** rather than systemic small-molecule inhibition.
  2. **DOCK5** and **KRAS G12D/G12V** cover the complementary Basal-like/driver compartments.
  3. **Vaccine Safety Filter:** Any KRAS neoantigen vaccine in this regimen must **explicitly exclude KRAS G12R**, which carries exact 0-mismatch self-protein matches in healthy human brain and heart tissue (whereas KRAS G12D and G12V showed zero exact self-matches).

---

## Healthy-Organ Safety Check & Delivery Imperatives (HPA / GTEx)

RNA expression in healthy organs does not equal proven clinical toxicity, but it flags where **tumor-selective delivery** (nanoparticles, ADCs, or tumor-activated PROTACs) is essential:

- **Lowest healthy-organ RNA (widest predicted safety window):** PTDSS1 (median 2.7 nTPM), ADORA3 (3.3 nTPM; bone marrow 0.2), DNMT1 (5.2 nTPM), DOCK5 (5.5 nTPM), SMO (5.8 nTPM; bone marrow 0.3), MTOR (6.0 nTPM), PIK3CA (7.4 nTPM), MERTK (12.2 nTPM; heart 6.6, bone marrow 1.5).
- **Moderate-to-high vital-organ RNA (requires careful therapeutic index or tumor-targeted delivery):** ITGAV (heart 73.1 nTPM, blood vessel 47.4), FGFR1 (heart 57.2, vessel 86.3), ERBB2 (heart 53.9, kidney 83.9), STX4 (median 31.9), HDAC1/2 (bone marrow 56.0/59.8), GRK2 (bone marrow 186.2, brain 94.6, heart 47.9), PSMB5 (heart 150.6).

---

## Limitations & Next Wet-Lab Steps

1. **Cell lines are not patients:** NCI ALMANAC and PRISM 24Q2 measure 2D cancer cell growth without immune systems, stroma, liver metabolism, or human pharmacokinetics.
2. **Tier 2 pairs have not been tested together:** Complementary single-agent killing does not guarantee combined synergy or acceptable in vivo tolerability; drug-drug antagonism or overlapping toxicity is possible until measured.
3. **Recommended first bench tests (lowest cost, highest signal):**
   - **Test 1 (Tier 1 validation):** Validate **Valrubicin + Vorinostat** and **Plicamycin (or EC-8042) + Vismodegib** in 3D tumor spheroids/organoids across both mesenchymal (ITGAV-high) and epithelial (STX4-high) solid-tumor lines, paired with normal cardiomyocyte/hepatocyte toxicity controls.
   - **Test 2 (Tier 2 synergy matrix):** Run 6×6 Bliss/Loewe checkerboards for **UNC2025 + MRS-1220** and **Pitavastatin + Neratinib / Sapitinib** across mesenchymal and epithelial solid-tumor lines to test whether complementary killing becomes true synergy.
   - **Test 3 (Tier 3 immune validation):** Test **UNC2025 + Neratinib + anti-PD-1** and **Decitabine + Pitavastatin + anti-PD-1** in immunocompetent syngeneic mouse solid-tumor models (tracking complete responses and post-treatment recurrence).

---

## Reproducibility

All derived result tables and Python analysis scripts are included in `results/` and `scripts/`. Raw input datasets are public and free: NCI ALMANAC (`ComboDrugGrowth_Nov2017.csv`), Broad DepMap 24Q4 (`CRISPRGeneEffect.csv`, `OmicsExpressionProteinCodingGenesTPMLogp1.csv`, `Model.csv`), Broad PRISM 24Q2, Human Protein Atlas / GTEx consensus RNA, ClinicalTrials.gov v2 API, and Europe PMC REST API.
