# Cure, Prevention, Nutrition, and Alternative Treatments: Evidence Brief and Computational Audit

*Prepared by **Sasha Toth** — December 2026*  
*Type: **Fact-checked evidence brief and computational audit** of published trials, trial registries, and public lab datasets.*  
*Tools & Data Cost: **$0** (all datasets and APIs used are public and free).*

> **Not a substitute for medical care:** This brief is independent educational and computational research based on public clinical trial registries, peer-reviewed studies, and public lab datasets. It claims no medical credentials, includes **no medication or supplement dosing**, does not claim a cure, and is **not medical advice**. Always work with a qualified oncology clinician before starting, stopping, or combining any therapy, diet, or supplement.

---

## What this brief is (and is not)

This brief looks at four areas: **cure, prevention, nutrition, and alternative treatments**. It does two kinds of work:

1. **Evidence brief.** It summarizes published human trials and checks trial counts against the public ClinicalTrials.gov registry. These trial results belong to the researchers who ran them. They are reported here, not discovered here.
2. **Computational audit.** It runs original analyses on public lab datasets to see which nutritional and metabolic weaknesses appear in cancer cell lines, and how natural or alternative compounds behaved in a large drug screen.

**No new cure is claimed.** Nothing here has been tested in a lab or in patients by this project, and nothing here has been peer reviewed. Lab cell-line results are early signals, not proof of benefit in people.

Basic prevention and diet advice that is easy to find elsewhere is left out on purpose.

---

## Contents

1. [Cure: Where Complete Remissions Are Being Reported](#1-cure-where-complete-remissions-are-being-reported)
2. [Prevention: Beyond Basic Lifestyle Advice](#2-prevention-beyond-basic-lifestyle-advice)
3. [Nutrition: Targeted Metabolic Vulnerabilities and Counterintuitive Human Findings](#3-nutrition-targeted-metabolic-vulnerabilities--counterintuitive-human-findings)
4. [Alternative and Repurposed Treatments: Honest Evidence Audit](#4-alternative--repurposed-treatments-honest-evidence-audit)
5. [Files and How to Rerun the Analysis](#files-and-how-to-rerun-the-analysis)

---

## Scope & Method

The computational analyses were run directly on:
- **Broad DepMap CRISPR + RNA-seq** (**1,103 cancer cell lines** across 22 cancer lineages) to map tumor-specific nutritional/metabolic dependencies.
- **Broad PRISM 24Q2 drug-viability screen** (**887–892 cancer cell lines**) to test natural/alternative compounds at a standard screening concentration.
- **Live ClinicalTrials.gov v2 API** and **Europe PMC primary abstracts** (checked December 27, 2026) to verify exact human trial counts and 2023–2025 clinical results.

Every finding below is labeled by evidence strength: **Human RCT** (randomized controlled trial), **Human Phase 1/2**, **Original Lab Data**, or **Preclinical / Hypothesis**.

---

## 1. Cure: Where Complete Remissions Are Being Reported

Most solid tumors still cannot be cured once widely metastatic, but a few published trials have reported documented human complete remissions without conventional surgery or chemotherapy.

### 1.1 Organ-Sparing Complete Remission Without Surgery or Chemo in dMMR Solid Tumors (**Human Phase 2**)
- **The finding:** In an expanded Phase 2 study (*NEJM* 2025, PMID 40293177, NCT04165772), patients with Stage I–III **mismatch repair-deficient (dMMR)** solid tumors received six months of single-agent PD-1 immunotherapy (dostarlimab) instead of immediate surgery.
- **Verified numbers:**
  - **Rectal cancer cohort:** **49 of 49 patients (100%)** who completed treatment had a **clinical complete response** (no detectable tumor) and avoided surgery, radiation, and chemotherapy.
  - **Non-rectal dMMR solid tumors** (gastric, colon, urothelial, hepatobiliary, and others): **35 of 54 patients (64.8%)** achieved a clinical complete response, and **33 avoided surgery**.
  - Across all **117 patients**, **2-year recurrence-free survival was 92%** (95% CI, 86%–99%; median follow-up 20 months). **95%** had either no side effects (35%) or mild reversible grade 1–2 events (60%).
- **Reality check:** This applies specifically to dMMR/MSI-H tumors (~5%–15% of colorectal, endometrial, and gastric cancers; rarer elsewhere). It proves that immune-mediated tumor eradication without surgery is real when the tumor is immunologically visible.

### 1.2 First Complete Remission of a Universally Fatal Brain Cancer Using Intracranial CAR-T (**Human Phase 1**)
- **The finding:** H3K27M-mutant diffuse midline glioma (DIPG/sDMG) has historically had near-0% long-term survival. In a Stanford Phase 1 trial (*Nature* 2025, PMID 39537919, NCT04196413), patients received intravenous **GD2-targeted CAR-T cells** followed by repeated **intracerebroventricular (directly into brain fluid)** infusions.
- **Verified numbers:** Among treated patients, **4 had major tumor shrinkage (52%, 54%, 91%, and 100%)**, **9 showed measurable neurological improvement**, and **1 patient achieved a complete radiographic remission lasting more than 30 months** since enrollment.
- **Reality check:** Still early Phase 1 with serious neuro-inflammation risks requiring ICU-level monitoring — not a standard cure yet — but it breaks the long-standing barrier that CAR-T cannot eradicate solid brain tumors.

### 1.3 Why "One Universal Cure" Fails — What the Data Actually Points To (**Original Lab Data + Clinical Synthesis**)
- Across both our DepMap metabolic screen (1,103 cell lines) and modern clinical trials, **functional cure is biomarker-gated**: dMMR tumors clear with PD-1 blockade; APL leukemia clears (>90%) with non-chemo differentiation therapy; specific brain and blood cancers respond to engineered T cells. The closest path to broader cures is matching a tumor's exact immune or metabolic bottleneck early (including minimal residual disease eradication via ctDNA before relapse is visible on scans), rather than expecting one compound to cure all cancers.

---

## 2. Prevention: Beyond Basic Lifestyle Advice

Conventional prevention focuses on avoiding new DNA mutations. Recent mechanistic and randomized human data overturn that picture: **many healthy adults already carry cancer-driver mutations in normal tissue**, and what turns them into tumors is **chronic inflammation, failed Phase II chemical detoxification, or specific genetic-pathway signaling**.

### 2.1 Air Pollution Wakes Up Dormant Mutant Cells via IL-1β — Not Just New Mutations (**Human Cohorts + Preclinical Mechanism**)
- **The finding:** Ultra-deep sequencing of **histologically normal lung tissue from 295 healthy people** (*Nature* 2023, PMID 37020004) revealed pre-existing oncogenic **EGFR mutations in 18%** and **KRAS mutations in 53%** of normal lung samples.
- **How it works:** Fine particulate air pollution (**PM2.5**, linked across **32,957 EGFR-driven lung cancer cases**) does not primarily act by causing new DNA mutations. Instead, it triggers lung macrophages to release **interleukin-1β (IL-1β)**, waking up those dormant mutant cells into tumors.
- **Human proof-of-concept (Human RCT exploratory):** In the **CANTOS** randomized trial of 10,061 atherosclerosis patients (*The Lancet* 2017, PMID 28855077), blocking IL-1β with canakinumab sharply reduced incident lung cancer and lung cancer mortality — supporting **anti-inflammatory cancer interception** as a real preventive strategy (though canakinumab also carries fatal infection risk and is not approved for prevention).

### 2.2 Precision Secondary Prevention: Low-Dose Aspirin Cuts Recurrence in Half — Specifically in PI3K-Altered Colorectal Cancer (**Human RCT**)
- **The finding:** Rather than giving aspirin indiscriminately to everyone (where bleeding risks can outweigh benefits), the **ALASCCA** double-blind, placebo-controlled Phase 3 trial (*NEJM* 2025, PMID 40961426, NCT02647099) screened **2,980 colorectal cancer patients** and found **PI3K pathway mutations in 37.0% (1,103 patients)**.
- **Verified numbers:** Among patients randomized to low-dose aspirin vs. placebo for 3 years:
  - **PIK3CA exon 9/20 hotspot mutations (n=314):** 3-year recurrence dropped from **14.1% to 7.7%** (**HR 0.49**, p = 0.04 — a **51% relative reduction**).
  - **Other PI3K-pathway alterations (n=312):** 3-year recurrence dropped from **16.8% to 7.7%** (**HR 0.42** — a **58% relative reduction**).
  - **Trade-off:** Severe adverse events were **16.8% with aspirin vs. 11.6% with placebo** (bleeding/GI risks remain real).

### 2.3 Targeted Chemical Carcinogen Detoxification via Phase II Enzymes (**Human RCT**)
- **Background:** Many environmental carcinogens (such as benzene, acrolein, and tobacco/combustion byproducts) become DNA-damaging only after Phase I (CYP) activation and must be neutralized by Phase II **glutathione S-transferases (GSTs)**.
- **Verified human trial:** In a 12-week double-blind randomized trial of **291 adults** living in a high-pollution region of Qidong, China (*Cancer Prevention Research* 2014, PMID 24913818), a daily **sulforaphane-rich broccoli sprout beverage** significantly increased urinary detoxification and excretion of **benzene by +61%** and **acrolein by +23%** (p ≤ 0.01) compared to placebo, with sustained effect over 12 weeks. Participants with the active **GSTT1** gene cleared benzene even faster than GSTT1-null individuals — demonstrating real gene-environment prevention.

---

## 3. Nutrition: Targeted Metabolic Vulnerabilities & Counterintuitive Human Findings

General advice ("eat healthy") misses the actual biology: **tumors have specific, measurable metabolic weaknesses that vary dramatically by cancer type**, and some popular nutrition habits (like probiotic pills or high-dose antioxidant supplements) can **actively backfire**.

### 3.1 Original Analysis of 1,103 Cancer Cell Lines: Amino-Acid & Ferroptosis Vulnerabilities Are Cancer-Type Specific (**Original Lab Data + Human RCT Link**)
Using Broad DepMap CRISPR and RNA-seq data across **1,103 cancer cell lines** (script: `scripts/02_depmap_nutritional_metabolic_vulnerabilities.py`), four sharp metabolic vulnerabilities stand out:

| Metabolic Axis | Biomarker / Gene | Pan-Cancer Prevalence / Dependency | Most Vulnerable Lineages | Least Vulnerable Lineages | Clinical Relevance |
| :--- | :--- | :--- | :--- | :--- | :--- |
| **Arginine auxotrophy** (urea cycle silenced) | Low *ASS1* expression | **16.7%** (184/1,103) cannot make arginine | **Eye (66.7%), Skin/Melanoma (61.6%), Lymphoid (41.8%), Myeloid (33.3%), Soft Tissue (24.4%), Kidney (22.6%)** | Pancreas (0.0%), Cervix (0.0%), Head & Neck (1.6%), Bowel (1.7%) | **Proven in Human Phase 2/3 RCT:** ATOMIC-Meso (*JAMA Oncology* 2024, PMID 38358753, n=249) showed enzymatic arginine depletion (**pegargiminase**) + chemo extended median overall survival in non-epithelioid mesothelioma (**9.3 vs 7.7 months, HR 0.71, p = 0.02**). |
| **Methionine / 1-carbon axis** | Low *MTAP* (9p21 loss) → *PRMT5 / WDR77 / MAT2A* | **18.4%** (203/1,103) are *MTAP*-deficient | **Pleura/Mesothelioma (57.1%), Myeloid (35.9%), Bladder (35.3%), CNS/Brain (34.1%), Pancreas (31.1%)** | Cervix (0.0%), Uterus (2.9%), Bowel (3.4%) | *MTAP*-deficient lines are far more dependent on **WDR77** (-1.625 vs -1.276, p = 2.83 × 10⁻²⁸) and **PRMT5** (-1.158 vs -0.977, p = 4.16 × 10⁻¹⁶). Explains why methionine-pathway drugs (and controlled methionine restriction research) target specific tumors, not all cancers. |
| **Ferroptosis defense** (iron-driven lipid death) | *GPX4* CRISPR dependency | **70.6%** (779/1,103) strongly dependent | **Lymphoid (96.7%), Bone (94.3%), Soft Tissue (93.3%), Myeloid (92.3%), Kidney (90.3%), CNS/Brain (87.8%)** | Bowel (32.2%), Esophagus/Stomach (38.7%), Skin (45.2%) | Explains the **Antioxidant Paradox**: lipophilic antioxidants (e.g., high-dose vitamin E) block lipid peroxidation and can **protect** GPX4-dependent tumor cells from ferroptosis. |
| **Fatty-acid desaturation** | *SCD* CRISPR dependency | **77.1%** (850/1,103) dependent | **Pancreas (93.3%), Bowel (89.8%), Biliary (88.6%), Bladder (88.2%)** | Eye (53.3%), Peripheral Nervous System (54.1%) | Tumors rely on *SCD* to turn saturated fats into monounsaturated fats to avoid lipotoxicity. |

### 3.2 High Dietary Fiber Boosts Immunotherapy — Commercial Probiotic Supplements Worsened It (**Human Observational + Preclinical**)
- In **128 melanoma patients** receiving immune checkpoint inhibitors (*Science* 2021, PMID 34941392), higher **whole-food dietary fiber** intake was linked to significantly longer progression-free survival.
- **The counterintuitive catch:** The strongest benefit occurred in patients eating high dietary fiber **without taking over-the-counter probiotic supplements**. Parallel mouse experiments confirmed that low-fiber diets or commercial probiotics *impaired* anti-PD-1 response and lowered tumor-killing IFN-γ+ T cells.

### 3.3 Cyclic Fasting-Mimicking Diet (FMD) Reshapes Human Antitumor Immunity (**Human Phase 1/2**)
- In a clinical trial of **101 cancer patients** across multiple tumor types (*Cancer Discovery* 2022, PMID 34789537), cyclic 5-day **fasting-mimicking diets** paired with standard therapy were safe and feasible, consistently lowered blood glucose and growth factors, reduced immunosuppressive blood cells, and **activated intratumoral Th1/cytotoxic T-cell and IFN-γ immune signatures**.
- **Strict safety boundary:** Fasting or FMD is **contraindicated** in patients who are underweight, malnourished, or experiencing cancer cachexia/muscle wasting. Phase 3 survival trials are still ongoing.

### 3.4 The Antioxidant Paradox (**Human RCTs**)
- Large randomized prevention trials (ATBC, CARET, SELECT) showed that **isolated high-dose beta-carotene and vitamin E supplements increased** lung cancer (in smokers) and prostate cancer risk rather than preventing them. Combined with our DepMap finding that **70.6% of cancer cell lines rely on GPX4 to survive oxidative lipid damage**, high-dose antioxidant pills during active chemo or radiation risk shielding cancer cells rather than helping the patient.

---

## 4. Alternative & Repurposed Treatments: Honest Evidence Audit

To separate real leads from internet hype without dismissing unexplored options, we ran two original audits:
1. **Broad PRISM 24Q2 viability screen (887–892 cancer cell lines at 2.5 µM):** Tested natural/alternative compounds present in the screen (`scripts/01_prism_alternative_natural_audit.py`).
2. **Live ClinicalTrials.gov v2 audit** across 12 widely discussed alternative/natural/repurposed cancer interventions (`results/ctgov_alternative_audit.csv`).

### 4.1 What the Lab Screen Reveals About Bioavailability (**Original Lab Data**)
- At a standard 2.5 µM screening concentration (already higher than blood levels achieved by most oral supplements):
  - **Epigallocatechin (green tea catechin):** killed >50% of cells in only **2.3%** of 887 lines (median log2FC -0.094).
  - **Fisetin:** **3.5%** of 892 lines (median -0.037).
  - **Sodium ascorbate (vitamin C at micromolar oral-equivalent level):** **1.6%** of 892 lines (median -0.021).
  - **Plumbagin:** **7.3%** of 887 lines (median -0.295).
  - **Omtriptolide** (water-soluble prodrug of **triptolide** from *Tripterygium wilfordii* / Thunder God Vine): killed >50% of cells in **96.4%** of 892 lines (median **-6.229**), showing real potent cytotoxicity — **but** raw Thunder God Vine is severely toxic to liver, kidneys, and bone marrow, which is why only purified prodrugs (like minnelide) are tested in monitored Phase 1/2 trials.
- **Core takeaway:** Route and concentration matter completely. Oral vitamin C reaches micromolar levels (inactive in PRISM above), whereas **intravenous pharmacological ascorbate** reaches millimolar levels that generate tumor-selective hydrogen peroxide — completely changing the human trial result below.

### 4.2 Evidence Matrix: 12 Alternative, Natural, and Repurposed Interventions (**Live CT.gov v2 + Primary Papers**)

| Intervention | Verified Cancer Trials (CT.gov v2) | Completed Phase 3 | Strongest Verified Human Evidence | Key Risks & Interactions | Honest Verdict |
| :--- | :---: | :---: | :--- | :--- | :--- |
| **Regional Hyperthermia** (+ chemo/radiation) | 26 | 1 | **Human RCT (*JAMA Oncology* 2018, PMID 29450452, n=329):** Adding regional hyperthermia to neoadjuvant chemo in high-risk soft tissue sarcoma improved **10-year survival from 42.7% to 52.6%** (HR 0.73, p = 0.04). | Local burns, tissue pain; requires specialized oncology hyperthermia units (not saunas/heat pads). | **Proven adjunct** in specific sarcomas & select solid tumors; underused outside Europe. |
| **High-Dose IV Vitamin C** (pharmacological ascorbate) | 57 | 1 | **Human Phase 2 RCT (*Redox Biology* 2024, PMID 39369582, NCT02905578):** Adding IV ascorbate to gemcitabine + nab-paclitaxel in Stage IV pancreatic cancer **doubled median overall survival (16.0 vs 8.3 months, HR 0.46, p = 0.030)** and extended PFS (6.2 vs 3.9 months) without added toxicity. | **Severe hemolysis risk in G6PD deficiency**; kidney stone/oxalate risk in renal impairment; oral vitamin C does NOT replicate IV millimolar levels. | **Strongest emerging adjunct lead**; needs Phase 3 confirmation. |
| **Mistletoe (*Viscum album*)** | 22 | 2 | **Human Phase 1 (Johns Hopkins, *Cancer Res Commun* 2023, PMID 36860652, n=21):** IV Helixor M showed manageable toxicity, **23.8% disease control rate** (5 stable disease, 3 minor tumor reductions, 0 objective responses), and improved quality-of-life scores (79.7 → 93). | Injection-site reactions, fever/chills, rare anaphylaxis; immune-modulating effects warrant caution alongside checkpoint inhibitors. | **Credible QoL adjunct**; direct human survival benefit remains unproven. |
| **Turkey Tail (*Trametes versicolor* / PSK)** | 8 (US CT.gov) | 0 (US) | Multiple older Japanese randomized trials of purified **PSK** + chemo in gastric/colorectal cancer reported modest survival gains; Western Phase 1 studies confirm immune-cell safety. | Mild GI upset; commercial mushroom extracts vary wildly in active beta-glucan content. | **Plausible low-risk immune adjunct**, but modern Western Phase 3 confirmation is lacking. |
| **Mebendazole** | 11 | 0 | Human-approved antiparasitic with Phase 1/2 safety data in glioblastoma and GI cancers; preclinical microtubule/angiogenesis activity. | Liver enzyme elevations, bone marrow suppression at high/chronic use. | **Legitimate under-tested repurposing lead**, no Phase 3 proof yet. |
| **Ivermectin** | 3 actual anticancer (7 raw hits) | 0 | Preclinical immunogenic cell death / synergy with checkpoint inhibitors; Phase 1/2 trial recruiting in metastatic triple-negative breast cancer (NCT05318469). **Zero completed Phase 2/3 human cancer trials.** | Neurotoxicity, liver injury, and P-gp/CYP3A4 drug interactions at off-label high exposure. | **Unproven in humans**; active early trial underway. |
| **Fenbendazole** | **0** (1 raw hit is Hep B/lamivudine) | 0 | **Zero registered human cancer clinical trials.** Veterinary dewormer with lab microtubule activity and anecdotal case reports only. | **Documented cases of severe drug-induced liver injury (hepatotoxicity)** in cancer patients self-administering veterinary products (ACG Case Reports / LiverTox). | **Unproven & carries real liver-injury risk**; if benzimidazoles are studied, human-grade mebendazole has actual clinical safety data. |
| **Curcumin** | 94 | 3 | Anti-inflammatory/symptom-relief signals and precancerous lesion studies; poor oral absorption prevents high tumor tissue levels. | **CYP450 / P-gp interactions**; blood-thinning risk; may interfere with certain chemotherapies in lab studies. | **Overhyped as a systemic cure** due to bioavailability limits. |
| **Artesunate / Artemisinin** | 24 | 1 | Small early-phase trials in colorectal cancer and cervical dysplasia showing anti-proliferative biomarker signals; ferroptosis-related lab mechanism. | Liver enzyme elevation, rare hemolysis, neurotoxicity with prolonged unsupervised use. | **Interesting early-phase lead**; unproven for human survival. |
| **Berberine** | 11 | 1 | Randomized trial showed reduced colorectal adenoma recurrence; metabolic AMPK activation. | Strong **CYP3A4 / CYP2D6 / P-gp inhibitor** — can dangerously raise blood levels of targeted cancer drugs and immunosuppressants. | **Modest prevention/metabolic signal**; high drug-interaction caution. |
| **Melatonin** | 55 | 8 | Proven for sleep and circadian support; small older trials suggested chemo-adjunct benefits not yet confirmed in large modern Western Phase 3 oncology trials. | Daytime sedation; potential blood-thinner/immune interactions. | **Safe supportive care**; unproven as an anticancer agent. |
| **Cannabinoids (CBD/THC)** | 68 | 10 | Proven for chemo-induced nausea, pain, and appetite support; **no human Phase 3 proof of tumor shrinkage**. | **CYP3A4 / CYP2C19 inhibition** (CBD can alter levels of targeted therapies); some retrospective data suggest cannabis use may **blunt immunotherapy response**. | **Useful symptom management**; unproven anticancer cure, caution with immunotherapy. |

### 4.3 Herb–Drug Interactions to Raise With a Care Team
- **St. John's Wort:** Potent **CYP3A4 and P-gp inducer** — can slash blood levels of irinotecan, imatinib, docetaxel, and many oral targeted therapies, causing treatment failure.
- **High-Dose Antioxidants (Vitamin E, C, NAC pills) During Chemo/Radiation:** Can neutralize reactive oxygen species that radiation and alkylating agents rely on to kill tumors.
- **CBD, Berberine, and Grapefruit:** Inhibit **CYP3A4**, risking toxic buildup of oral kinase inhibitors and chemotherapy drugs.

---

## Files and How to Rerun the Analysis

### Files in this folder
- [`README.md`](README.md) — this brief
- [`scripts/01_prism_alternative_natural_audit.py`](scripts/01_prism_alternative_natural_audit.py) — screens natural, alternative, and repurposed compounds in Broad PRISM 24Q2
- [`scripts/02_depmap_nutritional_metabolic_vulnerabilities.py`](scripts/02_depmap_nutritional_metabolic_vulnerabilities.py) — maps nutritional and metabolic dependencies in Broad DepMap across 1,103 cancer cell lines
- [`results/prism_alternative_natural_screen.csv`](results/prism_alternative_natural_screen.csv) — PRISM screen results for the compounds found in the screen
- [`results/depmap_metabolic_nutrition_vulnerabilities.csv`](results/depmap_metabolic_nutrition_vulnerabilities.csv) — gene-level metabolic dependency summary across 1,103 cell lines
- [`results/depmap_lineage_auxotrophy.csv`](results/depmap_lineage_auxotrophy.csv) — lineage-by-lineage metabolic and nutrient-dependency table
- [`results/ctgov_alternative_audit.csv`](results/ctgov_alternative_audit.csv) — ClinicalTrials.gov counts for 12 alternative, natural, and repurposed interventions
- [`results/epmc_verified_studies.json`](results/epmc_verified_studies.json) — Europe PMC records (title, PMID, year, abstract) for the published studies cited above

### Rerunning the scripts
The large raw data files are not stored in this repository. All of them are free and public:

| File | Source |
| :--- | :--- |
| `Model.csv`, `CRISPRGeneEffect.csv`, `OmicsExpressionProteinCodingGenesTPMLogp1.csv` | DepMap Public release, Broad Institute: https://depmap.org/portal/download/all/ |
| `PRISM_24Q2_Extended_Primary_Data_Matrix.csv`, `PRISM_24Q2_Treatment_Meta_Data.csv` | PRISM Repurposing 24Q2, Broad Institute (listed on the same DepMap download page) |

1. Put the files above in a `data/` folder inside this folder, or set `CANCER_DATA_DIR` to the folder that holds them.
2. From this folder, run:

```bash
python3 scripts/01_prism_alternative_natural_audit.py
python3 scripts/02_depmap_nutritional_metabolic_vulnerabilities.py
```

Script 01 writes `results/prism_alternative_natural_screen.csv`. Script 02 writes `results/depmap_lineage_auxotrophy.csv` and prints the biomarker-stratified summary used in section 3.1. Both need Python 3 with pandas and numpy.

The ClinicalTrials.gov counts and Europe PMC records were collected from those public services on December 27, 2026. Trial counts can change as new records are added.
