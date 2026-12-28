# Original Pan-Cancer Analysis: Co-Mutation Survival Epistasis Audit & Pediatric/AYA Actionable Target Gap

*An original, predefined, reproducible computational oncology study across 4 public cBioPortal cohorts (66,324 sequenced tumor samples; 53,300 adult survival patients and 2,702 pediatric patients).*  
Maintained by **Sasha Toth**.

> **Educational & research analysis only — not medical advice.** This study analyzes retrospective, de-identified public tumor sequencing datasets. It is not clinical guidance, does not establish new standard-of-care treatments, includes **no medication doses**, and is not a substitute for care from a qualified oncology team. The author claims no medical credentials.

---

## Plain-English Summary: What We Tested and What We Found

Many cancer studies and AI pipelines scan large tumor sequencing datasets for **co-mutations**—pairs of mutated genes occurring in the same tumor—hoping to uncover **synthetic lethality** (pairs where having *both* mutations weakens the cancer and improves survival) or **synergistic lethality** (pairs that make the cancer unusually aggressive).

We ran a **predefined, multi-cohort statistical audit** across **four free public cancer datasets** from [cBioPortal](https://www.cbioportal.org/): **MSK-IMPACT 50K** (*Cancer Cell* 2026; 43,609 survival patients) for discovery, **TCGA PanCancer Atlas** (32 tumor types; 9,691 survival patients) for independent validation, and **two dedicated pediatric pan-cancer cohorts** (**DKFZ 2017**, n = 876; **European MAPPYACTS 2022**, n = 674) plus MSK-50K pediatric/young-adult strata for age-gap testing.

### Three Main Takeaways

1. **Most pan-cancer "protective co-mutation" hits are statistical mirages unless you control for three specific confounders.**  
   In a standard cancer-type-stratified multivariable Cox model (adjusting for age, sex, metastatic status, and linear tumor mutational burden `log1p(TMB)`), **163 of 279 tested gene pairs (58.4%)** reached Benjamini-Hochberg `FDR < 0.05` in MSK-50K—and **95.1% (155/163)** appeared "protective" (`HR_int < 1`). Our predefined robustness checks exposed why ~95% of those hits are artifacts:
   - **Confounder 1 — Hypermutators (`TMB ≥ 10 mut/Mb`):** Removing hypermutated tumors (such as MSI-H and *POLE*-ultramutated cancers, which accumulate passenger mutations *and* have nonlinear survival advantages) caused FDR-significant hits to drop by **87% (from 163 down to 21)**. Linear `log1p(TMB)` adjustment fails to remove this bias and even creates false cross-cohort "replications" between MSK-50K and TCGA.
   - **Confounder 2 — Simpson's paradox across cancer types:** Stratifying a Cox model by cancer type (`strata = CANCER_TYPE`) lets each tumor type have its own baseline hazard, but still forces one shared gene hazard ratio across all cancers. Refitting inside individual cancer types showed that prominent pan-cancer hits like **`TP53 × APC`** (pan-cancer `HR_int = 0.66`, `p = 2.8×10⁻¹⁰`, n = 2,669) completely vanish inside Colorectal Cancer (**`HR_int = 1.00`, `p = 0.996`**, n = 2,309) and in 6-cancer-type meta-analysis (**`HR_meta = 1.02`, `p = 0.85`**).
   - **Confounder 3 — Hotspot-vs-passenger collapsing:** Even the single synergistic pair that replicated at `p < 0.001` across both MSK-50K (`HR_int = 2.00`, `p = 1.5×10⁻⁴`) and TCGA (`HR_int = 3.49`, `p = 3.3×10⁻⁴`)—**`ATM × IDH1`**—was driven by mixing canonical oncogenic *IDH1* R132 mutations (81.3% of *IDH1* mutations when *ATM* is wild-type) with non-R132 passenger mutations (66.0% of *IDH1* mutations when *ATM* is co-mutated).

2. **Zero gene pairs showed true cross-cancer synthetic lethality replicating in non-hypermutated TCGA; five tumor-type-specific interactions survived all guards.**
   - **`IDH1 × TERT` in Glioma (`HR_int = 0.29`, `p = 3.8×10⁻⁷`, n = 158):** Positive control reproducing known oligodendroglioma (*IDH*-mutant + *TERT*-promoter) subtype biology (Eckel-Passow et al., *NEJM* 2015). Not testable in TCGA whole-exome data because WES capture omits the *TERT* promoter.
   - **`TP53 × ATRX` in Glioma (`HR_int = 0.56`, `p = 0.013`, n = 255; 6-type `HR_meta = 0.70`, `p = 0.0058`):** Reproduces known *IDH*-mutant astrocytoma subtype biology.
   - **`APC × BRAF` in non-hypermutated Colorectal Cancer (`HR_int = 1.56`, `p = 0.020`, n = 124):** Synergistic adverse interaction where *BRAF* mutation overrides the relatively favorable baseline prognosis of canonical *APC*-mutant CRC.
   - **`APC × ATM` in non-hypermutated Colorectal Cancer (`HR_int = 0.51`, `p = 0.021`, n = 135; all-TMB TCGA `HR_int = 0.59`, `p = 0.030`, underpowered in TCGA `TMB < 10` with only 9 deaths):** Putative protective interaction aligning with emerging clinical studies reporting favorable outcomes in *ATM*-mutant MSS metastatic CRC.
   - **`TP53 × KEAP1` in non-hypermutated NSCLC (`HR_int = 0.71`, `p = 0.010`, n = 160):** **Sub-multiplicative hazard ceiling**, *not* synthetic lethality—double mutants still have **2.19× worse hazard** than wild-type (`HR_TP53 = 1.47`, `HR_KEAP1 = 2.10`).

3. **Pediatric cancers show a 7.4-fold gap in adult-targeted actionable point/indel mutations compared with older adults.**  
   Across curated FDA/OncoKB Level 1–2 actionable somatic point/indel alterations (explicitly excluding gene fusions and copy-number alterations):
   - **Pediatric DKFZ 2017 (n = 876, median age 7):** **3.1%** (95% CI 2.1%–4.4%)
   - **Pediatric Relapsed/Refractory MAPPYACTS 2022 (n = 674, median age 12):** **3.4%** (95% CI 2.3%–5.1%)
   - **Pediatric <18 in MSK-50K (n = 1,152, median age 9):** **7.5%** (95% CI 6.1%–9.1%)
   - **Older Adults ≥40 in MSK-50K (n = 40,000, median age 61):** **23.7%** (95% CI 23.3%–24.1%)
   - Pooled dedicated pediatric cohorts (**3.2%**, 50/1,550) vs. MSK-50K older adults (**23.7%**, 9,491/40,000): **Fisher's exact OR = 0.107, `p = 2.07×10⁻¹¹⁰`**. Even within MSK-50K after adjusting for `log1p(TMB)`, Pediatric <18 patients remain **54% less likely** to carry an actionable point/indel alteration (**adjusted OR = 0.463, `p = 1.77×10⁻¹¹`**).
   - **Adolescents & Young Adults (AYA, age 18–39)** in MSK-50K (n = 5,326) match older adults numerically (**24.2%** vs. **23.7%**, `p = 0.45`), but with a **sharply different target spectrum** (*IDH1* R132 and *BRAF* V600 dominate younger patients, whereas *PIK3CA*, *KRAS* G12C, and *EGFR* dominate older adults).

---

## Figures

### Figure 1: Hypermutator Confounding & Multi-Stage Epistasis Audit (53,300 Patients)
![Pan-Cancer Co-Mutation Survival Epistasis Audit](figures/fig1_false_epistasis_waterfall.png)

### Figure 2: Positive Control (`IDH1 × TERT` in Glioma) vs. Simpson's Paradox (`TP53 × APC`)
![Positive Control KM and Simpson's Paradox](figures/fig2_simpsons_paradox_and_km.png)

### Figure 3: 7.4-Fold Pediatric Actionable Point/Indel Gap & Age-Dependent Target Shift
![Pediatric and AYA Actionable Point/Indel Gap](figures/fig3_pediatric_aya_actionable_gap.png)

---

## Datasets & Provenance

All data are freely accessible via the public [cBioPortal REST API](https://www.cbioportal.org/api) with no login or private access required.

| Cohort | cBioPortal Study ID | Citation | Sequenced Samples | Unique Patients Used | Role in Study |
|---|---|---|---:|---:|---|
| **MSK-IMPACT 50K** | `msk_impact_50k_2026` | MSK, *Cancer Cell* 2026 | 54,331 | 43,609 (survival) / 48,179 (all) | Part 1 Discovery; Part 2 Ped/AYA/Adult |
| **TCGA PanCancer Atlas** | 32 `*_tcga_pan_can_atlas_2018` studies | TCGA Research Network, *Cell* 2018 | 10,443 | 9,691 (survival) / 10,433 (all) | Part 1 Independent Validation; Part 2 AYA/Adult |
| **DKFZ Pediatric Pan-Cancer** | `pediatric_dkfz_2017` | Gröbner et al., *Nature* 2018 | 876 | 876 | Part 2 Pediatric Primary/Mixed |
| **European Pediatric MAPPYACTS** | `pancan_mappyacts_2022` | Berlanga et al., *Cancer Discovery* 2022 | 674 | 674 | Part 2 Pediatric Relapsed/Refractory |

---

## Predefined Statistical Methods

### Part 1: Co-Mutation Survival Epistasis Scan
1. **Patient deduplication:** Strictly 1 sample per unique `patientId` (preferring `Primary` over `Metastasis` when both exist, then deterministic ascending `sampleId`) to prevent patient-level pseudoreplication.
2. **Predefined 25-gene driver panel:** `TP53, KRAS, PIK3CA, APC, PTEN, ARID1A, BRAF, EGFR, RB1, CDKN2A, ATM, BRCA2, NF1, KMT2D, SMAD4, STK11, KEAP1, CTNNB1, IDH1, ERBB2, TERT, PBRM1, ATRX, FBXW7, NRAS` (300 candidate pairs). Nonsynonymous/splice mutations were retained, plus `5'Flank` promoter mutations for `TERT` only.
3. **Predefined power filter:** Tested only pairs with ≥ 50 double-mutant patients and ≥ 20 deaths among double-mutant patients in MSK-50K (279 pairs in all-TMB; 145 pairs in `TMB < 10`).
4. **Primary model:** Cancer-type-stratified multivariable Cox proportional hazards regression (`lifelines.CoxPHFitter`): `OS ~ GeneA + GeneB + GeneA:GeneB + age_z + male + is_metastatic + log1p(TMB)` stratified by `CANCER_TYPE` (TCGA validation omits `is_metastatic` since 96.4% are primary and stratifies by `CANCER_TYPE_ACRONYM`). Negative sentinel `TMB_SCORE` values (`-1.0`) in MSK-50K were treated as missing.
5. **Multiple-testing correction:** Benjamini-Hochberg false discovery rate (`FDR < 0.05`).
6. **Three predefined robustness & validation checks:**
   - **Non-hypermutated restriction (`TMB < 10 mut/Mb`):** MSK-50K n = 37,498; TCGA n = 8,371.
   - **Within-cancer-type meta-analysis:** Refit inside every cancer type with ≥ 20 double-mutant patients (≥ 10 deaths) and pooled via DerSimonian-Laird random-effects meta-analysis (`HR_meta`, `p_meta`, `I²`).
   - **Independent external validation in TCGA:** Tested every FDR-significant discovery hit with ≥ 20 double-mutant patients (≥ 10 deaths) in TCGA.

### Key Part 1 Results Table

| Gene Pair | MSK All-TMB `HR_int` (FDR) | MSK `TMB < 10` `HR_int` (FDR) | MSK Within-CT `TMB < 10` `HR_int` (`p`) | TCGA Validation `HR_int` (`p`) | Audit Classification & Literature Context |
|---|---|---|---|---|---|
| **`IDH1 × TERT`** | 0.43 (4.4×10⁻⁸) | **0.29 (1.1×10⁻⁸)** | **0.29 (3.8×10⁻⁷, Glioma)** | Untestable (WES omits *TERT* promoter) | **Positive control (Known):** Oligodendroglioma subtype (Eckel-Passow et al., *NEJM* 2015). |
| **`TP53 × ATRX`** | 0.71 (1.1×10⁻⁴) | **0.60 (1.1×10⁻⁵)** | **0.56 (0.013, Glioma); 6-CT HR_meta=0.70 (0.0058)** | 0.80 (0.30, TMB < 10) | **Known subtype biology:** *IDH*-mutant astrocytoma signature. |
| **`APC × BRAF`** | 1.07 (0.56) | **2.04 (1.5×10⁻⁶)** | **1.56 (0.020, MSS CRC)** | 0.92 (0.69, all-TMB; n=12 in TMB < 10) | **Known/emerging clinical risk:** Adverse non-hypermutated *BRAF*-mutant CRC subgroup. |
| **`APC × ATM`** | 0.62 (3.5×10⁻⁵) | 0.74 (0.051 unadj.) | **0.51 (0.021, MSS CRC)** | 0.59 (0.030, all-TMB); 1.30 (0.47, TMB < 10, 9 deaths) | **Putative / aligns with emerging literature:** Favorable prognosis reported in *ATM*-mutant MSS CRC. |
| **`TP53 × KEAP1`** | 0.55 (3.0×10⁻¹³) | **0.71 (0.011)** | **0.71 (0.010, NSCLC)** | 0.77 (0.32, TMB < 10) | **Sub-multiplicative ceiling (NOT synthetic lethal):** Combined hazard remains 2.19× wild-type. |
| **`TP53 × APC`** | 0.72 (1.1×10⁻⁷) | 0.66 (2.0×10⁻⁸) | **1.00 (0.996, CRC); 6-CT HR_meta=1.02 (0.85)** | **1.00 (0.995, TMB < 10)** | **Artifact (Simpson's paradox):** Pan-cancer pooling of heterogeneous *TP53* main effects. |
| **`PTEN × ARID1A`** | 0.48 (1.0×10⁻¹⁵) | 0.48 (3.1×10⁻⁷) | **0.83 (0.47, Endometrial)** | 0.56 (0.056, TMB < 10) | **Artifact (Simpson's paradox + hypermutators):** Driven by endometrioid subtype main effects. |
| **`PIK3CA × ARID1A`** | 0.72 (3.9×10⁻⁵) | 0.88 (0.19 NS) | **1.09 (0.61, meta)** | 0.49 (7.9×10⁻⁵ all-TMB) → 0.60 (0.054 TMB < 10) | **Artifact (Hypermutator confounding):** False cross-cohort replication when MSI-H/POLE included. |
| **`ATM × IDH1`** | 2.00 (7.2×10⁻⁴) | 2.31 (0.011, n=21) | Too sparse within CT | 3.49 (3.3×10⁻⁴, all-TMB) | **Artifact (Hotspot-vs-passenger collapsing):** 81.3% *IDH1* R132 when *ATM*-WT vs. 34.0% when *ATM*-mutated. |

### Part 2: Pediatric, AYA & Adult Actionable Point/Indel Alteration Gap

| Cohort & Age Stratum | Unique Patients | Median Age | Median TMB | ≥1 of 25 Drivers | ≥2 of 25 Drivers | Curated Actionable Point/Indel (95% CI) | Top Actionable Targets |
|---|---:|---:|---:|---:|---:|---:|---|
| **Pediatric Primary/Mixed (DKFZ 2017)** | 876 | 7.0 | 0.23 | 25.8% | 5.1% | **3.1% (2.1%–4.4%)** | *BRAF* V600 (9), *PIK3CA* (9), *IDH1* R132 (7) |
| **Pediatric Relapsed/Refract. (MAPPYACTS 2022)** | 674 | 12.0 | 0.60 | 27.7% | 6.1% | **3.4% (2.3%–5.1%)** | *BRAF* V600 (7), *PIK3CA* (7), *IDH1* R132 (2) |
| **Pediatric <18 (MSK-50K)** | 1,152 | 9.0 | 0.88 | 40.6% | 12.0% | **7.5% (6.1%–9.1%)** | *BRAF* V600 (36), *PIK3CA* (21), *IDH1* R132 (12) |
| **AYA 18–39 (MSK-50K)** | 5,326 | 33.0 | 2.63 | 67.0% | 40.2% | **24.2% (23.1%–25.4%)** | *PIK3CA* (481), *IDH1* R132 (350), *BRAF* V600 (181) |
| **Older Adult ≥40 (MSK-50K)** | 40,000 | 61.0 | 4.39 | 82.8% | 57.4% | **23.7% (23.3%–24.1%)** | *PIK3CA* (3,772), *BRAF* V600 (1,089), *KRAS* G12C (1,059), *EGFR* (696) |
| **AYA <40 (TCGA PanCancer)**\* | 1,034 | 33.0 | 0.70 | 62.6% | 32.9% | **41.6% (38.6%–44.6%)** | *IDH1* R132 (217), *BRAF* V600 (142), *PIK3CA* (47) |
| **Older Adult ≥40 (TCGA PanCancer)** | 8,767 | 62.0 | 2.23 | 73.5% | 43.2% | **21.0% (20.1%–21.9%)** | *PIK3CA* (758), *BRAF* V600 (399), *IDH1* R132 (234), *BRCA2* (126) |

*\*TCGA AYA sampling note: 40% of TCGA patients under age 40 belong to just two tumor types—Lower-Grade Glioma (LGG, n = 241) and Thyroid Carcinoma (THCA, n = 176)—which are heavily enriched for IDH1 R132 and BRAF V600E. In the broader clinical MSK-50K cohort, AYA actionable point/indel prevalence (24.2%) closely matches older adults (23.7%), while pediatric (<18) prevalence remains dramatically lower.*

---

## Honest Assessment of Novelty vs. Published Literature

- **Not a claim of a new cure or newly discovered drug target:** Every surviving biological interaction (`IDH1×TERT` in oligodendroglioma, `TP53×ATRX` in astrocytoma, `APC×BRAF` and `APC×ATM` in MSS colorectal cancer, `TP53×KEAP1` in NSCLC) aligns with established or emerging oncology literature. Similarly, the low point-mutation burden of childhood cancers was first established by the landmark DKFZ (*Nature* 2018) and MAPPYACTS (*Cancer Discovery* 2022) papers.
- **What IS genuinely original and useful here:**
  1. **Quantitative scale & cross-cohort audit:** A transparent, open-source, end-to-end reproducible audit on the newly released **MSK-IMPACT 50K (2026)** cohort validated against **TCGA PanCancer Atlas** (53,300 survival patients total), showing quantitatively how **87% of pan-cancer co-mutation survival hits vanish** upon hypermutator exclusion and how **Simpson's paradox** and **hotspot-vs-passenger collapsing** explain nearly all remaining apparent pan-cancer hits—including hits that *appear* to replicate across independent cohorts (`ATM×IDH1`, `PIK3CA×ARID1A`).
  2. **Unified 4-cohort pediatric/AYA/adult benchmark:** Directly compares curated FDA/OncoKB actionable point/indel rates across DKFZ, MAPPYACTS, MSK-50K, and TCGA using one identical rule set, exposing both the **7.4-fold pediatric gap** and the **TCGA AYA sampling distortion**.

---

## Limitations

1. **Point mutations and indels only (Part 2):** Our curated actionable panel excludes **gene fusions** (e.g., *ALK*, *RET*, *ROS1*, *NTRK*, *FGFR*, *BRAF* fusions—which are especially important in pediatric brain tumors and sarcomas), **copy-number amplifications/deletions** (e.g., *ERBB2* amplification, *MYCN* amplification), and **TMB-high / MSI-H immunotherapy biomarkers**. Including fusions would narrow—though not eliminate—the pediatric actionability gap.
2. **Treatment-era and stage confounding:** MSK-IMPACT 50K is a modern clinical sequencing cohort (40% metastatic, many patients receiving targeted therapies and immune checkpoint inhibitors), whereas TCGA PanCancer Atlas consists primarily of earlier-era, untreated primary surgical resections (96.4% primary). Real treatment-dependent interactions may therefore appear in MSK-50K without replicating in TCGA.
3. **Assay coverage differences:** MSK-IMPACT targeted sequencing covers the *TERT* promoter (`5'Flank`), whereas TCGA whole-exome sequencing generally does not—preventing external TCGA validation of `IDH1 × TERT`.
4. **No treatment-line, germline, or zygosity data:** Public cBioPortal clinical tables do not include full line-of-therapy histories, germline pathogenic carrier status, or allele-specific loss of heterozygosity (LOH).
5. **Observational retrospective design:** All survival associations are observational and hypothesis-generating; they cannot prove causal synthetic lethality without functional perturbation experiments and prospective clinical trials.

---

## How to Reproduce This Analysis (100% Free Open-Source Tools)

```bash
# 1. Clone the repository and enter the analysis directory
git clone https://github.com/houseoftoth/understanding-cancer-open-evidence-library.git
cd understanding-cancer-open-evidence-library/analysis

# 2. Install free Python dependencies
python3 -m venv .venv
source .venv/bin/activate
pip install -r scripts/requirements.txt

# 3. Download public data from cBioPortal REST API (~15 seconds)
python scripts/fetch_data.py

# 4. Run the predefined statistical analysis (~2-6 minutes on 8 CPU cores)
python scripts/run_analysis.py

# 5. Regenerate all 3 figures (300 DPI PNGs)
python scripts/make_figures.py
```

All summary tables are also pre-saved in [`results/`](results/) so readers can inspect every tested gene pair, hazard ratio, confidence interval, and FDR value directly.