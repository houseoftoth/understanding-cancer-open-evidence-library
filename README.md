# Understanding Cancer: Open Evidence Library

*A plain-language, open-source guide to cancer across all types.* Maintained by **Sasha Toth**.

> **Educational only — not medical advice.** This library is for learning and general information. It is not medical advice, diagnosis, or treatment, and it is not a substitute for care from a qualified doctor, oncologist, nurse, pharmacist, or registered dietitian. The author claims no medical credentials, and this guide includes **no medication doses**. **If you think someone is having a medical emergency, call local emergency services right away.**

---

## Start here (pick the path that fits you)

- **Want the whole picture in 5 minutes?** Read our **4-page white paper**:
  - [Download the 4-page PDF](whitepaper/cancer-whitepaper.pdf) (best for printing or sharing)
  - [Read the 4-page Markdown version](whitepaper/cancer-whitepaper.md) (best on GitHub or mobile)
- **New to cancer and want the basics?** Start with [1. Understanding cancer](guide/01-understanding-cancer.md) and [2. What causes cancer](guide/02-causes.md).
- **Supporting yourself or someone who was just diagnosed?** Go straight to [4. How cancer is diagnosed](guide/04-diagnosis.md), [5. Treatments](guide/05-treatments.md), [6. Cancer emergencies](guide/06-emergencies.md), and [7. Patients and caregivers](guide/07-patients-and-caregivers.md).
- **Looking for prevention, screening, diet, or lifestyle guidance?** Read [3. Prevention and screening](guide/03-prevention-and-screening.md) and [8. Lifestyle and nutrition](guide/08-lifestyle-and-nutrition.md).
- **Interested in childhood, teen, and young adult cancer or AI research?** Read [10. Children, adolescents, and young adults](guide/10-children-and-young-adults.md).
- **Diagnosed with Hodgkin lymphoma, or supporting someone who was?** Read [11. Hodgkin lymphoma](guide/11-hodgkin-lymphoma.md).
- **Want original, reproducible cancer data analysis?**
  - [DOCK5 Pancreatic Cancer Target Follow-Up Study](dock5-pancreatic-cancer-study/README.md) (DepMap 24Q4 CRISPR, Project Achilles RNAi, CPTAC-PDAC proteomics, TCGA-PAAD, QCMG, Open Targets, ChEMBL, PDB 7DPA/8ZJ2)
  - [Pancreatic Cancer (PDAC) Weak-Spots & Candidate Treatments Study](pancreatic-cancer-study/README.md) (DepMap 24Q4 CRISPR, PRISM 24Q2, Sanger GDSC1/GDSC2, Human Protein Atlas + GTEx safety, TCGA-PAAD, ClinicalTrials.gov)
  - [Selected Cancer Research: Vaccine, Gene Editing, and Two Overlooked Drugs](selected-cancer-research/README.md) (KRAS G12R self-match safety screen, seven-target vaccine and gene-editing proposal, AZD8330 and TAK-733 cell-line screen)
  - [Shared Weaknesses Across Cancers](shared-cancer-weaknesses/README.md) (mesenchymal-state dependencies across 20 solid tumor types, backup-gene weaknesses, healthy-tissue RNA check, and drug results compared across screens)
  - [Pan-Cancer Drug Combinations: Targeting Both Tumor Bulk and Treatment-Surviving Cells](pan-cancer-drug-combinations/README.md) (16 distinct, novelty-audited combinations across NCI ALMANAC measured synergy, PRISM 24Q2 two-state pairs, and 3-part biomedical/immunotherapy/delivery hypotheses)
  - [Pan-Cancer Survival Epistasis Audit & Pediatric/AYA Actionable Gap Study](analysis/README.md) (4 public cBioPortal cohorts, 66,324 sequenced samples, full Python code & figures)
  - [Cure, Prevention, Nutrition, and Alternative Treatments: Evidence Brief and Computational Audit](cure-prevention-nutrition-alternatives/README.md) (published complete-remission and prevention trials, DepMap nutrient and metabolic dependencies across 1,103 cancer cell lines, PRISM 24Q2 screen of natural and alternative compounds, and a ClinicalTrials.gov audit of 12 alternative treatments)
- **Want to check our sources, errors caught, or suggest a fix?** Read [accuracy-review.md](accuracy-review.md), [references.md](references.md), and [CONTRIBUTING.md](CONTRIBUTING.md).

---

## What this project is

This repository brings together one unified, plain-English guide covering **what cancer is, what causes it, how to lower risk, how it is diagnosed, what treatments cure or control it, which emergencies need immediate hospital care, how to eat and live during treatment, and where major open research questions remain.**

**Straight talk on cures:** There is **no single cure for all cancer**, because cancer is more than 100 different diseases that behave differently depending on where they start and which genes are broken. Many individual cancers *are* cured today, and many others can be controlled for years.

**How we checked the information:** Supplied medical textbook excerpts were reviewed against current free public cancer guidelines (including the National Cancer Institute, World Health Organization cancer agency, World Cancer Research Fund, Canadian Cancer Society, U.S. Preventive Services Task Force, and Children's Oncology Group) and **458 resolved underlying journal citations** out of 465 cancer-related references (42 reviewed in free open-access full text, 355 reviewed by abstract, and 61 resolved as metadata-only records). Every textbook error or outdated claim we caught—along with 14 published journal errata—is logged openly in [accuracy-review.md](accuracy-review.md) and [references.md](references.md).

---

## How to read the evidence labels

Throughout the guide, claims are labeled so you can tell proven care apart from early research:

- **Proven / standard of care:** Backed by human clinical trials and current public cancer guidelines.
- **From supplied excerpts (checked):** Drawn from reviewed oncology textbook excerpts, rewritten in original plain wording and updated where older text was wrong or outdated.
- **Emerging research (not a proven cure):** Active clinical trials or lab/animal studies—not standard treatment yet.
- **Unproven research proposal / hypothesis:** Original, testable research ideas with explicit test plans and limitations—never presented as proven cures.
- **Author's stated position:** Sasha Toth's personal view on open science, industry incentives, and medical AI governance.

---

## What is inside every file

### `pan-cancer-drug-combinations/` — Pan-cancer drug combination discovery & novelty audit
- [pan-cancer-drug-combinations/README.md](pan-cancer-drug-combinations/README.md) — Plain-English computational study ranking 16 distinct, plausibly novel drug combinations (all with 0 registered clinical trials) across NCI ALMANAC (2.59M solid-tumor combination measurements, ABCB1-low verified), PRISM 24Q2 two-state complementary pairs, HPA/GTEx healthy-organ safety, and untested 3-part biomedical, immunotherapy, and tumor-selective delivery hypotheses
- [pan-cancer-drug-combinations/scripts/](pan-cancer-drug-combinations/scripts/) & [pan-cancer-drug-combinations/results/](pan-cancer-drug-combinations/results/) — Reproducible Python scripts and derived CSV summary tables

### `cure-prevention-nutrition-alternatives/` — Cure, prevention, nutrition, and alternative treatments evidence brief
- [cure-prevention-nutrition-alternatives/README.md](cure-prevention-nutrition-alternatives/README.md) — Fact-checked evidence brief and computational audit covering published complete-remission trials, prevention and nutrition findings, DepMap nutrient and metabolic dependencies across 1,103 cancer cell lines, a PRISM 24Q2 screen of natural and alternative compounds, and a ClinicalTrials.gov audit of 12 alternative, natural, and repurposed treatments; no new cure is claimed
- [cure-prevention-nutrition-alternatives/scripts/](cure-prevention-nutrition-alternatives/scripts/) & [cure-prevention-nutrition-alternatives/results/](cure-prevention-nutrition-alternatives/results/) — Reproducible Python scripts and derived CSV and JSON summary tables

### `pancreatic-cancer-study/` — Pancreatic cancer (PDAC) treatment-candidate study
- [pancreatic-cancer-study/README.md](pancreatic-cancer-study/README.md) — Plain-English computational study combining DepMap 24Q4 CRISPR (45 PDAC vs. 1,131 other cancers), Broad PRISM 24Q2 (6,791 compounds), Sanger GDSC1/GDSC2, Human Protein Atlas + GTEx normal-tissue safety, TCGA-PAAD patient tumors, and ClinicalTrials.gov verification, plus a concrete wet-lab validation plan
- [pancreatic-cancer-study/figures/](pancreatic-cancer-study/figures/) — 300 DPI plain-English figures showing genetic weak spots, independent drug validation, biomarker subgroups, and healthy-organ safety
- [pancreatic-cancer-study/scripts/](pancreatic-cancer-study/scripts/) & [pancreatic-cancer-study/results/](pancreatic-cancer-study/results/) — Reproducible Python scripts and derived CSV summary tables

### `analysis/` — Original reproducible pan-cancer data analysis (66,324 samples)
- [analysis/README.md](analysis/README.md) — Predefined co-mutation survival epistasis audit across MSK-IMPACT 50K (n = 43,609) and TCGA PanCancer Atlas (n = 9,691), plus a 4-cohort pediatric/AYA actionable target gap analysis (including DKFZ 2017 and MAPPYACTS 2022)
- [analysis/figures/](analysis/figures/) — Publication-grade figures (300 DPI PNGs) showing hypermutator confounding, Simpson's paradox, Kaplan-Meier positive controls, and the 7.4-fold pediatric actionable point/indel gap
- [analysis/scripts/](analysis/scripts/) & [analysis/results/](analysis/results/) — Portable Python scripts (100% free open-source tools) and full CSV results tables for independent reproduction

### `whitepaper/` — The 4-page executive overview
- [whitepaper/cancer-whitepaper.pdf](whitepaper/cancer-whitepaper.pdf) — Printable 4-page white paper on what cancer is and how we cure, control, and prevent it
- [whitepaper/cancer-whitepaper.md](whitepaper/cancer-whitepaper.md) — Plain-text Markdown version of the 4-page white paper

### `guide/` — The unified 11-part cancer guide
1. [01-understanding-cancer.md](guide/01-understanding-cancer.md) — What cancer is, genetic and epigenetic changes, tumor grade vs. stage, the tumor neighborhood, and distant body effects
2. [02-causes.md](guide/02-causes.md) — Avoidable and unavoidable causes, how the body processes carcinogens, inherited DNA-repair risks, and how cancer-causing agents are classified
3. [03-prevention-and-screening.md](guide/03-prevention-and-screening.md) — Proven ways to lower risk, cancer-preventing vaccines, screening tests that save lives, and supplement pitfalls
4. [04-diagnosis.md](guide/04-diagnosis.md) — Warning signs to get checked, scans, biopsies, lab biomarker testing, and blood-based tumor DNA tests
5. [05-treatments.md](guide/05-treatments.md) — The 7 proven treatment pillars (surgery, radiation, chemotherapy, hormone therapy, targeted drugs, immunotherapy, stem-cell transplant), why treatments fail, and emerging research
6. [06-emergencies.md](guide/06-emergencies.md) — Life-threatening cancer emergencies that require urgent hospital care (including fever with low white blood cells, high blood calcium, spinal cord compression, and rapid tumor breakdown)
7. [07-patients-and-caregivers.md](guide/07-patients-and-caregivers.md) — Practical first steps after a diagnosis, questions for your oncology team, second opinions, clinical trials, palliative care, and survivorship
8. [08-lifestyle-and-nutrition.md](guide/08-lifestyle-and-nutrition.md) — Prevention diet vs. eating during active treatment, muscle loss (cachexia), safe physical activity, and straight answers on popular diet myths
9. [09-conclusions.md](guide/09-conclusions.md) — What the evidence firmly supports today, major remaining bottlenecks, and testable research proposals
10. [10-children-and-young-adults.md](guide/10-children-and-young-adults.md) — Childhood, teen, and young adult cancers, long-term survivorship, and artificial intelligence research (including Executive Order 14355)
11. [11-hodgkin-lymphoma.md](guide/11-hodgkin-lymphoma.md) — Hodgkin lymphoma types and subtypes, having more than one type at once, diagnosis and staging, treatments, outlook, survivorship, and questions for the oncology team

### Verification, transparency, and legal files
- [accuracy-review.md](accuracy-review.md) — All 40 errors, contradictions, and outdated claims caught in the supplied textbook excerpts, plus journal errata summary
- [references.md](references.md) — Complete linked evidence ledger for all 465 cancer-related journal citations (458 resolved, 42 full texts reviewed, 355 abstracts reviewed, 14 errata, 0 retractions)
- [source-note.md](source-note.md) — How the supplied material and free public sources were reviewed and rewritten in original wording
- [CONTRIBUTING.md](CONTRIBUTING.md) — How researchers, clinicians, patients, and editors can report errors or submit sourced updates
- [DISCLAIMER.md](DISCLAIMER.md) — Full educational disclaimer
- [LICENSE](LICENSE) — Creative Commons Attribution 4.0 International (**CC BY 4.0**) license

---

## License & attribution

This repository is maintained by **Sasha Toth** and shared under the [Creative Commons Attribution 4.0 International License (CC BY 4.0)](LICENSE). You may share and adapt the text with attribution to Sasha Toth. No copyrighted textbook text or paywalled journal full text is included.
