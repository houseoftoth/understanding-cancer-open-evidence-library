# How to Reproduce This Study

All analyses use **100% free, public scientific datasets** and standard open-source Python packages (`pandas`, `numpy`, `scipy`, `statsmodels`, `lifelines`, `matplotlib`, `requests`, `openpyxl`). Raw multi-hundred-MB downloads are excluded from this repository to keep it lightweight and respect upstream redistribution licenses.

## Public Data Sources & Licenses
1. **DepMap 24Q4 Public** (Broad Institute, CC BY 4.0) — `Model.csv`, `CRISPRGeneEffect.csv`, `OmicsExpressionProteinCodingGenesTPMLogp1.csv`, `OmicsSomaticMutations.csv`, `OmicsSomaticMutationsMatrixHotspot.csv`, `OmicsSomaticMutationsMatrixDamaging.csv` (https://depmap.org/portal/download/all/).
2. **PRISM Repurposing 24Q2** (Broad Institute, CC BY 4.0) — `PRISM_24Q2_Extended_Primary_Data_Matrix.csv`, `PRISM_24Q2_Extended_Primary_Compound_List.csv`.
3. **Sanger GDSC1 & GDSC2** (Wellcome Sanger Institute) — `GDSC1_fitted_dose_response.xlsx`, `GDSC2_fitted_dose_response.xlsx`.
4. **Human Protein Atlas (HPA) + GTEx Consensus** (CC BY-SA 3.0) — `rna_tissue_consensus.tsv.zip` (https://www.proteinatlas.org/about/download).
5. **cBioPortal Public API** (no key required) — `paad_tcga_pan_can_atlas_2018`, `paad_cptac_2021`, `paad_qcmg_uq_2016` (fetched automatically by script 02).
6. **Harmonizome Project Achilles RNAi API** (Ma'ayan Lab, Icahn School of Medicine) — fetched automatically by script 03.
7. **Open Targets Platform GraphQL API** (`ENSG00000147459`), **ChEMBL REST API** (`CHEMBL4739705`, `CHEMBL4105810`), **RCSB PDB** (`7DPA`, `8ZJ2`), **STRING-DB**, **Europe PMC**, and **ClinicalTrials.gov v2 API**.

## Run Order
```bash
python3 scripts/01_dock5_depmap_deep_dive.py
python3 scripts/02_patient_cohorts_cbioportal.py
python3 scripts/03_independent_validation_and_synthesis.py
python3 scripts/04_make_figures.py
```