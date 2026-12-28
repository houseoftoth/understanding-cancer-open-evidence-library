# How to Reproduce

All data are free and public. Large raw files are not stored in this repository.

## Data files

Put these files in `data/`, or set `CANCER_DATA_DIR` to the folder that holds them.

| File | Source |
|---|---|
| `Model.csv`, `CRISPRGeneEffect.csv`, `OmicsExpressionProteinCodingGenesTPMLogp1.csv`, `CRISPRInferredCommonEssentials.csv`, `AchillesCommonEssentialControls.csv` | DepMap 24Q4 Public, Broad Institute, https://depmap.org/portal/download/all/ |
| `Score_gene_dependency.csv` | Sanger Project Score, https://score.depmap.sanger.ac.uk/ |
| `PRISM_24Q2_Extended_Primary_Data_Matrix.csv`, `PRISM_24Q2_Extended_Primary_Compound_List.csv`, `PRISM_24Q2_Treatment_Meta_Data.csv` | PRISM Repurposing 24Q2, Broad Institute |
| `GDSC2_fitted_dose_response.xlsx` | Genomics of Drug Sensitivity in Cancer, Sanger |
| `rna_tissue_consensus.tsv.zip` | Human Protein Atlas, https://www.proteinatlas.org/about/download |

TCGA RNA and clinical data are read from the public cBioPortal API, and trial counts from the ClinicalTrials.gov v2 API. Both need internet access. Trial counts can change as records are added.

Python packages: pandas, numpy, scipy, matplotlib, openpyxl.

## Run order

```bash
python3 scripts/01_pancancer_vulnerabilities_and_persisters.py
python3 scripts/02_paralog_biomarkers_drugs_and_traps.py
python3 scripts/03_prism_gdsc_persister_drugs.py
python3 scripts/04_tcga_patient_validation_and_clinical_audit.py
python3 scripts/06_statin_replicates_by_screen.py
python3 scripts/05_make_figures.py
```

Scripts 01 to 04 write the result tables. Script 06 lists every PRISM replicate of each statin with its screen label. Script 05 draws the figures from the result tables.
