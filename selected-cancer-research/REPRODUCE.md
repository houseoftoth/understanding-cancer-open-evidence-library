# Reproducing the selected research

All tools are free: Python 3 with pandas, numpy, scipy, matplotlib, requests and pyarrow.

## Section 1: vaccine and genetic treatment

Rebuild the panel table and figures from the saved results:

```bash
python 01-vaccine-and-genetic-treatment/scripts/06_panel_table_and_figures.py
```

Recompute seven-target coverage. This needs the MSK-IMPACT 50K and TCGA PanCancer Atlas clinical and mutation tables from cBioPortal (https://www.cbioportal.org), saved as:
`msk50k_clinical.parquet`, `msk50k_mutations.parquet`, `tcga_clinical.parquet`, `tcga_mutations.parquet`.

```bash
DATA_DIR=/path/to/data python 01-vaccine-and-genetic-treatment/scripts/05_recompute_neosafe7_coverage.py
```

The original analysis scripts, `source_01_neoantigen_and_editability_atlas.py` and `source_02_iedb_hla_and_cns_safety_screen.py`, rebuild the saved result files from scratch. They contain local file paths from the computer where they were run, and script 02 queries the live IEDB and UniProt services. Edit the paths at the top before running them elsewhere.

Data sources: cBioPortal (MSK-IMPACT 50K, TCGA PanCancer Atlas), UniProt Swiss-Prot, IEDB NetMHCpan 4.1 and IEDB experimental data, Human Protein Atlas with GTEx, ClinicalTrials.gov.

## Section 2: AZD8330 and TAK-733

```bash
python 02-two-neglected-drugs/scripts/01_extract_and_plot.py
```

The cell-line values come from the Broad Institute PRISM 24Q2 repurposing screen. Trial counts come from ClinicalTrials.gov.
