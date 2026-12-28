#!/usr/bin/env python3
"""
Step 2: Screen PRISM Repurposing 24Q2 & Sanger GDSC1/GDSC2 for PDAC-selective drugs,
link drug hits to DepMap 24Q4 CRISPR vulnerabilities, cross-validate PRISM vs GDSC,
and profile normal-tissue safety with Human Protein Atlas (HPA + GTEx consensus).
"""
import os, zipfile, re
import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests

DATA = "/workspace/pdac-study/data"
OUT = "/workspace/pdac-study/results"

models = pd.read_csv(f"{DATA}/Model.csv")
pdac_all_ids = set(models[models["OncotreeCode"] == "PAAD"]["ModelID"])
panc_all_ids = set(models[models["OncotreeLineage"] == "Pancreas"]["ModelID"])
pdac_meta = pd.read_csv(f"{OUT}/pdac_cell_lines_metadata.csv", index_col=0)
crispr_all = pd.read_csv(f"{OUT}/crispr_pdac_vs_other_all.csv").set_index("gene")
crispr_hits = pd.read_csv(f"{OUT}/crispr_pdac_selective_hits.csv")

# Also load KRAS status across ALL models from mutations
mut_kras = pd.read_csv(f"{DATA}/OmicsSomaticMutations.csv", usecols=["ModelID", "HugoSymbol", "VepImpact", "ProteinChange"], low_memory=False)
kras_mut_models = set(mut_kras[(mut_kras["HugoSymbol"] == "KRAS") & (mut_kras["VepImpact"].isin(["MODERATE", "HIGH"]))]["ModelID"])

print("=== 1. PRISM Repurposing Public 24Q2 Analysis ===")
prism_comp = pd.read_csv(f"{DATA}/PRISM_24Q2_Extended_Primary_Compound_List.csv")
print("PRISM compound list shape:", prism_comp.shape, "cols:", list(prism_comp.columns))

prism_mat = pd.read_csv(f"{DATA}/PRISM_24Q2_Extended_Primary_Data_Matrix.csv", index_col=0)
print("PRISM matrix shape (raw):", prism_mat.shape)
print("PRISM index sample:", list(prism_mat.index[:5]))
print("PRISM columns sample:", list(prism_mat.columns[:5]))

# Determine orientation: cell lines in columns (ACH-...) or rows
if str(prism_mat.columns[0]).startswith("ACH-"):
    # rows = compounds, cols = cell lines
    prism_cl = prism_mat.T
else:
    prism_cl = prism_mat

prism_pdac = sorted(set(prism_cl.index) & pdac_all_ids)
prism_other = sorted(set(prism_cl.index) - panc_all_ids)
prism_pdac_kras = [m for m in prism_pdac if m in kras_mut_models]
prism_other_kras = [m for m in prism_other if m in kras_mut_models]
print(f"PRISM 24Q2 cell lines: total={len(prism_cl)} | PDAC={len(prism_pdac)} (KRAS-mut={len(prism_pdac_kras)}) | Non-pancreatic={len(prism_other)} (KRAS-mut={len(prism_other_kras)})")

# Screen all PRISM compounds: lower log2 fold-change = stronger cell killing
X_p = prism_cl.loc[prism_pdac]
X_o = prism_cl.loc[prism_other]
X_pk = prism_cl.loc[prism_pdac_kras]
X_ok = prism_cl.loc[prism_other_kras]

prism_rows = []
for cid in prism_cl.columns:
    v1 = X_p[cid].dropna().values
    v0 = X_o[cid].dropna().values
    if len(v1) < 15 or len(v0) < 100:
        continue
    m1, m0 = float(np.mean(v1)), float(np.mean(v0))
    med1, med0 = float(np.median(v1)), float(np.median(v0))
    delta = m1 - m0
    _, pw = stats.ttest_ind(v1, v0, equal_var=False)
    _, pm = stats.mannwhitneyu(v1, v0, alternative="two-sided")
    # Also check within KRAS-mutant lines
    vk1 = X_pk[cid].dropna().values
    vk0 = X_ok[cid].dropna().values
    if len(vk1) >= 10 and len(vk0) >= 30:
        dk = float(np.mean(vk1) - np.mean(vk0))
        _, pwk = stats.ttest_ind(vk1, vk0, equal_var=False)
    else:
        dk, pwk = np.nan, np.nan
    # Cytotoxicity filter: avoid pan-cytotoxic poisons (median non-PDAC LFC < -1.5 means kills >65% of all cells!)
    is_pan_toxic = med0 < -1.5
    prism_rows.append({
        "IDs": cid, "n_pdac": len(v1), "n_other": len(v0),
        "mean_pdac_lfc": m1, "mean_other_lfc": m0, "delta_lfc": delta,
        "median_pdac_lfc": med1, "median_other_lfc": med0,
        "frac_pdac_killed_gt50pct": float(np.mean(v1 < -1.0)),
        "frac_other_killed_gt50pct": float(np.mean(v0 < -1.0)),
        "p_welch": float(pw), "p_mwu": float(pm),
        "delta_lfc_kras_mut": dk, "p_kras_mut": float(pwk) if not np.isnan(pwk) else np.nan,
        "is_pan_toxic": is_pan_toxic
    })

prism_res = pd.DataFrame(prism_rows)
prism_res["fdr_welch"] = multipletests(prism_res["p_welch"], method="fdr_bh")[1]
prism_res["fdr_mwu"] = multipletests(prism_res["p_mwu"], method="fdr_bh")[1]

# Merge compound annotations
merge_key = "IDs" if "IDs" in prism_comp.columns else prism_comp.columns[0]
prism_res = prism_res.merge(prism_comp, left_on="IDs", right_on=merge_key, how="left")
prism_res.sort_values("delta_lfc").to_csv(f"{OUT}/prism_24q2_pdac_all.csv", index=False)

prism_hits = prism_res[
    (~prism_res["is_pan_toxic"]) &
    (prism_res["delta_lfc"] < -0.30) &
    (prism_res["fdr_welch"] < 0.05) &
    (prism_res["fdr_mwu"] < 0.05)
].sort_values("delta_lfc")
prism_hits.to_csv(f"{OUT}/prism_24q2_pdac_selective_hits.csv", index=False)

print(f"PRISM 24Q2 compounds tested: {len(prism_res)} | PDAC-selective hits (non-pan-toxic, delta_lfc<-0.30, FDR<0.05 both): {len(prism_hits)}")
show_cols = [c for c in ["Drug.Name", "MOA", "repurposing_target", "mean_pdac_lfc", "mean_other_lfc", "delta_lfc", "fdr_welch", "delta_lfc_kras_mut", "p_kras_mut"] if c in prism_hits.columns]
print("\nTop 25 PRISM 24Q2 PDAC-selective compounds:")
print(prism_hits[show_cols].head(25).to_string(index=False))

print("\nTop 15 PRISM 24Q2 compounds that ALSO beat KRAS-mutant non-PDAC (delta_lfc_kras_mut < -0.25, p < 0.05):")
prism_kras_hits = prism_hits[(prism_hits["delta_lfc_kras_mut"] < -0.25) & (prism_hits["p_kras_mut"] < 0.05)].sort_values("delta_lfc_kras_mut")
print(prism_kras_hits[show_cols].head(15).to_string(index=False))

print("\n=== 2. Sanger GDSC1 & GDSC2 Release 8.5 Independent Validation ===")
cmp = pd.read_csv(f"{DATA}/model_list_latest.csv.gz", low_memory=False)
gdsc_compounds = pd.read_csv(f"{DATA}/screened_compounds_rel_8.5.csv")
print("CMP cols sample:", [c for c in cmp.columns if "id" in c.lower() or "model" in c.lower() or "broad" in c.lower() or "tissue" in c.lower()][:12])

# Map SANGER_MODEL_ID -> DepMap ModelID (BROAD_ID)
sanger_to_depmap = cmp.dropna(subset=["model_id", "BROAD_ID"]).set_index("model_id")["BROAD_ID"].to_dict()

def run_gdsc(xlsx_path, label):
    df = pd.read_excel(xlsx_path)
    print(f"\n{label}: {len(df)} rows, {df['SANGER_MODEL_ID'].nunique()} cell lines, {df['DRUG_NAME'].nunique()} drugs")
    df["ModelID"] = df["SANGER_MODEL_ID"].map(sanger_to_depmap)
    df["is_pdac"] = df["ModelID"].isin(pdac_all_ids) | (df["TCGA_DESC"] == "PAAD")
    df["is_panc"] = df["ModelID"].isin(panc_all_ids) | (df["TCGA_DESC"] == "PAAD")
    df["is_kras_mut"] = df["ModelID"].isin(kras_mut_models)
    
    n_pdac_cl = df[df["is_pdac"]]["SANGER_MODEL_ID"].nunique()
    n_other_cl = df[~df["is_panc"]]["SANGER_MODEL_ID"].nunique()
    print(f"  {label} cell lines: PDAC={n_pdac_cl}, Non-pancreatic={n_other_cl}")
    
    g_rows = []
    for (drug_id, drug_name), grp in df.groupby(["DRUG_ID", "DRUG_NAME"]):
        v1 = grp[grp["is_pdac"]]["LN_IC50"].dropna().values
        v0 = grp[~grp["is_panc"]]["LN_IC50"].dropna().values
        a1 = grp[grp["is_pdac"]]["AUC"].dropna().values
        a0 = grp[~grp["is_panc"]]["AUC"].dropna().values
        if len(v1) < 10 or len(v0) < 100:
            continue
        delta_ic50 = float(np.mean(v1) - np.mean(v0))
        delta_auc = float(np.mean(a1) - np.mean(a0))
        _, pw = stats.ttest_ind(v1, v0, equal_var=False)
        _, pm = stats.mannwhitneyu(v1, v0, alternative="two-sided")
        # Within KRAS-mutant
        vk1 = grp[grp["is_pdac"] & grp["is_kras_mut"]]["LN_IC50"].dropna().values
        vk0 = grp[(~grp["is_panc"]) & grp["is_kras_mut"]]["LN_IC50"].dropna().values
        if len(vk1) >= 8 and len(vk0) >= 25:
            dk = float(np.mean(vk1) - np.mean(vk0))
            _, pwk = stats.ttest_ind(vk1, vk0, equal_var=False)
        else:
            dk, pwk = np.nan, np.nan
        g_rows.append({
            "dataset": label, "DRUG_ID": drug_id, "DRUG_NAME": drug_name,
            "PUTATIVE_TARGET": grp["PUTATIVE_TARGET"].iloc[0] if "PUTATIVE_TARGET" in grp.columns else "",
            "PATHWAY_NAME": grp["PATHWAY_NAME"].iloc[0] if "PATHWAY_NAME" in grp.columns else "",
            "n_pdac": len(v1), "n_other": len(v0),
            "mean_pdac_lnIC50": float(np.mean(v1)), "mean_other_lnIC50": float(np.mean(v0)),
            "delta_lnIC50": delta_ic50, "fold_ic50_ratio": float(np.exp(delta_ic50)),
            "mean_pdac_auc": float(np.mean(a1)), "mean_other_auc": float(np.mean(a0)), "delta_auc": delta_auc,
            "p_welch": float(pw), "p_mwu": float(pm),
            "delta_lnIC50_kras_mut": dk, "p_kras_mut": float(pwk) if not np.isnan(pwk) else np.nan
        })
    gdf = pd.DataFrame(g_rows)
    gdf["fdr_welch"] = multipletests(gdf["p_welch"], method="fdr_bh")[1]
    gdf["fdr_mwu"] = multipletests(gdf["p_mwu"], method="fdr_bh")[1]
    gdf = gdf.sort_values("delta_lnIC50")
    gdf.to_csv(f"{OUT}/{label.lower()}_pdac_all.csv", index=False)
    ghits = gdf[(gdf["delta_lnIC50"] < -0.5) & (gdf["fdr_welch"] < 0.05) & (gdf["fdr_mwu"] < 0.05)]
    print(f"  {label} PDAC-selective hits (delta_lnIC50 < -0.5, FDR < 0.05 both): {len(ghits)}")
    print(ghits[["DRUG_NAME", "PUTATIVE_TARGET", "PATHWAY_NAME", "delta_lnIC50", "fold_ic50_ratio", "delta_auc", "fdr_welch", "delta_lnIC50_kras_mut", "p_kras_mut"]].head(20).to_string(index=False))
    return gdf

gdsc2 = run_gdsc(f"{DATA}/GDSC2_fitted_dose_response.xlsx", "GDSC2")
gdsc1 = run_gdsc(f"{DATA}/GDSC1_fitted_dose_response.xlsx", "GDSC1")

print("\n=== 3. Human Protein Atlas (HPA + GTEx Consensus) Normal-Tissue Safety ===")
with zipfile.ZipFile(f"{DATA}/rna_tissue_consensus.tsv.zip") as z:
    tsv_name = z.namelist()[0]
    with z.open(tsv_name) as f:
        hpa = pd.read_csv(f, sep="\t")
print("HPA shape:", hpa.shape, "cols:", list(hpa.columns), "tissues:", hpa["Tissue"].nunique())

vital_tissues = {
    "heart muscle", "cerebral cortex", "liver", "kidney", "bone marrow",
    "lung", "pancreas", "colon", "small intestine", "stomach"
}
# Compute normal-tissue safety metrics for every gene in HPA
hpa_piv = hpa.pivot_table(index="Gene name", columns="Tissue", values="nTPM", aggfunc="mean")
avail_vital = [t for t in vital_tissues if t in hpa_piv.columns]
safety = pd.DataFrame(index=hpa_piv.index)
safety["max_vital_nTPM"] = hpa_piv[avail_vital].max(axis=1)
safety["median_all_tissues_nTPM"] = hpa_piv.median(axis=1)
safety["max_all_tissues_nTPM"] = hpa_piv.max(axis=1)
safety["pancreas_nTPM"] = hpa_piv["pancreas"] if "pancreas" in hpa_piv.columns else np.nan
safety["heart_nTPM"] = hpa_piv["heart muscle"] if "heart muscle" in hpa_piv.columns else np.nan
safety["brain_nTPM"] = hpa_piv["cerebral cortex"] if "cerebral cortex" in hpa_piv.columns else np.nan
safety["liver_nTPM"] = hpa_piv["liver"] if "liver" in hpa_piv.columns else np.nan
safety["bone_marrow_nTPM"] = hpa_piv["bone marrow"] if "bone marrow" in hpa_piv.columns else np.nan
safety["n_tissues_gt10nTPM"] = (hpa_piv > 10).sum(axis=1)
safety["highest_vital_organ"] = hpa_piv[avail_vital].idxmax(axis=1)
safety.to_csv(f"{OUT}/hpa_normal_tissue_safety.csv")

# Join HPA safety onto top 25 PDAC CRISPR hits + key druggable targets
key_targets = list(crispr_hits["gene"].head(25)) + ["EGFR", "ERBB2", "MAP2K1", "MAP2K2", "MAPK1", "RAF1", "CDK4", "CDK6", "BCL2L1", "MCL1", "PRMT5", "MAT2A", "WEE1", "PORCN", "FZD5", "PI4KA"]
key_targets = list(dict.fromkeys(key_targets))
safety_sub = safety.reindex(key_targets).join(crispr_all[["mean_pdac", "mean_other", "delta_mean", "fdr_non_ce_welch"]], how="left")
print("\nNormal-tissue expression (nTPM, HPA+GTEx consensus) for top CRISPR & drug targets:")
print(safety_sub[["mean_pdac", "delta_mean", "median_all_tissues_nTPM", "max_vital_nTPM", "highest_vital_organ", "pancreas_nTPM", "bone_marrow_nTPM"]].round(2).to_string())
