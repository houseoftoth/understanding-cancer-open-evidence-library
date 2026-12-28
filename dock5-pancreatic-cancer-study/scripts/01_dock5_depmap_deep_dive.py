#!/usr/bin/env python3
"""
01_dock5_depmap_deep_dive.py
Comprehensive DepMap 24Q4 CRISPR + Expression + Mutation + PRISM 24Q2 + GDSC1/2 + HPA analysis of DOCK5 in PDAC and pan-cancer.
"""
import os, json, zipfile
import numpy as np
import pandas as pd
from scipy import stats

DATA = "/workspace/pdac-study/data"
OUT = "/workspace/dock5-study/results"
os.makedirs(OUT, exist_ok=True)

def fdr_bh(pvals):
    p = np.asarray(pvals, dtype=float)
    n = len(p)
    order = np.argsort(p)
    ranked = p[order]
    q = ranked * n / (np.arange(1, n + 1))
    q = np.minimum.accumulate(q[::-1])[::-1]
    q = np.clip(q, 0, 1)
    out = np.empty_like(q)
    out[order] = q
    return out

print("Loading Model.csv and CRISPRGeneEffect.csv...")
model = pd.read_csv(f"{DATA}/Model.csv")
crispr = pd.read_csv(f"{DATA}/CRISPRGeneEffect.csv", index_col=0)
# Simplify gene column names: "DOCK5 (80005)" -> "DOCK5"
gene_map = {c: c.split(" (")[0] for c in crispr.columns}
crispr.columns = [gene_map[c] for c in crispr.columns]

model_idx = model.set_index("ModelID")
common_ids = crispr.index.intersection(model_idx.index)
crispr = crispr.loc[common_ids]
meta = model_idx.loc[common_ids]

# Identify PDAC exactly as in previous study
pdac_mask = meta["OncotreePrimaryDisease"].astype(str).str.contains("Pancreatic Adenocarcinoma", case=False, na=False)
pdac_ids = meta.index[pdac_mask]
other_ids = meta.index[~pdac_mask]
print(f"Total CRISPR cell lines: {len(common_ids)} | PDAC: {len(pdac_ids)} | Other: {len(other_ids)}")

# 1. DOCK5 & DOCK-A / ELMO / RAC1 family dependency across PDAC vs Other
family_genes = ["DOCK5", "DOCK1", "DOCK2", "DOCK3", "DOCK4", "ELMO1", "ELMO2", "ELMO3", "RAC1", "RHOG", "BCAR1", "CRK", "CRKL", "PTK2", "PXN", "ITGB1", "ITGAV", "FERMT2", "TLN1", "YAP1", "WWTR1", "KRAS"]
fam_rows = []
for g in family_genes:
    if g not in crispr.columns:
        continue
    p_vals = crispr.loc[pdac_ids, g].dropna()
    o_vals = crispr.loc[other_ids, g].dropna()
    u_stat, p_mwu = stats.mannwhitneyu(p_vals, o_vals, alternative="two-sided")
    fam_rows.append({
        "gene": g,
        "pdac_n": len(p_vals),
        "pdac_mean": float(p_vals.mean()),
        "pdac_median": float(p_vals.median()),
        "pdac_pct_dep_lt_neg05": float((p_vals < -0.5).mean() * 100),
        "pdac_pct_dep_lt_neg03": float((p_vals < -0.3).mean() * 100),
        "other_n": len(o_vals),
        "other_mean": float(o_vals.mean()),
        "other_median": float(o_vals.median()),
        "other_pct_dep_lt_neg05": float((o_vals < -0.5).mean() * 100),
        "diff_mean": float(p_vals.mean() - o_vals.mean()),
        "mwu_p": float(p_mwu),
    })
fam_df = pd.DataFrame(fam_rows)
fam_df.to_csv(f"{OUT}/dock5_family_crispr_pdac_vs_other.csv", index=False)
print("\n=== DOCK5 & PATHWAY FAMILY IN PDAC vs OTHER ===")
print(fam_df[["gene", "pdac_mean", "pdac_pct_dep_lt_neg05", "other_mean", "other_pct_dep_lt_neg05", "diff_mean", "mwu_p"]].to_string(index=False))

# 2. DOCK5 dependency by OncotreePrimaryDisease (n >= 10)
lin_rows = []
for dis, grp in meta.groupby("OncotreePrimaryDisease"):
    vals = crispr.loc[grp.index, "DOCK5"].dropna()
    if len(vals) >= 10:
        lin_rows.append({
            "disease": dis,
            "lineage": grp["OncotreeLineage"].mode().iloc[0] if len(grp["OncotreeLineage"].dropna()) else "",
            "n": len(vals),
            "mean_chronos": float(vals.mean()),
            "median_chronos": float(vals.median()),
            "pct_lt_neg05": float((vals < -0.5).mean() * 100),
            "pct_lt_neg03": float((vals < -0.3).mean() * 100),
            "min_chronos": float(vals.min()),
        })
lin_df = pd.DataFrame(lin_rows).sort_values("mean_chronos")
lin_df.to_csv(f"{OUT}/dock5_by_cancer_type.csv", index=False)
print("\n=== TOP 15 CANCER TYPES BY DOCK5 DEPENDENCY (n>=10) ===")
print(lin_df.head(15).to_string(index=False))

# 3. Co-dependency analysis (Pan-cancer AND PDAC-only)
def fast_corr_df(mat, target_series):
    # Pearson & Spearman on valid rows
    valid = target_series.dropna().index
    y = target_series.loc[valid].values
    X = mat.loc[valid].values
    cols = mat.columns.tolist()
    # Pearson vectorized
    yc = y - y.mean()
    ynorm = np.sqrt(np.sum(yc ** 2))
    Xm = np.nanmean(X, axis=0)
    Xc = X - Xm
    Xc_zero = np.where(np.isnan(Xc), 0.0, Xc)
    xnorm = np.sqrt(np.sum(Xc_zero ** 2, axis=0))
    r = (Xc_zero.T @ yc) / (xnorm * ynorm + 1e-12)
    n_eff = np.sum(~np.isnan(X), axis=0)
    t_stat = r * np.sqrt(np.maximum(n_eff - 2, 1) / np.maximum(1 - r ** 2, 1e-12))
    p = 2 * stats.t.sf(np.abs(t_stat), df=np.maximum(n_eff - 2, 1))
    res = pd.DataFrame({"gene": cols, "n": n_eff, "pearson_r": r, "p": p})
    res = res[res["n"] >= 20].copy()
    res["fdr"] = fdr_bh(res["p"].values)
    return res.sort_values("pearson_r", ascending=False)

codep_pan = fast_corr_df(crispr, crispr["DOCK5"])
codep_pan = codep_pan[codep_pan["gene"] != "DOCK5"]
codep_pan.to_csv(f"{OUT}/dock5_codependencies_pancancer.csv", index=False)

codep_pdac = fast_corr_df(crispr.loc[pdac_ids], crispr.loc[pdac_ids, "DOCK5"])
codep_pdac = codep_pdac[codep_pdac["gene"] != "DOCK5"]
codep_pdac.to_csv(f"{OUT}/dock5_codependencies_pdac.csv", index=False)

print("\n=== TOP 20 PAN-CANCER CO-DEPENDENCIES WITH DOCK5 ===")
print(codep_pan.head(20).to_string(index=False))
print("\n=== TOP 10 NEGATIVE PAN-CANCER CO-DEPENDENCIES WITH DOCK5 ===")
print(codep_pan.tail(10).to_string(index=False))
print("\n=== TOP 15 PDAC-ONLY CO-DEPENDENCIES WITH DOCK5 ===")
print(codep_pdac.head(15).to_string(index=False))

# 4. Expression Biomarker Analysis
print("\nLoading OmicsExpressionProteinCodingGenesTPMLogp1.csv...")
expr = pd.read_csv(f"{DATA}/OmicsExpressionProteinCodingGenesTPMLogp1.csv", index_col=0)
expr.columns = [c.split(" (")[0] for c in expr.columns]
expr_common = crispr.index.intersection(expr.index)
expr_pdac = pdac_ids.intersection(expr.index)

expr_corr_pan = fast_corr_df(expr.loc[expr_common], crispr.loc[expr_common, "DOCK5"])
expr_corr_pan.to_csv(f"{OUT}/dock5_expr_biomarkers_pancancer.csv", index=False)

expr_corr_pdac = fast_corr_df(expr.loc[expr_pdac], crispr.loc[expr_pdac, "DOCK5"])
expr_corr_pdac.to_csv(f"{OUT}/dock5_expr_biomarkers_pdac.csv", index=False)

print("\n=== TOP 15 EXPRESSION BIOMARKERS FOR DOCK5 DEPENDENCY (PAN-CANCER, neg r = higher expr -> more dependent) ===")
print(expr_corr_pan.tail(15).iloc[::-1].to_string(index=False))
print("\n=== TOP 15 EXPRESSION BIOMARKERS FOR DOCK5 RESISTANCE (PAN-CANCER, pos r = higher expr -> LESS dependent / buffering!) ===")
print(expr_corr_pan.head(15).to_string(index=False))

print("\n=== TOP 15 EXPRESSION BIOMARKERS FOR DOCK5 DEPENDENCY (PDAC, neg r = higher expr -> more dependent) ===")
print(expr_corr_pdac.tail(15).iloc[::-1].to_string(index=False))
print("\n=== TOP 15 EXPRESSION BIOMARKERS FOR DOCK5 RESISTANCE (PDAC, pos r = higher expr -> LESS dependent / buffering!) ===")
print(expr_corr_pdac.head(15).to_string(index=False))

# Targeted hypothesis tests: DOCK1/2/3/4/5, ELMO1/2/3, RAC1, Classical vs Basal-like (Moffitt)
moffitt_classical = ["TFF1", "TFF2", "TFF3", "AGR2", "GATA6", "FOXA2", "HNF1A", "CEACAM6", "MUC13", "LYZ", "LGALS4", "CDH1", "EPCAM"]
moffitt_basal = ["KRT17", "KRT5", "KRT6A", "S100A2", "VIM", "ZEB1", "SNAI2", "CDH2", "ITGA3", "LAMC2", "KRT14", "TP63"]

cl_genes = [g for g in moffitt_classical if g in expr.columns]
ba_genes = [g for g in moffitt_basal if g in expr.columns]

# Z-score Moffitt signatures within PDAC
expr_pdac_df = expr.loc[expr_pdac]
z_pdac = (expr_pdac_df - expr_pdac_df.mean()) / (expr_pdac_df.std() + 1e-9)
classical_score = z_pdac[cl_genes].mean(axis=1)
basal_score = z_pdac[ba_genes].mean(axis=1)
moffitt_diff = classical_score - basal_score

dock5_pdac = crispr.loc[expr_pdac, "DOCK5"]
r_cl, p_cl = stats.spearmanr(classical_score, dock5_pdac)
r_ba, p_ba = stats.spearmanr(basal_score, dock5_pdac)
r_md, p_md = stats.spearmanr(moffitt_diff, dock5_pdac)
print(f"\n=== MOFFITT SUBTYPE vs DOCK5 DEPENDENCY IN PDAC (n={len(expr_pdac)}) ===")
print(f"Classical score vs DOCK5 Chronos: rho={r_cl:.3f}, p={p_cl:.4g}")
print(f"Basal-like score vs DOCK5 Chronos: rho={r_ba:.3f}, p={p_ba:.4g}")
print(f"Classical-minus-Basal vs DOCK5 Chronos: rho={r_md:.3f}, p={p_md:.4g}")

# Targeted paralog & complex genes correlation (Spearman) in PDAC & Pan-cancer
hyp_genes = ["DOCK5", "DOCK1", "DOCK2", "DOCK3", "DOCK4", "ELMO1", "ELMO2", "ELMO3", "RAC1", "RHOG", "CDH1", "VIM", "GATA6", "KRT17", "BCAR1", "PTK2", "ITGB1", "YAP1", "WWTR1"]
hyp_rows = []
for g in hyp_genes:
    if g not in expr.columns:
        continue
    rp, pp = stats.spearmanr(expr.loc[expr_pdac, g], crispr.loc[expr_pdac, "DOCK5"], nan_policy="omit")
    rall, pall = stats.spearmanr(expr.loc[expr_common, g], crispr.loc[expr_common, "DOCK5"], nan_policy="omit")
    hyp_rows.append({
        "gene": g,
        "pdac_spearman_r": float(rp), "pdac_p": float(pp),
        "pancan_spearman_r": float(rall), "pancan_p": float(pall),
        "pdac_mean_expr": float(expr.loc[expr_pdac, g].mean()),
        "other_mean_expr": float(expr.loc[expr_common.difference(expr_pdac), g].mean()),
    })
hyp_df = pd.DataFrame(hyp_rows)
hyp_df.to_csv(f"{OUT}/dock5_hypothesis_biomarkers.csv", index=False)
print("\n=== HYPOTHESIS BIOMARKERS (PARALOGS, COMPLEX, EMT) ===")
print(hyp_df.to_string(index=False))

# Check DOCK1/DOCK5 ratio and DOCK1-low vs DOCK1-high split in PDAC and pan-cancer!
d1_med_pdac = expr.loc[expr_pdac, "DOCK1"].median()
d1_low_p = crispr.loc[expr_pdac[expr.loc[expr_pdac, "DOCK1"] <= d1_med_pdac], "DOCK5"]
d1_hi_p = crispr.loc[expr_pdac[expr.loc[expr_pdac, "DOCK1"] > d1_med_pdac], "DOCK5"]
_, p_d1_split = stats.mannwhitneyu(d1_low_p, d1_hi_p)
print(f"\nPDAC DOCK1-low (n={len(d1_low_p)}): DOCK5 mean={d1_low_p.mean():.3f}, pct<-0.5={(d1_low_p<-0.5).mean()*100:.1f}%")
print(f"PDAC DOCK1-high (n={len(d1_hi_p)}): DOCK5 mean={d1_hi_p.mean():.3f}, pct<-0.5={(d1_hi_p<-0.5).mean()*100:.1f}% | MWU p={p_d1_split:.4g}")

# Save full per-line PDAC table
pdac_table = pd.DataFrame({
    "ModelID": pdac_ids,
    "CellLineName": meta.loc[pdac_ids, "CellLineName"].values,
    "DOCK5_chronos": crispr.loc[pdac_ids, "DOCK5"].values,
    "DOCK1_chronos": crispr.loc[pdac_ids, "DOCK1"].values if "DOCK1" in crispr.columns else np.nan,
    "ELMO2_chronos": crispr.loc[pdac_ids, "ELMO2"].values if "ELMO2" in crispr.columns else np.nan,
    "RAC1_chronos": crispr.loc[pdac_ids, "RAC1"].values if "RAC1" in crispr.columns else np.nan,
    "KRAS_chronos": crispr.loc[pdac_ids, "KRAS"].values if "KRAS" in crispr.columns else np.nan,
}).set_index("ModelID")
for g in ["DOCK5", "DOCK1", "DOCK2", "ELMO1", "ELMO2", "ELMO3", "RAC1", "CDH1", "VIM", "GATA6", "KRT17"]:
    if g in expr.columns:
        pdac_table[f"{g}_expr"] = expr[g].reindex(pdac_ids)
pdac_table["moffitt_classical"] = classical_score.reindex(pdac_ids)
pdac_table["moffitt_basal"] = basal_score.reindex(pdac_ids)
pdac_table["moffitt_subtype"] = np.where(moffitt_diff.reindex(pdac_ids) >= 0, "Classical", "Basal-like")

# 5. Mutations in PDAC vs DOCK5 dependency
print("\nChecking somatic mutations in PDAC...")
mut_hot = pd.read_csv(f"{DATA}/OmicsSomaticMutationsMatrixHotspot.csv", index_col=0)
mut_hot.columns = [c.split(" (")[0] for c in mut_hot.columns]
mut_dam = pd.read_csv(f"{DATA}/OmicsSomaticMutationsMatrixDamaging.csv", index_col=0)
mut_dam.columns = [c.split(" (")[0] for c in mut_dam.columns]

for g in ["KRAS", "TP53", "CDKN2A", "SMAD4", "RNF43", "ARID1A", "PIK3CA", "GNAS"]:
    if g in mut_hot.columns or g in mut_dam.columns:
        m = pd.Series(0, index=pdac_ids)
        if g in mut_hot.columns:
            m = m | (mut_hot[g].reindex(pdac_ids).fillna(0) > 0).astype(int)
        if g in mut_dam.columns:
            m = m | (mut_dam[g].reindex(pdac_ids).fillna(0) > 0).astype(int)
        pdac_table[f"{g}_mut"] = m
        v1 = pdac_table.loc[m == 1, "DOCK5_chronos"].dropna()
        v0 = pdac_table.loc[m == 0, "DOCK5_chronos"].dropna()
        if len(v1) >= 3 and len(v0) >= 3:
            _, pm = stats.mannwhitneyu(v1, v0)
            print(f"  {g} mut (n={len(v1)}, mean={v1.mean():.3f}) vs WT (n={len(v0)}, mean={v0.mean():.3f}) | MWU p={pm:.4g}")

pdac_table.sort_values("DOCK5_chronos").to_csv(f"{OUT}/pdac_cell_lines_dock5_full.csv")

# 6. PRISM 24Q2 & GDSC1/GDSC2 drug response associations with DOCK5 dependency
print("\nChecking PRISM 24Q2 drug correlations with DOCK5 dependency...")
prism_mat = pd.read_csv(f"{DATA}/PRISM_24Q2_Extended_Primary_Data_Matrix.csv", index_col=0)
prism_comp = pd.read_csv(f"{DATA}/PRISM_24Q2_Extended_Primary_Compound_List.csv")
# PRISM matrix rows = drugs (or cell lines? check shape)
print(f"PRISM matrix shape: {prism_mat.shape}, index[:3]={list(prism_mat.index[:3])}, cols[:3]={list(prism_mat.columns[:3])}")
if str(prism_mat.columns[0]).startswith("ACH-"):
    prism_mat = prism_mat.T
prism_pdac = pdac_ids.intersection(prism_mat.index)
prism_pan = crispr.index.intersection(prism_mat.index)
print(f"PRISM overlap: PDAC={len(prism_pdac)}, Pan-cancer={len(prism_pan)}")

# Correlate in PDAC and Pan-cancer
# Lower PRISM LFC = more cell killing; lower DOCK5 Chronos = more DOCK5 dependent
# So POSITIVE r means DOCK5-dependent cells are MORE sensitive to the drug!
prism_corr_pdac = fast_corr_df(prism_mat.loc[prism_pdac], crispr.loc[prism_pdac, "DOCK5"])
prism_corr_pan = fast_corr_df(prism_mat.loc[prism_pan], crispr.loc[prism_pan, "DOCK5"])

# Map drug metadata
meta_cols = [c for c in ["IDs", "Drug.Name", "MOA", "repurposing_target", "broad_id", "name", "moa", "target"] if c in prism_comp.columns]
id_col = "IDs" if "IDs" in prism_comp.columns else prism_comp.columns[0]
comp_lookup = prism_comp.drop_duplicates(subset=[id_col]).set_index(id_col)
for df_p, fname in [(prism_corr_pdac, "dock5_prism_pdac.csv"), (prism_corr_pan, "dock5_prism_pancancer.csv")]:
    df_p = df_p.rename(columns={"gene": "drug_id"})
    for mc in meta_cols:
        if mc != id_col:
            df_p[mc] = df_p["drug_id"].map(comp_lookup[mc])
    df_p.to_csv(f"{OUT}/{fname}", index=False)

print("\n=== TOP 10 PRISM DRUGS KILLING DOCK5-DEPENDENT CELLS (PDAC, positive r) ===")
p_pdac_read = pd.read_csv(f"{OUT}/dock5_prism_pdac.csv")
print(p_pdac_read.head(10).to_string(index=False))
print("\n=== TOP 10 PRISM DRUGS KILLING DOCK5-DEPENDENT CELLS (PAN-CANCER, positive r) ===")
p_pan_read = pd.read_csv(f"{OUT}/dock5_prism_pancancer.csv")
print(p_pan_read.head(10).to_string(index=False))

# 7. HPA Normal Tissue Expression (DOCK5, DOCK1, DOCK2, ELMO1, ELMO2, RAC1)
print("\nExtracting HPA normal tissue expression...")
with zipfile.ZipFile(f"{DATA}/rna_tissue_consensus.tsv.zip") as zf:
    tsv_name = zf.namelist()[0]
    hpa = pd.read_csv(zf.open(tsv_name), sep="\t")
hpa_sub = hpa[hpa["Gene name"].isin(["DOCK5", "DOCK1", "DOCK2", "ELMO1", "ELMO2", "ELMO3", "RAC1"])]
hpa_piv = hpa_sub.pivot_table(index="Tissue", columns="Gene name", values="nTPM", aggfunc="mean")
hpa_piv.sort_values("DOCK5", ascending=False).to_csv(f"{OUT}/hpa_normal_tissues_dock5_family.csv")
print("\n=== TOP 15 NORMAL TISSUES BY DOCK5 nTPM ===")
print(hpa_piv.sort_values("DOCK5", ascending=False).head(15).to_string())
print("\n=== PANCREAS & VITAL ORGANS nTPM ===")
vital = ["pancreas", "heart muscle", "liver", "kidney", "lung", "cerebral cortex", "bone marrow", "spleen", "small intestine", "colon"]
print(hpa_piv.loc[[t for t in vital if t in hpa_piv.index]].to_string())
print("\nDONE 01_dock5_depmap_deep_dive.py")
