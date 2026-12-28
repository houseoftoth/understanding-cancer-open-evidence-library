#!/usr/bin/env python3
import os
import warnings
warnings.filterwarnings("ignore")

import numpy as np
import pandas as pd
from scipy import stats

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA = os.environ.get("CANCER_DATA_DIR", os.path.join(ROOT, "data"))
SANGER_DIR = os.environ.get("SANGER_DATA_DIR", DATA)
OUT = os.path.join(ROOT, "results")
os.makedirs(OUT, exist_ok=True)

print("1. Loading datasets...")
model = pd.read_csv(os.path.join(DATA, "Model.csv"))
crispr = pd.read_csv(os.path.join(DATA, "CRISPRGeneEffect.csv"), index_col=0)
expr = pd.read_csv(os.path.join(DATA, "OmicsExpressionProteinCodingGenesTPMLogp1.csv"), index_col=0)
score = pd.read_csv(os.path.join(SANGER_DIR, "Score_gene_dependency.csv"), index_col=0)
common1 = set(pd.read_csv(os.path.join(DATA, "CRISPRInferredCommonEssentials.csv"))["Essentials"].astype(str))
common2 = set(pd.read_csv(os.path.join(DATA, "AchillesCommonEssentialControls.csv"))["Gene"].astype(str))
common_ess_raw = common1 | common2
common_ess_sym = {g.split(" (")[0].strip() for g in common_ess_raw}

# Clean gene column names to symbols
def clean_cols(df):
    mapping = {c: c.split(" (")[0].strip() for c in df.columns}
    df = df.rename(columns=mapping)
    # drop duplicate symbols keeping first
    return df.loc[:, ~df.columns.duplicated()]

crispr = clean_cols(crispr)
expr = clean_cols(expr)
score = clean_cols(score)

# Map ModelID -> OncotreeLineage
model_map = model.set_index("ModelID")[["CellLineName", "OncotreeLineage", "OncotreePrimaryDisease", "OncotreeSubtype", "PrimaryOrMetastasis"]]
common_models = crispr.index.intersection(model_map.index)
crispr = crispr.loc[common_models]
meta = model_map.loc[common_models].copy()

print(f"   DepMap CRISPR: {crispr.shape[0]} cell lines x {crispr.shape[1]} genes")
print(f"   Sanger Score:  {score.shape[0]} cell lines x {score.shape[1]} genes (overlap={len(crispr.index.intersection(score.index))})")
print(f"   Expression:    {expr.shape[0]} cell lines x {expr.shape[1]} genes (overlap={len(crispr.index.intersection(expr.index))})")

# Major lineages (>= 15 cell lines in CRISPR)
lin_counts = meta["OncotreeLineage"].value_counts()
major_lineages = lin_counts[lin_counts >= 15].index.tolist()
solid_exclude = {"Lymphoid", "Myeloid", "Normal", "Fibroblast", "Other"}
solid_major = [l for l in major_lineages if l not in solid_exclude]
print(f"   Major lineages (>=15 lines): {len(major_lineages)} total, {len(solid_major)} solid tumor lineages")

# Load HPA normal tissue expression
hpa = pd.read_csv(os.path.join(DATA, "rna_tissue_consensus.tsv.zip"), sep="\t")
hpa_piv = hpa.pivot_table(index="Gene name", columns="Tissue", values="nTPM", aggfunc="max")
vital_tissues = [t for t in ["cerebral cortex", "heart muscle", "liver", "kidney", "lung", "bone marrow"] if t in hpa_piv.columns]
hpa_summary = pd.DataFrame(index=hpa_piv.index)
hpa_summary["hpa_max_vital_ntpm"] = hpa_piv[vital_tissues].max(axis=1)
hpa_summary["hpa_brain_ntpm"] = hpa_piv["cerebral cortex"] if "cerebral cortex" in hpa_piv.columns else np.nan
hpa_summary["hpa_heart_ntpm"] = hpa_piv["heart muscle"] if "heart muscle" in hpa_piv.columns else np.nan
hpa_summary["hpa_marrow_ntpm"] = hpa_piv["bone marrow"] if "bone marrow" in hpa_piv.columns else np.nan
hpa_summary["hpa_liver_ntpm"] = hpa_piv["liver"] if "liver" in hpa_piv.columns else np.nan
hpa_summary["hpa_median_all_ntpm"] = hpa_piv.median(axis=1)
hpa_summary["hpa_max_all_ntpm"] = hpa_piv.max(axis=1)
hpa_summary["hpa_max_tissue"] = hpa_piv.idxmax(axis=1)

# ==============================================================================
# AXIS A: UNBIASED PAN-CANCER SELECTIVE VULNERABILITIES (NON-COMMON-ESSENTIAL)
# ==============================================================================
print("\n2. Running Axis A: Pan-Cancer Selective Vulnerabilities...")
vals = crispr.values
genes = crispr.columns.to_numpy()

is_common = np.array([g in common_ess_sym for g in genes])
n_valid = np.sum(~np.isnan(vals), axis=0)
frac_lt_05 = np.nansum(vals < -0.5, axis=0) / np.maximum(n_valid, 1)
frac_lt_075 = np.nansum(vals < -0.75, axis=0) / np.maximum(n_valid, 1)
frac_lt_10 = np.nansum(vals < -1.0, axis=0) / np.maximum(n_valid, 1)
mean_eff = np.nanmean(vals, axis=0)
med_eff = np.nanmedian(vals, axis=0)
std_eff = np.nanstd(vals, axis=0)
q10_eff = np.nanpercentile(vals, 10, axis=0)
q90_eff = np.nanpercentile(vals, 90, axis=0)
skew_eff = stats.skew(vals, axis=0, nan_policy="omit")

# Lineage breadth across major lineages
lin_fracs = {}
for lin in major_lineages:
    idx = (meta["OncotreeLineage"] == lin).values
    sub = vals[idx]
    nv = np.sum(~np.isnan(sub), axis=0)
    lin_fracs[lin] = np.nansum(sub < -0.5, axis=0) / np.maximum(nv, 1)

lin_mat = np.vstack([lin_fracs[l] for l in major_lineages]) # (n_lin, n_genes)
n_lin_ge20 = np.sum(lin_mat >= 0.20, axis=0)
n_lin_ge15 = np.sum(lin_mat >= 0.15, axis=0)
n_lin_ge10 = np.sum(lin_mat >= 0.10, axis=0)

solid_mat = np.vstack([lin_fracs[l] for l in solid_major])
n_solid_ge20 = np.sum(solid_mat >= 0.20, axis=0)
n_solid_ge10 = np.sum(solid_mat >= 0.10, axis=0)

# Sanger Score replication
ov_models = crispr.index.intersection(score.index)
ov_genes = crispr.columns.intersection(score.columns)
score_sub = score.loc[ov_models]
score_frac_gt05 = pd.Series(
    np.nansum(score_sub.values > 0.5, axis=0) / np.maximum(np.sum(~np.isnan(score_sub.values), axis=0), 1),
    index=score_sub.columns
)

axisA = pd.DataFrame({
    "gene": genes,
    "is_common_essential": is_common,
    "n_lines": n_valid,
    "frac_dep_05": frac_lt_05,
    "frac_dep_075": frac_lt_075,
    "frac_dep_10": frac_lt_10,
    "mean_effect": mean_eff,
    "median_effect": med_eff,
    "std_effect": std_eff,
    "q10_effect": q10_eff,
    "q90_effect": q90_eff,
    "skew": np.asarray(skew_eff),
    "n_lineages_ge20pct": n_lin_ge20,
    "n_lineages_ge15pct": n_lin_ge15,
    "n_lineages_ge10pct": n_lin_ge10,
    "n_solid_ge20pct": n_solid_ge20,
    "n_solid_ge10pct": n_solid_ge10,
}).set_index("gene")

axisA["sanger_frac_dep_05"] = score_frac_gt05
axisA = axisA.join(hpa_summary, how="left")

# Filter to truly selective pan-cancer genes (NOT common essential, <80% overall, median > -0.45, >=5 lineages at >=10% or >=3 lineages at >=20%)
sel_pan = axisA[
    (~axisA["is_common_essential"]) &
    (axisA["frac_dep_05"] >= 0.08) &
    (axisA["frac_dep_05"] <= 0.80) &
    (axisA["n_lineages_ge10pct"] >= 5)
].copy()

# Compute Sanger correlation for filtered candidates
sanger_r = {}
for g in sel_pan.index:
    if g in score.columns:
        x = crispr.loc[ov_models, g].values
        y = score.loc[ov_models, g].values
        m = ~np.isnan(x) & ~np.isnan(y)
        if m.sum() >= 20:
            # Note: DepMap GeneEffect is negative=dependent, Sanger Score dependency prob is positive=dependent
            r, _ = stats.pearsonr(-x[m], y[m])
            sanger_r[g] = r
sel_pan["sanger_r"] = pd.Series(sanger_r)

sel_pan = sel_pan.sort_values(["n_lineages_ge20pct", "frac_dep_05"], ascending=False)
sel_pan.to_csv(f"{OUT}/axisA_pancancer_selective_dependencies.csv")
print(f"   Axis A selective pan-cancer genes found: {len(sel_pan)}")
print("   Top 25 selective pan-cancer genes (by lineage breadth >=20% & dep rate):")
cols_show = ["frac_dep_05", "frac_dep_075", "median_effect", "std_effect", "n_lineages_ge20pct", "n_solid_ge20pct", "sanger_r", "hpa_max_vital_ntpm", "hpa_median_all_ntpm"]
print(sel_pan[cols_show].head(25).round(3).to_string())

# Also print top selective pan-cancer genes with LOW vital tissue expression (hpa_max_vital_ntpm < 15)
safe_pan = sel_pan[(sel_pan["hpa_max_vital_ntpm"] < 15) & (sel_pan["sanger_r"] > 0.35)].sort_values(["n_lineages_ge15pct", "frac_dep_05"], ascending=False)
safe_pan.to_csv(f"{OUT}/axisA_low_vital_tissue_pancancer.csv")
print(f"\n   Top 20 LOW-VITAL-TISSUE (<15 nTPM) replicated pan-cancer vulnerabilities (n={len(safe_pan)}):")
print(safe_pan[cols_show].head(20).round(3).to_string())

# ==============================================================================
# AXIS B: PAN-CANCER PERSISTER / MESENCHYMAL RECURRENCE-STATE VULNERABILITIES
# ==============================================================================
print("\n3. Running Axis B: Pan-Cancer Persister / Recurrence-State Screen (Lineage-Controlled)...")
ov_ce = crispr.index.intersection(expr.index)
solid_idx = meta.loc[ov_ce, "OncotreeLineage"].isin(solid_major)
solid_models = ov_ce[solid_idx]
solid_meta = meta.loc[solid_models]
solid_expr = expr.loc[solid_models]
solid_crispr = crispr.loc[solid_models]

mes_markers = ["AXL", "VIM", "ZEB1", "ZEB2", "FN1", "CD44", "SERPINE1", "SNAI2", "TWIST1", "LOXL2"]
epi_markers = ["CDH1", "EPCAM", "ESRP1", "CLDN4", "KRT19"]
mes_avail = [g for g in mes_markers if g in solid_expr.columns]
epi_avail = [g for g in epi_markers if g in solid_expr.columns]

z_mes = ((solid_expr[mes_avail] - solid_expr[mes_avail].mean()) / solid_expr[mes_avail].std()).mean(axis=1)
z_epi = ((solid_expr[epi_avail] - solid_expr[epi_avail].mean()) / solid_expr[epi_avail].std()).mean(axis=1)
persister_score = z_mes - z_epi
persister_score.name = "persister_score"

# Save persister scores
ps_df = solid_meta.copy()
ps_df["persister_score"] = persister_score
ps_df["z_mes"] = z_mes
ps_df["z_epi"] = z_epi
ps_df.to_csv(f"{OUT}/solid_tumor_persister_scores.csv")

# Residualize persister_score and all CRISPR genes by OncotreeLineage (within-lineage demeaning)
lin_groups = solid_meta["OncotreeLineage"]
p_resid = persister_score - persister_score.groupby(lin_groups).transform("mean")

# Vectorized lineage-controlled partial correlation across all non-common-essential genes
non_comm_genes = [g for g in solid_crispr.columns if g not in common_ess_sym]
C_sub = solid_crispr[non_comm_genes]
# Demean each gene within each lineage
C_resid = C_sub - C_sub.groupby(lin_groups).transform("mean")

p_arr = p_resid.values[:, None]
C_arr = C_resid.values
valid_mask = ~np.isnan(C_arr)
n_eff = valid_mask.sum(axis=0)

# Centered products
p_masked = np.where(valid_mask, p_arr, 0.0)
c_masked = np.where(valid_mask, C_arr, 0.0)
# Re-center just in case of NaNs
p_mean = p_masked.sum(axis=0) / np.maximum(n_eff, 1)
c_mean = c_masked.sum(axis=0) / np.maximum(n_eff, 1)
dp = np.where(valid_mask, p_arr - p_mean, 0.0)
dc = np.where(valid_mask, C_arr - c_mean, 0.0)
num = (dp * dc).sum(axis=0)
den = np.sqrt((dp**2).sum(axis=0) * (dc**2).sum(axis=0))
r_partial = np.divide(num, den, out=np.zeros_like(num), where=den > 1e-12)

# t-stat and p-value (df = n_eff - n_lineages - 1)
df_deg = np.maximum(n_eff - len(solid_major) - 1, 1)
t_stat = r_partial * np.sqrt(df_deg / np.maximum(1 - r_partial**2, 1e-12))
p_val = 2 * stats.t.sf(np.abs(t_stat), df_deg)

# BH FDR
order = np.argsort(p_val)
ranks = np.empty_like(order)
ranks[order] = np.arange(1, len(p_val) + 1)
q_val = np.minimum(1.0, p_val * len(p_val) / ranks)
# enforce monotonicity
q_sorted = np.minimum.accumulate(q_val[order][::-1])[::-1]
q_val[order] = q_sorted

# Mean gene effect in top 25% persister vs bottom 25% epithelial
hi_p = persister_score >= persister_score.quantile(0.75)
lo_p = persister_score <= persister_score.quantile(0.25)
mean_hi = np.nanmean(C_sub.loc[hi_p].values, axis=0)
mean_lo = np.nanmean(C_sub.loc[lo_p].values, axis=0)
frac_hi_05 = np.nansum(C_sub.loc[hi_p].values < -0.5, axis=0) / np.maximum(np.sum(~np.isnan(C_sub.loc[hi_p].values), axis=0), 1)
frac_lo_05 = np.nansum(C_sub.loc[lo_p].values < -0.5, axis=0) / np.maximum(np.sum(~np.isnan(C_sub.loc[lo_p].values), axis=0), 1)

axisB = pd.DataFrame({
    "gene": non_comm_genes,
    "n_solid": n_eff,
    "r_partial_persister": r_partial,
    "p_val": p_val,
    "q_val": q_val,
    "mean_eff_high_persister": mean_hi,
    "mean_eff_low_persister": mean_lo,
    "delta_eff_hi_minus_lo": mean_hi - mean_lo,
    "frac_dep05_high_persister": frac_hi_05,
    "frac_dep05_low_persister": frac_lo_05,
}).set_index("gene").join(hpa_summary, how="left")

# Count how many solid lineages show negative r < -0.15 for top persister hits
top_persister = axisB[axisB["r_partial_persister"] < -0.15].sort_values("r_partial_persister").head(60).copy()
lin_neg_counts = []
sanger_p_r = []
ov_solid_sanger = solid_models.intersection(score.index)
p_sanger = p_resid.loc[ov_solid_sanger]
for g in top_persister.index:
    cnt = 0
    for lin in solid_major:
        m_lin = (solid_meta["OncotreeLineage"] == lin).values
        x = persister_score.values[m_lin]
        y = solid_crispr[g].values[m_lin]
        ok = ~np.isnan(x) & ~np.isnan(y)
        if ok.sum() >= 10:
            r_l, _ = stats.pearsonr(x[ok], y[ok])
            if r_l < -0.15:
                cnt += 1
    lin_neg_counts.append(cnt)
    if g in score.columns:
        y_s = score.loc[ov_solid_sanger, g]
        y_s_res = y_s - y_s.groupby(solid_meta.loc[ov_solid_sanger, "OncotreeLineage"]).transform("mean")
        ok = ~np.isnan(y_s_res.values) & ~np.isnan(p_sanger.values)
        if ok.sum() >= 30:
            # positive correlation with Sanger dependency probability = more dependent in persister state
            rs, _ = stats.pearsonr(p_sanger.values[ok], y_s_res.values[ok])
            sanger_p_r.append(rs)
        else:
            sanger_p_r.append(np.nan)
    else:
        sanger_p_r.append(np.nan)

top_persister["n_solid_lineages_r_lt_neg015"] = lin_neg_counts
top_persister["sanger_persister_r"] = sanger_p_r
top_persister.to_csv(f"{OUT}/axisB_persister_selective_vulnerabilities.csv")

# Also top epithelial / bulk-state dependencies (r_partial > 0.15 -> more dependent when persister score is LOW)
top_epi = axisB[axisB["r_partial_persister"] > 0.15].sort_values("r_partial_persister", ascending=False).head(60).copy()
top_epi.to_csv(f"{OUT}/axisB_epithelial_bulk_vulnerabilities.csv")

print(f"   Solid tumor lines analyzed: {len(solid_models)} across {len(solid_major)} lineages")
print("   Top 25 PERSISTER-STATE selective vulnerabilities (lineage-controlled, more essential in high-persister cells):")
bcols = ["r_partial_persister", "q_val", "mean_eff_high_persister", "mean_eff_low_persister", "frac_dep05_high_persister", "frac_dep05_low_persister", "n_solid_lineages_r_lt_neg015", "sanger_persister_r", "hpa_max_vital_ntpm"]
print(top_persister[bcols].head(25).round(4).to_string())

print("\n   Top 15 EPITHELIAL/BULK-STATE selective vulnerabilities (complementary to persister state):")
ecols = ["r_partial_persister", "q_val", "mean_eff_high_persister", "mean_eff_low_persister", "frac_dep05_high_persister", "frac_dep05_low_persister", "hpa_max_vital_ntpm"]
print(top_epi[ecols].head(15).round(4).to_string())

print("\nDONE Axis A and Axis B.")
