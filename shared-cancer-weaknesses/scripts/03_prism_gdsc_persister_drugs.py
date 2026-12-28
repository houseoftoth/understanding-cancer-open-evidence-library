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

print("1. Checking HPA normal tissue expression of TARGETS and their BACKUP PARALOGS / BIOMARKERS...")
hpa = pd.read_csv(os.path.join(DATA, "rna_tissue_consensus.tsv.zip"), sep="\t")
hpa_piv = hpa.pivot_table(index="Gene name", columns="Tissue", values="nTPM", aggfunc="max")
vital = [t for t in ["cerebral cortex", "heart muscle", "liver", "kidney", "lung", "bone marrow", "colon", "stomach", "pancreas", "skin"] if t in hpa_piv.columns]

check_genes = ["CDS2", "CDS1", "RPP25L", "RPP25", "UXS1", "UGDH", "STX4", "STX2", "PTDSS1", "PTDSS2", "ITGAV", "PTK2", "FERMT2", "ELMO2", "KLF5", "CYB5B", "CYB5A"]
hpa_tbl = hpa_piv.loc[[g for g in check_genes if g in hpa_piv.index], vital].copy()
hpa_tbl["median_all50"] = hpa_piv.loc[hpa_tbl.index].median(axis=1)
hpa_tbl["min_vital6"] = hpa_piv.loc[hpa_tbl.index, ["cerebral cortex", "heart muscle", "liver", "kidney", "lung", "bone marrow"]].min(axis=1)
hpa_tbl["max_vital6"] = hpa_piv.loc[hpa_tbl.index, ["cerebral cortex", "heart muscle", "liver", "kidney", "lung", "bone marrow"]].max(axis=1)
hpa_tbl.to_csv(f"{OUT}/hpa_targets_and_backup_paralogs.csv")
print(hpa_tbl[["cerebral cortex", "heart muscle", "liver", "kidney", "lung", "bone marrow", "median_all50", "min_vital6", "max_vital6"]].round(1).to_string())

print("\n2. Joining PRISM 24Q2 compound metadata and finding persister-selective drugs...")
prism_mat = pd.read_csv(os.path.join(DATA, "PRISM_24Q2_Extended_Primary_Data_Matrix.csv"), index_col=0)
comp_list = pd.read_csv(os.path.join(DATA, "PRISM_24Q2_Extended_Primary_Compound_List.csv"))
ps_df = pd.read_csv(f"{OUT}/solid_tumor_persister_scores.csv", index_col=0)
expr = pd.read_csv(os.path.join(DATA, "OmicsExpressionProteinCodingGenesTPMLogp1.csv"), index_col=0)
expr = expr.rename(columns={c: c.split(" (")[0].strip() for c in expr.columns})
expr = expr.loc[:, ~expr.columns.duplicated()]

print("   Compound list cols:", list(comp_list.columns))
print("   Sample prism_mat index:", list(prism_mat.index[:5]))

# Find join key in comp_list
join_col = None
for c in comp_list.columns:
    if comp_list[c].astype(str).isin(prism_mat.index[:50].astype(str)).any():
        join_col = c
        break
print("   Matched join_col:", join_col)

# Re-load previously computed prism_persister_selective_drugs.csv or recompute cleanly with names
solid_models = ps_df.index.intersection(prism_mat.columns)
P_sub = prism_mat[solid_models].T
p_pr = ps_df.loc[solid_models, "persister_score"]
lin_pr = ps_df.loc[solid_models, "OncotreeLineage"]
p_pr_res = p_pr - p_pr.groupby(lin_pr).transform("mean")
P_res = P_sub - P_sub.groupby(lin_pr).transform("mean")

pa = p_pr_res.values[:, None]
Da = P_res.values
vm = ~np.isnan(Da)
ne = vm.sum(axis=0)
p_m = np.where(vm, pa, 0.0).sum(axis=0) / np.maximum(ne, 1)
d_m = np.where(vm, Da, 0.0).sum(axis=0) / np.maximum(ne, 1)
dp = np.where(vm, pa - p_m, 0.0)
dd = np.where(vm, Da - d_m, 0.0)
num = (dp * dd).sum(axis=0)
den = np.sqrt((dp**2).sum(axis=0) * (dd**2).sum(axis=0))
r_drug = np.divide(num, den, out=np.zeros_like(num), where=den > 1e-12)
df_d = np.maximum(ne - lin_pr.nunique() - 1, 1)
t_d = r_drug * np.sqrt(df_d / np.maximum(1 - r_drug**2, 1e-12))
p_d = 2 * stats.t.sf(np.abs(t_d), df_d)

hi_pr = p_pr >= p_pr.quantile(0.75)
lo_pr = p_pr <= p_pr.quantile(0.25)
m_hi = np.nanmean(P_sub.loc[hi_pr].values, axis=0)
m_lo = np.nanmean(P_sub.loc[lo_pr].values, axis=0)
frac_kill_hi = np.nansum(P_sub.loc[hi_pr].values < -1.0, axis=0) / np.maximum(np.sum(~np.isnan(P_sub.loc[hi_pr].values), axis=0), 1)
frac_kill_lo = np.nansum(P_sub.loc[lo_pr].values < -1.0, axis=0) / np.maximum(np.sum(~np.isnan(P_sub.loc[lo_pr].values), axis=0), 1)

ddf = pd.DataFrame({
    "treatment_id": P_sub.columns.astype(str),
    "n_solid": ne,
    "r_partial_persister": r_drug,
    "p_val": p_d,
    "mean_lfc_hi": m_hi,
    "mean_lfc_lo": m_lo,
    "delta_lfc": m_hi - m_lo,
    "frac_kill_hi_lfc1": frac_kill_hi,
    "frac_kill_lo_lfc1": frac_kill_lo,
})
if join_col:
    cl = comp_list.copy()
    cl[join_col] = cl[join_col].astype(str)
    ddf = ddf.merge(cl.drop_duplicates(subset=[join_col]), left_on="treatment_id", right_on=join_col, how="left")

ddf_v = ddf[ddf["n_solid"] >= 200].copy()
order = np.argsort(ddf_v["p_val"].values)
ranks = np.empty_like(order)
ranks[order] = np.arange(1, len(order) + 1)
qv = np.minimum(1.0, ddf_v["p_val"].values * len(order) / ranks)
q_sorted = np.minimum.accumulate(qv[order][::-1])[::-1]
qv[order] = q_sorted
ddf_v["q_val"] = qv

# Top persister-killing drugs (r < -0.15 AND mean_lfc_hi < -0.5)
pers_drugs = ddf_v[(ddf_v["r_partial_persister"] < -0.15) & (ddf_v["mean_lfc_hi"] < -0.5)].sort_values("r_partial_persister")
pers_drugs.to_csv(f"{OUT}/prism_persister_selective_drugs_named.csv", index=False)

show_cols = [c for c in ["Drug.Name", "name", "MOA", "moa", "Target", "target", "r_partial_persister", "q_val", "mean_lfc_hi", "mean_lfc_lo", "frac_kill_hi_lfc1", "frac_kill_lo_lfc1", "n_solid"] if c in pers_drugs.columns]
print(f"\n   Top 25 PRISM 24Q2 Persister-Selective Killing Drugs (n={len(pers_drugs)} hits at r<-0.15 & LFC<-0.5):")
print(pers_drugs[show_cols].head(25).round(3).to_string(index=False))

# Check top PRISM drugs correlating with CDS1-low, RPP25-low, UGDH-high, STX2-low
name_col = next((c for c in ["Drug.Name", "name", "Compound"] if c in ddf.columns), "treatment_id")
moa_col = next((c for c in ["MOA", "moa"] if c in ddf.columns), None)
id_to_name = ddf.set_index("treatment_id")[name_col].to_dict()
id_to_moa = ddf.set_index("treatment_id")[moa_col].to_dict() if moa_col else {}

print("\n3. Checking PRISM 24Q2 for ANY existing drug matching CDS1-low, RPP25-low, UGDH-high, STX2-low...")
ov_ep = solid_models.intersection(expr.index)
P_ep = prism_mat[ov_ep].T
for tg, bg, dirn in [("CDS2", "CDS1", "LOW"), ("RPP25L", "RPP25", "LOW"), ("UXS1", "UGDH", "HIGH"), ("STX4", "STX2", "LOW")]:
    bv = expr.loc[ov_ep, bg].values
    # vectorized correlation
    vm2 = ~np.isnan(P_ep.values) & ~np.isnan(bv[:, None])
    n2 = vm2.sum(axis=0)
    b_m = np.where(vm2, bv[:, None], 0.0).sum(axis=0) / np.maximum(n2, 1)
    d_m2 = np.where(vm2, P_ep.values, 0.0).sum(axis=0) / np.maximum(n2, 1)
    db = np.where(vm2, bv[:, None] - b_m, 0.0)
    dd2 = np.where(vm2, P_ep.values - d_m2, 0.0)
    r2 = np.divide((db * dd2).sum(axis=0), np.sqrt((db**2).sum(axis=0) * (dd2**2).sum(axis=0)), out=np.zeros(P_ep.shape[1]), where=(n2 >= 150))
    # filter n2 >= 150
    valid_i = np.where(n2 >= 150)[0]
    if dirn == "LOW":
        top_i = valid_i[np.argsort(r2[valid_i])[::-1][:5]]
    else:
        top_i = valid_i[np.argsort(r2[valid_i])[:5]]
    print(f"   {tg} (biomarker {bg} {dirn}):")
    for idx in top_i:
        tid = str(P_ep.columns[idx])
        print(f"      {id_to_name.get(tid, tid)} ({id_to_moa.get(tid, '')}): r={r2[idx]:.3f}, mean_lfc={d_m2[idx]:.2f}")

# ==============================================================================
# PART 4: INDEPENDENT GDSC2 DRUG VALIDATION FOR PERSISTER-SELECTIVE DRUGS
# ==============================================================================
print("\n4. Independent GDSC2 drug validation against Pan-Cancer Persister State...")
gdsc2 = pd.read_excel(os.path.join(DATA, "GDSC2_fitted_dose_response.xlsx"), usecols=["CELL_LINE_NAME", "SANGER_MODEL_ID", "DRUG_NAME", "PUTATIVE_TARGET", "PATHWAY_NAME", "LN_IC50", "AUC"])
model_full = pd.read_csv(os.path.join(DATA, "Model.csv"))
# Map SangerModelID -> ModelID
sanger_to_ach = model_full.dropna(subset=["SangerModelID"]).set_index("SangerModelID")["ModelID"].to_dict()
gdsc2["ModelID"] = gdsc2["SANGER_MODEL_ID"].map(sanger_to_ach)
gdsc2 = gdsc2.dropna(subset=["ModelID"])
gdsc2 = gdsc2[gdsc2["ModelID"].isin(ps_df.index)].copy()
gdsc2["persister_score"] = gdsc2["ModelID"].map(ps_df["persister_score"])
gdsc2["lineage"] = gdsc2["ModelID"].map(ps_df["OncotreeLineage"])

# Demean within lineage per drug
g_rows = []
for dname, grp in gdsc2.groupby("DRUG_NAME"):
    grp = grp.groupby(["ModelID", "lineage", "persister_score"], as_index=False)["LN_IC50"].mean()
    if len(grp) < 100:
        continue
    p_r = grp["persister_score"] - grp.groupby("lineage")["persister_score"].transform("mean")
    ic_r = grp["LN_IC50"] - grp.groupby("lineage")["LN_IC50"].transform("mean")
    r_g, p_g = stats.pearsonr(p_r, ic_r)
    hi_g = grp["persister_score"] >= grp["persister_score"].quantile(0.75)
    lo_g = grp["persister_score"] <= grp["persister_score"].quantile(0.25)
    g_rows.append({
        "drug_name": dname,
        "target": gdsc2.loc[gdsc2["DRUG_NAME"] == dname, "PUTATIVE_TARGET"].iloc[0],
        "pathway": gdsc2.loc[gdsc2["DRUG_NAME"] == dname, "PATHWAY_NAME"].iloc[0],
        "n_solid": len(grp),
        "r_partial_persister": r_g,
        "p_val": p_g,
        "mean_lnIC50_hi": grp.loc[hi_g, "LN_IC50"].mean(),
        "mean_lnIC50_lo": grp.loc[lo_g, "LN_IC50"].mean(),
        "delta_lnIC50": grp.loc[hi_g, "LN_IC50"].mean() - grp.loc[lo_g, "LN_IC50"].mean(),
    })

gdf = pd.DataFrame(g_rows).sort_values("r_partial_persister")
gdf.to_csv(f"{OUT}/gdsc2_persister_selective_drugs.csv", index=False)
print(f"   GDSC2 drugs tested (n>=100 solid lines): {len(gdf)}")
print("   Top 20 GDSC2 drugs that selectively KILL high-persister cells (negative r = lower IC50 in persisters):")
print(gdf.head(20).round(3).to_string(index=False))

print("\nDONE Script 03.")
