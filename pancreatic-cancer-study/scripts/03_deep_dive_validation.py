#!/usr/bin/env python3
"""
Step 3: Deep-dive validation of candidate vulnerabilities, druggable targets,
biomarker-defined subgroups (VPS4A/VPS4B, FZD5/RNF43, MTAP/PRMT5, CDK6/CDKN2A,
RAF1+MEK/KRAS), mechanism check for Belizatinib & EphB4_9721, and PRISM-vs-GDSC
cross-platform concordance.
"""
import os, json
import numpy as np
import pandas as pd
from scipy import stats

DATA = "/workspace/pdac-study/data"
OUT = "/workspace/pdac-study/results"

models = pd.read_csv(f"{DATA}/Model.csv")
pdac_meta = pd.read_csv(f"{OUT}/pdac_cell_lines_metadata.csv", index_col=0)
pdac_ids = list(pdac_meta.index)

crispr = pd.read_csv(f"{DATA}/CRISPRGeneEffect.csv", index_col=0)
crispr.columns = [c.split(" (")[0].strip() for c in crispr.columns]
expr = pd.read_csv(f"{DATA}/OmicsExpressionProteinCodingGenesTPMLogp1.csv", index_col=0)
expr.columns = [c.split(" (")[0].strip() for c in expr.columns]

prism_mat = pd.read_csv(f"{DATA}/PRISM_24Q2_Extended_Primary_Data_Matrix.csv", index_col=0).T
prism_comp = pd.read_csv(f"{DATA}/PRISM_24Q2_Extended_Primary_Compound_List.csv")
prism_res = pd.read_csv(f"{OUT}/prism_24q2_pdac_all.csv")
gdsc1_res = pd.read_csv(f"{OUT}/gdsc1_pdac_all.csv")
gdsc2_res = pd.read_csv(f"{OUT}/gdsc2_pdac_all.csv")
hpa = pd.read_csv(f"{OUT}/hpa_normal_tissue_safety.csv", index_col=0)

print("=== 1. Cross-Platform Drug Validation: PRISM 24Q2 vs GDSC1 & GDSC2 ===")
def norm_name(s):
    return "".join(ch for ch in str(s).lower() if ch.isalnum())

p_map = prism_res.dropna(subset=["Drug.Name"]).copy()
p_map["norm"] = p_map["Drug.Name"].map(norm_name)
p_best = p_map.sort_values("p_welch").drop_duplicates("norm")

for label, gdf in [("GDSC1", gdsc1_res), ("GDSC2", gdsc2_res)]:
    g_map = gdf.dropna(subset=["DRUG_NAME"]).copy()
    g_map["norm"] = g_map["DRUG_NAME"].map(norm_name)
    g_best = g_map.sort_values("p_welch").drop_duplicates("norm")
    m = p_best.merge(g_best, on="norm", suffixes=("_prism", "_gdsc"))
    r_p, p_p = stats.pearsonr(m["delta_lfc"], m["delta_lnIC50"])
    r_s, p_s = stats.spearmanr(m["delta_lfc"], m["delta_lnIC50"])
    print(f"PRISM vs {label}: n={len(m)} shared drugs | Pearson r={r_p:.3f} (p={p_p:.2e}) | Spearman rho={r_s:.3f} (p={p_s:.2e})")
    both_sel = m[(m["delta_lfc"] < -0.3) & (m["delta_lnIC50"] < -0.4) & (m["p_welch_prism"] < 0.05) & (m["p_welch_gdsc"] < 0.05)]
    print(f"  Drugs selectively active in PDAC in BOTH PRISM & {label} (n={len(both_sel)}):")
    print(both_sel[["Drug.Name", "MOA", "delta_lfc", "fdr_welch_prism", "delta_lnIC50", "fdr_welch_gdsc"]].sort_values("delta_lnIC50").to_string(index=False))

print("\n=== 2. Mechanism Check: What drives Belizatinib (PRISM) & EphB4_9721 (GDSC1)? ===")
beli_id = prism_res[prism_res["Drug.Name"] == "BELIZATINIB"]["IDs"].iloc[0]
beli_vec = prism_mat[beli_id].dropna()
common_cl = sorted(set(beli_vec.index) & set(expr.index))
# Correlate Belizatinib sensitivity (lower LFC = more sensitive) with gene expression & CRISPR
corrs_expr = expr.loc[common_cl].corrwith(beli_vec.loc[common_cl]).dropna().sort_values()
print("Belizatinib top 8 NEGATIVE expression correlations (higher expr -> MORE sensitive):")
print(corrs_expr.head(8).round(3).to_string())
common_cr = sorted(set(beli_vec.index) & set(crispr.index))
corrs_cr = crispr.loc[common_cr].corrwith(beli_vec.loc[common_cr]).dropna().sort_values(ascending=False)
print("Belizatinib top 8 POSITIVE CRISPR correlations (more dependent -> MORE sensitive):")
print(corrs_cr.head(8).round(3).to_string())

# Also check Belizatinib in PDAC vs non-PDAC for ALK/NTRK1/2/3 expression
print("PDAC median expression of ALK, NTRK1, NTRK2, NTRK3, EGFR, EPHB4:")
for g in ["ALK", "NTRK1", "NTRK2", "NTRK3", "EGFR", "EPHB4", "CDK6", "RAF1", "FZD5", "VPS4A", "VPS4B", "RAB10", "DOCK5", "EFR3A"]:
    if g in expr.columns:
        p_med = expr.loc[expr.index.isin(pdac_ids), g].median()
        o_med = expr.loc[~expr.index.isin(pdac_ids), g].median()
        print(f"  {g:8s}: PDAC median={p_med:.2f} vs Other median={o_med:.2f}")

print("\n=== 3. Specific Biomarker-Defined Synthetic Lethalities in PDAC ===")
# 3A: VPS4A dependency vs VPS4B expression (18q21 / SMAD4 co-deletion!)
common_pdac = [m for m in pdac_ids if m in expr.index and m in crispr.index]
r_vps, p_vps = stats.pearsonr(expr.loc[common_pdac, "VPS4B"], crispr.loc[common_pdac, "VPS4A"])
rho_vps, prho_vps = stats.spearmanr(expr.loc[common_pdac, "VPS4B"], crispr.loc[common_pdac, "VPS4A"])
# Also check VPS4B vs SMAD4 expression in PDAC (confirm 18q21 co-loss)
r_smad, p_smad = stats.pearsonr(expr.loc[common_pdac, "VPS4B"], expr.loc[common_pdac, "SMAD4"])
vps4b_low = expr.loc[common_pdac, "VPS4B"] < expr.loc[common_pdac, "VPS4B"].median()
t_vps, p_vps_grp = stats.ttest_ind(crispr.loc[common_pdac, "VPS4A"][vps4b_low], crispr.loc[common_pdac, "VPS4A"][~vps4b_low], equal_var=False)
print(f"3A. VPS4A dependency vs VPS4B expression in PDAC (n={len(common_pdac)}):")
print(f"    Pearson r={r_vps:.3f} (p={p_vps:.2e}) | Spearman rho={rho_vps:.3f} (p={prho_vps:.2e})")
print(f"    VPS4B-low half mean VPS4A Chronos={crispr.loc[common_pdac, 'VPS4A'][vps4b_low].mean():.3f} vs VPS4B-high={crispr.loc[common_pdac, 'VPS4A'][~vps4b_low].mean():.3f} (p={p_vps_grp:.2e})")
print(f"    VPS4B vs SMAD4 expression correlation in PDAC: r={r_smad:.3f} (p={p_smad:.2e})")

# 3B: MTAP-low (9p21 deletion) vs PRMT5, MAT2A, WDR77, RIOK1 CRISPR dependency
mtap_low_ids = [m for m in common_pdac if expr.loc[m, "MTAP"] < 1.0]
mtap_hi_ids = [m for m in common_pdac if expr.loc[m, "MTAP"] >= 1.0]
print(f"\n3B. MTAP-low (n={len(mtap_low_ids)}) vs MTAP-high (n={len(mtap_hi_ids)}) PDAC:")
for g in ["PRMT5", "MAT2A", "WDR77", "RIOK1", "CDK6", "CDK4"]:
    v1 = crispr.loc[mtap_low_ids, g].dropna()
    v0 = crispr.loc[mtap_hi_ids, g].dropna()
    _, pw = stats.ttest_ind(v1, v0, equal_var=False)
    _, pm = stats.mannwhitneyu(v1, v0)
    print(f"    {g:8s}: MTAP-low={v1.mean():.3f} vs MTAP-high={v0.mean():.3f} (delta={v1.mean()-v0.mean():.3f}, Welch p={pw:.4f}, MWU p={pm:.4f})")

# 3C: FZD5 dependency vs RNF43 mutation & Wnt/PORCN inhibitors
rnf_mut = pdac_meta[pdac_meta["RNF43_mut"]].index.tolist()
rnf_wt = pdac_meta[~pdac_meta["RNF43_mut"]].index.tolist()
print(f"\n3C. FZD5 dependency in RNF43-mutant (n={len(rnf_mut)}) vs RNF43-WT (n={len(rnf_wt)}) PDAC:")
v_rm = crispr.loc[rnf_mut, "FZD5"]
v_rw = crispr.loc[rnf_wt, "FZD5"]
print(f"    RNF43-mut FZD5 Chronos={v_rm.mean():.3f} (vals: {np.round(v_rm.values, 2)}) vs RNF43-WT={v_rw.mean():.3f} (frac < -0.5: {(v_rw < -0.5).mean():.1%})")
fzd5_dep = crispr.loc[pdac_ids, "FZD5"] < -0.5
print(f"    Total FZD5-dependent PDAC lines (Chronos < -0.5): {fzd5_dep.sum()}/{len(pdac_ids)} ({100*fzd5_dep.mean():.1f}%)")
print("    FZD5-dependent PDAC lines:", pdac_meta.loc[fzd5_dep[fzd5_dep].index, ["CellLineName", "KRAS_variant", "RNF43_mut"]].to_dict("records"))

# 3D: Check CDK4/6 inhibitors, RAF inhibitors, EGFR/ERBB inhibitors, PORCN inhibitors, Bcl-xL inhibitors in PRISM & GDSC
print("\n=== 4. Targeted Drug Classes in PRISM 24Q2 & GDSC1/GDSC2 ===")
drug_queries = ["PALBOCICLIB", "RIBOCICLIB", "ABEMACICLIB", "TRAMETINIB", "COBIMETINIB", "SELUMETINIB", "BINIMETINIB", "PD-0325901", "ULIXERTINIB", "ERLOTINIB", "AFATINIB", "LAPATINIB", "OSIMERTINIB", "SORAFENIB", "DABRAFENIB", "LXH254", "BELVARAFENIB", "NAVITOCLAX", "VENETOCLAX", "LGK-974", "WNT974", "OLAPARIB", "GEMCITABINE", "PACLITAXEL", "OXALIPLATIN", "IRINOTECAN", "FLUOROURACIL"]
p_sub = prism_res[prism_res["Drug.Name"].astype(str).str.upper().isin(drug_queries)]
print("\nPRISM 24Q2 key drugs:")
print(p_sub[["Drug.Name", "MOA", "mean_pdac_lfc", "mean_other_lfc", "delta_lfc", "p_welch", "fdr_welch"]].sort_values("delta_lfc").to_string(index=False))

g2_sub = gdsc2_res[gdsc2_res["DRUG_NAME"].astype(str).str.upper().isin(drug_queries)]
print("\nGDSC2 key drugs:")
print(g2_sub[["DRUG_NAME", "PUTATIVE_TARGET", "delta_lnIC50", "fold_ic50_ratio", "delta_auc", "p_welch", "fdr_welch"]].sort_values("delta_lnIC50").to_string(index=False))

# 3E: Check CDK6 CRISPR dependency vs Palbociclib/Abemaciclib sensitivity in PDAC!
print("\n=== 5. Genetic-to-Drug Link: CDK6 & RAF1/MAPK in PDAC ===")
for g_target, drug_name in [("CDK6", "PALBOCICLIB"), ("CDK6", "ABEMACICLIB"), ("RAF1", "TRAMETINIB"), ("KRAS", "TRAMETINIB"), ("EGFR", "AFATINIB")]:
    rows_d = prism_res[prism_res["Drug.Name"].astype(str).str.upper() == drug_name]
    if len(rows_d) == 0: continue
    cid = rows_d.iloc[0]["IDs"]
    cl = sorted(set(pdac_ids) & set(prism_mat.index) & set(crispr.index))
    d_vals = prism_mat.loc[cl, cid].dropna()
    c_vals = crispr.loc[d_vals.index, g_target].dropna()
    ix = d_vals.index.intersection(c_vals.index)
    r, p = stats.pearsonr(c_vals.loc[ix], d_vals.loc[ix])
    print(f"  PDAC (n={len(ix)}): {g_target} CRISPR vs {drug_name} PRISM LFC -> r={r:.3f} (p={p:.4f})")

# Check CDK6 + RAF1 + KRAS co-dependence in PDAC
print("\nPDAC dependency co-occurrence (n=45, threshold Chronos < -0.5):")
for g in ["KRAS", "RAB10", "EFR3A", "CDK6", "VPS4A", "DOCK5", "RAF1", "FZD5", "EGFR"]:
    vals = crispr.loc[pdac_ids, g]
    print(f"  {g:8s}: mean={vals.mean():.3f}, median={vals.median():.3f}, < -0.5: {(vals < -0.5).sum()}/45 ({100*(vals < -0.5).mean():.1f}%), < -0.8: {(vals < -0.8).sum()}/45")
