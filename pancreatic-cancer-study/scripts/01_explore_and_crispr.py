#!/usr/bin/env python3
"""
Step 1: Inspect datasets, define PDAC cohort & mutation subgroups,
and run DepMap 24Q4 CRISPR selective vulnerability analysis.
"""
import os, re, json
import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests

DATA = "/workspace/pdac-study/data"
OUT = "/workspace/pdac-study/results"
os.makedirs(OUT, exist_ok=True)

print("=== 1. Loading DepMap 24Q4 Model & Common Essentials ===")
models = pd.read_csv(f"{DATA}/Model.csv")
print("Total DepMap models:", len(models))
print("Pancreas OncotreeCodes:")
print(models[models["OncotreeLineage"] == "Pancreas"]["OncotreeCode"].value_counts(dropna=False))

# Strictly define PDAC as OncotreeCode == 'PAAD'
pdac_models = models[models["OncotreeCode"] == "PAAD"].copy()
print(f"Total PAAD (PDAC) models in Model.csv: {len(pdac_models)}")

ce1 = pd.read_csv(f"{DATA}/CRISPRInferredCommonEssentials.csv")
ce2 = pd.read_csv(f"{DATA}/AchillesCommonEssentialControls.csv")
print("CE1 cols:", list(ce1.columns), "n=", len(ce1))
print("CE2 cols:", list(ce2.columns), "n=", len(ce2))

def clean_gene(col):
    return str(col).split(" (")[0].strip()

common_essentials = set(ce1.iloc[:, 0].dropna().map(clean_gene)) | set(ce2.iloc[:, 0].dropna().map(clean_gene))
print(f"Union of DepMap common essentials: {len(common_essentials)} genes")

print("\n=== 2. Loading DepMap 24Q4 CRISPRGeneEffect ===")
crispr = pd.read_csv(f"{DATA}/CRISPRGeneEffect.csv", index_col=0)
crispr.columns = [clean_gene(c) for c in crispr.columns]
print(f"CRISPR matrix: {crispr.shape[0]} cell lines x {crispr.shape[1]} genes")

# Map ModelIDs
crispr_models = models[models["ModelID"].isin(crispr.index)].set_index("ModelID")
pdac_ids = sorted(set(pdac_models["ModelID"]) & set(crispr.index))
# Exclude non-PDAC pancreatic lines from comparator so comparator is cleanly non-pancreatic
other_ids = sorted(set(crispr.index) - set(models[models["OncotreeLineage"] == "Pancreas"]["ModelID"]))
print(f"CRISPR PDAC (PAAD) lines: {len(pdac_ids)} | Non-pancreatic comparator lines: {len(other_ids)}")

print("\n=== 3. Loading Somatic Mutations & Expression for Subgroup Definitions ===")
# Read only needed columns from OmicsSomaticMutations.csv
mut_cols = ["ModelID", "HugoSymbol", "VariantInfo", "ProteinChange", "LikelyLoF", "Hotspot", "VepImpact"]
mut_header = pd.read_csv(f"{DATA}/OmicsSomaticMutations.csv", nrows=0).columns.tolist()
use_mut_cols = [c for c in mut_cols if c in mut_header]
print("Mutation columns available:", use_mut_cols)
mut = pd.read_csv(f"{DATA}/OmicsSomaticMutations.csv", usecols=use_mut_cols, low_memory=False)
mut = mut[mut["ModelID"].isin(crispr.index)]

# Extract KRAS status across ALL CRISPR lines
kras_muts = mut[(mut["HugoSymbol"] == "KRAS") & (mut["VepImpact"].isin(["MODERATE", "HIGH"]) if "VepImpact" in mut.columns else True)]
kras_by_model = kras_muts.groupby("ModelID")["ProteinChange"].apply(lambda s: ";".join(sorted(set(s.dropna().astype(str))))).to_dict()

# Extract TP53, CDKN2A, SMAD4, RNF43, ARID1A, BRCA1/2 in PDAC lines
key_genes = ["KRAS", "TP53", "CDKN2A", "SMAD4", "RNF43", "ARID1A", "BRAF", "EGFR", "ERBB2", "PIK3CA", "BRCA1", "BRCA2", "STK11"]
pdac_mut = mut[(mut["ModelID"].isin(pdac_ids)) & (mut["HugoSymbol"].isin(key_genes))]
if "VepImpact" in pdac_mut.columns:
    pdac_mut_func = pdac_mut[pdac_mut["VepImpact"].isin(["MODERATE", "HIGH"])]
else:
    pdac_mut_func = pdac_mut

# Expression for MTAP (9p21 deletion proxy) and KRAS/target expression
expr = pd.read_csv(f"{DATA}/OmicsExpressionProteinCodingGenesTPMLogp1.csv", index_col=0)
expr.columns = [clean_gene(c) for c in expr.columns]
print(f"Expression matrix: {expr.shape[0]} cell lines x {expr.shape[1]} genes")

# Build PDAC metadata table
pdac_meta = crispr_models.loc[pdac_ids, ["CellLineName", "StrippedCellLineName", "OncotreeSubtype", "Sex", "PrimaryOrMetastasis"]].copy()
pdac_meta["KRAS_mut"] = [m in kras_by_model for m in pdac_ids]
pdac_meta["KRAS_variant"] = [kras_by_model.get(m, "WT") for m in pdac_ids]
for g in ["TP53", "CDKN2A", "SMAD4", "RNF43", "ARID1A", "BRAF"]:
    g_set = set(pdac_mut_func[pdac_mut_func["HugoSymbol"] == g]["ModelID"])
    pdac_meta[f"{g}_mut"] = [m in g_set for m in pdac_ids]
if "MTAP" in expr.columns:
    pdac_meta["MTAP_expr"] = expr["MTAP"].reindex(pdac_ids)
    # MTAP homozygous deletion shows bimodal near-zero expression (log2(TPM+1) < 1.0)
    pdac_meta["MTAP_low"] = pdac_meta["MTAP_expr"] < 1.0

pdac_meta.to_csv(f"{OUT}/pdac_cell_lines_metadata.csv")
print("\nPDAC KRAS variant breakdown (n=%d):" % len(pdac_meta))
print(pdac_meta["KRAS_variant"].value_counts().head(12))
print("\nPDAC key alterations:")
for col in ["KRAS_mut", "TP53_mut", "CDKN2A_mut", "SMAD4_mut", "RNF43_mut", "ARID1A_mut", "MTAP_low"]:
    if col in pdac_meta.columns:
        print(f"  {col}: {int(pdac_meta[col].sum())}/{pdac_meta[col].notna().sum()} ({100*pdac_meta[col].mean():.1f}%)")

print("\n=== 4. Running Genome-Wide PDAC vs Non-Pancreatic CRISPR Screen ===")
X_pdac = crispr.loc[pdac_ids]
X_other = crispr.loc[other_ids]

# Compute stats vectorized / cleanly across all genes
rows = []
for g in crispr.columns:
    v1 = X_pdac[g].dropna().values
    v0 = X_other[g].dropna().values
    if len(v1) < 20 or len(v0) < 100:
        continue
    m1, m0 = float(np.mean(v1)), float(np.mean(v0))
    med1, med0 = float(np.median(v1)), float(np.median(v0))
    s1, s0 = float(np.std(v1, ddof=1)), float(np.std(v0, ddof=1))
    delta = m1 - m0
    pooled_sd = np.sqrt(((len(v1)-1)*s1**2 + (len(v0)-1)*s0**2) / (len(v1)+len(v0)-2))
    cohens_d = delta / pooled_sd if pooled_sd > 0 else 0.0
    t_stat, p_welch = stats.ttest_ind(v1, v0, equal_var=False)
    u_stat, p_mwu = stats.mannwhitneyu(v1, v0, alternative="two-sided")
    frac_pdac_dep = float(np.mean(v1 < -0.5))
    frac_other_dep = float(np.mean(v0 < -0.5))
    is_ce = g in common_essentials
    is_broadly_essential = is_ce or (med0 < -0.5) or (frac_other_dep > 0.5)
    rows.append({
        "gene": g,
        "n_pdac": len(v1), "n_other": len(v0),
        "mean_pdac": m1, "mean_other": m0, "delta_mean": delta,
        "median_pdac": med1, "median_other": med0, "delta_median": med1 - med0,
        "cohens_d": cohens_d,
        "frac_pdac_lt_m05": frac_pdac_dep, "frac_other_lt_m05": frac_other_dep,
        "p_welch": float(p_welch), "p_mwu": float(p_mwu),
        "is_depmap_common_essential": is_ce,
        "is_broadly_essential": is_broadly_essential
    })

res = pd.DataFrame(rows)
# Apply BH FDR across non-broadly-essential genes AND across all genes
res["fdr_all_welch"] = multipletests(res["p_welch"], method="fdr_bh")[1]
res["fdr_all_mwu"] = multipletests(res["p_mwu"], method="fdr_bh")[1]

sel_mask = ~res["is_broadly_essential"]
res.loc[sel_mask, "fdr_non_ce_welch"] = multipletests(res.loc[sel_mask, "p_welch"], method="fdr_bh")[1]
res.loc[sel_mask, "fdr_non_ce_mwu"] = multipletests(res.loc[sel_mask, "p_mwu"], method="fdr_bh")[1]

res.sort_values("delta_mean").to_csv(f"{OUT}/crispr_pdac_vs_other_all.csv", index=False)

# Selective PDAC vulnerabilities: non-broadly-essential, more dependent in PDAC (delta_mean < -0.15), FDR < 0.05
hits = res[
    (~res["is_broadly_essential"]) &
    (res["delta_mean"] < -0.10) &
    (res["fdr_non_ce_welch"] < 0.05) &
    (res["fdr_non_ce_mwu"] < 0.05)
].sort_values("delta_mean")

hits.to_csv(f"{OUT}/crispr_pdac_selective_hits.csv", index=False)
print(f"Total genes tested: {len(res)} | Non-broadly-essential: {int(sel_mask.sum())} | Selective PDAC hits (delta<-0.10, FDR<0.05 both tests): {len(hits)}")
print("\nTop 25 PDAC-selective CRISPR vulnerabilities (excluding common/broad essentials):")
cols_show = ["gene", "mean_pdac", "mean_other", "delta_mean", "cohens_d", "frac_pdac_lt_m05", "frac_other_lt_m05", "fdr_non_ce_welch"]
print(hits[cols_show].head(25).to_string(index=False))

print("\n=== 5. Controlling for KRAS Status: KRAS-mut PDAC vs KRAS-mut Non-PDAC ===")
kras_mut_all = set(kras_by_model.keys())
pdac_kras_mut = [m for m in pdac_ids if m in kras_mut_all]
other_kras_mut = [m for m in other_ids if m in kras_mut_all]
pdac_kras_wt = [m for m in pdac_ids if m not in kras_mut_all]
print(f"KRAS-mut PDAC: {len(pdac_kras_mut)} | KRAS-mut Non-PDAC: {len(other_kras_mut)} | KRAS-WT PDAC: {len(pdac_kras_wt)}")

kras_ctrl_rows = []
for g in hits["gene"].tolist():
    v1 = crispr.loc[pdac_kras_mut, g].dropna().values
    v0 = crispr.loc[other_kras_mut, g].dropna().values
    v_wt = crispr.loc[pdac_kras_wt, g].dropna().values
    _, p_km = stats.ttest_ind(v1, v0, equal_var=False)
    _, p_wt = stats.ttest_ind(v1, v_wt, equal_var=False) if len(v_wt) >= 3 else (np.nan, np.nan)
    kras_ctrl_rows.append({
        "gene": g,
        "mean_pdac_kras_mut": float(np.mean(v1)),
        "mean_other_kras_mut": float(np.mean(v0)),
        "delta_within_kras_mut": float(np.mean(v1) - np.mean(v0)),
        "p_within_kras_mut": float(p_km),
        "mean_pdac_kras_wt": float(np.mean(v_wt)) if len(v_wt) > 0 else np.nan,
        "p_pdac_kras_mut_vs_wt": float(p_wt)
    })
kras_ctrl = pd.DataFrame(kras_ctrl_rows)
if len(kras_ctrl) > 0:
    kras_ctrl["fdr_within_kras_mut"] = multipletests(kras_ctrl["p_within_kras_mut"], method="fdr_bh")[1]
    kras_ctrl = hits.merge(kras_ctrl, on="gene")
    kras_ctrl.to_csv(f"{OUT}/crispr_pdac_hits_kras_controlled.csv", index=False)
    print("\nTop 20 PDAC-selective hits AFTER controlling for KRAS-mutant status (KRAS-mut PDAC vs KRAS-mut Non-PDAC):")
    print(kras_ctrl.sort_values("delta_within_kras_mut")[
        ["gene", "mean_pdac_kras_mut", "mean_other_kras_mut", "delta_within_kras_mut", "fdr_within_kras_mut", "mean_pdac_kras_wt"]
    ].head(20).to_string(index=False))

print("\n=== 6. Subgroup Screens Within PDAC (MTAP-low, KRAS-WT, SMAD4-mut) ===")
def subgroup_screen(pos_ids, neg_ids, label):
    sub_rows = []
    for g in res.loc[sel_mask, "gene"]:
        v1 = crispr.loc[pos_ids, g].dropna().values
        v0 = crispr.loc[neg_ids, g].dropna().values
        if len(v1) < 4 or len(v0) < 4:
            continue
        delta = float(np.mean(v1) - np.mean(v0))
        if delta > -0.15:
            continue
        _, pw = stats.ttest_ind(v1, v0, equal_var=False)
        _, pm = stats.mannwhitneyu(v1, v0, alternative="two-sided")
        sub_rows.append({"gene": g, "n_pos": len(v1), "n_neg": len(v0),
                         "mean_pos": float(np.mean(v1)), "mean_neg": float(np.mean(v0)),
                         "delta": delta, "p_welch": float(pw), "p_mwu": float(pm)})
    df = pd.DataFrame(sub_rows)
    if len(df) > 0:
        # Correct for all non-CE genes tested (~16,000) to be strictly conservative!
        n_total_tests = int(sel_mask.sum())
        df["bonferroni_p"] = np.minimum(1.0, df["p_welch"] * n_total_tests)
        df = df.sort_values("p_welch")
        df.to_csv(f"{OUT}/crispr_subgroup_{label}.csv", index=False)
        print(f"\nSubgroup {label} (n_pos={len(pos_ids)}, n_neg={len(neg_ids)}) - Top 10:")
        print(df.head(10).to_string(index=False))

mtap_pos = pdac_meta[pdac_meta["MTAP_low"] == True].index.tolist()
mtap_neg = pdac_meta[pdac_meta["MTAP_low"] == False].index.tolist()
subgroup_screen(mtap_pos, mtap_neg, "MTAP_low_vs_high")
subgroup_screen(pdac_kras_wt, pdac_kras_mut, "KRAS_WT_vs_mut")
smad4_pos = pdac_meta[pdac_meta["SMAD4_mut"] == True].index.tolist()
smad4_neg = pdac_meta[pdac_meta["SMAD4_mut"] == False].index.tolist()
subgroup_screen(smad4_pos, smad4_neg, "SMAD4_mut_vs_WT")
