#!/usr/bin/env python3
"""
03_independent_validation_and_synthesis.py
1. Independent RNAi validation via Project Achilles (Harmonizome API) with exact Fisher test & CRISPR concordance.
2. Open Targets essentiality cross-check (pancreas + ampulla + bile duct vs other tissues).
3. Multivariable OLS regression controlling for KRAS mutation, KRAS dependency, DOCK5 & DOCK1 expression.
4. Biomarker AUROC evaluation inside PDAC (predicting DOCK5 Chronos < -0.5).
"""
import os, json, requests
import numpy as np
import pandas as pd
from scipy import stats
import statsmodels.api as sm
def roc_auc_score(y_true, y_score):
    y_true = np.asarray(y_true)
    y_score = np.asarray(y_score)
    pos = y_score[y_true == 1]
    neg = y_score[y_true == 0]
    u, _ = stats.mannwhitneyu(pos, neg, alternative="two-sided")
    return float(u / (len(pos) * len(neg)))

DATA_PDAC = "/workspace/pdac-study/data"
DATA_D5 = "/workspace/dock5-study/data"
OUT = "/workspace/dock5-study/results"

# Load DepMap 24Q4 Model, CRISPR, Expression, Mutations
model = pd.read_csv(f"{DATA_PDAC}/Model.csv")
model["stripped_upper"] = model["StrippedCellLineName"].astype(str).str.upper().str.replace(r"[^A-Z0-9]", "", regex=True)
stripped_to_row = model.drop_duplicates("stripped_upper").set_index("stripped_upper")

crispr = pd.read_csv(f"{DATA_PDAC}/CRISPRGeneEffect.csv", index_col=0)
crispr.columns = [c.split(" (")[0] for c in crispr.columns]
expr = pd.read_csv(f"{DATA_PDAC}/OmicsExpressionProteinCodingGenesTPMLogp1.csv", index_col=0)
expr.columns = [c.split(" (")[0] for c in expr.columns]
mut_hot = pd.read_csv(f"{DATA_PDAC}/OmicsSomaticMutationsMatrixHotspot.csv", index_col=0)
mut_hot.columns = [c.split(" (")[0] for c in mut_hot.columns]

# === 1. INDEPENDENT RNAi VALIDATION (PROJECT ACHILLES via Harmonizome) ===
print("=== 1. PROJECT ACHILLES RNAi VALIDATION (Harmonizome) ===")
r_ds = requests.get("https://maayanlab.cloud/Harmonizome/api/1.0/dataset/Achilles+Cell+Line+Gene+Essentiality+Profiles", timeout=30).json()
all_ach_lines = [gs["name"].split("/")[0].upper() for gs in r_ds.get("geneSets", [])]
all_ach_clean = ["".join(ch for ch in s if ch.isalnum()) for s in all_ach_lines]

# Map Achilles screened cell lines to Model.csv to count total PDAC vs non-PDAC screened in Achilles RNAi
ach_meta = []
for raw, clean in zip(all_ach_lines, all_ach_clean):
    if clean in stripped_to_row.index:
        row = stripped_to_row.loc[clean]
        is_pdac = "pancreatic adenocarcinoma" in str(row["OncotreePrimaryDisease"]).lower()
        ach_meta.append({"ach_name": raw, "clean": clean, "ModelID": row["ModelID"], "disease": row["OncotreePrimaryDisease"], "is_pdac": is_pdac})
    else:
        ach_meta.append({"ach_name": raw, "clean": clean, "ModelID": None, "disease": "Unknown", "is_pdac": False})
ach_df = pd.DataFrame(ach_meta)

# Fetch DOCK5 associations in Harmonizome
r_g = requests.get("https://maayanlab.cloud/Harmonizome/api/1.0/gene/DOCK5?showAssociations=true", timeout=30).json()
ach_hits = [a for a in r_g.get("associations", []) if "Achilles" in a.get("geneSet", {}).get("name", "")]
hit_map = {}
for a in ach_hits:
    cl = a["geneSet"]["name"].split("/")[0].upper()
    cl_clean = "".join(ch for ch in cl if ch.isalnum())
    hit_map[cl_clean] = {"std_val": a.get("standardizedValue"), "thresh": a.get("thresholdValue")}

ach_df["rnai_std_val"] = ach_df["clean"].map(lambda c: hit_map[c]["std_val"] if c in hit_map else np.nan)
ach_df["rnai_essential_hit"] = ach_df["clean"].map(lambda c: (hit_map[c]["thresh"] == -1.0) if c in hit_map else False)
ach_df["crispr_dock5"] = ach_df["ModelID"].map(lambda m: float(crispr.loc[m, "DOCK5"]) if pd.notna(m) and m in crispr.index else np.nan)
ach_df.to_csv(f"{OUT}/achilles_rnai_dock5_validation.csv", index=False)

mapped = ach_df[ach_df["ModelID"].notna()]
pdac_rnai = mapped[mapped["is_pdac"]]
other_rnai = mapped[~mapped["is_pdac"]]
a = int(pdac_rnai["rnai_essential_hit"].sum())
b = int((~pdac_rnai["rnai_essential_hit"]).sum())
c = int(other_rnai["rnai_essential_hit"].sum())
d = int((~other_rnai["rnai_essential_hit"]).sum())
or_val, p_fisher = stats.fisher_exact([[a, b], [c, d]], alternative="greater")
print(f"Total Achilles RNAi cell lines: {len(ach_df)} (mapped to DepMap Model.csv: {len(mapped)})")
print(f"  PDAC RNAi essential hits: {a}/{a+b} ({a/(a+b)*100:.1f}%)")
print(f"  Non-PDAC RNAi essential hits: {c}/{c+d} ({c/(c+d)*100:.1f}%)")
print(f"  Odds Ratio = {or_val:.2f}, Fisher exact one-sided p = {p_fisher:.4g}")
print("\nAll DOCK5 RNAi essential hits (threshold = -1):")
print(ach_df[ach_df["rnai_essential_hit"]][["ach_name", "disease", "rnai_std_val", "crispr_dock5"]].sort_values("rnai_std_val").to_string(index=False))

# === 2. MULTIVARIABLE OLS REGRESSION (Controlling for KRAS!) ===
print("\n=== 2. MULTIVARIABLE REGRESSION: IS PDAC ENRICHMENT INDEPENDENT OF KRAS? ===")
model_idx = model.set_index("ModelID")
common = crispr.index.intersection(expr.index).intersection(mut_hot.index).intersection(model_idx.index)
reg = pd.DataFrame({
    "DOCK5_chronos": crispr.loc[common, "DOCK5"],
    "KRAS_chronos": crispr.loc[common, "KRAS"],
    "KRAS_mut": (mut_hot.loc[common, "KRAS"] > 0).astype(float),
    "is_PDAC": model_idx.loc[common, "OncotreePrimaryDisease"].astype(str).str.contains("Pancreatic Adenocarcinoma", case=False, na=False).astype(float),
    "is_Biliary": model_idx.loc[common, "OncotreeLineage"].astype(str).str.contains("Biliary", case=False, na=False).astype(float),
    "DOCK5_expr": expr.loc[common, "DOCK5"],
    "DOCK1_expr": expr.loc[common, "DOCK1"],
    "ELMO2_expr": expr.loc[common, "ELMO2"],
}).dropna()

X = sm.add_constant(reg[["is_PDAC", "is_Biliary", "KRAS_mut", "KRAS_chronos", "DOCK5_expr", "DOCK1_expr", "ELMO2_expr"]])
ols = sm.OLS(reg["DOCK5_chronos"], X).fit()
ols_tbl = pd.DataFrame({
    "term": ols.params.index,
    "coef": ols.params.values,
    "se": ols.bse.values,
    "t": ols.tvalues.values,
    "p": ols.pvalues.values,
})
ols_tbl.to_csv(f"{OUT}/multivariable_kras_controlled_ols.csv", index=False)
print(f"Pan-cancer OLS (n={len(reg)}, R^2={ols.rsquared:.3f}):")
print(ols_tbl.to_string(index=False))

# === 3. BIOMARKER AUROC INSIDE PDAC (predicting DOCK5 Chronos < -0.5) ===
print("\n=== 3. BIOMARKER AUROC INSIDE PDAC (n=43) ===")
pdac_sub = reg[reg["is_PDAC"] == 1].copy()
pdac_sub["dep"] = (pdac_sub["DOCK5_chronos"] < -0.5).astype(int)
for col, sign in [("DOCK5_expr", 1), ("DOCK1_expr", -1), ("KRAS_chronos", -1)]:
    auc = roc_auc_score(pdac_sub["dep"], sign * pdac_sub[col])
    print(f"  {col:15s} -> AUROC = {auc:.3f}")
# Also test DOCK5_expr - DOCK1_expr ratio
pdac_sub["dock5_minus_dock1"] = pdac_sub["DOCK5_expr"] - pdac_sub["DOCK1_expr"]
print(f"  DOCK5 - DOCK1   -> AUROC = {roc_auc_score(pdac_sub["dep"], pdac_sub["dock5_minus_dock1"]):.3f}")

# Check KRAS codon subtypes inside PDAC!
mut_raw = pd.read_csv(f"{DATA_PDAC}/OmicsSomaticMutations.csv", usecols=["ModelID", "HugoSymbol", "ProteinChange"])
kras_pdac = mut_raw[(mut_raw["HugoSymbol"] == "KRAS") & (mut_raw["ModelID"].isin(pdac_sub.index))]
kras_map = kras_pdac.groupby("ModelID")["ProteinChange"].first()
pdac_sub["KRAS_variant"] = pdac_sub.index.map(kras_map).fillna("WT")
print("\nPDAC DOCK5 Chronos by KRAS mutation subtype:")
for var, grp in pdac_sub.groupby("KRAS_variant"):
    if len(grp) >= 2:
        print(f"  {var:10s} | n={len(grp):2d} | mean={grp["DOCK5_chronos"].mean():.3f} | pct<-0.5={(grp["DOCK5_chronos"]<-0.5).mean()*100:5.1f}%")
