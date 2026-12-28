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

print("1. Loading DepMap, Sanger Score, Expression, HPA, and PRISM 24Q2...")
model = pd.read_csv(os.path.join(DATA, "Model.csv")).set_index("ModelID")
crispr = pd.read_csv(os.path.join(DATA, "CRISPRGeneEffect.csv"), index_col=0)
expr = pd.read_csv(os.path.join(DATA, "OmicsExpressionProteinCodingGenesTPMLogp1.csv"), index_col=0)
score = pd.read_csv(os.path.join(SANGER_DIR, "Score_gene_dependency.csv"), index_col=0)
ps_df = pd.read_csv(f"{OUT}/solid_tumor_persister_scores.csv", index_col=0)

def clean_cols(df):
    df = df.rename(columns={c: c.split(" (")[0].strip() for c in df.columns})
    return df.loc[:, ~df.columns.duplicated()]

crispr = clean_cols(crispr)
expr = clean_cols(expr)
score = clean_cols(score)

ov = crispr.index.intersection(expr.index).intersection(model.index)
crispr = crispr.loc[ov]
expr = expr.loc[ov]
meta = model.loc[ov]
lin_counts = meta["OncotreeLineage"].value_counts()
major_lin = lin_counts[lin_counts >= 15].index.tolist()
solid_exclude = {"Lymphoid", "Myeloid", "Normal", "Fibroblast", "Other"}
solid_lin = [l for l in major_lin if l not in solid_exclude]

# ==============================================================================
# PART 1: UNBIASED TOP EXPRESSION BIOMARKER FOR TOP PAN-CANCER CANDIDATES
# ==============================================================================
print("\n2. Unbiased biomarker discovery for top pan-cancer targets...")
candidates = [
    "CDS2", "RPP25L", "PTDSS1", "UXS1", "NMNAT1", "ITGAV", "FERMT2", "PTK2", "ELMO2",
    "YAP1", "CYB5B", "SLC7A1", "KLF5", "STX4", "PRMT5", "MAT2A", "WRN", "VPS4A", "KIF18A"
]
candidates = [c for c in candidates if c in crispr.columns]

E_mat = expr.values
E_genes = expr.columns.to_numpy()
E_centered = E_mat - np.nanmean(E_mat, axis=0, keepdims=True)
E_norm = np.sqrt(np.nansum(E_centered**2, axis=0))

bio_rows = []
ov_sanger = ov.intersection(score.index)

for g in candidates:
    y = crispr[g].values
    ok = ~np.isnan(y)
    yc = y[ok] - y[ok].mean()
    yn = np.sqrt(np.sum(yc**2))
    # correlate with all 19,193 expression genes
    Ec = E_centered[ok]
    num = yc @ np.nan_to_num(Ec, nan=0.0)
    den = yn * np.sqrt(np.nansum(Ec**2, axis=0))
    rs = np.divide(num, den, out=np.zeros_like(num), where=den > 1e-12)
    # Top positive r (low expression of biomarker -> MORE negative gene effect = MORE dependent, e.g., paralog loss!)
    idx_pos = np.argmax(rs)
    # Top negative r (high expression of biomarker -> MORE negative gene effect = MORE dependent, e.g., UGDH -> UXS1!)
    idx_neg = np.argmin(rs)

    r_pos, g_pos = float(rs[idx_pos]), str(E_genes[idx_pos])
    r_neg, g_neg = float(rs[idx_neg]), str(E_genes[idx_neg])
    if abs(r_pos) >= abs(r_neg):
        top_bio, top_r, direction = g_pos, r_pos, "LOSS_OF_BIOMARKER"
    else:
        top_bio, top_r, direction = g_neg, r_neg, "HIGH_BIOMARKER"

    # Compute exact group stats using biomarker threshold (bottom 25% vs top 25%, and expr < 1.0 for loss)
    b_vals = expr[top_bio].values
    if direction == "LOSS_OF_BIOMARKER":
        sens_mask = ok & (b_vals < 1.0)
        if sens_mask.sum() < 20:
            sens_mask = ok & (b_vals <= np.nanpercentile(b_vals[ok], 20))
        res_mask = ok & (b_vals >= np.nanpercentile(b_vals[ok], 50))
    else:
        sens_mask = ok & (b_vals >= np.nanpercentile(b_vals[ok], 80))
        res_mask = ok & (b_vals <= np.nanpercentile(b_vals[ok], 50))

    dep_sens = float(np.mean(y[sens_mask] < -0.5))
    dep_res = float(np.mean(y[res_mask] < -0.5))
    eff_sens = float(np.mean(y[sens_mask]))
    eff_res = float(np.mean(y[res_mask]))
    n_sens = int(sens_mask.sum())
    n_lin_sens = int(meta.iloc[np.where(sens_mask)[0]]["OncotreeLineage"].value_counts().ge(3).sum())

    # Sanger replication of the biomarker correlation!
    sanger_bio_r = np.nan
    if g in score.columns and top_bio in expr.columns:
        ys = score.loc[ov_sanger, g].values
        xs = expr.loc[ov_sanger, top_bio].values
        oks = ~np.isnan(ys) & ~np.isnan(xs)
        if oks.sum() >= 30:
            # Sanger score is positive = dependent, so invert sign to match DepMap direction
            sanger_bio_r, _ = stats.pearsonr(xs[oks], -ys[oks])

    bio_rows.append({
        "target": g,
        "dep_all_05": float(np.mean(y[ok] < -0.5)),
        "top_biomarker": top_bio,
        "biomarker_r": top_r,
        "direction": direction,
        "sanger_biomarker_r": sanger_bio_r,
        "n_biomarker_pos_lines": n_sens,
        "n_lineages_ge3_pos": n_lin_sens,
        "dep05_in_pos": dep_sens,
        "dep05_in_neg": dep_res,
        "enrichment_ratio": dep_sens / max(dep_res, 0.005),
        "mean_eff_pos": eff_sens,
        "mean_eff_neg": eff_res,
        "alt_pos_gene": g_pos,
        "alt_pos_r": r_pos,
        "alt_neg_gene": g_neg,
        "alt_neg_r": r_neg,
    })

bio_df = pd.DataFrame(bio_rows).sort_values("biomarker_r", key=lambda s: s.abs(), ascending=False)
bio_df.to_csv(f"{OUT}/pancancer_target_biomarkers.csv", index=False)
print(bio_df[["target", "dep_all_05", "top_biomarker", "biomarker_r", "sanger_biomarker_r", "direction", "n_biomarker_pos_lines", "n_lineages_ge3_pos", "dep05_in_pos", "dep05_in_neg", "enrichment_ratio"]].round(3).to_string(index=False))

# ==============================================================================
# PART 2: TWO-HIT EVOLUTIONARY TRAP & MULTI-TARGET CURATIVE COVERAGE
# ==============================================================================
print("\n3. Computing Two-Hit Evolutionary Trap & Multi-Target Coverage across 940 solid tumor lines...")
solid_models = ps_df.index.intersection(crispr.index)
C_sol = crispr.loc[solid_models]
p_sol = ps_df.loc[solid_models, "persister_score"]
hi_p = p_sol >= p_sol.quantile(0.75)
lo_p = p_sol <= p_sol.quantile(0.25)

pairs = [
    ("CDS2", "STX4"),
    ("CDS2", "KLF5"),
    ("ITGAV", "STX4"),
    ("ITGAV", "KLF5"),
    ("PTK2", "STX4"),
    ("PTK2", "KLF5"),
    ("FERMT2", "STX4"),
    ("CDS2", "PTDSS1"),
    ("CDS2", "RPP25L"),
    ("CDS2", "UXS1"),
    ("PTDSS1", "RPP25L"),
    ("PTDSS1", "UXS1"),
]

pair_rows = []
for a, b in pairs:
    if a in C_sol.columns and b in C_sol.columns:
        xa, xb = C_sol[a], C_sol[b]
        ok = ~xa.isna() & ~xb.isna()
        r_ab, p_ab = stats.pearsonr(xa[ok], xb[ok])
        cov_a = float((xa[ok] < -0.5).mean())
        cov_b = float((xb[ok] < -0.5).mean())
        cov_either = float(((xa[ok] < -0.5) | (xb[ok] < -0.5)).mean())
        cov_both = float(((xa[ok] < -0.5) & (xb[ok] < -0.5)).mean())
        cov_hi = float(((xa.loc[hi_p] < -0.5) | (xb.loc[hi_p] < -0.5)).mean())
        cov_lo = float(((xa.loc[lo_p] < -0.5) | (xb.loc[lo_p] < -0.5)).mean())
        # count solid lineages with >=50% coverage by either
        lin_s = ps_df.loc[solid_models[ok], "OncotreeLineage"]
        either_s = (xa[ok] < -0.5) | (xb[ok] < -0.5)
        n_lin50 = int((either_s.groupby(lin_s).mean() >= 0.50).sum())
        pair_rows.append({
            "target_A": a, "target_B": b, "r_A_B": r_ab, "p_A_B": p_ab,
            "cov_A": cov_a, "cov_B": cov_b, "cov_either": cov_either, "cov_both": cov_both,
            "cov_high_persister": cov_hi, "cov_low_persister": cov_lo, "solid_lineages_ge50pct": n_lin50
        })

pair_df = pd.DataFrame(pair_rows).sort_values("cov_either", ascending=False)
pair_df.to_csv(f"{OUT}/two_hit_evolutionary_traps.csv", index=False)
print(pair_df.round(3).to_string(index=False))

# 4-target healthy-tissue-safe synthetic-lethality genetic panel: CDS2 + PTDSS1 + RPP25L + UXS1 (plus NMNAT1)
panel4 = ["CDS2", "PTDSS1", "RPP25L", "UXS1"]
panel5 = ["CDS2", "PTDSS1", "RPP25L", "UXS1", "NMNAT1"]
cov4 = (C_sol[panel4] < -0.5).any(axis=1)
cov5 = (C_sol[panel5] < -0.5).any(axis=1)
print(f"\n   4-target biomarker-guided synthetic-lethality panel (CDS2/PTDSS1/RPP25L/UXS1): {cov4.mean()*100:.1f}% of all solid tumor lines ({cov4.sum()}/{len(cov4)})")
print(f"   5-target panel (+NMNAT1): {cov5.mean()*100:.1f}% of all solid tumor lines ({cov5.sum()}/{len(cov5)})")
lin_cov4 = cov4.groupby(ps_df.loc[solid_models, "OncotreeLineage"]).agg(["count", "mean"]).sort_values("mean", ascending=False)
lin_cov4.to_csv(f"{OUT}/panel4_coverage_by_lineage.csv")
print("   4-target panel coverage by solid cancer lineage (top 10):")
print(lin_cov4.head(10).round(3).to_string())

# ==============================================================================
# PART 3: PRISM 24Q2 PAN-CANCER PERSISTER-SELECTIVE & BIOMARKER DRUG SCREEN
# ==============================================================================
print("\n4. Running PRISM 24Q2 Drug Screen against Pan-Cancer Persister State (Lineage-Controlled)...")
prism_mat = pd.read_csv(os.path.join(DATA, "PRISM_24Q2_Extended_Primary_Data_Matrix.csv"), index_col=0)
prism_meta = pd.read_csv(os.path.join(DATA, "PRISM_24Q2_Treatment_Meta_Data.csv"))
# Rows of prism_mat are treatments (column_name or broad_id), cols are ACH- models
prism_models = prism_mat.columns.intersection(solid_models)
print(f"   PRISM 24Q2: {prism_mat.shape[0]} treatments x {len(prism_models)} overlapping solid tumor lines")

P_sub = prism_mat[prism_models].T # (models x treatments)
p_pr = ps_df.loc[prism_models, "persister_score"]
lin_pr = ps_df.loc[prism_models, "OncotreeLineage"]
p_pr_res = p_pr - p_pr.groupby(lin_pr).transform("mean")

# Demean drugs within lineage
P_res = P_sub - P_sub.groupby(lin_pr).transform("mean")
pa = p_pr_res.values[:, None]
Da = P_res.values
vm = ~np.isnan(Da)
ne = vm.sum(axis=0)
pm = np.where(vm, pa, 0.0)
dm = np.where(vm, Da, 0.0)
p_m = pm.sum(axis=0) / np.maximum(ne, 1)
d_m = dm.sum(axis=0) / np.maximum(ne, 1)
dp = np.where(vm, pa - p_m, 0.0)
dd = np.where(vm, Da - d_m, 0.0)
num = (dp * dd).sum(axis=0)
den = np.sqrt((dp**2).sum(axis=0) * (dd**2).sum(axis=0))
r_drug = np.divide(num, den, out=np.zeros_like(num), where=den > 1e-12)
df_d = np.maximum(ne - len(solid_lin) - 1, 1)
t_d = r_drug * np.sqrt(df_d / np.maximum(1 - r_drug**2, 1e-12))
p_d = 2 * stats.t.sf(np.abs(t_d), df_d)

# Map treatment metadata
meta_key = None
for col in prism_meta.columns:
    if prism_meta[col].astype(str).isin(P_sub.columns.astype(str)).any():
        meta_key = col
        break
print(f"   PRISM meta join key: {meta_key}, cols={list(prism_meta.columns[:8])}")

hi_pr = p_pr >= p_pr.quantile(0.75)
lo_pr = p_pr <= p_pr.quantile(0.25)
m_hi_d = np.nanmean(P_sub.loc[hi_pr].values, axis=0)
m_lo_d = np.nanmean(P_sub.loc[lo_pr].values, axis=0)

drug_df = pd.DataFrame({
    "treatment_id": P_sub.columns,
    "n_solid": ne,
    "r_partial_persister": r_drug,
    "p_val": p_d,
    "mean_lfc_high_persister": m_hi_d,
    "mean_lfc_low_persister": m_lo_d,
    "delta_lfc": m_hi_d - m_lo_d,
})
if meta_key:
    keep_mcols = [c for c in [meta_key, "name", "moa", "target", "phase", "indication", "dose"] if c in prism_meta.columns]
    drug_df = drug_df.merge(prism_meta[keep_mcols].drop_duplicates(subset=[meta_key]), left_on="treatment_id", right_on=meta_key, how="left")

# Filter to n_solid >= 200 and sort by r_partial_persister (negative = MORE killing in high-persister cells!)
drug_valid = drug_df[drug_df["n_solid"] >= 200].copy()
order = np.argsort(drug_valid["p_val"].values)
ranks = np.empty_like(order)
ranks[order] = np.arange(1, len(order) + 1)
qv = np.minimum(1.0, drug_valid["p_val"].values * len(order) / ranks)
drug_valid["q_val"] = qv

top_p_drugs = drug_valid.sort_values("r_partial_persister").head(30)
top_p_drugs.to_csv(f"{OUT}/prism_persister_selective_drugs.csv", index=False)
print("\n   Top 25 PRISM 24Q2 drugs that selectively KILL high-persister cells (lineage-controlled, negative r & negative LFC):")
dcols = [c for c in ["name", "moa", "target", "r_partial_persister", "q_val", "mean_lfc_high_persister", "mean_lfc_low_persister", "n_solid"] if c in top_p_drugs.columns]
print(top_p_drugs[dcols].head(25).round(3).to_string(index=False))

# Check if ANY PRISM drug correlates with CDS1-low, PTDSS2-low, RPP25-low, UGDH-high!
print("\n5. Checking PRISM 24Q2 for existing drugs matching our top synthetic-lethality biomarkers...")
for target_g, bio_g, direction in [("CDS2", "CDS1", "LOW"), ("PTDSS1", "PTDSS2", "LOW"), ("RPP25L", "RPP25", "LOW"), ("UXS1", "UGDH", "HIGH")]:
    if bio_g in expr.columns:
        bv = expr.loc[prism_models, bio_g].values
        bv_c = bv - np.nanmean(bv)
        rs_b = []
        for col in P_sub.columns:
            dv = P_sub[col].values
            ok = ~np.isnan(dv) & ~np.isnan(bv)
            if ok.sum() >= 150:
                r_v, _ = stats.pearsonr(bv[ok], dv[ok])
                rs_b.append((col, r_v, float(np.nanmean(dv[ok]))))
        # For LOW biomarker -> want positive r (low biomarker -> more negative LFC = more killing)
        # For HIGH biomarker -> want negative r (high biomarker -> more negative LFC = more killing)
        rs_b.sort(key=lambda t: t[1], reverse=(direction == "LOW"))
        top3 = rs_b[:3]
        print(f"   {target_g} (biomarker {bio_g} {direction}): top PRISM drug correlations:")
        for tid, rv, mlfc in top3:
            nm = drug_df.loc[drug_df["treatment_id"] == tid, "name"].values if "name" in drug_df.columns else []
            nm_s = nm[0] if len(nm) > 0 else tid
            print(f"      {nm_s}: r={rv:.3f}, mean_lfc={mlfc:.2f}")

print("\nDONE Script 02.")
