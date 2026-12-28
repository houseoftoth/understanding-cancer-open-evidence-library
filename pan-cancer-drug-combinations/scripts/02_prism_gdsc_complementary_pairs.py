import os
import re
import numpy as np
import pandas as pd

DATA_DIR = "/workspace/itgav-stx4-study/data"
SCW_DIR = "/workspace/shared-cancer-weaknesses/results"
OUT_DIR = "/workspace/cancer-combinations-study/results"

# ---------------------------------------------------------
# PART A: Filter NCI ALMANAC for ABCB1-low (non-P-gp artifact) synergy
# ---------------------------------------------------------
print("=== PART A: NCI ALMANAC ABCB1-LOW & TARGETED SYNERGY CHECK ===")
nsc_names = {}
with open(f"{DATA_DIR}/almanac_names.txt", "r", encoding="utf-8", errors="ignore") as f:
    for line in f:
        parts = line.rstrip("\n").split("\t")
        if len(parts) >= 2 and parts[0].strip() not in nsc_names:
            nsc_names[parts[0].strip()] = parts[1].strip()

# Load ABCB1 expression from DepMap
expr_head = pd.read_csv(f"{DATA_DIR}/OmicsExpressionProteinCodingGenesTPMLogp1.csv", nrows=0)
expr_id = expr_head.columns[0]
abcb1_col = [c for c in expr_head.columns if c.startswith("ABCB1 (")][0]
cds1_col = [c for c in expr_head.columns if c.startswith("CDS1 (")][0]
ugdh_col = [c for c in expr_head.columns if c.startswith("UGDH (")][0]
expr = pd.read_csv(f"{DATA_DIR}/OmicsExpressionProteinCodingGenesTPMLogp1.csv", usecols=[expr_id, abcb1_col, cds1_col, ugdh_col])
expr = expr.rename(columns={expr_id: "ModelID", abcb1_col: "ABCB1", cds1_col: "CDS1", ugdh_col: "UGDH"})

# Check top ALMANAC pairs excluding classic P-gp substrates/modulators or checking targeted pairs
alm = pd.read_csv(f"{OUT_DIR}/almanac_solid_pair_summary.csv")
# List all unique drugs in ALMANAC
all_alm_drugs = sorted(set(alm["drug_A"]).union(set(alm["drug_B"])))
print(f"ALMANAC unique drugs ({len(all_alm_drugs)}): {', '.join(all_alm_drugs[:40])} ...")

# Look for targeted + targeted, epigenetic + targeted, metabolic/hormonal + targeted pairs in ALMANAC
targeted_kw = [
    "Vorinostat", "Azacitidine", "Decitabine", "Romidepsin",
    "Bortezomib", "Erlotinib", "Gefitinib", "Lapatinib", "Sorafenib", "Sunitinib",
    "Imatinib", "Dasatinib", "Nilotinib", "Vemurafenib", "Vismodegib", "Sirolimus",
    "Everolimus", "Temsirolimus", "Ruxolitinib", "Crizotinib", "Axitinib", "Pazopanib",
    "Vandetanib", "Celecoxib", "Tretinoin", "Arsenic", "Thalidomide", "Lenalidomide",
    "Plicamycin", "Valrubicin", "Clofarabine", "Nelarabine", "Bexarotene", "Zoledronic",
    "Fulvestrant", "Exemestane", "Anastrozole", "Letrozole", "Raloxifene"
]
def is_interesting(d):
    return any(k.lower() in str(d).lower() for k in targeted_kw)

both_interesting = alm[alm["drug_A"].map(is_interesting) & alm["drug_B"].map(is_interesting)].sort_values("mean_combo_score", ascending=False)
print("\n=== TOP 25 NON-CYTOTOXIC / TARGETED / EPIGENETIC / SPECIALIZED PAIRS IN ALMANAC ===")
print(both_interesting.head(25)[
    ["drug_A", "drug_B", "n_lines", "mean_combo_score", "pct_lines_score_ge10", "pct_lines_net_kill", "itgav_mean_score", "stx4_mean_score", "pers_minus_epi_score"]
].to_string(index=False))
both_interesting.to_csv(f"{OUT_DIR}/almanac_targeted_epigenetic_pairs.csv", index=False)

# ---------------------------------------------------------
# PART B: PRISM 24Q2 + GDSC2 Pan-Cancer Complementary Pair Scan
# ---------------------------------------------------------
print("\n=== PART B: PRISM 24Q2 COMPLEMENTARY TWO-STATE DRUG PAIRS ===")
pers = pd.read_csv(f"{SCW_DIR}/solid_tumor_persister_scores.csv")

# Load DepMap CRISPR for ITGAV, STX4, CDS2, PTK2, KLF5, UXS1, PTDSS1, RPP25L, GRK2, DOCK5, GPX4
crispr_head = pd.read_csv(f"{DATA_DIR}/CRISPRGeneEffect.csv", nrows=0)
cid = crispr_head.columns[0]
want = ["ITGAV", "STX4", "CDS2", "PTK2", "FERMT2", "KLF5", "UXS1", "PTDSS1", "RPP25L", "GRK2", "ADRBK1", "DOCK5", "GPX4"]
gcols = {c.split(" ")[0]: c for c in crispr_head.columns[1:] if c.split(" ")[0] in want}
crispr = pd.read_csv(f"{DATA_DIR}/CRISPRGeneEffect.csv", usecols=[cid] + list(gcols.values()))
crispr = crispr.rename(columns={cid: "ModelID", **{v: k for k, v in gcols.items()}})

base = pers.merge(crispr, on="ModelID", how="inner").merge(expr, on="ModelID", how="left")
print(f"Solid tumor lines with persister + CRISPR: {len(base)}")

# Load PRISM 24Q2 metadata and matrix
comp = pd.read_csv(f"{DATA_DIR}/PRISM_24Q2_Extended_Primary_Compound_List.csv")
# Inspect columns
print("PRISM compound cols:", comp.columns.tolist()[:10])
prism = pd.read_csv(f"{DATA_DIR}/PRISM_24Q2_Extended_Primary_Data_Matrix.csv", index_col=0)
print("PRISM matrix shape:", prism.shape)

# Determine orientation of PRISM matrix (rows = compounds or models?)
if str(prism.index[0]).startswith("ACH-"):
    prism_models = prism
else:
    prism_models = prism.T
print("PRISM oriented (models x drugs):", prism_models.shape)

# Align with solid tumor base
shared_models = [m for m in base["ModelID"] if m in prism_models.index]
P = prism_models.loc[shared_models].copy()
B = base.set_index("ModelID").loc[shared_models].copy()
print(f"PRISM solid tumor overlap: {len(shared_models)} lines")

# Map PRISM drug IDs to names/MOA
id_col_c = comp.columns[0]
name_col_c = "Drug.Name" if "Drug.Name" in comp.columns else ("name" if "name" in comp.columns else comp.columns[1])
moa_col_c = "MOA" if "MOA" in comp.columns else ("moa" if "moa" in comp.columns else None)
target_col_c = "Target" if "Target" in comp.columns else ("target" if "target" in comp.columns else None)

# Match column names of P to compound metadata
c_key = None
for col in comp.columns:
    overlap = len(set(P.columns).intersection(set(comp[col].astype(str))))
    if overlap > 1000:
        c_key = col
        break
print("Matched PRISM compound key:", c_key)
comp_dedup = comp.drop_duplicates(subset=[c_key]).copy()
comp_map = comp_dedup.set_index(comp_dedup[c_key].astype(str))

# Compute Spearman-like rank correlation of every PRISM drug with persister_score, ITGAV, STX4, CDS2, GPX4, UXS1, PTDSS1
# Vectorized fast correlation on ranks
def fast_spearman_vec(mat_df, target_series):
    valid_mask = target_series.notna()
    t = target_series[valid_mask].rank()
    M = mat_df.loc[valid_mask]
    # Keep drugs with >= 250 non-null values
    counts = M.notna().sum(axis=0)
    keep = counts[counts >= 250].index
    M = M[keep]
    # Rank each column
    R = M.rank(axis=0)
    # Demean
    R_c = R.sub(R.mean(axis=0), axis=1)
    t_c = t - t.mean()
    # Since columns have NaNs, compute masked dot product
    notna = R.notna()
    t_mat = pd.DataFrame(np.broadcast_to(t.values[:, None], R.shape), index=R.index, columns=R.columns).where(notna)
    t_c_mat = t_mat.sub(t_mat.mean(axis=0), axis=1)
    num = (R_c * t_c_mat).sum(axis=0)
    den = np.sqrt((R_c ** 2).sum(axis=0) * (t_c_mat ** 2).sum(axis=0))
    return (num / den).dropna()

print("Computing PRISM correlations with persister_score, ITGAV, STX4, CDS2, GPX4, UXS1...")
r_pers = fast_spearman_vec(P, B["persister_score"])
r_itg = fast_spearman_vec(P, B["ITGAV"])
r_stx = fast_spearman_vec(P, B["STX4"])
r_cds2 = fast_spearman_vec(P, B["CDS2"])
r_gpx4 = fast_spearman_vec(P, B["GPX4"])
r_uxs1 = fast_spearman_vec(P, B["UXS1"])

kill_rate = (P[r_pers.index] < -1.0).mean(axis=0) * 100
n_tested = P[r_pers.index].notna().sum(axis=0)

drug_stats = pd.DataFrame({
    "drug_id": r_pers.index,
    "n_lines": n_tested.values,
    "pct_kill_lfc_m1": kill_rate.round(1).values,
    "r_persister": r_pers.round(3).values,
    "r_ITGAV": r_itg.reindex(r_pers.index).round(3).values,
    "r_STX4": r_stx.reindex(r_pers.index).round(3).values,
    "r_CDS2": r_cds2.reindex(r_pers.index).round(3).values,
    "r_GPX4": r_gpx4.reindex(r_pers.index).round(3).values,
    "r_UXS1": r_uxs1.reindex(r_pers.index).round(3).values,
})
drug_stats["name"] = drug_stats["drug_id"].map(lambda x: str(comp_map.loc[x, name_col_c]) if x in comp_map.index else x)
if moa_col_c:
    drug_stats["moa"] = drug_stats["drug_id"].map(lambda x: str(comp_map.loc[x, moa_col_c]) if x in comp_map.index else "")
if target_col_c:
    drug_stats["target"] = drug_stats["drug_id"].map(lambda x: str(comp_map.loc[x, target_col_c]) if x in comp_map.index else "")

drug_stats.to_csv(f"{OUT_DIR}/prism_all_drugs_weakness_correlations.csv", index=False)

# Top persister-selective drugs (negative r_persister = lower LFC = stronger kill in high-persister lines)
# Filter out ultra-toxic pan-killers (pct_kill < 75% so there's actual selectivity) and require >= 10% kill
pers_drugs = drug_stats[(drug_stats["pct_kill_lfc_m1"] >= 12) & (drug_stats["pct_kill_lfc_m1"] <= 75)].sort_values("r_persister").head(30)
print("\n=== TOP 25 PERSISTER-SELECTIVE DRUGS IN PRISM 24Q2 (selective, 12-75% kill) ===")
print(pers_drugs[["name", "pct_kill_lfc_m1", "r_persister", "r_ITGAV", "r_CDS2", "r_GPX4", "moa"]].head(25).to_string(index=False))

# Top epithelial / STX4-selective drugs (positive r_persister = stronger kill in epithelial lines; positive r_STX4 = stronger kill in STX4-dep lines)
epi_drugs_df = drug_stats[(drug_stats["pct_kill_lfc_m1"] >= 12) & (drug_stats["pct_kill_lfc_m1"] <= 75)].sort_values("r_persister", ascending=False).head(30)
print("\n=== TOP 25 EPITHELIAL / STX4-SELECTIVE DRUGS IN PRISM 24Q2 (selective, 12-75% kill) ===")
print(epi_drugs_df[["name", "pct_kill_lfc_m1", "r_persister", "r_STX4", "r_UXS1", "moa"]].head(25).to_string(index=False))

# Top complementary pairs: take top 20 unique-name persister drugs x top 20 unique-name epithelial drugs
top_p = pers_drugs.drop_duplicates(subset=["name"]).head(20)
top_e = epi_drugs_df.drop_duplicates(subset=["name"]).head(20)

pair_rows = []
itg_or_stx = (B["ITGAV"] < -0.5) | (B["STX4"] < -0.5)
for _, rp in top_p.iterrows():
    va = P[rp["drug_id"]]
    for _, re_ in top_e.iterrows():
        vb = P[re_["drug_id"]]
        both = va.notna() & vb.notna()
        n = int(both.sum())
        if n < 200:
            continue
        ka = va[both] < -1.0
        kb = vb[both] < -1.0
        union_all = (ka | kb).mean() * 100
        only_a = (ka & ~kb).mean() * 100
        only_b = (~ka & kb).mean() * 100
        both_k = (ka & kb).mean() * 100
        # Coverage in ITGAV-or-STX4 dependent lines
        sub_mask = both & itg_or_stx
        union_dep = ((va[sub_mask] < -1.0) | (vb[sub_mask] < -1.0)).mean() * 100 if sub_mask.sum() > 50 else np.nan
        # Correlation between drug A and drug B LFCs
        r_ab = va[both].corr(vb[both], method="spearman")
        # Gain over best single agent
        gain = union_all - max(ka.mean() * 100, kb.mean() * 100)
        pair_rows.append({
            "drug_A": rp["name"], "moa_A": rp.get("moa", ""),
            "drug_B": re_["name"], "moa_B": re_.get("moa", ""),
            "n_lines": n,
            "kill_A_pct": round(ka.mean() * 100, 1),
            "kill_B_pct": round(kb.mean() * 100, 1),
            "union_kill_pct": round(union_all, 1),
            "gain_over_best_single": round(gain, 1),
            "only_A_pct": round(only_a, 1),
            "only_B_pct": round(only_b, 1),
            "overlap_pct": round(both_k, 1),
            "union_ITGAV_or_STX4_pct": round(union_dep, 1),
            "r_AB_spearman": round(r_ab, 3),
        })

comp_pairs = pd.DataFrame(pair_rows).sort_values(["gain_over_best_single", "union_kill_pct"], ascending=False)
comp_pairs.to_csv(f"{OUT_DIR}/prism_complementary_two_state_pairs.csv", index=False)
print("\n=== TOP 25 MOST COMPLEMENTARY TWO-STATE PAIRS IN PRISM 24Q2 (HIGHEST GAIN OVER SINGLE AGENT + ANTI-CORRELATED) ===")
anti = comp_pairs[comp_pairs["r_AB_spearman"] < 0.05].sort_values("gain_over_best_single", ascending=False)
print(anti.head(25)[
    ["drug_A", "drug_B", "kill_A_pct", "kill_B_pct", "union_kill_pct", "gain_over_best_single", "union_ITGAV_or_STX4_pct", "r_AB_spearman"]
].to_string(index=False))
