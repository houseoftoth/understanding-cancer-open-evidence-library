import os
import re
import zipfile
import numpy as np
import pandas as pd

DATA_DIR = "/workspace/itgav-stx4-study/data"
SCW_DIR = "/workspace/shared-cancer-weaknesses/results"
OUT_DIR = "/workspace/cancer-combinations-study/results"

# =====================================================================
# 1. PRISM 24Q2 COMPLEMENTARY TWO-STATE PAIRS (pure numpy/pandas Spearman)
# =====================================================================
pers = pd.read_csv(f"{SCW_DIR}/solid_tumor_persister_scores.csv")
crispr_head = pd.read_csv(f"{DATA_DIR}/CRISPRGeneEffect.csv", nrows=0)
cid = crispr_head.columns[0]
want = ["ITGAV", "STX4", "CDS2", "PTK2", "FERMT2", "KLF5", "UXS1", "PTDSS1", "RPP25L", "GRK2", "ADRBK1", "DOCK5", "GPX4"]
gcols = {c.split(" ")[0]: c for c in crispr_head.columns[1:] if c.split(" ")[0] in want}
crispr = pd.read_csv(f"{DATA_DIR}/CRISPRGeneEffect.csv", usecols=[cid] + list(gcols.values()))
crispr = crispr.rename(columns={cid: "ModelID", **{v: k for k, v in gcols.items()}})

expr_head = pd.read_csv(f"{DATA_DIR}/OmicsExpressionProteinCodingGenesTPMLogp1.csv", nrows=0)
eid = expr_head.columns[0]
abcb1_col = [c for c in expr_head.columns if c.startswith("ABCB1 (")][0]
expr = pd.read_csv(f"{DATA_DIR}/OmicsExpressionProteinCodingGenesTPMLogp1.csv", usecols=[eid, abcb1_col]).rename(columns={eid: "ModelID", abcb1_col: "ABCB1"})

base = pers.merge(crispr, on="ModelID", how="inner").merge(expr, on="ModelID", how="left")
drug_stats = pd.read_csv(f"{OUT_DIR}/prism_all_drugs_weakness_correlations.csv")
prism = pd.read_csv(f"{DATA_DIR}/PRISM_24Q2_Extended_Primary_Data_Matrix.csv", index_col=0)
prism_models = prism if str(prism.index[0]).startswith("ACH-") else prism.T
shared_models = [m for m in base["ModelID"] if m in prism_models.index]
P = prism_models.loc[shared_models]
B = base.set_index("ModelID").loc[shared_models]

# Select clinically meaningful / mechanistically distinct persister-selective drugs & epithelial-selective drugs
pers_cands = [
    "PITAVASTATIN", "SIMVASTATIN", "FLUVASTATIN", "UNC2025", "PEMIGATINIB",
    "MK-0429", "L-778123", "BNC105", "GPP-78", "NVP-HSP990", "ML210", "RSL3", "DASATINIB"
]
epi_cands = [
    "AZD8931", "AFATINIB", "LAPATINIB", "NERATINIB", "GEFITINIB", "MOBOCERTINIB",
    "TASELISIB", "ALPELISIB", "IBRUTINIB", "ZANUBRUTINIB", "SPIRONOLACTONE", "MRS-1220", "VANDETANIB"
]

def best_row_for_name(df, name, direction):
    sub = df[df["name"].str.upper() == name.upper()]
    if len(sub) == 0:
        return None
    if direction == "pers":
        return sub.sort_values("r_persister", ascending=True).iloc[0]
    else:
        return sub.sort_values("r_persister", ascending=False).iloc[0]

p_rows = [best_row_for_name(drug_stats, n, "pers") for n in pers_cands]
p_rows = [r for r in p_rows if r is not None]
e_rows = [best_row_for_name(drug_stats, n, "epi") for n in epi_cands]
e_rows = [r for r in e_rows if r is not None]

print(f"Found {len(p_rows)} persister candidates, {len(e_rows)} epithelial candidates in PRISM 24Q2")
for r in p_rows:
    print(f"  [PERS] {r['name']:15s} kill={r['pct_kill_lfc_m1']:5.1f}% r_pers={r['r_persister']:+.3f} r_ITGAV={r['r_ITGAV']:+.3f} r_CDS2={r['r_CDS2']:+.3f} r_GPX4={r['r_GPX4']:+.3f}")
for r in e_rows:
    print(f"  [EPI ] {r['name']:15s} kill={r['pct_kill_lfc_m1']:5.1f}% r_pers={r['r_persister']:+.3f} r_STX4={r['r_STX4']:+.3f}")

itg_or_stx = (B["ITGAV"] < -0.5) | (B["STX4"] < -0.5)
high_pers = B["persister_score"] > 0.5
low_epi = B["persister_score"] < -0.5

pair_rows = []
for rp in p_rows:
    va = P[rp["drug_id"]]
    for re_ in e_rows:
        vb = P[re_["drug_id"]]
        both = va.notna() & vb.notna()
        n = int(both.sum())
        if n < 200:
            continue
        ka = va[both] < -1.0
        kb = vb[both] < -1.0
        union_all = (ka | kb).mean() * 100
        gain = union_all - max(ka.mean() * 100, kb.mean() * 100)
        r_ab = va[both].rank().corr(vb[both].rank())
        sub_dep = both & itg_or_stx
        union_dep = ((va[sub_dep] < -1.0) | (vb[sub_dep] < -1.0)).mean() * 100
        sub_p = both & high_pers
        sub_e = both & low_epi
        kill_p_union = ((va[sub_p] < -1.0) | (vb[sub_p] < -1.0)).mean() * 100
        kill_e_union = ((va[sub_e] < -1.0) | (vb[sub_e] < -1.0)).mean() * 100
        pair_rows.append({
            "drug_A": rp["name"], "drug_B": re_["name"], "n_lines": n,
            "kill_A_pct": round(ka.mean() * 100, 1),
            "kill_B_pct": round(kb.mean() * 100, 1),
            "union_kill_pct": round(union_all, 1),
            "gain_over_best": round(gain, 1),
            "union_ITGAV_STX4_pct": round(union_dep, 1),
            "kill_persister_pct": round(kill_p_union, 1),
            "kill_epithelial_pct": round(kill_e_union, 1),
            "r_AB_spearman": round(r_ab, 3),
        })

cp = pd.DataFrame(pair_rows).sort_values(["gain_over_best", "union_kill_pct"], ascending=False)
cp.to_csv(f"{OUT_DIR}/prism_curated_complementary_pairs.csv", index=False)
print("\n=== TOP 20 COMPLEMENTARY TWO-STATE PAIRS (PRISM 24Q2) ===")
print(cp.head(20).to_string(index=False))

# Also print best pair for each persister drug
print("\n=== BEST COMPLEMENTARY PARTNER PER PERSISTER DRUG (r_AB < 0) ===")
for da, g in cp[cp["r_AB_spearman"] < 0].groupby("drug_A"):
    best = g.sort_values("gain_over_best", ascending=False).iloc[0]
    print(f"  {best['drug_A']:14s} + {best['drug_B']:14s} | A={best['kill_A_pct']:4.1f}% B={best['kill_B_pct']:4.1f}% Union={best['union_kill_pct']:4.1f}% (+{best['gain_over_best']:4.1f}pp) | Pers={best['kill_persister_pct']:4.1f}% Epi={best['kill_epithelial_pct']:4.1f}% | r_AB={best['r_AB_spearman']:+.3f}")

# =====================================================================
# 2. NCI ALMANAC ABCB1-LOW CHECK (Ruling out pure P-gp/MDR1 efflux artifacts)
# =====================================================================
print("\n=== NCI ALMANAC ABCB1-LOW SYNERGY CHECK ===")
nsc_names = {}
with open(f"{DATA_DIR}/almanac_names.txt", "r", encoding="utf-8", errors="ignore") as f:
    for line in f:
        parts = line.rstrip("\n").split("\t")
        if len(parts) >= 2 and parts[0].strip() not in nsc_names:
            nsc_names[parts[0].strip()] = parts[1].strip()

# Map NCI-60 -> ModelID -> ABCB1
model = pd.read_csv(f"{DATA_DIR}/Model.csv", usecols=["ModelID", "CellLineName", "StrippedCellLineName"])
def norm_name(s): return re.sub(r"[^A-Z0-9]", "", str(s).upper())
model_map = dict(zip(model["StrippedCellLineName"].map(norm_name), model["ModelID"]))
for _, r in model.iterrows():
    k = norm_name(r["CellLineName"])
    if k not in model_map: model_map[k] = r["ModelID"]
manual_aliases = {"MDAMB231ATCC": "MDAMB231", "MDAMB435": "MDAMB435S", "NCIH322M": "NCIH322", "U251": "U251MG", "OVCAR3": "NIHOVCAR3", "7860": "786O", "A549ATCC": "A549"}
def map_nci(c):
    k = norm_name(c)
    if k in model_map: return model_map[k]
    if k in manual_aliases and manual_aliases[k] in model_map: return model_map[manual_aliases[k]]
    return np.nan

# Check specific candidate pairs in raw ALMANAC
check_pairs = [
    ("Valrubicin", "Vorinostat"),
    ("Clofarabine", "Bortezomib"),
    ("Plicamycin", "Gefitinib"),
    ("Plicamycin", "Vismodegib"),
    ("Plicamycin", "Valrubicin"),
    ("Valrubicin", "Everolimus"),
    ("Valrubicin", "Bortezomib"),
    ("Vorinostat", "Exemestane"),
    ("Tretinoin", "Paclitaxel"),
    ("Bortezomib", "Erlotinib hydrochloride"),
    ("Fulvestrant", "Everolimus"),
    ("Azacitidine", "Cabazitaxel"),
    ("Vinblastine sulfate", "Vismodegib"),
    ("Paclitaxel", "Celecoxib"),
    ("Plicamycin", "Mitoxantrone"),
]
name_to_nsc = {}
for k, v in nsc_names.items():
    name_to_nsc[v] = k

target_nscs = set()
for a, b in check_pairs:
    if a in name_to_nsc: target_nscs.add(name_to_nsc[a])
    if b in name_to_nsc: target_nscs.add(name_to_nsc[b])

alm_raw = pd.read_csv(
    f"{DATA_DIR}/ComboDrugGrowth_Nov2017.csv",
    usecols=["NSC1", "NSC2", "PANEL", "CELLNAME", "PERCENTGROWTH", "SCORE", "VALID"],
    dtype={"NSC1": str, "NSC2": str, "PANEL": str, "CELLNAME": str, "VALID": str},
    low_memory=False,
)
alm_raw = alm_raw[(alm_raw["VALID"] == "Y") & (alm_raw["PANEL"] != "Leukemia") & alm_raw["NSC1"].isin(target_nscs) & alm_raw["NSC2"].isin(target_nscs)].copy()
alm_raw["SCORE"] = pd.to_numeric(alm_raw["SCORE"], errors="coerce")
alm_raw["PERCENTGROWTH"] = pd.to_numeric(alm_raw["PERCENTGROWTH"], errors="coerce")
alm_raw["ModelID"] = alm_raw["CELLNAME"].map(map_nci)
alm_raw = alm_raw.merge(expr, on="ModelID", how="left")

abcb1_rows = []
for a, b in check_pairs:
    na, nb = name_to_nsc.get(a), name_to_nsc.get(b)
    if not na or not nb:
        continue
    sub = alm_raw[((alm_raw["NSC1"] == na) & (alm_raw["NSC2"] == nb)) | ((alm_raw["NSC1"] == nb) & (alm_raw["NSC2"] == na))]
    pc = sub.groupby(["CELLNAME", "ABCB1"], as_index=False).agg(mean_score=("SCORE", "mean"), min_growth=("PERCENTGROWTH", "min"))
    low_pgp = pc[pc["ABCB1"] < 1.0]
    high_pgp = pc[pc["ABCB1"] >= 1.0]
    abcb1_rows.append({
        "drug_A": a, "drug_B": b,
        "n_all_expr": len(pc),
        "n_ABCB1_low": len(low_pgp),
        "mean_score_ABCB1_low": round(low_pgp["mean_score"].mean(), 2) if len(low_pgp) else np.nan,
        "pct_kill_ABCB1_low": round((low_pgp["min_growth"] < 0).mean() * 100, 1) if len(low_pgp) else np.nan,
        "n_ABCB1_high": len(high_pgp),
        "mean_score_ABCB1_high": round(high_pgp["mean_score"].mean(), 2) if len(high_pgp) else np.nan,
    })

abcb1_df = pd.DataFrame(abcb1_rows)
abcb1_df.to_csv(f"{OUT_DIR}/almanac_abcb1_pgp_artifact_check.csv", index=False)
print(abcb1_df.to_string(index=False))

# =====================================================================
# 3. GDSC2 CROSS-SCREEN REPLICATION CHECK
# =====================================================================
print("\n=== GDSC2 CROSS-SCREEN REPLICATION CHECK ===")
gdsc2 = pd.read_excel(f"{DATA_DIR}/GDSC2_fitted_dose_response.xlsx", usecols=["CELL_LINE_NAME", "DRUG_NAME", "LN_IC50", "Z_SCORE"])
gdsc2["norm"] = gdsc2["CELL_LINE_NAME"].map(norm_name)
gdsc2["ModelID"] = gdsc2["norm"].map(model_map)
gdsc2_solid = gdsc2.merge(pers[["ModelID", "persister_score"]], on="ModelID", how="inner")

# Pivot drug -> LN_IC50 (mean if duplicate)
g_piv = gdsc2_solid.pivot_table(index="ModelID", columns="DRUG_NAME", values="LN_IC50", aggfunc="mean")
g_pers = gdsc2_solid.drop_duplicates("ModelID").set_index("ModelID")["persister_score"].reindex(g_piv.index)

# Compute Spearman correlation of every GDSC2 drug LN_IC50 with persister_score (negative = more sensitive in persister-high!)
g_corrs = []
for col in g_piv.columns:
    s = g_piv[col].dropna()
    if len(s) < 100:
        continue
    r = s.rank().corr(g_pers.reindex(s.index).rank())
    g_corrs.append({"drug": col, "n": len(s), "r_persister_LN_IC50": round(r, 3)})
gc_df = pd.DataFrame(g_corrs).sort_values("r_persister_LN_IC50")
gc_df.to_csv(f"{OUT_DIR}/gdsc2_persister_correlations.csv", index=False)
print("Top 12 GDSC2 persister-selective drugs (negative r = lower IC50 in persister-high):")
print(gc_df.head(12).to_string(index=False))
print("Top 12 GDSC2 epithelial-selective drugs (positive r = lower IC50 in epithelial):")
print(gc_df.tail(12).iloc[::-1].to_string(index=False))

# Check GDSC2 anti-correlation between selected persister drugs and epithelial drugs
g_p_names = [d for d in ["Dasatinib", "Staurosporine", "AZD8055", "Luminespib", "Trametinib", "Selumetinib", "Bortezomib", "Foreitinib", "AZD4547", "PD173074", "Fluvastatin", "Simvastatin"] if d in g_piv.columns]
# Also add top 5 from gc_df
for d in gc_df.head(6)["drug"]:
    if d not in g_p_names: g_p_names.append(d)
g_e_names = [d for d in ["Afatinib", "Sapitinib", "Lapatinib", "Gefitinib", "Erlotinib", "Osimertinib", "Taselisib", "Alpelisib", "Ibrutinib", "AZD8931"] if d in g_piv.columns]
print("\nGDSC2 drug-drug Spearman correlations (persister vs epithelial drugs):")
for dp in g_p_names[:8]:
    for de in g_e_names[:6]:
        both = g_piv[dp].notna() & g_piv[de].notna()
        if both.sum() >= 150:
            r = g_piv.loc[both, dp].rank().corr(g_piv.loc[both, de].rank())
            if r < 0.05:
                print(f"  GDSC2 {dp:16s} vs {de:14s}: n={both.sum():3d}, r={r:+.3f}")
