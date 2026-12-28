import os
import re
import numpy as np
import pandas as pd

DATA_DIR = "/workspace/itgav-stx4-study/data"
SCW_DIR = "/workspace/shared-cancer-weaknesses/results"
OUT_DIR = "/workspace/cancer-combinations-study/results"
os.makedirs(OUT_DIR, exist_ok=True)

# 1. Load NSC -> drug name map (first name per NSC in almanac_names.txt)
nsc_names = {}
with open(f"{DATA_DIR}/almanac_names.txt", "r", encoding="utf-8", errors="ignore") as f:
    for line in f:
        parts = line.rstrip("\n").split("\t")
        if len(parts) >= 2:
            nsc = parts[0].strip()
            name = parts[1].strip()
            if nsc not in nsc_names and name:
                nsc_names[nsc] = name

print(f"Loaded {len(nsc_names)} NSC names")

# 2. Load NCI ALMANAC (only valid combo rows where NSC2 is present and SCORE is not null)
usecols = ["NSC1", "NSC2", "PANEL", "CELLNAME", "PERCENTGROWTH", "EXPECTEDGROWTH", "SCORE", "VALID"]
print("Reading ComboDrugGrowth_Nov2017.csv...")
df = pd.read_csv(
    f"{DATA_DIR}/ComboDrugGrowth_Nov2017.csv",
    usecols=usecols,
    dtype={"NSC1": str, "NSC2": str, "PANEL": str, "CELLNAME": str, "VALID": str},
    low_memory=False,
)
df = df[(df["VALID"] == "Y") & df["NSC2"].notna() & df["SCORE"].notna()].copy()
df["SCORE"] = pd.to_numeric(df["SCORE"], errors="coerce")
df["PERCENTGROWTH"] = pd.to_numeric(df["PERCENTGROWTH"], errors="coerce")
df = df.dropna(subset=["SCORE", "PERCENTGROWTH"])

# Exclude Leukemia for solid-tumor analysis (keep track of solid vs all)
solid = df[df["PANEL"] != "Leukemia"].copy()
print(f"Valid combo rows: {len(df):,} total, {len(solid):,} solid tumors, {solid['CELLNAME'].nunique()} solid cell lines")

# Normalize pair ordering (NSC_A <= NSC_B)
n1 = solid["NSC1"].astype(str)
n2 = solid["NSC2"].astype(str)
solid["NSC_A"] = np.where(n1 <= n2, n1, n2)
solid["NSC_B"] = np.where(n1 <= n2, n2, n1)

# Aggregate per (pair, cell line): mean ComboScore (standard NCI ALMANAC ComboScore per cell line), max ComboScore, min PERCENTGROWTH (best cytotoxic kill)
pair_cell = (
    solid.groupby(["NSC_A", "NSC_B", "PANEL", "CELLNAME"], as_index=False)
    .agg(
        mean_score=("SCORE", "mean"),
        max_score=("SCORE", "max"),
        min_growth=("PERCENTGROWTH", "min"),
        n_doses=("SCORE", "size"),
    )
)
pair_cell["drug_A"] = pair_cell["NSC_A"].map(lambda x: nsc_names.get(x, f"NSC_{x}"))
pair_cell["drug_B"] = pair_cell["NSC_B"].map(lambda x: nsc_names.get(x, f"NSC_{x}"))
print(f"Unique (pair, solid cell line) combinations: {len(pair_cell):,}")
print(f"Unique drug pairs: {pair_cell.groupby(['NSC_A', 'NSC_B']).ngroups:,}")

# 3. Map NCI-60 CELLNAME -> DepMap ModelID + persister_score + CRISPR dependencies
pers = pd.read_csv(f"{SCW_DIR}/solid_tumor_persister_scores.csv")
model = pd.read_csv(f"{DATA_DIR}/Model.csv", usecols=["ModelID", "CellLineName", "StrippedCellLineName", "OncotreeLineage"])

def norm_name(s):
    return re.sub(r"[^A-Z0-9]", "", str(s).upper())

model["norm"] = model["StrippedCellLineName"].map(norm_name)
model_map = dict(zip(model["norm"], model["ModelID"]))
# Also add CellLineName normalized
for _, r in model.iterrows():
    k = norm_name(r["CellLineName"])
    if k not in model_map:
        model_map[k] = r["ModelID"]

# Manual NCI-60 aliases if needed
manual_aliases = {
    "MDAMB231ATCC": "MDAMB231",
    "MDAMB435": "MDAMB435S",
    "NCIH322M": "NCIH322",
    "RXF393": "RXF393",
    "SF268": "SF268",
    "SF295": "SF295",
    "SF539": "SF539",
    "SNB19": "SNB19",
    "SNB75": "SNB75",
    "U251": "U251MG",
    "OVCAR3": "NIHOVCAR3",
    "OVCAR4": "OVCAR4",
    "OVCAR5": "OVCAR5",
    "OVCAR8": "OVCAR8",
    "IGROV1": "IGROV1",
    "SKOV3": "SKOV3",
    "A498": "A498",
    "7860": "786O",
    "A549ATCC": "A549",
    "HS578T": "HS578T",
    "BT549": "BT549",
    "T47D": "T47D",
    "MCF7": "MCF7",
    "COLO205": "COLO205",
    "HCC2998": "HCC2998",
    "HCT116": "HCT116",
    "HCT15": "HCT15",
    "HT29": "HT29",
    "KM12": "KM12",
    "SW620": "SW620",
    "MALME3M": "MALME3M",
    "M14": "M14",
    "SKMEL2": "SKMEL2",
    "SKMEL28": "SKMEL28",
    "SKMEL5": "SKMEL5",
    "UACC257": "UACC257",
    "UACC62": "UACC62",
    "LOXIMVI": "LOXIMVI",
    "PC3": "PC3",
    "DU145": "DU145",
    "CAKI1": "CAKI1",
    "ACHN": "ACHN",
    "SN12C": "SN12C",
    "TK10": "TK10",
    "UO31": "UO31",
    "EKVX": "EKVX",
    "HOP62": "HOP62",
    "HOP92": "HOP92",
    "NCIH226": "NCIH226",
    "NCIH23": "NCIH23",
    "NCIH460": "NCIH460",
    "NCIH522": "NCIH522",
    "NCIADRRES": "NCIADRRES",
}

def map_nci60(cell):
    k = norm_name(cell)
    if k in model_map:
        return model_map[k]
    if k in manual_aliases and manual_aliases[k] in model_map:
        return model_map[manual_aliases[k]]
    return np.nan

nci_cells = pd.DataFrame({"CELLNAME": pair_cell["CELLNAME"].unique()})
nci_cells["ModelID"] = nci_cells["CELLNAME"].map(map_nci60)
matched = nci_cells["ModelID"].notna().sum()
print(f"Mapped {matched}/{len(nci_cells)} NCI-60 solid cell lines to DepMap ModelID")
unmatched = nci_cells[nci_cells["ModelID"].isna()]["CELLNAME"].tolist()
if unmatched:
    print("Unmatched:", unmatched)

# Load CRISPR gene effects for key shared weakness genes
crispr_head = pd.read_csv(f"{DATA_DIR}/CRISPRGeneEffect.csv", nrows=0)
id_col = crispr_head.columns[0]
target_genes = ["ITGAV", "STX4", "CDS2", "PTK2", "FERMT2", "KLF5", "UXS1", "PTDSS1", "RPP25L", "GRK2", "ADRBK1", "DOCK5", "GPX4", "EGFR", "ERBB2"]
gene_cols = {}
for c in crispr_head.columns[1:]:
    g = c.split(" ")[0]
    if g in target_genes:
        gene_cols[g] = c

crispr = pd.read_csv(f"{DATA_DIR}/CRISPRGeneEffect.csv", usecols=[id_col] + list(gene_cols.values()))
crispr = crispr.rename(columns={id_col: "ModelID", **{v: k for k, v in gene_cols.items()}})

cell_meta = nci_cells.merge(pers[["ModelID", "persister_score", "z_mes", "z_epi"]], on="ModelID", how="left")
cell_meta = cell_meta.merge(crispr, on="ModelID", how="left")
cell_meta["is_itgav_dep"] = cell_meta["ITGAV"] < -0.5
cell_meta["is_stx4_dep"] = cell_meta["STX4"] < -0.5
cell_meta["is_cds2_dep"] = cell_meta["CDS2"] < -0.5
cell_meta["is_persister_high"] = cell_meta["persister_score"] > 0.5
cell_meta["is_epithelial"] = cell_meta["persister_score"] < -0.5

print(f"NCI-60 solid lines with DepMap CRISPR: {cell_meta['ITGAV'].notna().sum()}")
print(f"  ITGAV-dep: {cell_meta['is_itgav_dep'].sum()}, STX4-dep: {cell_meta['is_stx4_dep'].sum()}, CDS2-dep: {cell_meta['is_cds2_dep'].sum()}")
print(f"  Persister-high (>0.5): {cell_meta['is_persister_high'].sum()}, Epithelial (<-0.5): {cell_meta['is_epithelial'].sum()}")

pair_cell = pair_cell.merge(cell_meta, on="CELLNAME", how="left")

# 4. Summarize every drug pair across solid tumors AND by state (ITGAV-dep, STX4-dep, persister-high, epithelial)
def summarize_pairs(df_pc):
    rows = []
    for (na, nb), g in df_pc.groupby(["NSC_A", "NSC_B"]):
        n_lines = len(g)
        if n_lines < 20:
            continue
        da = g["drug_A"].iloc[0]
        db = g["drug_B"].iloc[0]
        mean_sc = g["mean_score"].mean()
        pct_syn10 = (g["mean_score"] >= 10).mean() * 100
        pct_syn20 = (g["mean_score"] >= 20).mean() * 100
        pct_kill = (g["min_growth"] < 0).mean() * 100
        pct_deep_kill = (g["min_growth"] < -50).mean() * 100

        g_itg = g[g["is_itgav_dep"] == True]
        g_stx = g[g["is_stx4_dep"] == True]
        g_pers = g[g["is_persister_high"] == True]
        g_epi = g[g["is_epithelial"] == True]

        rows.append({
            "NSC_A": na, "NSC_B": nb, "drug_A": da, "drug_B": db,
            "n_lines": n_lines,
            "mean_combo_score": round(mean_sc, 2),
            "pct_lines_score_ge10": round(pct_syn10, 1),
            "pct_lines_score_ge20": round(pct_syn20, 1),
            "pct_lines_net_kill": round(pct_kill, 1),
            "pct_lines_deep_kill_lt_m50": round(pct_deep_kill, 1),
            "itgav_mean_score": round(g_itg["mean_score"].mean(), 2) if len(g_itg) >= 5 else np.nan,
            "itgav_pct_kill": round((g_itg["min_growth"] < 0).mean() * 100, 1) if len(g_itg) >= 5 else np.nan,
            "stx4_mean_score": round(g_stx["mean_score"].mean(), 2) if len(g_stx) >= 5 else np.nan,
            "stx4_pct_kill": round((g_stx["min_growth"] < 0).mean() * 100, 1) if len(g_stx) >= 5 else np.nan,
            "pers_mean_score": round(g_pers["mean_score"].mean(), 2) if len(g_pers) >= 5 else np.nan,
            "epi_mean_score": round(g_epi["mean_score"].mean(), 2) if len(g_epi) >= 5 else np.nan,
            "pers_minus_epi_score": round(g_pers["mean_score"].mean() - g_epi["mean_score"].mean(), 2) if (len(g_pers) >= 5 and len(g_epi) >= 5) else np.nan,
        })
    return pd.DataFrame(rows)

summary = summarize_pairs(pair_cell)
summary.to_csv(f"{OUT_DIR}/almanac_solid_pair_summary.csv", index=False)
print(f"Saved {len(summary)} pairs tested in >=20 solid lines.")

print("\n=== TOP 25 OVERALL SYNERGISTIC PAIRS IN SOLID TUMORS (NCI ALMANAC) ===")
print(summary.sort_values("mean_combo_score", ascending=False).head(25)[
    ["drug_A", "drug_B", "n_lines", "mean_combo_score", "pct_lines_score_ge10", "pct_lines_net_kill", "itgav_mean_score", "stx4_mean_score"]
].to_string(index=False))

print("\n=== TOP 15 PERSISTER-SELECTIVE SYNERGISTIC PAIRS (pers_mean_score >= 5 & pers_minus_epi > 3) ===")
ps = summary[(summary["pers_mean_score"] >= 5) & (summary["pers_minus_epi_score"] > 3)].sort_values("pers_mean_score", ascending=False)
print(ps.head(15)[
    ["drug_A", "drug_B", "pers_mean_score", "epi_mean_score", "pers_minus_epi_score", "itgav_mean_score", "itgav_pct_kill"]
].to_string(index=False))

print("\n=== TOP 15 DUAL-STATE SYNERGISTIC PAIRS (ITGAV >= 8 AND STX4 >= 8) ===")
dual = summary[(summary["itgav_mean_score"] >= 8) & (summary["stx4_mean_score"] >= 8)].sort_values("mean_combo_score", ascending=False)
print(dual.head(15)[
    ["drug_A", "drug_B", "mean_combo_score", "itgav_mean_score", "stx4_mean_score", "itgav_pct_kill", "stx4_pct_kill"]
].to_string(index=False))

print("\n=== TOP 15 EPIGENETIC-ANCHORED SYNERGISTIC PAIRS (Decitabine/Azacitidine/Vorinostat/Romidepsin) ===")
epi_drugs = ["Decitabine", "Azacitidine", "Vorinostat", "Romidepsin"]
ep = summary[summary["drug_A"].isin(epi_drugs) | summary["drug_B"].isin(epi_drugs)].sort_values("mean_combo_score", ascending=False)
print(ep.head(15)[
    ["drug_A", "drug_B", "n_lines", "mean_combo_score", "pct_lines_score_ge10", "pct_lines_net_kill", "itgav_mean_score", "stx4_mean_score"]
].to_string(index=False))
