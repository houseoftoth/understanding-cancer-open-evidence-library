#!/usr/bin/env python3
"""
Generate clear, publication-grade, plain-English-friendly figures for the PDAC study.
"""
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

DATA = "/workspace/pdac-study/data"
OUT = "/workspace/pdac-study/results"
FIG = "/workspace/pdac-study/figures"
os.makedirs(FIG, exist_ok=True)

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 10.2,
    "axes.titlesize": 11.8,
    "axes.titleweight": "bold",
    "axes.spines.top": False,
    "axes.spines.right": False,
    "figure.facecolor": "white",
    "axes.facecolor": "white",
})

crispr_all = pd.read_csv(f"{OUT}/crispr_pdac_vs_other_all.csv")
prism_res = pd.read_csv(f"{OUT}/prism_24q2_pdac_all.csv")
gdsc1_res = pd.read_csv(f"{OUT}/gdsc1_pdac_all.csv")
hpa = pd.read_csv(f"{OUT}/hpa_normal_tissue_safety.csv", index_col=0)
pdac_meta = pd.read_csv(f"{OUT}/pdac_cell_lines_metadata.csv", index_col=0)
pdac_ids = list(pdac_meta.index)

crispr = pd.read_csv(f"{DATA}/CRISPRGeneEffect.csv", index_col=0)
crispr.columns = [c.split(" (")[0].strip() for c in crispr.columns]
expr = pd.read_csv(f"{DATA}/OmicsExpressionProteinCodingGenesTPMLogp1.csv", index_col=0)
expr.columns = [c.split(" (")[0].strip() for c in expr.columns]
prism_mat = pd.read_csv(f"{DATA}/PRISM_24Q2_Extended_Primary_Data_Matrix.csv", index_col=0).T

# ==============================================================================
# FIGURE 1: 2-Panel Plain-English Overview (CRISPR Achilles' Heels + Drug Validation)
# ==============================================================================
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(15.2, 6.5), gridspec_kw={"width_ratios": [1.15, 1.0]})

df_a = crispr_all[~crispr_all["is_broadly_essential"]].copy()
df_a["neglog10_fdr"] = -np.log10(np.clip(df_a["fdr_non_ce_welch"], 1e-12, 1.0))

sig_pdac = (df_a["delta_mean"] < -0.10) & (df_a["fdr_non_ce_welch"] < 0.05) & (df_a["fdr_non_ce_mwu"] < 0.05)
bg = df_a[~sig_pdac]
fg = df_a[sig_pdac]

ax1.scatter(bg["delta_mean"], bg["neglog10_fdr"], s=10, color="#CBD5E1", alpha=0.55, edgecolors="none", label="Other non-essential genes (15,981)")
ax1.scatter(fg["delta_mean"], fg["neglog10_fdr"], s=28, color="#0EA5E9", alpha=0.85, edgecolors="#0369A1", linewidths=0.5, label="PDAC-selective hits (86 genes, FDR < 0.05)")

highlights = {
    "KRAS":  ("#DC2626", (22, -6),    "KRAS (93% dependent)\n#1 driver; Phase 3 drugs"),
    "RAB10": ("#7C3AED", (-125, 22),  "RAB10 (84% dep.)"),
    "DOCK5": ("#059669", (-175, -10), "DOCK5 (11× PDAC-enriched,\nlow healthy-organ expr.)"),
    "EFR3A": ("#7C3AED", (-130, 14),  "EFR3A (73% dep.)"),
    "RAF1":  ("#EA580C", (28, 42),    "RAF1 / CRAF\n(MAPK bypass)"),
    "VPS4A": ("#2563EB", (-165, -2),  "VPS4A (51% dep.)"),
    "FZD5":  ("#059669", (-185, -42), "FZD5 (20% PDAC vs 0.5% other,\nWnt/LGK-974 sensitive)"),
    "CDK6":  ("#EA580C", (42, 18),    "CDK6 (78% dep.,\nlow healthy-organ expr.)"),
}
for gene, (col, offset, txt) in highlights.items():
    row = df_a[df_a["gene"] == gene]
    if len(row) == 0: continue
    x, y = float(row["delta_mean"].iloc[0]), float(row["neglog10_fdr"].iloc[0])
    ax1.scatter([x], [y], s=75, color=col, edgecolors="black", linewidths=0.9, zorder=6)
    ax1.annotate(
        txt, xy=(x, y), xytext=offset, textcoords="offset points",
        fontsize=8.2, fontweight="bold", color="#1E293B",
        bbox=dict(boxstyle="round,pad=0.22", facecolor="white", edgecolor=col, alpha=0.95, lw=0.9),
        arrowprops=dict(arrowstyle="-", color=col, lw=1.0),
        zorder=7
    )

ax1.axhline(-np.log10(0.05), color="#64748B", linestyle="--", lw=1.0, alpha=0.7)
ax1.axvline(-0.10, color="#64748B", linestyle=":", lw=1.0, alpha=0.7)
ax1.text(0.03, -np.log10(0.05) + 0.16, "FDR = 0.05 cutoff", fontsize=8.3, color="#475569")
ax1.set_xlim(-1.45, 0.38)
ax1.set_ylim(-0.5, 10.6)
ax1.set_xlabel("PDAC Selectivity (Mean Chronos Score: PDAC minus Other Cancers)\n← More uniquely needed by pancreatic cancer", fontweight="bold")
ax1.set_ylabel("Statistical Confidence (−log10 FDR)", fontweight="bold")
ax1.set_title("A. Genetic Weak Spots in Pancreatic Cancer\n(DepMap 24Q4 CRISPR: 45 PDAC vs 1,131 Other Cancers)")
ax1.legend(loc="upper right", frameon=True, facecolor="white", framealpha=0.92, fontsize=8.5)

# Panel B: Cross-Platform Drug Validation (PRISM 24Q2 vs GDSC1)
def norm_name(s):
    return "".join(ch for ch in str(s).lower() if ch.isalnum())

p_map = prism_res.dropna(subset=["Drug.Name"]).copy()
p_map["norm"] = p_map["Drug.Name"].map(norm_name)
p_best = p_map.sort_values("p_welch").drop_duplicates("norm")
g_map = gdsc1_res.dropna(subset=["DRUG_NAME"]).copy()
g_map["norm"] = g_map["DRUG_NAME"].map(norm_name)
g_best = g_map.sort_values("p_welch").drop_duplicates("norm")
m = p_best.merge(g_best, on="norm", suffixes=("_prism", "_gdsc"))

is_mek = m["MOA"].astype(str).str.contains("MEK", case=False, na=False) | m["PUTATIVE_TARGET"].astype(str).str.contains("MEK", case=False, na=False)
is_chemo = m["Drug.Name"].astype(str).str.upper().isin(["GEMCITABINE", "PACLITAXEL", "OXALIPLATIN", "IRINOTECAN", "CISPLATIN", "DOCETAXEL", "DOXORUBICIN"])

ax2.axhline(0, color="#94A3B8", lw=0.9, ls="--")
ax2.axvline(0, color="#94A3B8", lw=0.9, ls="--")
ax2.fill_between([-1.3, 0], -2.45, 0, color="#ECFDF5", alpha=0.55, zorder=0)
ax2.text(-1.24, -0.32, "More effective in PDAC\nin BOTH independent screens", fontsize=8.5, color="#065F46", fontweight="bold")
ax2.text(0.10, 1.38, "More RESISTANT in PDAC\nin both screens", fontsize=8.5, color="#991B1B", fontweight="bold")

other_m = m[~is_mek & ~is_chemo]
ax2.scatter(other_m["delta_lfc"], other_m["delta_lnIC50"], s=22, color="#94A3B8", alpha=0.6, edgecolors="none", label="Other shared drugs (n=167)")
ax2.scatter(m[is_chemo]["delta_lfc"], m[is_chemo]["delta_lnIC50"], s=55, color="#DC2626", marker="s", edgecolors="black", lw=0.7, label="Standard chemotherapies", zorder=5)
ax2.scatter(m[is_mek]["delta_lfc"], m[is_mek]["delta_lnIC50"], s=70, color="#059669", marker="D", edgecolors="black", lw=0.8, label="MEK1/2 inhibitors (MAPK pathway)", zorder=6)

drug_labels = {
    "TRAMETINIB": (14, -4),
    "PD-0325901": (-16, -24),
    "SELUMETINIB": (-58, 18),
    "REFAMETINIB": (14, -14),
    "GEMCITABINE": (12, 16),
    "OXALIPLATIN": (12, -16),
}
for dname, offset in drug_labels.items():
    row = m[m["Drug.Name"].astype(str).str.upper() == dname]
    if len(row) == 0: continue
    x, y = float(row["delta_lfc"].iloc[0]), float(row["delta_lnIC50"].iloc[0])
    ax2.annotate(
        dname.title() if dname != "PD-0325901" else "PD-0325901",
        xy=(x, y), xytext=offset, textcoords="offset points",
        fontsize=8.3, fontweight="bold", color="#1E293B",
        arrowprops=dict(arrowstyle="-", color="#475569", lw=0.85),
        zorder=7
    )

ax2.set_xlim(-1.3, 0.95)
ax2.set_ylim(-2.45, 1.75)
ax2.set_xlabel("Broad PRISM 24Q2 Drug Selectivity (Δ Log2 Fold-Change)\n← Kills PDAC more than other cancers", fontweight="bold")
ax2.set_ylabel("Sanger GDSC1 Drug Selectivity (Δ Log IC50)\n← Lower dose needed in PDAC", fontweight="bold")
ax2.set_title("B. Independent Drug Validation (181 Shared Drugs)\nPRISM 24Q2 vs GDSC1 (Pearson r = 0.49, p = 2.5×10⁻¹²)")
ax2.legend(loc="lower right", frameon=True, facecolor="white", framealpha=0.92, fontsize=8.3)

fig.suptitle("Pancreatic Cancer (PDAC) Selective Vulnerabilities & Independent Drug Validation", fontsize=14, fontweight="bold", y=0.99)
plt.tight_layout(rect=[0, 0, 1, 0.95])
plt.savefig(f"{FIG}/fig1_pdac_vulnerability_map.png", dpi=300)
plt.close()

# ==============================================================================
# FIGURE 2: 3-Panel Biomarker Subgroups & Normal-Tissue Safety Window
# ==============================================================================
fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(16.0, 5.5), gridspec_kw={"width_ratios": [1.0, 1.0, 1.38]})

common_pdac = [m_id for m_id in pdac_ids if m_id in expr.index and m_id in crispr.index]
mtap_low = [m_id for m_id in common_pdac if expr.loc[m_id, "MTAP"] < 1.0]
mtap_hi  = [m_id for m_id in common_pdac if expr.loc[m_id, "MTAP"] >= 1.0]

data_a = [
    crispr.loc[mtap_hi, "PRMT5"].values,
    crispr.loc[mtap_low, "PRMT5"].values,
    crispr.loc[mtap_hi, "WDR77"].values,
    crispr.loc[mtap_low, "WDR77"].values,
]
positions = [1, 1.8, 3.0, 3.8]
colors_a = ["#94A3B8", "#2563EB", "#94A3B8", "#2563EB"]
bp = ax1.boxplot(data_a, positions=positions, widths=0.55, patch_artist=True, showfliers=False,
                 medianprops=dict(color="black", lw=1.8))
for patch, col in zip(bp["boxes"], colors_a):
    patch.set_facecolor(col)
    patch.set_alpha(0.75)
rng = np.random.default_rng(42)
for pos, vals, col in zip(positions, data_a, colors_a):
    jitter = rng.normal(0, 0.06, size=len(vals))
    ax1.scatter(pos + jitter, vals, s=18, color=col, edgecolors="black", lw=0.4, alpha=0.85, zorder=4)

ax1.set_xticks([1.4, 3.4])
ax1.set_xticklabels(["PRMT5\n(p = 0.0003)", "WDR77 (cofactor)\n(p < 0.0001)"], fontweight="bold")
ax1.set_ylabel("CRISPR Gene Effect (Chronos)\n← Stronger cancer-cell killing", fontweight="bold")
ax1.set_title("A. MTAP-Deleted PDAC Subgroup\n(31% of cell lines; 22% of TCGA patients)")
ax1.legend(handles=[
    Patch(facecolor="#94A3B8", edgecolor="black", label=f"MTAP-normal (n={len(mtap_hi)})"),
    Patch(facecolor="#2563EB", edgecolor="black", label=f"MTAP-deleted/low (n={len(mtap_low)})")
], loc="lower left", fontsize=8.4, frameon=True)

lgk_id = prism_res[prism_res["Drug.Name"] == "LGK-974"]["IDs"].iloc[0]
cl_p = sorted(set(pdac_ids) & set(prism_mat.index))
lgk_v = prism_mat.loc[cl_p, lgk_id].dropna()
fzd5_v = crispr.loc[lgk_v.index, "FZD5"]
dep_mask = fzd5_v < -0.5

ax2.axhline(-0.5, color="#94A3B8", ls="--", lw=0.9)
ax2.axvline(-0.5, color="#94A3B8", ls="--", lw=0.9)
ax2.scatter(fzd5_v[~dep_mask], lgk_v[~dep_mask], s=36, color="#94A3B8", edgecolors="black", lw=0.5, label=f"FZD5-independent (n={(~dep_mask).sum()})")
ax2.scatter(fzd5_v[dep_mask], lgk_v[dep_mask], s=65, color="#059669", edgecolors="black", lw=0.8, label=f"FZD5-dependent (n={dep_mask.sum()})", zorder=5)
offsets_b = [(8, -12), (8, 6), (8, -4), (8, 6)]
for idx_i, mid in enumerate(lgk_v[dep_mask].index):
    cname = pdac_meta.loc[mid, "CellLineName"]
    ax2.annotate(cname, xy=(fzd5_v.loc[mid], lgk_v.loc[mid]), xytext=offsets_b[idx_i % len(offsets_b)], textcoords="offset points", fontsize=8.2, fontweight="bold", color="#065F46")
ax2.set_xlabel("FZD5 CRISPR Dependency (Chronos)\n← Strongly Wnt-dependent", fontweight="bold")
ax2.set_ylabel("LGK-974 (PORCN Inhibitor) Response\n← Stronger cell killing (PRISM LFC)", fontweight="bold")
ax2.set_title("B. Wnt-Addicted PDAC Subgroup\n(FZD5 dep. predicts LGK-974 killing, p = 0.012)")
ax2.legend(loc="lower right", fontsize=8.4, frameon=True)

genes_c = ["FZD5", "CDK6", "DOCK5", "KRAS", "VPS4A", "EFR3A", "PRMT5", "RAF1", "RAB10", "MAT2A"]
sub_h = hpa.loc[genes_c].iloc[::-1]
y_pos = np.arange(len(sub_h))

ax3.barh(y_pos - 0.18, sub_h["median_all_tissues_nTPM"], height=0.35, color="#0EA5E9", alpha=0.85, label="Median across 51 healthy tissues")
ax3.barh(y_pos + 0.18, sub_h["max_vital_nTPM"], height=0.35, color="#F97316", alpha=0.85, label="Peak in vital organs (heart/brain/liver/marrow/gut)")
ax3.set_xscale("log")
ax3.set_yticks(y_pos)
ax3.set_yticklabels(sub_h.index, fontweight="bold")
ax3.set_xlabel("Healthy Human Tissue RNA Expression (nTPM, log scale)\n← Lower expression = cleaner theoretical safety window", fontweight="bold")
ax3.set_title("C. Normal-Tissue Safety Check\n(Human Protein Atlas + GTEx, 51 Healthy Tissues)")
ax3.legend(loc="upper right", fontsize=8.0, frameon=True, facecolor="white", framealpha=0.95)
for i, (med, mx, org) in enumerate(zip(sub_h["median_all_tissues_nTPM"], sub_h["max_vital_nTPM"], sub_h["highest_vital_organ"])):
    ax3.text(mx * 1.12, i + 0.18, f"{mx:.0f} ({org})", va="center", fontsize=7.6, color="#7C2D12")
ax3.set_xlim(1, 6500); ax3.set_ylim(-0.7, 11.4)

fig.suptitle("Biomarker-Matched Treatment Subgroups & Healthy-Organ Safety Profile", fontsize=13.5, fontweight="bold", y=0.99)
plt.tight_layout(rect=[0, 0, 1, 0.94])
plt.savefig(f"{FIG}/fig2_biomarker_subgroups_and_safety.png", dpi=300)
plt.close()
print("Regenerated both figures cleanly.")
