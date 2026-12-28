#!/usr/bin/env python3
"""
Generate 3 publication-quality figures (300 DPI) for the Pan-Cancer Co-Mutation
Survival Epistasis Audit & Pediatric/AYA Actionable Alteration Gap Analysis.
"""
import json
import os
import warnings
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from lifelines import KaplanMeierFitter

warnings.filterwarnings("ignore")

from pathlib import Path
BASE_DIR = Path(__file__).resolve().parent.parent
DATA_DIR = str(BASE_DIR / "data")
RES_DIR = str(BASE_DIR / "results")
FIG_DIR = str(BASE_DIR / "figures")
os.makedirs(FIG_DIR, exist_ok=True)

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 10,
    "axes.titlesize": 11.5,
    "axes.titleweight": "bold",
    "axes.labelsize": 10.5,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "figure.facecolor": "white",
    "axes.facecolor": "white",
})

# =========================================================
# FIGURE 1: FALSE EPISTASIS COLLAPSE + MULTI-STAGE FOREST PLOT
# =========================================================
disc = pd.read_csv(f"{RES_DIR}/part1_discovery_all_pairs.csv")
low = pd.read_csv(f"{RES_DIR}/part1_discovery_lowtmb_all_pairs.csv")

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14.8, 6.4), gridspec_kw={"width_ratios": [1.05, 1.25]})

# Panel A: Volcano comparison (All-TMB vs TMB<10)
disc["neglog10_fdr"] = -np.log10(np.clip(disc["fdr_AB"], 1e-16, 1.0))
low["neglog10_fdr"] = -np.log10(np.clip(low["fdr_AB"], 1e-16, 1.0))

ax1.scatter(
    np.log2(disc["hr_AB"]), disc["neglog10_fdr"],
    c="#94a3b8", alpha=0.45, s=26, edgecolors="none",
    label="All TMB (n=43,609): 163/279 FDR<0.05 (95% HR<1)"
)
sig_low = low[low["fdr_AB"] < 0.05]
ns_low = low[low["fdr_AB"] >= 0.05]
ax1.scatter(
    np.log2(ns_low["hr_AB"]), ns_low["neglog10_fdr"],
    c="#3b82f6", alpha=0.35, s=24, edgecolors="none"
)
ax1.scatter(
    np.log2(sig_low["hr_AB"]), sig_low["neglog10_fdr"],
    c="#dc2626", alpha=0.9, s=44, edgecolors="white", linewidths=0.5,
    label="TMB < 10 only (n=37,498): 21/145 FDR<0.05 (-87%)"
)
ax1.axhline(-np.log10(0.05), color="#334155", linestyle="--", linewidth=1.0, alpha=0.8)
ax1.axvline(0.0, color="#64748b", linestyle=":", linewidth=1.0)
ax1.text(1.28, -np.log10(0.05) + 0.35, "FDR = 0.05", fontsize=8.5, color="#334155", ha="right")

ann_map = {
    ("IDH1", "TERT"): (-0.08, 1.6, "IDH1×TERT\n(Glioma ctrl)"),
    ("TP53", "APC"): (-0.05, 1.9, "TP53×APC\n(Simpson's)"),
    ("PTEN", "ARID1A"): (-0.75, -1.8, "PTEN×ARID1A\n(Simpson's)"),
    ("APC", "BRAF"): (-0.32, 1.4, "APC×BRAF\n(MSS CRC)"),
    ("TP53", "BRAF"): (0.08, -2.0, "TP53×BRAF"),
    ("TP53", "ATRX"): (-0.42, -1.9, "TP53×ATRX\n(Glioma)"),
}
for _, r in sig_low.iterrows():
    key = (r["geneA"], r["geneB"])
    if key in ann_map:
        dx, dy, txt = ann_map[key]
        x, y = np.log2(r["hr_AB"]), r["neglog10_fdr"]
        ax1.annotate(
            txt, xy=(x, y), xytext=(x + dx, y + dy),
            fontsize=8, fontweight="bold", color="#1e293b",
            arrowprops=dict(arrowstyle="-", color="#64748b", lw=0.7)
        )

ax1.set_xlim(-2.1, 1.38)
ax1.set_ylim(-0.3, 16.5)
ax1.set_xlabel("Interaction Effect Size: log₂(HR_int)   [<0 Protective | >0 Synergistic]")
ax1.set_ylabel("-log₁₀(Benjamini-Hochberg FDR)")
ax1.set_title("A. Hypermutator Confounding Creates 140+ False Hits")
ax1.legend(loc="upper left", fontsize=8.4, frameon=True, framealpha=0.92)

# Panel B: Multi-Stage Audit Forest Plot
audit_items = [
    ("IDH1 × TERT\n(Glioma positive ctrl)",    0.43, 0.29, 0.29, np.nan),
    ("TP53 × ATRX\n(Glioma subtype)",          0.71, 0.60, 0.56, 0.80),
    ("APC × ATM\n(MSS CRC, putative)",         0.62, 0.74, 0.51, 0.59),
    ("TP53 × KEAP1\n(NSCLC ceiling effect)",   0.55, 0.71, 0.71, 0.77),
    ("APC × BRAF\n(MSS CRC synergistic)",      1.07, 2.04, 1.56, 0.92),
    ("TP53 × APC\n(Simpson's paradox)",        0.72, 0.66, 1.00, 1.00),
    ("PTEN × ARID1A\n(Simpson's paradox)",     0.48, 0.48, 0.83, 0.56),
    ("PIK3CA × ARID1A\n(Hypermutator)",        0.72, 0.88, 1.09, 0.60),
    ("ATM × IDH1\n(Passenger-collapsed)",      2.00, 2.31, np.nan, 3.49),
]

y_pos = np.arange(len(audit_items))[::-1]
offsets = [0.21, 0.07, -0.07, -0.21]
colors = ["#94a3b8", "#f59e0b", "#0f766e", "#6366f1"]
markers = ["o", "s", "D", "^"]
labels_b = [
    "MSK-50K Pan-Cancer (All TMB)",
    "MSK-50K Pan-Cancer (TMB < 10)",
    "MSK-50K Within-Cancer-Type (TMB < 10)",
    "TCGA Independent Validation"
]

ax2.axvline(1.0, color="#334155", linestyle="--", linewidth=1.1)
ax2.axhspan(-0.5, 3.5, color="#fef2f2", alpha=0.65, zorder=0)
ax2.axhspan(3.5, 8.5, color="#f0fdf4", alpha=0.65, zorder=0)

seen_k = set()
for idx, (name, h_all, h_low, h_ct, h_tcga) in enumerate(audit_items):
    y = y_pos[idx]
    vals = [h_all, h_low, h_ct, h_tcga]
    for k, v in enumerate(vals):
        if pd.notna(v):
            ax2.scatter(
                v, y + offsets[k], color=colors[k], marker=markers[k],
                s=60 if k == 2 else 46, zorder=4, edgecolors="white", linewidths=0.5,
                label=labels_b[k] if k not in seen_k else None
            )
            seen_k.add(k)
    ax2.axhline(y - 0.5, color="#e2e8f0", linewidth=0.6, zorder=1)

ax2.set_xscale("log")
ax2.set_xticks([0.25, 0.5, 1.0, 2.0, 3.5])
ax2.xaxis.set_major_formatter(matplotlib.ticker.FormatStrFormatter("%.2g"))
ax2.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
ax2.set_xlim(0.22, 4.3)
ax2.set_yticks(y_pos)
ax2.set_yticklabels([x[0] for x in audit_items], fontsize=8.8)
ax2.set_xlabel("Interaction Hazard Ratio (HR_int, log scale)   [1.0 = No Interaction]")
ax2.set_title("B. Multi-Stage Audit: Separating Real Epistasis from Artifacts")
ax2.text(4.05, 8.25, "Survives\nWithin-CT", fontsize=8.5, fontweight="bold", color="#166534", ha="right", va="top")
ax2.text(4.05, 3.25, "Exposed\nArtifacts", fontsize=8.5, fontweight="bold", color="#991b1b", ha="right", va="top")
ax2.legend(loc="upper center", bbox_to_anchor=(0.48, -0.15), ncol=2, fontsize=8.2, frameon=True, framealpha=0.95)

fig.suptitle("Pan-Cancer Co-Mutation Survival Epistasis Audit Across 53,300 Patients (MSK-IMPACT 50K & TCGA)", fontsize=13, fontweight="bold", y=0.985)
plt.tight_layout(rect=[0, 0, 1, 0.95])
plt.savefig(f"{FIG_DIR}/fig1_false_epistasis_waterfall.png", dpi=300, bbox_inches="tight")
plt.close()

# =========================================================
# FIGURE 2: POSITIVE CONTROL KM (IDH1xTERT) + SIMPSON'S PARADOX (TP53xAPC)
# =========================================================
msk_c = pd.read_parquet(f"{DATA_DIR}/msk50k_clinical.parquet")
msk_m = pd.read_parquet(f"{DATA_DIR}/msk50k_mutations.parquet")
VALID_MUT_TYPES = {
    "Missense_Mutation", "Nonsense_Mutation", "Frame_Shift_Del", "Frame_Shift_Ins",
    "Splice_Site", "Splice_Region", "In_Frame_Del", "In_Frame_Ins",
    "Translation_Start_Site", "Nonstop_Mutation"
}
msk_m = msk_m[msk_m["mutationType"].isin(VALID_MUT_TYPES) | ((msk_m["gene"]=="TERT") & (msk_m["mutationType"]=="5'Flank"))]
msk_c["_pri"] = (msk_c["SAMPLE_TYPE"] == "Primary").astype(int)
msk_c = msk_c.sort_values(["patientId", "_pri", "sampleId"], ascending=[True, False, True]).drop_duplicates("patientId").drop(columns=["_pri"]).reset_index(drop=True)
msk_c["os_months"] = pd.to_numeric(msk_c["OS_MONTHS"], errors="coerce")
msk_c["os_event"] = msk_c["OS_STATUS"].map({"0:LIVING": 0, "1:DECEASED": 1})
msk_c["tmb"] = pd.to_numeric(msk_c["TMB_SCORE"], errors="coerce")
msk_c.loc[msk_c["tmb"] < 0, "tmb"] = np.nan
msk_c = msk_c.dropna(subset=["os_months", "os_event", "tmb", "CANCER_TYPE"])
msk_c = msk_c[(msk_c["os_months"] > 0) & (msk_c["tmb"] < 10)].reset_index(drop=True)

for g in ["IDH1", "TERT"]:
    s = set(msk_m[msk_m["gene"] == g]["sampleId"])
    msk_c[g] = msk_c["sampleId"].isin(s).astype(int)

glioma = msk_c[msk_c["CANCER_TYPE"] == "Glioma"].copy()

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14.0, 5.8), gridspec_kw={"width_ratios": [1.15, 1.0]})

km_groups = [
    ((glioma["IDH1"]==1) & (glioma["TERT"]==1), "IDH1+ / TERT+ (Oligodendroglioma-like)", "#0f766e", "-"),
    ((glioma["IDH1"]==1) & (glioma["TERT"]==0), "IDH1+ / TERT- (Astrocytoma-like)",       "#2563eb", "--"),
    ((glioma["IDH1"]==0) & (glioma["TERT"]==0), "IDH1- / TERT- (Double WT)",              "#64748b", ":"),
    ((glioma["IDH1"]==0) & (glioma["TERT"]==1), "IDH1- / TERT+ (GBM-like)",               "#dc2626", "-"),
]
kmf = KaplanMeierFitter()
for mask, lbl, col, ls in km_groups:
    sub = glioma[mask]
    kmf.fit(sub["os_months"], event_observed=sub["os_event"], label=f"{lbl} (n={len(sub)})")
    kmf.plot_survival_function(ax=ax1, ci_show=True, color=col, linestyle=ls, linewidth=2.0, ci_alpha=0.14)

ax1.set_xlim(0, 72)
ax1.set_ylim(0, 1.03)
ax1.set_xlabel("Overall Survival (Months)")
ax1.set_ylabel("Survival Probability")
ax1.set_title("A. Positive Control: IDH1 × TERT in Glioma (TMB < 10)\nAdjusted HR_int = 0.29 (p = 3.8×10⁻⁷)")
ax1.legend(loc="lower left", fontsize=8.4, frameon=True, framealpha=0.92)
ax1.grid(alpha=0.2)

ct_data = [
    ("Pan-Cancer Pooled\n(MSK TMB<10, n=2,669)",     0.66, 0.58, 0.75, "#dc2626"),
    ("Within-CT Meta-Analysis\n(6 types, I²=0%)",    1.02, 0.85, 1.22, "#0f766e"),
    ("TCGA Validation\n(TMB<10, n=306)",             1.00, 0.71, 1.41, "#6366f1"),
    ("Colorectal Cancer\n(n=2,309; 87% of pairs)",   1.00, 0.78, 1.28, "#334155"),
    ("NSCLC (n=62)",                                 1.04, 0.61, 1.77, "#334155"),
    ("Esophagogastric (n=54)",                       0.74, 0.34, 1.62, "#334155"),
    ("Prostate (n=37)",                              1.31, 0.77, 2.22, "#334155"),
    ("Breast (n=26)",                                0.77, 0.33, 1.81, "#334155"),
    ("Unknown Primary (n=25)",                       1.12, 0.54, 2.33, "#334155"),
]
yp = np.arange(len(ct_data))[::-1]
ax2.axvline(1.0, color="#334155", linestyle="--", linewidth=1.1)
for i, (lbl, hr, lo, hi, col) in enumerate(ct_data):
    y = yp[i]
    ax2.errorbar(hr, y, xerr=[[hr - lo], [hi - hr]], fmt="o" if i > 0 else "D",
                 color=col, ecolor=col, elinewidth=1.8, capsize=3.5, markersize=6.5)
    ax2.text(hi * 1.07, y, f"HR={hr:.2f}", va="center", fontsize=8.5, color=col, fontweight="bold" if i < 3 else "normal")

ax2.axhline(5.5, color="#94a3b8", linestyle=":", linewidth=1.0)
ax2.set_xscale("log")
ax2.set_xticks([0.4, 0.7, 1.0, 1.5, 2.5])
ax2.xaxis.set_major_formatter(matplotlib.ticker.FormatStrFormatter("%.2g"))
ax2.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
ax2.set_xlim(0.3, 3.8)
ax2.set_yticks(yp)
ax2.set_yticklabels([x[0] for x in ct_data], fontsize=8.6)
ax2.set_xlabel("TP53 × APC Interaction HR (95% CI)")
ax2.set_title("B. Simpson's Paradox: TP53 × APC Within Cancer Types")

plt.tight_layout()
plt.savefig(f"{FIG_DIR}/fig2_simpsons_paradox_and_km.png", dpi=300, bbox_inches="tight")
plt.close()

# =========================================================
# FIGURE 3: PEDIATRIC & AYA ACTIONABLE POINT/INDEL GAP
# =========================================================
p2 = pd.read_csv(f"{RES_DIR}/part2_pediatric_aya_actionable_gap.csv")

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14.5, 6.0), gridspec_kw={"width_ratios": [1.22, 1.0]})

labels_p2 = [
    "Pediatric Primary/Mixed\n(DKFZ 2017, n=876)",
    "Pediatric Relapsed/Refract.\n(MAPPYACTS 2022, n=674)",
    "Pediatric <18\n(MSK-50K, n=1,152)",
    "AYA 18–39\n(MSK-50K, n=5,326)",
    "Older Adult ≥40\n(MSK-50K, n=40,000)",
    "AYA <40*\n(TCGA, n=1,034)",
    "Older Adult ≥40\n(TCGA, n=8,767)",
]
y = np.arange(len(labels_p2))[::-1]
act_pct = p2["actionable_pct"].values
ci_lo = act_pct - p2["actionable_ci_lo"].values
ci_hi = p2["actionable_ci_hi"].values - act_pct
comut_pct = p2["comut_2plus_pct"].values

bar_colors = ["#0284c7", "#0284c7", "#38bdf8", "#f59e0b", "#475569", "#fbbf24", "#64748b"]
ax1.barh(y, act_pct, height=0.58, color=bar_colors, edgecolor="white", alpha=0.92)
ax1.errorbar(act_pct, y, xerr=[ci_lo, ci_hi], fmt="none", ecolor="#0f172a", elinewidth=1.4, capsize=3)

for i, (val_a, val_c) in enumerate(zip(act_pct, comut_pct)):
    ax1.text(val_a + ci_hi[i] + 1.0, y[i], f"{val_a:.1f}%  (≥2 drivers: {val_c:.1f}%)", va="center", fontsize=8.6, fontweight="bold", color="#1e293b")

ax1.set_yticks(y)
ax1.set_yticklabels(labels_p2, fontsize=8.8)
ax1.set_xlim(0, 68)
ax1.set_xlabel("Patients with Curated FDA/OncoKB Actionable Point/Indel Mutation (%)")
ax1.set_title("A. 7.4-Fold Pediatric Actionable Point/Indel Gap Across 4 Cohorts")
ax1.text(0.0, -0.17, "*TCGA AYA (41.6%) reflects cohort sampling (40% LGG + Thyroid with IDH1 R132 / BRAF V600). Fusions & CNAs excluded.", transform=ax1.transAxes, fontsize=8, color="#475569", style="italic")

strata_keys = [
    ("Pediatric <18\n(MSK+DKFZ+MAP)", [0, 1, 2]),
    ("AYA 18–39\n(MSK-50K)", [3]),
    ("Older Adult ≥40\n(MSK-50K)", [4]),
]
target_order = ["BRAF V600", "IDH1 R132", "PIK3CA hotspot", "KRAS G12C", "EGFR canonical", "ERBB2 activating", "Other"]
t_colors = ["#0284c7", "#7c3aed", "#f59e0b", "#dc2626", "#10b981", "#ec4899", "#94a3b8"]

matrix = []
for lbl, idxs in strata_keys:
    tot = sum(p2.loc[i, "actionable_n"] for i in idxs)
    counts = {k: 0 for k in target_order}
    for i in idxs:
        d = json.loads(p2.loc[i, "top_actionable"])
        for k, v in d.items():
            if k in counts:
                counts[k] += v
    known_sum = sum(counts[k] for k in target_order[:-1])
    counts["Other"] = max(0, tot - known_sum)
    matrix.append([100.0 * counts[k] / tot for k in target_order])

matrix = np.array(matrix)
x = np.arange(len(strata_keys))
bottom = np.zeros(len(strata_keys))
for j, t in enumerate(target_order):
    ax2.bar(x, matrix[:, j], bottom=bottom, width=0.52, label=t, color=t_colors[j], edgecolor="white")
    for i in range(len(strata_keys)):
        if matrix[i, j] >= 7.0:
            ax2.text(x[i], bottom[i] + matrix[i, j] / 2, f"{matrix[i, j]:.0f}%", ha="center", va="center", color="white", fontsize=8.5, fontweight="bold")
    bottom += matrix[:, j]

ax2.set_xticks(x)
ax2.set_xticklabels([s[0] for s in strata_keys], fontsize=9.2)
ax2.set_ylim(0, 105)
ax2.set_ylabel("Share of Actionable Point/Indel Alterations (%)")
ax2.set_title("B. Actionable Target Spectrum Shifts Across Age Groups")
ax2.legend(loc="upper center", bbox_to_anchor=(0.5, -0.15), ncol=3, fontsize=8.2, frameon=False)

plt.tight_layout()
plt.savefig(f"{FIG_DIR}/fig3_pediatric_aya_actionable_gap.png", dpi=300, bbox_inches="tight")
plt.close()
print("ALL 3 FIGURES GENERATED SUCCESSFULLY!")
