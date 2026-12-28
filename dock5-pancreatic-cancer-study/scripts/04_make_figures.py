#!/usr/bin/env python3
"""
04_make_figures.py
Generates 4 clear, plain-English, publication-grade figures for the DOCK5 pancreatic cancer study.
"""
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches

OUT = "/workspace/dock5-study/results"
DATA = "/workspace/dock5-study/data"
FIG = "/workspace/dock5-study/figures"
os.makedirs(FIG, exist_ok=True)

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 10.5,
    "axes.titlesize": 12.5,
    "axes.titleweight": "bold",
    "axes.labelsize": 11,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "figure.facecolor": "white",
    "axes.facecolor": "white",
    "savefig.dpi": 220,
})

# =============================================================================
# FIGURE 1: DOCK5 PDAC Dependency + Independent RNAi + KRAS G12D Enrichment
# =============================================================================
lin_df = pd.read_csv(f"{OUT}/dock5_by_cancer_type.csv")
pdac_df = pd.read_csv(f"{OUT}/pdac_cell_lines_dock5_full.csv", index_col=0)

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.5, 5.6), gridspec_kw={"width_ratios": [1.15, 1.0]})

# Panel A: Top 10 cancer types by DOCK5 dependency
top10 = lin_df.head(10).copy()
short_names = {
    "Pancreatic Adenocarcinoma": "Pancreatic (PDAC)",
    "Intraductal Papillary Neoplasm of the Bile Duct": "Biliary Tract",
    "Non-Small Cell Lung Cancer": "Lung (NSCLC)",
    "Pleural Mesothelioma": "Mesothelioma",
    "Bladder Urothelial Carcinoma": "Bladder",
    "Hepatocellular Carcinoma": "Liver (HCC)",
    "Non-Cancerous": "Non-Cancerous (Eye)",
    "Colorectal Adenocarcinoma": "Colorectal (CRC)",
    "Esophagogastric Adenocarcinoma": "Stomach / Esophagus",
    "Head and Neck Squamous Cell Carcinoma": "Head & Neck (HNSCC)",
    "Renal Cell Carcinoma": "Kidney (RCC)",
    "Ovarian Epithelial Tumor": "Ovarian",
}
top10["label"] = top10["disease"].map(lambda d: short_names.get(d, d[:24]))
top10 = top10.iloc[::-1]
colors_a = ["#C0392B" if "PDAC" in l else ("#E67E22" if "Biliary" in l else "#7F8C8D") for l in top10["label"]]

bars = ax1.barh(top10["label"], top10["pct_lt_neg05"], color=colors_a, edgecolor="none", height=0.68)
for bar, (_, row) in zip(bars, top10.iterrows()):
    w = bar.get_width()
    ax1.text(w + 0.9, bar.get_y() + bar.get_height()/2, f"{w:.1f}%  (n={int(row['n'])})",
             va="center", ha="left", fontsize=9.5,
             fontweight="bold" if "PDAC" in row["label"] else "normal",
             color="#1F2933")

ax1.set_xlim(0, 56)
ax1.set_xlabel("Cell lines strongly dependent on DOCK5 (Chronos < -0.5, %)")
ax1.set_title("A. DOCK5 dependency is highest in pancreatic cancer\n(DepMap 24Q4 CRISPR, 1,178 cell lines)")
ax1.grid(axis="x", linestyle="--", alpha=0.35)
ax1.set_axisbelow(True)

# Independent RNAi callout box
callout = (
    "Independent RNAi Replication\n"
    "(Project Achilles shRNA, n = 214):\n"
    "• PDAC hits: 6 / 14 (42.9%)\n"
    "• Other cancers: 5 / 200 (2.5%)\n"
    "• Odds Ratio = 29.3 (p = 9.4 × 10⁻⁶)\n"
    "• 6/6 PDAC RNAi hits confirmed in CRISPR"
)
ax1.text(0.97, 0.06, callout, transform=ax1.transAxes, fontsize=8.8,
         va="bottom", ha="right",
         bbox=dict(boxstyle="round,pad=0.55", facecolor="#FEF9E7", edgecolor="#D4AC0D", linewidth=1.2))

# Panel B: KRAS mutation subtype inside PDAC
def kras_grp(v):
    if v == "p.G12D": return "KRAS G12D"
    if v == "p.G12V": return "KRAS G12V"
    if v in ("p.G12R", "p.Q61H", "p.Q61R"): return "KRAS G12R / Q61"
    if v == "WT": return "KRAS Wild-Type"
    return "Other KRAS"

pdac_df["kras_group"] = pdac_df["KRAS_variant"].map(kras_grp)
order_b = ["KRAS G12D", "KRAS G12R / Q61", "KRAS G12V", "KRAS Wild-Type"]
pal_b = {"KRAS G12D": "#C0392B", "KRAS G12R / Q61": "#E67E22", "KRAS G12V": "#2980B9", "KRAS Wild-Type": "#7F8C8D"}

rng = np.random.default_rng(42)
positions = np.arange(len(order_b))
for i, grp in enumerate(order_b):
    vals = pdac_df.loc[pdac_df["kras_group"] == grp, "DOCK5_chronos"].dropna().values
    if len(vals) == 0:
        continue
    # Boxplot
    bp = ax2.boxplot([vals], positions=[i], widths=0.45, patch_artist=True, showfliers=False,
                     medianprops=dict(color="#111111", linewidth=2),
                     boxprops=dict(facecolor=pal_b[grp], alpha=0.22, edgecolor=pal_b[grp], linewidth=1.4),
                     whiskerprops=dict(color=pal_b[grp], linewidth=1.2),
                     capprops=dict(color=pal_b[grp], linewidth=1.2))
    jitter = rng.uniform(-0.14, 0.14, size=len(vals))
    ax2.scatter(np.full(len(vals), i) + jitter, vals, color=pal_b[grp], s=42, alpha=0.88, edgecolor="white", linewidth=0.5, zorder=3)
    pct = (vals < -0.5).mean() * 100
    ax2.text(i, 0.19, f"{pct:.0f}% dep.\n(n={len(vals)})", ha="center", va="bottom", fontsize=9,
             fontweight="bold" if grp == "KRAS G12D" else "normal", color="#1F2933")

ax2.axhline(-0.5, color="#C0392B", linestyle="--", linewidth=1.2, alpha=0.8)
ax2.text(3.45, -0.52, "Strong dependency\nthreshold (-0.5)", ha="right", va="top", fontsize=8.5, color="#C0392B")
ax2.set_xticks(positions)
ax2.set_xticklabels(order_b, fontsize=9.8)
ax2.set_ylim(-1.66, 0.38)
ax2.set_ylabel("DOCK5 CRISPR score (more negative = stronger need)")
ax2.set_title("B. Inside pancreatic cancer, KRAS G12D tumors\ndepend most strongly on DOCK5 (n = 45 lines)")
ax2.grid(axis="y", linestyle="--", alpha=0.35)
ax2.set_axisbelow(True)

# Significance bracket G12D vs G12V
ax2.plot([0, 0, 2, 2], [-1.39, -1.44, -1.44, -1.39], color="#2C3E50", linewidth=1.2)
ax2.text(1.0, -1.47, "G12D vs G12V: p = 0.0083\n(G12D vs all non-G12D: p = 0.0023)",
         ha="center", va="top", fontsize=8.7, fontweight="bold", color="#2C3E50")

fig.suptitle("DOCK5 Is a Reproducible, KRAS G12D–Enriched Vulnerability in Pancreatic Cancer",
             fontsize=14, fontweight="bold", y=0.99)
plt.tight_layout(rect=[0, 0, 1, 0.94])
fig.savefig(f"{FIG}/fig1_dock5_replication_and_kras_g12d.png", bbox_inches="tight", pad_inches=0.18)
plt.close(fig)

# =============================================================================
# FIGURE 2: What DOCK5 Does (Co-Dependencies) & Biomarker Prediction
# =============================================================================
codep = pd.read_csv(f"{OUT}/dock5_codependencies_pancancer.csv")
pos_genes = ["CRKL", "ILK", "KRAS", "NCKAP1", "CRK", "BCAR1", "TLN1", "RSU1", "RAC1", "TEAD1", "SRC", "PTK2", "ELMO2"]
neg_genes = ["PRAG1", "PTPN12", "TAOK1", "PDCD10", "AMOTL2", "AJUBA", "NF2"]
sel = pd.concat([
    codep[codep["gene"].isin(pos_genes)].sort_values("pearson_r", ascending=True),
    codep[codep["gene"].isin(neg_genes)].sort_values("pearson_r", ascending=True),
])
sel = sel.sort_values("pearson_r", ascending=True)

role_colors = {
    "KRAS": "#C0392B", "SRC": "#C0392B",
    "CRKL": "#2980B9", "CRK": "#2980B9", "BCAR1": "#2980B9", "ILK": "#2980B9", "TLN1": "#2980B9", "RSU1": "#2980B9", "PTK2": "#2980B9",
    "RAC1": "#16A085", "NCKAP1": "#16A085", "ELMO2": "#16A085",
    "TEAD1": "#8E44AD", "NF2": "#7F8C8D", "AJUBA": "#7F8C8D", "AMOTL2": "#7F8C8D", "TAOK1": "#7F8C8D", "PDCD10": "#7F8C8D", "PTPN12": "#7F8C8D", "PRAG1": "#7F8C8D",
}

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.5, 6.0), gridspec_kw={"width_ratios": [1.1, 1.0]})

bar_c = [role_colors.get(g, "#34495E") for g in sel["gene"]]
ax1.barh(sel["gene"], sel["pearson_r"], color=bar_c, height=0.7)
ax1.axvline(0, color="#2C3E50", linewidth=1.0)
ax1.set_xlim(-0.43, 0.52)
ax1.set_xlabel("CRISPR co-dependency correlation with DOCK5 (Pearson r, n = 1,178)")
ax1.set_title("A. DOCK5 works in the KRAS / focal-adhesion /\nRac1–ELMO2 / YAP–TEAD pathway")
ax1.grid(axis="x", linestyle="--", alpha=0.35)
ax1.set_axisbelow(True)

legend_handles = [
    mpatches.Patch(color="#2980B9", label="Focal adhesion scaffold (BCAR1, ILK, CRKL, TLN1, PTK2)"),
    mpatches.Patch(color="#16A085", label="Rac1 / ELMO2 / WAVE complex"),
    mpatches.Patch(color="#C0392B", label="KRAS / SRC oncogenic signaling"),
    mpatches.Patch(color="#8E44AD", label="YAP/TAZ–TEAD1 transcription"),
    mpatches.Patch(color="#7F8C8D", label="Opposing Hippo / phosphatase suppressors"),
]
ax1.legend(handles=legend_handles, loc="lower right", fontsize=8.0, frameon=True, facecolor="white", framealpha=0.92)

# Panel B: DOCK5 - DOCK1 expression balance vs DOCK5 dependency in PDAC
sub_b = pdac_df.dropna(subset=["DOCK5_expr", "DOCK1_expr", "DOCK5_chronos"]).copy()
sub_b["balance"] = sub_b["DOCK5_expr"] - sub_b["DOCK1_expr"]
is_g12d = sub_b["KRAS_variant"] == "p.G12D"

ax2.scatter(sub_b.loc[~is_g12d, "balance"], sub_b.loc[~is_g12d, "DOCK5_chronos"],
            color="#3498DB", s=58, alpha=0.82, edgecolor="white", label=f"Non-G12D PDAC (n={(~is_g12d).sum()})")
ax2.scatter(sub_b.loc[is_g12d, "balance"], sub_b.loc[is_g12d, "DOCK5_chronos"],
            color="#C0392B", s=72, alpha=0.92, edgecolor="white", label=f"KRAS G12D PDAC (n={is_g12d.sum()})")

# Trend line
m, b_int = np.polyfit(sub_b["balance"], sub_b["DOCK5_chronos"], 1)
xs = np.linspace(sub_b["balance"].min() - 0.15, sub_b["balance"].max() + 0.15, 100)
ax2.plot(xs, m * xs + b_int, color="#2C3E50", linestyle="--", linewidth=1.3, alpha=0.8)
ax2.axhline(-0.5, color="#C0392B", linestyle=":", linewidth=1.1, alpha=0.75)

# Annotate top dependent lines
for _, r in sub_b.nsmallest(5, "DOCK5_chronos").iterrows():
    ax2.annotate(r["CellLineName"], (r["balance"], r["DOCK5_chronos"]),
                 xytext=(5, -3), textcoords="offset points", fontsize=8.2, color="#2C3E50")

ax2.set_xlabel("DOCK5 minus DOCK1 expression (log2 TPM+1)")
ax2.set_ylabel("DOCK5 CRISPR score (more negative = stronger need)")
ax2.set_title("B. Higher DOCK5 relative to DOCK1 predicts\nDOCK5 dependency inside PDAC (n = 43)")
ax2.grid(True, linestyle="--", alpha=0.3)
ax2.legend(loc="upper right", fontsize=9.0, frameon=True)
ax2.text(0.03, 0.05,
         "Biomarker performance (predicting Chronos < -0.5):\n"
         "• DOCK5 mRNA alone: AUROC = 0.704 (ρ = -0.44, p = 0.003)\n"
         "• DOCK5 − DOCK1 balance: AUROC = 0.770\n"
         "• Moffitt Classical vs Basal-like: no difference (p = 0.34)",
         transform=ax2.transAxes, fontsize=8.6, va="bottom", ha="left",
         bbox=dict(boxstyle="round,pad=0.45", facecolor="#F8F9F9", edgecolor="#BDC3C7"))

fig.suptitle("How DOCK5 Works and Which Pancreatic Cancer Cells Depend on It", fontsize=14, fontweight="bold", y=0.99)
plt.tight_layout(rect=[0, 0, 1, 0.94])
fig.savefig(f"{FIG}/fig2_dock5_pathway_and_biomarkers.png", bbox_inches="tight", pad_inches=0.18)
plt.close(fig)

# =============================================================================
# FIGURE 3: Real Patient Tumors (CPTAC Proteomics + TCGA + QCMG Honest Survival)
# =============================================================================
tcga = pd.read_csv(f"{DATA}/tcga_paad_dock5.csv", index_col=0)
surv = pd.read_csv(f"{OUT}/patient_cohorts_dock5_survival.csv")

fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(15.5, 5.2), gridspec_kw={"width_ratios": [1.05, 0.9, 1.25]})

# Panel A: CPTAC-PDAC Protein co-expression (n=140)
prot_corrs = [
    ("DOCK5 mRNA vs Protein", 0.593, "#1F618D"),
    ("ITGB1 (Integrin β1)", 0.451, "#2980B9"),
    ("BCAR1 (p130Cas)", 0.414, "#2980B9"),
    ("ILK (Integrin-linked kinase)", 0.370, "#2980B9"),
    ("ELMO2 (DOCK5 partner)", 0.348, "#16A085"),
    ("YAP1 (Hippo effector)", 0.216, "#8E44AD"),
    ("RAC1 (DOCK5 substrate)", 0.195, "#16A085"),
    ("DOCK1 (Paralog)", 0.168, "#7F8C8D"),
]
prot_corrs = prot_corrs[::-1]
labels_p = [x[0] for x in prot_corrs]
vals_p = [x[1] for x in prot_corrs]
cols_p = [x[2] for x in prot_corrs]

bars_p = ax1.barh(labels_p, vals_p, color=cols_p, height=0.65)
for bar, v in zip(bars_p, vals_p):
    ax1.text(v + 0.015, bar.get_y() + bar.get_height()/2, f"ρ = {v:.2f}", va="center", fontsize=9)
ax1.set_xlim(0, 0.72)
ax1.set_xlabel("Spearman correlation with DOCK5 protein")
ax1.set_title("A. DOCK5 protein & partners co-express\nin 140/140 patient tumors (CPTAC-PDAC)")
ax1.grid(axis="x", linestyle="--", alpha=0.35)
ax1.set_axisbelow(True)

# Panel B: TCGA-PAAD KRAS-mut vs KRAS-WT DOCK5 mRNA
km1 = tcga.loc[tcga["KRAS_mut"] == 1, "DOCK5_mrna"].dropna().values
km0 = tcga.loc[tcga["KRAS_mut"] == 0, "DOCK5_mrna"].dropna().values
rng2 = np.random.default_rng(7)
for idx_g, (vals, lbl, col) in enumerate([(km0, f"KRAS Wild-Type\n(n={len(km0)})", "#7F8C8D"), (km1, f"KRAS Mutant\n(n={len(km1)})", "#C0392B")]):
    ax2.boxplot([vals], positions=[idx_g], widths=0.45, patch_artist=True, showfliers=False,
                medianprops=dict(color="#111", linewidth=2),
                boxprops=dict(facecolor=col, alpha=0.25, edgecolor=col, linewidth=1.4),
                whiskerprops=dict(color=col), capprops=dict(color=col))
    ax2.scatter(np.full(len(vals), idx_g) + rng2.uniform(-0.14, 0.14, len(vals)), vals, color=col, s=18, alpha=0.6)
ax2.set_xticks([0, 1])
ax2.set_xticklabels([f"KRAS Wild-Type\n(n={len(km0)})", f"KRAS Mutant\n(n={len(km1)})"])
ax2.set_ylabel("DOCK5 mRNA (log2 RSEM + 1)")
ax2.set_title("B. KRAS-mutant patient tumors\nexpress higher DOCK5 (TCGA-PAAD)")
ax2.text(0.5, 0.94, "Mean 9.39 vs 8.44\nMann–Whitney p = 3.7 × 10⁻⁷", transform=ax2.transAxes,
         ha="center", va="top", fontsize=9, fontweight="bold",
         bbox=dict(boxstyle="round,pad=0.35", facecolor="#FEF9E7", edgecolor="#D4AC0D"))
ax2.grid(axis="y", linestyle="--", alpha=0.35)

# Panel C: Forest plot of Cox Hazard Ratios across all 3 patient cohorts
order_s = [
    "TCGA-PAAD all (mRNA)",
    "TCGA-PAAD KRAS-mut (mRNA)",
    "CPTAC-PDAC (PROTEIN)",
    "CPTAC-PDAC (mRNA)",
    "QCMG-PAAD (mRNA)",
]
pretty_s = {
    "TCGA-PAAD all (mRNA)": "TCGA-PAAD all tumors*\n(n=176, confounded by KRAS-WT)",
    "TCGA-PAAD KRAS-mut (mRNA)": "TCGA-PAAD KRAS-mutant\n(n=109, 67 deaths)",
    "CPTAC-PDAC (PROTEIN)": "CPTAC-PDAC Protein\n(n=134, 76 deaths)",
    "CPTAC-PDAC (mRNA)": "CPTAC-PDAC mRNA\n(n=134, 76 deaths)",
    "QCMG-PAAD (mRNA)": "QCMG-PAAD mRNA\n(n=96, 60 deaths)",
}
surv_idx = surv.set_index("cohort").loc[order_s].iloc[::-1]
ys = np.arange(len(surv_idx))

for y_i, (cname, row) in enumerate(surv_idx.iterrows()):
    hr = row["cox_hr_per_sd"]
    lo = row["cox_ci_lo"]
    hi = row["cox_ci_hi"]
    pval = row["cox_p"]
    col = "#E67E22" if "all (" in cname else "#2C3E50"
    ax3.errorbar(hr, y_i, xerr=[[hr - lo], [hi - hr]], fmt="o", color=col, ecolor=col, elinewidth=2, capsize=4, markersize=7)
    ax3.text(hi + 0.04, y_i, f"HR={hr:.2f} (p={pval:.3g})", va="center", fontsize=8.8, color=col,
             fontweight="bold" if "all (" in cname else "normal")

ax3.axvline(1.0, color="#C0392B", linestyle="--", linewidth=1.2)
ax3.set_yticks(ys)
ax3.set_yticklabels([pretty_s[c] for c in surv_idx.index], fontsize=9)
ax3.set_xlim(0.55, 2.85)
ax3.set_xlabel("Overall survival HR per 1 SD higher DOCK5 (95% CI)")
ax3.set_title("C. Honest check: DOCK5 is NOT a survival\npredictor inside KRAS-mutant PDAC")
ax3.grid(axis="x", linestyle="--", alpha=0.35)

fig.suptitle("Patient Tumor Evidence Across 3 Independent Cohorts (TCGA-PAAD, CPTAC-PDAC, QCMG)",
             fontsize=14, fontweight="bold", y=0.99)
plt.tight_layout(rect=[0, 0, 1, 0.93])
fig.savefig(f"{FIG}/fig3_patient_tumors_cptac_tcga_qcmg.png", bbox_inches="tight", pad_inches=0.18)
plt.close(fig)

# =============================================================================
# FIGURE 4: Druggability Gap, Drug-Response Associations & Healthy Organ Safety
# =============================================================================
hpa = pd.read_csv(f"{OUT}/hpa_normal_tissues_dock5_family.csv", index_col=0)

fig = plt.figure(figsize=(13.8, 6.8))
gs = fig.add_gridspec(2, 2, height_ratios=[3.6, 1.25], width_ratios=[1.08, 1.0], hspace=0.38, wspace=0.28)
ax1 = fig.add_subplot(gs[0, 0])
ax2 = fig.add_subplot(gs[0, 1])
ax1_box = fig.add_subplot(gs[1, 0]); ax1_box.axis("off")
ax2_box = fig.add_subplot(gs[1, 1]); ax2_box.axis("off")

# Panel A: Drug sensitivity associations (PRISM + GDSC1 pan-cancer) & Potency Gap
drug_rows = [
    ("MRTX1133 (KRAS G12D inh., PRISM)", 0.147, "FDR = 0.036", "#C0392B"),
    ("EphB4_9721 (GDSC1)", 0.216, "FDR = 9.2e-6", "#2980B9"),
    ("PD0325901 (MEK inh., GDSC1)", 0.191, "FDR = 5.6e-5", "#E67E22"),
    ("Trametinib (MEK inh., GDSC1)", 0.177, "FDR = 2.5e-4", "#E67E22"),
    ("Selumetinib (MEK inh., GDSC1)", 0.172, "FDR = 2.3e-4", "#E67E22"),
    ("Dasatinib (SRC inh., GDSC1)", 0.171, "FDR = 0.036", "#8E44AD"),
    ("Refametinib (MEK inh., GDSC1)", 0.166, "FDR = 3.6e-4", "#E67E22"),
][::-1]

bars_d = ax1.barh([x[0] for x in drug_rows], [x[1] for x in drug_rows], color=[x[3] for x in drug_rows], height=0.62)
for bar, (_, r, fdr_txt, _) in zip(bars_d, drug_rows):
    ax1.text(r + 0.005, bar.get_y() + bar.get_height()/2, f"r = {r:.2f} ({fdr_txt})", va="center", fontsize=8.8)

ax1.set_xlim(0, 0.33)
ax1.set_xlabel("Pan-cancer sensitivity correlation with DOCK5 dependency (r)")
ax1.set_title("A. Existing drugs that kill DOCK5-dependent cells\n(KRAS G12D, MEK & SRC inhibitors — no PDAC-only hit)")
ax1.grid(axis="x", linestyle="--", alpha=0.35)
ax1.set_axisbelow(True)

chem_box = (
    "Direct DOCK5 Druggability Reality Check:\n"
    "• Clinical trials targeting DOCK5: 0\n"
    "• Cryo-EM structures solved: PDB 7DPA (3.8 Å), 8ZJ2\n"
    "• Open Targets pocket score: NO deep classic pocket\n"
    "• ChEMBL human DOCK5 best IC50: 8,000 nM (8 µM)\n"
    "  (vs 8 nM for DOCK2 — a ~1,000× potency gap)\n"
    "• Realistic path: PROTAC degrader or optimized\n"
    "  allosteric DHR-2 / ELMO2-interface inhibitor"
)
ax1_box.text(0.0, 0.95, chem_box, transform=ax1_box.transAxes, fontsize=8.8, va="top", ha="left",
             bbox=dict(boxstyle="round,pad=0.55", facecolor="#FDEDEC", edgecolor="#C0392B", linewidth=1.1))

# Panel B: Healthy organ expression (HPA + GTEx consensus)
organs = ["kidney", "pancreas", "cerebral cortex", "heart muscle", "colon", "lung", "small intestine", "liver", "bone marrow", "spleen"]
hpa_sub = hpa.loc[[o for o in organs if o in hpa.index]]
y_o = np.arange(len(hpa_sub))
w = 0.36
ax2.barh(y_o + w/2, hpa_sub["DOCK5"], height=w, color="#16A085", label="DOCK5")
ax2.barh(y_o - w/2, hpa_sub["DOCK1"], height=w, color="#BDC3C7", label="DOCK1 (paralog)")

for i, (t, row) in enumerate(hpa_sub.iterrows()):
    ax2.text(row["DOCK5"] + 0.4, i + w/2, f"{row['DOCK5']:.1f}", va="center", fontsize=8.5, color="#0E6251", fontweight="bold")

ax2.set_yticks(y_o)
ax2.set_yticklabels([o.title() for o in hpa_sub.index], fontsize=9.5)
ax2.set_xlim(0, 26)
ax2.set_xlabel("Healthy human tissue RNA expression (consensus nTPM)")
ax2.set_title("B. DOCK5 is low in healthy pancreas & vital organs\n(highest in spleen & bone marrow)")
ax2.legend(loc="lower right", fontsize=9)
ax2.grid(axis="x", linestyle="--", alpha=0.35)
ax2.set_axisbelow(True)

safety_box = (
    "Safety Watch-Outs (Mouse Knockouts):\n"
    "• Mice survive without Dock5 (viable)\n"
    "• Osteoclast bone-resorption defect\n"
    "  (increased bone mass / osteopetrosis)\n"
    "• Lens / cataract phenotype in Dock5 mutants\n"
    "• Neutrophil & mast-cell signaling roles"
)
ax2_box.text(0.0, 0.95, safety_box, transform=ax2_box.transAxes, fontsize=8.8, va="top", ha="left",
             bbox=dict(boxstyle="round,pad=0.55", facecolor="#FEF9E7", edgecolor="#D4AC0D", linewidth=1.1))

fig.suptitle("Targeting DOCK5: Drug-Response Signals, Chemistry Gap & Safety Profile", fontsize=14, fontweight="bold", y=0.99)
plt.tight_layout(rect=[0, 0, 1, 0.94])
fig.savefig(f"{FIG}/fig4_druggability_drugs_and_safety.png", bbox_inches="tight", pad_inches=0.18)
plt.close(fig)

print("Generated all 4 figures successfully!")
