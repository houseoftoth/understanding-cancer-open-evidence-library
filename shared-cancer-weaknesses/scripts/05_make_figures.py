#!/usr/bin/env python3
"""Figures for 'Shared Weaknesses Across Cancers' (Sasha Toth).

Reads the CSV files in ../results and writes three PNG figures to ../figures.
Labels are deliberately descriptive: correlations and unions of separate
CRISPR dependencies, not tested drug combinations or proven safety.
"""
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RES = os.path.join(ROOT, "results")
FIG = os.path.join(ROOT, "figures")
os.makedirs(FIG, exist_ok=True)

plt.rcParams.update({
    "font.size": 10, "axes.titlesize": 11, "axes.titleweight": "bold",
    "axes.spines.top": False, "axes.spines.right": False, "figure.facecolor": "white",
})

# ---------------- Figure 1 ----------------
pers = pd.read_csv(os.path.join(RES, "axisB_persister_selective_vulnerabilities.csv"), index_col=0)
epi = pd.read_csv(os.path.join(RES, "axisB_epithelial_bulk_vulnerabilities.csv"), index_col=0)
traps = pd.read_csv(os.path.join(RES, "two_hit_evolutionary_traps.csv"))

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.5, 5.6), gridspec_kw={"width_ratios": [1.1, 1.0]})
gp = ["ELMO2", "ITGAV", "CDS2", "FERMT2", "PTK2", "JUN", "ITGB5", "FGFR1"]
ge = ["STX4", "STXBP3", "KLF5", "SNAP23", "RAB10"]
comb = pd.concat([
    pers.loc[[g for g in gp if g in pers.index], "r_partial_persister"],
    epi.loc[[g for g in ge if g in epi.index], "r_partial_persister"],
]).sort_values()
ax1.barh(np.arange(len(comb)), comb.values, color=["#c0392b" if v < 0 else "#2980b9" for v in comb.values], height=0.68)
ax1.axvline(0, color="#333333", lw=1.0)
ax1.set_yticks(np.arange(len(comb)))
ax1.set_yticklabels(comb.index, fontweight="bold")
ax1.set_xlim(-0.62, 0.52)
ax1.set_xlabel("Partial correlation of CRISPR gene effect with mesenchymal score\n(controlled for cancer type)")
ax1.set_title("A. Opposite dependencies along the mesenchymal score\n(940 solid tumor cell lines, 20 cancer types)")
for i, (g, v) in enumerate(comb.items()):
    ax1.text(v + (-0.015 if v < 0 else 0.015), i, f"{v:+.2f}", va="center", ha="right" if v < 0 else "left", fontsize=8.5)
ax1.text(-0.60, len(comb) - 0.4, "More essential in\nmesenchymal-high lines", color="#c0392b", fontsize=9, fontweight="bold", va="top")
ax1.text(0.50, 0.1, "More essential in\nmesenchymal-low lines", color="#2980b9", fontsize=9, fontweight="bold", ha="right", va="bottom")

def pair(a, b):
    r = traps[((traps.target_A == a) & (traps.target_B == b))]
    return float(r["cov_either"].iloc[0]) * 100

labels = ["CDS2 alone", "STX4 alone", "CDS2 or STX4", "PTK2 or STX4", "ITGAV or STX4", "4-gene union", "PTK2 knockout", "Defactinib"]
vals = [float(traps.cov_A[traps.target_A.eq("CDS2") & traps.target_B.eq("STX4")].iloc[0]) * 100,
        float(traps.cov_B[traps.target_A.eq("CDS2") & traps.target_B.eq("STX4")].iloc[0]) * 100,
        pair("CDS2", "STX4"), pair("PTK2", "STX4"), pair("ITGAV", "STX4")]
panel = pd.read_csv(os.path.join(RES, "panel4_coverage_by_lineage.csv"))
vals.append(float(np.average(panel["mean"], weights=panel["count"])) * 100)
vals += [float(pers.loc["PTK2", "frac_dep05_high_persister"]) * 100]
st = pd.read_csv(os.path.join(RES, "prism_statins_and_trap_drugs.csv"))
vals.append(float(st.loc[st.drug.eq("DEFACTINIB"), "frac_kill_hi_lfc1"].iloc[0]) * 100)
cols = ["#e67e22", "#3498db", "#8e44ad", "#6c3483", "#5b2c6f", "#16a085", "#c0392b", "#95a5a6"]
bars = ax2.bar(np.arange(len(vals)), vals, color=cols, width=0.65)
ax2.set_xticks(np.arange(len(vals)))
ax2.set_xticklabels(labels, rotation=35, ha="right", fontsize=8.5)
ax2.set_ylim(0, 100)
ax2.set_ylabel("% of solid tumor cell lines")
ax2.text(0.0, -0.40, "Unions: lines dependent on at least one of the genes. Last two bars: mesenchymal-high lines only.\n4-gene union = CDS2, PTDSS1, RPP25L or UXS1.", transform=ax2.transAxes, fontsize=7.8, color="#444444")
ax2.set_title("B. Share of lines with CRISPR gene effect < -0.5\n(defactinib: share with PRISM log-fold change < -1; different assay)")
for b, v in zip(bars, vals):
    ax2.text(b.get_x() + b.get_width() / 2, v + 1.5, f"{v:.1f}%", ha="center", va="bottom", fontsize=8.5, fontweight="bold")
ax2.axvline(5.5, color="#888888", ls="--", lw=1.0)
plt.tight_layout(pad=1.6)
plt.savefig(os.path.join(FIG, "fig1_mesenchymal_axis_and_dependency_unions.png"), dpi=180, bbox_inches="tight")
plt.close()

# ---------------- Figure 2 ----------------
bio = pd.read_csv(os.path.join(RES, "pancancer_target_biomarkers.csv")).set_index("target")
hpa = pd.read_csv(os.path.join(RES, "hpa_targets_and_backup_paralogs.csv"), index_col=0)
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.8, 5.4), gridspec_kw={"width_ratios": [1.05, 1.15]})
targets = ["RPP25L", "CDS2", "STX4", "CYB5B", "UXS1", "PTDSS1"]
tl = ["RPP25L\n(RPP25 very low)", "CDS2\n(CDS1 very low)", "STX4\n(STX2 very low)", "CYB5B\n(CYB5A very low)", "UXS1\n(UGDH high)", "PTDSS1\n(ZHX3 very low)"]
pos = [bio.loc[g, "dep05_in_pos"] * 100 for g in targets]
neg = [bio.loc[g, "dep05_in_neg"] * 100 for g in targets]
sr = [bio.loc[g, "sanger_biomarker_r"] for g in targets]
x = np.arange(len(targets)); w = 0.36
ax1.bar(x - w / 2, pos, width=w, color="#1f77b4", label="Biomarker-positive lines")
ax1.bar(x + w / 2, neg, width=w, color="#bdc3c7", label="Biomarker-negative lines")
ax1.set_xticks(x); ax1.set_xticklabels(tl, fontsize=8, rotation=30, ha="right")
ax1.set_ylim(0, 125)
ax1.set_ylabel("% of cell lines with CRISPR gene effect < -0.5")
ax1.set_title("A. Dependency by biomarker status (DepMap CRISPR)\nSanger Project Score correlation with the biomarker shown above")
ax1.legend(loc="upper right", frameon=False, fontsize=8.5)
for i, (vp, vn, s) in enumerate(zip(pos, neg, sr)):
    ax1.text(i - w / 2, vp + 1.5, f"{vp:.0f}%", ha="center", fontsize=8.2, fontweight="bold", color="#1f77b4")
    ax1.text(i + w / 2, vn + 1.5, f"{vn:.0f}%", ha="center", fontsize=8, color="#555555")
    ax1.text(i, max(vp, vn) + 9, f"Sanger r={s:+.2f}", ha="center", fontsize=7.5, color="#2c3e50", style="italic")

organs = ["cerebral cortex", "heart muscle", "liver", "kidney", "lung", "bone marrow"]
backup = ["CYB5A", "PTDSS2", "STX2", "RPP25", "CDS1", "UGDH"]
rl = ["CYB5A (backup for CYB5B)", "PTDSS2 (backup for PTDSS1)", "STX2 (backup for STX4)",
      "RPP25 (backup for RPP25L)", "CDS1 (backup for CDS2)", "UGDH (linked to UXS1 dependency)"]
mat = hpa.loc[backup, organs].values.astype(float)
im = ax2.imshow(np.log10(mat + 0.1), cmap="RdYlGn", aspect="auto", vmin=-0.5, vmax=2.2)
ax2.set_xticks(range(6)); ax2.set_xticklabels(["Brain", "Heart", "Liver", "Kidney", "Lung", "Bone\nmarrow"], fontweight="bold")
ax2.set_yticks(range(6)); ax2.set_yticklabels(rl, fontsize=8.5)
ax2.set_title("B. RNA level (nTPM) of backup genes in six healthy tissues\nHuman Protein Atlas; low RNA is a predicted risk, not measured toxicity")
for r in range(6):
    for c in range(6):
        v = mat[r, c]
        low = backup[r] in ("RPP25", "CDS1", "PTDSS2", "STX2") and v < 1.0
        ax2.text(c, r, f"{v:.1f}" if v < 100 else f"{v:.0f}", ha="center", va="center", fontsize=8.5,
                 fontweight="bold" if low else "normal",
                 color="white" if (np.log10(v + 0.1) < 0.15 or np.log10(v + 0.1) > 1.9) else "black")
        if low:
            ax2.add_patch(plt.Rectangle((c - 0.48, r - 0.48), 0.96, 0.96, fill=False, edgecolor="#c0392b", lw=2.0))
cb = plt.colorbar(im, ax=ax2, fraction=0.04, pad=0.03); cb.set_label("log10(nTPM + 0.1)", fontsize=8.5)
plt.tight_layout(pad=1.6)
plt.savefig(os.path.join(FIG, "fig2_biomarker_dependency_and_backup_gene_rna.png"), dpi=180, bbox_inches="tight")
plt.close()

# ---------------- Figure 3 ----------------
tcga = pd.read_csv(os.path.join(RES, "tcga_pancancer_patient_validation.csv")).sort_values("r_persister_vs_CDS1")
rep = pd.read_csv(os.path.join(RES, "prism_statin_replicates_by_screen.csv"))
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.8, 5.4), gridspec_kw={"width_ratios": [1.0, 1.15]})
ax1.barh(np.arange(len(tcga)), tcga.r_persister_vs_CDS1.values, color="#8e44ad", height=0.65)
ax1.axvline(0, color="#333333", lw=1)
ax1.set_yticks(np.arange(len(tcga)))
ax1.set_yticklabels([f"{s} (n={n})" for s, n in zip(tcga.study, tcga.n_patients)], fontsize=9)
ax1.set_xlim(-0.9, 0.05)
ax1.set_xlabel("Correlation: mesenchymal score vs. CDS1 RNA (r)")
ax1.set_title(f"A. TCGA patient tumors ({int(tcga.n_patients.sum()):,} samples, 10 cancer types)\nMesenchymal-high tumors tend to have lower CDS1 RNA")
for i, r in enumerate(tcga.r_persister_vs_CDS1.values):
    ax1.text(r - 0.015, i, f"{r:.2f}", va="center", ha="right", fontsize=8.5, fontweight="bold")

order = ["PITAVASTATIN", "FLUVASTATIN", "SIMVASTATIN", "MEVASTATIN", "LOVASTATIN", "ATORVASTATIN", "ROSUVASTATIN", "PRAVASTATIN"]
xs, labels, k = [], [], 0
for d in order:
    sub = rep[rep.drug == d]
    for _, row in sub.iterrows():
        xs.append(k); k += 1
    labels.append((k - 1 - (len(sub) - 1) / 2, d.title()))
    k += 0.6
cols = {"REP.PRIMARY": "#c0392b", "REP.1M": "#e59866"}
seen = set()
for xx, (_, row) in zip(xs, rep.assign(o=rep.drug.map({d: i for i, d in enumerate(order)})).sort_values(["o", "screen", "n_solid"]).iterrows()):
    lab = row.screen if row.screen not in seen else None
    seen.add(row.screen)
    ax2.bar(xx, row.frac_kill_hi_lfc1 * 100, color=cols.get(row.screen, "#999999"), width=0.8, label=lab)
    ax2.text(xx, row.frac_kill_hi_lfc1 * 100 + 1.5, f"{row.frac_kill_hi_lfc1*100:.0f}%", ha="center", fontsize=7.8)
ax2.set_xticks([p for p, _ in labels]); ax2.set_xticklabels([l for _, l in labels], rotation=25, ha="right", fontsize=8.5)
ax2.set_ylim(0, 95)
ax2.set_ylabel("% of mesenchymal-high lines with log-fold change < -1")
ax2.set_title("B. Statins in PRISM 24Q2, every replicate shown separately\nResults differ between replicates and screens")
ax2.legend(title="PRISM screen", frameon=False, fontsize=8.5)
plt.tight_layout(pad=1.6)
plt.savefig(os.path.join(FIG, "fig3_tcga_cds1_and_statin_replicates.png"), dpi=180, bbox_inches="tight")
plt.close()
print("figures written")
