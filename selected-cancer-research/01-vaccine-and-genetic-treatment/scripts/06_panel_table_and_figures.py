#!/usr/bin/env python3
"""
Build the seven-target panel table from the saved IEDB prediction files, and draw
the three figures used in this section. Reads only files in ../results.
Run from anywhere: python 06_panel_table_and_figures.py
"""
from pathlib import Path
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
RES = HERE.parent / "results"
FIG = HERE.parent / "figures"
FIG.mkdir(exist_ok=True)

PANEL7 = ["KRAS_G12D", "KRAS_G12V", "KRAS_Q61H", "TP53_R175H", "TP53_R248W", "TP53_R248Q", "TP53_R273H"]
ORDER = ["KRAS_G12D", "KRAS_G12V", "KRAS_G12R", "KRAS_Q61H", "TP53_R175H", "TP53_R248W", "TP53_R248Q", "TP53_R273H"]

atlas = pd.read_csv(RES / "hotspot_frequency_and_editability_atlas.csv")
atlas = atlas[atlas.cohort == "MSK_PDAC"].copy()
atlas["target_id"] = atlas.gene + "_" + atlas.variant
freq = atlas.set_index("target_id")

hla = pd.read_csv(RES / "neosafe8_hla_coverage_summary.csv").set_index("target_id")
p = pd.read_csv(RES / "iedb_mhci_paired_predictions.csv")
bind = p[(p.mut_rank <= 2.0) | (p.mut_ic50 <= 500.0)].copy()
exp = pd.read_csv(RES / "iedb_experimental_evidence.csv").set_index("mut_peptide")["n_iedb_assays"].to_dict()
mim = pd.read_csv(RES / "proteome_cns_mimicry_screen.csv")
exact = mim[mim.mismatches == 0].groupby("target_id").size().to_dict()

rows = []
for t in ORDER:
    g = bind[bind.target_id == t]
    best = g.sort_values("mut_rank").iloc[0]
    sel = g.sort_values("DAI_wt_over_mut_ic50", ascending=False).iloc[0]
    assays = sum(int(exp.get(x, 0) or 0) for x in g.mut_peptide.unique())
    rows.append({
        "target": t.replace("_", " "),
        "msk_pdac_pct": freq.loc[t, "pct_patients"],
        "hla_I_alleles_bound_of_12": int(hla.loc[t, "hla_I_alleles_bound_of_12"]),
        "hla_II_alleles_bound_of_6": int(hla.loc[t, "hla_II_alleles_bound_of_6"]),
        "best_rank_epitope": best.mut_peptide,
        "best_rank_allele": best.allele,
        "best_rank": best.mut_rank,
        "best_rank_mut_ic50_nM": round(best.mut_ic50, 1),
        "best_rank_wt_ic50_nM": round(best.wt_ic50, 1),
        "best_rank_selectivity_wt_over_mut": best.DAI_wt_over_mut_ic50,
        "most_selective_epitope": sel.mut_peptide,
        "most_selective_allele": sel.allele,
        "most_selective_mut_ic50_nM": round(sel.mut_ic50, 1),
        "most_selective_ratio_wt_over_mut": sel.DAI_wt_over_mut_ic50,
        "binder_pairs": len(g),
        "binder_pairs_with_selectivity_ge_3": int((g.DAI_wt_over_mut_ic50 >= 3).sum()),
        "iedb_experimental_assay_records": assays,
        "exact_human_self_matches": int(exact.get(t, 0)),
        "in_seven_target_panel": t in PANEL7,
    })
tab = pd.DataFrame(rows)
tab.to_csv(RES / "seven_target_panel_table.csv", index=False)
print(tab.to_string(index=False))

# ---------- Figure 1: hotspot frequency and editability ----------
a = atlas[atlas.n_mutated > 0].sort_values("pct_patients")
colors = ["#1b9e77" if x else "#d95f02" for x in a.dsb_free_base_editable]
fig, ax = plt.subplots(figsize=(9, 6))
ax.barh(a.gene + " " + a.variant, a.pct_patients, color=colors, edgecolor="#222")
for y, (v, n) in enumerate(zip(a.pct_patients, a.n_mutated)):
    ax.text(v + 0.4, y, f"{v:.1f}% ({n})", va="center", fontsize=8)
ax.set_xlabel("% of MSK-IMPACT pancreatic adenocarcinoma patients (n = 2,315)")
ax.set_xlim(0, 46)
from matplotlib.patches import Patch
ax.legend(handles=[Patch(facecolor="#1b9e77", label="Transition: base editing (ABE/CBE) could revert it"),
                   Patch(facecolor="#d95f02", label="Transversion: needs prime editing or RNA knockdown")],
          loc="lower right", fontsize=8)
ax.set_title("Common KRAS and TP53 mutations in pancreatic cancer\nand whether base editing could reverse them")
fig.tight_layout()
fig.savefig(FIG / "fig1_hotspots_and_editability.png", dpi=200)
plt.close(fig)

# ---------- Figure 2: selectivity of predicted binders ----------
fig, ax = plt.subplots(figsize=(9, 5.5))
labels, xs, ys, cs = [], [], [], []
for i, t in enumerate(ORDER):
    g = bind[bind.target_id == t]
    for _, r in g.iterrows():
        xs.append(r.DAI_wt_over_mut_ic50)
        ys.append(i)
        cs.append("#c0392b" if t == "KRAS_G12R" else ("#2b5c8f" if t in PANEL7 else "#999999"))
ax.scatter(xs, ys, c=cs, s=45, edgecolor="#222", zorder=3)
ax.axvline(1, color="#555", ls="--", lw=1)
ax.axvline(3, color="#999", ls=":", lw=1)
ax.set_xscale("log")
ax.set_yticks(range(len(ORDER)))
ax.set_yticklabels([t.replace("_", " ") + ("" if t in PANEL7 else " (held back)") for t in ORDER])
ax.invert_yaxis()
ax.set_xlabel("Selectivity: predicted binding strength for mutant peptide / normal peptide (log scale)\nLeft of dashed line: the normal peptide is predicted to bind as well or better")
ax.set_title("Each dot is one predicted mutant peptide-HLA pair\nSeveral included targets have pairs where the normal peptide binds as well")
fig.tight_layout()
fig.savefig(FIG / "fig2_mutant_vs_normal_selectivity.png", dpi=200)
plt.close(fig)

# ---------- Figure 3: self-match screen ----------
m = mim.dropna(subset=["cns_max_nTPM", "heart_nTPM"]).drop_duplicates(["target_id", "matched_gene", "mismatches"])
fig, ax = plt.subplots(figsize=(9, 6))
for mm_, col, size, lab in [(2, "#9ecae1", 18, "2 mismatches"), (1, "#f0a35e", 40, "1 mismatch"), (0, "#c0392b", 110, "exact match")]:
    s = m[m.mismatches == mm_]
    ax.scatter(s.cns_max_nTPM + 0.5, s.heart_nTPM + 0.5, c=col, s=size, edgecolor="#333", label=lab, zorder=3 if mm_ == 0 else 2)
for _, r in m[m.mismatches == 0].drop_duplicates(["matched_gene"]).iterrows():
    ax.annotate(f"{r.matched_gene} (KRAS G12R, exact)", (r.cns_max_nTPM + 0.5, r.heart_nTPM + 0.5),
                xytext=(8, 6), textcoords="offset points", fontsize=8, color="#c0392b", fontweight="bold")
for gene in ["HRAS", "RRAD"]:
    s = m[(m.matched_gene == gene) & (m.mismatches == 1)]
    if len(s):
        r = s.iloc[0]
        ax.annotate(f"{gene} (1 mismatch, several KRAS targets)", (r.cns_max_nTPM + 0.5, r.heart_nTPM + 0.5),
                    xytext=(8, -10), textcoords="offset points", fontsize=8)
ax.set_xscale("log"); ax.set_yscale("log")
ax.set_xlabel("Highest normal brain/CNS expression of the matched protein (nTPM + 0.5, log scale)")
ax.set_ylabel("Normal heart muscle expression (nTPM + 0.5, log scale)")
ax.set_title("Predicted mutant peptides compared with 20,429 reviewed human proteins\nExact matches were found only for KRAS G12R")
ax.legend(loc="lower right", fontsize=8)
fig.tight_layout()
fig.savefig(FIG / "fig3_self_match_screen.png", dpi=200)
plt.close(fig)
print("figures written")
