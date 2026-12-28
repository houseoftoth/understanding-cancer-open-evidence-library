#!/usr/bin/env python3
"""
Extract AZD8330, TAK-733 and the approved MEK inhibitors trametinib and cobimetinib
from the saved PRISM 24Q2 pancreatic cancer screen summary, and draw one comparison figure.

Input: prism_pdac_selective_clinical_gaps.csv from the earlier drug screen (included in ../results
as the source extract), plus the full PRISM summary if available for line counts.
Trial counts are the ClinicalTrials.gov counts recorded in the source extract (December 2026).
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

src = pd.read_csv(RES / "source_prism_pdac_selective_clinical_gaps.csv")
keep = ["AZD8330", "TAK-733", "TRAMETINIB", "COBIMETINIB"]
d = src[src.drug_name.isin(keep)].copy()
d["drug_name"] = pd.Categorical(d.drug_name, keep)
d = d.sort_values("drug_name")
d["pct_pdac_lines_over_half_signal_lost"] = (100 * d.frac_pdac_killed_gt50pct).round(1)
d.to_csv(RES / "azd8330_tak733_vs_approved_mek_inhibitors.csv", index=False)
print(d.to_string(index=False))

fig, ax = plt.subplots(figsize=(9, 4.4))
labels = [f"{n}\n{t} pancreatic cancer trials listed" for n, t in zip(d.drug_name, d.ct_pdac_trials)]
cols = ["#2b5c8f", "#2b5c8f", "#9e9e9e", "#9e9e9e"]
bars = ax.barh(labels, d.pct_pdac_lines_over_half_signal_lost, color=cols, edgecolor="#222")
for b, v in zip(bars, d.pct_pdac_lines_over_half_signal_lost):
    ax.text(v + 1, b.get_y() + b.get_height() / 2, f"{v:.1f}%", va="center", fontsize=9)
ax.invert_yaxis()
ax.set_xlim(0, 100)
ax.set_xlabel("% of pancreatic cancer cell lines where the viability signal fell by more than half\n(PRISM 24Q2, single screening concentration)")
ax.set_title("MEK inhibitors in pancreatic cancer cell lines\nBlue: not developed further. Grey: approved. Activity is similar.", fontsize=11)
fig.tight_layout()
fig.savefig(FIG / "fig1_mek_inhibitors_cell_line_activity.png", dpi=200)
print("figure written")
