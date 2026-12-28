#!/usr/bin/env python3
"""List every PRISM 24Q2 replicate of each statin, with its screen label.

The earlier draft kept only the replicate with the most cell lines per drug.
That mixed screens and hid disagreement between replicates, so this table
keeps all replicates.
"""
import os
import pandas as pd
from scipy import stats

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA = os.environ.get("CANCER_DATA_DIR", os.path.join(ROOT, "data"))
RES = os.path.join(ROOT, "results")

m = pd.read_csv(os.path.join(DATA, "PRISM_24Q2_Extended_Primary_Data_Matrix.csv"), index_col=0)
c = pd.read_csv(os.path.join(DATA, "PRISM_24Q2_Extended_Primary_Compound_List.csv"))
ps = pd.read_csv(os.path.join(RES, "solid_tumor_persister_scores.csv"), index_col=0)
solid = ps.index.intersection(m.columns)
p = ps.loc[solid, "persister_score"]
lin = ps.loc[solid, "OncotreeLineage"]
pres = p - p.groupby(lin).transform("mean")
hi = p >= p.quantile(0.75)
lo = p <= p.quantile(0.25)

statins = ["PITAVASTATIN", "FLUVASTATIN", "SIMVASTATIN", "MEVASTATIN", "LOVASTATIN", "ATORVASTATIN", "ROSUVASTATIN", "PRAVASTATIN"]
rows = []
for _, r in c[c["Drug.Name"].isin(statins) & c["IDs"].isin(m.index)].drop_duplicates("IDs").iterrows():
    v = m.loc[r["IDs"], solid]
    ok = v.notna()
    if ok.sum() < 100:
        continue
    vr = v[ok] - v[ok].groupby(lin[ok]).transform("mean")
    rr, pp = stats.pearsonr(pres[ok], vr)
    rows.append({
        "drug": r["Drug.Name"], "treatment_id": r["IDs"], "screen": r["screen"], "dose_uM": r["dose"],
        "n_solid": int(ok.sum()), "r_partial_mesenchymal": rr, "p_val": pp,
        "mean_lfc_mesenchymal_high": float(v[hi].mean()), "mean_lfc_mesenchymal_low": float(v[lo].mean()),
        "frac_kill_hi_lfc1": float((v[hi] < -1.0).mean()), "frac_kill_lo_lfc1": float((v[lo] < -1.0).mean()),
    })
out = pd.DataFrame(rows)
out["o"] = out.drug.map({d: i for i, d in enumerate(statins)})
out = out.sort_values(["o", "screen", "n_solid"]).drop(columns="o")
out.to_csv(os.path.join(RES, "prism_statin_replicates_by_screen.csv"), index=False)
print(out.round(3).to_string(index=False))
