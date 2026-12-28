import pandas as pd
import numpy as np
import math
import os
from pathlib import Path

# Raw public input data (Broad DepMap 24Q4 and Broad PRISM Repurposing 24Q2).
# By default, read them from a "data" folder inside this study folder.
# To use another folder, set the CANCER_DATA_DIR environment variable.
HERE = Path(__file__).resolve().parent
DATA_DIR = Path(os.environ.get("CANCER_DATA_DIR", HERE.parent / "data"))
RESULTS_DIR = HERE.parent / "results"
RESULTS_DIR.mkdir(parents=True, exist_ok=True)

def mw_z_p(a, b):
    a = np.asarray(a, dtype=float)
    b = np.asarray(b, dtype=float)
    na, nb = len(a), len(b)
    comb = np.concatenate([a, b])
    order = np.argsort(comb)
    ranks = np.empty_like(order, dtype=float)
    ranks[order] = np.arange(1, len(comb) + 1)
    # handle ties simply via average rank
    _, inv, counts = np.unique(comb, return_inverse=True, return_counts=True)
    if np.any(counts > 1):
        sums = np.bincount(inv, weights=ranks)
        ranks = sums[inv] / counts[inv]
    u1 = ranks[:na].sum() - na * (na + 1) / 2.0
    mu = na * nb / 2.0
    sd = math.sqrt(na * nb * (na + nb + 1) / 12.0)
    z = (u1 - mu) / sd
    p = math.erfc(abs(z) / math.sqrt(2.0))
    return z, p

crispr = pd.read_csv(DATA_DIR / "CRISPRGeneEffect.csv", index_col=0, low_memory=False)
expr = pd.read_csv(DATA_DIR / "OmicsExpressionProteinCodingGenesTPMLogp1.csv", index_col=0, low_memory=False)
models = pd.read_csv(DATA_DIR / "Model.csv", low_memory=False).set_index("ModelID")

crispr.columns = [c.split(" ")[0] for c in crispr.columns]
expr.columns = [c.split(" ")[0] for c in expr.columns]

common = crispr.index.intersection(expr.index).intersection(models.index)
crispr = crispr.loc[common]
expr = expr.loc[common]
lineages = models.loc[common, "OncotreeLineage"]

mtap_low = expr["MTAP"] < 1.0
print(f"=== BIOMARKER-STRATIFIED NUTRITIONAL/METABOLIC VULNERABILITIES (n={len(common)}) ===")
print(f"MTAP-deficient (log2(TPM+1) < 1.0): {mtap_low.sum()} / {len(common)} ({mtap_low.mean()*100:.1f}%)")
for target in ["MAT2A", "PRMT5", "WDR77", "RIOK1"]:
    if target not in crispr.columns:
        continue
    a = crispr.loc[mtap_low, target].dropna()
    b = crispr.loc[~mtap_low, target].dropna()
    z, p = mw_z_p(a, b)
    print(f"  {target}: MTAP-low med={a.median():.3f} ({(a<=-0.5).mean()*100:.1f}% dep) vs MTAP-intact med={b.median():.3f} ({(b<=-0.5).mean()*100:.1f}% dep), z={z:.2f}, p={p:.2e}")

ass1_low = expr["ASS1"] < 1.5
phgdh_low = expr["PHGDH"] < 2.0
asns_low = expr["ASNS"] < 2.5
print(f"ASS1-low (arginine auxotrophs, <1.5): {ass1_low.sum()}/{len(common)} ({ass1_low.mean()*100:.1f}%)")
print(f"PHGDH-low (serine auxotrophs, <2.0): {phgdh_low.sum()}/{len(common)} ({phgdh_low.mean()*100:.1f}%)")
print(f"ASNS-low (asparagine auxotrophs, <2.5): {asns_low.sum()}/{len(common)} ({asns_low.mean()*100:.1f}%)")

# Also check GPX4 (ferroptosis) vs SLC7A11 expression
gpx4_dep = crispr["GPX4"] <= -0.5
print(f"GPX4-dependent (<= -0.5, ferroptosis-vulnerable): {gpx4_dep.sum()}/{len(common)} ({gpx4_dep.mean()*100:.1f}%)")

lin_rows = []
for lin, idx in lineages.groupby(lineages).groups.items():
    if len(idx) < 15:
        continue
    lin_rows.append({
        "lineage": lin,
        "n": len(idx),
        "pct_MTAP_low": round(float(mtap_low.loc[idx].mean() * 100), 1),
        "pct_ASS1_low": round(float(ass1_low.loc[idx].mean() * 100), 1),
        "pct_PHGDH_low": round(float(phgdh_low.loc[idx].mean() * 100), 1),
        "GPX4_med": round(float(crispr.loc[idx, "GPX4"].median()), 3),
        "GPX4_pct_dep": round(float((crispr.loc[idx, "GPX4"] <= -0.5).mean() * 100), 1),
        "SCD_pct_dep": round(float((crispr.loc[idx, "SCD"] <= -0.5).mean() * 100), 1),
        "NAMPT_pct_dep": round(float((crispr.loc[idx, "NAMPT"] <= -0.5).mean() * 100), 1),
    })

ldf = pd.DataFrame(lin_rows).sort_values("pct_ASS1_low", ascending=False)
ldf.to_csv(RESULTS_DIR / "depmap_lineage_auxotrophy.csv", index=False)
print("\n=== LINEAGE-SPECIFIC NUTRITIONAL / METABOLIC VULNERABILITIES ===")
print(ldf.to_string(index=False))
