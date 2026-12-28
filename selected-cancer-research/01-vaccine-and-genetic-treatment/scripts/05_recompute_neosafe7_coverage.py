#!/usr/bin/env python3
"""
Recompute coverage of the seven-target vaccine panel (PDAC-NeoSafe-7) and its overlap
with mutations that adenine/cytosine base editing could theoretically revert.

Patient-level counting: a patient is counted if ANY of that patient's samples carries
the mutation. (The original atlas kept one sample per patient; both methods give the
same counts in MSK PDAC, which is checked below.)

Inputs (public, not bundled): MSK-IMPACT 50K and TCGA PanCancer Atlas clinical and
mutation tables from cBioPortal, saved as parquet. Set DATA_DIR to their folder.
Default: ./data next to this package, or the DATA_DIR environment variable.

Panels
  NeoSafe-8 = KRAS G12D, G12V, G12R, Q61H + TP53 R175H, R248W, R248Q, R273H
  NeoSafe-7 = NeoSafe-8 without KRAS G12R (G12R held back over the self-match finding)
  Base-editable hotspots = KRAS G12D, G12S, G13D, Q61R + TP53 R175H, R248W, R248Q,
                           R273H, R273C, R282W, Y220C, G245S
"""
import os
from pathlib import Path
import pandas as pd

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "results"
DATA = Path(os.environ.get("DATA_DIR", HERE.parent.parent / "data"))

NS7 = [("KRAS","G12D"),("KRAS","G12V"),("KRAS","Q61H"),("TP53","R175H"),
       ("TP53","R248W"),("TP53","R248Q"),("TP53","R273H")]
NS8 = NS7 + [("KRAS","G12R")]
ABE = [("KRAS","G12D"),("KRAS","G12S"),("KRAS","G13D"),("KRAS","Q61R"),
       ("TP53","R175H"),("TP53","R248W"),("TP53","R248Q"),("TP53","R273H"),
       ("TP53","R273C"),("TP53","R282W"),("TP53","Y220C"),("TP53","G245S")]

def load(prefix):
    c = pd.read_parquet(DATA / f"{prefix}_clinical.parquet")
    m = pd.read_parquet(DATA / f"{prefix}_mutations.parquet")
    m["pc"] = m["proteinChange"].astype(str).str.replace(r"^p\.", "", regex=True)
    return c, m

def summarize(clin, mut, label, sample_mode):
    s2p = dict(zip(clin["sampleId"], clin["patientId"]))
    if sample_mode == "first":
        samples = set(clin.drop_duplicates("patientId")["sampleId"])
    else:
        samples = set(clin["sampleId"])
    n = clin["patientId"].nunique()
    mm = mut[mut["sampleId"].isin(samples)]
    def pts(pairs):
        mask = pd.Series(False, index=mm.index)
        for g, v in pairs:
            mask |= (mm["gene"] == g) & (mm["pc"] == v)
        return set(mm.loc[mask, "sampleId"].map(s2p))
    p7, p8, ab, gr = pts(NS7), pts(NS8), pts(ABE), pts([("KRAS","G12R")])
    pct = lambda s: round(100 * len(s) / n, 2)
    return {
        "cohort": label, "counting": sample_mode, "n_patients": n,
        "NeoSafe7_n": len(p7), "NeoSafe7_pct": pct(p7),
        "NeoSafe8_n": len(p8), "NeoSafe8_pct": pct(p8),
        "G12R_without_any_NeoSafe7_target_n": len(gr - p7),
        "G12R_without_any_NeoSafe7_target_pct": pct(gr - p7),
        "base_editable_hotspot_n": len(ab), "base_editable_hotspot_pct": pct(ab),
        "DualLock_NeoSafe7_and_base_editable_n": len(p7 & ab),
        "DualLock_NeoSafe7_and_base_editable_pct": pct(p7 & ab),
        "DualLock_NeoSafe8_and_base_editable_n": len(p8 & ab),
        "DualLock_NeoSafe8_and_base_editable_pct": pct(p8 & ab),
    }

rows = []
msk_c, msk_m = load("msk50k")
pdac = msk_c[msk_c["CANCER_TYPE_DETAILED"].str.contains("Pancreatic Adenocarcinoma", case=False, na=False)]
tcga_c, tcga_m = load("tcga")
paad = tcga_c[tcga_c["CANCER_TYPE_ACRONYM"] == "PAAD"]
for mode in ["first", "any_sample"]:
    rows.append(summarize(pdac, msk_m, "MSK_PDAC", mode))
    rows.append(summarize(paad, tcga_m, "TCGA_PAAD", mode))
df = pd.DataFrame(rows)
df.to_csv(OUT / "neosafe7_coverage_recomputed.csv", index=False)
print(df.to_string(index=False))
