import pandas as pd
import numpy as np
import os
from pathlib import Path

# Raw public input data (Broad DepMap 24Q4 and Broad PRISM Repurposing 24Q2).
# By default, read them from a "data" folder inside this study folder.
# To use another folder, set the CANCER_DATA_DIR environment variable.
HERE = Path(__file__).resolve().parent
DATA_DIR = Path(os.environ.get("CANCER_DATA_DIR", HERE.parent / "data"))
RESULTS_DIR = HERE.parent / "results"
RESULTS_DIR.mkdir(parents=True, exist_ok=True)

meta = pd.read_csv(DATA_DIR / "PRISM_24Q2_Treatment_Meta_Data.csv", low_memory=False)
mat = pd.read_csv(DATA_DIR / "PRISM_24Q2_Extended_Primary_Data_Matrix.csv", index_col=0, low_memory=False)
models = pd.read_csv(DATA_DIR / "Model.csv", low_memory=False)
lineage_map = models.set_index("ModelID")["OncotreeLineage"].to_dict()

# Normalize matrix index: strip "BRD:" prefix if present
mat.index = [idx.replace("BRD:", "") if isinstance(idx, str) else idx for idx in mat.index]
meta["broad_id_clean"] = meta["broad_id"].astype(str).str.strip()
meta["name_clean"] = meta["name"].fillna("").astype(str).str.strip()
meta["name_lower"] = meta["name_clean"].str.lower()

# Also check prefix matching (first 13 chars of broad_id: BRD-XXXXXXXXX)
mat_idx_set = set(mat.index)
print("Exact broad_id overlap:", len(set(meta["broad_id_clean"]) & mat_idx_set), "out of", len(mat_idx_set))

targets = [
    ("ivermectin", "repurposed_antiparasitic"),
    ("fenbendazole", "alternative_antiparasitic"),
    ("mebendazole", "repurposed_antiparasitic"),
    ("albendazole", "repurposed_antiparasitic"),
    ("flubendazole", "repurposed_antiparasitic"),
    ("niclosamide", "repurposed_antiparasitic"),
    ("curcumin", "natural_phytochemical"),
    ("berberine", "natural_phytochemical"),
    ("artemisinin", "natural_phytochemical"),
    ("artesunate", "natural_phytochemical"),
    ("dihydroartemisinin", "natural_phytochemical"),
    ("quercetin", "natural_phytochemical"),
    ("resveratrol", "natural_phytochemical"),
    ("epigallocatechin", "natural_phytochemical"),
    ("sulforaphane", "natural_phytochemical"),
    ("melatonin", "supplement_hormone"),
    ("cannabidiol", "cannabinoid"),
    ("dronabinol", "cannabinoid"),
    ("dichloroacetate", "metabolic_repurposed"),
    ("metformin", "metabolic_repurposed"),
    ("phenformin", "metabolic_repurposed"),
    ("ascorb", "vitamin_supplement"),
    ("aspirin", "repurposed_nsaid"),
    ("disulfiram", "repurposed_drug"),
    ("chloroquine", "repurposed_autophagy"),
    ("hydroxychloroquine", "repurposed_autophagy"),
    ("propranolol", "repurposed_beta_blocker"),
    ("silibinin", "natural_phytochemical"),
    ("silybin", "natural_phytochemical"),
    ("honokiol", "natural_phytochemical"),
    ("apigenin", "natural_phytochemical"),
    ("luteolin", "natural_phytochemical"),
    ("genistein", "natural_phytochemical"),
    ("kaempferol", "natural_phytochemical"),
    ("fisetin", "natural_phytochemical"),
    ("piperlongumine", "natural_phytochemical"),
    ("parthenolide", "natural_phytochemical"),
    ("celastrol", "natural_phytochemical"),
    ("triptolide", "natural_phytochemical"),
    ("withaferin", "natural_phytochemical"),
    ("shikonin", "natural_phytochemical"),
    ("baicalein", "natural_phytochemical"),
    ("emodin", "natural_phytochemical"),
    ("thymoquinone", "natural_phytochemical"),
    ("indole-3-carbinol", "natural_phytochemical"),
    ("diindolylmethane", "natural_phytochemical"),
    ("betulinic", "natural_phytochemical"),
    ("ursolic", "natural_phytochemical"),
    ("gossypol", "natural_phytochemical"),
    ("plumbagin", "natural_phytochemical"),
    ("sanguinarine", "natural_phytochemical"),
    ("salinomycin", "natural_antibiotic"),
    ("homoharringtonine", "natural_approved"),
    ("omacetaxine", "natural_approved"),
    ("amygdalin", "alternative_unproven"),
    ("bortezomib", "benchmark_oncology"),
    ("docetaxel", "benchmark_oncology"),
    ("doxorubicin", "benchmark_oncology"),
]

# Deduplicate metadata by broad_id_clean + name_clean
meta_uniq = meta.drop_duplicates(subset=["broad_id_clean", "name_clean"])

rows = []
found_kws = set()
for kw, cat in targets:
    sub = meta_uniq[meta_uniq["name_lower"].str.contains(kw, regex=False)]
    sub = sub[sub["broad_id_clean"].isin(mat_idx_set)]
    if sub.empty:
        continue
    found_kws.add(kw)
    for _, r in sub.iterrows():
        bid = r["broad_id_clean"]
        vals = mat.loc[bid]
        if isinstance(vals, pd.DataFrame):
            vals = vals.mean(axis=0)
        vals = pd.to_numeric(vals, errors="coerce").dropna()
        if len(vals) < 50:
            continue
        df_v = pd.DataFrame({"lfc": vals})
        df_v["lineage"] = df_v.index.map(lineage_map)
        lin_med = df_v.groupby("lineage")["lfc"].agg(["count", "median"])
        lin_med = lin_med[lin_med["count"] >= 10].sort_values("median")
        top_lin = lin_med.index[0] if len(lin_med) > 0 else ""
        top_lin_med = float(lin_med.iloc[0]["median"]) if len(lin_med) > 0 else np.nan
        rows.append({
            "keyword": kw,
            "category": cat,
            "matched_name": r["name_clean"],
            "broad_id": bid,
            "dose_uM": r["dose"],
            "n_lines": len(vals),
            "median_lfc": round(float(vals.median()), 3),
            "p10_lfc": round(float(vals.quantile(0.10)), 3),
            "pct_kill_50": round(float((vals <= -1.0).mean() * 100), 1),
            "pct_kill_75": round(float((vals <= -2.0).mean() * 100), 1),
            "top_sensitive_lineage": top_lin,
            "top_lineage_median_lfc": round(top_lin_med, 3) if pd.notna(top_lin_med) else np.nan
        })

out = pd.DataFrame(rows).sort_values("median_lfc")
out.to_csv(RESULTS_DIR / "prism_alternative_natural_screen.csv", index=False)
print("\n=== PRISM 24Q2 SCREEN RESULTS (sorted by median log2FC; <= -1.0 = >50% kill, <= -2.0 = >75% kill) ===")
print(out.to_string(index=False))
not_found = [kw for kw, _ in targets if kw not in found_kws]
print("\nNot in PRISM 24Q2 matrix:", not_found)
