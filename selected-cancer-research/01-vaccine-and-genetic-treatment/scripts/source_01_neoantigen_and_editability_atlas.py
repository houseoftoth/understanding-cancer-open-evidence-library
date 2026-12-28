#!/usr/bin/env python3
"""
01_neoantigen_and_editability_atlas.py
Computes:
1. Exact hotspot neoantigen frequencies & cumulative patient coverage in PDAC and Pan-Cancer
   using MSK-IMPACT (n=54,331) and TCGA PanCancer Atlas (n=10,443) + DepMap 24Q4 PDAC lines.
2. Codon-level DNA Base-Editing (ABE / CBE) vs Prime-Editing (PE) reversibility atlas for
   major KRAS and TP53 hotspots (canonical human cDNA codons).
3. Overlap between Vaccine-eligible and DSB-free Base-Editing-eligible patients ("Dual-Lock" cohort).
"""
import os
import json
import numpy as np
import pandas as pd

OUT_DIR = "/workspace/cancer-vaccine-study/results"
os.makedirs(OUT_DIR, exist_ok=True)

# 1. Load MSK-IMPACT 50k and TCGA PanCancer Atlas
msk_clin = pd.read_parquet("/workspace/cancer-analysis/data/msk50k_clinical.parquet")
msk_mut = pd.read_parquet("/workspace/cancer-analysis/data/msk50k_mutations.parquet")
tcga_clin = pd.read_parquet("/workspace/cancer-analysis/data/tcga_clinical.parquet")
tcga_mut = pd.read_parquet("/workspace/cancer-analysis/data/tcga_mutations.parquet")

print(f"Loaded MSK: {len(msk_clin)} samples, {len(msk_mut)} mutations")
print(f"Loaded TCGA: {len(tcga_clin)} samples, {len(tcga_mut)} mutations")

# Identify PDAC samples
msk_pdac = msk_clin[msk_clin["CANCER_TYPE_DETAILED"].str.contains("Pancreatic Adenocarcinoma", case=False, na=False)].copy()
tcga_pdac = tcga_clin[tcga_clin["CANCER_TYPE_ACRONYM"] == "PAAD"].copy()

print(f"MSK PDAC samples: {len(msk_pdac)} (unique patients: {msk_pdac['patientId'].nunique()})")
print(f"TCGA PAAD samples: {len(tcga_pdac)} (unique patients: {tcga_pdac['patientId'].nunique()})")

# Deduplicate to 1 sample per patient for unbiased patient-level coverage
msk_pdac_pts = msk_pdac.drop_duplicates("patientId")
tcga_pdac_pts = tcga_pdac.drop_duplicates("patientId")
msk_all_pts = msk_clin.drop_duplicates("patientId")
tcga_all_pts = tcga_clin.drop_duplicates("patientId")

# Canonical hotspot catalog with exact human GRCh38 / RefSeq codon transitions & genetic editability
# KRAS NM_004985.5: codon 12 = GGT (Gly), codon 13 = GGC (Gly), codon 61 = CAA (Gln)
# TP53 NM_000546.6: R175 = CGC, Y220 = TAT, G245 = GGC, R248 = CGG, R273 = CGT, R282 = CGG
HOTSPOTS = [
    # gene, variant, wt_codon, mut_codon, dna_change, editor_class, edit_mechanism, in_neosafe6
    ("KRAS", "G12D", "GGT", "GAT", "c.35G>A", "ABE (A->G)", "Direct A->G reversion on coding strand (DSB-free)", True),
    ("KRAS", "G12V", "GGT", "GTT", "c.35G>T", "Prime Editing (PE)", "Transversion T->G; requires PEmax or allele-specific Cas13/siRNA", True),
    ("KRAS", "G12R", "GGT", "CGT", "c.34G>C", "Prime Editing (PE)", "Transversion C->G; requires PEmax or allele-specific Cas13/siRNA", True),
    ("KRAS", "Q61H", "CAA", "CAT/CAC", "c.183A>T/C", "Prime Editing (PE)", "Transversion T/C->A; requires PEmax or allele-specific Cas13/siRNA", True),
    ("KRAS", "G12C", "GGT", "TGT", "c.34G>T", "Prime Editing (PE)", "Transversion T->G; also druggable by covalent G12C inhibitors", False),
    ("KRAS", "G12A", "GGT", "GCT", "c.35G>C", "Prime Editing (PE)", "Transversion C->G; requires PEmax", False),
    ("KRAS", "G12S", "GGT", "AGT", "c.34G>A", "ABE (A->G)", "Direct A->G reversion on coding strand (DSB-free)", False),
    ("KRAS", "G13D", "GGC", "GAC", "c.38G>A", "ABE (A->G)", "Direct A->G reversion on coding strand (DSB-free)", False),
    ("KRAS", "Q61R", "CAA", "CGA", "c.182A>G", "CBE (C->T antisense)", "G->A reversion via CBE on antisense strand (DSB-free)", False),
    ("TP53", "R175H", "CGC", "CAC", "c.524G>A", "ABE (A->G)", "Direct A->G reversion on coding strand (DSB-free); restores WT p53", True),
    ("TP53", "R248W", "CGG", "TGG", "c.742C>T", "ABE (A->G antisense)", "T->C reversion via ABE on antisense strand (DSB-free); restores WT p53", True),
    ("TP53", "R248Q", "CGG", "CAG", "c.743G>A", "ABE (A->G)", "Direct A->G reversion on coding strand (DSB-free); restores WT p53", False),
    ("TP53", "R273H", "CGT", "CAT", "c.818G>A", "ABE (A->G)", "Direct A->G reversion on coding strand (DSB-free); restores WT p53", False),
    ("TP53", "R273C", "CGT", "TGT", "c.817C>T", "ABE (A->G antisense)", "T->C reversion via ABE on antisense strand (DSB-free); restores WT p53", False),
    ("TP53", "R282W", "CGG", "TGG", "c.844C>T", "ABE (A->G antisense)", "T->C reversion via ABE on antisense strand (DSB-free); restores WT p53", False),
    ("TP53", "Y220C", "TAT", "TGT", "c.659A>G", "CBE (C->T antisense)", "G->A reversion via CBE on antisense strand (DSB-free); also PC14586 reactivator", False),
    ("TP53", "G245S", "GGC", "AGC", "c.733G>A", "ABE (A->G)", "Direct A->G reversion on coding strand (DSB-free); restores WT p53", False),
    ("BRAF", "V600E", "GTG", "GAG", "c.1799T>A", "Prime Editing (PE)", "Transversion A->T; requires PEmax (standard BRAF/MEK drugs exist)", False),
]

def normalize_pc(s):
    if pd.isna(s):
        return ""
    s = str(s).strip()
    if s.startswith("p."):
        s = s[2:]
    return s

msk_mut["pc"] = msk_mut["proteinChange"].map(normalize_pc)
tcga_mut["pc"] = tcga_mut["proteinChange"].map(normalize_pc)

def compute_cohort_stats(clin_pts, mut_df, label):
    sids = set(clin_pts["sampleId"])
    m = mut_df[mut_df["sampleId"].isin(sids)].copy()
    n_pts = len(clin_pts)
    rows = []
    for gene, var, wt_c, mut_c, dna, editor, mech, in_ns6 in HOTSPOTS:
        hits = m[(m["gene"] == gene) & (m["pc"] == var)]["sampleId"].nunique()
        rows.append({
            "cohort": label,
            "n_patients": n_pts,
            "gene": gene,
            "variant": var,
            "wt_codon": wt_c,
            "mut_codon": mut_c,
            "dna_change": dna,
            "editor_class": editor,
            "dsb_free_base_editable": editor.startswith("ABE") or editor.startswith("CBE"),
            "in_neosafe6": in_ns6,
            "n_mutated": hits,
            "pct_patients": round(100.0 * hits / n_pts, 2) if n_pts else 0.0,
        })
    return pd.DataFrame(rows), m

df_msk_pdac, m_msk_pdac = compute_cohort_stats(msk_pdac_pts, msk_mut, "MSK_PDAC")
df_tcga_pdac, m_tcga_pdac = compute_cohort_stats(tcga_pdac_pts, tcga_mut, "TCGA_PAAD")
df_msk_all, m_msk_all = compute_cohort_stats(msk_all_pts, msk_mut, "MSK_PanCancer")
df_tcga_all, m_tcga_all = compute_cohort_stats(tcga_all_pts, tcga_mut, "TCGA_PanCancer")

atlas = pd.concat([df_msk_pdac, df_tcga_pdac, df_msk_all, df_tcga_all], ignore_index=True)
atlas.to_csv(f"{OUT_DIR}/hotspot_frequency_and_editability_atlas.csv", index=False)

# Compute cumulative patient coverage for candidate vaccine panels & base-editing overlap
def coverage_summary(clin_pts, mut_df, label):
    sids = set(clin_pts["sampleId"])
    m = mut_df[mut_df["sampleId"].isin(sids)]
    n = len(clin_pts)

    def pts_with(pairs):
        mask = pd.Series(False, index=m.index)
        for g, v in pairs:
            mask |= (m["gene"] == g) & (m["pc"] == v)
        return set(m.loc[mask, "sampleId"])

    kras_3 = pts_with([("KRAS","G12D"),("KRAS","G12V"),("KRAS","G12R")])
    kras_4 = pts_with([("KRAS","G12D"),("KRAS","G12V"),("KRAS","G12R"),("KRAS","Q61H")])
    neosafe_6 = pts_with([("KRAS","G12D"),("KRAS","G12V"),("KRAS","G12R"),("KRAS","Q61H"),("TP53","R175H"),("TP53","R248W")])
    neosafe_8 = pts_with([("KRAS","G12D"),("KRAS","G12V"),("KRAS","G12R"),("KRAS","Q61H"),("TP53","R175H"),("TP53","R248W"),("TP53","R248Q"),("TP53","R273H")])
    any_kras = set(m[m["gene"] == "KRAS"]["sampleId"])
    any_tp53 = set(m[m["gene"] == "TP53"]["sampleId"])
    abe_revertible = pts_with([(g, v) for g, v, _, _, _, ed, _, _ in HOTSPOTS if ed.startswith("ABE") or ed.startswith("CBE")])
    dual_lock_6 = neosafe_6 & abe_revertible
    dual_lock_8 = neosafe_8 & abe_revertible

    return {
        "cohort": label,
        "n_patients": n,
        "any_KRAS_pct": round(100*len(any_kras)/n, 2),
        "any_TP53_pct": round(100*len(any_tp53)/n, 2),
        "KRAS_3_G12DVR_pct": round(100*len(kras_3)/n, 2),
        "KRAS_4_plusQ61H_pct": round(100*len(kras_4)/n, 2),
        "NeoSafe6_pct": round(100*len(neosafe_6)/n, 2),
        "NeoSafe8_pct": round(100*len(neosafe_8)/n, 2),
        "DSB_free_BaseEditable_hotspot_pct": round(100*len(abe_revertible)/n, 2),
        "DualLock_NeoSafe6_and_BaseEdit_pct": round(100*len(dual_lock_6)/n, 2),
        "DualLock_NeoSafe8_and_BaseEdit_pct": round(100*len(dual_lock_8)/n, 2),
    }

cov_rows = [
    coverage_summary(msk_pdac_pts, msk_mut, "MSK_PDAC"),
    coverage_summary(tcga_pdac_pts, tcga_mut, "TCGA_PAAD"),
    coverage_summary(msk_all_pts, msk_mut, "MSK_PanCancer"),
    coverage_summary(tcga_all_pts, tcga_mut, "TCGA_PanCancer"),
]

# Also break down MSK Pan-Cancer by top cancer types with >=300 patients
top_types = msk_all_pts["CANCER_TYPE"].value_counts()
top_types = top_types[top_types >= 300].index.tolist()
ct_rows = []
for ct in top_types:
    sub = msk_all_pts[msk_all_pts["CANCER_TYPE"] == ct]
    ct_rows.append(coverage_summary(sub, msk_mut, ct))
df_ct = pd.DataFrame(ct_rows).sort_values("NeoSafe8_pct", ascending=False)
df_ct.to_csv(f"{OUT_DIR}/pancancer_coverage_by_type.csv", index=False)

df_cov = pd.DataFrame(cov_rows)
df_cov.to_csv(f"{OUT_DIR}/panel_coverage_summary.csv", index=False)

print("\n=== PANEL COVERAGE & BASE-EDITING OVERLAP ===")
print(df_cov.to_string(index=False))

print("\n=== TOP 10 CANCER TYPES BY NEOSAFE-8 COVERAGE (MSK) ===")
print(df_ct[["cohort","n_patients","NeoSafe6_pct","NeoSafe8_pct","DSB_free_BaseEditable_hotspot_pct","DualLock_NeoSafe8_and_BaseEdit_pct"]].head(10).to_string(index=False))

print("\n=== MSK PDAC HOTSPOT BREAKDOWN ===")
print(df_msk_pdac[["gene","variant","dna_change","editor_class","n_mutated","pct_patients"]].to_string(index=False))
