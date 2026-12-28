#!/usr/bin/env python3
"""
02_patient_cohorts_cbioportal.py
Pulls real patient PDAC data from cBioPortal API across 3 independent cohorts:
  1. TCGA-PAAD PanCancer Atlas (paad_tcga_pan_can_atlas_2018) - mRNA, CNA, mutations, OS/PFS
  2. QCMG Nature 2016 (paad_qcmg_uq_2016) - mRNA, mutations, OS
  3. CPTAC-PDAC Cell 2021 (paad_cptac_2021) - mRNA, PROTEOMICS, mutations, OS
Computes expression distributions, mRNA-protein correlation, CNA/mutation rates,
Moffitt subtype & pathway correlations, and Kaplan-Meier + Cox PH survival analyses.
"""
import os, json, requests
import numpy as np
import pandas as pd
from scipy import stats
from lifelines import KaplanMeierFitter, CoxPHFitter
from lifelines.statistics import logrank_test

BASE = "https://www.cbioportal.org/api"
OUT = "/workspace/dock5-study/results"
DATA = "/workspace/dock5-study/data"
os.makedirs(OUT, exist_ok=True)
os.makedirs(DATA, exist_ok=True)

session = requests.Session()
session.headers.update({"Accept": "application/json", "Content-Type": "application/json"})

GENES = [
    "DOCK5", "DOCK1", "DOCK2", "ELMO1", "ELMO2", "ELMO3", "RAC1",
    "KRAS", "BCAR1", "CRK", "CRKL", "ILK", "PTK2", "TLN1", "ITGB1", "YAP1", "WWTR1", "TEAD1",
    "GATA6", "TFF1", "AGR2", "FOXA2", "CDH1", "KRT17", "KRT5", "S100A2", "VIM", "ZEB1"
]

# Resolve Entrez IDs from cBioPortal
print("Resolving Entrez Gene IDs...")
r = session.post(f"{BASE}/genes/fetch?geneIdType=HUGO_GENE_SYMBOL", json=GENES, timeout=30)
r.raise_for_status()
gene_info = {g["hugoGeneSymbol"]: g["entrezGeneId"] for g in r.json()}
entrez_to_hugo = {v: k for k, v in gene_info.items()}
entrez_ids = list(gene_info.values())
print(f"Resolved {len(gene_info)}/{len(GENES)} genes. DOCK5 Entrez={gene_info.get('DOCK5')}")

def fetch_clinical(study_id):
    # Patient clinical
    rp = session.get(f"{BASE}/studies/{study_id}/clinical-data?clinicalDataType=PATIENT&pageSize=100000", timeout=60)
    rp.raise_for_status()
    pat = pd.DataFrame(rp.json())
    pat_piv = pat.pivot_table(index="patientId", columns="clinicalAttributeId", values="value", aggfunc="first") if len(pat) else pd.DataFrame()
    # Sample clinical
    rs = session.get(f"{BASE}/studies/{study_id}/clinical-data?clinicalDataType=SAMPLE&pageSize=100000", timeout=60)
    rs.raise_for_status()
    samp = pd.DataFrame(rs.json())
    samp_piv = samp.pivot_table(index="sampleId", columns="clinicalAttributeId", values="value", aggfunc="first") if len(samp) else pd.DataFrame()
    # Sample->Patient mapping
    rm = session.get(f"{BASE}/studies/{study_id}/samples?pageSize=10000", timeout=60)
    rm.raise_for_status()
    smap = pd.DataFrame(rm.json())[["sampleId", "patientId"]].drop_duplicates()
    df = smap.merge(samp_piv, on="sampleId", how="left").merge(pat_piv, on="patientId", how="left", suffixes=("_sample", "_patient"))
    return df

def fetch_mol_data(profile_id, sample_ids):
    r = session.post(
        f"{BASE}/molecular-profiles/{profile_id}/molecular-data/fetch",
        json={"entrezGeneIds": entrez_ids, "sampleIds": list(sample_ids)},
        timeout=90
    )
    r.raise_for_status()
    rows = r.json()
    if not rows:
        return pd.DataFrame()
    df = pd.DataFrame(rows)
    df["gene"] = df["entrezGeneId"].map(entrez_to_hugo)
    return df.pivot_table(index="sampleId", columns="gene", values="value", aggfunc="first")

def fetch_mutations(profile_id, sample_ids, target_genes=("DOCK5", "DOCK1", "KRAS", "TP53", "CDKN2A", "SMAD4")):
    eids = [gene_info[g] for g in target_genes if g in gene_info]
    r = session.post(
        f"{BASE}/molecular-profiles/{profile_id}/mutations/fetch",
        json={"entrezGeneIds": eids, "sampleIds": list(sample_ids)},
        timeout=90
    )
    if r.status_code != 200:
        return pd.DataFrame()
    rows = r.json()
    if not rows:
        return pd.DataFrame()
    df = pd.DataFrame(rows)
    df["gene"] = df["entrezGeneId"].map(entrez_to_hugo)
    return df

def parse_os(df):
    m_col = next((c for c in df.columns if "OS_MONTHS" in c.upper() or "OVERALL_SURVIVAL" in c.upper() or "SURVIVAL_MONTHS" in c.upper()), None)
    s_col = next((c for c in df.columns if "OS_STATUS" in c.upper() or "VITAL_STATUS" in c.upper() or "SURVIVAL_STATUS" in c.upper()), None)
    out = pd.DataFrame(index=df.index)
    out["os_months"] = np.nan
    out["os_event"] = np.nan
    if m_col and s_col:
        out["os_months"] = pd.to_numeric(df[m_col], errors="coerce")
        out["os_event"] = df[s_col].astype(str).str.contains("DECEASED|DEAD|1:", case=False, na=False).astype(float)
        out.loc[df[s_col].isna(), "os_event"] = np.nan
    else:
        print("  [parse_os] survival cols not found; available:", [c for c in df.columns if any(k in c.upper() for k in ["OS","SURV","VITAL","FOLLOW","DAYS","MONTH"])])
    return out

def survival_analysis(df, val_col, label):
    sub = df[["os_months", "os_event", val_col]].dropna()
    sub = sub[sub["os_months"] > 0]
    if len(sub) < 20:
        return {"cohort": label, "n": len(sub), "note": "too few samples"}
    med = sub[val_col].median()
    hi = sub[sub[val_col] >= med]
    lo = sub[sub[val_col] < med]
    lr = logrank_test(hi["os_months"], lo["os_months"], event_observed_A=hi["os_event"], event_observed_B=lo["os_event"])
    km_hi = KaplanMeierFitter().fit(hi["os_months"], hi["os_event"])
    km_lo = KaplanMeierFitter().fit(lo["os_months"], lo["os_event"])
    # Continuous Cox PH (per 1 SD increase)
    sub_z = sub.copy()
    sub_z["z"] = (sub_z[val_col] - sub_z[val_col].mean()) / (sub_z[val_col].std() + 1e-9)
    cph = CoxPHFitter()
    cph.fit(sub_z[["os_months", "os_event", "z"]], duration_col="os_months", event_col="os_event")
    hr = float(np.exp(cph.params_["z"]))
    ci_lo = float(np.exp(cph.confidence_intervals_.loc["z"].iloc[0]))
    ci_hi = float(np.exp(cph.confidence_intervals_.loc["z"].iloc[1]))
    cox_p = float(cph.summary.loc["z", "p"])
    return {
        "cohort": label,
        "n": int(len(sub)),
        "events": int(sub["os_event"].sum()),
        "median_os_high_mo": float(km_hi.median_survival_time_) if np.isfinite(km_hi.median_survival_time_) else None,
        "median_os_low_mo": float(km_lo.median_survival_time_) if np.isfinite(km_lo.median_survival_time_) else None,
        "logrank_p": float(lr.p_value),
        "cox_hr_per_sd": hr,
        "cox_ci_lo": ci_lo,
        "cox_ci_hi": ci_hi,
        "cox_p": cox_p,
    }

summary_surv = []
cohort_summaries = {}

# === 1. TCGA-PAAD ===
print("\n--- Fetching TCGA-PAAD (paad_tcga_pan_can_atlas_2018) ---")
tcga_clin = fetch_clinical("paad_tcga_pan_can_atlas_2018")
tcga_mrna = fetch_mol_data("paad_tcga_pan_can_atlas_2018_rna_seq_v2_mrna", tcga_clin["sampleId"])
tcga_cna = fetch_mol_data("paad_tcga_pan_can_atlas_2018_gistic", tcga_clin["sampleId"])
tcga_mut = fetch_mutations("paad_tcga_pan_can_atlas_2018_mutations", tcga_clin["sampleId"])

tcga = tcga_clin.set_index("sampleId")
tcga = tcga.join(parse_os(tcga))
for g in tcga_mrna.columns:
    tcga[f"{g}_mrna"] = np.log2(tcga_mrna[g].clip(lower=0) + 1)
if "DOCK5" in tcga_cna.columns:
    tcga["DOCK5_cna"] = tcga_cna["DOCK5"]
if "DOCK1" in tcga_cna.columns:
    tcga["DOCK1_cna"] = tcga_cna["DOCK1"]
if len(tcga_mut):
    for g in ["DOCK5", "DOCK1", "KRAS", "TP53", "CDKN2A", "SMAD4"]:
        mut_samps = set(tcga_mut.loc[tcga_mut["gene"] == g, "sampleId"])
        tcga[f"{g}_mut"] = tcga.index.isin(mut_samps).astype(int)

# Moffitt subtype score in TCGA
cl_g = [f"{g}_mrna" for g in ["GATA6", "TFF1", "AGR2", "FOXA2", "CDH1"] if f"{g}_mrna" in tcga.columns]
ba_g = [f"{g}_mrna" for g in ["KRT17", "KRT5", "S100A2", "VIM", "ZEB1"] if f"{g}_mrna" in tcga.columns]
z_tcga = (tcga[cl_g + ba_g] - tcga[cl_g + ba_g].mean()) / (tcga[cl_g + ba_g].std() + 1e-9)
tcga["moffitt_diff"] = z_tcga[cl_g].mean(axis=1) - z_tcga[ba_g].mean(axis=1)
tcga["moffitt_subtype"] = np.where(tcga["moffitt_diff"] >= 0, "Classical", "Basal-like")

tcga.to_csv(f"{DATA}/tcga_paad_dock5.csv")
summary_surv.append(survival_analysis(tcga, "DOCK5_mrna", "TCGA-PAAD (all, mRNA)"))
if "KRAS_mut" in tcga.columns:
    summary_surv.append(survival_analysis(tcga[tcga["KRAS_mut"] == 1], "DOCK5_mrna", "TCGA-PAAD (KRAS-mut, mRNA)"))
if "DOCK1_mrna" in tcga.columns:
    d1_med = tcga["DOCK1_mrna"].median()
    summary_surv.append(survival_analysis(tcga[tcga["DOCK1_mrna"] < d1_med], "DOCK5_mrna", "TCGA-PAAD (DOCK1-low, mRNA)"))

print("TCGA-PAAD DOCK5 CNA distribution (GISTIC):")
if "DOCK5_cna" in tcga.columns:
    print(tcga["DOCK5_cna"].value_counts(dropna=False).sort_index().to_dict())
    # Does 8p21.2 loss reduce DOCK5 expression?
    del_v = tcga.loc[tcga["DOCK5_cna"] < 0, "DOCK5_mrna"].dropna()
    dip_v = tcga.loc[tcga["DOCK5_cna"] == 0, "DOCK5_mrna"].dropna()
    _, p_cna = stats.mannwhitneyu(del_v, dip_v)
    print(f"  DOCK5 mRNA (log2 RSEM+1): deleted (n={len(del_v)}) mean={del_v.mean():.2f} vs diploid (n={len(dip_v)}) mean={dip_v.mean():.2f}, MWU p={p_cna:.4g}")
if "DOCK5_mut" in tcga.columns:
    print(f"TCGA-PAAD DOCK5 mutations: {tcga['DOCK5_mut'].sum()}/{len(tcga)} ({tcga['DOCK5_mut'].mean()*100:.1f}%)")
if "KRAS_mut" in tcga.columns:
    km1 = tcga.loc[tcga["KRAS_mut"]==1, "DOCK5_mrna"].dropna()
    km0 = tcga.loc[tcga["KRAS_mut"]==0, "DOCK5_mrna"].dropna()
    _, p_km = stats.mannwhitneyu(km1, km0)
    print(f"TCGA-PAAD DOCK5 mRNA: KRAS-mut (n={len(km1)}, mean={km1.mean():.2f}) vs KRAS-WT (n={len(km0)}, mean={km0.mean():.2f}), MWU p={p_km:.4g}")
r_d5_d1, p_d5_d1 = stats.spearmanr(tcga["DOCK5_mrna"], tcga["DOCK1_mrna"], nan_policy="omit")
r_d5_mof, p_d5_mof = stats.spearmanr(tcga["DOCK5_mrna"], tcga["moffitt_diff"], nan_policy="omit")
print(f"TCGA-PAAD DOCK5 vs DOCK1 mRNA: rho={r_d5_d1:.3f} (p={p_d5_d1:.4g}) | DOCK5 vs Classical-Basal: rho={r_d5_mof:.3f} (p={p_d5_mof:.4g})")

# === 2. QCMG-PAAD ===
print("\n--- Fetching QCMG-PAAD (paad_qcmg_uq_2016) ---")
qcmg_clin = fetch_clinical("paad_qcmg_uq_2016")
qcmg_mrna = fetch_mol_data("paad_qcmg_uq_2016_rna_seq_mrna", qcmg_clin["sampleId"])
qcmg_mut = fetch_mutations("paad_qcmg_uq_2016_mutations", qcmg_clin["sampleId"])

qcmg = qcmg_clin.set_index("sampleId")
qcmg = qcmg.join(parse_os(qcmg))
for g in qcmg_mrna.columns:
    qcmg[f"{g}_mrna"] = qcmg_mrna[g]
if len(qcmg_mut):
    for g in ["DOCK5", "KRAS"]:
        mut_samps = set(qcmg_mut.loc[qcmg_mut["gene"] == g, "sampleId"])
        qcmg[f"{g}_mut"] = qcmg.index.isin(mut_samps).astype(int)
qcmg_rna_sub = qcmg.dropna(subset=["DOCK5_mrna"])
qcmg.to_csv(f"{DATA}/qcmg_paad_dock5.csv")
print(f"QCMG-PAAD total={len(qcmg)}, with DOCK5 RNA-seq={len(qcmg_rna_sub)}, DOCK5 mut={qcmg['DOCK5_mut'].sum() if 'DOCK5_mut' in qcmg else 0}")
summary_surv.append(survival_analysis(qcmg_rna_sub, "DOCK5_mrna", "QCMG-PAAD (mRNA)"))
if "DOCK1_mrna" in qcmg_rna_sub.columns:
    r_q, p_q = stats.spearmanr(qcmg_rna_sub["DOCK5_mrna"], qcmg_rna_sub["DOCK1_mrna"], nan_policy="omit")
    print(f"QCMG-PAAD DOCK5 vs DOCK1 mRNA: rho={r_q:.3f} (p={p_q:.4g})")

# === 3. CPTAC-PDAC (mRNA + PROTEOMICS!) ===
print("\n--- Fetching CPTAC-PDAC (paad_cptac_2021) ---")
cptac_clin = fetch_clinical("paad_cptac_2021")
cptac_mrna = fetch_mol_data("paad_cptac_2021_mrna", cptac_clin["sampleId"])
cptac_prot = fetch_mol_data("paad_cptac_2021_protein_quantification", cptac_clin["sampleId"])
cptac_mut = fetch_mutations("paad_cptac_2021_mutations", cptac_clin["sampleId"])

cptac = cptac_clin.set_index("sampleId")
cptac = cptac.join(parse_os(cptac))
for g in cptac_mrna.columns:
    cptac[f"{g}_mrna"] = cptac_mrna[g]
for g in cptac_prot.columns:
    cptac[f"{g}_prot"] = cptac_prot[g]
if len(cptac_mut):
    for g in ["DOCK5", "KRAS", "TP53", "SMAD4"]:
        mut_samps = set(cptac_mut.loc[cptac_mut["gene"] == g, "sampleId"])
        cptac[f"{g}_mut"] = cptac.index.isin(mut_samps).astype(int)

# Moffitt subtype in CPTAC
cl_c = [f"{g}_mrna" for g in ["GATA6", "TFF1", "AGR2", "FOXA2", "CDH1"] if f"{g}_mrna" in cptac.columns]
ba_c = [f"{g}_mrna" for g in ["KRT17", "KRT5", "S100A2", "VIM", "ZEB1"] if f"{g}_mrna" in cptac.columns]
z_c = (cptac[cl_c + ba_c] - cptac[cl_c + ba_c].mean()) / (cptac[cl_c + ba_c].std() + 1e-9)
cptac["moffitt_diff"] = z_c[cl_c].mean(axis=1) - z_c[ba_c].mean(axis=1)

cptac.to_csv(f"{DATA}/cptac_pdac_dock5.csv")
print(f"CPTAC-PDAC total={len(cptac)}, DOCK5 mRNA n={cptac['DOCK5_mrna'].notna().sum()}, DOCK5 PROTEIN n={cptac['DOCK5_prot'].notna().sum() if 'DOCK5_prot' in cptac else 0}")
if "DOCK5_prot" in cptac.columns:
    r_mp, p_mp = stats.spearmanr(cptac["DOCK5_mrna"], cptac["DOCK5_prot"], nan_policy="omit")
    print(f"CPTAC-PDAC DOCK5 mRNA vs PROTEIN correlation: rho={r_mp:.3f}, p={p_mp:.4g}")
    print(f"CPTAC-PDAC DOCK5 protein stats: mean={cptac['DOCK5_prot'].mean():.3f}, median={cptac['DOCK5_prot'].median():.3f}, pct>0={(cptac['DOCK5_prot']>0).mean()*100:.1f}%")
    summary_surv.append(survival_analysis(cptac, "DOCK5_prot", "CPTAC-PDAC (PROTEIN)"))
    # Protein correlations with pathway partners
    print("CPTAC-PDAC DOCK5 PROTEIN correlations with pathway proteins:")
    for pg in ["DOCK1", "ELMO2", "RAC1", "BCAR1", "CRKL", "ILK", "PTK2", "TLN1", "ITGB1", "YAP1"]:
        if f"{pg}_prot" in cptac.columns:
            rp, pp = stats.spearmanr(cptac["DOCK5_prot"], cptac[f"{pg}_prot"], nan_policy="omit")
            print(f"  DOCK5 vs {pg} protein: rho={rp:.3f} (p={pp:.4g})")
    if "KRAS_mut" in cptac.columns:
        k1 = cptac.loc[cptac["KRAS_mut"]==1, "DOCK5_prot"].dropna()
        k0 = cptac.loc[cptac["KRAS_mut"]==0, "DOCK5_prot"].dropna()
        if len(k1) >= 3 and len(k0) >= 3:
            _, pk = stats.mannwhitneyu(k1, k0)
            print(f"CPTAC-PDAC DOCK5 protein: KRAS-mut (n={len(k1)}, mean={k1.mean():.3f}) vs KRAS-WT (n={len(k0)}, mean={k0.mean():.3f}), MWU p={pk:.4g}")
    r_cm, p_cm = stats.spearmanr(cptac["DOCK5_prot"], cptac["moffitt_diff"], nan_policy="omit")
    print(f"CPTAC-PDAC DOCK5 protein vs Classical-Basal: rho={r_cm:.3f} (p={p_cm:.4g})")

summary_surv.append(survival_analysis(cptac, "DOCK5_mrna", "CPTAC-PDAC (mRNA)"))

surv_df = pd.DataFrame(summary_surv)
surv_df.to_csv(f"{OUT}/patient_cohorts_dock5_survival.csv", index=False)
print("\n=== SURVIVAL SUMMARY ACROSS 3 INDEPENDENT PATIENT COHORTS ===")
print(surv_df.to_string(index=False))
print("\nDONE 02_patient_cohorts_cbioportal.py")
