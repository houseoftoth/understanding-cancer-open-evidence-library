#!/usr/bin/env python3
import os, json, time, urllib.request, urllib.parse
import warnings
warnings.filterwarnings("ignore")

import numpy as np
import pandas as pd
from scipy import stats

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA = os.environ.get("CANCER_DATA_DIR", os.path.join(ROOT, "data"))
OUT = os.path.join(ROOT, "results")
TCGA_CACHE = os.path.join(ROOT, "data", "tcga_cache")
os.makedirs(DATA, exist_ok=True)

def fetch_json(url, payload=None, timeout=30):
    headers = {"Accept": "application/json", "User-Agent": "SashaTothResearch/1.0"}
    if payload is not None:
        data = json.dumps(payload).encode("utf-8")
        headers["Content-Type"] = "application/json"
        req = urllib.request.Request(url, data=data, headers=headers, method="POST")
    else:
        req = urllib.request.Request(url, headers=headers, method="GET")
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        return json.loads(resp.read().decode("utf-8"))

# ==============================================================================
# PART 1: STATIN CLASS DEEP-DIVE IN PRISM 24Q2 (PITAVASTATIN VS ALL STATINS)
# ==============================================================================
print("1. Checking all statins + FAK/SRC/EGFR drugs in PRISM 24Q2...")
prism_mat = pd.read_csv(os.path.join(DATA, "PRISM_24Q2_Extended_Primary_Data_Matrix.csv"), index_col=0)
comp_list = pd.read_csv(os.path.join(DATA, "PRISM_24Q2_Extended_Primary_Compound_List.csv"))
ps_df = pd.read_csv(f"{OUT}/solid_tumor_persister_scores.csv", index_col=0)
solid_models = ps_df.index.intersection(prism_mat.columns)
p_pr = ps_df.loc[solid_models, "persister_score"]
lin_pr = ps_df.loc[solid_models, "OncotreeLineage"]
p_res = p_pr - p_pr.groupby(lin_pr).transform("mean")
hi_pr = p_pr >= p_pr.quantile(0.75)
lo_pr = p_pr <= p_pr.quantile(0.25)

statin_mask = comp_list["Drug.Name"].astype(str).str.contains("STATIN|DEFACTINIB|DASATINIB|OSIMERTINIB|ERLOTINIB", case=False, na=False)
statin_sub = comp_list[statin_mask & comp_list["IDs"].isin(prism_mat.index)].drop_duplicates(subset=["IDs"])
st_rows = []
for _, row in statin_sub.iterrows():
    tid = row["IDs"]
    v = prism_mat.loc[tid, solid_models]
    ok = ~v.isna()
    if ok.sum() < 100:
        continue
    v_res = v[ok] - v[ok].groupby(lin_pr[ok]).transform("mean")
    r_p, p_p = stats.pearsonr(p_res[ok], v_res)
    st_rows.append({
        "drug": row["Drug.Name"],
        "dose": row["dose"],
        "moa": row["MOA"],
        "n_solid": int(ok.sum()),
        "r_partial_persister": r_p,
        "p_val": p_p,
        "mean_lfc_hi": float(v[hi_pr].mean()),
        "mean_lfc_lo": float(v[lo_pr].mean()),
        "frac_kill_hi_lfc1": float((v[hi_pr] < -1.0).mean()),
        "frac_kill_lo_lfc1": float((v[lo_pr] < -1.0).mean()),
    })
st_df = pd.DataFrame(st_rows).sort_values("r_partial_persister")
st_df.to_csv(f"{OUT}/prism_statins_and_trap_drugs.csv", index=False)
print(st_df[["drug", "dose", "n_solid", "r_partial_persister", "p_val", "mean_lfc_hi", "mean_lfc_lo", "frac_kill_hi_lfc1", "frac_kill_lo_lfc1"]].round(3).to_string(index=False))

# ==============================================================================
# PART 2: LIVE TCGA PAN-CANCER ATLAS PATIENT VALIDATION (cBioPortal API)
# ==============================================================================
print("\n2. Querying cBioPortal TCGA Pan-Cancer Atlas across 10 major solid tumor cohorts...")
CBIO = "https://www.cbioportal.org/api"
studies = [
    ("luad_tcga_pan_can_atlas_2018", "Lung Adeno"),
    ("brca_tcga_pan_can_atlas_2018", "Breast"),
    ("coadread_tcga_pan_can_atlas_2018", "Colorectal"),
    ("paad_tcga_pan_can_atlas_2018", "Pancreas"),
    ("gbm_tcga_pan_can_atlas_2018", "Glioblastoma"),
    ("ov_tcga_pan_can_atlas_2018", "Ovarian"),
    ("lihc_tcga_pan_can_atlas_2018", "Liver"),
    ("kirc_tcga_pan_can_atlas_2018", "Kidney ccRCC"),
    ("blca_tcga_pan_can_atlas_2018", "Bladder"),
    ("hnsc_tcga_pan_can_atlas_2018", "Head & Neck"),
]

# Resolve Entrez IDs for our key genes
genes_needed = [
    "CDS1", "CDS2", "RPP25", "RPP25L", "UGDH", "UXS1", "STX2", "STX4", "PTDSS1", "PTDSS2", "CYB5A", "CYB5B",
    "AXL", "VIM", "ZEB1", "FN1", "CD44", "CDH1", "EPCAM", "ESRP1"
]
gene_info = fetch_json(f"{CBIO}/genes/fetch?geneIdType=HUGO_GENE_SYMBOL", payload=genes_needed)
sym_to_entrez = {g["hugoGeneSymbol"]: g["entrezGeneId"] for g in gene_info}
entrez_to_sym = {g["entrezGeneId"]: g["hugoGeneSymbol"] for g in gene_info}
entrez_ids = list(sym_to_entrez.values())
print(f"   Resolved {len(entrez_ids)}/{len(genes_needed)} Entrez IDs via cBioPortal.")

tcga_rows = []
for sid, label in studies:
    try:
        # Find RNA-seq RSEM profile
        profs = fetch_json(f"{CBIO}/studies/{sid}/molecular-profiles")
        rna_prof = None
        for p in profs:
            pid = p["molecularProfileId"]
            if "rna_seq_v2_mrna" in pid and "zscores" not in pid:
                rna_prof = pid
                break
        if not rna_prof:
            print(f"   [skip] {label}: no rna_seq_v2_mrna profile")
            continue

        # Fetch sample list
        slist_id = f"{sid}_rna_seq_v2_mrna"
        # Fetch expression data
        expr_data = fetch_json(
            f"{CBIO}/molecular-profiles/{rna_prof}/molecular-data/fetch?projection=SUMMARY",
            payload={"entrezGeneIds": entrez_ids, "sampleListId": slist_id},
            timeout=45
        )
        # Pivot sample x gene (log2(RSEM + 1))
        recs = {}
        for d in expr_data:
            s = d["sampleId"]
            g = entrez_to_sym.get(d["entrezGeneId"])
            v = d.get("value")
            if g and v is not None:
                recs.setdefault(s, {})[g] = np.log2(max(float(v), 0.0) + 1.0)
        df_t = pd.DataFrame.from_dict(recs, orient="index")
        n_pat = len(df_t)
        if n_pat < 30:
            continue

        # Compute patient persister/mesenchymal score
        m_g = [g for g in ["AXL", "VIM", "ZEB1", "FN1", "CD44"] if g in df_t.columns]
        e_g = [g for g in ["CDH1", "EPCAM", "ESRP1"] if g in df_t.columns]
        zm = ((df_t[m_g] - df_t[m_g].mean()) / df_t[m_g].std()).mean(axis=1)
        ze = ((df_t[e_g] - df_t[e_g].mean()) / df_t[e_g].std()).mean(axis=1)
        ps_pat = zm - ze

        # Key patient correlations & biomarker prevalence (using low threshold log2(RSEM+1) < 5.0 ~ RSEM < 31, and bottom-quartile / very-low < 3.0 ~ RSEM < 7)
        r_cds1_ps, p_cds1_ps = stats.pearsonr(ps_pat.dropna(), df_t.loc[ps_pat.dropna().index, "CDS1"].dropna()) if "CDS1" in df_t.columns else (np.nan, np.nan)
        r_rpp25_ps, _ = stats.pearsonr(ps_pat.dropna(), df_t.loc[ps_pat.dropna().index, "RPP25"].dropna()) if "RPP25" in df_t.columns else (np.nan, np.nan)

        # Fetch clinical OS & DFS/PFS to test if high persister or low CDS1 predicts worse patient outcomes
        clin = fetch_json(f"{CBIO}/studies/{sid}/clinical-data?clinicalDataType=PATIENT&projection=SUMMARY", timeout=45)
        cdf = {}
        for c in clin:
            cid = c["clinicalAttributeId"]
            if cid in ("OS_MONTHS", "OS_STATUS", "PFS_MONTHS", "PFS_STATUS", "DFS_MONTHS", "DFS_STATUS"):
                cdf.setdefault(c["patientId"], {})[cid] = c["value"]
        clin_df = pd.DataFrame.from_dict(cdf, orient="index")
        # Map sampleId -> patientId (TCGA-XX-XXXX-01 -> TCGA-XX-XXXX)
        df_t["patientId"] = [s[:12] for s in df_t.index]
        df_t["ps_pat"] = ps_pat
        merged = df_t.drop_duplicates("patientId").set_index("patientId").join(clin_df, how="inner")

        # Compare median/mean PFS or OS event rate in top vs bottom half of persister score or CDS1-low
        pfs_hr_note = ""
        pfs_p = np.nan
        if "PFS_MONTHS" in merged.columns and "PFS_STATUS" in merged.columns:
            m2 = merged.dropna(subset=["PFS_MONTHS", "PFS_STATUS", "ps_pat"]).copy()
            m2["t"] = pd.to_numeric(m2["PFS_MONTHS"], errors="coerce")
            m2["e"] = m2["PFS_STATUS"].astype(str).str.startswith("1").astype(int)
            m2 = m2.dropna(subset=["t"])
            if len(m2) >= 40 and m2["e"].sum() >= 15:
                # Mann-Whitney / log-rank approximation via event rate at median follow-up or Cox-like score
                hi = m2["ps_pat"] >= m2["ps_pat"].median()
                # Simple log-rank test
                times = np.sort(m2.loc[m2["e"] == 1, "t"].unique())
                O1, E1, V1 = 0.0, 0.0, 0.0
                for ti in times:
                    at_risk = m2["t"] >= ti
                    n_all = at_risk.sum()
                    n1 = (at_risk & hi).sum()
                    d_all = ((m2["t"] == ti) & (m2["e"] == 1)).sum()
                    d1 = ((m2["t"] == ti) & (m2["e"] == 1) & hi).sum()
                    if n_all > 1:
                        O1 += d1
                        E1 += d_all * (n1 / n_all)
                        V1 += d_all * (n1 / n_all) * (1 - n1 / n_all) * ((n_all - d_all) / (n_all - 1))
                if V1 > 0:
                    z_lr = (O1 - E1) / np.sqrt(V1)
                    pfs_p = float(2 * stats.norm.sf(abs(z_lr)))
                    pfs_hr_note = f"z={z_lr:+.2f}"

        tcga_rows.append({
            "study": label,
            "study_id": sid,
            "n_patients": n_pat,
            "r_persister_vs_CDS1": r_cds1_ps,
            "p_persister_vs_CDS1": p_cds1_ps,
            "pct_CDS1_very_low_lt5": float((df_t["CDS1"] < 5.0).mean() * 100) if "CDS1" in df_t.columns else np.nan,
            "pct_RPP25_very_low_lt4": float((df_t["RPP25"] < 4.0).mean() * 100) if "RPP25" in df_t.columns else np.nan,
            "pct_STX2_very_low_lt5": float((df_t["STX2"] < 5.0).mean() * 100) if "STX2" in df_t.columns else np.nan,
            "pct_CYB5A_very_low_lt7": float((df_t["CYB5A"] < 7.0).mean() * 100) if "CYB5A" in df_t.columns else np.nan,
            "median_CDS1_log2": float(df_t["CDS1"].median()) if "CDS1" in df_t.columns else np.nan,
            "median_RPP25_log2": float(df_t["RPP25"].median()) if "RPP25" in df_t.columns else np.nan,
            "median_UGDH_log2": float(df_t["UGDH"].median()) if "UGDH" in df_t.columns else np.nan,
            "pfs_logrank_persister": pfs_hr_note,
            "pfs_logrank_p": pfs_p,
        })
        print(f"   {label:14s} (n={n_pat:4d}): r(persister, CDS1)={r_cds1_ps:+.3f} (p={p_cds1_ps:.1e}), CDS1<5={tcga_rows[-1]['pct_CDS1_very_low_lt5']:.1f}%, RPP25<4={tcga_rows[-1]['pct_RPP25_very_low_lt4']:.1f}%, PFS_persister={pfs_hr_note} (p={pfs_p:.3g})")
    except Exception as e:
        print(f"   [err] {label}: {e}")

tcga_df = pd.DataFrame(tcga_rows)
tcga_df.to_csv(f"{OUT}/tcga_pancancer_patient_validation.csv", index=False)

# ==============================================================================
# PART 3: CLINICALTRIALS.GOV V2 AUDIT (CLINICAL GAP VERIFICATION)
# ==============================================================================
print("\n3. Auditing ClinicalTrials.gov v2 for registered cancer trials on our targets & drugs...")
queries = [
    ("CDS2 cancer", "CDS2 AND cancer"),
    ("RPP25L cancer", "RPP25L AND cancer"),
    ("UXS1 cancer", "UXS1 AND cancer"),
    ("STX4 cancer", "STX4 AND cancer"),
    ("PTDSS1 cancer", "PTDSS1 AND cancer"),
    ("CYB5B cancer", "CYB5B AND cancer"),
    ("FERMT2 / Kindlin-2 cancer", "(FERMT2 OR Kindlin-2) AND cancer"),
    ("ELMO2 cancer", "ELMO2 AND cancer"),
    ("Pitavastatin cancer", "pitavastatin AND cancer"),
    ("Pitavastatin recurrence/persister", "pitavastatin AND (recurrence OR persister OR mesenchymal)"),
    ("Defactinib (FAK) cancer", "defactinib AND cancer"),
    ("Dasatinib + Osimertinib", "dasatinib AND osimertinib"),
    ("Dasatinib + Erlotinib/Gefitinib", "dasatinib AND (erlotinib OR gefitinib)"),
]

ct_rows = []
for label, q in queries:
    try:
        url = "https://clinicaltrials.gov/api/v2/studies?" + urllib.parse.urlencode({"query.term": q, "pageSize": 5, "countTotal": "true"})
        res = fetch_json(url, timeout=20)
        total = res.get("totalCount", 0)
        titles = [s.get("protocolSection", {}).get("identificationModule", {}).get("nctId", "") for s in res.get("studies", [])[:3]]
        ct_rows.append({"query_label": label, "total_trials": total, "sample_ncts": ", ".join(titles)})
        print(f"   {label:35s}: {total:4d} trials  [{', '.join(titles)}]")
    except Exception as e:
        ct_rows.append({"query_label": label, "total_trials": -1, "sample_ncts": str(e)})
        print(f"   {label:35s}: ERROR {e}")

pd.DataFrame(ct_rows).to_csv(f"{OUT}/clinicaltrials_gap_audit.csv", index=False)
print("\nDONE Script 04.")
