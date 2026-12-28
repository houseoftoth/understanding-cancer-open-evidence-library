#!/usr/bin/env python3
"""
Download public clinical and somatic mutation data from cBioPortal REST API
for four landmark pan-cancer cohorts:
  1. msk_impact_50k_2026 (MSK-IMPACT 50K, Cancer Cell 2026) - Discovery
  2. *_tcga_pan_can_atlas_2018 (32 TCGA PanCancer Atlas studies) - Validation
  3. pediatric_dkfz_2017 (DKFZ Pediatric Pan-Cancer, Nature 2017) - Pediatric primary/mixed
  4. pancan_mappyacts_2022 (MAPPYACTS Trial, Cancer Discovery 2022) - Pediatric relapsed/refractory

All data are freely accessible via https://www.cbioportal.org/api without credentials.
"""
import json
import os
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
import pandas as pd
import requests

BASE = "https://www.cbioportal.org/api"
from pathlib import Path
BASE_DIR = Path(__file__).resolve().parent.parent
OUT_DIR = str(BASE_DIR / "data")
os.makedirs(OUT_DIR, exist_ok=True)

# Predefined 25 pan-cancer driver genes for Part 1 (Survival Epistasis)
DRIVER_GENES_25 = [
    "TP53", "KRAS", "PIK3CA", "APC", "PTEN",
    "ARID1A", "BRAF", "EGFR", "RB1", "CDKN2A",
    "ATM", "BRCA2", "NF1", "KMT2D", "SMAD4",
    "STK11", "KEAP1", "CTNNB1", "IDH1", "ERBB2",
    "TERT", "PBRM1", "ATRX", "FBXW7", "NRAS"
]

# Additional canonical actionable genes for Part 2 (Pediatric/AYA Actionable Gap)
EXTRA_ACTIONABLE_GENES = ["BRCA1", "IDH2", "FGFR2", "FGFR3", "KIT", "MET", "ALK", "RET"]
ALL_GENES = DRIVER_GENES_25 + EXTRA_ACTIONABLE_GENES

SESSION = requests.Session()
SESSION.headers.update({"Accept": "application/json", "Content-Type": "application/json"})


def api_get(path, params=None, retries=3):
    for attempt in range(retries):
        try:
            r = SESSION.get(f"{BASE}{path}", params=params, timeout=60)
            r.raise_for_status()
            return r.json()
        except Exception as e:
            if attempt == retries - 1:
                raise
            time.sleep(2 * (attempt + 1))


def api_post(path, payload, params=None, retries=3):
    for attempt in range(retries):
        try:
            r = SESSION.post(f"{BASE}{path}", json=payload, params=params, timeout=120)
            r.raise_for_status()
            return r.json()
        except Exception as e:
            if attempt == retries - 1:
                raise
            time.sleep(2 * (attempt + 1))


def resolve_genes(symbols):
    data = api_post("/genes/fetch", symbols, params={"geneIdType": "HUGO_GENE_SYMBOL"})
    return {g["hugoGeneSymbol"]: g["entrezGeneId"] for g in data}


def fetch_clinical_wide(study_id, entity_type, attrs):
    """Fetch specific clinical attributes for a study via /clinical-data/fetch (fast, filtered)."""
    # First get all clinical data for specific attribute IDs using GET clinical-data?clinicalDataType=...&attributeId=...
    # Actually GET /studies/{studyId}/clinical-data?clinicalDataType=PATIENT&projection=SUMMARY fetches all attrs at once;
    # for 50k samples, filtering by attributeId is much faster!
    rows = []
    for attr in attrs:
        # Use /studies/{studyId}/clinical-data?clinicalDataType=...&attributeId=...
        data = api_get(f"/studies/{study_id}/clinical-data", params={
            "clinicalDataType": entity_type,
            "attributeId": attr,
            "projection": "SUMMARY",
            "pageSize": 100000
        })
        for d in data:
            key = d["patientId"] if entity_type == "PATIENT" else d["sampleId"]
            rows.append((key, d["patientId"], d.get("sampleId", ""), attr, d["value"]))
    if not rows:
        return pd.DataFrame()
    df = pd.DataFrame(rows, columns=["entity_id", "patientId", "sampleId", "attr", "value"])
    if entity_type == "PATIENT":
        wide = df.pivot_table(index="patientId", columns="attr", values="value", aggfunc="first").reset_index()
    else:
        # Keep patientId mapping
        s2p = df[["sampleId", "patientId"]].drop_duplicates()
        wide = df.pivot_table(index="sampleId", columns="attr", values="value", aggfunc="first").reset_index()
        wide = wide.merge(s2p, on="sampleId", how="left")
    return wide


def fetch_mutations_for_study(study_id, sample_list_id, entrez_to_hugo):
    profile_id = f"{study_id}_mutations"
    entrez_ids = list(entrez_to_hugo.keys())
    # Fetch in chunks of 10 genes to keep responses snappy
    all_muts = []
    for i in range(0, len(entrez_ids), 10):
        chunk = entrez_ids[i:i+10]
        data = api_post(
            f"/molecular-profiles/{profile_id}/mutations/fetch",
            {"sampleListId": sample_list_id, "entrezGeneIds": chunk},
            params={"projection": "SUMMARY"}
        )
        for m in data:
            all_muts.append({
                "studyId": study_id,
                "patientId": m.get("patientId"),
                "sampleId": m.get("sampleId"),
                "gene": entrez_to_hugo.get(m.get("entrezGeneId"), str(m.get("entrezGeneId"))),
                "proteinChange": m.get("proteinChange", ""),
                "mutationType": m.get("mutationType", ""),
                "variantType": m.get("variantType", ""),
            })
    return all_muts


def fetch_sequenced_samples(study_id, sample_list_id):
    sl = api_get(f"/sample-lists/{sample_list_id}")
    return sl.get("sampleIds", [])


def main():
    t_start = time.time()
    gene_map = resolve_genes(ALL_GENES)
    entrez_to_hugo = {v: k for k, v in gene_map.items()}
    print(f"Resolved {len(gene_map)}/{len(ALL_GENES)} genes")

    # 1. MSK-IMPACT 50K
    print("\n[1/4] Fetching msk_impact_50k_2026...")
    t0 = time.time()
    msk_seq = fetch_sequenced_samples("msk_impact_50k_2026", "msk_impact_50k_2026_sequenced")
    msk_pat = fetch_clinical_wide("msk_impact_50k_2026", "PATIENT", ["OS_MONTHS", "OS_STATUS", "AGE_AT_DX", "SEX"])
    msk_smp = fetch_clinical_wide("msk_impact_50k_2026", "SAMPLE", ["CANCER_TYPE", "CANCER_TYPE_DETAILED", "SAMPLE_TYPE", "TMB_SCORE", "MUTATION_COUNT"])
    msk_smp = msk_smp[msk_smp["sampleId"].isin(set(msk_seq))].copy()
    msk_clin = msk_smp.merge(msk_pat, on="patientId", how="left")
    msk_muts = pd.DataFrame(fetch_mutations_for_study("msk_impact_50k_2026", "msk_impact_50k_2026_sequenced", entrez_to_hugo))
    msk_clin.to_parquet(f"{OUT_DIR}/msk50k_clinical.parquet", index=False)
    msk_muts.to_parquet(f"{OUT_DIR}/msk50k_mutations.parquet", index=False)
    print(f"  MSK-50K done in {time.time()-t0:.1f}s: {len(msk_clin)} sequenced samples, {msk_clin['patientId'].nunique()} patients, {len(msk_muts)} mutations")

    # 2. TCGA PanCancer Atlas 2018 (32 studies)
    print("\n[2/4] Fetching 32 TCGA PanCancer Atlas 2018 studies...")
    t0 = time.time()
    all_studies = api_get("/studies", params={"projection": "SUMMARY", "pageSize": 1000})
    tcga_ids = sorted([s["studyId"] for s in all_studies if s["studyId"].endswith("_tcga_pan_can_atlas_2018")])

    def fetch_one_tcga(sid):
        seq = fetch_sequenced_samples(sid, f"{sid}_sequenced")
        pat = fetch_clinical_wide(sid, "PATIENT", ["OS_MONTHS", "OS_STATUS", "AGE", "SEX", "CANCER_TYPE_ACRONYM"])
        smp = fetch_clinical_wide(sid, "SAMPLE", ["CANCER_TYPE", "CANCER_TYPE_DETAILED", "SAMPLE_TYPE", "TMB_NONSYNONYMOUS", "MUTATION_COUNT"])
        if len(smp) > 0:
            smp = smp[smp["sampleId"].isin(set(seq))].copy()
            clin = smp.merge(pat, on="patientId", how="left")
            clin["studyId"] = sid
        else:
            clin = pd.DataFrame()
        muts = fetch_mutations_for_study(sid, f"{sid}_sequenced", entrez_to_hugo)
        return sid, clin, muts

    tcga_clins, tcga_muts = [], []
    with ThreadPoolExecutor(max_workers=6) as ex:
        futs = [ex.submit(fetch_one_tcga, sid) for sid in tcga_ids]
        for fut in as_completed(futs):
            sid, clin, muts = fut.result()
            tcga_clins.append(clin)
            tcga_muts.extend(muts)
    tcga_clin_df = pd.concat(tcga_clins, ignore_index=True)
    tcga_mut_df = pd.DataFrame(tcga_muts)
    tcga_clin_df.to_parquet(f"{OUT_DIR}/tcga_clinical.parquet", index=False)
    tcga_mut_df.to_parquet(f"{OUT_DIR}/tcga_mutations.parquet", index=False)
    print(f"  TCGA done in {time.time()-t0:.1f}s: {len(tcga_ids)} studies, {len(tcga_clin_df)} sequenced samples, {tcga_clin_df['patientId'].nunique()} patients, {len(tcga_mut_df)} mutations")

    # 3. Pediatric DKFZ 2017
    print("\n[3/4] Fetching pediatric_dkfz_2017...")
    t0 = time.time()
    dkfz_seq = fetch_sequenced_samples("pediatric_dkfz_2017", "pediatric_dkfz_2017_sequenced")
    dkfz_pat = fetch_clinical_wide("pediatric_dkfz_2017", "PATIENT", ["AGE", "SEX"])
    dkfz_smp = fetch_clinical_wide("pediatric_dkfz_2017", "SAMPLE", ["CANCER_TYPE", "CANCER_TYPE_DETAILED", "SAMPLE_TYPE", "TMB_NONSYNONYMOUS", "MUTATION_COUNT"])
    dkfz_smp = dkfz_smp[dkfz_smp["sampleId"].isin(set(dkfz_seq))].copy()
    dkfz_clin = dkfz_smp.merge(dkfz_pat, on="patientId", how="left")
    dkfz_muts = pd.DataFrame(fetch_mutations_for_study("pediatric_dkfz_2017", "pediatric_dkfz_2017_sequenced", entrez_to_hugo))
    dkfz_clin.to_parquet(f"{OUT_DIR}/ped_dkfz_clinical.parquet", index=False)
    dkfz_muts.to_parquet(f"{OUT_DIR}/ped_dkfz_mutations.parquet", index=False)
    print(f"  DKFZ done in {time.time()-t0:.1f}s: {len(dkfz_clin)} sequenced samples, {len(dkfz_muts)} mutations")

    # 4. Pediatric MAPPYACTS 2022
    print("\n[4/4] Fetching pancan_mappyacts_2022...")
    t0 = time.time()
    map_seq = fetch_sequenced_samples("pancan_mappyacts_2022", "pancan_mappyacts_2022_sequenced")
    map_pat = fetch_clinical_wide("pancan_mappyacts_2022", "PATIENT", ["AGE", "SEX"])
    map_smp = fetch_clinical_wide("pancan_mappyacts_2022", "SAMPLE", ["CANCER_TYPE", "CANCER_TYPE_DETAILED", "TMB_NONSYNONYMOUS", "MUTATION_COUNT"])
    map_smp = map_smp[map_smp["sampleId"].isin(set(map_seq))].copy()
    map_clin = map_smp.merge(map_pat, on="patientId", how="left")
    map_muts = pd.DataFrame(fetch_mutations_for_study("pancan_mappyacts_2022", "pancan_mappyacts_2022_sequenced", entrez_to_hugo))
    map_clin.to_parquet(f"{OUT_DIR}/ped_mappyacts_clinical.parquet", index=False)
    map_muts.to_parquet(f"{OUT_DIR}/ped_mappyacts_mutations.parquet", index=False)
    print(f"  MAPPYACTS done in {time.time()-t0:.1f}s: {len(map_clin)} sequenced samples, {len(map_muts)} mutations")

    print(f"\nALL DATA FETCHED in {time.time()-t_start:.1f}s!")


if __name__ == "__main__":
    main()
