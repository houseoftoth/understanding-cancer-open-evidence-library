import json
import time
import urllib.parse
import urllib.request
import zipfile
import pandas as pd
import numpy as np

OUT_DIR = "/workspace/cancer-combinations-study/results"
DATA_DIR = "/workspace/itgav-stx4-study/data"

# Candidate combinations to audit for novelty on ClinicalTrials.gov v2 and Europe PMC
# Format: (id, category, name, ct_query, epmc_query)
candidates = [
    # --- TIER 1: DIRECTLY MEASURED SYNERGY IN NCI ALMANAC (ABCB1-low verified!) ---
    ("C01", "Pharmaceutical (ALMANAC Synergy)", "Valrubicin + Vorinostat",
     "valrubicin AND vorinostat", '"valrubicin" AND "vorinostat"'),
    ("C02", "Pharmaceutical (ALMANAC Synergy)", "Plicamycin (Mithramycin) + Valrubicin",
     "(plicamycin OR mithramycin) AND valrubicin", '("plicamycin" OR "mithramycin") AND "valrubicin"'),
    ("C03", "Pharmaceutical (ALMANAC Synergy)", "Plicamycin (Mithramycin) + Vismodegib",
     "(plicamycin OR mithramycin) AND vismodegib", '("plicamycin" OR "mithramycin") AND "vismodegib"'),
    ("C04", "Pharmaceutical (ALMANAC Synergy)", "Plicamycin (Mithramycin) + Gefitinib",
     "(plicamycin OR mithramycin) AND gefitinib", '("plicamycin" OR "mithramycin") AND "gefitinib"'),
    ("C05", "Pharmaceutical (ALMANAC Synergy)", "Clofarabine + Bortezomib",
     "clofarabine AND bortezomib", '"clofarabine" AND "bortezomib"'),
    ("C06", "Pharmaceutical (ALMANAC Synergy)", "Valrubicin + Everolimus",
     "valrubicin AND everolimus", '"valrubicin" AND "everolimus"'),
    ("C07", "Pharmaceutical (ALMANAC Synergy)", "Vinblastine + Vismodegib",
     "vinblastine AND vismodegib", '"vinblastine" AND "vismodegib"'),
    ("C08", "Pharmaceutical (ALMANAC Synergy)", "Azacitidine + Cabazitaxel",
     "azacitidine AND cabazitaxel", '"azacitidine" AND "cabazitaxel"'),
    ("C09", "Pharmaceutical (ALMANAC Synergy)", "Vorinostat + Exemestane",
     "vorinostat AND exemestane", '"vorinostat" AND "exemestane"'),
    ("C10", "Pharmaceutical (ALMANAC Synergy)", "Tretinoin (ATRA) + Paclitaxel",
     "(tretinoin OR ATRA) AND paclitaxel", '("tretinoin" OR "all-trans retinoic acid") AND "paclitaxel" AND cancer'),
    ("C11", "Pharmaceutical (ALMANAC Synergy)", "Bortezomib + Erlotinib",
     "bortezomib AND erlotinib", '"bortezomib" AND "erlotinib" AND cancer'),

    # --- TIER 2: COMPLEMENTARY TWO-STATE PAIRS IN PRISM 24Q2 (Untested together) ---
    ("C12", "Two-State Pharmaceutical (PRISM)", "Pitavastatin + Neratinib (or Sapitinib / Afatinib)",
     "pitavastatin AND (neratinib OR sapitinib OR afatinib)", '"pitavastatin" AND ("neratinib" OR "sapitinib" OR "afatinib")'),
    ("C13", "Two-State Pharmaceutical + Immuno (PRISM)", "UNC2025 (MERTK inhibitor) + MRS-1220 (A3 Adenosine Antagonist)",
     "UNC2025 AND MRS-1220", '"UNC2025" AND "MRS-1220"'),
    ("C14", "Two-State Pharmaceutical + Immuno (PRISM)", "Pemigatinib (FGFR1-3) + MRS-1220 (A3 Adenosine Antagonist)",
     "pemigatinib AND (MRS-1220 OR adenosine)", '"pemigatinib" AND ("MRS-1220" OR "A3 adenosine")'),
    ("C15", "Two-State Pharmaceutical (PRISM)", "MK-0429 (Integrin av) + Taselisib (PI3Ka)",
     "MK-0429 AND taselisib", '"MK-0429" AND "taselisib"'),
    ("C16", "Two-State Pharmaceutical (PRISM)", "MK-0429 (Integrin av) + Spironolactone",
     "MK-0429 AND spironolactone", '"MK-0429" AND "spironolactone"'),
    ("C17", "Two-State Pharmaceutical (PRISM)", "Simvastatin (or Pitavastatin) + MRS-1220 (A3 Adenosine Antagonist)",
     "(simvastatin OR pitavastatin) AND MRS-1220", '("simvastatin" OR "pitavastatin") AND "MRS-1220"'),
    ("C18", "Two-State Pharmaceutical (PRISM)", "BNC105 + Neratinib (or Mobocertinib / Afatinib)",
     "BNC105 AND (neratinib OR afatinib OR mobocertinib)", '"BNC105" AND ("neratinib" OR "afatinib" OR "mobocertinib")'),
    ("C19", "Two-State Pharmaceutical (PRISM)", "L-778123 (FTI/GGTI) + Ibrutinib",
     "L-778123 AND ibrutinib", '"L-778123" AND "ibrutinib"'),

    # --- TIER 3: 3-PART BIOMEDICAL / IMMUNOTHERAPY / TUMOR-SELECTIVE DELIVERY ---
    ("C20", "3-Part Epigenetic + Metabolic + Immunotherapy", "Decitabine (or Azacitidine) + Pitavastatin + Anti-PD-1",
     "(decitabine OR azacitidine) AND pitavastatin AND (pembrolizumab OR nivolumab OR PD-1)", '("decitabine" OR "azacitidine") AND "pitavastatin" AND ("PD-1" OR "pembrolizumab" OR "nivolumab")'),
    ("C21", "3-Part Immunotherapy + Two-State", "UNC2025 (MERTK) + Afatinib/Neratinib + Anti-PD-1",
     "UNC2025 AND (afatinib OR neratinib) AND (PD-1 OR pembrolizumab)", '"UNC2025" AND ("afatinib" OR "neratinib")'),
    ("C22", "Tumor-Selective Delivery + Epigenetic + Immuno", "RGD/Albumin-Targeted Valrubicin Nanoparticle + Vorinostat + IL-15/Anti-PD-1",
     "valrubicin AND vorinostat AND (PD-1 OR IL-15 OR immunotherapy)", '"valrubicin" AND "vorinostat" AND ("immunotherapy" OR "PD-1" OR "IL-15")'),
    ("C23", "PDAC Dual-Subtype Biomedical (PROTAC + Vaccine)", "Tumor-Targeted GRK2 PROTAC + DOCK5/KRAS G12D-V Safe Neoantigen Vaccine (excluding G12R)",
     "GRK2 AND DOCK5 AND pancreatic", '("GRK2" OR "ADRBK1") AND "DOCK5"'),
]

def query_ctgov(term):
    url = "https://clinicaltrials.gov/api/v2/studies?" + urllib.parse.urlencode({
        "query.term": term,
        "countTotal": "true",
        "pageSize": "5",
    })
    req = urllib.request.Request(url, headers={"User-Agent": "SashaTothResearchBot/1.0"})
    try:
        with urllib.request.urlopen(req, timeout=15) as resp:
            data = json.loads(resp.read().decode("utf-8"))
            total = data.get("totalCount", 0)
            ncts = [s.get("protocolSection", {}).get("identificationModule", {}).get("nctId", "") for s in data.get("studies", [])[:3]]
            return total, ",".join(ncts)
    except Exception as e:
        return -1, str(e)[:60]

def query_epmc(term):
    url = "https://www.ebi.ac.uk/europepmc/webservices/rest/search?" + urllib.parse.urlencode({
        "query": term,
        "format": "json",
        "pageSize": "3",
        "resultType": "lite",
    })
    req = urllib.request.Request(url, headers={"User-Agent": "SashaTothResearchBot/1.0"})
    try:
        with urllib.request.urlopen(req, timeout=15) as resp:
            data = json.loads(resp.read().decode("utf-8"))
            total = data.get("hitCount", 0)
            pmids = [r.get("pmid", r.get("id", "")) for r in data.get("resultList", {}).get("result", [])[:3]]
            return total, ",".join([p for p in pmids if p])
    except Exception as e:
        return -1, str(e)[:60]

rows = []
for cid, cat, name, ctq, epq in candidates:
    ct_n, ct_ids = query_ctgov(ctq)
    ep_n, ep_ids = query_epmc(epq)
    rows.append({
        "id": cid, "category": cat, "combination": name,
        "ctgov_trials": ct_n, "ctgov_sample": ct_ids,
        "epmc_papers": ep_n, "epmc_sample": ep_ids,
    })
    time.sleep(0.15)

res_df = pd.DataFrame(rows)
res_df.to_csv(f"{OUT_DIR}/novelty_audit_ctgov_epmc.csv", index=False)
print("=== LIVE NOVELTY AUDIT (ClinicalTrials.gov v2 + Europe PMC) ===")
print(res_df[["id", "combination", "ctgov_trials", "epmc_papers", "ctgov_sample"]].to_string(index=False))

# =====================================================================
# HPA/GTEx Healthy Tissue Organ Expression Check for Key Drug Targets
# =====================================================================
print("\n=== HPA/GTEx HEALTHY TISSUE ORGAN SAFETY CHECK ===")
with zipfile.ZipFile(f"{DATA_DIR}/rna_tissue_consensus.tsv.zip") as z:
    fname = z.namelist()[0]
    with z.open(fname) as f:
        hpa = pd.read_csv(f, sep="\t")

targets = [
    "ITGAV", "STX4", "CDS2", "CDS1", "PTK2", "HMGCR", "MERTK", "ADORA3",
    "FGFR1", "FGFR2", "FGFR3", "EGFR", "ERBB2", "PIK3CA", "HDAC1", "HDAC2",
    "SP1", "SMO", "PSMB5", "MTOR", "DNMT1", "GRK2", "ADRBK1", "DOCK5", "UXS1", "PTDSS1", "RPP25L"
]
vital_organs = ["heart muscle", "cerebral cortex", "liver", "kidney", "bone marrow", "lung"]
hpa_sub = hpa[hpa["Gene name"].isin(targets)].copy()

safety_rows = []
for g, grp in hpa_sub.groupby("Gene name"):
    med = grp["nTPM"].median()
    mx_row = grp.loc[grp["nTPM"].idxmax()]
    vital = grp[grp["Tissue"].isin(vital_organs)].set_index("Tissue")["nTPM"].to_dict()
    safety_rows.append({
        "gene": g,
        "median_nTPM": round(med, 1),
        "max_tissue": f"{mx_row['Tissue']} ({mx_row['nTPM']:.1f})",
        "heart": round(vital.get("heart muscle", np.nan), 1),
        "brain_cortex": round(vital.get("cerebral cortex", np.nan), 1),
        "liver": round(vital.get("liver", np.nan), 1),
        "kidney": round(vital.get("kidney", np.nan), 1),
        "bone_marrow": round(vital.get("bone marrow", np.nan), 1),
    })
saf_df = pd.DataFrame(safety_rows).sort_values("median_nTPM")
saf_df.to_csv(f"{OUT_DIR}/hpa_target_organ_safety.csv", index=False)
print(saf_df.to_string(index=False))
