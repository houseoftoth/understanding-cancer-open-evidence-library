import json
import time
import urllib.parse
import urllib.request
import pandas as pd
import numpy as np

OUT_DIR = "/workspace/cancer-combinations-study/results"
DATA_DIR = "/workspace/itgav-stx4-study/data"
SCW_DIR = "/workspace/shared-cancer-weaknesses/results"

# 1. Exact PRISM 24Q2 metrics for specific curated pairs (including selectivity vs neither-dep)
pers = pd.read_csv(f"{SCW_DIR}/solid_tumor_persister_scores.csv")
crispr_head = pd.read_csv(f"{DATA_DIR}/CRISPRGeneEffect.csv", nrows=0)
cid = crispr_head.columns[0]
want = ["ITGAV", "STX4", "CDS2", "PTK2", "GPX4", "UXS1"]
gcols = {c.split(" ")[0]: c for c in crispr_head.columns[1:] if c.split(" ")[0] in want}
crispr = pd.read_csv(f"{DATA_DIR}/CRISPRGeneEffect.csv", usecols=[cid] + list(gcols.values())).rename(columns={cid: "ModelID", **{v: k for k, v in gcols.items()}})
base = pers.merge(crispr, on="ModelID", how="inner")

drug_stats = pd.read_csv(f"{OUT_DIR}/prism_all_drugs_weakness_correlations.csv")
prism = pd.read_csv(f"{DATA_DIR}/PRISM_24Q2_Extended_Primary_Data_Matrix.csv", index_col=0)
prism_models = prism if str(prism.index[0]).startswith("ACH-") else prism.T
shared = [m for m in base["ModelID"] if m in prism_models.index]
P = prism_models.loc[shared]
B = base.set_index("ModelID").loc[shared]

def get_id(name, direction):
    sub = drug_stats[drug_stats["name"].str.upper() == name.upper()]
    if len(sub) == 0: return None
    return sub.sort_values("r_persister", ascending=(direction == "pers")).iloc[0]["drug_id"]

pairs_to_check = [
    ("PITAVASTATIN", "NERATINIB"),
    ("PITAVASTATIN", "AZD8931"),
    ("PITAVASTATIN", "AFATINIB"),
    ("PITAVASTATIN", "MOBOCERTINIB"),
    ("PITAVASTATIN", "MRS-1220"),
    ("SIMVASTATIN", "MRS-1220"),
    ("UNC2025", "MRS-1220"),
    ("UNC2025", "NERATINIB"),
    ("UNC2025", "AFATINIB"),
    ("PEMIGATINIB", "MRS-1220"),
    ("MK-0429", "TASELISIB"),
    ("MK-0429", "SPIRONOLACTONE"),
    ("MK-0429", "MRS-1220"),
    ("BNC105", "NERATINIB"),
    ("BNC105", "AFATINIB"),
    ("L-778123", "IBRUTINIB"),
]

itg_or_stx = (B["ITGAV"] < -0.5) | (B["STX4"] < -0.5)
neither = ~itg_or_stx
high_pers = B["persister_score"] > 0.5
low_epi = B["persister_score"] < -0.5

rows = []
for a, b in pairs_to_check:
    ida = get_id(a, "pers")
    idb = get_id(b, "epi")
    if not ida or not idb:
        continue
    va, vb = P[ida], P[idb]
    both = va.notna() & vb.notna()
    ka, kb = va[both] < -1.0, vb[both] < -1.0
    u_all = (ka | kb).mean() * 100
    gain = u_all - max(ka.mean()*100, kb.mean()*100)
    r_ab = va[both].rank().corr(vb[both].rank())
    u_dep = ((va[both & itg_or_stx] < -1.0) | (vb[both & itg_or_stx] < -1.0)).mean() * 100
    u_nei = ((va[both & neither] < -1.0) | (vb[both & neither] < -1.0)).mean() * 100
    u_p = ((va[both & high_pers] < -1.0) | (vb[both & high_pers] < -1.0)).mean() * 100
    u_e = ((va[both & low_epi] < -1.0) | (vb[both & low_epi] < -1.0)).mean() * 100
    rows.append({
        "drug_A": a, "drug_B": b, "n": int(both.sum()),
        "kill_A": round(ka.mean()*100, 1), "kill_B": round(kb.mean()*100, 1),
        "union_all": round(u_all, 1), "gain": round(gain, 1),
        "union_dep": round(u_dep, 1), "union_neither": round(u_nei, 1),
        "kill_pers": round(u_p, 1), "kill_epi": round(u_e, 1),
        "r_AB": round(r_ab, 3),
    })

res = pd.DataFrame(rows)
res.to_csv(f"{OUT_DIR}/prism_final_curated_pairs.csv", index=False)
print("=== FINAL CURATED PRISM 24Q2 PAIRS (WITH SELECTIVITY VS NEITHER-DEP) ===")
print(res.to_string(index=False))

# 2. Check Europe PMC TITLE_ABS hits for our candidate pairs (true combination studies vs full-text table mentions)
ta_queries = [
    ("Valrubicin + Vorinostat", 'TITLE_ABS:("valrubicin" AND "vorinostat")'),
    ("Plicamycin + Valrubicin", 'TITLE_ABS:(("plicamycin" OR "mithramycin") AND "valrubicin")'),
    ("Plicamycin + Vismodegib", 'TITLE_ABS:(("plicamycin" OR "mithramycin") AND "vismodegib")'),
    ("Plicamycin + Gefitinib", 'TITLE_ABS:(("plicamycin" OR "mithramycin") AND "gefitinib")'),
    ("Valrubicin + Everolimus", 'TITLE_ABS:("valrubicin" AND "everolimus")'),
    ("Pitavastatin + Neratinib/Sapitinib/Afatinib", 'TITLE_ABS:("pitavastatin" AND ("neratinib" OR "sapitinib" OR "afatinib"))'),
    ("UNC2025 + MRS-1220", 'TITLE_ABS:("UNC2025" AND "MRS-1220")'),
    ("Pemigatinib + MRS-1220", 'TITLE_ABS:("pemigatinib" AND "MRS-1220")'),
    ("MK-0429 + Taselisib", 'TITLE_ABS:("MK-0429" AND "taselisib")'),
    ("MK-0429 + Spironolactone", 'TITLE_ABS:("MK-0429" AND "spironolactone")'),
    ("Simvastatin/Pitavastatin + MRS-1220", 'TITLE_ABS:(("simvastatin" OR "pitavastatin") AND "MRS-1220")'),
    ("BNC105 + Neratinib/Afatinib", 'TITLE_ABS:("BNC105" AND ("neratinib" OR "afatinib"))'),
    ("Decitabine/Azacitidine + Pitavastatin + PD-1", 'TITLE_ABS:(("decitabine" OR "azacitidine") AND "pitavastatin")'),
    ("UNC2025 + Afatinib/Neratinib", 'TITLE_ABS:("UNC2025" AND ("afatinib" OR "neratinib"))'),
]
print("\n=== EUROPE PMC TITLE+ABSTRACT CO-MENTION CHECK ===")
ta_rows = []
for name, q in ta_queries:
    url = "https://www.ebi.ac.uk/europepmc/webservices/rest/search?" + urllib.parse.urlencode({"query": q, "format": "json", "pageSize": "3"})
    req = urllib.request.Request(url, headers={"User-Agent": "SashaTothResearchBot/1.0"})
    try:
        with urllib.request.urlopen(req, timeout=15) as resp:
            d = json.loads(resp.read().decode("utf-8"))
            n = d.get("hitCount", 0)
            pmids = [r.get("pmid", r.get("id", "")) for r in d.get("resultList", {}).get("result", [])[:3]]
            print(f"  {name:46s} | TITLE_ABS hits = {n:3d} | {','.join([p for p in pmids if p])}")
            ta_rows.append({"combination": name, "epmc_title_abs_hits": n, "sample_ids": ",".join([p for p in pmids if p])})
    except Exception as e:
        print(f"  {name:46s} | ERR: {e}")
    time.sleep(0.1)
pd.DataFrame(ta_rows).to_csv(f"{OUT_DIR}/novelty_audit_title_abs.csv", index=False)

# 3. Check what NCT04591431 actually is
try:
    req = urllib.request.Request("https://clinicaltrials.gov/api/v2/studies/NCT04591431", headers={"User-Agent": "SashaTothResearchBot/1.0"})
    with urllib.request.urlopen(req, timeout=15) as resp:
        d = json.loads(resp.read().decode("utf-8"))
        title = d.get("protocolSection", {}).get("identificationModule", {}).get("briefTitle", "")
        print("\nNCT04591431 title:", title)
except Exception as e:
    print("NCT04591431 err:", e)
