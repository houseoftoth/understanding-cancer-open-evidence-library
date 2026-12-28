#!/usr/bin/env python3
"""
02_iedb_hla_and_cns_safety_screen.py
1. Fetches canonical human KRAS (P01116) & TP53 (P04637) from UniProt.
2. Builds 25-mer Synthetic Long Peptides (SLPs) for PDAC-NeoSafe-8 + matched wild-type SLPs.
3. Queries live IEDB NetMHCpan 4.1 (Class I, 12 globally diverse HLA alleles, 9- & 10-mers)
   and IEDB MHC-II (6 HLA-DRB1 alleles, 15-mers) for both Mutant and Wild-Type.
4. Computes Differential Agretopicity Index (DAI = WT_IC50 / Mut_IC50) for self-tolerance safety.
5. Downloads Human Swiss-Prot proteome (~20,400 proteins) & scans top mutant epitopes for
   0/1/2-mismatch molecular mimicry (especially TCR-facing positions 4-8).
6. Joins near-matches with HPA+GTEx normal tissue expression (Brain/CNS, Heart, Pancreas).
7. Checks IEDB experimental database for existing human T-cell assay evidence.
"""
import os, io, gzip, time, zipfile, json
from concurrent.futures import ThreadPoolExecutor, as_completed
import requests
import pandas as pd
import numpy as np

DATA_DIR = "/workspace/cancer-vaccine-study/data"
OUT_DIR = "/workspace/cancer-vaccine-study/results"
os.makedirs(DATA_DIR, exist_ok=True)
os.makedirs(OUT_DIR, exist_ok=True)

# 1. Fetch canonical human KRAS & TP53 sequences
def fetch_uniprot_fasta(acc):
    p = f"{DATA_DIR}/{acc}.fasta"
    if not os.path.exists(p):
        r = requests.get(f"https://rest.uniprot.org/uniprotkb/{acc}.fasta", timeout=30)
        r.raise_for_status()
        open(p, "w").write(r.text)
    lines = [l.strip() for l in open(p) if not l.startswith(">")]
    return "".join(lines)

seqs = {
    "KRAS": fetch_uniprot_fasta("P01116"),
    "TP53": fetch_uniprot_fasta("P04637"),
}
print(f"KRAS len={len(seqs['KRAS'])}, TP53 len={len(seqs['TP53'])}")

TARGETS = [
    ("KRAS", "G12D", 12, "G", "D"),
    ("KRAS", "G12V", 12, "G", "V"),
    ("KRAS", "G12R", 12, "G", "R"),
    ("KRAS", "Q61H", 61, "Q", "H"),
    ("TP53", "R175H", 175, "R", "H"),
    ("TP53", "R248W", 248, "R", "W"),
    ("TP53", "R248Q", 248, "R", "Q"),
    ("TP53", "R273H", 273, "R", "H"),
]

slps = []
for gene, var, pos, wt_aa, mut_aa in TARGETS:
    s = seqs[gene]
    assert s[pos - 1] == wt_aa, f"Mismatch {gene} {pos}: expected {wt_aa}, got {s[pos-1]}"
    start = max(0, pos - 13)
    end = min(len(s), start + 25)
    wt_slp = s[start:end]
    rel_pos = (pos - 1) - start  # 0-based index of mutated residue inside SLP
    mut_slp = wt_slp[:rel_pos] + mut_aa + wt_slp[rel_pos+1:]
    slps.append({
        "id": f"{gene}_{var}",
        "gene": gene,
        "variant": var,
        "protein_pos": pos,
        "slp_start_1based": start + 1,
        "slp_end_1based": end,
        "mut_idx_0based": rel_pos,
        "wt_slp": wt_slp,
        "mut_slp": mut_slp,
    })

df_slp = pd.DataFrame(slps)
df_slp.to_csv(f"{OUT_DIR}/neosafe8_25mer_slps.csv", index=False)
print(df_slp[["id", "mut_slp", "wt_slp"]].to_string(index=False))

# 2. Query IEDB NetMHCpan 4.1 (Class I) across 12 globally diverse HLA alleles
HLA_I = [
    "HLA-A*02:01", "HLA-A*11:01", "HLA-A*03:01", "HLA-A*01:01",
    "HLA-A*24:02", "HLA-A*30:01", "HLA-B*07:02", "HLA-B*08:01",
    "HLA-B*35:01", "HLA-B*40:01", "HLA-C*08:02", "HLA-C*07:02"
]
HLA_II = [
    "HLA-DRB1*01:01", "HLA-DRB1*03:01", "HLA-DRB1*04:01",
    "HLA-DRB1*07:01", "HLA-DRB1*11:01", "HLA-DRB1*15:01"
]

def query_iedb_mhci(seq_id, seq_text, alleles, length):
    allele_str = ",".join(alleles)
    len_str = ",".join([str(length)] * len(alleles))
    for attempt in range(3):
        try:
            r = requests.post(
                "https://tools-cluster-interface.iedb.org/tools_api/mhci/",
                data={
                    "method": "netmhcpan_ba",
                    "sequence_text": seq_text,
                    "allele": allele_str,
                    "length": len_str,
                },
                timeout=60,
            )
            if r.status_code == 200 and r.text.startswith("allele\t"):
                df = pd.read_csv(io.StringIO(r.text), sep="\t")
                df["seq_id"] = seq_id
                return df
        except Exception as e:
            if attempt == 2:
                print(f"WARN MHCI {seq_id} len={length}: {e}")
        time.sleep(1.5)
    return pd.DataFrame()

def query_iedb_mhcii(seq_id, seq_text, alleles):
    allele_str = ",".join(alleles)
    for attempt in range(3):
        try:
            r = requests.post(
                "https://tools-cluster-interface.iedb.org/tools_api/mhcii/",
                data={
                    "method": "recommended",
                    "sequence_text": seq_text,
                    "allele": allele_str,
                    "length": "15",
                },
                timeout=60,
            )
            if r.status_code == 200 and r.text.startswith("allele\t"):
                df = pd.read_csv(io.StringIO(r.text), sep="\t")
                df["seq_id"] = seq_id
                return df
        except Exception as e:
            if attempt == 2:
                print(f"WARN MHCII {seq_id}: {e}")
        time.sleep(1.5)
    return pd.DataFrame()

print("\nQuerying IEDB NetMHCpan 4.1 (Class I) and MHC-II...")
mhci_jobs = []
with ThreadPoolExecutor(max_workers=6) as ex:
    for row in slps:
        for length in [9, 10]:
            mhci_jobs.append(ex.submit(query_iedb_mhci, f"{row['id']}|MUT", row["mut_slp"], HLA_I, length))
            mhci_jobs.append(ex.submit(query_iedb_mhci, f"{row['id']}|WT", row["wt_slp"], HLA_I, length))
    mhci_dfs = [f.result() for f in as_completed(mhci_jobs)]

mhci_all = pd.concat([d for d in mhci_dfs if len(d) > 0], ignore_index=True)
print(f"MHCI rows retrieved: {len(mhci_all)}, cols: {list(mhci_all.columns)}")

mhcii_jobs = []
with ThreadPoolExecutor(max_workers=6) as ex:
    for row in slps:
        mhcii_jobs.append(ex.submit(query_iedb_mhcii, f"{row['id']}|MUT", row["mut_slp"], HLA_II))
        mhcii_jobs.append(ex.submit(query_iedb_mhcii, f"{row['id']}|WT", row["wt_slp"], HLA_II))
    mhcii_dfs = [f.result() for f in as_completed(mhcii_jobs)]

mhcii_all = pd.concat([d for d in mhcii_dfs if len(d) > 0], ignore_index=True)
print(f"MHCII rows retrieved: {len(mhcii_all)}, cols: {list(mhcii_all.columns)}")

# Filter to peptides that actually SPAN the mutated residue!
slp_meta = {r["id"]: r for r in slps}
mhci_all[["target_id", "state"]] = mhci_all["seq_id"].str.split("|", expand=True)
mhci_all["mut_pos_1based_in_slp"] = mhci_all["target_id"].map(lambda x: slp_meta[x]["mut_idx_0based"] + 1)
mhci_all["spans_mut"] = (mhci_all["start"] <= mhci_all["mut_pos_1based_in_slp"]) & (mhci_all["end"] >= mhci_all["mut_pos_1based_in_slp"])
mhci_span = mhci_all[mhci_all["spans_mut"]].copy()

# Pair MUT and WT by (target_id, allele, start, end, length)
mut_i = mhci_span[mhci_span["state"] == "MUT"].rename(columns={"peptide": "mut_peptide", "ic50": "mut_ic50", "percentile_rank": "mut_rank"})
wt_i = mhci_span[mhci_span["state"] == "WT"][["target_id", "allele", "start", "end", "length", "peptide", "ic50", "percentile_rank"]].rename(
    columns={"peptide": "wt_peptide", "ic50": "wt_ic50", "percentile_rank": "wt_rank"}
)
paired_i = mut_i.merge(wt_i, on=["target_id", "allele", "start", "end", "length"], how="left")
paired_i["mut_ic50"] = pd.to_numeric(paired_i["mut_ic50"], errors="coerce")
paired_i["wt_ic50"] = pd.to_numeric(paired_i["wt_ic50"], errors="coerce")
paired_i["mut_rank"] = pd.to_numeric(paired_i["mut_rank"], errors="coerce")
paired_i["wt_rank"] = pd.to_numeric(paired_i["wt_rank"], errors="coerce")
paired_i["DAI_wt_over_mut_ic50"] = (paired_i["wt_ic50"] / paired_i["mut_ic50"]).round(2)
paired_i["mut_pos_in_epitope"] = paired_i["mut_pos_1based_in_slp"] - paired_i["start"] + 1
paired_i.to_csv(f"{OUT_DIR}/iedb_mhci_paired_predictions.csv", index=False)

# Class II pairing
mhcii_all[["target_id", "state"]] = mhcii_all["seq_id"].str.split("|", expand=True)
mhcii_all["mut_pos_1based_in_slp"] = mhcii_all["target_id"].map(lambda x: slp_meta[x]["mut_idx_0based"] + 1)
mhcii_all["spans_mut"] = (mhcii_all["start"] <= mhcii_all["mut_pos_1based_in_slp"]) & (mhcii_all["end"] >= mhcii_all["mut_pos_1based_in_slp"])
mhcii_span = mhcii_all[mhcii_all["spans_mut"]].copy()
mut_ii = mhcii_span[mhcii_span["state"] == "MUT"].rename(columns={"peptide": "mut_peptide", "rank": "mut_rank", "score": "mut_score"})
wt_ii = mhcii_span[mhcii_span["state"] == "WT"][["target_id", "allele", "start", "end", "peptide", "rank"]].rename(
    columns={"peptide": "wt_peptide", "rank": "wt_rank"}
)
paired_ii = mut_ii.merge(wt_ii, on=["target_id", "allele", "start", "end"], how="left")
paired_ii["mut_rank"] = pd.to_numeric(paired_ii["mut_rank"], errors="coerce")
paired_ii["wt_rank"] = pd.to_numeric(paired_ii["wt_rank"], errors="coerce")
paired_ii.to_csv(f"{OUT_DIR}/iedb_mhcii_paired_predictions.csv", index=False)

# Identify strong/moderate Class I binders (mut_rank <= 2.0 or mut_ic50 <= 500 nM)
binders_i = paired_i[(paired_i["mut_rank"] <= 2.0) | (paired_i["mut_ic50"] <= 500.0)].sort_values(["target_id", "mut_rank"])
print(f"\n=== STRONG/MODERATE CLASS I BINDERS (rank<=2.0 or IC50<=500nM): {len(binders_i)} pairs ===")
print(binders_i[["target_id", "allele", "length", "mut_peptide", "mut_rank", "mut_ic50", "wt_ic50", "DAI_wt_over_mut_ic50", "mut_pos_in_epitope"]].head(30).to_string(index=False))

# Per-target HLA coverage summary
cov_summary = []
for t in [r["id"] for r in slps]:
    sub1 = paired_i[paired_i["target_id"] == t]
    sub2 = paired_ii[paired_ii["target_id"] == t]
    b1 = sub1[(sub1["mut_rank"] <= 2.0) | (sub1["mut_ic50"] <= 500.0)]
    b1_strong = sub1[(sub1["mut_rank"] <= 0.5) | (sub1["mut_ic50"] <= 50.0)]
    b2 = sub2[sub2["mut_rank"] <= 10.0]
    best = sub1.sort_values("mut_rank").iloc[0] if len(sub1) else None
    cov_summary.append({
        "target_id": t,
        "hla_I_alleles_bound_of_12": b1["allele"].nunique(),
        "hla_I_strong_alleles": b1_strong["allele"].nunique(),
        "hla_II_alleles_bound_of_6": b2["allele"].nunique(),
        "best_hla_I": best["allele"] if best is not None else "",
        "best_epitope": best["mut_peptide"] if best is not None else "",
        "best_rank": best["mut_rank"] if best is not None else np.nan,
        "best_ic50_nM": round(best["mut_ic50"], 1) if best is not None else np.nan,
        "best_wt_ic50_nM": round(best["wt_ic50"], 1) if best is not None else np.nan,
        "best_DAI": best["DAI_wt_over_mut_ic50"] if best is not None else np.nan,
    })
df_hla_sum = pd.DataFrame(cov_summary)
df_hla_sum.to_csv(f"{OUT_DIR}/neosafe8_hla_coverage_summary.csv", index=False)
print("\n=== PER-TARGET HLA COVERAGE SUMMARY ===")
print(df_hla_sum.to_string(index=False))

# 3. Download Human Swiss-Prot proteome & run 0/1/2-mismatch molecular mimicry scan
prot_gz = f"{DATA_DIR}/human_swissprot.fasta.gz"
if not os.path.exists(prot_gz):
    print("\nDownloading Human Swiss-Prot reviewed proteome (~14 MB)...")
    url = "https://rest.uniprot.org/uniprotkb/stream?format=fasta&query=%28reviewed%3Atrue%29+AND+%28organism_id%3A9606%29&compressed=true"
    r = requests.get(url, timeout=120)
    r.raise_for_status()
    open(prot_gz, "wb").write(r.content)
print(f"Human Swiss-Prot size: {os.path.getsize(prot_gz)/1e6:.2f} MB")

# Parse proteome
proteins = []  # (acc, gene, seq)
with gzip.open(prot_gz, "rt", errors="replace") as f:
    acc, gene, buf = "", "", []
    for line in f:
        if line.startswith(">"):
            if acc:
                proteins.append((acc, gene, "".join(buf)))
            parts = line.split("|")
            acc = parts[1] if len(parts) > 1 else ""
            g = ""
            for tok in line.split():
                if tok.startswith("GN="):
                    g = tok[3:]
                    break
            gene = g
            buf = []
        else:
            buf.append(line.strip())
    if acc:
        proteins.append((acc, gene, "".join(buf)))
print(f"Parsed {len(proteins)} reviewed human Swiss-Prot proteins")

# Load HPA+GTEx normal tissue expression
with zipfile.ZipFile("/workspace/pdac-study/data/rna_tissue_consensus.tsv.zip") as z:
    with z.open(z.namelist()[0]) as f:
        hpa = pd.read_csv(f, sep="\t")

CNS_TISSUES = {
    "cerebral cortex", "hippocampal formation", "cerebellum", "amygdala",
    "basal ganglia", "hypothalamus", "midbrain", "pons", "medulla oblongata",
    "spinal cord", "choroid plexus", "retina", "white matter", "thalamus"
}
hpa["tissue_lc"] = hpa["Tissue"].str.lower()
cns_max = hpa[hpa["tissue_lc"].isin(CNS_TISSUES)].groupby("Gene name")["nTPM"].max().to_dict()
heart_ntpm = hpa[hpa["tissue_lc"] == "heart muscle"].groupby("Gene name")["nTPM"].max().to_dict()
panc_ntpm = hpa[hpa["tissue_lc"] == "pancreas"].groupby("Gene name")["nTPM"].max().to_dict()
overall_max = hpa.groupby("Gene name")["nTPM"].max().to_dict()

# Collect unique top mutant epitopes (rank <= 2.0 or IC50 <= 500 nM)
top_epis = binders_i[["target_id", "mut_peptide", "length", "mut_pos_in_epitope"]].drop_duplicates().to_dict("records")
print(f"Scanning {len(top_epis)} unique top mutant epitopes against {len(proteins)} human proteins (<=2 mismatches)...")

# Fast seed-based <=2 mismatch scanner: split each peptide of len L into 3 non-overlapping seeds (pigeonhole principle: <=2 mismatches => at least 1 of 3 seeds matches exactly!)
from collections import defaultdict
seed_index = defaultdict(list)  # (seed_len, seed_str) -> list of (epi_idx, seed_offset)
for idx, e in enumerate(top_epis):
    pep = e["mut_peptide"]
    L = len(pep)
    s1, s2, s3 = (0, 3), (3, 6), (6, 9)
    for st, en in [s1, s2, s3]:
        seed_index[pep[st:en]].append((idx, st))

mimicry_hits = []
for acc, gene, seq in proteins:
    n = len(seq)
    if n < 9:
        continue
    # Check 3-mer seeds
    checked = set()
    for pos in range(n - 2):
        tri = seq[pos:pos+3]
        if tri in seed_index:
            for epi_idx, off in seed_index[tri]:
                st = pos - off
                if st < 0:
                    continue
                e = top_epis[epi_idx]
                L = e["length"]
                if st + L > n:
                    continue
                key = (epi_idx, st)
                if key in checked:
                    continue
                checked.add(key)
                cand = seq[st:st+L]
                pep = e["mut_peptide"]
                mm = sum(a != b for a, b in zip(pep, cand))
                if mm <= 2:
                    # Check TCR-facing positions (1-based 4..8 -> 0-based 3..7)
                    tcr_mm = sum(pep[i] != cand[i] for i in range(3, min(8, L)))
                    mimicry_hits.append({
                        "target_id": e["target_id"],
                        "mut_peptide": pep,
                        "matched_gene": gene or acc,
                        "matched_acc": acc,
                        "matched_peptide": cand,
                        "mismatches": mm,
                        "tcr_facing_mismatches_P4_P8": tcr_mm,
                        "cns_max_nTPM": round(float(cns_max.get(gene, np.nan)), 1) if gene in cns_max else np.nan,
                        "heart_nTPM": round(float(heart_ntpm.get(gene, np.nan)), 1) if gene in heart_ntpm else np.nan,
                        "pancreas_nTPM": round(float(panc_ntpm.get(gene, np.nan)), 1) if gene in panc_ntpm else np.nan,
                    })

df_mim = pd.DataFrame(mimicry_hits).sort_values(["mismatches", "tcr_facing_mismatches_P4_P8", "cns_max_nTPM"], ascending=[True, True, False])
df_mim.to_csv(f"{OUT_DIR}/proteome_cns_mimicry_screen.csv", index=False)

# Summarize mimicry risk per target
print(f"Total <=2-mismatch proteome hits: {len(df_mim)}")
print("Exact (0-mismatch) hits:", len(df_mim[df_mim["mismatches"] == 0]))
print("1-mismatch hits:", len(df_mim[df_mim["mismatches"] == 1]))
print("2-mismatch hits:", len(df_mim[df_mim["mismatches"] == 2]))

print("\n=== TOP CNS-EXPRESSED NEAR-MATCHES (mismatches <= 1 OR TCR-facing mm == 0) ===")
risk_hits = df_mim[(df_mim["mismatches"] <= 1) | (df_mim["tcr_facing_mismatches_P4_P8"] == 0)].drop_duplicates(["target_id", "matched_gene", "mismatches"])
print(risk_hits[["target_id", "mut_peptide", "matched_gene", "matched_peptide", "mismatches", "tcr_facing_mismatches_P4_P8", "cns_max_nTPM", "heart_nTPM"]].head(25).to_string(index=False))

# 4. Query IEDB experimental database for top unique epitopes
print("\nQuerying IEDB experimental database for published human T-cell assay evidence...")
exp_rows = []
unique_peps = sorted(set(binders_i["mut_peptide"].tolist()))
def check_iedb_exp(pep):
    try:
        r = requests.get(f"https://query-api.iedb.org/epitope_search?linear_sequence=eq.{pep}&limit=5", timeout=20)
        if r.status_code == 200:
            data = r.json()
            if data:
                ids = data[0].get("iedb_assay_ids") or []
                return {"mut_peptide": pep, "in_iedb_experimental": True, "n_iedb_assays": len(ids), "structure_id": data[0].get("structure_id")}
    except Exception:
        pass
    return {"mut_peptide": pep, "in_iedb_experimental": False, "n_iedb_assays": 0, "structure_id": None}

with ThreadPoolExecutor(max_workers=6) as ex:
    exp_rows = list(ex.map(check_iedb_exp, unique_peps[:40]))

df_exp = pd.DataFrame(exp_rows).sort_values("n_iedb_assays", ascending=False)
df_exp.to_csv(f"{OUT_DIR}/iedb_experimental_evidence.csv", index=False)
print(df_exp[df_exp["in_iedb_experimental"]].head(15).to_string(index=False))
