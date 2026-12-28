#!/usr/bin/env python3
"""
Predefined Pan-Cancer Co-Mutation Survival Epistasis & Pediatric/AYA Actionable Gap Analysis.
Parallelized across CPU cores for fast, exact reproducibility.
Cohorts (public cBioPortal REST API):
  - Discovery: MSK-IMPACT 50K (msk_impact_50k_2026)
  - Independent Validation: TCGA PanCancer Atlas 2018 (32 studies)
  - Pediatric Comparison: DKFZ Pediatric Pan-Cancer (2017) & MAPPYACTS (2022)
"""
import json
import os
import re
import time
import warnings
from concurrent.futures import ProcessPoolExecutor
import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests
import statsmodels.api as sm
from lifelines import CoxPHFitter

warnings.filterwarnings("ignore")

from pathlib import Path
BASE_DIR = Path(__file__).resolve().parent.parent
DATA_DIR = str(BASE_DIR / "data")
OUT_DIR = str(BASE_DIR / "results")
os.makedirs(OUT_DIR, exist_ok=True)

DRIVER_GENES_25 = [
    "TP53", "KRAS", "PIK3CA", "APC", "PTEN",
    "ARID1A", "BRAF", "EGFR", "RB1", "CDKN2A",
    "ATM", "BRCA2", "NF1", "KMT2D", "SMAD4",
    "STK11", "KEAP1", "CTNNB1", "IDH1", "ERBB2",
    "TERT", "PBRM1", "ATRX", "FBXW7", "NRAS"
]

VALID_MUT_TYPES = {
    "Missense_Mutation", "Nonsense_Mutation", "Frame_Shift_Del", "Frame_Shift_Ins",
    "Splice_Site", "Splice_Region", "In_Frame_Del", "In_Frame_Ins",
    "Translation_Start_Site", "Nonstop_Mutation"
}

TRUNCATING_TYPES = {
    "Nonsense_Mutation", "Frame_Shift_Del", "Frame_Shift_Ins",
    "Splice_Site", "Translation_Start_Site"
}

# Globals for forked worker processes (zero-copy on Linux)
_WORK_DF = None
_WORK_STRATA = None
_WORK_INC_MET = True


def filter_functional_mutations(mut_df):
    """Keep nonsynonymous/splice mutations, plus 5'Flank promoter mutations for TERT only."""
    is_valid = mut_df["mutationType"].isin(VALID_MUT_TYPES) | (
        (mut_df["gene"] == "TERT") & (mut_df["mutationType"] == "5'Flank")
    )
    return mut_df[is_valid].copy()


def deduplicate_patients(clin_df):
    """Deterministic 1-sample-per-patient deduplication (prefer Primary, then sorted sampleId)."""
    df = clin_df.copy()
    if "SAMPLE_TYPE" in df.columns:
        df["_pri"] = (df["SAMPLE_TYPE"] == "Primary").astype(int)
    else:
        df["_pri"] = 0
    df = df.sort_values(["patientId", "_pri", "sampleId"], ascending=[True, False, True])
    df = df.drop_duplicates(subset=["patientId"], keep="first").drop(columns=["_pri"])
    return df.reset_index(drop=True)


def build_mutation_matrix(clin_df, mut_df, genes):
    sub = mut_df[mut_df["sampleId"].isin(set(clin_df["sampleId"])) & mut_df["gene"].isin(genes)]
    pairs = sub[["sampleId", "gene"]].drop_duplicates()
    mat = pd.crosstab(pairs["sampleId"], pairs["gene"]).reindex(index=clin_df["sampleId"], columns=genes, fill_value=0)
    return (mat > 0).astype(np.int8)


def fit_cox_interaction(df, gA, gB, strata_col, include_met=True):
    cols = ["os_months", "os_event", strata_col, "age_z", "male", "log1p_tmb"]
    if include_met:
        cols.append("is_met")
    sub = df[cols].copy()
    sub["A"] = df[gA].values.astype(float)
    sub["B"] = df[gB].values.astype(float)
    sub["AB"] = sub["A"] * sub["B"]

    cph = CoxPHFitter(penalizer=0.0)
    cph.fit(sub, duration_col="os_months", event_col="os_event", strata=[strata_col])

    res = {}
    for term in ["A", "B", "AB"]:
        coef = float(cph.params_[term])
        se = float(cph.standard_errors_[term])
        p = float(cph.summary.loc[term, "p"])
        res[f"beta_{term}"] = coef
        res[f"se_{term}"] = se
        res[f"hr_{term}"] = float(np.exp(coef))
        res[f"ci_lo_{term}"] = float(np.exp(coef - 1.96 * se))
        res[f"ci_hi_{term}"] = float(np.exp(coef + 1.96 * se))
        res[f"p_{term}"] = p
    return res


def _worker_pair(args):
    gA, gB, n_both, ev_both = args
    try:
        res = fit_cox_interaction(_WORK_DF, gA, gB, _WORK_STRATA, include_met=_WORK_INC_MET)
        res.update({
            "geneA": gA, "geneB": gB,
            "n_A": int(_WORK_DF[gA].sum()),
            "n_B": int(_WORK_DF[gB].sum()),
            "n_both": n_both,
            "events_both": ev_both,
        })
        return res
    except Exception as e:
        return {"geneA": gA, "geneB": gB, "error": str(e)}


def run_parallel_scan(df, pairs, strata_col, include_met=True, n_workers=8):
    global _WORK_DF, _WORK_STRATA, _WORK_INC_MET
    _WORK_DF = df
    _WORK_STRATA = strata_col
    _WORK_INC_MET = include_met
    with ProcessPoolExecutor(max_workers=n_workers) as ex:
        results = list(ex.map(_worker_pair, pairs))
    ok = [r for r in results if "error" not in r]
    errs = [r for r in results if "error" in r]
    if errs:
        print(f"  WARN {len(errs)} pairs failed: {errs[:3]}", flush=True)
    out = pd.DataFrame(ok)
    out["fdr_AB"] = multipletests(out["p_AB"], method="fdr_bh")[1]
    return out.sort_values("p_AB").reset_index(drop=True)


def dersimonian_laird(betas, ses):
    betas = np.asarray(betas, dtype=float)
    vars_ = np.asarray(ses, dtype=float) ** 2
    w = 1.0 / vars_
    mu_fe = np.sum(w * betas) / np.sum(w)
    Q = np.sum(w * (betas - mu_fe) ** 2)
    k = len(betas)
    df = max(k - 1, 1)
    C = np.sum(w) - np.sum(w ** 2) / np.sum(w)
    tau2 = max(0.0, (Q - df) / C) if k > 1 and C > 0 else 0.0
    w_re = 1.0 / (vars_ + tau2)
    mu_re = np.sum(w_re * betas) / np.sum(w_re)
    se_re = np.sqrt(1.0 / np.sum(w_re))
    z = mu_re / se_re
    p_re = float(2.0 * (1.0 - stats.norm.cdf(abs(z))))
    i2 = max(0.0, (Q - df) / Q * 100.0) if k > 1 and Q > 0 else 0.0
    return {
        "k": k,
        "beta_re": float(mu_re),
        "se_re": float(se_re),
        "hr_re": float(np.exp(mu_re)),
        "ci_lo_re": float(np.exp(mu_re - 1.96 * se_re)),
        "ci_hi_re": float(np.exp(mu_re + 1.96 * se_re)),
        "p_re": p_re,
        "I2": float(i2),
    }


def is_actionable_mutation(row):
    g = row["gene"]
    pc = str(row["proteinChange"] or "").strip()
    mt = str(row["mutationType"] or "").strip()

    if g == "BRAF" and re.match(r"^V600[EKDR]", pc):
        return "BRAF V600"
    if g == "KRAS" and pc == "G12C":
        return "KRAS G12C"
    if g == "EGFR":
        if pc in {"L858R", "T790M", "L861Q", "S768I"} or re.match(r"^G719[ACDS]", pc):
            return "EGFR canonical"
        if mt == "In_Frame_Del" and re.search(r"74[5-9]|75[0-3]", pc):
            return "EGFR exon19del"
    if g == "IDH1" and re.match(r"^R132[HCGSL]", pc):
        return "IDH1 R132"
    if g == "IDH2" and re.match(r"^(R140Q|R172[KMGWS])", pc):
        return "IDH2 R140/R172"
    if g == "PIK3CA" and pc in {"H1047R", "H1047L", "E545K", "E545A", "E545G", "E542K", "N345K", "C420R", "Q546K", "Q546R"}:
        return "PIK3CA hotspot"
    if g == "ERBB2" and (pc in {"S310F", "S310Y", "L755S", "V777L", "R678Q", "D769H", "D769Y", "V842I"} or "772" in pc or "774" in pc or "775" in pc):
        return "ERBB2 activating"
    if g in {"BRCA1", "BRCA2"} and mt in TRUNCATING_TYPES:
        return f"{g} truncating"
    if g == "FGFR3" and pc in {"S249C", "R248C", "Y373C", "G370C"}:
        return "FGFR3 activating"
    if g == "KIT" and (re.search(r"^(W557|K558|V559|V560|L576|D816|K642|V654|T670)", pc) or (mt in {"In_Frame_Del", "In_Frame_Ins"} and re.search(r"55[0-9]|56[0-9]|57[0-9]|50[0-9]", pc))):
        return "KIT activating"
    if g == "MET" and mt in {"Splice_Site", "Splice_Region"} and re.search(r"1010|1009|963|964|D1010|X1010", pc):
        return "MET ex14 splice"
    if g == "RET" and re.match(r"^(M918T|C634|V804)", pc):
        return "RET activating"
    return None


def wilson_ci(k, n, z=1.96):
    if n == 0:
        return 0.0, 0.0, 0.0
    p = k / n
    denom = 1 + z**2 / n
    center = (p + z**2 / (2 * n)) / denom
    half = z * np.sqrt((p * (1 - p) + z**2 / (4 * n)) / n) / denom
    return p, max(0.0, center - half), min(1.0, center + half)


def main():
    t0 = time.time()
    msk_clin_raw = pd.read_parquet(f"{DATA_DIR}/msk50k_clinical.parquet")
    msk_mut_raw = filter_functional_mutations(pd.read_parquet(f"{DATA_DIR}/msk50k_mutations.parquet"))
    tcga_clin_raw = pd.read_parquet(f"{DATA_DIR}/tcga_clinical.parquet")
    tcga_mut_raw = filter_functional_mutations(pd.read_parquet(f"{DATA_DIR}/tcga_mutations.parquet"))
    dkfz_clin_raw = pd.read_parquet(f"{DATA_DIR}/ped_dkfz_clinical.parquet")
    dkfz_mut_raw = filter_functional_mutations(pd.read_parquet(f"{DATA_DIR}/ped_dkfz_mutations.parquet"))
    map_clin_raw = pd.read_parquet(f"{DATA_DIR}/ped_mappyacts_clinical.parquet")
    map_mut_raw = filter_functional_mutations(pd.read_parquet(f"{DATA_DIR}/ped_mappyacts_mutations.parquet"))

    msk = deduplicate_patients(msk_clin_raw)
    tcga = deduplicate_patients(tcga_clin_raw)
    dkfz = deduplicate_patients(dkfz_clin_raw)
    mappy = deduplicate_patients(map_clin_raw)

    # Prepare MSK survival cohort
    msk["os_months"] = pd.to_numeric(msk["OS_MONTHS"], errors="coerce")
    msk["os_event"] = msk["OS_STATUS"].map({"0:LIVING": 0, "1:DECEASED": 1})
    msk["age"] = pd.to_numeric(msk["AGE_AT_DX"], errors="coerce")
    msk["tmb"] = pd.to_numeric(msk["TMB_SCORE"], errors="coerce")
    msk.loc[msk["tmb"] < 0, "tmb"] = np.nan
    msk["male"] = msk["SEX"].map({"Male": 1.0, "Female": 0.0})
    msk["is_met"] = (msk["SAMPLE_TYPE"] == "Metastasis").astype(float)

    msk_surv = msk.dropna(subset=["os_months", "os_event", "age", "male", "tmb", "CANCER_TYPE"]).copy()
    msk_surv = msk_surv[msk_surv["os_months"] > 0].reset_index(drop=True)
    msk_surv["age_z"] = (msk_surv["age"] - msk_surv["age"].mean()) / msk_surv["age"].std()
    msk_surv["log1p_tmb"] = np.log1p(msk_surv["tmb"])

    # Prepare TCGA survival cohort
    tcga["os_months"] = pd.to_numeric(tcga["OS_MONTHS"], errors="coerce")
    tcga["os_event"] = tcga["OS_STATUS"].map({"0:LIVING": 0, "1:DECEASED": 1})
    tcga["age"] = pd.to_numeric(tcga["AGE"], errors="coerce")
    tcga["tmb"] = pd.to_numeric(tcga["TMB_NONSYNONYMOUS"], errors="coerce")
    tcga["male"] = tcga["SEX"].map({"Male": 1.0, "Female": 0.0})

    tcga_surv = tcga.dropna(subset=["os_months", "os_event", "age", "male", "tmb", "CANCER_TYPE_ACRONYM"]).copy()
    tcga_surv = tcga_surv[tcga_surv["os_months"] > 0].reset_index(drop=True)
    tcga_surv["age_z"] = (tcga_surv["age"] - tcga_surv["age"].mean()) / tcga_surv["age"].std()
    tcga_surv["log1p_tmb"] = np.log1p(tcga_surv["tmb"])

    print(f"=== SURVIVAL COHORTS ===", flush=True)
    print(f"MSK-50K Discovery: n={len(msk_surv):,} patients, deaths={int(msk_surv['os_event'].sum()):,}, cancer_types={msk_surv['CANCER_TYPE'].nunique()}", flush=True)
    print(f"TCGA Validation:   n={len(tcga_surv):,} patients, deaths={int(tcga_surv['os_event'].sum()):,}, cancer_types={tcga_surv['CANCER_TYPE_ACRONYM'].nunique()}", flush=True)

    msk_mat = build_mutation_matrix(msk_surv, msk_mut_raw, DRIVER_GENES_25)
    tcga_mat = build_mutation_matrix(tcga_surv, tcga_mut_raw, DRIVER_GENES_25)
    msk_surv = pd.concat([msk_surv, msk_mat.reset_index(drop=True)], axis=1)
    tcga_surv = pd.concat([tcga_surv, tcga_mat.reset_index(drop=True)], axis=1)

    # =========================================================
    # PART 1A: FULL-COHORT DISCOVERY SCAN (ALL TMB)
    # =========================================================
    pairs_all = []
    for i in range(len(DRIVER_GENES_25)):
        for j in range(i + 1, len(DRIVER_GENES_25)):
            gA, gB = DRIVER_GENES_25[i], DRIVER_GENES_25[j]
            both = (msk_surv[gA] == 1) & (msk_surv[gB] == 1)
            n_both = int(both.sum())
            ev_both = int(msk_surv.loc[both, "os_event"].sum())
            if n_both >= 50 and ev_both >= 20:
                pairs_all.append((gA, gB, n_both, ev_both))

    print(f"\n[Part 1A] Scanning {len(pairs_all)} eligible pairs in MSK-50K (all TMB) across 8 cores...", flush=True)
    t1 = time.time()
    disc_df = run_parallel_scan(msk_surv, pairs_all, "CANCER_TYPE", include_met=True, n_workers=8)
    disc_df.to_csv(f"{OUT_DIR}/part1_discovery_all_pairs.csv", index=False)
    sig_df = disc_df[disc_df["fdr_AB"] < 0.05].copy()
    print(f"  Done in {time.time()-t1:.1f}s -> {len(sig_df)} pairs at FDR < 0.05", flush=True)

    # =========================================================
    # PART 1B: NON-HYPERMUTATED SCAN (TMB < 10 mut/Mb)
    # =========================================================
    msk_low_tmb = msk_surv[msk_surv["tmb"] < 10.0].reset_index(drop=True)
    tcga_low_tmb = tcga_surv[tcga_surv["tmb"] < 10.0].reset_index(drop=True)
    pairs_low = []
    for i in range(len(DRIVER_GENES_25)):
        for j in range(i + 1, len(DRIVER_GENES_25)):
            gA, gB = DRIVER_GENES_25[i], DRIVER_GENES_25[j]
            both = (msk_low_tmb[gA] == 1) & (msk_low_tmb[gB] == 1)
            n_both = int(both.sum())
            ev_both = int(msk_low_tmb.loc[both, "os_event"].sum())
            if n_both >= 50 and ev_both >= 20:
                pairs_low.append((gA, gB, n_both, ev_both))

    print(f"\n[Part 1B] Scanning {len(pairs_low)} eligible pairs in MSK-50K (TMB < 10, n={len(msk_low_tmb):,})...", flush=True)
    t1 = time.time()
    low_df = run_parallel_scan(msk_low_tmb, pairs_low, "CANCER_TYPE", include_met=True, n_workers=8)
    low_df.to_csv(f"{OUT_DIR}/part1_discovery_lowtmb_all_pairs.csv", index=False)
    sig_low = low_df[low_df["fdr_AB"] < 0.05].copy()
    print(f"  Done in {time.time()-t1:.1f}s -> {len(sig_low)} pairs at FDR < 0.05", flush=True)

    # =========================================================
    # VALIDATE UNION OF FDR < 0.05 HITS (ALL-TMB OR LOW-TMB)
    # =========================================================
    hit_pairs = list(dict.fromkeys(
        list(zip(sig_df["geneA"], sig_df["geneB"])) +
        list(zip(sig_low["geneA"], sig_low["geneB"]))
    ))
    print(f"\n[Part 1C] Running within-cancer-type meta-analysis & TCGA validation on {len(hit_pairs)} discovery hits...", flush=True)

    disc_idx = disc_df.set_index(["geneA", "geneB"])
    low_idx = low_df.set_index(["geneA", "geneB"])

    val_rows = []
    for gA, gB in hit_pairs:
        r_all = disc_idx.loc[(gA, gB)] if (gA, gB) in disc_idx.index else None
        r_low = low_idx.loc[(gA, gB)] if (gA, gB) in low_idx.index else None
        rec = {
            "geneA": gA, "geneB": gB,
            "n_both_msk": int(r_all["n_both"]) if r_all is not None else np.nan,
            "hr_A_msk": float(r_all["hr_A"]) if r_all is not None else np.nan,
            "hr_B_msk": float(r_all["hr_B"]) if r_all is not None else np.nan,
            "hr_int_msk": float(r_all["hr_AB"]) if r_all is not None else np.nan,
            "ci_lo_msk": float(r_all["ci_lo_AB"]) if r_all is not None else np.nan,
            "ci_hi_msk": float(r_all["ci_hi_AB"]) if r_all is not None else np.nan,
            "p_int_msk": float(r_all["p_AB"]) if r_all is not None else np.nan,
            "fdr_msk": float(r_all["fdr_AB"]) if r_all is not None else np.nan,
            "n_both_lowtmb": int(r_low["n_both"]) if r_low is not None else 0,
            "hr_int_lowtmb": float(r_low["hr_AB"]) if r_low is not None else np.nan,
            "p_int_lowtmb": float(r_low["p_AB"]) if r_low is not None else np.nan,
            "fdr_lowtmb": float(r_low["fdr_AB"]) if r_low is not None else np.nan,
        }

        # Within-cancer-type meta-analysis in MSK-50K (TMB < 10 for clean non-hypermutator check, and all TMB)
        for tag, use_df in [("all", msk_surv), ("lowtmb", msk_low_tmb)]:
            betas_ct, ses_ct, ct_names = [], [], []
            for ct, grp in use_df.groupby("CANCER_TYPE"):
                b = (grp[gA] == 1) & (grp[gB] == 1)
                a_only = (grp[gA] == 1) & (grp[gB] == 0)
                b_only = (grp[gA] == 0) & (grp[gB] == 1)
                wt = (grp[gA] == 0) & (grp[gB] == 0)
                if b.sum() >= 20 and grp.loc[b, "os_event"].sum() >= 10 and a_only.sum() >= 10 and b_only.sum() >= 10 and wt.sum() >= 10:
                    try:
                        sub = grp[["os_months", "os_event", "age_z", "male", "is_met", "log1p_tmb"]].copy()
                        sub["A"] = grp[gA].values.astype(float)
                        sub["B"] = grp[gB].values.astype(float)
                        sub["AB"] = sub["A"] * sub["B"]
                        drop_c = [c for c in ["male", "is_met"] if sub[c].nunique() < 2]
                        if drop_c:
                            sub = sub.drop(columns=drop_c)
                        cph = CoxPHFitter(penalizer=0.01)
                        cph.fit(sub, duration_col="os_months", event_col="os_event")
                        betas_ct.append(float(cph.params_["AB"]))
                        ses_ct.append(float(cph.standard_errors_["AB"]))
                        ct_names.append(ct)
                    except Exception:
                        pass
            if betas_ct:
                meta = dersimonian_laird(betas_ct, ses_ct)
                rec[f"k_ct_{tag}"] = meta["k"]
                rec[f"hr_meta_ct_{tag}"] = meta["hr_re"]
                rec[f"p_meta_ct_{tag}"] = meta["p_re"]
                rec[f"I2_ct_{tag}"] = meta["I2"]
                if tag == "lowtmb":
                    rec["cancer_types_lowtmb"] = "; ".join(ct_names)
            else:
                rec[f"k_ct_{tag}"] = 0
                rec[f"hr_meta_ct_{tag}"] = np.nan
                rec[f"p_meta_ct_{tag}"] = np.nan
                rec[f"I2_ct_{tag}"] = np.nan

        # TCGA validation (all TMB & TMB < 10)
        for tag, tdf in [("tcga", tcga_surv), ("tcga_lowtmb", tcga_low_tmb)]:
            bt = (tdf[gA] == 1) & (tdf[gB] == 1)
            rec[f"n_both_{tag}"] = int(bt.sum())
            rec[f"ev_both_{tag}"] = int(tdf.loc[bt, "os_event"].sum())
            if bt.sum() >= 20 and tdf.loc[bt, "os_event"].sum() >= 10:
                try:
                    rt = fit_cox_interaction(tdf, gA, gB, "CANCER_TYPE_ACRONYM", include_met=False)
                    rec[f"hr_int_{tag}"] = rt["hr_AB"]
                    rec[f"ci_lo_{tag}"] = rt["ci_lo_AB"]
                    rec[f"ci_hi_{tag}"] = rt["ci_hi_AB"]
                    rec[f"p_int_{tag}"] = rt["p_AB"]
                except Exception:
                    rec[f"hr_int_{tag}"] = np.nan
                    rec[f"p_int_{tag}"] = np.nan
            else:
                rec[f"hr_int_{tag}"] = np.nan
                rec[f"p_int_{tag}"] = np.nan

        ref_hr = rec["hr_int_lowtmb"] if pd.notna(rec["hr_int_lowtmb"]) else rec["hr_int_msk"]
        rec["same_dir_tcga"] = bool(pd.notna(rec["hr_int_tcga"]) and (np.log(ref_hr) * np.log(rec["hr_int_tcga"]) > 0))
        rec["replicated_tcga_p05"] = bool(rec["same_dir_tcga"] and pd.notna(rec["p_int_tcga"]) and rec["p_int_tcga"] < 0.05)
        rec["same_dir_tcga_lowtmb"] = bool(pd.notna(rec["hr_int_tcga_lowtmb"]) and (np.log(ref_hr) * np.log(rec["hr_int_tcga_lowtmb"]) > 0))
        rec["replicated_tcga_lowtmb_p05"] = bool(rec["same_dir_tcga_lowtmb"] and pd.notna(rec["p_int_tcga_lowtmb"]) and rec["p_int_tcga_lowtmb"] < 0.05)
        val_rows.append(rec)

    val_df = pd.DataFrame(val_rows)
    val_df.to_csv(f"{OUT_DIR}/part1_validation_summary.csv", index=False)

    pd.set_option("display.max_columns", 30)
    pd.set_option("display.width", 220)
    print("\n=== PART 1 DISCOVERY & VALIDATION SUMMARY ===", flush=True)
    cols_show = [
        "geneA", "geneB", "n_both_msk", "hr_int_msk", "fdr_msk",
        "n_both_lowtmb", "hr_int_lowtmb", "fdr_lowtmb",
        "hr_meta_ct_lowtmb", "p_meta_ct_lowtmb",
        "n_both_tcga", "hr_int_tcga", "p_int_tcga", "replicated_tcga_p05",
        "hr_int_tcga_lowtmb", "p_int_tcga_lowtmb"
    ]
    if len(val_df) > 0:
        print(val_df[cols_show].to_string(index=False), flush=True)

    # =========================================================
    # PART 2: PEDIATRIC, AYA & ADULT ACTIONABLE ALTERATION GAP
    # =========================================================
    print("\n=== PART 2: PEDIATRIC, AYA & ADULT ACTIONABLE POINT/INDEL GAP ===", flush=True)

    def summarize_actionable(clin_df, mut_df, label, age_col=None):
        s_ids = set(clin_df["sampleId"])
        m = mut_df[mut_df["sampleId"].isin(s_ids)].copy()
        m["act_class"] = m.apply(is_actionable_mutation, axis=1)
        act_m = m[m["act_class"].notna()]
        act_samples = set(act_m["sampleId"])
        drv25_samples = set(m[m["gene"].isin(DRIVER_GENES_25)]["sampleId"])

        n = len(clin_df)
        k_act = sum(sid in act_samples for sid in clin_df["sampleId"])
        k_drv = sum(sid in drv25_samples for sid in clin_df["sampleId"])
        p_act, lo_act, hi_act = wilson_ci(k_act, n)
        p_drv, lo_drv, hi_drv = wilson_ci(k_drv, n)

        drv_counts = m[m["gene"].isin(DRIVER_GENES_25)].groupby("sampleId")["gene"].nunique()
        k_comut = int((drv_counts >= 2).sum())
        p_cm, lo_cm, hi_cm = wilson_ci(k_comut, n)

        top_act = act_m.groupby("act_class")["sampleId"].nunique().sort_values(ascending=False).head(5).to_dict()
        med_age = pd.to_numeric(clin_df[age_col], errors="coerce").median() if age_col and age_col in clin_df.columns else np.nan
        tmb_col = "TMB_SCORE" if "TMB_SCORE" in clin_df.columns else "TMB_NONSYNONYMOUS"
        tmb_vals = pd.to_numeric(clin_df[tmb_col], errors="coerce")
        tmb_vals = tmb_vals[tmb_vals >= 0]

        return {
            "cohort_stratum": label,
            "n_patients": n,
            "median_age": round(float(med_age), 1) if pd.notna(med_age) else np.nan,
            "median_tmb": round(float(tmb_vals.median()), 2) if len(tmb_vals) else np.nan,
            "any_driver25_n": k_drv,
            "any_driver25_pct": round(100 * p_drv, 1),
            "comut_2plus_n": k_comut,
            "comut_2plus_pct": round(100 * p_cm, 1),
            "actionable_n": k_act,
            "actionable_pct": round(100 * p_act, 1),
            "actionable_ci_lo": round(100 * lo_act, 1),
            "actionable_ci_hi": round(100 * hi_act, 1),
            "top_actionable": json.dumps(top_act),
        }

    msk_ped = msk[msk["age"] < 18]
    msk_aya = msk[(msk["age"] >= 18) & (msk["age"] < 40)]
    msk_adult = msk[msk["age"] >= 40]
    tcga_aya = tcga[tcga["age"] < 40]
    tcga_adult = tcga[tcga["age"] >= 40]

    part2_rows = [
        summarize_actionable(dkfz, dkfz_mut_raw, "Pediatric Primary/Mixed (DKFZ 2017)", "AGE"),
        summarize_actionable(mappy, map_mut_raw, "Pediatric Relapsed/Refractory (MAPPYACTS 2022)", "AGE"),
        summarize_actionable(msk_ped, msk_mut_raw, "Pediatric <18 (MSK-50K)", "AGE_AT_DX"),
        summarize_actionable(msk_aya, msk_mut_raw, "AYA 18-39 (MSK-50K)", "AGE_AT_DX"),
        summarize_actionable(msk_adult, msk_mut_raw, "Older Adult >=40 (MSK-50K)", "AGE_AT_DX"),
        summarize_actionable(tcga_aya, tcga_mut_raw, "AYA <40 (TCGA PanCancer)", "AGE"),
        summarize_actionable(tcga_adult, tcga_mut_raw, "Older Adult >=40 (TCGA PanCancer)", "AGE"),
    ]
    part2_df = pd.DataFrame(part2_rows)
    part2_df.to_csv(f"{OUT_DIR}/part2_pediatric_aya_actionable_gap.csv", index=False)
    print(part2_df[["cohort_stratum", "n_patients", "median_age", "median_tmb", "any_driver25_pct", "comut_2plus_pct", "actionable_pct", "actionable_ci_lo", "actionable_ci_hi"]].to_string(index=False), flush=True)

    ped_k = part2_rows[0]["actionable_n"] + part2_rows[1]["actionable_n"]
    ped_n = part2_rows[0]["n_patients"] + part2_rows[1]["n_patients"]
    ad_k = part2_rows[4]["actionable_n"]
    ad_n = part2_rows[4]["n_patients"]
    or_ped, p_ped = stats.fisher_exact([[ped_k, ped_n - ped_k], [ad_k, ad_n - ad_k]])

    aya_k, aya_n = part2_rows[3]["actionable_n"], part2_rows[3]["n_patients"]
    or_aya, p_aya = stats.fisher_exact([[aya_k, aya_n - aya_k], [ad_k, ad_n - ad_k]])

    # TMB-adjusted logistic regression in MSK-50K
    msk_m_act = msk_mut_raw.copy()
    msk_m_act["act_class"] = msk_m_act.apply(is_actionable_mutation, axis=1)
    act_sids = set(msk_m_act[msk_m_act["act_class"].notna()]["sampleId"])
    reg_df = msk.dropna(subset=["age", "tmb"]).copy()
    reg_df["has_act"] = reg_df["sampleId"].isin(act_sids).astype(int)
    reg_df["is_ped"] = (reg_df["age"] < 18).astype(float)
    reg_df["is_aya"] = ((reg_df["age"] >= 18) & (reg_df["age"] < 40)).astype(float)
    reg_df["log1p_tmb"] = np.log1p(reg_df["tmb"])
    X = sm.add_constant(reg_df[["is_ped", "is_aya", "log1p_tmb"]])
    logit = sm.Logit(reg_df["has_act"], X).fit(disp=False)

    print(f"\nFisher Pediatric (DKFZ+MAPPYACTS, {ped_k}/{ped_n}={100*ped_k/ped_n:.1f}%) vs MSK Adult >=40 ({ad_k}/{ad_n}={100*ad_k/ad_n:.1f}%): OR={or_ped:.3f}, p={p_ped:.2e}", flush=True)
    print(f"Fisher MSK AYA 18-39 ({aya_k}/{aya_n}={100*aya_k/aya_n:.1f}%) vs MSK Adult >=40: OR={or_aya:.3f}, p={p_aya:.2e}", flush=True)
    print("TMB-adjusted Logistic Regression in MSK-50K (outcome: actionable point/indel mutation):", flush=True)
    for term in ["is_ped", "is_aya", "log1p_tmb"]:
        print(f"  {term}: OR={np.exp(logit.params[term]):.3f}, p={logit.pvalues[term]:.2e}", flush=True)
    print(f"\nTOTAL ELAPSED: {time.time()-t0:.1f}s", flush=True)


if __name__ == "__main__":
    main()
