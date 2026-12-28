# 1. A Cancer Vaccine and Gene-Editing Proposal for Pancreatic Cancer

*By Sasha Toth. Computational research, not tested in the lab or in patients.*

> **Research only, not medical advice.** This is an untested proposal based on public data. The author claims no medical credentials and gives no medication doses. It is not a substitute for care from a qualified doctor or oncologist.

The goal is a cure: remove every cancer cell and stop the cancer from coming back. Pancreatic ductal adenocarcinoma (PDAC) is the focus, because it often returns after treatment.

Labels used below: **Data** means a result calculated from public datasets. **Proposal** means an original idea that still needs lab and clinical testing.

## 1. A possible safety problem with KRAS G12R (Data)

A vaccine works by showing the immune system short protein fragments from the cancer. If one of those fragments is also found in a normal protein, immune cells could attack healthy tissue.

I compared the 30 best-binding predicted fragments from eight common KRAS and TP53 mutations with all 20,429 reviewed human proteins in UniProt Swiss-Prot. Then I checked where any matching normal proteins are active, using Human Protein Atlas and GTEx tissue data.

- KRAS G12D, G12V, Q61H and TP53 R175H, R248W, R248Q, R273H: **no exact matches** in any reviewed human protein.
- KRAS G12R (15.0% of 2,315 MSK-IMPACT PDAC patients): **three exact matches**.
  - `VVGARGVGK` is identical to a fragment of **RHOT2** (also called MIRO2), a protein that helps move mitochondria inside nerve cells. RHOT2 is active in the brain (up to 67.1 nTPM) and heart (53.7 nTPM).
  - `GARGVGKSA` is identical to fragments of **RHOT2** and **RASL10B**. RASL10B is also active in the brain (up to 33.3 nTPM).
  - The two longer fragments `VVVGARGVGK` and `GARGVGKSAL` are not exact copies, but they match RHOT2 and RASL10B at every position that the immune cell's receptor reads most closely.

I checked these exact matches directly against the downloaded protein sequences.

**What this does and does not show.** An exact sequence match is a warning sign, not proof that a vaccine would harm nerves or the heart. Whether it matters depends on whether those normal fragments are actually displayed on the surface of healthy cells and whether immune cells respond to them. Only lab tests can answer that.

**Why it matters now.** ELI-002 7P, an experimental vaccine in clinical trials, is described by its trial listing as targeting KRAS G12D, G12R, G12V, G12C, G12A, G12S and G13D. So G12R is one of its targets. I have not done a full literature search, so I do not claim this match is a new finding.

**Near matches also deserve a check.** Several included KRAS targets have fragments that differ by only one letter from HRAS, and some from RRAD. Both are normal proteins active in the brain or heart. These are not exact matches, but they are a reason to include HRAS and RRAD in the same safety tests.

![Self-match screen](figures/fig3_self_match_screen.png)

## 2. The seven-target vaccine proposal (Proposal)

The proposed vaccine, called **PDAC-NeoSafe-7**, uses seven mutations and leaves KRAS G12R out until lab tests clear it. Patients whose tumors carry only G12R would be steered toward gene editing or RNA silencing instead (section 3).

| Target | % of MSK PDAC patients | Best-binding fragment (HLA type) | Predicted binding, mutant / normal (nM) | Selectivity of best binder | Best selectivity on any binder | Published immune-assay records | Assessment |
|---|---:|---|---|---:|---:|---:|---|
| KRAS G12D | 38.5% | GADGVGKSAL (C*08:02) | 474 / 25,575 | 54x | 54x | 257 | Strong candidate |
| KRAS G12V | 28.9% | VVGAVGVGK (A*11:01) | 39 / 83 | 2.2x | 9.4x (B*07:02) | 484 | Reasonable; best binder is only modestly selective |
| TP53 R248W | 2.2% | WRPILTIITL (C*07:02) | 1,166 / 1,151 | 1.0x | 30x (A*24:02) | 17 | Good on some HLA types only |
| KRAS Q61H | 4.5% | ILDTAGHEEY (A*01:01) | 78 / 85 | 1.1x | 1.8x | 20 | Weak: normal fragment binds about as well |
| TP53 R175H | 5.3% | MTEVVRHCPH (A*01:01) | 5,524 / 10,116 | 1.8x | 1.8x | 0 | Weak: binds poorly, one HLA type, no assay records |
| TP53 R248Q | 2.4% | QRPILTIITL (B*07:02) | 419 / 96 | 0.23x | 1.35x | 2 | Weak: normal fragment binds better |
| TP53 R273H | 2.8% | FEVHVCACP (B*40:01) | 4,180 / 4,040 | 1.0x | 1.3x | 0 | Weak: binds poorly, normal fragment binds as well |
| *KRAS G12R* | *15.0%* | *GARGVGKSAL (B*07:02)* | *166 / 8,946* | *54x* | *54x* | *47* | *Held back: exact self-matches* |

How to read this table:
- **Selectivity** compares how strongly the normal version of the fragment is predicted to bind, against the mutant version. Above 1 means the mutant binds better. At or below 1 means the normal fragment binds as well or better, which raises the chance of hitting healthy cells.
- Binding predictions come from IEDB NetMHCpan 4.1 across 12 HLA types. They predict binding, not whether immune cells actually respond.
- "Published immune-assay records" counts records in the IEDB experimental database for the target's predicted fragments. It does not say whether the results were positive.

**Consistency note.** An earlier draft of this table listed the most favorable fragment for some targets. For example, it showed TP53 R248Q with 1.35x selectivity, but that is not its best-binding fragment; the best-binding one scores 0.23x. This table shows both numbers. The honest reading is that **KRAS G12D, KRAS G12V and TP53 R248W are the stronger targets**. The other four add some patient coverage but are weak on binding or selectivity, and could be dropped if safety tests are unfavorable.

![Selectivity](figures/fig2_mutant_vs_normal_selectivity.png)

### How many patients the seven targets cover (Data)

| Group | Patients with at least one of the seven targets | Patients who also have a mutation base editing could revert |
|---|---:|---:|
| MSK-IMPACT PDAC (n = 2,315) | 1,730 (74.7%) | 1,118 (48.3%) |
| TCGA-PAAD (n = 179) | 93 (52.0%) | 65 (36.3%) |

For comparison, adding G12R raises MSK coverage to 87.8%. About 13% of MSK patients have G12R and none of the seven targets.

The TCGA figure is lower, partly because TCGA-PAAD is known to include some low-purity or non-PDAC samples. So 74.7% should not be treated as a fixed number for all patients.

An earlier summary gave 87.8% coverage and 49.6% overlap with base editing. Those figures were for the eight-target panel that still included G12R. The numbers above are for the seven-target panel.

### Design choices (Proposal)

- **Format:** long synthetic peptides (25 amino acids), each carrying one mutation.
- **Delivery:** an amphiphile tail that carries the peptides to lymph nodes, the approach used by ELI-002. This part is existing technology, not new.
- **No aluminum adjuvant.** This avoids a long-lasting aluminum deposit. It is a precaution, not a claim that aluminum adjuvants cause disease.
- **Safety tests before any human use:** expose vaccine-trained human immune cells to lab-grown human nerve cells and heart cells that carry RHOT2, RASL10B, HRAS and RRAD, and check for attack.

## 3. Pairing the vaccine with gene editing (Data plus Proposal)

Vaccines train immune cells to find cancer cells. Gene editing tries to fix or switch off the mutation that drives the cancer. Used together, editing would attack the bulk of the tumor, and the vaccine would help catch cells left behind.

Which mutations editing could reverse depends on the DNA change:

- **Base editing** can swap one DNA letter for another without cutting both strands. It can reverse "transition" mutations. In PDAC, KRAS G12D (38.5%) is a transition, and so are the eight main TP53 missense hotspots. Together, **52.1% of MSK PDAC patients (1,205 of 2,315)** carry at least one mutation that base editing could, in theory, revert.
- **Prime editing** can make other changes, including "transversions". KRAS G12V (28.9%), G12R (15.0%), Q61H (4.5%) and G12C (1.2%) are transversions, so they would need prime editing, or silencing of the mutant RNA (for example with Cas13).

![Hotspots and editability](figures/fig1_hotspots_and_editability.png)

**Split-route proposal.** Give the seven-target vaccine to patients whose tumors carry one of the seven mutations. Use base editing for G12D and TP53 transitions, and prime editing or RNA silencing for G12V and G12R. This keeps G12R away from the vaccine.

Limits:
- Reversing a mutation in theory is not the same as doing it in a patient. Base editors can also change nearby letters, and editing tools can act in the wrong place.
- **Delivery is the biggest obstacle.** No method yet reliably gets gene editing into most cells of a dense pancreatic tumor. Editing only some cells would leave others to grow back.
- Fixing one mutation does not fix the others a tumor carries.
- ClinicalTrials.gov lists pancreatic cancer CRISPR trials, but these edit immune cells outside the body. I found no registered trial of gene editing delivered directly into pancreatic tumors.

## 4. Clearing cells left behind before vaccination (Proposal)

Chemotherapy and radiation can leave behind senescent cells. These cells stop dividing but stay alive and release signals that suppress the immune system and support regrowth.

The proposal: after standard treatment, and before the vaccine, add a short course of a treatment that removes senescent cells, so the vaccine meets less immune suppression. This is untested.

On trials: a ClinicalTrials.gov search on December 27, 2026, for pancreatic cancer plus vaccine plus CRISPR, senolytic or base editing returned no records. That search is narrow. Trials registered under different wording would be missed, so this does not show that no such study exists anywhere.

Treatments that remove senescent cells can also harm healthy cells, for example by lowering blood platelets, so timing and safety would need testing first.

## 5. What would need to happen next

1. Lab test: do immune cells trained on G12R fragments attack human nerve or heart cells carrying RHOT2 or RASL10B?
2. Lab test: which of the seven targets produce real immune responses that spare the normal protein? Drop weak targets if they fail.
3. Organoid test: how much of KRAS G12D and TP53 can base editing correct, and how often does it change nearby letters?
4. Animal test: does removing senescent cells before vaccination reduce relapse?

## Limitations

- All results are computational. Nothing has been tested in cells, animals or people.
- Binding predictions do not show that a fragment is cut out of the protein, displayed, or recognized by immune cells.
- Patient percentages come from sequenced tumors and depend on the cohort.
- The self-match screen compares sequences only. It does not measure what healthy cells display.
- Trial searches depend on wording and on what is registered.
- All tools and data used were free. Lab testing would need outside funding.

## Files

- `results/`: hotspot frequencies and editability, panel coverage, recomputed seven-target coverage, the panel table above, IEDB predictions, the self-match screen, IEDB assay records, and the KRAS and TP53 protein sequences.
- `scripts/05_recompute_neosafe7_coverage.py`: recomputes the seven-target coverage from MSK and TCGA data.
- `scripts/06_panel_table_and_figures.py`: rebuilds the panel table and the three figures from the saved results.
- `scripts/source_01_*.py` and `scripts/source_02_*.py`: the original analysis scripts, kept for reference. They use local file paths and live IEDB queries.
