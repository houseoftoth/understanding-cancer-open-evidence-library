# 2. Two Overlooked Drugs: AZD8330 and TAK-733

*By Sasha Toth. Computational research using a public cell-line screen.*

> **Research only, not medical advice.** These drugs are not approved for pancreatic cancer, and nothing here suggests anyone should take them. The author claims no medical credentials and gives no medication doses. This is not a substitute for care from a qualified doctor or oncologist.

## The finding

AZD8330 and TAK-733 are experimental drugs that block MEK, a protein that carries growth signals from KRAS. Both reached early human safety trials and were not developed further.

In the public PRISM 24Q2 screen, which tests drugs on cancer cell lines at one concentration:

| Drug | Pancreatic cancer cell lines tested | Lines where the growth signal fell by more than half | Pancreatic cancer trials listed on ClinicalTrials.gov | All cancer trials listed |
|---|---:|---:|---:|---:|
| AZD8330 | 33 | 75.8% | 0 | 1 |
| TAK-733 | 32 | 68.8% | 0 | 2 |
| Trametinib (approved MEK inhibitor) | 33 | 72.7% | 17 | 286 |
| Cobimetinib (approved MEK inhibitor) | 32 | 71.9% | 8 | 106 |

Both drugs also reduced the growth signal in many cell lines from other cancers (about 47% of other lines for AZD8330 and 42% for TAK-733 lost more than half). So they are not specific to pancreatic cancer, although the effect was stronger in the pancreatic lines.

![MEK inhibitor comparison](figures/fig1_mek_inhibitors_cell_line_activity.png)

## What the trial records show

I rechecked ClinicalTrials.gov on December 27, 2026.

- **AZD8330:** one record, NCT00454090, a completed phase 1 safety study in advanced cancers of mixed types, sponsored by AstraZeneca. No record lists pancreatic cancer as the condition.
- **TAK-733:** two records. NCT00948467 is a completed phase 1 study in advanced solid tumors, mostly melanomas and colon cancer. NCT01613261 was withdrawn before enrolling anyone. No record lists pancreatic cancer as the condition.

The published phase 1 reports describe limited anti-tumor activity for both drugs in mixed advanced cancers, mostly melanoma. The TAK-733 report says further study was not planned at that time.

A registry search can miss studies listed under other names, and it does not cover unregistered studies. So "no pancreatic cancer trials listed" is the accurate statement, not "never tested anywhere".

## Why this is worth noting, and why it is limited

- **Worth noting:** two drugs with strong activity against pancreatic cancer cells in a public screen have no pancreatic-cancer-specific trial listed, while approved drugs on the same target do.
- **Same pathway as approved drugs.** AZD8330 and TAK-733 block MEK1/2, the same target as trametinib and cobimetinib. They are not a new kind of treatment. In the same screen, the approved drugs were about as active.
- **Cell lines are not patients.** A single-concentration screen does not show what happens in a tumor, and activity in a dish often does not carry over to people.
- **Statistical strength is modest.** After correcting for the thousands of compounds tested, the pancreatic-versus-other difference had an adjusted p-value of 0.06 for AZD8330 and 0.09 for TAK-733.
- **Data label issue.** The source annotation lists AZD8330's target as MAP3K1. Published descriptions call AZD8330 a MEK1/2 inhibitor, so this package treats it as a MEK1/2 inhibitor.
- **Link to a cure.** At best, these drugs could help shrink tumors as part of a combination. There is no evidence they can cure pancreatic cancer.

## Files

- `results/azd8330_tak733_vs_approved_mek_inhibitors.csv`: the table above.
- `results/source_prism_pdac_selective_clinical_gaps.csv`: the earlier screen extract these rows come from.
- `scripts/01_extract_and_plot.py`: rebuilds the table and figure.
