# Selected Cancer Research: Vaccine, Gene Editing, and Two Overlooked Drugs

*By Sasha Toth. Early computational research using free public data.*

> **Research only, not medical advice.** Everything here comes from computer analysis of public datasets. None of it has been tested in cells, animals, or patients, and none of it is a proven cure. The author claims no medical credentials and gives no medication doses. This is not a substitute for care from a qualified doctor or oncologist.

## What is here

| Section | Main point | Read it |
|---|---|---|
| 1. Vaccine and genetic treatment | A possible safety problem with the KRAS G12R target, a seven-target vaccine proposal that leaves G12R out, and a plan to pair the vaccine with gene editing | [01-vaccine-and-genetic-treatment](01-vaccine-and-genetic-treatment/README.md) |
| 2. Two overlooked drugs | AZD8330 and TAK-733 strongly reduced pancreatic cancer cells in a public lab screen, but have no pancreatic cancer trials listed | [02-two-neglected-drugs](02-two-neglected-drugs/README.md) |

## The short version

1. **KRAS G12R safety flag.** KRAS G12R is found in about 15% of pancreatic cancers. Two of its short protein fragments are exact copies of fragments in two normal human proteins, RHOT2 and RASL10B, which are active in the brain and heart. None of the other seven mutations checked had an exact match. A matching sequence does not prove harm, but it is a reason to test G12R carefully before using it in a vaccine. ELI-002 7P, an experimental vaccine in trials, lists G12R among its targets.
2. **Seven-target vaccine proposal.** It covers KRAS G12D, G12V and Q61H, plus TP53 R175H, R248W, R248Q and R273H. At least one of these is present in 74.7% of 2,315 pancreatic cancer patients in the MSK-IMPACT data. Three targets look strong. Four (KRAS Q61H and TP53 R175H, R248Q, R273H) bind weakly or look too much like the normal protein, so they are weaker candidates.
3. **Pairing with gene editing.** About 52% of these patients carry a mutation that base editing could, in theory, change back to normal without cutting the DNA. About 48% could, in theory, receive both the seven-target vaccine and base editing. The main unsolved problem is getting gene editing into enough tumor cells.
4. **AZD8330 and TAK-733.** In a public cell-line screen, the share of pancreatic cancer cell lines whose growth signal fell by more than half was 76% for AZD8330 and 69% for TAK-733. Both block MEK, the same target as the approved drugs trametinib and cobimetinib. Both reached early human safety trials in mixed advanced cancers, and neither went further. They are candidates for testing, not a new kind of treatment.

## How to reproduce

See [REPRODUCE.md](REPRODUCE.md). All tools are free.
