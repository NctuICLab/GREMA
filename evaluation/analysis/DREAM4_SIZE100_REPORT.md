# DREAM4 in silico size 100: all genes as candidate regulators against a list of regulators

Status: **the design and the rules, written and committed before any run of size 100.** Results are added below when the runs are finished.

## Question

A user of real data normally knows which genes are transcription factors (an annotation), and gives GREMA only those as candidate regulators. DREAM4 gives no such list: every gene may regulate.
How much does a list of regulators help on the 100-gene networks, and how does GREMA compare with dynGENIE3 at this size?

## Data

`input/Dream4_100_<1-5>_timeseries_expression.txt`: 10 series of 21 time points, 100 genes. **The files of the networks 1, 2 and 4 were damaged** (15, 1,133 and 2,200 of 21,000 values differed from the official data, `DREAM4_REPORT.md`) **and are replaced in this change** by the official values
(`dream4_make_input.py` from the Bioconductor data package DREAM4 1.28.0; `dream4_verify_source.py --size 100`: all five networks identical to the official files). The stored results `output/Dream4_100_{1,2,4}` were made with the damaged files.
Gold standards: 176, 249, 195, 211, 193 directed edges of 9,900 pairs; 41, 36, 44, 41, 34 of the 100 genes regulate at least one gene.

## Rules (fixed before the runs)

- **Candidate regulators**: (A) **all**: every gene may regulate every other gene (the setting of the challenge); (B) **list**: only the genes that regulate at least one gene in the gold standard.
  **(B) takes the list from the answer.** It is not a result of GREMA on DREAM4; it is an upper bound of what a list of regulators can give (a real annotation also holds regulators without a target among the measured genes, and misses regulators that are not annotated).
- GREMA: HFODE, `-f 1 -g 500`, **`-penalty bic`** (the best setting on size 10, `SPARSITY_PENALTY_REPORT.md`), 3 regulator slots per gene in both settings (`GREMA_SLOT_DIV` = candidates / 3), no other prior knowledge.
  One gene fit takes 3 to 3.5 minutes at this size, a run 2 to 3 hours; therefore **networks 1, 2 and 3 (chosen by their number), one run each**, in both settings: 6 runs.
- dynGENIE3: RF and ET, 5 seeds, both settings, all 5 networks.
- Scores: AUROC / AUPRC of the vote score over **all 9,900 pairs** (with a list, the pairs of a gene that is not on the list have the score 0), and over **the pairs of the listed regulators only** (the same pairs for both settings, so that the gain from the ranking and from the list can be told apart);
  the list of called regulations: true, false, precision, recall, regulators per gene; the run time.
- No pass mark: the comparison is descriptive (3 networks, one run each).
