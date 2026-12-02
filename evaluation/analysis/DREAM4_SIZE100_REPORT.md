# DREAM4 in silico size 100: all genes as candidate regulators against a list of regulators

The design and the rules (the sections Question, Data, Rules) were written and committed before any run of size 100; the results follow them. Archive: `evaluation/analysis/results/dream4_size100_results.tgz`. Script: `eval_dream4_size100.py`.

**Answer: a list of regulators helps both methods a lot, and at 100 genes GREMA is below dynGENIE3 in every score, while a run takes about 4 hours against minutes.** With the list, over all pairs: GREMA AUROC 0.74 / AUPRC 0.19, dynGENIE3 0.89 / 0.24. The list comes from the answer, so these are upper bounds.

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

## Results (GREMA: networks 1-3, one run each; dynGENIE3: the mean score of 5 seeds; the means below are over the networks 1-3)

**All 9,900 pairs** (the scoring of the challenge; random AUPRC 0.018-0.025):

| Method | candidates: all genes | candidates: the list (from the answer) |
|---|---|---|
| GREMA `-penalty bic`, 3 slots | AUROC 0.680 / AUPRC 0.106 | 0.740 / 0.189 |
| dynGENIE3 RF | 0.730 / 0.142 | **0.893 / 0.235** |
| dynGENIE3 ET | 0.731 / 0.142 | **0.892 / 0.236** |

(dynGENIE3 on all 5 networks: 0.736 / 0.141 and 0.897 / 0.239 for RF.) Per network, GREMA all / list: 0.722 / 0.799, 0.641 / 0.699, 0.678 / 0.721; dynGENIE3 RF: 0.783 / 0.907, 0.672 / 0.885, 0.736 / 0.886.

**Only the pairs of the listed regulators** (3,564 to 4,356 pairs, the same for both settings; random AUPRC 0.043-0.070):

| Method | candidates: all genes | candidates: the list |
|---|---|---|
| GREMA `-penalty bic` | 0.677 / 0.201 | 0.699 / 0.204 |
| dynGENIE3 RF | 0.730 / 0.241 | 0.722 / 0.235 |
| dynGENIE3 ET | 0.730 / 0.242 | 0.721 / 0.236 |

**The regulations that GREMA calls** (per run):

| Network | candidates | true (of all true) | false | precision | recall | F1 | regulators per gene | run time |
|---|---|---|---|---|---|---|---|---|
| 1 | all | 47 of 176 | 124 | 0.27 | 0.27 | 0.27 | 0: 1, 1: 40, 2: 46, 3: 13 | 4.2 h |
| 1 | list | 76 of 176 | 108 | 0.41 | 0.43 | 0.42 | 0: 1, 1: 29, 2: 55, 3: 15 | 3.7 h |
| 2 | all | 39 of 249 | 138 | 0.22 | 0.16 | 0.18 | 1: 33, 2: 57, 3: 10 | 4.4 h |
| 2 | list | 55 of 249 | 140 | 0.28 | 0.22 | 0.25 | 1: 25, 2: 55, 3: 20 | 3.7 h |
| 3 | all | 52 of 195 | 128 | 0.29 | 0.27 | 0.28 | 0: 2, 1: 30, 2: 54, 3: 14 | 4.3 h |
| 3 | list | 63 of 195 | 128 | 0.33 | 0.32 | 0.33 | 0: 2, 1: 26, 2: 52, 3: 19, 4: 1 | 4.2 h |

## What the results say

- **A list of regulators is worth much more than the choice of the method.** It removes 56-64% of the pairs, none of them true; over all pairs dynGENIE3 goes from 0.73 to 0.89 in AUROC and GREMA from 0.68 to 0.74, and the AUPRC rises by 0.08-0.09 for both.
  Inside the pairs of the listed regulators the ranking does not improve (dynGENIE3 0.73 to 0.72, GREMA 0.68 to 0.70): the gain is the list itself, not a better ranking. For GREMA the list also gives a better list of called regulations (precision 0.26 to 0.34, recall 0.23 to 0.32 on average).
- **At 100 genes GREMA is below dynGENIE3**: with all genes as candidates 0.680 against 0.730 (AUPRC 0.106 against 0.142), inside the listed pairs 0.70 against 0.72 (AUPRC 0.20 against 0.24), and over all pairs with the list 0.74 against 0.89. On the 10-gene networks the two were equal in AUROC (`DREAM4_REPORT.md`, `SPARSITY_PENALTY_REPORT.md`).
- **Why GREMA gains less from the list: its score is 0 for most pairs.** 78-83% of the candidate pairs with the list and 88-89% with all genes have a VOTE_SCORE of exactly 0: with 3 slots among 36 to 99 candidates and 30 GA runs per gene, most candidates are never in a model.
  dynGENIE3 gives every candidate pair a positive score, so with the list all listed pairs are ranked above the pairs that cannot be true; in GREMA the listed pairs with a score of 0 are tied with them. **GREMA's ranking is only a ranking of the few candidates that were tried**; this is a limit of the search for many candidates, not of the model, and it is the first thing to repair for larger networks (more GA runs or iterations per gene, a score for the candidates that were not selected, or a fast pre-ranking that chooses the candidates to try).
- **Cost**: 3.7 to 4.4 hours per run with 9 threads (one gene fit takes 3 to 3.5 minutes at this size) against minutes for dynGENIE3. A network of a few hundred genes is out of reach without a pre-selection of the candidates.

## Limits

- GREMA: 3 of the 5 networks, one run each (the run-to-run variation at this size is not known); one setting (`-penalty bic`, 3 slots); no run without the penalty at this size.
- The list is taken from the gold standard: an upper bound. A real annotation is longer (regulators without a target among the measured genes) and incomplete.
- Signs were not evaluated at this size; dynGENIE3 with its default parameters and equal time steps.
