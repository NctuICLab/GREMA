# A cost for every regulator in the HFODE fit (`-penalty`): implementation and tests

Design: `SPARSITY_PENALTY_DESIGN.md` (the criteria below were fixed there before any run). Motivation: the list of regulations that GREMA calls has no control of false positives (`DREAM4_REPORT.md`, sections 5-8).
Archive: `evaluation/analysis/results/penalty_results.tgz` (see `evaluation/analysis/results/README.md`; the runs without a penalty are in the archives of the DREAM4, sign-simulation and IRMA-prediction reports). Script: `eval_penalty.py`. HFODE, `-f 1 -g 500`, no prior knowledge, default slots.

**Answer: `-penalty bic` makes the list better wherever the truth is known in simulation (DREAM4: precision 0.28 to 0.52, F1 0.39 to 0.54, better than two slots; the simulation where the model is right: false regulations 15.8 to 4.5 per run, F1 0.64 to 0.81) and does not harm the ranking. It does not make GREMA call nothing where there is nothing: two of the six DREAM4 criteria fail. On real IRMA switch-off it removes true regulations.**

## 1. What was implemented (55 changed lines)

- `GREMA_main.pl -penalty none|bic|aic` (default `none`), HFODE only; the config file gets a line `penalty bic` and nothing else changes.
- `EMA_HFODE`: the error of a GA individual is multiplied by `N^(2m/N)` (bic) or `exp(4m/N)` (aic), m = the regulators whose n is not 0, N = series x (time points - 1) (`Objfunction.cpp`); the empty regulator mask is allowed when a penalty is on (`IGA.cpp`, `OrthogonalArray.cpp`), so a gene can have no regulator; `Model.cpp` reads the config line.
- Without `-penalty` the config, the knowledge files and the `run.log` mapping are identical to master (`check_input_regression.sh`).
- Unit check with a known answer (`check_penalty_unit.py`: 4 genes, two that no gene regulates, one activated by another): with `bic` the unregulated genes get no regulator and the regulated one its true regulator in 3 of 3 runs; with `aic` in 2 of 3 (one false regulator once); without a penalty the unregulated genes get a false regulator in every run.

## 2. DREAM4 size 10 (5 networks x 3 runs; 14.2 true edges per network)

| | AUROC | AUPRC | true called | false called | precision | recall | F1 | regulators per gene | signs |
|---|---|---|---|---|---|---|---|---|---|
| no penalty, 3 slots | 0.734 | 0.363 | 9.5 | 24.3 | 0.28 | 0.67 | 0.39 | 3 to 5 | 57/60 |
| no penalty, 2 slots | 0.739 | 0.428 | 8.6 | 11.2 | 0.43 | 0.61 | 0.51 | 2 | 57/57 |
| **`-penalty bic`** (3 slots) | **0.769** | **0.475** | 8.1 | **7.5** | **0.52** | 0.57 | **0.54** | 0: 6, 1: 61, 2: 76, 3: 7 (of 150) | 55/55 |
| `-penalty aic` (3 slots) | 0.775 | 0.466 | 9.0 | 12.3 | 0.42 | 0.63 | 0.51 | 0: 3, 1: 27, 2: 68, 3: 52 | 57/57 |

The criteria for `bic`:

| Criterion | Result | |
|---|---|---|
| F1 >= 0.51 (the level of 2 slots) | 0.54 | pass |
| precision >= 0.43 | 0.52 | pass |
| AUROC >= 0.70 | 0.769 | pass |
| AUPRC >= 0.41 | 0.475 | pass |
| at least half of the gene-runs without a regulator get none (18 of 36) | **6 of 36** | **fail** |
| on experiment-permuted data fewer than a third of the regulations of the real data | **17.6 per run against 15.6 on the real data** (no penalty: 33.2) | **fail** |

- **The list is better and the ranking too**: two thirds of the false regulations go (24.3 to 7.5) for 1.4 true ones (9.5 to 8.1); the precision is above the 2-slot runs with a similar recall; AUROC and AUPRC rise (+0.035, +0.11), although the penalty was meant for the list. The AUPRC is still below dynGENIE3 (0.51-0.53). The number of regulators now differs between the genes (0 to 3).
- **GREMA still calls regulations where there are none**: on experiment-permuted data `bic` halves the calls (33.2 to 17.6 per run) but that is as many as on the real data (15.6), and only 26 of the 500 permuted gene-runs get no regulator; of the 36 gene-runs without a true regulator 6 get none.
  The penalty is too mild for these data: the errors of a simulated profile are not independent in time (stated as a weakness in the design), so the number of fitted points N = 100 overstates the information and a regulator needs only 8.8% less error to be kept. **The list has still no control of false positives; it is shorter and more precise.**
- `aic` (reported next to it, not a second chance): the same ranking, a longer list (precision 0.42, F1 0.51, the level of 2 slots).
- Without a penalty the new solver gives the same picture as before on the networks 1-3 (AUROC 0.790, 0.599, 0.656 against 0.795-0.808, 0.593-0.639, 0.664-0.727 in the three earlier runs of each; 3 or 4 regulators for every gene). Two of the three are just below the lowest of three earlier runs, so "inside the range" is not shown strictly; the code path without a penalty is unchanged and the generated files are identical.
- Run time (5 runs at a time): 4.8 min with `bic`, 6.6 with `aic`, 9.8 without a penalty (3 runs): the penalty settles the regulations in fewer iterations.

## 3. The simulation where the model is right (5 signed networks of 10 genes, 4 series of 20 points, 2 runs each; 16 true edges)

| | AUROC | AUPRC | true called | false called | precision | recall | F1 | signs |
|---|---|---|---|---|---|---|---|---|
| no penalty | 0.914 | 0.711 | 14.8 | 15.8 | 0.48 | 0.93 | 0.64 | 148/148 |
| **`-penalty bic`** | **0.926** | **0.835** | 13.9 | **4.5** | **0.76** | 0.87 | **0.81** | 139/139 |

All four criteria pass (AUROC >= 0.88; true edges called >= 80%: 87%; signs >= 95%: 100%; fewer false regulations: 4.5 against 15.8). Every gene has 1 or 2 regulators in these networks; with `bic` 31 gene-runs get 1, 54 get 2, 15 get 3 (without: 3 to 5 for 88 of 100).

## 4. IRMA, real data (5 runs each; 8 true edges of 20 pairs; described only, no pass mark)

| | true called | false called | regulators per gene | AUROC |
|---|---|---|---|---|
| switch-on, no penalty | 4.0 | 1.0 | 1 for every gene | 0.785 |
| switch-on, `bic` | 4.0 | 1.0 | 1 for every gene | 0.787 |
| switch-off, no penalty | 4.0 | 1.0 | 1 for every gene | 0.615 |
| switch-off, `bic` | **1.2** | 1.0 | none for 14 of 25 gene-runs, 1 for 11 | 0.617 |

With one series (N = 15 and 20) a regulator must lower the error by 30% and 26% to be kept. In switch-on every regulator does; in switch-off most do not, and **the penalty removes true regulations (4.0 to 1.2) and no false one**. With few points the penalty says "the data do not support a regulator", which is in line with the data check, but it costs the recall of the list; the ranking (AUROC) is not changed.

## 5. What this says

- `-penalty bic` is a real improvement of the list on data with several series (DREAM4, the Hill simulation): fewer false regulations for few true ones, a number of regulators that depends on the gene, a better ranking, half the run time. It needs no tuning constant. **Recommended with several series; not with a single short series** (IRMA switch-off).
- It is **not a control of false positives**: on data without regulation GREMA still calls about one or two regulators per gene. The cause is the form of the penalty (the points of a time course are not independent), not the search. An effective number of points smaller than N, or a penalty calibrated on permuted data, would be the next step; neither was tried, because choosing it now would be a choice after the result.
- Every pass here is on simulated data. On the only real data with a known network (IRMA, 8 edges) the penalty is neutral in one condition and harmful in the other.

## Limits

- 5 DREAM4 networks of 10 genes and 5 simulated networks, 2-3 runs each; one unit check; the criteria were fixed in advance, but the two that failed show that the thresholds of the design (half of the unregulated genes, a third of the calls) were not reached by far, not narrowly.
- `-f 1` only; S-system, `-c 1`, `-input`, `-time` and prior knowledge with a penalty were not run. 100 genes were not run.
- The penalty changes the fitness that is printed in `G*.txt` and used for the vote and the choice of the best runs (it is the penalised value).
