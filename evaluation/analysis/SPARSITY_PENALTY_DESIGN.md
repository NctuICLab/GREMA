# Design: a cost for every regulator in the fit of HFODE (`-penalty`)

Status: **implemented** (`GREMA_main.pl -penalty`, the solver, the tests: `SPARSITY_PENALTY_REPORT.md`). The sections below are the design as it was written; the decisions of section 6 were taken as recommended there.

## 1. Why

The list of regulations that GREMA calls has no control of false positives (`DREAM4_REPORT.md`, sections 5-8): on DREAM4 size 10 every gene gets 3 to 5 regulators although 32 of the 50 genes have none or one (9.5 true and 24.3 false regulations per run, precision 0.28), and GREMA calls as many regulations on experiment-permuted data (33 per run) as on the real data.
Three attempts to repair the list afterwards: a threshold on the vote score fails (the vote saturates at 1.000 without regulation); the fit of a gene against its fit on permuted data finds the genes without a regulator but does not improve the list; a permutation test of every called regulation raises the precision to 0.53 at the cost of 5,220 fits and is not at its level. Two slots instead of three (precision 0.43, F1 0.51) cost nothing but lower the number for every gene alike.

## 2. What the solver does now (read from `EMA_HFODE/src`)

- A chromosome has one **slot** per candidate regulator that is searched, and a **mask** with one bit per slot: a slot whose bit is off does not regulate (n = k = 0). The mask is drawn at random (each free slot on with probability 1/2) and is changed by crossover and mutation. **So a model with fewer regulators than slots can already be represented.**
- The fitness is the error alone (`-f 1`: the squared error of the simulated against the observed profile, summed over the time points, averaged over the series). A model with one more regulator is never worse in the optimum, so the search has no reason to switch a slot off.
- `IGA::RandomMask()` never returns the empty mask: **a gene always has at least one regulator.**
- `GREMA_main.pl` then calls a regulation `+` / `-` / `0` by the vote of the 5 best GA runs (a slot that is off counts as `0`).

Nothing in the search structure has to change; the objective does.

## 3. The change

**Penalised fitness** of a GA individual of gene i with m active regulators (n != 0):

```
F' = F * N^(2 m / N)          (-penalty bic)
F' = F * exp(4 m / N)         (-penalty aic)
```

`F` is the fitness of now (for `-f 1` the mean squared-error sum), `N` = series x (time points - 1) is the number of fitted points of the gene, and 2 is the number of parameters of a regulator (n and k).
This is the BIC (`N ln(SSE/N) + p ln N`) and the AIC (`N ln(SSE/N) + 2p`) written as a factor on the error: minimising `F'` is minimising the criterion. It has **no tuning constant** and does not depend on the scale of the data.

What a regulator must gain to be kept (the reduction of the error it must bring):

| Data | N | BIC factor per regulator | error must fall by | AIC: must fall by |
|---|---|---|---|---|
| DREAM4 size 10 (5 series x 21 points) | 100 | 1.096 | 8.8% | 3.9% |
| simulation with 4 series of 20 points | 76 | 1.121 | 10.8% | 5.1% |
| IRMA switch-on (1 x 16) | 15 | 1.435 | 30% | 23% |
| hMSC (1 x 5) | 4 | 2.0 | 50% | 63% |

With few points a regulator has to explain much more to be kept, which is the wanted behaviour (the small data sets are the ones where the list cannot be trusted).

**The empty mask is allowed** when a penalty is on: a gene without a regulator is then the model `dx/dt = TransMax + b - degrade x` (a constant production), and the output has `0` for all its candidates.

Where:
- `EMA_HFODE/src/Objfunction.cpp` (`fitnessValue`): the count of the active regulators and the factor; the factor is applied to the error term (before the correlation term of `-c 1` is added). A regulator that the knowledge file gives as `+` / `-` is always in the model: it counts, as a constant.
- `EMA_HFODE/src/IGA.cpp` (`RandomMask`): the empty mask is allowed when the penalty is on. `EMA_HFODE/src/Model.cpp`: a new line of the config file, `penalty <none|bic|aic>`.
- `GREMA_main.pl`: option `-penalty` (default `none`), written to the config file. The rule that calls the regulations is not changed.
- Without `-penalty` the config file has no new line and the solver does what it does now.
- S-system: not in this version.

## 4. Why this form, and the alternatives

| Form | For | Against | Decision |
|---|---|---|---|
| **BIC / AIC as a factor on the error** | no constant to tune; adapts to the amount of data; standard | the errors of a simulated profile are not independent, so it is a heuristic, not a likelihood; N is a convention | **first version**, `bic` the main one, `aic` the one alternative |
| additive `F + lambda * m` | simple | lambda depends on the scale of the data and the number of points; must be tuned, and tuning it on a gold standard is the peeking we avoid | no |
| fewer slots (`GREMA_SLOT_DIV`) | exists | the same number for every gene | stays as it is |
| tests after the fit (sections 6-8 of the DREAM4 report) | found a signal | costly, not at its level | not pursued |
| held-out error (cross-validation over the series) for the choice of the number of regulators | principled with several series | needs several series; many more fits | later, if the penalty is not enough |

## 5. Validation (criteria fixed before anything is run)

All with `-f 1 -g 500`, no prior knowledge, the default 3 slots. `bic` is the main setting; `aic` is run on DREAM4 only and reported; no other value is tried.

1. **No change without the option**: the config, the knowledge files and the `run.log` mapping are identical to master (the regression script), and three DREAM4 runs without `-penalty` give AUROC and regulators per gene inside the range of the 15 runs of now.
2. **DREAM4 size 10** (5 networks x 3 runs; 10 experiment-permuted copies per network for the control). Now, with 3 slots: 9.5 true and 24.3 false regulations per run, precision 0.28, recall 0.67, F1 0.39; AUROC 0.734, AUPRC 0.363; 0 of 36 gene-runs without a regulator are left without one; 33.2 regulations per run on permuted data. With 2 slots: precision 0.43, F1 0.51.
   *Pass* (all of them): **F1 >= 0.51 and precision >= 0.43** (at least as good as the free choice of 2 slots); AUROC not lower than 0.70 (0.734 - 0.03); AUPRC >= 0.41 (+0.05);
   at least **half of the gene-runs without a regulator get none** (18 of 36); and **on permuted data fewer than a third of the regulations of the real data** (now the same number). Reported as well: regulators per gene, the signs (57 of 60 now).
3. **A simulation where the model is right** (the 5 signed networks of `SIGN_SIMULATION_REPORT.md`, 4 series of 20 points, 2 runs each as there): now AUROC 0.914, 92% of the true edges called, signs 100%. *Pass*: AUROC >= 0.88, true edges called >= 80%, signs >= 95% of the called, and fewer false regulations than now.
4. **Few data, described only** (no pass mark, the truth is too small): IRMA switch-on and switch-off (5 runs each), true and false regulations and the regulators per gene with and without the penalty.
5. **The run time** with and without the penalty on DREAM4 (the search space is the same; a difference of more than 20% is reported).

If 2 fails with `bic`, the result is reported as failed; `aic` is not a second chance (it is reported next to it, whatever it gives). A pass on DREAM4 and the simulation is a statement about simulated data; nothing here tests real data with a known network of more than 8 edges.

## 6. Decisions needed

1. **Form**: BIC as the main penalty and AIC as the one alternative (recommended), or a tunable lambda?
2. **Default**: off (`-penalty none`, recommended: the results of now stay reproducible) or on?
3. **A gene without any regulator** is allowed when the penalty is on (recommended)?
4. **N** = series x (time points - 1) (recommended), or the number of series x time points?
5. **Scope**: HFODE only, `-f 1` validated (the factor is applied to the other fitness types too, without validation) (recommended)?
