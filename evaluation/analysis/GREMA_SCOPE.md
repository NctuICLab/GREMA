# What GREMA is for, and what the evidence says

A short statement of scope, written from the analyses in this folder. Every line points to the report that has the numbers.

## What GREMA does

GREMA builds a gene regulatory network from **time-series expression data**: for every gene it fits an ODE (a Hill-function model, `HFODE`, or an S-system) with a genetic algorithm and reports which regulators the gene needs, with a sign (the sign of the Hill coefficient), a confidence level and a vote score.
It takes **prior knowledge** (`+ - ? 0` for every pair), real **sampling times** (`-time`), an **external input** such as a stimulus (`-input`) and a **data check** (`check_data.py`) that says before the run whether the data can support an inference. The result is a model that can be simulated.

## Use it when

- the data are a **perturbation time course** of a **small network** (5-60 genes) with **several series** that differ (different perturbations or initial states), **at least 8 time points** (the rule of thumb of `check_data.py`), and the measured variable is the **activity of the regulator** (mRNA of a TF that acts as mRNA);
- you can give a **candidate list or prior knowledge** (fewer regulator slots per gene gave fewer false regulations, `SSYSTEM_SLOTS_REPORT.md`, `HACKETT_REPORT.md`), and you want a **mechanistic, simulable model**, not only a ranking of pairs.

What it did on such data:
- **Simulations with the model correct**: AUROC 0.91 and signs 100% right with 4 series of 20 points; 0.82 and 92% with 1 series; 5 time points per series still 0.87 and 100% (`SIGN_SIMULATION_REPORT.md`).
- **Not only for Hill-shaped regulation**: with 4 series the fit tolerates an OR gate, non-monotone and linear regulation about as well as the Hill form (signs 93-100% right); a protein stage between the mRNA and the regulation lowers the detection by 0.13; with 1 series a wrong form costs 0.09-0.22 (`NONHILL_FORM_REPORT.md`).
- **DREAM4 size 10** (5 simulated networks whose generating model is not the model of GREMA: mRNA and protein, other regulation functions): detection AUROC 0.73, the experiment-permutation control 0.56, as dynGENIE3 (0.74-0.76); the signs of the called regulations are right for 95% of the edges whose sign can be derived from the knockout data (`DREAM4_REPORT.md`).
- **IRMA** (5 genes, 1 series, feedback loops): detection AUROC 0.78 (switch-on) and 0.61 (switch-off) against 0.60-0.63 and 0.49-0.57 for dynGENIE3 (`METHODS_REPORT.md`, section 2).
- **An input term** recovers a known stimulus in simulations (input edges AUROC 0.95, signs 15/15, held-out condition predicted with skill 0.92; `INPUT_TERM_REPORT.md`).

## Do not rely on it when

- **One stimulus drives all the genes** (SOS, a differentiation time course): the scores do not come from the regulation (the experiment-permutation control leaves them unchanged; `METHODS_REPORT.md`, section 1).
- **Few time points and one series**: the internal hMSC series (RNA-seq and ATAC-seq, 1 series of 5 points) gave no usable network; the only signal was the co-expression of cell-cycle genes (`HMSC_FEASIBILITY_REPORT.md`).
- You need the **signs of the regulations from real data** (below), or a **prediction of a new condition** (below).

## What the evidence does not support (yet)

| Claim | What was found |
|---|---|
| The signs are reliable on real data | **No.** On real IRMA 25-50% of the signs of the found true edges are right (`SIGNS_REAL_DATA_REPORT.md`); with the **true structure told** GREMA is right for 43-50% (chance), the sign is the same in every GA run and is the sign of a linear regression on the same structure (14 of 14), and it flips between switch-on and switch-off for 4 of 7 edges: the cause is the data, not the model (`SIGN_DIAGNOSIS_REPORT.md`). |
| The fitted model predicts a new condition | **No.** Fitted on IRMA switch-on it predicts switch-off with a free-running skill of -4.7 against keeping the first value; it fits its own condition well (0.95) (`IRMA_PREDICTION_REPORT.md`). |
| GREMA scales to a hundred genes | **Not as it is.** On DREAM4 size 100 a run takes about 4 hours (dynGENIE3: minutes) and GREMA is below dynGENIE3 (AUROC 0.68 against 0.73 with all genes as candidates); its vote score is 0 for 80-90% of the pairs because most candidates are never tried. A list of regulators helps more than the choice of the method (dynGENIE3 0.73 to 0.89, GREMA 0.68 to 0.74 over all pairs, with a list taken from the answer) (`DREAM4_SIZE100_REPORT.md`). |
| GREMA detects better than model-free methods | **Not shown.** Better than dynGENIE3 on IRMA; equal or lower on the two data sets where the comparison is valid: Hackett (0.67-0.72 against 0.72-0.79, and a lower AUPRC; `METHODS_REPORT.md`) and DREAM4 size 10 (0.73 against 0.74-0.76, AUPRC 0.36 against 0.51-0.53; `DREAM4_REPORT.md`). |
| The list of called regulations controls false positives | **No.** The regulator slots are always filled: on DREAM4 every gene gets 3 to 5 regulators although 32 of 50 genes have none or one (9.5 true and 24.3 false regulations per run), and GREMA calls as many regulations on experiment-permuted data as on the real data. The ranking carries the information, the list does not. Two slots halve the false regulations; a threshold on the vote score fails; a permutation test of every called regulation raises the precision from 0.28 to 0.53 at a high cost and is not at its level (`DREAM4_REPORT.md`, sections 5-8). **`-penalty bic`** (a cost for every regulator in the fit) gives a shorter and more precise list (precision 0.52, F1 0.54 on DREAM4; false regulations 15.8 to 4.5 on the Hill simulation) and a better ranking, but on data without regulation one or two regulators per gene are still called (`SPARSITY_PENALTY_REPORT.md`). |
| The input term helps on real data | **No evidence.** No improvement on IRMA (forecasts) and SOS (held-out experiment; the reversed input is as good); the tests have little power (`INPUT_TERM_REPORT.md`). |
| Augmented data (`-perturb`, GP samples) make up for too few series | **No.** In a simulation with a known truth, one more real series gives +0.10 AUROC, the best augmentation +0.04 (not clear) and a less stable prediction; `-perturb 9` (10 series) gives nothing (`AUGMENTATION_REPORT.md`). |
| The Hill form is what limits GREMA | **Not supported**: the data amount and the unmodelled protein stage are (`NONHILL_FORM_REPORT.md`). |

## When the data are not enough

The augmentation of GREMA (`-perturb` noisy copies, Gaussian-process samples) and simulated series from a fitted model **do not replace real series**: they are made from the series that is given, so they only restate its uncertainty; the simulation from a fitted model made the results worse (`input/IRMA/README.md`).
In a simulation with a known truth (`AUGMENTATION_REPORT.md`) the AUROC was 0.76 with 1 real series, **0.86 with 2**, 0.89 with 3 and 0.90 with 4; one series augmented with `-perturb 3` reached 0.78, with `-perturb 9` (10 series) 0.76, with 10 GP samples 0.80, and the prediction of a held-out series was less stable.

What adds information, in the order of what the evidence supports:
1. **A new, independent series** (a different initial state or perturbation): the first extra series is worth +0.10 AUROC; the number of time points matters much less (simulation of `SIGN_SIMULATION_REPORT.md`: 5 points 0.87, 8 points 0.90, 20 points 0.91 with 4 series, against 0.82 with 1 series of 20 points). Two or three different series are worth more than many time points of one.
2. **Prior knowledge**: a short candidate list (fewer regulator slots per gene gave fewer false regulations); a footprint or ChIP prior has a weak association with true regulations (odds ratio 2.7 in the hMSC analysis) and should be a soft prior, not a filter (`HMSC_FEASIBILITY_REPORT.md`).
3. **A structure with fewer parameters** (modules, shared parameters): not tested.

If none of these is possible, GREMA should not be used for the regulation: use descriptive analyses (clustering of the time courses, the TFs that drive each stage from ATAC) and state the result as a hypothesis.

## How to get a result that can be trusted

1. Run `check_data.py` before the run, and the experiment-permutation control (`permute_replicates.py`) when all series come from one stimulus.
2. Plan the experiment for GREMA: **3-4 or more series that differ** (different perturbations, doses or start times, an input that changes within a series; this matters more than the number of points), **8-12 or more time points**, **replicates**, the **regulator's activity** measured (or the protein), a **small candidate list**, and **one condition held out** to test the prediction.
3. Report the detection (which regulators), not the signs, unless the signs are checked against a perturbation of the regulator or are the same in every series. Read the result as a **ranking** (vote score), not as a list: the number of regulations called is set by the number of slots; with several series use `-penalty bic` (not with one short series), with sparse networks few slots (`GREMA_SLOT_DIV`).
4. Judge the result against a simple baseline (a correlation, a model without regulation) and against its own shuffled-data control.

## What is planned and not done

A penalty that is calibrated for time courses (the BIC of `-penalty` is too mild: the points of a series are not independent), so that nothing is called on data without regulation; a stability check of the signs across series (a sign that differs between conditions is not reported as a sign); the ATAC footprint (or another prior) as a soft prior in the choice of the regulator slots; a delay between an input and the mRNA; module-level networks for data with many genes and few points; a guide to the number of series and time points needed for a given noise level and network size (a simulation; the first part is in `AUGMENTATION_REPORT.md`). None of these has been tested.
