# GREMA

**GREMA** (**G**ene networks **R**econstruction using **E**volutionary **M**odelling **A**lgorithm) is a program for inferring  a novel type of gene regulatory network (GRN) with confidence levels for every inferred regulation, which is emulated GRN (eGRN). The higher the confidence level, the more accurate the inferred regulation. GREMA gradually determines the regulations of an eGRN with confidence levels in descending order using either an S-system or a Hill function-based ordinary differential equation model. It makes use of an evolutionary modelling algorithm (EMA) that is based on evolutionary intelligence, including both crowd wisdom and an evolutionary strategy, to cope with the underdetermined problem. EMA uses an intelligent genetic algorithm to solve the large-scale parameter optimisation problem.

## Citing GREMA

GREMA: Modelling of emulated gene regulatory networks with confidence levels based on evolutionary intelligence to cope with the underdetermined problem. _Bioinformatics_, 2020, [PMID:32399550](https://pubmed.ncbi.nlm.nih.gov/32399550/)

## Requirements

- Perl with thread support (check with `perl -V:useithreads`, it should print `useithreads='define'`)
- `g++` and `make`
- Python 3 with numpy, scipy and scikit-learn (only for the evaluation script, see [Evaluation of GREMA](#evaluation-of-grema))

## Getting started

```shell
git clone https://github.com/NctuICLab/GREMA.git
cd GREMA
cd EMA_HFODE; make; cd ..
```

To use the S-system model (`-m s-system`), also compile it:

```shell
cd EMA_SSYSTEM; make; cd ..
```

## Input Data Format

GREMA needs 2 tab-separated input files: 1) time-series data and 2) domain knowledge.

### Time-series data

Example: [Dream4 insilico_size10_1](input/Dream4_10_1_timeseries_expression.txt)

```
repeat_number=5
timepoint_number=21
rep1<TAB>G1<TAB>0.6665<TAB>0.3258<TAB>...(one value per time point)
rep1<TAB>G2<TAB>0.1272<TAB>0.1218<TAB>...
...
rep5<TAB>G10<TAB>...
```

- `repeat_number=`: number of replicates (time series).
- `timepoint_number=`: number of time points in each time series.
- Then one line per replicate and gene: `rep<N>`, gene name, and the expression value at each time point. Every gene must appear in every replicate, and each line must have exactly `timepoint_number` values.

### Domain knowledge

Examples: [no prior knowledge](input/insilico_size10_no_prior_knowledge.txt), [partial knowledge](input/insilico_size10_1_know_knowledge.txt)

```
TF<TAB>GENE<TAB>REGULATORY
G1<TAB>G1<TAB>0
G2<TAB>G1<TAB>?
G3<TAB>G1<TAB>?
...
```

There is one line for every TF-gene pair (including `G1 -> G1`). The `REGULATORY` column can be:

| Value | Meaning |
|-------|---------|
| `?` | unknown, let GREMA infer it |
| `+` | known activation |
| `-` | known repression |
| `0` | known to have no regulation |

If you have no prior knowledge, use the "no prior knowledge" example as a template: all pairs are `?` except the self-regulations (`G1 -> G1`, ...) which are `0`. The "partial knowledge" example additionally sets some pairs to `0`, which makes the search easier.

**Only some genes may regulate (e.g. transcription factors).** Give the TFs the value `?` for every target and set *all* pairs whose regulator is not a TF to `0`. Every gene is then searched among the TFs only. How many of these candidates are searched at the same time is described in [Regulator slots](#regulator-slots-and-grema_slot_div). Only the TFs appear as regulators in `final_results.txt` with a value other than `0`, and the non-TF rows are `0`.

## Usage of GREMA

```shell
perl GREMA_main.pl -h
Usage: GREMA_main.pl [Options]
Options:
       -i      [FILE]  time-series profile
       -o      [PATH]  Output Directory
       -k      [FILE]  knowledge of regulatory
       -m      [model] {s-system,HFODE} Default is HFODE
       -f      [Fitness] {0,1,2,3,4} Default is 1
       -c      [cc]    {0,1} Default is 0, consider correlation coefficient
       -g      [Generation] Number of generation, default is 1000
       -t      [No]    Number of threads
       -min    [value] ex: 0.01 [min value] default is 0
       -perturb        [No] number of extra series made from the data by adding noise (HFODE only), default 0
       -time   [list] HFODE only: sampling times of the time points, comma separated and increasing, ex: 0,5,10,15,20,30,45,90; default: equal steps of 1
       -tunit  [value] the times of -time are divided by this value, default is 1
       -noise  [value] ex: 0.05 standard deviation of that noise relative to the value, needed with -perturb
       -h      Show the usage
```

| Option | Required | Description |
|--------|----------|-------------|
| `-i` | yes | Time-series file. |
| `-k` | yes | Domain knowledge file. |
| `-o` | yes | Output directory. **It must already exist** (GREMA does not create it) and must not contain a `final_results.txt` yet. |
| `-t` | yes | Number of threads, i.e. how many genes are optimised at the same time. Use at most the number of CPU cores. |
| `-m` | no | Model, see [Models](#models). Default `HFODE`. |
| `-g` | no | Maximum number of generations of the genetic algorithm for each run, at least 100. Default 1000. A run also stops early when the best fitness has not changed for 1000 generations. |
| `-f` | no | Fitness function (error between the observed and the simulated expression): `0` squared relative error, `1` squared error (default), `2` squared error of the derivative + squared relative error, `3` squared error of the derivative + squared error, `4` squared error of the derivative only. The derivative term is not computed at the last time point. On the IRMA data `3` was slightly better than the default, see [input/IRMA](input/IRMA/README.md). |
| `-c` | no | `1` adds the correlation-coefficient term `1 - CC` to the fitness. Default `0`. |
| `-min` | no | A parameter whose absolute value is not larger than this value is treated as "no regulation" when determining the regulations. Default `0`. |
| `-nmax` | no | (HFODE only) Bound of the Hill coefficients, `-nmax <= n <= nmax`. Default `4`. On the Hackett data a bound of 8 gave the same ranking as 4 (the coefficients grow until they reach the bound), see [evaluation/analysis/METHODS_REPORT.md](evaluation/analysis/METHODS_REPORT.md). |
| `-time` | no | (HFODE only) The real sampling times of the time points, comma separated and strictly increasing, one value for every time point of the input, ex: `-time 0,5,10,15,20,30,45,90`. Without it the time points are equally spaced (step 1). With it the model is integrated over the real interval between two time points (explicit Euler steps of at most 1, the observed expression of the other genes interpolated linearly inside the interval) and the derivative term of `-f 2/3/4` uses the real interval. Use `-tunit` so that the typical interval is about 1 (the ranges of the parameters are made for steps of about 1). Not available for S-system. |
| `-tunit` | no | The times of `-time` are divided by this value, default `1`; ex: `-time 0,5,10,15,20,30,45,90 -tunit 5` (the median interval of 5 minutes becomes 1). |
| `-input` | no | (HFODE only) Names of the rows of the time-series file that are **external inputs** (a stimulus that you give for every series: UV dose, medium, ligand, ...), comma separated, ex: `-input U1,U2`. An input is not fitted and is never a target; it can regulate genes (see [External inputs](#external-inputs--input)). Not with `-perturb`. |
| `-penalty` | no | (HFODE only) `bic` or `aic`: a cost for every regulator of a gene in the fitness, so that a gene can have fewer regulators than regulator slots, also none. Default `none` (the slots are always filled). See [Regulator slots](#regulator-slots-and-grema_slot_div). |
| `-perturb` | no | (HFODE only) Number of extra time series that are made from the data and fitted together with it, default `0` (off). Extra series number `i` is a copy of replicate `(i mod number of replicates)` with Gaussian noise added to every value (see `-noise`); with 3 replicates and `-perturb 9` every replicate is copied 3 times. The extra series are used like additional experiments in the fitness, the observed data are not changed. Needs `-noise`. |
| `-noise` | with `-perturb` | Standard deviation of that noise **relative to the value**: a value `x` becomes a draw from a normal distribution with mean `x` and standard deviation `noise * x` (`0.05` = 5%), drawn independently for every gene and time point (also the first one). Must be larger than 0 when `-perturb` is used and has no effect without it. |

`-perturb` says *how many* extra series are made, `-noise` *how strong* the noise in them is. The noise of each point is independent, so the extra series carry no information about the network beyond the uncertainty of the data. On the IRMA data (10 settings, 70 runs) they did not improve the ranking of the regulations, see [evaluation/analysis/IRMA_REPORT.md](evaluation/analysis/IRMA_REPORT.md).

### Regulator slots and `GREMA_SLOT_DIV`

Every gene has a fixed number of regulator *slots* in a chromosome of the genetic algorithm: the number of regulators that are searched for this gene at the same time.
A slot can still end up with "no regulation" (a Hill coefficient not larger than `-min`), so the slots are an upper limit, not the number of regulators in the result.
Regulators known to act (`+` or `-` in the knowledge file) always get a slot. For the unknown (`?`) ones (`candidates` below = the number of non-`0` entries for the gene):

| Knowledge file | Slots for the `?` regulators (default) |
|----------------|----------------------------------------|
| every other gene (all but the self pair, or all genes) is a candidate | `round(candidates / 3)`, at least 1: a random subset of the candidates in each GA run, the runs are combined by the vote |
| a restricted candidate list (some regulators set to `0`, e.g. only TFs may regulate) | one slot for every candidate (all candidates at the same time, no random subset) |

The environment variable `GREMA_SLOT_DIV` changes the divisor, also for a restricted candidate list: the slots for the `?` regulators are then `round(candidates / GREMA_SLOT_DIV) - (number of + / - regulators)`, at least 1 and at most the number of `?`
regulators (so `GREMA_SLOT_DIV=1` searches every candidate at the same time, as the default does for a restricted list). When it is not set, the table above applies. At most 52 slots per gene are supported.

```shell
# 10 TFs may regulate every gene; search 2 of them at a time in each GA run
GREMA_SLOT_DIV=5 perl GREMA_main.pl -i input.txt -k knowledge_tfs_only.txt -o output/run1 -g 500 -t 4
```

| candidates | `GREMA_SLOT_DIV=2` | `=3` | `=4` | `=5` |
|------------|-----|-----|-----|-----|
| 4 | 2 | 1 | 1 | 1 |
| 8 | 4 | 3 | 2 | 2 |
| 10 | 5 | 3 | 3 | 2 |

What the experiments showed (details in [evaluation/analysis/SOS_REPORT.md](evaluation/analysis/SOS_REPORT.md) and [evaluation/analysis/HACKETT_REPORT.md](evaluation/analysis/HACKETT_REPORT.md)): with more slots more regulations are found, but most of the additional ones are false.
SOS (8 candidates, 8 / 3 / 2 slots): FP 33.6 / 21.8 / 14.8 and TP 6.4 / 6.0 / 3.4, the default (3) had the best AUROC. 56 genes with 10 TFs as regulators (10 / 3 / 2 slots): FP 267 / 154 / 98, TP 13.7 / 10.3 / 9.0, vote AUROC 0.67 / 0.70 / 0.72.
This was seen on few runs and two data sets; if the true regulation is sparse (a few regulators per gene) a smaller number of slots is worth trying, but there is no setting that is best everywhere.
**`-penalty bic`** (HFODE). Without it every regulator slot is filled: a gene gets as many regulators as it has slots, also a gene that has none (on DREAM4 size 10: 3 to 5 regulators for every gene, 9.5 true and 24.3 false regulations per run). With `-penalty bic` the error of a model is multiplied by `N^(2m/N)` (m regulators, N = series x (time points - 1): the BIC of the squared error, no constant to tune), so a regulator is kept only when it lowers the error enough (by 8.8% with 100 points, 30% with 15), and a gene can have no regulator. On DREAM4 this gave 8.1 true and 7.5 false regulations per run (precision 0.28 to 0.52) and a better ranking (AUROC 0.73 to 0.77), and on a simulation with the model correct 4.5 false regulations instead of 15.8. It is recommended when the data have several series; with one short series it can remove true regulations (IRMA switch-off: 4.0 to 1.2 of 8). It is not a control of false positives: on data without regulation about one or two regulators per gene are still called. `aic` is milder. See [evaluation/analysis/SPARSITY_PENALTY_REPORT.md](evaluation/analysis/SPARSITY_PENALTY_REPORT.md).

The S-system model (`-m s-system`) follows the same rules and also reads `GREMA_SLOT_DIV` (only the production term `g_ij` has slots, the `h_ij` are fixed to 0). Before this version it always used `round(N/3)` slots, with `N` the number of genes, and could not be changed: on IRMA (4 candidates per gene) that was 2 slots, now it is 1 (`round(4/3)`).

## External inputs (`-input`)

A stimulus that drives the genes from outside (UV light, a change of the medium, a ligand, a differentiation signal) cannot be written as a regulation between genes.
Without it, GREMA learns the common response of all genes to the stimulus as regulation between them, and a model fitted in one condition does not carry over to another
(`evaluation/analysis/IRMA_PREDICTION_REPORT.md`, free-running skill -4.7 against persistence); the tests of the input term are in [evaluation/analysis/INPUT_TERM_REPORT.md](evaluation/analysis/INPUT_TERM_REPORT.md): it works when the data come from the model, and it gave no improvement on IRMA and SOS. With `-input` the stimulus is a regulator whose time course **you give**; GREMA estimates which genes respond to it and how.

**Model** (HFODE): `dx_i/dt = TransMax_i * prod_j 1/(1+(k_ij/x_j)^n_ij) * prod_m 1/(1+(k_im/u_m(t))^n_im) + b_i - degrade_i * x_i`; the first product is over the genes, the second over the inputs `u_m(t)`.
`n_im > 0`: the input activates gene `i`, `n_im < 0`: it represses it. The input uses the same parameter ranges, regulator slots, voting and `+ - ? 0` knowledge as a gene, but it is never a target.

**Files**
- Time-series file: one row per series for each input, like a gene (`rep1<TAB>U1<TAB>0.01<TAB>0.01<TAB>1.0<TAB>...`). The values must be on the scale of the genes, **0.01 to 1** (GREMA cannot use 0): scale the input with the same linear map as the genes, or let [`make_input.py`](evaluation/analysis/scripts/make_input.py) do it from a small table of start times and levels.
- Knowledge file: write the input in the `TF` column: `U1<TAB>G3<TAB>?`. An input that has no line does not regulate (`0`); it cannot be in the `GENE` column. For a run without prior knowledge write `U1<TAB>G<i><TAB>?` for every gene.
- Output: `final_results.txt` has the lines `U1<TAB>G3<TAB>+<TAB>...`; the genes keep their numbers (`run.log` lists the inputs last).

**What makes an input identifiable.** The effect of the input is learnt from how the genes respond when it changes, so use at least two series in which the input has a different level or a different start time, and at least 8 time points.
An input that is the same in every series (for example one stimulus in a single time course) has the shape of the time index and cannot be told from the programme of the cell, and an input that is constant gives nothing.
`python3 evaluation/analysis/scripts/check_data.py DATA.txt --input U1` says so before the run. The shape of the input is your choice and the result depends on it: try a second shape
(`make_input.py ... --shape decay --halftime H`) and compare. Not supported with `-perturb` and the S-system model; `-time` works (the input is interpolated like the genes).

**Simulating a new condition** with the fitted model: `python3 evaluation/analysis/scripts/grema_simulate.py --runs OUTPUT_DIR --data NEW.txt --inputs U1 --score`
(`NEW.txt`: the initial values of the genes and the input time course of the new condition). A worked example is in [evaluation/analysis/examples/irma_input](evaluation/analysis/examples/irma_input/README.md).

## Models

| Model | Option | Executable | Notes |
|-------|--------|------------|-------|
| Hill function-based ODE | `-m HFODE` (default) | `EMA_HFODE/EMA_HFODE` | Regulations are determined from the sign of the Hill coefficients `n_ij`. |
| S-system | `-m s-system` | `EMA_SSYSTEM/EMA_ssystem` | Regulations are determined from the sign of the kinetic orders `g_ij`. The `h_ij` are fixed to 0 (the degradation term is a constant `beta`), and the number of regulators searched for each gene at the same time follows the rules of [Regulator slots](#regulator-slots-and-grema_slot_div). |

## Is my data suitable? (`evaluation/analysis/scripts/check_data.py`)

For what GREMA is for, on which data it worked and what the analyses did not support (signs on real data, prediction of new conditions), see [evaluation/analysis/GREMA_SCOPE.md](evaluation/analysis/GREMA_SCOPE.md).

Whether a regulation can be inferred depends more on the data than on the method. Before a run:

```shell
python3 evaluation/analysis/scripts/check_data.py input.txt
```

prints the size of the data and warns when: there are fewer than 3 series, fewer than 8 time points, or fewer than 30 samples (series x (points - 1)); the genes are strongly correlated (mean |correlation| >= 0.55, a shared driver);
or the series have the same time course (mean correlation of the same gene between two series >= 0.5: all experiments are one stimulus, as in the SOS data). The thresholds are rules of thumb from the data sets of this repository, not tests.

What the analyses of this repository (reports in [evaluation/analysis/](evaluation/analysis/README.md)) found:
- Data with **different perturbations** (a different TF induced in every experiment, as in the Hackett data) are the ones on which the scores of GREMA and dynGENIE3 come from the regulation. When all series are the same time course (SOS), the scores of both methods do **not** change when the genes of the experiments are shuffled
  (`evaluation/analysis/scripts/permute_replicates.py`: every gene takes its series from a random experiment; run the method on the shuffled data and compare): they come from the shared time course, so a high score there says little. Do this control on new data.
- The number of series matters most for the detection (simulations: AUROC 0.91 with 4 series, 0.82 with 1); few candidate regulators per gene (see [Regulator slots](#regulator-slots-and-grema_slot_div)) give fewer false regulations.
- The measured variable should be the activity of the regulator. If it is a promoter activity or if the regulator is changed after the translation (SOS: LexA is cleaved, its promoter activity rises while the protein falls), the signs can be wrong and the detection is weak.
- **Check the signs.** On simulated networks the signs found were right in 92-100% when the model is right, but on the real IRMA data (7 regulations with a known sign) only 25-50% of the signs of the found true regulations were right (the baseline "every regulation `+`" is right in 71%).
  A linear model has the same problem on this data (2-4 of 7 signs right), and simulations with a delay, an external input or a protein-level inhibition (all with Hill-type regulation) do not make the signs wrong, so it is not specific to the Hill function;
  the reason is not known (see [evaluation/analysis/SIGNS_REAL_DATA_REPORT.md](evaluation/analysis/SIGNS_REAL_DATA_REPORT.md)). Use the `REGULATORY` sign of a real data set only after a check (`evaluation/analysis/scripts/eval_signs_real.py`, `input/IRMA/IRMA_signs.tsv`).

## Run GREMA

### Quick test

Create a new output directory and run a short test with a small number of generations (`-g 100`):

```shell
mkdir -p output/test_run
perl GREMA_main.pl \
    -i input/Dream4_10_1_timeseries_expression.txt \
    -k input/insilico_size10_no_prior_knowledge.txt \
    -o output/test_run/ \
    -g 100 \
    -t 4
```

The progress is printed to the terminal. On a laptop, a 10-gene network with `-g 100` took about 1 minute with HFODE and about 3 minutes with the S-system model.

### Full run

Remove `-g 100` to use the default 1000 generations (the setting used for the results in `output/`). This takes much longer, and the running time grows quickly with the number of genes, so use as many threads as you have cores:

```shell
mkdir -p output/Dream4_10_1_new
perl GREMA_main.pl \
    -i input/Dream4_10_1_timeseries_expression.txt \
    -k input/insilico_size10_no_prior_knowledge.txt \
    -o output/Dream4_10_1_new/ \
    -t 10
```

To use the S-system model, add `-m s-system`.

The `output/Dream4_*` directories in this repository already contain the results of GREMA on the DREAM4 networks. (They were made before the bug fixes of 2026. The size-10 inputs are identical to the official DREAM4 data. The size-100 inputs of the networks 1, 2 and 4 were damaged (15, 1,133 and 2,200 values differed from the official files) and have been replaced by the official values; **the stored results `output/Dream4_100_{1,2,4}` were made with the damaged files and should not be cited**, see [evaluation/analysis/DREAM4_REPORT.md](evaluation/analysis/DREAM4_REPORT.md) and [evaluation/analysis/DREAM4_SIZE100_REPORT.md](evaluation/analysis/DREAM4_SIZE100_REPORT.md).) Choose a new output directory, otherwise GREMA stops with `This output folder already has the final_results.txt`.

## Results of GREMA

```shell
less -S output/test_run/final_results.txt
```

Example: [results of Dream4 size10 Network1](output/Dream4_10_1/final_results.txt)

| Column | Description |
|--------|-------------|
| `TF` | Regulator. |
| `GENE` | Target gene. |
| `REGULATORY` | `+` activation, `-` repression, `0` no regulation. The sign is the sign of the Hill coefficient; it was right in simulations but is not reliable on real data (IRMA: 25-50% right), see [Is my data suitable?](#is-my-data-suitable-experimentsscriptscheck_datapy). |
| `CONFIDENCE_LEVEL` | `1 / iteration`, where *iteration* is the round of GREMA in which the regulation was determined. `1.000` means it was determined in the first round (the most reliable), `0.500` in the second round, `0.333` in the third, and so on. Regulations given by the knowledge file have `1.000`. |
| `VOTE_SCORE` | A finer ranking score in [0, 1]: the fraction of the 30 runs (weighted by fitness) in which the regulation is used (`abs(parameter) > -min`), computed in the round in which the regulation was determined. It ignores the sign. Most `CONFIDENCE_LEVEL` values are `1.000`, so `VOTE_SCORE` can be used to rank the edges. Regulations given by the knowledge file have `1.000` (or `0.000` for `0`). |

The other files in the output directory:

- `G*.txt`: the parameters, fitness and correlation coefficient of the 30 runs of the evolutionary algorithm for each gene (from the final quantification step).
- `iga_results/<gene>_step<k>.txt`: the same 30 runs for every iteration `k` of GREMA (`G*.txt` is overwritten by each iteration, so it only holds the last one). One line per run, separated by spaces: `b`, `TransMax`, `n` of every candidate regulator, `k` of every candidate, `degrade`, further fields, the fitness (second last field) and one trailing field; a candidate that was not in the random subset of the run has `n = 0`. Set the environment variable `GREMA_KEEP_ITER=0` to switch this off. About 0.5 MB for 56 genes.
- `tmp/`: intermediate files, such as the knowledge of each round (`*_ForStep*.txt`), the configuration file of the solver (`*_config`) and the simulated profiles (`calprofile*`). GREMA runs the solver inside this directory, so nothing is written next to the input file or into the current directory.

## Evaluation of GREMA

All the analyses of GREMA (reports, scripts that make and score data, simulations, archived results) are collected in [evaluation/analysis](evaluation/analysis/README.md); the scoring of a result against a DREAM4-format gold standard is below.

Install [scikit-learn](https://scikit-learn.org/stable/install.html) for the evaluation script

### Mac OSX

```shell
pip3 install -U numpy scipy scikit-learn
```

### Linux

```shell
sudo apt-get install build-essential python3-dev python3-setuptools \
                     python3-numpy python3-scipy \
                     libatlas-dev libatlas3gf-base
sudo pip3 install -U scikit-learn
```

To check the usage of evaluation

```shell
python3 evaluation/dream4_evaluate.py --help
usage: Evaluation of GREMA performance. [-h] [-d DIRECTED] [-u UNDIRECTED] input
positional arguments:
  input                 Prediction file (final_results.txt) with path.

optional arguments:
  -h, --help            show this help message and exit
  -d DIRECTED, --directed DIRECTED
                        The gold-standard directed GRN file with path
  -u UNDIRECTED, --undirected UNDIRECTED
                        The gold-standard undirected GRN file with path
```

The AUCs are computed from the binary prediction by default. Use `--score confidence` (`CONFIDENCE_LEVEL` for a regulation, 0 otherwise) or `--score vote` (`VOTE_SCORE`) to rank the edges with a finer score; TP/TN/FP/FN stay binary.

GREMA can reconstruct the **directed GRNs**, so we can evaluate the results using **directed** or **undirected** gold standard GRNs. Here are two types of evaluating commands:

Run the evaluation script for **undirected** gold standard GRN.

```shell
python3 evaluation/dream4_evaluate.py \
    -u evaluation/gold_standards_undirected/10/DREAM4_GoldStandardUndirected_InSilico_Size10_1.tsv \
    output/Dream4_10_1/final_results.txt
==============================
Start evaluating the results of GREMA
Undirected golden file is: evaluation/gold_standards_undirected/10/DREAM4_GoldStandardUndirected_InSilico_Size10_1.tsv
Prediction file is output/Dream4_10_1/final_results.txt
loading gold file:evaluation/gold_standards_undirected/10/DREAM4_GoldStandardUndirected_InSilico_Size10_1.tsv
loading predict results:output/Dream4_10_1/final_results.txt
==============================
Performance of GREMA:
TP=11, TN=23, FP=9, FN=2
Sensitivity=0.846
Specificity=0.719
Accuracy=0.756
ROC AUC=0.782
PR AUC=0.720
==============================

```

Run the evaluation script for **directed** gold standard GRN.

```shell
python3 evaluation/dream4_evaluate.py \
  -d evaluation/gold_standards/10/DREAM4_GoldStandard_InSilico_Size10_1.tsv \
  output/Dream4_10_1/final_results.txt
==============================
Start evaluating the results of GREMA
Directed golden file is: evaluation/gold_standards/10/DREAM4_GoldStandard_InSilico_Size10_1.tsv
Prediction file is output/Dream4_10_1/final_results.txt
loading gold file:evaluation/gold_standards/10/DREAM4_GoldStandard_InSilico_Size10_1.tsv
loading predict results:output/Dream4_10_1/final_results.txt
==============================
Performance of GREMA:
TP=11, TN=57, FP=18, FN=4
Sensitivity=0.733
Specificity=0.760
Accuracy=0.756
ROC AUC=0.747
PR AUC=0.579
==============================
```

## Contact

- Shinn-Ying Ho: syho@nctu.edu.tw
- Ming-Ju Tsai: milutsai.bi98g@g2.nctu.edu.tw
- Jyun-Rong Wang: bengdex.bi99g@g2.nctu.edu.tw
