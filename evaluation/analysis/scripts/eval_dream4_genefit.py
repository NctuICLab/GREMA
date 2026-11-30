#!/usr/bin/env python3
"""DREAM4 size 10: does a gene have any regulator? The fit of the gene on the real data against its fit on experiment-permuted data (offline, from the result files).

usage: eval_dream4_genefit.py RUNS_DIR [REPO_DIR]
RUNS_DIR has runs/net<n>_r<k>/out/G<i>.txt (real data) and runs/net<n>_perm<1-10>/out/G<i>.txt (experiment-permuted data, the same settings).
Rule (DREAM4_REPORT.md, section 7, fixed before the computation): F = the lowest fitness of the 30 GA runs of the gene (the column before the last of G<i>.txt);
the gene has a regulator in a real run when F is lower than all 10 values of the same gene in the permuted runs; otherwise its called regulations are dropped.
Prints: sensitivity and specificity for the label "the gene has at least one regulator in the gold standard", the AUROC of z = (mean of the null - F) / sd of the null,
the true and false regulations per run before and after, and the calibration (each permuted run against the other 9).
"""
import sys, os, glob, math
import numpy as np
from sklearn.metrics import roc_auc_score

D = sys.argv[1]
REPO = sys.argv[2] if len(sys.argv) > 2 else os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..")
G = 10


def best_fit(rundir, i):
    best = None
    for l in open(f"{rundir}/out/G{i}.txt"):
        f = l.split()
        if len(f) < 4:
            continue
        v = float(f[-2])
        if math.isfinite(v) and (best is None or v < best):
            best = v
    return best


def final(path):
    r = {}
    for l in open(path):
        f = l.rstrip("\n").split("\t")
        if f[0] != "TF" and f[0] != f[1]:
            r[(f[0], f[1])] = f[2]
    return r


lab, flag, z = [], [], []
tp0, fp0, tp1, fp1, nt = [], [], [], [], []
cal = []
for n in range(1, 6):
    gold = {}
    for l in open(f"{REPO}/evaluation/gold_standards/10/DREAM4_GoldStandard_InSilico_Size10_{n}.tsv"):
        f = l.split()
        if f[0] != f[1]:
            gold[(f[0], f[1])] = int(f[2])
    has = {i: any(v and g == f"G{i}" for (t, g), v in gold.items()) for i in range(1, G + 1)}
    perms = sorted(glob.glob(f"{D}/runs/net{n}_perm*"))
    null = {i: np.array([best_fit(p, i) for p in perms]) for i in range(1, G + 1)}
    for i in range(1, G + 1):                       # calibration: each permuted run against the others
        for k in range(len(perms)):
            others = np.delete(null[i], k)
            cal.append(int(null[i][k] < others.min()))
    for rd in sorted(glob.glob(f"{D}/runs/net{n}_r*")):
        r = final(f"{rd}/out/final_results.txt")
        keep = {}
        for i in range(1, G + 1):
            F = best_fit(rd, i)
            keep[i] = F < null[i].min()
            lab.append(int(has[i])); flag.append(int(keep[i])); z.append((null[i].mean() - F) / max(null[i].std(), 1e-12))
        called = [k for k, s in r.items() if s in ("+", "-")]
        kept = [k for k in called if keep[int(k[1][1:])]]
        tp0.append(sum(gold[k] for k in called)); fp0.append(sum(1 - gold[k] for k in called))
        tp1.append(sum(gold[k] for k in kept)); fp1.append(sum(1 - gold[k] for k in kept)); nt.append(sum(gold.values()))
lab, flag, z = np.array(lab), np.array(flag), np.array(z)
print(f"gene-runs {len(lab)}: {int(lab.sum())} of genes with a regulator, {int((1 - lab).sum())} of genes without")
print(f"flagged 'has a regulator': {int(flag[lab == 1].sum())} of {int(lab.sum())} with a regulator (sensitivity {flag[lab == 1].mean():.2f}), "
      f"{int(flag[lab == 0].sum())} of {int((1 - lab).sum())} without (specificity {1 - flag[lab == 0].mean():.2f})")
print(f"AUROC of z for 'has a regulator': {roc_auc_score(lab, z):.3f}   (z: with a regulator median {np.median(z[lab == 1]):.2f}, without {np.median(z[lab == 0]):.2f})")
print(f"calibration without the gold standard (each permuted run against the other 9): {100.0 * np.mean(cal):.1f}% of {len(cal)} genes flagged (expected 10%)")
m = lambda a: float(np.mean(a))
for name, tp, fp in (("all called regulations", m(tp0), m(fp0)), ("after dropping the genes not flagged", m(tp1), m(fp1))):
    print(f"  {name:38s} true {tp:5.1f}  false {fp:5.1f}  precision {tp / max(tp + fp, 1e-9):.2f}  recall {tp / m(nt):.2f}  F1 {2 * tp / max(2 * tp + fp + m(nt) - tp, 1e-9):.2f}")
