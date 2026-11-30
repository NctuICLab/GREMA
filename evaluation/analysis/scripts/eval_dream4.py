#!/usr/bin/env python3
"""DREAM4 in silico size 10, networks 1-5: GREMA against dynGENIE3, a correlation and the experiment-permutation control.

usage: eval_dream4.py RUNS_DIR [REPO_DIR]
RUNS_DIR has runs/net<n>_r<k>/out/final_results.txt (GREMA), runs/net<n>_perm<p>/out/final_results.txt (GREMA on experiment-permuted data),
dyn_rf/net<n>/seed<s>/final_results.txt, dyn_et/..., dyn_rf_perm/net<n>_perm<p>/seed0/final_results.txt (dyngenie3_runner.py).
Gold standard: evaluation/gold_standards/10/DREAM4_GoldStandard_InSilico_Size10_<n>.tsv (directed, 90 non-self pairs).
Per network and as the mean over the 5 networks: AUROC / AUPRC of
  GREMA vote, GREMA conf (mean over the runs of the per-run score), GREMA vote pooled (the mean vote of the runs),
  dynGENIE3 RF / ET (mean over the seeds), |Pearson| of the two profiles (all series joined; symmetric), random AUPRC (the share of true edges),
  the permuted controls, and the stored result of the repository (output/Dream4_10_<n>/final_results.txt, made before the bug fixes) for reference.
Also: of the true edges that GREMA calls (+ or -), how many (no signs are in this gold standard, so only the number called).
"""
import sys, os, glob
import numpy as np
from sklearn.metrics import roc_auc_score, average_precision_score

D = sys.argv[1]
REPO = sys.argv[2] if len(sys.argv) > 2 else os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..")


def final(path):
    r = {}
    for l in open(path):
        f = l.rstrip("\n").split("\t")
        if f[0] != "TF" and len(f) >= 4:   # the stored results of the repository have no VOTE_SCORE column
            r[(f[0], f[1])] = (f[2], float(f[3]), float(f[4]) if len(f) > 4 else float("nan"))
    return r


def sc(y, s):
    return roc_auc_score(y, s), average_precision_score(y, s)


def group(files, keys, y, which):
    out = []
    for fn in files:
        r = final(fn)
        if which == "vote":
            s = [r[k][2] for k in keys]
        else:
            s = [r[k][1] if r[k][0] != "0" else 0.0 for k in keys]
        out.append(sc(y, s))
    return np.mean(out, axis=0) if out else (np.nan, np.nan)


rows = {}
called = []
for n in range(1, 6):
    gold = {}
    for l in open(f"{REPO}/evaluation/gold_standards/10/DREAM4_GoldStandard_InSilico_Size10_{n}.tsv"):
        f = l.split()
        if f[0] != f[1]:
            gold[(f[0], f[1])] = int(f[2])
    keys = list(gold); y = [gold[k] for k in keys]
    expr = {}
    for l in open(f"{REPO}/input/Dream4_10_{n}_timeseries_expression.txt"):
        f = l.rstrip("\n").split("\t")
        if len(f) > 3 and f[0].startswith("rep"):
            expr.setdefault(f[1], []).extend(float(x) for x in f[2:])
    g = sorted(glob.glob(f"{D}/runs/net{n}_r*/out/final_results.txt"))
    gp = sorted(glob.glob(f"{D}/runs/net{n}_perm*/out/final_results.txt"))
    r = {"true edges": (sum(y), len(y))}
    r["GREMA vote"] = group(g, keys, y, "vote"); r["GREMA conf"] = group(g, keys, y, "conf")
    if g:
        pooled = np.mean([[final(fn)[k][2] for k in keys] for fn in g], axis=0)
        r["GREMA vote pooled"] = sc(y, pooled)
        for fn in g:
            fr = final(fn)
            called.append((sum(1 for k in keys if gold[k] and fr[k][0] in "+-" and fr[k][0] != "0"), sum(y), sum(1 for k in keys if not gold[k] and fr[k][0] != "0")))
    r["GREMA vote, permuted"] = group(gp, keys, y, "vote")
    for lab, pat in (("dynGENIE3 RF", f"{D}/dyn_rf/net{n}/seed*/final_results.txt"), ("dynGENIE3 ET", f"{D}/dyn_et/net{n}/seed*/final_results.txt"), ("dynGENIE3 RF, permuted", f"{D}/dyn_rf_perm/net{n}_perm*/seed*/final_results.txt")):
        r[lab] = group(sorted(glob.glob(pat)), keys, y, "vote")
    r["|Pearson|"] = sc(y, [abs(np.corrcoef(expr[a], expr[b])[0, 1]) for a, b in keys])
    old = f"{REPO}/output/Dream4_10_{n}/final_results.txt"
    if os.path.exists(old):
        fo = final(old)
        if all(k in fo for k in keys):
            r["stored result of the repository (conf)"] = sc(y, [fo[k][1] if fo[k][0] != "0" else 0.0 for k in keys])
    rows[n] = r
labs = ["GREMA vote", "GREMA vote pooled", "GREMA conf", "dynGENIE3 RF", "dynGENIE3 ET", "|Pearson|", "GREMA vote, permuted", "dynGENIE3 RF, permuted", "stored result of the repository (conf)"]
print("AUROC / AUPRC; random AUROC 0.5, random AUPRC = the share of true edges")
print("%-40s %s   mean" % ("", "   ".join("net %d      " % n for n in range(1, 6))))
print("%-40s %s" % ("true edges of 90 pairs", "   ".join("%-11d" % rows[n]["true edges"][0] for n in range(1, 6))) + "   random AUPRC %.3f" % np.mean([rows[n]["true edges"][0] / 90 for n in range(1, 6)]))
for lab in labs:
    v = [rows[n].get(lab, (np.nan, np.nan)) for n in range(1, 6)]
    if all(np.isnan(x[0]) for x in v):
        continue
    print("%-40s %s   %.3f / %.3f" % (lab, "   ".join("%.3f/%.3f" % tuple(x) for x in v), np.nanmean([x[0] for x in v]), np.nanmean([x[1] for x in v])))
if called:
    c = np.array(called)
    print("\nGREMA per run (mean over the %d runs): true edges called %.1f of %.1f, false regulations called %.1f" % (len(c), c[:, 0].mean(), c[:, 1].mean(), c[:, 2].mean()))
d = [rows[n]["GREMA vote"][0] - rows[n]["dynGENIE3 RF"][0] for n in range(1, 6) if not np.isnan(rows[n]["GREMA vote"][0]) and not np.isnan(rows[n]["dynGENIE3 RF"][0])]
if len(d) > 1:
    print("paired over the networks, GREMA vote minus dynGENIE3 RF: %+.3f +- %.3f (s.e.), GREMA higher in %d of %d" % (np.mean(d), np.std(d, ddof=1) / np.sqrt(len(d)), sum(x > 0 for x in d), len(d)))
d = [rows[n]["GREMA vote"][0] - rows[n]["dynGENIE3 ET"][0] for n in range(1, 6) if not np.isnan(rows[n]["GREMA vote"][0]) and not np.isnan(rows[n]["dynGENIE3 ET"][0])]
if len(d) > 1:
    print("paired over the networks, GREMA vote minus dynGENIE3 ET: %+.3f +- %.3f (s.e.), GREMA higher in %d of %d" % (np.mean(d), np.std(d, ddof=1) / np.sqrt(len(d)), sum(x > 0 for x in d), len(d)))
