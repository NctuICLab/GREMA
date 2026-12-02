#!/usr/bin/env python3
"""DREAM4 size 100: all genes as candidate regulators against a list of regulators, GREMA (-penalty bic) and dynGENIE3.

usage: eval_dream4_size100.py RUNS_DIR [REPO_DIR]
RUNS_DIR has know/list_<n>.txt (knowledge with the listed regulators), runs/net<n>_<list|all>/out/final_results.txt (GREMA) and dyn_<RF|ET>_<all|list>/net<n>/seed<s>/final_results.txt
(the archive holds one file per network with the mean score of the 5 seeds, which gives the same numbers).
The list of a network = the genes that regulate at least one gene in its gold standard (taken from the answer: an upper bound of what a list can give).
Scores (rules of DREAM4_SIZE100_REPORT.md): AUROC / AUPRC of the vote score over all 9,900 non-self pairs (a pair that a method did not score has 0), and over the pairs whose
regulator is on the list (the same pairs for both settings); for GREMA the called regulations (true, false, precision, recall), the regulators per gene, and the run time.
"""
import sys, os, glob, collections
import numpy as np
from sklearn.metrics import roc_auc_score, average_precision_score

D = sys.argv[1]
REPO = sys.argv[2] if len(sys.argv) > 2 else os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..")


def final(path):
    r = {}
    for l in open(path):
        f = l.rstrip("\n").split("\t")
        if f[0] != "TF" and f[0] != f[1]:
            r[(f[0], f[1])] = (f[2], float(f[4]))
    return r


def scores(y, v):
    return roc_auc_score(y, v), average_precision_score(y, v)


rows = collections.defaultdict(dict)
lists = collections.defaultdict(dict)
for n in range(1, 6):
    gold = {}
    for l in open(f"{REPO}/evaluation/gold_standards/100/DREAM4_GoldStandard_InSilico_Size100_{n}.tsv"):
        f = l.split()
        if f[0] != f[1]:
            gold[(f[0], f[1])] = int(f[2])
    tfs = {l.split("\t")[0] for l in open(f"{D}/know/list_{n}.txt") if l.rstrip("\n").endswith("\t?")}
    keys = list(gold); y = np.array([gold[k] for k in keys])
    sub = np.array([k[0] in tfs for k in keys])
    rows[n]["info"] = (int(y.sum()), len(tfs), int(sub.sum()))
    for cand in ("list", "all"):
        fn = f"{D}/runs/net{n}_{cand}/out/final_results.txt"
        if os.path.exists(fn):
            r = final(fn)
            v = np.array([r.get(k, ("0", 0.0))[1] for k in keys])
            rows[n][f"GREMA bic, {cand}"] = scores(y, v) + scores(y[sub], v[sub])
            called = [k for k in keys if r.get(k, ("0", 0))[0] in ("+", "-")]
            tp = sum(gold[k] for k in called); fp = len(called) - tp
            deg = collections.Counter(k[1] for k in called)
            dist = collections.Counter(deg["G%d" % i] for i in range(1, 101))
            rd = f"{D}/runs/net{n}_{cand}"
            if os.path.exists(f"{rd}/hours.txt"):          # the archive stores the run time
                hours = float(open(f"{rd}/hours.txt").read())
            elif os.path.isdir(f"{rd}/work"):
                hours = (os.path.getmtime(fn) - os.stat(f"{rd}/work").st_mtime) / 3600
            else:
                hours = float("nan")
            lists[n][cand] = (tp, fp, int(y.sum()), dict(sorted(dist.items())), hours)
        for tree in ("RF", "ET"):
            fs = sorted(glob.glob(f"{D}/dyn_{tree}_{cand}/net{n}/seed*/final_results.txt"))
            if fs:
                V = np.mean([[r.get(k, ("0", 0.0))[1] for k in keys] for r in (final(f) for f in fs)], axis=0)
                rows[n][f"dynGENIE3 {tree}, {cand}"] = scores(y, V) + scores(y[sub], V[sub])

labs = ["GREMA bic, all", "GREMA bic, list", "dynGENIE3 RF, all", "dynGENIE3 RF, list", "dynGENIE3 ET, all", "dynGENIE3 ET, list"]
print("network: true edges of 9,900 pairs, regulators on the list, pairs of the listed regulators")
for n in range(1, 6):
    print(f"  {n}: {rows[n]['info'][0]}, {rows[n]['info'][1]}, {rows[n]['info'][2]}   random AUPRC all pairs {rows[n]['info'][0] / 9900:.3f}, listed pairs {rows[n]['info'][0] / rows[n]['info'][2]:.3f}")
for title, i, j in (("all 9,900 pairs", 0, 1), ("the pairs of the listed regulators only", 2, 3)):
    print(f"\nAUROC / AUPRC, {title}")
    print("%-22s %s   mean(nets with GREMA)  mean(all nets)" % ("", "  ".join("net %d       " % n for n in range(1, 6))))
    for lab in labs:
        cells, a3, a5 = [], [], []
        for n in range(1, 6):
            if lab in rows[n]:
                s = rows[n][lab]; cells.append("%.3f/%.3f" % (s[i], s[j])); a5.append((s[i], s[j]))
                if n <= 3:
                    a3.append((s[i], s[j]))
            else:
                cells.append("     -     ")
        m3 = "%.3f/%.3f" % tuple(np.mean(a3, axis=0)) if a3 else "-"
        m5 = "%.3f/%.3f" % tuple(np.mean(a5, axis=0)) if len(a5) == 5 else "-"
        print("%-22s %s   %s            %s" % (lab, "  ".join(cells), m3, m5))
print("\nGREMA, the called regulations")
for n in sorted(lists):
    for cand in ("all", "list"):
        if cand in lists[n]:
            tp, fp, nt, dist, h = lists[n][cand]
            print(f"  net {n} {cand:4s}: true {tp:3d} of {nt}, false {fp:3d}, precision {tp / max(tp + fp, 1):.2f}, recall {tp / nt:.2f}, F1 {2 * tp / max(2 * tp + fp + nt - tp, 1):.2f}; regulators per gene {dist}; run time {h:.1f} h")
