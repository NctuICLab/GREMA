#!/usr/bin/env python3
"""DREAM4 size 10: the conditional permutation test for every called regulation (fits of dream4_perreg_fit.py) against the gold standard.

usage: eval_dream4_perreg.py FITS.tsv RUNS_DIR [REPO_DIR]
FITS.tsv  run, gene, regulator ('-' = the real data), k, best fitness
Rule (DREAM4_REPORT.md, section 8, fixed before the fits): the regulation j -> i called in a run is kept when the fit of gene i with the real data is better (lower fitness)
than all 10 fits in which the series of j are exchanged between the experiments.
Prints: called true and false regulations kept; per run true / false / precision / recall / F1 before and after; the AUROC of z = (mean F_k - F_real) / sd F_k for true against false
among the called regulations; regulators per gene after; what stays for the genes without a regulator; the kind of the kept false regulations.
"""
import sys, os, glob, collections
import numpy as np
from sklearn.metrics import roc_auc_score

fits, D = sys.argv[1], sys.argv[2]
REPO = sys.argv[3] if len(sys.argv) > 3 else os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..")
real, perm = {}, collections.defaultdict(list)
for l in open(fits):
    f = l.rstrip("\n").split("\t")
    if len(f) != 5 or f[4] in ("", "None"):
        continue
    if f[2] == "-":
        real[(f[0], f[1])] = float(f[4])
    else:
        perm[(f[0], f[1], f[2])].append(float(f[4]))

golds = {}
for n in range(1, 6):
    g = {}
    for l in open(f"{REPO}/evaluation/gold_standards/10/DREAM4_GoldStandard_InSilico_Size10_{n}.tsv"):
        f = l.split()
        if f[0] != f[1]:
            g[(f[0], f[1])] = int(f[2])
    golds[n] = g


def kind(g, j, i):
    edges = {e for e, v in g.items() if v}
    if (i, j) in edges:
        return "reverse of a true edge"
    adj = collections.defaultdict(list)
    for a, b in edges:
        adj[a].append(b)
    seen, stack = set(), [j]
    while stack:
        u = stack.pop()
        for v in adj[u]:
            if v not in seen:
                seen.add(v); stack.append(v)
    if i in seen:
        return "a directed path from the regulator to the gene"
    if any((c, j) in edges and (c, i) in edges for c in {a for a, _ in edges}):
        return "both are targets of a common regulator"
    return "none of these"


y, z, keepv = [], [], []
per = collections.defaultdict(lambda: dict(tp0=0, fp0=0, tp1=0, fp1=0))
deg1 = collections.Counter(); zero1 = zero0 = nzero = 0
kinds_kept, kinds_all = collections.Counter(), collections.Counter()
incomplete = 0
runs = sorted({r for r, _ in real})
for run in runs:
    n = int(run[3]); g = golds[n]
    indeg = collections.Counter(b for (a, b), v in g.items() if v)
    d = collections.Counter()
    called = collections.defaultdict(list)
    for l in open(f"{D}/runs/{run}/out/final_results.txt"):
        f = l.rstrip("\n").split("\t")
        if f[0] != "TF" and f[0] != f[1] and f[2] in ("+", "-"):
            called[f[1]].append(f[0])
    for i, rl in called.items():
        for j in rl:
            fk = perm.get((run, i, j), [])
            if len(fk) < 10 or (run, i) not in real:
                incomplete += 1
                continue
            fr = real[(run, i)]; fk = np.array(fk)
            keep = fr < fk.min()
            t = g[(j, i)]
            y.append(t); z.append((fk.mean() - fr) / max(fk.std(), 1e-12)); keepv.append(int(keep))
            p = per[run]
            p["tp0" if t else "fp0"] += 1
            if keep:
                p["tp1" if t else "fp1"] += 1; d[i] += 1
            if not t:
                kd = kind(g, j, i); kinds_all[kd] += 1
                if keep:
                    kinds_kept[kd] += 1
    for q in range(1, 11):
        gi = f"G{q}"
        deg1[d[gi]] += 1
        if indeg[gi] == 0:
            nzero += 1; zero0 += len(called.get(gi, [])); zero1 += d[gi]
y, z, keepv = np.array(y), np.array(z), np.array(keepv)
print(f"runs {len(runs)}, called regulations tested {len(y)} (true {int(y.sum())}, false {int((1 - y).sum())}); incomplete {incomplete}")
print(f"kept: {int(keepv[y == 1].sum())} of {int(y.sum())} true ({keepv[y == 1].mean():.2f}), {int(keepv[y == 0].sum())} of {int((1 - y).sum())} false ({keepv[y == 0].mean():.2f})")
print(f"AUROC of z for true against false among the called regulations: {roc_auc_score(y, z):.3f}  (median z: true {np.median(z[y == 1]):.2f}, false {np.median(z[y == 0]):.2f})")
nt = np.mean([sum(golds[int(r[3])].values()) for r in runs])
m = lambda k: float(np.mean([per[r][k] for r in runs]))
for name, a, b in (("all called regulations", "tp0", "fp0"), ("kept by the test", "tp1", "fp1")):
    tp, fp = m(a), m(b)
    print(f"  {name:26s} true {tp:5.1f}  false {fp:5.1f}  precision {tp / max(tp + fp, 1e-9):.2f}  recall {tp / nt:.2f}  F1 {2 * tp / max(2 * tp + fp + nt - tp, 1e-9):.2f}")
print(f"regulators per gene after the test: {dict(sorted(deg1.items()))}")
print(f"genes without a regulator in the gold standard ({nzero} gene-runs): regulations called {zero0}, kept {zero1}")
print("false regulations by kind: kept / called")
for kd in ("reverse of a true edge", "a directed path from the regulator to the gene", "both are targets of a common regulator", "none of these"):
    print(f"  {kd:48s} {kinds_kept[kd]:4d} / {kinds_all[kd]:4d}" + (f"  ({kinds_kept[kd] / kinds_all[kd]:.2f})" if kinds_all[kd] else ""))
