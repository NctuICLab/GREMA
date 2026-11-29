#!/usr/bin/env python3
"""DREAM4 size 10: keep a called regulation only when its vote score is above the 95th percentile of the vote scores of the experiment-permuted runs (no gold standard in the rule).

usage: eval_dream4_null.py RUNS_DIR [REPO_DIR]
RUNS_DIR has runs/net<n>_r<k>/out/final_results.txt (real data, 3 slots) and runs/net<n>_perm<1-10>/out/final_results.txt (experiment-permuted data, the same settings).
Rule (DREAM4_REPORT.md, section 6, fixed before the control runs): threshold of a network = the 95th percentile of the VOTE_SCORE of the 90 non-self pairs over its 10 permuted runs;
a regulation called (+ or -) in a real run is kept when its VOTE_SCORE is above the threshold.
Prints per network the threshold and the number of null values, and over the 15 real runs: true and false regulations per run, precision and recall before and after,
the regulators per gene after, the regulations that stay for the genes without a regulator, and the signs of the kept signed true edges.
"""
import sys, os, glob, collections
import numpy as np

D = sys.argv[1]
REPO = sys.argv[2] if len(sys.argv) > 2 else os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..")
Q = 95


def final(path):
    r = {}
    for l in open(path):
        f = l.rstrip("\n").split("\t")
        if f[0] != "TF" and f[0] != f[1]:
            r[(f[0], f[1])] = (f[2], float(f[4]))
    return r


tot = {k: [] for k in ("tp0", "fp0", "tp1", "fp1", "nt")}
deg0, deg1 = collections.Counter(), collections.Counter()
zero0 = zero1 = nzero = 0
sr = sc = 0
print("network: threshold (95th percentile of the null), null values, share of the null above 0")
for n in range(1, 6):
    gold = {}
    for l in open(f"{REPO}/evaluation/gold_standards/10/DREAM4_GoldStandard_InSilico_Size10_{n}.tsv"):
        f = l.split()
        if f[0] != f[1]:
            gold[(f[0], f[1])] = int(f[2])
    signs = {}
    sf = f"{REPO}/evaluation/gold_standards/10_signs_from_knockouts/DREAM4_Signs_InSilico_Size10_{n}.tsv"
    if os.path.exists(sf):
        for l in open(sf):
            f = l.split(); signs[(f[0], f[1])] = int(f[2])
    null = []
    pf = sorted(glob.glob(f"{D}/runs/net{n}_perm*/out/final_results.txt"))
    for fn in pf:
        null += [v for _, v in final(fn).values()]
    null = np.array(null)
    thr = float(np.percentile(null, Q))
    print(f"  {n}: {thr:.3f}   ({len(null)} values from {len(pf)} permuted runs; {100.0 * (null > 0).mean():.0f}% above 0, median {np.median(null):.3f})")
    indeg = collections.Counter(g for (t, g), v in gold.items() if v)
    for fn in sorted(glob.glob(f"{D}/runs/net{n}_r*/out/final_results.txt")):
        r = final(fn)
        called = {k for k, (s, v) in r.items() if s in ("+", "-")}
        kept = {k for k in called if r[k][1] > thr}
        tot["tp0"].append(sum(gold[k] for k in called)); tot["fp0"].append(sum(1 - gold[k] for k in called))
        tot["tp1"].append(sum(gold[k] for k in kept)); tot["fp1"].append(sum(1 - gold[k] for k in kept))
        tot["nt"].append(sum(gold.values()))
        d0 = collections.Counter(k[1] for k in called); d1 = collections.Counter(k[1] for k in kept)
        for g in ["G%d" % i for i in range(1, 11)]:
            deg0[d0[g]] += 1; deg1[d1[g]] += 1
            if indeg[g] == 0:
                nzero += 1; zero0 += d0[g]; zero1 += d1[g]
        for e, s in signs.items():
            if e in kept:
                sc += 1; sr += int((r[e][0] == "+") == (s > 0))
m = {k: float(np.mean(v)) for k, v in tot.items()}
print(f"\nover the {len(tot['nt'])} real runs (3 slots), per run, {m['nt']:.1f} true edges:")
for lab, tp, fp in (("all called regulations", m["tp0"], m["fp0"]), ("kept (vote above the threshold)", m["tp1"], m["fp1"])):
    print(f"  {lab:32s} true {tp:5.1f}  false {fp:5.1f}  precision {tp / max(tp + fp, 1e-9):.2f}  recall {tp / m['nt']:.2f}  F1 {2 * tp / max(2 * tp + fp + (m['nt'] - tp), 1e-9):.2f}")
print(f"regulators per gene, all called: {dict(sorted(deg0.items()))}")
print(f"regulators per gene, kept:       {dict(sorted(deg1.items()))}")
print(f"genes without a regulator in the gold standard ({nzero} gene-runs): regulations called {zero0}, kept {zero1}")
print(f"signs of the kept signed true edges: {sr} of {sc} right")
