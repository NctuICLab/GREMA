#!/usr/bin/env python3
"""DREAM4 size 10: GREMA with 3 regulator slots per gene (default) against 2 slots (GREMA_SLOT_DIV=4).

usage: eval_dream4_slots.py RUNS_DIR [REPO_DIR]
RUNS_DIR has runs/net<n>_r<k>/out/final_results.txt (3 slots) and runs_slot2/net<n>_s2_r<k>/out/final_results.txt (2 slots).
Per setting, over the 5 networks: AUROC / AUPRC of the vote score (mean of the runs of a network, then mean of the networks) and of the vote pooled over the runs of a network;
true and false regulations called per run, precision and recall of the called regulations; regulators called per gene; the signs of the called signed true edges
(evaluation/gold_standards/10_signs_from_knockouts/). Paired difference of the settings over the networks.
"""
import sys, os, glob, collections
import numpy as np
from sklearn.metrics import roc_auc_score, average_precision_score

D = sys.argv[1]
REPO = sys.argv[2] if len(sys.argv) > 2 else os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..")
SETS = [("3 slots (default)", "runs/net%d_r*"), ("2 slots (GREMA_SLOT_DIV=4)", "runs_slot2/net%d_s2_r*")]


def final(path):
    r = {}
    for l in open(path):
        f = l.rstrip("\n").split("\t")
        if f[0] != "TF":
            r[(f[0], f[1])] = (f[2], float(f[4]))
    return r


res = {}
for lab, pat in SETS:
    a = dict(auc=[], ap=[], pauc=[], pap=[], tp=[], fp=[], ntrue=[], deg=collections.Counter(), sr=0, sc=0, nruns=0)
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
                f = l.split()
                signs[(f[0], f[1])] = int(f[2])
        keys = list(gold); y = [gold[k] for k in keys]
        files = sorted(glob.glob(f"{D}/{pat % n}/out/final_results.txt"))
        aucs, aps, votes = [], [], []
        for fn in files:
            r = final(fn)
            v = [r[k][1] for k in keys]
            aucs.append(roc_auc_score(y, v)); aps.append(average_precision_score(y, v)); votes.append(v)
            a["tp"].append(sum(1 for k in keys if gold[k] and r[k][0] in "+-" and r[k][0] != "0"))
            a["fp"].append(sum(1 for k in keys if not gold[k] and r[k][0] != "0"))
            a["ntrue"].append(sum(y))
            deg = collections.Counter(k[1] for k in keys if r[k][0] != "0")
            for g in range(1, 11):
                a["deg"][deg["G%d" % g]] += 1
            for e, s in signs.items():
                if r[e][0] in ("+", "-"):
                    a["sc"] += 1; a["sr"] += int((r[e][0] == "+") == (s > 0))
            a["nruns"] += 1
        a["auc"].append(np.mean(aucs)); a["ap"].append(np.mean(aps))
        pv = np.mean(votes, axis=0)
        a["pauc"].append(roc_auc_score(y, pv)); a["pap"].append(average_precision_score(y, pv))
    res[lab] = a
    tp, fp, nt = np.mean(a["tp"]), np.mean(a["fp"]), np.mean(a["ntrue"])
    print(f"{lab}  ({a['nruns']} runs)")
    print(f"  vote, mean of the runs:   AUROC {np.mean(a['auc']):.3f}  AUPRC {np.mean(a['ap']):.3f}     per network AUROC: {' '.join('%.3f' % x for x in a['auc'])}")
    print(f"  vote pooled over 3 runs:  AUROC {np.mean(a['pauc']):.3f}  AUPRC {np.mean(a['pap']):.3f}")
    print(f"  called per run: {tp:.1f} of {nt:.1f} true edges (recall {tp / nt:.2f}), {fp:.1f} false (precision {tp / (tp + fp):.2f})")
    print(f"  regulators called per gene: {dict(sorted(a['deg'].items()))}")
    print(f"  signs of the called signed true edges: {a['sr']} of {a['sc']} right")
x, z = res[SETS[0][0]], res[SETS[1][0]]
for key, name in (("auc", "AUROC"), ("ap", "AUPRC"), ("pauc", "AUROC pooled"), ("pap", "AUPRC pooled")):
    d = np.array(z[key]) - np.array(x[key])
    print(f"2 slots minus 3 slots, {name}: {d.mean():+.3f} +- {d.std(ddof=1) / np.sqrt(len(d)):.3f} (s.e. over the 5 networks; higher in {int((d > 0).sum())} of 5)")
