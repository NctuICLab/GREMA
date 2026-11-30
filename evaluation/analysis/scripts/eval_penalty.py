#!/usr/bin/env python3
"""Validation of -penalty (SPARSITY_PENALTY_DESIGN.md, section 5): DREAM4 size 10, the simulation where the model is right, IRMA.

usage: eval_penalty.py RUNS_ROOT [REPO_DIR]
RUNS_ROOT has dream4_size10/{runs,runs_slot2}/ (no penalty: net<n>_r<k>, net<n>_perm<p>; 2 slots: net<n>_s2_r<k>), sim_signed/{net<n>/,runs/net<n>_r<k>}, irma/predict/<on|off>_def_r<k>
and penalty/runs/{d4_net<n>_<bic|aic|none>_r<k>, d4_net<n>_bic_perm<p>, sim_net<n>_bic_r<k>, irma_<on|off>_bic_r<k>} (each with out/final_results.txt).
The layout of the archives works as well: sim_signed/ = the unpacked sign_simulation_results.tgz, irma_predict/ = irma_predict_results.tgz.
Prints the tables and the pass marks that were fixed before the runs.
"""
import sys, os, glob, collections
import numpy as np
from sklearn.metrics import roc_auc_score, average_precision_score

R = sys.argv[1]
REPO = sys.argv[2] if len(sys.argv) > 2 else os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..")


def final(path):
    r = {}
    for l in open(path):
        f = l.rstrip("\n").split("\t")
        if f[0] != "TF" and f[0] != f[1]:
            r[(f[0], f[1])] = (f[2], float(f[4]))
    return r


def ffiles(dirpattern):
    """final_results.txt of the run directories (in out/ as GREMA writes it, or directly in the directory as in some archives)"""
    return sorted(glob.glob(dirpattern + "/out/final_results.txt") + glob.glob(dirpattern + "/final_results.txt"))


def gold_file(path):
    g = {}
    for l in open(path):
        f = l.split()
        if len(f) >= 3 and f[0] != f[1]:
            g[(f[0], f[1])] = int(f[2])
    return g


def summarise(groups, genes):
    """groups: list of (gold, signs, [final files]) per network -> dict of means"""
    a = dict(auc=[], ap=[], tp=[], fp=[], nt=[], deg=collections.Counter(), zero_none=0, zero_n=0, sr=0, sc=0, runs=0)
    for gold, signs, files in groups:
        keys = list(gold); y = [gold[k] for k in keys]
        indeg = collections.Counter(k[1] for k in keys if gold[k])
        aucs, aps = [], []
        for fn in files:
            r = final(fn)
            v = [r[k][1] for k in keys]
            aucs.append(roc_auc_score(y, v)); aps.append(average_precision_score(y, v))
            called = [k for k in keys if r[k][0] in ("+", "-")]
            a["tp"].append(sum(gold[k] for k in called)); a["fp"].append(sum(1 - gold[k] for k in called)); a["nt"].append(sum(y))
            d = collections.Counter(k[1] for k in called)
            for g in genes:
                a["deg"][d[g]] += 1
                if indeg[g] == 0:
                    a["zero_n"] += 1; a["zero_none"] += int(d[g] == 0)
            for e, s in signs.items():
                if e in r and r[e][0] in ("+", "-"):
                    a["sc"] += 1; a["sr"] += int((r[e][0] == "+") == (s > 0))
            a["runs"] += 1
        if aucs:
            a["auc"].append(np.mean(aucs)); a["ap"].append(np.mean(aps))
    if not a["runs"]:
        return None
    tp, fp, nt = np.mean(a["tp"]), np.mean(a["fp"]), np.mean(a["nt"])
    a.update(TP=tp, FP=fp, NT=nt, P=tp / max(tp + fp, 1e-9), Rc=tp / nt, F1=2 * tp / max(2 * tp + fp + nt - tp, 1e-9), AUC=float(np.mean(a["auc"])), AP=float(np.mean(a["ap"])))
    return a


def show(lab, a):
    if a is None:
        print(f"  {lab:34s} no runs"); return
    print(f"  {lab:34s} runs {a['runs']:2d}  AUROC {a['AUC']:.3f}  AUPRC {a['AP']:.3f}  true {a['TP']:5.1f} of {a['NT']:.1f}  false {a['FP']:5.1f}  precision {a['P']:.2f}  recall {a['Rc']:.2f}  F1 {a['F1']:.2f}"
          f"  signs {a['sr']}/{a['sc']}  genes without a regulator left without one {a['zero_none']}/{a['zero_n']}  regulators per gene {dict(sorted(a['deg'].items()))}")


def mark(text, ok):
    print(f"    {'PASS' if ok else 'FAIL'}  {text}")


# ---------------- DREAM4 size 10
G10 = ["G%d" % i for i in range(1, 11)]
d4 = {}
calls_perm = {}
for mode, pat in (("no penalty, 3 slots", "dream4_size10/runs/net%d_r*"), ("no penalty, 2 slots", "dream4_size10/runs_slot2/net%d_s2_r*"), ("bic", "penalty/runs/d4_net%d_bic_r*"), ("aic", "penalty/runs/d4_net%d_aic_r*"),
                  ("no penalty, new solver", "penalty/runs/d4_net%d_none_r*")):
    groups = []
    for n in range(1, 6):
        gold = gold_file(f"{REPO}/evaluation/gold_standards/10/DREAM4_GoldStandard_InSilico_Size10_{n}.tsv")
        signs = {}
        sf = f"{REPO}/evaluation/gold_standards/10_signs_from_knockouts/DREAM4_Signs_InSilico_Size10_{n}.tsv"
        if os.path.exists(sf):
            for l in open(sf):
                f = l.split(); signs[(f[0], f[1])] = int(f[2])
        files = ffiles(f"{R}/{pat % n}")
        if files:
            groups.append((gold, signs, files))
    d4[mode] = summarise(groups, G10)
for mode, pat in (("no penalty", "dream4_size10/runs/net*_perm*"), ("bic", "penalty/runs/d4_net*_bic_perm*")):
    c = [sum(1 for s, _ in final(fn).values() if s in ("+", "-")) for fn in ffiles(f"{R}/{pat}")]
    calls_perm[mode] = (float(np.mean(c)) if c else float("nan"), len(c))
print("== DREAM4 size 10 (5 networks; AUROC / AUPRC of the vote score, mean of the networks)")
for mode in d4:
    show(mode, d4[mode])
for mode, (c, n) in calls_perm.items():
    print(f"  regulations called per run on experiment-permuted data, {mode}: {c:.1f}  ({n} runs)")
b, base = d4.get("bic"), d4.get("no penalty, 3 slots")
if b and base:
    print("  criteria for bic:")
    mark(f"F1 >= 0.51: {b['F1']:.2f}", b["F1"] >= 0.51 - 1e-9)
    mark(f"precision >= 0.43: {b['P']:.2f}", b["P"] >= 0.43 - 1e-9)
    mark(f"AUROC >= 0.70: {b['AUC']:.3f}", b["AUC"] >= 0.70)
    mark(f"AUPRC >= 0.41: {b['AP']:.3f}", b["AP"] >= 0.41)
    mark(f"at least half of the gene-runs without a regulator get none: {b['zero_none']} of {b['zero_n']}", b["zero_none"] >= 0.5 * b["zero_n"])
    real_calls = b["TP"] + b["FP"]
    mark(f"on permuted data fewer than a third of the regulations of the real data: {calls_perm['bic'][0]:.1f} against {real_calls:.1f}", calls_perm["bic"][0] < real_calls / 3)
n0 = d4.get("no penalty, new solver")
if n0 and base:
    print(f"  no penalty with the new solver ({n0['runs']} runs): AUROC {n0['AUC']:.3f} (the 15 runs of before: {base['AUC']:.3f}), regulators per gene {dict(sorted(n0['deg'].items()))}")

# ---------------- the simulation where the model is right
print("\n== simulation where the model is right (5 signed networks of 10 genes, 4 series of 20 points)")
sim = {}
for mode, pat in (("no penalty", "sim_signed/runs/net%d_r*"), ("bic", "penalty/runs/sim_net%d_bic_r*")):
    groups = []
    for n in range(1, 6):
        gold = gold_file(f"{R}/sim_signed/net{n}/gold.tsv")
        signs = {}
        for l in open(f"{R}/sim_signed/net{n}/signs.tsv"):
            f = l.split(); signs[(f[0], f[1])] = int(f[2])
        files = ffiles(f"{R}/{pat % n}")
        if files:
            groups.append((gold, signs, files))
    sim[mode] = summarise(groups, G10)
    show(mode, sim[mode])
b, base = sim.get("bic"), sim.get("no penalty")
if b and base:
    print("  criteria for bic:")
    mark(f"AUROC >= 0.88: {b['AUC']:.3f}", b["AUC"] >= 0.88)
    mark(f"true edges called >= 80%: {100 * b['Rc']:.0f}%", b["Rc"] >= 0.80)
    mark(f"signs right >= 95% of the called: {b['sr']}/{b['sc']}", b["sc"] > 0 and b["sr"] / b["sc"] >= 0.95)
    mark(f"fewer false regulations than without the penalty: {b['FP']:.1f} against {base['FP']:.1f}", b["FP"] < base["FP"])

# ---------------- IRMA (described only)
print("\n== IRMA (real data, 8 true edges of 20 pairs; described only)")
G5 = ["G%d" % i for i in range(1, 6)]
gold = gold_file(f"{REPO}/input/IRMA/IRMA_GoldStandard.tsv")
signs = {}
for l in open(f"{REPO}/input/IRMA/IRMA_signs.tsv"):
    f = l.split(); signs[(f[0], f[1])] = int(f[2])
for c in ("on", "off"):
    for mode, pat in (("no penalty", f"irma/predict/{c}_def_r*"), ("bic", f"penalty/runs/irma_{c}_bic_r*")):
        files = ffiles(f"{R}/{pat}") or ffiles(R + "/" + pat.replace("irma/predict", "irma_predict"))
        show(f"switch-{c}, {mode}", summarise([(gold, signs, files)], G5) if files else None)
