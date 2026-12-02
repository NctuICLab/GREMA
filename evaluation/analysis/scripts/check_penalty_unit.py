#!/usr/bin/env python3
"""Unit check of -penalty with a known answer: a gene that no gene regulates, and a gene with one regulator.

usage: check_penalty_unit.py GREMA_DIR [--runs 3]
Data (made here, 4 series of 20 points, 4 genes, 3% noise, Euler step 1 like the solver):
  G1, G2  not regulated: dx = c - d x from random initial values (G2 is only a distractor)
  G3      activated by G1:  dx = TransMax / (1 + (k / x1)^n) + b - d x3
  G4      not regulated
GREMA (no prior knowledge, -f 1 -g 300) is run with -penalty none, bic and aic. Printed for every run: the regulators called for G1 (expected with a penalty: none),
G3 (expected: G1) and G4 (expected: none). Without a penalty every gene gets at least one regulator, because the empty model does not exist.
"""
import sys, os, subprocess, tempfile, shutil
import numpy as np

grema = os.path.abspath(sys.argv[1])
nruns = int(sys.argv[sys.argv.index("--runs") + 1]) if "--runs" in sys.argv else 3
rng = np.random.default_rng(7)
S, T, N = 4, 20, 4
c = np.array([0.12, 0.20, 0.0, 0.15]); d = np.array([0.30, 0.25, 0.35, 0.40])
series = []
for s in range(S):
    X = np.zeros((N, T)); X[:, 0] = rng.uniform(0.05, 0.9, N)
    for t in range(T - 1):
        x = X[:, t]
        prod = c - d * x
        prod[2] = 0.9 / (1 + (0.4 / x[0]) ** 3) + 0.02 - d[2] * x[2]
        X[:, t + 1] = np.clip(x + prod, 0.01, 1.5)
    series.append(X)
allx = np.concatenate(series, axis=1); lo, hi = allx.min(), allx.max()
tmp = tempfile.mkdtemp(prefix="penalty_unit_")
try:
    with open(f"{tmp}/data.txt", "w") as f:
        f.write(f"repeat_number={S}\ntimepoint_number={T}\n")
        for r, X in enumerate(series, 1):
            Y = np.clip(0.01 + (X * (1 + 0.03 * rng.standard_normal(X.shape)) - lo) / (hi - lo) * 0.99, 0.01, 1)
            for g in range(N):
                f.write(f"rep{r}\tG{g + 1}\t" + "\t".join("%.6f" % v for v in Y[g]) + "\n")
    with open(f"{tmp}/know.txt", "w") as f:
        f.write("TF\tGENE\tREGULATORY\n")
        for g in range(1, N + 1):
            for t in range(1, N + 1):
                f.write(f"G{t}\tG{g}\t{'0' if t == g else '?'}\n")
    ok = True
    for pen in ("none", "bic", "aic"):
        for k in range(1, nruns + 1):
            out = f"{tmp}/out_{pen}_{k}"; os.makedirs(out)
            cmd = ["perl", f"{grema}/GREMA_main.pl", "-i", f"{tmp}/data.txt", "-k", f"{tmp}/know.txt", "-o", out, "-g", "300", "-f", "1", "-t", "4"]
            if pen != "none":
                cmd += ["-penalty", pen]
            subprocess.run(cmd, cwd=out, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, check=True)
            regs = {f"G{g}": [] for g in range(1, N + 1)}
            for l in open(f"{out}/final_results.txt"):
                p = l.rstrip("\n").split("\t")
                if p[0] != "TF" and p[2] in ("+", "-"):
                    regs[p[1]].append(p[0] + p[2])
            line = "  ".join(f"{g}: {','.join(regs[g]) or 'none'}" for g in ("G1", "G3", "G4"))
            good = (regs["G1"] == [] and regs["G4"] == [] and regs["G3"] == ["G1+"])
            if pen != "none":
                ok = ok and good
            print(f"penalty {pen:4s} run {k}: {line}" + ("" if pen == "none" else ("   as expected" if good else "   NOT as expected")))
    print("with a penalty all runs as expected" if ok else "with a penalty NOT all runs as expected")
finally:
    shutil.rmtree(tmp, ignore_errors=True)
