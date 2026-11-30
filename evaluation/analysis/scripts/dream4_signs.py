#!/usr/bin/env python3
"""Signs of the DREAM4 regulations from the knockout data of the challenge, and the signs found by GREMA against them.

usage: python3 dream4_signs.py BIOC_DIR RUNS_DIR [REPO_DIR] [--size 10] [--write OUT_DIR]
BIOC_DIR  the unpacked lightlyProcessedDownloadedData/ of the Bioconductor package DREAM4 (insilico_size<S>_<k>/{wildtype,knockouts,knockdowns,goldStandard}.tsv)
RUNS_DIR  has runs/net<n>_r<k>/out/final_results.txt (GREMA)
The gold standard of DREAM4 has no signs. Rule for the sign of a gold edge A -> B (fixed before the signs of GREMA were looked at):
  d_ko = B(knockout of A) - B(wild type), d_kd = B(knockdown of A) - B(wild type);
  noise = the standard deviation of d_ko over the pairs (A, C) where C cannot be reached from A in the gold network (those genes should not change), pooled over the 5 networks;
  the sign is known when |d_ko| >= 2 * noise and d_kd has the same direction; B lower without A = activation (+), B higher = repression (-).
  An indirect path from A to B can add to the direct effect; edges with another directed path A -> ... -> B are marked and also counted separately.
Prints: the noise, the number of gold edges with a known sign per network, and for GREMA (every run): of the signed true edges that are called, how many have the right sign,
per network and in all; the baselines 'every edge +', the sign of the Pearson correlation of the two time courses, and the sign of the lag-1 regression coefficient
(the change of B on A and B, all series). --write: OUT_DIR/DREAM4_Signs_InSilico_Size<S>_<k>.tsv (TF GENE +1/-1 d_ko d_kd other_path).
"""
import sys, os, glob
import numpy as np

args = sys.argv[1:]
size = 10; wdir = None
if "--size" in args:
    i = args.index("--size"); size = int(args[i + 1]); del args[i:i + 2]
if "--write" in args:
    i = args.index("--write"); wdir = args[i + 1]; del args[i:i + 2]
bioc, runs = args[0], args[1]
repo = args[2] if len(args) > 2 else os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..")


def table(path):
    rows = [l.strip().replace('"', "").split("\t") for l in open(path) if l.strip()]
    return np.array([[float(x) for x in r] for r in rows[1:]])


nets = {}
noise_vals = []
for k in range(1, 6):
    d = f"{bioc}/insilico_size{size}_{k}"
    wt = table(f"{d}/wildtype.tsv")[0]; ko = table(f"{d}/knockouts.tsv"); kd = table(f"{d}/knockdowns.tsv")
    edges = set()
    for l in open(f"{d}/goldStandard.tsv"):
        f = l.strip().replace('"', "").split("\t")
        if len(f) >= 3 and f[2] == "1":
            edges.add((int(f[0][1:]) - 1, int(f[1][1:]) - 1))
    adj = {a: [b for (x, b) in edges if x == a] for a in range(size)}

    def reach(a, skip=None):
        seen, stack = set(), [a]
        while stack:
            u = stack.pop()
            for v in adj[u]:
                if (u, v) == skip or v in seen:
                    continue
                seen.add(v); stack.append(v)
        return seen
    for a in range(size):
        r = reach(a)
        for c in range(size):
            if c != a and c not in r:
                noise_vals.append(ko[a, c] - wt[c])
    nets[k] = (wt, ko, kd, edges, reach)
noise = float(np.std(noise_vals))
print(f"noise of the steady states (sd of the change of the genes that cannot be reached from the knocked-out gene, {len(noise_vals)} pairs): {noise:.3f}; threshold {2 * noise:.3f}")

signs = {}
for k in range(1, 6):
    wt, ko, kd, edges, reach = nets[k]
    s = {}
    for (a, b) in sorted(edges):
        dko, dkd = ko[a, b] - wt[b], kd[a, b] - wt[b]
        other = b in reach(a, skip=(a, b))
        if abs(dko) >= 2 * noise and np.sign(dkd) == np.sign(dko):
            s[(a, b)] = (1 if dko < 0 else -1, dko, dkd, other)
    signs[k] = s
    if wdir:
        os.makedirs(wdir, exist_ok=True)
        with open(f"{wdir}/DREAM4_Signs_InSilico_Size{size}_{k}.tsv", "w") as f:
            for (a, b), (sg, dko, dkd, other) in s.items():
                f.write(f"G{a + 1}\tG{b + 1}\t{sg:+d}\t{dko:+.4f}\t{dkd:+.4f}\t{int(other)}\n")
    npos = sum(1 for v in s.values() if v[0] > 0)
    print(f"network {k}: {len(edges)} gold edges, sign known for {len(s)} ({npos} activating, {len(s) - npos} repressing), {sum(1 for v in s.values() if v[3])} of them with another directed path")


def series(k):
    rows = {}
    for l in open(f"{repo}/input/Dream4_{size}_{k}_timeseries_expression.txt"):
        f = l.rstrip("\n").split("\t")
        if len(f) > 3 and f[0].startswith("rep") and f[0][3:].isdigit():
            rows[(int(f[0][3:]), int(f[1][1:]) - 1)] = np.array([float(x) for x in f[2:]])
    return rows


tot = dict(called=0, right=0, n=0, pos=0, pear=0, reg=0, called_d=0, right_d=0)
print("\nGREMA: signed true edges called (+ or -) and right, per run")
for k in range(1, 6):
    s = signs[k]; rows = series(k)
    reps = sorted({r for r, _ in rows})
    pear = reg = 0
    for (a, b), (sg, _, _, _) in s.items():
        xa = np.concatenate([rows[(r, a)] for r in reps]); xb = np.concatenate([rows[(r, b)] for r in reps])
        pear += int(np.sign(np.corrcoef(xa, xb)[0, 1]) == sg)
        ya = np.concatenate([rows[(r, a)][:-1] for r in reps]); yb = np.concatenate([rows[(r, b)][:-1] for r in reps]); dy = np.concatenate([np.diff(rows[(r, b)]) for r in reps])
        coef = np.linalg.lstsq(np.vstack([np.ones_like(ya), yb, ya]).T, dy, rcond=None)[0]
        reg += int(np.sign(coef[2]) == sg)
    line = []
    for fn in sorted(glob.glob(f"{runs}/runs/net{k}_r*/out/final_results.txt")):
        fin = {}
        for l in open(fn):
            f = l.rstrip("\n").split("\t")
            if f[0] != "TF":
                fin[(int(f[0][1:]) - 1, int(f[1][1:]) - 1)] = f[2]
        c = [(e, fin[e]) for e in s if fin.get(e, "0") in ("+", "-")]
        r = sum(1 for e, g in c if (g == "+") == (s[e][0] > 0))
        cd = [(e, g) for e, g in c if not s[e][3]]
        rd = sum(1 for e, g in cd if (g == "+") == (s[e][0] > 0))
        line.append(f"{r}/{len(c)}")
        tot["called"] += len(c); tot["right"] += r; tot["called_d"] += len(cd); tot["right_d"] += rd
    npos = sum(1 for v in s.values() if v[0] > 0)
    tot["n"] += len(s); tot["pos"] += npos; tot["pear"] += pear; tot["reg"] += reg
    print(f"  network {k} ({len(s)} signed edges): right / called per run: {', '.join(line)};  baselines: every edge + {npos}/{len(s)}, sign of the correlation {pear}/{len(s)}, lag-1 regression {reg}/{len(s)}")
print(f"\nall networks: GREMA sign right in {tot['right']} of {tot['called']} called signed true edges ({100.0 * tot['right'] / max(tot['called'], 1):.0f}%); "
      f"edges without another directed path: {tot['right_d']} of {tot['called_d']} ({100.0 * tot['right_d'] / max(tot['called_d'], 1):.0f}%)")
print(f"baselines over the {tot['n']} signed edges: every edge + {100.0 * tot['pos'] / tot['n']:.0f}%, sign of the Pearson correlation {100.0 * tot['pear'] / tot['n']:.0f}%, lag-1 regression {100.0 * tot['reg'] / tot['n']:.0f}%, random 50%")
