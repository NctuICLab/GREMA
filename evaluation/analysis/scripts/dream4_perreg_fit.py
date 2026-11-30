#!/usr/bin/env python3
"""Conditional permutation test for every regulation that GREMA calls: single-gene fits with the structure fixed, the series of one regulator exchanged between the experiments.

usage: dream4_perreg_fit.py RUNS_GLOB OUT.tsv [--solver EMA_HFODE] [--perms 10] [--jobs 18] [--gens 500]
RUNS_GLOB  GREMA run directories (each has out/final_results.txt and out/tmp/*_config), e.g. '.../runs/net*_r*'
For every run, every gene i and its called regulators R_i (REGULATORY + or -): the knowledge row of gene i is '?' for R_i and 0 elsewhere (every '?' has its own slot);
  kind 'real'  the data of the run                                   -> one fit
  kind 'perm'  for each j in R_i and k = 1..perms: the rows of j in the list_data of the config are exchanged between the series by a random permutation that is not
               the identity (seed from the run name, i, j, k); gene i and the other regulators are not changed -> one fit each
A fit = the solver for gene i (30 GA runs, -F 1, -c 0, -G gens); the value kept is the lowest fitness of the 30 runs.
OUT.tsv: run, gene, regulator ('-' for real), k (0 for real), best fitness. Finished fits are skipped when the script is started again.
The solver is called directly (not GREMA_main.pl); every fit runs in its own scratch directory, which is removed.
"""
import sys, os, glob, re, random, subprocess, tempfile, shutil, zlib, math
from multiprocessing import Pool

args = sys.argv[1:]
opt = {"--solver": os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..", "EMA_HFODE", "EMA_HFODE"), "--perms": "10", "--jobs": "18", "--gens": "500"}
pos = []
i = 0
while i < len(args):
    if args[i] in opt:
        opt[args[i]] = args[i + 1]; i += 2
    else:
        pos.append(args[i]); i += 1
runs_glob, out = pos
SOLVER = os.path.abspath(opt["--solver"]); NP = int(opt["--perms"]); GENS = opt["--gens"]


def read_config(path):
    lines = open(path).read().split("\n")
    k = lines.index("list_data")
    head = lines[:k + 1]
    nvar = int([l for l in head if l.startswith("num_var")][0].split()[1])
    nrun = int([l for l in head if l.startswith("num_run")][0].split()[1])
    body = [l for l in lines[k + 1:] if l != ""]
    series = []
    for r in range(nrun):
        blk = body[r * (nvar + 1):(r + 1) * (nvar + 1)]
        series.append(blk[1:])          # blk[0] is the number of the series
    return head, series, nvar, nrun


def write_config(path, head, series):
    with open(path, "w") as f:
        f.write("\n".join(head) + "\n")
        for r, rows in enumerate(series, 1):
            f.write(str(r) + "\n" + "\n".join(rows) + "\n")


def fit(task):
    run, gene, reg, k, conf, regs = task
    head, series, nvar, nrun = read_config(conf)
    if reg != "-":
        j = int(reg[1:]) - 1
        rng = random.Random(zlib.crc32(f"{os.path.basename(run)}|{gene}|{reg}|{k}".encode()))
        while True:
            perm = list(range(nrun)); rng.shuffle(perm)
            if perm != list(range(nrun)):
                break
        rows_j = [series[r][j] for r in range(nrun)]
        series = [list(s) for s in series]
        for r in range(nrun):
            series[r][j] = rows_j[perm[r]]
    d = tempfile.mkdtemp(prefix="perreg_")
    try:
        write_config(f"{d}/conf", head, series)
        gi = int(gene[1:]) - 1
        with open(f"{d}/know", "w") as f:
            for a in range(nvar):
                f.write(" ".join(("?" if (a == gi and f"G{b + 1}" in regs) else "0") for b in range(nvar)) + "\n")
        with open(f"{d}/out.txt", "w") as fo:
            subprocess.run([SOLVER, "-i", str(gi), "-n", "30", "-m", "0", "-G", GENS, "-I", "1", "-F", "1", "-c", "0", "conf", "know"], cwd=d, stdout=fo, stderr=subprocess.DEVNULL, check=True)
        best = None
        for l in open(f"{d}/out.txt"):
            f = l.split()
            if len(f) > 3:
                v = float(f[-2])
                if math.isfinite(v) and (best is None or v < best):
                    best = v
        return (os.path.basename(run), gene, reg, k, best)
    finally:
        shutil.rmtree(d, ignore_errors=True)


def main():
    done = set()
    if os.path.exists(out):
        for l in open(out):
            f = l.rstrip("\n").split("\t")
            if len(f) == 5 and f[4] not in ("", "None"):
                done.add(tuple(f[:4]))
    tasks = []
    for run in sorted(glob.glob(runs_glob)):
        conf = glob.glob(f"{run}/out/tmp/*_config")[0]
        regs = {}
        for l in open(f"{run}/out/final_results.txt"):
            f = l.rstrip("\n").split("\t")
            if f[0] != "TF" and f[0] != f[1] and f[2] in ("+", "-"):
                regs.setdefault(f[1], []).append(f[0])
        for gene, rl in sorted(regs.items(), key=lambda x: int(x[0][1:])):
            cand = [(run, gene, "-", 0, conf, tuple(rl))]
            for reg in rl:
                cand += [(run, gene, reg, k, conf, tuple(rl)) for k in range(1, NP + 1)]
            tasks += [t for t in cand if (os.path.basename(t[0]), t[1], t[2], str(t[3])) not in done]
    print(f"{len(tasks)} fits to do, {len(done)} done before", flush=True)
    with Pool(int(opt["--jobs"])) as pool, open(out, "a") as fo:
        for n, res in enumerate(pool.imap_unordered(fit, tasks), 1):
            fo.write("\t".join(str(x) for x in res) + "\n"); fo.flush()
            if n % 200 == 0:
                print(f"{n} of {len(tasks)}", flush=True)
    print("ALLDONE", flush=True)


if __name__ == "__main__":
    main()
