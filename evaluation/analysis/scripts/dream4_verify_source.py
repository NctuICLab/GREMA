#!/usr/bin/env python3
"""Compare the DREAM4 files of this repository with an independent public copy (the Bioconductor data package DREAM4, inst/extdata/lightlyProcessedDownloadedData.tar.gz).

usage: python3 -I dream4_verify_source.py BIOC_DIR [REPO_DIR] [--size 10|100]
BIOC_DIR  the unpacked lightlyProcessedDownloadedData/ (it has insilico_size<S>_<k>/timeseries.tsv and goldStandard.tsv)
For the networks 1-5 of the size: the time series (input/Dream4_<S>_<k>_timeseries_expression.txt: series as rep1.., genes as rows) against timeseries.tsv
(one block per series, a row per time point: Time, G1..GS), and the gold standard (evaluation/gold_standards/<S>/DREAM4_GoldStandard_InSilico_Size<S>_<k>.tsv) against goldStandard.tsv.
Prints the shapes, the largest absolute difference of the values, the times, and the number of gold edges that differ. Only the standard library is used.
"""
import sys, os

args = sys.argv[1:]
size = 10
if "--size" in args:
    i = args.index("--size"); size = int(args[i + 1]); del args[i:i + 2]
bioc = args[0]
repo = args[1] if len(args) > 1 else os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..")
allok = True
for k in range(1, 6):
    # Bioconductor time series: blocks separated by empty lines, header "Time" G1...
    blocks, cur, times = [], [], []
    for l in open(f"{bioc}/insilico_size{size}_{k}/timeseries.tsv"):
        f = l.strip().replace('"', "").split("\t")
        if not l.strip():
            if cur:
                blocks.append(cur); cur = []
            continue
        if f[0] == "Time":
            continue
        cur.append([float(x) for x in f])
    if cur:
        blocks.append(cur)
    times = [r[0] for r in blocks[0]]
    # repository
    rows = {}
    for l in open(f"{repo}/input/Dream4_{size}_{k}_timeseries_expression.txt"):
        f = l.rstrip("\n").split("\t")
        if len(f) > 3 and f[0].startswith("rep") and f[0][3:].isdigit():   # the header lines of one file have trailing tabs
            rows[(int(f[0][3:]), int(f[1][1:]))] = [float(x) for x in f[2:]]
    nrep = max(r for r, _ in rows); ngene = max(g for _, g in rows); npt = len(next(iter(rows.values())))
    shape_ok = (len(blocks), len(blocks[0]), len(blocks[0][0]) - 1) == (nrep, npt, ngene)
    md = 0.0
    if shape_ok:
        for r in range(nrep):
            for g in range(ngene):
                for t in range(npt):
                    md = max(md, abs(blocks[r][t][g + 1] - rows[(r + 1, g + 1)][t]))
    # gold standard
    def gold(path):
        d = {}
        for l in open(path):
            f = l.strip().replace('"', "").split("\t")
            if len(f) >= 3 and f[2] in ("0", "1"):
                d[(f[0], f[1])] = int(f[2])
        return d
    gb = gold(f"{bioc}/insilico_size{size}_{k}/goldStandard.tsv")
    gr = gold(f"{repo}/evaluation/gold_standards/{size}/DREAM4_GoldStandard_InSilico_Size{size}_{k}.tsv")
    eb = {p for p, v in gb.items() if v}; er = {p for p, v in gr.items() if v}
    ok = shape_ok and md < 1e-6 and eb == er
    allok = allok and ok
    print(f"size {size} network {k}: series {len(blocks)} / {nrep}, points {len(blocks[0])} / {npt}, genes {len(blocks[0][0]) - 1} / {ngene}, times {times[0]:g}..{times[-1]:g} step {times[1] - times[0]:g}; "
          f"largest difference of the values {md:.1e}; gold edges {len(eb)} / {len(er)}, different {len(eb ^ er)}  -> {'IDENTICAL' if ok else 'DIFFERENT'}")
print("all identical" if allok else "NOT all identical")
