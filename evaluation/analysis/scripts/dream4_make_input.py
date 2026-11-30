#!/usr/bin/env python3
"""Write a DREAM4 time-series file of this repository from the official challenge file (the Bioconductor data package DREAM4).

usage: python3 -I dream4_make_input.py BIOC_DIR SIZE NETWORK OUT.txt
BIOC_DIR  the unpacked lightlyProcessedDownloadedData/ (insilico_size<SIZE>_<NETWORK>/timeseries.tsv: one block per series, a row per time point: Time, G1..G<SIZE>)
OUT.txt   the GREMA format of input/Dream4_<SIZE>_<NETWORK>_timeseries_expression.txt: repeat_number=, timepoint_number=, a line with the times, then 'rep<k> G<i> v1 ... vT'.
The values are the official text without trailing zeros (no rounding). Only the standard library is used.
"""
import sys

bioc, size, net, out = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
blocks, cur = [], []
for l in open(f"{bioc}/insilico_size{size}_{net}/timeseries.tsv"):
    f = l.strip().replace('"', "").split("\t")
    if not l.strip():
        if cur:
            blocks.append(cur); cur = []
        continue
    if f[0] == "Time":
        continue
    cur.append(f)
if cur:
    blocks.append(cur)


def trim(v):
    """the text of the official value without trailing zeros (0.6208350 -> 0.620835), as in the other files of the repository"""
    return v.rstrip("0").rstrip(".") if "." in v else v


T = len(blocks[0])
assert all(len(b) == T and all(len(r) == size + 1 for r in b) for b in blocks), "unexpected shape"
times = [("%g" % float(r[0])) for r in blocks[0]]
with open(out, "w") as f:
    f.write(f"repeat_number={len(blocks)}\ntimepoint_number={T}\n")
    f.write("\t\t" + "\t".join("T" + t for t in times) + "\n")
    for k, b in enumerate(blocks, 1):
        for g in range(1, size + 1):
            f.write(f"rep{k}\tG{g}\t" + "\t".join(trim(r[g]) for r in b) + "\n")
print(f"wrote {out}: {len(blocks)} series, {T} time points, {size} genes")
