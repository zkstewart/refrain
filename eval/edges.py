#!/usr/bin/env python3
"""Split disagreement with a reference into fuzzy edges of shared elements and separate elements:
edges.py GENOME TRUTH PRED [CLASS_MAP] [SEQS]"""
import sys; sys.path.insert(0, __file__.rsplit("/", 1)[0])
from evaluate import *
g, tr, pr = sys.argv[1:4]; cm = {l.split("\t")[0]: l.rstrip("\n").split("\t")[1] for l in open(sys.argv[4])} if len(sys.argv) > 4 and sys.argv[4] else {}
sz = read_fai(g); S = GID["Simple"]
if len(sys.argv) > 5: sz = {k: v for k, v in sz.items() if k in sys.argv[5].split(",")}
T, _ = paint(tr, sz, cm); P, _ = paint(pr, sz, {}); out = {}
for nm, A, B in (("missed", T, P), ("extra", P, T)):
    c = collections = {"touching, <50 bp": 0, "touching, 50-200": 0, "touching, >200": 0, "separate, <100 bp": 0, "separate, 100-300": 0, "separate, >300": 0}; tot = 0
    for k in sz:
        a = (A[k] > 0) & (A[k] != S); b = (B[k] > 0) & (B[k] != S); both = a & b; tot += int(a.sum())
        d = np.diff(np.r_[0, (a & ~b).astype(np.int8), 0]); s, e = np.where(d == 1)[0], np.where(d == -1)[0]; n = len(a)
        t = both[np.maximum(s - 1, 0)] | both[np.minimum(e, n - 1)]; L = e - s
        for f, lo, hi in (("touching, <50 bp", 0, 50), ("touching, 50-200", 50, 200), ("touching, >200", 200, 10**9)): c[f] += int(L[t & (L >= lo) & (L < hi)].sum())
        for f, lo, hi in (("separate, <100 bp", 0, 100), ("separate, 100-300", 100, 300), ("separate, >300", 300, 10**9)): c[f] += int(L[~t & (L >= lo) & (L < hi)].sum())
    print(f"{nm}: {sum(c.values())/1e6:.2f} Mb of {tot/1e6:.2f} ({100*sum(c.values())/tot:.1f}%): " + ", ".join(f"{k} {100*v/tot:.2f}%" for k, v in c.items()))
