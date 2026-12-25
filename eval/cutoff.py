#!/usr/bin/env python3
"""Effect of the confidence cut-off on bases, from one finished run: cutoff.py NAME RUN_PREFIX [cut-offs]
(families below the run's own cut-off are not in its annotation, so only higher ones can be tested)."""
import sys, re; sys.path.insert(0, __file__.rsplit("/", 1)[0])
from fit_confidence import SETS; from evaluate import *
n, run = sys.argv[1:3]; g, tr, cm, cds = SETS[n]; cm = {l.split("\t")[0]: l.rstrip("\n").split("\t")[1] for l in open(cm)} if cm else {}
sz = read_fai(g); T, _ = paint(tr, sz, cm); S = GID["Simple"]
for v in T.values(): v[v == S] = 0
H = {k: np.zeros(v, bool) for k, v in sz.items()}
for l in open(cds): q, b, e = l.split()[:3]; H[q][int(b):int(e)] = True
P = {l.split("\t")[0]: (float(l.split("\t")[6]), l.split("\t")[1]) for l in list(open(run + ".families.tsv"))[1:]}; A = []
for l in open(run + ".gff3"):
    if l[0] == "#": continue
    t = l.split("\t"); m = re.search("Name=([^;]+)", t[8])[1]; c = re.search("Classification=([^;]+)", t[8])[1]
    if group(c) != "Simple": A.append((P.get(m, (1, ""))[0], group(c) == "Unknown", t[0], int(t[3]) - 1, int(t[4])))
tot = sum((v > 0).sum() for v in T.values()); hc = sum(v.sum() for v in H.values())
def score(name, f):
    M = {k: np.zeros(v, bool) for k, v in sz.items()}
    for p, u, q, b, e in A:
        if f(p, u): M[q][b:e] = True
    tp = sum((M[k] & (T[k] > 0)).sum() for k in sz); pp = sum(v.sum() for v in M.values()); s, r = tp / tot, tp / pp
    print(f"{n} {name}: sens {s:.4f} prec {r:.4f} F1 {2*s*r/(s+r):.4f} host CDS {100*sum((M[k]&H[k]).sum() for k in sz)/hc:.2f}%")
for c in map(float, sys.argv[3:] or (.7, .8, .9, .95, .97)): score(f"p>={c}", lambda p, u: p >= c)
for c in (.8, .9, .95, .98): score(f"Unknown only p>={c}", lambda p, u: p >= c or not u)
