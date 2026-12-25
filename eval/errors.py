#!/usr/bin/env python3
"""Where the error sits: missed and false bases by class, piece length and divergence, and by whether
the family is known to the prediction at all. errors.py GENOME TRUTH PRED.gff3 [CLASS_MAP]"""
import sys, re, collections; sys.path.insert(0, __file__.rsplit("/", 1)[0])
from evaluate import *
genome, truth, pred = sys.argv[1:4]; cm = {}
if len(sys.argv) > 4: cm = {l.split("\t")[0]: l.rstrip("\n").split("\t")[1] for l in open(sys.argv[4])}
sz = read_fai(genome); P, _ = paint(pred, sz, {}); T, _ = paint(truth, sz, cm); S = GID["Simple"]
found, tot, rows = collections.Counter(), collections.Counter(), []
with op(truth) as f:
    for l in f:
        p = l.split()
        if len(p) < 11 or not p[0].isdigit() or p[4] not in sz: continue
        c = group(cm.get(p[9], p[10]))
        if c == "Simple": continue
        b, e = int(p[5]) - 1, int(p[6]); x = P[p[4]][b:e]; h = int(((x > 0) & (x != S)).sum())
        rows.append((p[9], c, e - b, float(p[1]), h, int(p[0]))); tot[p[9]] += e - b; found[p[9]] += h
miss = sum(r[2] - r[4] for r in rows); print(f"missed {miss/1e6:.2f} Mb of {sum(tot.values())/1e6:.2f} Mb (overlapping reference rows counted separately)")
def table(name, key, order=None):
    m, t = collections.Counter(), collections.Counter()
    for r in rows: k = key(r); m[k] += r[2] - r[4]; t[k] += r[2]
    print(f"-- by {name}"); 
    for k in (order or sorted(m, key=lambda k: -m[k])):
        if t[k]: print(f"   {str(k):<22} missed {m[k]/1e6:6.2f} Mb ({100*m[k]/miss:4.1f}% of all missed), recall {100*(1-m[k]/t[k]):5.1f}%")
table("class", lambda r: r[1])
b = lambda v, e: next((f"<{x}" for x in e if v < x), f">={e[-1]}")
L, D, Q = [80, 150, 300, 600, 1200], [5, 10, 15, 20, 25, 30], [225, 250, 300, 400, 600, 1000]
table("length", lambda r: b(r[2], L), [f"<{x}" for x in L] + [f">={L[-1]}"]); table("divergence", lambda r: b(r[3], D), [f"<{x}" for x in D] + [f">={D[-1]}"]); table("score", lambda r: b(r[5], Q), [f"<{x}" for x in Q] + [f">={Q[-1]}"])
table("recall of the reference family", lambda r: b(100 * found[r[0]] / tot[r[0]], [5, 25, 50, 75, 90]), [f"<{x}" for x in [5, 25, 50, 75, 90]] + [">=90"])
F, A, cl = collections.Counter(), collections.Counter(), {}
for l in open(pred):
    if l[0] == "#": continue
    t = l.split("\t"); n = re.search("Name=([^;]+)", t[8])[1]; c = re.search("Classification=([^;]+)", t[8])[1]
    if group(c) == "Simple": continue
    x = T[t[0]][int(t[3]) - 1:int(t[4])]; A[n] += len(x); F[n] += int((x == 0).sum()); cl[n] = group(c)
fp = sum(F.values()); print(f"\nfalse {fp/1e6:.2f} Mb")
q = collections.Counter()
for n in F: q[b(100 * F[n] / A[n], [10, 25, 50, 80])] += F[n]
print("-- by unlisted share of the family: " + ", ".join(f"{k}% {q[k]/1e6:.2f} Mb" for k in ("<10", "<25", "<50", "<80", ">=80")))
q = collections.Counter()
for n in F: q[cl[n]] += F[n]
print("-- by class: " + ", ".join(f"{k} {v/1e6:.2f}" for k, v in q.most_common()))
