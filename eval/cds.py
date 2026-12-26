#!/usr/bin/env python3
"""Masked coding sequence of host genes: how much, how many genes, and by what.
cds.py GENOME GENES.bed (from gene_set.py) PRED.gff3|.out|.bed [REFERENCE [CLASS_MAP]] [--families N]"""
import argparse, collections, re, sys; sys.path.insert(0, __file__.rsplit("/", 1)[0])
from evaluate import *
p = argparse.ArgumentParser(); p.add_argument("genome"); p.add_argument("genes"); p.add_argument("pred"); p.add_argument("ref", nargs="?"); p.add_argument("cmap", nargs="?"); p.add_argument("--families", type=int, default=0); p.add_argument("--seqs"); p.add_argument("--watch", help="benchmark name in watch.tsv: report its genes that must stay visible")
a = p.parse_args(); sz = read_fai(a.genome); S = GID["Simple"]
if a.seqs: sz = {k: v for k, v in sz.items() if k in a.seqs.split(",")}
P, _ = paint(a.pred, sz, {}); cm = {l.split("\t")[0]: l.rstrip("\n").split("\t")[1] for l in open(a.cmap)} if a.cmap else {}
R = paint(a.ref, sz, cm)[0] if a.ref else None
ex = collections.defaultdict(list); kind = {}
for l in open(a.genes):
    q, b, e, g, k, _ = l.rstrip("\n").split("\t")
    if q in sz: ex[g].append((q, int(b), int(e))); kind[g] = k
H = {k: np.zeros(v, bool) for k, v in sz.items()}
def report(name, X, every=False):
    """every: all rows that the masked genome shows in lower case, tandem, simple and low-complexity ones included"""
    N = collections.defaultdict(lambda: [0, 0, 0, 0, 0])
    for g, v in ex.items():
        L = sum(e - b for _, b, e in v); m = sum(int(((X[q][b:e] > 0) & (every | (X[q][b:e] != S))).sum()) for q, b, e in v)
        n = N[kind[g]]; n[0] += 1; n[1] += L; n[2] += m; n[3] += m >= .5 * L; n[4] += m >= .1 * L
    for k in ("host", "orphan", "te", "repeat"):
        if k in N: n = N[k]; print(f"{name:<11}{k:<7}{n[0]:>6} genes {n[1]/1e6:6.2f} Mb: masked {100*n[2]/n[1]:6.3f}%; genes half masked {n[3]} ({100*n[3]/n[0]:.2f}%), a tenth masked {n[4]} ({100*n[4]/n[0]:.2f}%)")
report("prediction", P); report("all masked", P, True)
if R: report("reference", R); report("ref. all", R, True)
def watch(name):
    """Share of the genes of each kind that the masked genome hides; whatever set they were sorted into."""
    W = [l.rstrip("\n").split("\t") for l in open(__file__.rsplit("/", 1)[0] + "/watch.tsv") if l[0] != "#"]
    name = next((w[1][1:] for w in W if w[0] == name and w[1][0] == "="), name)
    for _, k, x in (w for w in W if w[0] == name and w[1][0] != "="):
        v = []
        for g in ex:
            if re.fullmatch(x, g): L = sum(e - b for _, b, e in ex[g]); v.append((sum(int((P[q][b:e] > 0).sum()) for q, b, e in ex[g]) / L, L, g))
        v.sort(reverse=True)
        if v: print(f"watch      {k:<22}{len(v):>4} genes: masked {100*sum(s*L for s, L, _ in v)/sum(L for _, L, _ in v):6.2f}%; half masked {sum(s >= .5 for s, _, _ in v)}: {' '.join(f'{g}={100*s:.0f}%' for s, _, g in v[:8] if s >= .5)}")
if a.watch: watch(a.watch)
if a.families:
    for g, v in ex.items():
        if kind[g] == "host":
            for q, b, e in v: H[q][b:e] = True
    F = collections.Counter(); A = collections.Counter(); K = collections.Counter(); cl = {}
    info = {l.split("\t")[0]: l.rstrip("\n").split("\t") for l in open(a.pred.replace(".gff3", ".families.tsv"))}
    for l in open(a.pred):
        if l[0] == "#": continue
        t = l.split("\t")
        if t[0] not in sz: continue
        n = re.search("Name=([^;]+)", t[8])[1]; c = re.search("Classification=([^;]+)", t[8])[1]
        if group(c) == "Simple": continue
        x = H[t[0]][int(t[3]) - 1:int(t[4])]; A[n] += len(x); h = int(x.sum()); F[n] += h; cl[n] = c
        if R is not None: K[n] += int((R[t[0]][int(t[3]) - 1:int(t[4])] > 0).sum())
    tot = sum(F.values()); print(f"host coding bases masked: {tot}")
    q = collections.Counter(); r = collections.Counter()
    for n, h in F.items():
        s = h / A[n]; q["<2%" if s < .02 else "<10%" if s < .1 else "<30%" if s < .3 else "<60%" if s < .6 else ">=60%"] += h; r[group(cl[n])] += h
    print("by coding share of the family:", ", ".join(f"{k} {100*q[k]/tot:.0f}%" for k in ("<2%", "<10%", "<30%", "<60%", ">=60%")))
    print("by class:", ", ".join(f"{k} {100*v/tot:.0f}%" for k, v in r.most_common(12)))
    for n, h in F.most_common(a.families):
        t = info.get(n, [""] * 17); print(f"{h:>7} {n} {cl[n]} coding {100*h/A[n]:.0f}% known {100*K[n]/A[n]:.0f}% len {t[2]} n {t[3]} div {t[5]} conf {t[6]} ind {t[7]} full {t[8]} tsd {t[10]} e {t[11]}/{t[12]} | {t[15][:70]} | {t[16][:90]}")
