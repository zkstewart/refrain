#!/usr/bin/env python3
"""Fit the weights with which stretches of the library are recognised as host genes (src/genes.rs).

fit_genes.py NAME=stretches.tsv:pieces.bed ...   (from the examples genes and annotate)

A stretch is a gene when more than a tenth of its bases are host coding sequence, and a repeat when it is
not and the reference covers more than half; the rest is left out. Both kinds weigh the same in every
genome. What is reported uses the rules of `judge`, with the weights in genes.rs and with weights fitted
without the genome at hand.
"""
import sys; sys.path.insert(0, __file__.rsplit("/", 1)[0])
from evaluate import *
from fit_confidence import SETS, R
from sklearn.linear_model import LogisticRegression
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
SETS["hs1_19"] = (R + "work/hs1_19.fa", R + "work/hs1_19.truth.out", None, R + "genes/hs1.host.bed"); SETS["hg38"] = (R + "work/hg38_2122.fa", R + "benchmarks/hg38/hg38.chr21_22.fa.out.gz", None, R + "genes/hg38.host.bed")
SETS["hs1_1"] = (R + "work/hs1_1.fa", R + "work/hs1_1.truth.out", None, R + "genes/hs1.host.bed")
USED, ERROR, ENOUGH = 5, .01, 5


def read(name, arg):
    """Per stretch: evidence, bits of transposon proteins, bases, and how many of them are coding or in the reference."""
    table, pieces = arg.split(":"); fa, ref, cm, genes = SETS[name]; sz = read_fai(fa)
    cm = {l.split("\t")[0]: l.rstrip("\n").split("\t")[1] for l in open(cm)} if cm else {}
    T = paint(ref, sz, cm)[0]; C = {k: np.zeros(v, bool) for k, v in sz.items()}
    for l in open(genes):
        t = l.split("\t")
        if t[0] in C: C[t[0]][int(t[1]):int(t[2])] = True
    sums = {k: [np.concatenate([[0], np.cumsum(x, dtype=np.int64)]) for x in (C[k], (T[k] > 0) & (T[k] != GID["Simple"]))] for k in sz}; P = defaultdict(list); tot = np.zeros(3)
    for l in open(pieces):
        t = l.rstrip("\n").split("\t"); b, e = int(t[1]), int(t[2]); v = (e - b, *(int(x[e] - x[b]) for x in sums[t[0]]))
        if t[3] != "Satellite": tot += v; P[t[4]].append((int(t[9]), int(t[10]), *v))
    P = {k: np.array(v) for k, v in P.items()}; X, te, Y, rare = [], [], [], []
    for l in open(table):
        t = l.rstrip("\n").split("\t")
        if t[0] == "family": head = t[7:]; continue
        p = P[t[0]]; share = (np.minimum(p[:, 1], int(t[3])) - np.maximum(p[:, 0], int(t[2]))).clip(0) / np.maximum(p[:, 1] - p[:, 0], 1)
        X.append([float(v) for v in t[7:]]); te.append(float(t[6])); rare.append(t[0].startswith("rare")); Y.append((p[:, 2:] * share[:, None]).sum(0))
    return np.array(X), np.array(te), np.array(Y), tot, head, np.array(rare)


D = {a.split("=")[0]: read(*a.split("=", 1)) for a in sys.argv[1:]}


def fit(names):
    X, y, w = [], [], []
    for n in names:
        x, te, Y = D[n][:3]; b = np.maximum(Y[:, 0], 1); gene = Y[:, 1] > .1 * b; use = (te < 20) & (gene | (Y[:, 2] > .5 * b)); q = np.sqrt(np.minimum(b, 2e5))[use]; g = gene[use]
        X.append(x[use, :USED]); y.append(g); w.append(1e3 * np.where(g, q / max(q[g].sum(), 1), q / q[~g].sum()))
    m = make_pipeline(StandardScaler(), LogisticRegression(max_iter=5000)).fit(np.concatenate(X), np.concatenate(y), logisticregression__sample_weight=np.concatenate(w)); s, r = m
    return r.intercept_[0] - (r.coef_[0] * s.mean_ / s.scale_).sum(), r.coef_[0] / s.scale_


def bar(v, bases):
    """What at most the share ERROR of the proven transposons exceeds."""
    o = np.argsort(-v); c = np.cumsum(bases[o]) > ERROR * bases.sum(); return v[o][c.argmax()]


def report(n, b, w, title):
    X, te, Y, tot, _, rare = D[n]; z = b + X[:, :USED] @ w + X[:, 5].clip(0); own = X[:, 5] + X[:, 6].clip(0); p = te >= 20
    if (p & ~rare).sum() >= 30: p &= ~rare  # those found by their proteins count only where the rest are too few
    s = te < 20; cut, least, on = (max(bar(z[p], Y[p, 0]), 0), bar(own[p], Y[p, 0]), bar(X[p, 7], Y[p, 0])) if p.sum() >= 30 else (np.inf, 2 * ENOUGH - 1e-6, 0); s = s & ((z > cut) | (own >= ENOUGH) & (own > least) | (X[:, 7] >= 2 * ENOUGH) & (X[:, 7] > on)); d = Y[s].sum(0)
    print(f"{n}, {title}: cut-off {cut:.2f}, {s.sum()} of {len(s)} stretches: {d[1]/1e3:.1f} kb of coding sequence ({100*d[1]/tot[1]:.0f}% of what is masked), {d[2]/1e3:.0f} kb of the reference ({100*d[2]/tot[2]:.2f}%), {(d[0]-d[1]-d[2])/1e3:.0f} kb of neither")


now = [np.array(eval(re.search(rf"const {k}: [^=]*= (.*);", open(__file__.rsplit("/", 2)[0] + "/src/genes.rs").read())[1])) for k in ("BIAS", "W")]
for n in D:
    report(n, *now, "present weights")
    if len(D) > 1: report(n, *fit([k for k in D if k != n]), "left out")
b, w = fit(D); print("const BIAS: f32 = %.3f;\nconst W: [f32; %d] = [%s]; // %s" % (b, USED, ", ".join("%.3f" % x for x in w), ", ".join(next(iter(D.values()))[4][:USED])))
