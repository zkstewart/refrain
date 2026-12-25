#!/usr/bin/env python3
"""Fit the repeat-confidence model from features dumped with REFRAIN_FEATURES.

fit_confidence.py NAME=features.tsv ... ; the truth and gene annotation of each NAME are listed in SETS.
A family counts as genuine when at least half of its copies' bases are repeats in the reference, and as
false when at most a tenth are. Families in between are left out, and false families that do not touch
coding sequence get less weight, because references miss real repeats. Accuracy is reported by leaving
one genome out at a time.
"""
import sys; sys.path.insert(0, __file__.rsplit("/", 1)[0])
from family_origin import *
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
R = __file__.rsplit("/", 2)[0] + "/data/"
CM = R + "citrus/Citrus_repeats_class_family.tsv"
SETS = {
    "rice2": (R + "work/rice2.fa", R + "benchmarks/rice/Rice_MSU7.fasta.std7.0.1.out.gz", None, R + "benchmarks/rice/cds.nonTE.bed"),
    "rice": (R + "work/MSU7_all.con.fa", R + "benchmarks/rice/Rice_MSU7.fasta.std7.0.1.out.gz", None, R + "benchmarks/rice/cds.nonTE.bed"),
    "dev2": (R + "citrus/dev2.fasta", R + "citrus/14Q044.hap1.fasta.out.gz", CM, R + "citrus/14Q044.hap1.gff3"),
    "dev18": (R + "citrus/dev18.fasta", R + "citrus/14Q044.hap1.fasta.out.gz", CM, R + "citrus/14Q044.hap1.gff3"),
    "citrus": (R + "citrus/14Q044.hap1.fasta", R + "citrus/14Q044.hap1.fasta.out.gz", CM, R + "citrus/14Q044.hap1.gff3"),
    "dm6_2LX": (R + "work/dm6_2LX.fa", R + "benchmarks/dm6/dm6.fa.out.gz", None, R + "benchmarks/dm6/cds.bed"),
    "dm6": (R + "work/dm6.fa", R + "benchmarks/dm6/dm6.fa.out.gz", None, R + "benchmarks/dm6/cds.bed"),
}
X, Y, W, G, I = [], [], [], [], []
for a in sys.argv[1:]:
    name, path = a.split("="); genome, truth, cm, cds = SETS[name]; T, C = load(genome, truth, cm, cds)
    head = None; n = collections_n = 0
    for l in open(path):
        t = l.rstrip("\n").split("\t")
        if head is None: head = t; continue
        iv = []
        for x in t[-1].split(","):
            if not x: continue
            q, r = x.rsplit(":", 1); b, e = map(int, r.split("-")); q = q.split(":")[0]
            if q in T: iv.append((q, b, e))
        if len(iv) < 2: continue
        o, frac, cd = origin(T, C, iv)
        if o == "Host": frac = 0; cd = 1
        if .1 < frac < .5: continue
        y = frac >= .5; X.append([float(v) for v in t[2:-1]]); Y.append(y); W.append(1 if y or cd > .2 else .4); G.append(name); I.append((t[0], t[1], o, round(frac, 2), round(cd, 2)))
X, Y, W, G = map(np.array, (X, Y, W, G)); names = head[2:-1]
print({g: (int((G == g).sum()), int(Y[G == g].sum())) for g in set(G)})
fit = lambda m: LogisticRegression(C=1.0, max_iter=5000).fit(X[m], Y[m], sample_weight=W[m])
for g in sorted(set(G)):
    if len(set(G)) < 2: break
    m = G != g; p = fit(m).predict_proba(X[~m])[:, 1]; y = Y[~m]
    print(f"held out {g}: AUC {roc_auc_score(y, p):.3f}; " + "; ".join(f"p>={c}: keeps {100*(p[y]>=c).mean():.0f}% genuine, {100*(p[~y]>=c).mean():.0f}% false" for c in (.3, .5, .7)))
f = fit(np.ones(len(Y), bool))
print("const BIAS: f32 = %.3f;" % f.intercept_[0]); print("const W: [f32; NAMES.len()] = [" + ", ".join("%.3f" % w for w in f.coef_[0]) + "];")
for n, w, a, b in zip(names, f.coef_[0], X[Y].mean(0), X[~Y].mean(0)): print(f"  {n:<14}{w:>8.2f}   mean genuine {a:.2f} false {b:.2f}")
