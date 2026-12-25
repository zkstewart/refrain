#!/usr/bin/env python3
"""Fit the repeat-confidence model from features dumped with REFRAIN_FEATURES.

fit_confidence.py NAME=features.tsv ... [--trees N]

A family is genuine when at least half of its copies' bases are repeats in the reference and false when
at most a fifth are; the rest is left out. Families weigh by the bases they annotate (square root), and
false ones more when they lie in host coding sequence, less when they touch no gene, because references
miss real repeats. Accuracy is reported by leaving out one genome at a time, by families and by bases.
"""
import sys, os, re, pickle; sys.path.insert(0, __file__.rsplit("/", 1)[0])
from family_origin import *
from sklearn.linear_model import LogisticRegression
from sklearn.ensemble import GradientBoostingClassifier
from sklearn.metrics import roc_auc_score
R = __file__.rsplit("/", 2)[0] + "/data/"; CM = R + "citrus/Citrus_repeats_class_family.tsv"
C_ = (R + "citrus/14Q044.hap1.fasta.out.gz", CM, R + "genes/citrus.host.bed"); O = (R + "benchmarks/rice/Rice_MSU7.fasta.std7.0.1.out.gz", None, R + "genes/rice.host.bed"); D = (R + "benchmarks/dm6/dm6.dfam4.out.gz", None, R + "genes/dm6.host.bed")
SETS = {"citrus": (R + "citrus/14Q044.hap1.fasta", *C_), "dev2": (R + "citrus/dev2.fasta", *C_), "rice": (R + "work/MSU7_all.con.fa", *O), "rice2": (R + "work/rice2.fa", *O), "dm6": (R + "work/dm6.fa", *D), "dm6_2LX": (R + "work/dm6_2LX.fa", *D),
        "tair": (R + "work/tair.fa", R + "work/tair_te.bed", None, R + "genes/tair.host.bed"), "ce11": (R + "work/ce11.fa", R + "benchmarks/ce11/ce11.dfam4.out.gz", None, R + "genes/ce11.host.bed")}


class Sets(dict):
    def __missing__(self, n):   # a simulated genome; one without repeats has no truth
        p = R + "sim/" + n; f = lambda x: x if os.path.exists(x) else os.devnull
        return (p + ".fasta", f(p + ".truth.bed"), None, f(p + ".genes.bed"))


SETS = Sets(SETS)


def read(name, path):
    """Features and labels, cached beside the feature file."""
    c = path + ".pkl"
    if os.path.exists(c) and os.path.getmtime(c) > os.path.getmtime(path): return pickle.load(open(c, "rb"))
    genome, truth, cm, cds = SETS[name]; T, C = load(genome, truth, cm, cds); rows = []; head = None
    for l in open(path):
        t = l.rstrip("\n").split("\t")
        if head is None: head = t[2:-1]; continue
        iv = []
        for x in t[-1].split(","):
            if x: q, r = x.rsplit(":", 1); b, e = map(int, r.split("-")); iv.append((q.split(":")[0], b, e))
        iv = [x for x in iv if x[0] in T]
        if len(iv) < 2: continue
        _, frac, cd = origin(T, C, iv); rows.append(([float(v) for v in t[2:-1]], frac, cd, sum(e - b for _, b, e in iv), t[0], t[1]))
    pickle.dump((head, rows), open(c, "wb")); return head, rows


def main():
    sets = [a.split("=") for a in sys.argv[1:] if "=" in a]; X, F, H, B, G, I = [], [], [], [], [], []
    # the features in use, in the order of the source; a dump may hold others
    names = re.findall(r'"(\w+)"', re.search(r"NAMES: .*? = \[(.*?)\];", open(__file__.rsplit("/", 2)[0] + "/src/confidence.rs").read(), re.S)[1])
    for n, p in sets:
        head, rows = read(n, p); ix = [head.index(h) for h in names]
        for x, f, h, b, i, c in rows: X.append([x[j] for j in ix]); F.append(f); H.append(h); B.append(b); G.append(n); I.append((i, c))
    X, F, H, B, G = map(np.array, (X, F, H, B, G)); Y = F >= .5; use = Y | (F <= .2)
    base = {"rice2": "rice", "dev2": "citrus", "dm6_2LX": "dm6"}; O_ = np.array([base.get(g, "simulated" if g not in dict(SETS) else g) for g in G])
    # masked genes are the costliest error; simulations are few and small but their truth is exact
    W = np.sqrt(np.minimum(B, 200_000) / 2000) * np.where(Y, 1, np.where(H > .1, 6, .6)) * np.where(O_ == "simulated", 2, 1)
    models = {"logistic": lambda: LogisticRegression(C=1.0, max_iter=20000)}
    for d, n in (((3, 150),) if "--trees" in sys.argv else ()): models[f"trees {n}x{d}"] = lambda d=d, n=n: GradientBoostingClassifier(n_estimators=n, max_depth=d, learning_rate=.06, subsample=.6, min_samples_leaf=25, random_state=1)
    for m, make in models.items():
        print(f"== {m}")
        for g in sorted(set(O_)):
            if len(set(O_)) < 2: break
            tr, te = (O_ != g) & use, (G == g) | ((g == "simulated") & (O_ == g)); f = make().fit(X[tr], Y[tr], sample_weight=W[tr]); p = f.predict_proba(X[te])[:, 1]; u = use[te]
            good, bad, cds = (F * B)[te], ((1 - F) * B)[te], (H * B)[te]
            print(f" {g}: AUC {roc_auc_score(Y[te][u], p[u]):.3f}, by bases {roc_auc_score(Y[te][u], p[u], sample_weight=B[te][u]):.3f}; " + "; ".join(
                f"p>={c}: true {100*good[p>=c].sum()/good.sum():.1f} false {100*bad[p>=c].sum()/bad.sum():.0f} cds {100*cds[p>=c].sum()/max(1,cds.sum()):.0f}" for c in (.3, .5, .7)))
    f = models["logistic"]().fit(X[use], Y[use], sample_weight=W[use])
    print("const BIAS: f32 = %.3f;" % f.intercept_[0])
    print("const W: [f32; NAMES.len()] = [" + ", ".join("%.3f" % w for w in f.coef_[0]) + "];")
    print("mean of genuine and false: " + ", ".join(f"{h} {X[Y][:, i].mean():.2f}/{X[~Y & use][:, i].mean():.2f} w {f.coef_[0][i]:.2f}" for i, h in enumerate(names)))


if __name__ == "__main__": main()
