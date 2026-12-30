#!/usr/bin/env python3
"""bases.py GENOME.fa CACHE ARMS.tsv TANDEM.bed OUTDIR THREADS [--reference curated] [--seqs A,B] [--labels L.tsv]: measure 4, bases against the
curated library, and measure 6 of names, for every arm at once.

Three views, with the same rules for every arm:
  main    interspersed repeats. Left out on both sides: unknown letters, tandem arrays (Tandem Repeats Finder), what the
          reference calls satellite, and simple repeats of the reference that lie in no transposon of it.
  tandem  the same with satellites and arrays counted; only unknown letters and simple repeats of the reference are left out
  hidden  everything that is masked, simple repeats included
Simple rows of an arm count as "not annotated" in the first two. Intervals: bootstrap of blocks along the genome (2000
draws, the same draws for all arms, so that differences are paired). They hold the variation along the genome, not
that between runs of one program; for that there are several seeds.
Writes bases.tsv, differences.tsv, classes.tsv, ages.tsv, copies.tsv, completeness.tsv (how much of its model a copy of the reference
holds); names.tsv and confusion.tsv are about names only. --labels (library_labels.py) corrects the class names of the reference, for these two alone;
names_published.tsv and confusion_published.tsv are the same without.
--reference none: for a genome without a curated library. bases.tsv then gives the masked bases and nothing that needs a
reference, with "none" as its size; the other tables are not written. Satellites are then known from Tandem Repeats Finder alone."""
import argparse, collections, multiprocessing, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from annot import *
VIEWS = ("main", "tandem", "hidden"); CHUNK = 8_000_000; DRAWS = 2000
LENGTHS = [80, 200, 500, 2000]; WHOLE = [10, 25, 50, 80, 95]      # per cent of the model that a copy of the reference holds


def masks(R, G, TR, lo, hi, w=None, s=None):
    """what the reference says and which bases count, per view"""
    w, s = (w, s) if w is not None else R.paint(lo, hi)
    ref = w >= 0; n = np.asarray(G.seq[lo:hi]) == 78; cls = np.zeros(hi - lo, np.uint8); cls[ref] = R.group[R.a["cls"][w[ref]]]
    simple = (s >= 0) & ~ref
    return ref, cls, w, simple, {"main": ~(n | simple | fill(TR, lo, hi) | (cls == GID["Satellite"])), "tandem": ~(n | simple), "hidden": ~n}


def chunk(k):
    lo, hi = k * CHUNK, min(G.total, (k + 1) * CHUNK); w, s = R.paint(lo, hi); ref, cls, w, simple, V = masks(R, G, TR, lo, hi, w, s)
    if KEEP is not None:
        for v in V.values(): v &= fill(KEEP, lo, hi)
    called = cls.copy()
    if len(CALLED): c = CALLED[R.a["name"][w[ref]]]; called[ref] = np.where(c == NOT, cls[ref], c)
    blk = np.arange(lo, hi) // BLOCK; b0 = int(blk[0]); nb = int(blk[-1]) - b0 + 1; blk = ((blk - b0) * 4).astype(np.int32)
    age = np.full(hi - lo, 255, np.uint8); age[ref] = np.searchsorted(AGES, R.a["div"][w[ref]], "right"); out = []
    # copies of the reference that begin here, as far as the chunk reaches
    a = R.a; i, j = np.searchsorted(a["b"], (lo, hi)); c = np.arange(i, j)[~a["simple"][i:j]]; b, e = a["b"][c] - lo, np.minimum(a["e"][c], hi) - lo
    ok = np.r_[0, np.cumsum(V["main"])]; good = (e - b >= 50) & (ok[e] - ok[b] >= .5 * (e - b)); c, b, e = c[good], b[good], e[good]
    ck = np.searchsorted(LENGTHS, e - b, "right") * (len(AGES) + 1) + np.searchsorted(AGES, a["div"][c], "right"); nk = (len(LENGTHS) + 1) * (len(AGES) + 1)
    kn = a["clen"][c] > 0; cw = np.where(kn, np.searchsorted(WHOLE, 100 * (a["ce"][c] - a["cb"][c]) / np.maximum(a["clen"][c], 1), "right"), len(WHOLE) + 1)
    for A in P:
        w, s = A.paint(lo, hi); p = w >= 0; res = {}
        for v in VIEWS:
            r, q = (ref | simple, p | (s >= 0)) if v == "hidden" else (ref, p); x = V[v]
            res[v] = np.bincount((blk + 2 * r + q)[x], minlength=nb * 4).reshape(nb, 4)
        pc = np.zeros(hi - lo, np.uint8); pc[p] = A.group[A.a["cls"][w[p]]]; x = V["main"]
        ng = len(GROUPS); res["conf0"] = np.bincount(cls[x].astype(np.int32) * ng + pc[x], minlength=ng * ng).reshape(ng, ng)
        res["conf"] = np.bincount(called[x].astype(np.int32) * ng + pc[x], minlength=ng * ng).reshape(ng, ng)
        x = x & ref; res["age"] = np.bincount((cls[x].astype(np.int32) * 8 + age[x]) * 2 + p[x], minlength=ng * 16).reshape(ng, 8, 2)
        y = np.r_[0, np.cumsum(p)]; f = (y[e] - y[b]) / np.maximum(1, e - b); res["copies"] = np.stack([np.bincount(ck, minlength=nk), np.bincount(ck, f >= .5, nk), np.bincount(ck, f >= .8, nk)])
        y = np.r_[0, np.cumsum(p & V["main"])]; res["whole"] = np.stack([np.bincount(cw, v, len(WHOLE) + 2) for v in (np.ones(len(c)), ok[e] - ok[b], y[e] - y[b], f >= .5)])
        out.append(res)
    return b0, out


def lower(p):
    """small letters of a masked genome"""
    n = 0
    with (gzip.open(p, "rb") if p.endswith(".gz") else open(p, "rb")) as f:
        while b := f.read(1 << 24): n += sum(b.count(c) for c in b"acgtn") - sum(l.count(c) for l in re.findall(rb">[^\n]*", b) for c in b"acgtn")
    return n


def rates(t):
    """sensitivity, precision, F1 from the columns tn, fp, fn, tp"""
    tn, fp, fn, tp = np.moveaxis(np.asarray(t, float), -1, 0)
    with np.errstate(all="ignore"): return np.stack([tp / (tp + fn), tp / (tp + fp), 2 * tp / (2 * tp + fp + fn)], -1)


if __name__ == "__main__":
    q = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    for x in ("genome", "cache", "arms", "tandem", "out", "threads"): q.add_argument(x)
    q.add_argument("--reference", default="curated"); q.add_argument("--seqs"); q.add_argument("--labels"); z = q.parse_args()
    G = Genome(z.genome, z.cache); L = arms(z.arms); TR = bed(z.tandem, G); os.makedirs(z.out, exist_ok=True)
    KEEP = None if not z.seqs else merged([(G.at[n], G.at[n] + G.len[n]) for n in z.seqs.split(",")])
    NONE = z.reference == "none"
    if not NONE and not any(x["arm"] == z.reference for x in L): raise SystemExit(f"no arm named {z.reference}")
    if NONE and not L: raise SystemExit("no arms")
    get = lambda x: Rows(x["annotation"], G, library(x["library"]) if x["library"] != "-" else None)
    R = Rows(os.devnull, G) if NONE else get(next(x for x in L if x["arm"] == z.reference)); names = [x["arm"] for x in L]; P = [get(x) for x in L]
    NOT = 255; new = dict(l.rstrip("\n").split("\t")[:2] for l in open(z.labels)) if z.labels else {}; CALLED = np.array([GID[group(new[n])] if n in new else NOT for n in R.names] if new else [], np.uint8)
    BLOCK = int(min(1_000_000, max(50_000, G.total // 300)))
    N = G.total // BLOCK + 1; S = [{v: np.zeros((N, 4), np.int64) for v in VIEWS} for _ in P]; T = [collections.defaultdict(int) for _ in P]
    with multiprocessing.get_context("fork").Pool(int(z.threads)) as pool:
        for b0, out in pool.imap(chunk, range((G.total - 1) // CHUNK + 1)):
            for i, res in enumerate(out):
                for v in VIEWS: m = res.pop(v); S[i][v][b0:b0 + len(m)] += m
                for k, m in res.items(): T[i][k] = T[i][k] + m
        low = dict(zip([x["arm"] for x in L if x["masked"] != "-"], pool.map(lower, [x["masked"] for x in L if x["masked"] != "-"], 1)))
    wrong = []
    with open(z.out + "/arms_read.tsv", "w") as o:
        print("arm\trows\tnot_masked_rows\tinterspersed_rows\tbp_of_all_rows\tsmall_letters_in_masked_genome", file=o)
        for n, A in zip(names, P):
            u = int((lambda v: (v[1] - v[0]).sum())(merged(zip(A.a["b"].tolist(), A.a["e"].tolist())))); print(n, len(A.a), A.skipped, int((~A.a["simple"]).sum()), u, low.get(n, "-"), sep="\t", file=o)
            if n in low and abs(low[n] - u) > .01 * max(low[n], u): wrong.append(f"{n}: {u} bp in the rows, {low[n]} small letters")
    if wrong: raise SystemExit("annotation and masked genome do not belong together, or one is incomplete: " + "; ".join(wrong))
    f = lambda v: "-" if v is None or v != v else f"{v:.4f}"
    rng = np.random.default_rng(1); boot = {}
    used = np.flatnonzero(S[0]["hidden"].sum(1)); W = rng.multinomial(len(used), np.full(len(used), 1 / len(used)), DRAWS).astype(float)
    with open(z.out + "/bases.tsv", "w") as o, open(z.out + "/differences.tsv", "w") as d:
        print("view\tarm\treference_bp\tmasked_bp\tsensitivity\tlow\thigh\tprecision\tlow\thigh\tF1\tlow\thigh", file=o); print("view\tarm\tminus\tsensitivity\tlow\thigh\tprecision\tlow\thigh\tF1\tlow\thigh", file=d)
        for v in VIEWS:
            for i, n in enumerate(names):
                t = S[i][v].sum(0)
                if NONE: print(v, n, "none", t[1], *"-" * 9, sep="\t", file=o); continue
                r = rates(t); B = boot[n, v] = rates(W @ S[i][v][used]); c = np.nanpercentile(B, [2.5, 97.5], 0)
                print(v, n, t[2] + t[3], t[1] + t[3], *[f(x) for k in range(3) for x in (r[k], c[0, k], c[1, k])], sep="\t", file=o)
            for i, a in enumerate(names):
                for j, b in enumerate(names):
                    if i == j or NONE or z.reference in (a, b): continue
                    r = rates(S[i][v].sum(0)) - rates(S[j][v].sum(0)); c = np.nanpercentile(boot[a, v] - boot[b, v], [2.5, 97.5], 0)
                    print(v, a, b, *[f(x) for k in range(3) for x in (r[k], c[0, k], c[1, k])], sep="\t", file=d)
    if NONE: os.remove(z.out + "/differences.tsv"); raise SystemExit(0)
    lab = lambda e, u: [f"<{e[0]}{u}"] + [f"{x}-{y}{u}" for x, y in zip(e, e[1:])] + [f">={e[-1]}{u}"]
    with open(z.out + "/classes.tsv", "w") as o, open(z.out + "/ages.tsv", "w") as g, open(z.out + "/copies.tsv", "w") as c, open(z.out + "/completeness.tsv", "w") as h:
        print("class\tarm\treference_bp\tfound", file=o); print("divergence\tclass\tarm\treference_bp\tfound", file=g); print("length\tdivergence\tarm\tcopies\thalf_found\tfound_by_80_percent", file=c); print("share_of_model\tarm\tcopies\treference_bp\tfound\tcopies_half_found", file=h)
        for i, n in enumerate(names):
            for k, a in enumerate(lab(WHOLE, "%") + ["not known"]):
                m = T[i]["whole"][:, k]
                if m[0]: print(a, n, int(m[0]), int(m[1]), f(m[2] / max(1, m[1])), f(m[3] / m[0]), sep="\t", file=h)
            A = T[i]["age"]
            for k in range(1, len(GROUPS)):
                if A[k].sum(): print(GROUPS[k], n, A[k].sum(), f(A[k, :, 1].sum() / A[k].sum()), sep="\t", file=o)
            for k, a in enumerate(lab(AGES, "%")):
                for what, s in [("all", A[:, k].sum(0))] + [(GROUPS[m], A[m, k]) for m in range(1, len(GROUPS))]:
                    if s.sum(): print(a, what, n, s.sum(), f(s[1] / s.sum()), sep="\t", file=g)
            C = T[i]["copies"].reshape(3, len(LENGTHS) + 1, len(AGES) + 1)
            for x, a in enumerate(lab(LENGTHS, "bp")):
                for y, b in enumerate(lab(AGES, "%")):
                    m = C[:, x, y]
                    if m[0]: print(a, b, n, int(m[0]), f(m[1] / m[0]), f(m[2] / m[0]), sep="\t", file=c)
    # names, apart from all of the above
    # names.tsv by the corrected classes of the reference if there are any, names_published.tsv by those it came with
    known = [i for i, g in enumerate(GROUPS) if g not in ("none", "Unknown", "Simple", "RNA", "Satellite")]
    for key, end in (("conf", ""), ("conf0", "_published")):
      with open(z.out + f"/names{end}.tsv", "w") as o, open(z.out + f"/confusion{end}.tsv", "w") as c:
        print("arm\tshared_bp\tshared_unknown\tnamed_by_both_bp\torder_right\tsuperfamily_both_named_bp\tsuperfamily_right\tof_all_named_reference_bp_order_right", file=o); print("arm\treference_class\tcalled\tbp", file=c)
        for i, n in enumerate(names):
            M = T[i][key]; sh = M[known][:, 1:].sum(); K = M[np.ix_(known, known)]; q = [ORDER[GROUPS[k]] for k in known]; full = [x for x, k in enumerate(known) if "/other" not in GROUPS[k]]; F = K[np.ix_(full, full)]
            right = sum(K[x, y] for x in range(len(known)) for y in range(len(known)) if q[x] == q[y])
            print(n, sh, f(M[known, GID["Unknown"]].sum() / max(1, sh)), K.sum(), f(right / max(1, K.sum())), F.sum(), f(np.trace(F) / max(1, F.sum())), f(right / max(1, M[known].sum())), sep="\t", file=o)
            for x in range(len(GROUPS)):
                for y in range(len(GROUPS)):
                    if M[x, y] and (x or y): print(n, GROUPS[x], GROUPS[y], M[x, y], sep="\t", file=c)
