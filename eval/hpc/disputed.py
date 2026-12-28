#!/usr/bin/env python3
"""What only one arm reports against the reference: real repeats or not?

disputed.py sample GENOME.fa CACHE ARMS.tsv TANDEM.bed HOSTGENES OUTDIR THREADS --pairs A,B[;A,C] [--n 200] [--seed 1] [--seqs X,Y]
  Bases counted as in view "main" of bases.py. Strata of each pair: only the first arm, only the second, both (all not in the
  reference), and missed (in the reference, in neither arm). Pieces are drawn in proportion to their bases:
  first families, by systematic sampling, then a piece of the family, then a window of at most 1 kb in it. A family gives
  at most three loci, whose weights stand for all bases of it, so that no family fills the sample and the shares
  still are shares of bases. Pieces under 80 bp are not judged but counted. Three controls with the same lengths are mixed in: copies of the reference,
  sequence that nobody reports, and coding sequence of HOSTGENES (groups.bed of gene_groups.py, groups 1 to 3, sorted
  by evidence of its own; or GFF3, of which genes named as transposons are left out).
  Writes loci.tsv, shuffled, with nothing but id and place, for judge.py; and key.tsv, which says where each came from. A person who judges should not open key.tsv.
  --reference none: for a genome without a curated library. Then there is no "missed" and no control of known copies, and every base of
  an arm is judged, also what a reference would have confirmed.
disputed.py estimate OUTDIR VERDICTS.tsv
  joins both and writes controls.tsv, strata.tsv and judged.tsv. VERDICTS.tsv is verdict.tsv of judge.py, or a table of a person with the columns id and verdict
  (repeat, not, unclear, tandem). judged.tsv gives, for each arm of a pair, precision and sensitivity
    low, high  after judging; what is unclear or under 80 bp counts as wrong (low) or as right (high). This range is the result; of sensitivity the second end may be the smaller.
    as_is      against the reference as it stands
    if_as_easy_as_known  what it would be if disputed copies were as easy to recognise as known ones, and short pieces like the rest: the share
               called repeat, set right by the rates of the judge on known copies and on sequence that nobody reports (this contains
               real repeats too, so the second rate is an upper bound). They are not that easy ("missed by both" in controls.tsv),
               so it is rather too low, and not equally so for both arms. It is no result.
  Without a reference there is one measure, precision_all_judged, which is not to be compared with precision: the judge overlooks some real
  repeats, and here none is known beforehand.
  Sensitivity is that against the reference plus all that was found to be real in the strata. 95 % intervals: bootstrap over loci and controls. In simulated strata
  whose loci share the verdict of their family, few large families or many small ones, they held the true share in 95 % of draws or more. They do
  not hold an error of the judge about a whole large family: look at the families with most weight in key.tsv."""
import argparse, collections, json, multiprocessing, os, re, sys, urllib.parse
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from annot import *
SHORT, WIDE, PER = 80, 1000, 3
WORDS = re.compile(r"transpos|retro|gag|pol protein|polyprotein|integrase|reverse transcript|copia|gypsy|helitron|\bTE\b|repeat element", re.I)


def pieces(k):
    from bases import masks, CHUNK
    lo, hi = k * CHUNK, min(G.total, (k + 1) * CHUNK); w, s = R.paint(lo, hi); r, cls, w, simple, V = masks(R, G, TR, lo, hi, w, s); x = V["main"]; out = []
    if KEEP is not None: x &= fill(KEEP, lo, hi)
    D = {n: A.paint(lo, hi) for n, A in P.items()}; any_ = r | simple
    for v in D.values(): any_ |= (v[0] >= 0) | (v[1] >= 0)
    near = np.r_[0, np.cumsum(r)]
    for i, (a, b) in enumerate(PAIRS):
        pa, pb = D[a][0], D[b][0]; na, nb = P[a].a["name"], P[b].a["name"]; nr = R.a["name"]
        for st, y, fam in (("only_" + a, x & ~r & (pa >= 0) & (pb < 0), (pa, na)), ("only_" + b, x & ~r & (pb >= 0) & (pa < 0), (pb, nb)), ("both", x & ~r & (pa >= 0) & (pb >= 0), (pa, na)), ("missed", x & r & (pa < 0) & (pb < 0), (w, nr))):
            z = np.zeros(hi - lo + 2, np.int32); z[1:-1][y] = fam[1][fam[0][y]] + 1; d = np.flatnonzero(np.diff(z))
            for p, q in zip(d, d[1:]):
                f = z[p + 1]
                if f: out.append((i, st, p + lo, q + lo, int(f) - 1, bool(near[min(hi - lo, q + 10)] - near[q] or near[p] - near[max(0, p - 10)])))
    b, e = runs(~any_ & x); back = [(p + lo, q + lo) for p, q in zip(b.tolist(), e.tolist()) if q - p >= SHORT]
    z = np.where(x & r, w, -1) + 1; d = np.flatnonzero(np.diff(np.r_[0, z, 0])); known = [(int(p) + lo, int(q) + lo, int(z[p]) - 1) for p, q in zip(d, d[1:]) if z[p] and q - p >= SHORT]
    t = {(i, a): [int((x & (D[a][0] >= 0)).sum()), int((x & r & (D[a][0] >= 0)).sum())] for i, pr in enumerate(PAIRS) for a in pr}
    return out, back, known, t, int((x & r).sum())


def draw(rng, V, n):
    """V: (start, end, family). Loci with weights in bases."""
    F = collections.defaultdict(list)
    for v in V: F[v[2]].append(v)
    fs = sorted(F); size = np.array([sum(v[1] - v[0] for v in F[f]) for f in fs], float); o = rng.permutation(len(fs)); cum = np.cumsum(size[o]); tot = size.sum(); m = n
    u = rng.random()
    while True:
        step = tot / m; hit = np.searchsorted(cum, (np.arange(m) + u) * step, "right"); c = collections.Counter(np.minimum(hit, len(fs) - 1).tolist()); got = sum(min(PER, x, len(F[fs[o[i]]])) for i, x in c.items())
        if got >= n or m >= 20 * n: break
        m = int(m * 1.15) + 1
    out = []
    for i, x in sorted(c.items()):
        v = F[fs[o[i]]]; L = np.array([b - a for a, b, *_ in v], float); k = min(PER, x, len(v))
        for j in rng.choice(len(v), k, False, L / L.sum()): out.append((*window(rng, *v[j][:2]), x * step / k, v[j]))
    return out


def window(rng, b, e, w=None):
    w = min(WIDE, e - b) if w is None else w; s = b + int(rng.integers(0, e - b - w + 1)); return s, s + w


def host_exons(path):
    skip, par, v = set(), {}, []
    for l in op(path):
        t = l.rstrip("\n").split("\t")
        if t[0] not in G.at: continue
        if len(t) < 9:
            if len(t) >= 3 and (len(t) < 5 or t[4] not in NOT_HOST): v.append((G.at[t[0]] + int(t[1]), G.at[t[0]] + int(t[2]), t[3] if len(t) > 3 else ""))
            continue
        a = dict(x.strip().split("=", 1) for x in t[8].split(";") if "=" in x); i, p = a.get("ID", ""), a.get("Parent", ""); par[i] = p
        if WORDS.search(urllib.parse.unquote(t[8])): skip |= {i, p}
        if t[2] == "CDS": v.append((G.at[t[0]] + int(t[3]) - 1, G.at[t[0]] + int(t[4]), p.split(",")[0]))
    def bad(g):
        while g:
            if g in skip: return True
            g = par.get(g, "").split(",")[0]
        return False
    return [x for x in v if not bad(x[2])]


def matched(rng, V, L, n):
    """n windows with lengths drawn from L in items (start, end, family) drawn by their bases, at most three per family"""
    V = sorted(V); s = np.array([b - a for a, b, _ in V], float); o = np.argsort(s, kind="stable"); so = s[o]; c = np.cumsum(so); out, seen = [], collections.Counter()
    for _ in range(60 * n):
        if len(out) == n or not V or not L: break
        w = int(L[rng.integers(len(L))]); i = int(np.searchsorted(so, w)); lo = c[i - 1] if i else 0
        if i >= len(V): continue
        j = o[min(len(V) - 1, int(np.searchsorted(c, lo + rng.random() * (c[-1] - lo), "right")))]; v = V[j]
        if seen[v[2]] >= (PER if v[2] != "" else 1 << 30): continue
        seen[v[2]] += 1; out.append((*window(rng, v[0], v[1], w), 1.0, (*v, False)))
    return out


def sample(z):
    global G, R, P, TR, KEEP, PAIRS
    G = Genome(z.genome, z.cache); A = {x["arm"]: x for x in arms(z.arms)}; TR = bed(z.tandem, G); PAIRS = [tuple(p.split(",")) for p in z.pairs.split(";")]; os.makedirs(z.out, exist_ok=True)
    KEEP = None if not z.seqs else merged([(G.at[n], G.at[n] + G.len[n]) for n in z.seqs.split(",")]); get = lambda x: Rows(x["annotation"], G, library(x["library"]) if x["library"] != "-" else None)
    R = Rows(os.devnull, G) if z.reference == "none" else get(A[z.reference]); P = {n: get(A[n]) for n in sorted({x for p in PAIRS for x in p})}
    from bases import CHUNK
    S = collections.defaultdict(list); back, known = [], []; tot = collections.defaultdict(lambda: [0, 0]); ref = 0
    with multiprocessing.get_context("fork").Pool(int(z.threads)) as pool:
        for out, b, kn, t, r in pool.imap(pieces, range((G.total - 1) // CHUNK + 1)):
            for i, st, p, q, f, edge in out:
                while p < q:                                            # not across two sequences
                    e = min(q, G.bounds(p)[1]); S[i, st].append((int(p), int(e), f, edge)); p = e
            back += [(int(p), int(q), "") for p, q in b if G.bounds(p) == G.bounds(q - 1)]; known += kn; ref += r
            for k, v in t.items(): tot[k][0] += v[0]; tot[k][1] += v[1]
    rng = np.random.default_rng(z.seed); K, info = [], []
    for (i, st), V in sorted(S.items()):
        n = lambda x: sum(b - a for a, b, *_ in x); long = [v for v in V if v[1] - v[0] >= SHORT]
        info.append(dict(pair=i, stratum=st, bp=n(V), long_bp=n(long), edge_bp=n([v for v in V if v[3]]), families=len({v[2] for v in V})))
        if long: K += [(i, st, *x) for x in draw(rng, long, z.n)]
    L = [x[3] - x[2] for x in K]
    a = R.a; inside = lambda b: KEEP is None or fill(KEEP, b, b + 1).all(); row = {(b, e): i for b, e, i in known}
    C = {"known": [(b, e, int(a["name"][i])) for b, e, i in known if G.bounds(b) == G.bounds(e - 1)], "background": back, "host": [x for x in host_exons(z.genes) if inside(x[0])] if z.genes != "-" else []}
    for k, v in C.items(): K += [(-1, k, *x) for x in matched(rng, v, L, z.n)]
    o = rng.permutation(len(K)); names = [(P[a].names, P[b].names) for a, b in PAIRS]
    with open(z.out + "/loci.tsv", "w") as l, open(z.out + "/key.tsv", "w") as k:
        print("id\tsequence\tstart\tend", file=l); print("id\tpair\tstratum\tweight_bp\tpiece_bp\tbeside_reference\tfamily\tdivergence", file=k)
        for m, x in enumerate(o):
            i, st, b, e, w, v = K[x]; q, p = G.where(b); print(f"L{m + 1:05d}", q, p, p + e - b, sep="\t", file=l); f = v[2]; dv = "-"
            if i >= 0: f = names[i][0][f] if st in ("only_" + PAIRS[i][0], "both") else names[i][1][f] if st != "missed" else R.names[f]
            elif st == "known": j = row[v[0], v[1]]; dv = f"{a['div'][j]:.1f}"; f = R.names[f]
            print(f"L{m + 1:05d}", ",".join(PAIRS[i]) if i >= 0 else "control", st, f"{w:.1f}", v[1] - v[0], int(v[3]), f or "-", dv, sep="\t", file=k)
    json.dump(dict(pairs=PAIRS, strata=info, totals=[[i, n, *v] for (i, n), v in sorted(tot.items())], reference=ref if z.reference != "none" else None, seed=z.seed, n=z.n), open(z.out + "/sample.json", "w"), indent=1)
    print(f"{len(K)} loci: " + ", ".join(f"{k[1]} {v}" for k, v in sorted(collections.Counter((x[0], x[1]) for x in K).items())))


def estimate(z):
    J = json.load(open(z.out + "/sample.json")); rows = lambda p: [dict(zip(h, l.rstrip("\n").split("\t"))) for t in [open(p)] for h in [next(t).rstrip("\n").split("\t")] for l in t]
    V = {r["id"]: r["verdict"] for r in rows(z.verdicts)}; no4 = {r["id"]: r.get("without_genes") for r in rows(z.verdicts)}; K = [r | {"v": V[r["id"]]} for r in rows(z.out + "/key.tsv") if V.get(r["id"])]; A = sum(1 for _ in rows(z.out + "/key.tsv")); rng = np.random.default_rng(2); N = 4000; f = lambda x: "-" if x != x else f"{x:.4f}"
    if len(K) < A: print(f"only {len(K)} of {A} loci have a verdict; that is sound only if they were not chosen")
    if {r["v"] for r in K} - {"repeat", "not", "unclear", "tandem"}: raise SystemExit(f"{z.verdicts}: strange verdicts {sorted({r['v'] for r in K})}")
    def shares(q):
        """share called repeat, unclear, other, with all bootstrap draws"""
        w = np.array([float(r["weight_bp"]) for r in q]); m = np.array([[r["v"] == "repeat", r["v"] == "unclear", r["v"] in ("not", "tandem")] for r in q], float).reshape(-1, 3)
        if not len(q): return np.full(3, np.nan), np.full((N, 3), np.nan)
        i = rng.integers(0, len(q), (N, len(q))); return w @ m / w.sum(), np.einsum("ij,ijk->ik", w[i], m[i]) / w[i].sum(1)[:, None]
    ci = lambda b: ["-", "-"] if np.isnan(b).all() else [f(x) for x in np.nanpercentile(b, [2.5, 97.5])]
    ctl = {k: shares([r for r in K if r["pair"] == "control" and r["stratum"] == k]) for k in ("known", "background", "host")}
    with open(z.out + "/controls.tsv", "w") as o:
        print("control\tloci\tcalled_repeat\tlow\thigh\tunclear", file=o)
        kn = [r for r in K if r["stratum"] == "known" and r["pair"] == "control"]; sets = [("known", kn)] + [(f"known, divergence {a}-{b}%", [r for r in kn if a <= float(r["divergence"]) < b]) for a, b in ((0, 5), (5, 10), (10, 20), (20, 100))] + \
            [(f"known, {a}-{b} bp", [r for r in kn if a <= int(r["piece_bp"]) < b]) for a, b in ((80, 200), (200, 1000), (1000, 10 ** 9))] + [(k, [r for r in K if r["stratum"] == k and r["pair"] == "control"]) for k in ("background", "host")]
        # the genes of this control are known to the judge from the same annotation (rule 4); this is what it says without
        sets.append(("host, judged without the gene annotation", [r | {"v": no4[r["id"]]} for r in sets[-1][1] if no4[r["id"]]]))
        # copies of the reference that neither arm found are as hard to see as disputed ones, and often only the edge of a copy; as far as the
        # reference is right there, this is how much the judge recognises of such sequence. if_as_easy_as_known takes the easier "known"
        sets += [(f"missed by both, {','.join(p)}", [r for r in K if r["stratum"] == "missed" and r["pair"] == ",".join(p)]) for p in J["pairs"]]
        for n, q in sets:
            if q: s, b = shares(q); print(n, len(q), f(s[0]), *ci(b[:, 0]), f(s[1]), sep="\t", file=o)
    sn, bs = ctl["known"][0][0], ctl["known"][1][:, 0]; fp, bf = ctl["background"][0][0], ctl["background"][1][:, 0]
    np.seterr(divide="ignore", invalid="ignore"); fix = lambda x, a, b: np.clip((x - b) / np.maximum(a - b, .05), 0, 1)
    with open(z.out + "/strata.tsv", "w") as o, open(z.out + "/judged.tsv", "w") as c:
        print("pair\tstratum\tbp\tunder_80bp\tbeside_reference_bp\tfamilies\tloci\trepeat\tunclear\tnot\ttandem\tshare_repeat\tlow\thigh\tshare_if_as_easy_as_known\tlow\thigh", file=o); print("pair\tarm\tmeasure\tlow\tlow_from\tlow_to\thigh\thigh_from\thigh_to\tas_is\tif_as_easy_as_known\tif_as_easy_as_known_from\tif_as_easy_as_known_to", file=c)
        for i, p in enumerate(J["pairs"]):
            T = {}
            for s in (x for x in J["strata"] if x["pair"] == i):
                q = [r for r in K if r["pair"] == ",".join(p) and r["stratum"] == s["stratum"]]; m, b = shares(q) if q else (np.zeros(3), np.zeros((N, 3))); g = s["long_bp"]; sh = s["bp"] - g; n = collections.Counter(r["v"] for r in q)
                x, bx = fix(m[0], sn, fp), fix(b[:, 0], bs, bf)
                T[s["stratum"]] = dict(bp=s["bp"], low=(m[0] * g, b[:, 0] * g), high=((m[0] + m[1]) * g + sh, (b[:, 0] + b[:, 1]) * g + sh), alike=(x * s["bp"], bx * s["bp"]))
                print(",".join(p), s["stratum"], s["bp"], sh, s["edge_bp"], s["families"], len(q), n["repeat"], n["unclear"], n["not"], n["tandem"], f(m[0]), *ci(b[:, 0]), f(x), *ci(bx), sep="\t", file=o)
            z0 = dict(bp=0, low=(0, 0), high=(0, 0), alike=(0, 0)); get = lambda k: T.get(k, z0); tot = {n: (a, b) for j, n, a, b in J["totals"] if j == i}; ref = J["reference"]
            part = lambda x, y: np.divide(x, y, dtype=float)      # an arm that masks nothing has no precision (0 of 0), and that is no error
            for a, other in (p, p[::-1]):
                M, tp = tot[a]; E = {}
                for k in ("low", "high", "alike"):
                    E[k] = [(part(tp + get("only_" + a)[k][y] + get("both")[k][y], M), part(tp + get("only_" + a)[k][y] + get("both")[k][y], (ref or 0) + get("only_" + a)[k][y] + get("only_" + other)[k][y] + get("both")[k][y])) for y in (0, 1)]
                for y, n in ((0, "precision"), (1, "sensitivity")) if ref is not None else ((0, "precision_all_judged"),):
                    v = [n]
                    for k in ("low", "high", "alike"): v += [f(E[k][0][y]), *ci(np.broadcast_to(E[k][1][y], (N,)))]
                    v.insert(7, f(part(tp, M if y == 0 else ref)) if ref is not None else "-")
                    print(",".join(p), a, *v, sep="\t", file=c)


if __name__ == "__main__":
    q = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter); u = q.add_subparsers(dest="do", required=True)
    a = u.add_parser("sample"); b = u.add_parser("estimate")
    for x in ("genome", "cache", "arms", "tandem", "genes", "out", "threads"): a.add_argument(x)
    a.add_argument("--pairs", required=True); a.add_argument("--n", type=int, default=200); a.add_argument("--seed", type=int, default=1); a.add_argument("--seqs"); a.add_argument("--reference", default="curated")
    b.add_argument("out"); b.add_argument("verdicts"); z = q.parse_args(); sample(z) if z.do == "sample" else estimate(z)
