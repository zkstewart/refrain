#!/usr/bin/env python3
"""library_quality.py LIBRARY.fa OUTDIR THREADS [--genome G.fa --cache DIR --annotation X.out|X.gff3 --tandem T.bed] [--evidence DIR]
Measure 6: a library judged by itself; curated ones as well. Names and notes in the library are not read.

same unit    Models that are one tandem unit in another phase, on the other strand, or repeated (multimers). Ordinary tools miss
             them, because no single alignment covers both. Here every model is compared with every model written twice, so that a
             shifted unit aligns across the seam. Two models belong together if each explains 90 % of the other in
             that way and one alignment runs across the seam, by a tenth of a unit or more on both sides, over 80 % of the model (or of two units). Period: smallest shift at which a model repeats itself along its whole length.
contained    ordinary redundancy: 80 (95) % of a model covered at 80 (95) % identity by one that is as long or longer
joined       one model covers 80 % of two others that do not resemble each other, side by side, and copies in the genome do not run
             across the seam (under 10 % of the copies that reach it); breaks: the same test at all places of all models
host         a protein of host.fa fits (E <= 1e-10, 50 residues) better than any transposon protein of te.hmm (see evidence.py)
ends         too far: at least 50 bp at an end that hardly any copy has (under a tenth of the depth next to it, 20 copies);
             too early: copies that reach the end still resemble each other beyond it (30 % of pairs, five copies or more).
             Not counted if another model takes over there (LTR and inner part kept apart) or for tandem units.
             A model that stops early can have the same cause as one split in two: 'continued' gives the number of ends where another model takes over.
use          bases of the genome that each model explains, and how many models make 80 % of them
Units under 50 bp are too short for blastn and are compared by the number of changes between them (any phase and strand). Models under 11 bp
are counted, but not compared. Without an annotation only the
first two and host are done. Best give RepeatMasker output for all libraries.
Writes quality.tsv (figures), models.tsv (one line per model), same_unit.tsv, contained.tsv, joined.tsv."""
import argparse, collections, multiprocessing, os, re, shutil, subprocess, sys, tempfile
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from annot import *
import judge
RC = judge.RC; LONG = 6000                # longer models are no tandem units and are written once


def period(s):
    """smallest shift p at which s resembles itself over all of its length, or 0"""
    L = len(s); K = 6
    if L < 20: return 0
    c = np.array([b"ACGT".find(x) for x in s.encode()]); ok = np.convolve(c < 0, np.ones(K), "valid") == 0; v = np.convolve(np.maximum(c, 0), 4 ** np.arange(K), "valid").astype(np.int64)
    at = np.flatnonzero(ok); key = np.sort(v[at] * (1 << 32) + at); at = key & 0xFFFFFFFF; w = key >> 32; H = np.zeros(L + 1)
    for t in range(1, 41):
        z = w[t:] == w[:-t]
        if not z.any(): break
        H += np.bincount((at[t:] - at[:-t])[z], minlength=L + 1)
    top = int(L / 1.8); w = H[:top + 1].copy(); w[:5] = 0
    if top < 5 or not w.any(): return 0
    sm = np.convolve(w, np.ones(5), "same"); cand = sorted(set(np.argsort(-sm, kind="stable")[:12].tolist())); score = {}
    for p in cand:
        if p < 5: continue
        d = max(2, int(.03 * p)); hit = np.zeros(L, bool)
        k = np.minimum(np.searchsorted(key, key + p - d), len(key) - 1); z = at[(key[k] >= key + p - d) & (key[k] <= key + p + d)]
        for o in range(K): hit[z + o] = True
        h = hit[:L - p]; part = np.array_split(h, 5); score[p] = 0 if min(x.mean() for x in part) < .15 else h.mean()
    m = max(score.values(), default=0)
    if m < .3: return 0
    # neighbouring shifts score alike, because the test allows for insertions; the exact unit is where most words repeat
    p = min(p for p, x in score.items() if x >= .7 * m); d = max(2, int(.03 * p)); return max(range(max(5, p - d), min(top, p + d) + 1), key=lambda x: (w[x], -x))


def edits(q, s):
    """fewest changes that turn q into a piece of s"""
    s = np.frombuffer(s.encode(), np.uint8); k = np.arange(len(s) + 1); d = np.zeros(len(s) + 1, int)
    for c in q.encode():
        n = np.r_[d[0] + 1, np.minimum(d[:-1] + (s != c), d[1:] + 1)]; d = np.minimum.accumulate(n - k) + k
    return int(d.min())


def alike(a, b):
    """are two short models one unit, whatever the phase, strand and number of copies? At most 20 % changes, 10 % under 30 bp"""
    most = lambda x: len(x) * (.2 if min(len(a), len(b)) >= 30 else .1); times = lambda x, y: x * (2 + len(y) // len(x) + 1)
    return any(edits(a, times(y, a)) <= most(a) and edits(y, times(a, y)) <= most(b) for y in (b, b.translate(RC)[::-1]))


def cover(iv):
    t = 0; e = -1
    for a, b in sorted(iv): a = max(a, e); t += max(0, b - a); e = max(e, b)
    return t


def compare(d, names, seqs, T):
    """all models against all models written twice. Hits per pair: (query from, to, subject from, to, minus, identity)"""
    with open(d + "/q.fa", "w") as q, open(d + "/s.fa", "w") as s:
        for i, x in enumerate(seqs): q.write(f">{i}\n{x}\n"); s.write(f">{i}\n{x * (max(2, -(-300 // len(x))) if len(x) <= LONG else 1)}\n")
    subprocess.run(["makeblastdb", "-in", d + "/s.fa", "-dbtype", "nucl", "-out", d + "/s"], check=True, stdout=subprocess.DEVNULL)
    p = subprocess.Popen(["blastn", "-task", "blastn", "-query", d + "/q.fa", "-db", d + "/s", "-word_size", "11", "-reward", "5", "-penalty", "-4", "-gapopen", "8", "-gapextend", "6", "-evalue", "1e-5", "-dust", "no", "-num_threads", T,
                          "-max_target_seqs", "20000", "-outfmt", "6 qseqid sseqid qstart qend sstart send nident length"], stdout=subprocess.PIPE, text=True)
    H = collections.defaultdict(list)
    for l in p.stdout:
        q, s, a, b, x, y, n, k = map(int, l.split("\t")); m = x > y
        if m: x, y = y, x
        if q != s and n >= .7 * k: H[q, s].append((a - 1, b, x - 1, y, m, n / k))
    if p.wait(): raise SystemExit("blastn failed")
    return H


def redundancy(names, seqs, T, out):
    n = len(names); N = [len(s) for s in seqs]
    if not n:      # nothing but units under 11 bp, which a tool may well find in a genome without transposons
        for f, h in (("same_unit", "group\tmodel\tlength\tunit\tcopies_of_unit\tstrand\tphase\tidentity\tarray\tfound_by_cd_hit"), ("contained", "model\tlength\tin\tlength\tcovered\tidentity")): open(f"{out}/{f}.tsv", "w").write(h + "\n")
        return {}, [], {}, {}, [], 0, 0, {}
    with multiprocessing.get_context("fork").Pool(int(T)) as pool: per = pool.map(period, seqs, 50)
    with tempfile.TemporaryDirectory(dir=os.environ.get("TMPDIR")) as d:
        H = compare(d, names, seqs, T); cd = None
        if shutil.which("cd-hit-est"):
            subprocess.run(["cd-hit-est", "-i", d + "/q.fa", "-o", d + "/c", "-c", "0.8", "-n", "5", "-G", "0", "-aS", "0.8", "-r", "1", "-d", "0", "-T", T, "-M", "8000", "-l", "11"], check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL); cd = {}; k = -1
            for l in open(d + "/c.clstr"):
                if l[0] == ">": k += 1
                else: cd[int(re.search(">([0-9]+)", l)[1])] = k
    # same unit: seen from both sides
    def seam(q, s):
        """share of q explained by the repeated s on its better strand; the alignment across the seam; best plain alignment"""
        best = (0, None, 0)
        for m in (False, True):
            h = [x for x in H.get((q, s), []) if x[4] == m and x[5] >= .75]
            if not h: continue
            ln = N[s]; w = max(10, int(.1 * min(ln, N[q]))); x = [y for y in h if y[3] > ln > y[2] and min(ln - y[2], y[3] - ln) >= w and y[1] - y[0] >= .8 * min(N[q], 2 * ln)]
            pl = [min(y[1] - y[0], y[3] - y[2]) for y in h if y[3] <= ln]; c = cover([y[:2] for y in h]) / N[q]
            if c > best[0]: best = (c, max(x, key=lambda y: (y[1] - y[0], -y[2])) if x else None, max(pl, default=0))
        return best
    par = list(range(n))
    def find(i):
        while par[i] != i: par[i] = par[par[i]]; i = par[i]
        return i
    pairs = sorted({(min(p), max(p)) for p in H})
    for a, b in pairs:
        if max(N[a], N[b]) > 20 * (per[a] or N[a]) and max(N[a], N[b]) > 20 * (per[b] or N[b]) and not (per[a] and per[b]): continue
        x, y = seam(a, b), seam(b, a)
        if x[0] < .9 or y[0] < .9 or not (x[1] or y[1]): continue
        if min(x[2], y[2]) >= .9 * max(N[a], N[b]): continue                     # an ordinary duplicate, counted below
        par[find(b)] = find(a)
    # units under 50 bp give too low a score for blastn, however well they fit
    tiny = [i for i in range(n) if N[i] < 50 or 0 < per[i] < 50 and N[i] <= 1000]
    for k, a in enumerate(tiny):
        for b in tiny[k + 1:]:
            if min(per[a] or N[a], per[b] or N[b]) < 50 and find(a) != find(b) and alike(seqs[a], seqs[b]): par[find(b)] = find(a)
    G_ = collections.defaultdict(list)
    for i in range(n): G_[find(i)].append(i)
    groups = sorted((v for v in G_.values() if len(v) > 1), key=lambda v: (-len(v), v[0])); info = {}
    unit = lambda i: per[i] or N[i]
    with open(out + "/same_unit.tsv", "w") as o:
        print("group\tmodel\tlength\tunit\tcopies_of_unit\tstrand\tphase\tidentity\tarray\tfound_by_cd_hit", file=o)
        for g, v in enumerate(groups):
            v = sorted(v, key=lambda i: (N[i], i)); r = v[0]; arr = any(per[i] for i in v); info |= {i: g + 1 for i in v}
            for i in v:
                h = [x for x in H.get((i, r), []) if x[5] >= .7]; h = [x for x in h if x[3] > N[r] > x[2]] or h; z = max(h, key=lambda x: (x[1] - x[0]) * x[5]) if h else None
                print(g + 1, names[i], N[i], unit(i), f"{N[i] / unit(r):.2f}", "-" if i == r or not z else "minus" if z[4] else "plus", "-" if i == r or not z else ((z[3] + z[0]) if z[4] else (z[2] - z[0])) % N[r], "1" if i == r else "-" if not z else f"{z[5]:.3f}", "yes" if arr else "not seen in the models",
                      "-" if cd is None or i == r else "yes" if cd.get(i) == cd.get(r) else "no", sep="\t", file=o)
    con = {}
    with open(out + "/contained.tsv", "w") as o:
        print("model\tlength\tin\tlength\tcovered\tidentity", file=o)
        for (q, s), h in sorted(H.items()):
            if (N[s], -s) < (N[q], -q): continue
            for m in (False, True):
                x = [(y[0], y[1], y[5]) for y in h if y[4] == m and y[3] <= N[s]]
                for t, k in ((.95, 95), (.8, 80)):
                    c = cover([y[:2] for y in x if y[2] >= t]) / N[q]
                    if c >= t and (q not in con or con[q][0] < k): con[q] = (k, s, c, max(y[2] for y in x))
        for q, (k, s, c, i) in sorted(con.items()): print(names[q], N[q], names[s], N[s], f"{c:.3f}", f"{i:.3f}", sep="\t", file=o)
    extra = sum(len(v) - 1 for v in groups); missed = 0
    if cd is not None:
        for v in groups: missed += len({cd.get(i) for i in v}) - 1
    return H, per, info, con, groups, extra, missed, cd


def hosts(names, seqs, ev, T):
    te, ho = {}, {}
    with tempfile.TemporaryDirectory(dir=os.environ.get("TMPDIR")) as d:
        with open(d + "/q.fa", "w") as o, open(d + "/p.fa", "w") as p:
            for i, s in enumerate(seqs): o.write(f">{i}\n{s}\n"); judge.peptides(s, str(i), p)
        if os.path.getsize(d + "/p.fa"):
            subprocess.run(["hmmsearch", "--cpu", T, "--noali", "-Z", "100000", "-E", "1e-5", "--domtblout", d + "/t", "-o", "/dev/null", ev + "/te.hmm", d + "/p.fa"], check=True)
            for l in open(d + "/t"):
                if l[0] == "#": continue
                t = l.split(); i = int(t[0].split("|")[0])
                if float(t[7]) > te.get(i, (0,))[0]: te[i] = (float(t[7]), t[3].split("|")[1])
        if not os.path.exists(ev + "/host.dmnd"): subprocess.run(["diamond", "makedb", "--in", ev + "/host.fa", "-d", ev + "/host", "--quiet"], check=True)
        r = subprocess.run(["diamond", "blastx", "-q", d + "/q.fa", "-d", ev + "/host", "--sensitive", "-e", "1e-10", "-k", "1", "-p", T, "--quiet", "-t", d, "--outfmt", "6", "qseqid", "length", "bitscore", "evalue", "stitle"], check=True, capture_output=True, text=True).stdout
        for l in r.splitlines():
            i, k, b, e, s = l.split("\t")
            if int(k) >= 50 and float(b) > ho.get(int(i), (0,))[0]: ho[int(i)] = (float(b), f"{s[:90]} {e}")
    return te, {i: v for i, v in ho.items() if v[0] > te.get(i, (0,))[0]}


def use(k):
    lo, hi = k * 8_000_000, min(G.total, (k + 1) * 8_000_000); w = R.paint(lo, hi)[0]; x = w >= 0; t = fill(TR, lo, hi); nm = R.a["name"][w[x]]
    return np.bincount(nm, minlength=len(R.names)), np.bincount(nm, t[x], len(R.names))


def copies(i, L):
    """extents of the copies of model i on the model, pieces of one insertion joined"""
    a = R.a[OF[i]:OF[i + 1]]; o = np.lexsort((a["cb"], a["id"])); a = a[o]; new = np.r_[True, a["id"][1:] != a["id"][:-1]] if len(a) else np.zeros(0, bool); s = np.flatnonzero(new)
    return (np.clip(np.minimum.reduceat(a["cb"], s), 0, L), np.clip(np.maximum.reduceat(a["ce"], s), 0, L)) if len(a) else (np.zeros(0, int), np.zeros(0, int))


def profile(i):
    """breaks and overlong ends of one model from the depth of its copies"""
    L = LEN[i]; b, e = copies(i, L); n = len(b); r = dict(copies=n, breaks=[], far5=0, far3=0, span=None)
    if not L or n < 10: return i, r
    d = np.cumsum(np.bincount(b, minlength=L + 1) - np.bincount(e, minlength=L + 1))[:L]; W = 50
    if L >= 300:
        m = (e - b) > 2 * W; sp = np.cumsum(np.bincount(np.minimum(b[m] + W, L), minlength=L + 1) - np.bincount(np.maximum(e[m] - W, 0), minlength=L + 1))[:L]; x = np.arange(100, L - 100)
        side = np.minimum(d[x - W], d[x + W]); q = sp[x] / np.maximum(side, 1); r["span"] = (x, q, side); z = side >= 10
        if z.any() and np.median(q[z]) >= .25:
            p, u = runs(z & (q <= .05)); r["breaks"] = [int(x[(s + t - 1) // 2]) for s, t in zip(p, u)]
    for key, v in (("far5", d), ("far3", d[::-1])):
        k = min(500, L // 2); mx = v[:k].max()
        if mx >= 20:
            low = np.flatnonzero(v[:k] >= .1 * mx); r[key] = int(low[0]) if low[0] >= 50 else 0
    return i, r


def early(i):
    """do copies that reach an end of the model still resemble each other beyond it?"""
    L = LEN[i]; a = R.a[OF[i]:OF[i + 1]]; res = []
    for end in (5, 3):
        z = a[(a["cb"] <= 10) if end == 5 else (a["ce"] >= L - 10)]; pos = []; nxt = 0
        for b, e, m, cb, ce in zip(z["b"], z["e"], z["minus"], z["cb"], z["ce"]): pos.append((int(b), -1, int(b)) if (end == 5) != bool(m) else (int(e), 1, int(e)))
        if len(pos) > 20: pos = [pos[int(k * len(pos) / 20)] for k in range(20)]
        if len(pos) < 5: res.append((len(pos), 0.0, 0.0)); continue
        good = []
        for x, d, _ in pos:
            at, nm = NEXT[d]; nxt += bool((nm[np.searchsorted(at, x - 15):np.searchsorted(at, x + 15, "right")] != i).any()); s = judge.walk(x, d, 25)
            if np.sort(np.bincount(s, minlength=5)[:4])[::-1][:2].sum() < 23: good.append((x, d))
        pr = [(good[p], good[q]) for p in range(len(good)) for q in range(p)]
        sc = judge.extend(pr, 100, 10)[2] if len(good) >= 5 else np.zeros(1); res.append((len(good), float((sc >= 25).mean()), nxt / len(pos)))
    return i, res


if __name__ == "__main__":
    q = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter); q.add_argument("library"); q.add_argument("out"); q.add_argument("threads")
    for x in ("genome", "cache", "annotation", "tandem", "evidence"): q.add_argument("--" + x)
    z = q.parse_args(); T = z.threads; Lb = library(z.library); names = [n for n in Lb if len(Lb[n][1]) >= 11]; seqs = [Lb[n][1] for n in names]; os.makedirs(z.out, exist_ok=True); n = len(names); N = [len(s) for s in seqs]
    H, per, info, con, groups, extra, missed, cd = redundancy(names, seqs, T, z.out)
    Q = [("models", len(Lb)), ("bases", sum(N)), ("median_length", int(np.median(N)) if N else 0), ("tandem_models", sum(p > 0 for p in per)), ("same_unit_groups", len(groups)), ("same_unit_superfluous", extra), ("of_these_missed_by_cd_hit", missed if cd is not None else "-"),
         ("contained_80", len(con)), ("contained_95", sum(v[0] == 95 for v in con.values())), ("cd_hit_80_superfluous", n - len(set(cd.values())) if cd is not None else "-")]
    te, ho = hosts(names, seqs, z.evidence, T) if z.evidence and n else ({}, {})
    if z.evidence: Q += [("host_gene_models", len(ho)), ("with_transposon_protein", len(te))]
    M = {i: {} for i in range(n)}; pro = {}; joined = []
    if z.annotation:
        G = judge.G = Genome(z.genome, z.cache); R = Rows(z.annotation, G, Lb); TR = bed(z.tandem, G); bp = np.zeros(len(R.names)); tr = np.zeros(len(R.names))
        with multiprocessing.get_context("fork").Pool(int(T)) as pool:
            for a, b in pool.imap(use, range((G.total - 1) // 8_000_000 + 1)): bp += a; tr += b
        idx = {x: i for i, x in enumerate(names)}; to = np.array([idx.get(x, -1) for x in R.names] or [-1]); R.a["name"] = to[R.a["name"]]; a = R.a[(~R.a["simple"]) & (R.a["name"] >= 0)]
        o = np.argsort(a["e"], kind="stable"); NEXT = {1: (a["b"], a["name"]), -1: (a["e"][o], a["name"][o])}; R.a = a[np.argsort(a["name"], kind="stable")]; OF = np.searchsorted(R.a["name"], np.arange(n + 1)); LEN = N; share = np.zeros(n); arr = np.zeros(n)
        for k, i in enumerate(to):
            if i >= 0: share[i] += bp[k]; arr[i] += tr[k]
        arr = arr / np.maximum(share, 1); isarr = [bool(per[i]) or arr[i] >= .5 for i in range(n)]
        with multiprocessing.get_context("fork").Pool(int(T)) as pool:
            pro = dict(pool.map(profile, range(n), 20)); ends = dict(pool.map(early, [i for i in range(n) if not isarr[i]], 5))
        # joined families, seen by two other models of the library
        on = collections.defaultdict(list); like = lambda a, b: max(cover([x[:2] for x in H.get((a, b), [])]) / N[a], cover([x[:2] for x in H.get((b, a), [])]) / N[b])
        for (a, m), h in H.items():
            if N[a] < 80 or N[m] < N[a] + 80 or isarr[m]: continue
            for mn in (False, True):
                x = [y for y in h if y[4] == mn and y[3] <= N[m] and y[5] >= .8]
                if not x: continue
                t = max(x, key=lambda y: (y[1] - y[0], -y[2])); lo, hi = (t[2] - (N[a] - t[1]), t[3] + t[0]) if mn else (t[2] - t[0], t[3] + N[a] - t[1]); x = [y for y in x if y[2] >= lo - .15 * N[a] and y[3] <= hi + .15 * N[a]]
                if cover([y[:2] for y in x]) >= .8 * N[a]: on[m].append((min(y[2] for y in x), max(y[3] for y in x), a))
        with open(z.out + "/joined.tsv", "w") as o:
            print("model\tlength\tleft\tfrom\tto\tright\tfrom\tto\tcopies_across\tcopies_beside", file=o)
            for m, v in sorted(on.items()):
                v.sort(); best = None
                for x in v:
                    for y in v:
                        if y[0] < x[1] - .1 * min(x[1] - x[0], y[1] - y[0]) or y[0] - x[1] > 200 or like(x[2], y[2]) > .2: continue
                        sp = pro[m]["span"]
                        if sp is None: continue
                        w = (sp[0] >= min(x[1], y[0]) - 60) & (sp[0] <= max(x[1], y[0]) + 60) & (sp[2] >= 10)
                        if not w.any(): continue
                        k = np.flatnonzero(w)[sp[1][w].argmin()]; r = (sp[1][k], x, y, int(round(sp[1][k] * sp[2][k])), int(sp[2][k]))
                        if r[0] < .1 and (best is None or r[0] < best[0]): best = r
                if best: joined.append(m); _, x, y, a, b = best; print(names[m], N[m], names[x[2]], *x[:2], names[y[2]], *y[:2], a, b, sep="\t", file=o)
        tot = share.sum(); c = np.cumsum(np.sort(share)[::-1]); lng = [i for i in range(n) if pro[i]["copies"] >= 10 and not isarr[i]]; far = [i for i in lng if pro[i]["far5"] or pro[i]["far3"]]; test = [(i, k) for i in ends for k in (0, 1) if ends[i][k][0] >= 5]
        cont = [(i, k) for i, k in test if ends[i][k][2] >= .5]; soon = [(i, k) for i, k in test if ends[i][k][1] >= .3 and ends[i][k][2] < .5]
        Q += [("masked_by_models_bp", int(tot)), ("models_for_80_percent", int(np.searchsorted(c, .8 * tot)) + 1 if tot else 0), ("models_for_95_percent", int(np.searchsorted(c, .95 * tot)) + 1 if tot else 0), ("models_without_a_base", int((share == 0).sum())), ("models_under_3_copies", sum(pro[i]["copies"] < 3 for i in range(n))),
              ("bp_of_host_gene_models", int(sum(share[i] for i in ho))), ("array_models", sum(isarr)), ("same_unit_groups_of_arrays", sum(any(isarr[i] for i in v) for v in groups)), ("same_unit_superfluous_of_arrays", sum(len(v) - 1 for v in groups if any(isarr[i] for i in v))), ("bp_of_array_models", int(sum(share[i] for i in range(n) if isarr[i]))), ("models_with_10_copies", len(lng)), ("joined_seen_by_two_models", len(joined)), ("models_with_breaks", sum(bool(pro[i]["breaks"]) for i in lng)),
              ("models_with_an_end_too_far", len(far)), ("ends_tested", len(test)), ("ends_too_early", len(soon)), ("ends_continued_by_another_model", len(cont))]
    with open(z.out + "/models.tsv", "w") as o:
        print("model\tlength\tperiod\tsame_unit_group\tcontained_in\tte_protein\thost_protein" + ("\tgenome_bp\tshare\tin_arrays\tcopies\tbreaks\ttoo_far_5\ttoo_far_3\talike_beyond_5\talike_beyond_3\tcontinued_5\tcontinued_3" if z.annotation else ""), file=o)
        for i in range(n):
            v = [names[i], N[i], per[i], info.get(i, "-"), names[con[i][1]] if i in con else "-", te[i][1] if i in te else "-", ho[i][1] if i in ho else "-"]
            if z.annotation:
                p = pro[i]; e = ends.get(i, [(0, 0, 0)] * 2); v += [int(share[i]), f"{share[i] / max(1, tot):.5f}", f"{arr[i]:.2f}", p["copies"], ",".join(map(str, p["breaks"])) or "-", p["far5"], p["far3"], *(f"{x[1]:.2f}" if x[0] >= 5 else "-" for x in e), *(f"{x[2]:.2f}" if x[0] >= 5 else "-" for x in e)]
            print(*v, sep="\t", file=o)
    with open(z.out + "/quality.tsv.part", "w") as o: o.writelines(f"{k}\t{v}\n" for k, v in Q)
    os.replace(z.out + "/quality.tsv.part", z.out + "/quality.tsv")
