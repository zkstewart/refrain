#!/usr/bin/env python3
"""judge.py GENOME.fa CACHE LOCI.tsv TANDEM.bed GENES EVIDENCE OUTDIR THREADS: is this sequence an interspersed repeat?

LOCI.tsv holds id, sequence, start, end and nothing else: the judge cannot know which tool reported a locus, or whether any did. It
uses no annotation, no library and no profile of either tool. From the bare locus (up to 1 kb) it searches the genome
with blastn, extends up to 24 copies in both directions until the resemblance ends (banded alignment, x-drop, at most 10 kb), and notes:
  independent  copies whose surroundings resemble neither those of the locus nor those of another copy. A duplicated
               segment counts once, however often it was copied with its surroundings; but one of which three or more copies
               end at the same places cannot be told from a family, and its copies count
  ends         how many independent copies end within the same 11 bp, left and right
  tsd          exact repeats of 5-20 bp beside the ends of the same copy, against the rate between ends of different copies
  te, host     best transposon protein (EVIDENCE/te.hmm) in the locus or in what at least two copies share around it,
               best host protein (EVIDENCE/host.fa) in the locus; GENES (groups.bed of gene_groups.py without its groups 4 and 5,
               else GFF3 or GTF; '-' for none): share that is coding
  tandem       array by Tandem Repeats Finder; or most copies have the same part of the locus three more times close by
The rule, first match counts; fixed on rice and fly with known copies and known genes, before any sealed genome was judged:
  1 tandem array by Tandem Repeats Finder                                                              tandem
  2 transposon protein that fits better than any host protein, in the locus, or around it with an independent copy   repeat
    (then: most copies in arrays                                                                        tandem)
  3 host protein over 150 bp or half of the locus                                                      not
  4 coding by the gene annotation for half of its length, fewer than 8 independent copies, no tsd      not
  5 8 or more independent copies                                                                       repeat
  6 3 to 7 independent copies, 3 with a common end or a tsd                                             repeat
  7 2 to 7 independent copies                                                                          unclear
  8 anything else                                                                                      not
Writes verdict.tsv and blind.txt, which shows a person the same evidence with the ends of the copies written out."""
import collections, gzip, multiprocessing, os, re, subprocess, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from annot import *
PIECE = 100_000; COPIES = 24; LIMIT = 10_000; NEAR = 5
CODE = np.full(256, 4, np.uint8); CODE[[65, 67, 71, 84]] = 0, 1, 2, 3; COMP = np.array([3, 2, 1, 0, 4], np.uint8); LET = np.frombuffer(b"ACGTN-", np.uint8)
RC = str.maketrans("ACGTN", "TGCAN")
AA = dict(zip([a + b + c for a in "TCAG" for b in "TCAG" for c in "TCAG"], "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"))


def walk(x, d, L):
    """codes of L bases from boundary x to the right (d = 1) or to the left as the other strand reads (d = -1)"""
    lo, hi = G.bounds(min(max(x if d > 0 else x - 1, 0), G.total - 1)); out = np.full(L, 4, np.uint8)
    if d > 0: s = CODE[np.asarray(G.seq[x:min(hi, x + L)])]
    else: s = COMP[CODE[np.asarray(G.seq[max(lo, x - L):x])]][::-1]
    out[:len(s)] = s; return out


def extend(P, L, band, X=25):
    """P: ((x, d), (y, e)) pairs of boundaries and directions. How far both sides resemble each other: bases used on each side, score.
    Match 1, mismatch -1, gap -2 per base; the band follows the best path. L: most bases of the first side, one number or one per pair."""
    most = np.broadcast_to(np.asarray(L, np.int64), len(P)); L = int(most.max()) if len(P) else 0
    N = len(P); best = np.zeros(N, np.int32); bi = np.zeros(N, np.int32); bj = np.zeros(N, np.int32)
    if not N: return bi, bj, best
    B = 2 * band + 1; col = np.arange(B, dtype=np.int32); gap = 2 * col
    for at in range(0, N, 3000):
        q = P[at:at + 3000]; n = len(q); live = np.arange(at, at + n); M = 256; Q = np.stack([walk(*a, M) for a, _ in q]); S = np.stack([walk(*b, M + 2 * band + 200) for _, b in q])
        off = np.zeros(n, np.int32); H = np.where(col >= band, -2 * (col - band), -9999).astype(np.int32)[None].repeat(n, 0); s = np.zeros(n, np.int32)
        bs, i0, j0 = best[at:at + n].copy(), np.zeros(n, np.int32), np.zeros(n, np.int32)
        for i in range(1, L + 1):
            if i > Q.shape[1]:                                        # fetch more only for what is still alive
                M = min(L, 4 * Q.shape[1]); Q = np.stack([walk(*P[k][0], M) for k in live]); S = np.stack([walk(*P[k][1], M + 2 * band + 200 + M // 4) for k in live])
            off += s; j = i + off[:, None] + col - band               # bases of the other side used
            D = np.full((len(live), B + 4), -9999, np.int32); D[:, 2:-2] = H; k = col + s[:, None] + 2
            r = np.arange(len(live))[:, None]; y = np.clip(j - 1, 0, S.shape[1] - 1); c = S[r, y]; u = Q[:, i - 1:i]
            m = np.where((c == u) & (c < 4), 1, -1); m[(j < 1) | (j > S.shape[1])] = -9999
            H = np.maximum(D[r, k] + m, D[r, k + 1] - 2); H = np.maximum.accumulate(H + gap, 1) - gap
            a = H.argmax(1); top = H[np.arange(len(live)), a]; up = top > bs
            bs = np.where(up, top, bs); i0 = np.where(up, i, i0); j0 = np.where(up, i + off + a - band, j0); s = np.where(a > band + 4, 1, np.where(a < band - 4, -1, 0)).astype(np.int32)
            dead = top < bs - X; full = most[live] == i
            if full.any() or dead.all() or (i % 16 == 0 and dead.any()):
                z = dead | full; best[live[z]], bi[live[z]], bj[live[z]] = bs[z], i0[z], j0[z]; z = ~z
                if not z.any(): break
                live, Q, S, off, H, s, bs, i0, j0 = live[z], Q[z], S[z], off[z], H[z], s[z], bs[z], i0[z], j0[z]
    return bi, bj, best


def prepare(cache):
    db = cache + "/blast/g"
    if os.path.exists(db + ".ok"): return db
    os.makedirs(cache + "/blast", exist_ok=True)
    p = subprocess.Popen(["makeblastdb", "-in", "-", "-dbtype", "nucl", "-title", "g", "-out", db], stdin=subprocess.PIPE, stdout=subprocess.DEVNULL, text=True)
    for n in G.names:
        b, L = G.at[n], G.len[n]
        for k in range(0, L, PIECE): p.stdin.write(f">{b + k}\n{G.text(b + k, b + min(L, k + PIECE))}\n")
    p.stdin.close()
    if p.wait(): raise SystemExit("makeblastdb failed")
    open(db + ".ok", "w").close(); return db


def oriented(x, d, a, b):
    """letters from a to b around boundary x, read outwards in direction d"""
    s = walk(x - a if d < 0 else x + a, d, b - a); return LET[s].tobytes().decode()


def left(x, a, b): return oriented(*x["sl"], a, b).translate(RC)[::-1]      # both as the locus reads, a bases inside (a < 0) to b outside
def right(x, a, b): return oriented(*x["sr"], a, b)


def tsd(x, y):
    """longest exact repeat of 5-20 bp that ends beside the left end (x) and begins beside the right end (y), each within 4 bp"""
    for k in range(20, 4, -1):
        for w in {x[len(x) - p - k:len(x) - p] for p in range(9)} & {y[q:q + k] for q in range(9)}:
            if len(set(w)) > 1 and "N" not in w: return k
    return 0


def study(batch):
    """copies, independence, ends and target site duplications for some loci"""
    E, own, far_l, far_r = [], [], [], []
    for k, (n, b, e, H) in enumerate(batch):
        for h in H:                                                  # boundaries of the hit on the locus and on the copy, both sides
            qb, qe, sb, se, mn = h; own.append(k); far_l.append(LIMIT + qb - b); far_r.append(LIMIT + e - qe)
            E.append((((qe, 1), (sb, -1) if mn else (se, 1)), ((qb, -1), (se, 1) if mn else (sb, -1))))
    # the limit is one place on the locus for all copies, or else copies that all go on beyond it would seem to end in different places
    Ri, Rj, _ = extend([x for x, _ in E], far_r, 20); Li, Lj, _ = extend([y for _, y in E], far_l, 20)
    C = [[] for _ in batch]
    for (r, l), k, ri, rj, li, lj in zip(E, own, Ri.tolist(), Rj.tolist(), Li.tolist(), Lj.tolist()):
        (qe, _), (sr, dr) = r; (qb, _), (sl, dl) = l
        C[k].append(dict(L=qb - li, R=qe + ri, sl=(sl + dl * lj, dl), sr=(sr + dr * rj, dr)))
    # are two copies copies of the element, or of a longer segment with the element in it? Where their resemblance to the locus ends, the
    # resemblance to each other may go on, because the locus is cut short. Then it ends where the element does, at the same
    # place for further copies. A duplicated segment has ends of its own, on both sides.
    F, who = [], []
    for k, c in enumerate(C):
        for i in range(len(c)):
            for j in range(i):
                if abs(c[i]["L"] - c[j]["L"]) <= 30 and abs(c[i]["R"] - c[j]["R"]) <= 30: F += [(c[i][x], c[j][x]) for x in ("sl", "sr")]; who.append((k, i, j))
    fi, fj, fs = (v.tolist() for v in extend(F, LIMIT, 20)); stop = collections.defaultdict(list)
    for m, (k, i, j) in enumerate(who):
        for x in (0, 1):
            if fs[2 * m + x] >= 25: stop[k, i, x].append((fi[2 * m + x], j)); stop[k, j, x].append((fj[2 * m + x], i))
    par = [list(range(len(c))) for c in C]
    def find(p, i):
        while p[i] != i: p[i] = p[p[i]]; i = p[i]
        return i
    for m, (k, i, j) in enumerate(who):
        own_end = lambda x: fs[2 * m + x] >= 25 and not any(abs(y - e) <= 15 and o not in (i, j) and e < LIMIT - 50 for a, e in ((i, fi[2 * m + x]), (j, fj[2 * m + x])) for y, o in stop[k, a, x])
        if own_end(0) and own_end(1): p = par[k]; p[find(p, i)] = find(p, j)
    out = []
    for k, (n, b, e, H) in enumerate(batch):
        c = C[k]; cl = collections.defaultdict(list)
        for i in range(len(c)): cl[find(par[k], i)].append(i)
        # neighbours within 10 kb are one place: arrays, pieces of one copy
        rep = [c[v[0]] | {"n": len(v), "i": v[0]} for v in cl.values()]; rep.sort(key=lambda x: x["sr"][0]); far = []
        for x in rep:
            if abs(x["sr"][0] - e) < 10000 or (far and x["sr"][0] - far[-1]["sr"][0] < 10000): continue
            far.append(x)
        def common(key):
            v = sorted((x[key], j) for j, x in enumerate(far)); bst = []
            for a in range(len(v)):
                w = [y for y in v[a:] if y[0] - v[a][0] <= 2 * NEAR]
                if len(w) > len(bst): bst = w
            return bst[len(bst) // 2][0] if bst else None, {j for _, j in bst}
        l, ls = common("L"); r, rs = common("R"); both = sorted(ls & rs)[:15]; best = {}
        if len(both) >= 2:
            fl, fr = {j: left(far[j], -4, 30) for j in both}, {j: right(far[j], -4, 30) for j in both}
            same = [tsd(fl[j], fr[j]) for j in both]; mix = [tsd(fl[i], fr[j]) for i in both for j in both if i != j]
            p0 = (sum(x >= 5 for x in mix) + 1) / (len(mix) + 2); t = sum(x >= 5 for x in same); q = (1 - p0) ** len(both); pv = 0.0
            for x in range(len(both) + 1):
                if x >= t: pv += q
                q *= (len(both) - x) / (x + 1) * p0 / (1 - p0)
            best = dict(n=t, of=len(both), p=pv, k=int(np.median([x for x in same if x >= 5])) if t else 0)
        Ls, Rs = sorted(x["L"] for x in far), sorted((x["R"] for x in far), reverse=True)
        el, er = (min(b, Ls[1]), max(e, Rs[1])) if len(far) > 1 else (b, e)
        out.append(dict(id=n, independent=len(far), left=len(ls), right=len(rs), lpos=l, rpos=r, tsd=best, checked=len(c),
                        longest=max([x["R"] - x["L"] for x in c] or [0]), el=max(el, b - 6000), er=min(er, e + 6000), far=far))
    return out


def peptides(s, name, o):
    """open reading frames of 30 residues or more in all six frames, with their place in the locus"""
    n = len(s)
    for sd, t in ((0, s), (1, s.translate(RC)[::-1])):
        for f in range(3):
            p = "".join(AA.get(t[i:i + 3], "X") for i in range(f, n - 2, 3))
            for m in re.finditer(r"[^*]{30,}", p): o.write(f">{name}|{sd}|{f + 3 * m.start()}|{n}\n{m[0]}\n")


def view(o, r, d, seq):
    b, e = d["b"], d["e"]; n, p = G.where(b); o.write(f"=== {r['id']}   {n}:{p + 1}-{p + e - b}   {e - b} bp\n{seq}\n")
    o.write(f"hits {d['hits']}, looked at {r['checked']}; independent copies {r['independent']}; share an end: left {r['left']}, right {r['right']}; longest resemblance {r['longest']} bp\n")
    o.write(f"target site duplication {r['tsd'].get('n', 0)} of {r['tsd'].get('of', 0)} (length {r['tsd'].get('k', 0)}, p {r['tsd'].get('p', 1):.2g}); array {max(d['tandem'], d['beside']):.2f}; coding {d['cds']:.2f}\n")
    o.write(f"transposon protein: {d['te']}\nhost protein: {d['host']}\n")
    if r["far"]:
        o.write("ends of the copies (small letters: outside; one line per independent copy; position of the end relative to the locus)\n")
        for x in [None] + r["far"][:12]:
            if x is None:
                L, R = r["lpos"], r["rpos"]; a, c = G.text(max(0, L - 25), L).lower() + G.text(L, L + 25), G.text(R - 25, R) + G.text(R, R + 25).lower(); tag = "locus"
            else:
                L, R = x["L"], x["R"]; q = left(x, -25, 25); a = q[:25].lower() + q[25:]
                q = right(x, -25, 25); c = q[:25] + q[25:].lower(); tag = f"x{x['n']}"
            o.write(f"  {tag:<6}{L - b:>7} {a} ... {c} {R - b:>7}\n")
    o.write("\n")


if __name__ == "__main__":
    fa, cache, loci, tan, gfile, ev, out, T = sys.argv[1:9]; G = Genome(fa, cache); os.makedirs(out, exist_ok=True); db = prepare(cache)
    X = {}
    for l in open(loci):
        n, q, b, e = l.rstrip("\n").split("\t")
        if n != "id": X[n] = dict(b=G.at[q] + int(b), e=G.at[q] + int(e), hits=0, te="-", host="-", tb=0.0, hb=0.0, hn=0, inside=False)
    with open(out + "/loci.fa", "w") as o: o.writelines(f">{n}\n{G.text(d['b'], d['e'])}\n" for n, d in X.items())
    # sequence rich in G and C (or A and T) resembles any other such sequence, most of all codons. What counts as a copy has to
    # be 33 points above the identity of the locus with itself after shifts by whole codons, and at least 60 %.
    for d in X.values():
        c = CODE[np.asarray(G.seq[d["b"]:d["e"]])]; d["least"] = max(.6, .33 + float(np.mean([((c[k:] == c[:-k]) & (c[k:] < 4)).mean() for k in range(3, 61, 3)])))
    p = subprocess.Popen(["blastn", "-task", "blastn", "-query", out + "/loci.fa", "-db", db, "-word_size", "11", "-reward", "5", "-penalty", "-4", "-gapopen", "8", "-gapextend", "6", "-evalue", "1e-3",
        "-dust", "yes", "-soft_masking", "true", "-max_target_seqs", "1000", "-max_hsps", "5", "-num_threads", T, "-mt_mode", "1", "-outfmt", "6 qseqid sseqid qstart qend sstart send bitscore nident length"], stdout=subprocess.PIPE, text=True)
    H = collections.defaultdict(list)
    for l in p.stdout:
        n, s, qs, qe, ss, se, bit, idn, ln = l.split("\t"); d = X[n]; w = d["e"] - d["b"]; qs, qe, s = int(qs) - 1, int(qe), int(s); mn = int(ss) > int(se); sb, se = sorted((int(ss), int(se))); sb += s - 1; se += s
        if qe - qs >= max(50, .4 * w) and int(idn) / int(ln) >= d["least"] and not (sb < d["e"] and se > d["b"]): H[n].append((-float(bit), sb, d["b"] + qs, d["b"] + qe, sb, se, mn))
    if p.wait(): raise SystemExit("blastn failed")
    B, cost = [[]], 0
    for n, d in X.items():
        h = sorted(H[n]); d["hits"] = len(h); z = sorted([(d["b"], False, d["b"], d["e"])] + [(x[1], x[-1], x[2], x[3]) for x in h])
        # an array: the same part of the locus three more times close by; pieces of one copy are other parts
        near = max(3000, 5 * (d["e"] - d["b"])); same = lambda x, y: x is not y and y[1] == x[1] and abs(y[0] - x[0]) <= near and min(x[3], y[3]) - max(x[2], y[2]) >= .5 * min(x[3] - x[2], y[3] - y[2])
        d["beside"] = sum(sum(same(x, y) for y in z[max(0, i - 12):i + 13]) >= 3 for i, x in enumerate(z)) / len(z)
        if len(h) > COPIES: r = h[COPIES // 2:]; h = h[:COPIES // 2] + [r[int(i * len(r) / (COPIES // 2))] for i in range(COPIES // 2)]
        B[-1].append((n, d["b"], d["e"], [x[2:] for x in h])); cost += len(h) + 1
        if cost > 600: B.append([]); cost = 0
    with multiprocessing.get_context("fork").Pool(int(T)) as pool: R = {r["id"]: r for v in pool.imap(study, B) for r in v}
    with open(out + "/p.fa", "w") as o:
        for n, r in R.items(): peptides(G.text(r["el"], r["er"]), n, o)
    subprocess.run(["hmmsearch", "--cpu", T, "--noali", "-Z", "100000", "-E", "1e-3", "--domE", "1e-3", "--domtblout", out + "/p.tbl", "-o", "/dev/null", ev + "/te.hmm", out + "/p.fa"], check=True)
    for l in open(out + "/p.tbl"):
        if l[0] == "#": continue
        t = l.split(); n, sd, at, L = t[0].split("|"); at, L = int(at), int(L); a, b = at + 3 * int(t[19]) - 3, at + 3 * int(t[20]); d, r = X[n], R[n]
        if float(t[12]) > 1e-5 or b - a < 90: continue
        if sd == "1": a, b = L - b, L - a
        a += r["el"]; b += r["el"]; ins = min(b, d["e"]) - max(a, d["b"]) >= 60; s = float(t[13])
        if (ins, s) > (d["inside"], d["tb"]): d.update(inside=ins, tb=s, te=f"{t[3].split('|')[1]} {t[12]} {'inside' if ins else 'around'}")
    if not os.path.exists(ev + "/host.dmnd"): subprocess.run(["diamond", "makedb", "--in", ev + "/host.fa", "-d", ev + "/host", "--quiet"], check=True)
    r = subprocess.run(["diamond", "blastx", "-q", out + "/loci.fa", "-d", ev + "/host", "--sensitive", "-e", "1e-5", "-k", "5", "-p", T, "--quiet", "-t", out, "--outfmt", "6", "qseqid", "qstart", "qend", "evalue", "bitscore", "stitle"], check=True, capture_output=True, text=True).stdout
    for l in r.splitlines():
        n, a, b, ex, bit, s = l.split("\t"); d = X[n]; w = abs(int(b) - int(a)) + 1
        if float(bit) > d["hb"]: d.update(hb=float(bit), hn=w, host=f"{s[:80]} {ex}")
    TR, CD = bed(tan, G), merged([] if gfile == "-" else [x[:2] for x in genes(gfile, G) if x[3] not in NOT_HOST])
    col = "id hits checked independent end_left end_right tsd tsd_of tsd_length tsd_p te_protein host_protein host_bp coding array beside longest verdict rule without_genes".split()
    with open(out + "/verdict.tsv.part", "w") as o, open(out + "/blind.txt", "w") as bl:
        print(*col, sep="\t", file=o)
        for n, d in X.items():
            r = R[n]; b, e = d["b"], d["e"]; w = e - b; d["tandem"], d["cds"] = fill(TR, b, e).mean(), fill(CD, b, e).mean(); I = r["independent"]; t = r["tsd"]; ts = t.get("n", 0) >= 2 and t.get("p", 1) < .01
            te = d["tb"] > d["hb"] and (d["inside"] or I >= 1)
            rule = lambda cds: ("tandem", 1) if d["tandem"] >= .5 else ("repeat", 2) if te else ("tandem", 1) if d["beside"] >= .5 else ("not", 3) if d["hn"] >= min(150, .5 * w) else ("not", 4) if cds >= .5 and I < 8 and not ts else ("repeat", 5) if I >= 8 else \
                    ("repeat", 6) if I >= 3 and (max(r["left"], r["right"]) >= 3 or ts) else ("unclear", 7) if I >= 2 else ("not", 8)
            v = rule(d["cds"])                                       # the last column, without rule 4, is for the control of host genes, which come from the same annotation
            print(n, d["hits"], r["checked"], I, r["left"], r["right"], t.get("n", 0), t.get("of", 0), t.get("k", 0), f"{t.get('p', 1):.3g}", d["te"], d["host"], d["hn"], f"{d['cds']:.2f}", f"{d['tandem']:.2f}", f"{d['beside']:.2f}", r["longest"], *v, rule(0)[0], sep="\t", file=o)
            view(bl, r, d, G.text(b, e))
    os.replace(out + "/verdict.tsv.part", out + "/verdict.tsv"); print(collections.Counter(l.split("\t")[17] for l in list(open(out + "/verdict.tsv"))[1:]))
