#!/usr/bin/env python3
"""Simulate a genome with exactly known repeats, plus decoys that are NOT repeats of interest.

Background is an order-5 Markov chain trained on a real sequence (--train) in GC windows.
Families of every major structural type are generated with their hallmark termini, target
site duplications, age-dependent divergence, truncation, nesting and solo LTRs. Decoys are
dispersed gene families, tandem gene arrays and segmental duplications.

Outputs PREFIX.fasta, PREFIX.truth.bed (seq, start, end, class, family, strand, divergence,
completeness), PREFIX.lib.fasta (true consensi, >name#class) and PREFIX.decoy.bed.
"""
import argparse, random
import numpy as np

B = "ACGT"; COMP = str.maketrans("ACGT", "TGCA")
rc = lambda s: s.translate(COMP)[::-1]


def rseq(r, n, gc=0.38):
    return "".join(r.choices(B, weights=[1 - gc, gc, gc, 1 - gc], k=n))


def iupac(r, m):
    T = dict(A="A", C="C", G="G", T="T", R="AG", Y="CT", W="AT", S="CG", N="ACGT", K="GT", M="AC", V="ACG", D="AGT")
    return "".join(r.choice(T[c]) for c in m)


class Markov:
    def __init__(s, seq, k=5):
        s.k = k; enc = np.frombuffer(seq.encode(), np.uint8); lut = np.full(256, 4, np.uint8)
        for i, c in enumerate(B): lut[ord(c)] = i; lut[ord(c.lower())] = i
        e = lut[enc]; W = 5000; s.t = []
        n = len(e) // W; gcs = np.array([np.isin(e[i * W:(i + 1) * W], (1, 2)).mean() for i in range(n)])
        qs = np.quantile(gcs, [0, .25, .5, .75, 1])
        for q in range(4):
            C = np.ones((4 ** k, 4))
            for i in np.where((gcs >= qs[q]) & (gcs <= qs[q + 1]))[0]:
                w = e[i * W:(i + 1) * W].astype(np.int64)
                ctx = np.zeros(W - k, np.int64); bad = np.zeros(W - k, bool)
                for j in range(k): ctx = ctx * 4 + w[j:W - k + j]; bad |= w[j:W - k + j] > 3
                nx = w[k:]; ok = ~bad & (nx < 4); np.add.at(C, (ctx[ok], nx[ok]), 1)
            s.t.append(np.cumsum(C / C.sum(1, keepdims=True), 1))

    def gen(s, n, rng):
        out = np.empty(n, np.uint8); u = rng.random(n); ctx = int(rng.integers(4 ** s.k)); m = 4 ** s.k; i = 0
        while i < n:
            t = s.t[int(rng.integers(4))]; e = min(n, i + int(rng.integers(3000, 20000)))
            for j in range(i, e):
                row = t[ctx]; x = u[j]; c = 0 if x < row[0] else 1 if x < row[1] else 2 if x < row[2] else 3
                out[j] = c; ctx = (ctx * 4 + c) % m
            i = e
        return "".join(B[c] for c in out)


def mutate(r, s, div, cpg=6.0, indel=0.12):
    """Kimura-like substitutions (ts:tv 2:1), hypermutable CpG, and short indels."""
    if div <= 0: return s
    o = []; i = 0; n = len(s); ts = dict(A="G", G="A", C="T", T="C")
    while i < n:
        c = s[i]; d = div
        if (c == "C" and i + 1 < n and s[i + 1] == "G") or (c == "G" and i and s[i - 1] == "C"): d = min(.75, div * cpg)
        x = r.random()
        if x < d: o.append(ts[c] if r.random() < 2 / 3 else r.choice([b for b in B if b != c and b != ts[c]]))
        elif x < d + div * indel:
            l = min(int(r.expovariate(.4)) + 1, 30)
            if r.random() < .5: i += l; continue
            o.append(c + rseq(r, l))
        else: o.append(c)
        i += 1
    return "".join(o)


def orf(r, naa):
    """Random protein-coding-like sequence without in-frame stops."""
    c = []
    while len(c) < naa:
        t = rseq(r, 3, .45)
        if t not in ("TAA", "TAG", "TGA"): c.append(t)
    return "ATG" + "".join(c) + "TAA"


# family generators return (class, consensus, tsd spec, info)
PBS = ["TGGTATCAGAGCCATGGT", "TGGTATCAGATTCGGTAC", "TGGCGCCGTCTGTGGGAA", "TGGCGCCGTTGCCGGGGA", "TGGCGCGCCAGGTAGCGA", "TGGTGCTTTCATTGAGAG"]


def ltr_ends(r):
    """Mostly canonical TG..CA; the rest from the reported non-canonical pairs."""
    return ("TG", "CA") if r.random() < .9 else r.choice([("TG", "TA"), ("TA", "CA"), ("TG", "GA"), ("TG", "CT"), ("TC", "CA"), ("TG", "TT")])


def pbs_site(r):
    if r.random() < .15: return rseq(r, 18)            # self-primed or unknown primer
    p = list(r.choice(PBS)[:r.randint(12, 18)])
    for _ in range(r.randint(0, 2)): p[r.randrange(3, len(p))] = r.choice(B)
    return rseq(r, r.randint(0, 6)) + "".join(p)


def fam_ltr(r, sup):
    a, z = ltr_ends(r); L = int(r.triangular(150, 2500, 450)); ltr = a + rseq(r, L - 4) + z
    pbs = pbs_site(r)
    body = orf(r, r.randint(900, 1700)) + rseq(r, r.randint(100, 1500))
    ppt = "".join(r.choices("AG", weights=[.5, .5], k=r.randint(11, 15)))
    return f"LTR/{sup}", ltr + pbs + body + ppt + ltr, (5, "N" * 5), L


def fam_trim(r):
    a, z = ltr_ends(r); L = r.randint(110, 250); ltr = a + rseq(r, L - 4) + z
    return "LTR/TRIM", ltr + pbs_site(r) + rseq(r, r.randint(100, 500)) + "AAGGGAGAAGAG" + ltr, (5, "N" * 5), L


def fam_line(r):
    return "LINE/L1", rseq(r, 300, .5) + orf(r, 400) + rseq(r, 60) + orf(r, 1200) + rseq(r, 300) + "A" * 20, ((8, 18), None), 0


def fam_sine(r):
    a = "GG" + iupac(r, "TRGCNNAGTGG"); b = iupac(r, "GGTTCGANNCC")
    return "SINE/tRNA", rseq(r, 6, .5) + a + rseq(r, r.randint(28, 40), .5) + b + rseq(r, r.randint(60, 180), .45) + "A" * 15, ((7, 18), None), 0


TIR = {"hAT": (8, "N" * 8, "CAGGGNNNNNNNN", (11, 25)), "MULE-MuDR": (9, "N" * 9, "GGNNNNNNNNNNNNNN", (30, 120)),
       "CMC-EnSpm": (3, "NNN", "CACTANNNNNNNN", (13, 30)), "PIF-Harbinger": (3, "TWA", "GGCCNNTTGNNNNN", (14, 30)),
       "TcMar": (2, "TA", "CTCCCTCCNNNNNN", (20, 40))}


def fam_tir(r, sup, mite):
    n, tsd, mot, (lo, hi) = TIR[sup]; t = iupac(r, mot); t += rseq(r, max(0, r.randint(lo, hi) - len(t)))
    body = rseq(r, r.randint(60, 450), .3) if mite else rseq(r, 300) + orf(r, r.randint(400, 900)) + rseq(r, 400)
    return f"{'MITE' if mite else 'DNA'}/{sup}", t + body + rc(t), (n, tsd), len(t)


def fam_hel(r, short):
    st = rseq(r, r.randint(6, 9), .75); hp = st + rseq(r, r.randint(3, 5)) + rc(st)
    body = rseq(r, r.randint(300, 1500)) if short else rseq(r, 500) + orf(r, 1300) + rseq(r, 800)
    return "RC/Helitron", "TCTCTACTA" + body + hp + rseq(r, r.randint(5, 10)) + "CTAG", (0, "A|T"), 0


def fam_dup(r):          # low-copy unclassified interspersed family without hallmarks
    return "Unknown", rseq(r, r.randint(200, 2500)), ((5, 9), None), 0


def real_families(r, path, k):
    """Up to k curated elements per superfamily, with that superfamily's target site duplication."""
    L, n = {}, None
    for l in open(path):
        if l[0] == ">": n = l[1:].split()[0]; L[n] = []
        else: L[n].append(l.strip().upper())
    by = {}
    for n in sorted(L):
        s = "".join(L[n]); c = n.split("#")[-1] if "#" in n else ""
        if set(s) - set(B) or not 150 <= len(s) <= 15000: continue
        if any(t in c for t in ("LTR", "LINE", "SINE", "DNA", "MITE", "RC")): by.setdefault(c, []).append((n, s))
    out = []
    for c, v in sorted(by.items()):
        for n, s in r.sample(v, min(k, len(v))):
            tsd = (5, "N" * 5) if c.startswith("LTR") else ((7, 18), None) if "INE" in c else (0, "A|T") if "elitron" in c else \
                next(((t[0], t[1]) for x, t in TIR.items() if x.split("-")[0].lower() in c.lower()), (8, "N" * 8))
            inf = 0
            if c.startswith("LTR"):            # length of the terminal repeat, for solo LTRs
                inf = next((i for i in range(min(len(s) // 2, 4000), 60, -1) if s[:20] == s[-i:][:20]), 0)
            out.append((c, s, tsd, inf))
    return out


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--train", required=True); p.add_argument("-o", required=True)
    p.add_argument("--size", type=float, default=20e6, help="background size"); p.add_argument("--seed", type=int, default=1)
    p.add_argument("--chroms", type=int, default=2); p.add_argument("--density", type=float, default=1.0)
    p.add_argument("--max-div", type=float, default=.25)
    p.add_argument("--real", help="curated library (name#class) whose elements are planted as well"); p.add_argument("--per-class", type=int, default=2)
    a = p.parse_args(); r = random.Random(a.seed); rng = np.random.default_rng(a.seed)
    tr = []; n = 0
    for l in open(a.train):
        if l[0] != ">": tr.append(l.strip()); n += len(tr[-1])
        if n > 30e6: break
    bg = Markov("".join(tr)).gen(int(a.size), rng); sc = a.size / 20e6 * a.density
    fams = []
    def add(f, k, cp):
        for _ in range(max(1, round(k * min(1, sc)))):
            c, s, tsd, inf = f(); fams.append(dict(cls=c, seq=s, tsd=tsd, inf=inf, n=max(2, round(cp() * max(1, sc))), age=r.uniform(.0, a.max_div)))
    ln = lambda m, s: (lambda: min(3000, r.lognormvariate(np.log(m), s)))
    for sup in ("Copia", "Gypsy"): add(lambda: fam_ltr(r, sup), 12, ln(12, .9))
    add(lambda: fam_trim(r), 4, ln(25, .7)); add(lambda: fam_line(r), 6, ln(40, .8)); add(lambda: fam_sine(r), 5, ln(120, .8))
    for sup in TIR: add(lambda: fam_tir(r, sup, False), 3, ln(6, .6)); add(lambda: fam_tir(r, sup, True), 6, ln(60, .9))
    add(lambda: fam_hel(r, True), 5, ln(25, .8)); add(lambda: fam_hel(r, False), 2, ln(6, .5)); add(lambda: fam_dup(r), 10, ln(15, .8))
    if a.real:
        for c, s, tsd, inf in real_families(r, a.real, a.per_class):
            fams.append(dict(cls=c, seq=s, tsd=tsd, inf=inf, n=max(3, round(r.lognormvariate(np.log(15 if len(s) > 1500 else 50), .8))), age=r.uniform(0, a.max_div)))
    for i, f in enumerate(fams): f["name"] = f"sim{i:03d}"
    ins = [(f, max(0.0, r.gauss(f["age"], .25 * f["age"] + .005))) for f in fams for _ in range(f["n"])]
    ins.sort(key=lambda x: -x[1])             # oldest first so young elements nest inside old ones
    # genome is a list of characters plus parallel interval records, rebuilt per generation of insertions
    genome = bg; recs = []; decoys = []
    # decoys first
    def splice(items):
        """items: (pos, seq, record or None); returns new genome and shifts all existing records."""
        nonlocal genome, recs, decoys
        items.sort(key=lambda x: x[0]); pos = np.array([i[0] for i in items]); ln_ = np.array([len(i[1]) for i in items]); cs = np.concatenate([[0], np.cumsum(ln_)])
        out = []; last = 0
        for q, s, _ in items: out.append(genome[last:q]); out.append(s); last = q
        out.append(genome[last:]); genome = "".join(out)
        def shift(rs):
            o = []
            for x in rs:
                pcs = []
                for b, e in x["iv"]:
                    i0 = np.searchsorted(pos, b, "right"); i1 = np.searchsorted(pos, e, "left"); cur = b
                    for i in range(i0, i1): pcs.append((cur + cs[i], int(pos[i]) + cs[i])); cur = int(pos[i])
                    pcs.append((cur + cs[i1], e + cs[i1]))
                x["iv"] = [(int(b), int(e)) for b, e in pcs if e > b]; o.append(x)
            return o
        recs = shift(recs); decoys = shift(decoys)
        for i, (q, s, rec) in enumerate(items):
            if rec is None: continue
            o0 = int(q + cs[i]); rec["iv"] = [(o0 + rec["off"], o0 + rec["off"] + rec["len"])]
            (decoys if rec["cls"].startswith("decoy") else recs).append(rec)
    it = []; G = len(genome)
    for g in range(round(12 * sc) or 1):      # dispersed and tandem gene families
        ex = [orf(r, r.randint(60, 300))[3:-3] for _ in range(r.randint(2, 6))]; gene = "".join(e + "GT" + rseq(r, r.randint(80, 600), .32) + "AG" for e in ex)
        tandem = g % 2; q0 = r.randrange(G)
        for c in range(r.randint(2, 14)):
            s = mutate(r, gene, r.uniform(.05, .3)); q = min(G, q0 + c) if tandem else r.randrange(G)
            sp = rseq(r, r.randint(800, 5000)) if tandem else ""
            it.append((q, s + sp, dict(cls="decoy/genefam", fam=f"gene{g}", off=0, len=len(s), strand="+", div=0, full=1)))
    for g in range(round(3 * sc) or 1):       # segmental duplications
        l = r.randint(8000, 40000); b = r.randrange(G - l); s = mutate(r, genome[b:b + l], r.uniform(.01, .08)); q = r.randrange(G)
        it.append((q, s, dict(cls="decoy/segdup", fam=f"sd{g}", off=0, len=len(s), strand="+", div=0, full=1)))
    splice(it); it = []; G = len(genome)
    for g in range(round(3 * sc) or 1):       # satellites and minisatellites
        for _ in range(r.randint(1, 5)):
            mono = rseq(r, r.choice([33, 52, 120, 155, 168, 171, 181, 350]), .35) if _ == 0 else mono
            arr = "".join(mutate(r, mono, r.uniform(.01, .15)) for _ in range(r.randint(8, 1200)))
            it.append((r.randrange(G), arr, dict(cls="Satellite", fam=f"sat{g}", off=0, len=len(arr), strand="+", div=.1, full=1)))
        fams.append(dict(name=f"sat{g}", cls="Satellite", seq=mono, tsd=None))
    for _ in range(round(1500 * sc)):         # microsatellites
        u = rseq(r, r.randint(1, 6), .3); arr = mutate(r, (u * 100)[:r.randint(20, 90)], r.uniform(0, .1))
        it.append((r.randrange(G), arr, dict(cls="Simple_repeat", fam=u, off=0, len=len(arr), strand="+", div=0, full=1)))
    splice(it)
    gens = 12; per = [ins[i * len(ins) // gens:(i + 1) * len(ins) // gens] for i in range(gens)]
    for batch in per:
        it = []; G = len(genome)
        for f, d in batch:
            s = f["seq"]; full = 1; c = f["cls"]; x = r.random()
            if c.startswith("LTR") and x < .35 and f["inf"]: L = f["inf"]; s = s[:L]; full = .5   # solo LTR
            elif c.startswith("LINE"):
                if x < .85: s = s[-max(80, int(len(s) * r.random() ** 2)):]; full = len(s) / len(f["seq"])
            elif x < .2 and len(s) > 400: k = r.randint(150, len(s)); b = r.randrange(len(s) - k + 1); s = s[b:b + k]; full = k / len(f["seq"])
            s = mutate(r, s, d / 1.0); q = r.randrange(20, G - 20); t = f["tsd"]; tl, pat = t; pre = ""
            if pat == "A|T":
                while genome[q - 1] + genome[q] != "AT": q = q + 1 if q < G - 30 else r.randrange(20, G - 20)
            elif isinstance(tl, tuple): k = r.randint(*tl); pre = genome[q - k:q]
            elif tl:
                if set(pat) != {"N"}:
                    ok = {"TA": ("TA",), "TWA": ("TTA", "TAA")}[pat]
                    while genome[q - tl:q] not in ok: q = q + 1 if q < G - 30 else r.randrange(20, G - 20)
                pre = genome[q - tl:q]
                if r.random() < .15: pre = ""          # duplication lost
            st = r.choice("+-"); body = s if st == "+" else rc(s)
            it.append((q, body + pre, dict(cls=c, fam=f["name"], off=0, len=len(body), strand=st, div=d, full=full)))
        splice(it)
    G = len(genome); cuts = [G * i // a.chroms for i in range(a.chroms + 1)]
    with open(a.o + ".fasta", "w") as o:
        for i in range(a.chroms):
            o.write(f">sim{i+1}\n"); s = genome[cuts[i]:cuts[i + 1]]
            for j in range(0, len(s), 80): o.write(s[j:j + 80] + "\n")
    for fn, rs in ((".truth.bed", recs), (".decoy.bed", decoys)):
        L = []
        for x in rs:
            for b, e in x["iv"]:
                for i in range(a.chroms):
                    bb, ee = max(b, cuts[i]), min(e, cuts[i + 1])
                    if ee > bb: L.append((i, bb - cuts[i], ee - cuts[i], x))
        L.sort(key=lambda t: t[:3])
        with open(a.o + fn, "w") as o:
            for i, b, e, x in L: o.write(f"sim{i+1}\t{b}\t{e}\t{x['cls']}\t{x['fam']}\t{x['strand']}\t{x['div']:.3f}\t{x['full']:.2f}\n")
    with open(a.o + ".lib.fasta", "w") as o:
        for f in fams: o.write(f">{f['name']}#{f['cls']}\n{f['seq']}\n")
    print(f"{G/1e6:.1f} Mb, {len(recs)} insertions, {len(fams)} families, {len(decoys)} decoys")


if __name__ == "__main__": main()
