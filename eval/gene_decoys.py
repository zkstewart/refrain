#!/usr/bin/env python3
"""Simulate a genome of host genes that look like repeats, next to repeats that look like genes.

gene_decoys.py GENOME GENES.bed OUT_PREFIX [--seed N] (genes from gene_set.py). Codon use is that of the given real genes.
Genes, which must stay visible: ordinary ones, zinc finger clusters with broken relatives, polyubiquitin,
collagen-like arrays, tandem gene arrays with introns, a dispersed family, a gene between two direct
repeats. Repeats, which must be masked: satellites whose unit
happens to have an open frame, and elements that encode a protein.
Writes PREFIX.fasta, PREFIX.truth.bed (repeats) and PREFIX.cds.bed (genes, their kind in column 5).
gene_decoys.py --score PREFIX PRED.gff3 prints how much of each kind is masked."""
import argparse, collections, random, sys
sys.path.insert(0, __file__.rsplit("/", 1)[0])
from simulate import Markov, mutate, rc, rseq, B

CODE = {a + b + c: "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"[16 * i + 4 * j + k] for i, a in enumerate("TCAG") for j, b in enumerate("TCAG") for k, c in enumerate("TCAG")}
UBI = "MQIFVKTLTGKTITLEVEPSDTIENVKAKIQDKEGIPPDQQRLIFAGKQLEDGRTLSDYNIQKESTLHLVLRLRGG"
FINGER = "TGEKPYKCxxCGKxFxxxSxLxxHxRxH"


def read(p):
    G, n = {}, None
    for l in open(p):
        if l[0] == ">": n = l[1:].split()[0]; G[n] = []
        else: G[n].append(l.strip().upper())
    return {k: "".join(v) for k, v in G.items()}


class Host:
    """Codons and amino acids as the real genes use them."""
    def __init__(s, G, bed):
        ex = collections.defaultdict(list)
        for l in open(bed):
            t = l.rstrip("\n").split("\t")
            if t[4] == "host": ex[t[3], t[5]].append((t[0], int(t[1]), int(t[2])))
        n = collections.Counter()
        for (_, st), v in ex.items():
            c = "".join(G[q][b:e] for q, b, e in sorted(v)); c = rc(c) if st == "-" else c
            w = [c[i:i + 3] for i in range(0, len(c) - 2, 3)]
            if len(c) % 3 == 0 and not any(CODE.get(x, "*") == "*" for x in w[:-1]): n.update(x for x in w[:-1])
        s.by = collections.defaultdict(list); s.aa = collections.Counter()
        for c, k in n.items(): s.by[CODE[c]].append((c, k)); s.aa[CODE[c]] += k
    def codon(s, r, a): v = s.by[a]; return r.choices([c for c, _ in v], [k for _, k in v])[0]
    def protein(s, r, n): return "".join(r.choices(list(s.aa), list(s.aa.values()), k=n))
    def cds(s, r, p): return "".join(s.codon(r, a) for a in p)
    def drift(s, r, c, silent, change):
        """Selection: silent changes are common, others rare, stops never kept."""
        return "".join(s.codon(r, CODE[w]) if r.random() < silent else s.codon(r, s.protein(r, 1)) if r.random() < change else w for w in (c[i:i + 3] for i in range(0, len(c), 3)))


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("a"); p.add_argument("b"); p.add_argument("out", nargs="?"); p.add_argument("--seed", type=int, default=1); p.add_argument("--size", type=float, default=6e6); p.add_argument("--score", action="store_true")
    a = p.parse_args()
    if a.score: return score(a.a, a.b)
    G = read(a.a); r = random.Random(a.seed); h = Host(G, a.b)
    import numpy as np
    bg = Markov("".join(G.values())[:20_000_000]).gen(int(a.size), np.random.default_rng(a.seed))
    out, at, T, C = [], [0], [], []
    free = [0]
    def put(s): out.append(s); at[0] += len(s)
    def space(n): put(bg[free[0]:free[0] + n]); free[0] += n
    names = collections.Counter()
    def gene(kind, exons, gap=(60, 400), introns=None, broken=False):
        """Exons (coding strand, whole codons in total) on a random strand; introns between them."""
        names[kind] += 1; g = f"{kind}_{names[kind]}"; ex = list(exons); ex[0] = "ATG" + ex[0]; ex[-1] += r.choice(["TAA", "TGA", "TAG"])
        iv = introns or ["GT" + rseq(r, r.randint(*gap), .35) + "AG" for _ in ex[1:]]
        s, m = "", []
        for i, e in enumerate(ex): m.append((len(s), len(s) + len(e))); s += e + (iv[i] if i < len(iv) else "")
        fw = r.random() < .5
        if not fw: m = [(len(s) - e, len(s) - b) for b, e in m][::-1]; s = rc(s)
        if not broken: C.extend((at[0] + b, at[0] + e, g, kind, "+" if fw else "-") for b, e in m)
        put(s)
    def cut(c, k):
        """Split at k-1 random codon boundaries."""
        q = sorted(r.sample(range(20, len(c) // 3 - 20), k - 1)); return [c[3 * i:3 * j] for i, j in zip([0] + q, q + [len(c) // 3])]
    def rep(cls, fam, s): T.append((at[0], at[0] + len(s), cls, fam)); put(s)
    jobs = [lambda: gene("ordinary", cut(h.cds(r, h.protein(r, r.randint(250, 900))), r.randint(1, 5))) for _ in range(260)]
    # zinc fingers: copies of one finger; the free positions change, the others mostly silently
    root = h.cds(r, FINGER.replace("x", "S"))
    def fingers(n): return "".join(h.codon(r, h.protein(r, 1)) if x == "x" else h.drift(r, root[3 * i:3 * i + 3], .15, .03) for _ in range(n) for i, x in enumerate(FINGER))
    for i in range(36):
        def f(i=i):
            c = h.cds(r, h.protein(r, 45)) + fingers(r.randint(6, 20)) + h.cds(r, h.protein(r, 12))
            if i % 4 == 3: gene("zinc fingers", [mutate(r, c, .12)], broken=True)                    # a dead relative
            else: gene("zinc fingers", [h.cds(r, h.protein(r, 40)), c])
        jobs.append(f)
    ubi = h.cds(r, UBI)
    for _ in range(3): jobs.append(lambda: gene("polyubiquitin", ["".join(h.drift(r, ubi, .06, 0) for _ in range(r.randint(5, 13)))]))
    for _ in range(8): jobs.append(lambda: gene("collagen-like", [h.cds(r, h.protein(r, 60)) + h.cds(r, "".join("G" + r.choice("PAEKQ") + r.choice("PPAKR") for _ in range(r.randint(50, 200)))) + h.cds(r, h.protein(r, 50))]))
    def array():
        ex = cut(h.cds(r, h.protein(r, 190)), 3); it = ["GT" + rseq(r, r.randint(60, 90), .35) + "AG" for _ in range(2)]; sp = rseq(r, 450, .4)
        for _ in range(18): gene("gene array", [h.drift(r, e, .05, .01) for e in ex], introns=[mutate(r, x, .03) for x in it]); put(mutate(r, sp, .04))
    jobs += [array] * 2
    fam = cut(h.cds(r, h.protein(r, 420)), 3)
    for _ in range(30): jobs.append(lambda: gene("dispersed family", [h.drift(r, e, .5, .12) for e in fam]))
    def between():
        d = rseq(r, 420, .4); put("ACGTA" + d); gene("between direct repeats", cut(h.cds(r, h.protein(r, 700)), 2)); put(mutate(r, d, .02) + "ACGTA")
    jobs += [between] * 3
    # a transposon whose protein is in no database
    tp = h.protein(r, 480); body = h.cds(r, tp); tir = "CAGTGGTGTGCAAAAAGTGA"; whole = tir + rseq(r, 150, .35) + body + rseq(r, 120, .35) + rc(tir)
    for _ in range(40):
        def f():
            t = rseq(r, 8); x = mutate(r, whole, r.uniform(.01, .15)); put(t); rep("DNA/hAT", "element", x); put(t)
        jobs.append(f)
    # satellites: one with an open frame by chance, one without
    def opened(n):
        while True:
            u = rseq(r, n, .42)
            if all(CODE[(u + u)[i:i + 3]] != "*" for i in range(0, n, 3)): return u
    for name, u in (("open satellite", opened(111)), ("satellite", rseq(r, 170, .4))):
        for _ in range(12): jobs.append(lambda u=u, name=name: rep("Satellite", name, "".join(mutate(r, u, .08) for _ in range(r.randint(20, 220)))))
    r.shuffle(jobs); step = int(a.size) // (len(jobs) + 1)
    for j in jobs: space(r.randint(step // 2, step)); j()
    space(step); s = "".join(out)
    with open(a.out + ".fasta", "w") as o:
        o.write(">sim1\n"); o.writelines(s[i:i + 80] + "\n" for i in range(0, len(s), 80))
    with open(a.out + ".truth.bed", "w") as o: o.writelines(f"sim1\t{b}\t{e}\t{c}\t{f}\n" for b, e, c, f in T)
    with open(a.out + ".cds.bed", "w") as o: o.writelines(f"sim1\t{b}\t{e}\t{g}\t{k}\t{st}\n" for b, e, g, k, st in C)
    print(f"{len(s)/1e6:.1f} Mb, {sum(names.values())} genes, {len(T)} repeats")


def score(prefix, pred):
    import numpy as np
    from evaluate import intervals, read_fai
    n = read_fai(prefix + ".fasta")["sim1"]; M = np.zeros(n, bool)
    for _, _, b, e, _ in intervals(pred, {}): M[b:e] = True
    G = collections.defaultdict(lambda: [0, 0]); K = {}
    for f, k, w in ((".cds.bed", 4, "gene"), (".truth.bed", 4, "repeat")):
        for i, l in enumerate(open(prefix + f)):
            t = l.rstrip("\n").split("\t"); b, e = int(t[1]), int(t[2]); g = (w, t[k], t[3] if w == "gene" else i); G[g][0] += int(M[b:e].sum()); G[g][1] += e - b
    for w, k in sorted({g[:2] for g in G}):
        v = [x for g, x in G.items() if g[:2] == (w, k)]; print(f"{w:<7}{k:<24}{len(v):>4}: masked {100*sum(x[0] for x in v)/sum(x[1] for x in v):6.2f}%, by half or more {sum(2*x[0] >= x[1] for x in v)}")


if __name__ == "__main__": main()
