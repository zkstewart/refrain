#!/usr/bin/env python3
"""disturb.py make GENOME.fa SEED OUT.fa MAP.tsv   the same genome with its sequences in another order and about half of them on the other strand
   disturb.py back MAP.tsv IN OUT                  bring results on OUT.fa back to GENOME.fa: .gff3, .out or soft-masked FASTA (each may end in .gz)
   disturb.py test GENOME.fa SEED                  check both on random features

refrain gives the same answer every time. This moves everything that may depend on where a sequence lies or how it is
read, as the seed of RepeatModeler moves its sample. Names stay. Order and strand come from a hash of seed and name,
so they do not depend on the version of Python."""
import gzip, hashlib, os, random, re, sys, tempfile
RC = str.maketrans("ACGTNacgtn", "TGCANtgcan")
op = lambda p, m="rt": gzip.open(p, m) if p.endswith(".gz") else open(p, m)
def write(p):
    """output that is the same for the same content: no time in the header of gzip files"""
    import io
    return io.TextIOWrapper(gzip.GzipFile("", "wb", 9, open(p, "wb"), 0)) if p.endswith(".gz") else open(p, "w")
def fasta(p):
    h, s = None, []
    with op(p) as f:
        for l in f:
            if l[0] == ">":
                if h is not None: yield h, "".join(s)
                h, s = l[1:].split()[0], []
            else: s.append(l.rstrip("\n"))
        if h is not None: yield h, "".join(s)
def put(o, n, s): o.write(f">{n}\n"); o.writelines(s[i:i + 80] + "\n" for i in range(0, len(s), 80))
def make(genome, seed, out, tab):
    G = list(fasta(genome)); key = lambda n: hashlib.sha256(f"{seed}:{n}".encode()).digest()
    if len({n for n, _ in G}) != len(G): sys.exit("double names")
    new = sorted(range(len(G)), key=lambda i: key(G[i][0])); flip = [key(n)[-1] & 1 for n, _ in G]
    if new == sorted(new) and not any(flip): flip[0] = 1        # a single sequence has to change, too
    with open(tab + ".part", "w") as t, open(out + ".part", "w") as o:
        for i, (n, s) in enumerate(G): print(n, len(s), "-" if flip[i] else "+", sep="\t", file=t)
        for i in new: n, s = G[i]; put(o, n, s.translate(RC)[::-1] if flip[i] else s)
    os.replace(tab + ".part", tab); os.replace(out + ".part", out)
def back(tab, src, out):
    M = {}; rank = {}
    for l in open(tab): n, k, d = l.rstrip("\n").split("\t"); rank[n] = len(M); M[n] = (int(k), d == "-")
    kind = re.sub(r"\.gz$", "", src).rsplit(".", 1)[-1]; tmp = out + ".part" + (".gz" if out.endswith(".gz") else "")
    other = {"+": "-", "-": "+", "C": "+"}; head, rows = [], []
    with write(tmp) as o:
        if kind in ("gff3", "gff"):
            for l in op(src):
                if l.startswith("##sequence-region"): n = l.split()[1]; head.append((rank[n], l)); continue
                if l[0] == "#": head.append((-1, l)); continue
                f = l.rstrip("\n").split("\t"); k, r = M[f[0]]; a, b = int(f[3]), int(f[4])
                if not 1 <= a <= b <= k: sys.exit(f"{src}: beyond the sequence: {l}")
                if r: a, b = k - b + 1, k - a + 1; f[3:5] = str(a), str(b); f[6] = other.get(f[6], f[6])
                rows.append((rank[f[0]], a, b, "\t".join(f) + "\n"))
        elif kind == "out":
            for l in op(src):
                f = l.split()
                if not rows and (len(f) < 14 or f[0] in ("SW", "score")): head.append((-1, l)); continue
                if len(f) < 14 or not re.fullmatch(r"-?[0-9]+", f[0]): sys.exit(f"{src}: no row of a table: {l}")     # never past in silence
                k, r = M[f[4]]; a, b = int(f[5]), int(f[6])
                if not 1 <= a <= b <= k or f[7] != f"({k - b})": sys.exit(f"{src}: beyond the sequence: {l}")
                if r: a, b = k - b + 1, k - a + 1; f[5:8] = str(a), str(b), f"({k - b})"; f[8] = {"+": "C", "C": "+"}[f[8]]; f[11], f[13] = f[13], f[11]
                rows.append((rank[f[4]], a, b, " ".join(f) + "\n"))
        else:
            S = dict(fasta(src))
            if S.keys() != M.keys(): sys.exit(f"{src}: other sequences than in {tab}")
            for n, (k, r) in M.items():
                s = S.pop(n)
                if len(s) != k: sys.exit(f"{src}: {n} has another length")
                put(o, n, s.translate(RC)[::-1] if r else s)
        o.writelines(l for _, l in sorted(head, key=lambda x: x[0])); o.writelines(x[3] for x in sorted(rows, key=lambda x: x[:3]))
    os.replace(tmp, out)
def test(genome, seed):
    R = random.Random(1); G = dict(fasta(genome)); cut = lambda S, n, a, b, r: S[n][a - 1:b].translate(RC)[::-1] if r else S[n][a - 1:b]
    with tempfile.TemporaryDirectory() as d:
        make(genome, seed, d + "/x.fa", d + "/map"); X = dict(fasta(d + "/x.fa")); m = [l.split("\t") for l in open(d + "/map")]
        turned = sum(x[2][0] == "-" for x in m); moved = list(X) != list(G); want = {}
        low = {n: bytearray(len(s)) for n, s in X.items()}
        with write(d + "/x.gff3.gz") as g, open(d + "/x.out", "w") as o:
            g.write("##gff-version 3\n" + "".join(f"##sequence-region {n} 1 {len(s)}\n" for n, s in X.items())); o.write("   SW   perc\nscore   div.\n\n")
            for i in range(20000):
                n = R.choice(list(X)); k = len(X[n]); a = R.choice((1, R.randint(1, k), k)); b = min(k, a + R.randint(0, 3000)); r = R.random() < .5; x, y, z = R.randint(1, 99), R.randint(100, 999), R.randint(0, 50)
                want[i] = (n, cut(X, n, a, b, r), x, y, z); low[n][a - 1:b] = b"\1" * (b - a + 1)
                g.write(f"{n}\tt\tx\t{a}\t{b}\t.\t{'-' if r else '+'}\t.\tID={i}\n")
                o.write(f"{i} 1.0 0.0 0.0 {n} {a} {b} ({k - b}) {'C' if r else '+'} f c {f'({z}) {y} {x}' if r else f'{x} {y} ({z})'} {i}\n")
        with open(d + "/x.fasta", "w") as o:
            for n, s in X.items(): put(o, n, "".join(c.lower() if q else c for c, q in zip(s, low[n])))
        for e in ("gff3.gz", "out", "fasta"): back(d + "/map", f"{d}/x.{e}", f"{d}/y.{e}")
        got = [l.rstrip("\n").split("\t") for l in op(d + "/y.gff3.gz") if l[0] != "#"]; L = {n: bytearray(len(s)) for n, s in G.items()}
        assert len(got) == len(want)
        for f in got: a, b = int(f[3]), int(f[4]); n, s, *_ = want[int(f[8][3:])]; assert f[0] == n and cut(G, n, a, b, f[6] == "-") == s; L[n][a - 1:b] = b"\1" * (b - a + 1)
        at = [(list(G).index(f[0]), int(f[3])) for f in got]; assert at == sorted(at)
        assert [l.split()[1] for l in op(d + "/y.gff3.gz") if l.startswith("##seq")] == list(G)
        k = 0
        for f in (l.split() for l in open(d + "/y.out")):
            if len(f) < 14: continue
            k += 1; n, s, x, y, z = want[int(f[0])]; a, b, c = int(f[5]), int(f[6]), f[8] == "C"; assert cut(G, n, a, b, c) == s and f[7] == f"({len(G[n]) - b})"
            assert f[11:14] == ([f"({z})", str(y), str(x)] if c else [str(x), str(y), f"({z})"])
        assert k == len(want); Y = list(fasta(d + "/y.fasta")); assert [n for n, _ in Y] == list(G)
        for n, s in Y: assert s.upper() == G[n] and all((c.islower() if c.isalpha() else True) == bool(q) for c, q in zip(s, L[n]))
        # and twice through is nothing at all
        make(genome, seed, d + "/x2.fa", d + "/map2"); assert open(d + "/x.fa").read() == open(d + "/x2.fa").read()
        back(d + "/map", d + "/x.fa", d + "/z.fa"); assert dict(fasta(d + "/z.fa")) == G
    print(f"{len(G)} sequences, {turned} turned, order {'changed' if moved else 'kept'}; {len(want)} features in GFF3 and .out and all letters of the masked genome are where they belong")
if __name__ == "__main__":
    a = sys.argv[1:]
    if len(a) == 5 and a[0] == "make": make(*a[1:])
    elif len(a) == 4 and a[0] == "back": back(*a[1:])
    elif len(a) == 3 and a[0] == "test": test(*a[1:])
    else: sys.exit(__doc__)
