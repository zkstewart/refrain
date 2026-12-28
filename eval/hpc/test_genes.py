#!/usr/bin/env python3
"""test_genes.py [TE.hmm]: hidden_genes.py, score_genes.py and their intervals on made-up genomes whose answer is known. Takes a few seconds; wants
numpy, and for the transposon genes hmmsearch and the profiles of install_genes.sh ($W/genes/db/te.hmm). Ends with an error if
anything differs. gene_groups.py is not tested here: it needs real proteins."""
import os, random, shutil, subprocess, sys, tempfile
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); from gene_models import over_blocks
R = random.Random(11); bad = []; hmm = os.path.abspath(sys.argv[1]) if len(sys.argv) > 1 else None; rc = lambda s: s.translate(str.maketrans("ACGT", "TGCA"))[::-1]
table = lambda p: [dict(zip(h, l.rstrip("\n").split("\t"))) for f in [open(p)] for h in [next(f).rstrip("\n").split("\t")] for l in f]
def run(*a, ok=True):
    r = subprocess.run([sys.executable, HERE + "/" + a[0], *map(str, a[1:])], stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    if (r.returncode == 0) != ok: bad.append(a[0]); print("WRONG", "it failed" if ok else "it should have refused", *a, r.stdout[-600:])
def same(what, got, want):
    if got != want: bad.append(what)
    print("ok   " if got == want else "WRONG", what, "" if got == want else f"got {got}, expected {want}")

def genome():
    """120 genes of one to four exons on both strands of two sequences; groups 1, 2, 3, 4, 5, 3 in turn, families of two"""
    S = {"c1": [R.choice("ACGT") for _ in range(400_000)], "c2": [R.choice("ACGT") for _ in range(200_000)]}; G = []; cod = [a + b + c for a in "ACGT" for b in "ACGT" for c in "ACGT" if a + b + c not in ("TAA", "TAG", "TGA")]
    for i in range(120):
        q, p = ("c1", 1000 + 4900 * i) if i < 80 else ("c2", 1000 + 4900 * (i - 80)); c = "ATG" + "".join(R.choice(cod) for _ in range(R.randint(100, 300))) + "TAA"; k = R.randint(1, 4); at = [0, *sorted(R.sample(range(30, len(c) - 30), k - 1)), len(c)]; d = R.choice("+-"); ex = []; c = c if d == "+" else rc(c)
        for a, b in zip(at, at[1:]): S[q][p:p + b - a] = c[a:b]; ex.append((p, p + b - a)); p += b - a + R.randint(60, 300)
        G.append((f"g{i}", "123453"[i % 6], q, d, ex))
    S = {q: "".join(s) for q, s in S.items()}; os.makedirs("grp", exist_ok=True); open("g.fa", "w").write("".join(f">{q}\n{s}\n" for q, s in S.items())); w = lambda *x, f: print(*x, sep="\t", file=f)
    with open("grp/yeast.genes.tsv", "w") as o, open("grp/yeast.groups.bed", "w") as bed, open("g.gff", "w") as gff:
        w(*"gene group family sequence start end strand why".split(), f=o)
        for g, k, q, d, ex in G:
            w(g, k, f"f{int(g[1:]) // 12}", q, ex[0][0], ex[-1][1], d, "-", f=o); w(q, ".", "mRNA", ex[0][0] + 1, ex[-1][1], ".", d, ".", f"ID=t{g};Parent={g}", f=gff)
            for a, b in ex: w(q, a, b, g, k, d, f=bed); w(q, ".", "CDS", a + 1, b, ".", d, 0, f"Parent=t{g}", f=gff)
    return S, G

def hidden(S, G):
    """random masks and tandem repeats against counting base by base"""
    M, T = {}, {q: set() for q in S}
    for q in S:
        for _ in range(60): b = R.randrange(len(S[q]) - 300); T[q].update(range(b, b + R.randint(20, 300)))
    with open("t.bed", "w") as o: o.writelines(f"{q}\t{b}\t{b + 1}\ttrf\n" for q in T for b in sorted(T[q]))
    for m, n in (("x", 150), ("y", 400)):
        M[m] = {q: set() for q in S}
        for q in S:
            for _ in range(n): b = R.randrange(len(S[q]) - 500); M[m][q].update(range(b, b + R.randint(20, 500)))
        with open(m + ".fa", "w") as o: o.writelines(f">{q}\n{''.join(c.lower() if i in M[m][q] else c for i, c in enumerate(s))}\n" for q, s in S.items())
    a = ("grp/yeast.groups.bed", "h", "x=x.fa", "y=y.fa", "--tandem", "t.bed", "--genes", "grp/yeast.genes.tsv", "--boot", 200, "--genome", "g.fa"); run("hidden_genes.py", *a); r = table("h.summary.tsv")
    B = {(q, i): k for _, k, q, _, ex in G for a, b in ex for i in range(a, b)}; V = {"every": lambda q, i: True, "outside": lambda q, i: i not in T[q]}
    for name, ks in (("1-3 host genes", "123"), ("4 unclear", "4"), ("1-4 all but transposon genes", "1234")):
        for v, f in V.items():
            all_ = sum(f(q, i) for q, i in B); n = sum(k in ks and f(*x) for x, k in B.items())
            for m in "xy": w = sum(k in ks and f(*x) and x[1] in M[m][x[0]] for x, k in B.items()); same(f"hidden, {name}, {v}, {m}", [(z["coding_bases"], z["hidden_bases"], z["hidden_pct"], z["all_pct"]) for z in r if (z["group"], z["view"], z["mask"]) == (name, v, m)], [(str(n), str(w), f"{100 * w / n:.4f}", f"{100 * n / all_:.2f}")])
    same("main row of a control", {(z["group"], z["view"], z["main"]) for z in r + table("h.pairs.tsv") if z["main"] != "-"}, {("1-4 all but transposon genes", "outside", "main"), ("1-3 host genes", "outside", "beside")})
    with open("turned.fa", "w") as o: o.writelines(l if l[0] == ">" else l.rstrip("\n").translate(str.maketrans("ACGTacgt", "TGCAtgca"))[::-1] + "\n" for l in open("y.fa"))
    run("hidden_genes.py", a[0], "h3", "x=turned.fa", *a[4:], ok=False)
    os.makedirs("o", exist_ok=True); shutil.copy("grp/yeast.groups.bed", "o/unknown.groups.bed"); b = ("o/unknown.groups.bed", "h2", *a[2:]); run("hidden_genes.py", *b, ok=False); run("hidden_genes.py", *b, "--role", "sealed")
    same("main row of the others", {(z["group"], z["main"]) for z in table("h2.summary.tsv") if z["main"] != "-"}, {("1-3 host genes", "main"), ("1-4 all but transposon genes", "beside")})

def scores(S, G):
    """predictions with known faults: every fifth gene of groups 1 to 3 missed by "none", every third exon chain broken by "b", which also invents genes"""
    def gtf(f, P, head=""):
        with open(f, "w") as o: o.write(head); o.writelines(f'{q}\tA\tCDS\t{a + 1}\t{b}\t1\t{d}\t0\ttranscript_id "g{n}.t1"; gene_id "g{n}";\n' for n, (q, d, ex) in enumerate(P) for a, b in ex)
    H = [g for g in G if g[1] in "123"]; N = [(q, d, ex) for i, (_, _, q, d, ex) in enumerate(H) if i % 5]; B = [(q, d, ex if i % 3 else [(ex[0][0] + 3, ex[0][1]), *ex[1:]]) for i, (_, _, q, d, ex) in enumerate(H)] + [("c2", "+", [(197000 + 90 * i, 197060 + 90 * i)]) for i in range(20)]
    os.makedirs("p", exist_ok=True); gtf("p/none.gtf", N, "# yeast none ab, x, 600000 bases, 0.00 % in lower case, x\n"); gtf("b.gtf", B); a = ("--genome", "g.fa", "--genes", "g.gff", "--groups", "grp", "--hmm", hmm, "--boot", 400)
    run("score_genes.py", "yeast", "s", "none=p/none.gtf", "b=b.gtf", *a); r = {z["mask"]: z for z in table("s.scores.tsv") if z["group"] == "123"}; n = len(H); rn, rb = len(N), n - (n + 2) // 3; f = lambda s, p: 2 * s * p / (s + p)
    want = {"none": (rn / n, 1, f(rn / n, 1)), "b": (rb / n, rb / (n + 20), f(rb / n, rb / (n + 20)))}
    for m, (s, p, h) in want.items(): same(f"scores of {m}", [r[m][x] for x in ("gene_sn", "precision_all", "f1_all", "transposon")], [f"{100 * s:.2f}", f"{100 * p:.2f}", f"{100 * h:.2f}", "0"])
    q = [z for z in table("s.pairs.tsv") if z["resampled"].startswith("blocks")]; same("differences over blocks", [(z["measure"], z["a_minus_b"]) for z in q], [(w, f"{100 * (x - y):.3f}") for w, x, y in zip(("gene_sn", "precision_all", "f1_all"), want["none"], want["b"])])
    same("the difference lies in its interval", all(float(z["lo"]) < float(z["a_minus_b"]) < float(z["hi"]) for z in q), True)
    run("score_genes.py", "yeast", "u", "--qualify", "p", *a); E = {(q, d, x) for q, d, ex in N for x in ex}; A = {(g[2], g[3], x) for g in H for x in g[4]}; same("a genome that qualifies", [(z["exon_sn_without_hints"], z["qualifies"]) for z in table("u.qualifies.tsv")], [(f"{100 * len(E) / len(A):.2f}", "yes")])
    gtf("p/none.gtf", N[::3], "# yeast none ab, x, 600000 bases, 0.00 % in lower case, x\n"); run("score_genes.py", "yeast", "v", "--qualify", "p", *a); same("a genome that does not", [z["qualifies"] for z in table("v.qualifies.tsv")], ["no"])
    gtf("p/none.gtf", N, "# yeast rm2.s1 ab, x, 600000 bases, 9.00 % in lower case, x\n"); run("score_genes.py", "yeast", "w", "--qualify", "p", *a, ok=False)
    for h in ("none ab, x, 600000", "rm2.s1 ab, x, 500000", "rm2.s1 hints, x, 600000"):         # another mask, a part of the genome, hints beside none
        gtf("n.gtf", N, "# yeast none ab, x, 600000 bases, 0.00 % in lower case, x\n"); gtf("c.gtf", N, f"# yeast {h} bases, 9.00 % in lower case, x\n"); run("score_genes.py", "yeast", "x", "none=n.gtf", "rm2.s1=c.gtf", *a, ok=False)
    gtf("p/none.gtf", N, "# yeast none ab, x, 500000 bases, 0.00 % in lower case, x\n"); run("score_genes.py", "yeast", "y", "--qualify", "p", *a, ok=False)

def intervals(n=400):
    """how often the interval over blocks holds the true difference, when windows of 100 kb share density, difficulty and what a mask hurts"""
    g = np.random.default_rng(5)
    def one(B, w=10):
        s = (2, B, w); d = g.poisson(9 * g.gamma(3, 1 / 3, s[1:])); hurt = g.random(s) < np.array([.12, .04])[:, None, None]; f = g.binomial(g.binomial(d, g.beta(4, 2, s[1:])), np.where(hurt, .3, .99)); te = g.binomial(g.poisson(4.5, s[1:]), np.array([.03, .08])[:, None, None])
        return d.sum(1), np.stack([f, f + g.binomial(d, .35 * (1 - .3 * hurt)), te, f], 1).sum(3)
    k, X = one(200_000); X = X.sum(2); sn, pr = X[:, 0] / k.sum(), X[:, 3] / (X[:, 1] + X[:, 2]); t = [v[0] - v[1] for v in (sn, pr, 2 * sn * pr / (sn + pr))]
    for B in (15, 50, 140): c = np.mean([[lo <= t[m] <= hi for m, (*_, lo, hi) in enumerate(over_blocks(*one(B), 1000, i))] for i in range(n)], 0); same(f"intervals over {B} blocks hold the truth in {' '.join(f'{100 * x:.1f}' for x in c)} %", bool((c > .91).all() and (c < .985).all()), True)

with tempfile.TemporaryDirectory() as t:
    os.chdir(t); x = genome(); hidden(*x); scores(*x) if hmm else print("no TE.hmm: scores left out"); intervals()
sys.exit(f"WRONG: {len(bad)}" if bad else 0)
