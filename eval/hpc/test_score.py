#!/usr/bin/env python3
"""test_score.py [EVIDENCE]: the scoring programs on made-up genomes and libraries whose answer is known. Takes a minute; wants
blastn, cd-hit-est and numpy, and for the judge also hmmsearch, diamond and the folder that install_score.sh fills. Ends with
an error if anything differs."""
import os, random, subprocess, sys, tempfile
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); R = random.Random(3); bad = []
rs = lambda n: "".join(R.choices("ACGT", k=n)); rc = lambda s: s.translate(str.maketrans("ACGT", "TGCA"))[::-1]
mut = lambda s, d: "".join(R.choice("ACGT") if R.random() < d * 4 / 3 else c for c in s)
run = lambda *a: subprocess.run([sys.executable, HERE + "/" + a[0], *map(str, a[1:])], check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
write = lambda p, s: open(p, "w").write(s)
table = lambda p: [dict(zip(h, l.rstrip("\n").split("\t"))) for f in [open(p)] for h in [next(f).rstrip("\n").split("\t")] for l in f]
def same(what, got, want):
    if got != want: bad.append(what)
    print("ok   " if got == want else "WRONG", what, "" if got == want else f"got {got}, expected {want}")


def bases():
    """random rows that overlap, both formats, across the border of a chunk, against counting base by base"""
    S = {"a": 8_400_000, "b": 300_000}; g = {n: np.frombuffer(rs(k).encode(), np.uint8).copy() for n, k in S.items()}; g["a"][1000:1500] = 78
    write("g.fa", "".join(f">{n}\n{s.tobytes().decode()}\n" for n, s in g.items())); C = ["LTR/Gypsy", "DNA/hAT", "Satellite", "LINE/L1"]; lib = {f"m{i}": C[i % 4] for i in range(12)}
    write("l.fa", "".join(f">{m}#{c}\n{rs(500)}\n" for m, c in lib.items())); TR = [("a", 50000, 60000), ("b", 0, 500), ("a", 7_999_990, 8_000_020)]; write("t.bed", "".join(f"{q}\t{b}\t{e}\n" for q, b, e in TR)); A = {}
    for k in ("curated", "x", "y.own"):
        A[k] = v = []
        for _ in range(600):
            q = R.choice("aaab"); L = R.randint(20, 3000); b = R.choice([R.randint(0, S[q] - L), 7_998_500 if q == "a" else 0]); v.append((q, b, b + L, R.randint(100, 10 ** 6), R.choice([*lib, "(CA)n", "(CA)n"]), R.random() < .5))
        with open(k, "w") if k != "y.own" else open("y.gff3", "w") as o:
            for i, (q, b, e, s, m, c) in enumerate(v):
                cl = lib.get(m, "Simple_repeat")
                if k == "y.own": o.write(f"{q}\trefrain\tx\t{b + 1}\t{e}\t{s}\t{'-' if c else '+'}\t.\tID=R{i};Name={m};Classification={cl};Target={m} 1 400;Divergence=0.1\n")
                else: o.write(f"{s} 9.0 0.0 0.0 {q} {b + 1} {e} ({S[q] - e}) {'C' if c else '+'} {m} {cl} {'(100) 400 1' if c else '1 400 (100)'} {i + 1}\n")
    write("arms.tsv", "arm\tkind\tannotation\tlibrary\tmasked\ttime\ncurated\tmask\tcurated\tl.fa\t-\t-\nx\tmask\tx\tl.fa\t-\t-\ny.own\trefrain\ty.gff3\tl.fa\t-\t-\n"); run("bases.py", "g.fa", "c1", "arms.tsv", "t.bed", "b", 2)
    def paint(v):
        w = {q: np.zeros(k, np.uint8) for q, k in S.items()}; sc = {q: np.zeros(k, int) for q, k in S.items()}; sim = {q: np.zeros(k, bool) for q, k in S.items()}
        for q, b, e, s, m, _ in v:
            if m not in lib: sim[q][b:e] = True; continue
            z = sc[q][b:e] < s; w[q][b:e][z] = 2 if lib[m] == "Satellite" else 1; sc[q][b:e][z] = s
        return w, sim
    P = {k: paint(v) for k, v in A.items()}; got = {(r["view"], r["arm"]): (r["reference_bp"], r["masked_bp"], r["sensitivity"], r["precision"]) for r in table("b/bases.tsv")}
    for v in ("main", "tandem", "hidden"):
        for k in A:
            n = np.zeros(3, int)
            for q in S:
                (rw, rsim), (pw, ps) = P["curated"], P[k]; r, p = rw[q] > 0, pw[q] > 0; ok = g[q] != 78
                if v != "hidden": ok &= ~(rsim[q] & ~r)
                else: r, p = r | rsim[q], p | ps[q]
                if v == "main":
                    ok &= rw[q] != 2
                    for s, b, e in TR:
                        if s == q: ok[b:e] = False
                n += (r & ok).sum(), (p & ok).sum(), (r & p & ok).sum()
            same(f"bases, view {v}, arm {k}", got[v, k], (str(n[0]), str(n[1]), f"{n[2] / n[0]:.4f}", f"{n[2] / n[1]:.4f}"))


def library():
    """one satellite in many shapes; units too short for blastn; ordinary duplicates; LTR element beside its parts"""
    rot = lambda s, k: s[k:] + s[:k]; u, a, l, i, y, z = rs(181), rs(1000), rs(400), rs(3000), rs(40), rs(25); s = "ACTGGACTTGAC"
    o = dict(U=u, U_rot=mut(rot(u, 60), .05), U_rc=mut(rc(rot(u, 100)), .05), U_2half=mut((rot(u, 30) * 3)[:452], .05), U_dimer=mut(u * 2, .05), U_30=mut(rot(u, 45) * 30, .05), other=rs(170), A=a, A_like=mut(a, .08), A_part=mut(rc(a[300:600]), .02), E=l + i + mut(l, .02), E_ltr=mut(l, .03), E_inner=mut(i, .03),
             S12=s, S12rc=rc(rot(s, 5)) * 2, S25=z, S25x4=rot(z, 7) * 4, S40=y, S40rc=rc(rot(y, 20)), S40other=rs(40))
    write("l.fa", "".join(f">{k}#Unknown\n{v}\n" for k, v in o.items())); run("library_quality.py", "l.fa", "q", 2); G = {}
    for r in table("q/same_unit.tsv"): G.setdefault(r["group"], []).append(r["model"])
    same("library, same unit", sorted(sorted(v) for v in G.values()), sorted(sorted(k for k in o if k.split("_")[0].split("rc")[0].split("x")[0] == n) for n in ("U", "S12", "S25", "S40")))
    same("library, period", {r["model"]: r["period"] for r in table("q/models.tsv") if r["model"] in ("U_2half", "U_dimer", "U_30", "A", "E")}, dict(U_2half="181", U_dimer="181", U_30="181", A="0", E="0"))
    same("library, contained", sorted(r["model"] for r in map(lambda l: dict(model=l.split("\t")[0]), list(open("q/contained.tsv"))[1:]) if r["model"][0] in "AEo"), ["A_like", "A_part", "E_inner", "E_ltr"])


def ends():
    """a model joined from two families, one that stops 300 bp early, two that run too far, on both strands"""
    X, Y, V, U, Z = rs(1000), rs(900), rs(1200), rs(1500), rs(800); lib = dict(J=X + Y, X=X, Y=Y, V=V, W=U[:1200], Z=Z + rs(200), Z5=rs(150) + Z[::-1]); g, rows = [], []
    for k in range(40):
        for el, m, cb, ce in ((X, "J" if k % 2 else "X", 0, 1000), (Y, "J", 1000, 1900) if k % 2 else (Y, "Y", 0, 900), (V, "V", 0, 1200), (U, "W", 0, 1200), (Z, "Z", 0, 800), (Z[::-1], "Z5", 150, 950)):
            g.append(rs(R.randint(500, 2500))); c = R.random() < .5; a = sum(map(len, g)); s = mut(el, .05); g.append(rc(s) if c else s); b = a + len(s)
            if m == "W": a, b = (a + 300, b) if c else (a, b - 300)
            rows.append((a, b, m, c, cb, ce))
    g.append(rs(1000)); write("g2.fa", ">c\n" + "".join(g) + "\n"); write("l2.fa", "".join(f">{k}#DNA\n{v}\n" for k, v in lib.items())); write("none.bed", "")
    with open("a.out", "w") as o:
        for i, (a, b, m, c, cb, ce) in enumerate(rows): L = len(lib[m]); o.write(f"5000 5.0 0.0 0.0 c {a + 1} {b} (9) {'C' if c else '+'} {m} DNA {f'({L - ce}) {ce} {cb + 1}' if c else f'{cb + 1} {ce} ({L - ce})'} {i + 1}\n")
    run("library_quality.py", "l2.fa", "q2", 2, "--genome", "g2.fa", "--cache", "c2", "--annotation", "a.out", "--tandem", "none.bed"); T = {r["model"]: r for r in table("q2/models.tsv")}
    same("ends, joined", [l.split("\t")[0] for l in list(open("q2/joined.tsv"))[1:]], ["J"]); same("ends, breaks", [k for k, r in T.items() if r["breaks"] != "-"], ["J"])
    same("ends, too far", {k: (r["too_far_5"], r["too_far_3"]) for k, r in T.items() if (r["too_far_5"], r["too_far_3"]) != ("0", "0")}, dict(Z=("0", "200"), Z5=("150", "0")))
    same("ends, too early", [(k, x) for k, r in T.items() for x in "53" if r["alike_beyond_" + x] not in "-" and float(r["alike_beyond_" + x]) >= .3], [("W", "3")])
    same("ends, bases", {k: int(r["genome_bp"]) for k, r in T.items()}, {k: sum(b - a for a, b, m, *_ in rows if m == k) for k in lib})


def judge(ev):
    """families, a long duplicated segment and an array, planted in random sequence"""
    g, L = [], []; at = lambda: sum(map(len, g)); gap = lambda: g.append(rs(R.randint(15000, 30000)))
    def fam(name, n, k, d, tsd=0, sub=None):
        u = rs(n); gap()
        for i in range(k):
            c = mut(u, d); t = rs(tsd); g.append(t); L.extend([(name, at() + (sub or (0, n))[0], at() + (sub or (0, n))[1])] if not i else []); g.extend((rc(c) if i and R.random() < .5 else c, t)); gap()
    fam("20copies", 1000, 20, .05, 8); fam("5copies", 800, 5, .08, 6); fam("3copies", 800, 3, .05); fam("2copies", 800, 2, .05); fam("inside", 5000, 15, .05, 5, (2000, 3000)); fam("segment", 30000, 3, .02, 0, (14000, 15000))
    u = rs(300); L.append(("array", at() + 3000, at() + 3900)); g.append("".join(mut(u, .08) for _ in range(30))); gap(); L.append(("random", at() - 9000, at() - 8000))
    write("g3.fa", ">c\n" + "".join(g) + "\n"); write("loci.tsv", "id\tsequence\tstart\tend\n" + "".join(f"{n}\tc\t{b}\t{e}\n" for n, b, e in L)); write("none.bed", "")
    run("judge.py", "g3.fa", "c3", "loci.tsv", "none.bed", "-", os.path.abspath(ev), "j", 2); V = {r["id"]: r for r in table("j/verdict.tsv")}
    same("judge", {k: r["verdict"] for k, r in V.items()}, {"20copies": "repeat", "5copies": "repeat", "3copies": "unclear", "2copies": "not", "inside": "repeat", "segment": "not", "array": "tandem", "random": "not"})
    same("judge, target site duplications", [k for k, r in V.items() if int(r["tsd"]) >= 2 and float(r["tsd_p"]) < .01], ["20copies", "5copies", "inside"])


ev = os.path.abspath(sys.argv[1]) if len(sys.argv) > 1 else None
with tempfile.TemporaryDirectory() as d:
    os.chdir(d); bases(); library(); ends(); judge(ev) if ev else print("judge not tested, no EVIDENCE given"); os.chdir("/")
sys.exit(f"{len(bad)} wrong: {', '.join(bad)}" if bad else 0)
