#!/usr/bin/env python3
"""test_score.py [EVIDENCE]: the scoring programs on made-up genomes and libraries whose answer is known, and the names of the arms in
arms.sh and summary.py. Takes a minute; wants blastn, cd-hit-est and numpy, and for the judge also hmmsearch, diamond and the folder that install_score.sh fills. Ends with
an error if anything differs."""
import gzip, hashlib, os, random, re, shutil, subprocess, sys, tempfile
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
    P = {k: paint(v) for k, v in A.items()}; run("bases.py", "g.fa", "c1", "arms.tsv", "t.bed", "none", 2, "--reference", "none"); nr = {(r["view"], r["arm"]): (r["reference_bp"], r["masked_bp"], r["sensitivity"], r["precision"], r["F1"]) for r in table("none/bases.tsv")}
    for v in ("main", "hidden"):
        for k in A:
            n = 0
            for q in S:
                w, si = P[k]; ok = g[q] != 78
                for s, b, e in TR if v == "main" else (): ok[b:e] &= s != q
                n += ((w[q] > 0) & ok).sum() if v == "main" else ((w[q] > 0) | si[q])[ok].sum()
            same(f"bases without a reference, view {v}, arm {k}", nr[v, k], ("none", str(n), "-", "-", "-"))
    same("bases without a reference, no other table", sorted(os.listdir("none")), ["arms_read.tsv", "bases.tsv"])
    for ref in ("curated", "none"):
        run("disputed.py", "sample", "g.fa", "c1", "arms.tsv", "t.bed", "-", "d_" + ref, 2, "--pairs", "x,y.own", "--n", 30, "--reference", ref)
        write("v.tsv", "id\tverdict\n" + "".join(f"{r['id']}\trepeat\n" for r in table(f"d_{ref}/loci.tsv"))); run("disputed.py", "estimate", "d_" + ref, "v.tsv"); J = table(f"d_{ref}/judged.tsv")
        same(f"judged, reference {ref}", (list(J[0])[2:7:3], [(r["arm"], r["measure"], r["high"] if r["measure"][0] == "p" else "") for r in J], {r["stratum"] for r in table(f"d_{ref}/strata.tsv")}, J[0]["as_is"] == "-", J[0]["if_as_easy_as_known"] == "-"),
             (["measure", "low_to"], [(a, m, "1.0000" if m[0] == "p" else "") for a in ("x", "y.own") for m in (("precision", "sensitivity") if ref != "none" else ("precision_all_judged",))], {"only_x", "only_y.own", "both"} | ({"missed"} if ref != "none" else set()), ref == "none", ref == "none"))
    # two of the three LTR/Gypsy models of the reference get another class: this changes the tables of names and nothing else
    write("lab.tsv", "m0\tDNA/TcMar\tLTR/Gypsy\twhy\nm4\tUnknown\tLTR/Gypsy\twhy\nm8\tLTR/Gypsy\n"); run("bases.py", "g.fa", "c1", "arms.tsv", "t.bed", "bl", 2, "--labels", "lab.tsv"); text = lambda p: open(p).read()
    same("labels, other tables", [x for x in ("bases", "classes", "ages", "copies", "completeness", "differences") if text(f"b/{x}.tsv") != text(f"bl/{x}.tsv")], [])
    same("labels, names as published", (text("bl/names_published.tsv"), text("bl/confusion_published.tsv"), text("b/names_published.tsv")), (text("b/names.tsv"), text("b/confusion.tsv"), text("b/names.tsv")))
    def of(p, a):
        s = {}
        for r in table(p):
            if r["arm"] == a: s[r["reference_class"]] = s.get(r["reference_class"], 0) + int(r["bp"])
        return s
    for a in ("curated", "x"):
        p, q = of("b/confusion.tsv", a), of("bl/confusion.tsv", a); moved = q["DNA/TcMar"] + q["Unknown"]
        same(f"labels, arm {a}", (q["DNA/TcMar"] > 0, q["Unknown"] > 0, q["LTR/Gypsy"] + moved == p["LTR/Gypsy"], {k: v for k, v in q.items() if k not in ("DNA/TcMar", "Unknown", "LTR/Gypsy")} == {k: v for k, v in p.items() if k != "LTR/Gypsy"}), (True,) * 4)
    got = {(r["view"], r["arm"]): (r["reference_bp"], r["masked_bp"], r["sensitivity"], r["precision"]) for r in table("b/bases.tsv")}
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


def nothing():
    """an arm that masks nothing against one that masks one place, and two such arms; a library of units under 11 bp; a genome exchanged behind its cache"""
    s = rs(100_000); write("g6.fa", f">c\n{s}\n"); write("l6.fa", f">m#DNA\n{s[5000:6000]}\n"); write("s6.fa", ">s#Satellite\nACGTTGCA\n"); write("no.out", ""); write("one.out", "900 1.0 0.0 0.0 c 5001 6000 (94000) + m DNA 1 1000 (0) 1\n"); write("no.bed", "")
    write("arms6.tsv", "arm\tkind\tannotation\tlibrary\tmasked\ttime\ncurated\tmask\tone.out\tl6.fa\t-\t-\nx\tmask\tone.out\tl6.fa\t-\t-\ny\tmask\tno.out\t-\t-\t-\nz\tmask\tno.out\ts6.fa\t-\t-\n")
    for ref in ("curated", "none"):
        run("disputed.py", "sample", "g6.fa", "c6", "arms6.tsv", "no.bed", "-", "n_" + ref, 1, "--pairs", "x,y", "--n", 5, "--reference", ref); write("v6.tsv", "id\tverdict\n" + "".join(f"{r['id']}\trepeat\n" for r in table(f"n_{ref}/loci.tsv"))); run("disputed.py", "estimate", "n_" + ref, "v6.tsv")
        same(f"judged, an arm that masks nothing, reference {ref}", {(r["arm"], r["measure"]): r["low"] for r in table(f"n_{ref}/judged.tsv")}, {("x", "precision"): "1.0000", ("x", "sensitivity"): "1.0000", ("y", "precision"): "-", ("y", "sensitivity"): "0.0000"} if ref != "none" else {("x", "precision_all_judged"): "1.0000", ("y", "precision_all_judged"): "-"})
    run("disputed.py", "sample", "g6.fa", "c6", "arms6.tsv", "no.bed", "-", "n2", 1, "--pairs", "y,z", "--n", 5, "--reference", "none"); same("judged, two arms that mask nothing", table("n2/loci.tsv"), [])
    run("library_quality.py", "s6.fa", "q6", 1, "--genome", "g6.fa", "--cache", "c6", "--annotation", "no.out", "--tandem", "no.bed"); same("library, only units under 11 bp", (table("q6/models.tsv"), open("q6/quality.tsv").readline()), ([], "models\t1\n"))
    write("g6.fa", f">c\n{rs(100_000)}\n"); same("another genome than the cache holds", subprocess.run([sys.executable, HERE + "/bases.py", "g6.fa", "c6", "arms6.tsv", "no.bed", "b6", "1"], capture_output=True).returncode, 1)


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


def names():
    """a folder with every name of the plan: which arms and pairs arms.sh makes of it, and which runs summary.py joins"""
    os.makedirs("W/code"); W = os.path.abspath("W"); env = {"PATH": os.environ["PATH"], "W": W}
    for f in ("env.sh", "arms.sh", "genomes.tsv", "orders.tsv", "seeds.tsv"): os.symlink(f"{HERE}/{f}", f"W/code/{f}")
    MASKS = ["curated", "rm2.s1", "rm2.s2", "rm2.s3", "rm2.s1.clean", "rm2.s2.clean", "rm2.s3.clean", "refrain.holdout", "refrain.holdout.d1", "refrain.holdout.d2", "refrain.shipped", "refrain.none", "refrain.holdout.clean"]; RUNS = ["holdout", "holdout.d1", "holdout.d2", "shipped", "none"]
    def genome(g, masks, runs_):
        for m in masks:
            os.makedirs(f"W/mask/{g}/{m}")
            write(f"W/mask/{g}/{m}/lib.fa", ">x\nA\n" if m != "refrain.none" else "")
            with gzip.open(f"W/mask/{g}/{m}/{g}.fa.out.gz", "wt") as o: o.write("x\n")
        for r in runs_: os.makedirs(f"W/refrain/{g}/{r}"); write(f"W/refrain/{g}/{r}/run.tsv", "x\n"); write(f"W/refrain/{g}/{r}/library.fa", ">x\nA\n")
    def ask(g):
        r = subprocess.run(["bash", "-euo", "pipefail", "-c", f"N={g}; . $W/code/env.sh; . $W/code/arms.sh; list_arms > $W/a.tsv; default_pairs $W/a.tsv"], env=env, capture_output=True, text=True)
        return [l.split("\t")[0] for l in list(open("W/a.tsv"))[1:]], r.stdout.strip(), r.returncode, "NO HOLD-OUT RUN" in r.stderr
    own = [r + ".own" for r in RUNS]; genome("fly", MASKS, RUNS); a = ask("fly"); same("arms, all names", (sorted(a[0]), *a[1:]), (sorted(MASKS + own), "rm2.s1,holdout.own;rm2.s1,refrain.holdout", 0, False)); same("arms, an empty library", [l.split("\t")[0] for l in open("W/a.tsv") if l.split("\t")[3] == "-"], ["refrain.none"])
    genome("sorghum", ["curated", "rm2.s2", "rm2.s1", "refrain.shipped", "refrain.none"], ["none", "shipped"]); same("arms, shipped for the hold-out run", ask("sorghum")[1:], ("rm2.s1,shipped.own;rm2.s1,refrain.shipped", 0, True))
    genome("maize", MASKS[:4] + ["refrain.shipped"], ["shipped"]); same("arms, sealed and locked", ask("maize"), (MASKS[:4], "", 0, False)); genome("sim_plant_r2", ["rm2.s1", "refrain.shipped"], ["shipped"]); same("arms, second replicate locked", ask("sim_plant_r2"), (["rm2.s1"], "", 0, False))
    write("W/code/refrain.version", "abc\n"); write("W/code/frozen", "abc\n" + hashlib.sha256(open("W/code/arms.sh", "rb").read()).hexdigest() + "  code/arms.sh\n"); same("arms, sealed, shipped does not stand in", ask("maize")[1:], ("", 0, False)); same("arms, simulated", ask("sim_plant_r2")[1:], ("rm2.s1,shipped.own;rm2.s1,refrain.shipped", 0, False))
    genome("worm", ["curated", "rm2s1"], []); same("arms, a name that is not in the plan", ask("worm")[2], 1)
    H = "view\tarm\treference_bp\tmasked_bp\tsensitivity\tlow\thigh\tprecision\tlow\thigh\tF1\tlow\thigh\n"; R_ = lambda k, ref="100": "".join(f"main\t{x}\t{ref}\t{i + k}\t{'-' if ref == 'none' else (i + k) / 100}" + "\t-" * 8 + "\n" for i, x in enumerate(MASKS + own))
    J = "pair\tarm\tmeasure\tlow\thigh\n" + "".join(f"rm2.s1,{b}\t{a}\tprecision\t{v}\t.9\n" for b in ("holdout.own", "refrain.holdout") for a, v in (("rm2.s1", .5), (b, .6)))
    for g, k, ref in (("fly", 0, "curated"), ("worm", 40, "curated"), ("chicken", 0, "none")): os.makedirs(f"W/score/{g}/bases"); os.makedirs(f"W/score/{g}/disputed"); write(f"W/score/{g}/bases/bases.tsv", H + R_(k, "none" if ref == "none" else "100")); write(f"W/score/{g}/disputed/judged.tsv", J); write(f"W/score/{g}/reference.txt", ref + ": x\n"); write(f"W/score/{g}/done", "x")
    for g, ref in (("sim_plant_r1", "truth"), ("sim_plant_r1_null", "none")): os.makedirs(f"W/score/{g}"); write(f"W/score/{g}/result.tsv", "measure\trm2.s1\trm2.s2\trefrain.shipped\tshipped.own\nF1\t0.5\t0.7\t0.8\t0.9\n"); write(f"W/score/{g}/reference.txt", ref + ": x\n"); write(f"W/score/{g}/done", "x")
    subprocess.run([sys.executable, HERE + "/summary.py", "s", "holdout.own", "rm2"], env=env, check=True, stdout=subprocess.DEVNULL); V = {(r["genome"], r["arm"], r["measure"]): (r["median"], r["low"], r["high"], r["runs"]) for r in table("s.values.tsv")}
    same("summary, runs joined", {a: v for (g, a, m), v in V.items() if g == "fly" and m == "main: masked_bp"},
         {"curated": ("0", "0", "0", "1"), "rm2": ("2", "1", "3", "3"), "rm2.clean": ("5", "4", "6", "3"), "refrain.holdout": ("8", "7", "9", "3"), "refrain.shipped": ("10", "10", "10", "1"), "refrain.none": ("11", "11", "11", "1"), "refrain.holdout.clean": ("12", "12", "12", "1"), "holdout.own": ("14", "13", "15", "3"), "shipped.own": ("16", "16", "16", "1"), "none.own": ("17", "17", "17", "1")})
    T = {(r["role"], r["measure"]): (r["arm_a"], r["arm_b"], r["genomes"], r["a_higher"], r["without_both"]) for r in table("s.test.tsv")}
    same("summary, tests by role", {k: v for k, v in T.items() if "F1" in k[1] or "low" in k[1] and "holdout.own" in k[1] or k == ("seen", "main: sensitivity")}, {("seen", "main: sensitivity"): ("holdout.own", "rm2", "2", "2", "-"), **{(x, "judged, rm2,holdout.own: precision, low"): ("holdout.own", "rm2", n, n, "-") for x, n in (("seen", "2"), ("open", "1"))},
         ("sim_open", "simulated: F1"): ("shipped.own", "rm2", "1", "1", "-"), ("sim_open", "without transposons: F1"): ("shipped.own", "rm2", "1", "1", "-")})
    same("summary, reference", {r["genome"]: r["reference"] for r in table("s.values.tsv")}, {"fly": "curated", "worm": "curated", "chicken": "none", "sim_plant_r1": "truth", "sim_plant_r1_null": "none"})


def claim():
    """the claim of the plan on twelve made-up genomes: what is needed, ties, the margin, genomes without a result, runs joined, the order of the tests"""
    os.makedirs("C/code"); W = os.path.abspath("C"); [os.symlink(f"{HERE}/{f}", f"C/code/{f}") for f in ("genomes.tsv", "orders.tsv")]; S = [l.split("\t")[0] for l in open(HERE + "/genomes.tsv") if l.split("\t")[1:2] == ["sealed"]]
    same("claim, sealed genomes", len(S), 12); A = ("rm2.s1", "rm2.s2", "rm2.s3", "rm2.s1.clean", "refrain.holdout", "refrain.holdout.d1", "refrain.holdout.d2", "holdout.own", "holdout.d1.own", "holdout.d2.own", "shipped.own")
    def ask(change={}, gone=(), extra=()):
        """change: {genome: {arm: (hidden, sensitivity)}}; gone: genomes, or (genome, arm)"""
        for d in ("C/score", "C/scores"): shutil.rmtree(d, ignore_errors=True); os.makedirs(d)
        for g in S:
            if g in gone: continue
            v = {a: (2.0, .8) for a in A} | {"rm2.s1": (9.0, .1), "rm2.s3": (1.9, .81), "rm2.s1.clean": (1.5, .79), "refrain.holdout": (.5, .8), "refrain.holdout.d1": (.6, .79), "refrain.holdout.d2": (.2, .9), "holdout.own": (.4, .79), "holdout.d1.own": (.3, .78), "holdout.d2.own": (9.0, .99), "shipped.own": (0.0, 1.0)} | change.get(g, {}); v = {a: x for a, x in v.items() if (g, a) not in gone and (g, a.split(".")[0]) not in gone}
            os.makedirs(f"C/score/{g}/bases"); write(f"C/score/{g}/done", "x"); write(f"C/score/{g}/reference.txt", "curated: x\n"); write(f"C/score/{g}/bases/bases.tsv", "view\tarm\tmasked_bp\tsensitivity\tprecision\tF1\n" + "".join(f"{w}\t{a}\t5\t{x if w == 'main' else 0}\t.9\t.9\n" for a, (_, x) in v.items() for w in ("main", "hidden")))
            write(f"C/scores/{g}.hidden.summary.tsv", "genome\trole\tmain\tgroup\tview\tmask\thidden_pct\thalf_pct\n" + "".join(f"{g}\tsealed\t{m}\t{k}\t{w}\t{a}\t{y}\t0\n" for a, (x, _) in v.items() for m, k, w, y in (("main", "1-3 host genes", "outside", x), ("beside", "1-4 all but transposon genes", "outside", x), ("-", "1-3 host genes", "every", 0))))
        r = subprocess.run([sys.executable, HERE + "/summary.py", "c", "--claim", *extra], env={"PATH": os.environ["PATH"], "W": W}, capture_output=True, text=True); text = open("c.claim.txt").read() if not r.returncode else sys.exit(r.stderr); L = text.split("\n")
        return [re.sub(r" *VERDICT, against [^:]*: ", "", l) for l in L if "VERDICT" in l], [int(l.split(" of 12 genomes, p")[0].split()[-1]) for l in L if " of 12 genomes, p" in l], text
    own, lib = (f"DOES NOT HOLD, only {x} passes" for x in ("arm C, refrain with its own annotation", "arm B, refrain's library in RepeatMasker")); no = "DOES NOT HOLD"; only = ". This only describes, because the claim itself did not hold"; inside = "holdout.own: the loss of sensitivity is within the margin in the median genome, but chance is not excluded"
    v, k, t = ask(); same("claim, holds everywhere", (v, k), (["HOLDS"] * 2, [12] * 8)); F = ("arm_a", "arm_b", "hidden_1_3_a", "hidden_1_3_b", "less_hidden_1_3", "sensitivity_a_minus_b", "runs_a", "runs_b", "missing")
    same("claim, medians of three runs, or the first of each", [[r[x] for x in F] for r in table("c.claim.tsv")][::12], [["holdout.own", "rm2", "0.4", "2", "1.6", "-0.01", "3", "3", "-"], ["refrain.holdout", "rm2", "0.5", "2", "1.5", "0", "3", "3", "-"], ["holdout.own", "rm2.clean", "0.4", "1.5", "1.1", "0", "3", "1", "-"], ["refrain.holdout", "rm2.clean", "0.5", "1.5", "1", "0.01", "3", "1", "-"]])
    v, k, t = ask({}, [(S[0], "rm2.s2")]); same("claim, one of three runs failed", ([r["hidden_1_3_b"] for r in table("c.claim.tsv")][0], f"not medians of three: {S[0]}\n" in t), ("9", True))
    bad_ = {"holdout.own": (2.0, .77), "holdout.d1.own": (2.0, .77)}       # a tie in what is hidden, and just at the margin in sensitivity
    v, k, _ = ask({g: bad_ for g in S[:2]}); same("claim, two ties", (v, k[:4]), (["HOLDS"] * 2, [10, 12, 12, 12]))
    v, k, _ = ask({g: {"rm2.s1.clean": (.45, .79)} for g in S[:3]}); same("claim, the clean-up step does as well in arm B", (v, k), (["HOLDS", own], [12, 12, 12, 12, 12, 12, 9, 12]))
    v, k, t = ask({g: bad_ for g in S[:3]}); same("claim, three ties", (v, k[:4], "holdout.own: hiding less is not shown" in t), ([lib, lib + only], [9, 12, 12, 12], True))
    v, k, _ = ask({g: {a: (2.0, .8) for a in A if a.startswith("refrain.")} for g in S[:3]}); same("claim, only refrain's own annotation hides less", (v[0], k[:4]), (own, [12, 12, 9, 12]))
    lost = {"holdout.own": (.4, .7699), "holdout.d1.own": (.4, .7699)}; v, k, t = ask({g: lost for g in S[:3]}); same("claim, sensitivity too low in three", (v[0], k[:4], "not in: " + ", ".join(S[:3]) in t, inside in t), (lib, [12, 9, 12, 12], True, True))
    v, k, t = ask({g: lost for g in S[:7]}); same("claim, sensitivity too low in most", (v[0], k[:2], "holdout.own: the loss of sensitivity is beyond the margin in the median genome" in t), (lib, [12, 5], True))
    v, k, t = ask({}, [S[0], (S[1], "holdout")]); same("claim, two genomes missing", (v, k, f"{S[0]} (not scored), {S[1]} (holdout.own has no coding sequence; holdout.own has no sensitivity)" in t), (["HOLDS"] * 2, [10, 10, 11, 11, 10, 10, 11, 11], True))
    v, k, t = ask({}, [S[0], S[1], (S[2], "rm2")]); same("claim, three genomes missing", (v[0], k[:4], t.count("NOT FINAL"), "(with 3 genomes without a result counted against it)" in t), (no, [9] * 4, 4, True))
    v, k, t = ask({g: {a: (1.95, .78) for a in A if "holdout" in a} for g in S}); same("claim, a mask that is only thinner", (v[0], "alone would bring, in 0 of 12 genomes; coding bases hidden are 0.975 times" in t), ("HOLDS", True))
    v, k, _ = ask({}, (), S[:4]); same("claim, only some genomes asked for", k[0], 4)
    os.remove(f"C/scores/{S[0]}.hidden.summary.tsv"); r = subprocess.run([sys.executable, HERE + "/summary.py", "c", "--claim", *S[:4]], env={"PATH": os.environ["PATH"], "W": W}, capture_output=True, text=True); same("claim, a genome without the gene tables", (r.returncode != 0, f"{S[0]}: no coding sequence hidden" in r.stdout), (True, True))


def simulated():
    """a truth of six copies, one of them cut in two, against an arm that finds the whole ones and hides a gene and a satellite"""
    g = np.frombuffer(rs(200_000).encode(), np.uint8).copy(); D = "S/genomes/sim_compact_r1"; os.makedirs(D); L = 1000
    T = [(10_000, 11_000, "+", 2, 100, 1), (20_000, 20_500, "-", 12, 50, 2), (30_000, 30_050, "+", 3, 5, 3), (40_000, 40_500, "+", 1, 50, 4), (42_000, 42_500, "+", 1, 50, 4), (50_000, 51_000, "-", 25, 100, 5), (60_000, 60_300, "+", -1, -1, 6)]
    with open(D + "/t.truth.bed", "w") as b, open(D + "/t.truth.out", "w") as o:
        o.write("SW\nscore\n")
        for s, e, d, dv, c, i in T: b.write(f"c\t{s}\t{e}\tDNA/hAT\tf1\t{d}\t{dv:.2f}\t{c:.1f}\n"); o.write(f"900 {max(dv, 33)if dv < 0 else dv} 0.0 0.0 c {s + 1} {e} ({200_000 - e}) {'+' if d == '+' else 'C'} f1 DNA/hAT 1 {e - s} 0 {i}\n")
    G = [("g1", 100_000, 100_300, "7"), ("g2", 110_000, 110_300, "8")]; write(D + "/t.genes.bed", "".join(f"c\t{b}\t{e}\t{n}\thost\t+\n" for n, b, e, _ in G)); write("h.tsv", "gene\tfamily\n" + "".join(f"{n}\t{f}\n" for n, _, _, f in G) + "".join(f"x{i}\t7\n" for i in range(4)))
    A = [(10_000, 11_000, "m"), (40_000, 40_500, "m"), (42_000, 42_500, "m"), (50_000, 50_500, "m"), (100_000, 100_200, "m"), (110_000, 110_100, "(CA)n"), (150_000, 151_000, "m")]
    for b, e, _ in A: g[b:e] |= 32
    write("g4.fa", ">c\n" + g.tobytes().decode().upper() + "\n"); write("g4.masked", ">c\n" + g.tobytes().decode() + "\n"); write("a4.out", "SW\nscore\n\n" + "".join(f"900 9.0 0.0 0.0 c {b + 1} {e} ({200_000 - e}) + {m} {'Simple_repeat' if m[0] == '(' else 'Satellite' if b == 150_000 else 'DNA/hAT'} 1 {e - b} (0) {i}\n" for i, (b, e, m) in enumerate(A)))
    write("arr.bed", "c\t150000\t150500\n"); os.makedirs("r"); os.environ["W"] = os.path.abspath("S"); run("score_sim.py", "inputs", "sim_compact_r1", "h.tsv", "r")
    write("r/arms.tsv", "arm\tkind\tannotation\tlibrary\tmasked\ttime\nrm2.s1\tmask\ta4.out\t-\tg4.masked\t-\ntruth\tmask\tr/truth.out\t-\t-\t-\n"); write("r/families.tsv", "library\tclass\tcurated\tperfect\tgood\tpresent\tabsent\ttest_models\nrm2.s1\tall\t4\t1\t1\t1\t1\t9\n")
    run("bases.py", "g4.fa", "c4", "r/arms.tsv", "arr.bed", "r/bases", 1, "--reference", "truth"); run("hidden_genes.py", "r/sim_compact_r1.groups.bed", "r/hidden", "rm2.s1=g4.masked,a4.out", "--tandem", "arr.bed", "--genes", "r/hosts.tsv"); run("score_sim.py", "result", "r"); V = {r["measure"]: r["rm2.s1"] for r in table("r/result.tsv")}
    want = {"masked bases": "3200", "sensitivity": f"{2500 / 3850:.4f}", "precision": f"{2500 / 3200:.4f}", "F1": f"{5000 / 7050:.4f}", "found of bases at <5% divergence": f"{2000 / 2050:.4f}", "found of bases at 10-15% divergence": "0.0000", "found of bases at 20-30% divergence": "0.5000", "found of bases at >=30% divergence": "0.0000",
            "found of bases, copy holds <10% of its family": "0.0000", "found of bases, copy holds 50-80% of its family": "0.0000", "found of bases, copy holds >=95% of its family": f"{2500 / 3000:.4f}", "found of bases, copy holds an unknown share of its family": "0.0000",
            "coding bases hidden, all lower case": "300", "coding bases hidden, without what the tool calls simple or tandem": "200", "coding bases hidden, outside arrays": "300", "genes hidden by half or more, all lower case": "1", "genes hidden by half or more, all lower case, families of five or more": "1", "families in the truth": "4", "families perfect": "1", "families absent": "1"}
    same("simulated genome", {k: V.get(k) for k in want}, want)


def arrays():
    """repeats of a background, after a transposon went into one, another moved to the other strand, and the end was taken away"""
    a, b, c = mut(rs(12) * 80, .1), mut(rs(9) * 6, .1), rs(20) * 5; x, y, z = rs(5000), rs(4000), rs(3000); B = x + a + y + b + z; T = rs(700)
    write("bg.fa", ">c\n" + B + c + "\n"); write("bg.bed", "".join(f"c\t{i}\t{i + len(s)}\tx\n" for i, s in ((5000, a), (9000 + len(a), b)))); left = x + a[:430] + T; g = left + a[430:] + rc(y + b + z); write("g5.fa", ">c\n" + g + "\n")
    run("sim_arrays.py", "bg.fa", "bg.bed", "g5.fa", "arr5.bed"); e = len(left) + len(a) - 430 + len(z); got = [tuple(map(int, l.split("\t")[1:])) for l in open("arr5.bed")]; want = [(5000, 5430), (len(left), len(left) + len(a) - 430), (e, e + len(b))]
    # a letter that happens to go on like the repeat may be counted, too
    same("repeats of the background", len(got) == 3 and all(abs(p - q) <= 4 for v, w in zip(got, want) for p, q in zip(v, w)), True); write("other.fa", ">c\n" + rs(12000) + "\n")
    same("repeats of another background are refused", subprocess.run([sys.executable, HERE + "/sim_arrays.py", "bg.fa", "bg.bed", "other.fa", "no.bed"], capture_output=True).returncode, 1)


def labels():
    """which entries of a curated library get another class"""
    from library_labels import judge as by, relatives
    same("labels, no protein", by("LTR/Copia", {}), None); same("labels, own protein nearly as good", by("LTR/Copia", {"LTR/Gypsy": 300., "LTR/Copia": 160.}), "LTR/Copia")
    same("labels, another protein", by("LTR/Gypsy", {"LINE/Tad1": 900., "LTR/Gypsy": 80.}), "LINE/Tad1"); same("labels, an insertion", by("LTR/Gypsy", {"DNA/hAT": 900.}, {"DNA/hAT": .2}), None); same("labels, another protein but weak", by("LTR/Gypsy", {"LINE/Tad1": 90.}), None)
    same("labels, the order alone is no contradiction", by("LTR", {"LTR/Gypsy": 900.}), "LTR"); same("labels, unknown", by("Unknown", {"LTR/Pao": 200.}), "LTR/Pao")
    L = {"a": "LINE/Tad1", "b": "LTR/Gypsy", "c": "SINE", "d": "LINE", "e": "DNA/hAT", "f": "DNA/TcMar"}
    same("labels, relatives", relatives(L, {"a": "LINE/Tad1"}, [("b", "a"), ("c", "d"), ("d", "c"), ("e", "f")])[0], {"a": "LINE/Tad1", "b": "LINE/Tad1", "c": "Unknown", "d": "Unknown", "e": "DNA/hAT", "f": "DNA/TcMar"})


ev = os.path.abspath(sys.argv[1]) if len(sys.argv) > 1 else None
with tempfile.TemporaryDirectory() as d:
    os.chdir(d); labels(); names(); claim(); bases(); nothing(); library(); ends(); judge(ev) if ev else print("judge not tested, no EVIDENCE given"); simulated(); arrays(); os.chdir("/")
sys.exit(f"{len(bad)} wrong: {', '.join(bad)}" if bad else 0)
