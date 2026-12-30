#!/usr/bin/env python3
"""sim_families.py STYLE REPLICATE REPBASE_DIR OUT_PREFIX [--threads N]: families for a simulated genome that no library
holds. STYLE is compact, plant or mammal.

Real elements serve as ancestors and evolve along a long branch with AliSim (IQ-TREE; Ly-Trong et al. 2022), a program of
other people, until their DNA is no longer similar to anything published; then they split into subfamilies. What makes an
element an element stays: ends, terminal inverted repeats, identical LTRs, primer binding site, open reading frames
under purifying selection, and those amino acids that its relatives in Repbase share. Both tools under test know
relatives of such proteins and neither knows the family, which is what a new species looks like.

Ancestors come from Repbase entries of species that are not in the benchmark, drawn at random within quotas per class.
Writes OUT_PREFIX.fa (>name#class/family parts=...; whole elements, LTR elements with both LTRs) and OUT_PREFIX.tsv
(name, class, group, length, LTR length, coding bases, ancestor, kind). Needs iqtree and diamond in PATH."""
import argparse, collections, os, random, re, subprocess, sys, tempfile
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from references import TE, fasta
import glob
B = "ACGT"; COMP = str.maketrans("ACGTN", "TGCAN"); rc = lambda s: s.translate(COMP)[::-1]
AA = dict(zip((a + b + c for a in "TCAG" for b in "TCAG" for c in "TCAG"), "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"))
tr = lambda s: "".join(AA.get(s[i:i + 3], "X") for i in range(0, len(s) - 2, 3))
SPECIES = {
 "plant": "Vitis vinifera;Populus trichocarpa;Solanum tuberosum;Solanum lycopersicum;Glycine max;Malus domestica;Brassica rapa;Raphanus sativus",
 "compact": "Drosophila virilis;Drosophila ananassae;Drosophila willistoni;Drosophila takahashii;Tribolium castaneum;Culex quinquefasciatus;Bombyx mori;Acyrthosiphon pisum;Rhyzopertha dominica;Apolygus lucorum",
 "mammal": "Mammalia;Eutheria;Bos taurus;Monodelphis domestica;Sus scrofa;Canis lupus familiaris;Canis familiaris;Equus caballus;Oryctolagus cuniculus;Loxodonta africana"}
# class as RepeatMasker writes it (prefix), kind, ancestors, subfamilies of each. auto = with proteins, non = without
QUOTA = {
 "plant": [("LTR/Gypsy", "ltr", 22, 2), ("LTR/Copia", "ltr", 24, 2), ("LTR", "ltr_non", 5, 1), ("LINE/L1", "auto", 5, 2), ("SINE", "sine", 4, 2), ("DNA/hAT", "auto", 3, 1), ("DNA/hAT", "non", 5, 2),
   ("DNA/MULE", "auto", 4, 1), ("DNA/MULE", "non", 7, 2), ("DNA/CMC-EnSpm", "auto", 4, 1), ("DNA/CMC-EnSpm", "non", 2, 1), ("DNA/PIF", "auto", 2, 1), ("DNA/PIF", "non", 6, 2), ("DNA/TcMar", "non", 4, 2), ("RC/Helitron", "any", 5, 1)],
 "compact": [("LTR/Gypsy", "ltr", 11, 1), ("LTR/Pao", "ltr", 7, 1), ("LTR/Copia", "ltr", 4, 1), ("LINE/I-Jockey", "auto", 3, 2), ("LINE/R1", "auto", 3, 1), ("LINE/CR1", "auto", 2, 2), ("LINE/RTE", "auto", 2, 1), ("LINE/I", "auto", 1, 1), ("LINE/L2", "auto", 1, 1),
   ("SINE", "sine", 3, 2), ("DNA/TcMar", "auto", 4, 1), ("DNA/TcMar", "non", 5, 2), ("DNA/hAT", "auto", 2, 1), ("DNA/hAT", "non", 4, 2), ("DNA/PiggyBac", "auto", 1, 1), ("DNA/CMC-Transib", "auto", 1, 1), ("DNA/P", "auto", 1, 1),
   ("DNA", "non", 4, 2), ("RC/Helitron", "any", 3, 2)],
 "mammal": [("LINE/L1", "auto", 1, 24), ("LINE/L2", "any", 1, 3), ("LINE/CR1", "any", 1, 3), ("LINE/RTE", "auto", 1, 6), ("SINE/tRNA", "sine", 3, 7), ("SINE", "sine", 2, 3), ("LTR/ERV1", "ltr", 5, 2), ("LTR/ERVK", "ltr", 4, 2), ("LTR/ERVL", "ltr", 4, 3),
   ("DNA/hAT", "non", 8, 2), ("DNA/TcMar", "non", 5, 2), ("DNA/hAT", "auto", 1, 1), ("DNA/TcMar", "auto", 1, 1), ("DNA", "non", 2, 1)]}
KINDS = dict(ltr="LTR element with proteins", ltr_non="LTR element without proteins", auto="with proteins", non="without proteins", sine="SINE", any="any")


def orfs(s, least=300):
    """Non-overlapping open frames on the plus strand, longest first, from a start codon where there is one near."""
    c = []
    for f in range(3):
        b = f
        for i in range(f, len(s) - 2, 3):
            stop = AA.get(s[i:i + 3], "X") in "*X"
            if stop or i + 5 >= len(s):
                e = i if stop else i + 3
                m = next((j for j in range(b, min(e, b + 180), 3) if s[j:j + 3] == "ATG"), b)
                if e - m >= least: c.append((m, e))
                b = i + 3
    out = []
    for m, e in sorted(c, key=lambda x: x[0] - x[1]):
        for a, z in out:                              # shorten what overlaps a longer frame a little, drop the rest
            if m < z and e > a:
                if a <= m: m += -(-(z - m) // 3) * 3
                else: e -= -(-(e - a) // 3) * 3
        if e - m >= least and all(e <= a or m >= z for a, z in out): out.append((m, e))
    return sorted(out)


def tir(s):
    """Length of the terminal inverted repeat (at least 80 % identical, no gaps)."""
    r = rc(s); best = same = 0
    for i in range(min(400, len(s) // 2 - 10)):
        same += s[i] == r[i]
        if s[i] == r[i] and same >= .8 * (i + 1): best = i + 1
    return best


class Evolve:
    def __init__(s, d, seed): s.d, s.n, s.seed = d, 0, seed
    def __call__(s, seq, tree, leaves, model, indel=None):
        """seq along the tree; {leaf: sequence}"""
        if not seq: return {l: "" for l in leaves}
        s.n += 1; p = f"{s.d}/a{s.n}"
        with open(p + ".root", "w") as o: o.write(f">R\n{seq}\n")
        with open(p + ".nwk", "w") as o: o.write(tree + "\n")
        for t in range(6):          # AliSim gives up when deletions leave nothing of a short piece: next seed, at last without them
            c = ["iqtree", "--alisim", p, "-m", model, "-t", p + ".nwk", "--root-seq", f"{p}.root,R", "-seed", str(s.seed * 100003 + s.n + 1000003 * t), "--out-format", "fasta", "-nt", "1", "-quiet"]
            if subprocess.run(c + (["--indel", indel] if indel and len(seq) > 30 and t < 5 else []), stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL).returncode == 0: break
        else: sys.exit("AliSim fails on " + p)
        r = {h.strip(): x.replace("-", "").upper() for h, x in fasta(p + ".fa")}
        for f in glob.glob(p + ".*"): os.remove(f)
        return {l: r[l] for l in leaves}


def tree(rnd, n, stem, shape):
    """One long branch, then n subfamilies: a ladder (one source gene that keeps changing, as in L1) or a star."""
    if n == 1: return f"(x:0.0001,s1:{stem});", ["s1"]
    L = [f"s{i + 1}" for i in range(n)]
    if shape == "star": return f"(x:0.0001,({','.join(f'{l}:{rnd.uniform(.02, .07):.4f}' for l in L)}):{stem});", L
    t = f"({L[-1]}:0.005,{L[-2]}:0.005)"
    for l in reversed(L[:-2]): t = f"({l}:0.005,{t}:{rnd.uniform(.008, .02):.4f})"
    return f"(x:0.0001,{t}:{stem});", L


def main():
    p = argparse.ArgumentParser(description=__doc__); p.add_argument("style", choices=list(QUOTA)); p.add_argument("rep", type=int); p.add_argument("repbase"); p.add_argument("out"); p.add_argument("--threads", default="2")
    p.add_argument("--part", type=float, default=1, help="share of the ancestors, for small tests")
    a = p.parse_args(); seed = {"compact": 1000, "plant": 2000, "mammal": 3000}[a.style] + a.rep; rnd = random.Random(seed)
    want = set(SPECIES[a.style].split(";")); E, every, seen = {}, [], set()
    for f in sorted(glob.glob(a.repbase + "/*.ref")):
        if f.endswith("simple.ref"): continue
        for h, s in fasta(f):
            t = [x.strip() for x in h.split("\t")]
            if len(t) < 3 or not TE.get(t[1]) or t[0] in seen: continue
            seen.add(t[0]); s = s.upper().replace("U", "T"); c = TE[t[1]]
            if s.count("N") < .01 * len(s): every.append((t[0], c, re.sub("[^ACGT]", "N", s)))
            if t[2] in want and len(re.findall("[^ACGT]", s)) <= .01 * len(s): E[t[0]] = (c, re.sub("[^ACGT]", lambda m: rnd.choice(B), s))
    # LTR elements are stored in two parts
    ltr = {}
    for n, (c, s) in E.items():
        m = re.fullmatch(r"(.+)([-_])I(?:NT)?([-_].+)?", n)
        if m and c.startswith("LTR"):
            q = next((x for x in (f"{m[1]}{m[2]}LTR{m[3] or ''}", f"{m[1]}_LTR{m[3] or ''}", f"{m[1]}-LTR{m[3] or ''}") if x in E), None)
            if q and 90 <= len(E[q][1]) <= 3000 and E[q][1][:2] == "TG" and E[q][1][-2:] == "CA": ltr[n] = (c, E[q][1], s)
    part = re.compile(r"[-_](LTR|I|INT|int)\b|[-_]LTR$|[-_]I$")
    def pick(cl, kind, n):
        """n ancestors of a class, none twice"""
        c = []
        if kind.startswith("ltr"):
            for x, (k, l, i) in ltr.items():
                o = sum(e - b for b, e in orfs(i)); erv = "ERV" in cl
                if kind == "ltr" and k.startswith(cl) and 1500 <= len(i) <= 11000 and o >= (600 if erv else 2700): c.append(x)
                if kind == "ltr_non" and 200 <= len(i) <= 5000 and o == 0: c.append(x)
        else:
            for x, (k, s) in E.items():
                if not k.startswith(cl) or part.search(x) or (cl == "DNA" and k.count("/") and k.split("/")[1].split("-")[0] in ("hAT", "TcMar")): continue
                o = sum(e - b for b, e in orfs(s)); L = len(s)
                if kind == "auto" and not (o >= (2400 if cl.startswith("LINE") else 900) and L < 12000): continue
                if kind == "non" and not (o == 0 and 80 <= L <= 2500 and tir(s) >= 10): continue
                if kind == "sine" and not (80 <= L <= 600): continue
                if kind == "any" and not 400 <= L <= 12000: continue
                c.append(x)
        c = sorted(set(c) - used); k = min(len(c), max(1, round(n * a.part))); r = rnd.sample(c, k); used.update(r)
        if k < n * a.part: print(f"only {k} of {n} ancestors for {cl} {KINDS[kind]}", file=sys.stderr)
        return r
    used = set(); J = [(cl, kind, sub, x) for cl, kind, n, sub in QUOTA[a.style] for x in pick(cl, kind, n)]
    with tempfile.TemporaryDirectory(dir=os.environ.get("TMPDIR")) as d:
        ev = Evolve(d, seed)
        # which amino acids do relatives share? They stay as they are; without this the active sites would be lost
        frames = {}
        for _, kind, _, x in J:
            s = ltr[x][2] if kind.startswith("ltr") else E[x][1]
            for b, e in orfs(s): frames[f"{x}|{b}"] = tr(s[b:e])
        with open(d + "/orf.fa", "w") as o:
            for k, v in frames.items(): o.write(f">{k}\n{v}\n")
        with open(d + "/all.fa", "w") as o:
            by = collections.defaultdict(list)             # 300 of each class are enough and save hours
            for n, c, s in every:
                if len(s) > 1500: by[c].append((n, s))
            for c in sorted(by):
                for n, s in rnd.sample(by[c], min(300, len(by[c]))): o.write(f">{n}\n{s}\n")
        subprocess.run(["diamond", "makedb", "--in", d + "/orf.fa", "-d", d + "/orf", "--quiet"], check=True)
        r = subprocess.run(["diamond", "blastx", "-q", d + "/all.fa", "-d", d + "/orf", "-p", a.threads, "--sensitive", "-e", "1e-8", "-k", "0", "--masking", "0", "--quiet", "-t", d, "-b", "0.4", "-c", "1",
                            "-f", "6", "qseqid", "sseqid", "pident", "sstart", "qseq_gapped", "sseq_gapped"], check=True, stdout=subprocess.PIPE, text=True).stdout
        hit = {k: [0] * len(v) for k, v in frames.items()}; same = {k: [0] * len(v) for k, v in frames.items()}
        for l in sorted(r.splitlines()):
            _, k, i, b, q, s = l.split("\t")
            if not 25 <= float(i) <= 75: continue     # closer ones share amino acids for lack of time
            j = int(b) - 1
            for x, y in zip(q, s):
                if y != "-": hit[k][j] += 1; same[k][j] += x == y; j += 1
        def evolve(s, T, L, lo, hi, keep5, keep3, speed=1.0):
            """a stretch with its open frames; keep5 and keep3 bases at the ends stay"""
            gc = min(.65, max(.25, (s.count("G") + s.count("C")) / len(s))); f = f"{(1 - gc) / 2:.3f}/{gc / 2:.3f}/{gc / 2:.3f}/{(1 - gc) / 2:.3f}"
            nc = lambda x: ev(x, scale(T, speed), L, "HKY{2.5}+F{" + f + "}+G4{2.0}", "0.02,0.03")
            out = {l: s[:keep5] for l in L}; at = keep5; end = len(s) - keep3; cod = 0
            for b, e in lo:
                while b < at: b += 3
                while e > end: e -= 3
                if e - b < 150: continue
                k = f"{hi}|{[x for x, y in lo if y == e or x <= b < y][0]}"; off = (b - int(k.rsplit('|', 1)[1])) // 3
                g = nc(s[at:b]); C = [s[i:i + 3] for i in range(b, e, 3)]
                fix = [i == 0 or (hit[k][off + i] >= 5 and same[k][off + i] >= .75 * hit[k][off + i]) for i in range(len(C))]
                v = {}
                for w, om in ((True, .002), (False, .16)):
                    x = "".join(c for c, y in zip(C, fix) if y == w)
                    v[w] = ev(x, scale(T, 3.2 * speed), L, "GY{%g,2.5}+F1X4" % om)
                for l in L:
                    i = {True: 0, False: 0}; o = []
                    for y in fix: o.append(v[y][l][i[y]:i[y] + 3]); i[y] += 3
                    out[l] += g[l] + "".join(o)
                at = e; cod += e - b
            g = nc(s[at:end])
            for l in L: out[l] += g[l] + s[end:]
            return out, cod
        def scale(t, x): return re.sub(r":([0-9.]+)", lambda m: f":{float(m[1]) * x:.5f}", t)
        with open(a.out + ".fa.part", "w") as o, open(a.out + ".tsv.part", "w") as q:
            print("name", "class", "group", "length", "ltr", "coding", "ancestor", "kind", sep="\t", file=q); g = 0
            for cl, kind, sub, x in J:
                g += 1; T, L = tree(rnd, max(1, sub), .45 if kind == "sine" else .75, "ladder" if sub > 4 else "star"); part_ = {}
                if kind.startswith("ltr"):
                    c, l, i = ltr[x]; A, _ = evolve(l, T, L, [], x, 8, 8); M, cod = evolve(i, T, L, orfs(i), x, min(22, len(i) // 4), min(20, len(i) // 4))
                    S = {k: A[k] + M[k] + A[k] for k in L}; ln = {k: len(A[k]) for k in L}
                elif kind == "sine":
                    c, s = E[x]; h = min(75, len(s) // 2)      # the promoter lies in the first 75 bases; it changes slowly
                    A, _ = evolve(s[:h], T, L, [], x, 6, 0, .5); M, cod = evolve(s[h:], T, L, [], x, 0, 15); S = {k: A[k] + M[k] for k in L}; ln = dict.fromkeys(L, 0)
                else:
                    c, s = E[x]; t = tir(s) if cl.startswith("DNA") else 0; f = orfs(s)
                    if t > 30 and (not f or (f[0][0] >= t and f[-1][1] <= len(s) - t)):
                        # both arms must stay each other's complement
                        A, _ = evolve(s[:t], T, L, [], x, 22, 0); ln = dict.fromkeys(L, 0); M = None
                        inner = s[t:len(s) - t]; global_f = [(b - t, e - t) for b, e in f]
                        for b, e in f: hit[f"{x}|{b - t}"] = hit[f"{x}|{b}"]; same[f"{x}|{b - t}"] = same[f"{x}|{b}"]
                        M, cod = evolve(inner, T, L, global_f, x, 0, 0) if inner else ({k: "" for k in L}, 0); S = {k: A[k] + M[k] + rc(A[k]) for k in L}
                    else:
                        S, cod = evolve(s, T, L, f, x, 25, 32 if cl.startswith("RC") else 25); ln = dict.fromkeys(L, 0)
                for j, k in enumerate(L):
                    n = f"{a.style[0]}{a.rep}f{g:03d}{chr(97 + j) if len(L) > 1 else ''}"; z = S[k]
                    o.write(f">{n}#{c}" + (f" parts=Ltr5:1-{ln[k]},Internal:{ln[k] + 1}-{len(z) - ln[k]},Ltr3:{len(z) - ln[k] + 1}-{len(z)}" if ln[k] else "") + f"\n{z}\n")
                    print(n, c, f"g{g:03d}", len(z), ln[k], cod, x, kind, sep="\t", file=q)
    os.replace(a.out + ".tsv.part", a.out + ".tsv"); os.replace(a.out + ".fa.part", a.out + ".fa")
    print(f"{a.style} {a.rep}: {g} ancestors, {sum(1 for _ in open(a.out + '.tsv')) - 1} families")


if __name__ == "__main__": main()
