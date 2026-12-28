#!/usr/bin/env python3
"""sim_lib.py FAMILIES.fa FAMILIES.tsv STYLE OUT_PREFIX --mb N --intact PERCENT --frag PERCENT [--ages FILE] [--seed N] [--threads N]
Copies of the families as they are to be planted: every copy is the family's sequence after its own age of evolution.

Why here and not in the simulator: PrinTE ages the 3' LTR of an intact LTR element against its 5' LTR and leaves the rest
of such a copy untouched, so its intact LTR elements would sit in the genome as exact consensus sequences. Each copy is
therefore aged first, by AliSim (IQ-TREE), with a star tree whose branch to each copy is that copy's age (Jukes-Cantor
corrected, so the divergence that can be seen comes out as asked). Both LTRs of an element evolve along the same branch,
as they do in nature after insertion, so the divergence between them follows the copy's age. The simulator then places
the copies, cuts and nests them, and is told not to age anything (-Mmax 0).

There have to be more records than insertions, since the simulator draws records with replacement and an old family would
otherwise consist of groups of identical copies. The size of the genome and the percentages that PrinTE will be asked for
set the number, and sim_copies.py then gives every insertion a record of its own.

The shares per class below are shares of the transposon bases. PrinTE's weights are numbers of insertions, so they are
divided by the length of the copies. SINEs are planted whole only: PrinTE's fragments keep 10 to 50 % of a copy, and
pieces of 20 to 100 bases are neither what SINEs look like in genomes nor anything a program could find.

Ages come from --ages (bases per 1 % bin, from a real genome; sim_source.py writes one) or else from an exponential
decay with the style's mean. Copy numbers per family follow a power law, strongest for the mammal style.
Writes OUT.printe.fa (one record per copy, named FAMILY.cNNNN, LTR elements with ~LTRlen), OUT.ratios.tsv (PrinTE's
-TE_ratio of the burn-in), OUT.later.tsv (that of its later steps, where the shares are taken as numbers of insertions, so
that LTR elements still come in to nest and to leave solo LTRs), OUT.copies.tsv (family, class, copies, share) and OUT.ages.tsv (the age asked of every copy)."""
import argparse, collections, concurrent.futures, math, os, random, subprocess, sys, tempfile
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from references import fasta
WORDS = [("LTR/Copia", "LTR/Copia"), ("LTR/Gypsy", "LTR/Gypsy"), ("LTR", "LTR/unknown"), ("LINE", "LINE/unknown"), ("SINE/tRNA", "SINE/tRNA"), ("SINE", "SINE/unknown"),
         ("DNA/hAT", "DNA/hAT"), ("DNA/TcMar", "DNA/Mariner"), ("DNA/MULE", "DNA/MuDR"), ("DNA/CMC", "DNA/CACTA"), ("DNA/PIF", "DNA/Harbinger"), ("RC/Helitron", "DNA/Helitron"), ("DNA", "DNA/unknown")]
SHARE = {"compact": {"LTR/Gypsy": 18, "LTR/Pao": 8, "LTR/Copia": 6, "LINE": 22, "SINE": 6, "DNA/TcMar": 12, "DNA/hAT": 10, "DNA/P": 2, "DNA/PiggyBac": 2, "DNA/CMC": 3, "DNA": 5, "RC/Helitron": 6},
         "plant": {"LTR/Gypsy": 34, "LTR/Copia": 26, "LTR": 4, "LINE": 5, "SINE": 2, "DNA/hAT": 5, "DNA/MULE": 8, "DNA/CMC": 5, "DNA/PIF": 5, "DNA/TcMar": 2, "RC/Helitron": 4},
         "mammal": {"LINE/L1": 30, "LINE/L2": 5, "LINE/CR1": 2, "LINE/RTE": 5, "SINE": 33, "LTR/ERV1": 8, "LTR/ERVK": 5, "LTR/ERVL": 5, "DNA/hAT": 4, "DNA/TcMar": 3}}
ALPHA = {"compact": 1.1, "plant": 0.9, "mammal": 2.0}            # how skewed the copy numbers are
MEAN = {"compact": 6.0, "plant": 7.0, "mammal": 14.0}            # mean age in percent, when no age distribution is given
MAXAGE = 40.0


def rows(p):
    """FASTA with the gaps kept (references.fasta drops them)"""
    h, s = None, []
    for l in open(p):
        if l[0] == ">":
            if h is not None: yield h, "".join(s)
            h, s = l[1:], []
        else: s.append(l.strip())
    if h is not None: yield h, "".join(s)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("fa"); p.add_argument("tsv"); p.add_argument("style", choices=list(SHARE)); p.add_argument("out")
    p.add_argument("--ages"); p.add_argument("--seed", type=int, default=1); p.add_argument("--mb", type=float, required=True); p.add_argument("--intact", type=float, required=True); p.add_argument("--frag", type=float, required=True)
    p.add_argument("--threads", type=int, default=2); p.add_argument("--indel", default="0.03,0.06")
    p.add_argument("--indel-size", default="GEO{3},GEO{4}", help="AliSim's --indel-size; the default keeps indels short, as most of those in a TE copy are, while AliSim's own default reaches 100 bp and takes LTR ends apart")
    a = p.parse_args(); r = random.Random(a.seed)
    T = [l.rstrip("\n").split("\t") for l in open(a.tsv)][1:]
    cls = {t[0]: t[1] for t in T}; ltr = {t[0]: int(t[4]) for t in T}
    S = {h.split()[0].split("#")[0]: s for h, s in fasta(a.fa)}
    word = lambda c: next(w for k, w in WORDS if c.startswith(k))
    share = SHARE[a.style]
    bins = None
    if a.ages:
        bins = [(float(t[0]), float(t[1]), float(t[2])) for t in (l.split() for l in open(a.ages) if l[0] != "#") if float(t[2]) > 0]
        tot = sum(x[2] for x in bins); run_ = 0; cum = []
        for b, e, w in bins: run_ += w / tot; cum.append((b, e, run_))
        bins = cum
    def age():
        """an age in percent: from the measured distribution, or an exponential one"""
        if bins:
            u = r.random()
            for b, e, c in bins:
                if u <= c: return min(MAXAGE, r.uniform(b, e))
            return min(MAXAGE, bins[-1][1])
        return min(MAXAGE, r.expovariate(1 / MEAN[a.style]))
    def group(c): return max((k for k in share if c.startswith(k)), key=len, default=None)
    fam = collections.defaultdict(list)
    for n in sorted(S):
        g = group(cls[n])
        if g: fam[g].append(n)
        else: print(f"no share for {cls[n]} ({n}); it gets no copies", file=sys.stderr)
    w = {}; B = collections.Counter()                         # copies of a family (relative), share of the bases per PrinTE class
    for g, names in sorted(fam.items()):
        x = {n: (1 - r.random()) ** (-1 / ALPHA[a.style]) for n in names}
        t = sum(x[n] * len(S[n]) for n in names)
        for n in names: w[n] = share[g] * x[n] / t; B[word(cls[n])] += w[n] * len(S[n])
    # insertions per 100 bases of genome, whole and fragmented; a fragment has 0.3 of a copy on average
    W = collections.Counter()
    for n in w: W[word(cls[n])] += w[n]
    size = {c: B[c] / W[c] for c in B}; t = sum(B.values()); sine = sum(v for c, v in B.items() if c.startswith("SINE")); mine = (a.intact + a.frag) * sine / t
    if mine > .9 * a.intact: p.error(f"the SINEs alone are {mine:.1f}% of the genome; --intact has to be larger")
    whole = {c: ((a.intact + a.frag) * v / t if c.startswith("SINE") else (a.intact - mine) * v / (t - sine)) / size[c] for c, v in B.items()}
    cut = {c: 0 if c.startswith("SINE") else a.frag * v / (t - sine) / (.3 * size[c]) for c, v in B.items()}
    n_rec = {n: max(1, math.ceil(1.4 * a.mb * 1e4 * (whole[c] + cut[c]) * v / W[c])) for n, v in w.items() for c in [word(cls[n])]}
    jc = lambda d: 0.75 * -math.log(1 - 4 / 3 * min(d, 0.70)) if d > 0 else 1e-6
    A = {n: [age() for _ in range(n_rec[n])] for n in sorted(w)}
    def evolve(job):
        """[(sequence, length of its 5' LTR)] of up to 100 copies. Small batches, side by side: every insertion in
        any copy adds a column to the whole alignment, which would outgrow the memory with thousands of copies"""
        i, n, b = job; s = S[n]; ages = A[n][b:b + 100]; f = f"{d}/{i}_{b}"
        gc = (s.count("G") + s.count("C")) / len(s); fr = f"{(1 - gc) / 2:.3f}/{gc / 2:.3f}/{gc / 2:.3f}/{(1 - gc) / 2:.3f}"
        with open(f + ".root", "w") as o: o.write(f">R\n{s}\n")
        leaves = ",".join(f"c{j}:{jc(x / 100):.6f}" for j, x in enumerate(ages))
        with open(f + ".nwk", "w") as o: o.write(f"(x:0.000001,{leaves});\n" if len(ages) == 1 else f"(x:0.000001,({leaves}):0.000001);\n")
        subprocess.run(["iqtree", "--alisim", f, "-m", "HKY{2.5}+F{" + fr + "}+G4{1.0}", "-t", f + ".nwk", "--root-seq", f"{f}.root,R", "-seed", str((a.seed * 7919 + i * 10007 + b // 100) % 2**31),
                        "--out-format", "fasta", "-nt", "1", "-quiet", "--indel", a.indel, "--indel-size", a.indel_size], check=True, stdout=subprocess.DEVNULL)
        got = {h.strip(): x.upper() for h, x in rows(f + ".fa")}; k = ltr[n]; end = 0
        if k:                                       # where the 5' LTR ends in the alignment: x is the family itself
            for end, c in enumerate(got["x"], 1):
                k -= c != "-"
                if not k: break
        for e in (".root", ".nwk", ".fa", ".log", ".unaligned.fa"):
            if os.path.exists(f + e): os.remove(f + e)
        return [(got[f"c{j}"].replace("-", ""), end - got[f"c{j}"][:end].count("-")) for j in range(len(ages))]
    with tempfile.TemporaryDirectory(dir=os.environ.get("TMPDIR")) as d, concurrent.futures.ThreadPoolExecutor(a.threads) as pool, \
         open(a.out + ".printe.fa.part", "w") as o, open(a.out + ".copies.tsv", "w") as q, open(a.out + ".ages.tsv", "w") as g:
        print("family", "class", "printe_class", "copies", "share_of_copies", sep="\t", file=q)
        print("copy", "family", "age_asked", sep="\t", file=g)
        jobs = [(i, n, b) for i, n in enumerate(sorted(w)) for b in range(0, n_rec[n], 100)]
        for (i, n, b), got in zip(jobs, pool.map(evolve, jobs)):
            c = word(cls[n])
            if not b: print(n, cls[n], c, n_rec[n], f"{n_rec[n] / sum(n_rec.values()):.5f}", sep="\t", file=q)
            for j, (z, k) in enumerate(got, b):
                name = f"{n}.c{j + 1:04d}"
                o.write(f">{name}#{c}" + (f"~LTRlen:{k}" if k else "") + f"\n{z}\n")
                print(name, n, f"{A[n][j]:.2f}", sep="\t", file=g)
    os.replace(a.out + ".printe.fa.part", a.out + ".printe.fa")
    for f, x, y in (("later", B, B), ("ratios", whole, cut)):
        with open(f"{a.out}.{f}.tsv", "w") as o:
            print("# class\tsuperfamily\tintact\tfragmented\ttransposition", file=o)
            for c in sorted(B):
                k, s = c.split("/")
                print(k, s, f"{x[c] / sum(x.values()):.6f}", f"{y[c] / sum(y.values()):.6f}", "cutpaste" if k == "DNA" and s != "Helitron" else "copypaste", sep="\t", file=o)
    ages = [float(l.split("\t")[2]) for l in open(a.out + ".ages.tsv") if not l.startswith("copy")]; ages.sort()
    print(f"{a.out}: {len(w)} families, {sum(n_rec.values())} copies, age {ages[len(ages) // 10]:.1f}/{ages[len(ages) // 2]:.1f}/{ages[9 * len(ages) // 10]:.1f}% "
          f"(10/50/90), share of the transposon bases " + ", ".join(f"{k} {100 * v / t:.0f}%" for k, v in B.most_common()))


if __name__ == "__main__": main()
