#!/usr/bin/env python3
"""sim_lib.py FAMILIES.fa FAMILIES.tsv STYLE OUT_PREFIX [--ages FILE] [--seed N] [--records N] [--threads N]
Copies of the families as they are to be planted: every copy is the family's sequence after its own age of evolution.

Why here and not in the simulator: PrinTE ages the 3' LTR of an intact LTR element against its 5' LTR and leaves the rest
of such a copy untouched, so its intact LTR elements would sit in the genome as exact consensus sequences. Each copy is
therefore aged first, by AliSim (IQ-TREE), with a star tree whose branch to each copy is that copy's age (Jukes-Cantor
corrected, so the divergence that can be seen comes out as asked). Both LTRs of an element evolve along the same branch,
as they do in nature after insertion, so the divergence between them follows the copy's age. The simulator then places
the copies, cuts and nests them, and is told not to age anything (-Mmax 0).

Ages come from --ages (bases per 1 % bin, from a real genome; sim_source.py writes one) or else from an exponential
decay with the style's mean. Copy numbers per family follow a power law, strongest for the mammal style.
Writes OUT.printe.fa (one record per copy, named FAMILY.cNNNN, LTR elements with ~LTRlen), OUT.ratios.tsv (PrinTE's
-TE_ratio), OUT.copies.tsv (family, class, copies, share) and OUT.ages.tsv (the age asked of every copy)."""
import argparse, collections, glob, math, os, random, subprocess, sys, tempfile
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


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("fa"); p.add_argument("tsv"); p.add_argument("style", choices=list(SHARE)); p.add_argument("out")
    p.add_argument("--ages"); p.add_argument("--seed", type=int, default=1); p.add_argument("--records", type=int, default=4000)
    p.add_argument("--threads", default="2"); p.add_argument("--indel", default="0.03,0.06")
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
    w = {}
    for g, names in sorted(fam.items()):
        x = {n: (1 - r.random()) ** (-1 / ALPHA[a.style]) for n in names}
        t = sum(x.values())
        for n in names: w[n] = share[g] * x[n] / t
    t = sum(w.values()); n_rec = {n: max(1, round(a.records * v / t)) for n, v in w.items()}
    jc = lambda d: 0.75 * -math.log(1 - 4 / 3 * min(d, 0.70)) if d > 0 else 1e-6
    with tempfile.TemporaryDirectory(dir=os.environ.get("TMPDIR")) as d, \
         open(a.out + ".printe.fa.part", "w") as o, open(a.out + ".copies.tsv", "w") as q, open(a.out + ".ages.tsv", "w") as g:
        print("family", "class", "printe_class", "copies", "share_of_copies", sep="\t", file=q)
        print("copy", "family", "age_asked", sep="\t", file=g)
        for i, n in enumerate(sorted(w)):
            s = S[n]; k = n_rec[n]; A = [age() for _ in range(k)]; c = word(cls[n])
            gc = (s.count("G") + s.count("C")) / len(s); f = f"{(1 - gc) / 2:.3f}/{gc / 2:.3f}/{gc / 2:.3f}/{(1 - gc) / 2:.3f}"
            open(f"{d}/r.fa", "w").write(f">R\n{s}\n")
            leaves = ",".join(f"c{j + 1}:{jc(A[j] / 100):.6f}" for j in range(k))
            open(f"{d}/t.nwk", "w").write(f"(x:0.000001,{leaves});\n" if k == 1 else f"(x:0.000001,({leaves}):0.000001);\n")
            subprocess.run(["iqtree", "--alisim", f"{d}/a", "-m", "HKY{2.5}+F{" + f + "}+G4{1.0}", "-t", f"{d}/t.nwk", "--root-seq", f"{d}/r.fa,R",
                            "-seed", str(a.seed * 7919 + i), "--out-format", "fasta", "-nt", a.threads, "-quiet", "--indel", a.indel, "--indel-size", a.indel_size],
                           check=True, stdout=subprocess.DEVNULL)
            got = {h.strip(): x.replace("-", "").upper() for h, x in fasta(f"{d}/a.fa")}
            for j in range(k):
                z = got[f"c{j + 1}"]; name = f"{n}.c{j + 1:04d}"
                o.write(f">{name}#{c}" + (f"~LTRlen:{ltr[n]}" if ltr[n] else "") + f"\n{z}\n")
                print(name, n, f"{A[j]:.2f}", sep="\t", file=g)
            for x in glob.glob(f"{d}/a.*"): os.remove(x)
            print(n, cls[n], c, k, f"{w[n] / t:.5f}", sep="\t", file=q)
    os.replace(a.out + ".printe.fa.part", a.out + ".printe.fa")
    by = collections.Counter()
    for n in n_rec: by[word(cls[n])] += w[n] / t
    with open(a.out + ".ratios.tsv", "w") as o:
        print("# class\tsuperfamily\tintact\tfragmented\ttransposition", file=o)
        for c, v in sorted(by.items()):
            k, s = c.split("/")
            print(k, s, f"{v:.5f}", f"{v:.5f}", "cutpaste" if k == "DNA" and s != "Helitron" else "copypaste", sep="\t", file=o)
    ages = [float(l.split("\t")[2]) for l in open(a.out + ".ages.tsv") if not l.startswith("copy")]; ages.sort()
    print(f"{a.out}: {len(w)} families, {sum(n_rec.values())} copies, age {ages[len(ages) // 10]:.1f}/{ages[len(ages) // 2]:.1f}/{ages[9 * len(ages) // 10]:.1f}% "
          f"(10/50/90), classes " + ", ".join(f"{k} {100 * v:.0f}%" for k, v in by.most_common()))


if __name__ == "__main__": main()
