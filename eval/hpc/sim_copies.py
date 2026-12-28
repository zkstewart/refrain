#!/usr/bin/env python3
"""sim_copies.py BURNIN.fasta BURNIN.bed LIBRARY.fa OUT_PREFIX: after PrinTE's burn-in, give every planted element a copy of
its own, aged by itself, and every whole LTR element the 3' LTR of that copy.

PrinTE draws the records of its library with replacement, so with copies that were aged beforehand (sim_lib.py) many
insertions would be exact duplicates of one another, however old the family is. The second and later insertions of a
record get a record of the same family that was not planted; a fragment is cut from it at the same end and to the same
share. PrinTE also builds a whole LTR element with a 3' LTR copied from its 5' LTR, which with -Mmax 0 makes the two
identical whatever the age, and a structural LTR finder would find the oldest element as easily as the youngest.

The burn-in nests nothing, so the genome is put together again from the stretches between the elements and the elements,
and later coordinates move with the lengths. An element that is not what the library says stops the program.
Writes OUT_PREFIX.fasta and OUT_PREFIX.bed."""
import collections, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from references import fasta
from sim_families import rc


def main():
    if len(sys.argv) != 5: sys.exit(__doc__)
    fa, bed, lib, out = sys.argv[1:]
    G = {h.split()[0]: s.upper() for h, s in fasta(fa)}; R = {h.split()[0]: s.upper() for h, s in fasta(lib)}
    family = lambda x: x.split("#")[0].rsplit(".c", 1)[0]
    B = [l.rstrip("\n").split("\t") for l in open(bed)]
    plain = lambda x: x.replace("_FRAG#", "#", 1)
    planted = {plain(t[3]) for t in B if "#" in t[3]}; spare = collections.defaultdict(list)
    for x in R:
        if x not in planted: spare[family(x)].append(x)
    for v in spare.values(): v.reverse()                 # taken from the end, in the order of the library
    n = collections.Counter(); seen = set(); parts = collections.defaultdict(list); at = collections.defaultdict(int); off = collections.Counter()
    with open(out + ".bed.part", "w") as o:
        for t in B:
            q, b, e, name, strand = t[0], int(t[1]), int(t[2]), t[3], t[5]
            if "#" in name:
                if b < at[q]: sys.exit(f"{bed}: elements overlap at {q}:{b}")
                x = plain(name); r = R[x]; s = G[q][b:e]; s = rc(s) if strand == "-" else s; k = int(x.rsplit("~LTRlen:", 1)[1]) if "~LTRlen:" in x else 0
                frag = x != name; left = r.startswith(s)
                if not (left or r.endswith(s) if frag else s == r or (k and s == r[:len(r) - k] + r[:k])): sys.exit(f"{q}:{b}-{e} is not what the library has as {x}")
                if x in seen and spare[family(x)]: x = spare[family(x)].pop(); n["given a copy of their own"] += 1
                else: n["the same as another" if x in seen else "first use of a copy"] += 1
                seen.add(x); z = R[x]
                if frag: c = max(1, round(len(z) * len(s) / len(r))); z = z[:c] if left else z[-c:]
                parts[q] += [G[q][at[q]:b], rc(z) if strand == "-" else z]; at[q] = e
                t[3] = x.replace("#", "_FRAG#", 1) if frag else x; b += off[q]; off[q] += len(z) - (e - int(t[1])); e = b + len(z)
            else: b += off[q]; e += off[q]
            print(q, b, e, *t[3:], sep="\t", file=o)
    with open(out + ".fasta.part", "w") as o:
        for q, s in G.items(): o.write(f">{q}\n" + "".join(parts[q]) + s[at[q]:] + "\n")
    os.replace(out + ".fasta.part", out + ".fasta"); os.replace(out + ".bed.part", out + ".bed")
    print(f"{out}: insertions " + ", ".join(f"{k} {v}" for k, v in sorted(n.items())))


if __name__ == "__main__": main()
