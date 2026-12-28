#!/usr/bin/env python3
"""sim_ltr3.py BURNIN.fasta BURNIN.bed LIBRARY.fa OUT.fasta: give every whole LTR element back the 3' LTR of its own copy.

PrinTE builds an intact LTR element as [5' LTR][internal][3' LTR] with the 3' LTR a copy of the 5' LTR mutated by the
divergence it drew; with -Mmax 0, which is what we use because the copies are aged beforehand (sim_lib.py), that makes
the two LTRs of every planted element identical, however old the copy is, and a structural LTR finder would find the
oldest element as easily as the youngest. Here the last LTRlen bases of each whole LTR element are written back from the
copy in the library, where the two LTRs have drifted apart by the copy's own age, as they do after an insertion.

Only elements whose sequence up to the 3' LTR is exactly that of their library record are touched; anything else is left
alone and counted. The genome keeps its length, so no coordinate changes."""
import collections, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from references import fasta
from sim_families import rc


def main():
    if len(sys.argv) != 5: sys.exit(__doc__)
    fa, bed, lib, out = sys.argv[1:]
    G = {n: list(s) for n, s in fasta(fa)}
    R = {h.split()[0]: s.upper() for h, s in fasta(lib)}
    n = collections.Counter()
    for l in open(bed):
        t = l.rstrip("\n").split("\t")
        if len(t) < 7 or "#" not in t[3].split(";")[0]: continue
        q, b, e, name, strand = t[0], int(t[1]), int(t[2]), t[3], t[5]
        base = name.split(";")[0]
        if "_FRAG" in base or base.endswith("_SOLO") or ";" in name or "~LTRlen:" not in base: continue
        r = R.get(base)
        if r is None: n["no record"] += 1; continue
        k = int(base.rsplit("~LTRlen:", 1)[1])
        if k < 20 or len(r) < 2 * k + 20: n["no usable LTR"] += 1; continue
        s = "".join(G[q][b:e])
        if strand == "-": s = rc(s)
        if len(s) != len(r) or s[:len(r) - k] != r[:len(r) - k]: n["not as the library has it"] += 1; continue
        new = rc(r) if strand == "-" else r          # the record itself: its 3' LTR is the one that aged with the copy
        G[q][b:e] = list(new); n["3' LTR written back"] += 1
    with open(out + ".part", "w") as o:
        for q, s in G.items():
            o.write(f">{q}\n"); s = "".join(s)
            for i in range(0, len(s), 60): o.write(s[i:i + 60] + "\n")
    os.replace(out + ".part", out)
    print(f"{out}: " + ", ".join(f"{k} {v}" for k, v in sorted(n.items())))


if __name__ == "__main__": main()
