#!/usr/bin/env python3
"""tandem.py GENOME.fa CACHE OUT.bed THREADS: tandem arrays of a genome by Tandem Repeats Finder, for scoring.

Whether sequence is an array is thus decided by neither of the tools compared. Arrays with units above 50 bp need three
copies, since two neighbouring copies of a transposon are no satellite. The genome is cut into pieces of 500 kb that overlap by 20 kb. A
piece that takes more than 20 minutes is done again with units up to 500 bp only."""
import concurrent.futures, os, subprocess, sys, tempfile
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from annot import Genome, merged
STEP, OVER = 500000, 20000


def piece(x):
    i, b, e = x; how = 0
    with tempfile.TemporaryDirectory(dir=os.environ.get("TMPDIR")) as d:
        with open(d + "/s.fa", "w") as o: o.write(f">s\n{G.text(b, e)}\n")
        for per, lim in (("2000", 1200), ("500", 7200)):
            try: r = subprocess.run(["trf", "s.fa", "2", "7", "7", "80", "10", "50", per, "-h", "-ngs"], cwd=d, capture_output=True, text=True, timeout=lim); break
            except subprocess.TimeoutExpired: how += 1
        else: return i, how, []
    if r.returncode or "rror" in r.stderr: raise RuntimeError(f"trf ended with {r.returncode} at {G.where(b)}: {r.stderr[:300]}")
    v = []
    for l in r.stdout.splitlines():
        t = l.split()
        if l[0] != "@" and (int(t[2]) <= 50 or float(t[3]) >= 3): v.append((b + int(t[0]) - 1, b + int(t[1])))
    return i, how, v


if __name__ == "__main__":
    fa, cache, out, T = sys.argv[1:5]; G = Genome(fa, cache); W = []
    for n in G.names:
        b, L = G.at[n], G.len[n]
        W += [(b + k, b + min(L, k + STEP + OVER)) for k in range(0, max(1, L - OVER), STEP)]
    W = [(i, b, e) for i, (b, e) in enumerate(W) if e - b >= 20 and (G.seq[b:e] != 78).any()]
    with concurrent.futures.ThreadPoolExecutor(int(T)) as ex: R = sorted(ex.map(piece, W))
    b, e = merged([x for _, _, v in R for x in v])
    with open(out + ".part", "w") as o:
        for x, y in zip(b.tolist(), e.tolist()):
            n, p = G.where(x); o.write(f"{n}\t{p}\t{p + y - x}\n")
    os.replace(out + ".part", out)
    print(f"{len(b)} tandem arrays, {(e - b).sum() / 1e6:.2f} Mb of {G.total / 1e6:.1f}; pieces with short units only: {sum(h == 1 for _, h, _ in R)}, given up: {sum(h == 2 for _, h, _ in R)}")
