#!/usr/bin/env python3
"""sim_arrays.py BACKGROUND.fa BACKGROUND.bed GENOME.fa OUT.bed: where the tandem repeats of the background are in the finished genome.

rusted-garlic puts simple and tandem repeats of the real genome, aged, into the background and lists them (BACKGROUND.bed). They are no
error of a tool that reports them, and no other program finds them all: Tandem Repeats Finder with the settings of tandem.py sees 70 %
of their bases. Genes, introns and transposons have moved them since, so each is looked up by the 32 bases before and behind it, and
in long ones by 32 bases every 100, on both strands, and followed from there as long as the sequence is the same. A repeat that was
cut by a transposon is thus found from both sides of the cut.
PrinTE takes background away when it puts transposons in, a fifth in the compact style. The share of repeat bases that is found
again must therefore reach 90 % of the share of the whole background that is still there (32 bases every 500); else the program stops."""
import os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from annot import fasta
K, CHUNK = 32, 16_000_000; CODE = np.full(256, 255, np.uint8); CODE[[65, 67, 71, 84]] = 0, 1, 2, 3


def words(s):
    """every 32-mer as a number, and which of them hold known letters only"""
    c = CODE[s]; v = np.minimum(c, 3).astype(np.uint64); k = 1
    while k < K: v = (v[:-k] << np.uint64(2 * k)) | v[k:]; k *= 2
    n = np.r_[0, np.cumsum(c > 3)]; return v, n[K:] == n[:-K]


def same(a, b):
    """how far two sequences agree from their beginning"""
    n = min(len(a), len(b)); d = np.flatnonzero(a[:n] != b[:n]); return int(d[0]) if len(d) else n


def main():
    if len(sys.argv) != 5: sys.exit(__doc__)
    back, bed, genome, out = sys.argv[1:]; B = {n: np.frombuffer(s.encode(), np.uint8) for n, _, s in fasta(back)}; iv = {}; comp = np.zeros(256, np.uint8); comp[[65, 67, 71, 84, 78]] = 84, 71, 67, 65, 78
    for l in open(bed):
        q, b, e = l.split("\t")[:3]; b, e = int(b), int(e); iv.setdefault(q, []).append((b, e))
        if q not in B or e > len(B[q]): sys.exit(f"{bed}: {q}:{b}-{e} is not in {back}")
    none = np.zeros(0, np.uint8); A = []; total = 0      # 32 bases; what of the repeat lies before and behind them; do they belong to it
    for q, v in iv.items():
        s = B[q]; m = []
        for b, e in sorted(v):
            if m and b <= m[-1][1]: m[-1][1] = max(e, m[-1][1])
            else: m.append([b, e])
        for b, e in m:
            total += e - b; r = s[b:e]; W = [(r[k:k + K], r[:k], r[k + K:], True) for k in range(100, len(r) - K, 100)] if len(r) > 200 else []
            if b >= K: W.append((s[b - K:b], none, r, False))
            if e + K <= len(s): W.append((s[e:e + K], r, none, False))
            A += W + [(comp[w][::-1], comp[y][::-1], comp[x][::-1], z) for w, x, y, z in W]
    v = [words(x[0]) for x in A]; ok = [i for i, x in enumerate(v) if x[1][0]]; key = np.array([v[i][0][0] for i in ok], np.uint64); o = np.argsort(key, kind="stable"); key = key[o]; at = [ok[i] for i in o]; found = 0
    c = [B[q][i:i + K] for q in B for i in range(0, len(B[q]) - K, 500)]; test = [(words(w)[0][0], n) for n, x in enumerate(c) for w in (x, comp[x][::-1])]
    test.sort(); tk = np.array([x for x, _ in test], np.uint64); tn = np.array([n for _, n in test]); left = np.zeros(len(c), bool)
    with open(out + ".part", "w") as f:
        for n, _, s in fasta(genome):
            g = np.frombuffer(s.encode(), np.uint8); hit = np.zeros(len(g), bool)
            for lo in range(0, len(g), CHUNK):
                part = g[lo:lo + CHUNK + K - 1]
                if len(part) < K: continue
                w, good = words(part); i = np.searchsorted(key, w); p = np.flatnonzero(good & (key[np.minimum(i, len(key) - 1)] == w))
                i2 = np.minimum(np.searchsorted(tk, w), len(tk) - 1); left[tn[i2[good & (tk[i2] == w)]]] = True
                for a, j in zip((p + lo).tolist(), i[p].tolist()):
                    while j < len(key) and key[j] == w[a - lo]:
                        _, x, y, z = A[at[j]]; j += 1
                        if z: hit[a:a + K] = True
                        if len(x): hit[a - same(g[max(0, a - len(x)):a][::-1], x[::-1]):a] = True
                        if len(y): hit[a + K:a + K + same(g[a + K:a + K + len(y)], y)] = True
            d = np.flatnonzero(np.diff(np.r_[False, hit, False].astype(np.int8))); found += int(hit.sum()); f.writelines(f"{n}\t{b}\t{e}\n" for b, e in zip(d[::2].tolist(), d[1::2].tolist()))
    print(f"{genome}: {found} of {total} bases of tandem repeats in the background found again; of the whole background {100 * left.mean():.1f} % is left")
    if found < .9 * left.mean() * total or left.mean() < .3: sys.exit("too few: is this the background of this genome?")
    os.replace(out + ".part", out)


if __name__ == "__main__": main()
