#!/usr/bin/env python3
"""Mark host genes as repeats that a second reference covers by half or more, as eval/gene_set.py does with its own.
The transposon list of TAIR10 leaves out most genes that are transposons; annotations with the consensi of Repbase do not.
more_repeats.py GENES.bed (from gene_set.py) REFERENCE.bed OUT.bed"""
import bisect, collections, sys
genes, ref, out = sys.argv[1:]; R = collections.defaultdict(list); G = collections.defaultdict(lambda: [0, 0])
for l in open(ref): t = l.rstrip("\n").split("\t"); R[t[0]].append((int(t[1]), int(t[2])))
for q, v in R.items():                         # merged, so that nothing counts twice
    m = []
    for b, e in sorted(v):
        if m and b <= m[-1][1]: m[-1][1] = max(m[-1][1], e)
        else: m.append([b, e])
    R[q] = m
rows = [l.rstrip("\n").split("\t") for l in open(genes)]
for q, b, e, g, *_ in rows:
    b, e = int(b), int(e); v = R[q]; i = max(bisect.bisect_right(v, [b, 1 << 40]) - 1, 0); G[g][0] += e - b
    while i < len(v) and v[i][0] < e: G[g][1] += max(0, min(e, v[i][1]) - max(b, v[i][0])); i += 1
gone = {t[3] for t in rows if t[4] == "host" and 2 * G[t[3]][1] >= G[t[3]][0]}
with open(out, "w") as o:
    for t in rows: t[4] = "repeat" if t[3] in gone else t[4]; print(*t, sep="\t", file=o)
print(f"{len(gone)} of {len({t[3] for t in rows if t[4] == 'host'} | gone)} host genes are repeats", file=sys.stderr)
