#!/usr/bin/env python3
"""cds_fasta.py GENOME GENES.bed OUT.fa [SET=host] [EVERY=1]: spliced coding sequences of one set of genes (see gene_set.py)."""
import collections, sys
genome, bed, out = sys.argv[1:4]; want = sys.argv[4] if len(sys.argv) > 4 else "host"; every = int(sys.argv[5]) if len(sys.argv) > 5 else 1
G, n = {}, None
for l in open(genome):
    if l[0] == ">": n = l[1:].split()[0]; G[n] = []
    else: G[n].append(l.strip().upper())
G = {k: "".join(v) for k, v in G.items()}; x = collections.OrderedDict()
for l in open(bed):
    q, s, e, g, k, d = l.split()
    if k == want: x.setdefault(g, [d, []])[1].append((q, int(s), int(e)))
with open(out, "w") as o:
    for i, (g, (d, v)) in enumerate(x.items()):
        s = "".join(G[q][a:b] for q, a, b in sorted(v))
        if i % every == 0 and len(s) >= 90: o.write(f">{g}\n{s.translate(str.maketrans('ACGT', 'TGCA'))[::-1] if d == '-' else s}\n")
