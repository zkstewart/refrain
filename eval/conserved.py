#!/usr/bin/env python3
"""Mark host genes without a homologue in another species as "orphan" in a gene_set.py file.

Gene predictions on repeats rarely have homologues, so masking conserved genes is the error to count.
conserved.py GENOME GENES.bed OTHER_PROTEINS.fasta [names of transposon genes to leave out]"""
import collections, os, subprocess, sys, tempfile
genome, bed, other = sys.argv[1:4]; skip = set(open(sys.argv[4]).read().split()) if len(sys.argv) > 4 else set()
G, n = {}, None
for l in open(genome):
    if l[0] == ">": n = l[1:].split()[0]; G[n] = []
    else: G[n].append(l.strip().upper())
G = {k: "".join(v) for k, v in G.items()}
AA = dict(zip([a + b + c for a in "TCAG" for b in "TCAG" for c in "TCAG"], "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG")); rc = str.maketrans("ACGTN", "TGCAN")
rows = [l.rstrip("\n").split("\t") for l in open(bed)]; ex = collections.defaultdict(list)
for r in rows:
    if r[4] in ("host", "orphan"): ex[r[3]].append((r[0], int(r[1]), int(r[2]), r[5]))
with tempfile.TemporaryDirectory(dir=os.environ.get("TMPDIR")) as d:
    with open(d + "/q.fa", "w") as o:
        for g, v in ex.items():
            v.sort(key=lambda x: x[1]); s = "".join(G[q][b:e] for q, b, e, _ in v)
            if v[0][3] == "-": s = s.translate(rc)[::-1]
            p = "".join(AA.get(s[i:i + 3], "X") for i in range(0, len(s) - 2, 3)).rstrip("*").replace("*", "X")
            if len(p) >= 20: o.write(f">{g}\n{p}\n")
    keep = True
    with open(d + "/t.fa", "w") as o:
        for l in open(other):
            if l[0] == ">": keep = l[1:].split()[0].split(".")[0] not in skip and l[1:].split()[0] not in skip
            if keep: o.write(l)
    subprocess.run(["mmseqs", "easy-search", d + "/q.fa", d + "/t.fa", d + "/o", d + "/tmp", "-e", "1e-5", "-s", "6", "--threads", os.environ.get("CPUS", "6"), "--format-output", "query,evalue,qcov", "-v", "1"], check=True, stdout=subprocess.DEVNULL)
    ok = {l.split("\t")[0] for l in open(d + "/o") if float(l.split("\t")[2]) >= .3}
c = collections.Counter()
with open(bed, "w") as o:
    for r in rows:
        if r[4] in ("host", "orphan"): r[4] = "host" if r[3] in ok else "orphan"
        o.write("\t".join(r) + "\n"); c[r[4], r[3]] = 1
print(os.path.basename(bed), collections.Counter(k for k, _ in c))
