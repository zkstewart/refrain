#!/usr/bin/env python3
"""Split gene models into host genes and genes that are themselves transposons.

Repeat masking serves gene annotation, so masked coding sequence is the error that matters most, but
only for real host genes: predicted gene sets contain transposon genes. Every protein is searched with
transposon profiles that refrain does not use (REXdb, from TEsorter), and genes are marked

  te      a transposon domain at E <= 1e-5 over >= 30 residues, and no host domain scoring higher
  repeat  no such domain, but >= 50 % of the coding sequence is repeat in the reference annotation
  host    everything else

gene_set.py GENOME GENES.gff3 REFERENCE OUT.bed [CLASS_MAP]      OUT.bed: seq, start, end, gene, set, strand
"""
import collections, os, re, subprocess, sys, tempfile; sys.path.insert(0, __file__.rsplit("/", 1)[0])
from evaluate import *
E = "/home/stewarz2/anaconda3/envs/repeats/"; DB = E + "lib/python3.11/site-packages/TEsorter/database/"
PF = "/home/stewarz2/research/upr_annotation/domains/Pfam-A.hmm"
genome, gff, truth, out = sys.argv[1:5]; cm = {}
if len(sys.argv) > 5: cm = {l.split("\t")[0]: l.rstrip("\n").split("\t")[1] for l in open(sys.argv[5])}
AA = dict(zip([a + b + c for a in "TCAG" for b in "TCAG" for c in "TCAG"], "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"))
sz = read_fai(genome); T, _ = paint(truth, sz, cm); G, n = {}, None
for l in op(genome):
    if l[0] == ">": n = l[1:].split()[0]; G[n] = []
    else: G[n].append(l.strip().upper())
G = {k: "".join(v) for k, v in G.items()}
par, tx = {}, collections.defaultdict(list)
for l in op(gff):
    t = l.rstrip("\n").split("\t")
    if len(t) < 9 or t[0] not in G: continue
    a = dict(x.strip().split("=", 1) for x in t[8].split(";") if "=" in x)
    if not a:                                  # GTF
        a = dict(re.findall(r'(\w+) "([^"]*)"', t[8]))
        if t[2] == "CDS": tx[a["transcript_id"]].append((t[0], int(t[3]) - 1, int(t[4]), t[6])); par[a["transcript_id"]] = a["gene_id"]
        continue
    if t[2] in ("mRNA", "transcript") and "ID" in a: par[a["ID"]] = a.get("Parent", a["ID"])
    if t[2] == "CDS":
        for p in a.get("Parent", "").split(","): tx[p].append((t[0], int(t[3]) - 1, int(t[4]), t[6]))
best = {}
for k, v in tx.items():
    g = par.get(k, k); L = sum(e - b for _, b, e, _ in v)
    if g not in best or L > best[g][0]: best[g] = (L, v)
rc = str.maketrans("ACGTN", "TGCAN"); names = sorted(best)
with tempfile.TemporaryDirectory(dir=os.environ.get("TMPDIR")) as d:
    with open(d + "/p.fa", "w") as o:
        for i, g in enumerate(names):
            v = sorted(best[g][1], key=lambda x: x[1]); s = "".join(G[q][b:e] for q, b, e, _ in v)
            if v[0][3] == "-": s = s.translate(rc)[::-1]
            p = "".join(AA.get(s[j:j + 3], "X") for j in range(0, len(s) - 2, 3)).rstrip("*").replace("*", "X")
            if len(p) >= 20: o.write(f">{i}\n{p}\n")
    def run(hmm):
        f = d + "/" + os.path.basename(hmm) + ".t"
        subprocess.run([E + "bin/hmmsearch", "--cpu", os.environ.get("CPUS", "4"), "--noali", "-E", "1e-4", "--domtblout", f, "-o", "/dev/null", hmm, d + "/p.fa"], check=True)
        for l in open(f):
            if l[0] != "#": t = l.split(); yield int(t[0]), t[3], float(t[6]), float(t[7]), int(t[20]) - int(t[19]) + 1
    te, host = collections.defaultdict(float), collections.defaultdict(float)
    for h in ("REXdb_protein_database_viridiplantae_v3.0_plus_metazoa_v3.hmm",):
        for i, m, ev, sc, ln in run(DB + h):
            if ev <= 1e-5 and ln >= 30: te[i] = max(te[i], sc)
    sel = set(l.split("\t")[1] for l in open(__file__.rsplit("/", 2)[0] + "/data/domains/host_pfam.tsv") if l[0] != "#")
    with open(d + "/keys", "w") as o: o.write("\n".join(sorted(sel)))
    r = subprocess.run([E + "bin/hmmfetch", "-f", PF, d + "/keys"], capture_output=True, text=True); open(d + "/host.hmm", "w").write(r.stdout)
    for i, m, ev, sc, ln in run(d + "/host.hmm"): host[i] = max(host[i], sc)
C, B = collections.Counter(), collections.Counter()
with open(out, "w") as o:
    for i, g in enumerate(names):
        L, v = best[g]; rep = sum(int(((T[q][b:e] > 0) & (T[q][b:e] != GID["Simple"])).sum()) for q, b, e, _ in v)
        k = "te" if te[i] > host[i] else "repeat" if rep >= .5 * L else "host"; C[k] += 1; B[k] += L
        for q, b, e, s in v: o.write(f"{q}\t{b}\t{e}\t{g}\t{k}\t{s}\n")
print(os.path.basename(out), {k: (C[k], f"{B[k]/1e6:.2f} Mb") for k in C})
