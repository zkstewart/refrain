#!/usr/bin/env python3
"""For a simulated genome, say what each kept or rejected family really is: rejected.py SIM_PREFIX RUN_PREFIX"""
import subprocess, sys, collections, re, tempfile
sim, run = sys.argv[1:3]
g = {}; n = None
for l in open(sim + ".fasta"):
    if l[0] == ">": n = l[1:].split()[0]; g[n] = []
    else: g[n].append(l.strip())
g = {k: "".join(v) for k, v in g.items()}; I = []
for f in (".truth.bed", ".decoy.bed"):
    for l in open(sim + f):
        t = l.split("\t")
        if t[3] != "Simple_repeat": I.append((t[0], int(t[1]), int(t[2]), t[3], t[4]))
with tempfile.TemporaryDirectory() as d:
    with open(d + "/r.fa", "w") as o:
        for i, x in enumerate(I): o.write(f">r{i}\n{g[x[0]][x[1]:x[2]]}\n")
    subprocess.run(["makeblastdb", "-in", d + "/r.fa", "-dbtype", "nucl"], check=True, stdout=subprocess.DEVNULL)
    for kind in ("library", "rejected"):
        r = subprocess.run(["blastn", "-query", f"{run}.{kind}.fasta", "-db", d + "/r.fa", "-evalue", "1e-8", "-dust", "no", "-num_threads", "4", "-max_target_seqs", "300", "-outfmt", "6 qseqid sseqid length bitscore"], capture_output=True, text=True).stdout
        V = collections.defaultdict(collections.Counter)
        for l in r.splitlines(): q, s, ln, b = l.split("\t"); x = I[int(s[1:])]; V[q][x[3] + " " + x[4]] += float(b)
        c = collections.Counter()
        for l in open(f"{run}.{kind}.fasta"):
            if l[0] != ">": continue
            q = l[1:].split()[0]; o = V[q].most_common(1); o = o[0][0] if o else "nothing"; c["decoy" if o.startswith("decoy") else "true" if o != "nothing" else o] += 1
            if kind == "rejected" or o.startswith("decoy") or o == "nothing": print(kind, o, "<-", re.sub(r"\s+", " ", l[1:].strip())[:230])
        print("==", kind, dict(c))
