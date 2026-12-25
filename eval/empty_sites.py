#!/usr/bin/env python3
"""Test whether families are mobile: insertions present in one haplotype and cleanly absent in the other.

For complete copies of each family, the 100 bp on both sides are joined and searched in the other
haplotype. A hit running across the joint is an empty site: the element is missing there and nothing
else is. The control repeats this at places beside each copy with the same length, where a clean absence
would have to be a chance deletion. Families are split into those the reference library knows and those
it does not.

empty_sites.py RUN.gff3 GENOME OTHER_HAPLOTYPE REFERENCE.out CLASS_MAP [threads]
"""
import collections, os, random, re, subprocess, sys, tempfile
sys.path.insert(0, __file__.rsplit("/", 1)[0])
from evaluate import *
gff, genome, other, truth, cmap = sys.argv[1:6]; thr = sys.argv[6] if len(sys.argv) > 6 else "8"
FL, r = 100, random.Random(1)
cm = {l.split("\t")[0]: l.rstrip("\n").split("\t")[1] for l in open(cmap)}
sizes = read_fai(genome); T, _ = paint(truth, sizes, cm)
G, n = {}, None
for l in open(genome):
    if l[0] == ">": n = l[1:].split()[0]; G[n] = []
    else: G[n].append(l.strip().upper())
G = {k: "".join(v) for k, v in G.items()}
fam = {}
for i, l in enumerate(open(gff.replace(".gff3", ".families.tsv"))):
    t = l.rstrip("\n").split("\t")
    if i: fam[t[0]] = (t[1], int(t[2]))
C, known, tot = collections.defaultdict(list), collections.Counter(), collections.Counter()
for l in open(gff):
    if l[0] == "#": continue
    t = l.split("\t"); m = re.search(r"Name=([^;]+);Classification=([^;]+);Target=\S+ (\d+) (\d+)", t[8])
    if m[1] not in fam or m[2].startswith("Satellite"): continue
    b, e = int(t[3]) - 1, int(t[4]); L = fam[m[1]][1]; tot[m[1]] += e - b; known[m[1]] += int((T[t[0]][b:e] > 0).sum())
    if int(m[3]) <= 10 and int(m[4]) >= L - 10 and e - b > 80 and b > FL + 50 and e + FL + 50 < sizes[t[0]]: C[m[1]].append((t[0], b, e))
Q = []
for f, v in C.items():
    if len(v) < 5: continue
    for q, b, e in r.sample(v, min(60, len(v))):
        Q.append((f, "copy", G[q][b - FL:b] + G[q][e:e + FL]))
        d = (e - b) + 300 + r.randrange(500)
        for s in (d, -d):
            if FL < b + s and e + s + FL < sizes[q]: Q.append((f, "control", G[q][b + s - FL:b + s] + G[q][e + s:e + s + FL])); break
with tempfile.TemporaryDirectory(dir=os.environ.get("TMPDIR")) as d:
    with open(d + "/q.fa", "w") as o:
        for i, x in enumerate(Q): o.write(f">{i}\n{x[2]}\n")
    subprocess.run(["makeblastdb", "-in", other, "-dbtype", "nucl", "-out", d + "/db"], check=True, stdout=subprocess.DEVNULL)
    R = subprocess.run(["blastn", "-task", "megablast", "-word_size", "20", "-query", d + "/q.fa", "-db", d + "/db", "-dust", "no", "-evalue", "1e-20", "-perc_identity", "90", "-max_target_seqs", "5", "-num_threads", thr, "-outfmt", "6 qseqid qstart qend gaps"], check=True, capture_output=True, text=True).stdout
hit = set()
for l in R.splitlines():
    q, s, e, g = map(int, l.split("\t"))
    if s <= FL - 60 and e >= FL + 60 and g <= 20: hit.add(q)      # up to one target site duplication may be missing
S = collections.defaultdict(lambda: collections.Counter()); F = collections.defaultdict(collections.Counter)
for i, (f, k, _) in enumerate(Q):
    w = "in the library" if known[f] > .5 * tot[f] else "absent from the library" if known[f] < .2 * tot[f] else "mixed"
    S[w][k] += 1; S[w][k + "+"] += i in hit; F[f][k] += 1; F[f][k + "+"] += i in hit
    F[f]["w"] = w
for w, c in S.items():
    fs = [x for x in F.values() if x["w"] == w]
    print(f"{w}: {len(fs)} families; copies {c['copy']}, empty in the other haplotype {c['copy+']} ({100*c['copy+']/max(1,c['copy']):.1f}%); control {c['control+']} of {c['control']} ({100*c['control+']/max(1,c['control']):.1f}%); "
          f"families with an empty site {sum(x['copy+']>0 for x in fs)}, with two or more {sum(x['copy+']>1 for x in fs)}")
print("\nfamilies absent from the library with most empty sites:")
for f, x in sorted(((f, x) for f, x in F.items() if x["w"].startswith("absent")), key=lambda t: -t[1]["copy+"])[:15]: print(f"  {f} {fam[f][0]} {fam[f][1]} bp: {x['copy+']} of {x['copy']} copies, control {x['control+']} of {x['control']}; {tot[f]} bp")
