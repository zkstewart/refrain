#!/usr/bin/env python3
"""What supports the predicted bases that a reference lacks? unlisted.py RUN.gff3 GENOME REFERENCE [CLASS_MAP]"""
import collections, re, sys; sys.path.insert(0, __file__.rsplit("/", 1)[0])
from evaluate import *
gff, genome, truth = sys.argv[1:4]; cm = {}
if len(sys.argv) > 4: cm = {l.split("\t")[0]: l.rstrip("\n").split("\t")[1] for l in open(sys.argv[4])}
sizes = read_fai(genome); T, _ = paint(truth, sizes, cm); fam = {}
for i, l in enumerate(open(gff.replace(".gff3", ".families.tsv"))):
    if i: t = l.rstrip("\n").split("\t"); fam[t[0]] = t
new, tot = collections.Counter(), collections.Counter()
for l in open(gff):
    if l[0] == "#": continue
    t = l.split("\t"); n = re.search("Name=([^;]+)", t[8])[1]
    if n not in fam: continue
    x = T[t[0]][int(t[3]) - 1:int(t[4])]; tot[n] += len(x); new[n] += int((x == 0).sum())
def proof(t):
    ind, tsd = int(t[7]), float(t[10]); te = [d for d in t[15].split(",") if d and not d.startswith(("host", "Ambiguous", "Unknown"))]
    if t[1].startswith("Satellite"): return "satellite arrays"
    if te: return "transposon proteins"
    if "intact=" in t[16]: return "intact LTR structure"
    if tsd >= 18.6: return "target site duplications (>=18.6 nats)"
    if re.search("poly-A tail|pol III", t[16]): return "retroposon tail or promoter"
    if "class from" in t[16]: return "similarity to a classified family"
    if ind >= 20 and min(float(t[11]), float(t[12])) >= 10: return "20+ independent copies, both ends sharp"
    return "weaker evidence only"
A = collections.Counter(); B = collections.Counter(); N = collections.Counter()
for n, b in new.items():
    k = "belonging to families the reference mostly knows" if b < .5 * tot[n] else proof(fam[n]); A[k] += b; N[k] += 1
s = sum(A.values()); print(f"{s/1e6:.2f} Mb predicted but not in the reference")
for k, b in A.most_common(): print(f"  {b/1e6:7.2f} Mb {100*b/s:5.1f}%  {N[k]:>5} families  {k}")
