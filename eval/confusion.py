#!/usr/bin/env python3
"""Which families annotate each reference class: confusion.py GENOME TRUTH PRED.gff3 CLASS [CLASS_MAP or ""] [only families of this class]"""
import collections, re, sys; sys.path.insert(0, __file__.rsplit("/", 1)[0])
from evaluate import *
genome, truth, pred, want = sys.argv[1:5]; cm = {}
if len(sys.argv) > 5 and sys.argv[5]:
    for l in open(sys.argv[5]): t = l.rstrip("\n").split("\t"); cm[t[0]] = t[1]
sizes = read_fai(genome); T, _ = paint(truth, sizes, cm); w = GID[want]
F = collections.Counter(); A = collections.Counter(); cl = {}; tot = sum(int((v == w).sum()) for v in T.values())
notes = {}
for l in open(pred.replace(".gff3", ".families.tsv")):
    t = l.rstrip("\n").split("\t"); notes[t[0]] = f"len {t[2]} n {t[3]} conf {t[6]} tsd {t[9]}:{t[10]} tir {t[13]} ltr {t[14]} | {t[15]} | {t[16]}"[:230]
for l in open(pred):
    if l[0] == "#": continue
    t = l.split("\t"); n = re.search("Name=([^;]+)", t[8])[1]; cl[n] = re.search("Classification=([^;]+)", t[8])[1]
    x = T[t[0]][int(t[3]) - 1:int(t[4])]; F[n] += int((x == w).sum()); A[n] += len(x)
print(f"{want}: {tot} bp in the reference")
only = sys.argv[6] if len(sys.argv) > 6 else ""
for n, b in [x for x in F.most_common() if only in cl[x[0]]][:14]: print(f"{b:>9} {100*b/tot:5.1f}%  {n} {cl[n]} (purity {100*b/A[n]:.0f}%) {notes.get(n, '')}")
