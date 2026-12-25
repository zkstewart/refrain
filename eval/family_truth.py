#!/usr/bin/env python3
"""family_truth.py GENOME TRUTH PRED.gff3 OUT.tsv [CLASS_MAP]: the reference class found at the copies of each family.

Columns: family, label in PRED, bases, bases with a reference annotation, then "class:bases" by size.
Judge new labels for a library against it with protein_labels.py, without a new run."""
import collections, re, sys; sys.path.insert(0, __file__.rsplit("/", 1)[0])
from evaluate import *
genome, truth, pred, out = sys.argv[1:5]; cm = {}
if len(sys.argv) > 5:
    for l in open(sys.argv[5]): t = l.rstrip("\n").split("\t"); cm[t[0]] = t[1]
T, _ = paint(truth, read_fai(genome), cm)
F = collections.defaultdict(lambda: np.zeros(len(GROUPS), np.int64)); cl = {}
for l in open(pred):
    if l[0] == "#" or "Classification=" not in l: continue
    t = l.split("\t"); n = re.search("Name=([^;]+)", t[8])[1]
    if n[0] == "(": continue
    cl[n] = re.search("Classification=([^;]+)", t[8])[1]
    F[n] += np.bincount(T[t[0]][int(t[3]) - 1:int(t[4])], minlength=len(GROUPS))
with open(out, "w") as o:
    for n, v in F.items():
        k = v.copy(); k[0] = k[GID["Simple"]] = 0
        o.write(f"{n}\t{cl[n]}\t{v.sum()}\t{k.sum()}\t" + " ".join(f"{GROUPS[i]}:{k[i]}" for i in np.argsort(-k) if k[i]) + "\n")
