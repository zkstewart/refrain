#!/usr/bin/env python3
"""Label each family by what its copies overlap: reference repeat class, coding sequence, or neither."""
import sys; sys.path.insert(0, __file__.rsplit("/", 1)[0])
from evaluate import *
def load(genome, truth, cmap, cds):
    sizes = read_fai(genome); cm = {}
    if cmap:
        for l in open(cmap): t = l.rstrip("\n").split("\t"); cm[t[0]] = t[1]
    T, _ = paint(truth, sizes, cm); C = {k: np.zeros(v, bool) for k, v in sizes.items()}
    with op(cds) as f:
        for l in f:
            t = l.rstrip("\n").split("\t")
            if len(t) > 8 and t[2] == "CDS" and t[0] in C: C[t[0]][int(t[3]) - 1:int(t[4])] = True
            elif 3 <= len(t) <= 8 and t[0] in C and t[1].isdigit(): C[t[0]][int(t[1]):int(t[2])] = True
    return T, C
def origin(T, C, ivs):
    c = np.zeros(len(GROUPS), np.int64); cd = n = 0
    for q, b, e in ivs:
        c += np.bincount(T[q][b:e], minlength=len(GROUPS)); cd += int((C[q][b:e] & (T[q][b:e] == 0)).sum()); n += e - b
    k = int(c[1:].argmax()) + 1
    return (GROUPS[k] if c[1:].sum() > .5 * n else "none"), c[1:].sum() / max(n, 1), cd / max(n, 1)
