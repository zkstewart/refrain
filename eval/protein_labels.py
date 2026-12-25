#!/usr/bin/env python3
"""protein_labels.py FAMILY_TRUTH.tsv LABELS [N wrong families to list]: precision and recall of labels by class.

LABELS is the output of `examples/protein` (its "#class" lines) or `examples/relabel`, or a FASTA file with
names id#class. Only families whose reference is clear count: a third of their bases annotated, 70 % of those
by one class. Bases are the families' annotated bases. "vague" labels name no superfamily."""
import re, sys; sys.path.insert(0, __file__.rsplit("/", 1)[0])
from collections import defaultdict
from evaluate import group
truth = {}
for l in open(sys.argv[1]):
    f = l.rstrip("\n").split("\t"); k = [x.rsplit(":", 1) for x in f[4].split()]
    if k and int(f[3]) * 3 >= int(f[2]) and int(k[0][1]) * 10 >= int(f[3]) * 7 and k[0][0] not in ("Unknown", "Simple", "Satellite", "Host"): truth[f[0]] = (k[0][0], int(f[2]), f[1])
lab, why = {}, {}
for l in open(sys.argv[2]):
    f = l.rstrip("\n").split("\t")
    if l.startswith("#class"): lab[f[1].split("#")[0]] = f[3]; why[f[1].split("#")[0]] = f"{f[4]} {f[5]}"
    elif l[0] == ">": i, c = l[1:].split()[0].split("#"); lab[i] = c
    elif l[0] != "#" and len(f) >= 2: lab[f[0]] = f[1]; why[f[0]] = " ".join(f[2:])
order = lambda g: "LINE" if g == "LINE" else g.split("/")[0]
def verdict(t, c):
    if c in ("-", "Unknown", "Ambiguous", "Retroelement"): return "none"
    g = group(c)
    if g == t: return "right"
    if c.endswith("Unknown") or c in ("LTR", "DNA", "LINE") or g.endswith("/other") and c.split("/")[-1] in ("Unknown", "LTR", "DNA"): return "vague" if order(g) == order(t) else "wrong"
    return "wrong"
T = defaultdict(lambda: defaultdict(lambda: [0, 0])); P = defaultdict(lambda: [0, 0, 0, 0]); bad = []
for n, (t, b, old) in truth.items():
    c = lab.get(n, "-"); v = verdict(t, c)
    for k in (t, "total"): T[k][v][0] += 1; T[k][v][1] += b
    if v in ("right", "wrong"):
        for k in (group(c), "total"): p = P[k]; p[0] += 1; p[1] += b; p[2] += v == "right"; p[3] += b * (v == "right")
    if v == "wrong": bad.append((b, n, t, c, "was " + old, why.get(n, "")[:300]))
print(f"{'class':<15}{'fam':>5}{'right':>6}{'vague':>6}{'wrong':>6}{'none':>6} |{'Mb':>7}{'right%':>8}{'vague%':>7}{'wrong%':>7} | precision of the label: families, bases")
for k in sorted(T, key=lambda k: (k == "total", k)):
    r = T[k]; n = sum(x[0] for x in r.values()); b = sum(x[1] for x in r.values()); p = P[k]
    print(f"{k:<15}{n:>5}" + "".join(f"{r[v][0]:>6}" for v in ("right", "vague", "wrong", "none")) + f" |{b/1e6:>7.2f}" + "".join(f"{100*r[v][1]/b:>{w}.1f}" for v, w in (("right", 8), ("vague", 7), ("wrong", 7)))
          + (f" | {p[2]}/{p[0]} = {100*p[2]/p[0]:.1f} %, {100*p[3]/p[1]:.1f} % of {p[1]/1e6:.2f} Mb" if p[0] else " |"))
for x in sorted(bad, reverse=True)[:int(sys.argv[3]) if len(sys.argv) > 3 else 0]: print(*x, sep="\t")
