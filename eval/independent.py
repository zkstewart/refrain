#!/usr/bin/env python3
"""How much sequence outside the reference does a second, independent tool also call a repeat?
independent.py GENOME TRUTH PRED OTHER.out SEQ [CLASS_MAP]
One-sided: the other tool confirms the prediction, never the reverse. Do not compare tools with it; for that there is
hpc/disputed.py with hpc/judge.py, which draws equal samples from both and judges them blind."""
import sys; sys.path.insert(0, __file__.rsplit("/", 1)[0])
from evaluate import *
g, tr, pr, ot, s = sys.argv[1:6]; cm = {l.split("\t")[0]: l.rstrip("\n").split("\t")[1] for l in open(sys.argv[6])} if len(sys.argv) > 6 else {}
sz = {s: read_fai(g)[s]}; S = GID["Simple"]; T, P, O = (paint(p, sz, m)[0][s] for p, m in ((tr, cm), (pr, {}), (ot, {})))
t, p, o = ((x > 0) & (x != S) for x in (T, P, O)); easy = (T == S) | (P == S) | (O == S)
for n, m in (("both", t & p), ("reference only", t & ~p), ("prediction only", p & ~t), ("neither", ~t & ~p & ~easy)): print(f"{n}: {m.sum()/1e6:.2f} Mb, {100*(o&m).sum()/m.sum():.1f}% called a repeat by the other tool")
def f1(a, b): x = (a & b).sum(); return f"sens {x/a.sum():.4f} prec {x/b.sum():.4f} F1 {2*x/(a.sum()+b.sum()):.4f}"
print("prediction vs reference:", f1(t, p)); print("prediction vs reference or other tool:", f1(t | (o & p), p)); print("other tool vs reference:", f1(t, o))
