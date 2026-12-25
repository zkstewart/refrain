"""Consistency of annotation BEDs written by examples/annotate: order, overlap, one model per copy, colinear pieces."""
import sys,collections
from itertools import pairwise
for f in sys.argv[1:]:
    R=[l.rstrip().split('\t') for l in open(f)];C=collections.defaultdict(list);ov=0;p=None
    for t in R:
        t[1:3]=int(t[1]),int(t[2])
        if p and p[0]==t[0] and t[1]<p[2]:ov+=1
        p=t;C[t[7]].append(t)
    bad=mix=n=0
    for c,v in C.items():
        for a,b in pairwise(v):
            n+=1;mix+=(a[0],a[4],a[5])!=(b[0],b[4],b[5])
            x,y=(b,a) if a[5]=='-' else (a,b)
            bad+=not a[3].startswith('Sat') and (int(y[9])<int(x[9]) or int(y[10])<int(x[10]) or int(y[9])+170<int(x[10]))
    print(f.split('/')[-1],'pieces',len(R),'copies',len(C),'links',n,'overlaps',ov,'mixed',mix,'not colinear',bad)
