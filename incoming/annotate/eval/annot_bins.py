"""base recall of truth by divergence and length bins for several predictions; false bases"""
import sys,numpy as np
T=[l.rstrip().split('\t') for l in open(sys.argv[1])];T=[t for t in T if t[3] not in('Simple_repeat','Satellite')]
n=max(int(t[2]) for t in T)+200000
import collections
seqs=sorted({t[0] for t in T})
for f in sys.argv[2:]:
    P={s:np.zeros(n,np.int32) for s in seqs};names={}
    for l in open(f):
        t=l.rstrip().split('\t')
        if t[0] in P:P[t[0]][int(t[1]):int(t[2])]=names.setdefault(t[4],len(names)+1)
    R=np.zeros((7,6,3))
    for t in T:
        a,b=int(t[1]),int(t[2]);x=P[t[0]][a:b];d=min(6,int(float(t[6])/.05));L=np.searchsorted((50,80,150,300,1000),b-a,'right')
        R[d,L]+=((x>0).sum(),(x==names.get(t[4],-1)).sum(),b-a)
    any_=np.zeros
    tr={s:np.zeros(n,bool) for s in seqs}
    for l in open(sys.argv[1]):
        t=l.split('\t');tr[t[0]][int(t[1]):int(t[2])]=1
    fp=sum(((P[s]>0)&~tr[s]).sum() for s in seqs);tot=sum((P[s]>0).sum() for s in seqs)
    print(f.split('/')[-1],'recall any',(R[...,0].sum()/R[...,2].sum()).round(4),'right family',(R[...,1].sum()/R[...,2].sum()).round(4),'false bases',fp,'of',tot)
    print('  by div (5% steps):',(R[...,1].sum(1)/np.maximum(1,R[...,2].sum(1))).round(3))
    print('  by len <50,80,150,300,1000,+:',(R[...,1].sum(0)/np.maximum(1,R[...,2].sum(0))).round(3))
    print('  div>=.2 by len:',(R[4:,:,1].sum(0)/np.maximum(1,R[4:,:,2].sum(0))).round(3))
