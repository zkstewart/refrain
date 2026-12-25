import gzip,collections,math,sys,pickle,os
import numpy as np
from math import lgamma,log
W='/tmp/claude-1000/-home-stewarz2-research-repeat-prediction/d8081c66-85c0-40a5-8458-9f7cf2ed55fb/scratchpad/dna/cit/'
G='/mnt/f/genomes/citrus/bundaberg/14Q044/14Q044.hap1.fasta'
O='/mnt/f/genomes/citrus/bundaberg/14Q044/repeats/14Q044.hap1.fasta.out.gz'
g={};n=None
for l in open(G):
    if l[0]=='>':
        if n: g[n]=''.join(b).upper()
        n=l[1:].split()[0];b=[]
    else: b.append(l.strip())
g[n]=''.join(b).upper()
tr=str.maketrans('ACGTN','TGCAN'); rc=lambda s:s[::-1].translate(tr)
F=collections.defaultdict(list); F2=collections.defaultdict(list)
for l in gzip.open(O,'rt'):
    p=l.split()
    if len(p)<14 or not p[0].isdigit(): continue
    c,s,e,st,fam=p[4],int(p[5]),int(p[6]),p[8],p[9]
    if st=='+': rb,re_,rl=int(p[11]),int(p[12]),int(p[13].strip('()'))
    else: rl,re_,rb=int(p[11].strip('()')),int(p[12]),int(p[13])
    L=re_+rl
    if rb<=5 and rl<=5 and abs((e-s+1)-L)<=0.2*L and L>=60:
        # project true ends
        a=s-(rb-1) if st=='+' else s-rl
        z=e+rl if st=='+' else e+(rb-1)
        F[fam].append((c,a,z,st,float(p[1])))
X=30
fl={}
for fam,v in F.items():
    seen=set();R=[]
    for c,a,z,st,d in v:
        if (c,a) in seen or a-X-1<0: continue
        seen.add((c,a))
        q=g[c]
        l=q[a-1-X:a-1+X]; r=q[z-X:z+X]   # l: X outside+X inside ; r: X inside + X outside
        if st!='+': l,r=rc(r),rc(l)
        if len(l)==2*X and len(r)==2*X and 'N' not in l+r: R.append((l,r,d))
    # collapse segmental duplicates: same 20bp outer flank left or right
    s1=set();s2=set();U=[]
    for l,r,d in R:
        if l[5:25] in s1 or r[35:55] in s2: continue
        s1.add(l[5:25]);s2.add(r[35:55]);U.append((l,r,d))
    fl[fam]=(len(R),U)
pickle.dump(fl,open(W+'fl.pkl','wb'))
print(sum(len(u)>=5 for _,u in fl.values()),'families >=5 independent copies')
