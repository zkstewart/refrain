import sys
from collections import defaultdict,Counter
import numpy as np
truth,pred=sys.argv[1:3]
ins=defaultdict(list)
for l in open(truth):
    t=l.rstrip().split('\t')
    if t[3] in('Simple_repeat','Satellite'):continue
    ins[(t[0],t[4],t[5],t[6],t[7])].append((int(t[1]),int(t[2])))
# split groups that are too far apart
T=[]
for k,v in ins.items():
    v.sort();cur=[v[0]]
    for p in v[1:]:
        if p[0]-cur[-1][1]>200000:T.append((k,cur));cur=[p]
        else:cur.append(p)
    T.append((k,cur))
L=defaultdict(int)
for l in open(pred): t=l.split('\t');L[t[0]]=max(L[t[0]],int(t[2]))
for k,v in T:L[k[0]]=max(L[k[0]],v[-1][1])
own={c:np.full(n+1,-1,np.int64) for c,n in L.items()}
for i,(k,v) in enumerate(T):
    for a,b in v:own[k[0]][a:b]=i
P=defaultdict(list);fam={}
for l in open(pred):
    t=l.rstrip().split('\t')
    if t[3]=='Satellite':continue
    c=int(t[7]);P[c].append((t[0],int(t[1]),int(t[2])));fam[c]=(t[4],t[5])
sh=defaultdict(Counter);foreign=0;tot=0;mixed=0;multi=0
for c,v in P.items():
    cc=Counter()
    for s,a,b in v:
        o=own[s][a:b];u,n=np.unique(o,return_counts=True)
        for x,m in zip(u,n):cc[x]+=m
    n=sum(cc.values());real=[(x,m) for x,m in cc.items() if x>=0]
    for x,m in real:sh[x][c]+=m
    if len(v)>1:
        multi+=1
        if sum(m>=30 for x,m in real)>1:mixed+=1
res=Counter();be=[];byp=defaultdict(lambda:[0,0])
for i,(k,v) in enumerate(T):
    n=sum(b-a for a,b in v)
    if n<50:continue
    res['n']+=1
    if not sh[i]:res['missed']+=1;continue
    # best single copy of the right family
    c,m=max(sh[i].items(),key=lambda x:(x[1],-x[0]))
    ok=fam[c][0]==k[1];res['right family']+=ok;res['right strand']+=fam[c][1]==k[2]
    res['>=80% in one copy']+=m>=.8*n
    big=[p for p in v if p[1]-p[0]>=60]
    if len(big)>1:
        res['fragmented']+=1;res['fragmented, >=80% in one copy']+=m>=.8*n
        own2=[max((q for q in P[c] ),key=lambda q:0) for c in ()]
    if m>=.8*n:
        a=min(x[1] for x in P[c]);b=max(x[2] for x in P[c]);be+= [abs(a-v[0][0]),abs(b-v[-1][1])]
be=np.array(be)
print(dict(res));print('ends within 0/2/5/10/20 bp:',[round((be<=x).mean(),3) for x in(0,2,5,10,20)],'| predicted copies',len(P),'multi-piece',multi,'mixing insertions',mixed)
if len(sys.argv)>3:
    cnt=Counter();shown=0;msz=[]
    for i,(k,v) in enumerate(T):
        n=sum(b-a for a,b in v);big=[p for p in v if p[1]-p[0]>=60]
        if n>=50 and not sh[i]: msz.append((n,float(k[3])))
        if len(big)<2 or not sh[i]:continue
        c,m=max(sh[i].items(),key=lambda x:(x[1],-x[0]))
        if m>=.8*n:continue
        cov=sum(sh[i].values())/n
        k2='uncovered' if cov<.8 else 'unjoined' if len(sh[i])>1 else '?'
        cnt[k2]+=1
        if k2=='unjoined' and shown<10:
            shown+=1;print(k,v,[ (fam[c],m,P[c]) for c,m in sh[i].items()])
    print(cnt);m=np.array(msz);print('missed: median len',np.median(m[:,0]),'median div',np.median(m[:,1]),'n len>100 & div<.25',((m[:,0]>100)&(m[:,1]<.25)).sum())
    for x in [x for x in msz if x[0]>150 and x[1]<.2][:10]:print(x)
