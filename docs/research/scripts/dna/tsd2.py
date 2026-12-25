import pickle,collections,math,random,sys
import numpy as np
W='/tmp/claude-1000/-home-stewarz2-research-repeat-prediction/d8081c66-85c0-40a5-8458-9f7cf2ed55fb/scratchpad/dna/cit/'
fl=pickle.load(open(W+'fl.pkl','rb')); X=30
def binll(m,n,p):   # one-sided LLR (nats) of observed match rate vs null p
    ph=m/n
    if ph<=p: return 0.
    r=m*math.log(ph/p)
    if m<n: r+=(n-m)*math.log((1-ph)/(1-p))
    return r
def scan(U,shuffle=False,sh=5):
    U=U[:300]; n=len(U); Ls=[u[0] for u in U]; Rs=[u[1] for u in U]
    if shuffle: random.shuffle(Rs)
    best=(0,)
    for dl in range(-sh,sh+1):
        for dr in range(-sh,sh+1):
            for k in range(2,12):
                a=[l[X+dl-k:X+dl] for l in Ls]; b=[r[X+dr:X+dr+k] for r in Rs]
                m=sum(x==y for x,y in zip(a,b))
                if m<3 and m<n: continue
                ca=collections.Counter(a);cb=collections.Counter(b)
                p0=sum(c*cb.get(x,0) for x,c in ca.items())/(n*n)   # permutation expectation
                # remove self pairs, add pseudo from base composition
                p0=max((p0*n*n-m)/(n*n-n),0.32**k*0.8)
                if p0>=1: continue
                s=binll(m,n,p0)
                if s>best[0]+1e-9: best=(s,k,dl,dr,m,n,p0,collections.Counter(x for x,y in zip(a,b) if x==y).most_common(3))
    return best
random.seed(3)
def cls(f):
    return '_'.join(f.split('_')[2:3])
rows=[];nul=[]
for f,(n0,U) in sorted(fl.items()):
    if len(U)<5: continue
    b=scan(U); z=scan(U,True); rows.append((cls(f),f,n0,len(U),b)); nul.append((z[0],f))
pickle.dump((rows,nul),open(W+'res.pkl','wb'))
nul.sort(reverse=True); print('null (shuffled right flanks) max LLR quantiles', [round(nul[int(q*len(nul))][0],1) for q in(0,.01,.05,.1,.5)])
by=collections.defaultdict(list)
for r in rows: by[r[0]].append(r)
for c,v in by.items():
    print('##',c,len(v),'families; LLR>=16:',sum(r[4][0]>=16 for r in v),'TSD k dist among those:',collections.Counter(r[4][1] for r in v if r[4][0]>=16).most_common(8))
    for r in sorted(v,key=lambda r:-r[4][0])[:7]:
        b=r[4]; print('   ',r[1],'n0/indep',r[2],r[3],'LLR %.1f k=%d dl=%d dr=%d match %d/%d p0=%.2g'%b[:7] if len(b)>1 else b,b[7] if len(b)>1 else '')
