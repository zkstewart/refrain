import pickle,collections,math,random
W='/tmp/claude-1000/-home-stewarz2-research-repeat-prediction/d8081c66-85c0-40a5-8458-9f7cf2ed55fb/scratchpad/dna/cit/'
fl=pickle.load(open(W+'fl.pkl','rb')); rows,nul=pickle.load(open(W+'res.pkl','rb')); X=30
bg={'A':.33,'T':.33,'C':.17,'G':.17}
rc=lambda s:s[::-1].translate(str.maketrans('ACGT','TGCA'))
def cp(seqs):  # seqs: outside(30)+inside(30), ungapped columns; leave-one-out consensus LLR per column; boundary=argmax cumulative from inside
    n=len(seqs); L=[]
    for j in range(60):
        c=collections.Counter(s[j] for s in seqs); t=0
        for s in seqs:
            c[s[j]]-=1; q=(c[s[j]]+4*bg[s[j]])/(n-1+4); c[s[j]]+=1
            t+=math.log(q/bg[s[j]])
        L.append(t)
    best=-1e9;cum=0;bj=None
    for j in range(44,-1,-1):
        cum+=L[j]
        if cum>best: best=cum;bj=j
    return bj-X, best, L
off=collections.Counter(); prof=collections.defaultdict(list); cons5=collections.defaultdict(list); N=0; two=[]
for c,f,n0,n,b in rows:
    if b[0]<16 or b[1]==2 or 'SAT' in f: continue
    s,k,dl,dr,m,nn,p0,_=b; U=fl[f][1][:300]
    a,_,L=cp([u[0] for u in U]); d,_,R=cp([rc(u[1]) for u in U])
    # signed offset of homology boundary relative to TSD boundary; negative = homology extends outside
    off[a-dl]+=1; off[d-(-dr)]+=1; N+=1
    # note TSD placement ambiguity
    l0=U[0]
    lc=''.join(collections.Counter(u[0][X+dl+i] for u in U).most_common(1)[0][0] for i in range(12)); rcx=''.join(collections.Counter(rc(u[1])[X-dr+i] for u in U).most_common(1)[0][0] for i in range(12))
    two.append((c,f,n,k,round(s,1),round(m/nn,2),lc,rcx,a-dl,d+dr))
    for o in range(-12,10):
        prof[o].append(sum(v*(v-1) for v in collections.Counter(u[0][X+dl+o] for u in U).values())/(len(U)*(len(U)-1)))
print('families',N,'offset homology-boundary minus TSD-boundary (neg = homology leaks outward):')
t=sum(off.values()); print(sorted(off.items())); print('within 0: %.2f  <=1: %.2f  <=3: %.2f  <=5 %.2f'%tuple(sum(v for k,v in off.items() if abs(k)<=w)/t for w in(0,1,3,5)))
print('mean pairwise identity by offset (0=first element base):',[(o,round(sum(v)/len(v),2)) for o,v in sorted(prof.items())])
for x in sorted(two,key=lambda x:(x[0],-x[4])): 
    if x[0] not in('RLC','RLG'): print(*x)
