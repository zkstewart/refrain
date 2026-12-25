import json,glob,collections,re,random
D=[]
for f in glob.glob('/tmp/claude-1000/-home-stewarz2-research-repeat-prediction/d8081c66-85c0-40a5-8458-9f7cf2ed55fb/scratchpad/dna/dfam/p_*.json'):
    D+=json.load(open(f))['results']
seen={}
for r in D: seen[r['accession']]=r
D=list(seen.values()); print('families',len(D))
rc=lambda s:s[::-1].translate(str.maketrans('ACGTRYKMSWBDHVN','TGCAYRMKSWVHDBN'))
def tir(s,maxl=400):
    # ungapped + small-gap tolerant: greedy x-drop alignment of 5' end with rc of 3' end, via banded DP
    n=min(len(s)//2,maxl)
    a=s[:n];b=rc(s)[:n]; W=5
    best=0;bi=0; prev={0:0}
    prev={d:(-3*abs(d)) for d in range(-W,W+1) if d>=0}
    # DP score[i][j], global start anchored (free up to 3nt offset not allowed)
    P={j:-3*j for j in range(0,W+1)}
    for i in range(1,n+1):
        C={}
        for j in range(max(0,i-W),min(n,i+W)+1):
            v=-10**6
            if j>0 and (j-1) in P: v=P[j-1]+(1 if a[i-1]==b[j-1] and a[i-1] in 'ACGT' else -2)
            if j in P: v=max(v,P[j]-3)
            if (j-1) in C: v=max(v,C[j-1]-3)
            if j==0: v=-3*i
            C[j]=v
        m=max(C.values())
        if m>best: best=m;bi=i
        if m<best-8: break
        P=C
    return (bi,best) if best>=7 else (0,best)
g=collections.defaultdict(list)
for r in D:
    c=r.get('classification','').split('Class_II_DNA_Transposition')[-1].strip(';').split(';')
    key=str(r.get('repeat_type_name'))+'/'+str(r.get('repeat_subtype_name',''))
    g[key].append(r)
IU={'A':'A','C':'C','G':'G','T':'T','AG':'R','CT':'Y','CG':'S','AT':'W','GT':'K','AC':'M'}
def cons(seqs,L=12):
    out=''
    for i in range(L):
        c=collections.Counter(s[i] for s in seqs if len(s)>i and s[i] in 'ACGT'); t=sum(c.values())
        if not t: out+='?';continue
        mc=c.most_common()
        if mc[0][1]/t>=.7: out+=mc[0][0]
        elif len(mc)>1 and (mc[0][1]+mc[1][1])/t>=.8: out+=IU[''.join(sorted(mc[0][0]+mc[1][0]))].lower()
        else: out+='.'
    return out
q=lambda v,p:sorted(v)[min(len(v)-1,int(p*len(v)))]
def rep(keys,name):
    R=[r for k in keys for r in g[k]]
    if not R: return
    S=[(r['consensus_sequence'].upper()) for r in R]
    L=[len(s) for s in S]
    T=[tir(s)[0] for s in S]
    t2=[t for t in T if t>0]
    five=[s[:12] for s in S]; three=[rc(s[-12:]) for s in S]
    ts=collections.Counter(r.get('target_site_cons') or '-' for r in R)
    dn=collections.Counter()
    k4=collections.Counter()
    for s in S:
        if tir(s)[0]>0: k4[s[:4]]+=1
    for r in R:
        for x in re.findall(r'(\d+)[- ]?bp (?:TSD|target)',r.get('description') or ''): dn[x]+=1
    print(f"## {name} n={len(R)} len q05/50/95={q(L,.05)}/{q(L,.5)}/{q(L,.95)} fracTIR(score>=7):{len(t2)/len(T):.2f} TIRlen q05/50/95={(q(t2,.05),q(t2,.5),q(t2,.95)) if t2 else None}")
    print("   5':",cons(five)," rc3':",cons(three)," | all with TIR:",cons([s[:12] for s,t in zip(S,T) if t>0]))
    print("   top4:",k4.most_common(8))
    print("   tsc:",ts.most_common(7),"descTSDbp:",dn.most_common(5))
for k in sorted(g,key=lambda k:-len(g[k])): rep([k],k)
