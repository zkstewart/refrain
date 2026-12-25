import re,random,collections,json,glob
random.seed(1)
B='/tmp/claude-1000/-home-stewarz2-research-repeat-prediction/d8081c66-85c0-40a5-8458-9f7cf2ed55fb/scratchpad/dna/'
def fa(p):
    n=None;d=[]
    for l in open(p):
        if l[0]=='>':
            if n: d.append((n,''.join(s).upper()))
            n=l[1:].strip();s=[]
        else: s.append(l.strip())
    d.append((n,''.join(s).upper())); return d
rc=lambda s:s[::-1].translate(str.maketrans('ACGTN','TGCAN'))
pair={('A','T'),('T','A'),('G','C'),('C','G')}
def hp(t,minstem=5):
    # t ends right at CTRR (exclusive of CTRR). find best stem: score=matches-2*mm ; stem allow 1 mismatch; loop 2..10; dist 3..25 between stem end and CTRR
    best=(0,)
    n=len(t)
    for d in range(3,26):
        e=n-d-1
        for loop in range(2,11):
            # right arm ends at e ; for stem length k: right arm [e-k+1..e], left arm starts at e-k-loop-k+1 .. pairs (left i, right e-i)
            for k in range(5,13):
                ls=e-2*k-loop+1
                if ls<0: break
                m=sum((t[ls+i],t[e-i]) in pair for i in range(k)); mm=k-m
                if mm>1 or (t[ls],t[e]) not in pair: continue
                gc=sum(t[ls+i] in 'GC' and (t[ls+i],t[e-i]) in pair for i in range(k))
                sc=m+gc-3*mm
                if sc>best[0]: best=(sc,k,mm,loop,d,gc)
    return best
def shuf(s):
    l=list(s);random.shuffle(l);return ''.join(l)
def report(name,tails):
    tot=len(tails); mot=collections.Counter(t[-4:] for t in tails); ok=[t for t in tails if re.search('CT[AG][AG]$',t)]
    print(name,'n',tot,'CTRR frac %.3f'%(len(ok)/tot),mot.most_common(6))
    ok=ok if len(ok)<900 else random.sample(ok,900)
    H=[hp(t[-55:-4]) for t in ok]; R=[hp(shuf(t[-55:-4])) for t in ok]
    for thr in (8,9,10,11,12,13,14):
        print('  score>=%d real %.3f shuffled %.3f'%(thr,sum(h[0]>=thr for h in H)/len(H),sum(h[0]>=thr for h in R)/len(R)))
    G=[h for h in H if h[0]>=11]
    f=lambda i:sorted(h[i] for h in G)
    if G:
        for nm,i in(('stem',1),('loop',3),('dist',4),('gc',5)):
            v=f(i); print('   ',nm,'q05/25/50/75/95',[v[int(q*len(v))] for q in(.05,.25,.5,.75,.95)])
tr=fa(B+'src/EDTA/database/HelitronScanner.training.set.fa')
heads=[s for n,s in tr if 'head' in n]; tails=[s for n,s in tr if 'tail' in n]
print(len(heads),len(tails)); 
print('head first2',collections.Counter(h[:2] for h in heads).most_common(4)); print('tail last6',collections.Counter(h[-6:] for h in tails).most_common(8))
tt=[re.sub('N+$','',t) for t in tails]
report('HS training tails',[t for t in tt if len(t)>=60 and 'N' not in t[-55:]])
rl=fa(B+'src/EDTA/database/rice7.0.1.liban.Helitron'); S=[s for n,s in rl]
print('rice hel first4',collections.Counter(s[:4] for s in S).most_common(5),'TC %.3f'%(sum(s[:2]=='TC' for s in S)/len(S)))
L=sorted(map(len,S)); print('rice len q',[L[int(q*len(L))] for q in(.05,.25,.5,.75,.95)])
report('rice Helitron lib',[s for s in S if len(s)>100 and set(s[-55:])<=set('ACGT')])
D=[]
for f in glob.glob(B+'dfam/p_*.json'): D+=json.load(open(f))['results']
for sub in('Helitron','Helitron-2','Helentron'):
    X=[r['consensus_sequence'].upper() for r in D if r.get('repeat_type_name')=='RC' and r.get('repeat_subtype_name')==sub]
    if not X: continue
    print('Dfam',sub,len(X))
    def sc(s): return (s[:2]=='TC')+2*bool(re.search('CT[AG][AG]$',s))
    F=[max((sc(s),s),(sc(rc(s)),rc(s)))for s in X]
    print('  both/3only/5only/none',collections.Counter(a for a,_ in F))
    A=[max(bool(re.match('A?TC',s)) + 2*bool(re.search('CT[AG][AG]T?$',s)) for s in (x,rc(x))) for x in X]; print('  allowing A/T flank',collections.Counter(A))
    if len(X)>20: report('  Dfam w/CTRR',[s for a,s in F if a>=2 and len(s)>100 and set(s[-55:])<=set('ACGT')])
