import re,collections,sys
exec(open('/tmp/claude-1000/-home-stewarz2-research-repeat-prediction/d8081c66-85c0-40a5-8458-9f7cf2ed55fb/scratchpad/dna/an.py').read().split("g=collections.defaultdict")[0].split("D=[]")[0])
src=open('/tmp/claude-1000/-home-stewarz2-research-repeat-prediction/d8081c66-85c0-40a5-8458-9f7cf2ed55fb/scratchpad/dna/an.py').read()
exec("import collections,re\n"+src[src.index("rc=lambda"):src.index("g=collections")]); exec(src[src.index("IU="):src.index("def rep")])
B='/tmp/claude-1000/-home-stewarz2-research-repeat-prediction/d8081c66-85c0-40a5-8458-9f7cf2ed55fb/scratchpad/dna/src/'
def fa(p):
    n=None
    for l in open(p):
        if l[0]=='>':
            if n: yield n,''.join(s).upper()
            n=l[1:].strip();s=[]
        else: s.append(l.strip())
    yield n,''.join(s).upper()
g=collections.defaultdict(list)
for n,s in fa(B+'EDTA/database/rice7.0.1.liban.TIR'):
    m=re.search(r'#(\S+)',n); g['rice '+m[1]].append(s)
for n,s in fa(B+'EDTA/database/maizeTE11082026'):
    m=re.search(r'#((DNA|MITE)/DT\S+)',n)
    if m: g['maize '+m[1]].append(s)
for n,s in fa(B+'EDTA/database/athrep.updated.nonredun.fasta'):
    m=re.search(r'#(DNA/\S+)',n)
    if m: g['ath '+m[1]].append(s)
for k,S in sorted(g.items(),key=lambda x:x[0]):
    if len(S)<3: continue
    L=[len(s) for s in S]; T=[tir(s)[0] for s in S]; t2=[t for t in T if t]
    w=[s for s,t in zip(S,T) if t]
    print(f"{k} n={len(S)} len05/50/95={q(L,.05)}/{q(L,.5)}/{q(L,.95)} TIR%={len(t2)/len(T):.2f} TIRlen05/25/50/75/95={[q(t2,p) for p in(.05,.25,.5,.75,.95)] if t2 else None} 5'={cons(w)} rc3'={cons([rc(s[-12:]) for s in w])} top={collections.Counter(s[:4] for s in w).most_common(5)}")
