import re,collections,sys
d=collections.defaultdict(collections.Counter); ex=collections.defaultdict(list); n=collections.Counter()
for rec in open('/home/stewarz2/anaconda3/envs/repeats/share/RepeatMasker/Libraries/RMRBMeta.embl',errors='replace').read().split('\n//\n'):
    t=re.search(r'Type: (\S+)',rec); s=re.search(r'SubType: (\S*)',rec)
    if not t or t[1] not in('DNA','RC'): continue
    k=t[1]+'/'+(s[1] if s else ''); n[k]+=1
    r=re.sub(r'\nCC\s+',' ',rec)
    m=re.search(r'Description: (.*)',r)
    if m:
        for x in re.findall(r'([^;,.()]{0,25}TSD[^;.()]{0,25})',m[1]): d[k][x.strip()]+=1
for k in sorted(n,key=lambda k:-n[k]):
    print(k,n[k],d[k].most_common(9))
