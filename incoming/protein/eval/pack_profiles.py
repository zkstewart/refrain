#!/usr/bin/env python3
"""pack_profiles.py <Pfam-A.hmm subset> <pfam_te.tsv> <pfam_host.txt> <built.hmm> <built.tsv> <assets dir>

Join Pfam and own profiles into assets/profiles.hmm.gz (numbers cut to 3 decimals, which halves the
file and changes scores by < 0.05 bits) and write the sidecar assets/profiles.tsv."""
import gzip, sys, re
pf, te, host, own, otsv, out = sys.argv[1:7]
info = {}
for l in open(te):
    n, c, r = l.split()[:3]; info[n] = [c, r]
for l in open(host): info[l.strip()] = ['host', 'host']
for l in open(otsv):
    n, c, r, s = l.rstrip('\n').split('\t'); info[n] = [c, r, s]
num = re.compile(r'(\d+\.\d{3})\d+')
T, rows, seen = [], [], set()
for f in (pf, own):
    for rec in open(f).read().split('//\n'):
        m = re.search(r'^NAME +(\S+)', rec, re.M)
        if not m or m.group(1) not in info or m.group(1) in seen: continue
        n = m.group(1); seen.add(n)
        head, body = rec.split('\nHMM ', 1)
        head = '\n'.join(l for l in head.split('\n') if l.split(' ')[0] not in ('COM', 'DATE', 'CKSUM', 'BM', 'SM', 'NC', 'TC', 'GA'))
        T.append(head + '\nHMM ' + num.sub(r'\1', body) + '//\n')
        acc = re.search(r'^ACC +(\S+)', rec, re.M)
        i = info[n]; rows.append('\t'.join([n, i[0], i[1], i[2] if len(i) > 2 else 'Pfam ' + (acc.group(1) if acc else '')]))
with open(f'{out}/profiles.hmm.gz', 'wb') as f:
    with gzip.GzipFile(filename='', mode='wb', fileobj=f, mtime=0, compresslevel=9) as z: z.write(''.join(T).encode())
open(f'{out}/profiles.tsv', 'w').write('#name\tclass\trole\tsource\n' + '\n'.join(rows) + '\n')
print(len(rows), 'profiles', sum(int(re.search(r'^LENG +(\d+)', t, re.M).group(1)) for t in T), 'states')
