#!/usr/bin/env python3
"""add_profiles.py <profiles.hmm[.gz]> <profiles.tsv> <new.hmm> <new.tsv> <OUT.hmm.gz> <OUT.tsv>: append profiles made
by extend_profiles.py to a packed set (numbers cut to 3 decimals as in pack_profiles.py). All start as scouts."""
import gzip, re, sys
old, otsv, new, ntsv, out, outtsv = sys.argv[1:7]
num = re.compile(r'(\d+\.\d{3})\d+'); T, rows = [], [l.rstrip('\n').split('\t') for l in open(otsv)]
have = {r[0] for r in rows}
for r in (gzip.open if old.endswith('.gz') else open)(old, 'rt').read().split('//\n'):
    if r.strip() and re.search(r'^NAME +(\S+)', r, re.M).group(1) in have: T.append(r + '//\n')
add = [l.rstrip('\n').split('\t') for l in open(ntsv)]
want = {r[0]: r for r in add if r[0] not in have}
for r in open(new).read().split('//\n'):
    m = re.search(r'^NAME +(\S+)', r, re.M)
    if not m or m.group(1) not in want: continue
    head, body = r.split('\nHMM ', 1); w = want.pop(m.group(1))
    T.append('\n'.join(l for l in head.split('\n') if l.split(' ')[0] not in ('COM', 'DATE', 'CKSUM', 'BM', 'SM', 'NC', 'TC', 'GA')) + '\nHMM ' + num.sub(r'\1', body) + '//\n')
    rows.append([*w[:3], w[4] if len(w) > 4 else 'scout', w[3]])
with open(out, 'wb') as f:
    with gzip.GzipFile(filename='', mode='wb', fileobj=f, mtime=0, compresslevel=9) as z: z.write(''.join(T).encode())
open(outtsv, 'w').write('\n'.join('\t'.join(r) for r in rows) + '\n')
print(len(T), 'profiles', sum(int(re.search(r'^LENG +(\d+)', t, re.M).group(1)) for t in T), 'states')
