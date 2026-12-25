#!/usr/bin/env python3
"""choose_scouts.py <raw.tsv> <profiles.tsv> <profiles.hmm.gz>: mark own profiles as scout or member (in place).

<raw.tsv> is `protein <consensi.fa> raw 1e-5` with all profiles as scouts. Members are only tried where
a scout of the same role has a hit, which saves the filter on them. Pfam profiles are always scouts; own
ones are added, best gain per state first, until every place that any profile finds has a scout."""
import sys, gzip, re
from collections import defaultdict
raw, tsv, hmm = sys.argv[1:4]
rows = [l.rstrip('\n').split('\t') for l in open(tsv) if l[0] != '#']
info = {r[0]: r for r in rows}
size = {}
for l in gzip.open(hmm, 'rt'):
    if l.startswith('NAME'): n = l.split()[1]
    elif l.startswith('LENG'): size[n] = int(l.split()[1])
own = {r[0] for r in rows if not r[-1].startswith('Pfam')}
hit = defaultdict(set)          # profile -> places it finds
best = defaultdict(float)
for l in open(raw):
    if l[0] == '#': continue
    f = l.rstrip('\n').split('\t')
    role = info[f[3]][2]
    if role == 'host': continue
    for b in range(int(f[1]) // 300, int(f[2]) // 300 + 1):
        k = (f[0], role, f[5], b); best[k] = max(best[k], float(f[4])); hit[f[3]].add(k)
want = {k for k, b in best.items() if b >= 35}
left = set(want)
for n in info:
    if n not in own: left -= hit[n]
print(len(want), 'places,', len(left), 'not found by Pfam')
# profiles of one or two consensi are too unlike the rest to rely on relatives
scouts = {n for n in own if int(info[n][-1].split()[0]) < 3}
for n in scouts: left -= hit[n]
while left:
    n = max(sorted(own - scouts), key=lambda n: len(hit[n] & left) / size[n])
    g = hit[n] & left
    if len(g) < 2: break
    left -= g; scouts.add(n)
# a kind of element without any scout would never be seen
for c in {(info[n][1], info[n][2]) for n in own}:
    v = [n for n in info if (info[n][1], info[n][2]) == c]
    if not any(n not in own or n in scouts for n in v): scouts.add(max(v, key=lambda n: (len(hit[n]), n)))
print(len(scouts), 'own scouts of', len(own), sum(size[n] for n in scouts), 'of', sum(size[n] for n in own), 'states;', len(left), 'places left')
with open(tsv, 'w') as o:
    o.write('#name\tclass\trole\tuse\tsource\n')
    for r in rows: o.write('\t'.join([*r[:3], 'member' if r[0] in own - scouts and r[2] in {info[s][2] for s in info if s not in own or s in scouts} else 'scout', r[-1]]) + '\n')
