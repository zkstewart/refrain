#!/usr/bin/env python3
"""judge_profiles.py RAW.tsv PROFILES.tsv SIZES.hmm POOL.tsv OUT.tsv STATES [HOST.tsv CALLED.txt]: choose from the pool of extend_profiles.py.

RAW.tsv is `protein te.dna.fa raw 1e-5 with_pool.hmm.gz 1e6` on the consensi of te_dna.py. Dropped are
profiles of the wrong strand (they lie on the opposite strand of better known domains, or of all others of a
retroelement), those that find other classes, and those with a match in HOST.tsv, `protein raw 1e-3` on the
coding sequences of host genes (cds_fasta.py), outside the genes in CALLED.txt, which the present profiles
already take for transposons. The rest is chosen by what it adds: pieces of 1200 bases,
the size of many library consensi, in which no profile of the order finds anything yet; most per state first."""
import gzip, re, sys
from collections import Counter, defaultdict
raw, tsv, hmm, pool, out, budget = sys.argv[1:6] + [int(sys.argv[6])]
called = set(open(sys.argv[8]).read().split()) if len(sys.argv) > 8 else set()
gene = {f[3] for f in (l.split('\t') for l in open(sys.argv[7])) if f[0] not in called} if len(sys.argv) > 7 else set()
info = {f[0]: f for f in (l.rstrip('\n').split('\t') for l in open(tsv)) if f[0][0] != '#'}
new = {l.split('\t')[0]: l.rstrip('\n').split('\t') for l in open(pool)}
size = {n: int(m) for n, m in re.findall(r'NAME +(\S+)[^/]*?LENG +(\d+)', (gzip.open if hmm.endswith('gz') else open)(hmm, 'rt').read())}
order = lambda c: 'Pararetrovirus' if c == 'Pararetrovirus' else c.split('/')[0]
E = defaultdict(list)
for l in open(raw):
    if l[0] != '#': f = l.split('\t'); E[f[0]].append((int(f[1]), int(f[2]), f[3], float(f[4]), f[5]))
n, opp, ahead, behind, right, near = (Counter() for _ in range(6))
over = lambda x, y: min(x[1], y[1]) - max(x[0], y[0]) >= 0.5 * min(x[1] - x[0], y[1] - y[0])
def strands(good):
    """How often each new profile lies against the strand of the domains in `good`."""
    for c in (n, opp, ahead, behind): c.clear()
    for e, v in E.items():
        old = [x for x in v if x[2] in good and x[3] >= 30]; S = sum(x[3] if x[4] == '+' else -x[3] for x in old); retro = order(e.split('#')[1]) in ('LTR', 'LINE', 'PLE', 'Pararetrovirus')
        for x in v:
            if x[2] not in new: continue
            n[x[2]] += 1; ov = [y for y in old if y[2] != x[2] and over(x, y) and y[3] > 0.5 * x[3]]
            opp[x[2]] += bool(ov) and all(y[4] != x[4] for y in ov)
            if retro and S: (ahead if (S > 0) == (x[4] == '+') else behind)[x[2]] += 1
known = {k for k, f in info.items() if k not in new and f[1] != 'host'}
strands(known); against = {k for k in new if opp[k] > 0.3 * n[k] or behind[k] > ahead[k]}
strands(known | {k for k in new if k not in against and ahead[k] > 3}); against |= {k for k in new if opp[k] > 0.3 * n[k] or behind[k] > ahead[k]}
ids = defaultdict(set)
for e, v in E.items():
    for x in v:
        if x[2] in new: ids[x[2]].add(e)
def exact(k):
    c = info[k][1]; w = [e.split('#')[1] for e in ids[k]]; return sum(order(x) != order(c) if c == order(c) else x != c for x in w) <= max(1, 0.05 * len(w))
ok = {k for k in new if k not in against and k not in gene and len(ids[k]) >= 4 and exact(k)}
print(len(new), 'in the pool,', len(against), 'on the wrong strand,', len(new) - len(ok) - len(against), 'too rare, inexact or found in host genes')
adds, seen, there = defaultdict(set), set(), set()
for e, v in E.items():
    c = e.split('#')[1]
    for s, z, p, b, d in v:
        k = [(e, i) for i in range(s // 1200, (z - 1) // 1200 + 1) if min(z, 1200 * i + 1200) - max(s, 1200 * i) >= 80]
        if p in known and (order(info[p][1]) == order(c) or info[p][1] == 'Retroelement'): seen.update(k)
        elif p in ok: adds[p].update(k)
for p in ok: adds[p] -= seen; there |= adds[p]
print(len(seen), 'pieces known,', len(there), 'more within reach')
done, sel, tot, left = set(), [], 0, set(ok)
while left:
    p = max(sorted(left), key=lambda p: len(adds[p] - done) / (size[p] + 60)); g = adds[p] - done
    left.remove(p)
    if len(g) < 3: continue
    if tot + size[p] > budget: break
    done |= g; tot += size[p]; sel.append(p)
open(out, 'w').write(''.join('\t'.join(new[p]) + '\n' for p in sel))
print(len(sel), 'chosen,', tot, 'states,', len(done), 'pieces;', ', '.join(f'{c} {r}: {k}' for (c, r), k in Counter((info[p][1], info[p][2]) for p in sel).most_common()))
