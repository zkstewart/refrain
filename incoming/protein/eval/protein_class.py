#!/usr/bin/env python3
"""Confusion table for `protein <lib.fa> seqs`: protein_class.py <out.tsv> <rice|citrus|dfam|hash> [classes.tsv] [keep.txt]

Truth comes from the sequence names (`name#class`), or for citrus from the class table."""
import sys, re
from collections import Counter, defaultdict
f, kind = sys.argv[1:3]
tab = dict(l.split('\t')[:2] for l in open(sys.argv[3]).read().split('\n') if '\t' in l) if len(sys.argv) > 3 and sys.argv[3] != '-' else {}
keep = set(open(sys.argv[4]).read().split()) if len(sys.argv) > 4 else None
R = [(r'Copia', 'Copia'), (r'ERTBV|EVE|Caulimo|Pararetro', 'Pararetro'), (r'Pao|BEL', 'Pao'), (r'DIRS|Ngaro', 'DIRS'), (r'ERV', 'ERV'), (r'Gypsy', 'Gypsy'), (r'LINE', 'LINE'), (r'SINE', 'SINE'), (r'PLE', 'PLE'),
    (r'MULE|MuDR|Mutator', 'MULE'), (r'CMC-Transib|Transib', 'Transib'), (r'CACT|EnSpm', 'CACTA'), (r'hAT', 'hAT'), (r'PILE|POLE|PIF|Harbinger|Tourist', 'PIF'), (r'MLE|TcMar|Tc1|Mariner|Stow', 'TcMar'),
    (r'Heli|RC/', 'Helitron'), (r'PiggyBac', 'PiggyBac'), (r'DNA/P$|P-elem', 'P'), (r'Maverick', 'Maverick'), (r'Crypton', 'Crypton'), (r'Merlin', 'Merlin')]
def short(c):
    for r, s in R:
        if re.search(r, c): return s
    return c
T, n, hit, ok = defaultdict(Counter), Counter(), Counter(), Counter(); bad = []
for l in open(f):
    if not l.startswith('#class'): continue
    _, name, ln, c, conf, why = l.rstrip('\n').split('\t')
    b = name.split('#')[0]
    if keep is not None and b not in keep: continue
    t = tab.get(b) if kind == 'citrus' else name.split('#')[1] if '#' in name else 'na'
    if t is None: continue
    auto = '' if kind != 'rice' else (' auto' if 'DNAauto' in t else ' non' if 'DNAnona' in t else '')
    ts, cs = short(t) + auto, short(c)
    n[ts] += 1; T[ts][cs] += 1
    if c != '-':
        hit[ts] += 1
        if cs == ts.split()[0] or (ts[:4] == 'LTR/' and cs in ('Copia', 'Gypsy')): ok[ts] += 1
        elif float(conf) > 0.5: bad.append((float(conf), b, t, c, ln, why[:230]))
print(f"{'truth':16}{'n':>5}{'called':>8}{'right':>7}{'precision':>10}  wrong calls")
for t in sorted(n, key=lambda t: -n[t]):
    w = ' '.join(f'{c}:{k}' for c, k in T[t].most_common() if c not in ('-', t.split()[0]))
    print(f"{t:16}{n[t]:5}{hit[t]/n[t]:8.2f}{ok[t]:7}{ok[t]/max(1,hit[t]):10.3f}  {w}")
print('total', sum(n.values()), 'called', sum(hit.values()), 'right', sum(ok.values()), f"{sum(ok.values())/max(1,sum(hit.values())):.4f}")
for b in sorted(bad, reverse=True)[:int(40)]: print(*b, sep='\t')
