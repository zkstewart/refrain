#!/usr/bin/env python3
"""te_proteins.py OUT.fa HOLDOUT(0|1) RepeatPeps.lib dfam.fa RepBase_dir: transposon proteins with class, for extend_profiles.py.

Headers: >id class source species. RepeatPeps.lib as distributed with Dfam 4.0, Dfam curated consensi (from
dfam_fasta.py) and the Repbase archive of dfam.org are all CC0. From consensi the open reading frames of at
least 120 residues are taken. HOLDOUT 1 leaves out every sequence from a genus used for testing."""
import glob, os, re, sys
from collections import Counter
TEST = re.compile(r'Oryza|Drosophila|Citrus|Poncirus|Arabidopsis|Caenorhabditis|Homo sapiens|fruit fly|\brice\b|_(OS|Osa|DM|Dme|D[A-Z][A-Za-z]{1,2}|AT|ATh|CE|HS)(?![A-Za-z])')
B = 'TCAG'; T = 'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'
COD = {a+b+c: T[16*i+4*j+k] for i, a in enumerate(B) for j, b in enumerate(B) for k, c in enumerate(B)}
RC = str.maketrans('ACGTN', 'TGCAN')
# RepeatMasker and Dfam names
RM = [(r'LTR/(Copia|Gypsy|Pao|DIRS|Ngaro|ERV1|ERVK|ERVL)\b', None), (r'LTR/Caulimovirus', 'Pararetrovirus'), (r'LTR/ERV', 'LTR/ERV'), (r'LINE/Penelope|PLE', 'PLE'),
    (r'LINE/(RTE|Proto2)', 'LINE/RTE'), (r'LINE/(CR1|Rex)', 'LINE/CR1'), (r'LINE/(R2|Dong)', 'LINE/R2'), (r'LINE/(L1|L2|I-Jockey|I|R1|Tad1|CRE)\b', None),
    (r'DNA/TcMar', 'DNA/TcMar'), (r'DNA/hAT', 'DNA/hAT'), (r'DNA/PIF', 'DNA/PIF-Harbinger'), (r'DNA/MULE-NOF', None), (r'DNA/MULE', 'DNA/MULE-MuDR'),
    (r'DNA/CMC-(EnSpm|Transib)', None), (r'DNA/CMC', 'DNA/CMC-Chapaev'), (r'DNA/Academ', 'DNA/Academ'), (r'DNA/Kolobok', 'DNA/Kolobok'), (r'DNA/Ginger', 'DNA/Ginger'),
    (r'DNA/Crypton', 'DNA/Crypton'), (r'DNA/PiggyBac', 'DNA/PiggyBac'), (r'DNA/P\b', 'DNA/P'), (r'DNA/(Merlin|Sola-.|Maverick|Dada|Zator|Zisupton|IS3EU)', None), (r'RC/', 'RC/Helitron')]
RB = {'BEL': 'LTR/Pao', 'Mariner/Tc1': 'DNA/TcMar', 'ERV1': 'LTR/ERV1', 'ERV2': 'LTR/ERVK', 'ERV3': 'LTR/ERVL', 'ERV4': 'LTR/ERV', 'MuDR': 'DNA/MULE-MuDR', 'Harbinger': 'DNA/PIF-Harbinger',
    'ISL2EU': 'DNA/PIF-Harbinger', 'Helitron': 'RC/Helitron', 'EnSpm/CACTA': 'DNA/CMC-EnSpm', 'EnSpm': 'DNA/CMC-EnSpm', 'Neptune': 'PLE', 'Penelope/Poseidon': 'PLE', 'Penelope': 'PLE', 'Naiad/Chlamys': 'PLE',
    'Athena': 'PLE', 'Coprina': 'PLE', 'RTE': 'LINE/RTE', 'RTEX': 'LINE/RTE', 'Proto2': 'LINE/RTE', 'piggyBac': 'DNA/PiggyBac', 'Tad1': 'LINE/Tad1', 'Tx1': 'LINE/L1', 'L1': 'LINE/L1', 'L2': 'LINE/L2', 'CR1': 'LINE/CR1',
    'Rex1': 'LINE/CR1', 'Jockey': 'LINE/I-Jockey', 'R1': 'LINE/R1', 'Loa': 'LINE/R1', 'R2': 'LINE/R2', 'R4': 'LINE/R2', 'NeSL': 'LINE/R2', 'Hero': 'LINE/R2', 'CRE': 'LINE/CRE', 'I': 'LINE/I', 'Nimb': 'LINE/I', 'P': 'DNA/P',
    'Polinton': 'DNA/Maverick', 'Transib': 'DNA/CMC-Transib', 'Caulimoviridae': 'Pararetrovirus', 'Sola1': 'DNA/Sola-1', 'Sola2': 'DNA/Sola-2', 'Sola3': 'DNA/Sola-3', 'Merlin': 'DNA/Merlin', 'IS3EU': 'DNA/IS3EU',
    'Zisupton': 'DNA/Zisupton', 'Dada': 'DNA/Dada', 'Zator': 'DNA/Zator', 'Kolobok': 'DNA/Kolobok', 'Academ': 'DNA/Academ', 'Ginger1': 'DNA/Ginger', 'Ginger2/TDD': 'DNA/Ginger', 'Gypsy': 'LTR/Gypsy', 'Copia': 'LTR/Copia', 'hAT': 'DNA/hAT',
    **{f'Crypton{x}': 'DNA/Crypton' for x in ('', 'A', 'F', 'I', 'S', 'V')}}
def canon(c):
    for r, t in RM:
        m = re.match(r, c)
        if m: return t or m.group(0)
def fasta(f):
    n, s = None, []
    for l in open(f, errors='replace'):
        if l[0] == '>':
            if n: yield n, ''.join(s)
            n, s = l[1:].rstrip('\n'), []
        else: s.append(l.strip().upper())
    if n: yield n, ''.join(s)
def orfs(s):
    v = []
    for q in (s, s.translate(RC)[::-1]):
        for f in range(3):
            p = ''.join(COD.get(q[i:i+3], 'X') for i in range(f, len(q) - 2, 3))
            v += [m.group() for m in re.finditer(r'[^*]{120,}', p) if m.group().count('X') < 0.05 * len(m.group())]
    return sorted(v, key=lambda x: -len(x))[:8]
out, hold, peps, dfam, rb = sys.argv[1], sys.argv[2] == '1', *sys.argv[3:6]
n, seen = Counter(), set()
with open(out, 'w') as o:
    def put(i, c, src, sp, p):
        i = f"{src}:{re.sub('[^A-Za-z0-9_.-]', '_', i)}"
        while i in seen: i += "'"
        seen.add(i); n[c, src] += 1; o.write(f'>{i} {c} {src} {sp or "?"}\n{p}\n')
    for h, s in fasta(peps):
        i, c = h.split()[0].split('#'); c = canon(c); m = re.findall(r'\[([^]]*)\]', h)
        s = re.sub('[^A-Z]', '', s.replace('*', 'X').replace('-', ''))
        if c and len(s) >= 60 and not (hold and TEST.search(h.replace('#', ' '))): put(i, c, 'RepeatPeps', m[-1] if m else '', s)
    for h, s in fasta(dfam):
        a, sp = (h.split(None, 1) + [''])[:2]; c = canon(a.split('#')[1])
        if c and not (hold and TEST.search(h)):
            for k, p in enumerate(orfs(s)): put(f"{a.split('|')[0]}.{k}", c, 'Dfam', sp, p)
    for f in sorted(glob.glob(rb + '/*.ref')):
        for h, s in fasta(f):
            t = h.split('\t'); c = RB.get(t[1].strip()) if len(t) > 1 else None; sp = t[2] if len(t) > 2 else ''
            if re.search(r'-N\d', t[0]): continue      # non-autonomous: its reading frames are chance or captured genes
            if c and len(s) >= 400 and not (hold and (TEST.search(sp) or TEST.search(t[0]))):
                for k, p in enumerate(orfs(s)): put(f'{t[0]}.{k}', c, 'Repbase', sp, p)
for c in sorted({k[0] for k in n}): print(c, *(f'{s}:{n[c, s]}' for s in ('RepeatPeps', 'Dfam', 'Repbase')))
