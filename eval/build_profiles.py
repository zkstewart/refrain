#!/usr/bin/env python3
"""Build the transposable-element profiles that Pfam lacks or cannot separate.

usage: build_profiles.py <dfam_curated.fa> <citrus.fa> <citrus_class.tsv> <pfam_te.hmm> <outdir> [holdout]
       build_profiles.py <dfam_curated.fa> <RepBase_dir> <profiles.tsv> <pfam_te.hmm> <outdir> core <profiles.hmm>

The Dfam FASTA has headers ">acc|name#class species". Consensi are translated, conserved regions are
located with Pfam (retroelement domains) or as the longest open reading frame (transposases), clustered
within a class, aligned and turned into one profile per cluster. A second round drops sequences that
another class explains much better (mislabelled consensi). With "holdout", Drosophila families and every
second citrus consensus are left out, so that they can serve as test data; with "holdout-all" everything
from the genera of the test genomes.
"core" makes the third set (names ending in ".r<n>"): enzymes of the groups in CORE_MAP, which Dfam hardly knows, from Dfam
and Repbase together, each from at least three genera. In its second round the profiles made before, given with their table, count as rivals.
Needs hmmer, mafft, mmseqs and cd-hit on PATH. THREADS in the environment (default 4) does not change the result."""
import os, re, subprocess as sp, sys, zlib
from collections import defaultdict, Counter
from concurrent.futures import ThreadPoolExecutor

dfam, citrus, ctsv, pfam, out = sys.argv[1:6]
core = sys.argv[6:7] == ['core']; holdout = len(sys.argv) > 6 and not core; strict = sys.argv[6:] == ['holdout-all']; TH = os.environ.get('THREADS', '4')
TEST = re.compile(r'Oryza|Drosophila|Citrus|Arabidopsis|Caenorhabditis|Homo sapiens')
os.makedirs(out, exist_ok=True)
B = 'TCAG'; T = 'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'
COD = {a+b+c: T[16*i+4*j+k] for i, a in enumerate(B) for j, b in enumerate(B) for k, c in enumerate(B)}
RC = str.maketrans('ACGTN', 'TGCAN')
MAP = [(r'LTR/(Copia|Gypsy|Pao|Ngaro)$', None), (r'LTR/Caulimovirus', 'Pararetrovirus'), (r'LTR/DIRS', None),
    (r'LTR/(ERV1|ERVK|ERVL)', None), (r'LTR/ERV', 'LTR/ERV'), (r'LINE/L1', 'LINE/L1'), (r'LINE/L2', 'LINE/L2'), (r'LINE/(CR1|Rex)', 'LINE/CR1'),
    (r'LINE/(RTE|Proto2)', 'LINE/RTE'), (r'LINE/I-Jockey', 'LINE/I-Jockey'), (r'LINE/I$', 'LINE/I'), (r'LINE/R1', 'LINE/R1'), (r'LINE/(R2|Dong)', 'LINE/R2'),
    (r'PLE', 'PLE'), (r'DNA/TcMar', 'DNA/TcMar'), (r'DNA/hAT', 'DNA/hAT'), (r'DNA/PiggyBac', None), (r'DNA/PIF', 'DNA/PIF-Harbinger'),
    (r'DNA/MULE-NOF', None), (r'DNA/MULE', 'DNA/MULE-MuDR'), (r'DNA/CMC-(EnSpm|Transib)', None), (r'DNA/CMC', 'DNA/CMC-Chapaev'), (r'DNA/Merlin', None),
    (r'DNA/P$', None), (r'DNA/Sola-.', None), (r'DNA/Academ', 'DNA/Academ'), (r'DNA/Kolobok', 'DNA/Kolobok'), (r'DNA/(Maverick|Dada|Zator|Zisupton|IS3EU)', None),
    (r'DNA/Ginger', 'DNA/Ginger'), (r'DNA/Crypton', 'DNA/Crypton'), (r'RC/', 'RC/Helitron')]
# groups named wrongly for want of profiles of their enzymes, by the names of Dfam and of Repbase
CORE_MAP = [(r'(LINE/)?Tad1$', 'LINE/Tad1'), (r'LINE/(R2|Dong)|(R2|R4|NeSL|Hero)$', 'LINE/R2'), (r'DNA/Ginger|Ginger[12](/TDD)?$', 'DNA/Ginger')]
if core: MAP = CORE_MAP
def canon(c):
    for r, t in MAP:
        m = re.match(r, c)
        if m: return t or m.group(0)
def fasta(f):
    n, s = None, []
    for l in open(f):
        if l[0] == '>':
            if n: yield n, ''.join(s)
            n, s = l[1:].strip(), []
        else: s.append(l.strip().upper())
    if n: yield n, ''.join(s)
def orfs(s, lo):
    for q, st in ((s, '+'), (s.translate(RC)[::-1], '-')):
        for f in range(3):
            p = ''.join(COD.get(q[i:i+3], 'X') for i in range(f, len(q) - 2, 3))
            for m in re.finditer(r'[^*]+', p):
                if m.end() - m.start() >= lo and m.group().count('X') < 0.05 * len(m.group()): yield st, m.group()
def run(*c, **k): return sp.run(c, check=True, stdout=sp.DEVNULL, stderr=sp.DEVNULL, **k)

# 1. open reading frames with class labels
cls, src, O, genus = {}, {}, {}, {}
def add(name, c, s, source, lo=120):
    v = sorted(orfs(s, lo), key=lambda x: -len(x[1]))[:6]
    for i, (_, p) in enumerate(v):
        k = f'{name}.{i}'; O[k] = p; cls[k] = c; src[k] = source
for n, s in fasta(dfam):
    h, sp_ = n.split(None, 1) if ' ' in n else (n, '')
    ac, c = h.split('|')[0], canon(h.split('#')[1])
    if c is None or (holdout and 'Drosophila' in sp_) or (strict and TEST.search(sp_)): continue
    add(ac, c, s, 'Dfam'); genus[ac] = sp_.split(' ')[0]
if core:
    import glob
    for g in sorted(glob.glob(citrus + '/*.ref')):
        for n, s in fasta(g):
            h = n.split('\t'); c = canon(h[1].strip()) if len(h) > 1 else None
            # no non-autonomous elements, named -N<n>: their reading frames are chance or captured genes
            if c and not re.search(r'-N\d', h[0]): i = 'Repbase:' + re.sub('[^A-Za-z0-9_.-]', '_', h[0]); add(i, c, s, 'Repbase'); genus[i] = (h[2:] + ['?'])[0].split(' ')[0]
    citrus = '/dev/null'
cc = {} if core else dict(l.split('\t')[:2] for l in open(ctsv).read().split('\n') if '\t' in l)
CM = {'LTR/Copia': 'LTR/Copia', 'LTR/Gypsy': 'LTR/Gypsy', 'LINE/Unknown': 'LINE', 'DNA/MULE-MuDR': 'DNA/MULE-MuDR', 'DNA/hAT': 'DNA/hAT', 'DNA/CMC-EnSpm': 'DNA/CMC-EnSpm',
    'DNA/PIF-Harbinger': 'DNA/PIF-Harbinger', 'DNA/TcMar': 'DNA/TcMar', 'RC/Helitron': 'RC/Helitron', 'Other/EVE': 'Pararetrovirus'}
for i, (n, s) in enumerate(fasta(citrus)):
    c = CM.get(cc.get(n.split()[0]))
    if c and not strict and not (holdout and zlib.crc32(n.encode()) & 1): add(n.split()[0], c, s, 'Citrus')
with open(f'{out}/orf.fa', 'w') as f:
    for k, p in O.items(): f.write(f'>{k}\n{p}\n')
sys.stdout.reconfigure(line_buffering=True)
print(len(O), 'ORFs', Counter(cls.values()).most_common())

# 2. regions: retroelement domains found with Pfam seeds, with flanks that carry class signal
ROLE = {'RVT_1': ('RT', 25, 45), 'RVT_2': ('RT', 10, 10), 'rve': ('INT', 60, 60), 'Retrotrans_gag': ('GAG', 30, 30), 'Retrotran_gag_2': ('GAG', 30, 20),
    'RT_RNaseH': ('RH', 5, 15), 'RT_RNaseH_2': ('RH', 5, 40), 'RNase_H': ('RH', 5, 5), 'RVT_3': ('RH', 10, 5), 'MP': ('MP', 20, 20), 'Exo_endo_phos_2': ('EN', 100, 10),
    'Exo_endo_phos': ('EN', 5, 5), 'Peptidase_A17': ('RT-RH', 0, 0), 'DUF1759': ('GAG', 10, 10), 'Phage_integrase': ('YR', 20, 20), 'Transposase_22': ('ORF1', 0, 0)}
if not os.path.exists(f'{out}/orf.dom'): run('hmmsearch', '--cpu', TH, '-E', '1e-2', '--domE', '1e-2', '--domtblout', f'{out}/orf.dom', pfam, f'{out}/orf.fa')
hits = defaultdict(list)
for l in open(f'{out}/orf.dom'):
    if l[0] != '#':
        f = l.split(); hits[f[0]].append((f[3], float(f[13]), int(f[19]) - 1, int(f[20]), float(f[12])))
seg = defaultdict(dict)                    # (class, role) -> name -> sequence
RETRO = lambda c: c.split('/')[0] in ('LTR', 'LINE', 'PLE', 'Pararetrovirus')
for k, p in O.items():
    c = cls[k]
    if not RETRO(c): continue
    used = set()
    for name, bits, s, e, ev in sorted(hits[k], key=lambda h: -h[1]):
        r = ROLE.get(name)
        if not r or r[0] in used or bits < 15: continue
        if (r[0] == 'RT') and e - s < 80: continue
        used.add(r[0])
        seg[c, r[0]][k] = p[max(0, s - r[1]):e + r[2]]
# transposases and others: the longest frame of a consensus; it must be long to be trusted
first = {}
for k in O:
    c = cls[k]
    if RETRO(c) and c not in ('LTR/DIRS', 'LTR/Ngaro'): continue
    if RETRO(c): continue
    b = k.rsplit('.', 1)[0]; first.setdefault(b, []).append(k)
for b, ks in first.items():
    for j, k in enumerate(ks[:3 if cls[ks[0]] in ('DNA/Maverick', 'RC/Helitron') else 1]):
        if len(O[k]) >= (180 if j == 0 else 200):
            role = {'DNA/Maverick': 'ORF', 'RC/Helitron': 'HEL', 'DNA/Crypton': 'YR'}.get(cls[k], 'TPase')
            seg[cls[k], role][k] = O[k]
# the RNase H of the R2 group is close to that of host genes and to the second one of plant Gypsy elements (Pfam RVT_3)
if core: seg.pop(('LINE/R2', 'RH'), None)
for k in sorted(seg): print(*k, len(seg[k]))

# 3. cluster, align, build
def cluster(tag, S, ident):
    d = f'{out}/work/{tag}'; os.makedirs(d, exist_ok=True)
    with open(f'{d}/in.fa', 'w') as f:
        for k, s in S.items(): f.write(f'>{k}\n{s}\n')
    run('cd-hit', '-i', f'{d}/in.fa', '-o', f'{d}/nr.fa', '-c', '0.9', '-d', '0', '-T', '1')
    run('mmseqs', 'easy-cluster', f'{d}/nr.fa', f'{d}/c', f'{d}/tmp', '--min-seq-id', str(ident), '-c', '0.5', '--cov-mode', '0', '-s', '7.5', '-e', '1e-4', '--cluster-reassign', '1', '--threads', '1')
    g = defaultdict(list)
    for l in open(f'{d}/c_cluster.tsv'):
        a, b = l.split(); g[a].append(b)
    return d, sorted(g.values(), key=lambda v: (-len(v), v[0]))
def build(tag, d, i, names, S):
    name = f"{tag}.{'r' if core else ''}{i+1}"
    names = sorted(names)[:: max(1, len(names) // 150)]
    with open(f'{d}/{i}.fa', 'w') as f:
        for k in names: f.write(f'>{k}\n{S[k]}\n')
    if len(names) > 1:
        a = sp.run(['mafft', '--auto', '--amino', '--anysymbol', '--thread', '1', f'{d}/{i}.fa'], check=True, capture_output=True, text=True).stdout
        open(f'{d}/{i}.afa', 'w').write(a)
        A = [s for _, s in fasta(f'{d}/{i}.afa')]
        # cut ragged ends: start and stop where half of the sequences are present
        occ = [sum(s[x] != '-' for s in A) for x in range(len(A[0]))]
        ok = [x for x, o in enumerate(occ) if o >= 0.5 * len(A)]
        if len(ok) < 40: return None
        # long proteins: keep the best conserved stretch of at most CORE well-occupied columns
        a, z = 0, len(ok)
        if z > CORE:
            v = [max(Counter(s[x] for s in A if s[x] != '-').values()) / len(A) for x in ok]
            run_, best_ = sum(v[:CORE]), (sum(v[:CORE]), 0)
            for j in range(CORE, z):
                run_ += v[j] - v[j - CORE]
                if run_ > best_[0] + 1e-9: best_ = (run_, j - CORE + 1)
            a, z = best_[1], best_[1] + CORE
        A = [(n, s[ok[a]:ok[z - 1] + 1]) for n, s in fasta(f'{d}/{i}.afa')]
        A = [(n, s) for n, s in A if len(s.replace('-', '')) > 0.3 * (z - a)]
        with open(f'{d}/{i}.afa', 'w') as f:
            for n, s in A: f.write(f'>{n}\n{s}\n')
        run('hmmbuild', '--amino', '--cpu', '1', '--symfrac', '0.6', '-n', name, f'{d}/{i}.hmm', f'{d}/{i}.afa')
    else:
        open(f'{d}/{i}.fa', 'w').write(f'>{names[0]}\n{S[names[0]][:600]}\n')
        run('hmmbuild', '--amino', '--cpu', '1', '--singlemx', '-n', name, f'{d}/{i}.hmm', f'{d}/{i}.fa')
    t = open(f'{d}/{i}.hmm').read()
    open(f'{d}/{i}.hmm', 'w').write(re.sub(r'^NAME .*', f'NAME  {name}', t, count=1, flags=re.M))
    return name, f'{d}/{i}.hmm', names
IDENT = {'RT': 0.35, 'TPase': 0.25, 'HEL': 0.3, 'ORF': 0.25, 'YR': 0.25}
KEEP = {'RT': 7, 'TPase': 8, 'HEL': 6, 'ORF': 6, 'INT': 5, 'GAG': 6, 'EN': 2, 'RT-RH': 1, 'ORF1': 3}
CORE = 350
def rnd(seg, tagdir):
    R = []
    def one(key):
        c, role = key; S = seg[key]; tag = f"{role}.{c.replace('/', '_')}"
        d, g = cluster(f'{tagdir}/{tag}', S, IDENT.get(role, 0.3))
        rare = len(g) and sum(map(len, g)) < 12
        if core: g = [v for v in g if len({genus[k.rsplit('.', 1)[0]] for k in v}) >= 3]        # else a profile may be nothing but one family
        g = [v for v in g if len(v) >= (1 if rare and not core else 3)][:KEEP.get(role, 4)]
        return [(key, len(v), *b) for i, v in enumerate(g) if (b := build(tag, d, i, v, S))]
    with ThreadPoolExecutor(int(TH)) as ex:
        for r in ex.map(one, sorted(seg)): R += r
    with open(f'{out}/{tagdir}.hmm', 'w') as f:
        for r in R: f.write(open(r[3]).read())
    return R
R = rnd({k: v for k, v in seg.items() if k[0] != 'LINE'}, 'r1')
def scan(hmm, fa, tab):
    run('hmmsearch', '--cpu', TH, '-E', '1e-10', '--tblout', tab, hmm, fa)
    best = defaultdict(dict)
    for l in open(tab):
        if l[0] != '#':
            f = l.split(); best[f[0]].setdefault(f[2], float(f[5]))
    return best
allseg = {(k, r): s for (c, r), S in seg.items() for k, s in S.items()}
with open(f'{out}/seg.fa', 'w') as f:
    for (k, r), s in allseg.items(): f.write(f'>{r}|{k}\n{s}\n')
pc = {r[2]: r[0] for r in R}
if core:                                   # classes of an order as a whole are no rivals
    before = {f[0]: (f[1], f[2]) for f in (l.rstrip('\n').split('\t') for l in open(ctsv)) if '/' in f[1]}; pc.update(before)
    with open(f'{out}/r1.hmm', 'a') as f:
        for r in open(sys.argv[7]).read().split('//\n'):
            if (m := re.search(r'^NAME +(\S+)', r, re.M)) and m.group(1) in before: f.write(r + '//\n')
best = scan(f'{out}/r1.hmm', f'{out}/seg.fa', f'{out}/r1.tbl')
seg2, moved = defaultdict(dict), Counter()
for (c, r), S in seg.items():
    for k, s in S.items():
        b = {}
        for p, x in best.get(f'{r}|{k}', {}).items():
            if pc[p][1] == r or r not in ('RT', 'INT', 'RH'): b[pc[p][0]] = max(b.get(pc[p][0], 0), x)
        top = max(b, key=b.get) if b else None
        if c == 'LINE':                    # citrus LINEs carry no superfamily: take it from Dfam
            if top and top.startswith('LINE') and b[top] > 60: seg2[top, r][k] = s
        elif top and top != c and b[top] > b.get(c, 0) + 20: moved[c, top, r] += 1
        else: seg2[c, r][k] = s
print('dropped as mislabelled:', moved.most_common(30))
R = rnd(seg2, 'final')
with open(f'{out}/final.tsv', 'w') as f:
    for (c, role), n, name, _, names in R: f.write(f"{name}\t{c}\t{role}\t{n} consensi: {'+'.join(sorted({src[k] for k in names}))}\n")
print(len(R), 'profiles')
