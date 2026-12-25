#!/usr/bin/env python3
"""Build profiles for the parts of transposon proteins that the present profiles do not find.

usage: extend_profiles.py te_proteins.fa profiles.hmm profiles.tsv host.fa OUTDIR [THREADS] [STATES] [curated]

te_proteins.fa comes from te_proteins.py, host.fa holds ordinary proteins (Swiss-Prot without transposons).
1. Proteins of one class are reduced at 50 % identity (at most CAP of them, all of RepeatPeps) and searched with the present profiles; stretches of
   at least 80 residues that no profile of their order covers are orphans.
2. Orphans of one class are clustered at 25 % identity. Clusters of five or more sequences from at least three
   genera (related consensi of one genome share more than proteins) are aligned and turned into profiles of their best conserved, well occupied columns.
3. Each candidate is searched against all proteins. It must find proteins of its own class (or, for a class
   too close to others, its order, which then becomes its label) in at least 95 % of cases (one exception is allowed), and no host
   protein on its own; those that explain most orphans per state form the pool from which judge_profiles.py
   chooses (open reading frames can lie on the wrong strand, which only DNA can tell).
With "curated" (a second round, with the first one's choice among the present profiles) only the proteins of
RepeatPeps are looked at, all of them, and each cluster of orphans, however small, recruits its homologues
from all of te_proteins.fa; this reaches lineages that the sample of the first round misses.
The role is read from the place in the protein: before the polymerase it is GAG or ORF1, behind it ENV.
Needs hmmer, mafft and mmseqs on PATH."""
import os, re, sys, zlib
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
te, hmm, tsv, host, out = sys.argv[1:6]; TH = sys.argv[6] if len(sys.argv) > 6 else '4'; BUDGET = int(sys.argv[7]) if len(sys.argv) > 7 else 300_000; CURATED = 'curated' in sys.argv
os.makedirs(out, exist_ok=True)
sys.path.insert(0, __file__.rsplit('/', 1)[0]); from profile_tools import build, fasta, run
ALL = defaultdict(list)
if CURATED:
    for h, s in fasta(te): ALL[h.split()[1]].append((h, s))
CAP = 2000 if CURATED else 6000
order = lambda c: 'Pararetrovirus' if c == 'Pararetrovirus' else c.split('/')[0]
log = lambda *a: print(*a, flush=True)

# 1. non-redundant proteins, and what the present profiles see in them
cls, elem, genus = {}, {}, {}
def member(h):
    i, c = h.split()[:2]; cls[i] = c; elem[i] = element(i); genus[i] = h.split()[3] if len(h.split()) > 3 else '?'
    return i
def element(i):
    e = i.split(':', 1)[1].rstrip("'"); e = re.sub(r'\.\d$', '', e); return re.sub(r'(-I|_I|_LTR|_gagpol|_gag|_pol|_env|_tp|_pro|_p\d|_\dp|_orf\d?|_int)*$', '', e, flags=re.I).upper()
if not os.path.exists(f'{out}/nr.fa'):
    by = defaultdict(list)
    for h, s in fasta(te): by[h.split()[1]].append((h, s))
    with open(f'{out}/nr.fa', 'w') as o:
        if CURATED:
            for v in by.values():
                o.write(''.join(f'>{h}\n{s}\n' for h, s in v if h.startswith('RepeatPeps'))); v[:] = [x for x in v if not x[0].startswith('RepeatPeps')]
        for c, v in sorted(by.items()):
            t = f'{out}/x'; open(t + '.fa', 'w').write(''.join(f'>{h}\n{s}\n' for h, s in v))
            run('mmseqs', 'easy-linclust', t + '.fa', t, t + '.tmp', '--min-seq-id', '0.5', '-c', '0.8', '--cov-mode', '1', '--threads', TH)
            v = sorted(fasta(t + '_rep_seq.fasta'), key=lambda x: (not x[0].startswith('RepeatPeps'), zlib.crc32(x[0].encode())))
            o.write(''.join(f'>{h}\n{s}\n' for h, s in v[:max(CAP, sum(h.startswith('RepeatPeps') for h, _ in v))])); run('rm', '-rf', *(t + e for e in ('.fa', '.tmp', '_rep_seq.fasta', '_all_seqs.fasta', '_cluster.tsv')))
P = {member(h): s for h, s in fasta(f'{out}/nr.fa')}
log(len(P), 'proteins', Counter(cls.values()).most_common())
info = {l.split('\t')[0]: l.rstrip('\n').split('\t')[1:3] for l in open(tsv) if l[0] != '#'}
te_only = [r for r in open(hmm).read().split('//\n') if (m := re.search(r'^NAME +(\S+)', r, re.M)) and info[m.group(1)][0] != 'host']
open(f'{out}/te.hmm', 'w').write('//\n'.join(te_only + ['']))
def search(h, fa, tab, e='1e-5'):
    if not os.path.exists(tab): run('hmmsearch', '--cpu', TH, '--noali', '-E', e, '--domE', e, '-Z', '50000', '--domZ', '50000', '--domtblout', tab + '.part', '-o', '/dev/null', h, fa); os.rename(tab + '.part', tab)
    for l in open(tab):
        if l[0] != '#': f = l.split(); yield f[0], f[3], float(f[13]), int(f[19]) - 1, int(f[20])
seen = defaultdict(list)
for i, p, b, s, e in search(f'{out}/te.hmm', f'{out}/nr.fa', f'{out}/nr.dom'):
    c, r = info[p]
    if c != 'host': seen[i].append((s, e, r, c, b))
orphan, where = defaultdict(dict), {}
CORE = {'RT', 'INT', 'RH', 'EN', 'PROT', 'RT-RH', 'INT-N', 'INT-C', 'RT-C'}
for i, s in P.items():
    if CURATED and not i.startswith('RepeatPeps'): continue
    o = order(cls[i]); n = len(s); cov = bytearray(n); hs = seen[i]
    for a, b, r, c, _ in hs:
        if order(c) in (o, 'Retroelement', 'Ambiguous') or c == 'Retroelement' and o in ('LTR', 'LINE', 'PLE', 'Pararetrovirus'): cov[a:b] = b'\1' * (b - a)
    core = [(a, b) for a, b, r, c, _ in hs if r in CORE]; j = 0
    for m in re.finditer(rb'\0{80,}', bytes(cov)):
        a, b = m.start(), m.end(); k = f'{i}/{a}-{b}'
        if s[a:b].count('X') > 0.1 * (b - a): continue
        orphan[cls[i]][k] = s[a:b]
        nm = i.lower(); where[k] = 'N' if core and b <= min(x[0] for x in core) + 20 else 'C' if core and a >= max(x[1] for x in core) - 20 else 'M' if core else 'gag' if '_gag' in nm else 'env' if '_env' in nm else '?'
log('orphans', {c: len(v) for c, v in orphan.items()})

# 2. clusters and profiles
RETRO = ('LTR', 'LINE', 'PLE', 'Pararetrovirus')
def recruit(c, d, g):
    """Add up to 80 homologues from all proteins of the class to each cluster."""
    if not os.path.exists(d + '/r.m8'):
        open(d + '/q.fa', 'w').write(''.join(f'>{k}\n{orphan[c][k]}\n' for k in sorted(g)))
        open(d + '/t.fa', 'w').write(''.join(f'>{h.split()[0]}\n{s}\n' for h, s in ALL[c]))
        run('mmseqs', 'easy-search', d + '/q.fa', d + '/t.fa', d + '/r.m8', d + '/tmp', '-e', '1e-5', '-s', '6', '-c', '0.6', '--cov-mode', '2', '--max-seqs', '400', '--threads', TH, '--format-output', 'query,target,tstart,tend,bits')
        run('rm', '-rf', d + '/tmp', d + '/q.fa', d + '/t.fa')
    seq = {h.split()[0]: s for h, s in ALL[c]}; kin = {h.split()[0]: h.split()[3] if len(h.split()) > 3 else '?' for h, _ in ALL[c]}; hit = defaultdict(list)
    for l in open(d + '/r.m8'):
        q, t, a, b, x = l.split(); hit[q].append((-float(x), t, int(a) - 1, int(b)))
    for q, v in hit.items():
        used = {elem[k.split('/')[0]] for k in g[q]}
        for x, t, a, b in sorted(v):
            e = element(t)
            if e in used or len(g[q]) >= 80: continue
            used.add(e); k = f'{t}/{a}-{b}'; elem[t] = e; genus[t] = kin[t]; orphan[c][k] = seq[t][a:b]; where.setdefault(k, where[q]); g[q].append(k)
def cluster(c):
    d = f"{out}/{c.replace('/', '_')}"; os.makedirs(d, exist_ok=True)
    if not os.path.exists(d + '/c_cluster.tsv'):
        open(d + '/in.fa', 'w').write(''.join(f'>{k}\n{s}\n' for k, s in orphan[c].items()))
        run('mmseqs', 'easy-cluster', d + '/in.fa', d + '/c', d + '/tmp', '--min-seq-id', '0.25', '-c', '0.5', '--cov-mode', '0', '-s', '7', '-e', '1e-4', '--cluster-reassign', '1', '--threads', TH)
        run('rm', '-rf', d + '/tmp', d + '/c_all_seqs.fasta', d + '/c_rep_seq.fasta')
    g = defaultdict(list)
    for l in open(d + '/c_cluster.tsv'): a, b = l.split(); g[a].append(b)
    if CURATED: recruit(c, d, g)
    return [v for v in sorted(g.values(), key=lambda v: (-len(v), v[0])) if len(v) >= 5 and len({elem[k.split('/')[0]] for k in v}) >= 3 and len({genus[k.split('/')[0]] for k in v}) >= 3]
def role(c, v):
    w = Counter(where[k] for k in v); w.pop('?', None); t = w.most_common(1)[0][0] if w else '?'; o = order(c)
    if o not in RETRO: return 'HEL' if o == 'RC' else 'ORF' if c == 'DNA/Maverick' else 'ORF2'
    return {'N': 'GAG' if o == 'LTR' else 'ORF1' if o == 'LINE' else 'ORF', 'gag': 'GAG', 'C': 'ENV' if o == 'LTR' else 'ORF3', 'env': 'ENV'}.get(t, 'ORF')
def one(job):
    c, j, v = job; name = f"{role(c, v)}.{c.replace('/', '_')}.{'c' if CURATED else 'x'}{j + 1}"
    v = sorted(v)[::max(1, len(v) // 100)]
    return build(name, {k: orphan[c][k] for k in v}, f"{out}/{c.replace('/', '_')}/{j}") and (name, c, name.split('.')[0], len(v), f"{out}/{c.replace('/', '_')}/{j}.hmm", ' '.join(v))
if not os.path.exists(f'{out}/cand.tsv'):
    jobs = [(c, j, v) for c in sorted(orphan) for j, v in enumerate(cluster(c))]; log(len(jobs), 'clusters')
    with ThreadPoolExecutor(int(TH)) as ex: R = [r for r in ex.map(one, jobs) if r]
    with open(f'{out}/cand.hmm', 'w') as f:
        for r in R: f.write(open(r[4]).read())
    open(f'{out}/cand.tsv', 'w').write(''.join('\t'.join(map(str, r)) + '\n' for r in R))
R = [l.rstrip('\n').split('\t') for l in open(f'{out}/cand.tsv')]
source = {r[0]: '+'.join(sorted({k.split(':')[0] for k in r[5].split()})) for r in R}; R = [r[:5] for r in R]
size = dict(re.findall(r'NAME +(\S+)[\s\S]*?LENG +(\d+)', open(f'{out}/cand.hmm').read()))

# 3. judge and choose
hits = defaultdict(list)
for i, p, b, s, e in search(f'{out}/cand.hmm', f'{out}/nr.fa', f'{out}/cand.dom'): hits[p].append((i, b, s, e))
free = {}                                       # orphan residues of each protein
for c in orphan:
    for k in orphan[c]: i, r = k.rsplit('/', 1); free.setdefault(i, []).append([int(x) for x in r.split('-')])
keep, drop = [], Counter()
for name, c, r, n, f in R:
    h = {i for i, *_ in hits[name]}; own = {elem[i] for i in h if cls[i] == c}; near = {elem[i] for i in h if order(cls[i]) == order(c)}; al = {elem[i] for i in h}
    if len(al) < 3: drop['few'] += 1; continue
    ok = lambda v: len(al) - len(v) <= max(1, 0.05 * len(al)) and len(v) >= 4     # consensi hold foreign insertions, too
    lab = c if ok(own) else order(c) if ok(near) else None
    if not lab: drop['mixed'] += 1; log('mixed', name, n, Counter(cls[i] for i in h).most_common(4)); continue
    keep.append((name, lab, r, n, f))
log(len(R), 'candidates', len(keep), 'specific', dict(drop))
# proteins in which nothing is found yet need a profile most
known = {i: any(order(c) == order(cls[i]) or c == 'Retroelement' for _, _, _, c, _ in seen[i]) for i in P}
worth = lambda g: sum(0.25 if k[3] else 1 for k in g)
spots = {}
for name, *_ in keep:
    v = set()
    for i, b, s, e in hits[name]:
        for a, z in free.get(i, []):
            if min(e, z) - max(s, a) >= 40: v.add((elem[i], cls[i], (max(s, a) + min(e, z)) // 2 // 150, known[i]))
    spots[name] = v
def choose(cand, budget):
    """Greedy cover of the orphans, most new ones per state first."""
    done, sel, tot, left = set(), [], 0, {k[0]: k for k in cand}
    while left:
        n = max(sorted(left), key=lambda n: worth(spots[n] - done) / (int(size[n]) + 60)); g = spots[n] - done
        k = left.pop(n)
        if worth(g) < 3: continue
        if tot + int(size[n]) > budget: break
        done |= g; tot += int(size[n]); sel.append(k + (len(g),))
    return sel
sel = choose(keep, BUDGET)
open(f'{out}/sel.hmm', 'w').write(''.join(open(r[4]).read() for r in sel))
# a host protein that one of the present profiles explains better does no harm
had = defaultdict(list)
for i, p, b, s, e in search(hmm, host, f'{out}/had.dom', '1e-3'): had[i].append((b, s, e))
bad = Counter(p for i, p, b, s, e in search(f'{out}/sel.hmm', host, f'{out}/host.dom', '1e-3') if not any(x >= b and min(e, z) - max(s, a) >= 0.5 * min(e - s, z - a) for x, a, z in had[i]))
for r in sel:
    if bad[r[0]]: log('host hit', r[0], r[3], bad[r[0]], 'TE', len(spots[r[0]]))
sel = [r for r in sel if not bad[r[0]]]
open(f'{out}/pool.hmm', 'w').write(''.join(open(r[4]).read() for r in sel))
with open(f'{out}/pool.tsv', 'w') as f:
    for name, lab, r, n, _, g in sel: f.write(f'{name}\t{lab}\t{r}\t{n} orphans: {source[name]}\n')
log(len(sel), 'profiles in the pool', sum(int(size[r[0]]) for r in sel), 'states', Counter((r[1], r[2]) for r in sel).most_common())
