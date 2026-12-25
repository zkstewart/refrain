#!/usr/bin/env python3
"""holdout_profiles.py te_proteins.fa CHOSEN.tsv OUT.hmm OUT.tsv WORKDIR CAND.tsv...: the chosen profiles of
extend_profiles.py (its cand.tsv files list their members) once more, without the sequences from genera used for
testing (TEST in te_proteins.py), to measure how far results rest on them. With fewer than four others a
profile is dropped."""
import contextlib, io, os, sys
from concurrent.futures import ThreadPoolExecutor
sys.path.insert(0, __file__.rsplit('/', 1)[0]); from profile_tools import build, fasta
te, chosen, ohmm, otsv, work, *cand = sys.argv[1:]
sys.argv = ['te_proteins.py', '/dev/null', '0', '/dev/null', '/dev/null', '/dev/null']
with contextlib.redirect_stdout(io.StringIO()): from te_proteins import TEST
seq, bad = {}, set()
for h, s in fasta(te):
    i = h.split()[0]; seq[i] = s
    if TEST.search(h): bad.add(i)
member = {f[0]: f[5].split() for c in cand for f in (l.rstrip('\n').split('\t') for l in open(c))}
os.makedirs(work, exist_ok=True)
def part(k): i, r = k.rsplit('/', 1); a, b = map(int, r.split('-')); return seq[i][a:b]
def one(row):
    v = [k for k in member[row[0]] if k.split('/')[0] not in bad]
    return len(v) >= 4 and build(row[0], {k: part(k) for k in v}, f'{work}/{row[0]}')
rows = [l.rstrip('\n').split('\t') for l in open(chosen)]
with ThreadPoolExecutor(4) as ex: ok = list(ex.map(one, rows))
rows = [r for r, k in zip(rows, ok) if k]
open(ohmm, 'w').write(''.join(open(f'{work}/{r[0]}.hmm').read() for r in rows))
open(otsv, 'w').write(''.join('\t'.join(r) + '\n' for r in rows))
print(len(ok), 'profiles,', len(rows), 'without test genera;', sum(k.split('/')[0] in bad for r in rows for k in member[r[0]]), 'sequences left out')
