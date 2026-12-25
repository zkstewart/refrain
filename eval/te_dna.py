#!/usr/bin/env python3
"""te_dna.py OUT.fa dfam.fa RepBase_dir: consensi of 1 to 15 kb as "id#class", on which judge_profiles.py judges new
profiles: up to 400 of each common class (more of the two most diverse) and 100 of each other."""
import glob, sys, zlib; from collections import defaultdict
sys.argv, a = ['te_proteins.py', '/dev/null', '0', '/dev/null', '/dev/null', '/dev/null'], sys.argv
sys.path.insert(0, a[0].rsplit('/', 1)[0] or '.')
import contextlib, io
with contextlib.redirect_stdout(io.StringIO()): from te_proteins import RB, canon, fasta
by = defaultdict(list)
for h, s in fasta(a[2]):
    c = canon(h.split()[0].split('#')[1])
    if c: by[c].append((h.split('|')[0], s))
for f in sorted(glob.glob(a[3] + '/*.ref')):
    for h, s in fasta(f):
        t = h.split('\t'); c = RB.get(t[1].strip()) if len(t) > 1 else None
        if c: by[c].append(('RB_' + t[0].split()[0], s))
MANY = {'LTR/Gypsy': 2000, 'LTR/Copia': 1000}
COMMON = ('LTR/Gypsy', 'LTR/Copia', 'LTR/Pao', 'LINE/L1', 'LINE/RTE', 'LINE/CR1', 'LINE/I', 'LINE/I-Jockey', 'LINE/R1', 'DNA/hAT', 'DNA/MULE-MuDR', 'DNA/PIF-Harbinger', 'DNA/CMC-EnSpm', 'DNA/TcMar', 'RC/Helitron')
with open(a[1], 'w') as o:
    for c in sorted(by):
        for k, s in sorted((x for x in by[c] if 1000 <= len(x[1]) <= 15000), key=lambda x: zlib.crc32(x[0].encode()))[:MANY.get(c, 400 if c in COMMON else 100)]:
            o.write(f'>{k.replace("#", "_")}#{c}\n{s}\n')
