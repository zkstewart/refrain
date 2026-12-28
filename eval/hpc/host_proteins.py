#!/usr/bin/env python3
"""host_proteins.py TAXDUMP_DIR SPROT.fasta.gz eukaryotes > OUT.fa          proteins of eukaryotes
   host_proteins.py TAXDUMP_DIR IN.fa [HITS.tsv|-] [no-genus|no-order SPECIES] > OUT.fa
The second form leaves out proteins named in the first column of HITS.tsv, and those of the genus or order of SPECIES."""
import gzip, os, re, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); from taxa import *
d, src, *a = sys.argv[1:]
f = gzip.open(src, "rt") if src.endswith(".gz") else open(src)
ox = lambda h: int(re.search(r" OX=(\d+)", h)[1])
n = [0, 0, 0]
if a == ["eukaryotes"]:
    t = Taxa(d); bad = lambda h: 0 if 2759 in t.line(ox(h)) else 1
else:
    hits = set() if a[0] == "-" else {l.split("\t")[0] for l in open(a[0])}; out = None
    if len(a) > 1:
        t = Taxa(d, [a[2]]); v = t.find(a[2]); r = a[1][3:]; out = {t.at(i, r) for i in v} - {None}
        if len(out) != 1: sys.exit(f"{a[2]}: no single {r}")
        out = out.pop(); print(f"without {r} {t.sci[out]}", file=sys.stderr)
    bad = lambda h: 2 if h.split()[0] in hits else 1 if out and t.at(ox(h), a[1][3:]) == out else 0
for h, s in fasta(f):
    k = bad(h); n[k] += 1
    if not k: sys.stdout.write(f">{h}\n{s}")
print(f"{n[0]} proteins kept, {n[1]} left out by species, {n[2]} as transposons", file=sys.stderr)
if not n[0]: sys.exit("nothing left")
