#!/usr/bin/env python3
"""soft_mask.py GENOME.fa ANNOTATION.out|.gff3[.gz] OUT.fa.gz [--all]: a genome with the rows of an annotation in lower case,
without simple, low-complexity and tandem repeats (--all: with them). RepeatMasker hides microsatellites whatever its library
is, and gene finders heed that as much as transposons; with these masks the libraries can be compared without it."""
import gzip, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); from gene_models import annotation, fasta; from lock import guard
g, an, out = sys.argv[1:4]; guard([g, an])
if os.path.exists(out): sys.exit(out + " is there already")
R = annotation(an, "--all" in sys.argv); n = low = 0
if not R: sys.exit("no rows")
with open(out + ".part", "wb") as raw, gzip.GzipFile(fileobj=raw, mode="wb", mtime=0, filename="") as o:
    for q, s in fasta(g):
        s = bytearray(s.upper())
        for b, e in R.pop(q, ()): s[b:e] = s[b:e].lower()
        n += len(s); low += sum(map(s.count, b"acgtn")); o.write(b">" + q.encode() + b"\n"); o.writelines(bytes(s[i:i + 80]) + b"\n" for i in range(0, len(s), 80))
if R: os.remove(out + ".part"); sys.exit(f"{len(R)} sequences of the annotation are not in the genome, for instance {min(R)}")
os.replace(out + ".part", out); print(f"{out}: {100 * low / n:.2f} % of {n} bases in lower case")
