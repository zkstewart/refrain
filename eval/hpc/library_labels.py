#!/usr/bin/env python3
"""library_labels.py LIB.fa RepeatPeps.lib OUT.tsv [THREADS]: check the class names of a curated library, before any tool is scored on them.

Published libraries hold entries named by a program, and some contradict their own proteins or a curated entry with the same
sequence in the same library. No annotation of any tool is looked at. Two rules, compared by the groups of annot.py:
1. The proteins decide. diamond blastx against RepeatPeps (RepeatMasker's own set): if the best protein of another group has at least
   100 bits and more than twice those of the best protein of the own group, the entry takes the class of that protein; so does an Unknown one.
   They must cover a third of the entry: a transposase inside a long LTR element is that of an insertion, and the name is right.
2. Entries without such a protein that are the same as another one (80 % identity over 80 % of both, at least 80 bases; a short
   element inside a long one is not the same)
   take its class where that one has proof by protein; otherwise, if the two are of different orders, nobody knows, and
   both become Unknown, so that no tool gains or loses by their name.
Writes name, class for all entries (for --class-map) and, as further columns, the old class and the reason where it changed.
Needs diamond, blastn and makeblastdb on PATH."""
import collections, os, subprocess as sp, sys, tempfile
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from annot import ORDER, group

def order(c):
    return ORDER[group(c)]
def same(a, b):
    """whether two classes do not contradict each other: equal groups, or one of them says no more than the order"""
    a, b = group(a), group(b)
    return a == b or ORDER[a] == ORDER[b] and ("/other" in a or "/other" in b)
def judge(label, hits, share={}):
    """class of an entry by its proteins (class: bits, and class: share of the entry they cover), or None if they do not decide"""
    if not hits: return None
    best = max(sorted(hits), key=lambda c: hits[c])
    own = max((b for c, b in hits.items() if same(c, label)), default=0)
    if own * 2 >= hits[best]: return label
    return best if hits[best] >= 100 and share.get(best, 1) >= 1 / 3 else None
def relatives(label, proof, pairs):
    """classes of all entries after rule 2; pairs are (query, subject) with the same sequence"""
    new = dict(label); new.update(proof); why = {}
    for q, s in sorted(pairs):
        if q in proof: continue
        if s in proof:
            if not same(label[q], proof[s]): new[q] = proof[s]; why[q] = "same as " + s
        elif q not in why and "Unknown" not in (order(label[q]), order(label[s])) and order(label[q]) != order(label[s]):
            new[q] = "Unknown"; why[q] = f"same as {s}, which is {label[s]}"
            new[s] = "Unknown"; why[s] = f"same as {q}, which is {label[q]}"
    return new, why

def main():
    lib, pep, out = sys.argv[1:4]; th = sys.argv[4] if len(sys.argv) > 4 else "4"
    label = dict(l[1:].split()[0].split("#", 1) for l in open(lib) if l[0] == ">")
    with tempfile.TemporaryDirectory(dir=os.path.dirname(os.path.abspath(out))) as t:
        run = lambda *a: sp.run(a, check=True, stdout=sp.PIPE, text=True).stdout.splitlines()
        run("diamond", "makedb", "--in", pep, "-d", t + "/p", "--quiet"); run("makeblastdb", "-in", lib, "-dbtype", "nucl", "-out", t + "/n")
        P = collections.defaultdict(lambda: collections.defaultdict(float)); at = collections.defaultdict(list); size = {}
        for l in run("diamond", "blastx", "-q", lib, "-d", t + "/p", "-e", "1e-10", "-p", th, "-k0", "--sensitive", "--quiet", "--outfmt", "6", "qseqid", "sseqid", "bitscore", "qstart", "qend", "qlen"):
            q, s, b, x, y, n = l.split("\t"); q, c = q.split("#")[0], s.split("#", 1)[1].split()[0]
            if group(c) != "Unknown": P[q][c] = max(P[q][c], float(b)); at[q, group(c)].append((min(int(x), int(y)), max(int(x), int(y)))); size[q] = int(n)
        C = collections.defaultdict(list)
        for l in run("blastn", "-task", "blastn", "-query", lib, "-db", t + "/n", "-evalue", "1e-10", "-num_threads", th, "-perc_identity", "80", "-outfmt", "6 qseqid sseqid qstart qend length qlen slen"):
            q, s, a, b, n, m, k = l.split("\t")
            if q != s and int(n) >= 80 and int(m) >= .8 * int(k): C[q.split("#")[0], s.split("#")[0], int(m)].append((int(a), int(b)))
    def covered(v):
        p = n = 0
        for a, b in sorted(v): n += max(0, b - max(a - 1, p)); p = max(p, b)
        return n
    half = {(q, s) for (q, s, m), v in C.items() if covered(v) >= .8 * m}; pairs = [(q, s) for q, s in half if (s, q) in half]
    proof = {q: c for q in label if (c := judge(label[q], P.get(q), {c: covered(at[q, group(c)]) / size[q] for c in P.get(q, ())}))}
    new, why = relatives(label, proof, pairs)
    n = collections.Counter()
    with open(out, "w") as o:
        for q, c in label.items():
            w = why.get(q) or f"proteins of {proof[q]}" if new[q] != c else ""
            o.write("\t".join([q, new[q]] + ([c, w] if w else [])) + "\n")
            if w: n[c, new[q]] += 1
    print(f"{len(label)} entries, {len(proof)} with proteins, {sum(n.values())} renamed:", ", ".join(f"{a} > {b} {k}" for (a, b), k in n.most_common(12)))
if __name__ == "__main__": main()
