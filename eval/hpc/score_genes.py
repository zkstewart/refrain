#!/usr/bin/env python3
"""score_genes.py KEY OUT NAME=PREDICTION.gtf ... [--genome F --genes F --groups DIR --hmm TE.hmm] [--threads N] [--common] [--boot 2000]

Genes predicted on differently masked genomes, against the reference genes of groups 1 to 3 (gene_groups.py). Coding parts only.
  gene        found if the coding structure of any of its transcripts is predicted exactly
  exon        exact coding exons, of all transcripts
  base        coding bases on the right strand
Sensitivity is over the genes of groups 1 to 3. Precision is over the predictions that can be judged: those that share no coding base
with a gene of group 4, whose models are doubtful, and none with one of group 5, unless they are right for a gene of groups 1 to 3.
Two kinds of wrong genes are counted: "transposon", predictions outside groups 1 to 3 whose protein has a core domain of a transposon
(profiles of gene_db.py) or that lie on a gene of group 5, and "other", which match no reference gene at all and may be real.
Transposons count as wrong in "precision_all" and "f1_all", which are the figures to compare masks by. Differences between two predictions are paired over reference genes, with
bootstrap intervals over gene families. Writes OUT.scores.tsv, OUT.pairs.tsv, OUT.genes.tsv, and OUT.NAME.stats by gffcompare as a
check, on the same genes with CDS taken for exons. --common: only the sequences that carry predictions in all files (partial runs)."""
import argparse, collections, itertools, os, shutil, subprocess, sys, tempfile
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from gene_models import Fasta, Gene, core_domains, gene_file, match, transcripts
p = argparse.ArgumentParser(); p.add_argument("key"); p.add_argument("out"); p.add_argument("pred", nargs="+"); [p.add_argument("--" + x) for x in ("genome", "genes", "groups", "hmm")]; p.add_argument("--threads", type=int, default=4); p.add_argument("--common", action="store_true"); p.add_argument("--boot", type=int, default=2000)
a = p.parse_args(); W = os.environ.get("W", "."); K = a.key
if os.path.exists(a.out + ".scores.tsv"): sys.exit(a.out + ".scores.tsv is there already")
fa = Fasta(a.genome or f"{W}/genomes/{K}/{K}.fa"); d = a.groups or f"{W}/genes/{K}"; hmm = a.hmm or f"{W}/genes/db/te.hmm"
def chains(path):
    """{gene: (sequence, strand, {coding structure})}"""
    tx, _ = transcripts(path); new, _ = match(tx, fa); R = {}
    for (t, _), (q, s, v, g) in tx.items():
        q = new.get(q, q)
        if q in fa: R.setdefault((g, q, s), set()).add(tuple((b, e) for b, e, _ in v))
    return R
table = [l.rstrip("\n").split("\t") for l in open(f"{d}/{K}.genes.tsv")]; h = {x: i for i, x in enumerate(table[0])}; table = table[1:]
P = [(x.split("=", 1)[0], chains(x.split("=", 1)[1])) for x in a.pred]
use = set(fa.len)
if a.common: use = set.intersection(*({q for _, q, _ in r} for _, r in P))
strange = {r[h["sequence"]] for r in table} - set(fa.len)
if strange: sys.exit(f"{len(strange)} sequences of the gene table are not in the genome, for instance {min(strange)}")
if len({n for n, _ in P}) < len(P): sys.exit("two predictions have the same name")
ref = chains(a.genes or gene_file(W, K)); G = []                                           # (id, group, family, sequence, strand, chains)
for r in table:
    q, s = r[h["sequence"]], r[h["strand"]]; b, e = int(r[h["start"]]), int(r[h["end"]])
    c = {x for x in ref.get((r[h["gene"]].split("@")[0], q, s), ref.get((r[h["gene"]], q, s), ())) if x[0][0] < e and x[-1][1] > b}
    if q in use: G.append((r[h["gene"]], r[h["group"]], r[h["family"]], q, s, c))
host = [g for g in G if g[1] in "123"]; print(f"{K}: {len(host)} genes of groups 1 to 3 on {len({g[3] for g in host})} sequences")
if not host or any(not g[5] for g in G): sys.exit("genes of the table are not in the gene file")
hc, hx, hb = collections.defaultdict(list), set(), {}                                                      # structures, exons, painted bases
MARK = {"4": 4, "5": 8}
def paint(A, q, s, c, v):
    if (q, s) not in A: A[q, s] = np.zeros(fa.len[q], np.uint8)
    for b, e in c: A[q, s][b:e] |= v
B = {}
for i, (g, k, f, q, s, cs) in enumerate(G):
    for c in cs:
        paint(B, q, s, c, MARK.get(k, 1))
        if k in "123": hc[q, s, c].append(i); hx.update((q, s, *x) for x in c)
gi = {i: j for j, i in enumerate(i for i, g in enumerate(G) if g[1] in "123")}; found = np.zeros((len(P), len(host)), bool); rows, tmp = [], tempfile.mkdtemp(dir=os.path.dirname(os.path.abspath(a.out)))
def f1(s, p): return 2 * s * p / (s + p) if s + p else 0.0
extra = np.zeros((len(P), 3)); L = [["genome", "mask", "group", "genes", "gene_sn", "gene_pr", "gene_f1", "precision_all", "f1_all", "exon_sn", "exon_pr", "exon_f1", "base_sn", "base_pr", "predicted", "judged", "right", "transposon", "other", "single_exon_other"]]
def gtf(path, sets):
    with open(path, "w") as o:
        for n, (q, s, cs) in enumerate(sets):
            for m, c in enumerate(sorted(cs)):
                o.write(f'{q}\tx\ttranscript\t{c[0][0] + 1}\t{c[-1][1]}\t.\t{s}\t.\ttranscript_id "g{n}.{m}"; gene_id "g{n}";\n'); o.writelines(f'{q}\tx\texon\t{b + 1}\t{e}\t.\t{s}\t.\ttranscript_id "g{n}.{m}"; gene_id "g{n}";\n' for b, e in c)
try:
    gtf(tmp + "/ref.gtf", [(q, s, cs) for _, _, _, q, s, cs in host])
    for m, (name, R) in enumerate(P):
        R = {k: v for k, v in R.items() if k[1] in use}; Q = {}; right = judged = te = other = single = 0; px = set(); ask = []; ok = {}
        for (g, q, s), cs in sorted(R.items()):
            hit = [i for c in cs for i in hc.get((q, s, c), ())]
            for i in hit: found[m, gi[i]] = True
            on = 0
            for c in cs:
                if (q, s) in B:
                    for b, e in c: on |= int(np.bitwise_or.reduce(B[q, s][b:e])) if e > b else 0
            ok[g, q, s] = (bool(hit), on)
            if not on & 1: ask.append((g, q, s))
        with open(tmp + "/p.fa", "w") as o:
            for n, k in enumerate(ask):
                x = Gene(); x.seq, x.strand, x.cds, x.phase = k[1], k[2], list(max(R[k], key=lambda c: (sum(e - b for b, e in c), c))), 0; o.write(f">{n}\n{x.protein(fa).rstrip('*').replace('*', 'X') or 'X'}\n")
        core = {ask[int(n)] for n in core_domains(tmp + "/p.fa", hmm, a.threads, tmp)} if ask else set()
        for k, cs in R.items():
            hit, on = ok[k]; is_te = k in core or on & 8 and not on & 1
            if is_te: te += 1
            elif on == 0: other += 1; single += max(len(c) for c in cs) == 1
            if is_te or on & 12 and not hit: continue
            judged += 1; right += hit
            for c in cs: px.update((k[1], k[2], *x) for x in c); paint(Q, k[1], k[2], c, 1)
        both = nr = 0
        for k, x in B.items(): nr += int(((x & 1) > 0).sum()); both += int(((x & 1) & Q[k]).sum()) if k in Q else 0
        # doubtful sequence is no test of precision
        np_ = sum(int(((x > 0) & (~((B[k] & 12) > 0) | ((B[k] & 1) > 0))).sum()) if k in B else int(x.sum()) for k, x in Q.items())
        for grp in ("1", "2", "3", "123"):
            sel = np.array([g[1] in grp for g in host]); n = int(sel.sum()); sn = found[m, sel].mean() if n else 0
            r = [K, name, grp, n, f"{100 * sn:.2f}"]
            if grp == "123":
                pr = right / max(1, judged); pa = right / max(1, judged + te); xs, xp = len(px & hx) / len(hx), len(px & hx) / max(1, len(px)); r += [f"{100 * v:.2f}" for v in (pr, f1(sn, pr), pa, f1(sn, pa), xs, xp, f1(xs, xp), both / nr, both / max(1, np_))] + [len(R), judged, right, te, other, single]
            else: r += ["-"] * 15
            L.append(r)
        extra[m] = judged, te, right
        gtf(tmp + "/q.gtf", [(k[1], k[2], cs) for k, cs in sorted(R.items())])
        if shutil.which("gffcompare"): subprocess.run(["gffcompare", "-r", "ref.gtf", "-o", "c", "q.gtf"], cwd=tmp, check=True, stderr=subprocess.DEVNULL); shutil.copy(tmp + "/c.stats", f"{a.out}.{name}.stats")
finally: shutil.rmtree(tmp)
D = [["genome", "mask_a", "mask_b", "group", "gene_sn_a_minus_b", "lo", "hi", "found_only_a", "found_only_b", "families"]]; rng = np.random.default_rng(1)
for grp in ("1", "2", "3", "123"):
    sel = np.array([g[1] in grp for g in host])
    if not sel.any(): continue
    u, c = np.unique([g[2] for g, x in zip(host, sel) if x], return_inverse=True); n = np.bincount(c); w = np.concatenate([rng.multinomial(len(u), np.full(len(u), 1 / len(u)), 100) for _ in range(max(1, a.boot // 100))])
    for i, j in itertools.combinations(range(len(P)), 2):
        x, y = found[i, sel], found[j, sel]; v = np.bincount(c, x.astype(float) - y); r = 100 * (w @ v) / (w @ n); lo, hi = np.percentile(r, [2.5, 97.5])
        D.append([K, P[i][0], P[j][0], grp, f"{100 * v.sum() / n.sum():.3f}", f"{lo:.3f}", f"{hi:.3f}", int((x & ~y).sum()), int((y & ~x).sum()), len(u)])
with open(a.out + ".genes.tsv", "w") as o:
    print("gene", "group", "family", *(x[0] for x in P), sep="\t", file=o)
    for j, g in enumerate(host): print(*g[:3], *map(int, found[:, j]), sep="\t", file=o)
for x, T in (("pairs", D), ("scores", L)):
    with open(f"{a.out}.{x}.tsv.part", "w") as o: o.writelines("\t".join(map(str, r)) + "\n" for r in T)
    os.replace(f"{a.out}.{x}.tsv.part", f"{a.out}.{x}.tsv"); wd = [max(len(str(r[i])) for r in T) for i in range(len(T[0]))]; print()
    for r in T: print("  ".join(str(c).rjust(w) for c, w in zip(r, wd)))
