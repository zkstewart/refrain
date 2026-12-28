#!/usr/bin/env python3
"""score_genes.py KEY OUT NAME=PREDICTION.gtf ... [--genome F --genes F --groups DIR --hmm TE.hmm] [--threads N] [--common] [--boot 2000]
score_genes.py KEY OUT --qualify [PREDICT_DIR]

Genes predicted on differently masked genomes, against the reference genes of groups 1 to 3 (gene_groups.py). Coding parts only.
  gene        found if the coding structure of any of its transcripts is predicted exactly
  exon        exact coding exons, of all transcripts
  base        coding bases on the right strand
Sensitivity is over the genes of groups 1 to 3. Precision is over the predictions that can be judged: those that share no coding base
with a gene of group 4, whose models are doubtful, and none with one of group 5, unless they are right for a gene of groups 1 to 3.
Two kinds of wrong genes are counted: "transposon", predictions outside groups 1 to 3 whose protein has a core domain of a transposon
(profiles of gene_db.py) or that lie on a gene of group 5, but not those on a gene that is in group 4 because it may be a tamed transposon;
and "other", which match no reference gene at all and may be real.
Transposons count as wrong in "precision_all" and "f1_all", which are the figures to compare masks by. Differences between two predictions
are paired: gene sensitivity over reference genes, with 95 % bootstrap intervals over gene families, because a family is hidden together;
and gene sensitivity, precision_all and f1_all over blocks of the genome, because a wrong gene has no family, and neighbours share their
fate. Blocks are 1 Mb long in small genomes, too: shorter ones cut tandem arrays, whose genes are hidden together, and the intervals get
too narrow. They hold the genes whose middle lies in them; a right prediction goes with its reference gene.

--qualify tells whether a genome is fit for this measure at all, from the predictions "none" on the unmasked genome (default folder
$W/genes/KEY/predict) and from nothing else: it qualifies if none.gtf, made without hints, has at least half of the coding exons of groups 1 to 3
exactly, those of the longest transcript of each gene: AUGUSTUS predicts one transcript per gene, so counting all would set a higher bar
for genomes whose annotation lists many. Without hints, because the question is whether the borrowed parameters fit the genome: protein hints would carry even
parameters that do not, and what the mask does would then be measured on the hints. A genome that passes without them can be scored
both ways; the figure with hints is printed beside it. OUT.qualifies.tsv keeps the answer.

Writes OUT.scores.tsv, OUT.pairs.tsv, OUT.genes.tsv, and OUT.NAME.stats by gffcompare as a check, on the same genes with CDS taken for exons. --common: only the sequences that carry predictions in all files (partial runs).
A prediction of predict.sh that carries another name here than its mask, or that was made from a part of the genome, is refused."""
import argparse, collections, itertools, os, re, shutil, subprocess, sys, tempfile
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from gene_models import Fasta, Gene, core_domains, gene_file, match, over_blocks, transcripts; from lock import guard
p = argparse.ArgumentParser(); p.add_argument("key"); p.add_argument("out"); p.add_argument("pred", nargs="*"); p.add_argument("--qualify", nargs="?", const=""); [p.add_argument("--" + x) for x in ("genome", "genes", "groups", "hmm")]; p.add_argument("--threads", type=int, default=4); p.add_argument("--common", action="store_true"); p.add_argument("--boot", type=int, default=2000)
a = p.parse_args(); W = os.environ.get("W", "."); K = a.key
if a.qualify is not None:
    if a.pred: sys.exit("--qualify looks at the unmasked genome only")
    n = a.qualify or f"{W}/genes/{K}/predict"; a.pred = [f"{x}={n}/{x}.gtf" for x in ("none", "none.hints") if x == "none" or os.path.exists(f"{n}/{x}.gtf")]
    for x in a.pred:
        l = open(x.split("=", 1)[1]).readline()
        if not l.startswith(f"# {K} none ") or " 0.00 % in lower case" not in l: sys.exit(f"{x}: not made by predict.sh from the unmasked genome: {l.strip()}")
if not a.pred: sys.exit("no predictions")
guard([x.split("=", 1)[1] for x in a.pred], K, [x.split("=", 1)[0] for x in a.pred])
if os.path.exists(a.out + ".scores.tsv"): sys.exit(a.out + ".scores.tsv is there already")
os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)
fa = Fasta(a.genome or f"{W}/genomes/{K}/{K}.fa"); kinds = set()
for x in a.pred:                          # predict.sh writes what it saw into the first line; files of another origin have none
    x, f = x.split("=", 1); m = re.match(r"# (\S+) (\S+) (ab|hints), .*? (\d+) bases, ", open(f).readline())
    if not m and a.qualify is not None: sys.exit(f"{f} does not say of how many bases it was made")
    if not m: print(f"# {f} does not say what it was made from"); continue
    if m[1] != K or x not in (m[2], f"{m[2]}.{m[3]}"): sys.exit(f"{f} is called {x} here, but was made from {m[1]} with mask {m[2]} ({m[3]})")
    if not a.common and int(m[4]) != sum(fa.len.values()): sys.exit(f"{f} was made from {m[4]} of {sum(fa.len.values())} bases: --common for a part of the genome")
    kinds.add(m[3])
if len(kinds) > 1 and a.qualify is None: sys.exit("predictions with and without hints must not be mixed")
d = a.groups or f"{W}/genes/{K}"; hmm = a.hmm or f"{W}/genes/db/te.hmm"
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
MARK = {"4": 4, "5": 8}; TAMED = {r[h["gene"]] for r in table if r[h["group"]] == "4" and "why" in h and r[h["why"]] in ("transposon gene without a near copy", "resembles a tamed transposon")}
def paint(A, q, s, c, v):
    if (q, s) not in A: A[q, s] = np.zeros(fa.len[q], np.uint8)
    for b, e in c: A[q, s][b:e] |= v
B = {}
for i, (g, k, f, q, s, cs) in enumerate(G):
    for c in cs:
        paint(B, q, s, c, MARK.get(k, 1) | 16 * (g in TAMED))
        if k in "123": hc[q, s, c].append(i); hx.update((q, s, *x) for x in c)
size = max(1, min(10 ** 6, sum(fa.len[q] for q in {g[3] for g in G}) // 10)); block = {}                          # blocks of the genome
def at(q, b, e): return block.setdefault((q, (b + (e - b) // 2) // size), len(block))
home = [at(g[3], min(c[0][0] for c in g[5]), max(c[-1][1] for c in g[5])) for g in host]; where = []                  # block, judged, transposon, right: per mask
gi = {i: j for j, i in enumerate(i for i, g in enumerate(G) if g[1] in "123")}; found = np.zeros((len(P), len(host)), bool); rows, tmp = [], tempfile.mkdtemp(dir=os.path.dirname(os.path.abspath(a.out)))
if a.qualify is not None:      # exons of the longest transcript of each gene, from which the groups were made
    lx = {(q, s, int(b), int(e)) for q, b, e, _, k, s in (l.rstrip("\n").split("\t") for l in open(f"{d}/{K}.groups.bed")) if k in "123" and q in use}; long_sn = {}
def f1(s, p): return 2 * s * p / (s + p) if s + p else 0.0
L = [["genome", "mask", "group", "genes", "gene_sn", "gene_pr", "gene_f1", "precision_all", "f1_all", "exon_sn", "exon_pr", "exon_f1", "base_sn", "base_pr", "predicted", "judged", "right", "transposon", "other", "single_exon_other"]]
def gtf(path, sets):
    with open(path, "w") as o:
        for n, (q, s, cs) in enumerate(sets):
            for m, c in enumerate(sorted(cs)):
                o.write(f'{q}\tx\ttranscript\t{c[0][0] + 1}\t{c[-1][1]}\t.\t{s}\t.\ttranscript_id "g{n}.{m}"; gene_id "g{n}";\n'); o.writelines(f'{q}\tx\texon\t{b + 1}\t{e}\t.\t{s}\t.\ttranscript_id "g{n}.{m}"; gene_id "g{n}";\n' for b, e in c)
try:
    gtf(tmp + "/ref.gtf", [(q, s, cs) for _, _, _, q, s, cs in host])
    for m, (name, R) in enumerate(P):
        R = {k: v for k, v in R.items() if k[1] in use}; Q = {}; where.append([]); right = judged = te = other = single = 0; px = set(); ask = []; ok = {}
        for (g, q, s), cs in sorted(R.items()):
            hit = [i for c in cs for i in hc.get((q, s, c), ())]
            for i in hit: found[m, gi[i]] = True
            on = 0
            for c in cs:
                if (q, s) in B:
                    for b, e in c: on |= int(np.bitwise_or.reduce(B[q, s][b:e])) if e > b else 0
            ok[g, q, s] = (1 + min(gi[i] for i in hit) if hit else 0, on)      # which reference gene, from 1
            if not on & 1: ask.append((g, q, s))
        with open(tmp + "/p.fa", "w") as o:
            for n, k in enumerate(ask):
                x = Gene(); x.seq, x.strand, x.cds, x.phase = k[1], k[2], list(max(R[k], key=lambda c: (sum(e - b for b, e in c), c))), 0; o.write(f">{n}\n{x.protein(fa).rstrip('*').replace('*', 'X') or 'X'}\n")
        core = {ask[int(n)] for n in core_domains(tmp + "/p.fa", hmm, a.threads, tmp)} if ask else set()
        for k, cs in R.items():
            hit, on = ok[k]; is_te = k in core and not on & 16 or on & 8 and not on & 1
            if is_te: te += 1
            elif on == 0: other += 1; single += max(len(c) for c in cs) == 1
            to = home[hit - 1] if hit else at(k[1], min(c[0][0] for c in cs), max(c[-1][1] for c in cs))
            if is_te or on & 12 and not hit:
                if is_te: where[m].append((to, 0, 1, 0))
                continue
            judged += 1; right += bool(hit); where[m].append((to, 1, 0, bool(hit)))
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
        if a.qualify is not None: long_sn[name] = f"{100 * len(px & lx) / len(lx):.2f}"
        gtf(tmp + "/q.gtf", [(k[1], k[2], cs) for k, cs in sorted(R.items())])
        if shutil.which("gffcompare"): subprocess.run(["gffcompare", "-r", "ref.gtf", "-o", "c", "q.gtf"], cwd=tmp, check=True, stderr=subprocess.DEVNULL); shutil.copy(tmp + "/c.stats", f"{a.out}.{name}.stats")
finally: shutil.rmtree(tmp)
D = [["genome", "mask_a", "mask_b", "group", "measure", "a", "b", "a_minus_b", "lo", "hi", "resampled", "units", "found_only_a", "found_only_b"]]; rng = np.random.default_rng(1)
for grp in ("1", "2", "3", "123"):
    sel = np.array([g[1] in grp for g in host])
    if not sel.any(): continue
    u, c = np.unique([g[2] for g, x in zip(host, sel) if x], return_inverse=True); n = np.bincount(c); w = np.concatenate([rng.multinomial(len(u), np.full(len(u), 1 / len(u)), 100) for _ in range(max(1, a.boot // 100))])
    for i, j in itertools.combinations(range(len(P)), 2):
        x, y = found[i, sel], found[j, sel]; v = np.bincount(c, x.astype(float) - y); r = 100 * (w @ v) / (w @ n); lo, hi = np.percentile(r, [2.5, 97.5])
        D.append([K, P[i][0], P[j][0], grp, "gene_sn", f"{100 * x.mean():.2f}", f"{100 * y.mean():.2f}", f"{100 * v.sum() / n.sum():.3f}", f"{lo:.3f}", f"{hi:.3f}", "families", len(u), int((x & ~y).sum()), int((y & ~x).sum())])
N = len(block); X = np.zeros((len(P), 4, N))
for m, v in enumerate(where):
    v = np.array(v, float).reshape(-1, 4); b = v[:, 0].astype(int); X[m] = [np.bincount(home, found[m], N), *(np.bincount(b, v[:, i], N) for i in (1, 2, 3))]
if N < 20: print(f"# only {N} blocks: intervals over blocks are too narrow")
for i, j, what, x, y, lo, hi in over_blocks(np.bincount(home, minlength=N), X, a.boot): D.append([K, P[i][0], P[j][0], "123", what, f"{100 * x:.2f}", f"{100 * y:.2f}", f"{100 * (x - y):.3f}", f"{100 * lo:.3f}", f"{100 * hi:.3f}", f"blocks of {size / 1e6:.3g} Mb", N, "-", "-"])
with open(a.out + ".genes.tsv", "w") as o:
    print("gene", "group", "family", *(x[0] for x in P), sep="\t", file=o)
    for j, g in enumerate(host): print(*g[:3], *map(int, found[:, j]), sep="\t", file=o)
for x, T in (("pairs", D), ("scores", L)):
    with open(f"{a.out}.{x}.tsv.part", "w") as o: o.writelines("\t".join(map(str, r)) + "\n" for r in T)
    os.replace(f"{a.out}.{x}.tsv.part", f"{a.out}.{x}.tsv"); wd = [max(len(str(r[i])) for r in T) for i in range(len(T[0]))]; print()
    for r in T: print("  ".join(str(c).rjust(w) for c, w in zip(r, wd)))
if a.qualify is not None:
    x = long_sn; good = float(x["none"]) >= 50; T = [["genome", "exons", "exon_sn_without_hints", "exon_sn_with_hints", "qualifies"], [K, len(lx), x["none"], x.get("none.hints", "-"), "yes" if good else "no"]]
    with open(a.out + ".qualifies.tsv", "w") as o: o.writelines("\t".join(map(str, r)) + "\n" for r in T)
    print(f"\n{K} {'qualifies' if good else 'does not qualify'} for gene prediction: {x['none']} % of {len(lx)} coding exons (longest transcripts) of groups 1 to 3 are found exactly on the unmasked genome without hints")
