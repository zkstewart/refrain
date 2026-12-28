#!/usr/bin/env python3
"""hidden_genes.py GROUPS.bed OUT NAME=MASKED.fa[.gz][,ANNOTATION.out|.gff3[.gz]] ... [--tandem TANDEM.bed] [--common]
                [--genes KEY.genes.tsv] [--boot 2000] [--role ROLE] [--genome F]

How much coding sequence each masked genome hides, counted from its lower case letters, so that no tool's file format
matters. GROUPS.bed, the table of genes and TANDEM.bed come from gene_groups.py. Three views:
  every     all lower case letters: what a gene finder sees
  named     without what the tool itself calls a simple or tandem repeat (needs its annotation; satellites stay in)
  outside   without the coding sequence that lies in tandem repeats by an independent program (TRF, --tandem). The names of
            tandem repeats differ between tools and libraries, so only "every" and "outside" are strictly comparable.
Which figure counts was fixed before any sealed genome was scored; its row says "main" in the column "main". It is the share of coding
bases hidden in groups 1 to 3, in the view "outside": RepeatMasker hides microsatellites with any library, and that must not be charged to
the library of RepeatModeler2. On genomes of role "control" (genomes.tsv) it is groups 1 to 4: hardly any transposons live there, so that
what is hidden is wrong whether or not the gene has known relatives. The other of the two sums is marked "beside" and always given with it,
because group 4 can be large, and a tool that hides mostly unclear genes would otherwise go free; "all_pct" is the share of
the coding bases of all groups that a group holds. The role is looked up by the first word of the name of GROUPS.bed (KEY.groups.bed);
--role gives it for files that are not in genomes.tsv.
Writes OUT.genes.tsv (bases hidden per gene), OUT.summary.tsv, OUT.pairs.tsv (differences between masks over the same genes)
and prints both. Intervals are 95 % bootstrap intervals over gene families, because the members of a family are hidden
together; families are those of gene_groups.py. --common: only sequences that all masks have, for partial runs. A FASTA without
any lower case is refused unless its NAME is "none", and so is an annotation that does not explain the lower case letters:
both would otherwise count as "nothing hidden". The coding sequence must be the same in all masks and in the genome (--genome, or
$W/genomes/KEY/KEY.fa if it is there): a mask of another assembly or strand would give a plausible number."""
import argparse, collections, itertools, os, sys, zlib
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); from gene_models import Fasta, annotation, fasta, op; from lock import guard
VIEWS = ("every", "named", "outside"); GROUPS = [("1", "1 universal single-copy"), ("2", "2 large families"), ("3", "3 other with relatives"), ("123", "1-3 host genes"), ("4", "4 unclear"), ("1234", "1-4 all but transposon genes"), ("5", "5 transposon genes")]
p = argparse.ArgumentParser(); p.add_argument("groups"); p.add_argument("out"); p.add_argument("masks", nargs="+"); p.add_argument("--tandem"); p.add_argument("--common", action="store_true"); p.add_argument("--genes"); p.add_argument("--genome"); p.add_argument("--boot", type=int, default=2000); p.add_argument("--role", choices=("sealed", "open", "control", "seen"))
a = p.parse_args(); key = os.path.basename(a.groups).split(".")[0]
known = {l.split("\t")[0]: l.split("\t")[1] for l in open(os.path.dirname(os.path.abspath(__file__)) + "/genomes.tsv") if l[0] != "#"}; role = a.role or known.get(key)
if not role: sys.exit(f"{key} is not in genomes.tsv: give --role")
if a.role and known.get(key, a.role) != a.role: sys.exit(f"{key} is {known[key]} in genomes.tsv, not {a.role}")
MAIN = {"1234": "main", "123": "beside"} if role == "control" else {"123": "main", "1234": "beside"}
def mark(k, v): return MAIN.get(k, "-") if VIEWS[v] == "outside" else "-"
os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)
for x in ("genes", "summary", "pairs"):
    if os.path.exists(f"{a.out}.{x}.tsv"): sys.exit(f"{a.out}.{x}.tsv is there already")
gene = collections.OrderedDict(); ex = collections.defaultdict(list)
for l in open(a.groups):
    q, b, e, g, k, s = l.rstrip("\n").split("\t"); i = gene.setdefault(g, [len(gene), k])[0]; ex[q].append((int(b), int(e), i))
G = len(gene); names = list(gene); grp = np.array([gene[g][1] for g in names]); fam = np.array(names, object)
if a.genes:
    rows = [l.rstrip("\n").split("\t") for l in open(a.genes)]; h = rows[0]; f = {r[0]: r[h.index("family")] for r in rows[1:]}; lost = [g for g in names if g not in f]; fam = np.array([f.get(g, g) for g in names], object)
    if lost: sys.exit(f"{len(lost)} genes of {a.groups} are not in {a.genes}, for instance {lost[0]}")
tan = collections.defaultdict(list)
if a.tandem:
    for l in open(a.tandem): q, b, e = l.split("\t")[:3]; tan[q].append((int(b), int(e)))
M = [(m.split("=", 1)[0], *(m.split("=", 1)[1].split(",") + [None])[:2]) for m in a.masks]
guard([x for m in M for x in m[1:]], key, [m[0] for m in M])
if len({m[0] for m in M}) < len(M): sys.exit("two masks have the same name")
if not gene: sys.exit(a.groups + " holds no genes")
E = [(q, b, e, i) for q in ex for b, e, i in ex[q]]; at = collections.defaultdict(list)
for j, (q, b, e, i) in enumerate(E): at[q].append(j)
gi = np.array([x[3] for x in E]); el = np.array([x[2] - x[1] for x in E]); out_el = el.copy()     # exon lengths, and outside tandem repeats
H = np.full((len(M), 3, len(E)), -1, np.int64); seqs = []
g = a.genome or f"{os.environ.get('W', '.')}/genomes/{key}/{key}.fa"; letters = {}                 # checksum of the coding letters of each sequence
if a.genome or os.path.exists(g):
    g = Fasta(g)
    for q in at: letters[q] = zlib.crc32("".join(g.get(q, *E[j][1:3]) for j in at[q]).encode()) if q in g else None
for m, (name, fa, ann) in enumerate(M):
    R, whole = (annotation(ann), annotation(ann, True)) if ann else (None, None); unknown = seen = lower = hid = told = 0; have = set()
    for q, s in fasta(fa):
        if q not in at: continue
        have.add(q); x = np.frombuffer(s, np.uint8); T = np.zeros(len(x), bool); S = None
        if max(E[j][2] for j in at[q]) > len(x): sys.exit(f"{name}: {q} is shorter than its genes: another genome?")
        c = zlib.crc32(b"".join(s[E[j][1]:E[j][2]] for j in at[q]).upper())
        if letters.setdefault(q, c) != c: sys.exit(f"{name}: the coding sequence of {q} is not that of the genome or of the masks before it: another assembly or strand, or N for lower case?")
        lower += int((x >= 97).sum())
        for b, e in tan.get(q, ()): T[b:e] = True
        if R is not None:
            S = np.zeros(len(x), bool)
            for b, e in R.get(q, ()): S[b:e] = True
            Z = np.zeros(len(x), bool)
            for b, e in whole.get(q, ()): Z[b:e] = True
        for j in at[q]:
            _, b, e, _ = E[j]; y = x[b:e]; low = y >= 97; unknown += int((y == 78).sum()); seen += e - b
            H[m, 0, j] = low.sum(); H[m, 2, j] = (low & ~T[b:e]).sum(); out_el[j] = (~T[b:e]).sum()
            if S is not None: H[m, 1, j] = (low & S[b:e]).sum(); hid += int(low.sum()); told += int((low & Z[b:e]).sum())
    if unknown > .01 * max(seen, 1): sys.exit(f"{name}: {100 * unknown / seen:.1f} % of the coding bases are N: masked with N instead of lower case?")
    if have and not lower and name != "none": sys.exit(f"{name}: not one letter in lower case: not a masked genome? (the unmasked one is called none)")
    if told < .98 * hid: sys.exit(f"{name}: {ann} explains only {100 * told / hid:.1f} % of the hidden coding bases: another run, or names that differ?")
    seqs.append(have); print(f"# {name}: {len(have)} of {len(at)} sequences with genes, {seen} coding bases, {unknown} N", flush=True)
use = set.intersection(*seqs)
if len(use) < len(at) and not a.common: sys.exit(f"{len(at) - len(use)} sequences with genes are missing in some mask, for instance {sorted(set(at) - use)[:3]}; --common leaves them out everywhere")
keep = np.array([x[0] in use for x in E]); L = np.bincount(gi[keep], el[keep], G); LO = np.bincount(gi[keep], out_el[keep], G); on = L > 0
# per gene: hidden bases; exons at least half hidden
HG = np.zeros((len(M), 3, G)); HE = np.zeros((len(M), 3, G)); ne = np.bincount(gi[keep], minlength=G).astype(float)
for m in range(len(M)):
    for v in range(3):
        if (H[m, v][keep] < 0).any() or v == 2 and not a.tandem: HG[m, v] = np.nan; continue
        n = out_el if v == 2 else el; HG[m, v] = np.bincount(gi[keep], H[m, v][keep], G); HE[m, v] = np.bincount(gi[keep], (H[m, v][keep] >= .5 * n[keep]) & (n[keep] > 0), G)
LV = [L, L, LO]
u, fi = np.unique(np.where(on, fam.astype(str), "-"), return_inverse=True); rng = np.random.default_rng(1)
def sel(k): return on & (np.isin(grp, list(k)))
def boot(k, cols):
    """bootstrap over families: sums of the columns in every resample"""
    s = sel(k); f, c = np.unique(fi[s], return_inverse=True); X = np.stack([np.bincount(c, x[s], len(f)) for x in cols], 1); B = np.empty((a.boot, len(cols)))
    for i in range(0, a.boot, 100): w = rng.multinomial(len(f), np.full(len(f), 1 / len(f)), min(100, a.boot - i)); B[i:i + 100] = w @ X
    return X.sum(0), B, len(f)
def ci(x): return np.nanpercentile(x, [2.5, 97.5])
S = [["genome", "role", "main", "group", "view", "mask", "genes", "families", "coding_bases", "all_pct", "hidden_bases", "hidden_pct", "lo", "hi", "genes_half", "half_pct", "half_lo", "half_hi", "genes_80", "exons", "exons_half"]]
P = [["genome", "role", "main", "group", "view", "mask_a", "mask_b", "genes", "families", "hidden_pct_a_minus_b", "lo", "hi", "half_pct_a_minus_b", "half_lo", "half_hi", "half_only_a", "half_only_b", "more_hidden_in_a", "more_hidden_in_b"]]
with np.errstate(all="ignore"):
    for k, title in GROUPS:
        s = sel(k)
        if not s.any(): continue
        for v in range(3):
            n = LV[v]; ok = [m for m in range(len(M)) if not np.isnan(HG[m, v]).any()]; half = {m: (HG[m, v] >= .5 * n) & (n > 0) for m in ok}
            if not ok: continue
            cols = [n, on.astype(float)] + [x for m in ok for x in (HG[m, v], half[m].astype(float))]; t, B, nf = boot(k, cols)       # one set of resamples for all masks: paired
            for j, m in enumerate(ok):
                h, g = 2 + 2 * j, 3 + 2 * j; c, d = ci(100 * B[:, h] / B[:, 0]), ci(100 * B[:, g] / B[:, 1])
                S.append([key, role, mark(k, v), title, VIEWS[v], M[m][0], int(s.sum()), nf, int(t[0]), f"{100 * t[0] / n.sum():.2f}", int(t[h]), f"{100 * t[h] / t[0]:.4f}", f"{c[0]:.4f}", f"{c[1]:.4f}", int(t[g]), f"{100 * t[g] / t[1]:.3f}", f"{d[0]:.3f}", f"{d[1]:.3f}", int(((HG[m, v] >= .8 * n) & (n > 0) & s).sum()), int(ne[s].sum()), int(HE[m, v][s].sum())])
            for (i, m), (j, w) in itertools.combinations(enumerate(ok), 2):
                x = 100 * (B[:, 2 + 2 * i] - B[:, 2 + 2 * j]) / B[:, 0]; y = 100 * (B[:, 3 + 2 * i] - B[:, 3 + 2 * j]) / B[:, 1]; c, d = ci(x), ci(y); D = (HG[m, v] - HG[w, v])[s]
                P.append([key, role, mark(k, v), title, VIEWS[v], M[m][0], M[w][0], int(s.sum()), nf, f"{100 * (t[2 + 2 * i] - t[2 + 2 * j]) / t[0]:.4f}", f"{c[0]:.4f}", f"{c[1]:.4f}", f"{100 * (t[3 + 2 * i] - t[3 + 2 * j]) / t[1]:.3f}", f"{d[0]:.3f}", f"{d[1]:.3f}", int((half[m] & ~half[w] & s).sum()), int((half[w] & ~half[m] & s).sum()), int((D > 0).sum()), int((D < 0).sum())])
with open(a.out + ".genes.tsv.part", "w") as o:
    print("gene", "group", "family", "coding_bases", "outside_tandem", *(f"{m[0]}:{VIEWS[v]}" for m in M for v in range(3)), sep="\t", file=o)
    for i in np.flatnonzero(on): print(names[i], grp[i], fam[i], int(L[i]), int(LO[i]), *("-" if np.isnan(HG[m, v, i]) else int(HG[m, v, i]) for m in range(len(M)) for v in range(3)), sep="\t", file=o)
for x, T in (("summary", S), ("pairs", P)):
    with open(f"{a.out}.{x}.tsv.part", "w") as o: o.writelines("\t".join(map(str, r)) + "\n" for r in T)
    w = [max(len(str(r[i])) for r in T) for i in range(len(T[0]))]; print()
    for r in T: print("  ".join(str(c).ljust(w[i]) if i < 6 else str(c).rjust(w[i]) for i, c in enumerate(r)))
u4, u = int(L[grp == "4"].sum()), int(L.sum()); print(f"\n{key} ({role}): group 4 holds {u4} of {u} coding bases, {100 * u4 / u:.1f} %" + ("" if a.tandem else "; no main row without --tandem"))
for x in ("genes", "summary", "pairs"): os.replace(f"{a.out}.{x}.tsv.part", f"{a.out}.{x}.tsv")
