#!/usr/bin/env python3
"""gene_groups.py KEY THREADS [--genome F --genes F --relatives F --busco DIR --out DIR]

Sorts the coding genes of one genome into the groups of docs/BENCHMARK.md, before any mask is looked at:
  1  universal single-copy gene (BUSCO profile of the lineage, at most four copies)
  2  gene family with five or more members, and relatives in at least two other genera and two taxonomic families
  3  other gene with such relatives
  4  unclear: no relatives, or the evidence is in conflict (column "why")
  5  transposon gene: a core domain of a transposon, and nothing that speaks for the host
Evidence, none of it from refrain, RepeatModeler, or a library of repeats:
  core domains   reverse transcriptase, integrase, transposase, GAG, tyrosine recombinase, envelope and Helitron helicase of REXdb,
                 GyDB and the profiles of Kapitonov and of Yuan & Wessler (as in TEsorter), E <= 1e-5 over 40 % of the profile.
                 Chromodomains, RNase H, proteases, endonucleases, dUTPases and PIF1-like helicases are no evidence: hosts have them, too.
                 RNase H, endonuclease or PIF1-like helicase without a reviewed host protein like it makes a gene unclear.
  relatives      proteins of OrthoDB 12, one species per genus, both proteins aligned by half at E <= 1e-5; the own genus is left
                 out, and so are relatives that have such a core domain themselves
  Swiss-Prot     reviewed proteins of other genera, parted by the same profiles and by their names into transposon proteins, tamed
                 transposons and other host proteins
  tamed.tsv      host genes known to descend from transposons
A repeat annotation is never asked. If the gene file calls a gene a transposon and no reviewed host protein disagrees, it is unclear.
In the summary such names are counted for all groups, as a check. Pfam is not used, because refrain's profiles hold it. Writes OUT/KEY.{groups.bed, genes.tsv, tandem.bed, summary.tsv}: coding
exons (sequence, start, end, gene, group, strand) of the longest transcript per gene, the evidence, tandem repeats in and near coding
sequence by TRF and low complexity by dustmasker, and counts. Without --genome etc. the files are those of $W.
mmseqs keeps to $MEM (100G); $KEEP keeps the work folder."""
import argparse, collections, os, re, shutil, subprocess, sys
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from gene_models import WEAK, Fasta, core_domains, gene_file, genes, check
p = argparse.ArgumentParser(); p.add_argument("key"); p.add_argument("threads", type=int); [p.add_argument("--" + x) for x in ("genome", "genes", "relatives", "busco", "out", "db")]
a = p.parse_args(); W = os.environ.get("W", "."); K = a.key
R = [l.rstrip("\n").split("\t") for l in open(HERE + "/gene_sets.tsv") if l[0] != "#"]; C = {r[0]: dict(zip(R[0], r)) for r in R[1:]}[K]
db = a.db or f"{W}/genes/db"; gfa = a.genome or f"{W}/genomes/{K}/{K}.fa"; gff = a.genes or gene_file(W, K); rel = a.relatives or f"{db}/{C['partition']}.fa"; busco = a.busco or f"{db}/{C['busco']}"; out = a.out or f"{W}/genes/{K}"
os.makedirs(out, exist_ok=True); O = f"{out}/{K}"
if os.path.exists(O + ".summary.tsv"): print(O, "is done already"); sys.exit()
MANY, GENERA, FAMILIES, COPIES = 5, 2, 2, 4     # members of a large family; genera, and taxonomic families, that must have a relative; copies of a "single-copy" gene
without = set(C["without"].split(";"))
def run(to, *c, out=None):
    """run a program unless its result is there from an earlier attempt; "{out}" in the command stands for the file it writes"""
    if os.path.exists(to): return to
    t = to + ".part"; c = [str(x).replace("{out}", t) for x in c]
    with open(t if out else os.devnull, "w") as o: subprocess.run(c, check=True, stdout=o, stderr=subprocess.DEVNULL if out else None)
    os.replace(t, to); return to
def fasta(f):
    n, v = None, []
    for l in open(f):
        if l[0] == ">":
            if n: yield n, "".join(v)
            n, v = l[1:].split()[0], []
        else: v.append(l.rstrip("\n"))
    if n: yield n, "".join(v)
def search(q, t, tmp, extra=()):
    o = run(f"{tmp}/{os.path.basename(t)}.m8", "mmseqs", "easy-search", q, t, "{out}", tmp + "/mm", "-e", "1e-5", "-s", "5.7", "--max-seqs", 300, "--split-memory-limit", os.environ.get("MEM", "100G"), "--threads", a.threads, "-v", 1, "--format-output", "query,target,pident,bits,qcov,tcov", *extra)
    for l in open(o): w = l.rstrip("\n").split("\t"); yield int(w[0]), w[1], float(w[2]), float(w[3]), float(w[4]), float(w[5])
TENAME = re.compile(r"transposon|transposable element(?!-derived)|transposase|retrovir\w*-related|retrotranspos|retroelement|mobile element|gag-?(pro-?)?pol|pol polyprotein|gag polyprotein|endogenous retrovirus|^copia protein|LINE-1 reverse|ORF2 protein-like", re.I)
TAMED = re.compile(r"[- ]derived|gag-like|homolog|silencing factor", re.I)

fa = Fasta(gfa); G, n, log = genes(gff, fa); print(K, dict(n), flush=True); sound = check(G, fa)
if log:
    with open(O + ".names.tsv", "w") as o: o.writelines("\t".join(map(str, ("in_gene_file", "in_genome", "sites", "fit", "next_best"))) + "\n" if x is None else "\t".join(map(str, x)) + "\n" for x in [None] + log)
    print(sum(x[1] != "-" for x in log), "of", len(log), "sequence names matched to the genome")
if len(G) < 1000: sys.exit("fewer than 1000 genes: wrong file, or names that do not match")
tamed = re.compile("|".join(l.split("\t")[1].strip() for l in open(HERE + "/tamed.tsv") if l[0] != "#" and l.split("\t")[0] in ("all", C["partition"])) or "$^", re.I)
info = {l.split("\t")[0]: l.rstrip("\n").split("\t") for l in open(db + "/sprot.fa.tsv")}
tmp = O + ".work"; os.makedirs(tmp, exist_ok=True)                     # stays if something fails, and the next attempt goes on from there
prot = [g.protein(fa).rstrip("*").replace("*", "X") for g in G]; q = tmp + "/p.fa"
with open(q, "w") as o: o.writelines(f">{i}\n{s}\n" for i, s in enumerate(prot) if len(s) >= 20)
# 1: BUSCO
cut = {l.split("at")[0]: float(l.split()[1]) for l in open(busco + "/scores_cutoff")}
with open(tmp + "/busco.hmm", "w") as o:
    for f in sorted(os.listdir(busco + "/hmms")): o.write(open(f"{busco}/hmms/{f}").read())
run(tmp + "/busco.tbl", "hmmsearch", "--cpu", a.threads, "--noali", "-E", "1e-3", "--tblout", "{out}", tmp + "/busco.hmm", q); bb = {}
for l in open(tmp + "/busco.tbl"):
    if l[0] != "#":
        w = l.split(); r = float(w[5]) / cut[w[2].split("at")[0]]
        if r >= 1 and r > bb.get(int(w[0]), (0,))[0]: bb[int(w[0])] = (r, w[2])
nb = collections.Counter(b for _, b in bb.values()); print(len(cut), "BUSCO profiles,", len(nb), "found", flush=True)
if not nb: sys.exit("no BUSCO at all")
# transposon domains, families within the genome, Swiss-Prot, relatives
te = {int(k): v for k, v in core_domains(q, db + "/te.hmm", a.threads, tmp).items()}; weak = {int(k) for k in core_domains(q, db + "/weak.hmm", a.threads, tmp, WEAK)}
fam, near = list(range(len(G))), collections.Counter()
for tag, idy in (("f", .3), ("n", .5)):
    run(f"{tmp}/{tag}.ok", "bash", "-c", '"$@" && touch {out}', "-", "mmseqs", "easy-cluster", q, f"{tmp}/{tag}", tmp + "/mm", "--min-seq-id", idy, "-c", .5, "--cov-mode", 0, "-e", "1e-5", "-s", 6, "--cluster-reassign", 1, "--threads", a.threads, "-v", 1)
    c = [tuple(map(int, l.split())) for l in open(f"{tmp}/{tag}_cluster.tsv")]; size = collections.Counter(r for r, _ in c); low = {}
    for r, m in c: low[r] = min(low.get(r, m), m)
    for r, m in c:
        if tag == "f": fam[m] = low[r]
        else: near[m] = size[r]
size = collections.Counter(fam); tef = collections.Counter(fam[i] for i in te)
spt = {l.split("\t")[0] for l in open(db + "/sprot.core.tsv")}; sp = {}
with open(tmp + "/sp.fa", "w") as o: o.writelines(f">{h}\n{s}\n" for h, s in fasta(db + "/sprot.fa") if info[h][1] not in without)
for i, t, idy, bits, qc, tc in search(q, tmp + "/sp.fa", tmp):
    d = info[t]; kind = "te" if d[1] == "retrovirus" and t in spt or TENAME.search(d[2]) and not TAMED.search(d[2]) else "tamed" if t in spt or TENAME.search(d[2]) else "host"
    x = sp.setdefault(i, {})
    if qc >= .5 and (kind not in x or bits > x[kind][0]): x[kind] = (bits, idy, qc, tc, t)
hits = collections.defaultdict(list); seen = set()
with open(tmp + "/rel.fa", "w") as o:
    keep = False
    for l in open(rel):
        if l[0] == ">": keep = l[1:l.index("|")] not in without
        if keep: o.write(l)
for i, t, idy, bits, qc, tc in search(q, tmp + "/rel.fa", tmp, ("-c", .5, "--cov-mode", 0)): hits[i].append((t, idy)); seen.add(t)
if os.path.exists(rel + ".core.tsv"): tr = seen & {l.split("\t")[0] for l in open(rel + ".core.tsv")}
else:
    with open(tmp + "/hit.fa", "w") as o: o.writelines(f">{h}\n{s}\n" for h, s in fasta(tmp + "/rel.fa") if h in seen)
    tr = set(core_domains(tmp + "/hit.fa", db + "/te.hmm", a.threads, tmp))
print(len(seen), "relatives,", len(tr), "of them transposon proteins", flush=True)
# tandem repeats: coding exons with 500 bp around
m = []
for s, b, e in sorted((g.seq, max(0, b - 500), min(fa.len[g.seq], e + 500)) for g in G for b, e in g.cds):
    if m and m[-1][0] == s and b <= m[-1][2]: m[-1][2] = max(e, m[-1][2])
    else: m.append([s, b, e])
with open(tmp + "/x.fa", "w") as o: o.writelines(f">{i}\n{fa.get(*r)}\n" for i, r in enumerate(m))
T = []; i = None
# trf ends with the number of sequences as its status, so that says nothing
run(tmp + "/trf", "bash", "-c", 'trf "$1" 2 7 7 80 10 50 500 -h -ngs || true', "-", tmp + "/x.fa", out=True)
if not os.path.getsize(tmp + "/trf"): sys.exit("trf found nothing at all")
for l in open(tmp + "/trf"):
    if l[0] == "@": i = int(l[1:].split()[0])
    else: w = l.split(); T.append((m[i][0], m[i][1] + int(w[0]) - 1, m[i][1] + int(w[1]), "trf"))
run(tmp + "/dust", "dustmasker", "-in", tmp + "/x.fa", "-out", "{out}", "-outfmt", "acclist")
for l in open(tmp + "/dust"): w = l.split(); i = int(w[0].strip(">").replace("lcl|", "")); T.append((m[i][0], m[i][1] + int(w[1]), m[i][1] + int(w[2]) + 1, "dust"))
with open(O + ".tandem.bed", "w") as o: o.writelines("\t".join(map(str, x)) + "\n" for x in sorted(set(T)))

rows, N, B, Y, A = [], collections.Counter(), collections.Counter(), collections.Counter(), collections.Counter()
for i, g in enumerate(G):
    v = hits.get(i, []); good = [(t, d) for t, d in v if t not in tr]; gen = {t.split("|")[0] for t, _ in good}; fams = {t.split("|")[1] for t, _ in good}; bad = len(v) - len(good)
    s = sp.get(i, {}); S = {k: s.get(k, (0, 0, 0, 0, "-")) for k in ("host", "tamed", "te")}; b = bb.get(i); d = te.get(i)
    known = bool(tamed.fullmatch(g.name) or tamed.fullmatch(g.id.split("@")[0])) or S["tamed"][1] >= 50 and S["tamed"][3] >= .7 and S["tamed"][2] >= .7
    is_te = d is not None or S["te"][0] > max(S["host"][0], S["tamed"][0])
    backed = S["host"][3] >= .5              # a reviewed host protein, both aligned by half
    host = backed and S["host"][0] > 1.5 * max(d[0] if d else 0, S["te"][0])
    wide = len(gen) >= GENERA and len(fams) >= FAMILIES; usual = "2" if size[fam[i]] >= MANY else "3"
    if b and nb[b[1]] <= COPIES: k, why = "1", "single-copy" if not is_te else "single-copy, tamed"
    elif is_te and known: k, why = usual, "tamed"
    elif is_te and not host:
        if S["tamed"][0] > S["te"][0] and near[i] < MANY: k, why = "4", "resembles a tamed transposon"
        else: k, why = "5", "domain" if d else "Swiss-Prot"
    elif known and not wide: k, why = usual, "tamed"
    elif tef[fam[i]] >= max(2, size[fam[i]] / 3): k, why = "4", "family with transposon genes"
    elif bad > len(good): k, why = "4", "relatives are transposon genes"
    elif i in weak and not backed: k, why = "4", "doubtful domain"
    elif TENAME.search(g.note) and not TAMED.search(g.note) and not backed: k, why = "4", "called a transposon by the gene file"
    elif wide: k, why = usual, "relatives"
    else: k, why = "4", "no relatives" if not gen else "one genus" if len(gen) < GENERA else "one family"
    L = g.size; N[k] += 1; B[k] += L; Y[k, why] += 1; A[k] += bool(TENAME.search(g.note + " " + g.name) and not TAMED.search(g.note))
    rows.append([g.id, g.name, g.seq, g.cds[0][0], g.cds[-1][1], g.strand, g.tx, len(g.cds), L, k, why, G[fam[i]].id, size[fam[i]], near[i], b[1] if b else "-", nb[b[1]] if b else 0, len(gen), len(fams), len(good), bad, max((d for _, d in good), default=0),
                 d[1] if d else "-", round(d[0], 1) if d else 0, round(d[2], 2) if d else 0, *(x for t in ("host", "tamed", "te") for x in (S[t][4], S[t][0], S[t][1])), re.sub(r"\s+", " ", g.note)[:120]])
with open(O + ".genes.tsv.part", "w") as o:
    print(*"gene name sequence start end strand transcript exons coding_bases group why family family_size near_copies busco busco_copies genera families relatives transposon_relatives nearest te_domain te_bits te_share sp_host host_bits host_id sp_tamed tamed_bits tamed_id sp_te te_sp_bits te_sp_id note".split(), sep="\t", file=o)
    for r in rows: print(*r, sep="\t", file=o)
with open(O + ".groups.bed.part", "w") as o:
    for g, r in zip(G, rows): o.writelines(f"{g.seq}\t{b}\t{e}\t{g.id}\t{r[9]}\t{g.strand}\n" for b, e in g.cds)
for x in ("genes.tsv", "groups.bed"): os.replace(f"{O}.{x}.part", f"{O}.{x}")
with open(O + ".summary.tsv.part", "w") as o:
    print("genome", "what", "genes", "coding_bases", "named_transposon_by_gene_file", sep="\t", file=o)
    for k in "12345": print(K, "group " + k, N[k], B[k], A[k], sep="\t", file=o)
    for (k, w), c in sorted(Y.items()): print(K, f"group {k}: {w}", c, "", "", sep="\t", file=o)
    for w, c in list(n.items()) + list(sound.items()): print(K, w, c, "", "", sep="\t", file=o)
os.replace(O + ".summary.tsv.part", O + ".summary.tsv"); os.environ.get("KEEP") or shutil.rmtree(tmp); print(open(O + ".summary.tsv").read())
