#!/usr/bin/env python3
"""gene_groups.py KEY THREADS [--genome F --genes F --relatives F --busco DIR --out DIR --db DIR] [--rules]

Sorts the coding genes of one genome into the groups of docs/BENCHMARK.md, before any mask is looked at:
  1  universal single-copy gene (BUSCO profile of the lineage, at most four copies)
  2  gene family with five or more members, and relatives in at least two other genera and two taxonomic families
  3  other gene with such relatives
  4  unclear: no relatives, or the evidence is in conflict (column "why")
  5  transposon gene: a core domain of a transposon or a transposon protein as best match, near copies elsewhere in the genome, and nothing
     that speaks for the host
Evidence, none of it part of refrain, of RepeatModeler or of a library of repeats (what refrain has seen of it all the same: docs/BENCHMARK.md, Fairness):
  core domains   reverse transcriptase, integrase, transposase, GAG, tyrosine recombinase, envelope and Helitron helicase of REXdb,
                 GyDB and the profiles of Kapitonov and of Yuan & Wessler (as in TEsorter), E <= 1e-5 over 40 % of the profile.
                 Chromodomains, RNase H, proteases, endonucleases, dUTPases and PIF1-like helicases are no evidence: hosts have them, too.
                 RNase H, endonuclease or PIF1-like helicase without a reviewed host protein like it makes a gene unclear.
  relatives      proteins of OrthoDB 12, one species per genus, both proteins aligned by half at E <= 1e-5; the own genus is left
                 out, and so are relatives that have such a core domain themselves
  Swiss-Prot     reviewed proteins of other genera, parted by the same profiles and by their names into transposon proteins, tamed
                 transposons and other host proteins
  tamed.tsv      host genes known to descend from transposons
  near copies    places in the genome, annotated or not, that code for the same protein (half of it, at 50 % identity). A transposon gene that
                 stands alone may be a tamed one that serves the host, and hiding it must not count as right: it goes to group 4. The
                 column "near_copies" counts annotated genes only (the same limits, both proteins aligned by half), and gene files leave most
                 transposons out, so such genes are looked for in the genome itself by miniprot ("genome_copies", up to 50)
A repeat annotation is never asked. If the gene file calls a gene a transposon and no reviewed host protein disagrees, it is unclear.
In the summary such names are counted for all groups, as a check. Pfam is not used, because refrain's profiles hold it.
Writes OUT/KEY.{groups.bed, genes.tsv, tandem.bed, summary.tsv}: coding exons (sequence, start, end, gene, group, strand) of the longest
transcript per gene, the evidence, tandem repeats in and near coding sequence by TRF and low complexity by dustmasker, and counts.
Without --genome etc. the files are those of $W.
The results of all searches stay in OUT/KEY.tables, compressed, about 2.5 KB a gene (15 MB for yeast, some 100 MB for a large genome).
--rules sorts the genes anew from these tables after a change of the rules in this file or of tamed.tsv, without any search, writes the
files again and tells what changed; it refuses another genome, other gene models, and another choice of relatives or BUSCO set. The checksum of the rules stands in the summary.
mmseqs keeps to $MEM (100G); $KEEP keeps the work folder."""
import argparse, collections, concurrent.futures, gzip, hashlib, os, re, shutil, subprocess, sys
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from gene_models import WEAK, Fasta, best_core, core_rows, gene_file, genes, check, hmmsearch, text
p = argparse.ArgumentParser(); p.add_argument("key"); p.add_argument("threads", type=int); [p.add_argument("--" + x) for x in ("genome", "genes", "relatives", "busco", "out", "db")]; p.add_argument("--rules", action="store_true")
a = p.parse_args(); W = os.environ.get("W", "."); K = a.key
R = [l.rstrip("\n").split("\t") for l in open(HERE + "/gene_sets.tsv") if l[0] != "#"]; C = {r[0]: dict(zip(R[0], r)) for r in R[1:]}[K]
db = a.db or f"{W}/genes/db"; gfa = a.genome or f"{W}/genomes/{K}/{K}.fa"; gff = a.genes or gene_file(W, K); rel = a.relatives or f"{db}/{C['partition']}.fa"; busco = a.busco or f"{db}/{C['busco']}"; out = a.out or f"{W}/genes/{K}"
os.makedirs(out, exist_ok=True); O = f"{out}/{K}"; KEPT = O + ".tables"; tmp = KEPT if a.rules else O + ".work"
if a.rules and not os.path.exists(KEPT + "/inputs"): sys.exit(f"no kept tables in {KEPT}")
rules = hashlib.sha256(b"".join(open(f"{HERE}/{x}", "rb").read() for x in ("gene_groups.py", "gene_models.py", "tamed.tsv", "gene_sets.tsv"))).hexdigest()[:12]
if not a.rules and os.path.exists(O + ".summary.tsv"):
    if f"\tchecksum of the rules\t{rules}\t" not in open(O + ".summary.tsv").read(): sys.exit(f"{O} was sorted by other rules than these: use --rules")
    print(O, "is done already"); sys.exit()
lost = [x for x in ("hmmsearch", "mmseqs", "miniprot", "trf", "dustmasker") if not a.rules and not shutil.which(x)]
if lost: sys.exit(f"not in PATH: {' '.join(lost)}")
MANY, GENERA, FAMILIES, COPIES = 5, 2, 2, 4     # members of a large family; genera, and taxonomic families, that must have a relative; copies of a "single-copy" gene
without = set(C["without"].split(";")); tables = []
def table(name, make):
    """lines of a search result: the kept one, or that of an earlier attempt, or made now by make(file)"""
    if a.rules: return text(f"{KEPT}/{name}.gz")
    t = f"{tmp}/{name}"; tables.append(name)
    if not os.path.exists(t): make(t + ".part"); os.replace(t + ".part", t)
    return text(t)
def sh(*c): subprocess.run([str(x) for x in c], check=True, stdout=subprocess.DEVNULL)
def put(f, rows):
    with open(f, "w") as o: o.writelines(rows)
def tsv(rows): return ("\t".join(map(str, x)) + "\n" for x in rows)
def fasta(f):
    n, v = None, []
    for l in open(f):
        if l[0] == ">":
            if n: yield n, "".join(v)
            n, v = l[1:].split()[0], []
        else: v.append(l.rstrip("\n"))
    if n: yield n, "".join(v)
def search(name, t, *extra):
    for l in table(name, lambda o: sh("mmseqs", "easy-search", q, t, o, tmp + "/mm", "-e", "1e-5", "-s", "5.7", "--max-seqs", 300, "--split-memory-limit", os.environ.get("MEM", "100G"), "--threads", a.threads, "-v", 1, "--format-output", "query,target,pident,bits,qcov,tcov", *extra)):
        w = l.rstrip("\n").split("\t"); yield int(w[0]), w[1], float(w[2]), float(w[3]), float(w[4]), float(w[5])
TENAME = re.compile(r"transposon|transposable element(?!-derived)|transposase|retrovir\w*-related|retrotranspos|retroelement|mobile element|gag-?(pro-?)?pol|pol polyprotein|gag polyprotein|endogenous retrovirus|^copia protein|LINE-1 reverse|ORF2 protein-like", re.I)
TAMED = re.compile(r"[- ]derived|gag-like|homolog|silencing factor", re.I)

fa = Fasta(gfa); G, n, log = genes(gff, fa); print(K, dict(n), flush=True); sound = check(G, fa)
if log:
    with open(O + ".names.tsv", "w") as o: o.writelines("\t".join(map(str, ("in_gene_file", "in_genome", "sites", "fit", "next_best"))) + "\n" if x is None else "\t".join(map(str, x)) + "\n" for x in [None] + log)
    print(sum(x[1] != "-" for x in log), "of", len(log), "sequence names matched to the genome")
if len(G) < 1000: sys.exit("fewer than 1000 genes: wrong file, or names that do not match")
tamed = re.compile("|".join(l.split("\t")[1].strip() for l in open(HERE + "/tamed.tsv") if l[0] != "#" and l.split("\t")[0] in ("all", C["partition"])) or "$^", re.I)
prot = [g.protein(fa).rstrip("*").replace("*", "X") for g in G]; faa = "".join(f">{i}\n{s}\n" for i, s in enumerate(prot) if len(s) >= 20); q = tmp + "/p.fa"
# what the searches rest on; the work folder stays if something fails, and the next attempt goes on from there if all this is the same
files = [("genome", gfa)] + ([] if a.rules else [("relatives", rel), ("Swiss-Prot", db + "/sprot.fa"), ("core domains", db + "/te.hmm"), ("weak domains", db + "/weak.hmm"), ("BUSCO", busco + "/scores_cutoff")])
inputs = "".join(tsv([("proteins", hashlib.sha256(faa.encode()).hexdigest(), len(G)), ("without", C["without"], "-")] + [(k, subprocess.run(["sha256sum", f], check=True, stdout=subprocess.PIPE, text=True).stdout.split()[0], os.path.basename(os.path.dirname(f) if k == "BUSCO" else f)) for k, f in files]))
if a.rules:
    old = {l.split("\t")[0]: l.rstrip("\n").split("\t")[1:] for l in open(KEPT + "/inputs")}
    for k, f in (("relatives", rel), ("BUSCO", busco)):                         # a new choice in gene_sets.tsv needs a new search
        if old[k][1] != os.path.basename(f): sys.exit(f"the kept tables rest on {old[k][1]}, not on {os.path.basename(f)} ({k}): give --{k.lower()} as before, or search again")
    old = {k: v[0] for k, v in old.items()}
    for l in inputs.splitlines():
        if old.get(l.split("\t")[0]) != l.split("\t")[1]: sys.exit(f"the kept tables rest on something else ({l.split(chr(9))[0]}): move {KEPT} and {O}.summary.tsv away and search again")
else:
    if os.path.exists(tmp) and (not os.path.exists(tmp + "/inputs") or open(tmp + "/inputs").read() != inputs): shutil.rmtree(tmp)
    os.makedirs(tmp, exist_ok=True); put(q, faa); put(tmp + "/inputs", inputs)
# 1: BUSCO
cut = {l.split("at")[0]: float(l.split()[1]) for l in table("busco.cut", lambda o: shutil.copy(busco + "/scores_cutoff", o))}
def busco_rows(o): put(tmp + "/busco.hmm", (open(f"{busco}/hmms/{f}").read() for f in sorted(os.listdir(busco + "/hmms")))); put(o, hmmsearch(q, tmp + "/busco.hmm", a.threads, tmp, "-E", "1e-3", "--tblout"))
bb = {}
for l in table("busco", busco_rows):
    w = l.split(); r = float(w[5]) / cut[w[2].split("at")[0]]
    if r >= 1 and r > bb.get(int(w[0]), (0,))[0]: bb[int(w[0])] = (r, w[2])
nb = collections.Counter(b for _, b in bb.values()); print(len(cut), "BUSCO profiles,", len(nb), "found", flush=True)
if not nb: sys.exit("no BUSCO at all")
# transposon domains, families within the genome, Swiss-Prot, relatives
te = {int(k): v for k, v in best_core(table("te", lambda o: put(o, core_rows(q, db + "/te.hmm", a.threads, tmp)))).items()}; weak = {int(k) for k in best_core(table("weak", lambda o: put(o, core_rows(q, db + "/weak.hmm", a.threads, tmp))), WEAK)}
fam, near = list(range(len(G))), collections.Counter()
for tag, idy in (("f", .3), ("n", .5)):
    def cluster(o): sh("mmseqs", "easy-cluster", q, f"{tmp}/{tag}", tmp + "/mm", "--min-seq-id", idy, "-c", .5, "--cov-mode", 0, "-e", "1e-5", "-s", 6, "--cluster-reassign", 1, "--threads", a.threads, "-v", 1); os.replace(f"{tmp}/{tag}_cluster.tsv", o)
    c = [tuple(map(int, l.split())) for l in table({"f": "families", "n": "near"}[tag], cluster)]; size = collections.Counter(r for r, _ in c); low = {}
    for r, m in c: low[r] = min(low.get(r, m), m)
    for r, m in c:
        if tag == "f": fam[m] = low[r]
        else: near[m] = size[r]
size = collections.Counter(fam); tef = collections.Counter(fam[i] for i in te)
def reviewed():
    """Swiss-Prot without the own genus"""
    own = {l.split("\t")[0] for l in open(db + "/sprot.fa.tsv") if l.split("\t")[1] in without}; put(tmp + "/sp.fa", (f">{h}\n{s}\n" for h, s in fasta(db + "/sprot.fa") if h not in own)); return tmp + "/sp.fa"
def named(o):
    core = {l.split("\t")[0] for l in open(db + "/sprot.core.tsv")}; put(o, tsv((*l.split("\t")[:3], int(l.split("\t")[0] in core)) for l in open(db + "/sprot.fa.tsv") if l.split("\t")[0] in met))
have = lambda name: a.rules or os.path.exists(f"{tmp}/{name}")
sp = {}; H = list(search("sprot", None if have("sprot") else reviewed())); met = {h[1] for h in H}; info = {l.split("\t")[0]: l.rstrip("\n").split("\t") for l in table("sprot.names", named)}
for i, t, idy, bits, qc, tc in H:
    d = info[t]; core = d[3] == "1"; kind = "te" if d[1] == "retrovirus" and core or TENAME.search(d[2]) and not TAMED.search(d[2]) else "tamed" if core or TENAME.search(d[2]) else "host"
    x = sp.setdefault(i, {})
    if qc >= .5 and (kind not in x or bits > x[kind][0]): x[kind] = (bits, idy, qc, tc, t)
def foreign():
    """relatives without the own genus"""
    keep = False
    with open(tmp + "/rel.fa", "w") as o:
        for l in open(rel):
            if l[0] == ">": keep = l[1:l.index("|")] not in without
            if keep: o.write(l)
    return tmp + "/rel.fa"
hits = collections.defaultdict(list); seen = set()
for i, t, idy, bits, qc, tc in search("relatives", None if have("relatives") else foreign(), "-c", .5, "--cov-mode", 0): hits[i].append((t, idy)); seen.add(t)
def spoiled(o):
    if os.path.exists(rel + ".core.tsv"): put(o, (l for l in open(rel + ".core.tsv") if l.split("\t")[0] in seen)); return
    put(tmp + "/hit.fa", (f">{h}\n{s}\n" for h, s in fasta(rel) if h in seen)); put(o, tsv((k, v[1]) for k, v in sorted(best_core(core_rows(tmp + "/hit.fa", db + "/te.hmm", a.threads, tmp)).items())))
tr = {l.split("\t")[0] for l in table("relatives.core", spoiled)}
print(len(seen), "relatives,", len(tr), "of them transposon proteins", flush=True)
# copies in the genome of whatever resembles a transposon and has few annotated relatives as near as that
def places(o):
    c = [i for i in range(len(G)) if near[i] < MANY and len(prot[i]) >= 20 and (i in te or i in weak or "te" in sp.get(i, {}))]; R = {i: [(i, "-")] for i in c}; put(tmp + "/c.fa", (f">{i}\n{prot[i]}\n" for i in c))
    if c:
        with open(tmp + "/c.gff", "w") as x: subprocess.run(["miniprot", "-t", str(a.threads), "-I", "--gff-only", "-N", "50", "-p", "0.1", "--outs=0.1", "--outc=0.5", gfa, tmp + "/c.fa"], check=True, stdout=x, stderr=subprocess.DEVNULL)
        for l in open(tmp + "/c.gff"):
            t = l.rstrip("\n").split("\t")
            if len(t) > 8 and t[2] == "mRNA": z = dict(y.split("=", 1) for y in t[8].split(";")); i, b, e = map(int, z["Target"].split()); R[i].append((i, t[0], int(t[3]) - 1, t[4], z["Identity"], e - b + 1))
    put(o, tsv(x for i in c for x in R[i]))
copies = {}; own = lambda i: (G[i].seq, G[i].cds[0][0], G[i].cds[-1][1])
for t in sorted((l.rstrip("\n").split("\t") for l in table("places", places)), key=lambda t: (int(t[0]), len(t) > 2 and -float(t[4]), t)):
    v = copies.setdefault(int(t[0]), [own(int(t[0]))])               # the gene itself, and places that overlap neither it nor one another
    if len(t) > 2 and float(t[4]) >= .5 and int(t[5]) >= .5 * len(prot[int(t[0])]) and not any(t[1] == q and int(t[2]) < e and int(t[3]) > b for q, b, e in v): v.append((t[1], int(t[2]), int(t[3])))
def alone(i):
    if near[i] > 1: return False
    if i not in copies: sys.exit(f"{G[i].id}: these rules ask for copies that were never looked for; search again")
    return len(copies[i]) == 1
# tandem repeats: coding exons with 500 bp around; no rule touches them
def tandem():
    m = []
    for s, b, e in sorted((g.seq, max(0, b - 500), min(fa.len[g.seq], e + 500)) for g in G for b, e in g.cds):
        if m and m[-1][0] == s and b <= m[-1][2]: m[-1][2] = max(e, m[-1][2])
        else: m.append([s, b, e])
    # one program per thread; the last sequence of each part is a repeat that must be found: trf ends with the number of sequences as its
    # status, so that nothing else tells whether it came to its end
    k = min(a.threads, len(m)); mark = f">end\n{'ACGTTGCATCAGGTCATTGA' * 20}\n"
    def one(j):
        x = f"{tmp}/x.{j}"; put(x + ".fa", (*(f">{i}\n{fa.get(*m[i])}\n" for i in range(j, len(m), k)), mark)); T = []; i = None
        with open(x + ".trf", "w") as o: subprocess.run(["trf", x + ".fa", *"2 7 7 80 10 50 500 -h -ngs".split()], stdout=o)
        for l in open(x + ".trf"):
            if l[0] == "@": i = l[1:].split()[0]
            elif i != "end": w = l.split(); T.append((*m[int(i)][:2], int(w[0]) - 1, int(w[1]), "trf"))
        if i != "end": sys.exit("trf broke off")
        sh("dustmasker", "-in", x + ".fa", "-out", x + ".dust", "-outfmt", "acclist")
        for l in open(x + ".dust"):
            w = l.split(); i = w[0].strip(">").replace("lcl|", "")
            if i != "end": T.append((*m[int(i)][:2], int(w[1]), int(w[2]) + 1, "dust"))
        return [(s, b + x, b + y, w) for s, b, x, y, w in T]
    with concurrent.futures.ThreadPoolExecutor(k) as ex: return sorted({x for v in ex.map(one, range(k)) for x in v})
if not a.rules: put(O + ".tandem.bed.part", tsv(tandem())); os.replace(O + ".tandem.bed.part", O + ".tandem.bed")

if not a.rules:                                                          # kept before anything is written, so that every result can be sorted anew
    shutil.rmtree(KEPT + ".part", ignore_errors=True); os.makedirs(KEPT + ".part"); shutil.copy(tmp + "/inputs", KEPT + ".part/inputs")
    for x in tables:
        with open(f"{tmp}/{x}", "rb") as i, open(f"{KEPT}.part/{x}.gz", "wb") as o, gzip.GzipFile("", "wb", 6, o, mtime=0) as z: shutil.copyfileobj(i, z)
    shutil.rmtree(KEPT, ignore_errors=True); os.rename(KEPT + ".part", KEPT)
before = {l.split("\t")[0]: l.split("\t")[9:11] for l in open(O + ".genes.tsv")} if a.rules and os.path.exists(O + ".genes.tsv") else {}
rows, N, B, Y, Z, A = [], collections.Counter(), collections.Counter(), collections.Counter(), collections.Counter(), collections.Counter()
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
        elif alone(i): k, why = "4", "transposon gene without a near copy"
        else: k, why = "5", "domain" if d else "Swiss-Prot"
    elif known and not wide: k, why = usual, "tamed"
    elif tef[fam[i]] >= max(2, size[fam[i]] / 3): k, why = "4", "family with transposon genes"
    elif bad > len(good): k, why = "4", "relatives are transposon genes"
    elif i in weak and not backed: k, why = "4", "doubtful domain"
    elif TENAME.search(g.note) and not TAMED.search(g.note) and not backed: k, why = "4", "called a transposon by the gene file"
    elif wide: k, why = usual, "relatives"
    else: k, why = "4", "no relatives" if not gen else "one genus" if len(gen) < GENERA else "one family"
    L = g.size; N[k] += 1; B[k] += L; Y[k, why] += 1; Z[k, why] += L; A[k] += bool(TENAME.search(g.note + " " + g.name) and not TAMED.search(g.note))
    rows.append([g.id, g.name, g.seq, g.cds[0][0], g.cds[-1][1], g.strand, g.tx, len(g.cds), L, k, why, G[fam[i]].id, size[fam[i]], near[i], len(copies[i]) if i in copies else "-", b[1] if b else "-", nb[b[1]] if b else 0, len(gen), len(fams), len(good), bad, max((d for _, d in good), default=0),
                 d[1] if d else "-", round(d[0], 1) if d else 0, round(d[2], 2) if d else 0, *(x for t in ("host", "tamed", "te") for x in (S[t][4], S[t][0], S[t][1])), re.sub(r"\s+", " ", g.note)[:120]])
with open(O + ".genes.tsv.part", "w") as o:
    print(*"gene name sequence start end strand transcript exons coding_bases group why family family_size near_copies genome_copies busco busco_copies genera families relatives transposon_relatives nearest te_domain te_bits te_share sp_host host_bits host_id sp_tamed tamed_bits tamed_id sp_te te_sp_bits te_sp_id note".split(), sep="\t", file=o)
    for r in rows: print(*r, sep="\t", file=o)
with open(O + ".groups.bed.part", "w") as o:
    for g, r in zip(G, rows): o.writelines(f"{g.seq}\t{b}\t{e}\t{g.id}\t{r[9]}\t{g.strand}\n" for b, e in g.cds)
for x in ("genes.tsv", "groups.bed"): os.replace(f"{O}.{x}.part", f"{O}.{x}")
with open(O + ".summary.tsv.part", "w") as o:
    print("genome", "what", "genes", "coding_bases", "named_transposon_by_gene_file", sep="\t", file=o)
    for k in "12345": print(K, "group " + k, N[k], B[k], A[k], sep="\t", file=o)
    for (k, w), c in sorted(Y.items()): print(K, f"group {k}: {w}", c, Z[k, w], "", sep="\t", file=o)
    print(K, "group 4, % of all", f"{100 * N['4'] / len(G):.1f}", f"{100 * B['4'] / sum(B.values()):.1f}", "", sep="\t", file=o)
    for w, c in list(n.items()) + list(sound.items()): print(K, w, c, "", "", sep="\t", file=o)
    print(K, "checksum of the rules", rules, "", "", sep="\t", file=o)
os.replace(O + ".summary.tsv.part", O + ".summary.tsv"); a.rules or os.environ.get("KEEP") or shutil.rmtree(tmp)
if before:
    M = collections.Counter((*before.get(r[0], ("-", "-")), r[9], r[10]) for r in rows if before.get(r[0], [""])[0] != r[9]); print(sum(M.values()), "genes changed their group", *(f"{n}: {x} ({y}) -> {z} ({w})" for (x, y, z, w), n in sorted(M.items())), sep="\n  ")
print(open(O + ".summary.tsv").read())
