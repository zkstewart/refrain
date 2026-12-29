#!/usr/bin/env python3
"""gene_models.py GENOME.fa GENES[.gz]: coding genes of any gene file, one transcript per gene, and what is wrong with them.

Shared by gene_groups.py, hidden_genes.py and score_genes.py. Reads the GFF3 of NCBI, WormBase/CaeNDR, Araport, MSU,
AUGUSTUS and Blumeria, and the GTF of UCSC. A gene is what the parents of its CDS rows lead to; of its transcripts the one
with the longest coding sequence counts. Left out: pseudogenes, sequences that are not in the genome (organelles),
transcripts spliced from both strands. If a gene file names its sequences in its own way (Blumeria), they are matched to
the genome by what the gene models themselves demand: introns GT-AG, a start and a stop."""
import collections, concurrent.futures, gzip, mmap, os, re, subprocess, sys
from urllib.parse import unquote
AA = dict(zip([a + b + c for a in "TCAG" for b in "TCAG" for c in "TCAG"], "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"))
RC = str.maketrans("ACGTN", "TGCAN")

def text(p):
    return gzip.open(p, "rt", errors="replace") if open(p, "rb").read(2) == b"\x1f\x8b" else open(p, errors="replace")

def gene_file(W, key):
    """the gene file of a genome: fetched by prepare.py, or uploaded under the name in gene_sets.tsv"""
    p = f"{W}/genomes/{key}/genes.gz"
    if os.path.exists(p): return p
    for l in open(os.path.dirname(os.path.abspath(__file__)) + "/gene_sets.tsv"):
        t = l.rstrip("\n").split("\t")
        if t[0] == key and t[7].startswith("upload:"): return f"{W}/upload/{t[7][7:]}"
    sys.exit(f"no gene file for {key}")

class Fasta:
    """pieces of an indexed genome, upper case, without reading all of it"""
    def __init__(s, p):
        s.f = open(p, "rb"); s.m = mmap.mmap(s.f.fileno(), 0, access=mmap.ACCESS_READ)
        try: rows = [l.rstrip("\n").split("\t") for l in open(p + ".fai")]
        except FileNotFoundError: rows = []
        if not rows or len(rows[0]) < 5:       # no index, or one that holds lengths only
            rows = []; n = None
            for l in open(p, "rb"):
                if l[:1] == b">":
                    if n: rows.append(n)
                    at = (rows[-1][5] if rows else 0) + len(l); n = [l[1:].split()[0].decode(), 0, at, 0, 0, at]
                else: n[1] += len(l.rstrip()); n[3] = n[3] or len(l.rstrip()); n[4] = n[4] or len(l); n[5] += len(l)
            rows.append(n)
        s.x = {r[0]: tuple(map(int, r[1:5])) for r in rows}; s.len = {k: v[0] for k, v in s.x.items()}
    def __contains__(s, q): return q in s.x
    def get(s, q, a, b):
        n, at, w, step = s.x[q]; a, b = max(0, a), min(n, b)
        if a >= b: return ""
        return s.m[at + a // w * step + a % w:at + (b - 1) // w * step + (b - 1) % w + 1].translate(None, b"\n\r").decode().upper()

class Gene:
    __slots__ = "id seq strand cds phase tx name note biotype".split()       # cds: [(start, end)] ascending, 0-based, end-exclusive
    def spliced(g, fa):
        s = "".join(fa.get(g.seq, a, b) for a, b in g.cds)
        return s if g.strand == "+" else s.translate(RC)[::-1]
    def protein(g, fa):
        s = g.spliced(fa)[g.phase:]
        return "".join(AA.get(s[i:i + 3], "X") for i in range(0, len(s) - 2, 3))
    @property
    def size(g): return sum(b - a for a, b in g.cds)

def rows(path):
    for l in text(path):
        if l.startswith("##FASTA"): break
        if l[0] in "#\n": continue
        t = l.rstrip("\n").split("\t")
        if len(t) == 9: yield t

def transcripts(path):
    """every transcript with coding sequence: {transcript: (seq, strand, [(start, end, phase)], gene)}, {gene: attributes}"""
    par, info, cds, gene_of, pseudo = {}, {}, collections.OrderedDict(), {}, set()
    for q, _, kind, a, b, _, d, ph, at in rows(path):
        if "=" not in at.split(";")[0]:                                       # GTF
            if kind not in ("CDS", "stop_codon"): continue
            x = dict(re.findall(r'(\w+) "([^"]*)"', at)); t = x.get("transcript_id") or at.strip(); g = x.get("gene_id") or re.sub(r"\.t\d+$", "", t)
            gene_of[t, q] = g; info.setdefault(g, {"Name": x.get("gene_name", g)}); k = (t, q)
        else:
            x = dict(y.strip().split("=", 1) for y in at.split(";") if "=" in y)
            if kind != "CDS":
                if "ID" in x:
                    par[x["ID"]] = x.get("Parent", "").split(",")[0]
                    info.setdefault(x["ID"], {k: unquote(x[k]) for k in ("Name", "gene", "symbol", "product", "Note", "gene_biotype", "biotype", "locus_type", "locus_tag") if k in x} | {"type": kind})
                    if x.get("pseudo") == "true" or "pseudogen" in kind: pseudo.add(x["ID"])
                continue
            if x.get("pseudo") == "true": continue
            k = None
            for p in x.get("Parent", x.get("ID", "?")).split(","):
                r = cds.setdefault((p, q), (q, set(), [])); r[1].add(d); r[2].append((int(a) - 1, int(b), int(ph) if ph.isdigit() else 0))
                if "product" in x: info.setdefault(p, {}).setdefault("product", unquote(x["product"]))
            continue
        r = cds.setdefault(k, (q, set(), [])); r[1].add(d); r[2].append((int(a) - 1, int(b), int(ph) if ph.isdigit() else 0))
    out = {}
    for (t, q), (_, ds, v) in cds.items():
        if len(ds) != 1: continue
        g = gene_of.get((t, q)); up = t
        if g is None:
            g = t
            for _ in range(5):
                if g in pseudo: break
                if not par.get(g): break
                g = par[g]
        if g in pseudo or up in pseudo: continue
        v = sorted(set(v)); m = [list(v[0])]
        for a, b, p in v[1:]:                                                # a stop codon beside its CDS in GTF; overlaps
            if a <= m[-1][1]: m[-1][1] = max(b, m[-1][1]); m[-1][2] = p if min(ds) == "-" and b >= m[-1][1] else m[-1][2]
            else: m.append([a, b, p])
        out[t, q] = (q, min(ds), [tuple(x) for x in m], g)
    return out, info

def match(tx, fa):
    """{name in the gene file: name in the genome} where the gene file has names of its own"""
    todo = collections.defaultdict(list)
    for q, d, v, _ in tx.values():
        if q not in fa: todo[q].append((d, v))
    if not todo or len(todo) < .5 * len({v[0] for v in tx.values()}): return {}, []
    log, take = [], {}
    for q, v in todo.items():
        need = max(x[-1][1] for _, x in v); sites = []
        for d, x in v:
            for (a, b, _), (c, _, _) in zip(x, x[1:]):
                if c - b > 20: sites.append((b, c - 2, d))
            sites.append((x[0][0], None, "start" if d == "+" else "stop-")); sites.append((x[-1][1] - 3, None, "stop" if d == "+" else "start-"))
        sites = sites[::max(1, len(sites) // 60)]; score = []
        for k, n in fa.len.items():
            if n < need: continue
            ok = 0
            for a, b, d in sites:
                s = fa.get(k, a, a + (3 if b is None else 2))
                if b is None: ok += s in {"start": ("ATG",), "stop": ("TAA", "TAG", "TGA"), "start-": ("CAT",), "stop-": ("TTA", "CTA", "TCA")}[d]
                else: ok += (s, fa.get(k, b, b + 2)) in ((("GT", "AG"), ("GC", "AG")) if d == "+" else (("CT", "AC"), ("CT", "GC")))
            score.append((ok / len(sites), k))
        score.sort(reverse=True); score += [(0, "-")] * 2
        good = score[0][0] >= .7 and score[0][0] - score[1][0] >= .3 and len(sites) >= 4
        log.append((q, score[0][1] if good else "-", len(sites), round(score[0][0], 3), round(score[1][0], 3)))
        if good: take[q] = score[0][1]
    twice = {k for k, n in collections.Counter(take.values()).items() if n > 1}
    return {q: k for q, k in take.items() if k not in twice}, log

def genes(path, fa):
    """[Gene] sorted by place, {what: count}, [rows about renamed sequences]"""
    tx, info = transcripts(path); new, log = match(tx, fa); n = collections.Counter(); best = {}
    for (t, _), (q, d, v, g) in tx.items():
        q = new.get(q, q)
        if q not in fa: n["transcripts on sequences that are not in the genome"] += 1; continue
        if v[-1][1] > fa.len[q]: n["transcripts beyond the end of their sequence"] += 1; continue
        n["transcripts"] += 1; best.setdefault((g, q), []).append((sum(b - a for a, b, _ in v), t, d, v))
    out = []; used = collections.Counter()
    for (g, q), w in best.items():
        # one name at several places (UCSC): places that do not overlap are genes of their own
        w.sort(key=lambda x: (x[3][0][0], x[3][-1][1], x[1])); loci = []
        for x in w:
            if loci and x[3][0][0] < loci[-1][0] and loci[-1][2] == x[2]: loci[-1][0] = max(loci[-1][0], x[3][-1][1]); loci[-1][1].append(x)
            else: loci.append([x[3][-1][1], [x], x[2]])
        for _, y, _ in loci:
            L, t, d, v = min(y, key=lambda x: (-x[0], x[1])); o = Gene(); used[g] += 1; i = {**info.get(g, {})}; p = info.get(t, {})
            o.id = g if used[g] == 1 else f"{g}@{used[g]}"; o.seq, o.strand, o.tx = q, d, t; o.cds = [(a, b) for a, b, _ in v]; o.phase = v[0][2] if d == "+" else v[-1][2]
            o.name = i.get("symbol") or i.get("gene") or i.get("Name") or g; o.note = p.get("product") or i.get("product") or i.get("Note") or p.get("Note") or "-"
            o.biotype = i.get("gene_biotype") or i.get("biotype") or i.get("locus_type") or i.get("type", "-"); out.append(o)
    out.sort(key=lambda g: (g.seq, g.cds[0][0], g.cds[-1][1], g.id)); n["genes"] = len(out)
    return out, n, log

def check(gs, fa):
    """how many models are sound"""
    n = collections.Counter()
    for g in gs:
        p = g.protein(fa); s = g.spliced(fa); n["genes"] += 1; n["starts with ATG"] += s[:3] == "ATG"; n["ends with a stop"] += p[-1:] == "*"; n["stop inside"] += "*" in p[:-1]; n["length not a multiple of 3"] += (len(s) - g.phase) % 3 != 0
    return n

TANDEM = re.compile(r"^(simple|low_complexity|tandem_repeat|tandem$|microsat|ssr)", re.I)
def op(f): return gzip.open(f, "rb") if open(f, "rb").read(2) == b"\x1f\x8b" else open(f, "rb")
def fasta(f):
    n, v = None, []
    for l in op(f):
        if l[:1] == b">":
            if n: yield n, b"".join(v)
            n, v = l[1:].split()[0].decode(), []
        else: v.append(l.rstrip())
    if n: yield n, b"".join(v)
def annotation(f, all=False):
    """rows of an .out or GFF3 file that are no simple or tandem repeats (or all of them): {sequence: [(start, end)]}"""
    R = collections.defaultdict(list)
    for l in op(f):
        l = l.decode(errors="replace")
        if l[0] == "#" or not l.strip(): continue
        t = l.rstrip("\n").split("\t")
        if len(t) >= 9 and t[3].isdigit():
            at = dict(x.split("=", 1) for x in t[8].split(";") if "=" in x)
            if at.get("Parent") or at.get("Coding") == "yes": continue         # parts of a row; rows that are listed but not masked
            c = at.get("Classification") or at.get("classification") or at.get("class") or t[2]; q, b, e = t[0], int(t[3]) - 1, int(t[4])
        else:
            w = l.split()
            if len(w) < 11 or not w[0].isdigit(): continue
            q, b, e, c = w[4], int(w[5]) - 1, int(w[6]), w[10]
        if all or not TANDEM.match(c): R[q].append((b, e))
    return R

# core domains of transposons in the profiles of gene_db.py; the others occur in host proteins, too (see gene_groups.py)
CORE = re.compile(r"(-(RT|INT|TPase|GAG|YR)x*|Helitron-HEL1)$|^GyDB2\.(RT|INT|GAG|ENV)_")
# these speak for a transposon only if no known host protein explains them
WEAK = re.compile(r"^REXdb.*(-a?RH|LINE-ENDO|Helitron-HEL2)x*$")
LONGEST = 100_000      # residues; hmmsearch refuses to go on at a longer protein
def hmmsearch(faa, hmm, threads, tmp, *how):
    """rows of hmmsearch, --tblout or --domtblout with further options. It gains little from more than two threads, so the profiles are dealt
    out to several of them; E-values depend on the number of proteins alone, and so the result is the same. A search that breaks off stops all.
    Proteins that are too long for it are left out; no transposon and no single-copy gene is of that size"""
    faa = short_enough(faa, tmp)
    k = max(1, int(threads) // 2); H = [x + "//\n" for x in open(hmm).read().split("//\n") if x.strip()]; f = [f"{tmp}/{os.path.basename(hmm)}.{i}" for i in range(min(k, len(H)))]
    for i, x in enumerate(f):
        with open(x + ".hmm", "w") as o: o.write("".join(H[i::len(f)]))
    def one(x): subprocess.run(["hmmsearch", "--cpu", str(min(2, int(threads))), "--noali", *how, x + ".rows", x + ".hmm", faa], check=True, stdout=subprocess.DEVNULL)
    with concurrent.futures.ThreadPoolExecutor(len(f)) as ex: list(ex.map(one, f))
    R = [l for x in f for l in open(x + ".rows") if l[0] != "#"]
    for x in f: os.remove(x + ".hmm"); os.remove(x + ".rows")
    return R
def short_enough(faa, tmp):
    """the file itself, or a copy without the proteins longer than LONGEST"""
    long, name, n = set(), None, 0
    with open(faa) as f:
        for l in f:
            if l[0] == ">": name, n = l, 0
            else:
                n += len(l) - 1
                if n > LONGEST: long.add(name)
    if not long: return faa
    print(f"{len(long)} proteins of more than {LONGEST} residues left out of {faa}:", ", ".join(sorted(x[1:].split()[0] for x in long)), file=sys.stderr)
    out = os.path.join(tmp, "short.faa")
    with open(faa) as f, open(out, "w") as o:
        for l in f:
            if l[0] == ">": keep = l not in long
            if keep: o.write(l)
    return out
def core_rows(faa, hmm, threads, tmp): return hmmsearch(faa, hmm, threads, tmp, "-E", "1e-4", "-Z", "50000", "--domtblout")
def best_core(lines, want=CORE):
    """{protein: (bits, profile, share of the protein)}: best core domain"""
    best = {}; span = collections.defaultdict(list)
    for l in lines:
        w = l.split(); m = w[3]
        if want.search(m) and float(w[12]) <= 1e-3 and float(w[6]) <= 1e-5: span[w[0], m].append((int(w[15]), int(w[16]), int(w[5]), float(w[7]), int(w[18]) - int(w[17]) + 1, int(w[2])))
    for (q, m), v in span.items():         # pieces of one domain count together
        v.sort(); n = 0; end = 0
        for s, e, *_ in v: n += max(0, e - max(end, s - 1)); end = max(end, e)
        if n >= .4 * v[0][2] and n >= 50 and (v[0][3], m) > best.get(q, (0,))[:2]: best[q] = (v[0][3], m, sum(x[4] for x in v) / v[0][5])
    return best
def core_domains(faa, hmm, threads, tmp, want=CORE): return best_core(core_rows(faa, hmm, threads, tmp), want)

def over_blocks(n, X, boot=2000, seed=1):
    """paired bootstrap over blocks of a genome. n: reference genes per block; X[mask]: found reference genes, judged predictions,
    transposons and right predictions per block. Yields mask, mask, measure, both values, and a 95 % interval of their difference.
    The percentile interval is widened by what a sample of so few blocks understates, as Student's t does for a mean"""
    import numpy as np
    n = np.asarray(n, float); X = np.asarray(X, float); on = (n > 0) | (X.sum((0, 1)) > 0); n, X = n[on], X[:, :, on]; B = len(n); rng = np.random.default_rng(seed)
    def values(w):
        s = X @ w; g = n @ w; sn = s[:, 0] / np.maximum(g, 1); pr = s[:, 3] / np.maximum(s[:, 1] + s[:, 2], 1); return np.stack([sn, pr, 2 * sn * pr / np.maximum(sn + pr, 1e-9)])
    v = values(np.ones((B, 1)))[:, :, 0]; r = np.concatenate([values(rng.multinomial(B, np.full(B, 1 / B), min(100, boot - i)).T) for i in range(0, boot, 100)], 2)
    k = max(1, B - 1); wide = (B / k) ** .5 * (1 + (1.96 ** 2 + 1) / (4 * k))                                  # t over normal quantile, first order
    for i, j in ((i, j) for i in range(len(X)) for j in range(i + 1, len(X))):
        for m, what in enumerate(("gene_sn", "precision_all", "f1_all")):
            d = v[m, i] - v[m, j]; lo, hi = np.percentile(r[m, i] - r[m, j], [2.5, 97.5]); yield i, j, what, v[m, i], v[m, j], d + wide * (lo - d), d + wide * (hi - d)

if __name__ == "__main__":
    fa = Fasta(sys.argv[1]); gs, n, log = genes(sys.argv[2], fa); print(dict(n))
    for x in log: print(*x, sep="\t")
    print(dict(check(gs, fa))); print(collections.Counter(g.biotype for g in gs).most_common(6))
    for g in gs[:3]: print(g.id, g.name, g.seq, g.strand, g.cds[:3], g.note[:60], g.protein(fa)[:40])
