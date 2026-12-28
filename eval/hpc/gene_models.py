#!/usr/bin/env python3
"""gene_models.py GENOME.fa GENES[.gz]: coding genes of any gene file, one transcript per gene, and what is wrong with them.

Shared by gene_groups.py, hidden_genes.py and score_genes.py. Reads the GFF3 of NCBI, WormBase/CaeNDR, Araport, MSU,
AUGUSTUS and Blumeria, and the GTF of UCSC. A gene is what the parents of its CDS rows lead to; of its transcripts the one
with the longest coding sequence counts. Left out: pseudogenes, sequences that are not in the genome (organelles),
transcripts spliced from both strands. If a gene file names its sequences in its own way (Blumeria), they are matched to
the genome by what the gene models themselves demand: introns GT-AG, a start and a stop."""
import collections, gzip, mmap, os, re, subprocess, sys
from urllib.parse import unquote
AA = dict(zip([a + b + c for a in "TCAG" for b in "TCAG" for c in "TCAG"], "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"))
RC = str.maketrans("ACGTN", "TGCAN")

def text(p):
    return gzip.open(p, "rt", errors="replace") if open(p, "rb").read(2) == b"\x1f\x8b" else open(p, errors="replace")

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

# core domains of transposons in the profiles of gene_db.py; the others occur in host proteins, too (see gene_groups.py)
CORE = re.compile(r"(-(RT|INT|TPase|GAG|YR)x*|Helitron-HEL1)$|^GyDB2\.(RT|INT|GAG|ENV)_")
def core_domains(faa, hmm, threads, tmp):
    """{protein: (bits, profile, share of the protein)}: best core domain"""
    t = f"{tmp}/{os.path.basename(faa)}.dom"; subprocess.run(["hmmsearch", "--cpu", str(threads), "--noali", "-E", "1e-4", "-Z", "50000", "--domtblout", t, hmm, faa], check=True, stdout=subprocess.DEVNULL); best = {}
    span = collections.defaultdict(list)
    for l in open(t):
        if l[0] == "#": continue
        w = l.split(); m = w[3]
        if CORE.search(m) and float(w[12]) <= 1e-3 and float(w[6]) <= 1e-5: span[w[0], m].append((int(w[15]), int(w[16]), int(w[5]), float(w[7]), int(w[18]) - int(w[17]) + 1, int(w[2])))
    for (q, m), v in span.items():         # pieces of one domain count together
        v.sort(); n = 0; end = 0
        for s, e, *_ in v: n += max(0, e - max(end, s - 1)); end = max(end, e)
        if n >= .4 * v[0][2] and n >= 50 and (q not in best or best[q][0] < v[0][3]): best[q] = (v[0][3], m, sum(x[4] for x in v) / v[0][5])
    return best

if __name__ == "__main__":
    fa = Fasta(sys.argv[1]); gs, n, log = genes(sys.argv[2], fa); print(dict(n))
    for x in log: print(*x, sep="\t")
    print(dict(check(gs, fa))); print(collections.Counter(g.biotype for g in gs).most_common(6))
    for g in gs[:3]: print(g.id, g.name, g.seq, g.strand, g.cds[:3], g.note[:60], g.protein(fa)[:40])
