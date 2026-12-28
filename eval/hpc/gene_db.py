#!/usr/bin/env python3
"""gene_db.py relatives PARTITION.fa.gz TAXDUMP_DIR OUT.fa [N=200]    proteins of N species spread over the tree
gene_db.py swissprot uniprot_sprot.fasta.gz TAXDUMP_DIR OUT.fa          reviewed proteins of eukaryotes and retroviruses
gene_db.py te OUT.hmm FILE.hmm...                                      core domains of transposons; WEAK.hmm beside it (see gene_groups.py)
gene_db.py lineage TAXDUMP_DIR OUT.tsv                                order, class and phylum of the genomes in gene_sets.tsv
gene_db.py core PROTEINS.fa TE.hmm OUT.tsv THREADS                     which of these proteins have a core domain of a transposon

Protein sets for gene_groups.py. The first takes one species per genus, as each genus gives one vote, and spreads the
choice: first one genus per family, families in turn over orders, orders over classes; families of the tested genomes
(gene_sets.tsv) are always there, with up to four genera. Every record becomes ">Genus|Family|name". Within a genus the
species with the median number of residues is taken: neither the poorest annotation nor one bloated with transposons.
Writes OUT.tsv beside it (species, genus, family, proteins; for Swiss-Prot name, genus, description)."""
import collections, gzip, itertools, os, re, sys, tempfile
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
def taxa(d, want):
    new = {}
    for l in open(d + "/merged.dmp"):
        a, b = l.split("|")[:2]; new[a.strip()] = b.strip()
    need = {new.get(w, w) for w in want}; T = {}
    for l in open(d + "/rankedlineage.dmp"):
        k = l[:l.index("|")].strip()
        if k in need: T[k] = [x.strip() for x in l.split("|")]              # id, name, species, genus, family, order, class, phylum, kingdom, ...
    return {w: T[new.get(w, w)] for w in want if new.get(w, w) in T}
def word(s): return re.sub(r"[^A-Za-z0-9.\-]", "_", s) or "none"

def relatives(src, tax, out, n=200):
    n = int(n); count = collections.Counter()
    if os.path.exists(src + ".species"): count.update({l.split("\t")[0]: int(l.split("\t")[1]) for l in open(src + ".species")})
    else:
        k = None
        for l in gzip.open(src, "rb"):
            if l[:1] == b">": k = l[1:l.index(b":")]
            else: count[k] += len(l) - 1
        count = collections.Counter({k.decode(): v for k, v in count.items()})
        with open(src + ".species.part", "w") as o: o.writelines(f"{k}\t{v}\n" for k, v in sorted(count.items()))
        os.replace(src + ".species.part", src + ".species")
    T = taxa(tax, {k.split("_")[0] for k in count}); gen = collections.defaultdict(list)
    for k, v in count.items():
        t = T.get(k.split("_")[0])
        if t: g = t[3] or t[1].split()[0]; gen[g].append((v, k, t[4] or t[5] or g, t[5] or t[6] or "-", t[6] or t[7] or "-", t[1]))
    pick = {}
    for g, v in gen.items(): v.sort(); pick[g] = v[len(v) // 2]
    here = os.path.dirname(os.path.abspath(__file__)); own = {l.split("\t")[1] for l in open(here + "/gene_sets.tsv") if l[0] != "#"}
    fam = collections.defaultdict(list)
    for g in sorted(pick): fam[pick[g][4], pick[g][3], pick[g][2]].append(g)
    # rank within family, family within order, order within class: small numbers first
    of = collections.defaultdict(list); oc = collections.defaultdict(list)
    for c, o, f in sorted(fam): of[c, o].append(f)
    for c, o in sorted(of): oc[c].append(o)
    rank = {g: (i, of[c, o].index(f), oc[c].index(o), c, o, f, g) for (c, o, f), v in fam.items() for i, g in enumerate(v)}
    first = [g for g in pick if pick[g][2] in own and rank[g][0] < 4]
    chosen = sorted(first, key=rank.get) + [g for g in sorted(pick, key=rank.get) if g not in set(first)]; chosen = chosen[:max(n, len(first))]
    name = {pick[g][1].encode(): f">{word(g)}|{word(pick[g][2])}|".encode() for g in chosen}; m = collections.Counter(); p = None
    with open(out + ".part", "wb") as o:
        for l in gzip.open(src, "rb"):
            if l[:1] == b">":
                k = l[1:l.index(b":")]; p = name.get(k)
                if p: o.write(p + l[1:].split()[0].replace(b":", b"_") + b"\n"); m[k] += 1
            elif p: o.write(l)
    with open(out + ".tsv", "w") as o:
        for g in chosen: v, k, f, od, c, s = pick[g]; print(s, g, f, od, c, m[k.encode()], v, sep="\t", file=o)
    if min(m.values(), default=0) == 0 or len(m) != len(chosen): sys.exit("a chosen species has no proteins")
    os.replace(out + ".part", out); print(out, len(chosen), "species,", sum(m.values()), "proteins,", sum(pick[g][0] for g in chosen), "residues")

def swissprot(src, tax, out):
    ox = {re.search(r" OX=(\d+)", l)[1] for l in gzip.open(src, "rt") if l[0] == ">"}; T = taxa(tax, ox); keep = False; n = collections.Counter()
    with open(out + ".part", "w") as o, open(out + ".tsv", "w") as tab:
        for l in gzip.open(src, "rt"):
            if l[0] == ">":
                t = T.get(re.search(r" OX=(\d+)", l)[1]); virus = t is not None and "Ortervirales" in t; keep = virus or t is not None and "Eukaryota" in t
                if keep:
                    i = l.split("|")[2].split()[0]; d = l.rstrip("\n").split(" ", 1)[1].split(" OS=")[0]; n["virus" if virus else "eukaryote"] += 1
                    g = re.search(r" GN=(\S+)", l); o.write(f">{i}\n"); print(i, "retrovirus" if virus else t[3] or t[1].split()[0], d, g[1] if g else "-", sep="\t", file=tab)
            elif keep: o.write(l)
    os.replace(out + ".part", out); print(out, dict(n))

def te(out, *files):
    from gene_models import CORE, WEAK
    n = collections.Counter(); seen = set(); weak = os.path.dirname(os.path.abspath(out)) + "/weak.hmm"
    with open(out + ".part", "w") as core, open(weak, "w") as rest:
        for f in files:
            for r in open(f).read().split("//\n"):
                if not r.strip(): continue
                m = re.search(r"^NAME +(.*)$", r, re.M)[1].strip(); src = os.path.basename(f).split("_")[0].split(".")[0]; w = word(m.replace("/", ".").replace(":", "."))
                w = f"{src}.{w}"; k = w
                while k in seen: k += "x"
                o = core if CORE.search(k) else rest if WEAK.search(k) else None         # what hosts have as well is not asked for
                if o is None: continue
                seen.add(k); o.write(re.sub(r"^NAME .*$", "NAME  " + k, r, flags=re.M) + "//\n"); n[src, "core" if o is core else "weak"] += 1
    os.replace(out + ".part", out); print(out, dict(n))
def lineage(d, out):
    here = os.path.dirname(os.path.abspath(__file__)); own = [l.split("\t")[:2] for l in open(here + "/gene_sets.tsv") if l[0] != "#"][1:]; need = {f for _, f in own}; L = {}
    for l in open(d + "/rankedlineage.dmp"):
        t = [x.strip() for x in l.split("|")]
        if t[1] in need: L[t[1]] = [t[1], *(x or "-" for x in t[5:8])]
    if need - set(L): sys.exit(f"no lineage for {need - set(L)}")
    with open(out, "w") as o: o.writelines("\t".join([k] + L[f]) + "\n" for k, f in own)

def core(faa, hmm, out, threads):
    from gene_models import core_domains
    with tempfile.TemporaryDirectory(dir=os.path.dirname(os.path.abspath(out))) as t: r = core_domains(faa, hmm, threads, t)
    if not r: sys.exit("no core domain at all")
    with open(out + ".part", "w") as o: o.writelines(f"{k}\t{v[1]}\t{v[0]}\t{v[2]:.2f}\n" for k, v in sorted(r.items()))
    os.replace(out + ".part", out); print(out, len(r))
if __name__ == "__main__": {"core": core, "lineage": lineage, "relatives": relatives, "swissprot": swissprot, "te": te}[sys.argv[1]](*sys.argv[2:])
