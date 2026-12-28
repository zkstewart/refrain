#!/usr/bin/env python3
"""holdout_sources.py filter SRC TAXDUMP_DIR ORDER|none OUT   the sources of the built-in profiles without one order of species
   holdout_sources.py names PEPS CONSENSI TAXDUMP_DIR ORDER OUT.peps OUT.consensi   the same for the two libraries of RepeatClassifier
   holdout_sources.py cds OUT.fa OUT.faa IN.fna.gz...        longest coding sequence of each gene of RefSeq files, and its protein

Left out is every sequence whose species belongs to the order (NCBI taxonomy), every one filed under a larger group
that the order belongs to ("Eutheria" for the mouse: such a family is one of the mouse, too), every virus (its host is not
told, and some retroviruses are part of the genome of theirs), and every one whose species is not known. OUT/left_out.tsv lists them all, OUT/counts.tsv sums them up.
SRC holds dfam.embl.gz, dfam.fa (of dfam_fasta.py), repbase/*.ref, RepeatPeps.lib and citrus.fa."""
import collections, glob, gzip, os, re, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); from taxa import *

def filtered(src, tax, order, out):
    dfam = {}                                               # accession -> species, sometimes several, and the group above
    for l in gzip.open(src + "/dfam.embl.gz", "rt"):
        k = l[:2]
        if k == "ID": v = dfam.setdefault(l.split()[1].strip(";"), ([], []))
        elif k == "OS": v[0].append(l[5:].strip())
        elif k == "OC": v[1].append(l[5:].strip())
    up = {a: " ".join(c).rstrip(".").split("; ")[-1] for a, (_, c) in dfam.items()}
    ref = sorted(glob.glob(src + "/repbase/*.ref")); peps = lambda h: (re.findall(r"\[([^]]*)\]", h) or [""])[-1]
    third = lambda h: (h.split("\t") + ["", ""])[2].strip()
    names = {s for v, _ in dfam.values() for s in v} | set(up.values()) | {"Citrus"}
    for p in ref: names |= {third(l.rstrip("\n")) for l in open(p, errors="replace") if l[0] == ">"}
    names |= {peps(l) for l in open(src + "/RepeatPeps.lib") if l[0] == ">"}
    T = Taxa(tax, names); held = Held(T, T.order_named(order)) if order != "none" else None
    memo, n = {}, collections.Counter(); log = open(out + "/left_out.tsv", "w")
    def drop(source, name, species, above=""):
        k = (tuple(species), above)
        if k not in memo:
            v = [T.find(s) for s in species]
            if not all(v) or not v: v = v + [T.find(above)] if above and T.find(above) else [[]]
            w = [held.why(x) for x in v if x or len(v) == 1] if held else [None]
            memo[k] = next((x for x in ("group", "larger group", "virus", "species unknown") if x in w), None)
        w = memo[k]; n[source, w or "kept"] += 1
        if w: print(source, name, "; ".join(species) or "?", w, sep="\t", file=log)
        return w
    def copy(p, o, f):
        with open(p, errors="replace") as i, open(o, "w") as z:
            on = False
            for l in i:
                if l[0] == ">": on = not f(l[1:].rstrip("\n"))
                if on: z.write(l)
    copy(src + "/dfam.fa", out + "/dfam.fa", lambda h: drop("Dfam", h.split()[0], dfam[h.split("|")[0]][0], up[h.split("|")[0]]))
    os.makedirs(out + "/repbase", exist_ok=True)
    for p in ref: copy(p, f"{out}/repbase/{os.path.basename(p)}", lambda h: drop("Repbase", h.split("\t")[0], [third(h)] if third(h) else []))
    copy(src + "/RepeatPeps.lib", out + "/RepeatPeps.lib", lambda h: drop("RepeatPeps", h.split()[0], [peps(h)] if peps(h) else []))
    copy(src + "/citrus.fa", out + "/citrus.fa", lambda h: drop("Citrus", h.split()[0], ["Citrus"]))
    # the library gives its classes as part of the names, in the code of Wicker et al.
    M = {"DTA": "DNA/hAT", "DTC": "DNA/CMC-EnSpm", "DTH": "DNA/PIF-Harbinger", "DTM": "DNA/MULE-MuDR", "DTT": "DNA/TcMar", "DHX": "RC/Helitron", "EVE": "Other/EVE", "RIX": "LINE/Unknown", "RLC": "LTR/Copia", "RLG": "LTR/Gypsy"}
    with open(out + "/citrus_class.tsv", "w") as o:
        for l in open(out + "/citrus.fa"):
            if l[0] == ">": i = l[1:].split()[0]; o.write(f"{i}\t{next((M[x] for x in i.split('_') if x in M), 'Unknown')}\n")
    with open(out + "/counts.tsv", "w") as o:
        for (s, w), k in sorted(n.items()): print(order, s, w, k, sep="\t", file=o)
    if held and not n["RepeatPeps", "kept"] + n["Dfam", "kept"]: sys.exit("nothing left")

def names(peps, cons, tax, order, opeps, ocons):
    ptax = lambda h: (re.findall(r"\[([^]]*)\]", h) or [""])[-1:]
    ctax = lambda h: [x[1:].replace("_", " ") for x in h.split()[1:] if x[0] == "@"]
    T = Taxa(tax, {s for p, f in ((peps, ptax), (cons, ctax)) for l in open(p) if l[0] == ">" for s in f(l)})
    held = Held(T, T.order_named(order)); n = collections.Counter()
    for p, o, f in ((peps, opeps, ptax), (cons, ocons, ctax)):
        with open(o, "w") as z:
            for l in open(p):
                if l[0] == ">": w = [held.why(T.find(s)) for s in f(l) or [""]]; w = next((x for x in w if x), "kept"); n[os.path.basename(o), w] += 1
                if w == "kept": z.write(l)
    for k, v in sorted(n.items()): print(order, *k, v, sep="\t")

def cds(fa, faa, *src):
    B = "TCAG"; T = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
    C = {a + b + c: T[16 * i + 4 * j + k] for i, a in enumerate(B) for j, b in enumerate(B) for k, c in enumerate(B)}
    with open(fa, "w") as o, open(faa, "w") as q:
        for k, p in enumerate(src):
            best = {}
            for h, s in fasta(gzip.open(p, "rt")):
                g = re.search(r"\[db_xref=[^]]*GeneID:(\d+)", h) or re.search(r"\[(?:locus_tag|gene)=([^]]+)", h); s = s.replace("\n", "").upper()
                if g and "[pseudo=true]" not in h and len(s) >= 150 and len(s) > len(best.get(g[1], "")): best[g[1]] = s
            for g, s in best.items():
                o.write(f">g{k}_{g}\n{s}\n"); q.write(f">g{k}_{g}\n{''.join(C.get(s[i:i + 3], 'X') for i in range(0, len(s) - 2, 3)).rstrip('*').replace('*', 'X')}\n")
            print(os.path.basename(p), len(best), "genes", file=sys.stderr)

if sys.argv[1:2] == ["filter"]: filtered(*sys.argv[2:])
elif sys.argv[1:2] == ["names"]: names(*sys.argv[2:])
elif sys.argv[1:2] == ["cds"]: cds(*sys.argv[2:])
else: sys.exit(__doc__)
