#!/usr/bin/env python3
"""sim_genes.py BACKGROUND.fa GENES.tsv OUT_PREFIX --share PERCENT [--array PERCENT] [--large PERCENT] [--seed N]: put real host genes into
a background sequence, with their introns, as single genes, as families of paralogues and as tandem arrays.

No simulator of transposons plants genes, and hiding genes is the question this benchmark asks, so they are planted here.
The genes, their exons, introns and families come from a real genome (sim_source.py), never from a repeat library; introns
are filled with background sequence, so that transposons can later be inserted into them like anywhere else. That sequence
is taken away from the ends of the background, not copied: a copy would leave every intron in the genome twice, identical,
and the genome without transposons would be full of repeats.

Writes OUT_PREFIX.fa (background with the genes), OUT_PREFIX.bed (gene bodies, the start of a PrinTE run),
OUT_PREFIX.bodies.bed (gene bodies with the kind "host"), OUT_PREFIX.genes.bed (one row per coding exon, as
eval/gene_set.py writes it, which eval/cds.py reads), OUT_PREFIX.cds.bed (the same coding parts, four columns, for
eval/evaluate.py --cds) and OUT_PREFIX.genes.tsv (one row per planted gene: where, family, copies, source gene)."""
import argparse, collections, math, os, random, re, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from sim_families import rc


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("background"); p.add_argument("genes"); p.add_argument("out")
    p.add_argument("--share", type=float, required=True, help="percent of the result in gene bodies")
    p.add_argument("--array", type=float, default=25, help="percent of the genes that go into tandem arrays")
    p.add_argument("--large", type=float, default=50, help="percent of the gene bases taken from the largest families, the rest from families drawn at random, most of them single genes")
    p.add_argument("--seed", type=int, default=1); a = p.parse_args(); r = random.Random(a.seed)
    bg = {}; n = None
    for l in open(a.background):
        if l[0] == ">": n = l[1:].split()[0]; bg[n] = []
        else: bg[n].append(l.strip())
    bg = {k: "".join(v) for k, v in bg.items()}
    total = sum(map(len, bg.values()))
    G = [l.rstrip("\n").split("\t") for l in open(a.genes)]
    fam = collections.defaultdict(list)
    for g in G: fam[g[5]].append(g)
    want = a.share / 100 * total
    # half from the largest families (several members with relatives elsewhere are the real test), half from families at
    # random, as a genome has them; otherwise a source with many genes would give nothing but its few largest families
    order = sorted(fam.values(), key=lambda v: (-len(v), v[0][0])); got = 0; chosen = []; done = set()
    size = lambda g: sum(len(x) for x in g[8].split(",")) + sum(int(x) for x in g[7].split(",") if x != "-")
    for goal in (want * a.large / 100, want):
        for v in order:
            if got >= goal: break
            for g in v:
                if g[0] in done or got + size(g) > goal * 1.02: continue
                chosen.append((g, size(g))); done.add(g[0]); got += size(g)
        r.shuffle(order)
    r.shuffle(chosen); n_fam = collections.Counter(g[5] for g, _ in chosen)
    k = int(len(chosen) * a.array / 100)                 # tandem arrays: members of one family side by side
    by = collections.defaultdict(list)
    for g, b in chosen[:k]: by[g[5]].append((g, b))
    groups = [v for v in by.values()] + [[x] for x in chosen[k:]]
    r.shuffle(groups)
    # members of an array stand 1 to 10 kb apart, as neighbours in a genome do
    gap = {id(v): [r.randrange(1000, 10000) for _ in v[1:]] for v in groups}
    need = sum(int(x) for g, _ in chosen for x in g[7].split(",") if x != "-") + sum(map(sum, gap.values()))
    if need > .6 * total: sys.exit(f"introns and spacers need {need} of {total} bases of background")
    pool = []                                            # the end of every sequence, in proportion to its length
    for q in bg: c = math.ceil(len(bg[q]) * need / total); pool.append(bg[q][len(bg[q]) - c:]); bg[q] = bg[q][:len(bg[q]) - c]
    pool = "".join(pool); used = 0
    # where the groups go: at random points of the background, in order, never inside each other
    pts = collections.defaultdict(list); names = list(bg)
    w = [len(bg[x]) for x in names]
    for i in range(len(groups)): pts[r.choices(names, weights=w)[0]].append(i)
    at = 0; rows = []; cds = []; out = {}
    for q in names:
        s = bg[q]; cuts = sorted(r.sample(range(1000, len(s) - 1000), len(pts[q]))) if pts[q] else []
        parts = []; prev = 0; off = 0
        for cut, gi in zip(cuts, pts[q]):
            parts.append(s[prev:cut]); off += cut - prev; prev = cut
            for m, (g, body) in enumerate(groups[gi]):
                if m: x = gap[id(groups[gi])][m - 1]; parts.append(pool[used:used + x]); used += x; off += x
                name, strand, f, prod, introns, pieces, src = g[0], g[4], g[5], g[6], g[7], g[8], g[0]
                x = pieces.split(","); it = [int(y) for y in introns.split(",")] if introns != "-" else []
                seq = []; ex = []; g0 = off                  # g0: where this gene starts in the sequence being built
                for i, piece in enumerate(x):
                    if i:
                        seq.append(pool[used:used + it[i - 1]]); used += it[i - 1]; off += it[i - 1]
                    for part in re.findall("[a-z]+|[A-Z]+", piece):
                        if part.isupper(): ex.append((off, off + len(part)))
                        seq.append(part.upper()); off += len(part)
                z = "".join(seq)
                if strand == "-": z = rc(z); ex = [(g0 + off - e, g0 + off - b) for b, e in ex][::-1]
                parts.append(z)
                rows.append((q, g0, off, name, f, strand, n_fam[f], prod, src))
                cds += [(q, b, e, name) for b, e in ex]
                at += 1
        parts.append(s[prev:]); out[q] = "".join(parts)
    assert used <= len(pool), "the background for introns ran out"
    with open(a.out + ".fa.part", "w") as o:
        for q in names:
            o.write(f">{q}\n"); s = out[q]
            for i in range(0, len(s), 80): o.write(s[i:i + 80] + "\n")
    rows.sort(key=lambda x: (x[0], x[1]))
    strand = {r[3]: r[5] for r in rows}
    with open(a.out + ".bed", "w") as o, open(a.out + ".bodies.bed", "w") as h, open(a.out + ".genes.tsv", "w") as t:
        print("gene", "sequence", "start", "end", "strand", "family", "copies", "product", "source", sep="\t", file=t)
        for q, b, e, name, f, st, cp, prod, src in rows:
            print(q, b, e, name, sep="\t", file=o)                   # PrinTE reads this as the genes of its start genome
            print(q, b, e, name, "host", st, sep="\t", file=h)
            print(name, q, b, e, st, f, cp, prod or "-", src, sep="\t", file=t)
    with open(a.out + ".cds.bed", "w") as o, open(a.out + ".genes.bed", "w") as h:
        for q, b, e, name in sorted(cds):
            print(q, b, e, name, sep="\t", file=o)
            print(q, b, e, name, "host", strand[name], sep="\t", file=h)   # eval/gene_set.py's form: one row per coding exon
    os.replace(a.out + ".fa.part", a.out + ".fa")
    print(f"{a.out}: {len(rows)} genes of {len({x[4] for x in rows})} families ({sum(v == 1 for v in collections.Counter(x[4] for x in rows).values())} with one member) in {sum(map(len, out.values())) / 1e6:.1f} Mb "
          f"({100 * sum(e - b for _, b, e, *_ in rows) / sum(map(len, out.values())):.1f}% gene bodies, {len(cds)} coding parts, "
          f"{sum(len(v) for v in by.values() if len(v) > 1)} genes in {sum(len(v) > 1 for v in by.values())} tandem arrays)")


if __name__ == "__main__": main()
