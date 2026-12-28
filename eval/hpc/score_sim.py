#!/usr/bin/env python3
"""score_sim.py inputs KEY HOSTS.tsv OUTDIR     what the scoring programs read, made from the truth of simulate.sh in $W/genomes/KEY
score_sim.py result OUTDIR                  the figures of score_sim.sh in one table: a line per measure, a column per arm

truth.out    t.truth.out with the completeness of t.truth.bed as position in the model (thousandths), summed over the pieces of
             one element, so that an element cut in two by another one is not two fragments. bases.py then counts by it.
KEY.groups.bed  the host genes for hidden_genes.py: group 2 if the family has five or more members in the genome, else 3
hosts.tsv    their families, over which hidden_genes.py draws its intervals"""
import collections, os, sys


def table(p):
    r = [l.rstrip("\n").split("\t") for l in open(p)]; return [dict(zip(r[0], x)) for x in r[1:]]


def inputs(key, hosts, out):
    d = f"{os.environ['W']}/genomes/{key}/t."
    if not key.endswith("_null"):
        head, *rows = [l.split() for l in open(d + "truth.out")][1:]; B = [l.rstrip("\n").split("\t") for l in open(d + "truth.bed")]; C = collections.Counter(); known = set()
        if not rows or [(r[4], int(r[5]) - 1, r[6], r[9]) for r in rows] != [(b[0], int(b[1]), b[2], b[4]) for b in B]: sys.exit(f"{d}truth.out and {d}truth.bed do not describe the same copies")
        for r, b in zip(rows, B):
            if float(b[7]) >= 0: C[r[14]] += float(b[7]); known.add(r[14])
        with open(out + "/truth.out", "w") as o:
            for r in rows:
                k = max(1, min(1000, round(10 * C[r[14]]))) if r[14] in known else 0; v = (1, k, f"({1000 - k})") if k else (0, 0, "(0)")
                print(*r[:11], *(v if r[8] == "+" else v[::-1]), r[14], file=o)
    H = table(hosts); size = collections.Counter(h["family"] for h in H); fam = {h["gene"]: h["family"] for h in H}; seen = set()
    with open(f"{out}/{key}.groups.bed", "w") as o:
        for l in open(d + "genes.bed"):
            q, b, e, g, _, s = l.rstrip("\n").split("\t"); seen.add(g)
            if g not in fam: sys.exit(f"{g} of {d}genes.bed is not in {hosts}: another genome?")
            print(q, b, e, g, 2 if size[fam[g]] >= 5 else 3, s, sep="\t", file=o)
    if not seen: sys.exit(d + "genes.bed is empty")
    with open(out + "/hosts.tsv", "w") as o:
        print("gene\tfamily", file=o); o.writelines(f"{g}\t{f}\n" for g, f in fam.items())
    print(f"{len(seen)} host genes, {sum(size[fam[g]] >= 5 for g in seen)} of them in families of five or more")


def result(out):
    arms = [r["arm"] for r in table(out + "/arms.tsv") if r["arm"] != "truth"]; T = collections.OrderedDict(); null = not os.path.exists(out + "/truth.out")
    def put(m, a, v):
        if a in arms: T.setdefault(m, {})[a] = v
    pc = lambda x: f"{100 * float(x):.2f}" if x != "-" else "-"
    B = {(r["view"], r["arm"]): r for r in table(out + "/bases/bases.tsv")}; H = table(out + "/hidden.summary.tsv")
    if null:
        F = {r["arm"]: r["masked_bp"] for r in table(out + "/bases_trf/bases.tsv") if r["view"] == "main"}
        for a in arms:
            M = table(f"{out}/models.{a}.tsv"); on = [r for r in M if int(r["genome_bp"])]; put("models in the library, from 11 bases on", a, len(M)); put("of these without a base in the genome", a, len(M) - len(on))
            k = sum(float(r["in_arrays"]) < .5 for r in on); put("of these mostly in tandem arrays, which are there", a, len(on) - k); put("false families", a, k)
            for v, n in (("main", "bases masked as interspersed outside arrays, all false"), ("hidden", "all bases masked, simple repeats included")): put(n, a, B[v, a]["masked_bp"])
            put("bases masked as interspersed outside arrays of Tandem Repeats Finder alone", a, F[a])
    else:
        for a in arms:
            r = B["main", a]; put("masked bases", a, r["masked_bp"]); [put(m, a, r[m]) for m in ("sensitivity", "precision", "F1")]
        for r in table(out + "/bases/ages.tsv"):
            if r["class"] == "all": put(f"found of bases at {r['divergence']} divergence", r["arm"], r["found"])
        for r in table(out + "/bases/completeness.tsv"): put(f"found of bases, copy holds {r['share_of_model'].replace('not known', 'an unknown share')} of its family", r["arm"], r["found"])
    for v, n in (("every", "all lower case"), ("named", "without what the tool calls simple or tandem"), ("outside", "outside arrays")):
        for k, g in (("1-3 host genes", ""), ("2 large families", ", families of five or more")):
            for r in H:
                if r["group"] == k and r["view"] == v:
                    if not g: put(f"coding bases hidden, {n}", r["mask"], r["hidden_bases"])
                    put(f"coding bases hidden, {n}{g}, %", r["mask"], r["hidden_pct"]); put(f"genes hidden by half or more, {n}{g}", r["mask"], r["genes_half"])
    if not null:
        for r in table(out + "/families.tsv"):
            if r["class"] == "all": put("families in the truth", r["library"], r["curated"]); [put(f"families {m}", r["library"], r[m]) for m in ("perfect", "good", "present", "absent")]
    with open(out + "/result.tsv", "w") as o:
        print("measure", *arms, sep="\t", file=o)
        for m, v in T.items(): print(m, *(v.get(a, "-") for a in arms), sep="\t", file=o)


if __name__ == "__main__":
    if len(sys.argv) == 5 and sys.argv[1] == "inputs": inputs(*sys.argv[2:])
    elif len(sys.argv) == 3 and sys.argv[1] == "result": result(sys.argv[2])
    else: sys.exit(__doc__)
