#!/usr/bin/env python3
"""families.py split LIB.fa OUT.fa OUT.tsv LETTER THREADS     LTR elements taken apart into LTR and inner part; new names LETTER1, LETTER2 ...
families.py table CURATED.tsv TEST.tsv DIR OUT.tsv         results of the script of the RepeatModeler2 paper by class of the curated family

Libraries store LTR elements whole (refrain) or as LTR and inner part (RepeatModeler, most curated ones), and only equal pieces can
match "perfectly". So every library, the curated one too, is taken apart the same way: a model whose two ends are the same sequence
(80 bp or more at 75 % identity, within 20 bp of both ends, 100 bp or more between them) gives one LTR and one inner
part. Only the sequence decides, never a name. Tandem units (see library_quality.py) stay whole. The new names keep the script from tripping over odd characters."""
import collections, concurrent.futures, os, subprocess, sys, tempfile
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from annot import library, group
LEAVE = ("Simple", "Satellite", "RNA")       # not families of transposons; as in the benchmark of the paper


def ltr(s):
    """length of the first and start of the second LTR, or None"""
    from library_quality import period
    if len(s) < 500 or (len(s) <= 20000 and period(s)): return None
    with tempfile.NamedTemporaryFile("w", suffix=".fa", dir=os.environ.get("TMPDIR")) as f:
        k = min(len(s) // 2, 8000); f.write(f">a\n{s[:k]}\n"); f.flush()
        with tempfile.NamedTemporaryFile("w", suffix=".fa", dir=os.environ.get("TMPDIR")) as g:
            g.write(f">b\n{s[-k:]}\n"); g.flush()
            r = subprocess.run(["blastn", "-task", "blastn", "-query", f.name, "-subject", g.name, "-evalue", "1e-10", "-dust", "no", "-strand", "plus", "-outfmt", "6 qstart qend sstart send pident"], check=True, capture_output=True, text=True).stdout
    best = None
    for l in r.splitlines():
        b, e, x, y, i = l.split("\t"); b, e, x, y = int(b) - 1, int(e), len(s) - k + int(x) - 1, len(s) - k + int(y)
        if b <= 20 and y >= len(s) - 20 and e - b >= 80 and x - e >= 100 and float(i) >= 75 and (best is None or e > best[0]): best = (e, x)
    return best


if __name__ == "__main__":
    if sys.argv[1] == "split":
        lib, out, tab, letter, T = sys.argv[2:7]; L = library(lib); n = 0
        with concurrent.futures.ProcessPoolExecutor(int(T)) as ex: F = list(ex.map(ltr, [s for _, s in L.values()], chunksize=20))
        with open(out + ".part", "w") as o, open(tab, "w") as t:
            print("name\tmodel\tpart\tclass\tlength", file=t)
            for (k, (c, s)), f in zip(L.items(), F):
                if group(c) in LEAVE: continue
                for part, x in ((("LTR", s[:f[0]]), ("inner", s[f[0]:f[1]])) if f else (("whole", s),)):
                    n += 1; o.write(f">{letter}{n}#{c}\n{x}\n"); print(f"{letter}{n}", k, part, c, len(x), sep="\t", file=t)
        os.replace(out + ".part", out); print(f"{lib}: {len(L)} models, {sum(f is not None for f in F)} taken apart, {n} pieces")
    else:
        cur, test, d, out = sys.argv[2:6]; rd = lambda p: {l.split("\t")[0]: l.rstrip("\n").split("\t") for l in list(open(p))[1:]}; C, P = rd(cur), rd(test)
        S = [{l.strip() for l in open(f"{d}/{f}")} for f in ("perfect.families", "good.families", "present.all.families")]; N = collections.defaultdict(collections.Counter)
        for k, v in C.items():
            w = "perfect" if k in S[0] else "good" if k in S[1] else "present" if k in S[2] else "absent"
            for g in ("all", group(v[3])): N[g][w] += 1; N[g]["n"] += 1
        with open(out + ".part", "w") as o:
            print("class\tcurated\tperfect\tgood\tpresent\tabsent\ttest_models", file=o)
            for g, c in sorted(N.items(), key=lambda x: -x[1]["n"]): print(g, c["n"], c["perfect"], c["good"], c["present"], c["absent"], len(P) if g == "all" else "-", sep="\t", file=o)
        os.replace(out + ".part", out)
