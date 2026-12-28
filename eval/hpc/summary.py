#!/usr/bin/env python3
"""summary.py OUT_PREFIX ARM_A ARM_B [GENOME ...]: the tables of score.sh for all genomes together.

Runs of one program that differ only by a number at the end of the name (rm2.s1, rm2.s2; refrain.r1.own) are one arm: median, lowest and
highest are given, never the best run alone. OUT_PREFIX.values.tsv: genome, role, arm, measure, median, low, high, runs. OUT_PREFIX.test.tsv:
ARM_A against ARM_B by the medians, genome by genome, with a two-sided sign test, for each role apart; only "sealed" is the result.
Genomes without one of the two arms are listed, not dropped in silence. GENOME is a folder of $W/score, KEY or KEY.TAG; without any, the folders
KEY.$TAG (KEY if TAG is not set) of all genomes are taken."""
import collections, math, os, re, statistics, sys
W = os.environ["W"]; out, A, B = sys.argv[1:4]; short = lambda a: re.sub(r"\.[a-z]?\d+(?=\.|$)", "", a)
role = {l.split("\t")[0]: l.split("\t")[1] for l in open(W + "/code/genomes.tsv") if l[0] != "#"}
tag = "." + os.environ["TAG"] if os.environ.get("TAG") else ""; key = lambda g: g.split(".")[0]
done = sorted(d for d in os.listdir(W + "/score") if key(d) in role and os.path.exists(f"{W}/score/{d}/done")); names = sys.argv[4:] or [d for d in done if d == key(d) + tag]; V = collections.defaultdict(list)
if set(map(key, done)) - set(map(key, names)) or not sys.argv[4:] and len(done) > len(names): print("not taken:", *sorted(set(done) - set(names)))
if len(set(map(key, names))) < len(names) or not names: sys.exit(f"no genome, or one genome twice: {' '.join(names)}")
def table(p):
    if not os.path.exists(p): return []
    r = [l.rstrip("\n").split("\t") for l in open(p)]; h = [x if r[0].index(x) == i else f"{x}{i}" for i, x in enumerate(r[0])]; return [dict(zip(h, x)) for x in r[1:]]
def add(g, a, m, v):
    try: v = float(v)
    except ValueError: return
    if v == v: V[g, short(a), m].append(v)
for g in names:
    d = f"{W}/score/{g}"
    for r in table(d + "/bases/bases.tsv"):
        for m in ("sensitivity", "precision", "F1", "masked_bp"): add(g, r["arm"], f"{r['view']}: {m}", r[m])
    for r in table(d + "/disputed/corrected.tsv"):
        for m in ("low", "high", "corrected"): add(g, r["arm"], f"judged against {short((set(r['pair'].split(',')) - {r['arm']}).pop())}: {r['measure']}, {m}", r[m])
    for r in table(d + "/families.tsv"):
        if r["class"] == "all": [add(g, r["library"], "families: " + m, r[m]) for m in ("perfect", "good", "present", "absent")]
    for r in table(d + "/quality.tsv"): [add(g, a, "library: " + r["measure"], v) for a, v in r.items() if a != "measure"]
    for r in table(d + "/time.tsv"): [add(g, r["arm"], f"{r['step']}: {m}", r[m]) for m in ("wall_s", "cpu_s", "peak_GB")]
    for r in table(d + "/bases/names.tsv"): [add(g, r["arm"], "names: " + m, r[m]) for m in ("order_right", "superfamily_right", "shared_unknown")]
with open(out + ".values.tsv", "w") as o:
    print("genome\trole\tarm\tmeasure\tmedian\tlow\thigh\truns", file=o)
    for (g, a, m), v in V.items(): print(g, role.get(key(g), "-"), a, m, f"{statistics.median(v):.6g}", f"{min(v):.6g}", f"{max(v):.6g}", len(v), sep="\t", file=o)
with open(out + ".test.tsv", "w") as o:
    print(f"role\tmeasure\tgenomes\t{A}_higher\t{B}_higher\tequal\tmedian_difference\tsign_test_p\twithout_both", file=o)
    for r in sorted({role.get(key(g), "-") for g in names}):
        for m in dict.fromkeys(k[2] for k in V):
            G = [g for g in names if role.get(key(g), "-") == r]; d = [statistics.median(V[g, A, m]) - statistics.median(V[g, B, m]) for g in G if V.get((g, A, m)) and V.get((g, B, m))]
            if not d: continue
            hi, lo = sum(x > 0 for x in d), sum(x < 0 for x in d); n = hi + lo; p = min(1, 2 * sum(math.comb(n, k) for k in range(max(hi, lo), n + 1)) / 2 ** n) if n else 1
            print(r, m, len(d), hi, lo, len(d) - n, f"{statistics.median(d):.6g}", f"{p:.3g}", ",".join(g for g in G if not (V.get((g, A, m)) and V.get((g, B, m)))) or "-", sep="\t", file=o)
