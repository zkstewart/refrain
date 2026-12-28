#!/usr/bin/env python3
"""summary.py OUT_PREFIX ARM_A ARM_B [GENOME ...]: the tables of score.sh and score_sim.sh for all genomes together.

Runs of one arm are joined: rm2.s1 rm2.s2 rm2.s3 are "rm2", rm2.s1.clean ... "rm2.clean", refrain.holdout with .d1 and .d2 "refrain.holdout",
holdout.own with holdout.d1.own ... "holdout.own" (names: arms.sh). Median, lowest and highest are given, never the best run alone.
OUT_PREFIX.values.tsv: genome, role, reference (none where no curated library exists), arm, measure, median, low, high, runs. OUT_PREFIX.test.tsv:
ARM_A against ARM_B by the medians, genome by genome, with a two-sided sign test, for each role apart; only "sealed" is the result.
Usual are holdout.own and refrain.holdout against rm2. Simulated genomes have roles of their own, sim_open and sim_sealed, and measures of
their own; refrain uses the shipped profiles there (orders.tsv), so shipped.own stands for holdout.own. Of the judged sequence only the range from low to high is taken.
Genomes without one of the two arms are listed, not dropped in silence. GENOME is a folder of $W/score, KEY or KEY.TAG; without any, the folders
KEY.$TAG (KEY if TAG is not set) of all genomes are taken."""
import collections, math, os, re, statistics, sys
W = os.environ["W"]; out, A, B = sys.argv[1:4]; short = lambda a: re.sub(r"\.[sd]\d+(?=\.|$)", "", a)
role = {l.split("\t")[0]: l.split("\t")[1] for l in open(W + "/code/genomes.tsv") if l[0] != "#"}
order = dict(l.rstrip("\n").split("\t")[:2] for l in open(W + "/code/orders.tsv") if l[0] != "#"); arm = lambda a, g: a.replace("holdout", "shipped") if order.get(key(g)) == "shipped" else a
tag = "." + os.environ["TAG"] if os.environ.get("TAG") else ""; key = lambda g: g.split(".")[0]
done = sorted(d for d in os.listdir(W + "/score") if key(d) in role and os.path.exists(f"{W}/score/{d}/done")); names = sys.argv[4:] or [d for d in done if d == key(d) + tag]; V = collections.defaultdict(list)
if set(map(key, done)) - set(map(key, names)) or not sys.argv[4:] and len(done) > len(names): print("not taken:", *sorted(set(done) - set(names)))
if len(set(map(key, names))) < len(names) or not names: sys.exit(f"no genome, or one genome twice: {' '.join(names)}")
lack = [k for k in role if k != "key" and k not in {key(g) for g in names}]
if lack: print("without a result:", *(f"{k} ({role[k]})" for k in lack))
def table(p):
    if not os.path.exists(p): return []
    r = [l.rstrip("\n").split("\t") for l in open(p)]; h = [x if r[0].index(x) == i else f"{x}{i}" for i, x in enumerate(r[0])]; return [dict(zip(h, x)) for x in r[1:]]
def add(g, a, m, v):
    try: v = float(v)
    except ValueError: return
    if v == v: V[g, short(a), m].append(v)
ref = {}
for g in names:
    d = f"{W}/score/{g}"
    if not os.path.exists(d + "/reference.txt"): sys.exit(d + " says nothing about its reference: made by an older score.sh")
    ref[g] = open(d + "/reference.txt").read().split(":")[0]
    if role[key(g)].startswith("sim_"):
        for r in table(d + "/result.tsv"): [add(g, a, ("without transposons: " if ref[g] == "none" else "simulated: ") + r["measure"], v) for a, v in r.items() if a != "measure"]
        continue
    for r in table(d + "/bases/bases.tsv"):
        for m in ("sensitivity", "precision", "F1", "masked_bp"): add(g, r["arm"], f"{r['view']}: {m}", r[m])
    for r in table(d + "/disputed/judged.tsv"):
        for m in ("low", "high"): add(g, r["arm"], f"judged, {','.join(map(short, r['pair'].split(',')))}: {r['measure']}, {m}", r[m])
    for r in table(d + "/families.tsv"):
        if r["class"] == "all": [add(g, r["library"], "families: " + m, r[m]) for m in ("perfect", "good", "present", "absent")]
    for r in table(d + "/quality.tsv"): [add(g, a, "library: " + r["measure"], v) for a, v in r.items() if a != "measure"]
    # memory only as the whole job used it: the largest single process says nothing about programs that start many
    for r in table(d + "/time.tsv"): [add(g, r["arm"], f"{r['step']}: {m}", r.get(m, "-")) for m in ("wall_s", "cpu_s", "job_GB")]
    # what gene_scores.sh wrote: coding sequence hidden, and genes predicted
    for r in table(f"{W}/scores/{g}.hidden.summary.tsv"):
        if r["main"] != "-": add(g, r["mask"], f"coding sequence hidden, %, {r['main']}: groups {'1-4' if r['group'].startswith('1-4') else '1-3'}", r["hidden_pct"]); add(g, r["mask"], f"genes half hidden, %, {r['main']}: groups {'1-4' if r['group'].startswith('1-4') else '1-3'}", r["half_pct"])
    for x in ("predict", "predict.hints"):
        for r in table(f"{W}/scores/{g}.{x}.scores.tsv"):
            if r["group"] == "123": [add(g, r["mask"], f"{x}: {m}", r[m]) for m in ("gene_sn", "precision_all", "f1_all")]
    for r in table(d + "/bases/names.tsv"): [add(g, r["arm"], "names: " + m, r[m]) for m in ("order_right", "superfamily_right", "shared_unknown")]
with open(out + ".values.tsv", "w") as o:
    print("genome\trole\treference\tarm\tmeasure\tmedian\tlow\thigh\truns", file=o)
    for (g, a, m), v in V.items(): print(g, role[key(g)], ref[g], a, m, f"{statistics.median(v):.6g}", f"{min(v):.6g}", f"{max(v):.6g}", len(v), sep="\t", file=o)
with open(out + ".test.tsv", "w") as o:
    print("role\tarm_a\tarm_b\tmeasure\tgenomes\ta_higher\tb_higher\tequal\tmedian_difference\tsign_test_p\twithout_both", file=o)
    for r in sorted({role[key(g)] for g in names}):
        G = [g for g in names if role[key(g)] == r]
        for m in dict.fromkeys(k[2] for k in V if k[0] in G):
            # simulated genomes with and without transposons have different measures by design; that is no gap
            P = {g: (V.get((g, arm(A, g), m)), V.get((g, arm(B, g), m))) for g in G if not m.startswith(("simulated", "without transposons")) or m.startswith("without") == (ref[g] == "none")}; d = [statistics.median(x) - statistics.median(y) for x, y in P.values() if x and y]
            if not d: continue
            hi, lo = sum(x > 0 for x in d), sum(x < 0 for x in d); n = hi + lo; p = min(1, 2 * sum(math.comb(n, k) for k in range(max(hi, lo), n + 1)) / 2 ** n) if n else 1
            print(r, arm(A, G[0]), arm(B, G[0]), m, len(d), hi, lo, len(d) - n, f"{statistics.median(d):.6g}", f"{p:.3g}", ",".join(g for g, (x, y) in P.items() if not (x and y)) or "-", sep="\t", file=o)
