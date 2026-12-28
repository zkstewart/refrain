#!/usr/bin/env python3
"""summary.py OUT_PREFIX ARM_A ARM_B [GENOME ...]: the tables of score.sh and score_sim.sh for all genomes together.
summary.py OUT_PREFIX --claim [GENOME ...]: the same for holdout.own and rm2, and the claim of docs/BENCHMARK.md with its verdict (see claim()),
printed and kept in OUT_PREFIX.claim.txt, genome by genome in OUT_PREFIX.claim.tsv. That is the one result that was fixed beforehand. The many p values
of OUT_PREFIX.test.tsv are not corrected for their number and only describe.

Runs of one arm are joined: rm2.s1 rm2.s2 rm2.s3 are "rm2", rm2.s1.clean ... "rm2.clean", refrain.holdout with .d1 and .d2 "refrain.holdout",
holdout.own with holdout.d1.own ... "holdout.own" (names: arms.sh). Median, lowest and highest are given, never the best run alone.
OUT_PREFIX.values.tsv: genome, role, reference (none where no curated library exists), arm, measure, median, low, high, runs. OUT_PREFIX.test.tsv:
ARM_A against ARM_B by the medians, genome by genome, with a two-sided sign test, for each role apart; only "sealed" is the result.
Usual are holdout.own and refrain.holdout against rm2. Simulated genomes have roles of their own, sim_open and sim_sealed, and measures of
their own; refrain uses the shipped profiles there (orders.tsv), so shipped.own stands for holdout.own. Of the judged sequence only the range from low to high is taken.
Genomes without one of the two arms are listed, not dropped in silence. GENOME is a folder of $W/score, KEY or KEY.TAG; without any, the folders
KEY.$TAG (KEY if TAG is not set) of all genomes are taken."""
import collections, math, os, re, statistics, sys
W = os.environ["W"]; CLAIM = "--claim" in sys.argv; argv = [x for x in sys.argv if x != "--claim"]; argv[2:2] = ["holdout.own", "rm2"] if CLAIM else []
if len(argv) < 4: sys.exit(__doc__)
out, A, B = argv[1:4]; short = lambda a: re.sub(r"\.[sd]\d+(?=\.|$)", "", a)
role = {l.split("\t")[0]: l.split("\t")[1] for l in open(W + "/code/genomes.tsv") if l[0] != "#"}
order = dict(l.rstrip("\n").split("\t")[:2] for l in open(W + "/code/orders.tsv") if l[0] != "#"); arm = lambda a, g: a.replace("holdout", "shipped") if order.get(key(g)) == "shipped" else a
tag = "." + os.environ["TAG"] if os.environ.get("TAG") else ""; key = lambda g: g.split(".")[0]
done = sorted(d for d in os.listdir(W + "/score") if key(d) in role and os.path.exists(f"{W}/score/{d}/done")); names = argv[4:] or [d for d in done if d == key(d) + tag]; V = collections.defaultdict(list)
if set(map(key, done)) - set(map(key, names)) or not argv[4:] and len(done) > len(names): print("not taken:", *sorted(set(done) - set(names)))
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


MARGIN, LEVEL = 0.03, 0.025
# the twelve sealed genomes are no independent sample of life: four are vertebrates and two flowering plants. By phylum they are eight
PHYLUM = dict(zymoseptoria="Ascomycota", puccinia="Basidiomycota", briggsae="Nematoda", oyster="Mollusca", hydra="Cnidaria", aedes="Arthropoda", medicago="Streptophyta", maize="Streptophyta",
              medaka="Chordata", zebrafish="Chordata", xenopus="Chordata", mouse="Chordata")
TESTS = [("PRIMARY", "holdout.own", "rm2", "refrain as users get it (arm C) against RepeatModeler2 + RepeatMasker (arm A)"),
         ("SECOND", "holdout.own", "rm2.clean", "the same (arm C) against RepeatModeler2 without host proteins (arm E)"),
         ("THIRD", "refrain.holdout", "rm2", "refrain's library in RepeatMasker (arm B) against that of RepeatModeler2 (arm A)")]
def chance(k, n): return sum(math.comb(n, i) for i in range(k, n + 1)) / 2 ** n      # of k or more genomes out of n on one side, if both sides are as likely
def needed(n): return next((k for k in range(n + 1) if chance(k, n) <= LEVEL), None)
def claim():
    """On the sealed genomes refrain hides less coding sequence than RepeatModeler2, and its sensitivity is not lower by more than MARGIN.
    Unit: the genome, by the medians of the runs. Both parts are exact sign tests, one-sided at 0.025 (the two-sided 0.05), over all sealed genomes of genomes.tsv:
      1  genomes in which refrain hides a smaller share of the coding bases of groups 1 to 3 outside tandem repeats; a tie is not smaller
      2  genomes in which its sensitivity (interspersed repeats) is at most MARGIN lower. The same said as a limit: the typical (median) genome loses less than
         MARGIN with 97.5 % confidence. The median of the genomes alone would pass every second time if the true loss were just MARGIN
    The claim holds only if both do, so the two need no correction. A genome in which one of the arms lacks the figure counts against refrain in that part, whichever arm it is, and is named.
    The comparisons after the first are tested in this order, each only if the one before holds; thus they need no correction either."""
    S = [g for g, r in role.items() if r == "sealed"]; at = {key(g): g for g in names}; n = len(S); k0 = needed(n); T = []; L = []; say = L.append; before = True
    M = ("coding sequence hidden, %, main: groups 1-3", "main: sensitivity", "coding sequence hidden, %, beside: groups 1-4")
    if k0 is None or set(S) - set(PHYLUM): sys.exit(f"claim: {n} sealed genomes are too few, or one has no phylum")
    say(f"The claim, on the {n} sealed genomes. Each of its two parts needs {k0} of {n} genomes (exact sign test, one-sided p <= {LEVEL}).")
    def part(d, limit, what, unit):
        """d: per genome what speaks for refrain, less than 0 if nothing does, None without result"""
        ok = {g: x is not None and (x > 0 if limit == 0 else x >= -limit) for g, x in d.items()}; k = sum(ok.values()); v = sorted(-math.inf if x is None else x for x in d.values()); low = v[n - k0]
        F = collections.defaultdict(list); [F[PHYLUM[g]].append(-math.inf if x is None else x) for g, x in d.items()]; f = sum(m > 0 if limit == 0 else m >= -limit for m in map(statistics.median, F.values())); seen = [x for x in d.values() if x is not None]
        say(f"  {what}: {k} of {n} genomes, p = {chance(k, n):.2g}: {'shown' if k >= k0 else 'NOT SHOWN'}"); num = lambda x: "none, too many genomes without a result" if x == -math.inf else f"{x:+.4g}{unit}"
        if seen: say(f"      median of the {len(seen)} genomes with a result {statistics.median(seen):+.4g}{unit}, range {min(seen):+.4g} to {max(seen):+.4g}; lower limit of the median (97.5 %), genomes without a result as the worst: {num(low)}")
        say(f"      related genomes taken together: {f} of {len(F)} phyla, p = {chance(f, len(F)):.2g} (describes only)"); no = [g for g in S if d[g] is not None and not ok[g]]
        if no: say("      not in: " + ", ".join(no))
        return k >= k0, statistics.median(seen) if seen else -math.inf
    for place, a, b, title in TESTS:
        D = [{}, {}, {}]; gone = {}; uneven = []
        for g in S:
            r = [(V.get((at.get(g), a, m)), V.get((at.get(g), b, m))) for m in M]; lost = [f"{x} has no {w}" for (p, q), w in zip(r, ("coding sequence", "sensitivity")) for x, y in ((a, p), (b, q)) if not y]
            if g not in at: lost = ["not scored"]
            if lost: gone[g] = "; ".join(lost)
            for i, (p, q) in enumerate(r): D[i][g] = None if not (p and q) else round((statistics.median(q) - statistics.median(p)) * (-1 if i == 1 else 1), 6) + 0.0
            runs = [len(x or ()) for x in r[0]]; uneven += [f"{g} {runs[0]}:{runs[1]}"] if not lost and runs[0] != runs[1] else []
            T.append([place, g, PHYLUM[g], a, b, *(f"{f(x):.6g}" if x else "-" for p, q in r for x in (p, q) for f in (statistics.median, min, max)), *("-" if d[g] is None else f"{d[g]:.6g}" for d in D), *runs, gone.get(g, "-")])
        say(f"\n{place}: {title}; {a} against {b}")
        if gone: say(f"  Without a result, counted against refrain (NOT FINAL unless these runs failed for good): " + ", ".join(f"{g} ({x})" for g, x in gone.items()))
        if uneven: say("  not the same number of runs (medians of 1 and 3 can be compared, those of 2 only with 2): " + ", ".join(uneven))
        one, _ = part(D[0], 0, "1. hides less coding sequence of groups 1 to 3", " points"); two, mid = part(D[1], MARGIN, f"2. sensitivity at most {MARGIN} lower", "")
        # a mask that is only thinner everywhere hides less, too: is less hidden than the lower sensitivity alone would bring?
        both = [[statistics.median(z) for z in r] for g in S for r in [[V.get((at.get(g), arm_, m)) for m in M[:2] for arm_ in (a, b)]] if all(r)]; ratio = [p / q for p, q, _, _ in both if q]
        if both: say(f"  beside: hides less, and by more than a lower sensitivity alone would bring, in {sum(p < q * (min(1, x / y) if y else 1) for p, q, x, y in both)} of {len(both)} genomes" + (f"; coding bases hidden are {statistics.median(ratio):.3g} times those of {b} in the median genome, {min(ratio):.3g} to {max(ratio):.3g}" if ratio else ""))
        beside = [d for d in D[2].values() if d is not None]; say(f"  beside: with the unclear genes (groups 1 to 4) less is hidden in {sum(d > 0 for d in beside)} of {len(beside)} genomes" + (f", median {statistics.median(beside):+.4g} points" if beside else ""))
        why = " and ".join(["hiding less is not shown"] * (not one) + ["the loss of sensitivity is " + ("within" if mid >= -MARGIN else "beyond") + " the margin in the median genome" + (", but chance is not excluded" if mid >= -MARGIN else "")] * (not two))
        say(f"  VERDICT: the claim {'HOLDS' if one and two else 'DOES NOT HOLD: ' + why}" + (f" (with {len(gone)} genomes without a result counted against it)" if gone and not (one and two) else "") + ("" if before else ". This only describes, because a comparison before it did not hold")); before = before and one and two
    with open(out + ".claim.tsv", "w") as o:
        print("comparison", "genome", "phylum", "arm_a", "arm_b", *(f"{m}_{x}{y}" for m in ("hidden_1_3", "sensitivity", "hidden_1_4") for x in "ab" for y in ("", "_low", "_high")), "less_hidden_1_3", "sensitivity_a_minus_b", "less_hidden_1_4", "runs_a", "runs_b", "missing", sep="\t", file=o)
        for r in T: print(*r, sep="\t", file=o)
    open(out + ".claim.txt", "w").write("\n".join(L) + "\n"); print("\n".join(L))
if CLAIM: claim()
