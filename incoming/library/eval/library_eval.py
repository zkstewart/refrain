#!/usr/bin/env python3
"""Score a repeat library (FASTA of consensi) against the true or curated one with blastn.

perfect: one model covers >=95% of the reference at >=95% identity; exact: additionally the model has
at most 5% (or 30 bp) of sequence that the reference lacks; good: several models together cover >=95%
at >=80%, ... present: >=80% at >=80%. Redundancy is the number of models whose best match is the
same reference. With --genome and --decoy, models that match decoys but no reference are counted.
"""
import argparse, collections, os, subprocess, tempfile


def fasta(p):
    o = {}
    for l in open(p):
        if l[0] == ">": n = l[1:].split()[0].split("#")[0]; o[n] = []
        else: o[n].append(l.strip())
    return {k: "".join(v) for k, v in o.items()}


def union(v):
    n = e0 = 0
    for s, e in sorted(v):
        s = max(s, e0)
        if e > s: n += e - s; e0 = e
    return n


def blast(q, s, d, thr, extra=()):
    for n, x in (("q", q), ("s", s)):
        with open(f"{d}/{n}.fa", "w") as o:
            for k, v in x.items(): o.write(f">{k}\n{v}\n")
    subprocess.run(["makeblastdb", "-in", f"{d}/s.fa", "-dbtype", "nucl"], stdout=subprocess.DEVNULL, check=True)
    r = subprocess.run(["blastn", "-task", "blastn", "-word_size", "11", "-query", f"{d}/q.fa", "-db", f"{d}/s.fa", "-evalue", "1e-8", "-dust", "no",
                        "-num_threads", str(thr), "-max_target_seqs", "5000", "-outfmt", "6 qseqid sseqid pident length qstart qend sstart send bitscore", *extra],
                       capture_output=True, text=True, check=True)
    H = collections.defaultdict(list)
    for l in r.stdout.splitlines():
        t = l.split("\t"); a, b = sorted((int(t[6]), int(t[7])))
        H[t[0], t[1]].append((float(t[2]), int(t[4]) - 1, int(t[5]), a - 1, b, float(t[8])))
    return H


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--lib", required=True); p.add_argument("--truth", required=True)
    p.add_argument("--genome"); p.add_argument("--decoy"); p.add_argument("--threads", type=int, default=4)
    p.add_argument("--truth-bed", help="count only references with at least --min-copies insertions here"); p.add_argument("--min-copies", type=int, default=3)
    p.add_argument("--min-len", type=int, default=80); p.add_argument("--list", action="store_true"); p.add_argument("--skip-satellites", action="store_true")
    p.add_argument("--matches", help="write model, best reference (or '.') and fraction of the model covered by any reference")
    a = p.parse_args()
    T, M = {}, fasta(a.lib)
    cls = {l[1:].split()[0].split("#")[0]: l[1:].split()[0].split("#")[-1] for l in open(a.truth) if l[0] == ">"}
    T = {k: v for k, v in fasta(a.truth).items() if len(v) >= a.min_len and not (a.skip_satellites and cls[k].startswith("Sat"))}
    if a.truth_bed:
        c = collections.Counter()
        for l in open(a.truth_bed): c[l.rstrip("\n").split("\t")[4]] += 1
        T = {k: v for k, v in T.items() if c[k] >= a.min_copies}
    with tempfile.TemporaryDirectory() as d:
        H = blast(M, T, d, a.threads)
        per = collections.defaultdict(dict)
        for (m, t), v in H.items(): per[t][m] = v
        n = collections.Counter(); st = {}
        for t in T:
            L = len(T[t]); cov = lambda ms, i: union([(h[3], h[4]) for m in ms for h in per[t][m] if h[0] >= i]) / L
            one95 = [m for m in per[t] if cov([m], 95) >= .95]; one80 = max((cov([m], 80) for m in per[t]), default=0)
            exact = [m for m in one95 if len(M[m]) - union([(h[1], h[2]) for h in per[t][m] if h[0] >= 80]) <= max(30, .05 * len(M[m])) and len(M[m]) <= 1.1 * L + 30]
            s = "perfect" if one95 else "good" if cov(per[t], 95) >= .95 else "present" if cov(per[t], 80) >= .8 else "partial" if per[t] else "missing"
            st[t] = s; n[s] += 1; n["exact"] += bool(exact); n["one80"] += one80 >= .8
            if a.list: print(t, cls[t], L, s, f"exact={bool(exact)} one80={one80:.2f}", sorted(((m, len(M[m]), round(cov([m], 80), 2)) for m in per[t]), key=lambda x: -x[2])[:6], sep="\t")
        best = {}
        for (m, t), v in H.items():
            b = sum(h[5] for h in v)
            if union([(h[1], h[2]) for h in v]) >= .3 * len(M[m]) and b > best.get(m, ("", 0))[1]: best[m] = (t, b)
        if a.matches:
            anyc = collections.defaultdict(list)
            for (m, t), v in H.items(): anyc[m] += [(h[1], h[2]) for h in v]
            with open(a.matches, "w") as o:
                for m in M: o.write(f"{m}\t{best.get(m, ('.', 0))[0]}\t{union(anyc[m]) / max(1, len(M[m])):.2f}\n")
        fam = collections.Counter(t for t, _ in best.values())
        k = len(T) or 1
        line = f"models {len(M)} ({sum(map(len, M.values()))/1e3:.0f} kb); refs {len(T)}: perfect {n['perfect']} (exact {n['exact']}) good {n['good']} present {n['present']} partial {n['partial']} missing {n['missing']}; one model 80/80 {n['one80']}; matched models {len(best)}, per found ref {len(best)/max(1, len(fam)):.2f}"
        rest = {m: s for m, s in M.items() if m not in best}
        if a.decoy and rest:
            G = fasta(a.genome); D = collections.defaultdict(str); dc = {}
            for i, l in enumerate(open(a.decoy)):
                x = l.split("\t"); D[f"{x[4]}_{i}"] = G[x[0]][int(x[1]):int(x[2])]; dc[f"{x[4]}_{i}"] = x[3]
            D = {k: v for k, v in D.items() if len(v) > 50}
            HD = blast(rest, D, d, a.threads); hit = {}
            for (m, t), v in HD.items():
                if union([(h[1], h[2]) for h in v]) >= .5 * len(M[m]): hit.setdefault(m, dc[t])
            c = collections.Counter(hit.values()); line += f"; decoy models {len(hit)} {dict(c)}; other {len(rest) - len(hit)}"
            if a.list: print("other:", [(m, len(rest[m])) for m in rest if m not in hit]); print("decoys:", [(m, len(rest[m]), hit[m]) for m in hit])
        else: line += f"; unmatched {len(rest)}"
        print(line)


if __name__ == "__main__": main()
