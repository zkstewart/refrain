#!/usr/bin/env python3
"""Compare a predicted repeat library with a curated one (families, not genome bases).

For each curated family, using blastn of the prediction against the curated library:
  perfect  one predicted sequence covers >=95% of it, and is itself >=95% covered, at >=95% identity
  good     several predicted sequences together cover >=95% at >=95% identity
  present  together cover >=80% at >=80% identity
Follows the RepeatModeler2 definitions (nucleotide identity ignores gaps). Also reports the
share of predicted families with any curated counterpart and how redundant the prediction is.
"""
import argparse, collections, concurrent.futures, os, subprocess, tempfile
import numpy as np


def fasta(p, skip):
    L, n = {}, None
    for l in open(p):
        if l[0] == ">":
            n = l[1:].split()[0]
            # compare the class after "#", not the whole name: "SINE/tRNA" is not a tRNA gene
            if skip and "#" in n and n.split("#")[-1].lower().split("/")[0] in skip: n = None
            if n: L[n] = []
        elif n: L[n].append(l.strip())
    return {k: "".join(v) for k, v in L.items()}


def split_ltr(L, threads):
    """Store LTR elements as LTR and internal part, as curated libraries usually do. Every library is treated
    alike: only the sequence decides, not what its maker writes about it."""
    def ltr(n):
        s = L[n]
        if len(s) < 500: return n, None
        with tempfile.NamedTemporaryFile("w", suffix=".fa") as f:
            f.write(f">a\n{s}\n"); f.flush()
            r = subprocess.run(["blastn", "-task", "blastn", "-subject", f.name, "-query", f.name, "-evalue", "1e-10", "-dust", "no", "-strand", "plus", "-outfmt", "6 qstart qend sstart send pident"],
                               check=True, capture_output=True, text=True).stdout
        best = None
        for l in r.splitlines():
            b, e, x, y, i = l.split("\t"); b, e, x, y = int(b) - 1, int(e), int(x) - 1, int(y)
            if b <= 20 and y >= len(s) - 20 and e - b >= 80 and x - e >= 100 and float(i) >= 75 and (best is None or e > best[0]): best = (e, x)
        return n, best
    with concurrent.futures.ThreadPoolExecutor(threads) as ex: found = dict(ex.map(ltr, L))
    out = {}
    for n, s in L.items():
        if found[n]: e, x = found[n]; c = "#" + n.split("#", 1)[1] if "#" in n else ""; out[n.split("#")[0] + "_LTR" + c], out[n.split("#")[0] + "_I" + c] = s[:e], s[e:x]
        else: out[n] = s
    return out


def merge(iv):
    t = 0; e = -1
    for a, b in sorted(iv):
        a = max(a, e); t += max(0, b - a); e = max(e, b)
    return t


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--curated", required=True); p.add_argument("--pred", required=True)
    p.add_argument("--skip", default="simple_repeat,low_complexity,satellite,rrna,trna,centro", help="top-level classes to ignore")
    p.add_argument("--threads", default="8"); p.add_argument("--by-class", action="store_true")
    p.add_argument("--whole", action="store_true", help="do not take LTR elements apart into LTR and internal part")
    a = p.parse_args(); sk = a.skip.split(",")
    C, P = fasta(a.curated, sk), fasta(a.pred, sk)
    if not a.whole: C, P = split_ltr(C, int(a.threads)), split_ltr(P, int(a.threads))
    with tempfile.TemporaryDirectory() as d:
        cn, pn = list(C), list(P)
        for f, S, N in (("c", C, cn), ("p", P, pn)):
            with open(f"{d}/{f}.fa", "w") as o:
                for i, n in enumerate(N): o.write(f">{f}{i}\n{S[n]}\n")
        subprocess.run(["makeblastdb", "-in", f"{d}/c.fa", "-dbtype", "nucl"], check=True, stdout=subprocess.DEVNULL)
        r = subprocess.run(["blastn", "-task", "blastn", "-query", f"{d}/p.fa", "-db", f"{d}/c.fa", "-evalue", "1e-5", "-dust", "no", "-word_size", "11", "-num_threads", a.threads,
                            "-max_target_seqs", "5000", "-outfmt", "6 qseqid sseqid nident mismatch qstart qend sstart send bitscore"], check=True, capture_output=True, text=True).stdout
    H = collections.defaultdict(lambda: collections.defaultdict(list)); used = set(); qcov = collections.defaultdict(list); pair = collections.defaultdict(list)
    for l in r.splitlines():
        q, s, ni, mm, qs, qe, ss, se, _ = l.split("\t"); ni, mm = int(ni), int(mm); idn = ni / max(1, ni + mm)
        b, e = sorted((int(ss), int(se))); H[int(s[1:])][int(q[1:])].append((b - 1, e, idn))
        if idn >= .95: pair[int(q[1:]), int(s[1:])].append((int(qs) - 1, int(qe)))
        if idn >= .8: qcov[int(q[1:])].append((int(qs) - 1, int(qe)))
    cat = collections.Counter(); bycls = collections.defaultdict(collections.Counter); red = []
    for i, n in enumerate(cn):
        L = len(C[n]); h = H.get(i, {}); c = "absent"
        cov = lambda t: {q: merge([x[:2] for x in v if x[2] >= t]) / L for q, v in h.items()}
        c95, c80 = cov(.95), cov(.80)
        if any(v >= .95 and merge(pair[q, i]) >= .95 * len(P[pn[q]]) for q, v in c95.items()): c = "perfect"
        elif merge([x[:2] for v in h.values() for x in v if x[2] >= .95]) >= .95 * L: c = "good"
        elif merge([x[:2] for v in h.values() for x in v if x[2] >= .80]) >= .80 * L: c = "present"
        cat[c] += 1; bycls[n.split("#")[-1]][c] += 1
        k = sum(v >= .8 for v in c80.values())
        if k: red.append(k)
    n = len(cn); matched = sum(merge(v) >= .5 * len(P[pn[q]]) for q, v in qcov.items())
    print(f"curated {n} families; predicted {len(pn)} families, {sum(map(len, P.values()))/1e6:.2f} Mb, median {np.median([len(s) for s in P.values()]) if P else 0:.0f} bp")
    print("  ".join(f"{k}={cat[k]} ({100*cat[k]/n:.1f}%)" for k in ("perfect", "good", "present", "absent")))
    print(f"predicted families with >=50% of their length in the curated library: {matched} ({100*matched/max(1,len(pn)):.1f}%); predictions covering >=80% of each found family: {np.mean(red) if red else 0:.2f}")
    if a.by_class:
        for k, v in sorted(bycls.items(), key=lambda x: -sum(x[1].values())): print(f"  {k:<24}" + "  ".join(f"{t}={v[t]}" for t in ("perfect", "good", "present", "absent")))


if __name__ == "__main__": main()
