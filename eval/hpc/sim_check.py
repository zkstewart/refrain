#!/usr/bin/env python3
"""sim_check.py GENOME.fa --truth TRUTH.bed [--bed PRINTE.bed] [--real REAL.fa] [--self] [--genes T.cds.bed PLANTED.tsv SOURCE.tsv] [--threads N]
Does a simulated genome hold what it should? Everything is measured from the files, nothing is taken on trust.

  composition   1- to 5-mer frequencies and dinucleotide odds ratios against a real genome (--real), GC in 1 kb windows
  repeats       bases and copies per class from the truth, and the age distribution
  structure     target site duplications really present at the ends (--bed), and the divergence between the two LTRs of
                every whole LTR element against the divergence of the copy from its family
  coding        the coding sequence at the places that the truth names is that of the source gene (--genes)
  no families   a self comparison with blastn (--self): bases of the sequence covered by a match to another place. For
                the background without transposons this must be near zero, since many simulators copy real sequence,
                which holds repeats nobody annotated.
Needs blastn in PATH for --self. Prints one block per check; a line beginning with "WARNING" is a failed expectation."""
import argparse, bisect, collections, os, re, subprocess, sys, tempfile
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from references import fasta
from sim_families import rc
LUT = np.full(256, 4, np.uint8)
for i, c in enumerate("ACGT"): LUT[ord(c)] = i; LUT[ord(c.lower())] = i


def code(s): return LUT[np.frombuffer(s.encode(), np.uint8)]


def kmers(e, k):
    """frequency of every k-mer (N excluded)"""
    n = len(e) - k + 1
    if n <= 0: return np.zeros(4 ** k)
    idx = np.zeros(n, np.int64); bad = np.zeros(n, bool)
    for j in range(k): idx = idx * 4 + np.minimum(e[j:n + j], 3).astype(np.int64); bad |= e[j:n + j] > 3
    c = np.bincount(idx[~bad], minlength=4 ** k).astype(float)
    return c / max(1, c.sum())


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("genome"); p.add_argument("--truth"); p.add_argument("--bed"); p.add_argument("--real"); p.add_argument("--genes", nargs=3)
    p.add_argument("--self", action="store_true"); p.add_argument("--exclude", help="BED of places left out of the self comparison: the exons of the host genes, whose families really are repeated. Not the introns, which hold background like the rest"); p.add_argument("--sample", type=float, default=5, help="Mb of the genome used in the self comparison")
    p.add_argument("--threads", default="4"); a = p.parse_args()
    G = {n: s for n, s in fasta(a.genome)}; L = sum(map(len, G.values()))
    e = np.concatenate([code(s) for s in G.values()])
    print(f"== {a.genome}: {L / 1e6:.2f} Mb in {len(G)} sequences, GC {np.mean(np.isin(e[e < 4], (1, 2))):.4f}, N {np.mean(e > 3):.5f}")
    w = 1000; m = len(e) // w
    gc = np.array([np.mean(np.isin(x[x < 4], (1, 2))) if (x < 4).sum() else 0 for x in np.array_split(e[:m * w], m)]) if m else np.array([0.0])
    print(f"   GC of 1 kb windows: mean {gc.mean():.4f}, sd {gc.std():.4f}, 5th/95th {np.quantile(gc, .05):.3f}/{np.quantile(gc, .95):.3f}")
    if a.real:
        R = np.concatenate([code(s) for _, s in fasta(a.real)])
        print(f"-- composition against {a.real} ({len(R) / 1e6:.1f} Mb, GC {np.mean(np.isin(R[R < 4], (1, 2))):.4f})")
        for k in range(1, 6):
            x, y = kmers(e, k), kmers(R, k)
            d = np.abs(x - y).sum() / 2; c = np.corrcoef(x, y)[0, 1]
            print(f"   {k}-mers: total variation {d:.4f}, correlation {c:.4f}" + ("   WARNING: far from the real genome" if d > .25 else ""))
        x1, y1 = kmers(e, 1), kmers(R, 1); x2, y2 = kmers(e, 2), kmers(R, 2)
        o = lambda f1, f2: np.array([f2[4 * i + j] / max(1e-12, f1[i] * f1[j]) for i in range(4) for j in range(4)])
        ox, oy = o(x1, x2), o(y1, y2)
        bad = [f"{'ACGT'[i // 4]}{'ACGT'[i % 4]} {ox[i]:.2f}/{oy[i]:.2f}" for i in range(16) if abs(ox[i] - oy[i]) > .25]
        print(f"   dinucleotide odds ratios: largest difference {np.abs(ox - oy).max():.3f}" + (f"; far apart: {', '.join(bad)}" if bad else ""))
        print(f"   CpG odds ratio: simulated {ox[6]:.3f}, real {oy[6]:.3f}")
    if a.truth:
        n = collections.Counter(); b = collections.Counter(); div = []; cov = collections.defaultdict(list)
        for l in open(a.truth):
            t = l.rstrip("\n").split("\t"); c = t[3].split("/")[0]; n[c] += 1; b[c] += int(t[2]) - int(t[1]); cov[t[0]].append((int(t[1]), int(t[2])))
            if float(t[6]) >= 0: div.append(float(t[6]))
        u = 0
        for q, v in cov.items():
            last = 0
            for x, y in sorted(v): x = max(x, last); u += max(0, y - x); last = max(last, y)
        print(f"-- repeats: {sum(n.values())} rows, {u / 1e6:.2f} Mb of sequence ({100 * u / L:.1f}% of the genome)")
        for c in sorted(b, key=lambda c: -b[c]): print(f"   {c:<14}{n[c]:>7} rows{b[c] / 1e6:>8.2f} Mb{100 * b[c] / L:>7.1f}%")
        if div:
            d = np.array(div); print(f"   divergence from the family: {np.quantile(d, .1):.1f} / {np.median(d):.1f} / {np.quantile(d, .9):.1f} % (10/50/90), mean {d.mean():.1f}")
    if a.bed:
        tsd = ok = 0; ltr = []
        for l in open(a.bed):
            t = l.rstrip("\n").split("\t")
            if len(t) < 7 or "#" not in t[3].split(";")[0]: continue
            q, s, x, name, d = t[0], int(t[1]), int(t[2]), t[3], t[4]
            if d != "NA" and len(d) and s >= len(d) and "CUT_BY:" not in name:   # a cut element's piece does not end where it began
                tsd += 1; ok += G[q][s - len(d):s].upper() == G[q][x:x + len(d)].upper()
            mt = re.search(r"~LTRlen:(\d+)", name)
            if mt and "_FRAG" not in name and "_SOLO" not in name and "CUT_BY" not in name:
                k = int(mt[1]); z = G[q][s:x]
                if k >= 50 and len(z) >= 2.2 * k: ltr.append((f"e{len(ltr)}", z[:k].upper(), z[-k:].upper()))
        if tsd: print(f"-- target site duplications: {ok} of {tsd} elements have the same sequence at both ends ({100 * ok / tsd:.1f}%)" + ("" if ok > .95 * tsd else "   WARNING"))
        if ltr:
            # the two LTRs are aligned, not compared base by base: one indel would otherwise read as a lost element
            with tempfile.TemporaryDirectory(dir=os.environ.get("TMPDIR")) as d:
                for f, j in (("5", 1), ("3", 2)):
                    with open(f"{d}/{f}.fa", "w") as o:
                        for x in ltr: o.write(f">{x[0]}\n{x[j]}\n")
                subprocess.run(["makeblastdb", "-in", d + "/3.fa", "-dbtype", "nucl", "-out", d + "/3"], check=True, stdout=subprocess.DEVNULL)
                r = subprocess.run(["blastn", "-task", "blastn", "-word_size", "9", "-query", d + "/5.fa", "-db", d + "/3", "-evalue", "10", "-dust", "no",
                                    "-num_threads", a.threads, "-max_target_seqs", "500",   # copies of one family are alike: its own partner is not among the few best
                                    "-outfmt", "6 qseqid sseqid nident mismatch gaps bitscore"],
                                   check=True, stdout=subprocess.PIPE, text=True).stdout
                best = {}
                for l in r.splitlines():
                    q, t, ni, mm, gp, bs = l.split("\t")
                    if q == t and float(bs) > best.get(q, (0, 0))[0]: best[q] = (float(bs), 100 * int(mm) / max(1, int(ni) + int(mm)))
            z = np.array([best[x[0]][1] for x in ltr if x[0] in best])
            print(f"   divergence between the two LTRs of {len(z)} of {len(ltr)} whole LTR elements (aligned): "
                  f"{np.quantile(z, .1):.1f} / {np.median(z):.1f} / {np.quantile(z, .9):.1f} % (10/50/90)" + ("" if len(z) > .9 * len(ltr) else "   WARNING: LTR pairs that do not align"))
    if a.genes:
        strand = {t[0]: t[4] for t in (l.split("\t") for l in open(a.genes[1]))}; n = collections.Counter(); at = collections.defaultdict(list)
        for l in open(a.genes[0]): t = l.rstrip("\n").split("\t"); at[t[3]].append((int(t[1]), int(t[2]), t[0]))
        for l in open(a.genes[2]):
            t = l.rstrip("\n").split("\t")
            if t[0] not in strand: continue
            z = "".join(G[q][b:e] for b, e, q in sorted(at[t[0]])).upper(); y = re.sub("[^A-Z]", "", t[8]); z = rc(z) if strand[t[0]] == "-" else z
            n["as planted" if len(z) == len(y) and sum(i != j for i, j in zip(z, y)) < .01 * len(y) else "shorter (a scar in an exon)" if len(z) < len(y) else "WRONG"] += 1
        print(f"-- coding sequence of {sum(n.values())} genes: " + ", ".join(f"{k} {v}" for k, v in n.items()) + ("   WARNING" if n["WRONG"] or n["as planted"] < .98 * sum(n.values()) else ""))
    if a.self:
        with tempfile.TemporaryDirectory(dir=os.environ.get("TMPDIR")) as d:
            want = int(a.sample * 1e6); part = {}
            for q, s in G.items():
                if want <= 0: break
                part[q] = s[:want]; want -= len(part[q])
            with open(d + "/q.fa", "w") as o:
                for q, s in part.items(): o.write(f">{q}\n{s}\n")
            with open(d + "/s.fa", "w") as o:
                for q, s in G.items(): o.write(f">{q}\n{s}\n")
            subprocess.run(["makeblastdb", "-in", d + "/s.fa", "-dbtype", "nucl", "-out", d + "/s"], check=True, stdout=subprocess.DEVNULL)
            r = subprocess.run(["blastn", "-task", "blastn", "-word_size", "11", "-query", d + "/q.fa", "-db", d + "/s", "-evalue", "1e-5", "-dust", "yes",
                                "-num_threads", a.threads, "-max_target_seqs", "500",            # copies of one family are alike: the partner is not among the few best
                                "-outfmt", "6 qseqid qstart qend sseqid sstart send pident length"],
                               check=True, stdout=subprocess.PIPE, text=True).stdout
            skip = collections.defaultdict(list)
            if a.exclude:
                for l in open(a.exclude):
                    t = l.split("\t")
                    if len(t) >= 3 and t[1].isdigit(): skip[t[0]].append((int(t[1]), int(t[2])))
            for v in skip.values(): v.sort()
            wide = max((y - x for v in skip.values() for x, y in v), default=0)
            def hidden(q, b, e):                   # left out when more than half of the match lies in such a place
                v = skip.get(q, []); return sum(max(0, min(e, y) - max(b, x)) for x, y in v[bisect.bisect_left(v, (b - wide, 0)):bisect.bisect_left(v, (e, 0))]) > .5 * (e - b)
            iv = collections.defaultdict(list); pairs = 0; left = 0
            for l in r.splitlines():
                q, qs, qe, s, ss, se, pid, ln = l.split("\t"); qs, qe, ss, se, ln = int(qs), int(qe), int(ss), int(se), int(ln)
                if q == s and abs(qs - min(ss, se)) < 20 and abs(qe - max(ss, se)) < 20: continue      # itself
                if ln < 100 or float(pid) < 80: continue
                if hidden(q, qs - 1, qe) or hidden(s, min(ss, se) - 1, max(ss, se)): left += 1; continue
                iv[q].append((qs - 1, qe)); pairs += 1
            u = low = 0
            for q, v in iv.items():
                last = 0
                for x, y in sorted(v):
                    x = max(x, last)
                    if y > x:
                        u += y - x; last = max(last, y)
                        z = part[q][x:y]                          # tandem and low complexity sequence has few different words
                        v_ = [len({z[i + j:i + j + 6] for j in range(195)}) for i in range(0, max(1, len(z) - 199), 200)] if len(z) >= 200 else [len({z[j:j + 6] for j in range(len(z) - 5)}) * 195 / max(1, len(z) - 5)]
                        if sum(v_) < .85 * 195 * len(v_): low += y - x
            s = sum(map(len, part.values()))
            print(f"-- self comparison of {s / 1e6:.1f} Mb against the whole sequence: {pairs} matches of at least 100 bp at 80 %, covering {u / 1e3:.1f} kb "
                  f"({100 * u / s:.3f}% of the sample, {100 * low / max(1, u):.0f}% of it low complexity); {left} matches left out as exons of host genes"
                  + ("" if u < .005 * s else "   WARNING: repeated sequence in what should hold none"))


if __name__ == "__main__": main()
