#!/usr/bin/env python3
"""sim_truth.py RUN.bed|RUN.gff RUN.fasta LIB.fa FAMILIES.tsv GENES_PREFIX OUT_PREFIX [--threads N] [--min-len N]
The truth of a simulated genome, in the formats the benchmark scores with, measured from the sequence that is there.

Reads the BED of a PrinTE run (genes and transposons, the pieces of one element sharing an element id), or the GFF of a
TEgenomeSimulator run, and writes
  OUT.truth.bed   sequence, start, end, class, family, strand, divergence, completeness   (eval/evaluate.py, eval/library_score.py)
  OUT.truth.out   the same as a RepeatMasker .out, with the measured divergence           (eval/errors.py, eval/evaluate.py)
  OUT.lib.fasta   the families as they were handed to the simulator, LTR elements whole
  OUT.parts.fasta the same with LTR and internal part as two entries                      (eval/library_eval.py, without --whole)
  OUT.genes.bed   their coding parts in the finished genome, as eval/gene_set.py writes them (eval/cds.py)
  OUT.bodies.bed  the host genes themselves, whole                                          (what lies in introns)
  OUT.cds.bed     the coding parts again, four columns                                      (eval/evaluate.py --cds)
  OUT.summary.tsv per family: copies, bases, divergence, how complete, nested, solo
Divergence and completeness of every copy are measured by aligning it to its own family with blastn, so the truth states
what the sequence really holds, not what was asked for. Copies whose alignment is missing are reported and kept with
divergence -1 (in the .out: the age that was asked for, since these are mostly old ones). Needs blastn in PATH."""
import argparse, collections, os, re, subprocess, sys, tempfile
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from references import fasta
MARK = re.compile(r"_FRAG|_SOLO")
COPY = re.compile(r"\.c[0-9]+(?:_TEn?[0-9]+)?(?:_[12])?$")   # the copies of a family are FAMILY.cNNNN (sim_lib.py), with what the simulator adds


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    for x in ("bed", "genome", "lib", "families", "genes", "out"): p.add_argument(x)
    p.add_argument("--threads", default="4"); p.add_argument("--min-len", type=int, default=20)
    p.add_argument("--ages", help="sim_lib.py's OUT.ages.tsv: the age asked of every copy, to compare with the measured one")
    a = p.parse_args()
    cls = {}; glen = {}
    for l in open(a.families):
        t = l.rstrip("\n").split("\t")
        if t[0] != "name": cls[t[0]] = t[1]; glen[t[0]] = int(t[3])
    G = {n: s for n, s in fasta(a.genome)}
    rows = collections.defaultdict(list)                      # element id -> its pieces
    genes = collections.defaultdict(list); order = []
    if a.bed.endswith((".gff", ".gff3")):
        # TEgenomeSimulator: one row per copy, 1-based and both ends included; the pieces of a cut element are named _1 and _2
        for l in open(a.bed):
            if not l.strip() or l[0] == "#": continue
            t = l.rstrip("\n").split("\t"); at = dict(x.split("=", 1) for x in t[8].split(";") if "=" in x)
            name = at.get("ID", "?"); eid = re.sub(r"_[12]$", "", name)
            frag = "_FRAG" if float(at.get("Integrity", 1)) < 0.95 else ""      # that program keeps how complete a copy is here
            k = (t[0], eid); rows[k].append((int(t[3]) - 1, int(t[4]), name + frag + "#" + at.get("Classification", "Unknown") +
                                             (";NESTED_IN:x" if "Nest_in" in at else ""), "NA", t[6]))
            if len(rows[k]) == 1: order.append(k)
    else:
        for l in open(a.bed):
            t = l.rstrip("\n").split("\t")
            if len(t) < 7: sys.exit(f"{a.bed}: expected 7 columns (a PrinTE BED), got {len(t)}")
            q, b, e, name, tsd, strand, eid = t[:7]
            if "#" not in name.split(";")[0]: genes[name.split(";")[0]].append((q, int(b), int(e)))
            else:
                k = (q, eid); rows[k].append((int(b), int(e), name, tsd, strand))
                if len(rows[k]) == 1: order.append(k)
    # the copies, in the order of the genome; each piece is one row of the truth, pieces of one element share its number
    with tempfile.TemporaryDirectory(dir=os.environ.get("TMPDIR")) as d:
        piece = []; copyname = []
        with open(d + "/q.fa", "w") as o:
            for i, k in enumerate(order):
                q = k[0]
                for j, (b, e, name, tsd, strand) in enumerate(sorted(rows[k])):
                    base = name.split(";")[0]; fam = COPY.sub("", MARK.sub("", base.split("#")[0])); s = G[q][b:e]
                    kind = ("solo" if base.endswith("_SOLO") else "frag" if "_FRAG" in base else
                            "piece" if len(rows[k]) > 1 else "full")
                    piece.append([q, b, e, fam, strand, kind, "NESTED_IN:" in name, i + 1, len(s)])
                    copyname.append(re.sub(r"_TEn?[0-9]+$", "", MARK.sub("", base.split("#")[0])))
                    if len(s) >= a.min_len: o.write(f">{len(piece) - 1}\n{s}\n")
        with open(d + "/l.fa", "w") as o:
            for h, s in fasta(a.lib): o.write(f">{h.split()[0].split('#')[0]}\n{s}\n")
        subprocess.run(["makeblastdb", "-in", d + "/l.fa", "-dbtype", "nucl", "-out", d + "/l"], check=True, stdout=subprocess.DEVNULL)
        r = subprocess.run(["blastn", "-task", "blastn", "-word_size", "9", "-query", d + "/q.fa", "-db", d + "/l", "-evalue", "1e-3", "-dust", "no",
                            "-num_threads", a.threads, "-max_target_seqs", "500", "-outfmt", "6 qseqid sseqid nident mismatch gapopen gaps qstart qend sstart send bitscore"],
                           check=True, stdout=subprocess.PIPE, text=True).stdout
    best = collections.defaultdict(list)
    for l in r.splitlines():
        t = l.split("\t"); i = int(t[0])
        if t[1] != piece[i][3]: continue                      # its own family, not a relative
        best[i].append((int(t[2]), int(t[3]), int(t[8]), int(t[9]), float(t[10])))
    ask = {}
    if a.ages:
        for l in open(a.ages):
            t = l.rstrip("\n").split("\t")
            if t[0] != "copy": ask[t[0]] = float(t[2])
    lost = 0
    for i, pc in enumerate(piece):
        h = sorted(best.get(i, []), key=lambda x: -x[4])
        if not h: pc += [-1.0, -1.0]; lost += pc[8] >= a.min_len; continue
        ni = sum(x[0] for x in h[:3]); mm = sum(x[1] for x in h[:3])
        cov = sorted((min(x[2], x[3]) - 1, max(x[2], x[3])) for x in h)
        u = 0; last = 0
        for b, e in cov: b = max(b, last); u += max(0, e - b); last = max(last, e)
        pc += [100 * mm / max(1, ni + mm), 100 * u / max(1, glen.get(pc[3], 1))]
    asked_vs = [(c, pc[9]) for c, pc in zip(copyname, piece) if pc[5] == "full"]
    n = collections.Counter(); per = collections.defaultdict(lambda: [0, 0, [], collections.Counter()])
    with open(a.out + ".truth.bed.part", "w") as b, open(a.out + ".truth.out.part", "w") as o:
        print("   SW  perc perc perc  query     position in query          matching repeat       position in repeat", file=o)
        print("score  div. del. ins.  sequence  begin end  (left)   repeat     class/family  begin end (left)   ID", file=o)
        for (q, s, e, fam, strand, kind, nested, eid, L, div, comp), cp in zip(piece, copyname):
            c = cls.get(fam, "Unknown"); n[kind] += 1; n["nested"] += nested
            print(q, s, e, c, fam, strand, f"{div:.2f}", f"{comp:.1f}", sep="\t", file=b)
            left = f"({len(G[q]) - e})"             # no space inside the brackets: a reader splits the line on spaces
            print(f"{int(10 * L / 100) * 10:>5} {div if div >= 0 else ask.get(cp, 0):>5.1f}  0.0  0.0  {q:<20} {s + 1:>9} {e:>9} {left:>12} {'+' if strand == '+' else 'C'} "
                  f"{fam:<20} {c:<20} {1:>6} {L:>6} {0:>6} {eid:>6}", file=o)
            p_ = per[fam]; p_[0] += 1; p_[1] += L; p_[3][kind] += 1
            if div >= 0: p_[2].append(div)
    # the genes, with their coding parts moved by whatever was inserted into them
    if not genes:
        print(f"   no genes in {a.bed}: the gene files are not written", file=sys.stderr)
    loc = {}; sense = {}; body = {}; first = {}; moved = 0
    def before(q):
        """a sequence of the genome that the genes were put into, before any transposon"""
        if not first: first.update(fasta(a.genes + ".fa"))
        return first[q]
    for l in open(a.genes + ".bodies.bed"):
        t = l.rstrip("\n").split("\t"); loc[t[3]] = (t[0], int(t[1])); sense[t[3]] = t[5]; body[t[3]] = (t[0], int(t[1]), int(t[2]))
    bad = 0
    with open(a.out + ".genes.bed.part", "w") as h, open(a.out + ".cds.bed.part", "w") as c, open(a.out + ".bodies.bed.part", "w") as y:
        cds = collections.defaultdict(list)
        for l in open(a.genes + ".cds.bed"):
            t = l.rstrip("\n").split("\t"); cds[t[3]].append((int(t[1]) - loc[t[3]][1], int(t[2]) - loc[t[3]][1]))
        for g, v in sorted(genes.items()):
            v.sort(); q = v[0][0]
            print(q, v[0][1], v[-1][2], g, "host", sense.get(g, "."), sep="\t", file=y)
            at = 0; m = []                                   # local position -> (piece, offset in the finished genome)
            for _, b, e in v: m.append((at, b, e - b)); at += e - b
            # an insertion that was deleted again leaves its target site duplication in the gene, and PrinTE joins the two
            # halves to one row: what lies behind the scar has moved, so each coding part is looked up by its sequence
            q0, s0, e0 = body[g]; more = at - (e0 - s0); now = "".join(G[q][b:e] for _, b, e in v) if more else ""
            for b, e in sorted(cds[g]):
                if more:
                    w = before(q0)[s0 + b:s0 + e]; miss = lambda d: sum(x != y for x, y in zip(w, now[b + d:e + d])) + max(0, e + d - at) if b + d >= 0 else len(w)
                    d = min(range(min(0, more), max(0, more) + 1), key=lambda d: (miss(d), abs(d)))
                    if miss(d) > .02 * len(w): bad += 1; continue        # the scar lies in this part
                    b += d; e += d; moved += d != 0
                if e > at: bad += 1; continue
                for lo, gb, ln in m:                         # a coding part can be cut in two by an insertion
                    x, z = max(b, lo), min(e, lo + ln)
                    if x < z:
                        print(q, gb + x - lo, gb + z - lo, g, sep="\t", file=c)
                        print(q, gb + x - lo, gb + z - lo, g, "host", sense.get(g, "."), sep="\t", file=h)
    with open(a.out + ".summary.tsv", "w") as o:
        print("family", "class", "copies", "bases", "median_div", "full", "frag", "solo", "piece", sep="\t", file=o)
        for f in sorted(per, key=lambda f: -per[f][1]):
            k, b, dv, kk = per[f]; dv.sort()
            print(f, cls.get(f, "Unknown"), k, b, f"{dv[len(dv) // 2]:.1f}" if dv else "-", kk["full"], kk["frag"], kk["solo"], kk["piece"], sep="\t", file=o)
    rare = 0
    # curated libraries and RepeatModeler2 keep LTR and internal part apart; scoring whole elements would only suit a tool that does not
    with open(a.out + ".lib.fasta.part", "w") as o, open(a.out + ".parts.fasta.part", "w") as y:
        for h, s in fasta(a.lib):
            if per.get(h.split()[0].split("#")[0], [0])[0] < 3: rare += 1; continue         # nobody can find a family from one or two copies
            o.write(f">{h}\n{s}\n"); f, _, c = h.split()[0].partition("#"); m = re.search(r"Ltr5:1-(\d+)", h)
            y.write(f">{f}_LTR#{c}\n{s[:int(m[1])]}\n>{f}_I#{c}\n{s[int(m[1]):len(s) - int(m[1])]}\n" if m else f">{f}#{c}\n{s}\n")
    for x in (".truth.bed", ".truth.out", ".genes.bed", ".bodies.bed", ".cds.bed", ".lib.fasta", ".parts.fasta"): os.replace(a.out + x + ".part", a.out + x)
    tot = sum(v[1] for v in per.values())
    print(f"{a.out}: {len(piece)} rows of {len(order)} elements, {tot / 1e6:.2f} Mb in {len(per)} families "
          f"({n['full']} whole, {n['frag']} fragments, {n['solo']} solo LTRs, {n['piece']} pieces of cut elements, {n['nested']} nested); "
          f"{len(genes)} genes; {lost} copies without an alignment to their family; {moved} coding parts moved by a scar, {bad} left out for one; {rare} families with fewer than three rows are not in the library")
    if ask:
        v = [(ask[c], d) for c, d in asked_vs if c in ask and d >= 0]
        if v:
            mx = sum(x for x, _ in v) / len(v); my = sum(y for _, y in v) / len(v)
            cov = sum((x - mx) * (y - my) for x, y in v); sx = sum((x - mx) ** 2 for x, _ in v) ** .5; sy = sum((y - my) ** 2 for _, y in v) ** .5
            print(f"   age asked against age measured on {len(v)} whole copies: mean {mx:.2f}% and {my:.2f}%, correlation {cov / max(1e-9, sx * sy):.3f}")


if __name__ == "__main__": main()
