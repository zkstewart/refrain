#!/usr/bin/env python3
"""sim_source.py OUT_DIR GENOME.fna.gz GENES.gff.gz PROTEINS.faa.gz SWISSPROT.fasta.gz REPBASE_DIR REPEATPEPS.lib [RM.out.gz] [--train MB] [--threads N]
What a simulated genome takes from a real one: statistics of its sequence, and host genes. NCBI's own files are used.

  train.fa, te.tsv, tandem.tsv, bodies.tsv   input of `rusted-garlic build`: sequences for training, the repeats and genes
                                             in them (left out when bases are counted), tandem repeats of up to 50 bases
  ages.tsv     the divergence of the real repeats (RepeatMasker's own table at NCBI, when it is given), as bases per
               1 % bin: the age distribution a simulated genome is given
  genes.tsv    host genes: name, sequence, start, end, strand, family, product, lengths of introns, coding exons with the
               20 bases of intron that touch them (lower case)
Swiss-Prot and RepeatPeps are given as FASTA; the diamond databases are built beside them once.
A gene is taken if its protein matches a protein of Swiss-Prot that is no transposon protein, over half its length, and if
neither the protein nor the exons match a transposon (RepeatPeps, Repbase); a frame that is not open is refused. Neither
tool's output plays a part. Untranslated regions and the insides of introns stay behind, because real ones hold transposons
that nobody has listed. Needs diamond, blastn and trf in PATH."""
import argparse, collections, glob, gzip, os, re, subprocess, sys, tempfile
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from references import TE, fasta
from sim_families import rc, tr
FLANK, SHORT = 20, 60
TEWORD = re.compile(r"transpos|retrovir|\bgag\b|\bpol\b|polyprotein|reverse transcriptase|copia|gypsy|LINE-1|Ty[1-5]|integrase|endogenous|helitron|\bORF[12]p?\b", re.I)


def genome(p):
    n, s = None, []
    with gzip.open(p, "rt") as f:
        for l in f:
            if l[0] == ">":
                if n: yield n, "".join(s)
                n, s = l[1:].split()[0], []
            else: s.append(l.strip())
    if n: yield n, "".join(s)


def genes(p):
    """Longest coding sequence of each protein-coding gene: {gene: (sequence, strand, exons, protein, product)}, and gene bodies"""
    G, tx, body = {}, collections.defaultdict(list), []; info = {}; parent = {}
    with gzip.open(p, "rt") as f:
        for l in f:
            if l[0] == "#": continue
            t = l.rstrip("\n").split("\t"); a = dict(x.split("=", 1) for x in t[8].split(";") if "=" in x)
            if t[2] in ("gene", "pseudogene"): body.append((t[0], int(t[3]) - 1, int(t[4]), a["ID"], t[6]))
            elif t[2] == "CDS" and "Parent" in a and a.get("protein_id"):
                k = (a["Parent"].split(",")[0], a["protein_id"]); tx[k].append((int(t[3]) - 1, int(t[4]))); info[k] = (t[0], t[6], a.get("gene") or a["Parent"], a["protein_id"], a.get("product", ""))
                if "exception" in a or "transl_except" in a or a.get("partial") == "true": info[k] = None
    for k, ex in tx.items():
        if info[k] is None: continue
        q, s, g, pr, d = info[k]; n = sum(e - b for b, e in ex)
        if g not in G or n > G[g][0]: G[g] = (n, q, s, sorted(ex), pr, d)
    return {g: v[1:] for g, v in G.items()}, body


def run(*c): return subprocess.run([str(x) for x in c], check=True, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True).stdout


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    for x in ("out", "genome", "gff", "proteins", "sprot", "repbase", "peps"): p.add_argument(x)
    p.add_argument("rm", nargs="?"); p.add_argument("--train", type=float, default=200); p.add_argument("--threads", type=int, default=4); a = p.parse_args(); os.makedirs(a.out, exist_ok=True); O = a.out + "/"
    size = {n: len(s) for n, s in genome(a.genome)}; train, tbp = [], 0
    for n in sorted(size, key=lambda n: (-size[n], n)):
        if tbp < a.train * 1e6 and size[n] >= 1e5 and tbp + size[n] <= max(a.train * 1.3e6, size[n]): train.append(n); tbp += size[n]
    G, body = genes(a.gff); at = collections.defaultdict(list); keep = {}
    for g, (q, s, ex, pr, d) in G.items(): at[q].append(g)
    low = []; tdir = tempfile.TemporaryDirectory(dir=os.environ.get("TMPDIR")); D = tdir.name + "/"
    with open(O + "train.fa", "w") as o:
        for n, s in genome(a.genome):
            if n in train: o.write(f">{n}\n{s.upper()}\n"); low += [(n, m.start(), m.end()) for m in re.finditer("[acgtn]+", s)]; open(D + n + ".fa", "w").write(f">{n}\n{s.upper()}\n")
            for g in at[n]:
                q, st, ex, pr, d = G[g]; x = []; it = []
                for i, (b, e) in enumerate(ex):
                    if i and b - ex[i - 1][1] <= SHORT: x[-1] += s[ex[i - 1][1]:b].lower() + s[b:e].upper(); continue      # a short intron comes along whole
                    if i: it.append(b - ex[i - 1][1] - 2 * FLANK); x[-1] += s[ex[i - 1][1]:ex[i - 1][1] + FLANK].lower()
                    x.append((s[b - FLANK:b].lower() if i else "") + s[b:e].upper())
                if st == "-": x = [rc(y.upper()) if y.isupper() else "".join(rc(c.upper()).lower() if c.islower() else rc(c) for c in re.findall("[a-z]+|[A-Z]+", y)[::-1]) for y in x[::-1]]; it = it[::-1]
                c = "".join(re.findall("[A-Z]+", "".join(x))); aa = tr(c)
                if len(c) % 3 == 0 and len(c) >= 150 and aa[0] == "M" and aa[-1] == "*" and "*" not in aa[:-1] and not re.search("[^ACGT]", "".join(x).upper()) and all(v >= 1 for v in it): keep[g] = (q, ex[0][0], ex[-1][1], st, d, it, x, aa[:-1], c)
    # tandem repeats of the training sequences
    procs = []
    def reap(k):
        while len(procs) >= k: procs.pop(0).wait()
    for n in train:
        reap(a.threads); procs.append(subprocess.Popen(["trf", n + ".fa", "2", "7", "7", "80", "10", "50", "500", "-h", "-ngs"], cwd=D, stdout=open(D + n + ".trf", "w"), stderr=subprocess.DEVNULL))
    reap(1); T = collections.defaultdict(list); nt = 0
    with open(O + "tandem.tsv", "w") as o:
        for n in train:
            for l in open(D + n + ".trf"):
                w = l.split()
                if len(w) < 15: continue
                T[n].append((int(w[0]) - 1, int(w[1])))
                if int(w[2]) <= 50: print(n, int(w[0]) - 1, w[1], "trf", *w[2:8], *w[8:13], w[13], sep="\t", file=o); nt += 1
    with open(O + "te.tsv", "w") as o:
        n_te = 0
        if a.rm:                                          # RepeatMasker's table with names, ages and joined pieces
            with gzip.open(a.rm, "rt") as f:
                for l in f:
                    w = l.split()
                    if len(w) < 14 or not w[0].isdigit() or w[4] not in train or re.match("Simple|Low|Satellite|rRNA|tRNA|snRNA|scRNA|srpRNA|RNA", w[10]): continue
                    b, e = (w[11], w[12]) if w[8] == "+" else (w[13], w[12])
                    print(w[4], int(w[5]) - 1, w[6], w[9], w[10], "+" if w[8] == "+" else "-", w[1], w[3], w[2], b, e, w[14] if len(w) > 14 else ".", sep="\t", file=o); n_te += 1
        else:                                             # only where; tandem repeats must not be hidden, or none would be modelled
            for n in train: T[n].sort()
            for n, b, e in low:
                if e - b >= 30 and sum(max(0, min(e, z) - max(b, y)) for y, z in T[n] if y < e and z > b) < .5 * (e - b): print(n, b, e, "soft", "Unknown", "+", 0, 0, 0, 1, e - b, ".", sep="\t", file=o); n_te += 1
    if not n_te or not nt: sys.exit(f"{a.out}: {n_te} repeats and {nt} tandem repeats in the training sequences; without them the model would learn real transposons as background")
    if a.rm:
        h = collections.Counter()
        with gzip.open(a.rm, "rt") as f:
            for l in f:
                w = l.split()
                if len(w) < 14 or not w[0].isdigit() or re.match("Simple|Low|Satellite|rRNA|tRNA|snRNA|scRNA|srpRNA|RNA", w[10]): continue
                h[min(49, int(float(w[1])))] += int(w[6]) - int(w[5]) + 1
        with open(O + "ages.tsv", "w") as o:
            print("# divergence of the repeats of " + os.path.basename(a.rm) + ", bases per 1 % bin", file=o)
            for i in range(50): print(i, i + 1, h[i], sep="\t", file=o)
    with open(O + "bodies.tsv", "w") as o:
        for q, b, e, g, s in body:
            if q in train: print(q, b, e, g, s, ".", ".", sep="\t", file=o)
    # which genes are certainly the host's?
    with open(D + "p.fa", "w") as o:
        for g, v in keep.items(): o.write(f">{g}\n{v[7]}\n")
    with open(D + "c.fa", "w") as o:
        for g, v in keep.items(): o.write(f">{g}\n{v[8]}\n")
    with open(D + "te.fa", "w") as o:
        i = 0
        for f in sorted(glob.glob(a.repbase + "/*.ref")):
            for h, s in fasta(f):
                w = [x.strip() for x in h.split("\t")]
                if not f.endswith("simple.ref") and len(w) > 2 and TE.get(w[1]): i += 1; o.write(f">{i}\n{s}\n")
    dm = ["-p", a.threads, "--quiet", "--masking", "0", "--tmpdir", D[:-1]]
    def db(path):
        """the diamond database of a protein FASTA, built beside it when it is not there yet"""
        d = re.sub(r"\.(fa|faa|fasta|lib)(\.gz)?$", "", path)
        if not os.path.exists(d + ".dmnd"): run("diamond", "makedb", "--in", path, "-d", d, "--quiet")
        return d + ".dmnd"
    hit = {}
    for l in run("diamond", "blastp", "-q", D + "p.fa", "-d", db(a.sprot), *dm, "-e", "1e-10", "-k", "5", "--query-cover", "50", "-f", "6", "qseqid", "stitle").splitlines():
        q, t = l.split("\t", 1); hit.setdefault(q, []).append(t)
    te = {l.split("\t")[0] for l in run("diamond", "blastp", "-q", D + "p.fa", "-d", db(a.peps), *dm, "-e", "1e-5", "-k", "1", "-f", "6", "qseqid").splitlines()}
    run("makeblastdb", "-in", D + "te.fa", "-dbtype", "nucl", "-out", D + "te")
    dna = {l.split("\t")[0] for l in run("blastn", "-query", D + "c.fa", "-db", D + "te", "-evalue", "1e-5", "-num_threads", a.threads, "-max_target_seqs", "5", "-outfmt", "6 qseqid pident length").splitlines() if float(l.split("\t")[1]) >= 80 and int(l.split("\t")[2]) >= 60}
    n = collections.Counter(); ok = {}
    for g, v in keep.items():
        why = "no relative in Swiss-Prot" if g not in hit else "relative is a transposon" if any(TEWORD.search(x) for x in hit[g]) or TEWORD.search(v[4]) else "matches RepeatPeps" if g in te else "matches Repbase" if g in dna else "taken"
        n[why] += 1
        if why == "taken": ok[g] = v
    # families: single linkage of proteins that are alike over most of their length
    with open(D + "k.fa", "w") as o:
        for g, v in ok.items(): o.write(f">{g}\n{v[7]}\n")
    up = {g: g for g in ok}
    def root(x):
        while up[x] != x: up[x] = up[up[x]]; x = up[x]
        return x
    for l in run("diamond", "blastp", "-q", D + "k.fa", "-d", D + "k.fa", *dm, "-e", "1e-10", "-k", "200", "--query-cover", "70", "--subject-cover", "70", "--id", "35", "-f", "6", "qseqid", "sseqid").splitlines():
        x, y = map(root, l.split("\t"))
        if x != y: up[max(x, y)] = min(x, y)
    fam = collections.defaultdict(list)
    for g in ok: fam[root(g)].append(g)
    order = {r: i + 1 for i, r in enumerate(sorted(fam, key=lambda r: (-len(fam[r]), r)))}
    with open(O + "genes.tsv.part", "w") as o:
        for g in sorted(ok, key=lambda g: (ok[g][0], ok[g][1], g)):
            q, b, e, s, d, it, x, _, _ = ok[g]; print(g, q, b, e, s, order[root(g)], d or "-", ",".join(map(str, it)) or "-", ",".join(x), sep="\t", file=o)
    os.replace(O + "genes.tsv.part", O + "genes.tsv")
    print(f"{a.out}: trained on {len(train)} sequences, {tbp / 1e6:.0f} Mb; {n_te} repeats masked, {nt} tandem repeats; {len(G)} genes, {len(keep)} with an open frame; " + ", ".join(f"{k} {v}" for k, v in n.most_common()) + f"; largest families {[len(fam[r]) for r in sorted(fam, key=lambda r: order[r])[:8]]}")


if __name__ == "__main__": main()
