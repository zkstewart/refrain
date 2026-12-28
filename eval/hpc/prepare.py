#!/usr/bin/env python3
"""prepare.py KEY...: fetch genomes of genomes.tsv and make the one file per genome that every program gets:
nuclear sequences only, upper case, the first word as name, no letter but ACGTN. Genes and proteins are kept as they
came. Writes $W/genomes/KEY/{KEY.fa, KEY.fa.fai, genes.gz, proteins.faa.gz, source.tsv}."""
import collections, gzip, hashlib, os, re, shutil, subprocess, sys, time
W = os.environ["W"]; HERE = os.path.dirname(os.path.abspath(__file__))
ORGANELLE = re.compile(r"mitochondri|chloroplast|plastid|apicoplast|kinetoplast", re.I)
NAMES = {"chrM", "chrMT", "MT", "Mt", "Pt", "MtDNA", "ChrM", "ChrC", "chrC", "ChrPt", "ChrMt", "chrPt", "chrMt"}
rows = [l.rstrip("\n").split("\t") for l in open(HERE + "/genomes.tsv") if l[0] != "#"]
SUM = {l.split()[1][:-3]: l.split()[0] for l in open(HERE + "/genomes.sha256")}       # of KEY.fa, as every program of the benchmark got it
T = {r[0]: dict(zip(rows[0], r)) for r in rows[1:]}

def fetch(src, to):
    if src.startswith("upload:"): shutil.copy(f"{W}/upload/{src[7:]}", to + ".part")
    else:
        for k in range(5):
            if subprocess.run(["curl", "-sSfL", "--retry", "3", "-C", "-", "-A", "genome-benchmark", "-o", to + ".part", src]).returncode == 0: break
            time.sleep(30)
        else: sys.exit(f"cannot fetch {src}")
    os.replace(to + ".part", to)
    return hashlib.md5(open(to, "rb").read()).hexdigest()

def text(p):
    return gzip.open(p, "rt") if open(p, "rb").read(2) == b"\x1f\x8b" else open(p)

for k in sys.argv[1:]:
    if T[k]["genome"] == "simulate.sh": print(k, "is made by simulate.sh, there is nothing to fetch"); continue
    t, d = T[k], f"{W}/genomes/{k}"; fa = f"{d}/{k}.fa"
    if os.path.exists(fa): print(k, "is there already"); continue
    os.makedirs(d, exist_ok=True); log = []
    raw = f"{d}/genome.raw"; log.append(("genome", t["genome"], fetch(t["genome"], raw)))
    n = collections.Counter(); left, seen, h = [], set(), hashlib.sha256(); keep = False; name = None; at = 0; line = 80; buf = ""
    with open(fa + ".part", "w") as o, open(fa + ".fai", "w") as fai:
        def end():
            global buf
            if keep:
                if buf: put(buf + "\n")
                fai.write(f"{name}\t{size}\t{start}\t{line}\t{line + 1}\n")
            buf = ""
        def put(s):
            global at
            o.write(s); h.update(s.encode()); at += len(s)
        size = start = 0
        for l in text(raw):
            if l[0] == ">":
                end(); w = l[1:].split(); name = w[0]; keep = not (ORGANELLE.search(l) or name in NAMES)
                if name in seen or len(name) > 50: sys.exit(f"{k}: name {name} is double or too long")
                seen.add(name)
                if keep: put(f">{name}\n"); size, start = 0, at; n["sequences"] += 1
                else: left.append(name)
            elif keep:
                s = re.sub("[^ACGTN]", "N", l.strip().upper()); size += len(s); n["bases"] += len(s); n["unknown"] += s.count("N"); n["GC"] += s.count("G") + s.count("C"); buf += s
                if len(buf) >= line:
                    m = len(buf) // line * line
                    put("\n".join(buf[i:i + line] for i in range(0, m, line)) + "\n"); buf = buf[m:]
        end()
    os.remove(raw)
    for what, to in (("genes", "genes.gz"), ("proteins", "proteins.faa.gz")):
        if t[what] == "-": continue
        p = f"{d}/{to}"; log.append((what, t[what], fetch(t[what], p)))
        if open(p, "rb").read(2) != b"\x1f\x8b":
            b = open(p, "rb").read()
            with gzip.GzipFile(p, "wb", mtime=0) as z: z.write(b)
    if t["genes"] != "-":
        have = {l.split("\t")[0] for l in text(f"{d}/genes.gz") if l[0] not in "#\n" and l.count("\t") >= 7 and l.split("\t")[2] == "CDS"}
        lost = have - seen
        log.append(("gene_sequences", f"{len(have)} with coding sequence", f"{len(lost)} not in the genome: {' '.join(sorted(lost)[:5])}"))
    with open(f"{d}/source.tsv", "w") as o:
        for x in log: print(*x, sep="\t", file=o)
        print("fetched", time.strftime("%Y-%m-%d"), t["assembly"], sep="\t", file=o); print("left_out", ",".join(left) or "-", "", sep="\t", file=o)
        print("sha256", h.hexdigest(), f"{k}.fa", sep="\t", file=o)
        if SUM.get(k, h.hexdigest()) != h.hexdigest(): sys.exit(f"{k}: not the sequence of genomes.sha256")
        print("size", n["bases"], f"{n['sequences']} sequences, GC {n['GC'] / max(1, n['bases'] - n['unknown']):.3f}, N {n['unknown']}", sep="\t", file=o)
    os.replace(fa + ".part", fa); print(k, open(f"{d}/source.tsv").read(), sep="\n", flush=True)
