#!/usr/bin/env python3
"""test_lock.py: the lock on sealed genomes and the checks against results of an earlier run, in a folder with made-up files. Takes seconds; wants
bash, flock and numpy, but none of the programs that are compared. Ends with an error if anything differs."""
import gzip, hashlib, os, shutil, subprocess, sys, tempfile
HERE = os.path.dirname(os.path.abspath(__file__)); bad = []; K = "test_sealed"; V = "a" * 40
def write(p, s):
    os.makedirs(os.path.dirname(p), exist_ok=True)
    with (gzip.open(p, "wt") if p.endswith(".gz") else open(p, "w")) as o: o.write(s)
def same(what, got, want):
    if got != want: bad.append(what)
    print("ok   " if got == want else "WRONG", what, "" if got == want else f"got {got}, expected {want}")


with tempfile.TemporaryDirectory() as W:
    W = os.path.realpath(W); C = W + "/code"; shutil.copytree(HERE, C, ignore=shutil.ignore_patterns("__pycache__", "frozen", "refrain.version", "*.gz")); R = f"{W}/refrain/{K}/holdout"; env = {"PATH": os.environ["PATH"], "W": W}
    for f, l in (("genomes.tsv", "sealed\tSaccharomyces cerevisiae\tx\tx\tx\tx\t-"), ("orders.tsv", "Saccharomycetales"), ("gene_sets.tsv", "a\ta\tFungi\ta\tfly\tspecies\t-")): open(f"{C}/{f}", "a").write(f"{K}\t{l}\n")
    def run(*a, **e):
        r = subprocess.run(list(a), env={**env, **e}, capture_output=True, text=True); return r.returncode, r.stderr + r.stdout
    def sh(x, *a, **e): return run("bash", f"{C}/{x}", *a, **e)
    def py(x, *a): return run(sys.executable, f"{C}/{x}", *a)
    seq = "ACGT" * 50; LIB = ">m#DNA\nACGTACGTACGTACGT\n"; OUT = "SW\nscore\n\n900 1.0 0.0 0.0 c 1 50 (150) + m DNA 1 50 (0) 1\n"; low = f">c\n{seq[:50].lower()}{seq[50:]}\n"; G = f"{W}/genes/{K}/{K}"
    write(f"{W}/genomes/{K}/{K}.fa", f">c\n{seq}\n"); write(C + "/refrain.version", V + "\n"); write(R + "/library.fa", LIB); write(f"{R}/{K}.fa.masked.gz", low); write(f"{R}/{K}.gff3.gz", "c\tx\tDNA\t1\t50\t1\t+\t.\tID=a;Name=m;Classification=DNA\n"); write(R + "/run.tsv", f"genome\tcommit\tfamilies\n{K}\t{V}\t1\n")
    write(f"{W}/rm2/{K}.s1/families.fa", LIB.replace("m#", "r#")); write(G + ".groups.bed", "c\t0\t60\tg\t3\t+\n"); write(G + ".tandem.bed", ""); write(G + ".genes.tsv", "gene\tfamily\ng\tg\n"); write(f"{G[:-len(K)]}predict/hints.gff", "")
    for m, l in (("rm2.s1", f"{W}/rm2/{K}.s1/families.fa"), ("refrain.holdout", R + "/library.fa")): d = f"{W}/mask/{K}/{m}"; write(f"{d}/{K}.fa.out.gz", OUT); write(f"{d}/{K}.fa.masked.gz", low); shutil.copy(l, d + "/lib.fa")
    write(W + "/arms.tsv", f"arm\tkind\tannotation\tlibrary\tmasked\ttime\nx\trefrain\t{R}/{K}.gff3.gz\t-\t-\t-\n")
    os.makedirs(W + "/other"); os.symlink(f"{R}/{K}.fa.masked.gz", W + "/other/link.fa.gz"); os.makedirs(W + "/tools/mamba/envs/score/bin"); os.symlink(sys.executable, W + "/tools/mamba/envs/score/bin/python3")
    sums = "".join(f"{hashlib.sha256(open(f'{C}/{x}', 'rb').read()).hexdigest()}  code/{x}\n" for x in ("hidden_genes.py", "env.sh", "lock.py", "arms.sh"))
    T = [("refrain.sh", sh, (K, "shipped", "1")), ("refrain.sh, other name", sh, (K, "trial", "1")), ("mask.sh", sh, (K, R + "/library.fa", "refrain.holdout.d1", "1")), ("mask.sh, false name", sh, (K, R + "/library.fa", "rm2.s2", "1")), ("clean_library.sh", sh, (R + "/library.fa", K, f"{W}/clean/{K}.refrain.holdout.fa", "1")),
         ("predict.sh", sh, (K, "holdout.own", f"{R}/{K}.fa.masked.gz", "1")), ("predict.sh, false name and link", sh, (K, "rm2.s1", W + "/other/link.fa.gz", "1")),
         ("hidden_genes.py", py, (G + ".groups.bed", W + "/h", f"holdout.own={R}/{K}.fa.masked.gz")), ("hidden_genes.py, false name", py, (G + ".groups.bed", W + "/h", f"rm2.s1={R}/{K}.fa.masked.gz")), ("score_genes.py", py, (K, W + "/s", "holdout.own=x.gtf")), ("soft_mask.py", py, (f"{W}/genomes/{K}/{K}.fa", f"{R}/{K}.gff3.gz", W + "/m.fa.gz")),
         ("library_quality.py", py, (R + "/library.fa", W + "/q", "1")), ("families.py", py, ("split", R + "/library.fa", W + "/a", W + "/b", "t", "1")), ("bases.py", py, (f"{W}/genomes/{K}/{K}.fa", W + "/c", W + "/arms.tsv", G + ".tandem.bed", W + "/b", "1", "--reference", "none"))]
    for frozen in ("", "b" * 40):
        if frozen: write(C + "/frozen", frozen + "\n" + sums)
        for what, how, a in T: r = how(what.split(",")[0], *a); same(f"locked{', another version frozen' if frozen else ''}: {what}", (r[0] != 0, "is sealed" in r[1]), (True, True))
    os.remove(C + "/frozen"); same("locked: what was made without refrain is not refused", [run("bash", "-euo", "pipefail", "-c", f". $W/code/env.sh; without_refrain {K} {n} {f}; echo well")[1] for n, f in (("rm2.s1", f"$W/rm2/{K}.s1/families.fa"), ("curated", "$W/refs/x.fa"), ("rm2.s1.clean", f"$W/clean/{K}.rm2.s1.fa"), ("none", f"$W/genomes/{K}/{K}.fa"))], ["well\n"] * 4)
    arms = lambda t: sorted({l.split("\t")[5] for l in list(open(f"{W}/scores/{t}.hidden.summary.tsv"))[1:]}); g = lambda *a, **e: sh("gene_scores.sh", K, "1", *a, PREDICT="no", **e)
    same("locked: gene_scores.sh takes the arms without refrain", (g()[0], arms(K)), (0, ["rm2.s1"])); write(C + "/frozen", V + "\n" + sums)
    old = open(C + "/hidden_genes.py").read(); write(C + "/hidden_genes.py", old + "# changed\n")
    for what, how, a in T: r = how(what.split(",")[0], *a); same("frozen, but a script was changed: " + what, (r[0] != 0, "is sealed" in r[1], "hidden_genes.py" in r[1]), (True, True, True))
    write(C + "/hidden_genes.py", old); write(C + "/frozen", V + "\n"); r = sh("refrain.sh", K, "shipped", "1"); same("frozen without checksums", (r[0] != 0, "is sealed" in r[1]), (True, True)); write(C + "/frozen", V + "\n" + sums)
    r = g(); same("frozen: a table without the new arms is not taken for finished", (r[0] != 0, "not with the arms of now" in r[1]), (True, True)); same("frozen: with another TAG", (g("all")[0], arms(K + ".all")), (0, ["holdout.own", "refrain.holdout", "rm2.s1"])); same("a finished table is taken as it is", g("all")[0], 0)
    r = sh("refrain.sh", K, "dev1", "1"); same("frozen: no other run on a sealed genome", (r[0] != 0, "only the runs of the plan" in r[1]), (True, True))
    B = f"{W}/tools/refrain-{V}/refrain"; write(B, "#!/bin/sh\nexit 1\n"); os.chmod(B, 0o755); r = sh("refrain.sh", K, "shipped", "1"); same("frozen: a run that breaks off leaves its name behind", (r[0] != 0, [l.split("\t")[1:] for l in open(W + "/refrain/sealed_runs.tsv")], os.path.exists(f"{W}/refrain/{K}/shipped")), (True, [[K, "shipped", V + "\n"]], False))
    write(f"{W}/mask/{K}/rm2.s1/lib.fa", LIB); r = g("t3"); same("a mask made with another library than its name says", (r[0] != 0, "was not made with" in r[1]), (True, True)); shutil.copy(f"{W}/rm2/{K}.s1/families.fa", f"{W}/mask/{K}/rm2.s1/lib.fa")
    write(R + "/run.tsv", f"genome\tcommit\tfamilies\n{K}\t{'c' * 40}\t1\n"); r = g("t4"); same("a run of another version", (r[0] != 0, "was made by refrain ccc" in r[1]), (True, True))
    md = lambda p: hashlib.md5(open(p, "rb").read()).hexdigest(); m = f"{W}/mask/{K}/rm2.s1/{K}.fa.masked.gz"; p = f"{W}/genes/{K}/predict/rm2.s1.gtf"
    for x, want in ((md(m), 0), ("d" * 32, 1)): write(p, f"# {K} rm2.s1 ab, AUGUSTUS 3.5.0, species fly, 200 bases, 25.00 % in lower case, mask {x}, 0:01 with 1 threads\n"); same("a prediction from " + ("this mask" if not want else "another mask"), sh("predict.sh", K, "rm2.s1", m, "1", HINTS="no")[0], want)
sys.exit(f"{len(bad)} wrong: {', '.join(bad)}" if bad else 0)
