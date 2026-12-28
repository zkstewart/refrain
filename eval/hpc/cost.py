#!/usr/bin/env python3
"""cost.py GENOME ARMS.tsv: time and memory per arm and step, from run.tsv of the tools and time.txt of RepeatMasker. A library
is traced to the run that made it by its content. Clock time includes waiting for the disk; processor time is the steadier number."""
import glob, hashlib, os, re, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from annot import arms
W = os.environ["W"]; N = sys.argv[1]; md = lambda p: hashlib.md5(open(p, "rb").read()).hexdigest()
def sec(t): return round(sum(float(x) * 60 ** i for i, x in enumerate(reversed(t.split(":")))))
def run(p):
    h, v = [l.rstrip("\n").split("\t") for l in open(p)][:2]; d = dict(zip(h, v)); return d["threads"], sec(d["wall"]), round(float(d["cpu_s"])), round(int(d["peak_kB"]) / 1e6, 1)
def gnu(p):
    t = open(p).read(); g = lambda x: re.search(x + r".*?: (\S+)$", t, re.M)[1]
    return "-", sec(re.search(r"Elapsed.*\): (\S+)", t)[1]), round(float(g("User time")) + float(g("System time"))), round(int(g("Maximum resident")) / 1e6, 1)
made = {}
for f, r in [(f"{d}/families.fa", f"{d}/run.tsv") for d in glob.glob(f"{W}/rm2/{N}.s*")] + [(f"{d}/library.fa", f"{d}/run.tsv") for d in glob.glob(f"{W}/refrain/{N}/*")]:
    if os.path.exists(f) and os.path.exists(r): made[md(f)] = r
print("arm\tstep\tthreads\twall_s\tcpu_s\tpeak_GB")
for a in arms(sys.argv[2]):
    r = made.get(md(a["library"])) if os.path.exists(a["library"]) else None
    if a["kind"] == "refrain": print(a["arm"], "library and annotation", *run(a["time"]), sep="\t"); continue
    print(a["arm"], "library", *(run(r) if r else ("-",) * 4), sep="\t")
    print(a["arm"], "annotation", *(gnu(a["time"]) if os.path.exists(a["time"]) else ("-",) * 4), sep="\t")
