#!/usr/bin/env python3
"""cost.py GENOME ARMS.tsv: time and memory per arm and step, from run.tsv of the tools, time.txt of RepeatMasker and OUT.fa.tsv of
clean_library.sh. The names of the arms say which run made their library (rm2.s1, refrain.holdout.d1, either with .clean), and its
content has to agree; content alone cannot tell, because two runs may give the same library, above all an empty one ("-" in ARMS.tsv).

Clock time includes waiting for the disk; processor time is the steadier number. largest_process_GB is what GNU time reports. It must
not be compared: refrain is one process, RepeatModeler and RepeatMasker are many. job_GB is for that: the most that all processes
of the job held together, looked at every second, so never less than the largest one. job_with_file_cache_GB is the peak of the
kernel, which also counts files kept in memory while there is room; it shows what the job was seen to use, not what it needs.
"-" is for what was not measured (runs before this was added, or a machine without control groups)."""
import glob, hashlib, os, re, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from annot import arms
W = os.environ["W"]; N = sys.argv[1]; md = lambda p: hashlib.md5(open(p, "rb").read() if p != "-" else b"").hexdigest()
def sec(t): return round(sum(float(x) * 60 ** i for i, x in enumerate(reversed(t.split(":")))))
def row(threads, wall, cpu, peak, job="-", cache="-"):
    gb = lambda x: "-" if x == "-" else round(int(x) / 1e6, 1)
    return threads, sec(wall), round(float(cpu)), gb(peak), gb(job if job == "-" else max(int(job), int(peak))), gb(cache)
def table(p):
    h, v = [l.rstrip("\n").split("\t") for l in open(p)][:2]; return dict(zip(h, v))
def run(p):
    d = table(p); return row(d["threads"], d["wall"], d["cpu_s"], d["peak_kB"], d.get("job_kB", "-"), d.get("job_cache_kB", "-"))
def gnu(p):
    t = open(p).read(); g = lambda x: (re.search(x + r".*?: (\S+)$", t, re.M) or [0, "-"])[1]
    return row(g("Threads"), re.search(r"Elapsed.*\): (\S+)", t)[1], float(g("User time")) + float(g("System time")), g("Maximum resident"), g("Job, all processes"), g("Job, kernel peak"))
known = {}      # for arms with other names: library -> run, if it is not empty
for d, f in [(d, "families.fa") for d in glob.glob(f"{W}/rm2/{N}.s*")] + [(d, "library.fa") for d in glob.glob(f"{W}/refrain/{N}/*")]:
    if os.path.exists(f"{d}/run.tsv") and os.path.exists(f"{d}/{f}") and os.path.getsize(f"{d}/{f}"): known.setdefault(md(f"{d}/{f}"), []).append(f"{d}/run.tsv")
def made(arm, lib):
    """the files with the cost of making this library, one per step"""
    m = re.fullmatch(r"(rm2|refrain)\.(.+?)(\.clean)?", arm)
    d, f = (None, None) if not m else (f"{W}/rm2/{N}.{m[2]}", "families.fa") if m[1] == "rm2" else (f"{W}/refrain/{N}/{m[2]}", "library.fa")
    if not d or not os.path.exists(f"{d}/run.tsv"):
        r = known.get(md(lib), []) if os.path.exists(lib) else []; return [("library", r[0])] if len(r) == 1 else []
    raw = f"{d}/{f}"; steps = [("library", f"{d}/run.tsv")]
    if m[3]:
        c = f"{W}/clean/{N}.{m[1]}.{m[2]}.fa"
        if not os.path.exists(c + ".tsv"): sys.exit(f"{arm}: no {c}.tsv")
        t = table(c + ".tsv")
        if t["library_md5"] != md(raw): sys.exit(f"{c} was not made from {raw}")
        if t["protexcluder"] != "repaired": sys.exit(f"{c} was made by the published ProtExcluder; arm E is the repaired one, the stronger rival")
        raw = c; steps.append(("cleaning", c + ".tsv"))
    if md(raw) != md(lib): sys.exit(f"{arm}: {lib} is not {raw}")
    return steps
print("arm\tstep\tthreads\twall_s\tcpu_s\tlargest_process_GB\tjob_GB\tjob_with_file_cache_GB")
for a in arms(sys.argv[2]):
    if a["kind"] == "refrain": print(a["arm"], "library and annotation", *run(a["time"]), sep="\t"); continue
    for s, p in made(a["arm"], a["library"]) or [("library", None)]: print(a["arm"], s, *(run(p) if p else ("-",) * 6), sep="\t")
    print(a["arm"], "annotation", *(gnu(a["time"]) if os.path.exists(a["time"]) else ("-",) * 6), sep="\t")
