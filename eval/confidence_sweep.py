#!/usr/bin/env python3
"""Score the runs of confidence_sweep.sh: confidence_sweep.py score RUNS NAME... > table.tsv (each run with evaluate.py and cds.py, 4 at once)
and draw them: confidence_sweep.py plot table.tsv FIGURE.svg NAME=title... (genomes: F1 above, hidden coding sequence below)
or, for simulations with complete truth, confidence_sweep.py plotsims table.tsv FIGURE.svg NAME=title... (F1 only, one line each)
Columns: F1, sensitivity and precision of interspersed repeats and satellites; coding sequence of host genes hidden by these and by
everything in lower case ("all"), and genes that lose at least half of theirs. A simulation has no genes, but its truth is complete."""
import concurrent.futures as cf, glob, json, os, re, subprocess, sys
E = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, E)
COLS = "genome cutoff families f1 sens prec pred_mb cds cds_all half half_all genes ref_cds ref_half".split()


def score(job):
    from fit_confidence import SETS
    run, n, c = job
    D = os.path.dirname(E) + "/data/"
    g, truth, cmap, host = (D + "work/hs1_19.fa", D + "work/hs1_19.truth.out", None, D + "genes/hs1.host.bed") if n == "hs1_19" else SETS[n]
    pred, js = f"{run}/{c}/{n}.gff3", f"{run}/{c}/{n}.json"; r = dict(genome=n, cutoff=c, families=sum(1 for _ in open(f"{run}/{c}/{n}.families.tsv")) - 1)
    subprocess.run([sys.executable, E + "/evaluate.py", "--genome", g, "--truth", truth, "--pred", pred, "--json", js] + (["--class-map", cmap] if cmap else []), check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    o = json.load(open(js)); r.update(pred_mb=o["pred_bp"] / 1e6, **{k: o["overall"][k] for k in ("f1", "sens", "prec")})
    genes = host.replace(".host.bed", ".bed")
    if host.endswith(".host.bed") and os.path.exists(genes):
        t = subprocess.run([sys.executable, E + "/cds.py", g, genes, pred, truth] + ([cmap] if cmap else []), check=True, capture_output=True, text=True).stdout
        for name, a, b in (("prediction", "cds", "half"), ("all masked", "cds_all", "half_all"), ("reference", "ref_cds", "ref_half")):
            m = re.search(rf"^{name}\s+host\s+(\d+) genes.*?masked\s+([\d.]+)%; genes half masked (\d+)", t, re.M); r["genes"], r[a], r[b] = int(m[1]), float(m[2]), int(m[3])
    return r


INK, SOFT, GRID, BLUE, ORANGE, AQUA, BAND = "#1f1f1f", "#6b6b6b", "#e6e6e6", "#257de0", "#f47230", "#00b894", "#e9f1fb"
DEFAULT = 0.8


def table(path, names):
    rows = [dict(zip(COLS, l.rstrip("\n").split("\t"))) for l in open(path)][1:]
    # at 1.0 almost only satellites are left: F1 falls off the scale, so it is in the table but not in the figure
    return {n: sorted((float(r["cutoff"]), r) for r in rows if r["genome"] == n and float(r["cutoff"]) < 1) for n in names}


def style():
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    plt.rcParams.update({"font.family": "sans-serif", "font.size": 9, "svg.fonttype": "none", "svg.hashsalt": "refrain", "axes.edgecolor": GRID, "axes.labelcolor": SOFT,
                         "xtick.color": SOFT, "ytick.color": SOFT, "axes.spines.top": False, "axes.spines.right": False, "axes.spines.left": False})
    return plt


def dress(a, xlabel):
    a.grid(axis="y", color=GRID, lw=.8); a.set_axisbelow(True); a.tick_params(length=0); a.set_xlim(-.03, .93); a.set_xticks([0, .2, .4, .6, .8])
    a.axvline(DEFAULT, color=SOFT, lw=1, ls=(0, (3, 3)), zorder=1)
    if xlabel: a.set_xlabel("confidence cut-off")


def plot(path, out, titles):
    plt = style(); data = table(path, titles); names = list(titles); wide = 3; blocks = -(-len(names) // wide)
    fig = plt.figure(figsize=(9.6, 4.3 * blocks + .3), facecolor="white")
    outer = fig.add_gridspec(blocks, wide, hspace=.3, wspace=.3, left=.075, right=.985, top=1 - .55 / (4.3 * blocks + .3), bottom=.5 / (4.3 * blocks + .3))
    f1 = {n: [float(r["f1"]) for _, r in data[n]] for n in names}
    span = max(max(v) - min(v) for v in f1.values()) * 1.18   # one span for all, so that slopes can be compared
    top = max(float(r["cds"]) for n in names for _, r in data[n]) * 1.08
    for i, n in enumerate(names):
        x = [c for c, _ in data[n]]; inner = outer[i // wide, i % wide].subgridspec(2, 1, hspace=.16); a, b = fig.add_subplot(inner[0]), fig.add_subplot(inner[1])
        best = max(f1[n]); k = f1[n].index(best); a.set_ylim(best + span * .12 - span, best + span * .12)
        a.axhspan(best - .005, best, color=BAND, lw=0, zorder=0)
        a.plot(x, f1[n], color=BLUE, lw=2, marker="o", ms=4.5, mec="white", mew=.8, zorder=3); a.set_title(titles[n], loc="left", color=INK, fontsize=10.5, fontweight="bold", pad=8)
        a.plot(x[k], best, marker="o", ms=8.5, mfc="none", mec=BLUE, mew=1.5, zorder=4); dress(a, False); a.set_xticklabels([])
        c = [float(r["cds"]) for _, r in data[n]]; ref = float(data[n][0][1]["ref_cds"])
        b.axhline(ref, color=SOFT, lw=1.2, zorder=2); b.plot(x, c, color=ORANGE, lw=2, marker="o", ms=4.5, mec="white", mew=.8, zorder=3); b.set_ylim(0, top); dress(b, i + wide >= len(names))
        if i % wide == 0: a.set_ylabel("F1"); b.set_ylabel("coding sequence masked (%)")
        if i == 0:
            a.annotate("default", (DEFAULT, a.get_ylim()[0]), xytext=(-3, 4), textcoords="offset points", ha="right", color=SOFT, fontsize=8)
        if ref == max(float(data[m][0][1]["ref_cds"]) for m in names):   # said once, where the line is clear of the curve
            b.annotate("masked by the reference", (0, ref), xytext=(0, 4), textcoords="offset points", va="bottom", color=SOFT, fontsize=8)
    fig.savefig(out, metadata={"Date": None} if out.endswith(".svg") else None, dpi=150)


def plotsims(path, out, titles):
    plt = style(); data = table(path, titles); fig, a = plt.subplots(figsize=(6.4, 3.6), facecolor="white"); fig.subplots_adjust(left=.1, right=.76, top=.95, bottom=.14)
    for (n, t), col in zip(titles.items(), (BLUE, ORANGE, AQUA)):
        x = [c for c, _ in data[n]]; y = [float(r["f1"]) for _, r in data[n]]; a.plot(x, y, color=col, lw=2, marker="o", ms=5, mec="white", mew=.8, zorder=3)
        a.annotate(t, (x[-1], y[-1]), xytext=(9, 0), textcoords="offset points", va="center", color=INK, annotation_clip=False)
    dress(a, True); a.set_ylabel("F1"); a.annotate("default", (DEFAULT, a.get_ylim()[0]), xytext=(-3, 4), textcoords="offset points", ha="right", color=SOFT, fontsize=8)
    fig.savefig(out, metadata={"Date": None} if out.endswith(".svg") else None, dpi=150)


def main():
    if sys.argv[1] == "score":
        run = sys.argv[2]; jobs = [(run, n, p.split("/")[-2]) for n in sys.argv[3:] for p in sorted(glob.glob(f"{run}/*/{n}.ok"))]
        print("\t".join(COLS))
        with cf.ThreadPoolExecutor(4) as x:
            for r in x.map(score, jobs): print("\t".join(f"{r[k]:.4f}" if isinstance(r.get(k), float) else str(r.get(k, "-")) for k in COLS), flush=True)
    elif sys.argv[1] in ("plot", "plotsims"):
        globals()[sys.argv[1]](sys.argv[2], sys.argv[3], dict(a.split("=", 1) for a in sys.argv[4:]))


if __name__ == "__main__": main()
