#!/usr/bin/env python3
"""Score the runs of confidence_sweep.sh: confidence_sweep.py score RUNS NAME... > table.tsv (each run with evaluate.py and cds.py, 4 at once)
and draw them: confidence_sweep.py plot table.tsv FIGURE.svg NAME=title... [--sims NAME=title...]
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


def main():
    if sys.argv[1] == "score":
        run = sys.argv[2]; jobs = [(run, n, p.split("/")[-2]) for n in sys.argv[3:] for p in sorted(glob.glob(f"{run}/*/{n}.ok"))]
        print("\t".join(COLS))
        with cf.ThreadPoolExecutor(4) as x:
            for r in x.map(score, jobs): print("\t".join(f"{r[k]:.4f}" if isinstance(r.get(k), float) else str(r.get(k, "-")) for k in COLS), flush=True)


if __name__ == "__main__": main()
