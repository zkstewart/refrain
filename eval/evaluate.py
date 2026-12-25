#!/usr/bin/env python3
"""Base-level evaluation of a repeat annotation against a reference annotation.

Truth and prediction may each be RepeatMasker .out, GFF3 or 4+ column BED
(optionally gzipped). Reports overall and per-class sensitivity, specificity,
precision, FDR and F1, class agreement on shared bases, and masking of non-TE
coding sequence. Simple/low-complexity repeats are ignored on both sides unless
--with-simple is given, since many references omit them.
"""
import argparse, gzip, json, re, sys
from collections import defaultdict
import numpy as np

GROUPS = ["none", "LTR/Copia", "LTR/Gypsy", "LTR/other", "Pararetrovirus", "LINE", "SINE",
          "DNA/hAT", "DNA/MULE", "DNA/CACTA", "DNA/PIF", "DNA/TcMar", "DNA/other",
          "Helitron", "Satellite", "Unknown", "Host", "Simple"]
GID = {g: i for i, g in enumerate(GROUPS)}


def group(c):
    """Map any common class/family label onto one evaluation group."""
    l = c.lower()
    if l == "tandem_repeat": return "Simple"          # local tandem duplications; most references omit them
    if "tandem" in l: return "Satellite"
    if any(s in l for s in ("simple", "low_comp", "microsat", "ssr")): return "Simple"
    if "eve" == l.split("/")[-1] or "caulimo" in l or "pararetro" in l or "evirus" in l or "ertbv" in l: return "Pararetrovirus"
    if "host" in l or l in ("rrna", "trna", "snrna", "scrna", "srprna", "rna"): return "Host"
    if "satellite" in l or l.startswith("sat") or "rdna" in l or "telomer" in l or "centromer" in l or l.startswith("centro"): return "Satellite"
    if "helitron" in l or l.startswith("rc"): return "Helitron"
    if "sine" in l: return "SINE"
    if "line" in l.split("/")[0] or "penelope" in l or l.startswith("ple"): return "LINE"
    if "copia" in l: return "LTR/Copia"
    if "gypsy" in l: return "LTR/Gypsy"
    if l.startswith("ltr") or "dirs" in l or "erv" in l or "pao" in l: return "LTR/other"
    if l.startswith(("dna", "tir", "mite")):
        if "hat" in l: return "DNA/hAT"
        if "mule" in l or "mudr" in l or "mutator" in l: return "DNA/MULE"
        if "cmc" in l or "cacta" in l or "en-spm" in l or "enspm" in l or "cactg" in l: return "DNA/CACTA"
        if "pif" in l or "harbinger" in l or "tourist" in l or "/pile" in l or "/pole" in l: return "DNA/PIF"
        if "tcmar" in l or "mariner" in l or "stow" in l or "/mle" in l or "tc1" in l: return "DNA/TcMar"
        return "DNA/other"
    return "Unknown"


def op(p): return gzip.open(p, "rt") if p.endswith(".gz") else open(p)


def read_fai(fa):
    try:
        return {l.split("\t")[0]: int(l.split("\t")[1]) for l in open(fa + ".fai")}
    except FileNotFoundError:
        L, n = {}, None
        with op(fa) as f:
            for l in f:
                if l[0] == ">": n = l[1:].split()[0]; L[n] = 0
                else: L[n] += len(l.strip())
        with open(fa + ".fai", "w") as o:
            for k, v in L.items(): o.write(f"{k}\t{v}\n")
        return L


def intervals(path, cmap):
    """Yield (score, seq, start0, end, class)."""
    kind = None
    with op(path) as f:
        for l in f:
            if not l.strip() or l[0] == "#": continue
            t = l.rstrip("\n").split("\t")
            if len(t) >= 9 and t[3].isdigit() and t[4].isdigit():
                a = dict(x.split("=", 1) for x in t[8].split(";") if "=" in x)
                if a.get("Parent") or a.get("Coding") == "yes": continue   # parts; repetitive proteins, which are not masked
                c = a.get("Classification") or a.get("classification") or a.get("class") or t[2]
                yield float(t[5]) if t[5] not in (".", "") else 0.0, t[0], int(t[3]) - 1, int(t[4]), c
            elif len(t) >= 4 and t[1].isdigit() and t[2].isdigit():
                yield 0.0, t[0], int(t[1]), int(t[2]), cmap.get(t[3], t[3])
            else:
                p = l.split()
                if len(p) < 11 or not p[0].isdigit(): continue
                yield float(p[0]), p[4], int(p[5]) - 1, int(p[6]), cmap.get(p[9], p[10])


def paint(path, sizes, cmap, minscore=0):
    A = {k: np.zeros(v, np.uint8) for k, v in sizes.items()}
    rows = [r for r in intervals(path, cmap) if r[1] in A and r[0] >= minscore]
    rows.sort(key=lambda r: r[0])          # the best scoring hit is painted last
    # informative classes outrank "Unknown"/"Simple" at the same base
    for want in (lambda g: g in ("Unknown", "Simple"), lambda g: g not in ("Unknown", "Simple")):
        for s, q, b, e, c in rows:
            g = group(c)
            if want(g): A[q][b:e] = GID[g]
    return A, len(rows)


def ratios(tp, fp, fn, tn):
    sn = tp / (tp + fn) if tp + fn else float("nan")
    sp = tn / (tn + fp) if tn + fp else float("nan")
    pr = tp / (tp + fp) if tp + fp else float("nan")
    f1 = 2 * sn * pr / (sn + pr) if sn + pr > 0 else float("nan")
    return dict(sens=sn, spec=sp, prec=pr, fdr=1 - pr, f1=f1, acc=(tp + tn) / (tp + tn + fp + fn))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--genome", required=True)
    p.add_argument("--truth", required=True)
    p.add_argument("--pred", required=True)
    p.add_argument("--class-map", help="TSV of repeat name to class, for unlabelled references")
    p.add_argument("--cds", help="gene GFF3; CDS masked by the prediction is reported")
    p.add_argument("--seqs", help="comma-separated subset of sequences")
    p.add_argument("--min-truth-score", type=float, default=0)
    p.add_argument("--with-simple", action="store_true")
    p.add_argument("--json")
    a = p.parse_args()
    cmap = {}
    if a.class_map:
        for l in open(a.class_map):
            t = l.rstrip("\n").split("\t"); cmap[t[0]] = t[1]
    sizes = read_fai(a.genome)
    if a.seqs: sizes = {k: v for k, v in sizes.items() if k in set(a.seqs.split(","))}
    T, nt = paint(a.truth, sizes, cmap, a.min_truth_score)
    P, np_ = paint(a.pred, sizes, {})
    n = len(GROUPS); M = np.zeros((n, n), np.int64)
    for k in sizes:
        M += np.bincount(T[k].astype(np.int64) * n + P[k], minlength=n * n).reshape(n, n)
    raw = M.copy(); simple = GID["Simple"]
    if not a.with_simple:                  # treat simple repeats as "not annotated"; ignore disagreements at them
        M[:, 0] += M[:, simple] * (np.arange(n) != 0); M[0, 0] += M[0, simple]; M[:, simple] = 0
        M[simple, :] = 0
    tp, fp, fn, tn = M[1:, 1:].sum(), M[0, 1:].sum(), M[1:, 0].sum(), M[0, 0]
    out = {"n_truth": nt, "n_pred": np_, "truth_bp": int(tp + fn), "pred_bp": int(tp + fp),
           "simple_pred_bp": int(raw[:, simple].sum()), "genome_bp": int(sum(sizes.values()))}
    out["overall"] = ratios(tp, fp, fn, tn)
    print(f"truth {nt} features {out['truth_bp']/1e6:.2f} Mb; prediction {np_} features {out['pred_bp']/1e6:.2f} Mb"
          f" (+{out['simple_pred_bp']/1e6:.2f} Mb simple); genome {out['genome_bp']/1e6:.1f} Mb")
    print("overall  " + "  ".join(f"{k}={v:.4f}" for k, v in out["overall"].items()))
    print(f"\n{'class':<16}{'truth_Mb':>9}{'found%':>8}{'same_cls%':>10}{'other%':>8}{'unk%':>7} |{'pred_Mb':>9}{'in_truth%':>10}{'cls_prec%':>10}")
    out["classes"] = {}
    unk = GID["Unknown"]
    for g in GROUPS[1:]:
        i = GID[g]; t = M[i].sum(); q = M[:, i].sum()
        if not t and not q: continue
        found = M[i, 1:].sum(); same = M[i, i]
        r = dict(truth_bp=int(t), pred_bp=int(q), found=found / t if t else None, same=same / t if t else None,
                 unknown=M[i, unk] / t if t and g != "Unknown" else None,
                 in_truth=M[1:, i].sum() / q if q else None, class_prec=same / q if q else None)
        out["classes"][g] = r
        f = lambda x, w: f"{100*x:>{w}.1f}" if x is not None else " " * (w - 1) + "-"
        oth = (found - same - (M[i, unk] if g != "Unknown" else 0)) / t if t else None
        print(f"{g:<16}{t/1e6:>9.2f}{f(r['found'],8)}{f(r['same'],10)}{f(oth,8)}{f(r['unknown'],7)} |{q/1e6:>9.2f}{f(r['in_truth'],10)}{f(r['class_prec'],10)}")
    known = [i for i in range(1, n) if GROUPS[i] not in ("Unknown", "Simple", "Host")]
    sub = M[np.ix_(known, known)]
    if sub.sum(): out["class_agreement"] = float(np.trace(sub) / sub.sum()); 
    order = [GROUPS[i].split("/")[0] for i in known]
    if sub.sum():
        out["order_agreement"] = float(sum(sub[i, j] for i in range(len(known)) for j in range(len(known)) if order[i] == order[j]) / sub.sum())
        # superfamilies can only be compared where both sides name one
        full = [i for i, k in enumerate(known) if not GROUPS[k].endswith("/other")]; s2 = sub[np.ix_(full, full)]
        out["superfamily_agreement"] = float(np.trace(s2) / max(1, s2.sum()))
        print(f"\nagreement on shared bases: order {out['order_agreement']:.4f}, superfamily where both name one {out['superfamily_agreement']:.4f}, all classes {out['class_agreement']:.4f}")
    if a.cds:
        C = {k: np.zeros(v, bool) for k, v in sizes.items()}
        with op(a.cds) as f:
            for l in f:
                t = l.split("\t")
                if len(t) > 8 and t[2] == "CDS" and t[0] in C: C[t[0]][int(t[3]) - 1:int(t[4])] = True
                elif 3 <= len(t) <= 8 and t[0] in C and t[1].isdigit(): C[t[0]][int(t[1]):int(t[2])] = True
        tot = both = pm = tm = 0
        for k in C:
            c = C[k]; pp = (P[k] > 0) & (P[k] != simple); tt = (T[k] > 0) & (T[k] != simple)
            tot += c.sum(); pm += (c & pp).sum(); tm += (c & tt).sum(); both += (c & pp & tt).sum()
        out["cds"] = dict(total=int(tot), pred=int(pm), truth=int(tm), pred_only=int(pm - both))
        print(f"CDS {tot/1e6:.2f} Mb: masked by prediction {100*pm/tot:.2f}%, by truth {100*tm/tot:.2f}%, by prediction only {100*(pm-both)/tot:.2f}%")
    if a.json: json.dump(out, open(a.json, "w"), indent=1, default=float)


if __name__ == "__main__": main()
