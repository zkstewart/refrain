"""Shared by the scoring programs: genomes, annotations of every arm in one form, classes in one form.

All positions are global: the sequences of the genome one after the other, in the order of the .fai, 0-based and
end-exclusive. A row is "interspersed" if a model of the library made it, and "simple" if the annotator's own search for
simple repeats, low complexity or single tandem arrays did. That rule looks at who made the row and not at the class
written on it, so it is the same for every arm. Rows overlap; at each base the row with the best score counts, among
interspersed rows first. The class plays no part in that either."""
import gzip, os, re, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lock import guard

GROUPS = ["none", "LTR/Copia", "LTR/Gypsy", "LTR/other", "Pararetrovirus", "LINE", "PLE", "SINE", "DNA/hAT", "DNA/MULE", "DNA/CACTA", "DNA/PIF",
          "DNA/TcMar", "DNA/other", "Helitron", "Satellite", "Unknown", "RNA", "Simple"]
GID = {g: i for i, g in enumerate(GROUPS)}
ORDER = {g: g.split("/")[0] for g in GROUPS} | {"Pararetrovirus": "LTR"}
AGES = [5, 10, 15, 20, 30]              # per cent divergence of the reference copy
SIMPLE = ("simple", "low_comp", "tandem_repeat")


def group(c):
    """any class label -> one group; the same table for every arm"""
    l = c.lower().replace("?", ""); a = l.split("/")[0]
    if any(l.startswith(s) for s in SIMPLE): return "Simple"
    if a in ("rrna", "trna", "snrna", "scrna", "srprna", "rna"): return "RNA"
    if "caulimo" in l or "pararetro" in l: return "Pararetrovirus"
    if a.startswith("sat") or "satellite" in l or "centro" in a: return "Satellite"
    if "helitron" in l or a == "rc": return "Helitron"
    if a.startswith("sine"): return "SINE"
    if a == "ple" or "penelope" in l: return "PLE"
    if a.startswith("line"): return "LINE"
    if a.startswith("ltr"): return "LTR/Copia" if "copia" in l else "LTR/Gypsy" if "gypsy" in l else "LTR/other"
    if a.startswith(("dna", "tir", "mite")):
        s = l[len(a):]
        if "hat" in s: return "DNA/hAT"
        if "mule" in s or "mudr" in s or "mutator" in s: return "DNA/MULE"
        if "enspm" in s or "en-spm" in s or "cacta" in s or s in ("/cmc", "/cactg"): return "DNA/CACTA"
        if "pif" in s or "harbinger" in s or "tourist" in s: return "DNA/PIF"
        if "tcmar" in s or "mariner" in s or "stow" in s or "tc1" in s: return "DNA/TcMar"
        return "DNA/other"
    return "Unknown"


def op(p):
    return gzip.open(p, "rt") if open(p, "rb").read(2) == b"\x1f\x8b" else open(p)


def fasta(p):
    """yields (first word, rest of the header, sequence in upper case)"""
    h, s = None, []
    with op(p) as f:
        for l in f:
            if l[0] == ">":
                if h: yield h[0], " ".join(h[1:]), "".join(s).upper()
                h, s = l[1:].split() or ["?"], []
            else: s.append(l.strip())
    if h: yield h[0], " ".join(h[1:]), "".join(s).upper()


def library(p):
    """name without class -> (class, sequence)"""
    L = {}; guard([p])
    for n, _, s in fasta(p):
        a, _, c = n.partition("#")
        if a in L: raise SystemExit(f"{p}: {a} is there twice")
        L[a] = (c or "Unknown", re.sub("[^ACGT]", "N", s))
    if not L: raise SystemExit(f"{p}: no sequence in it")
    return L


class Genome:
    """sequence as one array of letters in CACHE/genome.bin, made on first use and shared by all processes"""
    def __init__(self, fa, cache):
        self.fa = fa; f = f"{cache}/genome"; os.makedirs(cache, exist_ok=True)
        if os.path.exists(f + ".tsv") and os.path.getmtime(f + ".tsv") < os.path.getmtime(fa): raise SystemExit(f"{fa} is newer than what {cache} keeps of it: another genome? Delete that folder")
        if not os.path.exists(f + ".tsv"):
            pid = os.getpid(); names = []
            with open(f"{f}.bin.{pid}", "wb") as o:
                for n, _, s in fasta(fa): names.append((n, len(s))); o.write(s.encode())
            os.replace(f"{f}.bin.{pid}", f + ".bin")
            with open(f"{f}.tsv.{pid}", "w") as o: o.writelines(f"{n}\t{k}\n" for n, k in names)
            os.replace(f"{f}.tsv.{pid}", f + ".tsv")
        t = [l.rstrip("\n").split("\t") for l in open(f + ".tsv")]
        self.names = [x[0] for x in t]; self.sizes = np.array([int(x[1]) for x in t], np.int64); self.start = np.r_[0, np.cumsum(self.sizes)]
        self.at = {n: int(self.start[i]) for i, n in enumerate(self.names)}; self.len = dict(zip(self.names, self.sizes.tolist())); self.total = int(self.start[-1])
        self.seq = np.memmap(f + ".bin", np.uint8, "r")
        if len(self.seq) != self.total: raise SystemExit(f"{f}.bin does not fit {f}.tsv")
    def where(self, x):
        i = int(np.searchsorted(self.start, x, "right")) - 1; return self.names[i], int(x - self.start[i])
    def bounds(self, x):
        i = int(np.searchsorted(self.start, x, "right")) - 1; return int(self.start[i]), int(self.start[i + 1])
    def text(self, b, e): return self.seq[b:e].tobytes().decode()


class Rows:
    """annotation of one arm, sorted by position"""
    def __init__(self, path, G, lib=None, cmap=None):
        guard([path]); gff = ".gff" in os.path.basename(path); R = []; ni, ci = {}, {}; self.skipped = 0; own = set(lib) if lib else None; strange = 0
        with op(path) as f:
            for l in f:
                if gff:
                    if l[0] == "#" or l.count("\t") < 8: continue
                    t = l.rstrip("\n").split("\t"); a = dict(x.split("=", 1) for x in t[8].split(";") if "=" in x)
                    if a.get("Parent"): continue
                    if a.get("Coding") == "yes": self.skipped += 1; continue      # listed, but not masked
                    q, b, e, sc, sd = t[0], int(t[3]) - 1, int(t[4]), float(t[5] if t[5] != "." else 0), t[6] == "-"
                    n, c, dv = a["Name"], a.get("Classification") or t[2], 100 * float(a.get("Divergence", "nan"))
                    x = a.get("Target", "? 0 0").split(); cb, ce, cl, i = int(x[1]) - 1, int(x[2]), 0, a.get("Insertion") or a["ID"]
                else:
                    t = l.split()
                    if len(t) < 14 or not t[0].isdigit(): continue
                    q, b, e, sc, sd, n, c, dv = t[4], int(t[5]) - 1, int(t[6]), float(t[0]), t[8] in "C-", t[9], t[10], float(t[1])
                    v = [int(x.strip("()")) for x in t[11:14]]
                    if t[13][0] == "(": cb, ce, cl = v[0] - 1, v[1], v[1] + v[2]
                    else: cb, ce, cl = v[2] - 1, v[1], v[1] + v[0]
                    i = t[14] if len(t) > 14 else str(len(R))
                if q not in G.at: raise SystemExit(f"{path}: {q} is not in the genome")
                if cmap: c = cmap.get(n, c)
                simp = c.lower().startswith(SIMPLE)
                if own is not None:
                    if n in own: simp = False
                    elif not simp: strange += 1
                if n not in ni: ni[n] = len(ni)
                if c not in ci: ci[c] = len(ci)
                R.append((b + G.at[q], min(e, G.len[q]) + G.at[q], sc, dv, ni[n], ci[c], sd, cb, ce, cl, hash_id(i), simp))
        if strange: print(f"{path}: {strange} rows of names that are not in the library")
        T = [("b", np.int64), ("e", np.int64), ("score", np.float32), ("div", np.float32), ("name", np.int32), ("cls", np.int32), ("minus", bool), ("cb", np.int32),
             ("ce", np.int32), ("clen", np.int32), ("id", np.int64), ("simple", bool)]
        A = np.array(R, T) if R else np.zeros(0, T)
        A = A[np.lexsort((A["e"], A["b"]))]; self.a = A; self.names = list(ni); self.classes = list(ci); self.path = path
        self.group = np.array([GID[group(c)] for c in ci] or [0], np.uint8); self.longest = int((A["e"] - A["b"]).max()) if len(A) else 0
        if gff and lib:
            z = np.array([len(lib[n][1]) if n in lib else 0 for n in self.names] or [0]); A["clen"] = z[A["name"]] if len(A) else A["clen"]
    def paint(self, lo, hi):
        """row number of the winner at each base of lo..hi, -1 for none: (interspersed, simple)"""
        A = self.a; i, j = np.searchsorted(A["b"], (lo - self.longest, hi)); k = np.arange(i, j)[A["e"][i:j] > lo]; k = k[np.lexsort((-k, A["score"][k]))]; out = []
        for s in (False, True):
            w = np.full(hi - lo, -1, np.int32); r = k[A["simple"][k] == s]
            for x, b, e in zip(r.tolist(), np.maximum(A["b"][r] - lo, 0).tolist(), (A["e"][r] - lo).tolist()): w[b:e] = x
            out.append(w)
        return out


def hash_id(s):
    s = re.sub(r"\D", "", s); return int(s) if s else 0


def bed(path, G):
    """merged intervals of a BED file as global (b, e) arrays"""
    v = []
    for l in open(path):
        t = l.split("\t")
        if t[0] in G.at: v.append((G.at[t[0]] + int(t[1]), G.at[t[0]] + int(t[2])))
    return merged(v)


def genes(path, G):
    """coding pieces (start, end, gene, set) of a GFF3 or GTF file or of a table: sequence, start, end, gene, set"""
    for l in op(path):
        t = l.rstrip("\n").split("\t")
        if t[0] not in G.at: continue
        if len(t) > 8 and t[3].isdigit() and t[4].isdigit():
            if t[2] == "CDS": yield G.at[t[0]] + int(t[3]) - 1, G.at[t[0]] + int(t[4]), t[8], ""
        elif len(t) >= 3 and t[1].isdigit(): yield G.at[t[0]] + int(t[1]), G.at[t[0]] + int(t[2]), t[3] if len(t) > 3 else "", t[4] if len(t) > 4 else ""


NOT_HOST = ("4", "5", "te", "repeat", "orphan")      # sets of gene_groups.py (4 unclear, 5 transposons) and of gene_set.py


def merged(v):
    out = []
    for b, e in sorted(v):
        if out and b <= out[-1][1]: out[-1][1] = max(out[-1][1], e)
        else: out.append([b, e])
    a = np.array(out, np.int64).reshape(-1, 2); return a[:, 0], a[:, 1]


def fill(iv, lo, hi):
    """True inside the merged intervals"""
    x = np.zeros(hi - lo, bool); b, e = iv; i, j = np.searchsorted(e, lo, "right"), np.searchsorted(b, hi)
    for p, q in zip(np.maximum(b[i:j] - lo, 0).tolist(), (e[i:j] - lo).tolist()): x[p:q] = True
    return x


def runs(x):
    d = np.flatnonzero(np.diff(np.r_[False, x, False].astype(np.int8))); return d[::2], d[1::2]


def arms(path):
    """arms.tsv: arm, kind (mask or refrain), annotation, library, masked genome, time file; '-' for what is not there"""
    r = [l.rstrip("\n").split("\t") for l in open(path) if l.strip() and l[0] != "#"]
    return [dict(zip(r[0], x)) for x in r[1:]]
