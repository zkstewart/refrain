"""Species names and NCBI taxonomy, shared by holdout_sources.py, trace_profiles.py and host_proteins.py."""
import re, sys
import numpy as np

def words(s):
    """names to try for what a library gives as species, most exact first ("Drosophila fruit fly genus", "Xenopus (silurana) tropicalis")"""
    s = " ".join(s.split()); v = [s, re.sub(r"\s*\([^)]*\)", "", s)]
    v.append(re.sub(r" (genus|family|order|group)$", "", v[1])); w = v[2].split()
    return list(dict.fromkeys(x.lower() for x in v + [" ".join(w[:2])] + w[:1] if x))

class Taxa:
    """parents of all nodes of a taxdump, ranks where asked for, and the names in `want` (None: scientific names of orders only)"""
    def __init__(self, d, want=()):
        top = 0; P, R = [], []
        for l in open(d + "/nodes.dmp"):
            f = l.split("\t|\t", 3); P.append((int(f[0]), int(f[1]))); R.append(f[2]); top = max(top, P[-1][0])
        self.up = np.zeros(top + 1, np.int64)
        for a, b in P: self.up[a] = b
        self.rank = {a: r for (a, _), r in zip(P, R) if r in ("order", "genus")}
        self.new = {int(f[0]): int(f[1]) for f in (l.split("\t|")[:2] for l in open(d + "/merged.dmp"))}
        want = {w for s in want for w in words(s)}; self.id = {}; self.sci = {}
        for l in open(d + "/names.dmp"):
            f = l.rstrip("\t|\n").split("\t|\t"); i = int(f[0]); s = f[3] == "scientific name"
            if s and (i in self.rank): self.sci[i] = f[1]
            if f[1].lower() in want: self.id.setdefault(f[1].lower(), {}).setdefault(i, s)
    def find(self, s):
        """all nodes with this name (homonyms included; scientific names before others)"""
        for w in words(s):
            v = self.id.get(w)
            if v: return sorted(i for i, sci in v.items() if sci) or sorted(v)
        return []
    def line(self, i):
        """the node and its ancestors, without the root"""
        i = self.new.get(i, i); v = []
        while 1 < i < len(self.up) and self.up[i]: v.append(i); i = int(self.up[i])
        return v
    def at(self, i, rank):
        return next((x for x in self.line(i) if self.rank.get(x) == rank), None)
    def order_named(self, n):
        v = [i for i, r in self.rank.items() if r == "order" and self.sci.get(i, "").lower() == n.lower()]
        if len(v) != 1: sys.exit(f"{n}: {len(v)} orders of this name")
        return v[0]

class Held:
    """What is left out for a group: everything from it, and everything filed under a larger group that it belongs
    to (a family of all mammals is one of the mouse, too), and every virus: the taxonomy does not tell its host, and
    murine leukemia viruses are part of the mouse genome."""
    def __init__(self, taxa, group): self.t, self.g, self.above = taxa, group, set(taxa.line(group))
    def why(self, nodes):
        if not nodes: return "species unknown"
        for i in nodes:
            v = self.t.line(i)
            if self.g in v: return "group"
            if v and v[0] in self.above: return "larger group"
            if 10239 in v: return "virus"
        return None

def fasta(f):
    h, s = None, []
    for l in f:
        if l[0] == ">":
            if h is not None: yield h, "".join(s)
            h, s = l[1:].rstrip("\n"), []
        else: s.append(l)
    if h is not None: yield h, "".join(s)
