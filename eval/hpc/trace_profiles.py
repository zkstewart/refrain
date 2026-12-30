#!/usr/bin/env python3
"""trace_profiles.py table TAXDUMP_DIR dfam.fa te.fa MEMBERS.tsv PROFILES.tsv OUT.tsv [ORDER]
       from which orders of species the sequences of each own profile come. MEMBERS.tsv gives profile and sequence; te.fa is
       of te_proteins.py (for the second set as shipped, listed in profile_members.tsv.gz, without its rule on
       non-autonomous elements, which is younger). With ORDER it fails if any sequence is from there or from a larger group around it.
   trace_profiles.py drop TABLE.tsv ORDER SHARE PROFILES.hmm.gz PROFILES.tsv OUT.hmm.gz
       the simple alternative to building again: leave out each profile with more than SHARE of its sequences from ORDER"""
import collections, gzip, os, re, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); from taxa import *
rows = lambda p: [l.rstrip("\n").split("\t") for l in open(p) if l[0] != "#"]

def table(tax, dfam, te, members, prof, out, order=None):
    sp = {}
    for l in open(dfam):
        if l[0] == ">": a, _, s = l[1:].rstrip("\n").partition(" "); sp[a.split("|")[0]] = s.strip()
    for l in open(te):
        if l[0] == ">": i, _, _, s = l[1:].rstrip("\n").split(" ", 3); sp[i] = s.strip()
    M = collections.defaultdict(list)
    for p, i in rows(members):
        i = re.sub(r"/\d+-\d+$", "", i)
        s = sp.get(i) or sp.get(re.sub(r"\.\d+$", "", i)) or sp.get(re.sub(r"\.\d+$", ".0", i)) or ("Citrus" if re.search(r"^[A-Za-z0-9]+_.*_(D[TH][A-Z]|RL[CG]|RIX|EVE)", i) else None)
        if s is None: sys.exit(f"{p}: where does {i} come from?")
        M[p].append(s)
    T = Taxa(tax, {s for v in M.values() for s in v}); held = Held(T, T.order_named(order)) if order else None; memo = {}
    def place(s):
        if s not in memo:
            v = T.find(s); o = {T.at(i, "order") for i in v} - {None}
            memo[s] = T.sci[min(o)] if o else "larger: " + s if v else "unknown"
            if held and held.why(v): sys.exit(f"{s} is part of a profile made without {order}")
        return memo[s]
    with open(out, "w") as o:
        o.write("#profile\tclass\trole\tsequences\torders\n")
        for n, c, r, *_ in rows(prof):
            if n in M: k = collections.Counter(map(place, M[n])); print(n, c, r, len(M[n]), "; ".join(f"{a} {b}" for a, b in sorted(k.items(), key=lambda x: (-x[1], x[0]))), sep="\t", file=o)
    print(len(M), "profiles traced")

def drop(tab, order, share, hmm, tsv, out):
    bad = set()
    lost = {r[0] for r in rows(tsv) if len(r) > 4 and re.search("consensi|orphans", r[4])} - {r[0] for r in rows(tab)}
    if lost: sys.exit(f"{len(lost)} own profiles are not in {tab}, such as {min(lost)}")
    for p, _, _, n, o in rows(tab):
        k = sum(int(x.rsplit(" ", 1)[1]) for x in o.split("; ") if x.rsplit(" ", 1)[0] == order)
        if k > float(share) * int(n): bad.add(p)
    keep = [r for r in gzip.open(hmm, "rt").read().split("//\n") if r.strip() and re.search(r"^NAME +(\S+)", r, re.M)[1] not in bad]
    with gzip.GzipFile(out, "wb", 9, mtime=0) as z: z.write("".join(r + "//\n" for r in keep).encode())
    with open(out + ".tsv", "w") as o: o.writelines(l for l in open(tsv) if l.split("\t")[0] not in bad)
    print(len(bad), "profiles left out,", len(keep), "kept")

f = {"table": table, "drop": drop}.get(sys.argv[1] if len(sys.argv) > 1 else "")
if not f: sys.exit(__doc__)
f(*sys.argv[2:])
