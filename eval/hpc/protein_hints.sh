#!/usr/bin/env bash
# protein_hints.sh KEY THREADS [SPECIES=8]: hints for AUGUSTUS from the proteins of the nearest species of other genera, in
# $W/genes/KEY/predict/hints.gff: introns that proteins of two species share, and the coding parts between them. The unmasked genome is
# used, so that no mask has a say. The proteins are complete sets, transposon proteins included, as anyone would use them.
set -euo pipefail
K=$1; T=$2; M=${3:-8}; . "$W/code/env.sh"; H=${CODE:-$W/code}; D=${DB:-$W/genes/db}; O=${OUT:-$W/genes/$K/predict}; G=${GENOME:-$W/genomes/$K/$K.fa}; export PATH=${TOOLS:-$W/tools/mamba/envs/score/bin}:$PATH
[ ! -s "$O/hints.gff" ] || { echo "$O/hints.gff is there already"; exit 0; }
mkdir -p "$O/hints.work"; cd "$O/hints.work"; note "$K: protein hints, $T threads"
python3 -I - "$K" "$H/gene_sets.tsv" "$D" "$M" <<'PY'
import re, sys
k, sets, d, m = sys.argv[1:]; r = [l.rstrip("\n").split("\t") for l in open(sets) if l[0] != "#"]; c = {x[0]: dict(zip(r[0], x)) for x in r[1:]}[k]
rel = f"{d}/{c['partition']}.fa"; T = [l.rstrip("\n").split("\t") for l in open(rel + ".tsv")]; no = set(c["without"].split(";"))    # species, genus, family, order, class
T = [t for t in T if t[1] not in no]; L = {x[0]: x[1:] for x in (l.rstrip("\n").split("\t") for l in open(d + "/lineage.tsv"))}[k]      # family, order, class, phylum
near = lambda t: 0 if t[2] == L[0] else 1 if t[3] == L[1] else 2 if t[4] == L[2] else 3
take = sorted(range(len(T)), key=lambda i: (near(T[i]), i))[:int(m)]; want = {re.sub(r"[^A-Za-z0-9.\-]", "_", T[i][1]) for i in take}      # as gene_db.py writes names
for i in take: print("proteins of", *T[i][:4], "nearness", near(T[i]))
keep = False
with open("p.fa", "w") as o:
    for l in open(rel):
        if l[0] == ">": keep = l[1:l.index("|")] in want
        if keep: o.write(l)
PY
miniprot -t "$T" --gff -I --outs=0.8 "$G" p.fa > aln.gff 2> miniprot.log || { tail miniprot.log; exit 1; }
python3 -I - "$O/hints.gff" <<'PY'
import collections, os, sys
intron, part = collections.defaultdict(set), collections.defaultdict(set); cds = []; who = None
def flush():
    if not who or not cds: return
    cds.sort(key=lambda x: x[1])
    for (q, a, b, d), (_, c, e, _) in zip(cds, cds[1:]):
        if c - b > 30: intron[q, b + 1, c - 1, d].add(who)
    for q, a, b, d in cds:
        if b - a >= 30: part[q, a + 9, b - 9, d].add(who)
for l in open("aln.gff"):
    if l.startswith("##PAF"): flush(); cds, who = [], None; continue
    if l[0] == "#": continue
    t = l.split("\t")
    if t[2] == "mRNA": who = l.split("Target=")[1].split("|")[0]
    elif t[2] == "CDS": cds.append((t[0], int(t[3]), int(t[4]), t[6]))
flush(); o = open(sys.argv[1] + ".part", "w"); n = collections.Counter()
rows = [(q, a, b, d, "intron") for (q, a, b, d), w in intron.items() if len(w) >= 2] + [(q, a, b, d, "CDSpart") for (q, a, b, d), w in part.items() if len(w) >= 2]
for q, a, b, d, k in sorted(rows): print(q, "miniprot", k, a, b, 0, d, ".", "src=P", sep="\t", file=o); n[k] += 1
o.close(); print(dict(n)); sys.exit("no introns shared by two species") if not n["CDSpart"] else os.replace(sys.argv[1] + ".part", sys.argv[1])
PY
rm -rf "$O/hints.work"; note finished
