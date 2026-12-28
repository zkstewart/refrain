#!/usr/bin/env bash
# clean_library.sh LIBRARY.fa GENOME OUT.fa THREADS: take host genes out of a repeat library the usual way (arm E):
# the last step of the protocol for MAKER repeat libraries (Campbell et al. 2014, doi:10.1104/pp.113.230144), as it is
# written there: BLASTX (E 1e-10) against proteins without transposons, then ProtExcluder with its default of 50 bp
# beside each match; what is left of a model stays if it has 50 bases. It is the same for libraries of every tool.
# The proteins are Swiss-Prot without the genus of the genome (host_proteins.sh), since a new genome has no own ones.
# Writes OUT.fa, OUT.fa.tsv (models and bases before and after) and OUT.fa.changed.tsv (each model cut or removed).
set -euo pipefail
L=$(realpath "$1"); N=$2; O=$3; T=$4; . "$W/code/env.sh"; B=$W/tools/mamba/envs/score/bin; P=$W/tools/proteins
[ ! -s "$O" ] || { echo "$O is finished already"; exit 0; }
[ -s "$L" ] && [ -s "$P/host.fa" ] || { echo "no library, or host_proteins.sh has not run" >&2; exit 1; }
mkdir -p "$(dirname "$O")"; O=$(realpath "$O"); D=$O.work; rm -rf "$D"; mkdir "$D"; cd "$D"
S=$(awk -F'\t' -v k="$N" '$1 == k {split($3, w, " "); print w[1], w[2]}' "$W/code/genomes.tsv"); [ -n "$S" ]
"$B/python3" "$W/code/host_proteins.py" "$P/tax" "$P/host.fa" - no-genus "$S" > host.fa
"$B/makeblastdb" -in host.fa -dbtype prot -out host > /dev/null
# ProtExcluder passes names through the shell and through patterns, so they are plain numbers meanwhile
awk '/^>/{print ">m" ++n; next} {print toupper($0)}' "$L" > lib.fa
note "$N: $(grep -c '>' lib.fa) models against $(grep -c '>' host.fa) proteins, $T threads"
/usr/bin/time -v -o time.txt "$B/blastx" -query lib.fa -db host -evalue 1e-10 -num_descriptions 10 -num_threads "$T" -out raw.txt
# ProtExcluder reads the BLAST+ reports of its time, which had a space after ">"
sed 's/^>\([^ ]\)/> \1/' raw.txt > hits.txt; rm raw.txt
if grep -q '^> ' hits.txt; then
  PATH=$P/ProtExcluder:$B:$PATH "$B/perl" "$P/ProtExcluder/ProtExcluder.pl" hits.txt lib.fa > pe.log 2>&1
  # it goes on when one of its programs fails, and what could not be cut would then be missing altogether
  ! grep -qiE 'fail|not found|no such|denied' pe.log || { echo "ProtExcluder failed" >&2; head pe.log >&2; exit 1; }
  [ -s lib.fanoProtFinal ] || { echo "ProtExcluder left nothing" >&2; tail pe.log; exit 1; }
else cp lib.fa lib.fanoProtFinal; fi
"$B/python3" - "$L" lib.fanoProtFinal "$O" <<'Y'
import os, sys
def fasta(f):
    h, s = None, []
    for l in open(f):
        if l[0] == ">":
            if h is not None: yield h, "".join(s)
            h, s = l[1:].strip(), []
        else: s.append(l.strip())
    if h is not None: yield h, "".join(s)
lib, res, out = sys.argv[1:]; old = list(fasta(lib)); new = dict((h.split()[0], s) for h, s in fasta(res)); n = [0, 0, 0, 0, 0]
with open(out + ".changed.tsv", "w") as c, open(out + ".part", "w") as o:
    for i, (h, s) in enumerate(old, 1):
        t = new.pop(f"m{i}", ""); n[0] += len(s); n[1] += len(t); n[2] += not t; n[3] += 0 < len(t) < len(s); n[4] += bool(t)
        if len(t) != len(s): print(h.split()[0], len(s), len(t), sep="\t", file=c)
        if t: o.write(f">{h}\n{t}\n")
if new or not n[4]: sys.exit(f"unknown names from ProtExcluder: {list(new)[:3]}")
open(out + ".tsv", "w").write("models\tafter\tremoved\tcut\tbases\tbases_after\n" + "\t".join(map(str, (len(old), n[4], n[2], n[3], n[0], n[1]))) + "\n")
os.replace(out + ".part", out)
Y
cat "$O.tsv"; gzip -f hits.txt; mv hits.txt.gz "$O.blastx.gz"; cd /; rm -rf "$D"; note finished
