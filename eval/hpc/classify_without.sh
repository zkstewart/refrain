#!/usr/bin/env bash
# classify_without.sh LIBRARY.fa ORDER|none|GENOME OUT.fa THREADS: name the models of a library with RepeatClassifier, but
# without the sequences of one order in its two reference libraries (transposon proteins and curated Dfam consensi).
# It is to RepeatModeler what holdout_profiles.sh is to refrain. Only names change, not a base of any model, so
# this matters for the comparison of names alone. "none" repeats what RepeatModeler did.
# Works on the libraries of both tools; an empty one stays empty. Even "none" can change a name now and then: RepeatModeler turns some models round after naming them, and RepeatClassifier does not judge both strands alike.
set -euo pipefail
L=$(realpath "$1"); G=$2; O=$3; T=$4; . "$W/code/env.sh"; P=$W/tools/proteins; B=$W/tools/mamba/envs/score/bin; M=$W/tools/mamba/envs/tetools
"$B/python3" "$W/code/lock.py" "$L"; mkdir -p "$(dirname "$O")"; O=$(realpath "$O"); alone "$O"; [ ! -e "$O" ] || { echo "$O is finished already"; exit 0; }
if empty_library "$L"; then : > "$O"; note "$L is empty: nothing to name"; exit 0; fi
Q=$(awk -F'\t' -v k="$G" '$1 == k {print $2}' "$W/code/orders.tsv"); Q=${Q:-$G}; C=$W/tools/classifier/$Q
# RepeatClassifier takes the libraries beside itself before any other
( mkdir -p "$W/tools/classifier"; exec 9> "$W/tools/classifier/lock"; flock 9
  [ ! -e "$C" ] || exit 0
  rm -rf "$C.part"; mkdir -p "$C.part"; cp -r "$M"/share/RepeatModeler/. "$C.part"; rm -rf "$C.part/Libraries"; cd "$C.part"
  v=$(te famdb.py info | sed -n 's/^Version *: *//p'); p=Libraries/PROT-Dfam_$v; c=Libraries/CONS-Dfam_$v; mkdir -p "$p" "$c"
  te famdb.py repeat_peps > peps; te famdb.py fasta_all > cons
  if [ "$Q" = none ]; then mv peps "$p/repeatpeps.lib"; mv cons "$c/reference.fa"
  else "$B/python3" "$W/code/holdout_sources.py" names peps cons "$P/tax" "$Q" "$p/repeatpeps.lib" "$c/reference.fa" | tee counts.tsv; rm peps cons; fi
  te makeblastdb -dbtype prot -in "$p/repeatpeps.lib" -out "$p/repeatpeps.lib" -blastdb_version 4 > /dev/null
  te makeblastdb -dbtype nucl -in "$c/reference.fa" -out "$c/reference.fa" -blastdb_version 4 > /dev/null
  cd ..; mv "$C.part" "$C" )
D=$O.work; rm -rf "$D"; mkdir "$D"; cd "$D"
sed -E '/^>/s/[#[:space:]].*//' "$L" > lib.fa
note "names for $(grep -c '>' lib.fa) models without $Q"
te "$C/RepeatClassifier" -consensi lib.fa -threads "$T" > classify.log 2>&1 || { tail classify.log >&2; exit 1; }
grep -q "Consensi Library: $C/" classify.log || { echo "RepeatClassifier took other libraries" >&2; grep Library classify.log >&2; exit 1; }
[ "$(grep -c '>' lib.fa.classified)" = "$(grep -c '>' lib.fa)" ] || { echo "models are missing" >&2; exit 1; }
mv lib.fa.classified "$O"; cd /; rm -rf "$D"; note finished
