#!/usr/bin/env bash
# score_sim.sh GENOME THREADS [TAG]: every finished arm of a simulated genome against its truth. Arms, names and lock as in score.sh; "curated" is
# here the library that the copies were made from (t.parts.fasta), which shows how much can be found at all.
# Results in $W/score/GENOME[.TAG]; result.tsv has all the figures below, the rest the details and intervals:
#   bases/          bases.py against the truth: sensitivity, precision, F1, by age and completeness of the copies; differences.tsv; names apart
#   hidden.*.tsv    hidden_genes.py: no transposon was put into coding sequence, so all that is hidden there is an error
#   families.tsv    families.sh against t.parts.fasta; LTR elements of every library are taken apart by the same rule
#   pairs.tsv       the differences of the pairs in pairs.txt (PAIRS as in score.sh; here the shipped profiles, see orders.tsv)
# Genomes named *_null hold no transposon: counted are the families in the library, the bases masked and the genes hidden.
# The background holds about 1 % simple and tandem repeats that are not in the truth. What Tandem Repeats Finder calls an array is
# therefore left out on both sides, as for real genomes. The names that a tool gives do not decide: otherwise
# whatever it calls a satellite, host genes in rows for instance, would be excused.
set -euo pipefail
N=$1; T=$2; TAG=${3:-}; . "$W/code/env.sh"; . "$W/code/arms.sh"; export PATH=$W/tools/mamba/envs/score/bin:$PATH LC_ALL=C TMPDIR=${TMPDIR:-$W/tmp}
P="python3 $W/code"; O=$W/score/$N${TAG:+.$TAG}; K=$W/score/cache/$N; D=$W/genomes/$N; G=$D/$N.fa; REF=truth; [[ $N != *_null ]] || REF=none
[[ $ROLE == sim_* ]] || { echo "$N is not simulated: score.sh" >&2; exit 1; }
[ ! -s "$O/done" ] || { echo "$O is finished already"; exit 0; }
[ -s "$D/source.tsv" ] || { echo "simulate.sh has not finished $N" >&2; exit 1; }      # written last
HOSTS=$D/t.hosts.tsv; [ -s "$HOSTS" ] || { HOSTS=${N#sim_}; HOSTS=$W/sim/gen/${HOSTS%_null}; HOSTS=${HOSTS/_r/.r}.genes.tsv; }
rm -rf "$O.part"; mkdir -p "$O.part" "$K/families" "$K/quality"; cd "$O.part"; list_arms > arms.tsv; [ "$(wc -l < arms.tsv)" -gt 1 ] || { echo "no arm of $N is finished" >&2; exit 1; }
note "$N: $(($(wc -l < arms.tsv) - 1)) arms, $T threads on $(hostname)"; cat arms.tsv; $P/score_sim.py inputs "$N" "$HOSTS" .
if [ $REF = none ]; then echo "none: a genome without transposons" > reference.txt
else echo "truth: $(wc -l < truth.out) copies of $(grep -c '>' "$D/t.lib.fasta") families" > reference.txt; printf 'truth\tmask\ttruth.out\t-\t-\t-\n' >> arms.tsv; fi
[ -s "$K/tandem.bed" ] || $P/tandem.py "$G" "$K" "$K/tandem.bed" "$T"
note bases; $P/bases.py "$G" "$K" arms.tsv "$K/tandem.bed" bases "$T" --reference $REF
note "coding sequence"; mapfile -t H < <(awk -F'\t' 'NR > 1 && $1 != "truth" {print $1 "=" $5 "," $3}' arms.tsv)
$P/hidden_genes.py groups.bed hidden "${H[@]}" --tandem "$K/tandem.bed" --genes hosts.tsv > hidden.log || { tail -3 hidden.log >&2; exit 1; }
sum() { cat "$@" | sha256sum | cut -c1-12; }
while IFS=$'\t' read -r n _ ann lib _ _ <&3; do
  [ "$n" != truth ] || continue
  if [ $REF = none ]; then
    [ -e quality.long ] || printf 'arm\tmeasure\tvalue\n' > quality.long
    [ "$lib" != - ] || { printf '%s\tmodels\t0\n%s\tarray_models\t0\n' "$n" "$n" >> quality.long; continue; }
    q=$K/quality/$n.$(sum "$lib" "$ann" "$K/tandem.bed" "$W/code/"{library_quality,judge,annot}.py)
    [ -s "$q/quality.tsv" ] || $P/library_quality.py "$lib" "$q" "$T" --genome "$G" --cache "$K" --annotation "$ann" --tandem "$K/tandem.bed"
    awk -v a="$n" -v OFS='\t' '{print a, $0}' "$q/quality.tsv" >> quality.long
  elif [ "$lib" != - ]; then
    f=$K/families/$(sum "$lib" "$D/t.parts.fasta" "$W/code/"{families.sh,families.py,library_quality.py,annot.py}); note "families of $n"
    [ -s "$f/families.tsv" ] || bash "$W/code/families.sh" "$lib" "$D/t.parts.fasta" "$f" "$T"
    awk -v a="$n" -v OFS='\t' 'NR == 1 {if (!old) print "library", $0; next} {print a, $0}' old="$([ -s families.tsv ] && echo 1)" "$f/families.tsv" >> families.tsv
  fi
done 3< <(tail -n +2 arms.tsv)
[ $REF = none ] || empty_libraries
PAIRS=${PAIRS:-$(default_pairs arms.tsv)}; echo "$PAIRS" > pairs.txt
$P/score_sim.py result .
[ $REF = none ] || awk -F'\t' -v p="$PAIRS" 'BEGIN {n = split(p, a, ";"); for (i = 1; i <= n; i++) {split(a[i], b, ","); k[b[1], b[2]]}} NR == 1 || ($2, $3) in k' bases/differences.tsv > pairs.tsv
date -Is > "done"; rm -rf "$O"; cd ..; mv "$O.part" "$O"; cat "$O/reference.txt" "$O/result.tsv"; note finished
