#!/usr/bin/env bash
# score_sim.sh GENOME THREADS [TAG]: every finished arm of a simulated genome against its truth. Arms, names and lock as in score.sh; "curated" is
# here the library that the copies were made from (t.parts.fasta), which shows how much can be found at all.
# Results in $W/score/GENOME[.TAG]; result.tsv has all the figures below, the rest the details and intervals:
#   bases/          bases.py against the truth: sensitivity, precision, F1, by age and completeness of the copies; differences.tsv; names apart
#   hidden.*.tsv    hidden_genes.py: no transposon was put into coding sequence, so all that is hidden there is an error
#   families.tsv    families.sh against t.parts.fasta; LTR elements of every library are taken apart by the same rule
#   pairs.tsv       the differences of the pairs in pairs.txt (PAIRS as in score.sh; here the shipped profiles, see orders.tsv)
# Genomes named *_null hold no transposon: counted are the families that mask something outside arrays, the bases masked and the genes hidden.
# The background holds about 1 % simple and tandem repeats of a real genome. They are no transposons and no error of a tool that reports them, so
# they are left out on both sides: those that simulate.sh put in (t.arrays.bed) and what Tandem Repeats Finder calls an array,
# as for real genomes. Tandem Repeats Finder alone sees 70 % of the former and would charge a tool for finding the rest; for the genomes
# without transposons its count is given, too. The names that a library gives do not decide: whatever it calls a satellite, host genes in
# rows for instance, would then be excused. Rows of the annotator's own search for simple repeats are not interspersed for any arm; they count in "all".
set -euo pipefail
N=$1; T=$2; TAG=${3:-}; . "$W/code/env.sh"; . "$W/code/arms.sh"; export PATH=$W/tools/mamba/envs/score/bin:$PATH LC_ALL=C TMPDIR=${TMPDIR:-$W/tmp}
P="python3 $W/code"; O=$W/score/$N${TAG:+.$TAG}; K=$W/score/cache/$N; D=$W/genomes/$N; G=$D/$N.fa; REF=truth; [[ $N != *_null ]] || REF=none
[[ $ROLE == sim_* ]] || { echo "$N is not simulated: score.sh" >&2; exit 1; }
alone "$K"; finished "$O"       # one job per genome, whatever its TAG: they share the cache
[ -s "$D/source.tsv" ] || { echo "simulate.sh has not finished $N" >&2; exit 1; }      # written last
[ -e "$D/t.arrays.bed" ] || { echo "no $D/t.arrays.bed: run simulate.sh for this genome again, which adds it" >&2; exit 1; }
HOSTS=$D/t.hosts.tsv; [ -s "$HOSTS" ] || { HOSTS=${N#sim_}; HOSTS=$W/sim/gen/${HOSTS%_null}; HOSTS=${HOSTS/_r/.r}.genes.tsv; }
rm -rf "$O.part"; mkdir -p "$O.part" "$K/families" "$K/quality"; cd "$O.part"; list_arms > arms.tsv; right_libraries arms.tsv; [ "$(wc -l < arms.tsv)" -gt 1 ] || { echo "no arm of $N is finished" >&2; exit 1; }
note "$N: $(($(wc -l < arms.tsv) - 1)) arms, $T threads on $(hostname)"; cat arms.tsv; $P/score_sim.py inputs "$N" "$HOSTS" .
if [ $REF = none ]; then echo "none: a genome without transposons" > reference.txt
else echo "truth: $(wc -l < truth.out) copies of $(grep -c '>' "$D/t.lib.fasta") families" > reference.txt; printf 'truth\tmask\ttruth.out\t-\t-\t-\n' >> arms.tsv; fi
PAIRS=${PAIRS:-$(default_pairs arms.tsv)}; echo "$PAIRS" > pairs.txt
for x in ${PAIRS//[;,]/ }; do cut -f1 arms.tsv | grep -qxF "$x" || { echo "PAIRS: there is no arm $x" >&2; exit 1; }; done
[ -s "$K/tandem.bed" ] || $P/tandem.py "$G" "$K" "$K/tandem.bed" "$T"
cut -f1-3 "$K/tandem.bed" "$D/t.arrays.bed" | sort -k1,1 -k2,2n > arrays.bed
note bases; $P/bases.py "$G" "$K" arms.tsv arrays.bed bases "$T" --reference $REF
[ $REF != none ] || $P/bases.py "$G" "$K" arms.tsv "$K/tandem.bed" bases_trf "$T" --reference none      # the harder count, given beside the other
note "coding sequence"; mapfile -t H < <(awk -F'\t' 'NR > 1 && $1 != "truth" {print $1 "=" $5 "," $3}' arms.tsv)
$P/hidden_genes.py "$N.groups.bed" hidden "${H[@]}" --tandem arrays.bed --genes hosts.tsv > hidden.log || { tail -3 hidden.log >&2; exit 1; }
sum() { cat "$@" | sha256sum | cut -c1-12; }
while IFS=$'\t' read -r n _ ann lib _ _ <&3; do
  [ "$n" != truth ] || continue
  if [ $REF = none ]; then
    [ "$lib" != - ] || { printf 'model\tgenome_bp\tin_arrays\n' > "models.$n.tsv"; continue; }
    q=$K/quality/$n.$(sum "$lib" "$ann" arrays.bed "$W/code/"{library_quality,judge,annot}.py)
    [ -s "$q/quality.tsv" ] || $P/library_quality.py "$lib" "$q" "$T" --genome "$G" --cache "$K" --annotation "$ann" --tandem arrays.bed
    cp "$q/models.tsv" "models.$n.tsv"
  elif [ "$lib" != - ]; then
    f=$K/families/$(sum "$lib" "$D/t.parts.fasta" "$W/code/"{families.sh,families.py,library_quality.py,annot.py}); note "families of $n"
    [ -s "$f/families.tsv" ] || bash "$W/code/families.sh" "$lib" "$D/t.parts.fasta" "$f" "$T"
    awk -v a="$n" -v OFS='\t' 'NR == 1 {if (!old) print "library", $0; next} {print a, $0}' old="$([ -s families.tsv ] && echo 1)" "$f/families.tsv" >> families.tsv
  fi
done 3< <(tail -n +2 arms.tsv)
[ $REF = none ] || empty_libraries
$P/score_sim.py result .
[ $REF = none ] || awk -F'\t' -v p="$PAIRS" 'BEGIN {n = split(p, a, ";"); for (i = 1; i <= n; i++) {split(a[i], b, ","); k[b[1], b[2]]}} NR == 1 || ($2, $3) in k' bases/differences.tsv > pairs.tsv
code_sum > code.txt; date -Is > "done"; rm -rf "$O"; cd ..; mv "$O.part" "$O"; cat "$O/reference.txt" "$O/result.tsv"; note finished
