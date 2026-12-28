#!/usr/bin/env bash
# score.sh GENOME THREADS [TAG] [LOCI_PER_STRATUM]: measures 4 to 7 for one genome and every arm that is finished:
#   $W/mask/GENOME/NAME          RepeatMasker with library NAME (arms A, B, D, E); "curated" is the reference
#   $W/refrain/GENOME/NAME       refrain with its own annotation (arm C), called NAME.own here
# Results in $W/score/GENOME[.TAG]; finished results are not overwritten. When arms are added, run it again with a new TAG. What
# depends on one library or on the genome only is kept in $W/score/cache/GENOME and used again.
#   bases/       bases.tsv differences.tsv classes.tsv ages.tsv copies.tsv   (names.tsv, confusion.tsv: names, apart)
#   disputed/    corrected.tsv strata.tsv controls.tsv; blind.txt for a person, key.tsv not to be opened before judging
#   families.tsv families_whole.tsv quality.tsv   one block per library;  same_unit.tsv etc. in cache/GENOME/quality/NAME
#   time.tsv     wall time, processor time, memory of each step of each arm
# PAIRS (environment) names the pairs of arms whose differences are judged, "A,B;A,C"; by default the first run of
# RepeatModeler2 against refrain's own annotation and against RepeatMasker with refrain's library. They are set by name,
# never by result. Wants install_score.sh, and gene_groups.py for coding sequence as control.
set -euo pipefail
N=$1; T=$2; TAG=${3:-}; LOCI=${4:-200}; . "$W/code/env.sh"; export PATH=$W/tools/mamba/envs/score/bin:$PATH LC_ALL=C TMPDIR=${TMPDIR:-$W/tmp}
P="python3 $W/code"; O=$W/score/$N${TAG:+.$TAG}; K=$W/score/cache/$N; EV=$W/tools/evidence; G=$W/genomes/$N/$N.fa; M=$W/mask/$N
[ ! -s "$O/done" ] || { echo "$O is finished already"; exit 0; }
[ -s "$EV/host.dmnd" ] || { echo "install_score.sh has not run" >&2; exit 1; }
[ -s "$M/curated/$N.fa.out.gz" ] || { echo "no reference mask in $M/curated" >&2; exit 1; }
ROLE=$(awk -F'\t' -v k="$N" '$1 == k {print $2}' "$W/code/genomes.tsv"); word() { [ ! -e "$1" ] || awk '!/^#/ && NF {print $1; exit}' "$1"; }
F=$(word "$W/code/frozen"); V=$(word "$W/code/refrain.version"); SEAL=
[ "$ROLE" != sealed ] || { [ -n "$F" ] && [ "$F" = "$V" ]; } || SEAL=1
rm -rf "$O.part"; mkdir -p "$O.part" "$K"; cd "$O.part"
printf 'arm\tkind\tannotation\tlibrary\tmasked\ttime\n' > arms.tsv
for d in "$M"/*/; do
  n=$(basename "$d"); [ -s "$d/$N.fa.out.gz" ] && [[ $n != *.part ]] || continue      # .part: mask.sh is still at work there
  if [ -n "$SEAL" ] && [[ $n == *refrain* ]]; then echo "$N is sealed and refrain is not frozen: $n left out"; continue; fi
  printf '%s\tmask\t%s\t%s\t%s\t%s\n' "$n" "$d$N.fa.out.gz" "${d}lib.fa" "$d$N.fa.masked.gz" "${d}time.txt" >> arms.tsv
done
for d in "$W/refrain/$N"/*/; do
  n=$(basename "$d"); [ -s "$d/run.tsv" ] && [[ $n != *.part ]] || continue
  [ -z "$SEAL" ] || { echo "$N is sealed and refrain is not frozen: $n left out"; continue; }
  printf '%s.own\trefrain\t%s\t%s\t%s\t%s\n' "$n" "$d$N.gff3.gz" "${d}library.fa" "$d$N.fa.masked.gz" "${d}run.tsv" >> arms.tsv
done
[ "$(cut -f1 arms.tsv | sort | uniq -d | wc -l)" = 0 ] || { echo "two arms have one name" >&2; exit 1; }
note "$N: $(($(wc -l < arms.tsv) - 1)) arms, $T threads on $(hostname)"; cat arms.tsv
[ -s "$K/tandem.bed" ] || $P/tandem.py "$G" "$K" "$K/tandem.bed" "$T"
note bases; $P/bases.py "$G" "$K" arms.tsv "$K/tandem.bed" bases "$T"

GENES=$W/genes/$N/$N.groups.bed; [ -s "$GENES" ] || GENES=$W/genomes/$N/genes.gz; [ -s "$GENES" ] || GENES=-
arm() { cut -f1 arms.tsv | tail -n +2 | grep -E "$1" | head -1 || true; }
if [ -z "${PAIRS:-}" ]; then
  A=$(arm '^rm2([._]|$)'); for b in "$(arm '\.own$')" "$(arm '^refrain')"; do [ -z "$A" ] || [ -z "$b" ] || [ "$b" = "$A" ] || PAIRS=${PAIRS:+$PAIRS;}$A,$b; done
fi
if [ -n "${PAIRS:-}" ]; then
  note "disputed sequence: $PAIRS, coding sequence from $GENES"
  $P/disputed.py sample "$G" "$K" arms.tsv "$K/tandem.bed" "$GENES" disputed "$T" --pairs "$PAIRS" --n "$LOCI"
  $P/judge.py "$G" "$K" disputed/loci.tsv "$K/tandem.bed" "$GENES" "$EV" disputed "$T"; $P/disputed.py estimate disputed disputed/verdict.tsv
fi

# one look at each library, on its RepeatMasker output if there is one, so that all are measured with the same ruler
tail -n +2 arms.tsv | while IFS=$'\t' read -r n kind ann lib _ _; do
  if [ "$kind" = refrain ]; then
    twin=; for d in "$M"/*/; do [ ! -s "$d/$N.fa.out.gz" ] || ! cmp -s "$d/lib.fa" "$lib" || twin=$(basename "$d"); done
    [ -z "$twin" ] || { echo "library of $n is measured as $twin"; continue; }
  fi
  # kept results count only for the same input and the same programs
  sum() { cat "$@" | sha256sum | cut -c1-12; }
  note "library of $n"; q=$K/quality/$n.$(sum "$lib" "$ann" "$K/tandem.bed" "$W/code/"{library_quality,judge,annot}.py)
  [ -s "$q/quality.tsv" ] || $P/library_quality.py "$lib" "$q" "$T" --genome "$G" --cache "$K" --annotation "$ann" --tandem "$K/tandem.bed" --evidence "$EV"
  awk -v a="$n" -v OFS='\t' '{print a, $0}' "$q/quality.tsv" >> quality.long
  [ "$n" != curated ] || continue
  f=$K/families/$n.$(sum "$lib" "$M/curated/lib.fa" "$W/code/"{families.sh,families.py,library_quality.py,annot.py}); mkdir -p "$K/families"; [ -s "$f/families.tsv" ] || bash "$W/code/families.sh" "$lib" "$M/curated/lib.fa" "$f" "$T"
  for x in families whole; do awk -v a="$n" -v OFS='\t' 'NR == 1 {print "library", $0; next} {print a, $0}' "$f/$x.tsv" >> "$x.long"; done
done
awk -F'\t' '{if (!($1 in a)) {a[$1]; A[++n] = $1} if (!($2 in b)) {b[$2]; B[++m] = $2} v[$1, $2] = $3} END {printf "measure"; for (i = 1; i <= n; i++) printf "\t%s", A[i]; print ""; for (j = 1; j <= m; j++) {printf "%s", B[j]; for (i = 1; i <= n; i++) printf "\t%s", ((A[i], B[j]) in v) ? v[A[i], B[j]] : "-"; print ""}}' quality.long > quality.tsv; rm quality.long
[ ! -e families.long ] || { awk 'NR == 1 || !/^library\t/' families.long > families.tsv; awk 'NR == 1 || !/^library\t/' whole.long > families_whole.tsv; rm families.long whole.long; }
$P/cost.py "$N" arms.tsv > time.tsv
date -Is > "done"; rm -rf "$O"; cd ..; mv "$O.part" "$O"; head -40 "$O/bases/bases.tsv"; [ ! -e "$O/disputed/corrected.tsv" ] || cat "$O/disputed/corrected.tsv"; cat "$O/quality.tsv" "$O/time.tsv"; note finished
