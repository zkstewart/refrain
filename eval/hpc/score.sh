#!/usr/bin/env bash
# score.sh GENOME THREADS [TAG] [LOCI_PER_STRATUM]: measures 4 to 7 for one genome and every arm that is finished:
#   $W/mask/GENOME/NAME          RepeatMasker with library NAME (arms A, B, D, E); "curated" is the reference
#   $W/refrain/GENOME/NAME       refrain with its own annotation (arm C), called NAME.own here
# Results in $W/score/GENOME[.TAG]; finished results are not overwritten. When arms are added, run it again with a new TAG. What
# depends on one library or on the genome only is kept in $W/score/cache/GENOME and used again.
#   bases/       bases.tsv differences.tsv classes.tsv ages.tsv copies.tsv   (names.tsv, confusion.tsv: names, apart)
#   disputed/    judged.tsv strata.tsv controls.tsv; blind.txt for a person, key.tsv not to be opened before judging
#   families.tsv families_whole.tsv quality.tsv   one block per library;  same_unit.tsv etc. in cache/GENOME/quality/NAME
#   time.tsv     wall time, processor time, memory of each step of each arm
# PAIRS (environment) names the pairs of arms whose differences are judged, "A,B;A,C"; by default those of arms.sh: rm2.s1 against
# refrain's own annotation and against RepeatMasker with refrain's library, both from the hold-out run. pairs.txt keeps them.
# A genome without a curated library (arms.sh lists them; REFERENCE=none for another) gets what needs none: masked bases, library
# quality, time, and the judging of what only one arm or both report. reference.txt says in its first word whether there was one.
# Simulated genomes have a truth of their own: score_sim.sh. Wants install_score.sh, and gene_groups.py for coding sequence as control (GENES=FILE, or GENES=- for none).
set -euo pipefail
N=$1; T=$2; TAG=${3:-}; LOCI=${4:-200}; . "$W/code/env.sh"; . "$W/code/arms.sh"; export PATH=$W/tools/mamba/envs/score/bin:$PATH LC_ALL=C TMPDIR=${TMPDIR:-$W/tmp}
P="python3 $W/code"; O=$W/score/$N${TAG:+.$TAG}; K=$W/score/cache/$N; EV=$W/tools/evidence; G=$W/genomes/$N/$N.fa
[[ $ROLE != sim_* ]] || { echo "$N is simulated: score_sim.sh" >&2; exit 1; }
alone "$K"; finished "$O"       # one job per genome, whatever its TAG: they share the cache
[ -s "$EV/host.dmnd" ] || { echo "install_score.sh has not run" >&2; exit 1; }
# the judge asks for coding sequence, so its answers would change without a word if the gene groups were missing
GENES=${GENES:-$W/genes/$N/$N.groups.bed}; [ "$GENES" = - ] || [ -s "$GENES" ] || { echo "no $GENES: gene_groups.py has not finished (GENES=FILE for other coding sequence, GENES=- for none)" >&2; exit 1; }
REF=curated
if [ ! -s "$M/curated/$N.fa.out.gz" ]; then
  [ "${REFERENCE:-}" = none ] || [[ $NOREF == *" $N "* ]] || { echo "no reference mask in $M/curated; if none can exist, say REFERENCE=none" >&2; exit 1; }
  REF=none
fi
rm -rf "$O.part"; mkdir -p "$O.part" "$K"; cd "$O.part"; list_arms > arms.tsv; right_libraries arms.tsv; [ "$(wc -l < arms.tsv)" -gt 1 ] || { echo "no arm of $N is finished" >&2; exit 1; }
if [ $REF = none ]; then echo "none: no curated library of $N exists. No sensitivity, no precision against a reference, no families, no names." > reference.txt
else echo "curated: $(grep -c '>' "$M/curated/lib.fa") models, $(grep -v '>' "$M/curated/lib.fa" | tr -d '\n' | wc -c) bases" > reference.txt; fi
note "$N: $(($(wc -l < arms.tsv) - 1)) arms, $T threads on $(hostname)"; cat arms.tsv
[ -s "$K/tandem.bed" ] || $P/tandem.py "$G" "$K" "$K/tandem.bed" "$T"
# names in published libraries that their own proteins contradict are corrected, for the tables of names alone
LABELS=(); if [ $REF != none ]; then L=$K/labels.$(cat "$M/curated/lib.fa" "$W/code/library_labels.py" | sha256sum | cut -c1-12).tsv
  [ -s "$L" ] || { $P/library_labels.py "$M/curated/lib.fa" "$W/tools/proteins/RepeatPeps.lib" "$L.part" "$T"; mv "$L.part" "$L"; }; LABELS=(--labels "$L"); fi
note bases; $P/bases.py "$G" "$K" arms.tsv "$K/tandem.bed" bases "$T" --reference $REF ${LABELS[@]+"${LABELS[@]}"}

PAIRS=${PAIRS:-$(default_pairs arms.tsv)}; echo "$PAIRS" > pairs.txt
if [ -n "$PAIRS" ]; then
  note "disputed sequence: $PAIRS, coding sequence from $GENES"
  $P/disputed.py sample "$G" "$K" arms.tsv "$K/tandem.bed" "$GENES" disputed "$T" --pairs "$PAIRS" --n "$LOCI" --reference $REF
  if [ "$(wc -l < disputed/loci.tsv)" -gt 1 ]; then $P/judge.py "$G" "$K" disputed/loci.tsv "$K/tandem.bed" "$GENES" "$EV" disputed "$T"; $P/disputed.py estimate disputed disputed/verdict.tsv
  else echo "nothing to judge: these arms mask nothing"; fi
fi

# one look at each library, on its RepeatMasker output if there is one, so that all are measured with the same ruler
tail -n +2 arms.tsv | while IFS=$'\t' read -r n kind ann lib _ _; do
  [ "$lib" != - ] || { echo "library of $n is empty"; printf '%s\tmodels\t0\n' "$n" >> quality.long; continue; }
  if [ "$kind" = refrain ]; then
    twin=; while IFS=$'\t' read -r m k _ l _ _; do [ "$k" != mask ] || [ "$l" = - ] || ! cmp -s "$l" "$lib" || twin=${twin:-$m}; done < arms.tsv      # an arm that is in the tables, not any mask
    [ -z "$twin" ] || { echo "library of $n is measured as $twin"; continue; }
  fi
  # kept results count only for the same input and the same programs
  sum() { cat "$@" | sha256sum | cut -c1-12; }
  note "library of $n"; q=$K/quality/$n.$(sum "$lib" "$ann" "$K/tandem.bed" "$W/code/"{library_quality,judge,annot}.py)
  [ -s "$q/quality.tsv" ] || $P/library_quality.py "$lib" "$q" "$T" --genome "$G" --cache "$K" --annotation "$ann" --tandem "$K/tandem.bed" --evidence "$EV"
  awk -v a="$n" -v OFS='\t' '{print a, $0}' "$q/quality.tsv" >> quality.long
  [ "$n" != curated ] && [ $REF != none ] || continue
  f=$K/families/$n.$(sum "$lib" "$M/curated/lib.fa" "$W/code/"{families.sh,families.py,library_quality.py,annot.py}); mkdir -p "$K/families"; [ -s "$f/families.tsv" ] || bash "$W/code/families.sh" "$lib" "$M/curated/lib.fa" "$f" "$T"
  for x in families whole; do awk -v a="$n" -v OFS='\t' 'NR == 1 {print "library", $0; next} {print a, $0}' "$f/$x.tsv" >> "$x.long"; done
done
awk -F'\t' '{if (!($1 in a)) {a[$1]; A[++n] = $1} if (!($2 in b)) {b[$2]; B[++m] = $2} v[$1, $2] = $3} END {printf "measure"; for (i = 1; i <= n; i++) printf "\t%s", A[i]; print ""; for (j = 1; j <= m; j++) {printf "%s", B[j]; for (i = 1; i <= n; i++) printf "\t%s", ((A[i], B[j]) in v) ? v[A[i], B[j]] : "-"; print ""}}' quality.long > quality.tsv; rm quality.long
[ ! -e families.long ] || { awk 'NR == 1 || !/^library\t/' families.long > families.tsv; awk 'NR == 1 || !/^library\t/' whole.long > families_whole.tsv; rm families.long whole.long; empty_libraries; }
$P/cost.py "$N" arms.tsv > time.tsv
code_sum > code.txt; date -Is > "done"; rm -rf "$O"; cd ..; mv "$O.part" "$O"; cat "$O/reference.txt"; head -40 "$O/bases/bases.tsv"; [ ! -e "$O/disputed/judged.tsv" ] || cat "$O/disputed/judged.tsv"; cat "$O/quality.tsv" "$O/time.tsv"; note finished
