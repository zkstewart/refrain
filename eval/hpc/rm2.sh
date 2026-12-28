#!/usr/bin/env bash
# rm2.sh GENOME SEED THREADS [TAG]: one run of RepeatModeler 2 in $W/rm2/GENOME.sSEED, checked, since it reports
# success even when its last steps failed. Leaves families.fa (as published), nostruct.fa (without the step for
# LTR structure, from the same run) and run.tsv.
set -euo pipefail
N=$1; S=$2; T=$3; . "$W/code/env.sh"
O=$W/rm2/$N.s$S${4:-}; [ ! -s "$O/families.fa" ] || { echo "$O is finished already"; exit 0; }
[ ! -e "$O/RM_work" ] || { echo "$O holds an unfinished run; look at it first" >&2; exit 1; }
mkdir -p "$O/RM_work"; cd "$O/RM_work"
note "$N seed $S, $T threads on $(hostname), $(lscpu | sed -n 's/^Model name: *//p')"
te BuildDatabase -name "$N" "$W/genomes/$N/$N.fa" > build.log 2>&1
rc=0; /usr/bin/time -v -o time.txt "${TE[@]}" \
  RepeatModeler -database "$N" -threads "$T" -LTRStruct -srand "$S" > rm2.log 2>&1 || rc=$?
tail -5 rm2.log
D=$(ls -d RM_*/ | head -1); how=plain
[ "$rc" = 0 ] || { echo "RepeatModeler ended with $rc" >&2; exit 1; }
found=$(grep -oE '[0-9]+ LTRPipeline families' rm2.log | grep -oE '^[0-9]+' | tail -1 || true)
if [ ! -s "$N-families.fa" ]; then
  # discovery is done, only the names are missing
  how=classified_again; f=$([ -s "$D/combined.fa" ] && echo combined || echo consensi)
  (cd "$D"; k=$([ $f = combined ] && echo combined.stk || echo families.stk); te RepeatClassifier -consensi $f.fa -stockholm "$k" -threads "$T"; cp $f.fa.classified "../$N-families.fa")
elif [ "${found:-0}" -gt 0 ] && ! grep -q '^>ltr-' "$N-families.fa" && [ -s "$D/combined.fa" ]; then
  # version 2.0.9 forgets the LTR families if none of them is redundant
  how=ltr_restored; (cd "$D"; te RepeatClassifier -consensi combined.fa -stockholm combined.stk -threads "$T"; cp combined.fa.classified "../$N-families.fa")
fi
[ -s "$N-families.fa" ] || { echo "no library" >&2; exit 1; }
if [ -s "$D/consensi.fa.recon_rscout_only" ]; then
  mkdir -p nostruct; cp "$D/consensi.fa.recon_rscout_only" nostruct/n.fa
  (cd nostruct; te RepeatClassifier -consensi n.fa -threads "$T" > classify.log 2>&1; cp n.fa.classified "$O/nostruct.fa")
fi
printf 'genome\tseed\tthreads\tfamilies\tltr_found\tltr_in_library\trounds\thow\twall\tcpu_s\tpeak_kB\n%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$N" "$S" "$T" \
  "$(grep -c '>' "$N-families.fa")" "${found:-0}" "$(grep -c '^>ltr-' "$N-families.fa" || true)" "$(ls -d "$D"round-* | wc -l)" "$how" \
  "$(sed -n 's/.*Elapsed.*): //p' time.txt)" "$(awk -F': ' '/User time/{u=$2}/System time/{s=$2}END{print u+s}' time.txt)" "$(sed -n 's/.*Maximum resident.*: //p' time.txt)" > "$O/run.tsv"
cp "$N-families.fa" "$O/families.fa.part"; mv "$O/families.fa.part" "$O/families.fa"; cat "$O/run.tsv"; note finished
