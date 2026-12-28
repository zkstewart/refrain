#!/usr/bin/env bash
# rm2.sh GENOME SEED THREADS [TAG]: one run of RepeatModeler 2 in $W/rm2/GENOME.sSEED, checked, since it reports
# success even when its last steps failed. Leaves families.fa (as published), nostruct.fa (without the step for
# LTR structure, from the same run) and run.tsv. A genome in which nothing was found is a result, too: families.fa is empty
# then, and run.tsv says 0 families. That is believed only if every step of the log says so.
set -euo pipefail
N=$1; S=$2; T=$3; . "$W/code/env.sh"
O=$W/rm2/$N.s$S${4:-}; alone "$O"; [ ! -e "$O/families.fa" ] || { echo "$O is finished already"; exit 0; }
[ ! -e "$O/RM_work" ] || { echo "$O holds an unfinished run; look at it first" >&2; exit 1; }
[ -s "$W/genomes/$N/$N.fa" ] || { echo "no genome $N" >&2; exit 1; }
mkdir -p "$O/RM_work"; cd "$O/RM_work"; watch_memory "$PWD/memory.txt"
note "$N seed $S, $T threads on $(hostname), $(lscpu | sed -n 's/^Model name: *//p')"
te BuildDatabase -name "$N" "$W/genomes/$N/$N.fa" > build.log 2>&1 || { tail build.log >&2; exit 1; }
rc=0; /usr/bin/time -v -o time.txt "${TE[@]}" \
  RepeatModeler -database "$N" -threads "$T" -LTRStruct -srand "$S" > rm2.log 2>&1 || rc=$?
MEM=$(job_memory); tail -5 rm2.log
[ "$rc" = 0 ] || { echo "RepeatModeler ended with $rc" >&2; exit 1; }
D=$(ls -d RM_*/ | head -1); how=plain; F=$N-families.fa
found=$(grep -oE '[0-9]+ LTRPipeline families' rm2.log | grep -oE '^[0-9]+' | tail -1 || true)
no() { echo "$1" >&2; return 1; }
# The search for LTR elements runs on its own: if it breaks down, RepeatModeler goes on and says that there are none
ltr_ended() {
  local m; m=$(grep -c '^>' "$D/tmpInputSeq-ltrs.fa" 2> /dev/null || true)
  if [ "${m:-0}" -gt 0 ]; then [ "${found:-0}" = "$m" ] || no "$m LTR families were found, but ${found:-0} were compared with the others"; return; fi
  grep -qE 'LTRPipeline: No results (returned from LTR structural finder|after LTR_Retriever filtering)' rm2.log && grep -q -- '-- No LTRs identified' rm2.log || no "LTRPipeline did not end" || return 1
  # it keeps the folder of a program that failed, and says nothing
  ! compgen -G "$D/LTR_*/L[HR]*_*" > /dev/null || no "a program of LTRPipeline failed, see $D"
}
# Is there nothing to find? RepeatModeler says "No families identified" also when a part broke down without its notice:
# a sample that could not be read has no matches either. So each part has to say that it ran and found nothing, and there
# may be no message of trouble. Refiner says itself when it finds no consensus.
nothing_found() {
  local f rounds; rounds=$(grep -cE '^RepeatModeler Round # ([2-9]|1[0-9])$' rm2.log)
  grep -q '^No families identified\.' rm2.log && grep -qE 'discovery complete: 0? families found$' rm2.log || no "the log does not say so" || return 1
  [ ! -s "$D/consensi.fa" ] && [ ! -s "$D/combined.fa" ] || no "there are families in $D" || return 1
  grep -qE 'RepeatScout: Running (RepeatScout.*no families identified|filtering stage.* [0-9]+ families remaining)$' rm2.log || no "RepeatScout did not end" || return 1
  # nobody looks at how its filter ended if that leaves nothing; so it runs once more
  for f in "$D"round-1/*.rscons; do [ ! -s "$f" ] || te TRF_COMMAND="$R/bin/trf" DUSTMASKER_COMMAND="$R/bin/dustmasker" filter-stage-1.prl "$f" > filter.again 2> filter.log && [ ! -s filter.again ] || no "the filter of RepeatScout failed" || return 1; done
  [ "$rounds" -gt 0 ] && [ "$(grep -cE '^Comparison Time: .* [0-9]+ HSPs Collected$' rm2.log)" = "$rounds" ] && [ "$(grep -cE 'Database Coverage: [1-9][0-9]* bp out of' rm2.log)" = "$rounds" ] || no "a round of RECON is not complete" || return 1
  [ "$(grep -c 'Refiner did not return a consensus' rm2.log)" -le "$(grep -c '^Refiner: No consensus could be derived' rm2.log)" ] || no "Refiner failed" || return 1
  ! grep -vE 'Refiner did not return a consensus|^cat: .*\*refiner_cons: No such file' rm2.log | grep -iE "error|fail|fatal|killed|cannot|can't|could not|no such file|not found|denied|out of memory|no space|core dumped|unexpected|WARNING|did not produce| at [^ ]+ line [0-9]" >&2 || no "the lines above" || return 1
}
ltr_ended || { echo "the search for LTR elements failed" >&2; exit 1; }
if [ -s "$F" ]; then
  # version 2.0.9 forgets the LTR families if none of them is redundant
  if [ "${found:-0}" -gt 0 ] && ! grep -q '^>ltr-' "$F" && [ -s "$D/combined.fa" ]; then how=ltr_restored; f=combined; mv "$F" plain.fa; fi
elif [ -s "$D/combined.fa" ] || [ -s "$D/consensi.fa" ]; then
  # discovery is done, only the names are missing
  how=classified_again; f=$([ -s "$D/combined.fa" ] && echo combined || echo consensi)
else nothing_found || { echo "no library, and not because there was nothing to find" >&2; exit 1; }; how=nothing_found; : > "$F"; fi
if [ -n "${f:-}" ]; then
  (cd "$D"; k=$([ $f = combined ] && echo combined.stk || echo families.stk); rm -f $f.fa.classified; te RepeatClassifier -consensi $f.fa -stockholm "$k" -threads "$T"; cp $f.fa.classified "../$F")
fi
# no model may get lost while they are named
n=$(grep -c '^>' "$F" || true); [ $how = nothing_found ] || [ "$n" = "$(grep -c '^>' "$D/${f:-consensi}.fa")" ] || { echo "RepeatClassifier wrote $n of $(grep -c '^>' "$D/${f:-consensi}.fa") models" >&2; exit 1; }
if [ -s "$D/consensi.fa.recon_rscout_only" ]; then
  mkdir -p nostruct; cp "$D/consensi.fa.recon_rscout_only" nostruct/n.fa
  (cd nostruct; te RepeatClassifier -consensi n.fa -threads "$T" > classify.log 2>&1; cp n.fa.classified "$O/nostruct.fa")
elif [ -s plain.fa ]; then cp plain.fa "$O/nostruct.fa"
else awk '/^>/ {k = !/^>ltr-/} k' "$F" > "$O/nostruct.fa"; fi
printf 'genome\tseed\tthreads\tfamilies\tltr_found\tltr_in_library\trounds\thow\twall\tcpu_s\tpeak_kB\tjob_kB\tjob_cache_kB\n%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$N" "$S" "$T" \
  "$n" "${found:-0}" "$(grep -c '^>ltr-' "$F" || true)" "$(ls -d "$D"round-* | wc -l)" "$how" \
  "$(sed -n 's/.*Elapsed.*): //p' time.txt)" "$(awk -F': ' '/User time/{u=$2}/System time/{s=$2}END{print u+s}' time.txt)" "$(sed -n 's/.*Maximum resident.*: //p' time.txt)" "$MEM" > "$O/run.tsv"
cp "$F" "$O/families.fa.part"; mv "$O/families.fa.part" "$O/families.fa"; cat "$O/run.tsv"; note finished
