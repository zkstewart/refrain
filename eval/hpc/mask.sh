#!/usr/bin/env bash
# mask.sh GENOME LIBRARY.fa NAME THREADS [-s]: RepeatMasker with the same options for every library, results in
# $W/mask/GENOME/NAME. Simple repeats stay switched on, because without them more false matches pass for
# transposons; they are taken out when scoring. RepeatMasker uses four threads per job.
# An empty library is what the best tool gives for a genome without repeats, but RepeatMasker refuses it. It then gets one model of
# 20 bases, too short to reach its lowest score of 225: the result is that of any library without a match, simple repeats only.
# (-noint, made for this, joins simple repeats that overlap in another way: 238 of 145,629 masked bases differ in yeast.)
set -euo pipefail
N=$1; L=$2; K=$3; T=$4; X=${5:-}; . "$W/code/env.sh"
without_refrain "$N" "$K" "$L"; G=$W/genomes/$N/$N.fa; O=$W/mask/$N/$K; alone "$O"
if [ -s "$O/$N.fa.out.gz" ]; then cmp "$L" "$O/lib.fa" >&2 || { echo "$O was made with another library" >&2; exit 1; }; echo "$O is finished already"; exit 0; fi
[ -s "$G" ] || { echo "no genome $N" >&2; exit 1; }; Q=lib.fa; if empty_library "$L"; then Q=none.fa; fi
rm -rf "$O.part"; mkdir -p "$O.part"; cp "$L" "$O.part/lib.fa"; cd "$O.part"; watch_memory "$PWD/memory.txt"
[ $Q = lib.fa ] || printf '>none#Unknown\n%s\n' ACGTTGCAAGCTTCGATCGG > none.fa
note "$N with $K ($(grep -c '^>' lib.fa || true) models), $T threads $X on $(hostname)"
/usr/bin/time -v -o time.txt "${TE[@]}" \
  RepeatMasker -lib $Q -pa $((T < 4 ? 1 : T / 4)) $X -no_is -a -gff -xsmall -dir . "$G" > mask.log 2>&1 || { tail -20 mask.log; exit 1; }
MEM=$(job_memory); enough_memory; [ -s "$N.fa.out" ] || { echo "no result" >&2; tail -20 mask.log; exit 1; }
# if there is not even a simple repeat, RepeatMasker leaves out the masked genome and the table
if grep -q '^There were no repetitive sequences detected' "$N.fa.out"; then cp "$G" "$N.fa.masked"; cp "$N.fa.out" "$N.fa.tbl"; fi
[ -s "$N.fa.masked" ] && [ -s "$N.fa.tbl" ] || { echo "no masked genome" >&2; tail -20 mask.log; exit 1; }
# the masked genome has to be the genome, and without a library no row may name one of its models
same() { [ "$(grep "$@" "$N.fa.masked" | tr -d '\n' | tr acgtn ACGTN | sha256sum)" = "$(grep "$@" "$G" | tr -d '\n' | tr acgtn ACGTN | sha256sum)" ]; }
same -v '^>' && same '^>' || { echo "the masked genome is not the genome" >&2; exit 1; }
[ $Q = lib.fa ] || ! awk '$1 ~ /^[0-9]+$/ && $11 !~ /^(Simple_repeat|Low_complexity)$/' "$N.fa.out" | grep . >&2 || { echo "matches without a library" >&2; exit 1; }
printf '\tThreads: %s\n\tJob, all processes (kbytes): %s\n\tJob, kernel peak with file cache (kbytes): %s\n' "$T" "${MEM%$'\t'*}" "${MEM#*$'\t'}" >> time.txt
gzip -f "$N.fa.out" "$N.fa.masked"; for f in "$N.fa.align" "$N.fa.cat" "$N.fa.out.gff"; do [ ! -e "$f" ] || gzip -f "$f"; done
rm -rf "$O" memory.txt none.fa; cd ..; mv "$O.part" "$O"; grep -E "Elapsed|Maximum|Job" "$O/time.txt"; cat "$O/$N.fa.tbl"; note finished
