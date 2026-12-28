#!/usr/bin/env bash
# mask.sh GENOME LIBRARY.fa NAME THREADS [-s]: RepeatMasker with the same options for every library, results in
# $W/mask/GENOME/NAME. Simple repeats stay switched on, because without them more false matches pass for
# transposons; they are taken out when scoring. RepeatMasker uses four threads per job.
set -euo pipefail
N=$1; L=$2; K=$3; T=$4; X=${5:-}; . "$W/code/env.sh"
O=$W/mask/$N/$K; [ ! -s "$O/$N.fa.out.gz" ] || { echo "$O is finished already"; exit 0; }
rm -rf "$O.part"; mkdir -p "$O.part"; cd "$O.part"; cp "$L" lib.fa
note "$N with $K ($(grep -c '>' lib.fa) models), $T threads $X on $(hostname)"
/usr/bin/time -v -o time.txt "${TE[@]}" \
  RepeatMasker -lib lib.fa -pa $((T / 4)) $X -no_is -a -gff -xsmall -dir . "$W/genomes/$N/$N.fa" > mask.log 2>&1 || { tail -20 mask.log; exit 1; }
[ -s "$N.fa.out" ] && [ -s "$N.fa.masked" ] || { echo "no result" >&2; tail -20 mask.log; exit 1; }
gzip -f "$N.fa.out" "$N.fa.masked"; for f in "$N.fa.align" "$N.fa.cat" "$N.fa.out.gff"; do [ ! -e "$f" ] || gzip -f "$f"; done
rm -rf "$O"; cd ..; mv "$O.part" "$O"; grep -E "Elapsed|Maximum" "$O/time.txt"; cat "$O/$N.fa.tbl"; note finished
