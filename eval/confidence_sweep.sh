#!/usr/bin/env bash
# Complete runs of refrain at confidence cut-offs from 0 to 1 in steps of 0.1: confidence_sweep.sh BINARY GENOME OUTDIR NAME [THREADS each] [RUNS at once]
# Results are OUTDIR/CUTOFF/NAME.gff3 and so on; runs that are finished are kept. Score them with confidence_sweep.py.
# The cut-off is no mere filter at the end: it also decides which families may replace others, which may pass their class on and what is left for the
# search for rare elements. So each needs a run of its own; cutoff.py only leaves families out of a finished one.
set -euo pipefail
export BIN=$1 G=$2 O=$3 N=$4 T=${5:-8}; J=${6:-1}
one() {
  [ ! -s "$O/$1/$N.ok" ] || return 0
  mkdir -p "$O/$1"; "$BIN" -g "$G" -o "$O/$1/$N" -t "$T" --min-confidence "$1" --no-masked --force > "$O/$1/$N.log" 2>&1 || { echo "$N at $1 FAILED: $(tail -2 "$O/$1/$N.log")" >&2; exit 1; }
  rm -f "$O/$1/$N.out" "$O/$1/$N.rejected.fasta"; date -Is > "$O/$1/$N.ok"; echo "$N at $1: $(tail -1 "$O/$1/$N.log")"
}
export -f one
# the lowest cut-offs keep the most families and take longest, so they come first
printf '%s\n' 0.0 0.1 0.2 0.3 0.4 0.5 0.6 0.7 0.8 0.9 1.0 | xargs -P "$J" -I{} bash -c 'set -euo pipefail; one {}'
