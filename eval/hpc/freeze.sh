#!/usr/bin/env bash
# freeze.sh [check]: fixes everything before refrain runs on a sealed genome. Writes $W/code/frozen: the commit of $W/code/refrain.version, the date, and the checksums
# of the scripts, the hold-out profiles, the reference libraries, the gene groups, the genomes and the libraries of RepeatModeler2 that are finished by now. While one
# of these files differs, sealed genomes stay locked. The file, and the exact packages of all environments in $W/freeze, are to be published. "check": only say what is lacking.
# Refused if the scripts are not those of the commit, if something is missing, or if refrain has been run on a sealed genome.
set -euo pipefail
. "$W/code/env.sh"; C=$W/code; V=$(word "$C/refrain.version"); bad=0; no() { echo "$*" >&2; bad=1; }
[[ $V =~ ^[0-9a-f]{40}$ ]] || { echo "refrain.version must give a whole commit" >&2; exit 1; }
[ ! -e "$C/frozen" ] || { echo "$C/frozen is there already" >&2; exit 1; }
[ -x "$W/tools/refrain-$V/refrain" ] || no "refrain $V is not built"
diff -rq -x frozen -x refrain.version -x __pycache__ "$W/tools/refrain-$V.src/eval/hpc" "$C" >&2 || no "the scripts are not those of $V"
F=$(cd "$W"; find code -maxdepth 1 \( -type f -o -type l \) ! -name frozen | LC_ALL=C sort)
while IFS=$'\t' read -r k role _; do
  [[ $role == *sealed ]] || continue
  [ ! -e "$W/refrain/$k" ] || no "refrain has been run on $k"
  ! compgen -G "$W/mask/$k/refrain.*" > /dev/null || no "there is a mask of refrain on $k"
  [ -s "$W/genomes/$k/source.tsv" ] || { no "no genome $k"; continue; }
  F+=$'\n'genomes/$k/source.tsv
  [ "$(sed -n 's/^sha256\t\([0-9a-f]*\)\t.*/\1/p' "$W/genomes/$k/source.tsv")" = "$(sha256sum < "$W/genomes/$k/$k.fa" | cut -d' ' -f1)" ] || [[ $role = sim_* ]] || no "$k.fa is not the sequence that prepare.py made"
  for s in $(seeds "$k"); do [ -e "$W/rm2/$k.s$s/families.fa" ] && F+=$'\n'rm2/$k.s$s/families.fa || echo "note: RepeatModeler2 has not finished $k seed $s"; done
  if [[ $role = sim_* ]]; then for f in t.truth.bed t.genes.bed t.arrays.bed; do [ ! -e "$W/genomes/$k/$f" ] || F+=$'\n'genomes/$k/$f; done; continue; fi
  for f in refs/$k.fa genes/$k/$k.groups.bed genes/$k/$k.genes.tsv genes/$k/$k.tandem.bed scores/$k.unmasked.qualifies.tsv; do
    [[ $f != scores/* ]] || [ "$(awk -F'\t' -v k="$k" '$1 == k {print $6}' "$C/gene_sets.tsv")" != - ] || continue
    [ -s "$W/$f" ] && F+=$'\n'$f || no "no $f"; done
  o=profiles/$(awk -F'\t' -v k="$k" '$1 == k {print $2}' "$C/orders.tsv")
  for f in $o/profiles.hmm.gz $o/profiles.hmm.gz.tsv $o/version; do [ -s "$W/$f" ] && F+=$'\n'$f || no "no $f"; done
  [ "$(word "$W/$o/version")" = "$V" ] || no "the profiles in $o were not made by $V"
done < <(grep -v '^#' "$C/genomes.tsv")
[ $bad = 0 ] || { echo "not frozen" >&2; exit 1; }; [ "${1:-}" != check ] || { echo "nothing is lacking"; exit 0; }
mkdir -p "$W/freeze"; for x in "$W"/tools/mamba/envs/*/; do x=$(basename "$x"); micromamba list -n "$x" --explicit --md5 | grep -E '^https?://' > "$W/freeze/$x.lock"; done
[ ! -d "$W/sim/env" ] || micromamba list -p "$W/sim/env" --explicit --md5 | grep -E '^https?://' > "$W/freeze/sim.lock"
{ echo "# refrain and the benchmark, fixed on $(date -Is). First word: commit; below: sha256 of every file that a result rests on"; echo "$V"; (cd "$W"; LC_ALL=C sort -u <<< "$F" | while read -r f; do sha256sum "$f"; done); } > "$C/frozen.part"
mv "$C/frozen.part" "$C/frozen"; cp "$C/frozen" "$W/freeze/frozen"; note "frozen: $V, $(($(wc -l < "$C/frozen") - 2)) files"
