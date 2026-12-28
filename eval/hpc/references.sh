#!/usr/bin/env bash
# references.sh [OUTDIR]: the curated reference library of every genome of genomes.tsv, $W/refs/KEY.fa: Repbase 31.11 entries of the species in the last
# column, the curated Dfam 4.0 families of the species and of all groups it belongs to, and the published libraries of libraries.tsv. Genes, RNA genes
# and simple repeats are left out (references.py). A library that is there already is not made again; it is compared, and a difference ends the script.
set -euo pipefail
. "$W/code/env.sh"; D=${1:-$W/refs}; S=$W/refs/src; mkdir -p "$D" "$S"; T=$(mktemp -d "$W/tmp/refs.XXXXXX"); trap 'rm -rf "$T"' EXIT; bad=
get() { # URL MD5 FILE
  [ -s "$3" ] || { case $1 in upload:*) cp "$W/upload/${1#upload:}" "$3.part";; *) curl -sSfL --retry 3 -A genome-benchmark -o "$3.part" "$1";; esac; mv "$3.part" "$3"; }
  echo "$2  $3" | md5sum -c --quiet - || { echo "$1 is not the file it was" >&2; exit 1; }; }
get https://www.dfam.org/repbase_archive/RepBase31.11/RepBase31.11.fasta.tar.gz 457420e35b6de340ccaa6e6488f3644e "$S/RepBase31.11.fasta.tar.gz"; tar xzf "$S/RepBase31.11.fasta.tar.gz" -C "$T"
while IFS=$'\t' read -r k role sp _ _ _ _ rb; do
  [[ $role != sim_* && $role != role ]] || continue
  more=(); IFS=$'\t' read -r _ url md _ < <(grep -P "^$k\t" "$W/code/libraries.tsv") || true
  if [ -n "${url:-}" ]; then get "$url" "$md" "$S/$k.fa"; if [ "$k" = rice ]; then cut -f1 "$S/$k.fa"; else cat "$S/$k.fa"; fi > "$T/$k.more"; more+=("$T/$k.more"); fi; url=
  te famdb.py families -a -d -c -f fasta_name --include-class-in-name "$(echo "$sp" | cut -d' ' -f1,2)" < /dev/null > "$T/$k.dfam" 2> "$T/err" || true
  if grep -q '>' "$T/$k.dfam"; then more+=("$T/$k.dfam"); else grep -q 'No species found' "$T/err" || { cat "$T/err" >&2; exit 1; }; echo "$k: not in Dfam"; fi
  python3 "$W/code/references.py" "$T/RepBase31.11.fasta" "$T/$k.fa" "$rb" ${more[@]+"${more[@]}"} > "$T/$k.log"; grep -P "\tall\t|class word|left out" "$T/$k.log" || true
  if [ -e "$D/$k.fa" ]; then cmp "$T/$k.fa" "$D/$k.fa" || bad+=" $k"; else mv "$T/$k.fa" "$D/$k.fa"; fi
done < <(grep -v '^#' "$W/code/genomes.tsv")
[ -z "$bad" ] || { echo "other than before:$bad" >&2; exit 1; }; note "references are ready"
