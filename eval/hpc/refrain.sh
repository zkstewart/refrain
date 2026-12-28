#!/usr/bin/env bash
# refrain.sh GENOME TAG THREADS [--disturb SEED] [--holdout] [options of refrain]: one run of the published version named in
# $W/code/refrain.version, checked, in $W/refrain/GENOME/TAG: GENOME.gff3.gz, GENOME.fa.out.gz, GENOME.fa.masked.gz,
# library.fa (for mask.sh), families.tsv, rejected.fa.gz, summary.txt, run.log and run.tsv.
# refrain.sh build: only build the program (needs the network; do this once before many jobs start).
# --holdout takes the profiles made without the order of this genome (holdout_profiles.sh), so that no job can get the set of
# another one. A genome without any repeat is a result, too: library.fa is empty then.
# --disturb runs on the genome with its sequences in another order and strand (disturb.py) and brings the results back.
# A sealed genome is refused unless $W/code/frozen names the same commit: it is written when everything is fixed.
set -euo pipefail
N=$1; . "$W/code/env.sh"
word() { [ ! -e "$1" ] || awk '!/^#/ && NF {print $1; exit}' "$1"; }
V=$(word "$W/code/refrain.version"); [[ $V =~ ^[0-9a-f]{40}$ ]] || { echo "$W/code/refrain.version must give a whole commit of 40 digits" >&2; exit 1; }
BIN=$W/tools/refrain-$V/refrain; PY=$W/tools/mamba/envs/score/bin/python3
build() (   # in a shell of its own, which gives the lock back however it ends
  [ ! -x "$BIN" ] || return 0
  exec 9> "$W/tools/refrain.lock"; flock 9; [ ! -x "$BIN" ] || return 0
  # Rust with its linker from conda (rustc looks for `cc` unless told, which a computing node may not have); the versions of all libraries are fixed by Cargo.lock
  [ -x "$W/tools/mamba/envs/rust/bin/cargo" ] || { rm -rf "$W/tools/mamba/envs/rust"; micromamba create -y -q -n rust --override-channels -c conda-forge rust=1.100.0; }
  local d=$W/tools/refrain-$V.src; rm -rf "$d"; mkdir "$d"
  curl -sSfL --retry 3 "https://github.com/zkstewart/refrain/archive/$V.tar.gz" | tar xz -C "$d" --strip-components 1
  (cd "$d"; export CARGO_TARGET_X86_64_UNKNOWN_LINUX_GNU_LINKER=x86_64-conda-linux-gnu-cc; PATH=$W/tools/mamba/envs/rust/bin:$PATH cargo build --release --locked --bins --example protein > build.log 2>&1 || { tail -20 build.log >&2; exit 1; })
  mkdir -p "$W/tools/refrain-$V"; cp "$d/target/release/examples/protein" "$W/tools/refrain-$V/protein"
  cp "$d/target/release/refrain" "$BIN.part"; "$BIN.part" --version; mv "$BIN.part" "$BIN"; rm -rf "$d/target"
)
if [ "$N" = build ]; then build; echo "$BIN"; exit 0; fi
K=$2; T=$3; shift 3; X=; [ "${1:-}" != --disturb ] || { X=$2; shift 2; }
if [ "${1:-}" = --holdout ]; then
  Q=$(awk -F'\t' -v k="$N" '$1 == k {print $2}' "$W/code/orders.tsv"); H=$W/profiles/$Q/profiles.hmm.gz; shift; set -- --profiles "$H" "$@"
  [ -n "$Q" ] && [ -s "$H" ] || { echo "no profiles without the order of $N: $H" >&2; exit 1; }
fi
M=-; for ((i = 1; i < $#; i++)); do [ "${!i}" != --profiles ] || { j=$((i + 1)); M=$(md5sum < "${!j}" | cut -d' ' -f1); }; done
ROLE=$(awk -F'\t' -v k="$N" '$1 == k {print $2}' "$W/code/genomes.tsv"); [ -n "$ROLE" ] || { echo "$N is not in genomes.tsv" >&2; exit 1; }
if [ "$ROLE" = sealed ] && [ "$(word "$W/code/frozen")" != "$V" ]; then echo "$N is sealed, and $W/code/frozen does not name $V: refused" >&2; exit 1; fi
O=$W/refrain/$N/$K
if [ -s "$O/run.tsv" ]; then
  [ "$(tail -1 "$O/run.tsv" | cut -f3,5,6,7)" = "$V"$'\t'"${X:--}"$'\t'"${*:--}"$'\t'"$M" ] || { echo "$O was made by another version or with other options" >&2; exit 1; }
  echo "$O is finished already"; exit 0
fi
build
rm -rf "$O.part"; mkdir -p "$O.part"; cd "$O.part"; G=$W/genomes/$N/$N.fa; F=$G
if [ -n "$X" ]; then F=$O.part/disturbed.fa; "$PY" "$W/code/disturb.py" make "$G" "$X" "$F" disturbed.tsv; fi
note "$N as $K, refrain $V, $T threads, disturbed: ${X:-no}, options: ${*:-none}, on $(hostname), $(lscpu | sed -n 's/^Model name: *//p')"
/usr/bin/time -v -o time.txt "$BIN" -g "$F" -o r -t "$T" "$@" > run.log 2>&1 || { tail -20 run.log >&2; exit 1; }
for f in gff3 out families.tsv masked.fasta; do [ -s "r.$f" ] || { echo "no r.$f" >&2; tail run.log >&2; exit 1; }; done
[ "$(grep -c '>' r.library.fasta || true)" = "$(($(wc -l < r.families.tsv) - 1))" ] || { echo "library and table of families differ" >&2; exit 1; }
if [ -n "$X" ]; then for f in gff3 out masked.fasta; do "$PY" "$W/code/disturb.py" back disturbed.tsv "r.$f" "b.$f"; mv "b.$f" "r.$f"; done; rm "$F"; fi
# the masked genome has to be the genome
[ "$(grep -v '^>' r.masked.fasta | tr -d '\n' | tr acgtn ACGTN | sha256sum)" = "$(grep -v '^>' "$G" | tr -d '\n' | sha256sum)" ] || { echo "the masked genome is not the genome" >&2; exit 1; }
[ "$(grep '^>' r.masked.fasta | sha256sum)" = "$(grep '^>' "$G" | sha256sum)" ] || { echo "names in the masked genome differ" >&2; exit 1; }
low=$(grep -v '^>' r.masked.fasta | tr -cd acgtn | wc -c)
mv r.gff3 "$N.gff3"; mv r.out "$N.fa.out"; mv r.masked.fasta "$N.fa.masked"; mv r.library.fasta library.fa; mv r.families.tsv families.tsv; mv r.rejected.fasta rejected.fa; mv r.summary.txt summary.txt
gzip -nf "$N.gff3" "$N.fa.out" "$N.fa.masked" rejected.fa
printf 'genome\ttag\tcommit\tthreads\tdisturbed\toptions\tprofiles_md5\tfamilies\tmasked_bases\twall\tcpu_s\tpeak_kB\n%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$N" "$K" "$V" "$T" "${X:--}" "${*:--}" "$M" "$(grep -c '>' library.fa)" "$low" \
  "$(sed -n 's/.*Elapsed.*): //p' time.txt)" "$(awk -F': ' '/User time/{u=$2}/System time/{s=$2}END{print u+s}' time.txt)" "$(sed -n 's/.*Maximum resident.*: //p' time.txt)" > run.tsv
rm -rf "$O"; cd ..; mv "$O.part" "$O"; cat "$O/run.tsv"; note finished
