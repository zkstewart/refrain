#!/usr/bin/env bash
# refrain.sh GENOME TAG THREADS [--disturb SEED] [--holdout|--none|--shipped] [options of refrain]: one run of the published version named in
# $W/code/refrain.version, checked, in $W/refrain/GENOME/TAG: GENOME.gff3.gz, GENOME.fa.out.gz, GENOME.fa.masked.gz,
# library.fa (for mask.sh), families.tsv, rejected.fa.gz, summary.txt, run.log and run.tsv.
# refrain.sh build: only build the program (needs the network; do this once before many jobs start).
# The set of protein profiles is given by name, so that no job can get that of another genome: --holdout is the one made without the
# order of this genome (the main result), --none the one made again with nothing left out (holdout_profiles.sh), --shipped, also
# without any of them, the one built in. A TAG that begins with one of these names has to have that set; run.tsv names it.
# These runs are the arms of the plan and take no options of refrain; for trials with options choose another TAG.
# A genome without any repeat is a result, too: library.fa is empty then.
# --disturb runs on the genome with its sequences in another order and strand (disturb.py) and brings the results back.
# A sealed genome is refused unless $W/code/frozen names the same commit and every file listed there is unchanged (freeze.sh). Then, too, it gets no runs but those
# of the plan, and every start is noted in $W/refrain/sealed_runs.tsv, so that a run that broke off and was repeated can be told.
set -euo pipefail
N=$1; . "$W/code/env.sh"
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
K=$2; T=$3; shift 3; X=; SET=shipped; M=-; [ "${1:-}" != --disturb ] || { X=$2; [[ $X =~ ^[0-9]+$ ]] || { echo "--disturb wants a number" >&2; exit 1; }; shift 2; }
for x in "$@"; do [[ $x != --profiles* ]] || { echo "the profiles are named by --holdout, --none or --shipped" >&2; exit 1; }; done
case ${1:-} in --holdout|--none|--shipped) SET=${1#--}; shift;; esac
for x in "$@"; do [[ ! $x =~ ^--(disturb|holdout|none|shipped)$ ]] || { echo "$x has to stand before the options of refrain, and only one set can be taken" >&2; exit 1; }; done
[[ ! ${K%%.*} =~ ^(holdout|none|shipped)$ ]] || [ "${K%%.*}" = $SET ] || { echo "a run called $K must not take the profiles \"$SET\"" >&2; exit 1; }
[[ ! ${K%%.*} =~ ^(holdout|none|shipped)$ ]] || [ $# = 0 ] || { echo "a run called $K takes no options of refrain: $*" >&2; exit 1; }
[[ ! $K =~ \.d([0-9]+)$ ]] || [ "$X" = "${BASH_REMATCH[1]}" ] || { echo "a run called $K wants --disturb ${BASH_REMATCH[1]}" >&2; exit 1; }
[[ $K =~ \.d[0-9]+$ ]] || [ -z "$X" ] || { echo "a disturbed run is called $K.d$X" >&2; exit 1; }
if [ $SET != shipped ]; then
  Q=none; [ $SET = none ] || Q=$(awk -F'\t' -v k="$N" '$1 == k {print $2}' "$W/code/orders.tsv"); H=$W/profiles/$Q/profiles.hmm.gz
  [ -n "$Q" ] && [ -s "$H" ] && [ -s "$H.tsv" ] || { echo "no profiles \"$SET\" for $N: $H" >&2; exit 1; }
  v=$(word "$(dirname "$H")/version"); [ "$v" = "$V" ] || { echo "$H was made by refrain ${v:-of unknown version}, not $V" >&2; [[ $(role "$N") != *sealed ]] || exit 1; }
  M=$(md5sum < "$H" | cut -d' ' -f1); set -- --profiles "$H" "$@"; [ $SET = none ] || SET=holdout:$Q
fi
ROLE=$(role "$N"); [ -n "$ROLE" ] || { echo "$N is not in genomes.tsv" >&2; exit 1; }
if locked "$N"; then echo "$N is sealed, and $W/code/frozen does not name $V, or something has changed since: refused" >&2; exit 1; fi
[[ $ROLE != *sealed ]] || [[ $K =~ ^(holdout|none|shipped)(\.d[0-9]+)?$ ]] || { echo "$N is sealed: only the runs of the plan are made on it, not $K" >&2; exit 1; }
O=$W/refrain/$N/$K; alone "$O"
if [ -s "$O/run.tsv" ]; then
  [ "$(tail -1 "$O/run.tsv" | cut -f3,5,6,7)" = "$V"$'\t'"${X:--}"$'\t'"${*:--}"$'\t'"$M" ] || { echo "$O was made by another version or with other options" >&2; exit 1; }
  echo "$O is finished already"; exit 0
fi
build
rm -rf "$O.part"; mkdir -p "$O.part"; cd "$O.part"; G=$W/genomes/$N/$N.fa; F=$G; [ -s "$G" ] || { echo "no genome $N" >&2; exit 1; }
if [ -n "$X" ]; then F=$O.part/disturbed.fa; "$PY" "$W/code/disturb.py" make "$G" "$X" "$F" disturbed.tsv; fi
note "$N as $K, refrain $V, $T threads, disturbed: ${X:-no}, profiles: $SET, options: ${*:-none}, on $(hostname), $(lscpu | sed -n 's/^Model name: *//p')"
[[ $ROLE != *sealed ]] || printf '%s\t%s\t%s\t%s\n' "$(date -Is)" "$N" "$K" "$V" >> "$W/refrain/sealed_runs.tsv"
watch_memory "$PWD/memory.txt"
/usr/bin/time -v -o time.txt "$BIN" -g "$F" -o r -t "$T" "$@" > run.log 2>&1 || { tail -20 run.log >&2; exit 1; }
MEM=$(job_memory); enough_memory; rm -f memory.txt
for f in gff3 out families.tsv masked.fasta; do [ -s "r.$f" ] || { echo "no r.$f" >&2; tail run.log >&2; exit 1; }; done
[ "$(grep -c '>' r.library.fasta || true)" = "$(($(wc -l < r.families.tsv) - 1))" ] || { echo "library and table of families differ" >&2; exit 1; }
if [ -n "$X" ]; then for f in gff3 out masked.fasta; do "$PY" "$W/code/disturb.py" back disturbed.tsv "r.$f" "b.$f"; mv "b.$f" "r.$f"; done; rm "$F"; fi
# the masked genome has to be the genome
[ "$(grep -v '^>' r.masked.fasta | tr -d '\n' | tr acgtn ACGTN | sha256sum)" = "$(grep -v '^>' "$G" | tr -d '\n' | sha256sum)" ] || { echo "the masked genome is not the genome" >&2; exit 1; }
[ "$(grep '^>' r.masked.fasta | sha256sum)" = "$(grep '^>' "$G" | sha256sum)" ] || { echo "names in the masked genome differ" >&2; exit 1; }
low=$(grep -v '^>' r.masked.fasta | tr -cd acgtn | wc -c)
mv r.gff3 "$N.gff3"; mv r.out "$N.fa.out"; mv r.masked.fasta "$N.fa.masked"; mv r.library.fasta library.fa; mv r.families.tsv families.tsv; mv r.rejected.fasta rejected.fa; mv r.summary.txt summary.txt
gzip -nf "$N.gff3" "$N.fa.out" "$N.fa.masked" rejected.fa
printf 'genome\ttag\tcommit\tthreads\tdisturbed\toptions\tprofiles_md5\tfamilies\tmasked_bases\twall\tcpu_s\tpeak_kB\tjob_kB\tjob_cache_kB\tprofiles\n%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$N" "$K" "$V" "$T" "${X:--}" "${*:--}" "$M" "$(grep -c '>' library.fa || true)" "$low" \
  "$(sed -n 's/.*Elapsed.*): //p' time.txt)" "$(awk -F': ' '/User time/{u=$2}/System time/{s=$2}END{print u+s}' time.txt)" "$(sed -n 's/.*Maximum resident.*: //p' time.txt)" "$MEM" $SET > run.tsv
rm -rf "$O"; cd ..; mv "$O.part" "$O"; cat "$O/run.tsv"; note finished
