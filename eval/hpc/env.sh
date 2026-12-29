# Shared settings of the benchmark jobs. Source it with W set to the folder that everything is written to.
export HOME=$W/home                       # caches of conda and RepeatClassifier go here
export CARGO_HOME=$W/tools/cargo RUSTUP_HOME=$W/tools/rustup MAMBA_ROOT_PREFIX=$W/tools/mamba
export PATH=$W/tools/bin:$CARGO_HOME/bin:/usr/local/bin:/usr/bin:/bin
export BLAST_USAGE_REPORT=false            # BLAST would report every search to NCBI, and wait for it on a node without network
trap 'echo "$0: stopped at line $LINENO" >&2' ERR     # nothing ends without a word
mkdir -p "$HOME" "$W/tools/bin" "$W/tmp/locks" "$W/progress"
# RepeatModeler and RepeatMasker with the versions of their authors' container (dfam/tetools:2.01), which itself cannot
# run where mounting is forbidden. A clean environment: a python3 or perl library from outside breaks famdb.py and with
# it the classifier.
R=$W/tools/mamba/envs/tetools
TE=(env -i "HOME=$HOME" "TMPDIR=${TMPDIR:-$W/tmp}" LANG=C LC_ALL=C BLAST_USAGE_REPORT=false "PATH=$R/bin:/usr/bin:/bin")
te() { "${TE[@]}" "$@"; }
note() { echo "[$(date -Is)] $*"; }
# alone RESULT: two jobs that make the same result would delete each other's files, so the second one stops
alone() { exec 8> "$W/tmp/locks/$(printf %s "${1#"$W"/}" | tr / _).lock"; flock -n 8 || { [ $? = 1 ] && echo "another job is at work on $1" >&2 || echo "no lock for $1: does this file system know flock?" >&2; exit 1; }; }
# Sealed genomes: nothing that refrain makes of them is made or read before $W/code/frozen (freeze.sh) names the commit of $W/code/refrain.version, and as long
# as any file differs whose checksum stands there: scripts, profiles, references, gene groups (lock.py: the same for the scoring programs).
# word FILE: its first word, comments left out. role KEY. locked KEY: true as long as that holds for this genome.
word() { [ ! -e "$1" ] || awk '!/^#/ && NF {print $1; exit}' "$1"; }
role() { awk -F'\t' -v k="$1" '$1 == k {print $2}' "$W/code/genomes.tsv"; }
locked() { local f; [[ $(role "$1") == *sealed ]] || return 1; f=$(word "$W/code/frozen"); [ -z "$f" ] || [ "$f" != "$(word "$W/code/refrain.version")" ] || ! unchanged; }
unchanged() { [ -z "${UNCHANGED:-}" ] || return 0; grep -E '^[0-9a-f]{64}  ' "$W/code/frozen" | (cd "$W"; sha256sum -c --quiet --strict -) >&2 || { echo "these files are not those of the freeze" >&2; return 1; }; UNCHANGED=1; }
# code_sum: one checksum over all scripts, kept beside every result
code_sum() { (cd "$W/code"; find . -maxdepth 1 \( -type f -o -type l \) ! -name frozen ! -name refrain.version | LC_ALL=C sort | xargs sha256sum | sha256sum | cut -c1-16); }
# seeds KEY: with which seeds RepeatModeler2 runs on this genome, settled by its size beforehand
seeds() { awk -F'\t' -v k="$1" '$1 == k {print $2}' "$W/code/seeds.tsv"; }
# without_refrain KEY NAME FILE...: ends the script if KEY is locked and NAME is no arm made without refrain, or FILE lies elsewhere than the genome,
# the references, the runs of RepeatModeler2 and what was made of these
without_refrain() {
  local k=$1 n=$2 f w; shift 2; locked "$k" || return 0; w=$(realpath "$W")
  [[ $n =~ ^(none|curated|rm2\.s[0-9]+(\.clean)?)$ ]] || { echo "$k is sealed and refrain is not frozen: $n is refused" >&2; exit 1; }
  for f; do f=$(realpath -m "$f"); case ${f#"$w"/} in genomes/"$k"/*|refs/*|upload/*|rm2/"$k".s*|clean/"$k".rm2.*|mask/"$k"/curated/*|mask/"$k"/rm2.*) ;;
    *) echo "$k is sealed and refrain is not frozen: $f is refused" >&2; exit 1;; esac; done; }
# from_mask PREDICTION.gtf MD5: ends the script if the first line of a prediction names another mask than this one; files of before 29 December name none
from_mask() {
  local x; [ -s "$1" ] || return 0; x=$(sed -n '1{s/.*, mask \([0-9a-f]\{32\}\), .*/\1/p;q}' "$1")
  [ -n "$x" ] || { echo "note: $1 does not say from which mask it was made" >&2; return 0; }
  [ "$x" = "$2" ] || { echo "$1 was made from another mask than the one that is there now: move it away and predict again" >&2; exit 1; }; }
# swissprot FILE: Swiss-Prot 2026_04. When it is no longer the current release, it lies among the previous ones
swissprot() {
  [ ! -s "$1" ] || return 0
  local s=https://ftp.uniprot.org/pub/databases/uniprot m=1be1a2a9a44d67f799bac78caa005a10
  curl -sSfL --retry 3 -A genome-benchmark -o "$1.part" $s/current_release/knowledgebase/complete/uniprot_sprot.fasta.gz && echo "$m  $1.part" | md5sum -c --quiet - ||
    { curl -sSfL --retry 5 -A genome-benchmark $s/previous_releases/release-2026_04/knowledgebase/uniprot_sprot-only2026_04.tar.gz | tar -xzO --wildcards '*uniprot_sprot.fasta.gz' > "$1.part"; echo "$m  $1.part" | md5sum -c - || exit 1; }
  mv "$1.part" "$1"; }
# column NAME TABLE: its value in the first row
column() { [ ! -s "$2" ] || awk -F'\t' -v c="$1" 'NR == 1 {for (i = 1; i <= NF; i++) if ($i == c) k = i} NR == 2 && k {print $k}' "$2"; }
# empty_library FILE: true if it is empty and the run that made it says that there was nothing to find (families in run.tsv of
# rm2.sh and refrain.sh, after in FILE.tsv of clean_library.sh), false if it holds models. Any other file without a model comes
# from a step that failed, and everything stops: it must not pass for a genome without repeats.
empty_library() {
  [ -f "$1" ] || { echo "no library $1" >&2; exit 1; }
  ! grep -q '^>' "$1" || return 1
  [ ! -s "$1" ] && { column families "$(dirname "$1")/run.tsv"; column after "$1.tsv"; } | grep -qx 0 || { echo "$1 holds no model, and no table beside it says that none was found: did a step fail?" >&2; exit 1; }; }
# Memory of the whole job: `time` knows the largest process only, and RepeatModeler and RepeatMasker are many. It is read from the
# control group that the batch system made for this job; one without the job's number in its name may hold other work, too.
job_group() {
  local id=${PBS_JOBID:-${SLURM_JOB_ID:-}} n c p x g; id=${id%%[!0-9]*}; [ -n "$id" ] || return 0
  while IFS=: read -r n c p; do
    case ,$c, in ,,) g=/sys/fs/cgroup;; *,memory,*) g=/sys/fs/cgroup/memory;; *) continue;; esac
    while [ -n "$p" ]; do
      p=${p#/}; x=${p%%/*}; g=$g/$x; p=${p#"$x"}
      [[ $x =~ (^|[^0-9])$id([^0-9]|$) ]] || continue
      [ ! -r "$g/memory.stat" ] || { echo "$g"; return 0; }
      break
    done
  done < /proc/self/cgroup; }
# killed GROUP: how many programs of the job the kernel has ended because its memory was used up
killed() { sed -n 's/^oom_kill //p' "$1/memory.events" 2> /dev/null || sed -n 's/^oom_kill //p' "$1/memory.oom_control" 2> /dev/null || true; }
kernel_peak() { cat "$1/memory.peak" 2> /dev/null || cat "$1/memory.max_usage_in_bytes" 2> /dev/null || echo 0; }
# watch_memory FILE: until job_memory is called or this script ends, FILE holds the most that all processes of the job had together, looked at every second.
# The kernel's own peak counts the files that it keeps in memory while there is room, so it says little about what a program needs
watch_memory() {
  JOB=$(job_group); SEEN=$1; rm -f "$1"; [ -n "$JOB" ] || return 0; PEAK=$(kernel_peak "$JOB"); KILLED=$(killed "$JOB")
  ( exec 8>&- > /dev/null 2>&1 < /dev/null; set +e; top=0; want=" anon shmem "; [[ $JOB != /sys/fs/cgroup/memory/* ]] || want=" total_rss total_shmem "
    while kill -0 $$; do
      n=0; while read -r k v; do [[ $want != *" $k "* ]] || n=$((n + v)); done < "$JOB/memory.stat"
      [ "$n" -le "$top" ] || { top=$n; echo $((n / 1024)) > "$SEEN.new"; mv "$SEEN.new" "$SEEN"; }
      sleep 1
    done ) & WATCH=$!; disown; }
# enough_memory: ends the script if a program was killed for want of memory since watch_memory. RepeatModeler and RepeatMasker may go on
# without what it would have found, and the result would look complete
enough_memory() {
  local k; [ -n "$JOB" ] || return 0; k=$(killed "$JOB"); [ "${k:-0}" -gt "${KILLED:-0}" ] || return 0
  echo "$((k - ${KILLED:-0})) programs were killed because the memory of the job was used up: this result does not count. Move it away and ask for more" >&2; exit 1; }
# job_memory: that number and the kernel's peak in kB, "-" for what is not known or was reached before this step
job_memory() {
  local a=- b=-; [ -z "$JOB" ] || { kill "$WATCH" 2> /dev/null || true; [ ! -s "$SEEN" ] || a=$(cat "$SEEN"); b=$(kernel_peak "$JOB"); [ "$b" -gt "$PEAK" ] && b=$((b / 1024)) || b=-; }
  printf '%s\t%s' "$a" "$b"; }
