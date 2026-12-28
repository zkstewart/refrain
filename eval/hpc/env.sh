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
# Sealed genomes: before $W/code/frozen names the commit of $W/code/refrain.version, nothing that refrain made of them is made or read (lock.py: the same
# for the scoring programs). word FILE: its first word, comments left out. role KEY. locked KEY: true as long as that holds for this genome.
word() { [ ! -e "$1" ] || awk '!/^#/ && NF {print $1; exit}' "$1"; }
role() { awk -F'\t' -v k="$1" '$1 == k {print $2}' "$W/code/genomes.tsv"; }
locked() { local f; [[ $(role "$1") == *sealed ]] || return 1; f=$(word "$W/code/frozen"); [ -z "$f" ] || [ "$f" != "$(word "$W/code/refrain.version")" ]; }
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
kernel_peak() { cat "$1/memory.peak" 2> /dev/null || cat "$1/memory.max_usage_in_bytes" 2> /dev/null || echo 0; }
# watch_memory FILE: until job_memory is called or this script ends, FILE holds the most that all processes of the job had together, looked at every second.
# The kernel's own peak counts the files that it keeps in memory while there is room, so it says little about what a program needs
watch_memory() {
  JOB=$(job_group); SEEN=$1; rm -f "$1"; [ -n "$JOB" ] || return 0; PEAK=$(kernel_peak "$JOB")
  ( exec 8>&- > /dev/null 2>&1 < /dev/null; set +e; top=0; want=" anon shmem "; [[ $JOB != /sys/fs/cgroup/memory/* ]] || want=" total_rss total_shmem "
    while kill -0 $$; do
      n=0; while read -r k v; do [[ $want != *" $k "* ]] || n=$((n + v)); done < "$JOB/memory.stat"
      [ "$n" -le "$top" ] || { top=$n; echo $((n / 1024)) > "$SEEN.new"; mv "$SEEN.new" "$SEEN"; }
      sleep 1
    done ) & WATCH=$!; disown; }
# job_memory: that number and the kernel's peak in kB, "-" for what is not known or was reached before this step
job_memory() {
  local a=- b=-; [ -z "$JOB" ] || { kill "$WATCH" 2> /dev/null || true; [ ! -s "$SEEN" ] || a=$(cat "$SEEN"); b=$(kernel_peak "$JOB"); [ "$b" -gt "$PEAK" ] && b=$((b / 1024)) || b=-; }
  printf '%s\t%s' "$a" "$b"; }
