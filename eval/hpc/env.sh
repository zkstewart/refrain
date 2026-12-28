# Shared settings of the benchmark jobs. Source it with W set to the folder that everything is written to.
export HOME=$W/home                       # caches of conda and RepeatClassifier go here
export CARGO_HOME=$W/tools/cargo RUSTUP_HOME=$W/tools/rustup MAMBA_ROOT_PREFIX=$W/tools/mamba
export PATH=$W/tools/bin:$CARGO_HOME/bin:/usr/local/bin:/usr/bin:/bin
mkdir -p "$HOME" "$W/tools/bin" "$W/tmp" "$W/progress"
# RepeatModeler and RepeatMasker with the versions of their authors' container (dfam/tetools:2.01), which itself cannot
# run where mounting is forbidden. A clean environment: a python3 or perl library from outside breaks famdb.py and with
# it the classifier.
R=$W/tools/mamba/envs/tetools
TE=(env -i "HOME=$HOME" "TMPDIR=${TMPDIR:-$W/tmp}" LANG=C LC_ALL=C BLAST_USAGE_REPORT=false "PATH=$R/bin:/usr/bin:/bin")
te() { "${TE[@]}" "$@"; }
note() { echo "[$(date -Is)] $*"; }
