#!/usr/bin/env bash
# Run a binary on the simulated genomes (simulate.py, gene_decoys.py) side by side and summarise: sims.sh BINARY OUTDIR [threads each]
ROOT=$(cd "$(dirname "$0")/.." && pwd); BIN=$1; O=$2; T=${3:-4}; mkdir -p "$O"
for n in null6 s6 real_fly real_rice genes; do (
  REFRAIN_FEATURES=$O/$n.features timeout 280 "$BIN" -t "$T" -g "$ROOT/data/sim/$n.fasta" -o "$O/$n" --force --no-masked > "$O/$n.log" 2>&1 || { echo "FAILED: $(tail -2 "$O/$n.log")" > "$O/$n.ev"; exit; }
  if [ $n = null6 ]; then tail -3 "$O/$n.summary.txt" > "$O/$n.ev"; elif [ $n = genes ]; then { tail -1 "$O/$n.log"; python3 "$ROOT/eval/gene_decoys.py" --score "$ROOT/data/sim/genes" "$O/$n.gff3"; } > "$O/$n.ev" 2>&1; else
    { tail -1 "$O/$n.log"; python3 "$ROOT/eval/evaluate.py" --genome "$ROOT/data/sim/$n.fasta" --truth "$ROOT/data/sim/$n.truth.bed" --pred "$O/$n.gff3"
      python3 "$ROOT/eval/library_eval.py" --curated "$ROOT/data/sim/$n.lib.fasta" --pred "$O/$n.library.fasta" --threads 2 --whole
      python3 "$ROOT/eval/rejected.py" "$ROOT/data/sim/$n" "$O/$n"; } > "$O/$n.ev" 2>&1; fi ) & done; wait
for n in null6 s6 real_fly real_rice genes; do echo "== $n"; grep -E "FAILED|done|overall|perfect=|^==|interspersed|library decoy|library nothing|^gene|^repeat" "$O/$n.ev"; done
