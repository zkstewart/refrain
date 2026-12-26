#!/usr/bin/env bash
# Run refrain on a benchmark genome and score it: bench.sh NAME OUTDIR [BINARY] [extra refrain args]
set -eo pipefail
ROOT=$(cd "$(dirname "$0")/.." && pwd); D=$ROOT/data; NAME=$1; OUT=$2; BIN=${3:-$ROOT/target/release/refrain}; shift $(( $# < 3 ? $# : 3 ))
case $NAME in
  dev2)    G=$D/citrus/dev2.fasta; T="$D/citrus/14Q044.hap1.fasta.out.gz --class-map $D/citrus/Citrus_repeats_class_family.tsv"; C=$D/genes/citrus.host.bed; L=$D/citrus/Citrus_repeatedSequences_library_v1.fasta;;
  citrus)  G=$D/citrus/14Q044.hap1.fasta; T="$D/citrus/14Q044.hap1.fasta.out.gz --class-map $D/citrus/Citrus_repeats_class_family.tsv"; C=$D/genes/$NAME.host.bed; L=$D/citrus/Citrus_repeatedSequences_library_v1.fasta;;
  rice)    G=$D/work/MSU7_all.con.fa; T=$D/benchmarks/rice/Rice_MSU7.fasta.std7.0.1.out.gz; C=$D/genes/$NAME.host.bed; L=$D/benchmarks/rice/rice7.0.1.liban;;
  dm6)     G=$D/work/dm6.fa; T=$D/benchmarks/dm6/dm6.dfam4.out.gz; C=$D/genes/$NAME.host.bed; L=$D/benchmarks/dm6/dfam4.0_curated.dmel_lineage.fa;;
  ce11)    G=$D/work/ce11.fa; T=$D/benchmarks/ce11/ce11.dfam4.out.gz; C=$D/genes/$NAME.host.bed; L=$D/benchmarks/ce11/dfam4.0_curated.cele_lineage.fa;;
  hg38)    G=$D/work/hg38_2122.fa; T=$D/benchmarks/hg38/hg38.chr21_22.fa.out.gz; C=$D/genes/$NAME.host.bed; L=$D/benchmarks/hg38/dfam4.0_curated.human_lineage.fa;;
  hs1)     G=$D/work/hs1.fa; T=$D/benchmarks/hs1full/hs1.repeatMasker.out.gz; C=$D/genes/$NAME.host.bed; L=$D/benchmarks/hg38/dfam4.0_curated.human_lineage.fa;;
  hs1_1|hs1_19) G=$D/work/$NAME.fa; T=$D/work/$NAME.truth.out; C=$D/genes/hs1.host.bed; L=$D/benchmarks/hg38/dfam4.0_curated.human_lineage.fa;;   # chromosomes rich in genes of repeated units
  tair)    G=$D/work/tair.fa; T=$D/work/tair_te.bed; C=$D/genes/$NAME.host.bed; L=$D/benchmarks/arabidopsis/athrep.updated.nonredun.fasta;;
  *) echo "unknown benchmark $NAME" >&2; exit 1;;
esac
mkdir -p "$OUT"
/usr/bin/time -f "wall %E, cpu %U s, peak memory %M kB" "$BIN" -g "$G" -o "$OUT/$NAME" --force --no-masked "$@" > "$OUT/$NAME.log" 2>&1 || { tail -5 "$OUT/$NAME.log"; exit 1; }
{ tail -1 "$OUT/$NAME.log"
  python3 "$ROOT/eval/evaluate.py" --genome "$G" --truth $T --pred "$OUT/$NAME.gff3" --cds "$C" --json "$OUT/$NAME.json"
  python3 "$ROOT/eval/cds.py" "$G" "${C%.host.bed}.bed" "$OUT/$NAME.gff3" --watch "${NAME/#hs1_*/hs1}"
  python3 "$ROOT/eval/library_eval.py" --curated "$L" --pred "$OUT/$NAME.library.fasta" --threads 6; } | tee "$OUT/$NAME.eval"
