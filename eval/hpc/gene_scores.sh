#!/usr/bin/env bash
# gene_scores.sh KEY THREADS [TAG]: measures 1 and 2 for every finished arm of a genome (names: arms.sh), in $W/scores/KEY[.TAG].*:
#   hidden.*          coding sequence hidden (hidden_genes.py)
#   predict.*         genes predicted without hints, predict.hints.* with them (score_genes.py), against "none", the unmasked genome.
#                     Only if the genome qualifies, which is settled on the unmasked genome alone and kept in KEY.unmasked.qualifies.tsv
# An arm without a prediction stops the run: say which are meant to be missing with SKIP="rm2.s2 rm2.s3". PREDICT=no: hidden genes only.
# Finished tables are not made again; when arms are added, use another TAG, the same as for score.sh, so that summary.py finds them together.
set -euo pipefail
N=$1; T=$2; TAG=${3:-}; . "$W/code/env.sh"; . "$W/code/arms.sh"; export PATH=$W/tools/mamba/envs/score/bin:$PATH LC_ALL=C TMPDIR=${TMPDIR:-$W/tmp}
[[ $ROLE != sim_* ]] || { echo "$N is simulated: score_sim.sh" >&2; exit 1; }
P="python3 $W/code"; D=$W/genes/$N; O=$W/scores/$N${TAG:+.$TAG}; mkdir -p "$W/scores"; alone "$O"; A=$(mktemp "$W/tmp/arms.XXXXXX"); trap 'rm -f "$A"' EXIT; list_arms > "$A"
[ "$(wc -l < "$A")" -gt 1 ] || { echo "no arm of $N is finished" >&2; exit 1; }
for x in groups.bed genes.tsv tandem.bed; do [ -e "$D/$N.$x" ] || { echo "no $D/$N.$x: gene_groups.py has not finished" >&2; exit 1; }; done
note "$N: $(($(wc -l < "$A") - 1)) arms"; mapfile -t H < <(awk -F'\t' 'NR > 1 {print $1 "=" $5 "," $3}' "$A")
[ -s "$O.hidden.summary.tsv" ] || $P/hidden_genes.py "$D/$N.groups.bed" "$O.hidden" "${H[@]}" --tandem "$D/$N.tandem.bed" --genes "$D/$N.genes.tsv" > "$O.hidden.log" || { tail -3 "$O.hidden.log" >&2; exit 1; }
[ "${PREDICT:-}" != no ] || { note "finished, without gene prediction"; exit 0; }
[ -s "$W/scores/$N.unmasked.qualifies.tsv" ] || $P/score_genes.py "$N" "$W/scores/$N.unmasked" --qualify --threads "$T"
[ "$(awk -F'\t' 'NR == 1 {for (i = 1; i <= NF; i++) if ($i == "qualifies") k = i} NR == 2 {print $k}' "$W/scores/$N.unmasked.qualifies.tsv")" = yes ] || { note "$N does not qualify for gene prediction"; exit 0; }
for x in "" .hints; do
  F=(); for n in none $(awk -F'\t' 'NR > 1 {print $1}' "$A"); do
    [[ " ${SKIP:-} " != *" $n "* ]] || { echo "$n is left out of the gene predictions"; continue; }
    [ -s "$D/predict/$n$x.gtf" ] || { echo "no $D/predict/$n$x.gtf: predict.sh has not finished" >&2; exit 1; }; F+=("$n=$D/predict/$n$x.gtf"); done
  [ -s "$O.predict$x.scores.tsv" ] || $P/score_genes.py "$N" "$O.predict$x" "${F[@]}" --threads "$T"
done; note finished
