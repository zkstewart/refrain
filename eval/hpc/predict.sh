#!/usr/bin/env bash
# predict.sh KEY NAME MASKED.fa[.gz] THREADS: genes predicted by AUGUSTUS on one soft-masked genome, in $W/genes/KEY/predict/NAME.gtf
# and, with protein hints, NAME.hints.gtf. The parameters of the species are those that AUGUSTUS ships (gene_sets.tsv), so that all
# masks meet the same gene finder; nothing is trained on a masked genome. The mask acts through --softmasking=1, as in BRAKER and
# GALBA. The hints (protein_hints.sh) are made once from the unmasked genome and serve all masks. NAME "none" with the genome
# itself shows what happens without any mask; a genome with lower case is refused under that name, and one without under any other.
# Without hints.gff it stops, as the run with hints would be missing without a word; HINTS=no goes on without them.
# The first line of each result names the mask by its md5: a result made from another file of the same name is refused, here and by gene_scores.sh.
# Long sequences are cut into overlapping pieces and joined by AUGUSTUS' own script. The work folder NAME.work holds 1.5 times the
# genome while it runs; masks of one genome can run side by side, one job per NAME.
set -euo pipefail
K=$1; N=$2; F=$3; T=$4; . "$W/code/env.sh"; H=${CODE:-$W/code}; P=${AUG:-$W/tools/mamba/envs/predict}; O=${OUT:-$W/genes/$K/predict}
S=$(awk -F'\t' -v k="$K" '$1==k{print $6}' "$H/gene_sets.tsv"); [ -n "$S" ] && [ "$S" != - ] || { echo "AUGUSTUS has no parameters near $K" >&2; exit 1; }
X=$P/config/species/$S/${S}_exon_probs.pbl # how many single, first, middle and last exons the parameters were trained on
[ ! -s "$X" ] || awk '/total number of exons of above types/{getline; exit !($2 && $3 && $4)}' "$X" || { echo "the parameters $S were trained without a first, middle or last exon" >&2; exit 1; }
without_refrain "$K" "$N" "$F"; [ -s "$F" ] || { echo "no $F" >&2; exit 1; }; Q=$(md5sum < "$F" | cut -c1-32)
from_mask "$O/$N.gtf" "$Q"; from_mask "$O/$N.hints.gtf" "$Q"
mkdir -p "$O"; C=$O/$N.work; [ "${HINTS:-}" = no ] || [ -s "$O/hints.gff" ] || { echo "no $O/hints.gff: protein_hints.sh comes first" >&2; exit 1; }
[ ! -s "$O/$N.gtf" ] || { [ ! -s "$O/$N.hints.gtf" ] && [ "${HINTS:-}" != no ]; } || { echo "$O/$N.gtf is there already"; exit 0; }
export AUGUSTUS_CONFIG_PATH=$P/config PATH=$P/bin:$PATH LC_ALL=C
rm -rf "$C"; mkdir -p "$C"; note "$K with mask $N, parameters $S, $T threads"
python3 -I - "$F" "$C" "$O/hints.gff" "${PIECE:-4000000}" "${OVERLAP:-1000000}" "$N" <<'PY'
# pieces: sequences longer than PIECE are cut with an overlap, short ones gathered; hints go to the piece they lie in
import collections, gzip, os, sys
f, c, hf, piece, over = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]), int(sys.argv[5])
H = collections.defaultdict(list)
if os.path.exists(hf):
    for l in open(hf): t = l.split("\t", 5); H[t[0]].append((int(t[3]), int(t[4]), l))
    for v in H.values(): v.sort()
n = [0]; box = []; size = low = total = 0; jobs = open(c + "/jobs", "w")
def job(parts, a=None, b=None):
    """parts: [(name, sequence)]; a, b: range within the only one"""
    n[0] += 1; j = f"{n[0]:06d}"
    with open(f"{c}/{j}.fa", "w") as o: o.writelines(f">{q}\n{s}\n" for q, s in parts)
    with open(f"{c}/{j}.hints", "w") as o:
        for q, s in parts: o.writelines(l for x, y, l in H.get(q, ()) if a is None or a < x and y <= b)
    print(j, a or 0, file=jobs)
def flush():
    global box, size
    if box: job(box)
    box, size = [], 0
def put(q, s):
    global size, low, total
    low += sum(map(s.count, "acgt")); total += len(s)
    if len(s.upper().replace("N", "")) < 200: return
    if len(s) <= piece:
        if size + len(s) > piece or len(box) >= 2000: flush()
        box.append((q, s)); size += len(s); return
    flush(); a = 0
    while True:
        b = min(len(s), a + piece); job([(q, s[a:b])], a, b)
        if b == len(s): break
        a = b - over
q, v = None, []
for l in gzip.open(f, "rt") if open(f, "rb").read(2) == b"\x1f\x8b" else open(f):
    if l[0] == ">":
        if q: put(q, "".join(v))
        q, v = l[1:].split()[0], []
    else: v.append(l.strip())
if not q: sys.exit(f"{f} holds no sequence")
put(q, "".join(v)); flush(); jobs.close(); what = f"{total} bases, {100 * low / total:.2f} % in lower case"; print(f"{n[0]} pieces of {what}"); open(c + "/what", "w").write(what)
if (sys.argv[6] == "none") != (low == 0): sys.exit(f"{f} is called {sys.argv[6]}, but {what}")
PY
one() { # piece, offset, with hints or without; coordinates are moved back to the whole sequence
  local x=$1 off=$2 h=$3 a=(); [ "$h" = ab ] || a=("--hintsfile=$C/$x.hint" "--extrinsicCfgFile=$AUGUSTUS_CONFIG_PATH/extrinsic/extrinsic.M.RM.E.W.P.cfg")
  if [ "$h" != ab ]; then awk -F'\t' -v o="$off" 'BEGIN{OFS=FS}{$4-=o;$5-=o;print}' "$C/$x.hints" > "$C/$x.hint"; fi
  augustus --species="$S" --softmasking=1 --sample=0 --alternatives-from-evidence=0 --UTR=off --gff3=off --protein=off --codingseq=off --stopCodonExcludedFromCDS=false "${a[@]}" "$C/$x.fa" > "$C/$x.$h.raw"
  awk -F'\t' -v o="$off" 'BEGIN{OFS=FS} /^#/{print;next} NF>=8{$4+=o;$5+=o} {print}' "$C/$x.$h.raw" > "$C/$x.$h.part"; rm "$C/$x.$h.raw"; mv "$C/$x.$h.part" "$C/$x.$h.gff"
}
export -f one; export C S
for h in ab hints; do
  R=$O/$N$([ $h = ab ] || echo .hints).gtf; [ ! -s "$R" ] || { echo "$R is there already"; continue; }
  [ $h = ab ] || [ "${HINTS:-}" != no ] || continue
  /usr/bin/time -v -o "$C/time" xargs -P "$T" -L 1 bash -c 'set -euo pipefail; one "$0" "$1" '$h < "$C/jobs" || { echo "AUGUSTUS failed" >&2; exit 1; }
  while read -r x _; do cat "$C/$x.$h.gff"; done < "$C/jobs" | join_aug_pred.pl | { grep -v '^#' || true; } > "$C/all.gtf"
  n=$(awk -F'\t' '$3=="gene"' "$C/all.gtf" | wc -l); [ "$n" -gt 0 ] || { echo "no genes" >&2; exit 1; }
  { echo "# $K $N $h, AUGUSTUS $(augustus --version 2>&1 | grep -oE '[0-9]+\.[0-9.]+[0-9]' | head -1), species $S, $(cat "$C/what"), mask $Q, $(grep Elapsed "$C/time" | sed 's/.*: //') with $T threads"; cat "$C/all.gtf"; } > "$C/r"; mv "$C/r" "$R"; note "$R: $n genes"
done
rm -rf "$C"
