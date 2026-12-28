#!/usr/bin/env bash
# families.sh LIBRARY.fa CURATED.fa OUTDIR THREADS: families recovered whole, with the original script of the RepeatModeler2 paper
# (Flynn et al. 2020), get_family_summary_paper.sh from github.com/jmf422/TE_annotation. It has no licence, so it is fetched by
# install_score.sh (commit and checksum fixed) and not kept here. The tested library is masked with the curated one, as the head of the
# script says: perfect = one model covers over 95 % of the family and the family over 95 % of the model at under 5 %
# divergence; good = several models together at that divergence; present = over 80 % covered at under 20 %. Writes OUTDIR/families.tsv for the
# libraries with LTR elements taken apart (families.py) and whole.tsv for the libraries as they are.
set -euo pipefail
L=$(realpath "$1"); C=$(realpath "$2"); O=$3; T=$4; . "$W/code/env.sh"; B=$W/tools/mamba/envs/score/bin; export PATH=$B:$PATH LC_ALL=C
[ ! -s "$O/families.tsv" ] || { echo "$O is finished already"; exit 0; }
S=$W/tools/rm2paper/get_family_summary_paper.sh; rm -rf "$O.part"; mkdir -p "$O.part"; O=$(realpath -m "$O"); cd "$O.part"
one() { # NAME: test.NAME.fa against curated.NAME.fa
  te RepeatMasker -lib "$PWD/curated.$1.fa" -nolow -no_is -pa $(((T + 3) / 4)) -dir "$PWD/$1.rm" "$PWD/test.$1.fa" > "$1.log" 2>&1 || { tail "$1.log" >&2; exit 1; }
  local f=$1.rm/test.$1.fa.out; [ -s "$f" ] || { echo "RepeatMasker gave no $f" >&2; exit 1; }
  command -v less > /dev/null || { less() { cat "$@"; }; export -f less; }      # the script uses it as cat; without it every family would be absent
  mkdir "$1.sum"; (cd "$1.sum"; bash "$S" "../$f") > "$1.txt" 2> "$1.err" || true
  [ -z "$(comm -23 "$1.sum/perfect.families" "$1.sum/present.all.families")" ] || { echo "perfect families that are not present: the script failed" >&2; tail "$1.err" >&2; exit 1; }
  for x in perfect good present.all; do [ -e "$1.sum/$x.families" ] || { echo "the script gave no $x.families" >&2; tail "$1.err" >&2; exit 1; }; done; }
python3 "$W/code/families.py" split "$L" test.apart.fa test.apart.tsv t "$T"; python3 "$W/code/families.py" split "$C" curated.apart.fa curated.apart.tsv c "$T"; one apart
python3 - "$W/code" "$L" "$C" <<'Y'
import sys; sys.path.insert(0, sys.argv[1])
from annot import library, group
from families import LEAVE
for f, k in ((sys.argv[2], "test"), (sys.argv[3], "curated")):
    with open(k + ".whole.fa", "w") as o, open(k + ".whole.tsv", "w") as t:
        print("name\tmodel\tpart\tclass\tlength", file=t)
        for n, (m, (c, s)) in enumerate(library(f).items(), 1):
            if group(c) not in LEAVE: o.write(f">{k[0]}{n}#{c}\n{s}\n"); print(f"{k[0]}{n}", m, "whole", c, len(s), sep="\t", file=t)
Y
one whole; python3 "$W/code/families.py" table curated.whole.tsv test.whole.tsv whole.sum whole.tsv; python3 "$W/code/families.py" table curated.apart.tsv test.apart.tsv apart.sum families.tsv
rm -rf ./*.sum ./*.fa; gzip -f ./*.rm/*.out; mv apart.rm/*.out.gz apart.out.gz; mv whole.rm/*.out.gz whole.out.gz; rm -rf ./*.rm; rm -rf "$O"; cd ..; mv "$O.part" "$O"; head -2 "$O/families.tsv" "$O/whole.tsv"
