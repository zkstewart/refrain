# arms.sh: which arms of genome $N there are and which pairs of them are compared; for score.sh and score_sim.sh, sourced after env.sh.
# Arms have fixed names, and any other name is refused, because summary.py joins the runs of one arm by them:
#   $W/mask/GENOME/     curated; rm2.s1 rm2.s2 rm2.s3, each also with .clean; refrain.TAG, also with .clean
#   $W/refrain/GENOME/  TAG, whose own annotation is the arm TAG.own.   TAG: holdout, shipped or none, with .d1 .d2 for a disturbed run
# Runs named dev1, dev2 ... are for development and left out, unless DEV=dev1 (and so on) asks for one: it then takes the place of the
# hold-out run. refrain.sh makes none on a sealed genome.
M=$W/mask/$N; word() { [ ! -e "$1" ] || awk '!/^#/ && NF {print $1; exit}' "$1"; }
DEV=${DEV:-}; [[ $DEV =~ ^(dev[0-9]+)?$ ]] || { echo "DEV: $DEV is no development run" >&2; exit 1; }
RUN="((holdout|shipped|none)(\.d[0-9]+)?${DEV:+|$DEV})"; MASK="curated|rm2\.s[0-9]+(\.clean)?|refrain\.$RUN(\.clean)?"
other_dev() { local x=${1#refrain.}; x=${x%.clean}; [[ $x =~ ^dev[0-9]+$ ]] && [ "$x" != "$DEV" ]; }
NOREF=" plasmodium chicken "              # no curated library of these exists, so a missing one is no oversight
ROLE=$(awk -F'\t' -v k="$N" '$1 == k {print $2}' "$W/code/genomes.tsv"); [ -n "$ROLE" ] || { echo "$N is not in genomes.tsv" >&2; exit 1; }
SET=$(awk -F'\t' -v k="$N" '$1 == k {print $2}' "$W/code/orders.tsv"); [ -n "$SET" ] || { echo "$N is not in orders.tsv" >&2; exit 1; }
[ "$SET" = shipped ] || SET=holdout       # simulated genomes have no order that could be left out of the profiles
F=$(word "$W/code/frozen"); V=$(word "$W/code/refrain.version"); SEAL=
[[ $ROLE != *sealed ]] || { [ -n "$F" ] && [ "$F" = "$V" ]; } || SEAL=1

list_arms() {      # table of the finished arms; what belongs to refrain on a sealed genome is left out until it is frozen
  local d n l; printf 'arm\tkind\tannotation\tlibrary\tmasked\ttime\n'
  for d in "$M"/*/; do
    n=$(basename "$d"); [ -s "$d/$N.fa.out.gz" ] && [[ $n != *.part ]] || continue      # .part: mask.sh is still at work there
    ! other_dev "$n" || continue
    [[ $n =~ ^($MASK)$ ]] || { echo "$d: no arm of the plan has this name" >&2; return 1; }
    if [ -n "$SEAL" ] && [[ $n == *refrain* ]]; then echo "$N is sealed and refrain is not frozen: $n left out" >&2; continue; fi
    l=${d}lib.fa; [ -e "$l" ] || { echo "no $l" >&2; return 1; }; grep -q '^>' "$l" || l=-          # nothing found is a result, too
    printf '%s\tmask\t%s\t%s\t%s\t%s\n' "$n" "$d$N.fa.out.gz" "$l" "$d$N.fa.masked.gz" "${d}time.txt"
  done
  for d in "$W/refrain/$N"/*/; do
    n=$(basename "$d"); [ -s "$d/run.tsv" ] && [[ $n != *.part ]] || continue
    ! other_dev "$n" || continue
    [[ $n =~ ^$RUN$ ]] || { echo "$d: no run of the plan has this name" >&2; return 1; }
    [ -z "$SEAL" ] || { echo "$N is sealed and refrain is not frozen: $n left out" >&2; continue; }
    l=${d}library.fa; [ -e "$l" ] || { echo "no $l" >&2; return 1; }; grep -q '^>' "$l" || l=-
    printf '%s.own\trefrain\t%s\t%s\t%s\t%s\n' "$n" "$d$N.gff3.gz" "$l" "$d$N.fa.masked.gz" "${d}run.tsv"
  done
}

default_pairs() {  # ARMS.tsv: the first run of RepeatModeler2 against refrain's own annotation and against RepeatMasker with refrain's library
  local b s=${DEV:-$SET} p=; has() { cut -f1 "$1" | grep -qxF "$2"; }
  if ! has "$1" "$s.own" && ! has "$1" "refrain.$s" && { has "$1" shipped.own || has "$1" refrain.shipped; }; then
    if [[ $ROLE == *sealed ]]; then echo "$N: only the shipped profiles were used, and on a sealed genome they do not stand in for the hold-out run" >&2
    else echo "$N: NO HOLD-OUT RUN, the pairs are made with the SHIPPED profiles, which contain proteins of this group" >&2; s=shipped; fi
  fi
  for b in "$s.own" "refrain.$s"; do
    if has "$1" rm2.s1 && has "$1" "$b"; then p=${p:+$p;}rm2.s1,$b; else echo "$N: no pair rm2.s1,$b, one of them is missing" >&2; fi
  done
  echo "$p"
}

empty_libraries() {  # an arm that found nothing misses every family; without these lines it would be left out of the comparison
  local n f; awk -F'\t' 'NR > 1 && $4 == "-" && $1 != "truth" {print $1}' arms.tsv | while read -r n; do
    for f in families.tsv families_whole.tsv; do
      [ ! -s $f ] || { awk -F'\t' -v OFS='\t' -v n="$n" 'NR == 2 {a = $1} NR > 1 && $1 == a {print n, $2, $3, 0, 0, 0, $3, $2 == "all" ? 0 : "-"}' $f > $f.add; cat $f.add >> $f; rm $f.add; }
    done
  done
}
