# arms.sh: which arms of genome $N there are and which pairs of them are compared; for score.sh and score_sim.sh, sourced after env.sh.
# Arms have fixed names, and any other name is refused, because summary.py joins the runs of one arm by them:
#   $W/mask/GENOME/     curated; rm2.s1 rm2.s2 rm2.s3, each also with .clean; refrain.TAG, also with .clean
#   $W/refrain/GENOME/  TAG, whose own annotation is the arm TAG.own.   TAG: holdout, shipped or none, with .d1 .d2 for a disturbed run
# Runs named dev1, dev2 ... are for development and left out, unless DEV=dev1 (and so on) asks for one: it then takes the place of the
# hold-out run. refrain.sh makes none on a sealed genome. Their results get a name of their own: TAG is dev1 then, unless another is given.
M=$W/mask/$N; DEV=${DEV:-}; [[ $DEV =~ ^(dev[0-9]+)?$ ]] || { echo "DEV: $DEV is no development run" >&2; exit 1; }; TAG=${TAG:-$DEV}
RUN="((holdout|shipped|none)(\.d[0-9]+)?${DEV:+|$DEV})"; MASK="curated|rm2\.s[0-9]+(\.clean)?|refrain\.$RUN(\.clean)?"
other_dev() { local x=${1#refrain.}; x=${x%.clean}; [[ $x =~ ^dev[0-9]+$ ]] && [ "$x" != "$DEV" ]; }
NOREF=" plasmodium chicken "              # no curated library of these exists, so a missing one is no oversight
ROLE=$(role "$N"); [ -n "$ROLE" ] || { echo "$N is not in genomes.tsv" >&2; exit 1; }
SET=$(awk -F'\t' -v k="$N" '$1 == k {print $2}' "$W/code/orders.tsv"); [ -n "$SET" ] || { echo "$N is not in orders.tsv" >&2; exit 1; }
[ "$SET" = shipped ] || SET=holdout       # simulated genomes have no order that could be left out of the profiles
V=$(word "$W/code/refrain.version"); SEAL=; ! locked "$N" || SEAL=1

# right_libraries ARMS.tsv: ends the script if a mask was made with another library than that of the run it is named after: an older run, or a wrong name.
# cost.py asks the same, but at the end of all work, and only for score.sh
right_libraries() {
  local n k m l; while IFS=$'\t' read -r n k _ _ m _; do
    [ "$k" = mask ] || continue
    case $n in *.clean) l=$W/clean/$N.${n%.clean}.fa;; rm2.*) l=$W/rm2/$N.${n#rm2.}/families.fa;; refrain.*) l=$W/refrain/$N/${n#refrain.}/library.fa;; *) continue;; esac
    [ ! -e "$l" ] || cmp -s "$(dirname "$m")/lib.fa" "$l" || { echo "the mask of the arm $n was not made with $l, from which it has its name" >&2; exit 1; }
  done < "$1"; }

list_arms() {      # table of the finished arms; what belongs to refrain on a sealed genome is left out until it is frozen
  local d n l c x lack= have=" "; printf 'arm\tkind\tannotation\tlibrary\tmasked\ttime\n'
  for d in "$M"/*/; do
    n=$(basename "$d"); [ -s "$d/$N.fa.out.gz" ] && [[ $n != *.part ]] || continue      # .part: mask.sh is still at work there
    ! other_dev "$n" || continue
    [[ $n =~ ^($MASK)$ ]] || { echo "$d: no arm of the plan has this name" >&2; return 1; }
    if [ -n "$SEAL" ] && [[ $n == *refrain* ]]; then echo "$N is sealed and refrain is not frozen: $n left out" >&2; continue; fi
    l=${d}lib.fa; [ -e "$l" ] || { echo "no $l" >&2; return 1; }; grep -q '^>' "$l" || l=-          # nothing found is a result, too
    have+="$n "; printf '%s\tmask\t%s\t%s\t%s\t%s\n' "$n" "$d$N.fa.out.gz" "$l" "$d$N.fa.masked.gz" "${d}time.txt"
  done
  for d in "$W/refrain/$N"/*/; do
    n=$(basename "$d"); [ -s "$d/run.tsv" ] && [[ $n != *.part ]] || continue
    ! other_dev "$n" || continue
    [[ $n =~ ^$RUN$ ]] || { echo "$d: no run of the plan has this name" >&2; return 1; }
    [ -z "$SEAL" ] || { echo "$N is sealed and refrain is not frozen: $n left out" >&2; continue; }
    # runs of one arm are joined to their median, so all have to be of the version that refrain.version names
    c=$(column commit "$d/run.tsv"); [ "$n" = "$DEV" ] || [ -z "$c" ] || [ "$c" = "$V" ] || { echo "$d was made by refrain $c, and refrain.version names ${V:-none}" >&2; return 1; }
    l=${d}library.fa; [ -e "$l" ] || { echo "no $l" >&2; return 1; }; grep -q '^>' "$l" || l=-
    have+="$n.own "; printf '%s.own\trefrain\t%s\t%s\t%s\t%s\n' "$n" "$d$N.gff3.gz" "$l" "$d$N.fa.masked.gz" "${d}run.tsv"
  done
  # nothing goes missing without a word: a job that failed looks like one that was never meant
  x="$(for s in $(seeds "$N"); do echo "rm2.s$s"; done | tr '\n' ' ')rm2.s1.clean"; [ -n "$SEAL" ] || x+=" $SET.own $SET.d1.own $SET.d2.own refrain.$SET refrain.$SET.d1 refrain.$SET.d2 refrain.$SET.clean"; [[ $NOREF == *" $N "* || $N == *_null ]] || x="curated $x"
  for n in $x; do [[ $have == *" $n "* ]] || lack+=" $n"; done; [ -z "$lack" ] || echo "$N: arms of the plan that are not there (yet):$lack" >&2
}

# same_arms COLUMN TABLE NAME...: ends the script if a finished table does not hold just these arms. It is not made again, so an arm added later
# would be missing without a word
same_arms() {
  local c=$1 f=$2 d; shift 2
  d=$(comm -3 <(awk -F'\t' -v c="$c" 'NR == 1 {for (i = 1; i <= NF; i++) if ($i == c) k = i; next} $k != "truth" {print $k}' "$f" | sort -u) <(printf '%s\n' "$@" | sort -u) | tr -d '\t' | tr '\n' ' ')
  [ -z "$d" ] || { echo "$f is finished, but not with the arms of now; it differs in: ${d}- Give another TAG, the same to gene_scores.sh and score.sh" >&2; exit 1; }; }
# finished FOLDER: ends the script, well if it is finished with the arms of now
finished() {
  local a; [ -s "$1/done" ] || return 0; a=$(list_arms | awk -F'\t' 'NR > 1 {print $1}'); same_arms arm "$1/arms.tsv" $a; echo "$1 is finished already"; exit 0; }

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
