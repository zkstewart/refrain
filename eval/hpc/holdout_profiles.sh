#!/usr/bin/env bash
# holdout_profiles.sh sources THREADS          fetch and prepare the public sources of the built-in profiles, once
# holdout_profiles.sh ORDER|none|GENOME THREADS   build the profiles again without that order of species (NCBI taxonomy)
# For a genome of genomes.tsv its order is looked up in orders.tsv. Result: $W/profiles/ORDER/profiles.hmm.gz with
# profiles.hmm.gz.tsv, for `refrain --profiles`. "none" leaves nothing out: it shows what building again changes by
# itself, because the set shipped was made in several sittings. All steps of assets/PROFILES.md run with
# the scripts of the repository, on sources from which holdout_sources.py has taken the order beforehand, so that it has no
# part in the choice of profiles either. Pfam families stay as they are. Wants host_proteins.sh and
# `refrain.sh build` first.
set -euo pipefail
G=$1; T=$2; . "$W/code/env.sh"; P=$W/tools/proteins; A=$W/profiles; S=$A/src; B=$W/tools/mamba/envs/score/bin; export PATH=$B:$PATH THREADS=$T LC_ALL=C
V=$(awk '!/^#/ && NF {print $1; exit}' "$W/code/refrain.version"); X=$W/tools/refrain-$V; E=$X.src/eval
[ -x "$X/protein" ] && [ -s "$P/host.fa" ] || { echo "run 'refrain.sh build' and host_proteins.sh first" >&2; exit 1; }
py() { "$B/python3" "$@"; }
get() { # URL MD5 FILE
  [ ! -s "$S/$3" ] || return 0
  # a broken download goes on where it stopped
  for k in 1 2 3 4 5; do ! curl -sSfL -C - -A genome-benchmark -o "$S/$3.part" "$1" || break; sleep 20; done
  echo "$2  $S/$3.part" | md5sum -c - || { rm -f "$S/$3.part"; exit 1; }; mv "$S/$3.part" "$S/$3"; }

if [ "$G" = sources ]; then
  alone "$S"; [ ! -e "$S/ready" ] || { echo "the sources are ready already"; exit 0; }; mkdir -p "$S"
  get https://www.dfam.org/releases/Dfam_4.0/families/Dfam-curated_only-1.embl.gz bdb4c9d69c9f287c32c1a219d75c5c12 dfam.embl.gz
  get https://www.dfam.org/repbase_archive/RepBase31.11/RepBase31.11.fasta.tar.gz 457420e35b6de340ccaa6e6488f3644e repbase.tar.gz
  get http://ftp.ebi.ac.uk/pub/databases/Pfam/releases/Pfam38.0/Pfam-A.hmm.gz a7a33bf0ba5e17a0aea4cf9841cf45d1 pfam.hmm.gz
  # RepeatPeps comes from host_proteins.sh; the Citrus library (doi:10.57745/ZVYEBU) has to be put into $W/upload
  cp "$P/RepeatPeps.lib" "$S/RepeatPeps.lib"
  [ -s "$S/citrus.fa" ] || cp "$W/upload/Citrus_repeatedSequences_library_v1.fasta" "$S/citrus.fa"; echo "5db80589dd2e1fec0bc2914ebed4b444  $S/citrus.fa" | md5sum -c -
  if [ ! -d "$S/repbase" ]; then rm -rf "$S/rb"; mkdir "$S/rb"; tar xzf "$S/repbase.tar.gz" -C "$S/rb" --strip-components 1; rm -rf "$S/rb/appendix"; mv "$S/rb" "$S/repbase"; fi
  py "$E/dfam_fasta.py" "$S/dfam.embl.gz" "$S/dfam.fa" "$S/dfam.tsv"
  cut -f1 "$E/pfam_te.tsv" > "$S/te.names"; cat "$S/te.names" "$E/pfam_host.txt" > "$S/pfam.names"
  py "$E/extract_hmm.py" <(gunzip -c "$S/pfam.hmm.gz") "$S/pfam.names" "$S/pfam_all.hmm"; py "$E/extract_hmm.py" "$S/pfam_all.hmm" "$S/te.names" "$S/pfam_te.hmm"
  [ "$(grep -c ^NAME "$S/pfam_all.hmm")" = "$(sort -u "$S/pfam.names" | wc -l)" ] || { echo "Pfam families are missing" >&2; exit 1; }
  # genes of plants and of the fly, against which new profiles are tested as DNA; those that RepeatPeps knows are transposons
  R=https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF
  get $R/034/140/825/GCF_034140825.1_ASM3414082v1/GCF_034140825.1_ASM3414082v1_cds_from_genomic.fna.gz 05c840a159baa58b08f593d81dc7df65 cds.Poales.fna.gz
  get $R/022/201/045/GCF_022201045.2_DVS_A1.0/GCF_022201045.2_DVS_A1.0_cds_from_genomic.fna.gz 83e0606bb8e71115bdc8c0b612178c3d cds.Sapindales.fna.gz
  get $R/000/001/215/GCF_000001215.4_Release_6_plus_ISO1_MT/GCF_000001215.4_Release_6_plus_ISO1_MT_cds_from_genomic.fna.gz c3ea3177b4f55f92fa0fd0f6a89468ce cds.Diptera.fna.gz
  makeblastdb -in "$S/RepeatPeps.lib" -dbtype prot -out "$S/te" > /dev/null
  for o in Poales Sapindales Diptera; do
    [ ! -s "$S/genes.$o.fa" ] || continue
    py "$W/code/holdout_sources.py" cds "$S/$o.fa" "$S/$o.faa" "$S/cds.$o.fna.gz"
    blastp -query "$S/$o.faa" -db "$S/te" -evalue 1e-5 -max_target_seqs 5 -outfmt "6 std" -num_threads "$T" | cut -f1 | sort -u > "$S/$o.te"
    awk 'NR == FNR {x[">" $1]; next} /^>/ {k = !($1 in x)} k' "$S/$o.te" "$S/$o.fa" > "$S/genes.$o.fa.part"; mv "$S/genes.$o.fa.part" "$S/genes.$o.fa"; echo "$o: $(grep -c '>' "$S/genes.$o.fa") genes, $(wc -l < "$S/$o.te") transposons left out"
  done
  (cd "$S"; md5sum ./*.gz ./*.fa RepeatPeps.lib > MD5); touch "$S/ready"; note "sources are ready"; exit 0
fi

[ -e "$S/ready" ] || { echo "run 'holdout_profiles.sh sources' first" >&2; exit 1; }
O=$(awk -F'\t' -v k="$G" '$1 == k {print $2}' "$W/code/orders.tsv"); O=${O:-$G}; D=$A/$O; alone "$D"        # several genomes share an order
if [ -s "$D/profiles.hmm.gz" ]; then
  [ "$(word "$D/version")" = "$V" ] || { echo "$D was made by another version of refrain: move it away and build it again" >&2; exit 1; }
  echo "$D is finished already"; exit 0
fi
[ ! -d "$D.part" ] || [ "$(word "$D.part/started_by")" = "$V" ] || rm -rf "$D.part"
mkdir -p "$D.part/in"; cd "$D.part"; echo "$V" > started_by; note "profiles without $O, $T threads"
todo() { [ ! -e "ok.$1" ] || return 1; note "$1"; }        # a run that was cut off goes on where it stopped
if todo sources; then
  py "$W/code/holdout_sources.py" filter "$S" "$P/tax" "$O" in; cat in/counts.tsv
  if [ "$O" = none ]; then cp "$P/host.fa" in/host.fa; else py "$W/code/host_proteins.py" "$P/tax" "$P/host.fa" - no-order "$O" > in/host.fa; fi
  for o in Poales Sapindales Diptera; do [ $o = "$O" ] || cat "$S/genes.$o.fa"; done > in/genes.fa
  py "$E/te_dna.py" te_dna.fa in/dfam.fa in/repbase; py "$E/te_proteins.py" te.fa 0 in/RepeatPeps.lib in/dfam.fa in/repbase > te.log; touch ok.sources
fi
if todo first_set; then
  rm -rf first; py "$E/build_profiles.py" in/dfam.fa in/citrus.fa in/citrus_class.tsv "$S/pfam_te.hmm" first > first.log; touch ok.first_set
fi
if todo scouts; then
  mkdir -p a0; py "$E/pack_profiles.py" "$S/pfam_all.hmm" "$E/pfam_te.tsv" "$E/pfam_host.txt" first/final.hmm first/final.tsv a0; mv a0/profiles.hmm.gz a0/p.hmm.gz
  awk -F'\t' -v OFS='\t' '{print $1, $2, $3, NR == 1 ? "use" : "scout", $4}' a0/profiles.tsv > a0/p.hmm.gz.tsv
  "$X/protein" te_dna.fa raw 1e-5 a0/p.hmm.gz 1e6 | grep -v '^#' > a0/raw.tsv
  py "$E/choose_scouts.py" a0/raw.tsv a0/profiles.tsv a0/p.hmm.gz; cp a0/profiles.tsv a0/p.hmm.gz.tsv; rm a0/raw.tsv; touch ok.scouts
fi
# second set in two rounds: from a sample of all proteins, then from those of RepeatPeps. The numbers of states are
# those of the set shipped.
round() { # BEFORE AFTER STATES [curated]
  todo "second_set_$2" || return 0; rm -rf $2 x$2; mkdir $2; gunzip -c $1/p.hmm.gz > $2/before.hmm
  py "$E/extend_profiles.py" te.fa $2/before.hmm $1/p.hmm.gz.tsv in/host.fa x$2 "$T" 300000 ${4:-} > x$2.log
  py "$E/add_profiles.py" $1/p.hmm.gz $1/p.hmm.gz.tsv x$2/pool.hmm x$2/pool.tsv $2/with.hmm.gz $2/with.hmm.gz.tsv
  "$X/protein" te_dna.fa raw 1e-5 $2/with.hmm.gz 1e6 | grep -v '^#' > $2/raw.tsv
  "$X/protein" in/genes.fa raw 1e-3 $2/with.hmm.gz | grep -v '^#' > $2/genes.tsv
  "$X/protein" in/genes.fa seqs 1e-3 $1/p.hmm.gz | awk -F'\t' '$1 == "#class" && $4 != "-" && $4 != "host" && $4 != "Unknown" {print $2}' > $2/called.txt
  py "$E/judge_profiles.py" $2/raw.tsv $2/with.hmm.gz.tsv $2/with.hmm.gz x$2/pool.tsv $2/new.tsv $3 $2/genes.tsv $2/called.txt | tee $2/judge.log
  py "$E/add_profiles.py" $1/p.hmm.gz $1/p.hmm.gz.tsv x$2/pool.hmm $2/new.tsv $2/p.hmm.gz $2/p.hmm.gz.tsv; touch ok.second_set_$2
}
round a0 a1 34000; round a1 a2 17000 curated
# third set: enzymes of groups that Dfam hardly knows
if todo third_set; then
  rm -rf a3 third; mkdir a3; gunzip -c a2/p.hmm.gz > a3/before.hmm
  py "$E/build_profiles.py" in/dfam.fa in/repbase a2/p.hmm.gz.tsv "$S/pfam_te.hmm" third core a3/before.hmm > third.log
  py "$E/add_profiles.py" a2/p.hmm.gz a2/p.hmm.gz.tsv third/final.hmm third/final.tsv a3/p.hmm.gz a3/p.hmm.gz.tsv; touch ok.third_set
fi
# what each profile was made of: profile, sequence
{ for f in {first,third}/work/final/*/[0-9]*.hmm; do n=$(sed -n 's/^NAME *//p' "$f"); f=${f%.hmm}; [ -e "$f.afa" ] && f=$f.afa || f=$f.fa; sed -n "s/^>/$n\t/p" "$f"; done
  cat a1/new.tsv a2/new.tsv | cut -f1 | awk -F'\t' 'NR == FNR {x[$1]; next} $1 in x {n = split($6, v, " "); for (i = 1; i <= n; i++) print $1 "\t" v[i]}' - xa1/cand.tsv xa2/cand.tsv; } > members.tsv
# nothing of what was left out may be among them; the table shows where the sequences of each profile come from
py "$W/code/trace_profiles.py" table "$P/tax" in/dfam.fa te.fa members.tsv a3/p.hmm.gz.tsv sequences.tsv $([ "$O" = none ] || echo "$O")
n=$(($(wc -l < a3/p.hmm.gz.tsv) - 1)); [ "$n" -gt 700 ] || { echo "only $n profiles" >&2; exit 1; }
mv a3/p.hmm.gz.tsv profiles.hmm.gz.tsv; mv in/left_out.tsv in/counts.tsv .; cat a1/judge.log a2/judge.log > judge.log; gzip -nf left_out.tsv members.tsv
echo "$V" > version; mv a3/p.hmm.gz profiles.hmm.gz; rm -rf ok.* started_by in first third a0 a1 a2 a3 xa1 xa2 te.fa te_dna.fa; rm -rf "$D"; mv "$D.part" "$D"; note "$n profiles without $O"
