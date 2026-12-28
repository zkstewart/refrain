#!/usr/bin/env bash
# host_proteins.sh THREADS: proteins of ordinary genes, for clean_library.sh and holdout_profiles.sh, in
# $W/tools/proteins/host.fa: Swiss-Prot of eukaryotes without what BLASTP finds among transposon proteins
# (E 1e-5, as in the protocol for MAKER repeat libraries). Swiss-Prot rather than predicted proteins, because
# those are full of transposons. Also fetches the NCBI taxonomy and ProtExcluder.
set -euo pipefail
T=$1; . "$W/code/env.sh"; P=$W/tools/proteins; B=$W/tools/mamba/envs/score/bin; mkdir -p "$P/tax"; cd "$P"
get() { # URL MD5 FILE
  [ -s "$3" ] || { curl -sSfL --retry 3 -A genome-benchmark -o "$3.part" "$1"; echo "$2  $3.part" | md5sum -c - || { echo "$1 has changed: note the new release and its md5 in this script, once for all runs" >&2; exit 1; }; mv "$3.part" "$3"; }; }
get https://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/complete/uniprot_sprot.fasta.gz 1be1a2a9a44d67f799bac78caa005a10 sprot.fasta.gz   # release 2026_04
get https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/taxdump_archive/taxdmp_2026-12-01.zip d30b6c125dc9af76cd75830497e0736c taxdmp.zip
[ -s tax/names.dmp ] || { "$B/python3" -c "import sys, zipfile; z = zipfile.ZipFile(sys.argv[1]); [z.extract(n, 'tax.part') for n in ('nodes.dmp', 'merged.dmp', 'names.dmp')]" taxdmp.zip; rm -rf tax; mv tax.part tax; }
# the copy for conda by NBIS: ProtExcluder 1.2 without paths written into it
X=7f913d70141144ceecc608962aed437fbb08381b
[ -e ProtExcluder ] || { rm -rf ProtExcluder.part; mkdir ProtExcluder.part; curl -sSfL --retry 3 https://github.com/NBISweden/ProtExcluder/archive/$X.tar.gz | tar xz -C ProtExcluder.part --strip-components 1; mv ProtExcluder.part ProtExcluder; }
[ ! -s host.fa ] || { echo "host.fa is there already"; exit 0; }
# the transposon proteins that RepeatClassifier uses, too, in a fixed order
te famdb.py repeat_peps | awk '/^>/ {if (h) print h "\t" s; h = $0; s = ""; next} {s = s $0} END {print h "\t" s}' | LC_ALL=C sort | tr '\t' '\n' > RepeatPeps.lib
echo "48e3e1ff1013356f3d5ec84987f9d314  RepeatPeps.lib" | md5sum -c -
"$B/python3" "$W/code/host_proteins.py" tax sprot.fasta.gz eukaryotes > euk.fa
"$B/makeblastdb" -in RepeatPeps.lib -dbtype prot -out te > /dev/null
note "blastp of $(grep -c '>' euk.fa) proteins, $T threads"
"$B/blastp" -query euk.fa -db te -evalue 1e-5 -max_target_seqs 5 -outfmt "6 std" -num_threads "$T" > te.m8.part; mv te.m8.part te.m8
"$B/python3" "$W/code/host_proteins.py" tax euk.fa te.m8 > host.fa.part; mv host.fa.part host.fa; rm te.p*; note finished
