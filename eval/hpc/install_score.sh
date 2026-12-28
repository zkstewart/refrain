#!/usr/bin/env bash
# install_score.sh THREADS: what score.sh needs beside the environments tetools and score (install.sh). Fixed versions, checked by checksum.
set -euo pipefail
T=$1; . "$W/code/env.sh"; cd "$W/tools"; B=$W/tools/mamba/envs/score/bin
get() { # URL SHA256 FILE
  [ -s "$3" ] || { mkdir -p "$(dirname "$3")"; curl -sSfL --retry 3 -A genome-benchmark -o "$3.part" "$1"; echo "$2  $3.part" | sha256sum -c - || { echo "$1 has changed" >&2; exit 1; }; mv "$3.part" "$3"; }; }
# in an environment of its own: score stays as it is for the jobs that use it, and its libraries need not fit
[ -x "$B/diamond" ] || { [ -x mamba/envs/diamond/bin/diamond ] || { rm -rf mamba/envs/diamond; micromamba create -y -q -n diamond --override-channels -c conda-forge -c bioconda diamond=2.2.8; }; ln -s ../../diamond/bin/diamond "$B/diamond"; }
[ -x "$B/trf" ] || ln -s ../../tetools/bin/trf "$B/trf"
# script of the RepeatModeler2 paper: no licence is given, so it is fetched, not copied into the repository
get https://raw.githubusercontent.com/jmf422/TE_annotation/4e58b9c453676cfa167ec994a67baf5e2fd1884a/get_family_summary_paper.sh 6af497c3690ff2ae438fa6ff497b65ab64bc891e86cfea893f60cdd14723e629 rm2paper/get_family_summary_paper.sh
# transposon protein profiles that neither tool uses, as distributed with TEsorter 1.5.1
U=https://raw.githubusercontent.com/zhangrengang/TEsorter/6c14898a1a7a4b49e1adfd76c4d8f5f60f741f7a/TEsorter/database; D=evidence/src
get $U/REXdb_protein_database_viridiplantae_v4.0_plus_metazoa_v3.1.hmm 9c7f8f6e176ae98888a08883a39e08d2d50016e498cb800321c450fa0cda61a5 $D/REXdb_protein_database_viridiplantae_v4.0_plus_metazoa_v3.1.hmm
get $U/GyDB2.hmm 44c19148b3ab08713a5b32099b6478455eeb2ef5abafa9cfbdade225fb27e677 $D/GyDB2.hmm
get $U/Yuan_and_Wessler.PNAS.TIR.hmm 6cda46f353e056682b2d73821169a241421f8c7e9e68352bb1824c8351cd38e2 $D/Yuan_and_Wessler.PNAS.TIR.hmm
get $U/Kapitonov_et_al.GENE.LINE.hmm 3ffca005dc1bf774f351630a6b4a193c93af29e7ae2ddbf8ad4fcffb7790a475 $D/Kapitonov_et_al.GENE.LINE.hmm
# Swiss-Prot 2026_04, the file that host_proteins.sh fetches, too
[ -s $D/uniprot_sprot.fasta.gz ] || [ ! -s proteins/sprot.fasta.gz ] || cp proteins/sprot.fasta.gz $D/uniprot_sprot.fasta.gz
get https://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/complete/uniprot_sprot.fasta.gz ee99d69f61547d4730fb5e3f71fa574447fbf51f7e841704a3b0f18b98321ac5 $D/uniprot_sprot.fasta.gz
PATH=$B:$PATH python3 "$W/code/evidence.py" $D evidence "$T"
[ -s evidence/host.dmnd ] || "$B/diamond" makedb --in evidence/host.fa -d evidence/host --quiet
for x in diamond trf blastn hmmsearch cd-hit-est bedtools python3; do [ -x "$B/$x" ] || { echo "$x is missing" >&2; exit 1; }; done
"$B/diamond" version; grep -c ^NAME evidence/te.hmm; grep -c '>' evidence/host.fa; note "ready for score.sh"
