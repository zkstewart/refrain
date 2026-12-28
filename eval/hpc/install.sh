#!/usr/bin/env bash
# install.sh THREADS: programs of the benchmark in $W/tools, versions fixed
set -euo pipefail
. "$W/code/env.sh"; cd "$W/tools"
[ -x bin/micromamba ] || curl -sSfL https://micro.mamba.pm/api/micromamba/linux-64/latest | tar -xj bin/micromamba
[ -d mamba/envs/tetools ] || micromamba create -y -q -n tetools --override-channels -c conda-forge -c bioconda python=3.10 repeatmodeler=2.0.9 repeatmasker=4.2.6 \
  ltr_retriever=2.9.0 repeatafterme=0.0.7 genometools-genometools=1.6.4 ninja-nj=1.00 famdb=3.0.0 repeatscout=1.0.7 recon=1.10 cd-hit=4.8.1 trf=4.09.1 h5py pandas
micromamba list -n tetools > tetools.versions
# curated Dfam only: the other part holds families that RepeatModeler made from the very genomes tested here
L=$(ls -d mamba/envs/tetools/share/famdb-*)/Libraries/famdb; mkdir -p "$L"
for x in "dfam40.0 bd36979e0500e4fce5e11f4c18ffc09ecb4511626b1028fb6da7bb005cc3fbb3" "dfam40.curated.consensus.0 6d7452452a561e8609af3c71bc2519dcfde7bbaf504da5775df509819ede0a01"; do
  set -- $x; [ -s "$L/$1.h5" ] || { curl -sSfL "https://www.dfam.org/releases/Dfam_4.0/families/FamDB/$1.h5.gz" -o "$1.h5.gz"; echo "$2  $1.h5.gz" | sha256sum -c; gunzip -c "$1.h5.gz" > "$L/$1.h5.part"; mv "$L/$1.h5.part" "$L/$1.h5"; rm "$1.h5.gz"; }
done
te famdb.py info | grep -E 'Version|Total consensus'; te rmblastn -version | head -1
te RepeatModeler -version || true; te RepeatMasker -v
# the classifier builds its reference once; jobs that start together would race for it
rm -rf "$W/tmp/cls"; mkdir -p "$W/tmp/cls"; cd "$W/tmp/cls"
te famdb.py families -f fasta_name -a -d -c --include-class-in-name 'Drosophila melanogaster' > all.fa; grep -c '>' all.fa
awk '/^>/{n++} n<=20' all.fa | sed 's/#.*//' > small.fa; te RepeatClassifier -consensi small.fa -threads 4 | tee cls.log; grep '>' small.fa.classified | head -20
# is the masking right, too?
te RepeatMasker -lib all.fa -pa 1 -no_is -xsmall -dir mask small.fa > mask.log 2>&1; head -8 mask/small.fa.out
note "RepeatModeler and RepeatMasker are ready"
