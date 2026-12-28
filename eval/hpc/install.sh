#!/usr/bin/env bash
# install.sh THREADS: programs of the benchmark in $W/tools, versions fixed: "tetools" runs RepeatModeler and RepeatMasker, "score"
# is for everything around them (install_score.sh adds what is not a package). An environment that is there is left alone.
set -euo pipefail
T=$1; . "$W/code/env.sh"; cd "$W/tools"
[ -x bin/micromamba ] || curl -sSfL https://micro.mamba.pm/api/micromamba/linux-64/2.10.0 | tar -xj bin/micromamba
# one that was cut off has no history yet. It is not deleted here, because jobs may be using it
env_ready() { [ -e "mamba/envs/$1" ] || return 1; [ -s "mamba/envs/$1/conda-meta/history" ] || { echo "the environment $1 is not complete; delete $W/tools/mamba/envs/$1" >&2; exit 1; }; }
env_ready tetools || micromamba create -y -q -n tetools --override-channels -c conda-forge -c bioconda python=3.10 repeatmodeler=2.0.9 repeatmasker=4.2.6 \
  ltr_retriever=2.9.0 repeatafterme=0.0.7 genometools-genometools=1.6.4 ninja-nj=1.00 famdb=3.0.0 repeatscout=1.0.7 recon=1.10 cd-hit=4.8.1 trf=4.09.1 mafft=7.526 h5py pandas
env_ready score || micromamba create -y -q -n score --override-channels -c conda-forge -c bioconda python=3.12.16 numpy=2.5.5 scipy=1.18.1 pandas=3.1.2 \
  mmseqs2=20.ae60e hmmer=3.4 blast=2.17.0 samtools=1.25 bedtools=2.31.1 seqkit=2.14.0 gffread=0.12.9 gffcompare=0.12.10 compleasm=0.2.10 cd-hit=4.8.1 mafft=7.526 miniprot=0.18
for x in tetools score; do micromamba list -n $x > $x.versions; done
for x in python3 perl mmseqs hmmsearch hmmbuild esl-sfetch blastx blastp makeblastdb samtools bedtools seqkit gffread gffcompare compleasm cd-hit cd-hit-est mafft miniprot; do
  [ -x "mamba/envs/score/bin/$x" ] || { echo "$x is missing in the environment score" >&2; exit 1; }; done
mamba/envs/score/bin/python3 -c 'import numpy, scipy, pandas; print("numpy", numpy.__version__, "scipy", scipy.__version__, "pandas", pandas.__version__)'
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
awk '/^>/{n++} n<=20' all.fa | sed 's/#.*//' > small.fa; te RepeatClassifier -consensi small.fa -threads "$T" | tee cls.log; grep '>' small.fa.classified | head -20
# is the masking right, too?
te RepeatMasker -lib all.fa -pa 1 -no_is -xsmall -dir mask small.fa > mask.log 2>&1; head -8 mask/small.fa.out
note "RepeatModeler and RepeatMasker are ready"
