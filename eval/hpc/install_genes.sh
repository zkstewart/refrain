#!/usr/bin/env bash
# install_genes.sh THREADS: programs and protein sets for gene_groups.py, predict.sh and score_genes.py, versions and checksums fixed,
# in $W/tools and $W/genes/db. About 60 GB while it runs, 15 GB afterwards. Needs the environment "score" of the benchmark (hmmsearch, mmseqs,
# miniprot, gffcompare, dustmasker, numpy).
set -euo pipefail
T=$1; . "$W/code/env.sh"; D=$W/genes/db; mkdir -p "$D/src"; cd "$D"
get() { # URL FILE MD5
  [ ! -s "$2" ] || { echo "$3  $2" | md5sum -c --quiet && return 0; rm -f "$2"; }
  local k; for k in 1 2 3 4 5 6; do curl -sSfL --connect-timeout 60 --retry 3 -C - -A genome-benchmark -o "$2.part" "$1" && break; [ $k != 6 ] || { echo "cannot fetch $1" >&2; return 1; }; sleep 60; done
  echo "$3  $2.part" | md5sum -c --quiet || { rm -f "$2.part"; echo "$1 is not the file it was" >&2; return 1; }; mv "$2.part" "$2"
}
# AUGUSTUS with the parameters of its species; TRF is not in "score"
[ -x "$W/tools/mamba/envs/predict/bin/augustus" ] || { rm -rf "$W/tools/mamba/envs/predict"; micromamba create -y -q -n predict --override-channels -c conda-forge -c bioconda augustus=3.5.0 python=3.10; }
[ -e "$W/tools/mamba/envs/score/bin/trf" ] || ln -sfn ../../tetools/bin/trf "$W/tools/mamba/envs/score/bin/trf"
micromamba list -n predict > "$W/tools/predict.versions"; export PATH=$W/tools/mamba/envs/score/bin:$PATH
for x in hmmsearch mmseqs miniprot gffcompare dustmasker trf; do command -v $x > /dev/null || { echo "$x is missing in the environment score" >&2; exit 1; }; done
# transposon profiles of TEsorter 1.5.1; none of them is in refrain
U=https://raw.githubusercontent.com/zhangrengang/TEsorter/6c14898a1a7a4b49e1adfd76c4d8f5f60f741f7a/TEsorter/database; f=()
for x in REXdb_protein_database_viridiplantae_v4.0_plus_metazoa_v3.1:9b71ad920eda96e0e249de03790639b8 REXdb_v3_TIR:464be9fe70093713029913161053a1bd Kapitonov_et_al.GENE.LINE:2778f3582b4a80055ae71fceef34af42 \
  Yuan_and_Wessler.PNAS.TIR:537d4c4c4b896e86ea85bbe2447ccae3 GyDB2:5d13183869e976a0803a3b65ef14d587; do get "$U/${x%:*}.hmm" "src/${x%:*}.hmm" "${x#*:}"; f+=("src/${x%:*}.hmm"); done
[ -s te.hmm ] && [ -s weak.hmm ] || python3 -I "$W/code/gene_db.py" te te.hmm "${f[@]}"
# names of the tree of life, as of 1 December 2026
if [ ! -s tax/rankedlineage.dmp ]; then
  mkdir -p tax; curl -sSfL --retry 5 -A genome-benchmark -o tax/t.zip https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/taxdump_archive/new_taxdump_2026-12-01.zip; echo "964289d9a54d9066d420ddae5f1e0536  tax/t.zip" | md5sum -c
  python3 -I -c 'import sys, zipfile; z = zipfile.ZipFile(sys.argv[1]); [z.extract(x, "tax") for x in ("merged.dmp", "rankedlineage.dmp")]' tax/t.zip; rm tax/t.zip
fi
[ -s lineage.tsv ] || python3 -I "$W/code/gene_db.py" lineage tax lineage.tsv
# Swiss-Prot 2026_04; when it is no longer the current release, it lies among the previous ones
if [ ! -s sprot.core.tsv ]; then
  S=https://ftp.uniprot.org/pub/databases/uniprot; m=1be1a2a9a44d67f799bac78caa005a10
  get $S/current_release/knowledgebase/complete/uniprot_sprot.fasta.gz src/sprot.gz $m || {
    curl -sSfL --retry 5 -A genome-benchmark $S/previous_releases/release-2026_04/knowledgebase/uniprot_sprot-only2026_04.tar.gz | tar -xzO --wildcards '*uniprot_sprot.fasta.gz' > src/sprot.gz; echo "$m  src/sprot.gz" | md5sum -c; }
  python3 -I "$W/code/gene_db.py" swissprot src/sprot.gz tax sprot.fa; python3 -I "$W/code/gene_db.py" core sprot.fa te.hmm sprot.core.tsv "$T"
fi
# relatives: OrthoDB 12 in the parts made for BRAKER, one species per genus, 200 species spread over the tree
while read -r p m; do
  [ ! -s "$p.fa" ] || continue
  get "https://bioinf.uni-greifswald.de/bioinf/partitioned_odb12/$p.fa.gz" "src/$p.fa.gz" "$m"
  python3 -I "$W/code/gene_db.py" relatives "src/$p.fa.gz" tax "$p.fa.new" 200; python3 -I "$W/code/gene_db.py" core "$p.fa.new" te.hmm "$p.fa.core.tsv" "$T"
  mv "$p.fa.new.tsv" "$p.fa.tsv"; mv "$p.fa.new" "$p.fa"; rm "src/$p.fa.gz"
done <<'L'
Alveolata 96eb7cbce73db770c0c6b071b4b790a4
Arthropoda 02c9a5cc4efb9d4d5957f6bd2017a03a
Fungi df3a892610c115dc1459bea6666809fc
Metazoa b594d3044921ede2680eb65526dae662
Vertebrata f91cbc7da91ce64c3c3278357e41e836
Viridiplantae 34c1f027a1a7b10f225b69fbd5500587
L
# single-copy genes of BUSCO, OrthoDB 12; last, because this server is away at times and nothing above needs it
while read -r l d m; do
  [ ! -s "$l/scores_cutoff" ] || continue
  get "https://busco-data.ezlab.org/v5/data/lineages/$l.$d.tar.gz" "src/$l.tar.gz" "$m"; tar -xzf "src/$l.tar.gz" "$l/hmms" "$l/scores_cutoff" "$l/dataset.cfg"; rm "src/$l.tar.gz"
done <<'L'
aconoidasida_odb12 2026-05-22 0307af9f85d8846b8265d80ece0c27d4
actinopterygii_odb12 2026-05-22 e9a20048fc0a3f56a76e10d8318e5c48
aves_odb12 2026-05-22 2109bf77599c8f7f605b5ca12e17752b
basidiomycota_odb12 2026-05-22 65948fa4f0313d1dcf615cc769b326d8
brassicales_odb12 2026-05-22 a314080cb75bd4173a7385c44f5fad40
cnidaria_odb12 2026-05-22 3736ef063954b33ff164170b164d8ebb
diptera_odb12 2026-06-16 12337432dac0207c06edbf7106c95e98
dothideomycetes_odb12 2026-05-22 7a32630b6e551e9947c7056f1a5d1c79
eudicotyledons_odb12 2026-05-22 da499f3776e9c3634ee78c2c64040315
fabales_odb12 2026-05-22 4e1a0adb66c3e2bd131a108cbee8e8c9
leotiomycetes_odb12 2026-05-22 8957a5279b9b7d9e71afdff4c9f1188d
mammalia_odb12 2026-05-22 080eaccde0ab9beee3b7890073dfae12
mollusca_odb12 2026-05-22 883488eda6dc2db218547739908da744
nematoda_odb12 2026-05-22 5bd3ef38f87c4c25618aa45361145bca
poales_odb12 2026-05-22 e01edfe5b0d702f4f7be94b590d0ab97
saccharomycetes_odb12 2026-05-22 c38b86260df74235ea1a8f6e00266a7e
tetrapoda_odb12 2026-05-22 d664e05b4b99153b18f8ad8b2916e1e7
L
ls -la; du -sh .; note "the gene side is ready"
