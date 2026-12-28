#!/usr/bin/env bash
# simulate.sh STEP [ARG...]: simulated genomes with a known truth, made with other people's programs.
#   install                 the programs, versions fixed, in $W/tools and $W/sim/src
#   source KEY              fetch a source genome and measure what a simulated genome takes from it
#   genome STYLE REP        one simulated genome: background, host genes, families, copies, insertion, truth, checks
#   null STYLE REP          the same background and genes with no transposon at all, for false positives
#   tegs STYLE REP          the same families planted by TEgenomeSimulator, which ages them its own way, as a check on
#                           whether a result depends on the simulator. No host genes: that program moves what is already
#                           in the sequence and does not say by how much, so their coordinates could not be followed.
#   novelty                 how far the families are from every published library, and whether their proteins are still
#                           recognisable: the fairness check of measure 3
#   all                     every genome of the table below
# MB, GENS, THREADS and TRAIN_MB override the table, for trying things out on something smaller.
# Genomes land in $W/genomes/KEY/KEY.fa with the truth beside them, so rm2.sh, mask.sh and the scoring need no change.
# Nothing here reads any output of refrain or of RepeatModeler.
# Jobs may run side by side, two replicates of one style as well: what they share (source genomes, databases of proteins, the
# background and genes of a genome and of its twin without transposons) is made by the first one while the others wait.
set -euo pipefail
. "$W/code/env.sh"
S=$W/sim; C=$W/code; export TMPDIR=${TMPDIR:-$W/tmp}
# style -> source genome, Mb of the simulated genome, percent of it in gene bodies, percent in whole and in fragmented
# transposons at the start, insertion and deletion rate per bp per generation of the later steps, and their generations.
# The background also holds about 1 % simple repeats, which rusted-garlic takes from the real genome's tandem repeats;
# they are not in the truth of the transposons but in t.arrays.bed, which the scoring leaves out on both sides.
#        style    source  Mb   genes intact frag  ins,del        generations
STYLES="compact  dpul    100  20    8      9     1e-9,1e-9      20000
plant    sltu    200  12    26     24    2e-9,2e-9      20000
mammal   btau    250  11    20     22    1e-9,1e-9      20000"
# source genomes: species that no genome of the benchmark belongs to, so no library of the tested tools comes from them
#      key   genome                                                        genes  proteins  repeats (RepeatMasker at NCBI, for the ages)
SOURCE="dpul https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/021/134/715/GCF_021134715.1_ASM2113471v1/GCF_021134715.1_ASM2113471v1 - Daphnia pulex
sltu https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/036/512/215/GCF_036512215.1_SLM_r2.1/GCF_036512215.1_SLM_r2.1 - Solanum lycopersicum
btau https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/002/263/795/GCF_002263795.1_ARS-UCD1.2/GCF_002263795.1_ARS-UCD1.2 rm Bos taurus"
# TEgenomeSimulator by commit: its tag v1.0.0 is a year older than the code that was tested, and a branch has the same name
PRINTE_REF=v1.0.4; TEGS_REF=196a8206380dcba1e8bf9627d30653d76ed5e8ee; GARLIC_REF=0.3.1
TRAIN_MB=${TRAIN_MB:-200}                       # how much of a source genome the background model is trained on
style() { echo "$STYLES" | awk -v s="$1" '$1==s{print; f=1} END{if(!f) exit 1}'; }
# held NAME COMMAND...: one job at a time on what several share; a second one waits and then finds it finished
held() { local l=$S/locks/$1; shift; mkdir -p "$S/locks"; (flock 9; "$@") 9> "$l"; }
# a clean environment: the scripts must not see a python library of the benchmark's other environments
sim() { env -i "HOME=$HOME" "TMPDIR=$TMPDIR" LANG=C LC_ALL=C "PATH=$S/env/bin:/usr/bin:/bin" PYTHONPATH= python3 -I "$@"; }
# the same for a program that has to find its own package: -I would drop PYTHONPATH
simp() { env -i "HOME=$HOME" "TMPDIR=$TMPDIR" LANG=C LC_ALL=C "PATH=$S/env/bin:/usr/bin:/bin" "PYTHONPATH=$1" python3 -s "${@:2}"; }

install() {
  mkdir -p "$S/src" "$S/dl" "$W/tools"; cd "$S"
  [ -x "$W/tools/bin/micromamba" ] || { cd "$W/tools"; curl -sSfL https://micro.mamba.pm/api/micromamba/linux-64/latest | tar -xj bin/micromamba; cd "$S"; }
  [ -d env ] || micromamba create -y -q -p "$S/env" --override-channels -c conda-forge -c bioconda \
    python=3.11 biopython=1.85 numpy=2.2.6 pandas=2.2.3 scipy=1.15.2 matplotlib-base=3.10.3 seaborn-base=0.13.2 \
    scikit-learn=1.6.1 pysam=0.23.3 pyyaml=6.0.2 iqtree=3.1.4 blast=2.17.0 trf=4.09.1 diamond=2.1.11 samtools=1.22 \
    cxx-compiler=2.0.0 rust=1.88.0            # the compiler builds PrinTE's ltr_mutator on its first run
  micromamba list -p "$S/env" > env.versions
  for x in "PrinTE https://github.com/cwb14/PrinTE $PRINTE_REF" "TEgenomeSimulator https://github.com/Plant-Food-Research-Open/TEgenomeSimulator $TEGS_REF" \
           "rusted-garlic https://github.com/Dfam-consortium/rusted-garlic $GARLIC_REF"; do
    set -- $x
    [ -d "src/$1" ] || { git clone -q "$2" "src/$1.part"; git -C "src/$1.part" checkout -q "$3"; mv "src/$1.part" "src/$1"; }
    echo -e "$1\t$3\t$(git -C "src/$1" rev-parse HEAD)" >> src/versions.tsv
  done
  sort -u src/versions.tsv -o src/versions.tsv
  # cargo looks for rustc and for a linker called cc in PATH, and this environment is not an activated one
  [ -x "$S/env/bin/rusted-garlic" ] || { cd src/rusted-garlic; PATH=$S/env/bin:$PATH CARGO_HOME=$S/cargo cargo build --release --locked -j 4; cp target/release/rusted-garlic "$S/env/bin/"; rm -rf target "$S/cargo"; cd "$S"; }
  "$S/env/bin/python3" -m pip install -q --no-deps --no-build-isolation -e src/PrinTE
  # PrinTE would build this on its first run, where jobs that start together would race for it
  [ -x src/PrinTE/bin/ltr_mutator ] || "$S/env/bin/g++" -std=c++17 -O3 -fopenmp src/PrinTE/src/printe/cpp/ltr_mutator.cpp -o src/PrinTE/bin/ltr_mutator
  # the programs the simulation leans on, with their versions, for the record
  { "$S/env/bin/iqtree" --version | head -1; "$S/env/bin/rusted-garlic" --help | head -1; "$S/env/bin/printe" --version;
    "$S/env/bin/diamond" version; "$S/env/bin/blastn" -version | head -1; } > tools.versions 2>&1 || true
  # Swiss-Prot tells host genes from transposon proteins; RepeatPeps comes with RepeatMasker
  [ -s dl/uniprot_sprot.fasta.gz ] || { curl -sSfL -A genome-benchmark -o dl/uniprot_sprot.fasta.gz.part https://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/complete/uniprot_sprot.fasta.gz
    curl -sSfL -A genome-benchmark -o dl/sprot.reldate.txt https://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/complete/reldate.txt
    mv dl/uniprot_sprot.fasta.gz.part dl/uniprot_sprot.fasta.gz; }
  # RepeatMasker 4.2.6 keeps it in FamDB; the order is fixed, as in host_proteins.sh
  te famdb.py repeat_peps | awk '/^>/ {if (h) print h "\t" s; h = $0; s = ""; next} {s = s $0} END {print h "\t" s}' | LC_ALL=C sort | tr '\t' '\n' > dl/RepeatPeps.lib
  echo "48e3e1ff1013356f3d5ec84987f9d314  dl/RepeatPeps.lib" | md5sum -c -
  # Repbase holds the ancestors of the simulated families; it is uploaded, not fetched
  [ -d dl/RepBase ] || { mkdir -p dl/RepBase; tar -xzf "$W/upload/RepBase31.11.fasta.tar.gz" -C dl/RepBase --strip-components=1; }
  (cd dl; sha256sum uniprot_sprot.fasta.gz RepeatPeps.lib) > dl/sha256.txt      # Swiss-Prot has no address for a fixed release: keep this file
  ls dl/RepBase/*.ref | wc -l; cat tools.versions; note "the simulation can run"
}

databases() {                                    # sim_source.py would build them beside the proteins, which all source genomes share
  [ -s "$S/dl/uniprot_sprot.dmnd" ] || { "$S/env/bin/diamond" makedb --in "$S/dl/uniprot_sprot.fasta.gz" -d "$S/dl/sprot.part" --quiet; mv "$S/dl/sprot.part.dmnd" "$S/dl/uniprot_sprot.dmnd"; }
  [ -s "$S/dl/RepeatPeps.dmnd" ] || { "$S/env/bin/diamond" makedb --in "$S/dl/RepeatPeps.lib" -d "$S/dl/peps.part" --quiet; mv "$S/dl/peps.part.dmnd" "$S/dl/RepeatPeps.dmnd"; }
}

source_genome() {
  local k=$1 u g p r
  set -- $(echo "$SOURCE" | awk -v k="$k" '$1==k'); u=$2; r=$3
  [ -n "${u:-}" ] || { echo "no source genome $k" >&2; exit 1; }
  mkdir -p "$S/source/$k"; cd "$S/source/$k"
  for f in genomic.fna.gz genomic.gff.gz protein.faa.gz; do [ -s "$f" ] || { curl -sSfL -A genome-benchmark --retry 3 -o "$f.part" "${u}_$f"; mv "$f.part" "$f"; }; done
  [ "$r" != rm ] || [ -s rm.out.gz ] || { curl -sSfL -A genome-benchmark --retry 3 -o rm.out.gz.part "${u}_rm.out.gz"; mv rm.out.gz.part rm.out.gz; }
  [ -s source.tsv ] || { sha256sum *.gz | awk '{print "sha256\t" $2 "\t" $1}' > source.tsv.part; mv source.tsv.part source.tsv; }
  [ -s genes.tsv ] || held databases databases
  [ -s genes.tsv ] || sim "$C/sim_source.py" . genomic.fna.gz genomic.gff.gz protein.faa.gz "$S/dl/uniprot_sprot.fasta.gz" "$S/dl/RepBase" "$S/dl/RepeatPeps.lib" \
      $([ -s rm.out.gz ] && echo rm.out.gz) --train "$TRAIN_MB" --threads "${THREADS:-4}" | tee source.log
  [ -s model ] || "$S/env/bin/rusted-garlic" build --in_seq train.fa --model model.part --te_annot te.tsv --tandem_annot tandem.tsv --gene_annot bodies.tsv 2> build.log
  [ -s model ] || mv model.part model
  note "$k is ready"
}

background() {                                   # STYLE REP SOURCE MB SEED -> $S/bg/STYLE.rREP.fa and .bed, the simple and tandem repeats in it
  local st=$1 rep=$2 src=$3 mb=$4 seed=$5
  mkdir -p "$S/bg"; local o=$S/bg/$st.r$rep
  local n=$(( mb / 50 + 1 ))                      # several sequences, as a real assembly has; --seq_size is per sequence
  [ -s "$o.fa" ] && [ -s "$o.bed" ] || { "$S/env/bin/rusted-garlic" emit --model "$S/source/$src/model" --out_seq "$o.fa.part" --seq_size "$(( mb * 1000000 / n ))" \
      --num_seqs "$n" --sim_frac 1 --no_soft_mask --seed "$seed" --out_bed "$o.bed.part" 2> "$o.emit.log"
    sed -i "s/^>artificial_sequence/>${st}_r${rep}_chr/" "$o.fa.part"; sed -i "s/^artificial_sequence/${st}_r${rep}_chr/" "$o.bed.part"
    # a background made before its repeats were kept is made again for them, and has to be the same
    [ ! -s "$o.fa" ] || cmp "$o.fa.part" "$o.fa" || { echo "$o.fa cannot be made again: other size, model or version" >&2; exit 1; }
    mv "$o.bed.part" "$o.bed"; mv "$o.fa.part" "$o.fa"; }
  grep -c '>' "$o.fa"
}

families() {                                     # STYLE REP SEED SOURCE MB INTACT FRAG -> $S/fam/STYLE.rREP.{fa,tsv} and the copies to plant
  local st=$1 rep=$2 seed=$3 o=$S/fam/$st.r$rep
  mkdir -p "$S/fam" "$S/lib"
  [ -s "$o.tsv" ] || sim "$C/sim_families.py" "$st" "$rep" "$S/dl/RepBase" "$o" --threads "${THREADS:-4}" | tee "$o.log"
  local l=$S/lib/$st.r$rep
  [ -s "$l.ratios.tsv" ] || sim "$C/sim_lib.py" "$o.fa" "$o.tsv" "$st" "$l" --seed "$seed" --mb "$5" --intact "$6" --frag "$7" \
      --threads "${THREADS:-4}" $([ -s "$S/source/$4/ages.tsv" ] && echo --ages "$S/source/$4/ages.tsv") | tee "$l.log"
}

genes() {                                        # background + host genes -> $S/gen/STYLE.rREP.fa and its BEDs
  local st=$1 rep=$2 src=$3 share=$4 seed=$5 o=$S/gen/$st.r$rep
  mkdir -p "$S/gen"
  [ -s "$o.fa" ] || sim "$C/sim_genes.py" "$S/bg/$st.r$rep.fa" "$S/source/$src/genes.tsv" "$o" --share "$share" --seed "$seed" | tee "$o.genes.log"
}

finish() {                                       # KEY FASTA: where the benchmark looks for a genome
  local key=$1 fa=$2 d=$W/genomes/$key
  mkdir -p "$d"; cp "$fa" "$d/$key.fa.part"; mv "$d/$key.fa.part" "$d/$key.fa"
  "$S/env/bin/samtools" faidx "$d/$key.fa"
}

arrays() {                                       # KEY STYLE REP: the repeats of the background in the finished genome, for score_sim.sh
  local d=$W/genomes/$1 o=$S/bg/$2.r$3
  [ -e "$d/t.arrays.bed" ] || sim "$C/sim_arrays.py" "$o.fa" "$o.bed" "$d/$1.fa" "$d/t.arrays.bed"
}

one() {                                          # STYLE REP [null|tegs]
  local st=$1 rep=$2 what=${3:-full}
  local key=sim_${st}_r$rep; [ "$what" = full ] || key=${key}_$what
  mkdir -p "$S/locks"; exec 8> "$S/locks/$key"; flock -n 8 || { echo "another job is making $key" >&2; exit 1; }
  set -- $(style "$st"); local src=$2 mb=${MB:-$3} share=$4 intact=$5 frag=$6 rate=$7 gens=${GENS:-$8}
  local seed=$(( 1000 + 7 * rep + 100 * $(echo "$st" | cksum | cut -c1-3) ))
  if [ -s "$W/genomes/$key/source.tsv" ]; then   # written last; genomes made before t.arrays.bed existed get it now
    [ -e "$W/genomes/$key/t.arrays.bed" ] || { held "$st.r$rep" background "$st" "$rep" "$src" "$mb" "$seed" > /dev/null; arrays "$key" "$st" "$rep"; }
    echo "$key is finished already"; return
  fi
  held "source.$src" source_genome "$src" > /dev/null
  held "$st.r$rep" background "$st" "$rep" "$src" "$mb" "$seed" > /dev/null
  held "$st.r$rep" genes "$st" "$rep" "$src" "$share" "$seed"
  local g=$S/gen/$st.r$rep
  if [ "$what" = null ]; then                    # the same sequence and genes, no transposon: every family found is false
    finish "$key" "$g.fa"; arrays "$key" "$st" "$rep"
    for x in genes.bed bodies.bed cds.bed; do cp "$g.$x" "$W/genomes/$key/t.$x"; done; cp "$g.genes.tsv" "$W/genomes/$key/t.hosts.tsv"; : > "$W/genomes/$key/t.truth.bed"
    sim "$C/sim_check.py" "$W/genomes/$key/$key.fa" --real "$S/source/$src/train.fa" --self --exclude "$g.cds.bed" --genes "$g.cds.bed" "$g.genes.tsv" "$S/source/$src/genes.tsv" \
        --threads "${THREADS:-4}" | tee "$W/genomes/$key/check.txt"
    { echo -e "made\t$(date -I)\tno transposons"; echo -e "style\t$(style "$st")"; echo -e "seed\t$seed"; cat "$S/src/versions.tsv"; } > "$W/genomes/$key/source.tsv"
    note "$key is ready (no transposons)"; return
  fi
  held "$st.r$rep" families "$st" "$rep" "$seed" "$src" "$mb" "$intact" "$frag"
  local l=$S/lib/$st.r$rep f=$S/fam/$st.r$rep r=$S/run/$st.r$rep
  mkdir -p "$r"; cd "$r"
  if [ "$what" = tegs ]; then                    # TEgenomeSimulator plants the same families: does the result depend on the simulator?
    # its own aging and fragmentation, from the families themselves: one copy per record would be lost, since it takes
    # the nested share off the copy number of every family and rounds down
    [ -s "TEgenomeSimulator_${key}_result/${key}_repeat_annotation_out_final.gff" ] || \
      simp "$S/src/TEgenomeSimulator" -m TEgenomeSimulator.TEgenomeSimulator -M 1 -p "$key" -g "$S/bg/$st.r$rep.fa" -r "$f.fa" \
        -n 5 -m 60 -i 0.3 -s "$seed" -o . > tegs.log 2>&1
    local d=TEgenomeSimulator_${key}_result
    finish "$key" "$d/${key}_genome_sequence_out_final.fasta"
    sim "$C/sim_truth.py" "$d/${key}_repeat_annotation_out_final.gff" "$W/genomes/$key/$key.fa" "$f.fa" "$f.tsv" "$g" "$W/genomes/$key/t" \
        --threads "${THREADS:-4}" | tee "$W/genomes/$key/truth.log"
  else
    # the copies are aged already (sim_lib.py), so the simulator is told to age nothing (-Mmax 0)
    [ -s burnin.stat ] || sim -m printe.shared_ltr_inserter -genome "$g.fa" -TE "$l.printe.fa" -bed "$g.bed" \
        -p_intact "$intact" -p_frag "$frag" -TE_ratio "$l.ratios.tsv" -Mmax 0 -TsTv 2.5 -seed "$seed" \
        -output burnin -stat_out burnin.stat -pdf_out decay.pdf -m "${THREADS:-4}" > burnin.log 2>&1
    grep -E "burn-in genome|INTACT:|FRAG  |Requested" burnin.log
    [ -s own.bed ] || sim "$C/sim_copies.py" burnin.fasta burnin.bed "$l.printe.fa" own
    # the second phase nests elements in one another and in genes, cuts them, deletes them and leaves solo LTRs
    [ -e printe.done ] || { rm -rf gen* pipeline.* printe_state.tsv; env -i "HOME=$HOME" "TMPDIR=$TMPDIR" LANG=C LC_ALL=C "PATH=$S/env/bin:/usr/bin:/bin" \
        printe -f own.fasta -b own.bed -cl "$l.printe.fa" -r "$l.later.tsv" -F "$rate" -ge "$gens" -st "$(( gens / 2 ))" \
        -m 1e-9 -TsTv 2.5 -sr 95 -t "${THREADS:-4}" --seed "$seed" --no_postproc > printe.log 2>&1; touch printe.done; }
    tail -3 printe.log; cat pipeline.report
    finish "$key" "gen${gens}_final.fasta"
    sim "$C/sim_truth.py" "gen${gens}_final.bed" "$W/genomes/$key/$key.fa" "$f.fa" "$f.tsv" "$g" "$W/genomes/$key/t" \
        --threads "${THREADS:-4}" --ages "$l.ages.tsv" | tee "$W/genomes/$key/truth.log"
  fi
  arrays "$key" "$st" "$rep" | tee "$W/genomes/$key/arrays.log"
  cp "$g.genes.tsv" "$W/genomes/$key/t.hosts.tsv"      # of the host genes, for score_sim.sh
  cp "$f.tsv" "$W/genomes/$key/families.tsv"; [ "$what" = tegs ] || cp "$l.copies.tsv" "$W/genomes/$key/copies.tsv"
  sim "$C/sim_check.py" "$W/genomes/$key/$key.fa" --truth "$W/genomes/$key/t.truth.bed" \
      $([ "$what" = tegs ] || echo --bed "$r/gen${gens}_final.bed" --genes "$W/genomes/$key/t.cds.bed" "$g.genes.tsv" "$S/source/$src/genes.tsv") --real "$S/source/$src/train.fa" \
      --threads "${THREADS:-4}" | tee "$W/genomes/$key/check.txt"
  { echo -e "made\t$(date -I)\t$what"; echo -e "source\t$src\t$(sed -n 's/^sha256\tgenomic.fna.gz\t//p' "$S/source/$src/source.tsv")";
    echo -e "style\t$(style "$st")"; echo -e "seed\t$seed"; cat "$S/src/versions.tsv"; } > "$W/genomes/$key/source.tsv"
  note "$key is ready"
}

novelty() {                                      # are the families new to both tools, and still recognisable as transposons?
  local d=$S/novelty; mkdir -p "$d"; cd "$d"
  if [ ! -s known.nin ]; then
    : > known.fa
    [ -s "$S/dl/Dfam-RepeatMasker.lib.gz" ] || curl -sSfL -A genome-benchmark -o "$S/dl/Dfam-RepeatMasker.lib.gz" https://www.dfam.org/releases/Dfam_4.0/families/Dfam-RepeatMasker.lib.gz
    zcat "$S/dl/Dfam-RepeatMasker.lib.gz" | sed 's/ .*//' >> known.fa
    for f in "$S"/dl/RepBase/*.ref; do case $f in *simple.ref) ;; *) tr '\t ' '__' < "$f" | sed '/^>/s/^>/>RB_/' >> known.fa ;; esac; done
    [ ! -s "$W/upload/Citrus_repeatedSequences_library_v1.fasta" ] || cat "$W/upload/Citrus_repeatedSequences_library_v1.fasta" >> known.fa
    awk '/^>/{print ">k" ++n; next} {print}' known.fa > k.fa
    "$S/env/bin/makeblastdb" -in k.fa -dbtype nucl -out known > /dev/null; rm -f k.fa known.fa
  fi
  [ -s peps.dmnd ] || "$S/env/bin/diamond" makedb --in "$S/dl/RepeatPeps.lib" -d peps --quiet
  for f in "$S"/fam/*.fa; do
    local n=$(basename "$f" .fa)
    "$S/env/bin/blastn" -task blastn -word_size 11 -query "$f" -db known -evalue 1e-5 -dust no -num_threads "${THREADS:-4}" \
      -max_target_seqs 20 -outfmt "6 qseqid sseqid pident length" > "$n.nucleotide.tsv"
    "$S/env/bin/diamond" blastx -q "$f" -d peps -p "${THREADS:-4}" --sensitive -e 1e-5 -k 1 --masking 0 --quiet \
      -f 6 qseqid sseqid pident length > "$n.protein.tsv"
    echo -e "$n\tfamilies $(grep -c '>' "$f")\tnucleotide match to a published library (>=80% over >=80 bp) $(awk '$3>=80&&$4>=80{print $1}' "$n.nucleotide.tsv" | sort -u | wc -l)\t(>=75%) $(awk '$3>=75&&$4>=80{print $1}' "$n.nucleotide.tsv" | sort -u | wc -l)\tprotein match in RepeatPeps $(cut -f1 "$n.protein.tsv" | sort -u | wc -l)\tmedian identity $(cut -f3 "$n.protein.tsv" | sort -n | awk '{a[NR]=$1} END{print (NR? a[int(NR/2)] : "-")}')"
  done | tee novelty.tsv
}

case ${1:-} in
  install) install ;;
  source) shift; for k in "$@"; do held "source.$k" source_genome "$k"; done ;;
  genome) one "$2" "$3" full ;;
  null) one "$2" "$3" null ;;
  tegs) one "$2" "$3" tegs ;;
  novelty) novelty ;;
  all) while read -r st _; do for rep in 1 2; do for x in full null; do one "$st" "$rep" "$x" < /dev/null; done; done; done <<< "$STYLES"; novelty ;;
  *) sed -n '2,12p' "$0"; exit 1 ;;
esac
