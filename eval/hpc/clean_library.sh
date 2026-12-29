#!/usr/bin/env bash
# clean_library.sh LIBRARY.fa GENOME OUT.fa THREADS [published]: take host genes out of a repeat library the usual way (arm E):
# the last step of the protocol for MAKER repeat libraries (Campbell et al. 2014, doi:10.1104/pp.113.230144), as it is
# written there: BLASTX (E 1e-10) against proteins without transposons, then ProtExcluder with its default of 50 bp
# beside each match; what is left of a model stays if it has 50 bases. It is the same for libraries of every tool.
# The proteins are Swiss-Prot without the genus of the genome (host_proteins.sh), since a new genome has no own ones.
# ProtExcluder means to use every protein that matches a model, and drops only matches of low complexity. As published it takes
# the first protein of each model alone, because one line says "&&" where "||" is meant: of two host genes in a model
# one stays. That line is repaired here, since a clean-up that works is the stronger rival; "published" leaves it.
# Writes OUT.fa, OUT.fa.tsv (models and bases before and after, which of the two ran, time) and OUT.fa.changed.tsv (each
# model cut or removed). OUT.fa.tsv comes last: with it the result is complete, even if OUT.fa is empty.
# cost.py looks for OUT.fa as $W/clean/GENOME.rm2.s1.fa (or .refrain.holdout.fa) if the arm is called rm2.s1.clean.
set -euo pipefail
L=$(realpath "$1"); N=$2; O=$3; T=$4; HOW=${5:-repaired}; . "$W/code/env.sh"; B=$W/tools/mamba/envs/score/bin; P=$W/tools/proteins
[[ $HOW = repaired || $HOW = published ]] || { echo "published, or nothing" >&2; exit 1; }
without_refrain "$N" rm2.s1.clean "$L"; mkdir -p "$(dirname "$O")"; O=$(realpath "$O"); alone "$O"
if [ -e "$O.tsv" ]; then
  [ "$(column protexcluder "$O.tsv")" = "$HOW" ] && [ "$(column library_md5 "$O.tsv")" = "$(md5sum < "$L" | cut -d' ' -f1)" ] || { echo "$O was made from another library or with the other ProtExcluder" >&2; exit 1; }
  echo "$O is finished already"; exit 0
fi
table() { printf 'models\tafter\tremoved\tcut\tbases\tbases_after\tprotexcluder\tlibrary_md5\tthreads\twall\tcpu_s\tpeak_kB\tjob_kB\tjob_cache_kB\n%s\t%s\t%s\t%s\t%s\t%s\n' "$1" "$HOW" "$(md5sum < "$L" | cut -d' ' -f1)" "$T" "$2" "$3" > "$O.tsv.part"; mv "$O.tsv.part" "$O.tsv"; cat "$O.tsv"; }
if empty_library "$L"; then : > "$O"; : > "$O.changed.tsv"; table $'0\t0\t0\t0\t0\t0' 0:00.00 $'0\t0\t-\t-'; note "$L is empty: nothing to clean"; exit 0; fi
[ -s "$P/host.fa" ] || { echo "host_proteins.sh has not run" >&2; exit 1; }
D=$O.work; rm -rf "$D"; mkdir "$D"; cd "$D"; watch_memory "$D/memory.txt"
# the repair, on a copy. Both states are known by their checksum. Every match was looked for in the whole list of pairs, which
# is short only as long as that list lacks most of them: it is looked up now.
cp -r "$P/ProtExcluder" pe; f=pe/rmlowcomfromBF.pl; echo "20d1de39361f1724b459ce87535e39e88f30bb18c2d505fb61c7107aca8499d6  $f" | sha256sum -c --quiet -
if [ $HOW = repaired ]; then
  sed -i -e 's/if (\$1 ne \$lpr && \$2 ne \$lseq) {/if ($1 ne $lpr || $2 ne $lseq) { $pair{"$2 $1"} = 1;/' -e 's/^    foreach \$key (keys %pr){/    return exists $pair{"$1 $2"};\n&/' $f
  echo "adbe33caeabef32c5ba10ec20226aa64fec15bd7862083b3a886362e1203b0d1  $f" | sha256sum -c --quiet -
fi
S=$(awk -F'\t' -v k="$N" '$1 == k {split($3, w, " "); print w[1], w[2]}' "$W/code/genomes.tsv"); [ -n "$S" ] || { echo "$N is not in genomes.tsv" >&2; exit 1; }
"$B/python3" "$W/code/host_proteins.py" "$P/tax" "$P/host.fa" - no-genus "$S" > host.fa
"$B/makeblastdb" -in host.fa -dbtype prot -out host > /dev/null
# ProtExcluder passes names through the shell and through patterns, so they are plain numbers meanwhile
awk '/^>/{print ">m" ++n; next} {print toupper($0)}' "$L" > lib.fa
note "$N: $(grep -c '>' lib.fa) models against $(grep -c '>' host.fa) proteins, $T threads"
/usr/bin/time -v -o time.txt "$B/blastx" -query lib.fa -db host -evalue 1e-10 -num_descriptions 10 -num_threads "$T" -out raw.txt
# ProtExcluder reads the BLAST+ reports of its time, which had a space after ">"
sed 's/^>\([^ ]\)/> \1/' raw.txt > hits.txt; rm raw.txt
if grep -q '^> ' hits.txt; then
  PATH=$D/pe:$B:$PATH "$B/perl" "$D/pe/ProtExcluder.pl" hits.txt lib.fa > pe.log 2>&1
  # it goes on when one of its programs fails, and what could not be cut would then be missing altogether
  ! grep -qiE 'fail|not found|no such|denied' pe.log || { echo "ProtExcluder failed" >&2; head pe.log >&2; exit 1; }
else cp lib.fa lib.fanoProtFinal; : > hits.txt.fnolowlist; : > hits.txt.fnolowm50; : > hits.txt.fnolowm50MSP; fi
N=$("$B/python3" - "$L" lib.fanoProtFinal "$O" hits.txt.fnolowlist hits.txt.fnolowm50 hits.txt.fnolowm50MSP <<'Y'
import os, sys
def fasta(f):
    h, s = None, []
    for l in open(f):
        if l[0] == ">":
            if h is not None: yield h, "".join(s)
            h, s = l[1:].strip(), []
        else: s.append(l.strip())
    if h is not None: yield h, "".join(s)
lib, res, out, named, merged, pieces = sys.argv[1:]; old = list(fasta(lib)); new = dict((h.split()[0], s) for h, s in fasta(res)); n = [0, 0, 0, 0, 0]
# ProtExcluder's own lists say what has to be left of each model. Nothing else may be missing, so that a library of which nothing
# is left is one of host genes and not one that got lost on the way.
hit = {l.split()[0] for l in open(named)}; seen = {l.split()[0] for l in open(merged) if l[0] != " "}; keep = {}
if hit != seen: sys.exit("ProtExcluder lost matches")
for l in open(pieces): w = l.split(); keep.setdefault(w[7], []).append((int(w[5]), int(w[6])))
with open(out + ".changed.tsv", "w") as c, open(out + ".part", "w") as o:
    for i, (h, s) in enumerate(old, 1):
        t = new.pop(f"m{i}", ""); u = "".join(s[a - 1:b] for a, b in keep.get(f"m{i}", [])).upper() if f"m{i}" in hit else s.upper()
        if t != u and (t or sum(map(u.count, "ACGT")) >= 50): sys.exit(f"ProtExcluder should have left {len(u)} bases of {h.split()[0]}, not {len(t)}")
        n[0] += len(s); n[1] += len(t); n[2] += not t; n[3] += 0 < len(t) < len(s); n[4] += bool(t)
        if len(t) != len(s): print(h.split()[0], len(s), len(t), sep="\t", file=c)
        if t: o.write(f">{h}\n{t}\n")
if new: sys.exit(f"unknown names from ProtExcluder: {list(new)[:3]}")
os.replace(out + ".part", out); print(len(old), n[4], n[2], n[3], n[0], n[1], sep="\t")
Y
)
gzip -f hits.txt; mv hits.txt.gz "$O.blastx.gz"
enough_memory
table "$N" "$(sed -n 's/.*Elapsed.*): //p' time.txt)" "$(awk -F': ' '/User time/{u=$2}/System time/{s=$2}/Maximum resident/{m=$2}END{print u+s "\t" m}' time.txt)"$'\t'"$(job_memory)"; cd /; rm -rf "$D"; note finished
