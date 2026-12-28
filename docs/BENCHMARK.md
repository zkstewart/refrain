# Benchmark against RepeatModeler2

Plan of 28 December 2026, revised on 29 December. Up to then refrain had not run on any sealed genome, and no run of RepeatModeler2 on one had been scored. The question: on genomes that played no part in its development, does refrain hide fewer genes than RepeatModeler2 followed by RepeatMasker, and find as many repeats?

## What is compared
Every library is applied with the same RepeatMasker and the same options, so that the library and the annotation can be judged apart.

| Arm | Library | Annotation | Shows |
|---|---|---|---|
| A | RepeatModeler2 | RepeatMasker | the usual way |
| B | refrain | RepeatMasker | A against B: the libraries |
| C | refrain | refrain | B against C: the annotation; A against C: what users get |
| D | curated | RepeatMasker | the reference |
| E | RepeatModeler2 without the parts of models that match host proteins (`clean_library.sh`) | RepeatMasker | whether a common clean-up step does the same as refrain |

RepeatModeler2 runs as its authors advise: version 2.0.9, `-LTRStruct`, full sample size, with the versions of the other programs that matter as in their container `dfam/tetools:2.01` (RepeatMasker 4.2.6, RMBlast 2.17.1, LTR_retriever 2.9.0, RepeatAfterMe 0.0.7, only curated Dfam 4.0). It samples the genome at random, so it gets three seeds where time allows; median and range are reported, never the best run. refrain gets the same number of runs: one as it is and two disturbed ones (sequences in another order and strand).

**When RepeatModeler2 breaks down.** It reports success even if its search for LTR elements or a round of RECON fails, and the library then lacks families, which would make refrain look better. `rm2.sh` checks every step and stops in these cases; runs made before these checks were judged again with `rm2.sh GENOME SEED recheck`. A few single families can still fail in a large genome; they are counted (`refiner_failed`), and if they are more than 1 % of the library the run is repeated with more memory. A run cut off by the time limit is not resumed, because the program would then sample another amount of sequence.

**Empty libraries** are a valid result of either tool, and the best one on a genome without repeats. They are accepted only if the run says that every step ended and nothing was found. RepeatMasker refuses an empty library, so it gets one model of 20 bases, too short to match anything.

**Arm E** follows the last step of the protocol for MAKER repeat libraries: BLASTX (E 1e-10) against Swiss-Prot without transposon proteins and without the genus of the genome, then ProtExcluder. ProtExcluder as published uses only the first protein that matches each model, because of a slip in one line. Arm E uses the repaired line, since it is the stronger rival: on the published fly library it takes out 23,299 instead of 18,758 bases. The step is run on refrain's library as well.

## Genomes
[`eval/hpc/genomes.tsv`](../eval/hpc/genomes.tsv) lists them with their sources.

| Role | Genomes | Use |
|---|---|---|
| sealed | *Zymoseptoria tritici*, *Puccinia triticina*, *Caenorhabditis briggsae*, *Medicago truncatula*, Pacific oyster, *Hydra vulgaris*, medaka, zebrafish, *Xenopus tropicalis*, *Aedes aegypti*, maize, mouse | the result. refrain runs on them once, after it is frozen |
| open | *Blumeria hordei*, *Anopheles coluzzii*, *Nematostella vectensis*, sorghum, chicken | new to refrain; for finding faults from now on |
| control | *Saccharomyces cerevisiae*, *Plasmodium falciparum* | hardly any transposons, so that what is masked in genes is wrong |
| seen | fly, worm, *Arabidopsis*, rice, Citrus, human | used during development; reported apart |
| simulated | three styles, two replicates each, every one also without transposons | the truth is known. Replicate 1 is open, replicate 2 locked like the sealed genomes |

Twelve sealed genomes from plants, animals and fungi allow a paired test: six in the same direction give p = 0.03, eight 0.008.

*Left out on purpose:* rice weevil and ticks have thousands of "curated" families in Dfam, but these are largely output of RepeatModeler. Wheat exceeds the 4.3 Gb that refrain can address.

## What is measured, most convincing first
1. **Gene prediction** on each masked genome: AUGUSTUS with the fixed parameters it ships for the species or a relative, without and with protein hints that are made once from the unmasked genome, scored against the reference genes of groups 1 to 3 (below). It charges both errors: genes hidden, and transposons called genes. BRAKER is not used, because its GeneMark needs a licence of its own; with fixed parameters and shared hints the mask is the only difference. A genome takes part only if AUGUSTUS, without hints and on the *unmasked* genome, finds at least half of the coding exons of groups 1 to 3 exactly (longest transcript of each gene); this is settled before any masked run is read. Compared are gene sensitivity and F1 with predicted transposons counted as wrong.
2. **Coding sequence hidden**, counted from the lower case letters of the masked genome, so that no tool's file format matters. Genes are sorted beforehand by evidence that neither tool nor reference library supplies: (1) universal single-copy genes; (2) gene families with many members and relatives in other genera and families, the real test; (3) other genes with such relatives; (4) unclear genes: no relatives, evidence in conflict, or a transposon gene without a near copy anywhere in the genome, which may be a tamed one that serves the host; (5) transposon genes with near copies. Groups 1 to 3 count as wrongly masked and 5 as rightly masked.
   **The main figure** is the share of coding bases hidden in groups 1 to 3, outside tandem and low-complexity sequence found by TRF and dustmasker, because RepeatMasker hides microsatellites with any library. These two programs do not find all of what RepeatMasker's own search for simple repeats hides: with the curated library it still hides 0.29 % (yeast) and 0.62 % (10 Mb of fly) of the coding bases of groups 1 to 3, nearly all of it by that search, and refrain's own annotation has nothing like it. Arm C against arm A therefore compares two annotators as well as two libraries, and only arm B against arm A is free of this. The share in groups 1 to 4 always stands beside it, with the share of coding bases that group 4 holds. For the two controls groups 1 to 4 are the main figure: hardly any transposons live there, and in *Plasmodium* group 4 holds 71 % of the coding bases.
3. **Simulated genomes** made with other people's programs, including sequence without repeats (see *Simulated genomes* below).
4. **Bases against the curated library.** Libraries are incomplete, so precision is given as it stands and as a range after judging equal random samples of what only one tool reports, blind to which tool it was. The range is the result: its lower end counts all that stays unclear as wrong, its upper end as right. Judged are the first run of RepeatModeler2 against refrain's own annotation and against RepeatMasker with refrain's library, both from the hold-out run (`rm2.s1,holdout.own` and `rm2.s1,refrain.holdout`). *Plasmodium* and chicken have no curated library: there everything is judged, and sensitivity, families and names are left out.
5. **Families** recovered whole, with the original script of the RepeatModeler2 paper, after LTR elements of every library are taken apart by the same rule. The script gives each place to one curated family, so that of two sister subfamilies which a tool joins into one model one counts as absent. This is so for every tool, and is left as it is.
6. **The library by itself:** models that repeat one another (satellites compared in every phase and on both strands), multiples of one unit, joined families, host genes among the models, ends that stop too early. refrain was built to do well here, so these explain results but are no headline.
7. **Time and memory** on the same nodes with the same number of threads. Memory is what all processes of a job hold together, looked at every second, without the files that the system keeps in memory. Where the batch system gives a job no control group of its own, memory is not compared: the largest single process, all that is known then, makes programs that start many processes look small.

## Fairness
- refrain's protein profiles contain sequences from Dfam, Repbase and the Citrus library, from which the references come too. The main result (`holdout`) therefore uses profiles rebuilt without the order of species that the genome belongs to, and without viruses, whose hosts the taxonomy does not tell. Pfam families stay as they are. The shipped profiles are reported beside it, and so is `none`, the set built again with nothing left out, which shows what building again changes by itself. Runs with these names take no other options.
- RepeatModeler2 was tested by its authors on zebrafish, fly and rice, and names families with curated Dfam entries, among them those of zebrafish. Names are scored last.
- The *Zymoseptoria* library grew out of RepeatModeler2 output and the *Blumeria* library out of EDTA; both were then curated by hand.
- Before refrain runs on a sealed genome, its version, all command lines, the gene groups and the scoring code are fixed and published with a date. A crash may be repaired, and is reported.
- Arms have fixed names (`eval/hpc/arms.sh`), and so have the pairs that are judged. The runs of one arm are joined to their median. Where a hold-out run is missing on a genome that is not sealed, the shipped profiles take its place and the output says so; on sealed genomes they never do.
- NCBI masks a genome before it aligns transcripts and proteins, human and mouse with RepeatMasker and Dfam, all others with WindowMasker, and drops gene models that resemble transposons ([process](https://www.ncbi.nlm.nih.gov/refseq/annotation_euk/process/), [release notes](https://www.ncbi.nlm.nih.gov/refseq/annotation_euk/release_notes/)). Nine of the twelve sealed gene sets come from there, so real genes in repeats may be missing, for the mouse because of the very library that serves as reference for repeats. Hiding such a gene costs no tool anything, while predicting it counts as wrong; that is harder on the tool that hides less.
- The rules for the gene groups were chosen on seen genomes. Their checksum stands in the summary of every genome and is published with the freeze. The finished searches are kept, so that anyone can apply the rules again (`gene_groups.py KEY THREADS --rules`).
- Where a rule could be set either way, the one harder on refrain was taken, or both figures are given.
- The claim to be tested: on the sealed genomes refrain hides less coding sequence of groups 1 to 3 than the median run of RepeatModeler2 (main figure of measure 2, sign test over the genomes), with a sensitivity by bases at most 0.03 lower in the median genome. It has to hold for refrain's library with the same RepeatMasker (arm B, `refrain.holdout` against `rm2`), where nothing but the library differs, and for refrain as users run it (arm C, `holdout.own` against `rm2`). The same is reported against arm E, and it is said plainly if refrain beats arm A but not arm E, or in arm C only. If either part fails, that is the result.

## Scoring used during development
`eval/library_eval.py`, `eval/gene_set.py` and `eval/independent.py`, on which [RESULTS.md](RESULTS.md) rests, play no part here. The second drops genes that the reference covers by half, and the third lets RepeatModeler2 confirm refrain but not the reverse.

## Jobs
Scripts are in [`eval/hpc`](../eval/hpc); `W` is the folder that everything is written to.

| Step | Script | Needs refrain |
|---|---|---|
| Programs, versions fixed: environments `tetools` and `score` | `install.sh` | no |
| Genomes: nuclear sequences, upper case, one file for all tools | `prepare.py` | no |
| Curated libraries | `references.py` | no |
| Simulated genomes | `simulate.sh` | no |
| RepeatModeler2, every genome and seed | `rm2.sh` | no |
| Host proteins, ProtExcluder | `host_proteins.sh` | no |
| Profiles without the order of a genome, and `none` as control | `holdout_profiles.sh` | its program `protein` |
| refrain: `holdout` (main result), `holdout.d1`, `holdout.d2` (disturbed), `shipped`, `none` | `refrain.sh` | yes |
| Libraries without host genes | `clean_library.sh` | only for refrain's library |
| RepeatMasker, every library: `curated`, `rm2.s1` to `rm2.s3`, `refrain.TAG`, each but the first also with `.clean` | `mask.sh` | arms A, D, E: no |
| Programs and protein sets for the genes | `install_genes.sh` | no |
| Gene groups | `gene_groups.py` | no |
| Protein hints, from the unmasked genome | `protein_hints.sh` | no |
| Gene prediction, first on the unmasked genome under the name `none` | `predict.sh` | only for its own masks |
| Measures 1 and 2 | `gene_scores.sh` | only for its own arms |
| Programs and proteins for the judge | `install_score.sh` | no |
| Measures 4 to 7 | `score.sh` | only for its own arms |
| Measure 3 | `score_sim.sh` | only for its own arms |
| All genomes in one table, with sign tests | `summary.py` | no |
| Tests of the scoring, and of the lock, on made-up data | `test_score.py`, `test_genes.py`, `test_lock.py` | no |

**The lock.** A genome of role `sealed` or `sim_sealed` is locked until the file `$W/code/frozen` names the same commit of refrain as `$W/code/refrain.version`. Until then `refrain.sh` does not run on it, the scoring takes only the arms made without refrain, and `mask.sh`, `clean_library.sh`, `predict.sh`, `classify_without.sh` and every scoring program refuse files of refrain's runs on it, also when called by hand. Afterwards it still gets only the runs named in the table, and `$W/refrain/sealed_runs.tsv` keeps the time of every start, so that a run repeated after a crash can be reported. This guards against mistakes, not against intent: it knows files by their folders, so a copy elsewhere, or a program started without these scripts, is not seen.

**Results of an earlier run** are never written over. Arms are added over time, above all those of refrain after the freeze, so each complete round of scoring gets a name (TAG, the same for `gene_scores.sh`, `score.sh`, `score_sim.sh` and `summary.py`). Without a new one the scripts stop as soon as the arms are no longer those of the finished table. They also stop at a mask or a prediction that was made from another library or mask than its name says, and at runs of another version of refrain.

### Simulated genomes
`eval/hpc/simulate.sh` makes them. Background, evolution of families and copies, and planting are done by programs written
by other people; choosing the families, planting host genes and keeping the truth are ours. Age and completeness of the
copies are measured from the finished sequence. Genomes land in `$W/genomes/sim_STYLE_rN/` beside their truth, so
`rm2.sh` and `mask.sh` read them like any other genome; `score_sim.sh` compares every arm with the truth. Replicate 1 is
open (role `sim_open`); replicate 2 is locked like the sealed genomes until refrain is frozen (`sim_sealed`), and is
the one reported, as measured values: three genomes of a kind are too few for a test. refrain uses its shipped profiles here: the families descend from elements of many orders, so there is no order to leave out.

| Step | Program | What it does |
|---|---|---|
| background | `rusted-garlic` 0.3.1 (Dfam's port of GARLIC, Caballero et al. 2014) | a model of a real genome's GC isochores and 4-mer composition with its repeats, tandem repeats and genes masked out, then sequence from that model: realistic DNA holding no repeat |
| host genes | `sim_genes.py` (ours) | real genes of that genome, with their exons, splice sites, introns filled with background (moved there, not copied), half of them from the largest families and half from families at random; a quarter goes into tandem arrays, 1 to 10 kb apart. No simulator plants genes, and hiding them is the question |
| families | `sim_families.py` (ours) + AliSim (IQ-TREE 3.1.4) | Repbase elements of species absent from the benchmark (for the mammal style also elements that all mammals share), evolved along a long branch until no published library matches them, then split into subfamilies. Codons evolve under purifying selection, residues that relatives share hardly change, and ends, terminal inverted repeats and LTRs are kept |
| copies | `sim_lib.py`, `sim_copies.py` (ours) + AliSim | copies aged each by its own branch; copy numbers follow a power law. PrinTE draws them with replacement, so after its first phase every repeated draw is exchanged for an unused copy of the family |
| planting | PrinTE 1.0.4 (Benson et al. 2026, the successor of TEgenomeSimulator) | places whole and fragmented copies with the target site duplication of their superfamily, then nests, cuts, deletes them and leaves solo LTRs |
| truth | `sim_truth.py` (ours) | every copy aligned to its family, which gives its divergence and completeness |
| tandem repeats | `sim_arrays.py` (ours) | where the tandem repeats that `rusted-garlic` put into the background are in the finished genome |
| checks | `sim_check.py` (ours) | composition against the real genome, repeat share, age distribution, target site duplications really present, divergence between the two LTRs, and a self comparison of the genome without repeats |

Three styles with two replicates each: compact animal (*Daphnia pulex* as the source, 100 Mb, 17 % repeats), plant
(*Solanum lycopersicum*, 200 Mb, LTR elements half of it) and mammal-like (*Bos taurus*, 250 Mb, old SINE and LINE
copies, 13 % and 18 % of the genome, their age distribution taken from NCBI's own RepeatMasker table of that genome). Each replicate also has a genome
with the same background and the same genes and **no transposon at all**: every family of transposons found there is false.
Tandem repeats found there are not: about 1 % of the background are simple and tandem repeats of up to 50 bases per unit, taken
from the real genome. They are left out on both sides when bases are counted, and so is what Tandem Repeats Finder calls an array. The names
that a library gives play no part, since host genes called satellites would then be excused; rows of an annotator's own search for simple
repeats are not counted as interspersed for any tool, and appear in the counts of all lower case letters. Tandem Repeats Finder alone would not do: it sees
70 % of the bases of these repeats, and in the first genome without transposons half of what refrain rightly reports as
satellites would have been charged. This rule was made after that result had been seen, and it favours refrain there (132 instead of 15,558 bases); so the count
with Tandem Repeats Finder alone is given beside it. On a genome with transposons all three ways give the same precision to 0.0002.

`score_sim.sh` gives for every arm sensitivity, precision and F1 by bases; sensitivity by age and by completeness of the copy; coding
bases hidden, all lower case, interspersed repeats only, and outside of arrays (no transposon was put into coding sequence, so each is an error); and families. For
the genomes without transposons it gives the families that mask something outside of arrays, the bases masked and the genes hidden.

Families are scored by `families.sh` against `t.parts.fasta`, where LTR and internal part are two entries, as in the output of
RepeatModeler2; whole LTR elements of every library are taken apart by the same rule. Families with fewer than three pieces in the genome are left out.
Of two subfamilies that a tool joins into one model only the closer one counts as found, because RepeatMasker gives each
place to one of them. This holds for every tool.

*Fairness.* refrain's profiles hold Dfam, Repbase and Citrus proteins, and RepeatModeler2 names families with curated
Dfam and RepeatPeps. The families are therefore new as DNA to both (`simulate.sh novelty` measures it: on the first
replicates 0 to 2 of 86 to 179 families have any match of 80 % over 80 bp to Dfam, Repbase or the Citrus library) while
their proteins stay recognisable to both (226 of 231 coding families have a RepeatPeps match, median identity 45 to 52 %). refrain's profiles were made from
Repbase, too, and the residues held fixed are those that Repbase relatives share, which could have favoured profiles over
single proteins; it did not: on the first replicates both find 226 of the 231, and name the superfamily of 221 and 223 correctly. That
is the handicap a genuinely new species gives both tools. The source genomes belong to no species of the benchmark, so
no reference library comes from them. refrain's own simulator (`eval/simulate.py`) plays no part.

*Known limits, before any result is read:* many of the LTR elements that PrinTE's second phase inserts have identical LTRs
(as a recent insertion does); solo LTRs are fewer than in a real plant genome; the target site duplication of a few
superfamilies PrinTE does not know (P, piggyBac, Transib) is drawn from its general range of 2 to 10 bp; gene bodies hold no
transposon until the second phase inserts one, so introns are emptier than real ones; fragments keep one end of an element
and 10 to 50 % of it; copies do not lose CpG by methylation, so in the mammal style they have more CpG than real old copies (observed/expected about 1.0,
in the cow genome 0.2). In the mammal style about 5 % of the pieces are so short or old that blastn does not find their own family again; they stay in the truth
and lower the sensitivity of every tool alike.
