# Benchmark against RepeatModeler2

Plan of 28 December 2026, revised on 29 December after three reviews (fairness, statistics, and a rehearsal of all steps). Up to then refrain had not run on any sealed genome, and no run of RepeatModeler2 on one had been scored. The question: on genomes that played no part in its development, does refrain hide fewer genes than RepeatModeler2 followed by RepeatMasker, and find as many repeats?

To mask a genome is to mark its repeats, here by lower case letters, so that a gene finder does not take transposons for genes. If a real gene is marked, it may be missed. *Hold-out* means that what refrain could have learned from the relatives of a genome was taken out of its protein profiles first.

## The claim
On the twelve sealed genomes refrain

1. **hides less coding sequence** of host genes than RepeatModeler2 (main figure of measure 2 below), and
2. **finds about as many repeats**: its sensitivity by bases (interspersed repeats, view `main` of measure 4) is at most 0.03 lower.

Both parts have to hold, and in both ways of using refrain: with its own annotation (arm C, `holdout.own`), which is what users get, and with its library in the same RepeatMasker (arm B, `refrain.holdout`), where nothing but the library differs. If that is so in one of the two only, the claim has failed, and it is said which.

- **Test.** Each of the four parts is an exact sign test over the genomes, one-sided at 0.025. With twelve genomes it takes ten (p = 0.019; nine give 0.073). For sensitivity this is the same as saying that the lower 97.5 % limit of the median difference is not below -0.03; that the median alone lies within the margin is not enough, since it would do so every second time if the true loss were just 0.03. All four have to hold, so they need no correction for their number.
- **What counts against refrain:** a tie in what is hidden, and a genome in which either arm has no valid result, whichever it is. Such a genome is named.
- **Runs.** If both arms have three runs, their medians are compared, for each figure by itself; otherwise the first run of each. The median of two would be a mean, and three runs against one would give one tool the steadier figure.
- **Afterwards**, and only if the claim holds, the same against arm E, RepeatModeler2 with the usual clean-up of host genes. If refrain beats arm A but not arm E, that is said plainly. All other figures and p values describe; they are not corrected for their number and prove nothing by themselves.
- **The size is given with the verdict:** the ratio of coding bases hidden, and in how many genomes less is hidden than a lower sensitivity alone would bring, because a mask that is only thinner would hide less, too.
- **The margin is our choice.** On rice, a genome used in development, the sensitivity of refrain had been 0.015 lower. The second part is the harder one: if there is no true loss and genomes vary by 0.03, ten of twelve are reached with a chance of 70 %, at a true loss of 0.01 with 39 %.

`summary.py OUT --claim` prints the claim and its verdict. If it fails, that is the result.

## What is compared
In all arms but C the library is applied with the same RepeatMasker and the same options (`-lib LIBRARY -no_is -a -gff -xsmall`, default speed), so that the library and the annotation can be judged apart. The slow search (`-s`) is used for no arm, the reference included.

| Arm | Name in the tables | Library | Annotation | Shows |
|---|---|---|---|---|
| A | `rm2` | RepeatModeler2 | RepeatMasker | the usual way |
| B | `refrain.holdout` | refrain | RepeatMasker | A against B: the libraries |
| C | `holdout.own` | refrain | refrain | B against C: the annotation; A against C: what users get |
| D | `curated` | curated | RepeatMasker | the reference |
| E | `rm2.clean` | RepeatModeler2 without the parts of models that match host proteins (`clean_library.sh`) | RepeatMasker | whether a common clean-up step does the same as refrain |

RepeatModeler2 runs as its authors advise: version 2.0.9, `-LTRStruct`, full sample size, with the versions of the other programs that matter as in their container `dfam/tetools:2.01` (RepeatMasker 4.2.6, RMBlast 2.17.1, LTR_retriever 2.9.0, RepeatAfterMe 0.0.7, only curated Dfam 4.0; MAFFT is 7.526 instead of 7.471). It samples the genome at random, so genomes of up to 600 Mb get three seeds and larger ones a single one, because a run takes one to two days there. [`seeds.tsv`](../eval/hpc/seeds.tsv) lists them; this was settled by size before any run was scored, and none is added afterwards. Five of the twelve sealed genomes have three runs, seven have one and therefore no range. The best run is never singled out. refrain gives the same answer every time, so its spread is shown with two disturbed runs (sequences in another order and strand) on every genome.

**When RepeatModeler2 breaks down.** It reports success even if its search for LTR elements or a round of RECON fails, and the library then lacks families, which would make refrain look better. `rm2.sh` checks every step and stops in these cases; runs made before these checks were judged again with `rm2.sh GENOME SEED recheck`. A few single families can still fail in a large genome; they are counted (`refiner_failed`), and if they are more than 1 % of the library, `rm2.sh` refuses the run and it is repeated with more memory. A run cut off by the time limit is not resumed, because the program would then sample another amount of sequence; it is started again with more processors. If it does not end within the 48 hours that the cluster allows a job with 48 of them, that is reported, and the genome counts as one without a result. Nor does any result of RepeatModeler2, RepeatMasker or refrain count if the system killed one of its programs because the memory of the job was used up, since the others may go on without it.

**Empty libraries** are a valid result of either tool, and the best one on a genome without repeats. They are accepted only if the run says that every step ended and nothing was found. RepeatMasker refuses an empty library, so it gets one model of 20 bases, too short to match anything.

**Arm E** follows the last step of the protocol for MAKER repeat libraries: BLASTX (E 1e-10) against Swiss-Prot without transposon proteins and without the genus of the genome, then ProtExcluder. ProtExcluder as published uses only the first protein that matches each model, because of a slip in one line. Arm E uses the repaired line, since it is the stronger rival: on the published fly library it takes out 23,299 instead of 18,758 bases. The step is run on refrain's library as well.

**Not compared:** EDTA, HiTE and Earl Grey (which builds on RepeatModeler2), and programs that only mask, such as Red and WindowMasker. The result allows no claim about them. Libraries of RepeatModeler2 are also often curated by hand before use; neither tool gets that here.

## Genomes
[`eval/hpc/genomes.tsv`](../eval/hpc/genomes.tsv) lists them with their sources, `genomes.sha256` their checksums. We chose them on 28 December 2026, before any run: a good assembly, genes not annotated by us, a curated library, a size that both programs can handle, and only a few from each large group. Which of them are sealed was our decision on the same day, not drawn by lot. None has been dropped since.

The reference library of a genome joins the Repbase 31.11 entries of the species in the last column, the curated Dfam 4.0 families of the species and of all groups it belongs to, and for eight genomes a published library ([`libraries.tsv`](../eval/hpc/libraries.tsv)). Genes, RNA genes and simple repeats are left out. They differ much in size, from 224 models for *C. briggsae* to some 5,000 for *Aedes*; `reference.txt` beside each result gives the numbers.

**Names in the libraries are checked before they count** (`eval/hpc/library_labels.py`, added on 31 December, before any sealed genome was scored). Published libraries hold entries that a program named, and some contradict themselves: in that of *Blumeria* 21 complete LINEs, with their enzymes and up to 100 % identical to a Repbase LINE of the same library, are called Gypsy, Copia, MULE, CACTA or Helitron. An entry takes the class of its proteins (RepeatPeps, the set of RepeatMasker) if these cover a third of it and beat those of its own class twofold. Two entries with the same sequence and different orders, without proteins to decide, become Unknown. No annotation of any tool is looked at. This touches the tables of names alone, and `names_published.tsv` gives them with the original classes. Of 979 entries of sorghum none changes, of 2,627 of rice only the word for one virus, of 769 of *Blumeria* 54. A caveat: refrain's profiles and RepeatClassifier of RepeatModeler2 both rest on RepeatPeps too, so an error in it would not be seen. We found the fault because refrain's names disagreed with the reference there.

| Role | Genomes | Use |
|---|---|---|
| sealed | *Zymoseptoria tritici*, *Puccinia triticina*, *Caenorhabditis briggsae*, *Medicago truncatula*, Pacific oyster, *Hydra vulgaris*, medaka, zebrafish, *Xenopus tropicalis*, *Aedes aegypti*, maize, mouse | the result. refrain runs on them once, after it is frozen |
| open | *Blumeria hordei*, *Anopheles coluzzii*, *Nematostella vectensis*, sorghum, chicken | new to refrain; for finding faults from now on |
| control | *Saccharomyces cerevisiae*, *Plasmodium falciparum* | hardly any transposons, so that what is masked in genes is wrong |
| seen | fly, worm, *Arabidopsis*, rice, Citrus, human | used during development; reported apart |
| simulated | three styles, two replicates each, every one also without transposons | the truth is known. Replicate 1 is open, replicate 2 locked like the sealed genomes |

The genomes are no random sample of life and not independent: they belong to eight phyla, four of them are vertebrates and two flowering plants. The test says how consistent the difference is over these genomes, not how it is in every genome to come. If half of the variation between genomes were common to a phylum, the error would be 4 % instead of 2 %. The count by phylum is therefore given beside it, as a description.

The six seen genomes were taken from local copies, and for the Citrus genome and the gene file of *Arabidopsis* we can give no public address, so others may not be able to repeat these results. Those on sealed and open genomes they can.

*Left out on purpose:* rice weevil and ticks have thousands of "curated" families in Dfam, but these are largely output of RepeatModeler. Wheat exceeds the 4.3 Gb that refrain can address.

## What is measured, most convincing first
1. **Gene prediction**, the purpose of masking, but possible only where AUGUSTUS fits the genome, so that measure 2 carries the claim. On each masked genome: AUGUSTUS with the fixed parameters it ships for the species or a relative, without and with protein hints that are made once from the unmasked genome, scored against the reference genes of groups 1 to 3 (below). It charges both errors: genes hidden, and transposons called genes. BRAKER is not used, although it is what many would run: it trains its gene finders on the masked genome itself, so that the mask would change the parameters, too. With fixed parameters and shared hints the mask is the only difference. A genome takes part only if AUGUSTUS, without hints and on the *unmasked* genome, finds at least half of the coding exons of groups 1 to 3 exactly (longest transcript of each gene); this is settled before any masked run is read. Taken are the parameters of the nearest relative of the same class that were trained on first, middle and last exons. Two shipped sets that would have been nearest were not, and predict no whole gene of several exons: those of *Nematostella* (137 genes of one exon; 1.3 % of the exons found) and of the platyfish for medaka (no last exon; 0.01 %). They were passed over after these results, but before any masked genome was predicted. Medaka gets those of zebrafish, *Nematostella* has no other of its class and takes no part. For *Puccinia* none of the same class are shipped either. Compared are gene sensitivity and F1 with predicted transposons counted as wrong. In the complete human genome about 100,000 of the 146,575 genes predicted without a mask are open reading frames of one exon in the satellites HSat2 and HSat3, so precision there says mostly whether a mask covers satellites; it is given with and without predictions of one exon that lie on neither genes nor transposons.
2. **Coding sequence hidden**, counted from the lower case letters of the masked genome, so that no tool's file format matters. Genes are sorted beforehand by evidence that is part of neither tool nor reference library (what refrain has met of it all the same stands under *Fairness*): (1) universal single-copy genes; (2) gene families with many members and relatives in other genera and families, the real test; (3) other genes with such relatives; (4) unclear genes: no relatives, evidence in conflict, or a transposon gene without a near copy anywhere in the genome, which may be a tamed one that serves the host; (5) transposon genes with near copies. Groups 1 to 3 count as wrongly masked and 5 as rightly masked. Both are in the summary: what is hidden of groups 1 to 3 is the fault, what is left visible of group 5 is its price.
   **The main figure** is the share of coding bases hidden in groups 1 to 3, outside tandem and low-complexity sequence found by TRF and dustmasker, because RepeatMasker hides microsatellites with any library. These two programs do not find all of what RepeatMasker's own search for simple repeats hides: with the curated library it still hides 0.29 % (yeast) and 0.62 % (10 Mb of fly) of the coding bases of groups 1 to 3, nearly all of it by that search, and refrain's own annotation has nothing like it. Arm C against arm A therefore compares two annotators as well as two libraries, and only arm B against arm A is free of this. The share in groups 1 to 4 always stands beside it, with the share of coding bases that group 4 holds. For the two controls groups 1 to 4 are the main figure: hardly any transposons live there, and in *Plasmodium* group 4 holds 71 % of the coding bases.
3. **Simulated genomes** made with other people's programs, including sequence without repeats (see *Simulated genomes* below).
4. **Bases against the curated library.** Libraries are incomplete, so precision is given as it stands and as a range after judging equal random samples of what only one tool reports, blind to which tool it was. The range is the result: its lower end counts all that stays unclear as wrong, its upper end as right. Judged are the first run of RepeatModeler2 against refrain's own annotation and against RepeatMasker with refrain's library, both from the hold-out run (`rm2.s1,holdout.own` and `rm2.s1,refrain.holdout`). *Plasmodium* and chicken have no curated library worth the name: there everything is judged, and sensitivity, families and names are left out.
   What a model is called plays no part: sequence masked by models named Unknown counts like any other, for every tool. Simple repeats found by the annotator, tandem arrays found by Tandem Repeats Finder and satellites of the reference are left out on both sides. Models of rRNA or tRNA count as false, since the references hold none.
   The judge is a program of ours. It is not told which tool reported a place, but it asks much the same question as refrain, whether independent copies end together, and its rules were set on rice and fly, where refrain was developed. It may thus favour refrain, so precision against the library as it stands comes first, and how often the judge accepts known copies and random sequence is given beside it (`controls.tsv`). No person has checked its verdicts; the places are published without their origin (`blind.txt`), so that anyone can.
5. **Families** recovered whole, with the original script of the RepeatModeler2 paper, after LTR elements of every library are taken apart by the same rule. The script gives each place to one curated family, so that of two sister subfamilies which a tool joins into one model one counts as absent. This is so for every tool, and is left as it is.
6. **The library by itself:** models that repeat one another (satellites compared in every phase and on both strands), multiples of one unit, joined families, host genes among the models, ends that stop too early. refrain was built to do well here, so these explain results but are no headline.
7. **Time and memory** on the same nodes with the same number of threads. Memory is what all processes of a job hold together, looked at every second, without the files that the system keeps in memory. Where the batch system gives a job no control group of its own, memory is not compared: the largest single process, all that is known then, makes programs that start many processes look small.

## Fairness
- **The main figure measures what refrain was built for:** three of its stages do nothing but give coding sequence back to genes, while RepeatModeler2 leaves host genes to a later clean-up. It is no test of RepeatModeler2 on its own ground, but of what a user has in hand before gene prediction. A program that masks nothing would do best in it, so it counts only together with the sensitivity, the transposon genes left visible (group 5) and gene prediction, which charges both errors. Arm E gives RepeatModeler2 the usual clean-up.
- **Evidence that refrain has met.** Swiss-Prot was a filter when its second set of protein profiles was made: profiles that match host proteins were dropped (the hold-out sets leave out the order of the genome there, too). And during development host genes were told from transposon genes with the profiles of REXdb, on other genomes; refrain contains none of these profiles, but its weights were fitted with those labels. OrthoDB and BUSCO, which decide most of groups 1 to 3, played no part in its making. The figure is therefore also given for each group alone.
- **The hold-out concerns the protein profiles only.** The weights and rules of refrain were fitted on Citrus, rice, fly, worm, *Arabidopsis* and simulated genomes and are the same everywhere. Three sealed genomes are related to these at the level of an order or closer: *C. briggsae* (genus of the worm), maize (family of rice) and *Aedes* (order of the fly). For maize the ends and lengths of the elements in the curated library had also been measured when refrain was designed; the genome itself had not been used. The count without these three is given beside the claim. The mouse shares its oldest repeats with the human genome, which was used in development, too.
- The reference is annotated by RepeatMasker, as arms A and B are, so they share its limits and edges, while arm C is charged for every difference. The step from arm B to arm C contains this handicap.
- refrain's protein profiles contain sequences from Dfam, Repbase and the Citrus library, from which the references come too. The main result (`holdout`) therefore uses profiles rebuilt without the order of species that the genome belongs to, and without viruses, whose hosts the taxonomy does not tell. The 445 Pfam families (170 of transposons, 275 of host genes) stay as they are. Pfam is built from proteins of all organisms, those of the sealed genomes included, so refrain has seen relatives of their genes in this form; a user with a new genome has the same Pfam, but no proteins of that genome in it. The shipped profiles are reported beside it, and so is `none`, the set built again with nothing left out, which shows what building again changes by itself. Runs with these names take no other options.
- RepeatModeler2 was tested by its authors on zebrafish, fly and rice, and names families with curated Dfam entries, among them those of zebrafish. Names are scored last, and compared with both tools as shipped (`shipped.own` against `rm2`), since both then know the species.
- The *Zymoseptoria* library grew out of RepeatModeler2 output and the *Blumeria* library out of EDTA; both were then curated by hand.
- Before refrain runs on a sealed genome, `freeze.sh` fixes its version, all scripts, the hold-out profiles, the reference libraries, the gene groups and the libraries of RepeatModeler2 made by then, with a date and checksums, which are published. If one of these files differs later, the sealed genomes are locked again. A crash may be repaired and is reported; every start is noted in `sealed_runs.tsv`, which is published with the results. A repair makes a new version, with which all sealed genomes are run again.
- Arms have fixed names (`eval/hpc/arms.sh`), and so have the pairs that are judged. The runs of one arm are joined to their median. Where a hold-out run is missing on a genome that is not sealed, the shipped profiles take its place and the output says so; on sealed genomes they never do.
- NCBI masks a genome before it aligns transcripts and proteins, human and mouse with RepeatMasker and Dfam, all others with WindowMasker, and drops gene models that resemble transposons ([process](https://www.ncbi.nlm.nih.gov/refseq/annotation_euk/process/), [release notes](https://www.ncbi.nlm.nih.gov/refseq/annotation_euk/release_notes/)). Nine of the twelve sealed gene sets come from there, so real genes in repeats may be missing, for the mouse because of the very library that serves as reference for repeats. Hiding such a gene costs no tool anything, while predicting it counts as wrong; that is harder on the tool that hides less.
- The rules for the gene groups were chosen on seen genomes. Their checksum stands in the summary of every genome and is published with the freeze. The finished searches are kept, so that anyone can apply the rules again (`gene_groups.py KEY THREADS --rules`).
- Group 4 (unclear) holds half of the genes of *Puccinia* (52 %), *Plasmodium* (50 %), *C. briggsae* (49 %) and the worm (44 %), but 3 to 23 % in the other genomes, apart from rice (39 %, whose gene file names many transposons). These four are the genomes with the fewest relatives: outside its own genus OrthoDB 12 has two genera of the order of *Puccinia*, one of that of *Plasmodium* and four of that of the two worms. Nearly all of these genes lack relatives in two other genera, and the genes of the worm, which has as many, are well studied. So the group says how much is known around a genome, not that its genes are bad. The rules stay as they are; in these genomes groups 1 to 3 speak for fewer genes (6,073 in *Puccinia*), and group 4 is reported beside them.
- Where a rule could be set either way, the one harder on refrain was taken, or both figures are given.

## Scoring used during development
`eval/library_eval.py`, `eval/gene_set.py` and `eval/independent.py`, on which [RESULTS.md](RESULTS.md) rests, play no part here. The second drops genes that the reference covers by half, and the third lets RepeatModeler2 confirm refrain but not the reverse.

## Jobs
Scripts are in [`eval/hpc`](../eval/hpc); `W` is the folder that everything is written to.

| Step | Script | Needs refrain |
|---|---|---|
| Programs, versions fixed: environments `tetools` and `score` | `install.sh` | no |
| Genomes: nuclear sequences, upper case, one file for all tools | `prepare.py` | no |
| Curated libraries | `references.sh` | no |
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
| Gene prediction, first on the unmasked genome under the name `none` (no mask; not the profiles of that name) | `predict.sh` | only for its own masks |
| Measures 1 and 2 | `gene_scores.sh` | only for its own arms |
| Programs and proteins for the judge | `install_score.sh` | no |
| Measures 4 to 7 | `score.sh` | only for its own arms |
| Measure 3 | `score_sim.sh` | only for its own arms |
| Everything fixed, before the first run on a sealed genome | `freeze.sh` | its program |
| All genomes in one table; the claim with its verdict | `summary.py`, `summary.py OUT --claim` | no |
| Tests of the scoring, and of the lock, on made-up data | `test_score.py`, `test_genes.py`, `test_lock.py` | no |

**The lock.** A genome of role `sealed` or `sim_sealed` is locked until `freeze.sh` has written `$W/code/frozen`, and again whenever that file does not name the commit of `$W/code/refrain.version` or one of the files whose checksums stand in it has changed. While it is locked, `refrain.sh` does not run on it, the scoring takes only the arms made without refrain, and `mask.sh`, `clean_library.sh`, `predict.sh` and every scoring program refuse files of refrain's runs on it, also when called by hand. Afterwards it still gets only the runs named in the table, and `$W/refrain/sealed_runs.tsv` keeps the time of every start, so that a run repeated after a crash can be reported. This guards against mistakes, not against intent: it knows files by their folders, so a copy elsewhere, or a program started without these scripts, is not seen.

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
