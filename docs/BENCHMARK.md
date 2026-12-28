# Benchmark against RepeatModeler2

Plan of 28 December 2026, written before any run was scored. The question: on genomes that played no part in its development, does refrain hide fewer genes than RepeatModeler2 followed by RepeatMasker, and find as many repeats?

## What is compared
Every library is applied with the same RepeatMasker and the same options, so that the library and the annotation can be judged apart.

| Arm | Library | Annotation | Shows |
|---|---|---|---|
| A | RepeatModeler2 | RepeatMasker | the usual way |
| B | refrain | RepeatMasker | A against B: the libraries |
| C | refrain | refrain | B against C: the annotation; A against C: what users get |
| D | curated | RepeatMasker | the reference |
| E | RepeatModeler2 without models that match host proteins | RepeatMasker | whether a common clean-up step does the same as refrain |

RepeatModeler2 runs as its authors advise: version 2.0.9, `-LTRStruct`, full sample size, with the versions of the other programs that matter as in their container `dfam/tetools:2.01` (RepeatMasker 4.2.6, RMBlast 2.17.1, LTR_retriever 2.9.0, RepeatAfterMe 0.0.7, only curated Dfam 4.0). It samples the genome at random, so it gets three seeds where time allows; median and range are reported, never the best run. refrain gets the same number of disturbed runs (sequences in another order and strand).

## Genomes
[`eval/hpc/genomes.tsv`](../eval/hpc/genomes.tsv) lists them with their sources.

| Role | Genomes | Use |
|---|---|---|
| sealed | *Zymoseptoria tritici*, *Puccinia triticina*, *Caenorhabditis briggsae*, *Medicago truncatula*, Pacific oyster, *Hydra vulgaris*, medaka, zebrafish, *Xenopus tropicalis*, *Aedes aegypti*, maize, mouse | the result. refrain runs on them once, after it is frozen |
| open | *Blumeria hordei*, *Anopheles coluzzii*, *Nematostella vectensis*, sorghum, chicken | new to refrain; for finding faults from now on |
| control | *Saccharomyces cerevisiae*, *Plasmodium falciparum* | hardly any transposons, so that what is masked in genes is wrong |
| seen | fly, worm, *Arabidopsis*, rice, Citrus, human | used during development; reported apart |

Twelve sealed genomes from plants, animals and fungi allow a paired test: six in the same direction give p = 0.03, eight 0.008.

*Left out on purpose:* rice weevil and ticks have thousands of "curated" families in Dfam, but these are largely output of RepeatModeler. Wheat exceeds the 4.3 Gb that refrain can address.

## What is measured, most convincing first
1. **Gene prediction** on each masked genome (BRAKER with proteins only, and AUGUSTUS with fixed parameters), scored against the reference genes. Its truth owes nothing to repeat libraries, and it charges both errors: genes hidden, and transposons called genes.
2. **Coding sequence hidden**, counted from the lower case letters of the masked genome, so that no tool's file format matters. Genes are sorted beforehand by evidence that neither tool nor reference library supplies: (1) universal single-copy genes; (2) gene families with many members and relatives in other genera, the real test; (3) other genes with relatives; (4) genes without relatives; (5) genes with transposon domains. Groups 1 to 3 count as wrongly masked, 5 as rightly masked, and 4 is shown apart, because such models are often faulty.
3. **Simulated genomes** made with other people's programs, including sequence without repeats (see *Simulated genomes* below).
4. **Bases against the curated library.** Libraries are incomplete, so precision is given as a range: as it stands, and corrected after judging equal random samples of what only one tool reports, blind to which tool it was.
5. **Families** recovered whole, with the original script of the RepeatModeler2 paper.
6. **The library by itself:** models that repeat one another (satellites compared in every phase and on both strands), multiples of one unit, joined families, host genes among the models, ends that stop too early. refrain was built to do well here, so these explain results but are no headline.
7. **Time and memory** on the same nodes with 24 threads.

## Fairness
- refrain's protein profiles contain sequences from Dfam, Repbase and the Citrus library, from which the references come too. The main result therefore uses profiles rebuilt without the tested group; the shipped version is reported beside it.
- RepeatModeler2 was tested by its authors on zebrafish, fly and rice, and names families with curated Dfam entries, among them those of zebrafish. Names are scored last.
- The *Zymoseptoria* library grew out of RepeatModeler2 output and the *Blumeria* library out of EDTA; both were then curated by hand.
- Before refrain runs on a sealed genome, its version, all command lines, the gene groups and the scoring code are fixed and published with a date. A crash may be repaired, and is reported.
- The claim to be tested: on the sealed genomes refrain hides less coding sequence of groups 1 to 3 than the median run of RepeatModeler2, with a sensitivity at most 0.03 lower. If either part fails, that is the result.

## Known faults of the present scoring, to be repaired first
- Repaired: `eval/library_eval.py` split LTR elements only in refrain's libraries. It now splits those of every library by comparing each element with itself.
- `eval/gene_set.py` drops genes that the reference covers by half, so that the reference looks better than it is.
- `eval/independent.py` lets RepeatModeler2 confirm refrain but not the reverse.

## Jobs
Scripts are in [`eval/hpc`](../eval/hpc); `W` is the folder that everything is written to.

| Step | Script | Needs refrain |
|---|---|---|
| Programs, versions fixed | `install.sh` | no |
| Genomes: nuclear sequences, upper case, one file for all tools | `prepare.py` | no |
| Curated libraries | `references.py` | no |
| RepeatModeler2, every genome and seed | `rm2.sh` | no |
| RepeatMasker, every library | `mask.sh` | arms A, D, E: no |
| Gene groups | to be written | no |
| Simulated genomes | `simulate.sh` | no |
| Gene prediction | to be written | only for its own masks |

### Simulated genomes
`eval/hpc/simulate.sh` makes them. Background, evolution of families and copies, and planting are done by programs written
by other people; choosing the families, planting host genes and keeping the truth are ours. Age and completeness of the
copies are measured from the finished sequence. Genomes land in `$W/genomes/sim_STYLE_rN/` beside their truth, so
`rm2.sh` and `mask.sh` read them like any other genome; `score_sim.sh` compares every arm with the truth. Replicate 1 is
open (role `sim_open`); replicate 2 is locked like the sealed genomes until refrain is frozen (`sim_sealed`), and is the
result. refrain uses its shipped profiles here: the families descend from elements of many orders, so there is no order to leave out.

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

`rm2.sh` checks each run, because RepeatModeler2 reports success even if its last steps failed, and version 2.0.9 can lose the LTR families it found. A run cut off by a time limit is not resumed: the program would then sample another amount of sequence.
