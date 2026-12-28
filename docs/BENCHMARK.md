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
3. **Simulated genomes** made with other people's programs (GARLIC, TEgenomeSimulator), including sequence without repeats.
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
| Gene groups, simulated genomes | to be written | no |
| Gene prediction | to be written | only for its own masks |

`rm2.sh` checks each run, because RepeatModeler2 reports success even if its last steps failed, and version 2.0.9 can lose the LTR families it found. A run cut off by a time limit is not resumed: the program would then sample another amount of sequence.
