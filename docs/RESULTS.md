# Benchmark results

31 December 2026, run on a cluster node with 24 threads, one genome after the other; the complete human genome is a run of 1 January 2027 with the version of that day (see [below](#a-31-gb-genome)). The full scores per genome are in [results/](results/). Reproduce with `eval/bench.sh NAME OUTDIR`; scoring is `eval/evaluate.py` (bases), `eval/cds.py` (genes) and `eval/library_eval.py` (families).

**How to read this.** Every run starts from the genome alone. The references are RepeatMasker runs with curated libraries (Arabidopsis: the TAIR10 annotation). They are not complete truth, so "precision" is a lower bound (measured below). Simple repeats and local tandem duplications are left out on both sides, because most references omit them. "Before" in the first table is the version of 27 December, before the work on sensitivity (step 2 of the [plan](PLAN.md)). In the tables of masked genes it is the version of 26 December, which did not yet give host genes back.

## Whole genomes

| Genome | Size (Mb) | Sensitivity | Precision | F1 (before) | Order right (before) | Superfamily right (before) | Memory |
|---|---|---|---|---|---|---|---|
| *D. melanogaster* (dm6) | 144 | 95.9 % | 95.6 % | **0.958** (0.957) | 98.4 % (98.5) | 98.1 % (98.4) | 1.3 GB |
| Citrus 14Q044 hap1 | 308 | 94.5 % | 92.4 % | **0.935** (0.935) | 92.3 % (93.0) | 90.4 % (91.2) | 3.0 GB |
| Rice (MSU7) | 374 | 92.3 % | 93.2 % | **0.928** (0.926) | 97.4 % (97.8) | 96.9 % (96.7) | 3.8 GB |
| Human chr1 (T2T-CHM13) | 248 | 79.9 % | 96.9 % | **0.875** (0.875) | 99.4 % (98.3) | 99.5 % (98.2) | 2.7 GB |
| Human chr19 (T2T-CHM13) | 62 | 82.4 % | 95.6 % | **0.885** (0.882) | 97.9 % (88.3) | 98.5 % (96.9) | 1.1 GB |
| Human chr21 + chr22 (hg38) | 97 | 75.7 % | 97.1 % | **0.851** (0.846) | 99.0 % (98.2) | 99.6 % (98.8) | 1.2 GB |
| *A. thaliana* (TAIR10) | 120 | 70.3 % | 82.3 % | **0.758** (0.751) | 90.9 % (91.5) | 92.1 % (92.3) | 1.3 GB |
| *C. elegans* (ce11) | 100 | 84.3 % | 69.0 % | **0.759** (0.749) | 86.7 % (86.3) | 68.4 % (70.3) | 1.1 GB |
| Human, complete (T2T-CHM13) | 3,117 | 82.4 % | 96.2 % | **0.888** (0.885) | 98.6 % (91.0) | 99.2 % (91.0) | 33.7 GB |

**Time.** On 24 threads of the cluster node: worm 2.8 min, fly 3.5, Arabidopsis 3.6, human chr19 3.6, chr21 + 22 6.1, Citrus 17.6, chr1 21.5, rice 22.2; the complete human genome took 12 h 22 min. The version of 26 December, on the 16 threads of another machine, took 4.8 min for fly, 16.5 for Citrus, 25.0 for rice and 6 h 35 min for the human genome. The two machines cannot be compared directly.

**What the version of 31 December changed.** It only works on names: a last pass takes back names without proof and gives families the name of what most of their bases resemble, and new protein profiles tell the superfamilies of LINEs apart. On chr1 the order is right for 99.4 instead of 96.8 % of bases. The fault of two days before is gone there: an Alu family of 1.3 Mb called `LINE` because of its tail, and 0.8 Mb of MIR called `DNA/TcMar`. In rice, chr19 and chr21 + 22 names improve a little, in Citrus, Arabidopsis and worm hardly. What is masked stays the same in seven genomes. In fly a small difference arose before the main search (most likely from the new profiles; not traced), so that families were built in another order; F1 fell by 0.0005 and names by 0.1 points. That is chance, see [below](#how-much-is-chance).

**What step 2 changed.** A search no longer spends its budget on chance matches, and families that share a core with a better one keep what is their own. Sensitivity rose by 0.4 to 1.6 points in six of eight genomes, stayed level on chr21 + 22 and fell by 0.5 points on chr1 (since made up). Most of the names that were wrong on chr19 are gone: 0.7 Mb instead of 3.8 Mb. The price is more families without a name. On chr20, on which versions of the naming rule were compared, 1.3 % fewer bases have the right name and about as many as before a wrong one. In Citrus, rice and Arabidopsis the order is right a little less often (0.5 to 0.8 points).

"Right" counts bases that both sides classify; for superfamilies, those where both name one. Sequence called `Unknown` is 5.3 Mb in rice, 3.6 Mb in Citrus and 11.4 Mb on human chr1. In worm refrain names some families more exactly (`CELE2`, `CELE42`) than the reference, which only says `DNA`; this is part of the reason for the low share of right superfamilies there.

**The goal of F1 0.95** is met in fly. It is not met in Citrus and rice against their references as they stand; see "Are the false positives false?" for how much of the gap is the references'.

**The fly and worm references are new.** The UCSC tracks used before date from old libraries; RepeatMasker was run again (`-s`) with the curated part of Dfam 4.0. That alone raised fly F1 from 0.920 to 0.956 for the same prediction. The old and the new prediction are compared on the new reference here.

**What was tuned on what.** Thresholds and the confidence model were developed on Citrus, rice, fly and simulations. The stages for host genes were developed on fly, rice, Citrus and human chr19. Worm, Arabidopsis, human chr1 and chr21/22 were not used for fitting, but their results were looked at while these stages were built, and faults seen there were fixed: they are checks, not a blind test. The model separates real from false families in a genome left out of its fit with AUC 0.90 (Citrus), 0.90 (rice) and 0.88 (fly); weighted by bases 0.98, 0.96 and 0.98.

## Masked genes

Host genes hidden from gene prediction are the error that counts most. Everything that the masked genome shows in lower case counts here: interspersed repeats, satellites, tandem arrays, simple repeats and low-complexity sequence. "Half" is the number of genes that lose at least half of their coding sequence.

| Genome | Coding sequence hidden, before | Now | Curated reference | Half, before | Now | Reference |
|---|---|---|---|---|---|---|
| Fly | 1.43 % | **0.07 %** | 1.93 % | 116 | **14** of 13,942 | 9 |
| Rice | 1.99 % | **0.71 %** | 4.40 % | 107 | **42** of 25,233 | 50 |
| Citrus | 1.02 % | **0.22 %** | (lists no simple repeats) | 119 | **40** of 20,550 | |
| Human chr19 | 13.86 % | **0.88 %** | 2.41 % | 210 | **3** of 1,391 | 3 |
| Human chr1 | 2.66 % | **0.61 %** | 1.58 % | 33 | **2** of 2,000 | 1 |
| Human chr21 + 22 | 2.18 % | **1.59 %** | 2.16 % | 16 | **8** of 758 | 10 |
| Arabidopsis | 1.04 % | **0.19 %** | (lists no simple repeats) | 217 | **68** of 26,855 | |
| Worm | 0.74 % | **0.22 %** | 0.74 % | 126 | **42** of 19,990 | 6 |
| Human, complete | 3.95 % | **1.13 %** | 1.77 % | 595 | **119** of 19,332 | 48 |

Interspersed repeats and satellites alone, the part in which tools differ most:

| Genome | Before | Now | Curated reference | Half, before | Now |
|---|---|---|---|---|---|
| Fly | 0.53 % | **0.05 %** | 0.31 % | 49 | **11** |
| Rice | 0.81 % | **0.65 %** | 0.98 % | 83 | **41** |
| Citrus | 0.57 % | **0.21 %** | 1.37 % | 106 | **39** |
| Human chr19 | 12.97 % | **0.68 %** | 0.86 % | 204 | **2** |
| Human chr1 | 1.87 % | **0.41 %** | 0.62 % | 24 | **0** |
| Human chr21 + 22 | 0.94 % | **0.94 %** | 0.71 % | 7 | **1** |
| Arabidopsis | 0.23 % | **0.15 %** | 0.44 % | 88 | **52** |
| Worm | 0.23 % | **0.19 %** | 0.10 % | 58 | **40** |

- **The gene set of Arabidopsis has been corrected.** The TAIR10 list of transposons leaves out many genes that are transposons: 288 of the 27,143 host genes lie by half or more in repeats of Repbase and no longer count (`eval/more_repeats.py`). All figures for Arabidopsis in both tables use the new set, the older version and the reference included. With the old set the present version hides 0.58 % (0.54 % without simple repeats) and 231 genes by half.
- **What the version of 30 December changed.** It recognises more of the genes that families hide: exons by the reading frame of the piece itself, proteins made of short units, and host proteins joined to a transposon. Compared with the version of two days before, coding sequence hidden by repeats and satellites fell by 60 % in fly, 20 % in Citrus and 5 to 10 % in rice, worm, Arabidopsis, chr19 and chr21 + 22; chr1 stayed level. F1 changed by 0.001 at most, but for chr1 (+0.004, for the reason given above).
- **All in all less coding sequence is hidden than by the curated reference, but more whole genes** in fly and worm. In rice it is now fewer (42 against 50).
- **The figure of chr21 + 22 has not improved on the version of 26 December** because of one gene, LOC124905153: 6.5 kb of 1.1 Mb. It is a predicted gene on an array of 27 bases, whose copies gain stop codons as often as chance brings them, so nothing but its open reading frame speaks for a protein, and true satellites have such frames too. The version before left it visible.
- **What remains.** Fly: four genes of the *Stellate* group (`Ssl` and neighbours) under one family, and six of a group of RNA-binding genes (`CG32706` and relatives) under another; *Sdic* and its neighbours are free in this run, but not in every one. Human chromosomes: genes of keratin-associated proteins, hidden by simple repeats and tandem arrays, and *ZNF101*. Rice: 14 neighbouring genes on one family. Citrus: seven neighbouring copies of one gene, joined with a LINE in one family. They were visible two days before: refrain cuts the gene out of the family, but too short. Arabidopsis: no family hides more than six genes.
- **The price** is repeats left visible. The stages of 27 December cost 0.04 (human chr21 + 22) to 0.4 points of sensitivity (Arabidopsis). The version of 30 December left another 1 to 3 kb of reference repeats visible for each kb of coding sequence it freed (fly 0.1).

### How much is chance?

The order in which families are built depends on small things, and with it how they turn out. To see how much, sequences were shuffled and half of them turned around (chromosomes on their own: cut into 4 or 12 pieces first, or only turned around), and the results brought back to the original places. The content is the same, so all differences are chance. Genes hidden by half count everything in lower case:

| Genome | F1 | F1, shuffled | Coding sequence hidden | Shuffled | Genes hidden by half | Shuffled |
|---|---|---|---|---|---|---|
| Fly | 0.958 | 0.957 to 0.964 (4 runs) | 0.07 % | 0.05 to 0.10 % | 14 | 21, 9, 19, 13 |
| Rice | 0.928 | 0.927 | 0.71 % | 0.69 % | 42 | 46 |
| Citrus | 0.935 | 0.933 | 0.22 % | 0.20 % | 40 | 32 |
| Human chr19 | 0.885 | 0.885 to 0.889 (4) | 0.88 % | **2.40**, 1.15, 1.06, 1.18 % | 3 | 5, 2, 3, 6 |
| Human chr1 | 0.875 | 0.873, 0.872, 0.871 | 0.61 % | 0.61, 0.69, 0.74 % | 2 | 2, 6, 2 |
| Human chr21 + 22 | 0.851 | 0.850, 0.845, 0.851 | 1.59 % | 1.60, 1.56, 1.60 % | 8 | 7, 6, 7 |
| Arabidopsis | 0.758 | 0.752 to 0.758 (3) | 0.19 % | 0.20, 0.24, 0.21 % | 68 | 73, **103**, 69 |
| Worm | 0.759 | 0.756 to 0.765 (3) | 0.22 % | 0.23, 0.23, 0.25 % | 42 | 40, 42, 52 |

F1 moves by at most 0.007. The number of hidden genes moves more: from 9 to 21 in fly, and by half in one run of Arabidopsis. Differences between versions or tools that are smaller than this mean nothing. In fly most of the difference are genes in rows of copies that lie among transposons, which refrain then joins with a transposon in one family: *Mst77Y* on the Y chromosome, *Sdic*, and a group of RNA-binding genes on X. On chr19 one zinc finger gene, *ZNF112*, makes up most of the 2.4 %. (In the version of 30 December a shuffled fly run hid 35 genes; the same shuffle gives 21 now, which is chance as well.) Fly, chr19, Arabidopsis and worm were shuffled with the version of 31 December, the others with that of 30 December, which hides the same genes.

A rule added after these runs gives back what is left of a gene beside the part that was cut out of a family. Compared run by run, Citrus hides 30 genes by half as interspersed repeats instead of 39, one of three orders of the fly 12 instead of 17, and the other eleven runs (in all five genomes and three sets of human chromosomes) hide the same number; F1 moves by at most 0.0001. The rule was made after these cases in Citrus and fly, so the gain there says little about other genomes. The tables are from before it.

Two more changes followed. Rare elements are now sought in all that the finished families leave unexplained, where before everything was closed that had been hidden while families were sought (step 7 in [DESIGN.md](DESIGN.md)). And they no longer help to set the bars for host genes inside families (step 12), because the first change alone moved these bars. Fifteen runs, each compared with the same run without the change (Citrus and fly in three orders; worm, Arabidopsis and chr19 in two; rice, chr1 and chr21 + 22 in one):

| | F1, change | Genes hidden by half (everything in lower case), before / after |
|---|---|---|
| Citrus | +0.0001, 0.0000, +0.0002 | 31 / 31, 30 / 30, 31 / 31 |
| Rice | +0.0001 | 42 / 40 |
| Fly | +0.0007, +0.0005, +0.0005 | 14 / 8, 21 / 21, 14 / 14 |
| Arabidopsis | +0.0001, +0.0001 | 68 / 68, 103 / 103 |
| Worm | +0.0001, +0.0001 | 42 / 42, 52 / 51 |
| Human chr19 | +0.0002, +0.0006 | 3 / 3, 5 / 5 |
| Human chr1 | 0.0000 | 2 / 2 |
| Human chr21 + 22 | +0.0011 | 8 / 8 |
| Human, complete (1 January) | 0.0000 | 118 / 119 |

The aim was not F1 but that the same element is found whatever the order. The middle of a Helitron of Citrus with its enzymes (26.6 kb in 24 places) was blank in one of three orders and is now annotated in all; in that order it comes as three rare elements and not as one family. Of all places that the whole family holds in the other two orders, that order now covers 74 and 78 % instead of 40 and 51 %.

- **Hidden host genes do not rise.** Over the 15 runs 2.3 kb of coding sequence are newly hidden and 5.5 kb freed; eight runs hide a little more, five less (sign test: p = 0.58). No gene becomes hidden by half. In the complete human genome, run afterwards, one does: *TIGD6*, a gene that descends from a transposon, was hidden to 37 % by one rare element and is now hidden to 94 %, by another and a family of its kind. The six genes gained in one order of the fly lie in one family that the new bars happen to release; its counterparts in the other two orders stay, so this is no gain to count on. The second change was made on these fly runs.
- **Some genes lose.** Hidden anew by 100 bases or more: in one of three orders of the fly four exons of *Gprk1* (328 bases, 16 % of the gene, under a rare LINE), in one of two orders of Arabidopsis about 120 bases in each of eight resistance genes and in two other genes, in one of three orders of Citrus 142 bases of one gene. CG43088 in the fly, which may be a tamed Harbinger and is counted as a transposon gene, is hidden to 78 % in two of three orders and was free before.
- **The gain on chr21 + 22 is not new elements.** There 29 more stretches are taken for duplicated blocks. That frees 182 kb, of which 53 kb are repeats of the reference: precision rises by 0.004, sensitivity falls by 0.0007.
- **Number of rare elements.** Far fewer in plants and worm (15 instead of 74 in rice), because most of their places belong to ordinary families; fewer in human (65 instead of 91 in the complete genome, 145 kb instead of 188); in the fly 36, 44 and 44 instead of 39, 41 and 30.
- **Cost.** The second look takes 1 to 4 % of the run time and up to 12 % more memory (fly 1.32 to 1.48 GB).

*Host genes* are what counts here, not all gene models: gene predictions contain transposons, and in Citrus also hundreds of single-exon models on satellites. Models with transposon domains (REXdb) are left out, and in Citrus and rice also those without a homologue among the non-transposon proteins of Arabidopsis (`eval/gene_set.py`, `eval/conserved.py`). Also left out are genes that the reference covers by half or more, so except for the complete human genome and its chromosomes 1 and 19 the reference can have almost no half-masked gene as an interspersed repeat. The transposon-domain rule removes some real host genes as well (telomerase, HP1, *PEG10*-like genes), and refrain masks part of them; the set for the complete human genome (and chr1, chr19) has neither filter. The chr21 + 22 figure rests on 1.1 Mb of genes: two duplicated gene families make up half of it.

## Which confidence cut-off?

30 December 2026. `--min-confidence` leaves out families that are less likely than this to be real; the default is 0.8. Six genomes were annotated completely at each cut-off from 0 to 1 (`eval/confidence_sweep.sh`, `eval/confidence_sweep.py`; all figures in [results/confidence_cutoff.tsv](results/confidence_cutoff.tsv)).

![F1 and masked coding sequence at each confidence cut-off, six genomes](figures/confidence_cutoff.svg)

*Above F1, below the coding sequence of host genes masked by interspersed repeats and satellites. Shaded: within 0.005 of the best F1 of the genome; ring: the best; dashed: the default. All F1 panels span the same height. At 1.0 little but satellites is left (F1 0.06 to 0.65), so it is only in the table.*

| Cut-off | Mean F1 | Largest gap to the best F1 of a genome | Mean coding sequence masked | Genes masked by half (six genomes) | False sequence in a 6 Mb genome without repeats |
|---|---|---|---|---|---|
| 0.4 | 0.869 | 0.011 (worm) | 0.61 % | 538 | 8,729 bp |
| 0.5 | 0.870 | 0.007 (worm) | 0.57 % | 508 | 4,866 bp |
| 0.6 | 0.870 | 0.005 (worm) | 0.54 % | 473 | 1,948 bp |
| 0.7 | **0.871** | 0.006 (chr19) | 0.51 % | 440 | 242 bp |
| **0.8** | 0.870 | 0.010 (chr19) | 0.43 % | 361 | 0 |
| 0.9 | 0.867 | 0.017 (Arabidopsis) | 0.41 % | 316 | 0 |

*These runs were made before the version of 30 December and with the older gene set of Arabidopsis, so their figures for masked genes are higher than those above.*

**0.8 fails the test that was fixed beforehand.** Its F1 had to be within 0.005 of the best cut-off on every genome. It is on rice, Citrus, fly and worm, but not on Arabidopsis (0.007) and human chr19 (0.010), and resampling the genomes does not change that. Both are genomes on which the confidence model was not fitted. The rule does not name a clear successor either: judged genome by genome it gives 0.6 (by a margin of 0.00005 on worm, which is a tie), judged by the mean it gives 0.9.

- **F1 hardly depends on the cut-off** between 0.5 and 0.8, because the genomes pull in opposite directions: the best cut-off is 0.4 on chr19, 0.5 on Arabidopsis, 0.8 on rice and worm, 0.9 on Citrus and fly.
- **Masked coding sequence falls with every step.** The step from 0.7 to 0.8 costs 0.0007 of mean F1 and saves 79 genes from being masked by half; the step from 0.8 to 0.9 costs 0.0032 and saves 45. This trade was looked at after the results were known. It is the reason for 0.8 if hidden genes count most, not a proof.
- **chr19 speaks less clearly than its curve.** The rise of masked coding sequence below 0.8 is one family of zinc finger genes with a confidence of 0.78; without it, 0.6 masks 0.77 % and not 1.07 %. And a single chromosome holds few copies of each family: 86 % of the reference repeats that 0.6 adds on chr19 alone are found at 0.8 when the complete genome is annotated. How a complete human genome fares below 0.8 was not measured.
- **Simulations with complete truth favour lower cut-offs:** 0.8 is 0.015 to 0.029 below the best F1, 0.6 is 0.009 to 0.014 below ([figure](figures/confidence_cutoff_simulations.svg)). They are small genomes with few copies of each family.
- **Confidence is a ranking, not a probability.** Of the families rated 0.6 to 0.8, the references confirm 94 % on chr19, 57 % on Arabidopsis and 16 % on worm, whose reference lacks many. That is why no single cut-off suits all genomes.

## Against RepeatModeler2, on the same sequence

| | Sensitivity | Precision | F1 | Order right | Superfamily right | Host coding sequence masked |
|---|---|---|---|---|---|---|
| **Rice Chr1** | | | | | | |
| refrain | 91.4 % | 92.4 % | **0.919** | **97.3 %** | **96.1 %** | **0.68 %** |
| RepeatModeler2 library + RepeatMasker | 92.9 % | 89.9 % | 0.914 | 95.2 % | 93.0 % | 8.97 % |
| **Fly chr2L + chrX** | | | | | | |
| refrain | 95.5 % | 91.7 % | **0.935** | **97.5 %** | **97.0 %** | **1.06 %** |
| RepeatModeler2 library + RepeatMasker | 94.1 % | 91.0 % | 0.925 | 96.1 % | 96.2 % | 1.78 % |

The figures of refrain here and in the next section are those of the version of 26 December. The RepeatModeler2 libraries are the published ones, not made here. Both tools saw the whole genome. EDTA, HiTE and Earl Grey were not run. Red, which only masks, had F1 0.80 (Citrus), 0.83 (rice) and 0.52 (Arabidopsis) in the earlier round.

## Are the "false positives" false?

A second, independent tool should call sequence a repeat more often where refrain is right (`eval/independent.py`):

| Share called a repeat by RepeatModeler2 | Both | Reference only | refrain only | Neither |
|---|---|---|---|---|
| Rice Chr1 (published library) | 95.8 % | 61.7 % | **48.9 %** | 4.8 % |
| Citrus chr4 (*partial* library) | 83.7 % | 21.0 % | **21.7 %** | 0.9 % |

So sequence that only refrain reports is confirmed 10 to 25 times as often as background, and in Citrus as often as sequence that only the reference reports. If the confirmed part counts as real, F1 is 0.938 on rice Chr1 (instead of 0.918) and 0.948 on Citrus chr4 (instead of 0.941). The Citrus library holds the 343 families of the first three rounds of RepeatModeler 2.0.9; the run was stopped after round three because the fourth alone was estimated at 12 hours. It is no measure of what RepeatModeler2 can do on Citrus.

By family, the 11.4 Mb that the Citrus reference lacks are:

| Share | Belongs to |
|---|---|
| 39 % | families the reference itself mostly knows (further copies) |
| 21 % | families with 20 or more independent copies and sharp ends |
| 26 % | families with transposon proteins, intact LTR structure, target site duplications, satellite arrays, a retroposon tail, or similarity to a classified family |
| 15 % | families with weaker evidence only (1.7 Mb, 1 % of all predicted bases) |

## Known truth

Simulated genomes of 6 to 13 Mb with planted families of every type, plus decoys: gene families, tandem genes and segmental duplications.

| Genome | Sensitivity | Precision | F1 | Decoy families accepted |
|---|---|---|---|---|
| No repeats at all (6 Mb) | | | | 0 families, 0 bp |
| Synthetic families | 94.1 % | 99.8 % | 0.969 | 0 |
| Fly-like, with real curated elements | 87.6 % | 99.9 % | 0.933 | 0 |
| Rice-like, with real curated elements | 91.9 % | 99.8 % | 0.957 | 0 |

A further simulated genome holds genes that look like repeats: 27 genes of zinc fingers, 36 genes in tandem arrays, polyubiquitin, collagen, 30 members of a dispersed gene family, and 260 ordinary ones, among 40 elements and 24 satellites, half of these with an open reading frame. No base of any gene is masked, and at least 99.96 % of the repeats are.

What is missed in the first three are families with few copies. `--min-confidence 0.7`, the default before, finds 1 to 3 % more in genomes this small, and accepts one false family of 242 bp in the genome without repeats.

## A 3.1 Gb genome

The complete human genome (T2T-CHM13, 3,117 Mb) against its RepeatMasker annotation, run on 1 January 2027: F1 0.888, sensitivity 82.4 %, precision 96.2 %. It took 12 h 22 min and 33.7 GB on 24 threads of a cluster node. All figures are from this one run; before, the names came from a pass applied to a finished run. It was scored in five groups of chromosomes with `eval/evaluate.py` and `eval/cds.py`.

- **Host genes.** The coding sequence hidden fell from 1.32 % in the run of 29 December to 1.13 % (3.95 % on 26 December), less than the curated reference hides (1.77 %). Genes hidden by half fell from 128 to 119 (595 before), still more than the 48 of the reference. The zinc fingers are free: of 620 such genes 3 are hidden by half, 28 before. But 25 of the 119 are copies of *GAGE* on chromosome X and of its relatives *PAGE* and *XAGE*, joined with other repeats in one family; six duplicated blocks were cut out of it, but not all of the gene. Proteins of short repeated units follow (keratin-associated ones, *NPIP*).
- **Names.** The order is right for 98.6 % of bases (92.4 % in the run of 29 December), the superfamily for 99.2 % (92.5 %). The last pass repairs most of it: 8.1 Mb of one Alu family were called a DNA transposon for a weak duplication at its ends, and 10.6 Mb of old LINEs were called Helitron after one family that had this name from the ends of a part. Such a name now needs a protein of its kind somewhere in the genome. It was chosen on an earlier run of this genome, among others, so another mammal may gain less; in Citrus it costs 0.7 Mb of true Helitrons.

## Weak points

- **Some host genes** made of repeated units or in recent tandem copies are still masked; see "Masked genes".
- **Worm and Arabidopsis.** About a third of worm predictions are not in its reference, and I did not establish how many are real. In Arabidopsis most of the loss is old, fragmented Helitrons.
- **Old copies** limit human sensitivity: beyond 30 % divergence only about 70 % of bases are found even with a perfect library.
- **Where a consensus is missing a variant**, copies are found only in part. Most of what is missed in Citrus and rice lies next to a part that was found.
- **Young families in tiny genomes** (few copies, no structure) cannot be told from duplications and are left out.
- **Fragmented assemblies** lose some precision, because duplications spread over many contigs look independent.
- Citrus labels need care: that reference has five SINE sequences while at least 12 families exist (see [research/nonltr.md](research/nonltr.md)), so correct SINE calls count as errors there.
