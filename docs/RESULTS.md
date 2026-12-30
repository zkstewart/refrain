# Benchmark results

28 December 2026. AMD Ryzen 7 7700X, 16 threads, on a machine shared with other work. The full scores per genome are in [results/](results/). Reproduce with `eval/bench.sh NAME OUTDIR`; scoring is `eval/evaluate.py` (bases), `eval/cds.py` (genes) and `eval/library_eval.py` (families).

**How to read this.** Every run starts from the genome alone. The references are RepeatMasker runs with curated libraries (Arabidopsis: the TAIR10 annotation). They are not complete truth, so "precision" is a lower bound (measured below). Simple repeats and local tandem duplications are left out on both sides, because most references omit them. "Before" in the first table is the version of 27 December, before the work on sensitivity (step 2 of the [plan](PLAN.md)). In the tables of masked genes it is the version of 26 December, which did not yet give host genes back.

## Whole genomes

| Genome | Size (Mb) | Sensitivity | Precision | F1 (before) | Order right (before) | Superfamily right (before) | Memory |
|---|---|---|---|---|---|---|---|
| *D. melanogaster* (dm6) | 144 | 95.9 % | 95.6 % | **0.958** (0.957) | 98.5 % (98.5) | 98.3 % (98.4) | 1.1 GB |
| Citrus 14Q044 hap1 | 308 | 94.6 % | 92.4 % | **0.935** (0.935) | 92.2 % (93.0) | 90.3 % (91.2) | 2.7 GB |
| Rice (MSU7) | 374 | 92.3 % | 93.2 % | **0.928** (0.926) | 97.3 % (97.8) | 96.7 % (96.7) | 3.6 GB |
| Human chr1 (T2T-CHM13) | 248 | 79.1 % | 97.1 % | **0.872** (0.875) | 98.8 % (98.3) | 99.2 % (98.2) | 2.1 GB |
| Human chr19 (T2T-CHM13) | 62 | 82.4 % | 95.6 % | **0.885** (0.882) | 97.6 % (88.3) | 98.2 % (96.9) | 0.7 GB |
| Human chr21 + chr22 (hg38) | 97 | 75.7 % | 97.1 % | **0.850** (0.846) | 98.9 % (98.2) | 99.5 % (98.8) | 0.8 GB |
| *A. thaliana* (TAIR10) | 120 | 70.3 % | 82.3 % | **0.758** (0.751) | 90.9 % (91.5) | 92.1 % (92.3) | 1.1 GB |
| *C. elegans* (ce11) | 100 | 84.4 % | 68.9 % | **0.759** (0.749) | 86.7 % (86.3) | 68.4 % (70.3) | 0.9 GB |
| Human, complete (T2T-CHM13) | 3,117 | 82.5 % | 96.1 % | **0.888** (0.885) | 92.4 % (91.0) | 92.5 % (91.0) | 34.1 GB |

**Time.** On 26 December, one genome at a time on 16 threads: fly 4.8 min, worm 4.4, Arabidopsis 4.8, Citrus 16.5, rice 25.0, complete human genome 6 h 35 min. The present version was run on several genomes at once, so only processor time can be compared with the version before: 9 to 13 % less in fly, Arabidopsis and worm, 7 to 26 % more in rice, chr19 and chr21 + 22, and 44 to 48 % more in Citrus and chr1. Part of the increase may come from the sharing.

**What step 2 changed.** A search no longer spends its budget on chance matches, and families that share a core with a better one keep what is their own. Sensitivity rose by 0.4 to 1.6 points in six of eight genomes, stayed level on chr21 + 22 and fell by 0.5 points on chr1. Most of the names that were wrong on chr19 are gone: 0.7 Mb instead of 3.8 Mb. The price is more families without a name. On chr20, on which versions of the naming rule were compared, 1.3 % fewer bases have the right name and about as many as before a wrong one. In Citrus, rice and Arabidopsis the order is right a little less often (0.5 to 0.8 points).

"Right" counts bases that both sides classify; for superfamilies, those where both name one. Sequence called `Unknown` is 4.8 Mb in rice, 3.3 Mb in Citrus and 11.6 Mb on human chr1. In worm refrain names some families more exactly (`CELE2`, `CELE42`) than the reference, which only says `DNA`; this is part of the reason for the low share of right superfamilies there.

**The goal of F1 0.95** is met in fly. It is not met in Citrus and rice against their references as they stand; see "Are the false positives false?" for how much of the gap is the references'.

**The fly and worm references are new.** The UCSC tracks used before date from old libraries; RepeatMasker was run again (`-s`) with the curated part of Dfam 4.0. That alone raised fly F1 from 0.920 to 0.956 for the same prediction. The old and the new prediction are compared on the new reference here.

**What was tuned on what.** Thresholds and the confidence model were developed on Citrus, rice, fly and simulations. The stages for host genes were developed on fly, rice, Citrus and human chr19. Worm, Arabidopsis, human chr1 and chr21/22 were not used for fitting, but their results were looked at while these stages were built, and faults seen there were fixed: they are checks, not a blind test. The model separates real from false families in a genome left out of its fit with AUC 0.90 (Citrus), 0.90 (rice) and 0.88 (fly); weighted by bases 0.98, 0.96 and 0.98.

## Masked genes

Host genes hidden from gene prediction are the error that counts most. Everything that the masked genome shows in lower case counts here: interspersed repeats, satellites, tandem arrays, simple repeats and low-complexity sequence. "Half" is the number of genes that lose at least half of their coding sequence.

| Genome | Coding sequence hidden, before | Now | Curated reference | Half, before | Now | Reference |
|---|---|---|---|---|---|---|
| Fly | 1.43 % | **0.13 %** | 1.93 % | 116 | **20** of 13,942 | 9 |
| Rice | 1.99 % | **0.77 %** | 4.40 % | 107 | **46** of 25,233 | 50 |
| Citrus | 1.02 % | **0.27 %** | (lists no simple repeats) | 119 | **38** of 20,550 | |
| Human chr19 | 13.86 % | **0.91 %** | 2.41 % | 210 | **3** of 1,391 | 3 |
| Human chr1 | 2.66 % | **0.60 %** | 1.58 % | 33 | **2** of 2,000 | 1 |
| Human chr21 + 22 | 2.18 % | **1.66 %** | 2.16 % | 16 | **9** of 758 | 10 |
| Arabidopsis | 1.48 % | **0.60 %** | (lists no simple repeats) | 421 | **231** of 27,143 | |
| Worm | 0.74 % | **0.24 %** | 0.74 % | 126 | **50** of 19,990 | 6 |
| Human, complete | 3.95 % | **1.32 %** | 1.77 % | 595 | **128** of 19,332 | 48 |

Interspersed repeats and satellites alone, the part in which tools differ most:

| Genome | Before | Now | Curated reference | Half, before | Now |
|---|---|---|---|---|---|
| Fly | 0.53 % | **0.11 %** | 0.31 % | 49 | **17** |
| Rice | 0.81 % | **0.71 %** | 0.98 % | 83 | **45** |
| Citrus | 0.57 % | **0.26 %** | 1.37 % | 106 | **37** |
| Human chr19 | 12.97 % | **0.72 %** | 0.86 % | 204 | **2** |
| Human chr1 | 1.87 % | **0.41 %** | 0.62 % | 24 | **0** |
| Human chr21 + 22 | 0.94 % | **1.01 %** | 0.71 % | 7 | **2** |
| Arabidopsis | 0.67 % | **0.55 %** | 0.48 % | 283 | **212** |
| Worm | 0.23 % | **0.21 %** | 0.10 % | 58 | **48** |

- **All in all less coding sequence is hidden than by the curated reference, but more whole genes** in fly and worm. In rice it is now fewer (46 against 50).
- **The figure of chr21 + 22 is higher than before** because of one gene, LOC124905153: 6.5 kb of 1.1 Mb. It is a predicted gene on an array of 27 bases, whose copies gain stop codons as often as chance brings them, so nothing but its open reading frame speaks for a protein, and true satellites have such frames too. The version before left it visible.
- **What remains.** Fly: the tandem copies of *Sdic* with their neighbours *AnxB10* and *sw*, nine genes on one family. Human: genes of keratin-associated proteins, *ZNF70*, *ZNF101*. Arabidopsis: 46 genes on two families, one of them an LTR element, which may be old transposons. Rice: 14 neighbouring genes on one family.
- **The price** is repeats left visible. The stages of 27 December cost 0.04 (human chr21 + 22) to 0.4 points of sensitivity (Arabidopsis). Giving back single pieces of a family, added since, leaves about 30 kb of reference repeats visible in rice for each kb of coding sequence it frees, and about 9 kb in Citrus.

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

The complete human genome (T2T-CHM13, 3,117 Mb) against its RepeatMasker annotation, run again on 29 December with the version after step 2: F1 0.888, sensitivity 82.5 %, precision 96.1 %. It took 13 h 4 min and 34.1 GB on 24 threads of a cluster node; the version of 26 December took 6 h 35 min and 22.3 GB on the 16 threads of another machine. It was scored in five groups of chromosomes with `eval/evaluate.py` and `eval/cds.py`.

- **Host genes.** The coding sequence hidden fell from 3.95 % to 1.32 %, less than the curated reference hides (1.77 %). Genes hidden by half fell from 595 to 128, still more than the 48 of the reference. That is worse than chromosomes 1 and 19 on their own suggest (5 genes together). The largest cause seen is again a unit of zinc fingers taken for a satellite (`sat714_83`): on the eleven chromosomes looked at family by family it hides 49 of 215 kb. Shorter proteins of repeated units, such as keratin-associated ones, follow.
- **Names.** The order is right for 92.4 % of bases, against 97.6 to 98.9 % on single chromosomes. Rules that work on one chromosome work less well on the whole genome.

## Weak points

- **Some host genes** made of repeated units or in recent tandem copies are still masked; see "Masked genes".
- **Worm and Arabidopsis.** About a third of worm predictions are not in its reference, and I did not establish how many are real. In Arabidopsis most of the loss is old, fragmented Helitrons.
- **Old copies** limit human sensitivity: beyond 30 % divergence only about 70 % of bases are found even with a perfect library.
- **Where a consensus is missing a variant**, copies are found only in part. Most of what is missed in Citrus and rice lies next to a part that was found.
- **Young families in tiny genomes** (few copies, no structure) cannot be told from duplications and are left out.
- **Fragmented assemblies** lose some precision, because duplications spread over many contigs look independent.
- Citrus labels need care: that reference has five SINE sequences while at least 12 families exist (see [research/nonltr.md](research/nonltr.md)), so correct SINE calls count as errors there.
