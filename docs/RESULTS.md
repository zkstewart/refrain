# Benchmark results

27 December 2026. AMD Ryzen 7 7700X, 16 threads, on a machine shared with other work. The full scores per genome are in [results/](results/). Reproduce with `eval/bench.sh NAME OUTDIR`; scoring is `eval/evaluate.py` (bases), `eval/cds.py` (genes) and `eval/library_eval.py` (families).

**How to read this.** Every run starts from the genome alone. The references are RepeatMasker runs with curated libraries (Arabidopsis: the TAIR10 annotation). They are not complete truth, so "precision" is a lower bound (measured below). Simple repeats and local tandem duplications are left out on both sides, because most references omit them. "Before" is the version of 26 December, which did not yet have the stages that give host genes back.

## Whole genomes

| Genome | Size (Mb) | Sensitivity | Precision | F1 (before) | Order right (before) | Superfamily right (before) | Time | Memory |
|---|---|---|---|---|---|---|---|---|
| *D. melanogaster* (dm6) | 144 | 95.5 % | 96.0 % | **0.957** (0.955) | 98.5 % (98.5) | 98.4 % (98.4) | 4.8 min | 1.2 GB |
| Citrus 14Q044 hap1 | 308 | 93.8 % | 93.1 % | **0.935** (0.935) | 93.0 % (93.0) | 91.2 % (91.1) | 16.5 min | 2.6 GB |
| Rice (MSU7) | 374 | 91.9 % | 93.2 % | **0.926** (0.926) | 97.8 % (97.7) | 96.7 % (96.7) | 25.0 min | 3.3 GB |
| Human chr1 (T2T-CHM13) | 248 | 79.6 % | 97.0 % | **0.875** (0.873) | 98.3 % (98.3) | 98.2 % (98.2) | | 1.9 GB |
| Human chr19 (T2T-CHM13) | 62 | 81.9 % | 95.6 % | **0.882** (0.877) | 88.3 % (88.3) | 96.9 % (96.9) | | 0.7 GB |
| Human chr21 + chr22 (hg38) | 97 | 75.7 % | 95.9 % | **0.846** (0.846) | 98.2 % (98.1) | 98.8 % (98.8) | 5.5 min | 1.0 GB |
| *A. thaliana* (TAIR10) | 120 | 69.0 % | 82.2 % | **0.751** (0.751) | 91.5 % (91.0) | 92.3 % (91.8) | 4.8 min | 1.2 GB |
| *C. elegans* (ce11) | 100 | 82.8 % | 68.4 % | **0.749** (0.749) | 86.3 % (86.5) | 70.3 % (70.8) | 4.4 min | 1.0 GB |
| Human, complete, version of 26 December | 3,117 | 82.6 % | 95.3 % | **0.885** | 91.0 % | 91.0 % | 6 h 35 min | 22.3 GB |

Times are those of 26 December, one genome at a time on 16 threads; the present version was run on several genomes at once and used the same processor time within 8 % (chr21 + 22: less).

"Right" counts bases that both sides classify; for superfamilies, those where both name one. Sequence called `Unknown` is 5.1 Mb in rice and 3.9 Mb in Citrus.

**The goal of F1 0.95** is met in fly. It is not met in Citrus and rice against their references as they stand; see "Are the false positives false?" for how much of the gap is the references'.

**The fly and worm references are new.** The UCSC tracks used before date from old libraries; RepeatMasker was run again (`-s`) with the curated part of Dfam 4.0. That alone raised fly F1 from 0.920 to 0.956 for the same prediction. The old and the new prediction are compared on the new reference here.

**What was tuned on what.** Thresholds and the confidence model were developed on Citrus, rice, fly and simulations. The stages for host genes were developed on fly, rice, Citrus and human chr19. Worm, Arabidopsis, human chr1 and chr21/22 were not used for fitting, but their results were looked at while these stages were built, and faults seen there were fixed: they are checks, not a blind test. The model separates real from false families in a genome left out of its fit with AUC 0.90 (Citrus), 0.90 (rice) and 0.88 (fly); weighted by bases 0.98, 0.96 and 0.98.

## Masked genes

Host genes hidden from gene prediction are the error that counts most. Everything that the masked genome shows in lower case counts here: interspersed repeats, satellites, tandem arrays, simple repeats and low-complexity sequence. "Half" is the number of genes that lose at least half of their coding sequence.

| Genome | Coding sequence hidden, before | Now | Curated reference | Half, before | Now | Reference |
|---|---|---|---|---|---|---|
| Fly | 1.43 % | **0.15 %** | 1.93 % | 116 | **26** of 13,942 | 9 |
| Rice | 1.99 % | **0.79 %** | 4.40 % | 107 | **70** of 25,233 | 50 |
| Citrus | 1.02 % | **0.27 %** | (lists no simple repeats) | 119 | **35** of 20,550 | |
| Human chr19 | 13.86 % | **1.00 %** | 2.41 % | 210 | **6** of 1,391 | 3 |
| Human chr1 | 2.66 % | **0.72 %** | 1.58 % | 33 | **2** of 2,000 | 1 |
| Human chr21 + 22 | 2.18 % | **1.89 %** | 2.16 % | 16 | **11** of 758 | 10 |
| Arabidopsis | 1.48 % | **0.64 %** | (lists no simple repeats) | 421 | **247** of 27,143 | |
| Worm | 0.74 % | **0.25 %** | 0.74 % | 126 | **59** of 19,990 | 6 |
| Human, complete | 3.95 % | not run yet | 1.77 % | 595 | not run yet | 47 |

Interspersed repeats and satellites alone, the part in which tools differ most:

| Genome | Before | Now | Curated reference | Half, before | Now |
|---|---|---|---|---|---|
| Fly | 0.53 % | **0.13 %** | 0.31 % | 49 | **23** |
| Rice | 0.81 % | **0.74 %** | 0.98 % | 83 | **69** |
| Citrus | 0.57 % | **0.26 %** | 1.37 % | 106 | **34** |
| Human chr19 | 12.97 % | **0.83 %** | 0.86 % | 204 | **5** |
| Human chr1 | 1.87 % | **0.52 %** | 0.62 % | 24 | **0** |
| Human chr21 + 22 | 0.94 % | **1.31 %** | 0.71 % | 7 | **5** |
| Arabidopsis | 0.67 % | **0.59 %** | | 283 | **227** |
| Worm | 0.23 % | **0.23 %** | 0.10 % | 58 | **57** |

- **All in all less coding sequence is hidden than by the curated reference, but more whole genes** in fly, worm and rice.
- **The figure of chr21 + 22 rose** because of one gene, LOC124905153: 6.5 kb of 1.1 Mb. It is a predicted gene on an array of 27 bases, whose copies gain stop codons as often as chance brings them, so nothing but its open reading frame speaks for a protein, and true satellites have such frames too. The version before left it visible.
- **What remains.** Fly: the tandem copies of *Sdic* and *sw*, and nine genes on one family around *AnxB10*. Human: genes of keratin-associated proteins, *FAM246*, parts of zinc fingers (*ZNF70*, *ZNF101*). Arabidopsis: about 40 genes on two families called Gypsy and L1, which may be old transposons. Rice: 14 genes on one Copia family.
- **The price** is repeats left visible: sensitivity fell by 0.04 (human chr21 + 22) to 0.4 points (Arabidopsis).

*Host genes* are what counts here, not all gene models: gene predictions contain transposons, and in Citrus also hundreds of single-exon models on satellites. Models with transposon domains (REXdb) are left out, and in Citrus and rice also those without a homologue among the non-transposon proteins of Arabidopsis (`eval/gene_set.py`, `eval/conserved.py`). Also left out are genes that the reference covers by half or more, so except for the complete human genome and its chromosomes 1 and 19 the reference can have almost no half-masked gene as an interspersed repeat. The transposon-domain rule removes some real host genes as well (telomerase, HP1, *PEG10*-like genes), and refrain masks part of them; the set for the complete human genome (and chr1, chr19) has neither filter. The chr21 + 22 figure rests on 1.1 Mb of genes: two duplicated gene families make up half of it.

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
| Synthetic families | 94.7 % | 99.8 % | 0.972 | 0 |
| Fly-like, with real curated elements | 87.7 % | 99.9 % | 0.934 | 0 |
| Rice-like, with real curated elements | 92.0 % | 99.8 % | 0.957 | 0 |

A further simulated genome holds genes that look like repeats: 27 genes of zinc fingers, 36 genes in tandem arrays, polyubiquitin, collagen, 30 members of a dispersed gene family, and 260 ordinary ones, among 40 elements and 24 satellites, half of these with an open reading frame. No base of any gene is masked, and at least 99.96 % of the repeats are.

What is missed in the first three are families with few copies. `--min-confidence 0.7`, the default before, finds 1 to 3 % more in genomes this small, and accepts one false family of 242 bp in the genome without repeats.

## A 3.1 Gb genome

The complete human genome (T2T-CHM13, 3,117 Mb) against its RepeatMasker annotation, with the version of 26 December: F1 0.885, sensitivity 82.6 %, precision 95.3 %, per chromosome F1 0.873 to 0.915. 6 h 35 min, 22.3 GB. It was scored chromosome by chromosome with the functions of `eval/evaluate.py`. Two faults showed that the smaller genomes had hidden:

- **Host genes.** 2.94 % of coding sequence was masked as an interspersed or satellite repeat. One family caused 39 % of that: the 84-base unit of C2H2 zinc fingers, taken for a satellite, which hid at least half of 260 genes. Most of the rest were gene families with many copies (NBPF, ANKRD, FAM90A and others). Both are addressed since; chromosomes 1 and 19 above show by how much.
- **Names.** The order is right for 91.0 % of bases, against 98.1 % on chr21 + 22. Names from proteins are wrong for 0.7 % of bases, names from a family's own ends for 37 %: about a dozen Alu variants are called LINE or DNA transposon.

## Weak points

- **Some host genes** made of repeated units or in recent tandem copies are still masked; see "Masked genes".
- **Long families with few copies in large genomes** can be missed: chance matches use up the search budget. Shown on simulated genomes; the loss on real ones is not measured.
- **Worm and Arabidopsis.** About a third of worm predictions are not in its reference, and I did not establish how many are real. In Arabidopsis most of the loss is old, fragmented Helitrons.
- **Old copies** limit human sensitivity: beyond 30 % divergence only about 70 % of bases are found even with a perfect library.
- **Where a consensus is missing a variant**, copies are found only in part. Most of what is missed in Citrus and rice lies next to a part that was found.
- **Young families in tiny genomes** (few copies, no structure) cannot be told from duplications and are left out.
- **Fragmented assemblies** lose some precision, because duplications spread over many contigs look independent.
- Citrus labels need care: that reference has five SINE sequences while at least 12 families exist (see [research/nonltr.md](research/nonltr.md)), so correct SINE calls count as errors there.
