# Benchmark results

26 December 2026. AMD Ryzen 7 7700X, 16 threads, on a machine shared with other work. Raw output per genome is in [results/](results/). Reproduce with `eval/bench.sh NAME OUTDIR`; scoring is `eval/evaluate.py` (bases), `eval/cds.py` (genes) and `eval/library_eval.py` (families).

**How to read this.** Every run starts from the genome alone. The references are RepeatMasker runs with curated libraries (Arabidopsis: the TAIR10 annotation). They are not complete truth, so "precision" is a lower bound (measured below). Simple repeats and local tandem duplications are left out on both sides, because most references omit them. "Before" is the release of 25 December, scored against the same references.

## Whole genomes

| Genome | Size (Mb) | Sensitivity | Precision | F1 (before) | Order right (before) | Superfamily right (before) | Time | Memory |
|---|---|---|---|---|---|---|---|---|
| *D. melanogaster* (dm6) | 144 | 95.7 % | 95.2 % | **0.955** (0.956) | 98.5 % (93.8) | 98.4 % (93.0) | 4.8 min | 1.2 GB |
| Citrus 14Q044 hap1 | 308 | 94.0 % | 92.9 % | **0.935** (0.934) | 93.0 % (91.8) | 91.1 % (88.8) | 16.5 min | 2.6 GB |
| Rice (MSU7) | 374 | 92.0 % | 93.2 % | **0.926** (0.925) | 97.7 % (94.3) | 96.7 % (91.0) | 25.0 min | 3.3 GB |
| Human, complete (T2T-CHM13) | 3,117 | 82.6 % | 95.3 % | **0.885** | 91.0 % | 91.0 % | 6 h 35 min | 22.3 GB |
| Human chr21 + chr22 | 97 | 75.8 % | 95.7 % | **0.846** (0.850) | 98.1 % (98.5) | 98.8 % (99.2) | 5.5 min | 1.0 GB |
| *A. thaliana* (TAIR10) | 120 | 69.4 % | 81.8 % | **0.751** (0.747) | 91.0 % (89.1) | 91.8 % (90.2) | 4.8 min | 1.2 GB |
| *C. elegans* (ce11) | 100 | 82.9 % | 68.2 % | **0.749** (0.739) | 86.5 % (85.5) | 70.8 % (69.0) | 4.4 min | 1.0 GB |

"Right" counts bases that both sides classify; for superfamilies, those where both name one. Sequence called `Unknown` fell from 15.0 to 5.1 Mb in rice and is 3.9 Mb in Citrus.

**The goal of F1 0.95** is met in fly. It is not met in Citrus and rice against their references as they stand; see "Are the false positives false?" for how much of the gap is the references'.

**The fly and worm references are new.** The UCSC tracks used before date from old libraries; RepeatMasker was run again (`-s`) with the curated part of Dfam 4.0. That alone raised fly F1 from 0.920 to 0.956 for the same prediction. The old and the new prediction are compared on the new reference here.

**What was tuned on what.** Thresholds and the confidence model were developed on Citrus, rice, fly and simulations. Worm and Arabidopsis were not used for fitting. Human chr21/22 showed bugs that were then fixed. The model separates real from false families in a genome left out of its fit with AUC 0.90 (Citrus), 0.90 (rice) and 0.88 (fly); weighted by bases 0.98, 0.96 and 0.98.

## Masked genes

Coding sequence of host genes that is masked as an interspersed repeat, and genes that lose half of their coding sequence:

| Genome | Before | Now | Curated reference | Genes half masked, before | Now |
|---|---|---|---|---|---|
| Citrus | 0.86 % | **0.57 %** | 1.37 % | 155 | **106** of 20,550 |
| Rice | 1.33 % | **0.81 %** | 0.98 % | 128 | **83** of 25,233 |
| Fly | 0.83 % | **0.53 %** | 0.31 % | 53 | **49** of 13,942 |
| Arabidopsis | 1.72 % | **0.67 %** | | 512 | **283** of 27,143 |
| Worm | 0.87 % | **0.23 %** | 0.10 % | 151 | **59** of 19,990 |
| Human chr21 + 22 | 1.06 % | **0.94 %** | 0.71 % | 2 | 7 of 758 |
| Human, complete | | **2.94 %** | 0.70 % | | **522** of 19,314 (reference: 35) |

**The masked genome hides more than this table shows.** It also puts local tandem arrays, simple repeats and low-complexity sequence in lower case. Counting every masked base, on both sides:

| Genome | refrain | Curated reference | Genes half masked | Reference |
|---|---|---|---|---|
| Citrus | 1.02 % | (lists no simple repeats) | **119** | |
| Rice | 1.99 % | 4.40 % | **107** | 50 |
| Fly | 1.43 % | 1.93 % | **116** | 9 |
| Arabidopsis | 1.48 % | (lists no simple repeats) | **421** | |
| Worm | 0.74 % | 0.74 % | **126** | 6 |
| Human chr21 + 22 | 2.18 % | 2.16 % | **16** | 10 |
| Human, complete | **3.95 %** | 1.77 % | **595** | 47 |

Outside the complete human genome the total is no higher than the reference's, but it is concentrated: refrain hides whole genes made of repeated units, such as polyubiquitin in fly (`Ubi-p63E`, `Ubi-p5E`), where RepeatMasker hides short stretches of many genes. This is the most serious known fault; [PLAN.md](PLAN.md) puts it first.

*Host genes* are what counts here, not all gene models: gene predictions contain transposons, and in Citrus also hundreds of single-exon models on satellites. Models with transposon domains (REXdb) are left out, and in Citrus and rice also those without a homologue among the non-transposon proteins of Arabidopsis (`eval/gene_set.py`, `eval/conserved.py`). Also left out are genes that the reference covers by half or more, so except for the complete human genome the reference can have almost no half-masked gene as an interspersed repeat. The transposon-domain rule removes some real host genes as well (telomerase, HP1, *PEG10*-like genes), and refrain masks part of them; the complete human set has neither filter. The chr21 + 22 figure rests on 1.1 Mb of genes: two duplicated gene families make up half of it.

## Against RepeatModeler2, on the same sequence

| | Sensitivity | Precision | F1 | Order right | Superfamily right | Host coding sequence masked |
|---|---|---|---|---|---|---|
| **Rice Chr1** | | | | | | |
| refrain | 91.4 % | 92.4 % | **0.919** | **97.3 %** | **96.1 %** | **0.68 %** |
| RepeatModeler2 library + RepeatMasker | 92.9 % | 89.9 % | 0.914 | 95.2 % | 93.0 % | 8.97 % |
| **Fly chr2L + chrX** | | | | | | |
| refrain | 95.5 % | 91.7 % | **0.935** | **97.5 %** | **97.0 %** | **1.06 %** |
| RepeatModeler2 library + RepeatMasker | 94.1 % | 91.0 % | 0.925 | 96.1 % | 96.2 % | 1.78 % |

The RepeatModeler2 libraries are the published ones, not made here. Both tools saw the whole genome. EDTA, HiTE and Earl Grey were not run. Red, which only masks, had F1 0.80 (Citrus), 0.83 (rice) and 0.52 (Arabidopsis) in the earlier round.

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

What is missed there are families with few copies. `--min-confidence 0.7`, the default before, finds 1 to 3 % more in genomes this small, and accepts one false family of 242 bp in the genome without repeats.

## A 3.1 Gb genome

The complete human genome (T2T-CHM13, 3,117 Mb) against its RepeatMasker annotation: F1 0.885, sensitivity 82.6 %, precision 95.3 %, per chromosome F1 0.873 to 0.915. 6 h 35 min, 22.3 GB. It was scored chromosome by chromosome with the functions of `eval/evaluate.py`. Two faults showed that the smaller genomes had hidden:

- **Host genes.** 2.94 % of coding sequence is masked as an interspersed or satellite repeat. One family causes 39 % of that: the 84-base unit of C2H2 zinc fingers, taken for a satellite, which hides at least half of 260 genes. Arrays that read as protein are kept from founding a satellite family, but a family founded on other arrays of the same unit still masks them. Most of the rest are gene families with many copies (NBPF, ANKRD, FAM90A and others).
- **Names.** The order is right for 91.0 % of bases, against 98.1 % on chr21 + 22. Names from proteins are wrong for 0.7 % of bases, names from a family's own ends for 37 %: about a dozen Alu variants are called LINE or DNA transposon.

## Weak points

- **Host genes made of repeated units** and duplicated gene families are masked; see "Masked genes".
- **Long families with few copies in large genomes** can be missed: chance matches use up the search budget. Shown on simulated genomes; the loss on real ones is not measured.
- **Worm and Arabidopsis.** About a third of worm predictions are not in its reference, and I did not establish how many are real. In Arabidopsis most of the loss is old, fragmented Helitrons.
- **Old copies** limit human sensitivity: beyond 30 % divergence only about 70 % of bases are found even with a perfect library.
- **Where a consensus is missing a variant**, copies are found only in part. Most of what is missed in Citrus and rice lies next to a part that was found.
- **Young families in tiny genomes** (few copies, no structure) cannot be told from duplications and are left out.
- **Fragmented assemblies** lose some precision, because duplications spread over many contigs look independent.
- Citrus labels need care: that reference has five SINE sequences while at least 12 families exist (see [research/nonltr.md](research/nonltr.md)), so correct SINE calls count as errors there.
