# Benchmark results

Version 0.1.0, 25 December 2026. AMD Ryzen 7 7700X, 16 threads. Raw output per genome is in [results/](results/). Reproduce with `eval/bench.sh NAME OUTDIR`; scoring is `eval/evaluate.py` (bases) and `eval/library_eval.py` (families).

**How to read this.** Every run starts from the genome alone. The references are RepeatMasker runs with curated libraries (Arabidopsis: the TAIR10 annotation). They are not complete truth, so "precision" is a lower bound. Simple repeats and local tandem duplications are left out on both sides, because most references omit them.

## Whole genomes

| Genome | Size (Mb) | Sensitivity | Precision | F1 | Order right | Superfamily right | Time | Memory |
|---|---|---|---|---|---|---|---|---|
| Citrus 14Q044 hap1 | 308 | 94.0 % | 92.7 % | **0.934** | 91.8 % | 88.8 % | 13.7 min | 2.8 GB |
| Rice (MSU7) | 374 | 91.9 % | 93.2 % | **0.925** | 94.3 % | 91.0 % | 18.3 min | 3.5 GB |
| *D. melanogaster* (dm6) | 144 | 97.1 % | 87.4 % | **0.920** | 93.6 % | 93.2 % | 2.8 min | 1.4 GB |
| Human chr21 + chr22 | 97 | 75.8 % | 96.8 % | **0.850** | 98.5 % | 99.2 % | 3.4 min | 1.0 GB |
| *A. thaliana* (TAIR10) | 120 | 71.4 % | 78.2 % | **0.747** | 89.1 % | 90.2 % | 3.1 min | 1.4 GB |
| *C. elegans* (ce11) | 100 | 88.1 % | 59.9 % | **0.713** | 87.9 % | 70.2 % | 2.3 min | 1.1 GB |

"Right" counts bases that both sides classify; for superfamilies, those where both name one.

**What was tuned on what.** Thresholds and the confidence model were developed on Citrus, rice and fly. *C. elegans* and *Arabidopsis* were never used for tuning. Human began as unseen, but its first run exposed three bugs (Alu elements labelled LTR), which were fixed using it. The confidence model separates real from false families in a genome left out of its fit with AUC 0.88 (Citrus), 0.92 (rice) and 0.85 (fly).

## Against other tools, on the same sequence

| | Sensitivity | Precision | F1 | Order right | Coding sequence masked beyond the reference |
|---|---|---|---|---|---|
| **Rice Chr1** | | | | | |
| refrain | 91.0 % | 92.3 % | **0.916** | 93.6 % | **1.3 %** |
| RepeatModeler2 library + RepeatMasker | 92.9 % | 89.9 % | 0.914 | **95.2 %** | 7.8 % |
| **Fly chr2L + chrX** | | | | | |
| refrain | 96.5 % | 86.1 % | 0.910 | 90.3 % | **1.5 %** |
| RepeatModeler2 library + RepeatMasker | 95.5 % | 87.2 % | **0.911** | **96.8 %** | 1.7 % |

The RepeatModeler2 libraries are the published ones, not made here. Both tools saw the whole genome. Families recovered (perfect + good + present): rice 1,265 against 1,157 of 2,625; fly 244 against 199 of 374.

| Whole genome, F1 | Citrus | Rice | Fly | Arabidopsis |
|---|---|---|---|---|
| refrain | **0.934** | **0.925** | **0.920** | **0.747** |
| Red (masks only, no classes) | 0.800 | 0.827 | 0.827 | 0.520 |

EDTA, HiTE and Earl Grey were not run. RepeatModeler2 is reported to take 11 to 26 hours on rice.

## Known truth

Simulated genomes of 9 to 13 Mb with planted families of every type, plus decoys: gene families, tandem genes and segmental duplications.

| Genome | Sensitivity | Precision | F1 | Decoy families accepted |
|---|---|---|---|---|
| No repeats at all (6 Mb) | | | | 0 families, 0 bp |
| Synthetic families | 95.1 % | 99.8 % | 0.974 | 0 |
| Fly-like, with real curated elements | 88.2 % | 98.4 % | 0.930 | 1 |
| Rice-like, with real curated elements | 93.4 % | 99.5 % | 0.964 | 1 |

## Are the "false positives" in Citrus false?

11.8 Mb are predicted where the reference has nothing.

| Share | Belongs to |
|---|---|
| 40 % | families the reference itself mostly knows (further copies) |
| 23 % | families with 20 or more independent copies and sharp ends |
| 24 % | families with transposon proteins, intact LTR structure, target site duplications, satellite arrays, a retroposon tail, or similarity to a classified family |
| 14 % | families with weaker evidence only (1.6 Mb, 1 % of all predicted bases) |

An independent test looked for insertions present in haplotype 1 and cleanly absent in haplotype 2 (`eval/empty_sites.py`, on a slightly earlier build). It works: 3.8 % of copies in known families have such an empty site, against 0.03 % at control positions. But it does **not** confirm the unlisted families as recently active: 0.3 % against 0.1 %, and only 4 of 119 families show any. They are old, or some are not transposons. The evidence above supports them; this test does not.

## Weak points

- **Worm and Arabidopsis.** About 40 % of worm predictions are not in its reference, and I did not establish how many are real. In Arabidopsis most of the loss is old, fragmented Helitrons (41 % found).
- **Class labels trail RepeatModeler2** at order level (rice 94 % against 95 %, fly 90 % against 97 %). The main cause is LTR elements known from a single intact copy with other elements inside.
- **`Unknown` is common**: 9 Mb in Citrus and 18 Mb in rice. Most of it is real (78 % in the rice reference), but unnamed.
- **Old copies.** Beyond 30 % divergence only about 70 % of bases are found even with a perfect library. Human sensitivity is limited by this and by using two chromosomes.
- **Helitron2 / Helentron elements** (fly DINE-1) are found but not recognised as Helitrons.
- **Large genomes are untested.** The largest run was 374 Mb. The limit is 4.29 Gb; memory for 3 Gb is estimated at 20 to 30 GB, not measured.
- **Fragmented assemblies** lose some precision, because duplications spread over many contigs look independent.
- Citrus labels need care: that reference has five SINE sequences while at least 12 families exist (see [research/nonltr.md](research/nonltr.md)), so correct SINE calls count as errors there.
