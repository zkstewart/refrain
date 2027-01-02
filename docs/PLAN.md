# Plan

Revised 26 December 2026, after the complete human genome and a review of all code and of the former plan by Fable 5.2, each finding checked by a second reviewer. Step 1 was finished on 27 December and step 2 on 28 December, with part of step 3; the rest is open. Step 6 was added on 30 December. Codes such as (core-1) refer to the review's findings.

**What changed.** The former plan went straight to naming. The human run shows that refrain hides whole host genes, the worst error for gene prediction, so that comes first. Two naming steps are dropped because they failed when tried on refrain's own families.

## 1. Host genes: done

**Outcome.** On eight benchmarks the coding sequence hidden fell to 0.15 to 1.9 %, less than the curated reference hides wherever that can be compared. Genes hidden by half fell from 116 to 26 in fly, 107 to 70 in rice, 119 to 35 in Citrus, 210 to 6 on human chr19 and 33 to 2 on chr1. That is still more than the reference in fly (9), worm (59 against 6) and rice (50), so the second half of the target is not met. The figures and what remains are in [RESULTS.md](RESULTS.md). The complete human genome, run again on 29 December, hides 1.32 % of coding sequence (reference 1.77 %) and 128 genes by half (reference 48).

How it was, for the record. Target: no more coding sequence masked than the curated reference masks, counting everything in lower case, and few genes hidden by half. Today that is 595 genes against 47 in human and 116 against 9 in fly.

| Step | Fault | Measured |
|---|---|---|
| 1a | A satellite family masks arrays already recognised as protein (core-1, proposers-1, judge-annotate-1) | Human: 0.40 Mb of coding sequence, 260 genes at least half masked. Fly: Muc14A, 40 kb |
| 1b | Tandem arrays inside genes are masked without a codon check (judge-annotate-2, proposers-3) | Half-masked genes with these and other simple rows counted: fly 49 to 116, worm 59 to 126, Arabidopsis 283 to 421 |
| 1c | Low-complexity sequence is measured against the genome's mean, so GC-rich exons count (proposers-4) | Rice 175 kb, human 161 kb of coding sequence |
| 1d | A single gene that descends from a transposon becomes a "rare element" (proposers-2, protein-eval-1) | Human: about 24 genes, among them CENPB, PEG10, THAP9. These models add only 0.31 Mb |
| 1e | Parts cut from an LTR element inherit its confidence (judge-annotate-4, library-1) | Citrus: 22 % of the coding sequence masked by families |
| 1f | A consensus that joins a transposon and a host gene is accepted whole (judge-annotate-3) | Human NBPF 48 kb, fly Sdic 13 kb |

- 1a is decided per repeat unit, not by letting the reading-frame test overrule every satellite: some true human satellites have open frames too.
- In 1b an open frame alone is good evidence in fly and Arabidopsis (about 77 % coding) and poor evidence in human (3 %), so the genome's own codon use has to decide. The release rule that exists for families frees only 8 to 19 %, so it is not enough.
- After that, look again at how the confidence model weighs many places against gene-like sequence (judge-annotate-6).
- **Checks:** both figures of `eval/cds.py`; human chr1 and chr19 as standing benchmarks; a list of genes that must stay visible (polyubiquitin, zinc fingers, CENPB, telomerase, HP1); simulated zinc finger clusters, gene arrays and a tamed transposase. The present simulations contain none of these.

## 2. Sensitivity: done

**Outcome.** Sensitivity rose by 0.4 to 1.6 points in six of eight genomes, stayed level on human chr21 + 22 and fell by 0.5 points on chr1. F1 rose in six, did not change in Citrus and fell from 0.875 to 0.872 on chr1. Fewer genes are hidden by half in six genomes, as many on chr1, three more in Citrus. The faults that the change brought out in host genes and names were repaired with it. The price in processor time is up to 48 % (chr1). Figures are in [RESULTS.md](RESULTS.md).

How it was, for the record:

- **Search budget** (core-3): chance matches use it up beyond about 1 kb of consensus in human and 3.5 kb in rice. With 6 copies of 3 kb at human density, 7 of 20 simulated families were found whole, and 20 of 20 with a budget that allows for chance. The loss on real genomes is unknown; measure it on rice and human.
- **Families that share a core** (library-3): the smaller one is dropped with all it has of its own; on rice Chr1 that is about 0.3 points of sensitivity.

## 3. Naming: the three largest faults repaired (31 December)

**Done.** A last pass on names (`names.rs`) that cannot change what is masked. It repairs both cases below and what the complete human genome showed: consensus sequences of several joined Alus called LINE (about 50 Mb), and 10.7 Mb of MIR named Helitron after one family of 124 bases. On the human library of 29 December wrong names fall from 8.2 to 1.7 % of the named bases. Elsewhere little changes, because little was wrong for these reasons.

**Done: superfamilies of LINEs from proteins.** Tad1 had no profiles of its enzymes, so *Blumeria* had 9.8 Mb of it named LINE/I and 4.6 Mb I-Jockey, and LINE/I counted as the parent of I-Jockey (item 4). With 24 new profiles (`assets/PROFILES.md`, the third set) and without that rule, rightly named LINEs rise from 1.9 to 29.1 Mb in *Blumeria*; the names of rice, sorghum, Citrus, *Arabidopsis*, worm and human do not change at all. LINE/I consensi named rightly: from 20 to 93 %. Known cost: one R1 family of the fly (34 kb) becomes LINE/I on a weak fragment.

**Other elements called LINE in *Blumeria* were a fault of the reference** (31 December). Of 11.3 Mb of wrong names in the full run, 9.9 Mb lie on entries of the published library that contradict their own proteins or a Repbase entry of the same sequence. With these corrected (`eval/hpc/library_labels.py`) 1.7 % of the named bases are wrong instead of 14.0 %, and right names rise from 62.9 to 78.9 Mb through the new profiles. For three short elements without proteins (`Egh24` and two more, 4 Mb), called SINE or DNA there and LINE in Repbase, the right order is unknown; they no longer count.

**Done: names that only the ends speak for** (31 December) are compared with proven families, too. In the complete human genome 8.1 Mb of an Alu family were called `DNA/MULE-MuDR` for a duplication of eight bases that few copies show. On 40 finished runs 20 names get better (17 of them the order) and none gets worse. In the human genome 2.3 % of the named bases are wrong now.

**Done: old LINEs called Helitron in human** (31 December). `D550gjg` had the name from the ends of a part and passed it to its relatives, 10.6 Mb in all. None of the 11.3 Mb called Helitron in human was one, and refrain finds no protein of a Helitron there. A name from a part now needs one somewhere in the genome (or, for 7SL SINEs, a proven relative). Wrong names in human fall from 2.3 to 1.0 % of the named bases. Over the 24 runs it was chosen on, 176 wrong names go and 12 right ones. The price is in Citrus: in the order of its own assembly refrain finds no Helitron protein and 0.68 Mb of true Helitrons lose their name; in a shuffled run it finds one. On 14 other shuffled runs (fly, worm, Arabidopsis, chr19) next to nothing changes (3 right names and 2 wrong ones go), so the gain is shown for human only.

**Next, by size:**
- No profile knows the integrase of Polintons (Maverick): 1.9 Mb of them in *Nematostella* are named Ginger (Gypsy before). The largest names of a wrong order there are two families (1.0 Mb) in which PiggyBac elements are joined with a satellite; they got Gypsy "from the part with most copies". That rule is right for 99 % of the bases in human and 96 % in rice, but for 65 % in Citrus and 37 % in *Nematostella*.
- Ginger is still taken for Gypsy, whose integrase it has, in a third of the consensi that are new to the profiles.
- MIR has no name of its own yet: it is now Unknown where it was wrong. A tRNA head or a relative would have to prove it.
- Transposons that end where the protein of another begins, and satellites inside elements.
- Joined elements with LTRs of unequal length: which bases of the two LTRs correspond is taken from one end only, and nearly half of these families would need both.

The original list:


1. **Record the source of every name and every end**, and compute the published name in a last pass that cannot change what is masked. Today the class name also steers confidence and three other stages.
2. **Own ends**, the largest error in human (37 % of bases wrong): recognise a consensus that joins two elements; do not read a fixed duplication length out of a variable one; name a DNA transposon superfamily only with an inverted repeat or a clear motif. When unsure say `Unknown`, not the order, because most wrong names are wrong in the order.
3. **Who may testify (done with step 2, by family, not by end):** a learned name passes on at most three times, and only between accepted families that are alike over at least half of their length. Wrong names on chr19 fell from 3.8 to 0.7 Mb. The original item: proteins and complete LTR elements, never an inherited name (46 % of names passed on by an inherited name are wrong in human, under 1 % from a direct witness). Decide per end, not per family. State how many names this costs.
4. **LINE/I** (protein-eval-6; done, see above): its profiles also count for I-Jockey, so 98 % of fly LINE/I ends as `LINE/Unknown`. Small fix.
5. **Judge names** on human and rice, the best references; settle disputed families elsewhere one by one against Repbase.
6. **Tc4** (duplication of three bases, now called PIF-Harbinger): add that length with 2.

**Two cases to start with, both repaired** (human chr1, 30 December; together they cost about two points of right names):
- `D132x`, 1.3 Mb, 96 % of it Alu: named `LINE/Unknown` from its tail and shortened copies. A SINE that belongs to a known family should win over a tail.
- 46 families called `DNA/TcMar` only because a relative is: 0.96 Mb, 85 % of it MIR and 9 % Tigger. The chain leads over `D5031g` (97 % MIR) back to `D2836`. No inverted repeat was found in any of the 46.

Judge a change of the naming rules on several slightly disturbed runs, not on one: here a change of 10 kb at the start moved the figure by two points.

Dropped: a model of ends learned from other species, and learning ends and duplication lengths from the genome's own elements. The second has too little to learn from: 14 usable families in six genomes.

## 4. Unseen organisms

Get zebrafish, *Aedes aegypti*, Pacific oyster, *Puccinia*, *Chlamydomonas* and *C. briggsae*, each with a gene set, and protein profiles rebuilt without the group in question. Use half of them during development, starting after step 1, and keep the other half sealed for one final test. Targets for that test: wrong order at most 2 % and wrong superfamily at most 5 % of named bases, and the target of step 1.

## 5. Small faults

Done: consensus starts in `.out` count from 1; the output directory is made at the start; FASTA files with old Mac line ends (CR alone) are read; the stated minimum Rust version is the one that compiles (1.88, tried).

Open: relatives' overlap is counted twice (library-2).

## 6. Is 0.8 the right default for the confidence cut-off?

`--min-confidence` is 0.8 because the model gives a probability and a wrong family costs more than a missed one. That was a choice, not a measurement. Asked for on 30 December: F1 and hidden coding sequence at cut-offs from 0 to 1 in steps of 0.1.

- **Runs:** a complete run per cut-off (`eval/confidence_sweep.sh`), because the cut-off also decides which families replace others, pass on their class and leave room for rare elements. Families rated below 0.1 in the first round are dropped before the cut-off is applied, so 0 and 0.1 are nearly the same.
- **Genomes:** rice, Citrus and fly, on which the confidence model was fitted; worm, Arabidopsis and human chr19, on which it was not. A default that suits only the first three would prove little. The simulations are added because their truth is complete: real references lack families, which makes every low cut-off look worse than it is. None of the sealed genomes is used.
- **Measures:** F1, sensitivity and precision; coding sequence of host genes hidden, by interspersed repeats and by everything in lower case; genes hidden by half; false sequence in the genome without repeats.
- **Settled before the first result:** 0.8 stands if its F1 is within 0.005 of the best cut-off on every genome, and if no cut-off with an F1 as good (within 0.001) or better hides clearly less coding sequence (a tenth less) on most genomes. Otherwise the default is chosen anew by the same two measures, with hidden coding sequence deciding between cut-offs whose F1 is within 0.005. That has to happen before the version for the sealed genomes is frozen.

**Result (30 December, figures in [RESULTS.md](RESULTS.md#which-confidence-cut-off)):** 0.8 fails the first condition, on Arabidopsis (0.0072 below the best F1) and chr19 (0.0096), and meets the second. The rule was not precise enough to name the successor: "within 0.005" on every genome leaves only 0.6, on the mean it leaves 0.3 to 0.9, of which 0.9 hides least. No reading gives 0.8, and without chr19 it would be 0.7. **Decided on 30 December: 0.8 stays for now.** That is a decision for the host genes and against the rule, not a result of the experiment.

**Seen on the way:** near the cut-off, much of the hidden coding sequence lies in short conserved exons of large gene families (zinc finger genes on chr19, MYB factors in Arabidopsis and Citrus, F-box genes in worm; told by their commonest peptides, not yet by profiles). Most of these are rated below 0.8 and left out already. Above 0.8 it is a different mixture: LTR elements, LINEs and composite families that hold or touch gene models, and in human satellites with short units (*NPIP*, *GOLGA6L*, *MUC2*). If all families with more than 5 % coding sequence were left out at 0.8, which needs the gene set as an oracle, hidden coding sequence would fall from 0.55 to 0.17 % in Arabidopsis and from 0.21 to 0.12 % in worm at the same F1; some of those gene models may be transposons themselves. Which are real host genes, and how to recognise these without the gene set, is being worked on.

## Open

- **Rare elements after the rest** (changed 31 December, figures in [RESULTS.md](RESULTS.md#how-much-is-chance)). What remains: in the fly a rare LINE runs over four exons of *Gprk1* in one of three orders, in what looks like a duplicated block; CG43088, perhaps a tamed Harbinger, is masked in two of three orders, which `eval/cds.py` shows only in its row for transposon genes. No test covers the new search directly, only the comparison of complete runs. In the complete human genome (1 January) F1 stays the same and one more gene is hidden by half, *TIGD6*. It descends from a transposon, as do *TIGD1*, *PGBD2*, *PGBD3* and *THAP12*, which are hidden by ordinary families with and without the change.

- **Rows of gene copies joined with a transposon** (seen 31 December): in shuffled runs the fly hides 9 to 21 genes by half, depending on whether such rows end up in a family. The check of `genes.rs` does not come near its bar for them (0.0 to 1.0 where 2.6 is needed): the copies are mostly decayed, lie among repeats and not beside other exons, and no single feature speaks for a gene. Tried and dropped: the share of copies that lie beside a removed block (0.38 for such a row, 0.40 to 0.95 for true LTR elements).

- **What is left beside a gene that was cut out** (rule added 31 December). A stretch is cut between two joints, and the gene can reach beyond them. Copies that hold a part of the cut, or lie beside one, now also lose what surely reads as coding on the other stretches. Thirteen runs (five genomes and three sets of human chromosomes), each compared with the same run without the rule: in Citrus genes hidden by half fell from 39 to 30, in one of three orders of the fly from 17 to 12, and nowhere did one more gene get hidden; F1 moves by at most 0.0001. Of the 59 kb given back 6.7 kb are host coding sequence and 26 kb are repeats of the references. Both gains are cases the rule was made for (`D1196gj`, `D3762gj`, *Mst77Y*), so they do not show how often it helps elsewhere. In the complete human genome it frees nothing of *GAGE*, the case it was hoped to solve (run of 1 January, see below). It does nothing in the worm, where the ends of sperm protein genes stay hidden under a LINE (`D218gj`, 2.0 kb, 110 bp of it coding).
- Worm: 2.8 Mb in 222 families that the reference lacks; how many are real is unknown.
- Time and memory at 3 Gb: 12 h 22 min and 34 GB on 24 cluster threads (1 January) (6 h 35 min and 22 GB before, on another machine).
- Complete human genome: 119 genes hidden by half (run of 1 January) against 48 in the reference. The zinc fingers are free since short units are judged by the proteins in their arrays. 25 are copies of *GAGE* and its relatives *PAGE* and *XAGE*, in one family (`D1313gjg`) from which six duplicated blocks were cut out. Their exons lie on two stretches between these blocks. Tried on the finished run and dropped, 1 January: (1) cut whatever lies between two parts that were cut: 7.4 Mb would go, 71 % of it repeats of the reference, for at most 16 kb of coding sequence; (2) only from copies that touch the cuts on both sides: 1.1 Mb, 46 % repeats, 6.6 kb coding; (3) from those only what reads as coding, at the lower bar: 107 coding bases in the whole family, because exons of 84 to 126 bp score about 5.4 where 7.5 is needed. A profile of the protein would know them. Others are proteins of short units that no profile knows (NPIP, keratin-associated proteins, MUC22).
