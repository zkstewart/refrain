# Synthesis: what the research means for the design

Date: 2026-12-25. Inputs: `ltr.md`, `nonltr.md`, `dna.md`, `tandem.md`, `general.md`, `algos.md`, `bench.md`, `factcheck.md`. Corrected values are used throughout. This is a menu of evidence and options, **not a final design**.

**Tags.** The seven reports use letters inconsistently (`[M]` means "measured" in dna/algos but "from memory" in ltr/nonltr/tandem/general). Here:

| Tag | Meaning |
|---|---|
| V | read in the cited paper or source code |
| E | measured locally for this project. Small scale, usually one or two genomes |
| D | arithmetic from V or E values |
| P | proposal, untested. A starting value to tune |
| mem | from memory. Do not hard-code |

`(ltr 5)` means section 5 of `ltr.md`, where the primary source is given.

---

## 0. The ten points that constrain the design most

1. **Repetition first, structure second, proof from independent copies.** Structure-only search drowns: 629,698 raw MITE candidates in rice for 700 kept (V, 10.1093/nar/gkq862); six LTR finders at 28-55% FDR (V, 10.1186/s13059-019-1905-y); raw HelitronScanner FDR 93.7% (V, same).
2. **Test whether homology stops at both edges.** This is the best published precision lever: HiTE's TIR precision went 0.649 -> 0.906 while sensitivity went 0.997 -> 0.974 (V, 10.1038/s41467-024-49912-8).
3. **Prove the edge with TSD agreement within copies against permuted partners.** Over 204 Citrus families the null never exceeded 7.2 nats, and 98 families scored >=16 (E, dna 6.2). It works for TIR and SINE families alike, but not for Helitrons, for fixed targets (TA, TTAA) or for satellites.
4. **Count independent insertions, not copies.** Collapse loci whose flanks also align. One Citrus family fell from 293 hits to 29 (E, dna 6.5). The same step handles segmental duplications, tandem genes, haplotigs and polyploidy.
5. **Decide the class of each locus jointly.** LTR sequence inside TIR and Helitron candidates is the largest known class error: removing it cut TIR-Learner FDR from 57.3% to 30.8% (V, EDTA). Candidate counts must never decide.
6. **Tandem repeats come first, as typed intervals.** One 181 bp satellite is 11.5% of the sweet orange genome (E). It also defeats the TSD test, so this step is not optional.
7. **Copy-to-copy divergence is about twice copy-to-consensus divergence** (D). Discovery needs sensitive seeds (spaced, weight 11-12); annotation against a consensus is the easy part.
8. **Never use a reversed genome as a null for discovery or structure.** Repeats, LTR pairs, TIRs and TSDs all survive reversal (factcheck 8). Use a GC-window Markov simulation plus re-paired real flanks.
9. **No sequence decoy contains genes or segmental duplications.** Those false positives need their own tests (section 3) and their own benchmark (section 7).
10. **A final answer needs per-copy annotation built from the discovery evidence.** Among the tools reviewed, only EDTA carries intact elements through; the others hand a library to RepeatMasker and lose the rest.

---

## 1. Master table: families and usable de novo signals

"Gate" means required. "Score" means evidence that may be absent. Nothing here should be a gate unless stated.

### 1.1 LTR-class and relatives

| Family | TSD | Terminal signal | Internal signal | Size | Watch for |
|---|---|---|---|---|---|
| Copia | 5 bp in 93.4%, 4 in 6.2%, 6 in 0.4% of plant elements (V; elements were selected for having a TSD) | TG..CA. By family in rice 85% (E) | PBS; PPT; GAG-PROT-**INT-RT-RH** | LTR 5-95% 124-1,523 bp (rice, E) | Non-canonical ends, mostly Copia |
| Gypsy | as above | TG..CA, 98% of rice families (E) | GAG-PROT-**RT-RH-INT**; chromodomain in chromoviruses only | LTR 308-5,277, max 6,144 (rice, E); plant elements up to 24.1 kb (V) | Tat/Ogre carry aRH and internal tandem arrays |
| Bel-Pao | 4-6 (mem) | LTR 0.2-1.2 kb | as Gypsy; Peptidase_A17, DUF1759, DUF5641 | 4.2-10 kb (V) | |
| ERV | 4, 5 or 6 by genus (V) | LTR ~300-1,300 (mem) | + ENV | | ~90% of human HERV insertions are solo LTRs (V) |
| TRIM / SMART / Cassandra | 5 | TG..CA | PBS, PPT, no protein | mean 685 bp, min 233 with 52 bp LTRs (V) | Below the default limits of all major tools |
| LARD, other non-autonomous | 5 | as parent | few or no domains | LTR ~4.4 kb + ~3.5 kb internal in barley (V) | 28 of 43 partial families keep only GAG/PROT (V) |
| Solo LTR | own TSD | TG..CA | none | 80-120% of family LTR | A pair of them mimics one element |
| Caulimoviridae EVE | none | **no LTR** | MP, CP, PROT-RT-RH; **no INT** | 7.1-9.8 kb (V) | Tandem copies look like LTR pairs; may carry an iMet PBS |
| DIRS-like | none | inverted terminal repeats | RT-RH + tyrosine recombinase | | |
| Ngaro / PAT | none | split direct repeats A1..B1-A2-B2 | RT-RH + YR | | |

LTR details that matter
- **Motif list.** Add `TG..TT` and `AA..CA` (Rosaceae, V 10.1186/s13100-017-0098-8) to LTR_retriever's seven: `TC..CA TG..CT TA..CA TA..CT TG..GA TA..TA TG..TA`. Dropping the motif constraint gave 2-4x more candidates, 99% of the extra ones false in rice (V).
- **Terminal inverted repeat.** 91% of rice TG..CA LTRs extend it to >=3 bp, against ~25-27% by chance (E).
- **PBS.** Nine plant 12-mers, <=2 mismatches, offset 0-9: 90.5% sensitivity, 0.46% background (E, reproduced; optimistic, because k-mers and test set share a source). A missing PBS must not reject: 12% self-prime, ~2% use half-tRNAs, 6% have none (V). iMet for Copia and most chromoviruses; **never Met in non-chromoviruses** (V).

```
TGGTATCAGAGC iMet   TGGTATCAGATT Met    TGGCGCCGTCTG Lys   TGGCGCCGTCCG Lys   TGGCGCCGTTGC Asp
TGGCGCGCCAGG Arg    TGGCGACTCCGC Arg    TGGTGCTTTCAT Thr   TGGCACGCCCAG Arg
```
- **PPT.** >=9/10 purines in the last 15 bp: 69.5% sensitivity, 6.1% background (E). Score only.
- **LTR length differs by lineage** (Ale ~140 bp to Tekay ~2 kb in maize), and flanks are asymmetric: Tekay, Athila and Retand need a much longer 3' search (ltr 2.2).

### 1.2 Non-LTR retrotransposons

| Family | TSD | 3' end | Target | Internal | Size | Watch for |
|---|---|---|---|---|---|---|
| L1 (plants) | 12-22, mode 16-17 (E); human mode 15 (V) | poly(A) in 224 of 233 plant families (V) | `Y\|AA` (E) | APE before RT; RNase H after RT in plants | Citrus 3.8-6.0 kb (E) | 5' truncation: 80% of 3'-intact Citrus loci (E) |
| L1 (human) | 7-18, peak 13-15 (V) | poly(A), mean 18 nt, 86% A | `TT\|AAAA`; strict site in only 63-70% (V) | APE, RT, no RNase H | ~6 kb | 8-22% have a 5' inversion |
| RTE, plant | starts with T | (TTG)n / (TTGATG)n, never poly(A) (V) | ~10 nt after a T run | APE-RT | short 3' UTR | |
| RTE / BovB, animal | 7-15, peak 10-12 (V) | clade-specific microsatellite | | APE-RT | BovB ~3.5 kb | |
| CR1, L2, Jockey, I | not settled here | microsatellite tails | | APE-RT, some RNase H | | Verify before coding |
| R1 / R2 | 14 / none, with a 2 bp deletion (V) | | 28S rDNA site | R2: RLE after RT | | rDNA masking hides them |
| SINE, tRNA or 7SL head | 12-20, mode 15-17 (Citrus, E) | poly(A); poly(T) or microsatellite in some | `Y\|AA` for L1-mobilised | A and B boxes | 75-662, median 236 (V) | Shares 3' bodies with unrelated families |
| SINE3 (5S head) | none in the zebrafish case (V) | (ATT)n | | box A, IE, C | | 5S arrays |
| Penelope | short or absent | pseudo-LTRs, direct or inverted | | RT + GIY-YIG | 3.3-8.2 kb (Chlamys) | Looks like LTR; suspect any EN+ call in an angiosperm |

Notes
- The `Y|AA` fraction needs a **+-1 bp placement scan**. Without it the fraction falls to 0-39% and the term looks useless (factcheck 3).
- A/B boxes: a scored matrix with a 20-70 bp gap finds 92% of SINEBase; the SINE-Finder regex finds 58% (E). The matrix fires on ~4% of random 250-mers, so it classifies and must not seed.
- The LINE 3' end is reliable, the 5' end is not: only 36 of 95 Citrus L1 families have >=3 full-length copies (E, not re-checked).

### 1.3 DNA transposons, Helitrons and others

| Family | TSD bp | TSD preference | Terminal motif (5', reading inward) | TIR bp (measured medians) | Notes |
|---|---|---|---|---|---|
| Tc1/Mariner | 2 | **TA** | by subfamily: Stowaway `CTCCCTCCGTYC`; Tigger `CAGk.r..CCyC`; Tc2 `CCGTATTTy` | 23-32, Tc4 >=127 | Fixed target: permutation test has no power |
| hAT | 8 (5, 6, 7 in subgroups) | Charlie NTCTAGAN, a prior only: 36 of 75 annotated families | `YARNG` | 12-15 | |
| MULE | 7-10; use all | AT-rich | `GRrw..` weak | 69-159, up to kb | Some families have **no TIR** |
| PIF/Harbinger | 3 | **TWA** | `GG....GTTTGG`, `GR..` | 22-27 | ISL2EU: 2 bp, AT or TA (sources conflict). Spy: **0 bp**, `AAAG` |
| CACTA | 2-4; plants 3 | weak | `CACTA`, `CACTG` | 14-28 | Up to ~15 kb |
| PiggyBac | 4 | **TTAA** | `CCYT` | 15 | |
| Transib | 5 | CANTG | `CACWATG` | 41 | |
| P | 7-8 | weak | `CANRG` | 31 | |
| Merlin | 8-9 | none | `GGNRM` | 53 | |
| Kolobok | 4 | **TTAA** | `RR` | 14 | |
| Sola1 / 2 / 3 | 4 | group-specific; Sola3 TTAA | - / `GRG` / `GAG` | 36 / 52 / - | |
| Zator | 3 (one source 4) | - | `GGGGCCGT` | 27 | PF07592 detects nothing: do not use |
| Ginger 1/2 | 4-5 | - | `TGT` | - | rve domain also hits LTR elements |
| Academ X / H | 3-4 / 9-10 | - | `TAGT` / Y..R | 16 | |
| IS3EU / Dada / Zisupton | 6 / 6-7 / 8 | Dada: strict sites | `TAYGG` / - / - | Dada and most Zisupton: no TIR | Protein-led |
| IS481EU (Banshee) | ~4, ~15 or ~25, mixed within a family | - | `TGT` | - | Outside the normal range |
| MITE (any) | as parent | as parent | as parent | as parent | 80-800 bp, uniform length, high copy |
| MiM / Micron | none | inserted in (TA)n | none | poor | Boundary comes from the microsatellite |
| **Helitron HLE1** | **0** | inserts between A and T | `TC`...`CTRR` | none | Stem 8 bp, loop 3, 7 nt before CTRR (medians, E). Strong hairpin in only 14-59% |
| **Helentron HLE2** | **0** | between T and T | subterminal inverted repeats 12-15 bp | - | No TC or CTRR rule |
| Crypton | 0 | - | sometimes 5-6 bp direct repeats | none | Tyrosine recombinase only |
| Maverick/Polinton | 5 or 6 | - | `AG` | 150-700 (V) | 15-25 kb; needs POL-B **and** INT |

Sources: 10.1266/ggs.18-00024, 10.1073/pnas.1104208108, 10.1146/annurev.genet.40.110405.090448, 10.1186/s13100-020-00211-1; full table with sources in dna 1.1-1.3.

**TSD range to support: 0, 2-11 for DNA elements; 4-6 for LTR; 7-22 for non-LTR.** The scan tested in dna.md stopped at 11, so SINEs and LINEs need a second range with its own null. Trim TA and TTAA from apparent TIRs, since they are palindromes.

### 1.4 Tandem and host sequence

| Class | Signal | Rule |
|---|---|---|
| SSR, minisatellite | period 1-6 / ~10-100 | array short, often inside TEs |
| Satellite | arrays tens of kb to Mb | share of bp in arrays >=10 kb: 99.6% for a true satellite, 11.8% for a repeat inside Copia (E) |
| 45S / 5S rDNA | ~10.2 kb / 336 bp units in sweet orange (E) | label the whole unit, including the spacer |
| Telomere | TTTAGGG and variants at sequence ends | |
| Tandem TE | unit contains LTR, TIR or TE protein | class = the TE |
| Multi-copy gene | exon-shaped identity, ragged ends, host domain | report separately, not masked |
| Segmental duplication | homology runs through both flanks | not a TE |
| Organelle insert | matches organelle genome | test before rRNA/tRNA |

---

## 2. Lessons from existing tools

| Tool | Keep | Avoid |
|---|---|---|
| RepeatScout | Summed score where each copy may exit at fixed cost | +1/-1/-5 scoring with band 5 needs ~5 / 8 / 15 copies at 80 / 70 / 60% identity (D). Frequency-ordered masking eats related families |
| REPrise, BWR-finder | Loose masking; parallel extension; <1 GB for rice | Dropping frequency order causes fragments and redundancy |
| RECON | **Ends against spanners**: cut where n_end >= 2 x n_span | Quadratic cost; solo LTRs split full elements |
| RepeatModeler2 | Iterated star alignment (Refiner), CpG rescue, few false families on TE-free DNA (1 and 5) | Sampling: ~180 copies needed in a 3 Gb genome (D); >15-copy rule mainly suppresses duplications (V) |
| HiTE | Search structure only near coarse repeat edges; iterate the boundary test | Rejects low-copy and old families; skips TSD 7; one TSD-bearing copy is enough; HLE2 impossible |
| EDTA | Junction-uniqueness filter; empty-site rescue | Richness-based class rule once labelled 280 Mb of maize LTR as Helitron (V) |
| LTR_retriever | Homology must not leak past the edge (removed 54% of rice candidates reaching it) | Fixed order of hard filters; no PBS/PPT; drops any candidate with a tandem array; solo caller ignores TSDs |
| DANTE_LTR | Domains first with lineage-sized flanks: FDR 1.4% rice, 6.2% maize (V) | Blind to non-autonomous families (75% sensitivity in rice) |
| Look4LTRs, LtrDetector | 13-mer seeds; separate forward and backward copies | Nearest copy only ("castle problem") |
| SINE-Finder, AnnoSINE | Tail and TSD belong together; AnnoSINE reaches .96/.89 sensitivity | Regex + loose TSD gives 93-99.6% FDR (V); tail and TSD placed independently |
| HELIANO | End co-occurrence test; families by 3' end, subfamilies by 5' end | Needs an autonomous copy somewhere |
| TIR-Learner | Fast TIR seeding by bit operations | No copy or flank test in v1-v3; drops AT >=70% |
| MCHelper, TEtrimmer, Earl Grey | Extend, trim, split subfamilies | Repeated BLAST + MAFFT dominates runtime; top-20 hits bias to the youngest subfamily |
| TRF, ULTRA, tantan, longdust | Tune by FDR, not likelihood; per-period statistics | TRF pre-masking cost 6.4 points of rice sensitivity (preprint) |
| RepeatMasker | GC- and divergence-specific matrices; complexity adjustment | Rule cascade for joins; raw scores compared across matrices |
| aurora / PolyA | One Viterbi labelling pass with a skip state | 10 kb join limit is too short for nested plant LTRs |

**State of the field.** On rice, base-level masking is nearly solved (90-93% sensitivity for seed-extenders), but the best tool recovered only 297 of 2,627 library entries as Perfect (preprint, general 9). The gap is in **complete, correctly bounded, correctly classified families**.

**Where RepeatModeler2 is weakest in rice** (E; perfect / total). bench 1.2 lists 289 Helitrons separately although its 1,220 "DNA (non-MITE)" entries already contain them. Checked here against the library headers and separated:

| LTR | DNA excl. Helitron | Helitron | SINE | MITE | LINE |
|---|---|---|---|---|---|
| 264 / 897 (29%) | 40 / 931 (4%) | 4 / 289 (1%) | 1 / 239 (0.4%) | 22 / 173 (13%) | 0 / 90 |

The *rates* are worst outside LTR, but LTR still has 633 imperfect entries, second only to DNA. LTR therefore remains worth effort, and it dominates base pairs (23.5% of rice). LTR and internal regions are separate entries here.

---

## 3. False-positive sources and best known countermeasure

| Source | Who suffers | Best countermeasure | Evidence |
|---|---|---|---|
| Chance TIR + TSD | TIR | Seed on repetition; edge test on both sides | HiTE V; chance ~2x10^5 per 300 Mb (D) |
| Chance Helitron ends | Helitron | 3' and 5' edge change-points + end co-occurrence or empty site; reject if a TSD exists | published sequence-level precision for HelitronScanner 0-0.03 across five genomes (V) |
| LTR sequence in other classes | TIR, Helitron | One arbitration step; LTR evidence tested first | V |
| LTR pairs from satellites | LTR | Internal tandem at the same period; >=3 parallel diagonals | P |
| Two solo LTRs or neighbouring elements | LTR | Internal-edge TSD test: each LTR has its own TSD, the outer pair does not match | P, not seen in any tool reviewed |
| Paired MITEs, SINEs, DNA TEs | LTR | Does the "LTR" have its own TIR or tail plus its own TSD? | V (LtrDetector, Look4LTRs), extended P |
| EVE arrays | LTR/Gypsy | PARA-RT best hit, MP/CP present, no INT | V |
| Penelope pseudo-LTRs | LTR | Penelope RT inside the pair | V |
| Parts of larger repeats | SINE, MITE | Permuted-TSD null; outer flanks must be random | E |
| Tandem arrays passing the TSD test | TIR, SINE | Mask first; require p0 <= 0.1 or motif; >=3 distinct TSD words unless the target is fixed | E: 5 of 7 satellites passed without this |
| rDNA, 5S, tRNA genes | SINE, tandem | rRNA models; does homology extend past the acceptor stem? | P |
| Segmental duplications | all | Independent-insertion count; homology through both flanks | E, V |
| Multi-copy genes | all | Host domain without TE domain, unless intact ends at >=3 unrelated loci | P. Exon specificity on human genes with >=10 copies ranges from 53% (RepeatScout) to 90% (RECON), so this depends on method (V) |
| Domesticated transposases | low-copy TIR | A transposase domain alone is not enough: >=3 copies, or intact TIR + TSD | E: hAT, MULE and PIF domains each hit 11-19 Arabidopsis genes |
| Low complexity | all | Complexity-adjusted score **and** tandem check; the adjustment does not see balanced repeats such as (CAGT)n | V, D |
| Overextension | all, final annotation | Trim ends on GC-local score; trap benchmark | V: 1.1-2.3% against 0.1-0.2% for false hits |
| Chimeric consensus | library | Break in member coverage; no single-linkage; no "longest wins" | V |
| Free TSD search | LTR, all | Fixed offset. LTRharvest's +-60 bp window expects 54-75 chance 4-mers | D |

**A caution on snapping.** An exact 5 bp TSD at a *fixed* position is worth about +9 bits. Choosing freely among +-10 bp at both edges gives 441 combinations, about -8.8 bits, which cancels it (D, computed here). So for a single LTR copy a snapped TSD is evidence only jointly with TG..CA, or with edges fixed by the homology change-point to within 1-2 bp. Across several copies using **one shared shift**, the evidence adds up and the penalty is paid once.

---

## 4. Shared primitives

| # | Primitive | Serves | Specification that the evidence supports |
|---|---|---|---|
| P1 | Typed tandem scan | all | Last-occurrence k-mer distance, k=8, periods 10-2,000; an SSR scan for 1-10; k=12-13 for 1-50 kb. Then tiled wraparound DP. 90 Mb/s per thread in a prototype (E, one chromosome, not re-checked) |
| P2 | Spaced-seed index | discovery, annotation | Weight 11-12, span 18. P(hit) at 25% divergence, 100 bp: 0.81 spaced w11, 0.67 contiguous 11, 0.12 minimizer k15/w10 (E, first two reproduced) |
| P3 | Banded affine kernel | all | Asymmetric matrices, per-end X-drop, i16 with overflow fallback; check against a scalar oracle |
| P4 | Matrix choice and statistics | annotation, thresholds | GC in windows on fixed genome coordinates; gapped lambda and K per matrix; E-values good to +-25% |
| P5 | **Edge change-point** | all interspersed classes | Leave-one-out column likelihood, **outer-flank** composition, penalty ~0.3 nats per base per copy. 82% within 1 bp on real Citrus families (E, reproduced on split halves) |
| P6 | **TSD permutation test** | TIR, MITE, SINE, LINE copies; negative test for Helitron | Exact null from k-mer counts, joint scan of shifts and lengths. 18.6 nats for 10^5 families (D) |
| P7 | **Independent-insertion counter** | every copy-number rule | Link copies when left *or* right flanks align; count components |
| P8 | Empty-site search | single-copy and borderline cases; Helitron | Left + right flank, one TSD removed. Sources: the other haplotype, paralogous copies of the host repeat |
| P9 | Protein side channel | LTR, LINE, EVE, autonomous DNA, Crypton, Maverick, host veto | Reduced HMMER3 pipeline; chain hits across frames for frameshifts. ~5-8 min/Gb (extrapolated, +-50%) |
| P10 | Terminal and target models | all | Motif, TIR, tail, PBS, PPT, hairpin as log-odds, never gates |
| P11 | Star-alignment consensus | library | 100-200 copies sampled across the identity range; CpG handling learned from the data |
| P12 | Labelling and nesting | final annotation | Viterbi over windowed confidence, then bracket DP for joins |
| P13 | Decoy generator | FDR | GC-window k=4 Markov genome; re-paired real flanks |

**Where two reports give different answers**

| Question | Resolution |
|---|---|
| Edge statistic: algos 5 (no penalty, 87% exact) or dna 6.3 (penalty 0.3, 54% exact)? | The first is an idealised simulation. On real flanks, no penalty leaks outward 8-13 bp. **Use the penalised, local-composition form**, and expect ~82% within 1 bp, not 87% exact |
| Tandem: mask first (tandem, dna) or avoid masking (general)? | Keep typed intervals. Exclude only long satellites, rDNA and telomeres from *seeding*; let extension cross SSRs |
| Order: SINE first (nonltr) or LTR first (dna)? | Compatible: tandem -> SINE -> LTR -> TIR -> Helitron. SINEs hide inside library consensi labelled LTR, hAT and LINE, and their test is specific. Joint arbitration at the end is better than relying on any order |
| Low-copy families: need >=3-10 copies (tandem, bench) or not (general, dna)? | Require copies **or** substitute proof: intact protein plus paired ends, or an empty site |
| Reversed genome for FDR (tandem implication list)? | Superseded. Library-homology FDR only, after tandem masking |
| REXdb v4.0 and Kapitonov HMMs (nonltr, ltr) or not (bench)? | Fine for local development. Do not bundle: v4.0 has no licence statement, and TEsorter's files are GPL-3.0. Rebuild from RepeatPeps/Repbase/REXdb v3.0 |

---

## 5. Opportunities no reviewed tool exploits

"No tool" means none of those reviewed. The searches were limited.

1. **Permutation-based TSD proof per family**, giving class, exact edge and a calibrated score in one step.
2. **Confidence values.** No reviewed tool reports an FDR per family or copy. Decoys appear only in papers.
3. **Joint class decision per locus** with all evidence on one scale.
4. **Independent-insertion counting** in place of copy-number cut-offs, which frees low-copy families.
5. **Nested insertions as evidence.** They give exact ends, and undisturbed copies of the host act as empty sites within one genome. In phased assemblies the other haplotype does the same.
6. **PBS as a leading term.** At <=1 mismatch, 86% against 0.03% (E). LTR_retriever does not use it in its pass logic.
7. **Internal-edge TSD test** against paired solo LTRs. Nearly free, untested.
8. **Discovery and annotation from one index and one set of alignments.** Tools re-run RepeatMasker, which took 17 days on a 20.3 Gb genome (preprint).
9. **Truncation told apart from true ends**: ends-against-spanners among copies that reach the edge, plus random flanks.
10. **HLE2, Spy, Crypton and TIR-less MULEs**, which existing filters delete by construction (dna 7).
11. **EVE as its own class.** *C. sinensis* has 2.3 caulimovirid RTs per Mb against a mean of 0.2 (V).
12. **Speed.** BWR-finder does rice in 14 min and human in <3 h on 32 threads, before any polishing (preprint). No compiled all-in-one annotator was found.

---

## 6. Algorithm options per family

Each block lists alternatives. **Lean** is my reading of the evidence, open to revision by the benchmark.

### 6.1 Coarse family discovery

| Option | For | Against |
|---|---|---|
| A. Frequency-ordered seed extension with exit cost, in parallel batches | Fast; proven base-level sensitivity | Fragments; needs careful overlap handling |
| B. Capped seed-sharing graph -> pairwise local alignments -> loci -> families | Finds natural copy ends; suits ends-against-spanners | Quadratic risk: needs partner caps (~200) and P1 first |
| C. All-vs-all | Simple | ~4x10^10 chance seed hits at 400 Mb, w=11 (D). Rejected |

Lean: A or B with P2 seeds, then P5 on both edges. Either way, join fragments whose copies are repeatedly adjacent and colinear. Rounds: discover, mask softly, repeat on the remainder.

### 6.2 LTR

| Option | For | Against |
|---|---|---|
| A. Terminal-repeat pairs, 13-15-mer chains, several nearest copies each way | Finds TRIM, LARD and non-autonomous families | Weak precision alone |
| B. RT/RH/INT clusters, lineage-sized flanks | FDR 1.4-6.2% | Misses non-autonomous; needs HMMs |
| C. From the repeat library: family whose copies form LTR-INT-LTR | Reuses 6.1; good for solo LTRs | Needs multi-copy families |

Lean: A + B, scored together, with C to rescue. Points to settle:
- Edges by change-point, then one joint maximisation of motif, TSD (4/5/6), PBS and PPT, using the same offset in both LTRs.
- Two thresholds: accept alone, or with family support (other copies, same edges, different flanks).
- Leak past an edge is a strong penalty, not a veto, because elements do insert into other repeats.
- LTR 80-7,000 bp; element <=30 kb after excision; a separate small band (LTR 50-500, distance 100-2,000). Identity down to ~75-80%.
- 30 bp exact seeds fail beyond ~10% divergence: 29 of 92 found at 15%, against 74 of 92 for 13-mers (V).
- Nesting: accept the best non-crossing set, excise, close the gap, repeat. Maize needs this (67.7% of internal regions hold other LTR elements, V); rice much less (8%).
- Bound the work per window.

Starting log-odds are in ltr 12. The leak, domain-order and family-support weights there are guesses. Score controls with the same maximisation, or all of them are overstated.

### 6.3 SINE

| Option | For | Against |
|---|---|---|
| A. Tail + touching TSD + `Y\|AA`, no boxes | No library or promoter needed; 20 s per 345 Mb in Python (E, not re-checked) | L1-type tails only, as tested |
| B. A and B boxes + tail + touching TSD | 98% of calls in SINEs (E, partly circular) | Misses 5S, 7SL-variant and degraded heads |
| C. Short families from 6.1, then P6 and a tail test | Any tail type | Depends on coarse discovery |

Lean: A to seed, P6 to accept, boxes to classify, C for other tails. Acceptance as in nonltr 5 (real - permuted >= 0.15 and permuted < 0.10, or motif + boxes). **Tune this on small and old families**: known Arabidopsis SINEs had motif fractions of 0.17, 0.30 and 0.75.

### 6.4 LINE

| Option | For | Against |
|---|---|---|
| A. RT/EN anchor -> 3' tail -> recruit from the last ~300 bp -> 5' end from TSD-supported starts | Handles truncation properly | Needs protein models |
| B. Generic extension with truncation-aware edges | Finds families without intact ORFs | 5' ends uncertain |

Lean: A first, B for the rest. Report "5' uncertain" when support is missing. Never infer a boundary from a depth step alone: at one such step only 0.4% of copies had a TSD (E). Keep the best RNase H hit per region, since L1 RNase H also hits Ty3 aRH models.

### 6.5 TIR elements and MITEs

| Option | For | Against |
|---|---|---|
| A. Coarse families -> P5 -> P6 -> class from TSD length, motif, TIR | Strongest proof; works without a TIR | Needs >=3-5 independent copies |
| B. Short inverted-repeat index (50-800 bp) -> cluster by ends | MITEs sharing only their ends | Many chance hits; must feed A |
| C. Transposase -> outward search for TIR + TSD | Low-copy autonomous parents | Domesticated genes |

Lean: A as the core, B and C as feeders. Independent copies needed at 18.6 nats if every copy matches (D): TA ~5, TWA ~4, 5 bp or 8-9 bp ~3, TTAA ~3. The median share of copies with an exact TSD was only 53% (E), so plan for about twice as many. For TA and TTAA use a genome-wide motif null plus both edges plus TIR or motif. Emit "superfamily unknown" when the margin is small.

### 6.6 Helitron

| Option | For | Against |
|---|---|---|
| A. 3'-end families (edge + CTRR + T) -> 5' edges within each (TC, A) -> co-occurrence or empty site | Matches the biology; survives gene capture | Needs copies |
| B. Rep/Hel anchor -> ends | Gives class and strand | Misses orphan families |
| C. Pattern or CNN end models | High sensitivity | Precision, or training bias to a few maize-like families |

Lean: A with B as support, and a separate HLE2 branch. The hairpin is a score only. Set the acceptance bar highest here, since a false family costs more bases than a missed one gains. Rice, best published sequence-level precision: 0.46 (HiTE) and 0.44 (DeepHel), both V.

### 6.7 Rare classes

Protein-led only: Crypton (YR without RT), Maverick (POL-B and INT within 25 kb, plus ATPase or PROT), DIRS/Ngaro (RT + YR), Penelope (RT + GIY-YIG), EVE (PARA-RT + MP/CP). Find edges with P5 if there are copies; otherwise report as fragments.

### 6.8 Tandem

| Option | For | Against |
|---|---|---|
| A. Distance scan, then local DP and consensus | Fast; period and monomer; families can be rescanned | Prototype covered only 58-62% of TRF bases; the rest was not examined |
| B. HMM (ULTRA-like) | Real statistics | ~115 CPU h on human with indels (V) |

Lean: A with an SSR tier, and a rescan with family monomers. FDR from window shuffling, plus a Markov null.

### 6.9 Final annotation

| Option | For | Against |
|---|---|---|
| A. Own library search + Viterbi + bracket DP | Keeps discovery evidence; fast; per-copy labels | Most engineering |
| B. Greedy best-hit with masklevel | Simple | Loses nested structure |
| C. Call RepeatMasker | Trusted | Slow; external dependency; loses evidence |

Lean: A, with C as an outside check during development. Label copies intact, truncated, solo, internal-only, tandem or nested. Allow joins of >=50 kb when the gap is filled by complete inserts (P). Per-family thresholds at decoy FDR <=0.2% (V, Dfam's rule); a pure count needs >=500 hits, so small families need a fitted tail or pooling (D).

### 6.10 Classification

- Order of evidence: protein domains in order > paired ends with TSD class > homology to a labelled family > unknown.
- RVT_1 shows "TE" almost perfectly but not which class: resolve with neighbours (table in bench 4.3).
- Use `data/domains/te_pfam.tsv`, not Pfam names: PF20700 "Mutator" is Kolobok, PF02994 "Transposase_22" is L1 ORF1, PF01582 "TIR" is an immune receptor.
- Match RNA classes on the exact top-level class. A substring test for `RNA` deletes tRNA-derived SINEs.

---

## 7. Benchmark protocol

### 7.1 Data on disk

| Set | Use | Caveat |
|---|---|---|
| Rice MSU7, chr1 for quick runs | tuning, all plant classes | CDS "nonTE" contains TE-like loci; use `cds.hostdomain.bed` |
| dm6 | tuning, clean genes | few families |
| `data/sim` s6, s20; TEtrimmer sims | tuning; nesting and boundaries. s6/s20 include gene-family and duplication decoys | simulated families follow our own rules, so scores are optimistic. Every simulated LTR carries a near-perfect iMet PBS, so **do not tune the PBS weight here** |
| `data/sim` null6, null20 | false families on TE-free sequence | contains no genes or duplications |
| **Hold-out:** ce11, hg38 or CHM13 chr21+22, Arabidopsis | release candidates only | hg38: LINE/SINE-rich, duplications. ce11: large gene families |
| Citrus 14Q044 | coverage and practical check, **not boundary or class truth** | see below |

Citrus reference limits: 49% of LTR-class entries lack a terminal repeat; 12 SINE families (E, provisional) are unlabelled or labelled LTR, hAT or LINE; 84 of 93 families with a significant TSD have an end off by >=1 bp (upper bound); 21 LINE consensi are antisense; seven satellite entries are one family. A disagreement here is a question, not an error.

### 7.2 Metrics, always reported together

```
A bp        sens, prec, F1, MCC: overall TE and per class. Tandem scored apart. Unknown in its own
            column. Missing contigs = all FN.
B library   Perfect / Good / Present (RM2 rules) by class; % of families with no reference match;
            families per reference family found; length ratio to reference.
C copies    one-to-one reciprocal overlap at 0.80 / 0.95 / 0.99
D edges     distance to true end (simulation), and share of copies with a TSD at our edges (real data)
E genes     bp of host-domain CDS masked, relative to the reference annotation
F negative  families and bp per 100 Mb of simulated TE-free sequence. Target 0
G hard set  satellites, tandem genes, duplications, paired MITEs, paired solo LTRs, NLR clusters,
            two haplotypes in one FASTA
H calibration  reported q-value against observed error in simulation
I cost      wall time, CPU time, peak memory; identical output for 1 and 16 threads
```

### 7.3 Reference numbers

| Quantity | Value |
|---|---|
| CDS masked by curated TE annotation | rice host-domain 1.58%; Arabidopsis host-domain 0.64%; dm6 0.112%; ce11 0.303%; hg38 0.568% |
| TE share of genome | rice 46.5; Arabidopsis 19.98; dm6 16.83; ce11 10.35; hg38 21+22 43.72; CHM13 21+22 38.53% |
| RM2 library, rice / fly, our blastn scorer | 332 / 68 Perfect, 75 / 43 Good, 522 / 79 Present |
| RM2 false families on TE-free sequence | 1 (fly-like), 5 (zebrafish-like) |
| Mean MCC in simulation (TE_Bench) | RM2 0.85, Earl Grey 0.83, EDTA 0.64 |
| Noise floor | MCC differences below ~0.03 |

Rules
1. Run every competitor through **our** scorer. "Perfect" rice counts for published tools range from 155 to 1,078 with different scripts and references.
2. Truth is incomplete. Before counting an unmatched family as false, run P5 and P6 on it, and inspect a random sample.
3. Tune thresholds on tuning sets only. One pass on the hold-out per release candidate.
4. Ablate each evidence term. Several weights are guesses, and the PBS, PPT, TSD and motif terms are correlated.
5. Include at least one genome rich in LINEs and SINEs. EDTA, developed on plants, labelled >=40% of vertebrate non-LTR elements as DNA transposons (V).

### 7.4 Problem found in the current evaluation code

`eval/library_eval.py` line 36 skips any sequence whose name *contains* `trna` by default. Names carry the class (`sim015#SINE/tRNA`), so **every simulated SINE family is dropped** from the library score (2 of 2 in s6, 5 of 5 in s20), with 1 of 1 in the dm6, 2 of 3 in the ce11 and 4 of 65 in the human Dfam lineage library. Predicted families named `SINE/tRNA` are dropped too. Rice is unaffected. The skip should compare the exact top-level class after `#`. I did not change the file.

---

## 8. Open questions that could change the design

1. **Do P5 and P6 hold outside Citrus?** Lambda 0.3 and the TSD threshold come from one haplotype with near-correct starting edges. *Test first on rice and dm6*, starting from raw discovery output.
2. How much do coarse edges degrade P6? The shift scan covered only +-5 bp.
3. PBS sets for animals and fungi: untested.
4. SINE seeding with poly(T) or microsatellite tails, and in animal genomes: untested.
5. Performance on AT-rich or very GC-rich genomes, where chance rates move by an order of magnitude.
6. Tandem recall for satellites unlike the reference library.
7. How often the internal-edge TSD test and within-genome empty sites are usable in practice.
8. Class weights for the joint decision. No labelled set is free of the errors we want to avoid.
9. Conflicting TSD lengths (Polinton 5/6, Zator 3/4, ISL2EU AT/TA, MULE 7-10): support all.
10. Licence confirmation for RepeatPeps (CC0 by inference) and REXdb v4.0. CC0 confirmed: Pfam, Dfam 4.0, the dfam.org Repbase archive. REXdb v3.0 is CC BY 4.0.
11. Speed figures were taken on a loaded machine and not re-checked. Re-measure before promising runtimes.

Operational: `/tmp` is a 16 GB RAM disk, 89% full at the time of writing. The tool needs an explicit temporary directory and should default to the output directory.
