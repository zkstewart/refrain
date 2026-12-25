# Fact-check of the research reports

Date: 2026-12-25. Scope: the algorithm-critical claims in `ltr.md`, `nonltr.md`, `dna.md`, `tandem.md`, `general.md`, `algos.md` and `bench.md`, plus file integrity under `data/`.

**How a verdict was reached**
- **confirmed (text / code)**: the number was found in the cited paper's text, or in the source file itself. Paper texts were mostly the copies the first researchers had downloaded, so a wrong download would not be caught.
- **confirmed (recomputed)**: a new script or independent re-implementation gave the same number from the raw data.
- **confirmed (re-derived)**: recounted from the original researcher's saved intermediate file, or by re-running their script. Weaker: errors upstream of that file would survive.
- **wrong -> correction**: fixed in place in the report.
- **unverifiable / not re-checked**: listed in section 4. Do not read these as confirmed.

## 1. Errors found and corrected in place

| # | Report | Was | Now | Evidence |
|---|---|---|---|---|
| 1 | ltr | LTR_retriever flank/TSD module removed **42.6%** of rice candidates | **54%** (2,711 of 4,997 that reached it) | Published paper PMC5813529. 42.6% is only in the 2017 preprint |
| 2 | ltr | "up to 99%" canonical, **<0.1%** non-canonical in rice | "about 99%" and **<1%** | same |
| 3 | ltr | non-canonical module on lotus: sens 74.7, prec 81.6 | **75.6 / 87.8** | same |
| 4 | ltr | >99% of intact rice elements <4 My | **>98% within 2.5 My** | same |
| 5 | ltr | Module 1 removes 4-12% | **4% (maize) to 19% (rice)** | same |
| 6 | ltr | Citrus library: 571 of 1,138 LTR-class entries have terminal repeats | **803 of 1,577 (51%)**. The scan behind table 2.3 stopped early: all *C. maxima* and most *C. reticulata* entries were missing, and 39 scanned entries were MITE/RXX | recomputed with blastn on the full library |
| 7 | ltr | section 0 chance rates (0.12-0.15%, 60-75) disagreed with section 4 | 0.10-0.15%, 54-75 | arithmetic |
| 8 | tandem, general | reversed genome used as a null for de novo TE structure and families | **Not a null.** Repeated copies, LTR pairs, TIRs and TSDs all survive reversal. Usable for library-homology FDR only | contradiction with algos.md 8.1; confirmed by construction |
| 9 | general | EDTA `flanking_filter`: >=80% identity, >=80% coverage, more than 1 match rejected | Those are script defaults. EDTA calls it with 90%, 0.9 and at most **20** (TIR) or **5** (Helitron) matches | EDTA_raw.pl lines 669, 746; dna.md was right |
| 10 | tandem | TRF band radius = floor(2.3*sqrt(PI*d)) | **max(6, that)**. For d <= 20, detection counts no neighbouring distances | tr30dat.h `MINBANDRADIUS 6`; tr30dat.c 3841-3853 |
| 11 | tandem | SRF drops tandem LTRs by requiring >=2 copies | Only at the abundance step (<2 mid-sequence, <1.5 near ends); assembly can still output them | PMC10760446 |
| 12 | tandem | library satellites: eight entries discussed | **Ten**: 8 *Citrus* + 2 *Murraya*. MURKO_SAT2 (131 bp) is unrelated to the rest | library FASTA, edit-distance matrix recomputed |
| 13 | dna | IS481EU/Banshee TSD 4 or 15 | **~4, ~15 or ~25**, mixed within a family | 10.3390/biology12030365 |
| 14 | dna | `GC.CG.{9}CTRR` "near-universal" | most widely shared: 70.9% (maize), 62.9% (rice) of validated Helitrons | 10.1073/pnas.1410068111 |
| 15 | bench | TE coverage ce11 10.28, hg38 43.70, CHM13 38.52; CDS masked 0.302, 0.566% | **10.35, 43.72, 38.53; 0.303, 0.568%** | A class filter on the substring `RNA` also dropped `SINE/tRNA*`. Recomputed |
| 16 | bench | simulated genomes 50 Mb/50% and 100 Mb/75% TE | nominal. Measured **45.35 Mb/44.6%** and **86.66 Mb/70.8%** | recomputed from FASTA + GFF |
| 17 | bench | 661 MB of truth data | 692 MB (660 MiB) | SOURCES.tsv sum |

**Wording that overstated the evidence (qualified in place)**
- general: RECON's `==` bug disabled only the *last-case* merge. Normal family merging over primary edges worked.
- general: "repeat-count finders mask multi-copy genes" is tool-specific. On human genes with >=10 copies, exon specificity was RECON 90.4%, RepeatMasker 84.3%, WindowMasker 80.6%, Red 68.5%, RepeatScout 53.1%.
- algos: RepeatMasker's reversed-sequence rates (0.08%, 0.01%) come from about 1 Mb per species, so 0.01% is ~100 bp.
- tandem: in the longdust speed table SDUST ran at `-t30`, tantan at `-w500`, TRF at `-l12`, not defaults.

**Warning for implementers from item 15:** match RNA classes on the exact top-level class. A substring test silently discards tRNA-derived SINEs. It is the same type of mistake as Earl Grey's `-norna`.

## 2. Claims that were unverified and are now settled

| Claim | Verdict |
|---|---|
| Pfam -> DNA transposon superfamily mapping (dna 1.5) | **Confirmed** for 26 of 27 accessions tested, by `--cut_ga` hits against RepeatPeps. **PF07592 (Zator) has zero hits**: do not use it. PF00665 rve is overwhelmingly LTR |
| Clementine CL1-CL4 = 3.16, 3.01, 1.55, 1.21% | **Confirmed** in the main text of PMC6377768. "CL1 = 181 bp" stays unverified |
| RepeatScout needs about 5 / 8 / 15 copies at 80 / 70 / 60% identity | Arithmetic **confirmed** (5, 7.5, 15). Behaviour in practice not tested |

## 3. Confirmed claims

**LTR.** EDTA rice figures (>=93% sensitivity, 84.9 +/- 7%, 94.8%), Table I and Table II values, TSD 93.4/6.2/0.4%, retroviral TSDs, tRNA usage, chromodomain shares, TRIM statistics, sugar beet counts, solo:intact ratios, LtrDetector Table 3, DANTE_LTR FDRs and windows, half-lives, Caulimoviridae densities (text). LTR_retriever flank test, motif list and pass rules (code). PBS result **recomputed**: 0.659 / 0.858 / 0.905 / 0.925 at 0 / 1 / 2 / 3 mismatches against 0.00 / 0.03 / 0.46 / 3.7% background; PPT 85.6 / 69.2 / 37.3%.

**Non-LTR.** Szak and Nummi numbers, RTE and L1 TSD ranges, tail table, MGEScan domain lengths, AnnoSINE Table 2, box consensus, SINEBase lengths, Penelope architecture (text); SINE-Finder pattern and `FR` default, MGEScan 2,000 bp padding, HiTE `min()` test (code). SINEBase regex 133/231 and scorer 214/231 (report 213); random 250-mer rate 4.4% (report 3.9%).
The Citrus SINE families were **recomputed** with new code (exact matches only, TSD >=12): F0 0.60 v 0.002 permuted, F1 0.71 v 0.000, F4 0.70 v 0.004, F29 0.44 v 0.000, F32 0.55 v 0.050; all 12 separate clearly. In 14Q044 hap1, 35 of 877 near-full loci are labelled RSX (4%; report 40 of 1,352, 3%).
Caveat: the `Y|AA` fractions depend on allowing +-1 bp placement. With maximal exact extension and no tolerance they fall to 0-39%. Implement the +-1 bp scan or the motif term will look useless.

**DNA transposons.** All TSD and terminus entries checked against Kojima 2020 Table 5 and Feschotte & Pritham Table 1; Academ, Crypton, HINE geometry, HELIANO, MITE-Hunter, P-MITE, DeepHel, HelitronScanner and HiTE figures (text); TIR-Learner and HiTE rules (code). Chance rates and the TSD permutation counts (98 of 204, null maximum 7.17, 5 satellites, 16 of 25 LTR controls at 5 bp, 84 of 93) re-derived. Edge change-point **re-implemented**: lambda 0.3 gives 0.55 exact, 0.82 within 1 bp, 0.97 within 3 bp. Splitting the families in half gives 0.78 and 0.87 within 1 bp with the same best lambda, so 0.3 is not an overfit *on this genome*.
Nuance: the hAT-Charlie palindrome is recorded for 36 of 75 annotated families; 35 of 75 have no recorded preference. Use it as a prior only.

**Tandem.** TRF tuple sizes and redundancy rule, ULTRA defaults and P-value constants, SDUST, RepeatMasker TRF stages (code); speeds, longdust, tantan, tRNAscan-SE, NUPT, tandem genes, Lathyrus, BISER, centromere figures (text). Re-derived from saved alignments: 181 bp family 39.81 Mb, 99.57% in arrays >=10 kb; TRF on real, reversed and shuffled Chr06. Small difference: the 156 bp repeat gives 12.3% in long arrays against 11.8% reported.

**General tools.** RepeatScout parameters and the hard-coded `bEnd = 50000000`; RepeatModeler sampling, 5-instance and 16-element cut-offs and the 20250520 comment; RECON thresholds; Refiner settings; EDTA 280 Mb comment; Red (code). BWR-finder, TE_Bench, Earl Grey, PanTEon, TEtrimmer, EDTA commentary, MCHelper (text).

**Algorithms.** 20p43g matrix and its transpose, recipes, rmblastn mapping, complexity adjustment, Kimura, consensus caller, HMMER filters, aurora and RepeatAfterMe defaults (code); Dfam, GARLIC, BATH, MATCHER, OneCode (text). **Recomputed** with new code:
- Seeds: d=.25/L=100 0.80 / 0.68 / 0.35 (report .81 / .67 / .36). PatternHunter anchor 0.469 v 0.304.
- Boundary: 10 copies at 20% divergence 0.89 exact (report .87); 5 copies 0.64 (.63).
- Ungapped lambda is identical. Gapped lambda from 1 kb pairs is 0-2.5% lower (20p43g .1114 v .1126; 25p35g .0992 v .1013), so chance hits at score 225 come out up to ~25% higher (3.5 v 3.0; 28 v 22). Treat K-A values as good to about +-25% in E.

**Benchmarks and licences.** Domain hit counts all match. The RM2 baseline reproduces exactly (rice 332/75/522/1,698; dmel 68/43/79). CC0 confirmed for Dfam 4.0 (relnotes), Pfam 39.0 (relnotes section 12) and Repbase archives (site text, 336 releases). REXdb v1.0 on Zenodo is CC BY 4.0 and contains Viridiplantae **v3.0**, not v4.0. TEsorter is GPL-3.0. RepeatPeps.lib is md5-identical in Dfam 4.0 (re-downloaded).

## 4. Unverifiable or not re-checked

**Unverifiable from what is available**
1. CC0 for RepeatPeps.lib is an inference from its place in the Dfam release. REXdb Viridiplantae v4.0 has no licence statement. Ask the authors before bundling either.
2. AnnoSINE HMM, MSU7 and Yuan & Wessler HMM licences: none found.
3. HiTE's `min` v `max` as a bug: the code is as quoted, the intent is inference.
4. Effect of the RepeatScout 50 Mb limit and the RECON bug on published libraries: not tested by anyone here.
5. Full TSD table of Yuan & Wessler (Table S1), per-motif counts of non-canonical LTRs, Bel-Pao TSD length.
6. Polinton TSD (5 or 6), Zator (3 v one 4 bp entry), ISL2EU (AT v TA) and MULE (8-9, 9-10 or 7-10): the primary sources disagree. Support all values.
7. Citrus LTR-RT half-life (6.92 My): the text matches, but the rate and definition are the authors' own.
8. BWR-finder, RRE, ParTEA and TIR-Learner v4 figures are preprints; most tool papers benchmark their own tool.

**Not re-checked in this pass**
- Citrus L1 metrics (lengths, truncation shares, 36 of 95 families) and the box-free poly(A) scan counts (318,832 -> 1,580). Only the resulting SINE families were tested.
- Speed measurements: k-mer distance scan (90 Mb/s), hmmsearch extrapolation, the 20 s Python scan. All were taken under shared load.
- Scan recall (>99.9%) and "no block at 3% support" on the shuffle: one chromosome, one seed.
- LTR PBS offsets in Citrus, 45S and 5S unit lengths, tandem share of Gypsy consensi (46%).
- The Helitron hairpin statistics; per-class Dfam TIR length table.
- Citrus-specific results rest on one or two genomes. None has been repeated outside Citrus.
- GitHub API facts were partly blocked by rate limits; EDTA and riceTElib file lists were confirmed from the web pages instead.

## 5. Data integrity

| Check | Result |
|---|---|
| 67 files in SOURCES.tsv: md5 and size | all match; no unlisted or missing files |
| gzip and zip tests | all pass |
| dm6 genome and `.out`, ce11 chromOut, hg38 chr21/22 | md5 match UCSC |
| hg38 rmsk rows chr21 / chr22 | 64,812 / 79,526 locally v 64,812 / 79,521 in the UCSC table |
| RepBase31.11 | sha256 matches releases.json |
| MSU7 | 66,338 proteins = 66,338 mRNAs; 55,986 loci |
| Reference annotations | no coordinate beyond a sequence end; all main chromosomes covered to the last ~50 kb |
| CDS BED files | sorted, non-overlapping, sizes as reported |
| `data/work` genomes | identical to the benchmark sources |
| `data/citrus` | identical to the `/mnt/f` originals |
| `data/sim` (s6, s20) | indexes match; truth and decoy intervals in bounds |
| TEtrimmer simulations | GFF in register with the sequence; no unannotated library sequence found |

A full `/tmp` at about 15:17 (bench.md section 6) is a possible cause of the short Citrus table in item 6, but this was not established. No file under `data/` shows truncation.

## 6. Contradictions between reports

| Topic | Resolution |
|---|---|
| Reversed sequence as null (tandem, general v algos) | algos is right |
| EDTA flank filter thresholds (general v dna) | dna is right |
| HiTE homology threshold for >5 copies: 0.70 (dna) v 0.70/0.80 (general) | both right: 0.70 TIR/Helitron, 0.80 non-LTR |
| REXdb profile counts: 235 + 45 (ltr) v 266 (algos) | both right: 14 names are shared between the plant and metazoan files |
| MITE tool run times differ between papers (detectMITE 10.8 v 7 h; MITE-Hunter 28-44 h) | hardware dependent; do not rank tools on them |
| "Perfect" rice families 1,078 (HiTE), 297 (BWR-finder), 332 for RM2 (here) v 155 (BWR-finder) | different references and scripts. Only compare within one evaluation |
