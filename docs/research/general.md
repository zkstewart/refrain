# General-purpose de novo repeat discovery and TE pipelines

Compiled 2026-12-25. Scope: algorithms, thresholds, benchmark numbers and failure modes of general repeat finders, integrated pipelines, library polishers and TE classifiers.

**Evidence tags**
- `[S]` read in source code (commit/date in section 12)
- `[P]` read in the paper's or preprint's full text
- `[A]` abstract only
- `[D]` my own derivation or interpretation of `[S]`/`[P]` facts, not tested by running anything
- `[M]` from memory, not checked in this session. Verify before relying on it.

No tool was run. All benchmark figures are as reported by the cited authors.

---

## 0. Findings that should drive the design

1. **Base-level masking is close to solved; family models are not.** On rice, five very different configurations reach 91-95% base precision, while the best one recovers a single-sequence >95% match for only 297 of 2,627 curated rice library entries (11%) and any match at the "Present" level or better for 863 (33%) `[P: BWR-finder]`. TEtrimmer's authors found that no tested approach consistently recovered more than 50% of the reference consensus library `[P]`.
2. **Tools trade fragmentation against recall, and the common metric hides it.** HiTE has the most Perfect rice models but 64% base sensitivity. Seed-extenders have 90-93% base sensitivity but two to three times as many consensi and many fragments `[P: BWR-finder]`.
3. **Boundary evidence is the strongest single precision lever.** HiTE's "homology must stop at the boundary" filter raised TIR precision from 0.649 to 0.906 while sensitivity fell only from 0.997 to 0.974. EDTA's TIR filter moved precision from 0.568 to 0.690 `[P: HiTE]`.
4. **Cross-class contamination is a main source of structural false positives.** Removing LTR sequence from TIR-Learner candidates cut FDR from 57.3% to 30.8% with sensitivity about unchanged. Raw HelitronScanner FDR was 93.7% `[P: EDTA]`. EDTA's current source records 280 Mb of maize LTRs annotated as Helitron because "richness" decided the winner `[S]`.
5. **Copy-count cut-offs are used as a stand-in for "not a segmental duplication".** RepeatModeler's source says so explicitly and accepts losing rare families `[S]`. Direct boundary and TSD evidence would be a better test `[D]`.
6. **Every pipeline builds a library, then hands genome annotation to RepeatMasker.** Per-copy evidence from discovery is mostly lost; EDTA is the exception, merging its structurally intact elements back in. On a 20.3 Gb genome RepeatMasker alone took 17 days `[P: BWR-finder]`.

---

## 1. Seed-and-extend finders

### 1.1 RepeatScout (Price, Jones, Pevzner 2005, doi:10.1093/bioinformatics/bti1018)

Read: Dfam-consortium fork v1.0.7, `build_repeat_families.c` `[S]`.

| Parameter | Default | Note |
|---|---|---|
| l (seed) | ceil(1 + log4(L)) | 14 for a 40 Mb sample, 16 for 374 Mb rice, 17 for 3.1 Gb `[D]` |
| match / mismatch / gap | +1 / -1 / -5 (linear) | linear gap limits indel-rich families |
| band (maxgap) | ±5 | cannot cross larger indels |
| L (max extension per side) | 10,000 | |
| MAXN (occurrences) | 10,000 | first 10,000 in list order |
| CAPPENALTY | -20 | local-exit penalty per occurrence |
| MINIMPROVEMENT | 3 per consensus column | |
| WHEN_TO_STOP | 100 columns without progress | |
| MINTHRESH | 3 | RepeatModeler passes 10 |
| GOODLENGTH | 50 | RepeatModeler passes 100 |
| TANDEMDIST | 500 | same-strand seeds closer than this: one is dropped |
| MAXENTROPY | -0.7 (sum p ln p) | low-complexity seeds ignored |

```
table = canonical l-mers with freq >= min; drop low-entropy; drop same-strand hits < TANDEMDIST apart
while best seed freq >= MINTHRESH:
  pos[1..N] = unmasked occurrences of the most frequent l-mer (cap MAXN), with strand
  for side in (right, left):
    score[n][off] = l*MATCH + |off|*GAP                 # off in [-5, 5]
    for y in 1..L:
      choose base a maximising  SUM_n max(0, best_ever[n] + CAP, max_off S(n, y, off, a))
      update DP rows with a
      if total >= besttotal + (y - besty)*MINIMPROVEMENT: besty = y; besttotal = total
      if y - besty >= 100: break
    truncate consensus at besty
  if len >= GOODLENGTH: report
  for every l-mer of the consensus, for every unmasked genome hit:
    banded-extend against the consensus, mask that interval, decrement freq of all l-mers inside
```

- **Objective.** The `max(best_ever + CAP, 0, current)` term lets each copy end anywhere for a fixed cost of 20, so the consensus ends where too few copies still pay their way. This is the useful idea: a *summed local-with-exit score*, not a majority vote `[S]`.
- **Implied depth requirement.** An occurrence at identity *i* to the consensus gains 2i-1 per column. Extension needs a total of 3 per column: about 5 copies at 80%, 8 at 70%, 15 at 60%, ignoring indels `[D]`. This is why older or 5'-truncated families stop early.
- **Cost.** Per family about N x length x 4 bases x 11 offsets x up to 11 previous offsets `[D]`. Greedy and serial, because masking changes later seed counts.
- **Filters.** `filter-stage-1.prl` drops consensi with >50% TRF-masked or >50% DUST-masked bases, or length <=50. `filter-stage-2.prl` drops those with fewer than 10 RepeatMasker hits (not used by RepeatModeler) `[S]`.
- **Latent code problem** `[S]` + `[D]`: in both 1.0.6 and 1.0.7, `compute_score_right/left` calculate contig boundaries and then overwrite them with `bStart=0; bEnd=50000000`. By my reading, extension can run across contig joins, and occurrences beyond position 50,000,000 stop scoring in the direction of increasing coordinates. RepeatModeler's 40 Mb sample avoids the second effect. Direct runs on genomes over 50 Mb may not. Not tested.
- **Reported failures.** Mean consensus length about 500 bp against 2,000-2,800 bp for RECON/GROUPER/PILER `[P: Flutre 2011]`; head-to-tail homodimers of Copia, DIRS and HERVL in simulation `[P: Rodriguez & Makalowski 2022]`; about 11 days on human against 87 min for Red `[P: Girgis 2015]`.

### 1.2 REPrise (2025, doi:10.1186/s13100-025-00353-0) `[P: preprint, 10.1101/2024.01.21.576581]`

RepeatScout scheme with three changes: seeds allowing d mismatches (d = 0, 1, 2), affine gaps (open 5, extend 1, band 5), and **loose masking** (mask only seeds used for the detected family, then CD-HIT at 80%).

- Tuned k on rice: 15 / 21 / 25 for d = 0 / 1 / 2. Performance depended strongly on k.
- On rice, loose masking probably contributed more than affine gaps (authors' inference).
- d = 2 took about 42 times as long as d = 0.
- Largest sensitivity gain was in non-LTR elements.
- Lesson: RepeatScout's aggressive masking consumes related families that share a seed.

### 1.3 BWR-finder (preprint Aug 2026, doi:10.64898/2026.08.03.738468) `[P]`

- Whole algorithm on a run-length BWT/FM-index: depth-first k-mer enumeration with pruning on effective (unmasked) frequency; bidirectional extension by LF/FL mapping; masking with per-base bit vectors.
- Seeds are extended **in parallel without frequency ordering**. The authors attribute much of the fragmentation and redundancy to this.
- Memory 0.76-0.81 GB on rice and 6.5-6.9 GB on human. Runtime is close to linear up to 87.2 Gb (R² = 0.990).

### 1.4 phRAIDER (2016, doi:10.1093/bioinformatics/btw258) `[P]`

One pass with a spaced seed; finds "elementary repeats": maximal strings whose seed-length parts never occur independently at frequency >= f. 8 min against 70 min for RepeatScout on human chr1. In an independent test at 70% identity it covered about 25% of TE bases, against 60% for P-Clouds and 85% for Red `[P: Rodriguez & Makalowski]`. A clean formalism, but too brittle to divergence.

### 1.5 GRF, interspersed mode (2019, doi:10.1104/pp.19.00386) `[A]`, readme `[S]`

Seed 20 bp, minimum 3 copies, column identity >=80%, at most 2 mismatches per copy, **no indels**. Lowest sensitivity (75%) of the general finders in the EDTA rice benchmark, attributed to the lack of gaps `[P: EDTA]`.

### 1.6 ReAS (2005, doi:10.1371/journal.pcbi.0010043) `[P]`

Works on raw reads. Pick a high-depth 17-mer (depth >=14 at 6x), trim reads to 100 bp around it, align with ClustalW, extend with high-depth k-mers at the ends, use clone pairs to break bad joins. Recovered 95.8% of 54 high-depth Repbase rice TEs, some only as fragments. Of 8,411 outputs, 4,637 were judged probable artefacts.

---

## 2. Self-alignment and clustering finders

### 2.1 RECON (Bao & Eddy 2002, PMC186642) `[P]` + v1.10 source `[S]`

Terms: *image* = one side of a pairwise alignment; *element* = inferred copy; *family* = connected component of elements.

```
1 eledef    single-coverage clustering of overlapping images (overlap >= 0.5 of either length, min 10 bp)
2 eleredef  for each element: collect end points of images from its partners
            cluster end points (<= 20 bp from cluster start, <= 10 bp from previous)
            m = images crossing the point by > 10 bp on both sides; n = end points in the cluster
            SPLIT if n >= 2*m                                  # FUDGE = 2
            cut images, drop pieces < 30 bp, re-cluster, repeat over neighbours until stable
3 edges     primary   = image(s) covering >= 0.9 of an element with both ends within 10 bp,
                        or a consistent chain of partial images doing so
            secondary = partial similarity only
4 edgeredef if length(self)/length(partner) < 0.7, keep only the best such primary edge
5 famdef    families = connected components over primary edges
```

- **Core idea to keep:** in a real repeat with random deletions, alignment end points scatter. At a true boundary, or between two elements joined by a segmental duplication, they **pile up**. The test compares ends with spanning alignments.
- **Where it breaks (authors):** solo LTRs create a real pile-up inside full elements and split them; preferentially transposing composites are not split; small partial families are not merged into the full-length one. Its Alu consensus was LLR (one and a half Alus) because the longest copies had that form.
- **A 24-year-old bug** `[S]`: in `edge_repair()` the statement that should promote an orphaned element's best secondary edge read `type == 'P'` (comparison) rather than `type = 'P'`. This *last-case* merge step therefore never took effect (ordinary merging over primary edges did work) until v1.09 (never officially released) and v1.10 (2026). A second bug discarded the loaded list of redefined partners. Fragmented RECON families in all earlier RepeatModeler and REPET results may partly reflect this `[D]`.
- **Cost:** 4 CPU h for 3 Mb of human and 39 CPU h for 9 Mb in 2002. Cost depends on repeat density. I/O fixes in 1.09 gave about 12x on a large run (20 min to 1 min 43 s) `[S: README]`. Limit of 1,200 images per element; elements with >500 images and >5 images per partner are discarded as tandem.

### 2.2 PILER (2005, doi:10.1093/bioinformatics/bti1003) `[A]` + `[M]`

Works from PALS local alignments and recognises alignment *patterns*. `[M]`: DF (dispersed families: isolated global alignments of similar length), PS (pseudosatellites), TA (tandem arrays, pyramids of off-diagonal hits), TR (terminal repeats). Very specific, low sensitivity. In REPET tests it was the least sensitive of the three clusterers `[P: Flutre 2011]`.

### 2.3 REPET TEdenovo / TEannot (Flutre 2011, doi:10.1371/journal.pone.0016526) `[P]`

```
genome -> 200 kb chunks, 10 kb overlap -> BLASTER all-vs-all (stringent)
drop alignments > 20 kb (segmental duplications)
cluster separately with GROUPER, RECON, PILER; drop clusters < 3 members; keep the 20 longest sequences
GROUPER chains: drop if summed length > 20 kb and genomic span > 30 kb
MSA with MAP -> consensus -> feature-based classification
remove redundancy by class: "incomplete" may be absorbed by "complete", never the reverse
TEannot: several search tools, empirical filtering, then joining of fragments of one copy
```

- The clusterers are complementary: in D. melanogaster 4 references were recovered intact only by GROUPER and 9 only by RECON; in A. thaliana 8 and 15.
- Naive removal of contained sequences deleted well-classified consensi in favour of longer chimeras. The class-aware rule above fixed that.
- Independent simulation: most models of any tool, including dimers and nested chimeras (Jockey in Ngaro, Tc1-Mariner in HERVL), and no model for 730 Alu copies `[P: Rodriguez & Makalowski]`.

### 2.4 HiTE (2024, doi:10.1038/s41467-024-49912-8) `[P]` + v3.3.x source `[S]`

**Coarse boundaries (FMEA)**
```
TRF-mask (2 7 7 80 10 50 500), mask already accepted TEs
all-vs-all blastn of segments, e-value 1e-20
per query/subject/strand: sort HSPs; chain if gap on both query and subject < 4,000 bp
candidate = chained query interval, 80 <= length < 30,000; keep one of each query/subject pair
```
Libraries at this point are large and dirty: 112 Mb for rice, F1 0.598 at 95% coverage. The final library is 8.8 Mb with F1 0.936.

**Fine boundaries (`search_boundary_homo_v3`)**
```
copies: minimap2 -N 300 -p 0.2, >= 95% query coverage, up to 100; extract with 50 bp flanks; MAFFT
long elements (>1 kb): first test only the outer 500 + 500 bp
threshold t = 0.95 (<= 2 copies), 0.90 (<= 5), else 0.70 TIR/Helitron, 0.80 non-LTR
valid column: gaps <= half the rows. window homology = mean of max base fraction, ignoring rows > half gap
start side: slide a 20-column window inwards from the anchor to the first window >= t
            then a 10-column window over up to 100 outer columns; if homology continues, move the boundary out
            if the new boundary is < 10 columns from the alignment edge: REJECT (cannot show it ends)
run three rounds, re-aligning to the new consensus each time
```

**Structure checks after boundary finding**
- TIR: shift each end by 0-4 bp around A/T-rich ends; rank by edit distance of the first and last 5 bp, then by number of copies with TSD. TSD lengths tried: 11, 10, 9, 8, 6, 5, 4 (TTAA only), 3 (TAA/TTA, or CACTA/CACTG ends in plants), 2 (TA, or CCC...GGG in non-plants); one mismatch allowed at >=8 bp.
- Helitron: `ATC` near the start, `CTAGT|CTAAT|CTGGT|CTGAT` near the end.
- Non-LTR: tail within 10 bp of the homology boundary; TSD 8-20 bp within 50 bp upstream; needs >=5 copies with TSD or more than half of the copies.
- Low copy (<=5 for TIR and non-LTR, <=2 for Helitron): kept only with intact TIR or a transposition protein covering >=95% of its reference.
- Candidates starting TG and ending CA are dropped from non-LTR classes (a crude LTR guard).

**Cost and faults.** Authors: rice about 2 h, against 10 h (EDTA) and 26 h (RepeatModeler2). Independent: rice 1 h 47 min with 32 GB; human about 28 h with 92 GB `[P: BWR-finder]`. All-vs-all blastn is quadratic in the number of segments. Chaining across 4 kb joins neighbouring different elements. Old families with drifted ends or TSDs are discarded by design.

---

## 3. Region maskers without families

| Tool | Method | Reported behaviour |
|---|---|---|
| **Red** (2015, doi:10.1186/s12859-015-0654-5) `[P]`+`[S]` | k = floor(log4 G) clamped to 12-15; expected count from a Markov chain of order floor(k/2)-1; score = observed - expected if count >=3; Gaussian smoothing, half-width 20 (40 if GC <33% or >67%); second-derivative local maxima give candidates; self-trained two-class HMM over log scores | Human 87 min; sensitivity 83.9-94.3% on six genomes but 62.8% on human. Exon specificity for genes with >=10 copies: 68.5%, against RepeatScout 53.1% and RepeatMasker 84.3% |
| **WindowMasker** (2006, doi:10.1093/bioinformatics/bti774) `[A]`+`[M]` | k-mer counts, window average against percentile thresholds, linear time | Red paper: high tandem sensitivity, lowest TE sensitivity, by far the most bases called in random sequence |
| **P-Clouds** `[P: secondary]` | clusters related oligos into "clouds" | very fragmented; about 60% coverage at 70% identity |
| **REPuter**, **RepeatFinder** `[M]` | suffix-tree maximal exact/degenerate repeats; merging of overlapping repeats into classes | historical; no biological boundaries |

**Useful property:** a Markov-corrected k-mer score is a cheap, linear-time prior for where repeats are. It is not evidence of a TE.

---

## 4. RepeatModeler 1/2

RM2 paper: doi:10.1073/pnas.1921046117 (PMC7196820) `[P]`. Source v2.0.9 `[S]`.

**Rounds**

| Round | Method | Default sample | `-quick` / pre-2.0.4 |
|---|---|---|---|
| 1 | RepeatScout | 40 Mb | 40 Mb |
| 2 onward | RECON | 10, 30, 90, 270 Mb | 3, 9, 27, 81, 243 Mb |

Total default sample is about 440 Mb. Sampling is random 40 kb fragments, without replacement. Stops when the genome is exhausted or after the maximum-size round.

```
round 1: build_lmer_table -min 10; RepeatScout -minthresh 10 -goodlength 100 -stopafter 100
         drop families > 3 kb with > 90% off-diagonal self coverage (long satellites)
         drop families contained in another: >= 90% coverage, <= 15% divergence, < 80 bp unaligned at each end
         keep families with >= 5 instances; use the 100 longest
round r: TRF mask -> mask with all families so far (rmblastn, minscore 250, gap -25/-5, word 7,
         complexity-adjusted) -> all-vs-later alignment, same scoring -> RECON -> families with > 15 elements
         -> Refiner on each
final:   optional LTR module -> cd-hit-est merge -> RepeatClassifier
```

- The family test is `$#elements < 15`, so 16 elements are really needed `[S/D]`.
- **Detection limit** `[D]`: 16 expected hits in a 270 Mb sample needs about 180 copies in a 3 Gb genome or about 1,000 in a 17 Gb genome. In a 370 Mb genome the full sequence is sampled, but in several rounds, so copies are split between rounds.
- **Stated reason for the cut-off** `[S]`: small random samples plus a minimum family size avoid segmental duplications, "which tend to have a lower copy number". Lowering it "simply boosted the number of SD families built for a low return on rare TE families".

**Refiner**
```
reference = instance with the highest summed score in all-vs-all
repeat (<= 10 iterations): align all instances to reference -> column consensus -> until unchanged
low-quality blocks (2-50 columns, maximal-scoring segments):
    if > 50% of instances (and >= 3) share one length: consensus from those only
    else all-vs-all Needleman-Wunsch, best instance as local reference
RAMExtend from both ends: matrix 14/18/20/25p43g chosen by Kimura divergence,
    band 40, minimprovement = 3 * mean diagonal score
    only copies whose alignment reaches within 10 bp of the end may support extension there
    if both sides extend > 9,990 bp: flag "possible segmental", keep the unextended model
merge overlapping instances, refine again
```
Consensus calling uses a neutral substitution matrix with **CpG rescue**: a column pair rich in CA/TG is scored as an ancestral CG `[P]`+`[S]`. No other tool reviewed does this.

**LTR module:** ltrharvest -> LTR_retriever -> MAFFT -> NINJA clustering at 0.2, with each gap scored once -> Refiner. The reason for not using CD-HIT is that it penalises every base of an internal deletion and over-splits LTR families.

**Merge:** cd-hit-est `-aS 0.8 -c 0.8 -g 1 -G 0 -A 80`. LTR models win. Close RECON/RepeatScout families are *labelled* "putative subfamily", not removed.

**RepeatClassifier:** blastx against RepeatPeps plus nucleotide search of the RepeatMasker library. Accept DNA evidence at score >=250 when there is no protein hit; if they disagree, protein wins at p < 1e-5 with DNA < 333, DNA wins at >=333 with weak protein. Homology only: no TSD, TIR or tail information.

**Reported results.** 2.9-4.7x more Perfect families than RM1. Library sizes: D. melanogaster 734 (766 in the text) against 207 curated, zebrafish 3,851 against 2,322, rice 2,648 against 2,431. One false family on a D. melanogaster-like and five on a zebrafish-like GARLIC sequence without TEs. In simulation, a 5.5 kb L1 became six models and an 18.5 kb Polinton eight `[P: Rodriguez & Makalowski]`.

---

## 5. EDTA, EDTA2 and panEDTA

Paper: doi:10.1186/s13059-019-1905-y `[P]`. Source v2.3.5, Nov 2026 `[S]`.

- **Structure:** LTRharvest + LTR_FINDER -> LTR_retriever; TIR-Learner; HelitronScanner; AnnoSINE; RepeatModeler for LINEs. Reciprocal purification, then a non-redundant library, then RepeatMasker (`-q -no_is -nolow -div 40`).
- **`TE_purifier`:** mask class A with class B (>=50 bp, >=60% identity, score >=300). For each masked segment compare its share of library A with its share of library B, and remove it from A if the fold difference is under 1 (LTR, TIR) or 1.5 (Helitron).
- **Why that rule failed:** "LTR sequence that HelitronScanner calls in many copies (maize: a median of 121 candidates vs 5 LTR entries per family) stayed Helitron and annotated 280 Mb of maize LTRs as Helitron." Current code makes LTR always win over Helitron `[S]`. *Candidate counts are not evidence.*
- **`flanking_filter`:** align the 30 bp flanks to the genome; each query is 30 bp of flank joined to 30 bp of terminus. The script defaults are >=80% identity, >=80% coverage and at most 1 match, but `EDTA_raw.pl` calls it with 90%, 0.9 and at most **20** matches for TIR or **5** for Helitron (corrected by fact-check; agrees with dna.md 5.1).
- **CDS filter:** user-supplied; now only trims DNA-TE and unclassified entries.
- **panEDTA:** keeps families with >=3 full-length copies in a genome, then re-annotates all genomes with the joint library.

**Benchmark on rice (base level, curated library)** `[P]`

| Item | Result |
|---|---|
| Six raw LTR finders | sensitivity >96%, FDR 28-55% |
| + LTR_retriever | specificity 94.8%, precision 84.9%, F1 82.4% (means) |
| SINE tools | sensitivity <60%, FDR 51-95% |
| TIR-Learner | FDR 57.3%; 30.8% after LTR removal |
| HelitronScanner raw | FDR 93.7%; 21% LTR and 11% TIR sequence |
| Repbase without rice entries | sensitivity ~29% (94% with), FDR ~5% |
| EDTA stage 1 | sensitivity 75.4%, specificity 95.0%, accuracy 93.0% (mean); FDR 3-36%, Helitron 70% |
| Misclassification | raw 37%, final 6%; REPET and Tephra 22-28% |

**Independent results.** Vertebrates: at least 40% of non-LTR elements were called DNA transposons, and mouse was reported as ~10% DNA transposon against <3% real `[P: 10.1186/s13059-023-03118-1]`. Simulation: MCC 0.67 against 0.97 (Earl Grey) and 0.94 (RM2), with 23.9% correct classification `[P: Earl Grey]`. TE_Bench: 0.64 against 0.83 and 0.85 `[P]`. These predate the v2.3 changes.

---

## 6. Polishers and curation tools

| Tool | Extension | End rule | Splitting | Filters |
|---|---|---|---|---|
| **Earl Grey** (doi:10.1093/molbev/msae068) `[P]`+`[S]` | RM2 -> TEstrainer: up to 10 rounds, dc-megablast (>=70% identity, >=50% coverage), **top 20 hits**, 1,000 bp flanks, MAFFT | stop when growth <=500 bp; discard if the old model is covered <=80% or the new one is <=90% as long | none | TRF >90%; then RepeatCraft merge (150 bp), overlaps split half and half |
| **MCHelper** (doi:10.1101/gr.278821.123) `[P]` | 16 rounds, blastn 1e-20 | both ends reached, or rounds exhausted | K2P distance + DBSCAN | >=1 full-length copy; BUSCO gene and RNA HMM hits; SSR >60% |
| **TEtrimmer** (doi:10.1038/s41467-025-63889-y) `[P]`+`[S]` | 1,000 bp steps, max 7,000 | terminal repeat by self-BLAST, else poly-A/SSR tail for LINE/SINE, else 150 bp window on ambiguous columns | tree on divergent columns + DBSCAN (eps 0.1, min 2), top 5 clusters | >=10 sequences, else needs terminal repeat and >=2 full copies |
| **RRE** (preprint, doi:10.64898/2026.04.14.718546) `[P]` | profile HMM search, 250 bp, **re-searches after each extension**, one end at a time | no growth | splits if pairwise identity is multimodal | >10 instances |
| **ColabCuraTE** (doi:10.1186/s13100-025-00389-2), **TE-Aid** `[A]` | manual aids | visual | manual | none |

- **TEtrimmer row trimming:** replace each base with its column frequency (columns with >=5 bases); move a 40 bp window inwards from each end of each row until the mean is >0.7. Authors report sensitivity >0.959 and precision >0.971 against manual trimming at 0.75-0.85.
- **MCHelper** cut library size by 34-65% and gave up to 8.8x more Perfect families. Extension used up to 96% of runtime. The two complete genomes took thousands of hours on 100 cores.
- **TEtrimmer** gave 1.2-2.2x (RM2 input) and 1.3-29.8x (EDTA input) more Perfect families, but fewer LTR families in some genomes and lower rice sensitivity because low-copy elements fail its depth test.
- **RRE:** on old families HMMER found far more than BLAST (median gain 3.1x for models of Eutherian age; overall model coverage 10x higher for CR1_Mam and 4.8x for OldhAT1).
- **Earl Grey's SINE loss:** version 4.4.0 passed `-norna` to RepeatMasker and so recovered only 32.6% of LINE-dependent elements in simulated *Myotis*; removing it gave 87.1% `[P: TE_Bench]`. The flag is absent from the current source `[S]`.
- **ParTEA** (preprint, doi:10.64898/2026.11.04.764261): marks a cluster representative as chimeric when member alignments on it form >=2 separate groups (overlap >=50 bp to join; each group >=10% of its length; >=3 members) `[P]`. A direct, cheap chimera test.

---

## 7. Classifiers

Independent retraining under one protocol, PanTEon (NAR 2026, PMC13862896), weighted F1 (%) `[P]`:

| Model | Reported | Retrained | New species, complete | New species, degraded |
|---|---|---|---|---|
| NeuralTE | 89.6 | 92.2 | 93.4 | 75.7 |
| Terrier | 94 (accuracy) | 89.2 | 86.3 | 70.4 |
| CREATE | 84 | 88.7 | 76.6 | 71.0 |
| DeepTE | 89.2 | 88.7 | 73.6 | 66.6 |
| Inpactor2 (LTR only) | 91 | 84.7 | 74.5 | 65.4 |
| ClassifyTE | 89.2 | 87.4 | 62.4 | 46.8 |
| TEclass2 | 79 | 81.5 | 38.8 | 44.0 |
| TERL | 73.9 | 73.7 | 64.2 | 39.8 |
| BERTE | 81.8 | 53.9 | 3.0 | 9.4 |

- Fungi are hardest: the best two tools reach only 72% and 71%.
- Size does not help: NeuralTE and Terrier have <2 M parameters, TEclass2 >75 M.
- **What separates NeuralTE** is explicit structure (TSD, terminal 5 bp, domains, terminal-repeat against internal k-mers) `[P: 10.1101/2024.01.21.576519]`. Its rate of calling BUSCO genes TEs was the worst of nine, however (6%; seven others 0-1%).
- **GLARE** (preprint, doi:10.64898/2026.10.06.757139): fine-tuned Nucleotide Transformer v3, F1 0.966 on PanTEon's task `[A]`.
- **DANTE** (doi:10.1093/nargab/lqae113): LAST protein search against REXdb, then lineage by agreement among hits scoring >=80% of the best. **DANTE_LTR** requires domains of one lineage in the right order, orientation and spacing before looking for LTRs. LTR FDR 1.4% (rice) and 6.2% (maize); library sensitivity 75% on rice, because elements without coding domains are missed `[P]`.
- **DANTE_TIR** (v0.3.2, no paper found): transposase domain -> flanks assembled per superfamily with CAP3 -> TIR from contig ends -> TSD -> iterate `[S: README]`. Needs many copies.

---

## 8. Other tools published or updated 2023-2026

| Tool | Point of interest | Tag |
|---|---|---|
| **panHiTE / FiLTR** (doi:10.1016/j.xplc.2025.101669) | LTR filter: at a true boundary the flank matrix is half homologous, half random. Rice LTR F1 0.757 against 0.456 for LTR_retriever on full-length criteria. Low-copy families recovered by finding their copies in other accessions | `[P: preprint]` |
| **pantera** (doi:10.1186/s13100-024-00323-y) | insertions of 250 bp-50 kb polymorphic between assemblies, clustered at 95% full length, >=2 loci. Gives exact ends without modelling structure | `[P]` |
| **panREPET** (doi:10.1186/s13059-026-03984-5) | insertions shared between genomes, no reference | `[A]` |
| **PanTE** (doi:10.21203/rs.3.rs-5867196/v1) | partial RM2 re-implementation for graphs; up to 13x faster than EDTA on wheat | `[A]` |
| **DeepHel** (doi:10.1093/bioinformatics/btag817) | staged CNN filters on HiTE candidates for Helitrons; removes internal high-copy insertions | `[P, partial]` |
| **TE_Bench** (doi:10.1186/s13100-026-00405-z), **TEgenomeSimulator** (doi:10.64898/2026.03.09.710711) | benchmark workflow; simulator | `[P]`, `[A]` |
| **RepeatExplorer2** (doi:10.1038/s41596-020-0400-y) | graph clustering of reads; satellites and TEs without assembly | `[A]` |
| **TEexpo**, **TEAnnotate** (GitHub 2026) | wrappers around existing tools | repository listing only |

I found no compiled, all-in-one TE annotator in Rust or C++ in literature or GitHub searches. That is absence of evidence from a limited search. **"CTE"**: no tool of this name was found; the name may be wrong.

---

## 9. Benchmarks side by side

**Rice and human, one laboratory, 32 threads** `[P: BWR-finder; its authors' own tool is included]`

| | BWR-finder* | REPrise | RepeatModeler2 | HiTE |
|---|---|---|---|---|
| Rice base sensitivity | **92.7%** | 91.0% | 90.0% | 63.7% |
| Rice sensitivity, 80% reciprocal overlap | **43.3%** | 36.8% | 30.2% | 19.8% |
| Rice precision, same criterion | 22.5% | 25.2% | 25.5% | **40.0%** |
| Rice Perfect models | 217 | 179 | 155 | **297** |
| Rice Perfect + Good + Present (of 2,627) | **863** | 722 | 584 | 630 |
| Rice time | 14 min | 19 min | 11 h 46 min | 1 h 47 min |
| Rice memory (GB) | 0.8 | 8.3 | 1.0 | 31.8 |
| Human base sensitivity | **79.9%** | 79.8% | 75.7% | 50.7% |
| Human Perfect models | 37 | 38 | **71** | 22 |
| Human time | <3 h | ~4.5 h | ~10 h | ~28 h |

\* without tandem masking, except the BM_HiTE precision, which the paper gives without naming the variant. Tandem pre-masking cost 6.4 points of rice sensitivity.

**Simulated genomes, mean MCC** `[P]`: Earl Grey paper: Earl Grey 0.97, RM2 0.94, EDTA 0.67. TE_Bench: RM2 0.85, Earl Grey 0.83, EDTA 0.64.

**HiTE's own evaluation** `[P]`: 1,078 Perfect rice families at 95% coverage and 998 at 99%. This used Repbase 26.05, so it is *not comparable* with the 297 above. Copying a "Perfect" count between papers is meaningless.

**Metric traps**
- **BM_EDTA** (any base overlap) rewards fragments and ignores boundaries.
- **BM_RM2** counts reference families only, so it does not penalise junk or redundancy. MCHelper's and TEtrimmer's gains are mostly on this metric.
- **BM_HiTE** counts redundant fragments repeatedly as false positives.
- Curated libraries are incomplete, so "false positives" include real elements.
- Simulators insert library consensi into random sequence. There are no gene families, segmental duplications or realistic satellites, so they cannot measure the false positives that matter most `[D]`.

---

## 10. Failure-mode catalogue

| Failure | Mechanism | Evidence | Countermeasure |
|---|---|---|---|
| Fragmented consensi | Column-gain rule stops where few copies continue; narrow band; masking takes seeds of the remainder | Sections 1.1, 4 | Exit-tolerant scoring, wide band, re-search from new ends, join fragments by co-linear adjacency |
| Chimeras | Extension through nested or adjacent repeats; longest copy as reference; "longest wins" clustering | REPET hybrids; ParTEA | Require independent ends; test for a break in member coverage |
| Dimers | Seed occurs twice; LTR-internal-LTR read in register | RepeatScout homodimers | Self-alignment of each consensus |
| Redundancy | Independent modules; per-base gap penalties; order-free parallel extension | RM2 LTR module; BWR-finder | Cluster with single-event gaps; reconcile globally |
| Multi-copy genes | Repeated but not mobile | RepeatScout exon specificity 53.1% for genes with >=10 copies. It is tool-specific, not universal: RECON 90.4%, RepeatMasker 84.3%, WindowMasker 80.6%, Red 68.5% (same table, human) | Protein evidence plus missing boundary/TSD signal |
| Segmental duplications | Long low-copy homology without ends | RM2 comment; REPET 20 kb filter | Reject if homology runs through both flanks in most copies |
| LTR called TIR/Helitron | Short motifs occur by chance inside abundant LTRs | EDTA, HiTE | One arbitration step using copy-level evidence |
| Low-copy families lost | Depth cut-offs | RM2 >15 in sample; TEtrimmer 10 | Structure or protein can substitute for depth |
| Old families lost | Exact seeds, BLAST sensitivity | RRE | Spaced seeds for discovery, profile search for recruitment |
| Non-autonomous LTRs missed | Domain or canonical-size filters | Sugar beet: >100 families; default LTR_FINDER found 86 of 115 `[P: 10.1186/s13100-026-00416-w]` | Do not require domains; relax LTR length |
| Tandem confusion | TRF pre-masking removes real TE sequence; no masking yields satellites | BWR-finder -6.4 points | Classify tandem from seed spacing, not by masking |

---

## 11. What everyone gets wrong, and what nobody does

"Nobody" means none of the tools reviewed here.

**Wrong**
1. **Copy number is used as proof of being a TE.** It excludes real low-copy TEs and admits genes and satellites. RM2 states that its cut-off mainly suppresses segmental duplications `[S]`.
2. **Extension and boundary finding are treated as separate stages.** RepeatScout-type extension stops on dwindling depth, which is not a boundary. HiTE tests boundaries but only for candidates that already have a TSD and TIR-like ends.
3. **Truncation is confused with the element end.** For LINEs, 5' depth decays smoothly because copies are truncated; a real end is a synchronised drop from homology to randomness *among the copies that reach it*. RECON's ends-against-spanners ratio is the only explicit test of this, and RAMExtend's "only copies reaching within 10 bp may vote" is a partial one.
4. **Annotation of each class is separate, then patched.** EDTA's purification rules have been rewritten repeatedly and still produced a 280 Mb error.
5. **CD-HIT defines families.** It penalises each deleted base, prefers the longest sequence, and cannot assemble fragments. RM2 abandoned it for LTRs; HiTE uses a stricter 95/95 rule; REPET added class-aware exceptions.
6. **Masking is irreversible.** Early wrong models hide true sequence from later rounds. REPrise's authors think loosening this explains much of its rice gain.
7. **Hits are sampled by rank.** The top 20 BLAST hits are the youngest subfamily, so the consensus is biased and old copies are ignored (TEtrimmer's authors make this criticism of Earl Grey).

**Not done by any reviewed tool**
1. A **joint decision per copy** across classes, with evidence from TSD, ends, domains, depth and flanks combined into a calibrated score.
2. A **confidence value or FDR estimate** for each family or copy. GARLIC-type or shuffled decoys are used only in papers, never at run time.
3. An explicit **segmental-duplication model**.
4. **Use of nested insertions as evidence.** An inserted TE gives an exact boundary and an empty-site allele in other copies of the host. Tools delete nested sequence; they do not learn from it.
5. **Empty-site confirmation within one genome**: aligning left flank + right flank (with one TSD) to paralogous copies. pantera and panHiTE exploit this kind of signal between genomes only.
6. **Discovery and annotation sharing one index and one set of alignments.** All call RepeatMasker again.
7. **Subfamily structure in the output.** RM2 labels subfamilies but leaves the choice to users.

---

## 12. Suggested composite for the new tool `[D]`

```
A. Index      2-bit genome, minimiser or spaced-seed index, Markov-corrected k-mer score (Red) as a prior.
B. Seeds      k ~ ceil(1+log4 G); spaced or 1-mismatch; skip same-strand hits < 500 bp apart but RECORD the
              spacing: periodic spacing goes to the tandem module. No hard masking of the input.
C. Extend     Many seeds in parallel in descending frequency batches; resolve overlaps between batches.
              RepeatScout objective with affine gaps, wide band (>= 40), per-copy exit penalty,
              substitution matrix by divergence.
D. Ends       At every candidate end compute n_end (copies ending within +-10 bp) and n_span (copies continuing).
                n_end >= 2*n_span and random flanks      -> true end
                smooth decline                           -> truncation, keep extending with those that continue
                homology through > 9 kb or the limit     -> duplication
                multimodal ends                          -> split into subfamilies
E. Structure  LTR / TIR / Helitron / tail / TSD tests on the *copies*, not only the consensus. TSD support is
              compared with the chance rate at shifted positions.
F. Join       Fragments whose copies are repeatedly co-linear and adjacent (RECON's suggestion, never implemented).
G. Arbitrate  One interval graph over all classes. Protein order (DANTE style) > paired terminal repeat with TSD
              > synchronised ends with TSD > depth only. Never use candidate counts as weight.
H. Reject     host-gene proteins without TE domains; duplication-like; tandem.
I. Decoys     Run C-E on a composition-matched random genome; report q-values. Reversed sequence is NOT a null
              here: repeats, direct and inverted repeats and TSDs all survive reversal (algos.md 8.1).
J. Annotate   From the same alignments plus profile search for old copies; resolve nesting; one label per base.
```

Speed target, from section 9: rice well under 20 min on 32 threads and human under 3 h are achieved by existing seed-extenders before polishing. Extension by repeated BLAST + MAFFT is what dominates polishers.

**Minimum evaluation:** report base-level, 80% and 95% reciprocal, and BM_RM2 metrics together, plus library size, redundancy, class accuracy, and calls on gene families and segmental duplications. Use at least one plant, one insect and one vertebrate.

---

## 13. Sources and limits

**Source code read (last commit):** RepeatModeler 14798c7 (2026-06-11); RepeatScout a1dcd40 (2024-11-26) and the 1.0.6 tarball; RECON be6c0c9 (2026-05-04); HiTE f5f2c7f (2025-12-03); EDTA 1863b32 (2026-11-11); Earl Grey 1e7cf0a (2026-12-03); TEtrimmer 8a14b0f (2026-12-06); MCHelper cd80885 (2026-11-05); Red 8fce7b1 (2018-09-10). READMEs only: GRF, DANTE_LTR, DANTE_TIR. Files were read selectively, not in full. phRAIDER, NeuralTE, Terrier and TE-Aid were cloned but their code was not reviewed.

**Papers read (at least the relevant sections):** EDTA PMC6913007; RM2 PMC7196820 and bioRxiv 856591; HiTE PMC11219922; TE_Bench PMC13656589; Earl Grey PMC11003543; MCHelper PMC11694758; TEtrimmer PMC12462492; PanTEon PMC13862896; BWR-finder, REPrise, RRE, ParTEA, panHiTE and NeuralTE preprints; RECON PMC186642; Red PMC4513396; phRAIDER PMC4908342; ReAS PMC1232128; Flutre 2011 PMC3031573; Rodriguez & Makalowski 2022 PMC9047281; pantera PMC11202377; DANTE PMC11358816; EDTA commentary PMC10763064 and response PMC10762968; sugar beet PMC13570524; DeepHel PMC13787857.

**Not obtained or not confirmed**
- Full texts of RepeatScout, PILER, GRF, WindowMasker, RepeatExplorer2, DeepTE and TERL (abstract, code or secondary description used).
- Supplementary tables (for example per-tool rice values for RepeatScout, RECON and Red in the EDTA paper; REPrise Tables 1-3).
- REPuter, RepeatFinder and PILER internals are from memory.
- BWR-finder, RRE, ParTEA, GLARE, PanTE and TEgenomeSimulator are preprints.
- RM2 runtime differs widely between papers (rice 26 h against 11 h 46 min), so treat runtimes as indicative.
- The two code problems in RepeatScout (section 1.1) and the effect of the RECON bug on published libraries are my reading and were not tested.
