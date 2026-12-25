# Tandem repeats and other non-TE repeats: biology, tools, algorithms, precision control

Evidence tags used throughout:
- **[V]** read in the cited paper, README or source code during this work.
- **[S]** seen only in a search-result snippet or abstract; check before hard-coding.
- **[L]** measured locally in this work (method in section 11).
- **[M]** from memory or my own reasoning; not checked against a source.

## 0. Conclusions first

1. **Run tandem detection before any TE module, and treat its output as a typed annotation, not just a mask.** In the sweet orange T2T assembly the 181 bp satellite alone is 39.8 Mb of 346 Mb (11.5%) [L]. A TE finder that sees it as "high-copy sequence" will be wrong on a tenth of the genome.
2. **A "distance to previous identical k-mer" scan is enough to find arrays.** A 60-line prototype ran at about 90 Mb/s per thread for k=8 or 10, recovered >99.9% of satellite bases on Chr04 (at >=10% support), and had no block at >=3% support on window-shuffled Chr06 [L]. TRF took 43 CPU s on the same 25.5 Mb that the scan did in 0.3 s. The scan yields blocks and periods only; boundaries, consensus and identity need a second step.
3. **Reversal is not a valid null for tandem repeats.** Reversing preserves periodicity: TRF covered 5.03% forward and 5.05% reversed; SDUST was identical to the base [L]. Use 20 kb-window shuffling for tandem FDR. Reversal is usable only for *library homology* FDR, after tandem masking. It is not a null for de novo families or for LTR/TIR/TSD structure, because repeated copies, direct repeats, inverted repeats and TSDs all survive it (corrected by fact-check; see algos.md 8.1).
4. **Tandem structure does not mean "not a TE".** 46% of Citrus library Gypsy consensi hold >=100 bp of period->=10 tandem repeat, but none is >=50% tandem [L]. Decide on tandem *fraction* and on *array context*, never on mere presence.
5. **Array-length distribution plus flank conservation separates satellites from TE-internal arrays.** 99.6% of 181 bp satellite bases lie in arrays >=10 kb; for a 156 bp AT-rich repeat found inside Tork Copia consensi it is 11.8%, over 376 loci [L]. This is the pattern reported for Ogre-derived repeats in *Lathyrus* (Vondrak 2020) [V].
6. **The reference Citrus library needs care as truth.** It has 10 satellite entries: seven of the eight *Citrus* ones are one family, the eighth is part of a 460 bp subtelomeric unit, and two come from *Murraya* [L]. Collapse them before scoring family-level metrics.

## 1. Class catalogue

| Class | Unit | Array | Signature and notes | Tag |
|---|---|---|---|---|
| Microsatellite/SSR | 1-6 bp (cut-offs vary to 9/10) | tens to hundreds of bp | RepeatMasker "Simple_repeat" searches period <=10 (young) and <=7 (diverged) | [V] section 3.9 |
| Minisatellite | ~10-100 bp | 0.1 to tens of kb | often inside TEs, IGS, subtelomeres | [M] |
| Satellite | usually hundreds of bp; <10 bp to >5 kb seen | tens of kb to Mb | array length, not monomer length, is the best discriminator from micro/minisatellites (Vondrak 2020, PMC7004042) | [V] |
| Plant centromeric | tends to ~180 bp; PlantSat peaks ~165 bp and multiples | ~500 kb to several Mb per chromosome | Arabidopsis 178, maize CentC 156, soybean 92 | [V] PMC4053949; PlantSat 10.1093/bioinformatics/18.1.28 abstract |
| Animal centromeric | broader spread | as above | human alpha 171, New World monkey 343 (dimer), cattle 1,419, mouse major 234 / minor 120, *Drosophila* 1.688 family 358 | [V] PMC4053949, PMC10760446 |
| HOR | n x monomer | - | human: one main HOR per centromere, monomers often >10% apart; *Arabidopsis*: local blocks averaging 429 bp, monomers ~2.8% apart | [V] PMC10760446 |
| 45S rDNA | Arabidopsis ~10.2 kb; human ~45 kb | 100s of copies, usually collapsed | IGS itself contains subrepeats | [V] PMC10760446, PMC12873891 |
| 45S, sweet orange | modal 10,187 bp; variants 10,153 and 10,119 (34 bp ladder, consistent with IGS subrepeat count) | on unplaced contigs | exceeds TRF's 2,000 bp limit | [L] |
| 5S rDNA, sweet orange | 336 bp | one 264 kb array, Chr06 ~22.7-22.95 Mb | also called at 672 and 1,008 | [L] |
| Telomere | plants TTTAGGG; Asparagales switch to TTAGGG; *Allium* CTCGGTTATGGG; vertebrates TTAGGG | kb at sequence ends | *Chlamydomonas* TTTTAGGG | [V] PMC7046594 (vertebrate/insect TTAGG [M]) |
| Subtelomeric satellite | variable | kb to Mb at ends | Citrus: 181 bp family and 460 bp unit | [L] |
| Low complexity | none | short | biased composition, no fixed period | - |
| Segmental duplication | >=1 kb, >=90% identity (WGAC); old ones to ~75% | low copy | copied with flanks, introns, nested TEs | [V] PMC8932185 |
| Tandem gene arrays | gene-sized, 1-50 kb [M] | >62% of arrays have just 2 genes; max 20 (At) / 33 (Os) | up to 16% of Arabidopsis and ~14% of rice genes | [V] PMC1557586 |
| NUPT / NUMT | fragments; genome mean NUPT 57-3,382 bp | dispersed, clustered in pericentromeres | NUPT 0.004% to >1% of genome (199 plants) | [V] PMC7037861 |
| tRNA | ~72-90 bp [M] | dispersed or tandem | parents of many SINEs | section 7 |

Biology that constrains design:
- Satellite sequence homology fades to background by ~50 My (PMC4053949) [V]. **A satellite database cannot give sensitivity in new clades**; detection must be de novo.
- "Most abundant tandem repeat = centromere" matched the literature in 38 of 43 species but fails for maize (knobs) and Tammar wallaby [V]. In sweet orange the dominant satellite sits at chromosome *ends* [L]. **Do not label a satellite "centromeric" from abundance alone.**
- Some genomes lack satellites: apple has almost none and has transposon-rich centromeres (PMC10760446) [V].

## 2. Citrus specifics

Published:
- 2001 cloning study: monomers mostly **181 bp, GC 60-68%** in *C. limon, C. sinensis, C. ichangensis, Poncirus trifoliata*, one family with species-specific changes [V, abstract, "Molecular and structural evolution of Citrus satellite DNA", AGRICOLA IND23268548].
- Clementine clusters CL1-CL4: 3.16, 3.01, 1.55, 1.21% of the genome (10.1186/s12870-019-1676-3) [V, main text, PMC6377768]. The paper's text gives no monomer lengths, so **"CL1 = 181 bp" is unverified**. "CsSat1" was not found in any source I read. A sweet orange ChIP-seq study reports five centromere-specific tandem repeats (10.1007/s44281-023-00010-7) [S].
- Giraud 2025 library: 10 satellites found with TAREAN, 141-181 bp stated; the FASTA actually includes a 363 bp *Murraya* entry [V + L].

Local analysis of the library satellites (edit identity of one against the other's trimer, either strand) [L]:
- CITME_SAT3, CITMI_SAT9, CITMI_SAT11, CITRE_SAT2, CITRE_SAT5, CITRE_SAT9, CITMA_SAT6: 71-97% to one another; 145-181 bp; GC 62-68%. One family.
- CITMA_SAT18 (141 bp, GC 70%): unrelated (~0.5). It hits **twice within a 460 bp unit**; the arrays also show a 156 bp sub-period.
- MURKO_SAT1 (363 bp) matches nine library **RLG_tat** (Tat/Ogre lineage) consensi, covering up to 27% of one: probably an LTR-internal array, not a free satellite.
- MURKO_SAT2 (131 bp, GC 57%): not related to any of the other nine (~0.5-0.56 edit identity, i.e. background). Added by fact-check.

Sweet orange Newhall T2T v2 (346.3 Mb) [L]:

| Family | bp | Arrays (gap <=200) | N50 | Share in arrays >=10 kb | Location |
|---|---|---|---|---|---|
| 181 bp | 39.8 Mb | 196 | 657 kb (max 2.92 Mb) | 99.6% | terminal blocks: both ends of Chr04, 07, 08; one end of Chr02; mainly 30-36 Mb on Chr09; almost absent from Chr01, 03, 05, 06 |
| 460 bp (contains SAT18) | 0.60 Mb | 33 | 124 kb | 94.9% | near ends of Chr01, 05, 06 |
| 336 bp 5S | 0.46 Mb | 22 | 264 kb | 97.0% | Chr06 |
| 156 bp AT-rich | 0.33 Mb | 376 | 2.2 kb | 11.8% | dispersed on nine sequences; matches two Tork consensi |

Chr04 is ~29% satellite. Per-chromosome content varies from ~0 to ~29%, so **thresholds learned from one chromosome or a random sample can be badly wrong**.

Canonical 181 bp monomer (CITME_SAT3):
`GAAGGTCGGGGCGCCAAAGCCCCCCTGCGGAAAAATGCCCAAAAAACGGGTGGGCTATAGCCTTGGGGGGTGGGGCTGGCGAAGTTCGTCCGCCGGACTCGGAATGGGGCGAGACTTTGCGAGGGGCCTCCGTGTGCCAAAAATAGGCCGCGGGCACAGCCGCGCCCAAAAATAAGCGCCC`

## 3. How existing tools work

### 3.1 TRF (Benson 1999, 10.1093/nar/27.2.573; source github.com/Benson-Genomics-Lab/TRF)
All from README/source [V] unless marked.

**Model.** Two adjacent copies are n Bernoulli trials with match probability PM and indel probability PI: the *most divergent* copies to be found. Default PM=.80, PI=.10.

**Detection.** For each k-tuple keep a history of positions. For position i and earlier j, add a match to distance list D_d, d = i-j; the list is a sliding window of length d (minimum 20). Tuple sizes for PM=80: **k=4 for periods 1-29, k=5 for 30-159, k=7 for >=160**. Tests:
1. *Sum of heads* R(d,k,PM): matches in head-runs >=k, normal approximation, 5th percentile. Example: PM .75, k 5, d 100 requires 26.
2. *Random walk*: also count distances d +/- floor(2.3 * sqrt(PI*d)). Example: PI .1, d 100 gives +/-7. Two exceptions in the source: for d <= 20 no neighbouring distances are counted, and the DP band radius is max(6, that value), so it never falls below 6 (`MINBANDRADIUS`; added by fact-check).
3. *Apparent size*: span between first and last run must exceed a simulated 5th percentile (example 56). Rejects **non-tandem direct repeats**.
4. *Waiting time*: used to choose k. Example: 31 trials for a run of 5 at PM .75.

**Analysis.** Wraparound DP; full for period <=20, banded above; majority-rule consensus; realign once. Needs >=2 aligned copies.

**Period selection.** 2-mer distance histogram of the array, linear trend removed, top 5 periods. Distances are capped at 6,000 because the uncapped version was quadratic and hung on centromeres.

**Redundancy.** Overlap >=90%: drop the longer period if it is a multiple of the shorter and score_long <= 1.1 * score_short; same period, drop the lower score.

**Options.** `Match Mismatch Delta PM PI Minscore MaxPeriod`; recommended `2 7 7 80 10 50 2000`. MaxPeriod >2000 is an error. `-l` is the longest expected array in Mb (default 2).

**Weaknesses.** Single-threaded; slow and memory-hungry on T2T satellites (3.10); score distribution on random sequence is irregular, so no clean P-value (PMC11580682); up to three periods reported per array; compound repeats missed (PMC3045581).

### 3.2 ULTRA 1.x (Olson & Wheeler 2024, PMC11580682; source TravisWheelerLab/ULTRA)
- HMM: one background state plus one state per period p, emission conditioned on the base at t-p. Explicit insertion/deletion states with p-long "J" chains, updated in O(1) like a moving average. Up to 10 insertions and 10 deletions. Viterbi on emission *ratios* to background. [V]
- Source defaults: period 100, match .7, period decay .85, repeat start .01, repeat stop .05, insertion/deletion open and extend .02, minimum length 10, minimum units 2. [V]
- Score = log-odds along the path. **P = w * exp((mu - s)/sigma)** with mu=4.273, sigma=1.891, w=3.30e-4 in source, fitted on 1 Gb of random 50% AT sequence. So P=1e-9 needs s of about 28 (my arithmetic); composition changes need new constants. [V]
- Repeat splitting: Jensen-Shannon divergence between adjacent window profiles (>=15 bp and >=5 units), threshold 3.5. Reliable to about 30% substitution. [V]
- `--tune`: grid search maximising coverage subject to FDR = shuffled coverage / real coverage. The paper says 10%; current source has 0.05. [V]
- Cost: indel states dominate. T2T human, period 500: 114.8 CPU h with 10 indel states, 6.5 h with none. [V]

### 3.3 tantan (Frith 2011, PMC3045581)
Same look-back HMM without per-period indel chains, using **posterior decoding**, which sums over all offsets, so it also catches non-tandem simple sequence. Paper: w=100 (DNA), e=.05, r=.005-.05, offset prior decays by 0.9 per step, mask at posterior >=.5 [V]. Very fast (0.56 CPU h on human). It fragments arrays and gives no unit, consensus or score.

Two lessons: maximum-likelihood fitting **masked most of the genome**, because genomes are full of weak repeats, so parameters must be set by FDR; and SDUST or TRF masking alone still leaves spurious homology.

### 3.4 SDUST (10.1089/cmb.2006.13.1028; source lh3/sdust)
Score = sum over 3-mers of c(c-1)/2, divided by word count; W=64, T=20 meaning score > 2.0. Finds all "perfect intervals"; symmetric under reversal. O(w^3 L), so useless for long units (PMC13003316) [V]. Locally it covered 8.06% of Chr06 but **0.67% of shuffled sequence**: 1 in 12 masked bases is expected by chance, and only 15% of its bases overlap TRF [L]. Use it to soft-mask seeds, not to annotate at T=20.

### 3.5 longdust (Li & Li 2026, 10.1093/bioinformatics/btag112)
S(x) = sum log c_x(t)! - f(l(x)/4^k) - T*l(x). A composite-Poisson k-mer count model; k=7, w=5 kb, T=0.6; O(wL). Minimum exact copies about 3.01 + (k-1)/r. Reports **contiguous** satellite blocks (N50 2.9 Mb, against ULTRA 10.2 kb and tantan 340 bp). No units reported; misses units beyond the window. [V]

### 3.6 mreps (10.1093/nar/gkg617)
Combinatorial, from maximal repetitions with k mismatches, then heuristic trimming and filtering; "resolution" sets fuzziness [abstract V, detail M]. Weak on indels [M].

### 3.7 Satellite-array tools
- **TRASH** (PMC10199239): 1,500 bp windows scored by the share of non-unique 10-mers; threshold by **Otsu**; period = most common distance between identical k-mers; sample 6 fragments of length N, map back, take best coverage, MAFFT consensus. Phase normalised by a hash over rotations and strands. HOR = off-diagonal runs with <=5 differences, >=3 monomers. Under 3 h on 8 CPUs for *Arabidopsis*; 98.3% of HMMER CEN178 coverage. Otsu assumes two modes, so it will misfire on satellite-poor genomes [M]. [V]
- **TRASH_2**: R rewrite, period 7-1000, needs MAFFT and nhmmer, "early development" [V].
- **SRF** (PMC10760446): k-mers (k=151; k=171 for human) with count >=20 in assemblies; start at the most abundant k-mer, **greedily follow the highest-count neighbour until the cycle closes**. Seconds after counting. Finds HORs and rDNA with no monomer. Misses divergent or rare satellites (CentC at k=151, gamma satellite). It can assemble **LTRs that occur tandemly**; these are dropped only at the abundance-estimation step, by filtering repeats with <2 tandem copies mid-sequence (<1.5 near a sequence end). [V]
- **TAREAN** (PMC5499541): read clustering at 90% over 55% of length; strongly connected directed graph; monomer from de Bruijn graph, k=11-27. Reads only. [V]
- **NTRprism** (altemose/NTRprism): distance to the *last* occurrence for each k-mer (k=6), **row-normalised per k-mer, then averaged**, so no frequent k-mer dominates; the peak is the period, HOR included [V]. Good normalisation to borrow.
- **TideHunter** (PMC6612900): k=8, adjacent identical k-mers as anchors (end, distance), chained with cost 0.5*dd^2 + 0.5*log2(gap), then SIMD partial order alignment. Period 30 bp to 100 kb. Weak below 100 bp. [V]
- **ModDotPlot / StainedGlass / AniAnn's** (PMC11321072, 10.1093/bioinformatics/btac018, PMC12873891): window-by-window ANI. ModDotPlot uses modimizer sketches (k=21, 1000 per window, identity >=86). AniAnn's bands the matrix, making it linear, finds squares on the diagonal, and refines ends at containment 0.2. Units longer than twice the window (rDNA) show as parallel lines instead. [V]
- **CentIER** (PMC11573919): tandem repeats give precision, LTR density gives recall, k-mer specificity balances; combining all three works best [V].

### 3.8 How TE pipelines treat tandem repeats [V, source]
- **RepeatModeler TRFMask**: `2 7 7 80 10 50 500`, masks if period >1 and copies >4. RepeatScout runs with `-tandemdist 500`. Then `filter-stage-1`: drop consensus if TRF or nseg fraction >0.5, or length <=50.
- **LTR_retriever cleanup.pl**: discards a candidate if TRF reports *any* repeat at the minimum score: 1000 (about 500 bp) for whole candidates in the main pass; 150 in the non-TGCA module and as a later step. Presence-based, so it will lose LTR elements with long internal arrays such as Ogre [consequence is my inference].
- **EDTA** (PMC6913007): `2 7 7 80 10 3000 2000`, plus removal of coding sequence using user-supplied CDS.

### 3.9 RepeatMasker [V, installed source]
- Stage 1 "PERFECT": TRF `2 7 7 80 10 50 10`, copies >4, rescored with simple1.matrix (gap open -30, extend -15), score >=20. **Excised** from the sequence before the interspersed search, which rejoins TEs split by young SSRs.
- Stage 2 "DIVERGED", after TE masking: TRF `2 3 5 75 20 33 7`, copies >5, masked only.
- Bit scores use a separate Gumbel mu per period (lambda .41 / .32).
- The TRF stages stop at period 10; anything longer must come from the library.

Lesson: **young SSRs before TEs, old SSRs after TEs.** A poly-A tail or TE-internal SSR stays part of its element.

### 3.10 Speed on T2T human (~3.1 Gb), period <=500

| Tool | CPU h (PMC13003316) | Memory GB | CPU h (PMC11580682) |
|---|---|---|---|
| SDUST | 0.07 | 0.23 | - |
| tantan | 0.56 | 1.28 | 0.56 |
| longdust | 0.94 | 0.47 | - |
| pytrf | 2.64 | 0.70 | - |
| TRF | 12.83 (`-l12`) | 7.49 | 10.20 (19.6 GB) |
| ULTRA | 146.07 | 33.31 | 114.83 (6.50 with no indel states) |

All [V]. In the PMC13003316 column SDUST ran at `-t30` (not the T=20 default), tantan at `-w500` and TRF at `-l12`. The scan in section 4 projects to under 0.05 CPU h at human scale (extrapolated from 25-42 Mb inputs, **not tested**).

## 4. Recommended algorithm

### 4.1 Choosing k
Expected share of positions whose k-mer survives between two copies is about p^k (ignoring indels):

| identity | k=8 | k=10 | k=12 |
|---|---|---|---|
| 0.9 | .43 | .35 | .28 |
| 0.8 | .17 | .11 | .07 |
| 0.7 | .058 | .028 | .014 |

Best support per 512 bp block on Chr06 (49,717 blocks) [L]:

| k | real >=3% | real >=10% | shuffled >=2% | shuffled >=3% |
|---|---|---|---|---|
| 8 | 5,676 | 2,227 | 19 | **0** |
| 10 | 4,622 | 2,072 | 1 | 0 |
| 12 | 3,957 | 1,942 | 0 | 0 |

k=8 is the most sensitive, and 3% is already clean against shuffled sequence. Shuffling does not model real nearby non-tandem duplicates, which section 4.3 handles.

### 4.2 Stage A: scan
```
for each sequence, threaded in overlapping chunks (overlap >= 2*maxP + block):
  last[4^k] = -1                         # k=8: 256 KB, fits L2 cache
  for i: h = roll(h, s[i]); reset on N
         d[i] = i - last[h] if last[h]>=0 and i-last[h]<=maxP else 0
         last[h] = i
  for each 512 bp block (hop 256):
         H = histogram of non-zero d
         for each distinct d: sup(d) = sum H[d-w..d+w],  w = min(8, d/50)
         P* = argmax sup ; tie -> smaller d
         store (P*, sup/512, second-best distance unrelated to P*)
```
- "Last occurrence" gives the fundamental period directly. Missed monomer matches push the mode to 2P or 3P: on Chr04, 95.8% of satellite blocks were within 4 bp of 181 at k=8, but 84.6% at k=12 [L]. Another reason for small k.
- Short k breaks long periods, because chance repeats interrupt the last-occurrence chain once the period nears 4^k. Suggested tiers [M]: k=5 for P 1-20; k=8 for 10-2,000; k=12 or 13 for 1-50 kb (rDNA, HOR, macrosatellites, tandem genes) with blocks scaled to the period.
- SSR tier: for each P in 1..10, a run-length scan of s[i]==s[i-P] with X-drop is SIMD-friendly and exact [M].

### 4.3 Stage B: segment and verify
1. Join adjacent blocks whose periods are equal within w or are small-integer multiples (ratio <=6).
2. Extend base by base at offset P: match +2, mismatch -7 (strict) or -3 (diverged), X-drop.
3. **Tandemness test**, a cheap apparent-size test: supporting positions must cover >=60% of period *phases*, and span at least P [M thresholds]. Two dispersed copies 1.5 kb apart otherwise look like period 1.5 kb.
4. Copies: >=2 with >=80% identity can be a "tandem duplication" note; require **>=3 for period >=10** to emit a family, and **>=5 for satellite** [M]. Of 869 TRF calls at period >=100 on Chr06, 522 had <2.5 copies and 121 had >=5 [L], so the copy rule controls most of the output.
5. Consensus: chunk by P, sample up to ~50 monomers across the array, banded POA (radius 2.3*sqrt(.1P)), majority vote, align back by wraparound DP, iterate once.

**Wraparound DP** (row = sequence, column = consensus position):
```
S[i][j] = max(0, S[i-1][j-1 mod P]+sub, S[i-1][j]-gap, S[i][j-1 mod P]-gap)
two passes over j per row, so gaps can wrap from column P-1 to 0
```
Never run it over a whole Mb array: align in ~10 kb tiles, parallel, stitched by phase. TRF's long-array trouble (`-l`, 6,000 bp cap) comes from storing whole-array state.

### 4.4 Stage C: fundamental period and HOR
- For the candidate P, test P/m for m=2..12 on *consensus self-identity*. Accept the smaller period if support(P/m) >= 0.8*support(P) and copy identity drops <=2 points [M]. This beats TRF's 1.1 score rule for HORs.
- HOR if identity(nP) - identity(P) >= 5 points over >=3 HOR copies [M]. Report as an attribute: `period=171; hor_n=4`. **The library gets the monomer only**, or it fills with redundant multimers.
- Normalise phase and strand: lexicographically minimal rotation over both strands, or TRASH's hash. For divergent monomers align rotations, because a single substitution can move the minimal rotation.

### 4.5 Stage D: genome-wide families
Cluster monomers by circular alignment (query against target doubled, both strands), >=70-75% identity over >=80% of length [M; within-family values of 71-97% in section 2 support ~70%]. Then **rescan with family consensi** to recover single monomers, array edges and decayed arrays. This second pass supplies sensitivity and lets the first pass stay strict.

An optional SRF-style graph (k~101) helps when the assembly has many short satellite contigs.

## 5. Significance and false positives

- **Tandem null:** shuffle within 20 kb windows (as ULTRA's authors did), keeping isochores. FDR = bp(shuffled)/bp(real), **per period class and per GC bin**, not pooled.
- Real numbers, TRF `2 7 7 80 10 50 2000`, Chr06 (25.5 Mb) [L]:

| minscore | real cov % | reversed cov % | shuffled calls (cov %) |
|---|---|---|---|
| 50 | 5.03 | 5.05 | 92 (0.013) |
| 60 | 4.75 | 4.76 | 12 (0.002) |
| 80 | 4.41 | 4.41 | 0 |
| 100 | 4.20 | 4.20 | 0 |

- Mononucleotide shuffling understates chance repeats where dinucleotides are biased (AT-rich genomes, CpG depletion). Prefer a **k=3 Markov or dinucleotide shuffle per window** as a second null [M].
- E-value: fit an exponential tail per period class to the shuffled scores, as ULTRA does, using the user's genome; E = rate * genome length. Default E<=1e-3 per Mb [M].
- **TE homology null (library search only):** reverse the *tandem-masked* genome. For de novo discovery and structural detectors use a simulated or shuffled genome instead (algos.md 8). Unmasked tandem repeats and SSRs align to their reverses and inflate FDR (tantan paper) [V principle].
- The local shuffle was one chromosome, one seed, mononucleotide. "Zero false positives" means under ~1 in 50,000 blocks, not zero in a 3 Gb genome.

## 6. Tandem repeats versus TEs: decision rules

Features per tandem *family*: `L50` (array N50), `f10k` (share of bp in arrays >=10 kb), `nloci`, `flank` (share of loci whose 200-500 bp flanks align to other loci), `term` (share of loci near a sequence end), `cov_in_TE` (share of loci inside a structurally confirmed TE).

```
if rDNA / telomere / tRNA model hit                          -> that class
elif period spans a full TE (TIR/LTR/ORF inside one unit)     -> tandem TE array, class = the TE
elif f10k >= 0.5 and flank low                                -> Satellite
elif nloci >= 5 and flank >= 0.5 (same flanks both sides)     -> TE-internal array: do NOT create a family;
                                                                 mark as subfeature of the parent TE
elif array >= 1 kb                                            -> Satellite (minor) or Minisatellite by period
else                                                          -> Simple_repeat / Tandem_repeat
```
Thresholds are proposals [M] anchored to two measured families: f10k .996 (satellite) and .118 (Tork-associated repeat).

Special cases:
- **LTR-internal arrays.** In *Lathyrus sativus*, nine of eleven abundant "satellites" came from arrays inside Ogre elements, 3' of *gag-pol*, and only some copies expanded into long arrays (PMC7004042) [V]. One family can be **both**, so classify per locus: inside an LTR pair -> LTR; free array >=10 kb -> satellite.
- **Tandem LTRs** (LTR-INT-LTR-INT-LTR from recombination): period = LTR + internal, commonly 4-15 kb [M], with LTR and protein-domain hits in the unit. Class LTR. SRF's authors met this same artefact.
- **Array ends mimic LTRs.** Any two monomers are a "direct repeat pair". Require candidate LTR pairs to have non-tandem internal sequence: reject if the internal region is >=80% tandem *at the period of the LTR*, or if self-alignment shows >=3 parallel diagonals.
- **MITEs.** Tandem MITEs create novel satellites (*Xenopus* Xstir, miDNA4; PMC12628747) [V]. Many MITEs also have AT-rich or SSR-like tails. Mask SSRs softly: exclude them from *seeding*, allow them in *extension*. Require TSD and TIR evidence at >=3 loci with unrelated flanks. A palindromic satellite monomer gives fake TIRs but **no TSD and no unique flanks**.
- **Helitrons** often carry central tandem arrays between conserved ends (PMC12628747) [V]. Keep the ends; mark the array as a subfeature.
- **SINE/LINE tails.** poly-A and short 3' tandem tails belong to the element. Resolve overlap: SSR touching the 3' end of a SINE/LINE within 10 bp is absorbed [M].
- **CACTA.** Subterminal repeats are short and tandem-like [M]; *Chenopodium* has a major satellite derived from CACTA transposase (PMC7320549) [V].

**Consensus filter.** Reject a TE consensus only if tandem fraction >=0.5 *and* no structural or protein evidence. On the Citrus library this flags 17 of ~3,090 consensi (4 MITE/Unknown, 5 Unknown, 3 MULE, 5 others) [L]; the 9 in weak categories are plausible library errors worth a look. A presence rule would hit 47-66% of the major LTR, MULE and hAT groups.

## 7. Host sequence that must not be called TE

### 7.1 rDNA
Bundle small models or conserved sequences for 5S, 5.8S, 18S, 25/28S. rRNA is conserved enough that *human* SSU/LSU found the Citrus units with blastn [L]. Then:
1. Find 18S-5.8S-25S clusters in order.
2. Take period from successive 18S starts; label the **whole unit including IGS** as rRNA/45S. Otherwise IGS subrepeats appear as new satellites or "Unknown" families.
3. 5S: 120 bp gene [M] inside an array of period 200-1,000 bp [M]. Label the spacer too. Watch for 5S-derived SINEs (SINE3 [M]): dispersed single copies with TSDs are SINE; arrays are 5S.

### 7.2 Telomeres
Search ends for all rotations of TTTAGGG, TTAGGG, TTAGG, TTTTAGGG, CTCGGTTATGGG, then de novo: any period 5-12 array starting within ~5 kb of >=2 sequence ends [M]. Interstitial copies are simple repeats. Chr06 of Newhall starts with 1,969 bp of (AACCCTA)n [L].

### 7.3 tRNA
tRNAscan-SE 2.0 facts [V, PMC8450103]: default cut-off 20 bits; on simulated genomes the top false hit was 29.5 bits; `--score 30` suggested for large genomes. High-confidence filter: drop pseudogenes (<55 bits with primary <10 or secondary <5); isotype score >=70, overall >=50, secondary >=10; if >40 genes per anticodon, raise the threshold from 71 up to 95 bits. Runtime 5 min for *Arabidopsis*, 1 h 37 min for human.

Native substitute [M]: A box `TRGYNNARNNG`, B box `GGTTCGANTCC`, 25-60 bp apart, then cloverleaf stem check (7/4/5/5 bp).

**tRNA versus SINE:** SINE = tRNA-like head + unrelated body + poly-A/T tail + TSD of variable length, copies diverged. tRNA gene = ends at the acceptor stem, no shared sequence downstream, copies near identical. Rule: extend the family alignment 50 bp past the acceptor stem; shared sequence means SINE.

### 7.4 NUPT/NUMT
- Accept user organelle genomes (`--organelle`). If absent, pick organelle contigs from the assembly: circular overlap, 120-170 kb (plastid) [M], high density of organelle protein hits.
- Without either, ship a small conserved plastid/mitochondrial protein + rRNA panel. This finds coding parts only.
- blastn-like search, E<=1e-5, >=80% identity, >=100 bp [M]; chain hits within a few kb. Reported nuclear-plastid identity in *Asparagus*: 71.8-100% [S].
- A family whose consensus is >=80% organelle is not a TE. **Exception:** NUPTs can be carried by retrotransposons (rps15 fragments amplified 23 times in papaya near Ty3-gypsy; PMC12863932) [V]; keep the TE, note the insert.
- Plastid 16S/23S and tRNA also hit the rRNA/tRNA models; test organelle first.

### 7.5 Multi-copy genes and tandem gene arrays
Why it matters: public repeat libraries contain R-gene domains, which then hide real R genes (Bayer 2018, 10.1038/s41477-018-0264-0) [V abstract]. The Citrus library labels 21 consensi "Potential_host_gene" [L].

Evidence **for host gene**:
- Protein hit to a non-TE domain (NB-ARC, LRR, kinase, P450, histone, F-box, ubiquitin ...) with no TE domain. Bundle ~200 common multi-copy families as HMMs. Beware domains TEs capture (Pack-MULEs, Helitrons) or share (zinc knuckle, chromodomain, protease, RNase H, some C2H2/hAT dimerisation domains): never treat these as host evidence alone.
- Codon-shaped divergence: third-position excess (dN/dS < ~0.5 across copies).
- **Exon-intron conservation profile**: identity peaks at exons and falls in introns. TEs conserve end to end.
- **Ragged ends**: copies stop at different points, no common boundary, no TSD.
- Copies clustered: median spacing <100 kb on one chromosome, same strand.
- Low copy: 2-30, wide age range.

Evidence **for TE**: sharp shared boundaries at >=3 loci with unrelated flanks; TSD of the class length; terminal motif; TE domain; dispersed; star-like phylogeny.

```
score = w1*boundary_sharpness + w2*TSD + w3*structure + w4*TE_domain
        - w5*host_domain - w6*locality - w7*exon_profile
no structure, no TE domain and copies < 10  -> do not emit as TE
host domain and no TE evidence              -> "multigene family", excluded from mask by default
```
Boundary sharpness is the strongest generic signal and needs no database: it is also what separates TEs from segmental duplications.

### 7.6 Segmental duplications
- Definition: >=1 kb, >=90% identity (WGAC); BISER goes to 75%, with <=15% point mutations and ~10% clustered indels, using ordered Jaccard over winnowed k-mers; 54 CPU min for human [V].
- Danger: an SD holding a single-copy gene plus old TEs makes *everything* inside look repeated. **Count independent insertions, not copies.** Cluster loci whose +/-1 kb flanks also align (>=80% over >=500 bp) into one "event"; family size = number of events. This one correction handles SDs, tandem duplications, polyploid homeologs, haplotigs, and diploid assemblies where both haplotypes sit in one FASTA.
- For recent whole-genome duplication or two-haplotype input, copy 2 is background: raise the minimum to the genome's modal copy number + 2 [M].
- Emit SDs only in an optional track.

## 8. Order of operations

```
1  2-bit encode, find gaps
2  Stage A scans (SSR tier, k=8 tier, long tier)             one pass, threaded
3  rDNA, telomere, organelle, tRNA                           typed intervals
4  Stage B-D: arrays, consensus, families
5  Soft-mask for TE seeding: arrays >=1 kb, SSR/low complexity
   -> hard-exclude only long satellites, rDNA, telomeres
6  TE structure modules + repeat families (extension may cross soft-masked bases)
7  Reclassify tandem families using TE results (section 6)
8  Host-gene, SD-event and organelle filters on TE families
9  Diverged SSR pass on what is left
10 Conflict resolution: rDNA/telomere > intact TE > satellite array > TE fragment > SSR > low complexity
   young SSR inside a TE: subfeature, not a break
```
Satellite arrays contain real nested TEs. After masking a satellite, a block of >=80 bp inside the array not matching the monomer goes back to step 6.

Sampling warning: RepeatModeler-style random sampling spends its budget on satellites. Removing them first gives that budget back to TEs; in sweet orange about 11% of it.

## 9. Output

GFF3: `satellite_DNA`, `microsatellite`, `minisatellite`, `tandem_repeat`, `rRNA_gene`, `telomeric_repeat`, `low_complexity`, with `period, copies, identity, consensus_id, hor_n, evalue, parent_te`. RepeatMasker-style names: `(AT)n#Simple_repeat`, `X#Satellite`, `#rRNA`, `#tRNA`. Names say `Satellite/subtelomeric` only when >=50% of bp lie in the terminal 10% of chromosomes [M]; use `Satellite/centromeric` only as "candidate" and only with one main cluster per chromosome.

## 10. Failure modes to test

| Case | Expected result |
|---|---|
| 181 bp satellite, Newhall Chr04 | >=99% of 12.1 Mb, one family, period 181 +/- 1, no TE overlap |
| 5S, Chr06 | rRNA at period 336, not 672/1,008 |
| 45S contigs | full ~10.2 kb units; no "satellite" from the IGS |
| 460/156 bp nested unit | one family, HOR attribute |
| 156 bp repeat | LTR subfeature at Tork loci; satellite at the ~39 kb Chr06 array |
| Ogre-like LTR with internal array | element kept whole |
| Shuffled genome | <0.01% coverage |
| Reversed genome | same tandem coverage as forward; about 0 library-homology TE hits. De novo repeat families will still be found, which is expected |
| *C. elegans*, apple | few satellites; no forced call |
| Human alpha | 171 monomer plus HOR n |
| Cattle 1,419; 18 kb jay satellite | long tier catches both |
| NLR cluster | not in TE library |
| Two haplotypes in one FASTA | no gain of "families" |

## 11. Local methods and limits

- Genome: `/mnt/f/genomes/citrus/sinensis/newhall_t2t_v2/sinensis_newhall_t2tv2.fasta`. TRF, SDUST and scan tests used Chr06 (25,455,166 bp); scan recall used Chr04 (41,564,761 bp).
- Satellite truth: blastn (word 11, E<=1e-10, no DUST, HSP >=60 bp) of library satellites. That is similarity-based, so satellites unlike the library are not in the 99.9% recall figure.
- Scan: k=8/10/12, max period 2,000, non-overlapping 512 bp blocks, support window min(8, d/50); coverage and recall at >=10% support. On Chr06, 70-75% of scan bases overlapped TRF calls and the scan covered 58-62% of TRF bases. **The missed part was not characterised**; short arrays inside a 512 bp block are the likely cause, so expect the SSR tier and smaller blocks to matter.
- 9,282 raw TRF records on Chr06 include multi-period duplicates.
- Timings: single runs on a busy 16-thread machine. TRF: 42.7 s forward, 150 s reversed (same sequence, reasons not investigated), 11.2 s shuffled. Treat ratios as rough.
- Shuffle: numpy, 20 kb windows, one seed. The scan was not run on the reversed sequence.
- Not benchmarked locally: ULTRA, tantan, longdust, SRF, TRASH, AniAnn's. No sensitivity test with simulated divergence was done; the p^k table is theory.

## 12. Main sources

TRF 10.1093/nar/27.2.573 and source; ULTRA 10.1093/bioadv/vbae149 (PMC11580682); tantan 10.1093/nar/gkq1212; SDUST 10.1089/cmb.2006.13.1028; longdust 10.1093/bioinformatics/btag112; mreps 10.1093/nar/gkg617; TRASH 10.1093/bioinformatics/btad308; SRF 10.1101/gr.278005.123; TAREAN 10.1093/nar/gkx257; TideHunter 10.1093/bioinformatics/btz376; ModDotPlot 10.1093/bioinformatics/btae493; StainedGlass 10.1093/bioinformatics/btac018; AniAnn's 10.1093/bioinformatics/btag581; NTRprism github.com/altemose/NTRprism; CentIER 10.1016/j.xplc.2024.101046; Melters 10.1186/gb-2013-14-1-r10; Vondrak PMC7004042; satellite-TE review PMC12628747; CACTA satellite PMC7320549; BISER 10.1186/s13015-022-00210-2; tandem genes PMC1557586; NUPT/NUMT PMC7037861, PMC12863932; tRNAscan-SE 10.1093/nar/gkab688; plant telomeres PMC7046594; Citrus library 10.1186/s12863-025-01321-6; EDTA 10.1186/s13059-019-1905-y; R-gene masking 10.1038/s41477-018-0264-0.
