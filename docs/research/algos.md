# Algorithmic toolbox for a fast, precise de novo repeat annotator

Target: Rust, 16 threads, 30 GB RAM, genomes 100 Mb - 3 Gb. Date of research: 2026-12-25.

**Evidence tags.** `[V]` verified by reading the cited source (paper full text, or source code). `[M]` measured/computed locally for this report with my own simulation code (section 12 has methods and caveats). `[D]` derived arithmetic. `[R]` my recommendation; numeric values with this tag are starting points to be tuned, not published values. `[mem]` from memory, not checked.

---

## 0. Executive recommendations

1. **Index small, stream big.** Never do genome-wide gapped all-vs-all. Find high-copy seeds, build consensi progressively, index the *library* (~1-5 Mb) and stream the genome against it.
2. **Use a spaced seed of weight 11-12 (span 18), not contiguous k-mers, minimizers or strobemers,** wherever divergence exceeds ~10%. At 25% divergence and 100 bp, P(hit) = 0.81 (weight 11 spaced), 0.67 (contiguous 11), 0.12 (minimap2-style minimizer k15/w10) `[M]`.
3. **Score with divergence- and GC-specific matrices plus the cross_match complexity adjustment**, then convert to bits/E-values with per-matrix gapped lambda and K. A raw 225 is not one significance level: iid random hits per Gb per 1 kb of consensus range from 0.2 to 22 across RepeatMasker's own matrices `[M]`.
4. **Calibrate each family on decoys** as Dfam does: threshold chosen for empirical FDR <= 0.2% on a GARLIC-type simulated genome `[V]`. Precision comes from here.
5. **Overextension is a larger error source than false hits** (Dfam 2.0 benchmark: 2.34% vs 0.17%; RepeatMasker with cross_match: 1.09% vs 0.12%) `[V]`. Every alignment end needs explicit trimming, not only a score cutoff.
6. **Boundaries come from the copy pileup** via a Bayesian column log-likelihood ratio and argmax of its cumulative sum. With 10 copies at 20% divergence it is exact 87% of the time and within 2 bp 100% of the time in an idealised simulation `[M]`.
7. **Resolve overlaps with one Viterbi labelling pass** (aurora/PolyA model: windowed confidence, jump penalty, skip state), then probabilistic joining for nested insertions. Avoid a RepeatMasker-style cascade of rules.
8. **Re-implement a reduced HMMER3 pipeline** (SSV -> Viterbi -> Forward -> null2). Calibrated `STATS` lines are already in the HMM files, so the calibration code is not needed. REXdb plant+metazoa is only 43,732 match states `[M]`.
9. **Do not ship a plain-reversed sequence as the only decoy**: use a simulated decoy for thresholds and keep reversed sequence as a stress test for low complexity.

---

## 1. (a) k-mer counting and seed indexing

### 1.1 Seed sensitivity at 10-35% divergence `[M]`

P(at least one homologous seed) for one alignment of length L. The seven non-sampled seed rows: 90% of events substitutions (Ts:Tv 2:1), 10% indels; 4000 replicates. The minimizer and syncmer rows contain substitutions only, so they are slightly optimistic by comparison. "Divergence" is between the two sequences compared.

| Seed | d=.10 L=80 | d=.20 L=80 | d=.20 L=200 | d=.25 L=100 | d=.30 L=100 | d=.30 L=200 | d=.35 L=200 | d=.35 L=500 |
|---|---|---|---|---|---|---|---|---|
| contiguous 11 | .994 | .799 | .987 | .673 | .443 | .722 | .447 | .781 |
| contiguous 12 | .982 | .702 | .964 | .559 | .331 | .562 | .328 | .628 |
| contiguous 14 | .951 | .513 | .850 | .358 | .171 | .312 | .143 | .338 |
| contiguous 16 | .878 | .343 | .679 | .201 | .079 | .171 | .065 | .161 |
| **spaced w11, span 18** | .999 | .898 | .999 | **.809** | .575 | .845 | .596 | .902 |
| **spaced w12, span 18** | .996 | .835 | .991 | .711 | .453 | .733 | .453 | .787 |
| w11 + 7 transition-tolerant | .977 | .680 | .959 | .526 | .319 | .562 | .310 | .613 |
| minimizer k11 w5 | .978 | .649 | .941 | .507 | .293 | .514 | .279 | .570 |
| minimizer k15 w10 (minimap2) | .779 | .223 | .506 | .119 | .050 | .102 | .029 | .081 |
| open syncmer k11 s7 | .966 | .609 | .914 | .438 | .250 | .459 | .262 | .508 |

Patterns (`#` must match, `-` ignored, `T` match or transition):

```
w11/18 (PatternHunter)  ###-#--#-#--##-###
w12/18                  ###-#-##--#-#-####
w11+7T                  ###T#TT#T#TT##T###      selectivity 11 + 7/2 = 14.5 bases
```

- Published anchor `[V, secondary source]`: PatternHunter w11 gives 0.467 at 70% identity over 64 bp versus ~0.30 for a contiguous 11-mer (Ma et al. 2002, 10.1093/bioinformatics/18.3.440; figures quoted in BMC Genomics 12:280, 10.1186/1471-2164-12-280). The simulation agrees in direction and scale.
- The transition-tolerant seed is as selective as a 14.5-mer but at d=.25/L=100 finds .526 versus .358 for a contiguous 14-mer. Prefer it when random hits are the bottleneck (all-vs-all).
- **Copy-vs-copy divergence is about twice copy-vs-consensus divergence** for a star phylogeny `[D]`. A family 15% from its consensus is ~28% pairwise. So discovery needs either sensitive seeds or many copies, and annotation against a consensus is much easier than discovery.
- Two-hit rule (two non-overlapping seeds): w11 spaced at d=.20/L=200 falls only .999 -> .98, but at d=.30/L=100 .575 -> .15. Use two-hit only for masking young/abundant families.

Syncmers versus minimizers: open syncmers k15 s9 t3 reach compression 7.0 vs 5.5 with conservation .312 vs .301 at 90% identity (Edgar 2021, 10.7717/peerj.10805) `[V]`. This is a density gain at low divergence and does not rescue k=15 at 25%. Strobemers (10.1101/gr.275648.121) are built for indel tolerance in long-read matching; substitutions dominate here, so not recommended `[R]`. Minimally overlapping word sampling (Frith 2021, 10.1093/bioinformatics/btaa1054) reports better sparse seeding than minimizers, and that taking every second position in *one* sequence costs no sensitivity at equal random-hit count `[V]`: a free 2x memory saving.

### 1.2 Random-hit load `[D]`

Expected chance hits = `2 * m * n / 4^w` (uniform composition; AT-rich genomes are worse):

| Comparison | w=11 | w=12 |
|---|---|---|
| 1 Mb library x 1 Gb genome, both strands | 4.8e8 | 1.2e8 |
| 400 Mb all-vs-all (each pair once, both strands) | 3.8e10 | 9.5e9 |

Library search is cheap at w=11. All-vs-all is not, and real repeats make it quadratic in copy number. At 1e5 copies one family alone yields 5e9 pairs.

### 1.3 Counting: concrete designs

| Stage | Structure | Memory |
|---|---|---|
| k <= 14 (or spaced w <= 14) | direct array `4^w` u32, atomic or per-thread | w=12: 64 MB; w=14: 1.07 GB |
| k = 15 | canonical, saturating u16 | 2.1 GB |
| k = 16-31 | radix-partitioned: write (k-mer) to P=256 buckets by hash prefix, sort + run-length per bucket | process bucket groups; peak = 8 B x N / groups |
| Occurrence lists | only for k-mers kept (count >= c_min), CSR layout u32 offsets | 4 B x retained positions; 3 Gb fits in u32 (< 4.29e9) |

3 Gb x 8 B = 24 GB, so exact 64-bit sorting must be done in at least 4 passes at 3 Gb. **On this machine `/tmp` is a 16 GB tmpfs, so files spilled there consume RAM**; the tool must take an explicit `--tmpdir` and default to the output directory.

Expected count of a k-mer under a GC-aware null: `E = N * prod p(base)`; at k=14 and N=1e9, uniform E = 3.7 but poly-A/T-rich words at 35% GC are ~40x higher `[D]`. Threshold on `count / E(k-mer)` with a 3rd-order Markov expectation, never on raw count `[R]`.

---

## 2. (b) Fast gapped local extension

### 2.1 Options

| Method | Complexity | Use here | Limits |
|---|---|---|---|
| Ungapped X-drop on diagonal | O(len) | first filter for every seed | misses indel-rich old copies |
| Banded affine Gotoh, i16 SIMD anti-diagonal | O(n x band) | **default workhorse** | band must cover net indel |
| Adaptive block X-drop (Block Aligner) | O(n x block), block 32-256 | consensus-vs-copy with large indels | heuristic; <3% error reported |
| Difference recurrence (Suzuki-Kasahara, ksw2) | 8-bit lanes | long LTR/segdup alignment | reported 2.1x faster than SIMD adaptive banding (10.1186/s12859-018-2014-8) |
| WFA | O(ns) time, O(s^2) memory | young LTR pairs, TSD/TIR checks | cost grows with score; poor at >15-20% divergence; needs unit-like penalties |

WFA complexity verified in 10.1093/bioinformatics/btaa777 `[V]`. It takes match=0 costs; mapping an asymmetric matrix such as 20p43g onto it is not exact `[mem]`, so do not use WFA for scored repeat alignments.

Measured baseline: plain scalar affine Smith-Waterman in Rust ran at ~0.25 GCUPS per core on this Ryzen 7 7700X under shared load `[M]`. A 16-lane i16 AVX2 kernel should give several GCUPS per core `[R estimate, not measured]`. The CPU has AVX-512BW/VBMI; use runtime dispatch (`is_x86_feature_detected!`) with an AVX2 baseline.

### 2.2 Crate status (crates.io / GitHub API, 2026-12-25) `[V]`

| Crate | Version | Licence | Last update | Verdict |
|---|---|---|---|---|
| block-aligner | 0.5.1 | MIT | 2024-06-23 | Usable, stable channel; SSE2/AVX2/NEON; **no runtime SIMD dispatch**; dormant ~2.5 years, so pin or vendor |
| bio (rust-bio) | 4.2.2 | MIT | 2026-10-12 | Active; scalar pairwise. Use as a test oracle, not in hot loops |
| parasail-rs | 0.9.2 | BSD-3-Clause | 2026-09-30 | Active; needs C build; full-DP kernels |
| spoa (spoa-rs) | 0.2.1 | MIT | 2025-06-11 | C++ dependency |
| poasta | 1.1.0 | BSD-3-Clause | 2026-10-22 | Pure Rust POA |
| libwfa2 | 0.1.1 | MIT | 2024-09-19 | Thin binding. Upstream WFA2-lib reports licence "Other" on GitHub: check before use |
| simd-minimizers / packed-seq | 3.1.0 / 5.1.1 | MIT | 2026-10-26 | Active; useful for 2-bit packing |
| libsais | 0.2.0 | MIT/Apache-2.0 | 2025-09-04 | Suffix arrays if needed |
| coitrees | 0.4.0 | "non-standard" | 2024-01-23 | Avoid; use rust-lapper 2.0.1 (MIT, 2026-11-10) |
| needletail / noodles | 0.7.4 / 0.122.0 | MIT | 2026 | FASTA IO |
| rayon | 1.12.0 | MIT/Apache-2.0 | 2026-04-14 | Work stealing |
| hmmer-rs | 0.2.0 | **GPL-3.0** | 2023-02-03 | Avoid (licence, stale) |
| nail | 0.8.0 | BSD-3-Clause | 2026-11-19 | Rust profile-HMM aligner; good reading for sparse Forward/Backward |

**Recommendation:** write one in-house banded affine kernel (about 400 lines, scalar + AVX2), tested against `bio`. It must support the asymmetric matrix, per-end X-drop, H-pad free extension and traceback. That avoids C toolchains and dormant dependencies.

Other relevant Rust projects now exist in the Dfam organisation: `RMBlast` (experimental Rust port of rmblastn, README warns against production use), `RepeatAfterMe` (CC0), `rusted-garlic`, `dfam-lib`; and TravisWheelerLab `aurora` (BSD-3-Clause) `[V]`. They are references to learn from.

### 2.3 Extension pseudo-code

```
for each seed hit (diag = t - q):
    if last_end[diag_bucket] > q: continue                 # diagonal suppression, O(1)
    s = ungapped_xdrop(q, t, X = 2*Sgap)                    # rmblast: 2*minScore
    if s < S_ungapped: continue
    (score, ends, ops) = banded_affine(q, t, band w = 14..40, X = |gapinit| + w*|gapext|)
    adj = complexity_adjust(score, ops)
    if adj >= S_min: emit
```

Cost: seeds x ~20-50 cells ungapped, then survivors x L x (2w+1). Gap convention: RepeatMasker's `gap_init` **includes the first gap residue**. For NCBI, `gapopen = |gap_init - ext|` (30-6=24, ext 6). block-aligner's `open + extend*(n-1)` equals the RepeatMasker convention directly `[V]`. Getting this wrong by one extension silently shifts every score.

---

## 3. (c) RepeatMasker scoring, statistics and engine configuration

Source: installed RepeatMasker (`/home/stewarz2/anaconda3/envs/repeats/share/RepeatMasker`).

### 3.1 Matrices `[V]`

Names are `<div>p<GC>g`: div in {14,18,20,25}, plus 30p53g; GC in {35,37,...,53}. ACGT core of `ncbi/nt/20p43g` (background A/T .285, C/G .215; rows = genome base, columns = consensus base, as rmblastn uses it with genome as query):

```
        A    G    C    T          25p41g:   A    G    C    T
A       9   -4  -15  -17          A         8   -2  -13  -15
G      -8   10  -15  -15          G        -6   10  -13  -13
C     -15  -15   10   -8          C       -13  -13   10   -6
T     -17  -15   -4    9          T       -15  -13   -2    8
N = -1 against anything; X = -30 (20p), -27 (25p)
```

The matrices are **asymmetric**: consensus G->A and C->T (decay direction) cost -4, the reverse -8. The crossmatch files store the transpose (rows = consensus), as does RepeatModeler's `linupmatrix`. Orientation errors here are easy to make; unit-test with a CpG-decayed alignment.

GC selection (`chooseMatrices`): <=36 -> 35g; <=38 -> 37g; ... <=52 -> 51g; else 53g. If a batch has several sequences or <=2000 bp, GC is fixed at 43 unless `-gccalc`.

### 3.2 Search recipes `[V]`

| Recipe | Matrix | Min score | Gap init / ins ext / del ext | Word (s, default, q, qq) | Band |
|---|---|---|---|---|---|
| general (`-lib`) | 20p | 225 | -30 / -6 / -5 | 8, 9, 11, 13 | 14 |
| short repeats, long interspersed | 20p | 225 | -30 / -6 / -5 | 7, 8, 10, 12 | 14 |
| rodent short | 25p | 210 | -27 / -5 / -5 | 7, 8, 9, 10 | 14 |
| ancient | 25p | 180 | -27 / -6 / -5 | 6, 6, 8, 9 | 25/14 |
| young primate SINE (cut) | 14p | 1200 | -35 / -7 / -6 | 7, 8, 10, 12 | 20 |

These are recipe values for cross_match. `search()` raises the word size by 1 with `-div` <= 20 and by 2 with `-div` <= 10.

rmblastn mapping (`NCBIBlastSearchEngine.pm`): `-word_size minmatch -xdrop_ungap 2*minScore -xdrop_gap minScore/2 -xdrop_gap_final minScore` (or `|band|*|ext| + |gapinit|` with negative bandwidth) `-min_raw_gapped_score minScore -dust no -complexity_adjust -mask_level N -num_alignments 9999999`. The code comments note a side effect: because final X-drop equals minScore, **a lower cutoff also shortens the tolerated indel**. Decouple the two.

RepeatMasker help on `-cutoff`: below 200 "will usually start to give you significant numbers of false matches"; 250 "will guarantee that all matches are real".

RepeatModeler: comparison.matrix, gap -25/-5; min score 250 for discovery and 150 for Refiner; word 7; masklevel 80 in Refiner one-vs-all `[V]`.

### 3.3 Complexity-adjusted score (exact) `[V]`

`SearchResult.pm::rescoreAlignment`: with n_x = query base counts, p_x = matrix background, N = sum n_x:

```
t_factor = sum n_x ln n_x - N ln N
t_sum    = sum n_x ln p_x - t_factor
S' = int( S + t_sum/lambda + 0.999 ), floored at 0
```

Algebraically `S' = S - N * KL(f || p) / lambda` with f_x = n_x/N `[D]`. So it is a per-base tax for composition differing from the matrix background. With lambda=.1227 and p for 43% GC `[M]`: 80% AT costs 0.96/bp; 90% AT costs ~2.2/bp; poly-A (95%) 8.3/bp (match score 9). It does **not** see periodicity: `(CAGT)n` has uniform composition and pays nothing. Tandem masking is separately required.

lambda is the root of `sum p_i p_j exp(lambda s_ij) = 1`, by bisection (`Matrix.pm`).

### 3.4 Karlin-Altschul parameters for these matrices `[M]`

6000 random 1500x1500 pairs per row, iid at matrix frequencies, ML Gumbel fit, no complexity adjustment. Standard error of lambda ~1%; finite length biases lambda slightly upward.

| Matrix | gap | lambda ungapped | H bits/pos | lambda gapped | K | E at 225: 1 Gb x2 x 1 kb | S for E=1: 1 Gb x 1 Mb library | S for E=1: 1 Gb all-vs-all |
|---|---|---|---|---|---|---|---|---|
| 14p43g | 35/7 | .1251 | 1.25 | .1203 | .212 | 0.7 | 280 | 332 |
| 18p43g | 30/6 | .1252 | 1.09 | .1160 | .163 | 1.5 | 288 | 342 |
| 20p35g | 30/6 | .1236 | 0.97 | .1138 | .150 | 2.3 | 293 | 348 |
| 20p43g | 30/6 | .1227 | 1.02 | .1126 | .150 | 3.0 | 296 | 351 |
| 20p53g | 30/6 | .1334 | 0.93 | .1260 | .169 | 0.2 | 266 | 315 |
| 25p35g | 27/6 | .1196 | 0.79 | .1013 | .087 | **22** | 324 | 385 |
| 25p43g | 27/6 | .1314 | 0.91 | .1187 | .126 | 0.6 | 279 | 332 |
| comparison | 25/5 | .1237 | 1.04 | .0979 | .060 | 33 | 331 | 395 |

Check: implied target divergences came out 13.3, 17.5, 19.5 and 23.4-24.8%, matching the matrix names, which supports the matrix parsing.

Consequences:
- `E = K m n exp(-lambda S)`; bits = `(lambda S - ln K)/ln 2`. Use bits/E for thresholds and for comparing hits from different matrices.
- E=1 for a 1 Mb library against 1 Gb needs S~280-324. RepeatMasker's 225 implies ~3000 iid chance hits with 20p43g; it gets away with it because the word filter and complexity adjustment discard most of them, and they are short. Its documented masking of reversed DNA is 0.08% (human) and 0.01% (Drosophila) with RMBlast, against 43.6% and 54.8% on real sequence `[V, repeatmasker.help]`. That benchmark used only ~1 Mb of random sequence per species, so 0.01% is about 100 bp: treat these as rough (cross_match default gave 0.13% on human).
- A random 225 hit is ~40 bits. At H~1 bit/position, **~40 aligned bp is the information floor** and 80 bp gives ~80 bits only at the matrix's target divergence.
- Matrix/background mismatch: 20p43g used on 30% GC DNA has true lambda .1114, not .1227; at 20% GC .0944. A 225 hit then loses 3.7 bits (13x more chance hits) or 9 bits (~570x) `[M/D]`. **Compute GC in windows and pick the matrix per window.** Plant genomes at ~35% GC need this.

Recommended cutoffs `[R]`: report if E <= 1e-3 for the library x genome space *and* the per-family decoy threshold is met (section 8); discovery edges at E <= 1e-5 of all-vs-all space.

### 3.5 masklevel

RepeatMasker removes a lower-scoring hit when the part of it outside a better hit is `<= 100 - masklevel` percent of its length (default 90 in main searches) `[V]`. Greedy, O(n log n) with an interval tree.

---

## 4. (d) Consensus building and refinement

### 4.1 Which MSA

Hubley, Wheeler & Smit 2022 (10.1093/nargab/lqac040) `[V]`: MAFFT and Refiner beat MUSCLE, Kalign, Dialign-TX, FSA, Clustal Omega, ProbCons and T-Coffee on simulated TE families; Refiner is best on high-divergence, fragmented copies. At high divergence MAFFT can have the better sum-of-pairs score while Refiner still gives the better *consensus*, attributed to local alignment not forcing unrelated bases together. Conclusion: **transitive star alignment with local alignments, iterated.** It is also the cheapest: O(n L w) per round versus O(n^2 L^2) for progressive methods. Reserve POA for young families with structural variants.

```
template = member with best summed pairwise score (sample <= 100 members)
repeat up to 8 rounds:                                      # round cap is [R]
    align every member locally to template (min score 150-200, both strands)
    project to template columns; keep insertions as extra columns
    cons' = call_consensus(columns)                         # two-pass, below
    stop if cons' == template or summed score does not improve
    template = cons'
```
Refiner first picks the sequence with the best cumulative pairwise score and then iterates as here `[V]`. Cap members at ~100-200, sampled across length and identity strata `[R]`; REPET keeps the 20 longest `[V, 10.1371/journal.pone.0016526]`, which biases toward chimeric long copies.

### 4.2 Two-pass CpG-aware caller (`MultAln.pm::buildConsensusFromArray`) `[V]`

Pass 1: each column takes the symbol in {A,C,G,T,IUB,N,-} maximising the summed matrix score. Core values: A/A and T/T 9, C/C and G/G 10; consensus G vs observed A -4, consensus A vs observed G -8; base/gap -6; gap/gap +3; ties go to N.

Pass 2: for each adjacent consensus pair (skipping gap columns) compare the current dinucleotide's score with the CG hypothesis:

```
observed CA or TG  : +12
observed TA        : -5
observed TC or TT  : +2 + M(G, right)
observed AA or GA  : +2 + M(C, left)
otherwise          : M(C,left) + M(G,right)
replace with CG if the CG total is larger
```
The value 12 was lowered from 14 because it over-called in very old elements (code comment). The source comments that plants also methylate CHG and CHH. **Recommendation:** estimate decay per genome from the data (rate of C->T/G->A at CG, CHG, CHH in first-pass alignments) and use it as the column likelihood; disable pass 2 when CpG decay is not elevated, e.g. Drosophila-like genomes `[R]`.

### 4.3 Kimura divergence `[V]`

With p = transitions/sites, q = transversions/sites over aligned unambiguous bases:

```
K = -1/2 * ln[ (1 - 2p - q) * sqrt(1 - 2q) ]
```
CpG mode: at consensus CG sites a single transition counts 1/10, two transitions count as 1, transversions unchanged. Operand <= 0 returns 100% in RepeatMasker; cap instead of reporting a real age.

### 4.4 Profile instead of consensus for old families

Dfam+nhmmer covered 53.9% versus rmblastn 49.8% of a 516 Mb human sample at FDR 0.06% vs 0.08%, but took 595 h versus 59 h (10.1093/nar/gks1265) `[V]`. `repeatmasker.help` shows the same trend and, for reversed Drosophila, HMMER masking 0.57% vs 0.01%. Middle path `[R]`: keep the per-column counts and align with a position-specific score (`log2 p(x|col)/bg(x)`, Dirichlet prior) in the same banded kernel. Set average relative entropy to ~0.62 bits/position, the value chosen by HMMER/Dfam to cut overextension (previously 0.45), with exponential count scaling k^s rather than a uniform factor (10.1093/nar/gkv1272) `[V]`.

---

## 5. (e) Boundary detection from the copy pileup

### 5.1 Column statistic

For aligned column j with bases x_1..x_n, star phylogeny with divergence d:

```
M1 = 1/4 * sum_a prod_i P(x_i | a),   P(a|a) = 1-d, P(b|a) = d/3
M0 = prod_i bg(x_i)
LLR_j = log2(M1/M0)
boundary = argmax_j sum_{k<=j} LLR_k      (walking outward from the core)
```
O(n) per column. Expectation is positive inside the element and negative outside, so it is a CUSUM/maximal-segment problem and a single change point needs no penalty search.

Accuracy, 3000 trials each, ideal alignment, all copies ending at the boundary, uniform random flanks `[M]`:

| Copies | d | exact | <=2 bp | <=5 bp | p95 error (bp) |
|---|---|---|---|---|---|
| 3 | .10 | 59% | 91% | 99% | 3 |
| 3 | .30 | 21% | 53% | 76% | 16 |
| 5 | .20 | 63% | 93% | 99% | 3 |
| 10 | .20 | 87% | 100% | 100% | 1 |
| 10 | .30 | 74% | 98% | 100% | 2 |
| 20 | .30 | 93% | 100% | 100% | 1 |

These are upper bounds: alignment error, AT-rich flanks and truncated copies all degrade them. Still, **at <= 20% divergence, 3-5 good copies suffice to snap to a TSD/TIR/TG..CA motif within +/-5 bp** (93-99%), and structure should then decide the final base.

### 5.2 Handling mixtures

Failure modes and remedies:

- **Truncated copies** (5'-truncated LINEs): copy ends scatter. Freeze a copy when its running score falls X below its peak; frozen copies stop voting.
- **Segmental duplications**: a minority shares flanks beyond the true end. A synchronised freeze of the majority marks the real end.
- **Solo-LTR majority vs internal minority**: the same signature, but the survivors continue into a *consistent* internal region. Record both edges and emit LTR + internal.
- **Low-complexity tails** (poly-A): columns agree but carry no information. Score against the local composition.

RepeatAfterMe's Rust `profile_extend.rs` (CC0) implements this combination. Its defaults are useful starting points `[V]`: bandwidth 14; maximum extension 7000; stop after 100 columns without improvement; freeze at 15 bits below peak or after 60 columns with no gain; stop when active copies < max(3, 20%); prior weight 10 at 25% divergence; gap open 4 / extend 1.5 bits; synchronised freeze = 50% of active copies within 30 columns, counting copies with >= 8 bits, probed for a further 120 columns. The older fit-preferred mode uses exit-penalty cap -90, min improvement 27 and stop-after 100 `[V, ram_extend.c]`. RepeatModeler calls it with bandwidth 40 and requires improvement worth 3 sequences, and treats a copy as extendable if within 10 bp of the consensus edge `[V, Refiner]`.

### 5.3 Multiple change points (profile of alignment starts/ends)

For internal structure (LTR/internal junctions, chimeras) build start/end count arrays over the consensus. Score end clustering with a Poisson test, `P(X >= k | n * window/L)`, and segment coverage using PELT with a Poisson cost and BIC-type penalty; PELT is linear under mild conditions (10.1080/01621459.2012.737745) `[V]`. Consensus length is at most ~20-30 kb, so an O(L^2) optimal partition on 10 bp bins is also acceptable.

**Chimera rule** `[R]`: if at a consensus position fewer than 10% (and < 3) of copies span +/-50 bp while >= 5 end within +/-10 bp on each side, split there.

---

## 6. (f) Profile HMM search against genomic DNA

### 6.1 HMMER3 pipeline facts `[V, EddyRivasLab/hmmer source]`

| Stage | Threshold | Notes |
|---|---|---|
| SSV/MSV | P <= 0.02 (F1) | ungapped, u8 lanes, scale 3/ln2 (1/3 bit), base 190 |
| Bias filter | P <= 0.02 again | 2-state HMM; mean lengths 400 and M/8 |
| Viterbi | P <= 1e-3 (F2) | i16, scale 500/ln2, base 12000 |
| Forward | P <= 1e-5 (F3) | float, odds-ratio with rescaling |
| Domain definition | rt1 .25, rt2 .10, rt3 .20 | posterior heuristics, 200 stochastic traces for ambiguous regions |
| null2 | omega = 1/256 | composition correction by posterior-weighted emissions |

Scores and statistics:

```
nullsc   = L ln(L/(L+1)) + ln(1/(L+1))
bits     = (raw_nats - nullsc - bias)/ln2,  bias = ln(1 + omega*exp(sum ln null2[x_i]))
P(MSV,Viterbi) = 1 - exp(-exp(-lambda (S - mu)))
P(Forward)     = exp(-lambda (S - tau))          (S > tau)
lambda = ln2 + 1.44/(M*H)                        # H = mean match relative entropy, bits
mu, tau: fits to 200 random sequences: L=200 (MSV, Viterbi), L=100 with tail mass 0.04 (Forward)
```
Conjecture and evidence that lambda = ln 2 for both score types: Eddy 2008 (10.1371/journal.pcbi.1000069).

Profile configuration (local multihit): entry `ln(occ_k / sum_i occ_i (M-i+1))`; E->C and E->J = -ln2; N/C/J move = 3/(L+3); match score `ln(mat/bg)`; **insert emission scores are hard-wired to 0**. The MSV model uses entry `ln(2/(M(M+1)))` and ignores transitions.

### 6.2 HMMER3/f file format `[V]`

```
HMMER3/f [version]
NAME / ACC / DESC / LENG M / MAXL / ALPH amino|DNA / RF MM CONS CS MAP yes|no / NSEQ EFFN CKSUM
GA/TC/NC  <seq> <dom>;         (a single value for DNA)
STATS LOCAL MSV mu lambda | VITERBI mu lambda | FORWARD tau lambda
HMM   A C D ...                       (alphabet order: ACDEFGHIKLMNPQRSTVWY)
      m->m m->i m->d i->m i->i d->m d->d
  COMPO  K values                      (optional)
  node 0: insert emissions / 7 transitions
  node k: "k  K match emissions  MAP CONS RF MM CS" / K insert emissions / 7 transitions
//
```
All numbers are **negative natural logs**; `*` means probability 0. Parsing is ~150 lines. TEsorter's files carry no GA lines `[M]`; TEsorter defaults are coverage >= 20%, E <= 1e-3, posterior >= 0.5 `[V]`.

Local library sizes `[M]`: REXdb viridiplantae v4 + metazoa v3.1 = 266 models, 43,732 states (max 621); GyDB2 = 314 models, 71,395; AnnoSINE = 88 **DNA** models, 26,391.

### 6.3 Cost

`hmmsearch` 3.4 with 4 threads took 18.9 s for 20 Mb random DNA (657k ORFs >= 20 aa) against the 266 models, with no hit at E < 1e-3 `[M]`. Linear extrapolation: ~4 min per Gb on 16 threads if scaling were perfect; 8 physical cores and shared load make 5-8 min more realistic. A whole-genome protein scan is affordable, but scan only candidate repeats plus unmasked sequence first.

### 6.4 Frameshifts

Old TEs carry frameshifts and stops. BATH (10.1093/bioadv/vbae088) `[V]`: codon emissions extended to quasi-codons of 1, 2, 4, 5 nt with penalties .01 (2, 4) and .005 (1, 5), and stops .01; ORFs >= 20 aa seed MSV/Viterbi; windows are then rescored with both standard and frameshift-aware Forward, keeping whichever is better at 1e-5. The recurrence costs >3.6x standard Forward; benchmark time was 4.34 h vs 1.69 h without frameshifts.

**Recommended reimplementation** `[R]`:

1. Six-frame translation, scoring a stop codon as a finite penalty (ln .01) instead of splitting ORFs there.
2. SSV filter in AVX2 on each frame with bias filter; keep windows at P <= .02.
3. Chain SSV/Viterbi hits for the same model across frames on one strand (colinear in both model and genome, gap <= 200 aa). This recovers most frameshifts at almost no cost.
4. Optional 3-frame Viterbi with quasi-codon transitions, only on chained windows.
5. Forward + null2 for the final score with file `STATS`; `E = P * Z`, Z = number of (window, model) tests. BATH/nhmmer use target length / MAXL-like window L where only 1e-7 of emitted sequences exceed L.

Validation: score 10,000 random and 10,000 true pairs against `hmmsearch`; require |delta bits| < 0.5 for the median and < 2 at the 99th percentile.

---

## 7. (g) Overlap resolution and nested insertions

### 7.1 What existing tools do

- **RepeatMasker ProcessRepeats** `[V]`: ten cycles over position-sorted hits. The search for a join partner ends after 21 intervening annotations; when unannotated bp x gaps > 10,000; or at an element that is "too diverged" (> 2x the current divergence *and* > 10 points above it). LINE join score: consensus overlap allowed grows as `3.75 r^0.48 - 47` (r = unaligned consensus), divergence ratio factor, and distance factor `1 - (k-1)/30`; fallback consensus gap 2500 (3750 if same name). Rich in mammal-specific names; not worth porting.
- **MATCHER / TEannot** `[V, 10.1371/journal.pcbi.0010022 and TE_finder source]`: chain by DP, `score = sum(match) - 0.05*gap - 0.2*mismatch_region`; matches with E > 1e-10 or length <= 20 dropped; up to 20% overlap (paper) or `overlap=20` (code). Newer versions chain *before* removing overlaps, which rescues fragments (10.1371/journal.pone.0016526). Null filter: 95% quantile of scores on shuffled sequence. Exact long-join thresholds were not verified.
- **OneCodeToFindThemAll** `[V, 10.1186/1759-8753-5-13]`: same orientation; outer extremities within 2x reference length; colinear and not contained; LTR-internal gap < half the LTR length; full LTR-I-LTR assembled first.
- **PolyA** `[V, 10.1101/2021.02.13.430877 and code]`: per-position confidence `2^s_i / sum 2^s_j` in a 31 bp window, averaged ("support"), then Viterbi with change probability 1e-55 and a skip state scoring 10.
- **aurora** (Rust successor) `[V, code]`: jump penalty -127 nats minus ln(#alignments); skip costs 0.55 of a jump; windows 31 (score) and 61 (background composition); skip state modelled as 40% identity alignment; join search: target <= 10 kb, consensus overlap <= 200, consensus gap <= 2500; learned join probability >= .25.
- **dfamscan**: `dfamscan.pl` source could not be retrieved; no claims made.

### 7.2 Recommended algorithm

```
1. Per hit: per-column scores s_h(j) in bits (matrix, GC-local), smoothed over 31 bp.
2. State set at column j = {hits covering j} + {tandem models} + SKIP.
   emission e_h(j) = log2( 2^s_h(j) / sum_g 2^s_g(j) )
3. Viterbi: V_h(j) = e_h(j) + max( V_h(j-1), max_g V_g(j-1) - J, V_skip(j-1) - cJ )
   Keep the column maximum -> O(#active hits) per column; total O(sum hit lengths).
   Compress runs of columns with an unchanged hit set and constant scores.
4. Segments -> trim each hit to its Viterbi range; drop if < 30 bp or remaining bits < threshold.
5. Join graph: segments a<b, same family (or LTR/internal of one element), same strand,
   consensus colinear: con_start(b) - con_end(a) in [-O, +G].
   log-odds = f(unexplained genomic bp between a and b)
            + f(|K_a - K_b|) + f(consensus gap) + bonus(complete termini) + prior
   where bp explained by *younger or structurally complete* inserts are not counted.
6. Interval DP (nesting is a bracket structure):
   best(i,j) = max( best(i+1,j), max_k join(i,k) + best(i+1,k-1) + best(k,j) )
   restricted to k within 50 segments / 50 kb -> O(n K^2) worst case, small in practice.
7. Output: parent copy id, fragment order, nesting level. TSD pairs validate the insert.
```

Nesting sanity rules `[R]`: an inserted element should be *less* diverged from its consensus than its host, allowing ~5 points of error; joins cannot cross; an intact LTR pair is a hard bracket. Extend the genomic gap limit to >= 50 kb when it is filled by complete elements: plant LTR nests exceed aurora's 10 kb default easily.

---

## 8. (h) False discovery control

### 8.1 Decoys: evidence

| Decoy | Evidence `[V]` | Verdict |
|---|---|---|
| Mono/dinucleotide shuffle | Dfam 2013: misses simple-repeat hotspots; GARLIC paper: shuffling underestimates false positives | Reject as sole control |
| Reversed, not complemented | keeps low complexity; but sequences match their own reversal more than chance because of approximate palindromes (10.1093/bioadv/vbae052), including in DNA; mostly removed by masking tandem repeats | Stress test; exclude hits at the same locus |
| GARLIC-type simulation | used by Dfam since 1.4 to set thresholds (10.1093/nar/gkv1272) | **Primary** |

Reversed sequence destroys LTR/TIR/hairpin structure differently: reversing (no complement) turns direct repeats into direct repeats, so **LTR pairs survive reversal** and a reversed genome is *not* a null for LTR or tandem detectors; likewise TIRs remain inverted repeats `[D]`. For structural detectors use simulated background, or shuffle flanks/pair the wrong arms.

### 8.2 GC-window Markov simulator

GARLIC (10.1093/nar/gku356) `[V]`: base composition from non-overlapping 1 kb windows binned by GC, k-mer model k=4, plus GC-bin transition frequencies; k in 4-12 and windows 200-5000 gave no significant differences. `rusted-garlic` uses 25 equal-population bins by default. Implementation, about 200 lines:

```
train on windows with repeat fraction < 20% after a first pass (else decoys contain TE k-mers):
   bins[g][kmer3][base] counts;  trans[g][g'] between adjacent windows
emit: walk GC bins, emit bases from bins[g]; insert simple repeats at observed rate per GC bin
size: >= 100 Mb, or genome size if smaller; fixed seed for reproducibility
```
A decoy trained on the *unmasked* genome absorbs repeat 4-mers. With k <= 6 it cannot recreate families, so contamination is mild; avoid k >= 10.

### 8.3 Per-family thresholds

Dfam rule `[V]`: GA = score at which empirical FDR <= 0.2% *and* E <= 100; TC = E <= 1e-4 and above every decoy hit. Procedure:

```
for each family f:
   T = scores on genome, D = scores on decoy (scaled by |genome|/|decoy|)
   thr_f = min s such that (#D >= s + 1)/max(#T >= s, 1) <= 0.002     # +1 guards small counts
   if #D is small: fit exponential tail above the 95% decoy quantile, use fitted E(s) <= 1e-3
   if family still has < 3 full or < 5 partial copies above thr_f: demote to low confidence
```
The `+1` makes small families need >= 500 hits for a pure count-based 0.2% FDR `[D]`, so for them the tail fit (or pooled families stratified by length and GC) must set the threshold.

**Run the discovery stage on the decoy too.** Whatever families it finds measure the discovery FDR directly; require zero, or report q-values: `q(score) = decoy families / genome families` by class. For structural classes run the detector on the decoy to calibrate each class score.

### 8.4 Overextension control

Trim ends with a sliding posterior or require each terminal 20-30 bp to contribute >= 0 *GC-local, complexity-adjusted* bits `[R]`. Track a trap benchmark (true fragments planted in simulated DNA with GC-matched flanks). Published reference: 2.5-3.4% trap coverage in 2013, 2.34% nhmmer/Dfam 2.0 and 1.09% cross_match in 2016 `[V]`. GC-matched flanks matter: random placement underestimates the problem.

Other false-positive sources that no sequence decoy models: multi-gene families, segmental duplications, organelle/rDNA insertions, assembly haplotigs. Filter by protein homology to non-TE domains, copy-flank homology (shared flanks = duplication), and copy count >= 3.

---

## 9. (i) Clustering local alignments at scale

### 9.1 Why plain union-find fails

Single linkage merges families through one chimeric or nested sequence. Edges must require mutual end-to-end consistency.

| Rule | Source |
|---|---|
| cd-hit-est `-aS 0.8 -c 0.8 -g 1 -G 0 -A 80`: 80% identity over 80% of the shorter, >= 80 bp | RepeatModeler, LTR/RECON merge step `[V]` |
| 95% length coverage before single linkage | GROUPER in TEdenovo `[V]` |
| 80-80-80: 80% identity, 80% of length, >= 80 bp | Wicker et al. 2007, 10.1038/nrg2165 `[mem for DOI; rule restated in OneCode paper]` |

```
elements sorted by length desc (or by support x length)
for each e in order (parallel batches):
    C = top candidate representatives by shared spaced-seed count (cap 50)
    align e to c in C
    dup      if id >= .80 and cov(shorter) >= .80 and cov(longer) >= .80  -> union(e, c)
    fragment if id >= .80 and cov(e) >= .95 and cov(c) < .80              -> attach as fragment, no union
    else link(e, c) recorded but not merged
```
Greedy representative clustering costs O(n x cap x L w) and cannot chain. Then run connected components only on `dup` edges with union-find (path halving, union by size; near-linear `alpha(n)`; parallelise with `AtomicU32` CAS), followed by **verification**: re-align members to the cluster consensus and eject members with coverage < .5 or identity 10 points below the median.

### 9.2 Genomic loci from pairwise hits (RECON-like problem)

- Do not store all pairs. Keep per-family *stars*: hit = (family, locus, score).
- Loci: sort intervals by position, sweep; split a merged locus where alignment ends pile up (section 5.3), otherwise nested elements fuse.
- Pair cap: for a k-mer with c occurrences use at most min(c, 200) sampled partners; this keeps cost O(N x cap), not O(c^2).
- Memory: 24 B per hit; 1e8 hits = 2.4 GB. Spill sorted runs per chromosome above that.

Subfamily splitting: cluster members by shared diagnostic (co-segregating) mutations and accept a split only if pairs of sites co-vary significantly and each side has >= 10 copies; otherwise keep one consensus. SCULU (TravisWheelerLab, BSD-3-Clause) merges subfamilies that cannot be told apart by label confidence, a good criterion for *not* over-splitting `[V for purpose: repository description]`.

---

## 10. End-to-end resource plan `[D/R]`

| Stage | Data structure | 1 Gb memory | Work |
|---|---|---|---|
| Load genome | 2-bit packed + N intervals | 0.25 GB | IO |
| Tandem mask | period scan | small | O(N p) |
| Count k=14/15 | direct array | 1-2 GB | O(N) |
| Seed families | CSR of repeated words only | 2-6 GB | O(retained) |
| Consensus | <= 200 copies x 20 kb per thread | 16 x ~50 MB | O(F n L w) |
| Library vs genome | library spaced-seed index | < 0.2 GB | 5e8 seeds/Gb at w11 |
| Decoy search | same, streamed | small | +20-100% of above |
| Protein HMM | profiles | < 0.1 GB | ~5-8 min/Gb |
| Viterbi resolution | per-chunk sparse columns | per thread < 100 MB | O(sum hit length) |

Split chromosomes into 1-4 Mb chunks with overlaps longer than the longest element (>= 30 kb), and deduplicate by midpoint ownership. RepeatMasker's code comments show batch edges and per-batch matrix choice cause discrepancies; pick GC windows on fixed genomic coordinates so results do not depend on chunking or thread count.

**Iterate:** discover -> mask -> rediscover on the remainder. RepeatModeler enlarges the sample by 3-4x per round up to 243-300 Mb `[V]`; with streaming search we can use the whole genome at each round.

---

## 11. Failure modes to test for

1. Matrix orientation swapped (scores plausible but old families lose sensitivity).
2. Gap-init convention off by one extension.
3. lambda taken from the ungapped matrix, inflating bits by 4% (14p43g) to 26% (comparison.matrix, .1237 vs .0979).
4. Tandem repeats in the consensus attracting microsatellites: require non-tandem bits >= threshold. In Drosophila, 3,040 spurious hits (about one-third of the initial set) came from simple repeats; a 170 bp non-simple-repeat minimum was needed (10.1371/journal.pcbi.0010022) `[V]`.
5. Reversed-genome decoys used for LTR/TIR detectors (section 8.1).
6. Overextension into AT-rich flanks.
7. One nested insert fusing two families through single linkage.
8. CpG caller creating CG in genomes without methylation.
9. Results changing with thread count: needs deterministic sort keys and seeds.
10. Score saturation in i16 for alignments beyond ~3,200 matches at +10: use offsets or i32 fallback.

---

## 12. Local measurements: methods and caveats

- Code (session scratchpad, not durable): `algos/sim/{stats,seed,bnd}.rs`; std-only Rust, fixed seeds.
- Gapped statistics: iid sequences only. Real DNA is worse (local composition, tandem repeats), so decoy calibration remains necessary. The complexity adjustment was not applied, so values are conservative for adjusted scores. rmblastn uses the insertion extension (6) for both gap types; so did the simulation.
- Seed simulation: 4000 replicates, so standard error <= .008.
- Boundary simulation: perfect alignments; an upper bound.
- hmmsearch timing: load average ~10 at the time; treat as +/- 50%.

## 13. Not verified / open

- `dfamscan.pl` (host returned HTML), TEannot long-join thresholds, WFA2-lib exact licence, original PatternHunter paper (only secondary quotation).
- PolyA is a preprint; whether it was later published was not established.
- SIMD throughput of an in-house kernel is an estimate.
- Whether aurora's -127 nat jump suits non-mammalian genomes is unknown; tune on nested plant LTRs.

## 14. Sources

Papers: 10.1093/bioinformatics/btad487 (Block Aligner); 10.1093/bioinformatics/btaa777 (WFA); 10.1186/s12859-018-2014-8 (difference recurrence); 10.7717/peerj.10805 (syncmers); 10.1101/gr.275648.121 (strobemers); 10.1093/bioinformatics/btaa1054 (word sampling); 10.1093/bioinformatics/18.3.440 (PatternHunter); 10.1093/nargab/lqac040 (TE MSA accuracy); 10.1093/nar/gks1265 and 10.1093/nar/gkv1272 (Dfam); 10.1093/nar/gku356 (GARLIC); 10.1093/bioadv/vbae052 (reversed decoys); 10.1371/journal.pcbi.1002195 and 10.1371/journal.pcbi.1000069 (HMMER3); 10.1093/bioadv/vbae088 (BATH); 10.1101/2021.02.13.430877 (PolyA); 10.1186/1759-8753-5-13 (OneCode); 10.1371/journal.pcbi.0010022 and 10.1371/journal.pone.0016526 (REPET); 10.1080/01621459.2012.737745 (PELT).

Code read: installed RepeatMasker (`RepeatMasker`, `SearchResult.pm`, `Matrix.pm`, `NCBIBlastSearchEngine.pm`, `SearchResultCollection.pm`, `ProcessRepeats`, `repeatmasker.help`) and TEsorter `app.py`; github.com/Dfam-consortium/{RepeatModeler, RepeatAfterMe, rusted-garlic, RMBlast, dfam-lib}; github.com/EddyRivasLab/hmmer; github.com/TravisWheelerLab/{aurora, polyA}; github.com/urgi-anagen/TE_finder.
