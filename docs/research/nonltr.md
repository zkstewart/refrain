# Non-LTR retrotransposons: LINEs, SINEs, Penelope-like elements

Evidence tags used throughout:

- **[V]** verified in the cited source (paper text, abstract, or source code) during this research.
- **[E]** measured locally for this report on *Citrus maxima* HZYT v1 (about 345 Mb), unless another genome is named. Methods and caveats are in section 8.
- **[M]** from memory, not re-checked. Do not hard-code these without checking.

## 0. What matters most for the tool

1. **Detect the insertion signature, not the promoter boxes.** A poly(A) run of 8 or more followed immediately by a 12-mer that also occurs upstream, where the upstream copy starts `[TC]|AA`, is highly specific for L1-mobilised elements. It needs no library, no A/B box and no protein domain. A single-threaded Python scan of both strands took about 20 s, and 1,580 hits came out of 318,832 poly(A) runs; at least 76% of them lie in SINEs or LINEs. **[E]**
2. **Validate families with a permuted-partner TSD null.** For each family, compare the fraction of copies with a TSD against the same test after shuffling which 3' flank goes with which 5' flank. Eleven of the 12 accepted SINE families score 0.33-0.74 real against 0.00-0.15 permuted (0.00-0.03 in nine of them). The twelfth is old and has few intact TSDs. Satellites, rDNA-like arrays and parts of larger repeats score the same in both (0.97 v 0.97, 0.60 v 0.61, 0.32 v 0.27). **[E]** This single statistic removes the main false-positive class of SINE-Finder.
3. **The Citrus "truth" set is badly incomplete for SINEs.** The library has 5 SINE consensi. We found 12 SINE families (about 5,100 loci, 1.07 Mb in pummelo), most of whose copies are currently labelled Copia, hAT, Gypsy or LINE, or are unannotated. In the existing 14Q044 hap1 RepeatMasker output, only 40 of 1,352 near-full-length copies of these families are labelled SINE. **[E]** Benchmarking against that annotation will count correct SINE calls as errors. Sequences are in Appendix A.
4. **The LINE 3' end is reliable and the 5' end is not.** Anchor on the 3' end, then treat the 5' end as a distribution. Accept a 5' boundary as full length only where independent copies pile up *and* those copies have TSDs at that boundary.
5. **Clade decides tail, TSD and target model.** Do not require poly(A) globally. Plant RTE ends in (TTG)n, Au-like SINEs end in poly(T), and R2 has no TSD.

## 1. LINE clades

### 1.1 Architecture

| Group | ORFs | Endonuclease | RNase H | Target | Notes |
|---|---|---|---|---|---|
| R2, CRE, (R4, NeSL, Hero) | 1 | RLE, C-terminal to RT | no | site-specific | R2 in 28S rDNA |
| Dualen | 1 | APE and RLE [M] | no | | |
| L1 (incl. Tx1) | 2 | APE, N-terminal to RT | plants: yes, archaeal type | dispersed; Tx1 site-specific | only major clade in flowering plants |
| RTE / BovB / RTEX | variable, usually 1 long | APE | no | dispersed | very short AT-rich 3' UTR |
| CR1, L2, Rex1, Daphne, Crack | variable | APE | no | dispersed | microsatellite tails |
| R1, LOA, Tad, I, Jockey, Ingi | usually 2 | APE | some (I, LOA, Tad, Ingi) [M for the exact list] | R1 site-specific | |

The placement of Rex1, Daphne, Crack, LOA, Hero, Ingi and Jockey in these rows is [M].

Sources:
- R2/CRE/Dualen encode one ORF, L1/Ambal two, and RTE/I/CR1 are variable; EN is APE-like or RLE; RNase H occurs in some ORF2p [V: Horton & Collins 2026, doi 10.3390/v18111219].
- RLE lies downstream of RT and is ancestral; APE lies upstream of RT; four clades then gained RNase H downstream of RT; 11 clades originally [V, abstract: Malik 1999, doi 10.1093/oxfordjournals.molbev.a026164].
- Plant L1s acquired a separate Archaea-like RNase H; land-plant L1s fall in five families with variable RNA-binding domains [V, abstract: Smyshlyaev 2013, doi 10.1073/pnas.1310958110].
- ORF1 of plant L1s has a zinc finger, except the BNR subclade, which has an RRM instead [V, abstract: Heitkam & Schmidt 2009, doi 10.1111/j.1365-313x.2009.03923.x]. **ORF1 is therefore a poor universal marker; anchor on EN and RT.**
- Only L1 and RTE occur in 23 higher-plant genomes (59,390 intact RTs); plant L1 is very diverse with many low-copy families in seven subclades, while RTE is homogeneous and usually one family per genome [V, abstract: Heitkam 2014, doi 10.1111/tpj.12565].

### 1.2 Domain and element lengths

| Quantity | Value | Source |
|---|---|---|
| APE domain | 97% of elements 600-800 bp | [V] MGEScan-nonLTR, doi 10.1093/nar/gkp752 |
| RT domain | 91% of elements 1,200-1,400 bp | [V] same |
| Human L1 full length | about 6,000 nt, 63-nt spacer between ORFs | [V] Szak 2002, doi 10.1186/gb-2002-3-10-research0052 |
| BovB full length | about 3.5 kb, many copies under 1 kb | [V] doi 10.3390/biology15120927 |
| RTE-1 ORF | 1,024 aa | [V, abstract] doi 10.1093/oxfordjournals.molbev.a026020 |
| Citrus L1 consensi (RT+EN+poly(A), n=95) | 3.8-6.0 kb; most 5.4-6.05 kb | [E] |
| Citrus L1: 5' end to EN start | median 1,752 bp (IQR 1,363-1,805) | [E] |
| Citrus L1: EN end to RT start | median 705 bp (IQR 672-710) | [E] |
| Citrus L1: RT end to 3' end | median 1,961 bp (IQR 1,953-1,994) | [E] |
| Citrus L1: RT end to RNase H start | median 1,485 bp; RNase H in 89 of 95 | [E] |

The tight 3' geometry (RT end to 3' end varies by about 40 bp IQR) means that once an RT is found, the 3' end can be searched in a narrow window. The [E] coordinates use the REXdb plant v4.0 HMMs shipped with TEsorter (LINE-ENDO 221 aa, LINE-RT 273 aa, LINE-RH 115 aa), which cover less than the MGEScan domains.

### 1.3 The 3' tail

| Clade / taxon | Tail | Source |
|---|---|---|
| Flowering-plant L1 | poly(A) in 224 of 233 families, none in 9 | [V] Ohshima 2012, doi 10.1093/molbev/mss147 |
| Flowering-plant RTE | (TTG)n or (TTGATG)n in 7 of 7; never poly(A) | [V] same |
| Green-algal L1 | (CATA)n, (CA)n, (CAA)n, (TAA)n in 8 of 15; poly(A) in 2 | [V] same |
| Green-algal RandI / RTEX | (ATT)n, (CTATTT)n / (CA)n, (CAA)n, (CCAT)n ... | [V] same |
| Animal RTE | (CAA)n horse, elephant, hyrax; (CTGAA)n cow BovB; (CGA)n, (GTAA)n anole; (TA)n platypus | [V] Nishiyama & Ohshima 2018, doi 10.1093/gbe/evy098 |
| CR1-like in zebrafish (via SINE3) | (ACATT)n, (ATT)n | [V, abstract] doi 10.1093/molbev/msg075 |
| Drosophila I factor | (TAA)n | [V] Szak 2002 |
| Human L1 | poly(A), mean 18 nt at 86% A in old copies; 13% are patterned, mostly TAAA | [V] Szak 2002 |
| Human L1/Alu, new insertions | median 34-39 bp, detected in 91-95% | [V] Nummi 2025, doi 10.1186/s13100-025-00357-w |

Tails decay with age. Require only 8 or more A for a seed, tolerate about 14% non-A when extending, and never demand a long pure run.

### 1.4 Target-site duplications

| Element | TSD | Source |
|---|---|---|
| Human L1 (n=16,266) | main mode **15**; a second peak at 9-11 is mostly chance; longest 60 | [V] Szak 2002 |
| Human L1/Alu new insertions | median 13 (quartiles 10-15); TSD in 65-84%, target deletion in 2-8% | [V] Nummi 2025 |
| Mammal/zebrafish L1 | mostly 7-18, peak 13-15 | [V, cited in] doi 10.1093/gbe/evy098 |
| Vertebrate RTE | mostly 7-15, peak **10-12** | [V, cited in] same |
| R1 (*B. mori*) | **14** | [V] doi 10.3390/v18111219 |
| R2 | usually **no TSD; a 2-bp target-site truncation** | [V] same |
| SINE3 / CR1-like (zebrafish) | **no TSD** | [V, abstract] doi 10.1093/molbev/msg075 |
| Citrus L1, truncated copies >=90% id | mode 16-17, range 12-22 | [E] |
| Citrus SINEs (three best-sampled) | mode 15-17, 5-95% about 12-20 | [E] |

**Design rule:** score TSD length with a clade-specific distribution. For L1 and L1-mobilised SINEs use 12-20 with a peak at 15-17. TSDs of 9-11 must be penalised: Szak et al. added exactly that penalty because short "TSDs" lacked the target motif.

### 1.5 Target motif

- L1 cuts the bottom strand so that the TSD starts with A: `5'-TT|AAAA-3'` on the top strand [V: Szak 2002; Jurka 1997, doi 10.1073/pnas.94.5.1872]. Single-base variants, especially A to G and T to C, are common [V: Jurka 1997]. A strict cut site is found in only 63-70% of new human L1 insertions [V: Nummi 2025], so **score it, never require it**.
- Citrus base frequencies around the cut (TSD starts at position 0), from validated TSDs **[E]**:

| Pos | -4 | -3 | -2 | -1 | **0** | **+1** | +2 | +3 |
|---|---|---|---|---|---|---|---|---|
| SINE family F0 (n=685) | T .41 A .30 | A .56 T .23 | T .51 A .33 | **T .60 C .24** | **A .93** | **A .72** T .24 | A .65 | A .53 |
| SINE RE851 (n=280) | | A .39 T .38 | T .57 A .24 | **T .60 C .27** | **A .91** | **A .88** | A .33 C .24 | T .41 A .33 |
| L1, >=90% id | A .46 T .31 | A .44 T .33 | T .56 A .24 | **T .65 C .22** | **A .93** | **A .84** | A .61 | A .59 |

  Plant consensus: `N W W Y | A A R R`. The informative core is **Y|AA**, not the mammalian TTAAAA.
- **Plant RTE and Au-like SINEs differ.** The TSD starts with **T**, about 10 nt downstream of a run of about 5 T [V: doi 10.1093/gbe/evy098]. The first TSD base correlates with the tail repeat (T for (GTT)n, A for (CAA)n) [V, same, Table 2].

### 1.6 5' truncation and rearrangement

- Human: only 5% of 3'-intact L1s are full length; most truncated copies start within the last 1 kb; no consensus at the truncation point [V: Szak 2002].
- Germline polymorphic human L1: median 1,240 bp, 8.7% full length. Somatic: median 394 bp, 0.1% full length [V: Nummi 2025].
- Citrus L1, 1,095 non-redundant 3'-intact loci **[E]**: 20% full length, 29% under 500 bp, 45% under 1 kb, 58% under 2 kb. Deciles: 235, 352, 515, 782, 1,246, 2,229, 3,563, 5,417, 5,884 bp.
- 5' inversion (twin priming): 8% of 3'-intact human L1s [V: Szak 2002]; 18-22% of new insertions, but only 0.02% of Alu [V: Nummi 2025]. A finder that needs colinear alignment splits these copies.
- 3' transduction: 9% of 3'-intact human L1s had a TSD displaced beyond the tail, though the authors think most of these are segmental duplications [V: Szak 2002].
- Without merging adjacent fragments, about 10% fewer TSDs were found [V: Szak 2002].

## 2. Penelope-like elements (PLEs)

- One ORF: telomerase-like RT plus a GIY-YIG endonuclease [V: doi 10.1186/s13100-024-00322-z; doi 10.1093/molbev/msab225].
- Canonical EN+ PLEs (Penelope/Poseidon, Neptune, Nematis) carry the GIY-YIG domain at the **C-terminus**. Naiad and Chlamys carry it at the **N-terminus**, 220-275 aa long, so do not hard-code domain order [V: msab225].
- **Taxonomy filter:** EN+ PLEs are in animals, conifers (horizontal transfer) and, for Chlamys, green algae and charophytes such as *Chara*. EN- PLEs are telomeric and occur in plants, fungi, protists and rotifers [V: msab225; doi 10.1073/pnas.0702741104]. A canonical EN+ PLE call in an angiosperm should be treated as suspect.
- Copies are usually partial tandems, giving **pseudo-LTRs (pLTRs)** that are direct or inverted, plus an optional 30-40 bp "tail" at one end [V: msab225]. The LTR module will call these as LTR elements: a pair of repeats enclosing a Penelope-RT must go to PLE, not LTR.
- TSDs are short and variable (8-9 bp in *Adineta*, sometimes absent through microhomology) [V: doi 10.1186/1759-8753-4-19]. Loblolly-pine PLEs lack unambiguous TSD signatures [V: doi 10.1093/gbe/evw076].
- Targets: Naiads often insert in (TA)n; Chlamys at (CA)n and (C)n; EN- PLEs next to telomeric repeats [V: msab225].
- Chlamys length 3.3-8.2 kb without pLTRs [V: msab225].
- Local HMMs: REXdb plant v4.0 has Penelope-RT (298 aa) but no Penelope-ENDO; the metazoa v3.1 set has both (RT 294 aa, ENDO 93 aa) [V: file contents]. Use the metazoan ENDO profile for animals.

## 3. SINEs

### 3.1 Structure

Head (pol III promoter) + body + tail. In SINEBase (175 families): lengths 75-662 nt without tail, mean 253, median 236; 84% tRNA-derived; 87% monomeric; more than a quarter have a CORE-like central domain; 13% are complex (dimers etc.) [V: Vassetzky & Kramerov 2013, doi 10.1093/nar/gks1263].

| Head | Class | Promoter | Notes |
|---|---|---|---|
| tRNA | SINE2 | type 2, boxes A and B | most common everywhere |
| 7SL RNA | SINE1 | type 2 | only Euarchontoglires among mammals [V: doi 10.1093/gbe/evy008]; independently in hagfish (title only: doi 10.1186/s13100-020-00210-2) |
| 5S rRNA | SINE3 | type 1: box A, IE, box C | no B box |
| U1/U2 snRNA, 28S | SINEU, SINE28 | unclear | [V: evy008] |

Central domains: CORE (65 bp; mammals to molluscs) [V, abstract: doi 10.1073/pnas.96.6.2869]; V (fish, frogs, lamprey, followed by a (TG)n tract) [V, abstract: doi 10.1101/gr.212302]; Deu, Ceph, alpha, beta [V: gks1263]. Ceph is a fusion of CORE and RTE 5' sequence [V: evy008]. In plants, the 37-bp **Angio-domain** at the 3' end is shared by 24 families in 13 orders, with 28,433 full-length copies in 46 species [V, abstract: Seibt 2020, doi 10.1111/tpj.14567]. The motif itself was behind a paywall and is not reproduced here.

### 3.2 A and B boxes

- Human tRNA consensus: box A `TRGYnnARBGG` at +12 to +22; box B `GGTTCRAnYCY` at +54 to +64; 11 bp each; 30-40 bp apart [V: doi 10.3390/ijms21103706].
- 5S (type 1): box A +50 to +60, IE +67 to +72, box C +80 to +90 [V: same].
- SINEBase authors: boxes "can serve only as an indication (but not a proof)", even with position matrices [V: gks1263].

Tested on the 231 records of the SINEBase bank file **[E]**:

| Detector | Recall on SINEBase |
|---|---|
| SINE-Finder `[GA][CGA]TGG` .{25,50} `GTTC[AG]A` | 133/231 = **58%** |
| Ungapped `TRGYNNARNNG` + 20-70 bp + `GGTTCGANNCC`, at least 13 of 16 informative bases, box A start within 60 bp | 213/231 = **92%** |

The scored version fires on 3.9% of random 250-mers, so it is a **classifier feature, not a detector**. Box A starts at 5-14 bp from the element start (median 12). The A-end to B-start gap is 31-34 bp in most families, with a second cluster at 39-52 bp.

On the 88 plant AnnoSINE consensi, only 35 contain the full SINE-Finder A+B pattern, and 63 contain `GTTC[AG]A` within 110 bp **[E]**.

### 3.3 Tail sharing with partner LINEs

- 58 SINEs share a 3' end with a LINE; L1-clade LINEs rarely do (3 cases), because L1 recognises poly(A) rather than a specific 3' UTR [V: Ohshima 2012].
- Plant pairs: ZmSINE2/3 with LINE1-1_ZM (about 50 nt shared); tobacco TS with RTE [V: same]. Au-like SINEs share about 75 nt with plant RTE, including a conserved hairpin [V: evy098].
- SINEBase LINE-derived 3' domains (IUPAC, downloaded from sines.eimb.ru/banks/LINEs.bnk) [V]:
  - BovB-R: `GGGCAGYTSTHGCKCTRTMGTATGGGGTCGCTATGAGTCGGACACGACTCGABGGCACTAA`
  - L2a: `AATGTATATACNTGTAAAGCGCTTTGRGNTCCTNGGRNNNGAAARGCGCTATATAAATGCNAGNTATTATTATTA`
  - L2b: `TGCCWAGGCCGTCAKTGAAAATMAGAATTTGTTCTKAASTGACTTSCCTGGTTAAATAAAGGTTA`
  - CR1: `GGGTTGGACTCGATGRYCCYTAAGGTCCCTTCCAGCTCTGATAKSTATNWTTCTATGATTCTAT`
- **Trap:** two unrelated SINE families often share a 3' body. With the library query RE850, 496 of 768 "5'-truncated" copies started at consensus position 120-155. They were another family with a different head, and only 0.4% had a TSD at that start **[E]**. Copy pile-ups alone do not prove truncation or a boundary.

### 3.4 Plant and Citrus families

- Solanaceae: 82,983 copies in 10 families across five genomes [V, abstract: doi 10.1111/tpj.13170]. Salicaceae: 11 families, 27,077 full-length [V, abstract: doi 10.1111/tpj.14721]. Grasses: 32 families; simple SINEs up to 180 bp, dimers over 240 bp [V, abstract: doi 10.1111/tpj.13676].
- Potato consensi 106-244 bp; insertion preference for short A-rich motifs [V, abstract: Wenke 2011, doi 10.1105/tpc.111.088682].
- *Arabidopsis*: RAthE1 (144 elements), RAthE2 [V, abstract: doi 10.1093/oxfordjournals.molbev.a003778]. AtSB2-AtSB6 are in the AnnoSINE HMM set.
- No published Citrus or Rutaceae SINE paper was found. The Citrus library (doi 10.1186/s12863-025-01321-6) has 5 `RSX` entries. Of these **[E]**: RE850 is a real sense-strand SINE; RE851 and RE852 are real but **antisense** (they start with poly(T)); RE852 carries an internal duplication; RE1025 and RE927 are AT-rich, score only 10-11 on the A/B box scorer in either strand (RE850, RE851 and RE852 score 14-16), and look misclassified.

**Citrus SINE families found here [E]** (loci overlap between families that share 3' bodies):

| ID | Len | Loci | Near-full | TSD real / permuted | Y\|AA within 1 bp | In library as |
|---|---|---|---|---|---|---|
| F0 | 220 | 1,520 | 928 | .74 / .006 | .62 | inside RE824 (hAT) and RE1086 (LINE) |
| F1 | 311 | 1,922 | 383 | .73 / .003 | .77 | no full-length match |
| F3 | 327 | 1,546 | 235 | .52 / .000 | .77 | no full-length match |
| F4 | 324 | 1,577 | 260 | .73 / .008 | .79 | inside RE831 (Copia) |
| F29 | 227 | 1,478 | 242 | .55 / .008 | .60 | no full-length match |
| F43 | 318 | 2,495 | 109 | .06 / .000 (old) | 1.0 | no full-length match |
| F6 | 188 | 212 | 121 | .65 / .025 | .80 | no full-length match |
| F12 | 138 | 134 | 104 | .36 / .000 | .65 | no full-length match |
| F28 | 139 | 151 | 96 | .33 / .010 | .69 | no full-length match |
| F52 | 280 | 313 | 22 | .41 / .000 | .89 | no full-length match |
| F32 | 299 | 166 | 21 | .67 / .095 | .71 | no full-length match |
| F72 | 187 | 850 | 13 | .62 / .154 (few copies) | 1.0 | no full-length match |

"No full-length match" means no library entry covers 70% of the family at 80% identity; RepeatMasker may still label pieces of it (F29 copies mostly as Gypsy, F43 as Copia). All 12 accepted families score 13-16 on the A/B box scorer of section 3.2, in the strand given by the poly(A) tail. The four rejected clusters tested alongside them (F2, F5, F20, F23), plus F33, score 9-12.

F43 is accepted on structure (A and B boxes, shared 3' body with F1/F4) and motif rather than TSD rate. F32 and F72 rest on few full-length copies.

**RTE is absent from *C. maxima***: apple, potato and soybean RTE proteins gave only six tblastn hits at about 25% identity, consistent with cross-hits to L1 **[E]**. In Citrus, any RTE call is a useful false-positive check.

## 4. Existing tools

### 4.1 SINE-Finder (Wenke 2011; code read via the copy in AnnoSINE_v2)

```
TSD_region_1 .{,40}   a_box [GA][CGA]TGG   spacer .{25,50}   b_box GTTC[AG]A
spacer .{20,500}?     polyA A{6,}|T{6,}     TSD_region_2 .{,40}
TSD: exact 5-mer seed, extend with <=2 mismatches, score >=10, orientation 'FR'
```
[V: source]. Problems:
- Tail and TSD positions are independent. The TSD may sit anywhere in 40 bp, so AT-rich DNA passes by chance.
- `'FR'` also accepts the **reverse complement** of the 3' flank, i.e. an inverted repeat counts as a TSD.
- Only tRNA heads; only A6 or T6 tails; 42% of SINEBase families lack the A+B regex.
- FDR 99.6% in *Arabidopsis*, 93% in *Brachypodium*, 99% in maize [V: doi 10.1093/bioinformatics/btw718]. The dominant false positives are **parts of larger repeats**, not low-copy hits [V: same].

### 4.2 SINE_Scan (code v1.1.1 read)

- Extends the regex: 7SL/tRNA `[GA][CGAT]TGG|TGGCTCACGCC|T[AG]G[CT]\w{2}A\w{3,4}G` then `GTTC[AG]A|G[AT]TC[AG]A\w{2}C`; 5S `[ATC][AG]G[CT][CT]AAGC` .{20,70} `[AG]TGG[AG][ATG]GAC`; tails also `(A+T+){3,}` or, for 5S, any 2-6-mer repeated 3 or more extra times [V].
- Validation ("transposition hallmark"): align 60 bp flank + 25 bp end. Pass if flank identity <=0.6 and end identity >=0.75, or the difference is >=0.3. Minimum 5 copies [V].
- Claims 98.4% specificity and 89.7% sensitivity on a 153-sequence set [V]. The independent AnnoSINE benchmark found element-level sensitivity of only 15% in *Arabidopsis* and 49% in rice [V].
- **Lesson:** the boundary contrast (conserved inside, random outside) is the right idea. Our permuted-TSD test is cheaper and also works where flanks are repetitive.

### 4.3 AnnoSINE v1/v2 (code read)

Steps: 88 plant pHMMs (nhmmer) and/or SINE-Finder; TSD search 30 bp up / 50 bp down; BLAST with 100 bp flanks; position-specific copy profile; remove ncRNA (E<1e-15), >70% tandem repeat and TIR >=10 bp; cd-hit 80%; RepeatMasker [V: doi 10.1093/plphys/kiab524 and source].

Profile filters: boundary = positions covered by at least 15% of copies; reject shift >50 bp, gap >10 bp, or alignment beyond 100 bp flanks [V].

| Element level | AnnoSINE | SINE-Finder | SINE_Scan | SINEBase | RepeatModeler |
|---|---|---|---|---|---|
| *Arabidopsis* sens / prec | .955 / .903 | .901 / .042 | .146 / .976 | .772 / .948 | .734 / .841 |
| Rice sens / prec | .890 / .960 | .803 / .037 | .492 / .673 | .545 / .998 | .305 / .908 |

[V, Table 2]. Caveats: the truth library was improved partly with AnnoSINE's own output; pHMMs exclude the test species but include relatives. Rice took 295 minutes [V].

Pitfalls to note [V]: the paper prints box B as `CTTA[AG]A`, but the code uses `GTTC[AG]A`; README defaults (`-s 80`, `-minc 20`) differ from the code defaults (50 and 1).

### 4.4 MGEScan-nonLTR (code read)

- Generalised HMM: per-clade APE and RT pHMMs with a hydrophobicity-scored linker, 12 clade groups [V].
- All 107 full-length *Drosophila* elements found; all annotated elements in cross-validation got the right clade; 1 h 20 min for 120 Mb [V].
- **It does not find element boundaries.** `post_process.pl` writes the domain span plus a fixed 2,000 bp on each side [V: source]. Low-ORF-integrity and truncated copies are out of scope.
- In rice, structural non-LTR tools including MGEScan had sensitivity under 60% and FDR of 51-95% [V: EDTA benchmark, doi 10.1186/s13059-019-1905-y].

### 4.5 RTclass1

Assigns clade from an RT protein tree; 99.5% accuracy, under 10 min per element [V, abstract: doi 10.1016/j.gene.2009.07.019]. TEsorter ships matching Kapitonov RT HMMs for 28 clades. On the 320 Citrus `RIX` consensi, best-hit HMM scoring gave L1 for 218, I for 1 and no RT hit for 101 **[E]**. **Best-HMM scoring is enough for clade calls;** no tree is needed at run time.

### 4.6 HiTE-NonLTR (current master read)

- Length gate: SINE 100-700 bp, LINE 700-8,000 bp; tail A6 or a tandem tail; TSD 8-20 bp with 1 mismatch, within 25 bp of the coarse end; LINEs without a TSD-supported end need a protein domain covering >=95% [V].
- Authors report good results in mouse and *Drosophila* and weak results in *Arabidopsis* and rice [V: doi 10.1038/s41467-024-49912-8].
- **Apparent bug [V: source]:** `if min(len(polyA_seq), len(tandem_seq)) > 0` requires *both* a poly(A) and a tandem tail; `max` seems intended. The same line is repeated for the T-side. This may explain some of the plant weakness (our inference).

### 4.7 ReAS

Seeds on high-depth 17-mers (threshold 14 at 6x), assembles 100-bp read segments and extends iteratively [V: doi 10.1371/journal.pcbi.0010043]. Lesson: k-mer extension stops naturally at boundaries, but for LINEs it stops wherever truncation lowers depth, so it yields 3' fragments. Its idea of growing a consensus outward from a high-copy seed is useful if stopping uses *per-column support relative to the copies still spanning*, not absolute depth.

## 5. Recommended SINE algorithm

```
SEED  for each strand:
  find tails: A-run >=8 (also T-run >=5 and microsatellite tails, scored separately)
  for off in -3..+3 around tail end e:
     w = genome[e+off, 12]; skip if low complexity (A>=10 of 12, <3 distinct bases)
     rightmost exact match of w in [tail-620, tail-80]      # widen for LINEs, see section 6
     extend match to maximal k
  score = logP_len(k | clade) + PWM(-4..+3 around TSD start) - log(expected chance hits)
  drop k > 22 unless the clade allows it (long matches are mostly tandem/segmental)
CLUSTER candidates (minimizer or k-mer containment, >=80% mutual coverage)
CONSENSUS, trimmed to the TSD-supported 5' end and tail start
RECRUIT all genome copies with the consensus
VALIDATE per family:
  real  = fraction of near-full copies with TSD score >=12
  null  = same after permuting 3' flanks between copies
  motif = fraction with Y|AA within 1 bp of the TSD start
  accept if real-null >= 0.15 and null < 0.10, or
            motif >= 0.5 with >=5 TSD-positive copies, real > 2 x null, and A/B box score >=13
  reject if real is about equal to null           # satellite, rDNA, part of larger repeat
CLASSIFY head: A/B box score (tRNA/7SL), 5S profile, central domains; attach 3' LINE match
ANNOTATE: the longest matching consensus wins; do not let 3'-sharing families merge
```

Evidence **[E]**:

| Filter (both strands, pummelo) | Calls | In a SINE (12 families + library) |
|---|---|---|
| A+B boxes | 45,939 | |
| A+B + A6/T6 | 30,293 | |
| + SINE-Finder-style loose TSD (reimplemented) | 2,022 | 1,484 (73%); 14% against library SINEs only |
| A+B + A7 + TSD touching the tail + motif bonus | 367 | **360 (98%)** |
| No boxes: A8 + exact 12-mer TSD + Y\|AA | 1,580 | 1,136 (72%) + 66 in LINEs |
| No boxes, same but without the motif | 3,389 | 1,022 (30%) + 103 in LINEs |

The 98% is partly circular, because the families were discovered from these same candidates. The independent support is the permutation test, which each family passed or failed on its own copies.

*Arabidopsis* check **[E]**: the same scan took 7 s and produced 1,296 candidates. The two largest clusters are 5S rDNA arrays (about 117 bp matches to the AnnoSINE RNA database; motif 0.02 and 0.05). Clusters matching AtSB2, AtSB4 and AtSB3 had motif fractions of 0.17, 0.30 and 0.75. Small or old families therefore need the combined rule, not a motif cut-off alone.

## 6. Finding full-length LINE boundaries de novo

```
1 ANCHOR  translated search for APE and RT (REXdb/Kapitonov HMMs); strand and frame known.
2 3' END  from RT end, search 0.3-3 kb downstream for a clade-appropriate tail:
          L1 A>=8; RTE (TTG)n/(TTGATG)n; animal RTE/CR1/L2 microsatellite.
          Confirm with other copies: the alignment depth must drop to flank level at the tail.
3 COPIES  align the last ~300 bp + tail to the genome (3'-anchored; keep 5'-truncated copies);
          merge colinear fragments; allow one inverted 5' segment (twin priming).
4 TSD     per copy: the k-mer directly after its tail v its own 5' end +-15 bp, clade scoring.
          A copy with a good TSD defines its *own* true 5' end, truncated or not.
5 5' END  build the start-position histogram using TSD-supported starts only.
          Full-length start = 5'-most position with >=2 (better 3) independent TSD-supported
          copies, with little depth beyond it.
          Guard: EN start should be ~1.3-1.8 kb downstream for plant L1 (ORF1 + 5' UTR).
          No such pile-up -> report "5' uncertain" and extend only while >=2 copies agree.
6 CHECK   permuted-partner TSD null on all copies; EN before RT (after RT for RLE clades);
          no LTR pair, no TIR, no Penelope-RT (send these elsewhere).
7 LABEL   per copy: full-length / 5'-truncated / inverted / 3'-fragment.
```

Why step 5 needs TSDs, not depth: depth falls continuously toward the 5' end, and shared 3' modules create false steps (section 3.3).

Expected yield in Citrus **[E]**: 94 of 95 good L1 consensi had a 3'-intact copy (median 11, max 36); 73 had at least one full-length copy but only 36 had three or more. **For about 60% of L1 families the 5' end must be called from one or two copies**, so single-copy TSD evidence matters. TSD support at the 5' end was 38% for truncated copies >=90% identical (null 1.3%), 25% for full-length and 12% for copies under 85% (null 0%). Only 29% of full-length TSDs began within 3 bp of the library consensus start, against 59% for young truncated copies. Many library 5' ends therefore seem off by a few bases.

RNase H trap **[E]**: plant L1 archaeal RNase H cross-hits the REXdb Ogre/Retand `Ty3-aRH` profiles at E<1e-5. All 230 consensi with an RNase H hit had LINE-RH as the best match, so keep only the best hit per region and never call Ty3 on aRH alone. In 54 of 320 consensi RNase H was the *only* LINE domain, which makes it a good marker for truncated 3' ends.

Strand trap **[E]**: 21 of 282 oriented library LINE consensi are antisense. Always orient by domain, then tail.

## 7. Failure modes to test

| Failure | Guard |
|---|---|
| Parts of larger repeats called SINE | permuted-TSD null; depth outside must drop |
| Satellites and rDNA (perfect "TSD" from array periodicity) | null about equal to real; TSD k>22; tandem filter |
| 5S/7SL/tRNA genes and pseudogenes | near-identical to ncRNA over the full length, no body or tail |
| SINE inside a chimeric LTR/hAT/LINE consensus | run SINE discovery first, mask, then build other consensi |
| Processed pseudogenes (same tail, TSD and motif) | gene/protein homology; low copy number |
| 3'-sharing families merged | cluster on whole length; head must match |
| Dimeric SINEs split or halved | allow two A/B box sets; 240 bp and above |
| AT-rich low complexity | motif and complexity filter on the TSD |
| Poly(A) required for RTE, CR1, L2, R2 | per-clade tail and TSD model |
| PLE pseudo-LTRs called LTR | Penelope-RT check inside candidate LTR pairs |

## 8. Local experiment methods and limits [E]

- Data: *C. maxima* HZYT v1; TAIR *Arabidopsis* nuclear chromosomes; bundaberg 14Q044 hap1 with its existing RepeatMasker output; library v1. blastn/dc-megablast, hmmsearch, mafft and nhmmer from the `repeats` env. No environment was modified.
- TSD test: exact or 1-mismatch direct repeat of 8-22 bp (25 for LINEs), ends matching, scored length - 4 x mismatches, best over small offsets (5' end within 15 bp, 3' end within the tail). "Real" means score >=12. The null shuffles 3' flanks among copies of the same family.
- L1 loci: 95 consensi with RT + EN + poly(A). dc-megablast at >=70% identity misses old copies, so the truncation figures describe young elements.
- The SINE-Finder comparison is a reimplementation of its rules, not a run of the program.
- One accession and one family of plants dominate the evidence. Animal genomes, poly(T) and microsatellite tails, and R1/R2 insertions were **not** tested.
- Working scripts are in the session scratchpad (`.../scratchpad/nonltr/work`) and will not persist.

## 9. Open questions

- Exact lengths and tails for CR1, L2, Jockey, I, Tad and CRE were not verified here.
- Published box and body consensi for CORE, V, Deu, Ceph and the Angio-domain still need to be obtained from supplements.
- The full SINE-Finder, RTclass1 and Smyshlyaev papers were not openly retrievable; those entries rest on abstracts and code.
- F-family relationships (shared 3' bodies) and presence in other Rutaceae were not analysed.

## Appendix A. Citrus SINE consensi (majority consensus, tail trimmed to 12 A)

Provisional: built from up to 40 TSD-bounded copies each; not manually curated.

```
>CitSINE_F0
CCAACAAAGTGTTGGCTCCACTGGCAATGGAGTCCCCTTAAGTGGCTTGACTGGGTTTGCTCCCCAGTTCGAGTCGCAGGGAAGTCGCCTTTGTTGGGAGAACCTGTGCCTCCCGGTTCGAGCGGGGACTTCTAGTCTGGGTTGTGGTACGGGCTTAAAGGTGCCTCCCACAGTTGGGGCCCTCCCCAGGATACCTCGTGATTAATATAAAAAAAAAAAA
>CitSINE_F1
GCCACTCGGCCTAGCCCGAGTGGTCAGAGCTGCTGCCCTCCAACTTGGAGGGCAGCAGTTCGAACCCCCACAAATGCATTGTGGGGGTTTTTCTTTCTTCAATTAATTTGAGTGAAGGCAGTCTTCTTCCTTACCCAAGAGTGAGGAGTAGACATCCCTCGAATATTTGAGAGGGTTAAAATCTGGGCAGAGCTCCATTAGCATTGATGTAAGTTGGTCCCAGTAATAGTCTGATTTGTAAATATCAGTTATATTCTCATGTAATATGAGTTGTAATTTGAGCAATAGTCTCATGTAATAAAAAAAAAAAA
>CitSINE_F3
ACCAATGGGCCTTTGGTCCAATGGGAGAAGCCTTGCACTTACAATGTTGAGTGCAAGGGTTCGAGCCTCCATAAAAGTATTATGGGGGTTATTTTCAGTCCTCCCTCAATTATCAAATAATTGAGTGGAGACAGTCTATCCCTCACGAAATGTGAGTGGAGTAGACACCCCTCGAATATTAGAGAGGGTTTAAAGTATTTGGGCAGCTCTTTCAGTGAGTAAATGTATGAAGGTGGTCCCAATTATATAGTATGATTGTAAATATTAATTGTAATATCTGATGTAATATCAGTAACATTTCTGTATAACAGAATTAAAAAAAAAAAA
>CitSINE_F4
ACCACTTGGGCTTAGCCCAAGTGGCTAGAGCCACTCCCTCACAAATGTGAGGGAAGTGGTTCGAGCCTCCGCAGACGCATTGTAGGGGTTTAATTTAAATTTCCTTCCTTGGAGCCCCAGAGCTTGAGTGAAGGCAGTCTTTCTCCCAGGATGGGAGTTTGACGTCCCTCGAATATTTGAGAGGGTTAAAAATCTGAGCAGTGCCATATCAGCATTAATGTCAACAGGTCTCAGTTATATATATATGATTGTACATATCAGTTATACTCTCATGTAATATGAGTTGTAATTTGAGCAATAGTCTCATGTCATAAAAAAAAAAAA
>CitSINE_F6
ACCAAACGGTTGTGGCTCAGTTGGCGGCGCAGGCTGGGTAAGTGGGAAGAGCTCTCGGGTTCGATCCCCACTAAACACACCATTTGGGAGGGGTAAAGAGCCTTAACTGTGACTACACCCCGAATCCGGATTAGTCGGGGCCCAATGCGGTCGCCGGAAATCGGGTGGTTTAAACCAAAAAAAAAAAA
>CitSINE_F12
GCCCCCAAGGGCGTGGTCGGGTTGGTTGCAGTGCAGCTGTAGCCTCTACCAAAACTCGGGTTCGATTCTTGGGGGTGGTAAGGGGGGTAAAAATTGTATTTGGGCTTGCCCACCCCCTTTCCTTTTAAAAAAAAAAAA
>CitSINE_F28
GCCCCCAAGGGCGTGGTCGGGTTGGTAACAACATCAAGCTTGTAGCAGATGACACCCGGGTTTGAGTCTTGGGGGTAGTAAGGGAAAAAATAAAAAATTATTTGGGCTTTGCCCACCCCCTTACTTTAAAAAAAAAAAA
>CitSINE_F29
AACCAAAGTTGGTTGGTGTGAGTGGTTCGGCACTCTCACTCTTTAAGAGAGGTCAGGGGTTCAAGCCCCGCTCTCGTATGGAGTCACCACTTTGGCCAGCACTTTACCCTTTACGGGCCGACCCGGTGCGAGCGGGGATTAGTCTGAGTTGTGGTACGGACTTAAAAGTGCCTCCCACAATTGGGGTCCACTCAGGACCACCTCGTGGTTCAGACAAAAAAAAAAAA
>CitSINE_F32
GCCAATGGGCTACAAGCCCATTGGTGTGCCCATGCCCTCAACAACCTTGAGGGCATGGGTTCAAGTCCCAGCGCAGGGTCATCGTTGGGACTTATCTCCCTGTATAATGGGAGTTAATTGGCTCCCCATATTGGGGTATGATCGATTTCCCTCTAATAATAGTGAAGGCAAATTTCCCTCCAATTTAGTGAGGATTGATATTCGGGTTGTGCTGTAATAGAATTACTTAGATAAGTCTCGATGGATTTCTGATTGTAAATATCAAGATTGTAATATATAAGTGTATCAAAAAAAAAAAA
>CitSINE_F52
GATATGTCAATGGGCTCGTAGTCCATTGGCAACTCATGCGCCCAATAACTTTGGGCGCATGAGTTCGAGTCCCAGCAATTGTTGGGACTCGACTCCCTTTTGATAGGGGTTTATTTGACTCCCCGCTTTAGGGGTATAATAAATTTCCCTCCAATATTAAGTGAGGGTTGTTGTTCGGGCTGTGCCATACTAGAATTATGAAGGAGAGTCTCGATTGTTTTTGGTTGTAAATATCAGTAGAGTTCTGATTGTAATATATTAATATTTCAAAAAAAAAAAA
>CitSINE_F43
CCATGGCCCTTGGCCCAGTGGCCAGATCCTGTACTCACAACTGTGAGGGCAGCGGTTCGAGCCCCCGCGACGCATGTAGGGGTTTATTTCCTTCCTTAATTATAGTATATAATTAAGTGAAGGCAGTCTTCTCCCTTTCGAAATGTGAGTGGAGTAGACATTCTTCGAATATTTGAGAGGGTAAAATTTGGGCAGTGCTATATAAGAATTAATGTAAATTAGTCTCAGTAATTGTCTGATTGTAAATATCAGTTATAAATCTCATATAATATGAGTTGTAATCTGAGCATTAGTCTCATGTAATTCAAAAAAAAAAAA
>CitSINE_F72
ACCAACGACTGGTTGGTTCAGTTGGCAGCGGGCTGAACCCCTCGGGGGCTTGACTGGGTTTGCTCCCCAGTTCGAGTCTCGGTGGAGTTGCCTACGTTGGGAGGAGAATCACACCCTCTCTCCGAATCCGGAGTAGTCGGGGCCCAATGTGGTCACCGGATGGATGGTTTAGACCAAAAAAAAAAAA
```
