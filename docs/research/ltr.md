# LTR-class elements and relatives: structure, tools, and what a precise detector should do

Evidence tags used throughout
- **[V]** read in the cited paper (abstract or full text)
- **[C]** read in installed or downloaded source code / program help
- **[D]** computed for this report from public or local data (method in section 13)
- **[M]** from memory, not verified here. Treat as a prior, not as a parameter source.

---

## 0. What matters most

1. **Terminal-repeat pairing alone has poor precision.** On rice, six structure-only LTR finders had >96% sensitivity but 28-55% FDR; adding LTR_retriever filtering gave precision 84.9 +/- 7% (EDTA paper, 10.1186/s13059-019-1905-y) [V].
2. **The strongest generic filter is "similarity must stop at the LTR edge".** Real LTR pairs lose homology abruptly at both edges. Most false pairs (tandem repeats, duplicated genes, fragments of other TEs) keep aligning past it. Two solo LTRs are the exception: their edges are genuine, so they need the TSD test in section 11. This filter plus the TSD check removed 54% of the rice candidates that reached it (2,711 of 4,997; 10.1104/pp.17.01310, published version) [V]. (Corrected by fact-check: 42.6% was the 2017 preprint's figure.)
3. **The PBS is a far better signal than existing tools make of it.** In curated rice internal regions, 9 fixed 12-mers with <=2 mismatches at offset 0-9 from the LTR end matched 90.5%, against 0.46% of control positions [D]. It also gives strand and hints at lineage.
4. **PPT is weak alone.** >=9/10 purines in the last 15 bp: 69.5% sensitivity, 6.1% background [D].
5. **A TSD only counts at an anchored position.** At fixed offsets a 5-bp match occurs by chance at ~0.10% (50% GC) to 0.15% (35% GC). In LTRharvest's default +/-60 bp search a 4-bp match is expected ~54-75 times by chance, so the filter is close to a no-op [D, arithmetic].
6. **"Intact" elements are a minority.** Rice: 238 intact, 348 solo LTR, 358 truncated/remnant of 1000 (10.1101/gr.1466204) [V]. Human: ~90% of HERV insertions are solo LTRs (10.1186/s13100-018-0142-3) [V]. Annotation has to be library-driven after structural discovery.
7. **Citrus is unusually rich in endogenous pararetroviruses.** They have no LTR, no integrase and no TSD, but do carry PROT-RT-RH. They must be classified separately from Ty3/Gypsy.

---

## 1. Architecture

```
TSD |5'LTR (U3-R-U5)| 0-8bp |PBS| ... gag - pol ... |PPT| 0-3bp |3'LTR| TSD
     TG .......... CA                                             TG ... CA
```

| Group | Domain order | Extra domains | Terminal repeats | TSD |
|---|---|---|---|---|
| Ty1/Copia | GAG-PROT-**INT-RT-RH** [V1] | SIRE: 3' eORF (74% of elements) [V1] | LTR | 4-6, mostly 5 (plants) [V1] |
| Ty3/Gypsy | GAG-PROT-**RT-RH-INT** [V1] | CHD, CHDCR, aRH, eORF | LTR | 4-6, mostly 5 (plants) [V1] |
| Bel-Pao | same arrangement as Gypsy; few have env [V2] | | LTR 0.2-1.2 kb; element 4.2-10 kb [V2] | 4-6 [M] |
| Retrovirus/ERV | GAG-PROT-RT-RH-INT-ENV [M order] | ENV, some dUTPase [M] | LTR | 4: spumavirus, most gammaretroviruses; 5: lentiviruses (and gammaretrovirus Rev-A); 6: ASLV, HTLV-1, MMTV, HERV-K [V3] |
| DIRS-like | GAG, RT-RH, (MT), **YR**; no INT, no PROT [V4,V5] | methyltransferase | inverted terminal repeats + internal complementary region | **none** [V4] |
| Ngaro / PAT-like | GAG, RT-RH, YR (Ngaro may add SGNH hydrolase) [V5] | | split direct repeats A1 ... B1-A2-B2 | none [V4] |
| VIPER / TATE | GAG-like, YR, RT-RH; kinetoplastids only [V5,V6] | | split direct repeats, *T. cruzi* A=173 bp, B=219 bp [V6] | none expected |
| Caulimoviridae EVE | MP-CP-**PROT-RT-RH**; 7.1-9.8 kb [V7] | | **no LTR, no INT** [V7]; tandem/rearranged copies | none expected |

[V1] Neumann 2019 10.1186/s13100-018-0144-1. [V2] 10.1186/1471-2148-11-154. [V3] 10.1186/s12977-015-0167-3. [V4] abstracts of 10.1159/000084991 and 10.1128/microbiolspec.mdna3-0036-2014. [V5] 10.1093/g3journal/jkab391. [V6] 10.1186/s13100-019-0175-2. [V7] 10.3390/biom13071069.

Notes
- **aRH** is unique to Tat. Its position separates subclades: PROT-aRH-RT (TatI, TatII), RH-aRH-INT (Ogre, Retand), after INT (TatIII) [V1].
- **Chromodomains** (either type) occur in 94% of chromoviruses and in no other group. **CHDCR** is CRM-specific, but only 60% of CRM have it (18% have CHD, 22% neither) [V1].
- Bianca and Ogre have two ORFs separated by about 172 and 274 bp on average [V1].
- Observed "extra" ORFs are heterogeneous: 19 groups within SIRE alone. Do not use them as a required feature.
- GAG and PROT are the least conserved domains. RT, RH and INT are the reliable anchors [V1].

Installed HMM profile names (TEsorter `database/`) [C]
- `REXdb_protein_database_viridiplantae_v4.0.hmm`: 235 profiles, lineage-level, including `pararetrovirus:PARA-PROT/RT/RH` and `DIRS:DIRS-YR/RT/RH`.
- `REXdb_protein_database_metazoa_v3.1.hmm`: 45 profiles, including `Bel-Pao:BEL-*`, `Retrovirus:*`, `DIRS:*`.
- Match lengths (aa), useful for coverage thresholds: Ty1-RT ~257, Ty3-RT ~173, Ty1-INT ~200, Ty3-INT ~305-318, RH ~126-153, GAG ~90 (Ty1) / ~125 (Ty3), PROT ~70-80, CHD ~75, CHDCR 57, aRH ~121.

---

## 2. Sizes

### 2.1 Published
- 13,566 plant elements: 4.4-24.1 kb; LTRs up to ~5 kb each in large non-chromoviruses [V1].
- 50 plant genomes, means (10.1104/pp.17.01310 Table II) [V]:

| | n | LTR | internal | total |
|---|---|---|---|---|
| Copia TGCA | 14,854 | 911 | 5,765 | 7,588 |
| Gypsy TGCA | 42,667 | 1,288 | 7,352 | 9,928 |
| Unknown TGCA | 25,847 | 1,184 | 4,656 | 7,025 |
| Copia non-TGCA | 255 | **272** | 4,435 | 4,979 |
| Gypsy non-TGCA | 34 | 1,115 | 5,044 | 7,273 |

- Repbase, six plants (10.1186/s12864-019-5796-9) [V]: LTR min 97, max 6,119; element min 402, max 22,029.
- Retand (young): LTR 315-1,194 (mean 635); internal 7,380-12,869 (10.1186/s13100-025-00354-z) [V].
- Barley LARD: LTR ~4.4 kb, internal ~3.5 kb (10.1534/genetics.166.3.1437) [V].
- Copia lineage extremes: Ale 4.4-5.5 kb; Maximus/SIRE 8.7-14.4 kb (10.1101/gr.6214107) [V].

### 2.2 Lineage constraints used by DANTE_LTR
`databases/lineage_domain_order.csv` in github.com/kavonrtep/dante_ltr [C]. `ltr_min` is its short-LTR reference value (the code accepts >=80% of it). Offsets are how far to search from the outermost domain. Mean columns are maize results from the DANTE_LTR paper, Table 1 (10.1093/nargab/lqae113) [V].

| Lineage | 5' offset | 3' offset | domain span | ltr_min | maize mean element | maize mean LTR |
|---|---|---|---|---|---|---|
| Ale | 2000 | 2000 | 5700 | 123 | 5363 | 141 |
| Alesia | 2000 | 3000 | 5400 | 273 | | |
| Angela | 6000 | 3000 | 5500 | 1074 | 7804 | 1274 |
| Bianca | 3500 | 3000 | 6000 | 132 | 7777 | 198 |
| Ikeros | 6500 | 3000 | 6100 | 359 | 7199 | 559 |
| Ivana | 3500 | 2000 | 5000 | 190 | 5829 | 393 |
| SIRE | 7000 | 8500 | 6900 | 522 | 9198 | 1233 |
| TAR | 4000 | 3000 | 7900 | 320 | 6380 | 928 |
| Tork | 3000 | 2000 | 5900 | 277 | 4734 | 296 |
| CRM | 6000 | 3500 | 8500 | 312 | 6858 | 569 |
| Galadriel | 3000 | 3000 | 6100 | 405 | | |
| Reina | 3000 | 7000 | 6700 | 228 | 5302 | 379 |
| Tekay (=Del) | 9000 | 11000 | 8000 | 298 | 10331 | 1955 |
| Athila | 5500 | 10500 | 7100 | 281 | 11313 (n=1) | 1441 |
| Ogre | 12000 | 14000 | 10000 | 667 | 9269 | 687 |
| Retand | 6000 | 12000 | 8700 | 419 | 11992 | 632 |

The 3' offset is much larger than the 5' for Athila, Retand and Tekay, so a symmetric search window would miss 3' LTRs.

### 2.3 Citrus [D]
Consensus entries from the local Citrus library with a detectable terminal direct repeat (571 of the 1,138 entries that were scanned). Library class names follow GyDB: retrofit ~ Ale, oryco ~ Ivana, del ~ Tekay, tat ~ Tat/Retand/Ogre.

| Class | n | LTR 5/50/95% | element 5/50/95% | dominant PBS |
|---|---|---|---|---|
| retrofit (Ale) | 191 | 198/294/384 | 4753/5117/5448 | iMet (178/191) |
| tork | 93 | 376/639/1632 | 4886/5427/9091 | iMet (79) |
| sire | 75 | 331/1289/1501 | 5620/7058/10684 | iMet (65) |
| oryco (Ivana) | 11 | 214/297/375 | 4530/4629/5485 | iMet (10) |
| athila | 68 | 455/1347/1630 | 6267/11243/12996 | **Asp** (38), none (28) |
| tat | 52 | 98/730/967 | 7801/10806/12929 | **Lys** (41) |
| reina | 47 | 247/379/487 | 1755/5058/5594 | iMet (29), **Thr** (12) |
| crm | 14 | 264/689/1045 | 1982/5810/7183 | iMet (13) |
| del (Tekay) | 8 | 843/2097/2651 | 7925/9456/10037 | iMet (5) |
| galadriel | 4 | 408/498/542 | 3079/5817/5828 | iMet (4) |

**Fact-check correction:** the scan behind this table stopped early. It covered *C. medica*, *C. micrantha* and part of *C. reticulata* only, and 39 of its 1,138 entries were MITE/RXX. The full library has 1,577 LTR-class entries, of which 803 (51%) have a detectable terminal repeat. Full-library terminal-repeat counts (with repeat / total) are: retrofit 258/379, tork 122/302, athila 101/216, sire 100/191, tat 83/168, reina 69/118, oryco 23/47, crm 18/50, del 13/48, galadriel 8/24. Median LTR lengths stay close to the table for the large classes, but treat the `n`, percentile and PBS counts as a subsample.

About half the entries have no terminal repeat: the library is itself partly fragmentary. **Do not treat it as boundary-accurate truth.** The library also has 160 `EVE` entries.

### 2.4 Rice curated library (EDTA rice7.0.1) [D]
LTR length 5/25/50/75/95%: Copia (n=169) 124/196/285/447/1523; Gypsy (n=263) 308/361/575/1878/5277, max 6,144; TRIM (n=19) 115/202/250/281/360.

---

## 3. Terminal motifs

**Canonical TG..CA.** In rice about 99% of recognised elements have TG..CA with 5-bp TSD, and <1% have non-canonical motifs with 5-bp TSD [V, 10.1104/pp.17.01310, published version; the preprint said "up to 99%" and <0.1%]. That is per copy. **Per family the non-canonical share is higher.** In the curated rice library [D]:

| | TG..CA | TG..TA | TA..CA | TG..GA | TG..CT | other |
|---|---|---|---|---|---|---|
| Copia (169) | 85% | 13 | 6 | 3 | 2 | 1 |
| Gypsy (263) | 98% | 3 | 1 | | | 1 |

**Non-canonical motif list**
- LTR_retriever defaults, in its 5'(2)+3'(2) notation: `TCCA TGCT TACA TACT TGGA TATA TGTA`, then `TGCA` [C]. So TGCT means TG..CT and TCCA means TC..CA.
- 870 (text) / 872 (Table II) high-confidence elements in 42 of 50 genomes; 89% of the classifiable ones are Copia [V]. The per-motif frequencies are in its Supplemental Table S2, which I could not retrieve.
- Named examples: Tos17 TG..GA; AtRE1 TA..TA; TARE1 TA..CA; soybean Gypsy TG..CT [V].
- **TG..TT** and **AA..CA** occur in Rosaceae: 91 intact elements in 8 families, TSD 5, LTR ~180 bp for TGTT1 (Copia/Ale) (10.1186/s13100-017-0098-8) [V]. **Neither motif is in the LTR_retriever list.** AA..CA also breaks the "first base is always T" rule stated in that paper.
- Precision warning: dropping the motif constraint in LTRharvest gives 2-4x more candidates, and 99% of the extra ones were false in rice [V].
- LTR_retriever's non-canonical module, on lotus: sensitivity 75.6%, precision 87.8% [V, published version; the preprint had 74.7% and 81.6%].

**Extended terminal signal** in rice curated LTRs [D]
- First 4 nt: TGTT 213, TGTC 132, TGTA 47, TGAT 25, TGTG 20 (of ~455).
- Last 4 nt: AACA 150, GACA 144, TACA 42, CACA 37, TTCA 26, ATCA 23.
- Terminal inverted repeat length over 425 TG..CA LTRs: 2 bp 9%, 3 bp 35%, 4 bp 17%, 5 bp 21%, >=6 bp 18%. So 91% extend to >=3 bp (random expectation ~25-27%): a cheap extra term.

---

## 4. TSD

- Plants (13,566 elements): 5 bp 93.4%, 4 bp 6.2%, 6 bp 0.4%. 1008 of 1024 possible 5-mers were seen, so there is no useful sequence preference [V1]. Selection bias: those elements were required to have a TSD.
- Maize, 43,226 intact elements: only 108 with 3-bp and 483 with 4-bp TSD [V, 10.1104/pp.17.01310].
- Sugar beet non-autonomous elements: 1,352 of 1,581 full-length copies keep a TSD (allowing 1 mismatch) (10.1186/s13100-026-00416-w) [V].
- Missing TSD does not mean false. Inter-element recombination yields intact-looking elements with mismatched flanks: rice 14 of 252 intact and 42 of 390 solo LTRs [V, 10.1101/gr.1466204].

**Chance rates** [D, arithmetic; independent bases]

| GC | per-base match | 4 bp | 5 bp | 6 bp | 5 bp with <=1 mm |
|---|---|---|---|---|---|
| 0.35 | 0.273 | 0.55% | 0.15% | 0.04% | 2.2% |
| 0.50 | 0.250 | 0.39% | 0.10% | 0.02% | 1.6% |

Expected chance 4-mer matches between two search windows: vic=60 gives 54-75; vic=10 gives 1.1-1.6. Only the TSD length and offset fixed by the terminal motif make it informative.

---

## 5. PBS

**tRNA usage**
- 13,566 plant elements: Met 39%, Arg 10%, Lys 9%, Asp 6%, Asn 2%; partial match (<=2 differences) 11%; half-tRNA ~2%; self-priming 12%; none 6% [V1].
- All Copia lineages that use full tRNAs, and most chromoviruses, use Met. **Non-chromoviruses never use Met**; they use Ala, Arg, Asp, Lys, Trp [V1]. My Citrus figures agree (athila Asp, tat Lys).
- Half-tRNA: Osser, Bryco, Gymco-II (Met); Bianca (Ile). Self-priming: Tcn1 and TAR [V1]. These will fail a normal PBS test, so a missing PBS must not reject.

**Sequences.** All PBS start with TGG (complement of the tRNA CCA tail). Observed 12-mers [D]:

| 12-mer | tRNA | rice INT | Citrus |
|---|---|---|---|
| `TGGTATCAGAGC` | iMet | 228 | 242 |
| `TGGTATCAGATT` | Met | 15 | |
| `TGGCGCCGTCTG` | Lys | | 36 |
| `TGGCGCCGTCCG` | Lys | 4 | |
| `TGGCGCCGTTGC` | Asp | | 25 |
| `TGGCGCGCCAGG` | Arg | 12 | |
| `TGGCGACTCCGC` | Arg | 5 | |
| `TGGTGCTTTCAT` | Thr | | 9 |
| `TGGCACGCCCAG` | Arg | 4 | |

**Position from LTR end** [D]
- Rice Copia: offset 0 (64) or 2 (55) dominate. Rice Gypsy: 3 (73), 2 (39), 4 (21), 1 (15), 5 (9).
- Citrus, canonical ends only (n=326): 2 (35%), 0 (24%), 3 (21%), 6 (7%), 1 (6%). Athila centres on 6; tat on 3.
- LTRdigest default allows offset 0-5 [C], which would lose a good share of Athila.

**Discrimination** [D]. The 9 k-mers above, offsets 0-9, tested on 400 rice INT regions vs 18,431 interior control windows:

| mismatches | sensitivity | background |
|---|---|---|
| 0 | 66.2% | 0.00% |
| <=1 | 86.0% | 0.03% |
| **<=2** | **90.5%** | **0.46%** |
| <=3 | 92.5% | 3.70% |

Citrus with <=2 mismatches: 89%. Caveats: the k-mers were chosen from these same libraries, so this is optimistic; some rice strands were assigned using PBS/PPT evidence; and it is plants only. For animals, build the k-mers from tRNA 3' ends [M: Lys, Pro, His, Phe, Leu, Arg, Trp are used by retroviruses and Drosophila elements].

Using every tRNA in a large database is worse: 9,095 distinct 12-mers gave 75-80% sensitivity at 1.3-1.8% background with exact matching over 16 offsets.

---

## 6. PPT

- Position: directly upstream of the 3' LTR. In rice INT ends [D], purine share is >=79% at positions -13 to -3 in Gypsy and >=85% at -9 to -2 in Copia. The last 1-2 bases before TG are not purine-biased.
- Typical ends: `TGAGGGGGAG`, `AGGGGGAGAT`, `GGGGGAGATT` (Copia); `GGGGGGCATG`, `AAGGGGAGGA` (Gypsy). Core `RRGGGGGR`; G-rich in the middle.
- An upstream pyrimidine tract (U-box) is modelled by LTRdigest (length 3-30) [C].

| Test (last 15-25 bp) | sensitivity | background |
|---|---|---|
| >=8/10 purines, last 15 bp | 85.5% | 17.3% |
| >=9/10 | 69.5% | 6.1% |
| 10/10 | 37.5% | 1.2% |
| run >=9, last 20 bp (Copia / Gypsy) | 56 / 51% | 3 / 2% |

Use a position weight matrix as a log-odds term, never as a hard filter. In sugar beet the PPT showed no family specificity and automated calls were "often unspecific" [V].

---

## 7. Non-autonomous and degraded forms

| Form | Definition and size | Detection consequence |
|---|---|---|
| **TRIM** | <1 kb classically; 289 plant subfamilies, mean 685 bp, 77.9% <1 kb, 68.1% of LTRs <250 bp; smallest 233 bp with 52-bp LTRs (10.1186/s13059-015-0867-y) [V] | below default minimum distance (1000) and LTR length (100) of all major tools |
| **SMART** | grass TRIM family, 292 bp [V] | same |
| **Cassandra** | 565-860 bp, LTR 240-350, contains 5S rRNA-like promoter, iMet PBS, ~13 nt PPT, 5-bp TSD (10.1073/pnas.0709698105) [V] | 5S arrays look like it, and it looks like 5S |
| **LARD** | LTR ~4.4 kb, internal ~3.5 kb, no ORFs; barley ~1,300 full-length vs 11,600 solo [V] | no domains; needs copy-number + edge evidence |
| **TR-GAG / partial** | sugar beet: 43 of 115 non-autonomous families keep domain remnants, 28 of these only GAG/PROT [V] | partial domains are normal |
| **Tandem (TA)** | LTR-INT-LTR-INT-LTR; 129 of 289 TRIM subfamilies [V]; sugar beet 97 copies in 38 families, up to 21 LTRs, 73 with TSD [V] | naive pairing reports nested/overlapping pairs |
| **Solo LTR** | see below | |

**How far current tools miss them** (sugar beet, manually curated, 115 families): default LTR_FINDER recovered 86. EDTA recovered 97, but labelled them "LTR/unknown". Overall lengths ranged from 291 bp to 12.3 kb [V, 10.1186/s13100-026-00416-w]. TRIM criteria that worked by manual curation: LTR 30-500 bp, distance 30-2,000 bp, element <1.5 kb, **>=2 full copies, or 1 full copy plus 1 solo LTR, each with a different TSD**, and no retrotransposon protein [V, 10.1186/s13059-015-0867-y].

**Solo : intact ratios** [V]

| Genome | Solo : intact | Source |
|---|---|---|
| Arabidopsis | 101 : 87 (~1:1); truncated 98 of 291 | 10.1101/gr.132102 |
| Rice | 348 : 238 (~1.5:1) | 10.1101/gr.1466204 |
| Maize | 1 : 6.8 | 10.1104/pp.108.127910 (citing Vitte & Bennetzen 2006) |
| Soybean | 1 : 8.0 | same |
| Medicago / Lotus | 1 : 1.8 / 1 : 5.7 | same |
| Human ERV | ~90% of insertions solo | 10.1186/s13100-018-0142-3 |
| Barley LARD | ~9 : 1 | 10.1534/genetics.166.3.1437 |

These vary several-fold between studies because "intact" is defined differently. Per-family ratios in sugar beet ran from 0.01 to 111.

**Truncation pattern** (Arabidopsis) [V]: both LTRs recognisable but trimmed 8.3%; 5' LTR + internal lost 16.5%; 3' LTR + internal lost 8.9%. Deletion breakpoints often sit at 2-13 bp repeats (illegitimate recombination).

**Nesting.** About 8% of rice and 67.7% of maize LTR-RT internal regions contained other LTR elements [V, 10.1104/pp.17.01310]. In Look4LTRs the *recently nested same-family* case covered <=0.53% of genomes (10.1186/s13100-024-00317-w) [V]. Different-family nesting is the main case.

---

## 8. Age and decay

- K = divergence between LTRs; T = K / 2u. Common u = 1.3e-8 /site/yr for grass LTR-RTs [C: LTR_retriever default].
- LTR_retriever v4.8+ uses K2P, counting SNPs only and ignoring indels [C]. Simulation: K2P beats p-distance; JC69 matches K2P only when Ti/Tv = 1 (10.1038/s41467-026-78884-0) [V].
- LTRpred's default is written `1.3 * 1e-07` in its R source [C], ten times the usual value. Do not copy it.
- >98% of intact rice elements inserted within 2.5 My [V, published version; the preprint said >99% within 4 My]. 2.5 My at that rate is K ~ 0.065, about 94% identity. The authors consider insertions up to ~4 My (89.6% LTR identity) structurally detectable.
- Half-life of complete copia: rice ~790 ky, Arabidopsis ~470 ky (~407 ky with the same rate) (10.1101/gr.6214107) [V]. All LTR-RT sequence in rice: <6 My, probably 2-4 My (10.1101/gr.1466204) [V].
- **Citrus**: reported "half-life" median 6.92 My, range 4.20 (*C. hindsii*) to 9.51 (*Aegle*); *C. sinensis* 5.76, *C. clementina* 5.59; bursts 0.99-11.86 My (10.3390/plants13172462) [V]. The absolute scale depends on the rate used. If it holds, Citrus has more old elements than rice, so an 85% LTR identity floor costs more there.

---

## 9. Endogenous pararetroviruses (Caulimoviridae, "EVE")

- Genome 7.1-9.8 kb. Constant proteins: MP, CP, and PROT-RT-RH. **No integrase and no LTRs** (10.3390/biom13071069) [V].
- Florendovirus: 7.2-8.5 kb; ORF1 205-216 kDa with MP-CP-AP-RT-RH; ORF2 45-58 kDa, lineage-specific; often **bipartite** (component A lacks CP/MP, component B lacks RT) (10.1038/ncomms6269) [V].
- **Citrus**: highest density of caulimovirid RT among 62 seed plants, ***C. sinensis* 2.3 per Mb** vs a mean of 0.2 [V, review]. Florendovirus alone is >0.5% of *C. clementina* [V]. A petuvirus-like EVE from Carrizo citrange is a separate lineage from florendovirus [V].
- Insertion context: enriched next to (TA)n repeats, 14% of loci in grape up to 51% in rice [V].
- Structure: often head-to-tail tandem, rearranged, or inverted [V].

**Failure mode.** Tandem or partial-tandem copies create a long direct repeat around PROT-RT-RH. That looks like an LTR pair with "Gypsy-like" domains. Distinguish by:
1. RT and RH best hit is `PARA-*`, and MP/CP present;
2. no INT within the element;
3. repeat edges lack TG..CA and TSD;
4. homology continues past the "LTR" (it is a permuted full genome).
The conventional origin of the viral genome is the tRNA-Met site, so **an iMet PBS can be present** in a pararetrovirus. PBS alone does not exclude EVE.

LTR_retriever turns any candidate TEsorter calls `pararetrovirus` into "notLTR" -> false [C]. That is right for LTR purity, but the sequence is then lost. Route it to an EVE class.

---

## 10. How existing tools work

### 10.1 Candidate generation

| Tool | Seeding | Key defaults | Extension / edges |
|---|---|---|---|
| **LTRharvest** [C, 10.1186/1471-2105-9-18] | maximal exact repeats from an enhanced suffix array (5n bytes) | seed 30, LTR 100-1000, start distance 1000-15000, similar 85, TSD 4-20, vic 60, motif off, overlaps best | X-drop 5; +2/-2/-3/-3 |
| tuned for plants [C] | | seed 20, LTR 100-7000, TSD 4-6, motif TGCA with 1 mm, vic 10 | |
| **LTR_FINDER** 1.07 [C, 10.1093/nar/gkm286] | exact match pairs >=20 (suffix array) | LTR 100-3500, D 1000-20000, join gap 50, join 0.70, split 0.90, score >=6/11, tRNA match >=14, sharpness 0.4/0.4 | global alignment between seeds, Smith-Waterman at ends |
| tuned [C] | | `-D 15000 -d 1000 -L 7000 -l 100 -p 20 -C -M 0.85` | |
| **LTR_STRUC** (10.1093/bioinformatics/btf878) | abstract only; algorithm details not verified | not adjustable [V via LTRharvest paper] | |
| **LtrDetector** (10.1186/s12864-019-5796-9) [V] | per-base distance to nearest copy of its 13-mer; plateaus | min seed 10, max gap 200, LTR 100-6000, element 400-22000, id 85 | Smith-Waterman in 1.5xL windows |
| **Look4LTRs** (10.1186/s13100-024-00317-w) [V] | separate forward and backward 13-mer distances, 400-27000 bp | stretch >=16, gap/height margin 75, LTR 200-7000 | graph matching; Red repeat scores; TSD within 20 bp |
| **Inpactor2** (10.1093/bib/bbac511) [V] | CNN on 50-kb windows, then LTR_FINDER | element 2000-28000, TGCA and TSD on, NMS IoU 0.6 | 1-6-mer NN filter and lineage classifier |
| **LTRpred** [C] | LTRharvest + LTRdigest wrapper | LTR 100-3500, start distance **4000**-25000, similar 70, TSD 4-20, vic 60 | ORF, Dfam and copy-number post-filters |
| **DANTE_LTR** (10.1093/nargab/lqae113) [V,C] | **domains first**, then lineage-sized flanks | blastn word 7 on TRF-masked flanks, LTR >=80% of lineage minimum, TG..CA required in code | nearest repeat to the domains; TSD 4-8 exact, or >=5 with 1 mm; PBS CCA-anchored >=10 bp within ~5 bp |

LTR_FINDER details from source [C]
- Sharpness at an edge = |match fraction in 70 columns inside - match fraction in 70 columns outside|. It is the ancestor of LTR_retriever's flank test, and the only built-in edge test among the early tools.
- PBS and PPT are searched up to **100 bp** from the LTR. PPT = the 15-bp window with most purines, accepted at >=11/15 (`PPT ppt(PPT_window, 4)`). On rice ends that rule finds 74-76% in the last 25 bp, but also hits 11% (Copia) to 23% (Gypsy) of single interior 25-bp windows [D], and more over a 100-bp search.

Look4LTRs' "**castle problem**": if only the *nearest* k-mer copy in either direction is kept, adjacent same-family elements fragment the signal, because a mutation makes a k-mer jump to a neighbouring element. Keep forward and backward links separately, or keep several candidates per diagonal. It also requires the internal region to be >=33% repetitive, a useful precision idea that penalises single-copy families.

### 10.2 Runtime and recall comparison [V]
Mutated synthetic LTRs, detected / planted: at 10% LTRharvest 74/91, LtrDetector 88/91; at 15% 29/92 vs 74/92; at 20% 8/93 vs 40/93; at 30% both ~0. **A 30-bp exact seed fails beyond ~10% divergence.** Short k-mers with chaining hold to ~15-20%.

Look4LTRs test genomes, F1: maize Look4LTRs 94.0 / LtrDetector 89.8 / LTRharvest 73.6; tomato 90.1 / 91.3 / 92.7; potato 87.5 / 75.0 / 84.1; cacao 86.5 / 86.9 / 81.7. These precision values are probably **inflated**: most predictions were counted as neither TP nor FP (e.g. Arabidopsis 2,381 predictions, 104 TP, 10 FP).

LTR_FINDER needed 10,169 h for wheat on one thread; split into 1-Mb pieces with timeouts, 72 min on 36 threads (10.1186/s13100-019-0193-0). Nested regions blow up seed-pair joining, so **bound the work per region**.

### 10.3 LTR_retriever: exact filter logic (v3.0.5 source) [C]

```
pre   candidate: internal 100..15000 bp, internal/LTR ratio 0.05..50
M1    drop if N >= 10 bp (or >= 80% N), or TRF (2 7 7 80 10 1000 2000) finds a tandem repeat
M2    self-blastn (no dust); use first off-diagonal HSP (up to 8 tried) with
      start <= 100 bp from element start and end <= 100 bp from element end, else FALSE
      re-snap internal edges to the outer dinucleotides within 100 bp
      LTR length difference unexplained by alignment must be <= 15 bp, else FALSE
M3    four 60-bp junction windows = 10 bp LTR + 50 bp outside
        a = upstream of 5'LTR    b = downstream of 5'LTR
        c = upstream of 3'LTR    d = downstream of 3'LTR
      any window with >= 25 N -> FALSE
      blastn(a,c) and blastn(b,d), word 7, evalue 1000
      if merged coverage >= 0.6 and identity >= 60% in EITHER -> FALSE  (homology leaks out)
      the 10 LTR-side bases must agree >= 7/10 at both edges, else "truncated"
      TSD/motif search in 8 bp + motif: priority
        5bp+TGCA > 5bp+known nonTGCA > <5bp+TGCA > 5bp+unknown > <5bp+nonTGCA > >5bp
M4    K2P age
M5    TEsorter + Pfam HMM: TIR, Helitron, LINE, SINE, Maverick, pararetrovirus, mixture -> FALSE
      blastx to transposase / plant proteins: drop if >= 70% covered (hits >= 30 aa)
PASS  motif TGCA with any TSD, or T... motif with 5-bp TSD
M6    truncated: keep longer LTR + INT only where not masked by the passed library
      nested: mask INT with all LTRs (RepeatMasker -div 40 -cutoff 225), drop if > 80% masked;
              cut out any other element >= 95% contained
M7    non-TGCA: first drop candidates whose LTRs are masked >= 60% by the TGCA LTR library
M8    cd-hit-est -c 0.8 -aL 0.9 -aS 0.9
```

Reported yields in rice [V]: M1 removes 4% (maize) to 19% (rice); internal edges are wrong in up to 30% of raw calls, and correcting them recovers 27% more good elements; M3 removes 54% of what reaches it; M5 removes 1-4%; truncated-element recycling adds ~10% sensitivity.

Accuracy, by bp after RepeatMasker with the resulting library [V, 10.1104/pp.17.01310 Table I]:

| Genome | Sens | Spec | Precision |
|---|---|---|---|
| Rice | 94.5 | 96.0 | 87.9 |
| Lotus | 89.4 | 91.3 | 81.2 |
| Maize B73 / Mo17 | 91.1 / 95.7 | 90.6 / 95.7 | 96.6 / 98.7 |
| Arabidopsis | 91.2 | 98.9 | 86.3 |

On rice, optimised LTRharvest input alone: sensitivity 93.0, precision 69.9; after LTR_retriever 91.1 and 89.9.

**Solo LTR caller** (`solo_finder.pl`) [C]: RepeatMasker score >300, length >80, covers 80-120% of the library LTR, an intended >=300 bp distance from internal sequence, and no neighbour hit of the same LTR within 4% divergence among the 4 nearest hits. As written, the internal-distance test needs *both* flank distances to be <300 bp, so on my reading it rarely fires. **It never checks TSDs.** DANTE_LTR's solo caller does: >=80% identity and coverage, then TSD; without a TSD it probes 30 bp on each side for 5'UTR or PPT "junction tags" to detect unannotated full elements [C]. The junction-tag idea is worth adopting.

### 10.4 Weaknesses to improve on
1. Every filter is a hard threshold in a fixed order. Weak evidence of one kind cannot be offset by strong evidence of another.
2. Filters look at one candidate at a time. Evidence from other copies (same edges, different flanks) is never used to accept or reject.
3. LTR_retriever computes PBS/PPT nowhere in its pass logic.
4. The M1 tandem rule discards whole candidates, although Tat/Ogre and Retand internal regions naturally contain tandem arrays [V1].
5. "Either flank aligned -> false" rejects real elements inserted into another copy of the same repeat, or into satellites.
6. TRIMs are excluded by default distance and length limits.

DANTE_LTR vs others (rice, maize) [V]: FDR of intact elements 1.4% and 6.2%. Library-masking sensitivity 75% and 84%, vs EDTA 96% and 85%, and Inpactor2 91% and 94%. EDTA's and Inpactor2's FDR was 2-4x higher. **Domain-first is precise but blind to non-autonomous families, so combine both routes.** Inpactor2's own rice benchmark reports precision 92.7% and F1 91.9%.

---

## 11. False-positive sources and the evidence that kills them

| Source | Why it passes | Decisive test |
|---|---|---|
| Satellite / tandem array | many equal-spaced repeats | many collinear diagonals at multiples of a period; homology leaks past both edges |
| Segmental duplication, tandem gene copies | long direct repeat + unique "internal" | leak past edges; no TG..CA/TSD/PBS; low copy number; host protein domain |
| Two DNA TEs / MITEs, same family | paired repeats, each with own TSD | "LTR" has its own TIR (LtrDetector: first 30 vs reverse-complemented last 30, >15 bp; Look4LTRs adds >85% identity) **and its own flanking TSD**; internal is not repetitive |
| Two SINEs / LINE ends | same | poly-A at the "LTR" end; own TSD each |
| **Two solo LTRs, or LTRs of neighbouring elements** | genuine LTR edges, TG..CA, PBS possible | each LTR has its own TSD: left(1)=right(1) and left(2)=right(2), but left(1) != right(2) |
| Tandem LTR-INT-LTR-INT-LTR | several valid pairs | decompose as one array; do not output all pairs |
| EVE arrays | RT/RH present | section 9 |
| Assembly gaps, collapsed repeats | gap bridges two copies | N content near junctions |

I did not find this internal-edge TSD test in any tool reviewed here, and it is nearly free. For a true element, the 5 bp just inside each LTR (PBS side, PPT side) should *not* mirror the outer flank.

---

## 12. Recommended algorithm

```
A. SEED      Minimiser or 13-15-mer index; for each k-mer keep the K nearest copies in BOTH
             directions within 100 bp .. 30 kb. Mask satellites first, but as soft masks.
             Diagonal-chain hits (|gap| <= 75-200) into direct-repeat pairs.
             Two bands: LTR 80-7000 / distance 1000-30000, and TRIM: LTR 50-500 / distance 100-2000.
             Cap work per 100 kb window; when capped, prefer closest + highest identity pairs.
B. EXTEND    Banded alignment. Fit both edges with a change-point likelihood:
             inside identity ~ p_LTR, outside ~ 0.25. Edge score = LLR over ~50-70 columns.
C. SNAP      Within +/-10 bp of each change point, jointly maximise
             motif + TIR extension + TSD(4,5,6 at the exact offset) + PBS(0-9) + PPT.
             Same offset must be used for both LTR copies.
D. DOMAINS   Six-frame or frameshift-aware HMM of internal regions; also run genome-wide,
             independently, and open lineage-sized flanks (table 2.2) around INT/RT/RH
             clusters to find elements the seed step missed.
E. SCORE     Sum of log-odds (below). Two thresholds: accept alone / accept with family support.
F. FAMILY    Cluster by LTR. Support = other copies that end at the SAME edges with DIFFERENT flanks.
             This is what rescues non-canonical, TRIM and LARD, and rejects duplications
             (whose copies share flanks).
G. CONFLICT  Per region, choose the best non-crossing (nested or disjoint) set by weighted
             interval DP. Excise accepted young inner elements, close the gap, rerun A-E
             on the collapsed sequence; repeat until no change (max ~5 rounds).
H. LIBRARY   Consensus per family from edge-anchored alignments, nested inserts removed.
             Store LTR and INT separately with a boundary map.
I. ANNOTATE  Homology search, then label: intact / truncated-5' / truncated-3' / internal-only /
             solo LTR (>=80% of LTR, own TSD, no junction-tag hit) / tandem / nested.
             EVE and DIRS go through their own, domain-seeded models.
```

**Starting log-odds (bits), log2(sensitivity/background)** [D; retune on labelled data]

| Evidence | present | absent |
|---|---|---|
| PBS <=1 mm (offset 0-9) | +11.5 | -3.4 if none at <=2 mm (about -1.5 when the lineage self-primes: TAR, Bianca, Tcn1) |
| PBS exactly 2 mm | +3.4 | |
| PPT 9-10/10 purines | +3.5 | -1.6 |
| TSD 5 bp exact, anchored | +9 | -1.7 |
| TSD 4 or 6 bp exact, anchored | +3 | |
| TG..CA on the paired LTRs | +8 at a fixed position; much less after snapping over +/-10 bp | about -3 (Copia) to -5 (Gypsy); known non-canonical motif: -2 |
| Homology leaks past an edge | | -6 per edge (suggested) |
| INT+RT+RH in valid order | +12 (suggested) | 0, never negative |
| >=3 copies with same edges, distinct flanks | +10 (suggested) | -1 |

The TSD "present" value uses ~0.7 assumed retention against 0.15% background; the 4/6-bp row is reduced for rarity. The terms marked "suggested" have no measured rate yet. The PBS, PPT and motif terms are correlated with how edges were chosen: score controls with the same maximisation, or the odds will be overstated.

**Parameters worth fixing early**
- LTR length 80-7000 (rice Gypsy max 6,144; Repbase max 6,119); TRIM band down to 50.
- Element length up to 30 kb after nested excision (observed max 24.1 kb).
- LTR identity: search to ~75-80%, not 85%. Demand more evidence as identity falls.
- Seed: k=13 was optimal for two independent tools; avoid 20-30 bp exact seeds.

**Evaluation**
- Report element-level (both edges within a few bp) *and* bp-level metrics. Library-masking benchmarks hide boundary errors and chimeras.
- Hard negatives: shuffled genome; tandem gene clusters; satellite arrays; pairs of MITEs; pairs of solo LTRs.
- For Citrus, the local library is a coverage reference only (section 2.3).

---

## 13. Methods for [D] and open items

- **Rice**: `rice7.0.1.liban.LTR` from github.com/oushujun/EDTA, entries with `evidence=none` removed; LTR and INT are separate records. 400 INT >300 bp. Controls: 30-bp windows every 97 bp inside INT, excluding 60 bp at each end.
- **Citrus**: `/mnt/f/databases/repeats/Citrus_repeatedSequences_library_v1.fasta`, RLC/RLG/RLX-type entries, blastn self-hit reaching within 15 bp of both ends, then snapped to TG/CA. LTR ends snapped within a few bp may be wrong for some entries, so motif percentages from Citrus (64% TG..CA) reflect library edge quality and are **not** used as biology.
- **tRNA 3' ends**: the plant database shipped with DANTE_LTR.
- PBS and PPT rates are for family consensus sequences. Individual old copies will score lower.

Not verified or not obtained
1. Per-motif counts of non-canonical LTRs (LTR_retriever Suppl. Table S2) and Neumann 2019 Additional file 1 (per-element PBS/TSD/length): downloads failed.
2. LTR_STRUC's internal algorithm: only the abstract was available.
3. TSD length for Bel-Pao.
4. LTR length distributions for vertebrate ERVs. From memory ~300-1300 bp [M].
5. Animal and fungal PBS sets and performance. Everything measured here is plant.
6. The Citrus "half-life" uses the authors' rate and definition; I did not re-derive it.
