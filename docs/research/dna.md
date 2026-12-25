# DNA transposons: TIR elements, MITEs, Helitrons, Crypton, Maverick/Polinton

Research note for the de novo repeat annotator. Scope: structure, detection signals, existing tools, and how to *prove* an element boundary.

## 0. How to read this note

Evidence tags used throughout:

| Tag | Meaning |
|---|---|
| **[V]** | Verified: I read the number in the cited paper, or in the cited source file |
| **[M]** | Measured by me for this note, on data named in section 9. Not peer reviewed, small scale, but reproducible |
| **[C]** | Calculated from a stated model |
| **[U]** | From memory, or an inference. Not checked. Do not hard-code without checking |

Source keys:

- **[K]** Kojima 2020, doi:10.1266/ggs.18-00024, Table 5 (Repbase termini and TSDs)
- **[Y]** Yuan & Wessler 2011, doi:10.1073/pnas.1104208108, main text (its Table S1 was not retrievable)
- **[FP]** Feschotte & Pritham 2007, doi:10.1146/annurev.genet.40.110405.090448, Table 1
- **[Dfam]** my measurement over all 5,449 curated Class II families from the Dfam API (dfam.org/api/families)
- **[Rice] / [Maize]** my measurement over the curated libraries bundled with EDTA (`rice7.0.1.liban`, `maizeTE11082026`)
- **[RM]** curator notes in the locally installed RepeatMasker file `Libraries/RMRBMeta.embl`
- **[TL]** TIR-Learner v3 source, `app/check_TIR_TSD.py`, commit 7e3499c

### Main conclusions

1. **Structure alone cannot work.** In 300 Mb of random sequence at 65% AT, a 10 bp TIR with at most 1 mismatch, plus a legal TSD, within 750 bp, is expected about 2x10^5 times [C]. MITE-Hunter really did get 629,698 raw candidates in rice and kept 700 [V].
2. **A permutation test on TSDs is the strongest single proof available.** Compare left/right TSD agreement *within* a copy with agreement *between* copies. On a Citrus haplotype this gave null scores of at most 7.2 nats over 204 families, against 98 families at 16 nats or more (5 of them satellites, a failure mode covered in 6.2), and it returned 5 bp for LTR elements, which were a blind positive control [M].
3. **The same test fixes boundaries.** 84 of the 93 non-satellite families with a significant TSD had at least one library end off by 1 bp or more [M].
4. **Homology drop-off alone is biased outward** unless the background is taken from the local flank and a per-base penalty is added. Without those it placed only 21% of ends within 1 bp of the TSD-supported edge. With them, 82% [M].
5. **Helitrons need a different proof**, because they make no TSD. The best published HelitronScanner sequence-level precision I found was 0.030, and rice was 0.007 [V].
6. **Use each superfamily's own model.** Several common filters (TIR required, AT below 70%, at least 3 copies, TC...CTRR) each discard whole real classes. See section 7.

---

## 1. TIR superfamilies

### 1.1 Master table: TSD and terminal motif

Motif is the 5' end, read inward. The 3' end is its reverse complement. In the measured column, uppercase means at least 70% of families carry that base, lowercase IUPAC means two bases cover at least 80%, and `.` means no preference.

| Superfamily (RepeatMasker class) | TSD length | TSD sequence preference | Motif, literature | Motif, measured |
|---|---|---|---|---|
| **Tc1/Mariner** (DNA/TcMar-*) | 2 [K][Y][FP] | **TA**, exclusively [K] | YR..YR [K]; variable [FP] | See 1.3, strongly subfamily specific |
| **hAT** (DNA/hAT-*) | 8 for most; hAT5 = 5, hAT6 = 6, hATw = 7 [K] | See 1.4 | YA..TR [K]; **YARNG** [FP] | Ac: `yAG.G.TG`; Charlie: `CAG.GGT...CA`; Tip100: `CAGkGsyG`; hAT5: `CAGGGTky` [Dfam] |
| **Mutator / MULE** (DNA/MULE-*) | 8-9 [K]; 9-10 [Y]; 7-10 [FP] | None strong; AT-rich in Citrus [M] | GR..YC [K]; variable [FP] | `Grrw.wwk` [Rice, 268 families]; `GGGAAwAwT.y` [Arabidopsis] |
| **PIF/Harbinger** (DNA/PIF-Harbinger) | 3 [K] | **TWA** (TTA/TAA) [FP][Y]; AWT in some fungi and protists [Y]; wider context `cTNAg` [RM] | RR..YY [K]; GC-rich [FP] | `GGs..yGTTTGG` [Rice]; `Gr....sTTyr` [Maize MITE] |
| - ISL2EU (DNA/PIF-ISL2EU) | 2 [K] | **AT** [Y]; Dfam annotates TA in 2 entries (**conflict**) | RR..YY [K] | No consensus [Dfam, 32] |
| - Spy (DNA/PIF-Spy) | **0** [K] | - | - | `AAAGrrs.wG.k` [Dfam, 17] |
| **CACTA / EnSpm** (DNA/CMC-EnSpm) | 2-4 [K]; 2-3 [Y]; plant = 3 [K] | Weak; animal copies often TA [Dfam] | CAC..GTG [K]; **CMCWR** [FP] | `CACTACwAsArA` and `CACTGGTGGAGA` [Rice]; `CACTGwAAAAAm` [Dfam] |
| - Mirage | 2 [K][Y] | - | CMC [Y] | n=2, `CTCAG...` |
| - Chapaev | 4 [K]; 3-4 [Y] | - | CMC [Y] | `CA.....` n=6 |
| **Transib** (DNA/CMC-Transib) | 5 [K][Y][FP] | **CANTG**, CACTG [Dfam] | CAC..GTG [K]; **CACWATG** [FP] | `CrC..yrs` [Dfam, 33] |
| **PiggyBac** (DNA/PiggyBac) | 4 [K][FP] | **TTAA**; the piggyBacA group uses ATAT [K] | YY..RR [K]; CCYT [FP] | Split by strand and by TSD left in the consensus: `CCCT`, `AGGG`, `TTAA` |
| **P** (DNA/P) | 7-8 [K][FP] | GTNNNNAC in one Dfam entry | CA..TG [K]; CANRG [FP] | `Cm...` [Dfam, 46] |
| **Merlin** (DNA/Merlin) | 8-9 [K][FP] | None known | GG..CC [K]; **GGNRM** [FP] | `GG...mA.T.yr` [Dfam, 33] |
| **Kolobok** (DNA/Kolobok-*) | 4 [K][Y] | **TTAA** | RR..YY [K] | T2: `AGr.....k` [Dfam, 56] |
| **Novosib** (DNA/Novosib) | 8 [K][Y] | - | CA..TG [K] | Too few |
| **Sola1** | 4 [K] | Differs per group [Bao 2009]; TAYA noted once [RM] | ? [K] | None |
| **Sola2** | 4 [K] | - | GRG..CYC [K] | `.r.....T.ym` |
| **Sola3** | 4 [K] | **TTAA** [K] | GAG..CTC [K] | - |
| **Zator** (DNA/Zator) | 3 [K][Bao 2009]; one Dfam entry has 4 (**conflict**) | - | GG..CC [K] | `GGGGCCGTyCAC` [Dfam, 10] |
| **Ginger1** | 4 [K] | - | TGT..ACA [K] | `TGTwrCAsymrA` [Dfam, 3] |
| **Ginger2/TDD** | 4-5 [K] | - | TGT..ACA [K] | - |
| **Academ, lineage X** | 3-4 [K][Kojima 2020b] | - | YR..YR [K] | `TAGTs.rG` [Dfam, 149] |
| **Academ, lineage H** | **9-10** [Kojima 2020b] | - | 5' Y, 3' R [Kojima 2020b] | - |
| **Dada** | 6-7 [K] | Strict target sites; Dada-U6 inserts in U6 snRNA genes [K] | ? ; **no TIR** [K] | - |
| **IS3EU** | 6 [K] | - | TAY..RTA [K] | `TAyGG.r.s` [Dfam, 10] |
| **Zisupton / KDZ** | 8 [K]; one Dfam entry has 7 | - | ? [K] | None |
| **IS481EU / Banshee** | ~4, ~15 or ~25, mixed even within one family (10.3390/biology12030365); 4 or 15 in [FP] | - | TGT [FP] | - |
| **MiM** (MITE inserted in microsatellite) | - | (TA)n, sometimes (CA)n [P-MITE] | Poor TIR, no conserved ends [P-MITE] | - |

Bao 2009 = doi:10.1093/molbev/msp013. Kojima 2020b = doi:10.1186/s13100-020-00211-1. P-MITE = doi:10.1093/nar/gkt1000.

**TSD lengths a detector must support:** 0, 2, 3, 4, 5, 6, 7, 8, 9, 10. Allow 11 as a guard value so that a longer duplication shows up instead of being truncated. IS481EU (~15 and ~25 bp, known from parabasalids) is the exception and falls outside this range.

**Palindromic TSDs extend the apparent TIR.** TA, TTAA and CTCTAGAG are their own reverse complements. A flanking TA or TTAA therefore looks like two or four extra TIR bases. This is why `TTAA` and `TACA/TATT` appear among measured "termini". Trim them with the TSD test, not by TIR extension.

### 1.2 TIR length and element length

Literature columns are from [FP], for potentially complete autonomous elements. Measured columns give 5% / median / 95%.

| Superfamily | TIR bp [FP] | Autonomous kb [FP] | TIR bp, Dfam [M] | TIR bp, plant [M] | Element bp, all curated [M] |
|---|---|---|---|---|---|
| Tc1/Mariner | 17-1100 | 1.2-5.0 | Tigger 13/23/25; Tc1 23/32/395; Mariner 15/30/208; Tc2 22/25/52; Tc4 127/>=400 | Rice MLE 23/27/36 | Tigger 179/533/2419; Tc1 194/1425/2220 |
| hAT | 10-25 | 2.5-5 | Charlie 14/15/72; Ac 9/15/26; Tip100 10/14/27; hAT5 8/12/15 | Rice 10/14/35; Maize 10/14/24 | Rice nonauto 159/592/2476; auto 2815/3806/4786 |
| MULE | 0 to several kb | 1.3-7.4 | 21/69/>=400 | Rice auto 31/**159**/345; nonauto 21/109/242 | Rice auto 3399/5104/15062; nonauto 155/720/1844 |
| PIF/Harbinger | 15-270 | 2.3-5.5 | 14/27/69 | Maize MITE 14/22/67; Rice PILE 10/23/47 | Rice PILE auto 3735/4486/6678; Maize MITE 110/290/539 |
| CACTA | 10-54 | 4.5-15 | 11/14/50 | Rice 12/23/33; Maize 12/28/34; CACTG type 14-22 | Rice auto 893/9581/12737; Maize 4806/8415/11368 |
| PiggyBac | 12-19 | 2.3-6.3 | 11/15/119 | - | 174/803/4606 |
| P | 13-150 | 3-11 | 11/31/50 | - | 544/2631/6432 |
| Merlin | 21-462 | 1.4-3.5 | 21/53/>=400 | - | 201/1167/10527 |
| Transib | 9-60 | 3-4 | 13/41/45 | - | 221/1641/3029 |
| Kolobok-T2 | - | - | 8/14/20 | - | 471/1639/6303 |
| Academ-1 | 8 to >500 [Kojima 2020b] | - | 10/16/343 | - | 817/4617/7049 |
| Sola-1 / Sola-2 | - | - | 25/36/51 ; 17/52/>=400 | - | 289/4627/6267 ; 233/4498/5846 |
| Zator | - | - | 26/27/31 | - | 277/585/3721 |
| IS3EU | - | - | 35/314/>=400 | - | 918/3877/15029 |
| Zisupton | - | - | Only 30% have a TIR | - | 255/5054/10417 |

Notes and limits:

- My TIR search capped at 400 bp, so ">=400" is a floor.
- **A large share of curated families show no detectable TIR** at my threshold (alignment score of at least 7, match +1, mismatch -2, gap -3). The share *with* one was 65% for rice non-autonomous MULE, 44% for rice non-autonomous CACTA, 73% for rice hAT, 73-79% for the main Dfam hAT groups and 96% for Tc2 [M]. Part of this is truncated or misassembled consensus. Part is real: [K] states that the MuDR families Arnold and Vandal lack TIRs.
- Outliers matter. "Teratorn" is a ~180 kb piggyBac element fused to a herpesvirus [K]. Do not set a hard ceiling from the table when transposase evidence exists.

### 1.3 Tc1/Mariner subfamily termini

There is no usable pan-superfamily motif, so score subfamilies separately. All [Dfam] unless noted.

| Subfamily | 5' motif | Note |
|---|---|---|
| Stowaway, and plant MLE | **CTCCCTCCGTYC** | Rice and maize [M]. TIR-Learner uses `CTNNCTCNNT` [TL] |
| Tigger | `CAGk.r..CCyC` | n=591 |
| Tc2 | `CCGTATTTy.Cs` | n=124, 96% with TIR |
| Pogo | `CAGT..A.yCys` | n=41 |
| Tc4 | `CyAAs.Arrrrr` | Long foldback TIRs |
| Tc1 | `yw...`, mostly CAGT / CAGG / TACA / CACT | n=560 |
| Mariner | `yr.krk`, mostly CGAG / TATT / TTGG | n=395 |

### 1.4 hAT TSD preferences

This matters because the TSD can look like conserved flank.

| Group | 8 bp preference | Source |
|---|---|---|
| Charlie | **NTCTAGAN**, extreme CTCTAGAG; also NNCTAGNN | Dfam `target_site_cons`: 22 + 8 + 4 + 2 of 75 annotated families [M] |
| Tip100 | NCCGCGGN; NNYRYRNN; NNTATANN | Dfam, 10 families [M] |
| Blackjack | NCTATARN | Dfam, 1 family |
| Other | "ATNNTNAG bias" | [RM], 1 note |

### 1.5 Transposase detection

Catalytic triads from [FP]: Tc1/mariner DD(30-41)D/E; hAT D(68)D(324)E; P D(83)D(2)E(13)D; MULE DD(~110)E; PIF DD(35-37 or 47-48)E; Merlin DD(36-38)E; Transib DD(206-214)E; Banshee DD(34)E; Maverick DD(33-35)E. [Y] later revised the P and CACTA assignments and found a DDE/D triad in every cut-and-paste superfamily, with Novosib tentative.

Accession names below were checked against InterPro. **Fact-check update:** the mapping is now verified by `hmmsearch --cut_ga` of Pfam 38.0 against RepeatPeps.lib. Every accession below hits its stated superfamily almost exclusively (e.g. PF13843 148/148 PiggyBac, PF12762 68/68 Merlin, PF18758 48/48 Zisupton, PF21787 90/90 P). Exceptions: PF07592 (Zator) has **no** hit at GA, so it is not a usable detector; PF00665 rve hits mostly LTR elements (3,450); PF05970 PIF1 also hits 3 Zisupton.

| Superfamily | Pfam |
|---|---|
| Tc1/Mariner | PF13358 DDE_3, PF03184 DDE_1, PF01359 Transposase_1, PF04236 Transp_Tc5_C |
| hAT | PF05699 Dimer_Tnp_hAT, PF14372 hAT-like_RNase-H |
| MULE | PF10551 MULE, PF03108 DBD_Tnp_Mut, PF00872 Transposase_mut |
| PIF/Harbinger | PF13359 DDE_Tnp_4, PF04827 Plant_tran |
| CACTA | PF02992 Transposase_21, PF13963 Transpos_assoc, PF13960 DUF4218 |
| PiggyBac | PF13843 DDE_Tnp_1_7 |
| P | PF12017 Tnp_P_element, PF21787 and PF21788 (TNP-like) |
| Merlin | PF12762 DDE_Tnp_IS1595 |
| Ginger, Polinton integrase | PF00665 rve. **Also hits LTR retrotransposons** |
| Zisupton/KDZ | PF18758 KDZ |
| Zator | PF07592 (transposase 36), per the Bao 2009 abstract [V] |
| Helitron | PF14214 Helitron_like_N, PF05970 PIF1, PF21530 Pif1_2B_dom |

Pfam does not cleanly cover Sola, Academ, Kolobok, Novosib, Transib, Dada and IS3EU. Better local resources, all inspected:

- **TEsorter** `Yuan_and_Wessler.PNAS.TIR.hmm`: 17 profiles covering Academ, CMC, Ginger, hAT, Kolobok, Merlin, MULE, Novosib, P, PIF_Harbinger, PiggyBac, Sola1, Sola2, Sola3, Tc1_mariner, Transib and Zator. Model length 118-450 aa.
- **TEsorter** `REXdb_..._viridiplantae_v4.0_plus_metazoa_v3.1.hmm`: the same classes, plus Helitron HEL1 and HEL2, and Maverick ATPase, INT, POL and PROT.
- **RepeatMasker** `RepeatPeps.lib`: 18,011 proteins, and the only local source for Dada (34), Zisupton (85), IS3EU (23), Crypton (141 over 9 groups) and Helitron (124-125).
- **HELIANO** `RepHel.hmm`: Rep and Hel models for HLE1 and HLE2, 287-494 aa.

Gap: no local *HMM* exists for Dada, Zisupton, IS3EU or Crypton. Build them from RepeatPeps, after checking licences.

---

## 2. MITEs

| Property | Value | Source |
|---|---|---|
| Length | 100-600 bp | [FP] [V] |
| Working ceiling in tools | 800 bp | MITE-Hunter, detectMITE, MITE Tracker, P-MITE [V] |
| Shortest real curated | ~80 bp; maize Stowaway-class 5%/median = 80/84 bp | [Maize] [M] |
| MITE-Hunter definition | <800 bp and at least 100 full-length copies, or 10-99 copies at >=99% identity | doi:10.1093/nar/gkq862 [V] |
| Hallmarks | High copy number and *length homogeneity* | [FP] [V] |
| Relation to autonomous parent | Often only the TIRs are shared | [FP] [V] |

**Copy numbers (P-MITE, 41 plant genomes) [V].** 3,527 families and more than 2.3 million sequences. Mutator-type is largest at 852,390 elements. The largest single family is DTM_Mad25 in apple, 18,904 copies. Genome totals run from 538 (papaya, one family) and 3,245 (*A. thaliana*) to 179,415 (rice, 373 Mb) and 237,302 (apple).

| Family type | Superfamily | TSD | Terminal signal |
|---|---|---|---|
| Stowaway | Tc1/Mariner | TA | CTCCCTCCGTYC |
| Tourist | PIF/Harbinger | TWA | GG..(y)GTTTGG or GGGCC.. |
| hAT-MITE | hAT | 8 (5-8) | YAGNG, short TIR of 10-17 bp |
| MULE-MITE | Mutator | 9 (8-10) | GR.., longer TIR |
| CACTA-MITE | CACTA | 2-3 | CACTA / CACTG |
| MiM / Micron | Unknown | In (TA)n | None. Boundary proof must come from the microsatellite context |

In rice, MITE-Hunter plus curation found 50 Stowaway, 45 Tourist, 22 Mutator and 15 hAT MITEs and no CACTA MITEs [V].

**Implication.** MITE families usually cannot be linked to a parent by body homology. Classify them by TSD length, TSD sequence and terminal motif. Treat linkage to a parent TIR as supporting evidence only.

---

## 3. Helitrons

### 3.1 Structure

| Feature | Canonical Helitron (HLE1) | Helentron / Helitron2 (HLE2) |
|---|---|---|
| 5' end | **TC** | No TC rule. Subterminal inverted repeat (subTIR) |
| 3' end | **CTRR**, mostly CTAG | subTIR, then a short 3' stem-loop |
| Insertion site | Between **A and T** | Between **T and T** |
| TSD | None | None |
| Hairpin | 16-20 nt palindrome, 10-15 bp before the 3' end (Du 2008; EAHelitron); "approximately 11 bp" (Thomas 2014) | Palindrome of 5-10 bp stem, 8-35 bp from the 3' end |
| subTIR | None | 12-15 bp; 2-4 nt inside the 5' end, 38-60 bp inside the 3' end |
| Protein | Rep (HUH, Y2) + helicase; plants add RPA | Rep/helicase; Helentrons add an AP endonuclease, plus RPA and OTU |
| Examples | Plant Helitrons | DINE-1, HINE |

Sources [V]: Thomas et al. 2014, doi:10.1186/1759-8753-5-18, whose HLE2 numbers are from *Metaseiulus* HINE families. HELIANO, doi:10.1093/nar/gkae679, for T-T and A-T sites. In *Fusarium* HELIANO sets TIR size between 11 and 18 nt.

**Length [V, HELIANO over Repbase].** Range 53-39,893 nt. Autonomous mean 9,666, with 75% under 12,338. Non-autonomous mean 2,049, with 75% under 2,619. Rep to Hel is under 973 nt in 75% (maximum 2,439). Left end to Rep is under 5,275 nt in 75% (maximum 27,501). Hel to right end is under 3,301 nt in 75% (maximum 16,811).

**Ends diverge at different rates.** The 3' end is more conserved than the 5' end (HelitronScanner). HELIANO therefore defines *families by the 3' end* and *subfamilies by the 5' end*, both at 90% identity. Copy this idea: it is the natural data structure for Helitrons.

**Gene capture.** Read-through of the 3' terminus duplicates downstream host sequence [K]. Consequences: Helitron internal sequence may be host gene, 5' ends are variable, and multi-copy genes can masquerade as Helitrons.

### 3.2 Hairpin geometry, measured

Over 2,025 tails from the HelitronScanner training set (100 bp, masked CTRR restored), 289 rice Helitrons and 66 Dfam Helitrons with CTRR [M]:

| Parameter | Training tails | Rice library | Dfam |
|---|---|---|---|
| Stem bp, median (5-95%) | 8 (6-10) | 8 (6-9) | 8 (7-12) |
| Loop nt, median (5-95%) | 3 (2-7) | 3 (2-8) | 3 (2-4) |
| Spacer from stem to CTRR, median (5-95%) | **7** (4-15) | **7** (5-9) | **7** (3-7) |
| G/C pairs in stem, median | 6 | 7 | 5 |
| Share with strong hairpin (score >=11) | 14% | 29% | 59% |
| Same score in shuffled sequence | 1.3% | 0.8% | 0% |

Score = paired bases + G/C pairs - 3 x mismatches. Quantiles are over tails with score >=11.

- GC content by distance from CTRR shows the stem without any folding: positions 7-11 are 0.67-0.99 GC, position 12 is 0.30, and positions 22-24 are 0.80-0.91.
- This agrees with the most widely shared pattern HelitronScanner reports (70.9% of validated maize and 62.9% of validated rice Helitrons, so common but not universal), **`GC.CG.{9}CTRR`** [V].
- The commonest starts after TC are TCTA (1,466 of the training heads), then TATA (742). The set is dominated by a few maize-like families, so do not treat these as species-neutral.
- **The hairpin is evidence, not a requirement.** Most curated rice Helitrons do not reach my strong threshold.

In rice, 90% of curated Helitrons start with TC and 87.5% end in CTRR [M]. In Dfam only 180 of 488 have both signals, even after allowing the A/T flank and either strand [M]. Animal consensuses are often truncated, or are HLE2.

---

## 4. Crypton and Maverick/Polinton

**Crypton** (tyrosine recombinase, no DDE):

| Group | Termini | Notes |
|---|---|---|
| CryptonF | 6 bp terminal direct repeats in most fungal and five oomycete families | YR + GCR1_C domains |
| CryptonS | 5-6 bp terminal direct repeats, majority **TATGG** | Stramenopiles; some carry a C48 peptidase |
| CryptonA | TTA.. [K] | Animals; no terminal repeats found |
| CryptonI | None found | Insects |
| CryptonV | Unknown [K] | Target-site specific |

Sources [V]: Kojima & Jurka 2011, doi:10.1186/1759-8753-2-12, and [K]. There is **no TIR and no TSD** [K]. The direct repeat is one copy at the element end plus one from the target, so exactly one belongs to the element. It is easily mistaken for a 5-6 bp TSD. A structural search is hopeless. Detect by the YR domain, then find edges from multiple copies. Domesticated YR genes such as KCTD1 and ZMYM2 are a known false positive, so require interspersed copies.

**Maverick/Polinton:**

| Property | Value | Source |
|---|---|---|
| Length | 15-25 kb (autonomous); 15-20 kb in *Trichomonas* | [FP] |
| TIR | 150-700 bp | [FP] |
| TSD | 6 in [K] Table 5, **5 in the [K] text**, 5/6 in [FP], 6 in 3 of 3 annotated Dfam entries | Conflict. Accept 5-6, expect 6 |
| Terminus | AG..CT [K]; "simple repeat" [FP]; `AG.r.G..w..T` [Dfam] | A tandem AGT motif has been described |
| Proteins | Protein-primed DNA polymerase B, retroviral-type integrase, protease, ATPase; 4-10 virus-like proteins | [FP][K] |

Detection rule: POL-B and INT within 25 kb, at least one of ATPase or PROT, then search outward up to 30 kb for a TIR of at least 100 bp. Integrase alone must never call it, since rve also hits LTR elements. Only 27% of the 15 curated Dfam Mavericks show a TIR [M], so libraries are often truncated.

---

## 5. Existing tools: how they work and how they fail

### 5.1 TIR and MITE tools

| Tool | Candidate search | Filters | Reported quality |
|---|---|---|---|
| **MITE-Hunter** (doi:10.1093/nar/gkq862) | 2 kb windows, 500 bp overlap; TIR 10 bp, <=1 mm; TSD 2-10, TA only if 2 | See below | FP 8.3% of 700 (rice), 4.4% of 114 (chr12). Missed 15.1% of Repbase non-autonomous, 2.4% of MITEs. ~44 h |
| FINDMITE / MUST (tested there) | String search | - | **FP 85% and 86%** |
| **detectMITE** (doi:10.1038/srep19688) | A,T,C,G mapped to 1,-1,j,-j; 10 nt windows; residual <=2; 50-800 nt; **no indels in TIR** | LZ complexity <0.675 removed; TIR GC <20% removed; CD-HIT 80% id, 99% cov; 50 nt flanks <50% similar; >=3 copies | 4,790 families, 10.8 h in rice; 28% of elements nested |
| **MITE Tracker** (doi:10.1186/s12859-018-2376-y) | BLASTN of a segment (2 x 800) against its reverse complement; TIR >=10; gaps allowed | LCC >=1; GC 15-95%; VSEARCH 0.8; 50 nt flanks, 8 comparisons per pair, including flank against element body; >=3 copies | 17,651 elements, 2,077 families, 2.5 h. FP 4% (detectMITE 16%, MITE-Hunter 8%) |
| **MUSTv2** (doi:10.1515/jib-2017-0029) | TIR 8-50; similarity 0.80; outer TIR edge must match exactly | Clusters must share TIR and TSD signals | FDR 0 on 150 simulated copies only. EDTA found it among the worst in rice |
| **GRF** (`readme.txt`; doi:10.1104/pp.19.00386) | Seed 10, <=1 mm; <=10% unpaired; TSD 2-10; seed distance 30-780 for MITE | CD-HIT 0.90, aL 0.99; 50 nt flank; >=3 copies | Default MITE mode is good. With a 10 kb interior it gave **630 Gb** of raw TIR candidates in rice |
| **IRF** (doi:10.1101/gr.2542904) | k-mer seeds, then alignment | None TE specific | 4.7 Gb raw in rice (EDTA paper). Parameters not checked |
| **TIRvish** (`gt tirvish -help`) | Suffix array; exact seed 20; TIR 100-1000; distance 500-10000; similarity 85; TSD 2-11 within 60 bp; X-drop 5 | Optional pHMM | Defaults miss short TIRs. TIR-Learner uses mintirlen 10, distance 10-5000, similar 80, vic 13. Removing LTRs raised specificity by 27% to 80.5% (EDTA paper) |
| **MGEScan** | - | - | Covers LTR and non-LTR only. I found no TIR or Helitron module |

**MITE-Hunter filter chain [V]**, still the clearest design of its kind:

1. Discard TIRs with a 1-2 nt tandem stretch of >=8 bp, or GC <20%, or >=20% low complexity by DUST. Result: 629,698 candidates.
2. All-against-all BLASTN, keeping only pairs whose similarity stops at the TIR. Result: 38,617.
3. Pick exemplars (>90% length, >=80% identity). Result: 3,887.
4. Align up to 35 homologs with 60 bp flanks. Need more than 3 homologs. Keep if identity inside exceeds both flanks by >0.25. Discard if >50% of homologs share >60% flank identity. Result: 2,253.
5. Consensus, then families. Result: 700 sequences in 446 families.

**TIR-Learner v1-v3 [V, source]:**

- Candidates come from GRF (`-p 20 --min_tr 10 --max_indel 0`, spacer to 5,000) and TIRvish. A CNN reads 200 + 200 bp of the ends and assigns DTA, DTC, DTH, DTM, DTT or NonTIR.
- Then rules: TIR >=10 with <20% mismatch; TSD DTA 8, DTC 2-3, DTH 3 (TTA/TAA), DTM 7-10, DTT TA.
- Motifs: DTA `YARNG`; DTC `CACTR`; DTH `GRSC`; DTM `S`; DTT `CTNNCTCNNT`.
- **No copy-number or flank test exists anywhere in the module.**
- Anything with >=70% AT is dropped, both whole sequence and TIR. That is a serious loss in AT-rich genomes, and MITEs are AT-rich.
- The motif test also accepts the reverse complement of the first bases, which doubles its chance rate.
- Only five superfamilies exist, so a PiggyBac, P or Academ element is discarded or mislabelled.
- The v4 preprint (doi:10.64898/2026.07.21.739826) reports that v3 computed TIR identity wrongly and stopped at 10 bp, so *most TIRvish candidates were wrongly rejected*. About 75% of TIRvish candidates have arms of unequal length. v4 keeps the v2 CNN and is typically 64-128x faster than v3.

**Rice benchmark, EDTA paper (doi:10.1186/s13059-019-1905-y) [V]:**

| Method | Result |
|---|---|
| TIR-Learner | FDR **57.3%**, falling to 30.8% once LTR sequence is removed; 6.38% of its candidates were LTR; sensitivity ~90% |
| MITE-Hunter, MITE Tracker, GRF default | Specificity >=95%, sensitivity 79-84%, precision 64-79% |
| HelitronScanner, raw | FDR **93.7%**; 52 Mb, or 13.9% of the genome; 21% was LTR and 11% TIR |
| EDTA final | FDR 3-36% by class, but **70% for Helitron** |

The curated library is incomplete, so FDR is an upper bound. The authors argue many novel calls may be real.

**EDTA post-filter [V, source]:** `flanking_filter.pl` blasts 30 bp of flank joined to 30 bp of terminus. The call fails if either junction occurs more than `maxct` times at the set identity (90%) and coverage (0.9). `EDTA_raw.pl` uses maxct 20 for TIR and 5 for Helitron. This *junction uniqueness* test is cheap and elegant. If both junctions are repeated, the script rescues the call when the two flanks joined together (60 bp, i.e. an empty site) occur in the genome. That covers insertions into duplicated DNA. Two weaknesses: only one repeated junction gives no rescue, and the limit of 20 copies lets a wrong boundary with few copies through. It also silently drops any candidate whose 30 bp flank is >=85% made of two bases, which hits AT-rich insertion sites.

**HiTE TIR and Helitron modules [V, paper doi:10.1038/s41467-024-49912-8 and source]:**

- Coarse repeats first, then structure only inside them. This cuts the search space, which is the key design lesson.
- TSD lengths tried: 11, 10, 9, 8, 6, 5, 4, 3, 2. **Length 7 is missing.** One mismatch allowed at >=8. Length 4 only TTAA; length 3 only TTA/TAA, or any if CACTA/CACTG ends (plant); length 2 only TA, or CCC..GGG ends (non-plant).
- Up to 100 copies are extended 50 bp and aligned with MAFFT. A column window of 20 inside and 10 outside is scored for majority-base share. Threshold 0.95 for 2 copies, 0.90 for 3-5, 0.70 for 6 or more. Three iterations.
- Boundaries are ranked by 5 bp TIR edit distance, then by the number of copies with a TSD. **One single copy with a TSD is enough** (`tsd_count > 0`), which is weak evidence.
- Helitrons: `ATC` start and `CTAGT/CTAAT/CTGGT/CTGAT` end near the homology edge. HLE2 cannot pass.
- Precision in rice rose from 0.649 to **0.906** through filtering, with sensitivity 0.997 to 0.974. EDTA's TIR filter went from 0.568 to 0.690. *This is the best published evidence that multi-copy edge testing works.*

### 5.2 Helitron tools

| Tool | Method and parameters |
|---|---|
| **HelitronScanner** (doi:10.1073/pnas.1410068111) | 303 head and 575 tail patterns ("LCVs") mined from 50 bp ends. End score = number of patterns matched. Threshold 5 per end, or 10 at the 3' end for distant species. EDTA adds: sum >=12, target AT or TT, prefer the shorter element |
| **EAHelitron** (doi:10.1186/s12859-019-2945-8; source) | Regex: GC-rich stem of 5-7 bp with up to 2 A/T, loop of 1-9 nt containing an A/T, exact reverse complement, 3-12 nt, `CTAGT`; then any TC within 3,000 bp upstream. The start is close to arbitrary |
| **HELIANO** (doi:10.1093/nar/gkae679; source v1.3.1) | Rep + Hel HMMs within 2,500 bp; ends sought within 10 kb; stem 5-15 bp with 1 mismatch, loop 0-7, then 0-15 nt, then CTRR. Ends used as BLAST queries (bitscore >=32). **Fisher's exact test (p <=1e-5) for left/right end co-occurrence.** Flank identity test on up to 20 copies |
| **DeepHel** (doi:10.1093/bioinformatics/btag817) | HiTE candidates plus LCV or RepHel, then CNNs on the alignment edge profile |

**False positives, as published [V]:**

- HelitronScanner on random genomes: 28% at threshold 5 and 8% at threshold 10 in maize; often above 50% in distant species; 32.67% in *Arabidopsis* by the EAHelitron authors, who measured 5.91% for their own tool.
- Random-genome rates **understate** the problem. Real false positives come from other repeats.
- Of validated Helitrons, 89.7% scored above 20 and only 0.9% scored 10. The authors' advice: accept score >20 with multiple copies, reject singletons at <=10.

Sequence-level benchmark from the DeepHel paper, >=80% overlap with Repbase, sensitivity / precision [V]. The authors are benchmarking their own tool:

| Genome | HelitronScanner | HELIANO | EDTA | HiTE | DeepHel |
|---|---|---|---|---|---|
| Rice | 0.606 / **0.007** | 0.460 / 0.131 | 0.113 / 0.115 | 0.390 / 0.461 | 0.500 / 0.438 |
| Arabidopsis | 0.166 / 0.030 | 0.525 / 0.201 | 0.006 / 0.001 | 0.639 / 0.855 | 0.731 / 0.807 |
| Maize | 0.720 / **0.001** | 0.829 / 0.009 | 0.265 / 0.251 | 0.722 / 0.646 | 0.784 / 0.566 |
| *F. oxysporum* (HLE2) | 0.003 / 0.003 | 0.650 / 0.534 | 0 / 0 | 0 / 0 | 0.605 / 0.910 |
| *C. gigas* | 0 / 0 | 0.544 / 0.173 | 0 / 0 | 0.024 / 0.806 | 0.416 / 0.569 |

On 253 curated *Fusarium* insertions, HELIANO itself reports 88.5% sensitivity and 23.3% FDR at 95% overlap, with EAHelitron at 98.3% FDR [V]. HELIANO's stated blind spot: families with no autonomous copy in the genome. It missed 623 of 638 mapped *X. tropicalis* insertions belonging to two such families.

---

## 6. Proving a true boundary

### 6.1 Expected chance rates

Random sequence, partner within 750 bp, 300 Mb [C]. "Legal TSD" = TA, TTA/TAA, TTAA, or 8/9 bp with <=1 mismatch.

| TIR rule | AT 50% raw | AT 65% raw | AT 65% with legal TSD | AT 75% with legal TSD |
|---|---|---|---|---|
| 10 bp, <=1 mm | 6.7e6 | 1.4e7 | 2.0e5 | 1.3e6 |
| 14 bp, <=2 mm | 7.2e5 | 1.9e6 | 2.8e4 | 2.5e5 |
| 20 bp, <=4 mm | 8.7e4 | 3.1e5 | 4.5e3 | 6.3e4 |

Chance that one copy shows a matching TSD, at 65% AT: TA 1.1e-2; TTA/TAA 2.4e-3; TTAA 1.2e-4; any 5-mer 1.5e-3; 8 bp <=1 mm 6.8e-4; 9 bp <=1 mm 2.1e-4.

Helitron ends: CTRRT occurs ~9,200 times per Mb on both strands, and ATC ~37,000 times. A perfect stem of >=5 bp near CTRRT still leaves ~260,000 sites per 300 Mb. A stem of >=7 bp with >=5 G/C pairs leaves ~300 [C, simulated].

Composition moves these rates by an order of magnitude. **Never use a fixed cutoff. Compute the null from local composition.**

### 6.2 Test A: TSD permutation test (primary proof for TIR elements)

The idea is to separate three things that all look like "conserved flank":

| Situation | Left = right within a copy | Same sequence across copies |
|---|---|---|
| True TSD | **Yes** | No |
| Target-site preference (TA, TTAA) | Yes | Yes |
| Boundary too short, or segmental duplication | No | Yes |

```
# copies: independent insertions only (see 6.5)
for dl, dr in [-S..S]^2:              # joint boundary shift, S = 5
  for k in 2..11:
    L_i = k bases left of (start+dl);  R_i = k bases right of (end+dr)
    m   = #{ i : L_i == R_i }                        # observed agreement
    p0  = mean over i != j of [ L_i == R_j ]         # permutation null, exact, no sampling
    p0  = max(p0, 0.8 * h^k)                         # floor; h = sum f(b)^2 in the local flank
                                                     # (my run used a fixed h = 0.32)
    LLR = m ln((m/n)/p0) + (n-m) ln((1-m/n)/(1-p0))   if m/n > p0 else 0
best = argmax LLR
```

`p0` is computed in O(n) from k-mer counts. It absorbs composition, target preference and shared flank automatically.

**Result [M].** Citrus haplotype 14Q044.hap1, copies from existing RepeatMasker output, 204 families with at least 5 independent full-length copies:

| LLR threshold (nats) | Families, real | Families, right flanks shuffled |
|---|---|---|
| 8 | 112 | 0 |
| 12 | 105 | 0 |
| 16 | 98 | 0 |
| 18.6 | 94 | 0 |

- Null maximum was 7.2 and null median 1.9.
- LTR control: of 25 significant Copia and Gypsy families, 16 gave k=5, 7 gave k=4, 1 gave 6 and 1 gave 2. Nothing told the test to expect 5.
- LINEs gave no signal (0 of 6), as expected with variable TSDs and 5' truncation. The single Helitron family gave 0.5.
- Median share of copies with an exact TSD was 53%. **Do not demand a TSD in every copy.** CITME_MH5 has an exact 9 bp TSD in only 137 of 300 sampled copies and is still the top hit (750 nats). Treat very low shares with care: CITRE_MH21 passes at 39 nats with 9 of 114, but its best shift sits at the edge of the scan (-5, +5).
- Example: CITMA_MH47, k=3, TTA 68 and TAA 67 among 186 matches, and `GGGTGCGTTTGG` ends. That is a textbook Tourist, and the library had left it unclassified.

**Failure mode found [M].** Five of the seven satellite entries also passed 16, up to 69.6. Four were at k=2 and one at k=6, all with a high p0 of 0.19-0.40. Tandem arrays have correlated flanks. Guards:

1. Mask tandem repeats first.
2. Require p0 <=0.1 for any k, or an independent motif match. (The Tourist example above has p0 = 0.19 and passes on its motif.)
3. Require at least 3 distinct TSD k-mers among the matches, except for TA, TTAA and other fixed-site classes.

**Threshold.** The scan covers 121 shifts x 10 lengths = 1,210 tests. With 1e5 candidate families, a family-wise error of 1 needs LLR of about ln(1.2e8) = **18.6 nats** [C]. This treats the maximised ratio as calibrated, so confirm it by shuffling. Evidence per matching copy is -ln p0: about 4.5 for TA, 6.0 for TWA, 7.3 for 8 bp and 9.0 for TTAA at 65% AT. So with the motif null described below, a TA element needs about 5 perfect copies, TWA about 4, and an 8 bp or TTAA element about 3.

**Known weakness.** For a fixed target (TA, TTAA), if every copy has it then p0 approaches 1 and the permutation test has *no power*, by design. For those, replace p0 with the genome-wide chance of that motif, and require test B plus a TIR or motif. The Dfam and Repbase priors in 1.1 say which classes are affected: Tc1/Mariner, PiggyBac, Kolobok, Sola3, and Harbinger partly.

### 6.3 Test B: homology change-point at each edge

Work on the copies aligned in the edge region. Score each column outward from inside the element with leave-one-out predictive likelihood:

```
s_j   = sum over copies i of [ ln( (c_{-i}(b_ij) + a f(b_ij)) / (n-1+a) / f(b_ij) ) - lambda ]
edge  = argmax over j of cumulative sum of s from inside to j
f     = base composition of the OUTER flank (not genome-wide);  a = 4;  lambda = 0.3
```

Agreement with the TSD-supported edge, 91 families, 182 ends [M]:

| Variant | Exact | <=1 bp | <=3 bp | <=5 bp |
|---|---|---|---|---|
| Fixed 66% AT background, lambda 0 | 0.13 | 0.21 | 0.30 | 0.33 |
| Local flank background, lambda 0 | 0.12 | 0.21 | 0.34 | 0.38 |
| Local, lambda 0.1 | 0.37 | 0.64 | 0.82 | 0.86 |
| Local, lambda 0.2 | 0.49 | 0.75 | 0.95 | 0.97 |
| **Local, lambda 0.3** | **0.54** | **0.82** | **0.97** | **0.98** |
| Local, lambda 0.5 | 0.52 | 0.80 | 0.95 | 0.98 |

- The unpenalised version leaked outward by about 8-13 bp, roughly one TSD plus AT-rich target context.
- Mean pairwise identity across the edge ran 0.30-0.39 outside, 0.65 at the first element base, then 0.75-0.86. The drop is sharp: one to three bases.
- The first one or two bases of the element are less conserved than the rest. Do not trim them for that reason.
- lambda was tuned on the same 91 families, so treat 0.3 as a starting value. "Truth" here is test A, not curation.

**Both edges must pass, independently.** One sharp edge and one gradual edge means a fragment, a solo terminus or a nested insertion.

### 6.4 Test C: TIR conservation and compensating signal

- Score the TIR with a composition-aware log-odds, allowing indels. Ungapped search loses many: ~75% of TIRvish candidates have unequal arms.
- Measure TIR identity on the *consensus*, not on single copies. Consensus removes private mutations.
- Compare conservation of terminal columns with interior columns. In MITE families whose members share only ends, the ends should be more conserved. This is a direct sign of transposase selection, and random inverted repeats do not show it.
- Motif support from 1.1 goes in as a prior, never as a gate.

### 6.5 Counting independent insertions

This is where most tools lose precision. "Three copies" is meaningless if two are one duplicated locus.

1. For each copy take 20-50 bp outside each edge.
2. Link copies whose left flanks *or* right flanks align. Count connected components as insertions.
3. Also compare a flank with the *interior* of other copies, both strands (MITE Tracker's eight comparisons), to catch shifted boundaries.
4. In phased or polyploid assemblies, allelic copies share both flanks. They count once.

In my run, one family fell from 293 hits to 29 independent copies, and one satellite from 186,889 to 2,954 [M].

### 6.6 Test D: empty sites

The strongest evidence for one insertion, and the only one that works for a *single-copy* element.

```
TIR element:  query = left_flank(25-50, including one TSD) + right_flank(after the TSD)
Helitron:     query = left_flank(...A) + right_flank(T...)       # nothing removed
accept if a hit spans the joint with <=2 gaps within 5 bp of it, and covers >=80%
```

HelitronScanner used a 50 bp query (25 + 25) at >=80% coverage, against other accessions, and validated 1,616 Helitrons that way. PCR confirmed 13 of 19 [V].

Two sources of empty sites need no second genome:

- **The other haplotype**, for phased assemblies such as the Citrus set.
- **Paralogous repeats** (EDTA's rescue rule is a version of this). An element inserted in a copy of another repeat family has many empty relatives. Nested insertions, the usual nuisance, become the best evidence.

An empty site also *measures* the TSD directly, including 0 for Helitrons and Spy.

### 6.7 Helitron-specific proof

No TSD, so combine:

1. **3' edge change-point** with CTRR and T outside. Strong, since the 3' end is conserved.
2. **5' edge change-point** with TC and A outside, tested *within* each 3'-end family, since one 3' family can have several 5' ends.
3. **End co-occurrence**: Fisher's or a binomial test that left and right ends sit in the right order within a maximum distance more often than chance (HELIANO's idea). It does not need the element body to align, so it survives gene capture.
4. **Hairpin log-odds** against shuffled tails, from the geometry in 3.2.
5. **Flank state conservation**: outer base A at 5' and T at 3' across copies (HLE1), or T and T (HLE2). Each independent copy adds about ln(1/f(A)) + ln(1/f(T)), or 2.2 nats at 65% AT.
6. **Empty sites** with exact join.
7. **Negative evidence**: a significant TSD from test A, an LTR, a TIR, or a poly-A tail rejects the call.

Require 1, 2 and at least one of 3, 5 or 6. Rep/Hel protein gives the class but not the boundary.

### 6.8 Combining the evidence

Sum log-likelihood ratios, plus a class prior, minus the search penalty:

```
Score(class c) = LLR_TSD(c) + LLR_edge5 + LLR_edge3 + LLR_TIR(c) + LLR_motif(c)
               + LLR_empty + LLR_protein(c) - ln(number of tests)
```

- The terms are not fully independent, so calibrate on two decoys: a shuffled genome that keeps local composition, and **real flanks re-paired between copies**. The second is far more realistic. Then report an empirical FDR per family.
- Report the winner *and* the margin over the runner-up class. A small margin means "DNA transposon, superfamily unknown", which is better than a wrong label.

---

## 7. Filters that quietly delete real elements

| Filter | Who uses it | What it loses |
|---|---|---|
| AT >=70% removed | TIR-Learner | AT-rich MITEs and AT-rich genomes |
| TIR GC <20% removed | MITE-Hunter, detectMITE | Same |
| At least 3 full-length copies | detectMITE, MITE Tracker, GRF | Low-copy autonomous parents. Rescue by protein or empty site |
| 99% length coverage in clustering | detectMITE, GRF | Families with indels. Splits one family into many |
| No TIR indels | GRF as used, detectMITE | Old families |
| Flank >=85% two bases | EDTA `flanking_filter.pl` | Insertions in AT-rich DNA, a common MITE target |
| Fixed superfamily list | TIR-Learner (5 classes) | PiggyBac, P, Merlin, Kolobok, Academ, Sola |
| TIR required | All TIR tools | Dada, Crypton, Vandal/Arnold MULEs, MiM |
| TC...CTRR required | All HLE1 tools | HLE2, DINE-1 |
| TSD required | HiTE and most others | Spy (no TSD), Helitrons, old copies |
| TSD length 7 skipped | HiTE | hATw, some P and Zisupton |
| Autonomous copy required | HELIANO | Orphan non-autonomous families |

---

## 8. Recommended algorithm

```
0. Mask tandem repeats and satellites. Annotate LTR elements first.
   (LTR sequence was the largest single contaminant of both TIR and Helitron calls.)

1. SEED ON REPETITION, NOT STRUCTURE
   k-mer / minimizer self-comparison -> coarse families with loose edges.
   Structure is then searched only near coarse edges (HiTE's key lesson).

2. SIDE CHANNEL FOR WHAT REPETITION MISSES
   a. Protein search (TIR HMMs, Rep/Hel, POL-B + INT, YR) -> low-copy autonomous elements.
   b. Short-element channel (50-800 bp): end-pair index keyed on the terminal 10-12 bp,
      for MITEs that share only their ends.

3. For each family: collect up to ~100 copies spread over the identity range,
   extend 50-100 bp, reduce to independent insertions (6.5).

4. Edge change-point on both sides, local background, lambda ~0.3 (6.3) -> edge +-5 bp.

5. Joint scan of shift x TSD length (6.2) -> exact edge, TSD length, TSD LLR.

6. Branch:
   significant TSD    -> TIR / motif / TSD class model (1.1); 5 bp + TG..CA -> hand to LTR;
                         variable long TSD + poly-A -> hand to LINE/SINE
   fixed TA or TTAA   -> genome-wide motif null + TIR + both edges
   no TSD, both edges -> Helitron model (6.7), then Crypton (YR), then Spy (AAAG ends)
   one edge only      -> fragment. Try to join with another family. Never emit as an element.

7. Empty-site search for borderline and single-copy cases.

8. Consensus from independent copies, refined with the final edges.
   Split subfamilies by linked differences, not by a single identity cutoff.

9. Nesting: re-test each family for internal segments that are other families.
   MITE-Hunter found 26 compound elements among 627 validated ones.

10. Emit per family: class, TSD length and logo, TIR, n independent insertions,
    each LLR, empirical FDR, and a reason code.
```

Engineering notes:

- TIR seeding with 2-bit encoding and XOR is linear per offset. The TIR-Learner v4 authors gained 16-32x single-threaded over C++ GRF by removing two quadratic steps.
- Cap work in low-complexity regions. Centromeric arrays caused their worst runtimes. Masking tandems first solves most of it.
- Chunk with overlap at least as large as the longest element considered. v4 uses 5 Mb chunks and 5 kb overlap, which is too small for CACTA (up to ~15 kb) or Maverick (up to ~25 kb).
- Tests A and B are cheap. The unoptimised Python shift scan took 4 s for 204 families plus nulls, single-threaded.

---

## 9. My measurements: data, limits and reproduction

| Experiment | Data | Main limits |
|---|---|---|
| Terminal motifs, TIR and element length | 5,449 Dfam curated Class II consensuses; EDTA rice, maize and Arabidopsis libraries | Dfam is animal-heavy. Some consensuses include the TSD, are truncated, or are on the opposite strand. TIR search capped at 400 bp |
| Helitron hairpin | HelitronScanner training tails, rice library, Dfam | Training set is dominated by a few maize-like families |
| TSD test and edges | Citrus 14Q044.hap1 + existing RepeatMasker output with the Citrus library | One genome. Family boundaries came from that library, so edges were already near-correct. Flanks are ungapped, +-30 bp |
| Chance rates | Independent-base model | Real genomes are worse, because of repeats and local composition |

Reading the "84 of 93 shifted" figure: it is an upper bound on library error. Some shifts are placement ambiguity, where the base next to the TSD matches by chance.

Scripts were `an.py`, `plant.py`, `hel.py`, `tsd.py`, `tsd2.py`, `edge.py` and `null.py` in the session scratchpad, under
`/tmp/claude-1000/-home-stewarz2-research-repeat-prediction/d8081c66-85c0-40a5-8458-9f7cf2ed55fb/scratchpad/dna/`.
That folder is temporary. Copy anything worth keeping.

Tool versions read: TIR-Learner 7e3499c, EDTA 1863b32, HiTE f5f2c7f, GRF 57cd0e4, MITE-Tracker 32cce64, HELIANO f8c4828, EAHelitron b3eb7ae.

---

## 10. Open or unresolved

1. Zator TSD: 3 bp ([K], Bao 2009) against one 4 bp Dfam entry.
2. Polinton TSD: 5 or 6. [K] contradicts itself.
3. ISL2EU TSD: AT [Y] against TA (Dfam).
4. MULE TSD: 8-9 [K], 9-10 [Y], 7-10 [FP]. Citrus MULE families gave k=8 for elements and 9 for the best MITEs [M].
5. TSD for Sola1, Dada and Zisupton rests on few families.
6. Yuan & Wessler Table S1 (signature strings, TSD and TIR per superfamily) was not retrieved.
7. IRF default parameters and the GRF full paper were not read. GRF facts come from its readme.
8. TIR-Learner v1 and v2 internals come from the v4 preprint's description, not from their code.
9. The HelitronScanner source was not inspected. Facts are from the paper and from EDTA's wrapper.
10. (Resolved by fact-check, see 1.5.) Pfam to superfamily mapping checked against RepeatPeps.
11. Tests A and B need repeating on rice and on an animal genome before their thresholds are fixed.
12. HLE2 geometry is from mites and *Fusarium*. Other lineages may differ.
