# Benchmarks, datasets, licences and domain evidence

Date: 2026-12-25. Tags: **[V]** = read in the cited source or computed here from the listed files; **[M]** = from memory, not checked.

## 0. Executive summary

1. No single published metric is adequate. BM_EDTA (bp) rewards fragments; BM_RM2 (families) ignores false positives entirely; BM_HiTE (interval) measures full-length copies but double counts. Report all three plus a **false-masking** metric and a **no-TE synthetic negative** (section 1.8).
2. Truth sets for rice, Arabidopsis, dm6, ce11, hg38 chr21+22 and CHM13 chr21+22 are downloaded, 692 MB (660 MiB) in total, with URL/md5/licence in `data/benchmarks/SOURCES.tsv` and per-species copies.
3. **Repbase is now open.** dfam.org hosts 336 archival releases (2.23 to 31.11) under CC0 since 2026-06-25. This reverses the usual "Repbase cannot be redistributed" advice. RepBase31.11 FASTA was downloaded and its sha256 verified.
4. Safe to bundle: Pfam (CC0), Dfam (CC0), Repbase archive (CC0), RepeatPeps.lib as shipped in Dfam 4.0 (CC0), REXdb Viridiplantae v3.0 + Metazoa v3.1 (CC BY 4.0). Needs care: REXdb v4.0 (no licence statement), GyDB (CC BY, but GPL if taken from TEsorter), Yuan & Wessler / Kapitonov HMMs (only seen inside GPL TEsorter; rebuild instead).
5. 213 TE domains and 206 host domains are tabulated, each verified in the local Pfam 38.0 and scored against RepeatPeps, the Arabidopsis proteome and rice MSU7. Several Pfam names are misleading (section 4.2).
6. Curated annotation is itself not gene-clean: the rice curated library masks 7.2% of non-TE CDS, but only 1.6% of CDS from genes with a recognised host domain. Always quote false masking **relative to the reference**.

## 1. How annotators have been benchmarked

### 1.1 BM_EDTA (per-bp confusion matrix) [V]
Source: Ou et al. 2019, doi:10.1186/s13059-019-1905-y; script `lib-test.py`, https://github.com/oushujun/EDTA

Procedure: run RepeatMasker with the curated library, run it again with the test library (same parameters), compare bases.
Parameters of the current reference file: `RepeatMasker 4.2.3 -pa 12 -div 40 -cutoff 225 -lib rice7.0.1.liban` (EDTA `database/README.md`).

| Metric | Definition (bp) |
|---|---|
| Sensitivity | TP/(TP+FN) |
| Specificity | TN/(FP+TN) |
| Accuracy | (TP+TN)/(TP+TN+FP+FN) |
| Precision | TP/(TP+FP) |
| FDR | FP/(TP+FP) = 1 - precision |
| F1 | 2TP/(2TP+FP+FN) |

Behaviour of `lib-test.py` that matters when we reimplement or run it (read in code):
- Per-category test: a base is TP only if both annotations give that category. A correct mask with the wrong class is FN for one class and FP for the other.
- `any` is the union of **all** rows of both files, including `Simple_repeat`, `Low_complexity` and unclassified. Whether tandem calls are included changes "overall" precision. In rice the union is 48.1% of ACGT with those rows and 46.5% without (computed here).
- Sequences absent from either file are skipped entirely. A tool that calls nothing on a contig is not penalised.
- N bases are removed from TN by default.
- Column 11 class strings are matched by regex. `MITE` rows also count as `tir`. The current version uses `(?<!non)TIR` because a plain `TIR` pattern scored every `nonTIR/helitron` base as TIR, so numbers from older script versions are not comparable for TIR.
- Test rows labelled Unknown count in no class unless `--include_unknown` is set.

Published values (rice, EDTA paper):

| Method | Result |
|---|---|
| Repbase without rice | sensitivity ~29%, specificity ~99%, FDR ~5% |
| 6 structural LTR finders | sensitivity >96%, FDR 28-55% |
| LTR_retriever | specificity 94.8±3%, accuracy 92.2±3%, precision 84.9±7%, FDR 15.1±7%, sensitivity ≥93% (except 2 inputs) |
| SINE structural tools | sensitivity <60%, FDR 51-95% |
| MITE tools (MITE-Hunter, MITE-Tracker, GRF default) | sensitivity 79-84%, precision 64-79% |
| TIR-Learner | FDR 57.3% → 30.8% after removing LTR contamination; sensitivity ~90% |
| HelitronScanner raw | FDR 93.7% |
| EDTA final | mean sensitivity 75.4%, specificity 95.0%, accuracy 93.0%; Helitron FDR 70% |

Lesson: cross-class contamination (LTR sequence inside TIR/Helitron candidates) is a major FDR source in structural calling: removing LTRs alone nearly halved the TIR-Learner FDR.

### 1.2 BM_RM2 (family level) [V]
Sources: Flynn et al. 2020, doi:10.1073/pnas.1921046117 (definitions read in the bioRxiv version, doi:10.1101/856591); script https://github.com/jmf422/TE_annotation/blob/master/get_family_summary_paper.sh

Direction: the **test** library is masked with the **reference** library as `-lib`, with `-nolow`: so says the example in the head of the script, and the families it counts are the names of `-lib`.

| Class | Rule |
|---|---|
| Perfect | one test sequence matches with >95% identity and covers >95% of the reference **and** >95% of the test sequence (script: `$4>0.95 && $7>0.95 && div<5.0`) |
| Good | several overlapping test sequences, div <5%, union covers >95% of the reference |
| Present | one or more test sequences, div <20%, union covers >80% |
| Not found | otherwise |

Gotchas in the script: intervals are merged with gaps up to 10 bp; `present.all.families` includes perfect and good families, whereas the paper's Present is exclusive; the method never penalises spurious or redundant test families.
Published false-positive check: on GARLIC genomes without TEs, RepeatModeler2 gave 1 false family (D. melanogaster model) and 5 (D. rerio model).

Baseline computed here (blastn re-implementation, not the original RepeatMasker script; use only as a relative yardstick):

| Reference | N | Perfect | Good | Present | Not found |
|---|---|---|---|---|---|
| dmel, Dfam 4.0 lineage, vs published RM2 library | 364 | 68 | 43 | 79 | 174 |
| rice7.0.1.liban vs published RM2 library | 2627 | 332 | 75 | 522 | 1698 |

RM2 in rice by class (perfect/total): LTR 264/897, DNA (non-MITE) 44/1220, LINE 0/90, SINE 1/239, MITE 22/173, Helitron 4/289. **The headroom is in DNA, SINE, LINE and Helitron families, not LTR.**
Settings: `blastn -word_size 11 -evalue 1e-10 -reward 2 -penalty -3 -gapopen 5 -gapextend 2 -dust no`.

### 1.3 BM_HiTE (interval level) [V]
Source: Hu et al. 2024, doi:10.1038/s41467-024-49912-8; `module/lib_evaluation.py`

A test copy is TP only if overlap ≥ T of the test copy **and** ≥ T of a reference copy. Default T = 0.95; also reported at 0.80 and 0.99. Shifted, over-extended and fragmented copies are FP.
Code caveats: TP adds the length of the **test** copy once per matching reference copy, so overlapping reference rows inflate TP; FN uses **reference** length; TN = genome minus reference length.
Published rice values: HiTE F1 0.9356 (95%) and 0.9253 (99%). TIR module precision 0.6487 → 0.9058 after filtering, sensitivity 0.9974 → 0.9737; EDTA-TIR precision 0.5679 → 0.6897.
Published rice run times: HiTE ~2 h, EDTA ~10 h, RepeatModeler2 ~26 h.
HiTE's own candidate stage (repeats only, no structural filter) produced non-TEs such as segmental duplications and multi-copy genes. The authors state this explicitly.

### 1.4 TE_Bench (2026) [V]
Kania et al. 2026, doi:10.1186/s13100-026-00405-z; https://github.com/hkania/TE_Bench
- GARLIC-simulated 100 Mb genomes with known nested insertions; adds MCC, per-class "covered ≥80%", host-versus-nested coverage, identity-versus-coverage, misclassification and redundancy heatmaps.
- Average MCC: RepeatModeler2 0.85, Earl Grey 0.83, EDTA 0.64.
- Found that Earl Grey 4.4.0 lost tRNA-derived SINEs because of a hard-coded RepeatMasker `-norna`: coverage of LINE-dependent elements 32.6% → 87.1% when removed. **Do not mask or discard tRNA-like repeats before SINE calling.**
- Nested elements are found or missed (bimodal); host elements interrupted by insertions get intermediate coverage. Host boundary reconstruction is the weak point.
- Across 19 simulations the widest 95% CI was 0.030, so differences below about 0.03 are noise.

### 1.5 Earl Grey simulations [V]
Doi:10.1093/molbev/msae068. Nine genomes, 30 Dfam families, 11,883 insertions, up to 30% divergence. MCC: Earl Grey 0.97, RM2 0.94, EDTA 0.67. RM2 fell to 0.84 in GC-poor genomes. Correct class: 88.5 / 86.6 / 23.9%. EDTA averaged 1,303 consensi for 30 true families. Consensus within 95-105% of true length: 88.5 / 21.7 / 4.5%.
Metrics worth copying: **consensus count inflation** and **length ratio**.

### 1.6 TEtrimmer [V]
Doi:10.1038/s41467-025-63889-y. Uses BM_RM2 and a bp confusion matrix. Up to 74% of Perfect families were solo LTR entries, so the authors removed flanking LTRs before counting. No tool consistently recovered more than 50% of the reference library.
Three simulated genomes with truth GFF are public; 1 (nominally 50 Mb, 50% TE; measured 45.35 Mb, 44.6%) and 3 (nominally 100 Mb, 75% TE; measured 86.66 Mb, 70.8%) are in `data/benchmarks/sim/`. The GFF coordinates are in register along the whole sequence, and unannotated sequence, including a ~3.3 Mb tail after the last element, holds no library sequence (fact-checked by 15-mer lookup). GFF attributes carry `identity=`, `fragment=`, `note=nested` and `note=cut_`.

### 1.7 GARLIC and criticisms [V]
- GARLIC: Caballero et al. 2014, doi:10.1093/nar/gku356; https://github.com/caballero/Garlic (GPL-3.0). Tetramer model by default, 1 kb windows, 5 GC bins, repeats inserted oldest first. RepeatMasker false-positive rate <0.39% per base (median); P-clouds ~50%. Dinucleotide shuffling **underestimates** false positives, so shuffles alone are not an adequate negative.
- GARLIC does not take a random seed (TE_Bench). Generate once and freeze the files.
- GARLIC and similar simulators contain no multi-copy genes, segmental duplications or tandem gene arrays. They cannot test the failure mode this project cares most about. Use real genes (section 1.8 C).
- Hoen et al. 2015, doi:10.1186/s13100-015-0044-6: field-wide call for standard benchmarks. TE Hub (doi:10.1186/s13100-021-00244-0, tehub.org) is a catalogue, not a benchmark.
- Gozashti & Hoekstra 2024, doi:10.1186/s13059-023-03118-1: EDTA labelled ≥40% of vertebrate non-LTR elements as DNA transposons (zebrafish 80%, zebra finch 60%, chicken 57%, mouse 48%). Tuning on rice/maize/fly does not transfer; include at least one LINE/SINE-rich genome.
- EDTA authors' reply, doi:10.1186/s13059-023-03119-0, Table 1: non-LTR sensitivity 1.0% (animals) and 0.0% (plants) for default EDTA versus 76.1% and 57.5% for RM2; plant TIR sensitivity 67.1% versus 28.1%. No tool is good at both.
- Curated truth is incomplete. "FP" against it may be real. The EDTA paper found >65% of novel TIR/MITE candidates shared TIRs with the curated library.
- **"CTEG"**: three searches found no benchmark or tool of this name. Treat as unidentified, not as nonexistent.

### 1.8 Recommended scorecard for this project (proposal)

```
A. bp:      sens, prec, F1, MCC per class and overall.
            overall_TE excludes Simple/Low_complexity/Satellite/RNA; score tandem separately.
            missing contigs count as all-FN. Unknown reported as its own column, never dropped.
B. library: Perfect/Good/Present (LTR and INT joined or LTR-only entries removed),
            + precision side:  % test families with no hit (>=80% id, >=50 bp) to truth,
            + inflation = n_test / n_ref_found,  + length ratio distribution.
C. genes:   fm(x) = bp(mask n CDSset) / bp(CDSset), on cds.nonTE and cds.hostdomain
            report fm(tool) and fm(reference); target fm(tool) <= fm(reference).
D. negative: GARLIC / k-mer Markov genome without TEs: families and bp called per 100 Mb (target 0).
E. copies:  BM_HiTE-style reciprocal overlap at 0.80 / 0.95 / 0.99 with one-to-one matching.
F. sim:     nested vs host coverage from sim/*.gff.
```
Hold-out: tune on rice, dm6 and simulations; keep ce11, hg38/CHM13 and Arabidopsis unseen until release candidates.

## 2. Datasets

All links below returned data on 2026-12-25 unless marked otherwise. Files are in `data/benchmarks/<species>/`.

### 2.1 Curated libraries

| Species | File | Sequences | Notes |
|---|---|---|---|
| rice | `rice7.0.1.liban` (also 7.0.0, 6.9.5) | 2627 (2627, 2431) | EDTA master now ships only 7.0.1; 7.0.0 and 6.9.5 come from oushujun/riceTElib. 7.0.x adds SINEs (43 → 239 entries); 7.0.1 adds strand tags after a TAB in the header |
| maize | `maizeTE11082026` | 1517 | EDTA/MTEC; includes knob180, TR-1, CentC, rDNA spacer |
| Arabidopsis | `athrep.updated.nonredun.fasta` | 505 | EDTA; includes 10 satellites and 6 centromeric entries |
| D. melanogaster | `D_mel_transposon_sequence_set.fa` | 127 | bergmanlab; LTR elements stored full length (LTR+INT joined); GFF gives LTR coordinates |
| D. melanogaster | `dfam4.0_curated.dmel_lineage.fa` | 392 | includes rRNA, satellite and artefact entries; filter before BM_RM2 |
| C. elegans | `dfam4.0_curated.cele_lineage.fa` | 196 | |
| human | `dfam4.0_curated.human_lineage.fa` | 1437 | includes tRNA/snRNA |
| zebrafish | `dfam/dfam4.0_curated.drer_lineage.fa` | 1966 | library only, genome not downloaded |
| all | `<species>/repbase31.11.*.fa` | rice 3462, ath 1136, dros 326, cele 182, human 1071 | newly CC0 |

Lineage files were cut from `Dfam-RepeatMasker.lib.gz` using my hand-written clade lists. Family counts look plausible but a clade could be missing.

Old names now gone from EDTA master: `rice6.9.5.liban`, `rice7.0.0.liban`, `maizeTE02052020` and similar. Scripts that hard-code them will 404.

### 2.2 Genomes, reference annotation, CDS

| Set | ACGT bp | Reference | TE bp % (no simple/sat) | CDS set bp | CDS masked by reference TE |
|---|---|---|---|---|---|
| rice MSU7 | 374,305,986 | RM 4.2.3 + rice7.0.1 | 46.50 | nonTE 42,915,602 | 7.175% |
| rice MSU7 | | | | **hostdomain** 13,762,152 | **1.583%** |
| Arabidopsis TAIR10 | 119,481,543 | TAIR10_Transposable_Elements.txt | 19.98 | nonTE 33,783,595 | 0.937% |
| Arabidopsis | | | | **hostdomain** 11,076,500 | **0.643%** |
| dm6 | 142,573,024 | UCSC dm6.fa.out | 16.83 | NM_ 22,885,242 | 0.112% |
| ce11 | 100,286,401 | UCSC chromOut | 10.35 | NM_ 25,008,069 | 0.303% |
| hg38 chr21+22 | 79,248,396 | UCSC hg38.fa.out | 43.72 | NM_ 1,049,990 | 0.568% |
| CHM13 chr21+22 | 96,415,608 | UCSC hs1 out | 38.53 | NM_ 1,032,392 | 0.614% |

Fact-check note: the first version of this table used a class filter containing the bare pattern `RNA`, which also dropped `SINE/tRNA*` rows from the TE total. ce11, hg38 and CHM13 are corrected above. Match RNA classes on the exact top-level class, never as a substring.

Reference class content (% of ACGT) [V, computed]:

| | LTR | DNA/TIR | MITE | Helitron | LINE | SINE | Satellite |
|---|---|---|---|---|---|---|---|
| rice | 23.51 | 15.97* | 5.19 | in * | 1.57 | 0.35 | 0.04 (+Centro 0.30) |
| Arabidopsis | 7.05 | 5.66 | - | 6.23 | 1.06 | 0.03† | - |
| dm6 | 10.18 | 1.31 | - | 0.71 | 4.52 | - | 1.21 |
| ce11 | 0.41 | 6.82 | - | 1.43 | 0.40 | 0.09 | 1.03 |
| hg38 21+22 | 8.67 | 2.80 | - | 0.01 | 16.71 | 15.38 | 6.75 |
| CHM13 21+22 | 7.67 | 2.53 | - | 0.01 | 14.67 | 13.49 | 12.93 |

\* DNAnona 10.73 + DNAauto 5.24, which include `DNAnona/Helitron` and `DNAauto/Helitron`. † RathE1-3 are labelled `RathEn_cons`, not SINE, in the TAIR file; map them to SINE.

What each set is for:
- **rice**: all plant classes, best curated. **Arabidopsis**: old, degraded, Helitron-rich. **dm6**: few well-defined families, very clean genes. **ce11**: DNA-transposon-rich, large chemoreceptor and F-box families, low TE content, so precision is stressed. **hg38/CHM13 chr21+22**: LINE/SINE, old diverged repeats, segmental duplications, acrocentric satellites and rDNA; KRTAP cluster on chr21.

Label caveats:
- rice CDS "nonTE" = MSU7 loci whose note lacks "transpos" (15,848 of 55,986 loci are TE-labelled). It retains many hypothetical and expressed-protein loci that are probably TE-derived. `cds.hostdomain.bed` = those loci with a strong host Pfam domain and no high/medium TE domain; prefer it. 95% of the TE-labelled CDS is masked by the reference (32.5 of 34.3 Mb).
- The UCSC human, fly and worm `.out` files are older RepeatMasker/Repbase runs (hg38 2014, dm6 2014, ce11 2015-2020), not today's Dfam.
- Reference files are nested and overlapping; always merge before counting bp.
- `ce11.fa.out.gz` does not exist at UCSC (404); `ce11.fa.out.gz` here is concatenated from `chromOut.tar.gz`.
- CHM13 centromere/satellite truth: `hs1/chm13v2.0_censat_v2.1.chr21_22.bed.gz`.
- **Arabidopsis GFF3/CDS are from a TAIR subscriber release** (the local folder's own LICENCE note warns of this). Internal use only. The public NCBI TAIR10.1 (`GCF_000001735.4`) resolves and is the better choice for anything published.

### 2.3 URLs checked

| Resource | Status |
|---|---|
| EDTA database/*, riceTElib, MTEC, bergmanlab (raw.githubusercontent.com) | downloaded |
| rice.uga.edu `.../version_7.0/all.dir/{all.con,all.gff3,all.pep,rice_osa1r7_rm.gff3.gz}` (http only) | downloaded |
| UCSC hg38, hs1, dm6, ce11 bigZips and database | downloaded |
| Dfam 4.0 `releases/current/families/{Dfam-RepeatMasker.lib.gz, Dfam-curated_only-1.embl.gz, RepeatPeps.lib.gz}` | downloaded |
| `https://www.dfam.org/repbase_archive/RepBase31.11/RepBase31.11.fasta.tar.gz`; index at `/repbase_archive/releases.json` | downloaded, sha256 OK |
| TAIR `www.arabidopsis.org/api/download-files/download?filePath=Genes/TAIR10_genome_release/TAIR10_transposable_elements/TAIR10_Transposable_Elements.txt` | downloaded; the old `/download_files/...` path gives 403 |
| Ensembl Plants IRGSP-1.0 FASTA/GFF3 release 60, B73 v5 FASTA; NCBI TAIR10.1; UCSC danRer11, mm39, galGal6 | HEAD 200, not downloaded |
| rapdb.dna.naro.go.jp (502); download.maizegdb.org (522); Duke repository for TE_Bench data doi:10.7924/r4r509 (202, no content) | **not working from here** |

## 3. Licences

| Resource | Licence | Evidence | Bundle in an open tool? |
|---|---|---|---|
| Pfam | CC0 1.0 | current `relnotes.txt` [V] | **Yes** |
| Dfam 4.0 | CC0 1.0 | relnotes section 11 and file headers [V] | **Yes** |
| Repbase, archive 2.23-31.11 | CC0 1.0 from 2026-06-25 | text of dfam.org/repbase [V]; doi:10.1186/s13100-026-00409-9 [V] | **Yes, from the dfam.org archive.** Copies obtained earlier under a GIRI agreement had a no-redistribution clause ("NOT to make ... available to anyone outside your research group", NIH-hosted copy) [V]; re-download rather than reuse them |
| RepeatPeps.lib | RepeatMasker is OSL-2.1; the md5-identical file (9d055c43...) is shipped inside the Dfam 4.0 release | both [V] | **Yes, sourced from Dfam**, whose notice dedicates "the work" to CC0. The peptide file itself has no header, so this is an inference |
| RMRBMeta.embl | header says both CC BY 4.0 and public domain | local file [V] | Yes, with attribution; not needed |
| REXdb Viridiplantae v3.0, Metazoa v3.1 | CC BY 4.0 | Zenodo 10.5281/zenodo.10160280 [V] | **Yes**, with attribution to Neumann 2019 |
| REXdb Viridiplantae v4.0 | none stated in repo or README | github.com/repeatexplorer/rexdb [V] | **Ask first**; default to v3.0 |
| GyDB 2.0 | CC BY for supplied material | gydb.org About page, read through web.archive.org [V]; the NAR article is CC BY-NC | Yes, with attribution, from gydb.org itself. Live site was behind a bot check, so current wording is unconfirmed |
| TEsorter code and bundled HMMs | GPL-3.0 | package metadata, repo [V] | Only in a GPL-3.0-compatible tool. Rebuild HMMs from the original sequences to stay permissive |
| Yuan & Wessler 2011 TIR HMMs (17 models) | no data licence found; the PNAS paper is not marked open access in Europe PMC; HMM file comes via TEsorter | [V] for absence | **Avoid.** Pfam covers all common superfamilies; build Sola/Zator/Academ/Kolobok models from CC0 RepeatPeps |
| Kapitonov 2009 LINE RT HMMs (28 models) | same situation | [V] for absence | **Avoid**; rebuild from RepeatPeps/Repbase |
| AnnoSINE.hmm (88 models) | not checked; seen only inside TEsorter | - | Avoid until checked |
| bergmanlab Drosophila set | CC0 | LICENSE [V] | Yes |
| MTEC maize library | CC0 | LICENSE [V] | Yes |
| riceTElib / EDTA database | no licence file / GPL-3.0 | [V] | Evaluation only |
| MSU7 | none found | - | Evaluation only |
| TAIR | Public_Data_Releases CC BY 4.0; the rest non-commercial/academic | seen in search results only, page not read | Evaluation only |
| GARLIC; TE_Bench | GPL-3.0; unrecognised by GitHub | [V] | Run, do not copy code |

A database licence is not legal advice; confirm the REXdb v4.0 and RepeatPeps points with the authors before release.

## 4. Domain evidence tables

Files: `data/domains/te_pfam.tsv` (213) and `data/domains/host_pfam.tsv` (206).
Columns: acc, name, length, class/superfamily evidence (or gene family), role, note, specificity (or weight), then `ga_seq_bits, repeatpeps_hits, repeatpeps_top_classes, ath_host_proteins, rice_te_loci, rice_nonte_loci`.

Every row was looked up by NAME/ACC in the local Pfam-A.hmm: 25,545 families, matching Pfam **38.0** (current release is 39.0).

### 4.1 How the counts were made [V, computed]
All 25,545 Pfam models were run with `hmmsearch --cut_ga` (HMMER3) against:
1. RepeatPeps.lib, 18,011 TE proteins. This gives superfamily specificity.
2. The longest protein of 27,566 Arabidopsis protein-coding loci, with no `transposable_element_gene` loci among them. This gives host background.
3. The longest protein of 55,803 rice MSU7 loci, split by TE label.

Limits: MSU7 TE labels and RepeatPeps classes were partly assigned by homology, so agreement is somewhat circular; both host proteomes are plants, so animal-host background (ZBED, THAP, PGBD, SETMAR, HARBI1, PNMA, SCAN) is noted from knowledge, not measured.

Specificity tags: `high` (121) can support a TE call alone; `medium` (48) needs a second domain or structure; `low` (40) support only; `host` (4) is a veto. The tags are my judgement informed by the counts.

### 4.2 Pfam names that mislead

| Pfam | Name suggests | Actually hits |
|---|---|---|
| PF20700 Mutator | MULE | **Kolobok** 44/44 |
| PF02994 Transposase_22, PF17489, PF17490 | DNA transposon | **LINE L1 ORF1** 142/142 |
| PF20167 Transposase_32 | DNA transposon | **LTR**: Copia 11, Gypsy 9 |
| PF04195 Transposase_28 | DNA transposon | **Gypsy** 14/15; 912 rice TE loci |
| PF26130 PB1-like | gag | **MULE** 14/14 |
| PF25273 DUF7869 | unknown | **Sola** 39/39 |
| PF26215 HTH_animal | unknown | **Penelope** 137/137 |
| PF05485 THAP | P element | P 59, PIF 15, hAT 9, Kolobok 6 |
| PF01582 TIR | terminal inverted repeat | host immune receptors |

### 4.3 Best single-domain classifiers (RepeatPeps hits; host background in Arabidopsis)

| Class | Domains |
|---|---|
| Copia | RVT_2 (1965/1966; 1), gag_pre-integrs (1654/1654; 0), Pol_BBD (1835/1836; 2), SH3_retrovirus (1820/1821; 0), Retrotran_gag_2 (1420/1421; 5) |
| Gypsy | RT_RNaseH (2116/2302; 0), RT_RNaseH_2 (2111/2286; 0), RVP_2 (443/443; 4), SH3_Tf2-1 (621/622; 1), Retrotrans_gag (841/937, rest Copia; 4) |
| Bel-Pao | DUF5641 (500/500), Peptidase_A17 (535/541), DUF1759 (478/481) |
| ERV | Gag_p30, MLVIN_C, Gag_p10, TLV_coat, Integrase_Zn |
| EPRV | MP (21/21), Caulimovir_coat_dom (21/21) |
| LINE | Exo_endo_phos_2 (all LINE among top classes; 0), zf-RVT (444/445 L1; 22), DUF4283 (81/82; 16) |
| CACTA | Transposase_21 (125/125; 0), DUF4218 (101/101; 0), Transpos_assoc (95/95; 0), DUF4216 (59/59; 0) |
| hAT | Dimer_Tnp_hAT (500/501; **17**), DUF4371 (161/161; **14**), DUF659 (71/71; **11**), hAT-like_RNase-H (111/111; 2) |
| MULE | MULE (332/333; **19**), Transposase_mut (214/214; 0), DBD_Tnp_Mut (96/96; 5) |
| PIF/Harbinger | DDE_Tnp_4 (241/241; **13**), Plant_tran (125/125; 7) |
| Tc1/Mariner | DDE_3 (493/497), DDE_1 (312/312), Transposase_1 (218/218), HTH_Tnp_Tc3_2 (243/243) |
| Helitron | Helitron_like_N (96/96; 0); PIF1 (99/102; 0) as support |

RVT_1 hits 6,090 RepeatPeps proteins of every RT class and only 2 Arabidopsis and 3 rice non-TE loci: near-perfect as "is a TE", useless alone for the class. Resolve with neighbours:

```
RVT_2                                         -> Copia
RVT_1 + RT_RNaseH[_2]                         -> Gypsy (default)
      + Peptidase_A17|DUF1759|DUF5641         -> Bel-Pao
      + MLVIN_C|Gag_p30|Gag_p10|TLV_coat|...  -> ERV
      + MP|Caulimovir_coat_dom (no rve)       -> pararetrovirus
      + Phage_integrase                       -> DIRS / Ngaro
RVT_1 + Exo_endo_phos[_2]|zf-RVT|Transposase_22 -> LINE
RVT_1 + HTH_animal|GIY-YIG                    -> Penelope
RVT_1 + Telomerase_RBD|TEN_TERT               -> host TERT, veto
domain order PROT-INT-RT-RH = Copia; PROT-RT-RH-INT = Gypsy/Bel-Pao/ERV   [M: standard]
```

Domains never to use alone (large host background): RVT_3 (61 Arabidopsis proteins), zf-CCHC (32), Exo_endo_phos (19), SWIM (21), Peptidase_C48 (15), Myb_DNA-bind_3/4 (15/29), Chromo (9), OTU (10), PHD (56), RRM_1, DEAD, Helicase_C. zf-RING_2 also occurs in 41 Gypsy proteins, so it is weak negative evidence.

Domesticated genes: hAT, MULE and PIF transposase domains each hit 11-19 Arabidopsis protein-coding genes. A transposase domain is therefore not proof that a low-copy sequence is a TE. Require copy number ≥3 or intact TIR+TSD.

### 4.4 Host evidence as a negative signal
Of the 206 host models, strong ones have almost no RepeatPeps hits: Pkinase 0, p450 0, PPR 0, NB-ARC 3, F-box 1, LRR_8 0. In rice MSU7, however, 42 Pkinase, 16 p450 and 15 NB-ARC loci carry a TE label, consistent with gene capture or mislabelling.

Suggested rule for a consensus:
```
T = max tier of TE domains;  H = strong host domain covering >=50% of its model
H and not T                    -> reject family (multi-copy gene), unless an intact structure
                                  (TIR+TSD, Helitron ends) with copies at >=3 unrelated loci: then flag gene capture
H and T(high)                  -> keep; class from T; trim or split at the host segment
no T, no H                     -> decide on structure and copy evidence only
```
Special tandem traps: polyubiquitin (228 bp monomer), zf-C2H2 arrays (84 bp), histone clusters, zeins, KRTAP. Tandem CDS arrays with an intact ORF are genes, not satellites.

Other findings: TYA, Zea_mays_MuDR, Plavaka, Cauli_DNA-bind and Ty3_capsid have no RepeatPeps hit at GA (Ty3_capsid does hit 964 rice TE loci). `UBN2_2` and `DUF1725` are not in Pfam 38.0 under those names. UBN2 is now Retrotran_gag_2 and DUF4413 is now hAT-like_RNase-H [M for the renamings].

## 5. Uncertain or unverified
- PNAS final-version family counts for RepeatModeler2 (only the preprint text was readable).
- RM2 baselines in 1.2 use blastn, not RepeatMasker, so absolute numbers will differ from published ones.
- HiTE and EDTA supplementary tables were not opened; values come from the main text.
- `athrep` provenance, MSU7 licence, AnnoSINE licence, REXdb v4.0 licence, TAIR terms.
- Whether CC0 on the Dfam release was meant to cover RepeatPeps.lib.

## 6. Reproduction notes
Tools: HMMER, BLAST+, bedtools from the existing `repeats` env (read only). No downloaded code was executed.
During the work my first attempt to split Pfam filled the shared `/tmp` tmpfs for a short time at about 15:17 local on 2026-12-25; the chunks were removed at once. Other jobs writing to `/tmp` at that moment may have truncated files.
