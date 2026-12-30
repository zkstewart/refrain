# Bundled protein profiles

`profiles.hmm.gz` holds HMMER3/f profiles (numbers cut to 3 decimals, comment and cut-off lines removed);
`profiles.tsv` gives for each its class, role, use (`scout`: always searched; `member`: tried only where a
scout of the same role has a match) and source. All sources may be redistributed.

| Source | Licence | Used for |
|---|---|---|
| Pfam 38.0 | CC0 1.0 | 170 transposable-element families (`eval/pfam_te.tsv`) and 275 families of multi-copy host genes and organelle genes (`eval/pfam_host.txt`, FAR1), unchanged |
| Dfam 4.0 curated consensus sequences | CC0 1.0 | translated and turned into own profiles (250 of the 278 of the first set and part of the 247 of the second use them, and 4 of the 24 of the third) |
| Library of repeated sequences annotated in Citrus genomes v1 (Giraud et al. 2025, doi:10.57745/ZVYEBU; paper doi:10.1186/s12863-025-01321-6) | Etalab Open Licence 2.0 (compatible with CC BY 2.0): **credit the authors** | translated, as plant members of the own profiles (61 of the 278 use them) |
| `RepeatPeps.lib`, as distributed in Dfam 4.0 (md5 9d055c4370ac3a40dfecc2759e2d78d4; identical to the file in RepeatMasker) | CC0 1.0, by the notice that covers the whole Dfam release (the file itself has no header, so this is an inference) | proteins, for the second set |
| Repbase 31.11 from the archive at dfam.org | CC0 1.0 since 25 June 2026 (doi:10.1186/s13100-026-00409-9) | consensus sequences, translated, for the second and third set |

Eight of the Pfam families are built on host proteins (PIF1, Pif1_2B_dom, LAP2alpha, ZSWIM1-3_RNaseH-like,
THAP9_C, DUF3504, GCR1_C, NDC10_II; `SHARED` in `src/protein.rs`). They help to name an element, but do not
prove that something is one.

The `source` column of `profiles.tsv` states, per own profile, how many sequences it was built from and
whether they came from Dfam, Citrus, Repbase or RepeatPeps. Nothing derived from REXdb or GyDB is
included; those can be loaded at run time with `Db::load`.

## How the own profiles were made
`eval/dfam_fasta.py` and `eval/extract_hmm.py` prepare the input of `eval/build_profiles.py` (HMMER 3.4, MAFFT, MMseqs2, CD-HIT):
1. Open reading frames of at least 120 residues from every consensus with a usable class.
2. Retroelements: RT, RH, INT, GAG, EN, MP, YR and ORF1 regions located with Pfam seeds and cut out with
   flanks. Transposases and helicases: the longest frame of the consensus (>= 180 residues).
3. Per class and role: 90% redundancy removal, clustering at 25-35% identity, alignment, trimming to at
   most 350 well-occupied, best conserved columns, `hmmbuild`.
4. Sequences that another class's profiles explain more than 20 bits better are dropped as mislabelled;
   citrus LINEs, which carry no superfamily, take that of their best profile. Then step 3 again.

Then `eval/pack_profiles.py` joins and compresses, and `eval/choose_scouts.py` marks scouts and members.

Host families were chosen by greedy cover of a sample of 8,700 proteins (Arabidopsis, rice, fly, worm,
human) searched with all of Pfam, plus known multi-copy, pseudogene-forming and organelle families.

## The second set: what the first one missed
247 profiles (names ending in `.x<n>` or `.c<n>`) for the parts of transposon proteins that no earlier profile
found: GAG and envelope of plant and animal LTR elements, TNPA and other CACTA proteins, second proteins of
MULE, PIF and hAT elements, ORF1 and the C-terminus of LINEs, and proteins of Maverick, Helitron, P, Academ,
Kolobok, Zisupton, Dada, Sola, Zator, IS3EU, Crypton, DIRS and Penelope elements.
1. `eval/te_proteins.py` collects RepeatPeps, Dfam and Repbase (open reading frames of at least 120 residues,
   without the non-autonomous families of Repbase, named `-N<n>`).
2. `eval/extend_profiles.py` finds stretches of at least 80 residues that no present profile of the same order
   covers, clusters them within a class (25 % identity), and builds a profile from each cluster of five or more
   sequences **from at least three genera**; without that rule, related consensi of one genome gave "proteins"
   that were nothing but that family. Zinc knuckles are masked. Profiles that find other classes, or a
   Swiss-Prot host protein that no present profile explains better, are dropped. A second round (`curated`)
   starts from the proteins of RepeatPeps, each with its homologues from all sources (`.c` names).
3. `eval/judge_profiles.py` tests the pool on DNA (`eval/te_dna.py`, 10,738 consensi). 262 of 905 candidates came
   from open reading frames on the wrong strand and are dropped, as are those with any match in host genes of
   rice, citrus and fly that were not called transposons before. The rest is chosen by the number of 1.2-kb
   pieces in which nothing was found before: 5,529 on top of 24,503.
4. `eval/add_profiles.py` appends them. All are scouts.

The set shipped of the first two was made in several sittings: the rules on genera and on Repbase's non-autonomous families were
added after clustering and applied to the finished clusters, so a run from scratch gives slightly different
clusters and numbers. Swiss-Prot served as a filter only; nothing of it is included.

## The third set: enzymes of groups that Dfam hardly knows
24 profiles (names ending in `.r<n>`) for the enzymes of Tad1, of the R2 group (R2, R4, NeSL, Hero) and of Ginger, made from
Dfam and Repbase by `eval/build_profiles.py ... core` like the first set. Only clusters with sequences from at least three genera count, and
non-autonomous elements are left out. The RNase H of the R2 group is left out as well: it is close to that of host genes and to the second one of
plant Gypsy elements (Pfam RVT_3), and took the name from Gypsy families of sorghum and rice.

Before, 5 % of the Tad1 consensi of Repbase were named so, 55 % of the R2 group and 1 % of Ginger. With profiles made from the other half of the
genera it is 97 % and 95 %, and about 20 % for Ginger (counting only consensi that are in no older profile either). Ginger has the integrase of
Gypsy, and more than a third of these consensi are called that.

None of 99,572 host genes of human (chromosomes 1 and 19), fly, worm, *Arabidopsis*, rice and Citrus matches one of these profiles. This needs one rule in
`src/protein.rs`: a match to Ginger must cover a quarter of the profile, because its first part binds zinc, and the conserved host genes
NOL4L (human) and CG46301 (fly) have that part too. The rule costs the name of about one in five short pieces of Ginger.

## Without the species tested
`eval/hpc/holdout_profiles.sh ORDER` makes the own profiles once more from the public sources, without any sequence from
one order of species, from a larger group around it or from a virus (`eval/hpc/holdout_sources.py`, NCBI taxonomy); `refrain --profiles`
takes the result in place of the built-in set. With nothing left out the first set comes out as shipped, byte for byte (278 of
278), and so does the third when it is built on the first two as shipped; the second does not, for the reason above. `eval/hpc/trace_profiles.py` lists the orders that the sequences of each
profile come from (`profile_sequences.tsv`; `profile_members.tsv.gz` names the sequences of the second set). The older `eval/holdout_profiles.py` and `eval/build_profiles.py ... holdout-all` leave out *Oryza*,
*Citrus*, *Drosophila*, *Arabidopsis*, *Caenorhabditis* and human by name. Pfam models cannot be cleaned either way.
