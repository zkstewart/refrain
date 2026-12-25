# Bundled protein profiles

`profiles.hmm.gz` holds HMMER3/f profiles (numbers cut to 3 decimals, comment and cut-off lines removed);
`profiles.tsv` gives for each its class, role, use (`scout`: always searched; `member`: tried only where a
scout of the same role has a match) and source. All sources may be redistributed.

| Source | Licence | Used for |
|---|---|---|
| Pfam 38.0 | CC0 1.0 | 170 transposable-element families (`eval/pfam_te.tsv`) and 273 families of multi-copy host genes and organelle genes (`eval/pfam_host.txt`, FAR1), unchanged |
| Dfam 4.0 curated consensus sequences | CC0 1.0 | translated and turned into own profiles (250 of the 278 use them) |
| Library of repeated sequences annotated in Citrus genomes v1 (Giraud et al. 2025, doi:10.57745/ZVYEBU; paper doi:10.1186/s12863-025-01321-6) | Etalab Open Licence 2.0 (compatible with CC BY 2.0): **credit the authors** | translated, as plant members of the own profiles (61 of the 278 use them) |

The `source` column of `profiles.tsv` states, per own profile, how many consensi it was built from and
whether they came from Dfam, Citrus or both. Nothing derived from REXdb, GyDB, Repbase or RepeatPeps is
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
