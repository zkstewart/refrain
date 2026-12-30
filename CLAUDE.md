# refrain: notes for working on this repository

De novo repeat annotator in Rust. `README.md` is for users, `docs/DESIGN.md` explains the method, `docs/RESULTS.md` holds benchmark results, `docs/research/` the literature with measured numbers and sources.

## Layout
- `src/pipeline.rs`: the order of the stages; start reading here. `src/main.rs`: arguments only.
- `src/family.rs`: the shared engine (recruit copies, extend them together, place boundaries, call a consensus). `src/align.rs`, `src/band.rs`: scoring and alignment. `src/index.rs`: k-mer index.
- Proposers: `tandem.rs`, `satellites.rs`, `ltr.rs`, `denovo.rs` (repeated k-mers, then a sensitive sweep of what is left), `lowcopy.rs` (proteins).
- Judges: `termini.rs` (ends, target site duplications, class), `protein.rs` (profile HMMs), `coding.rs` (selection), `codon.rs` (codon use learned from the genome), `confidence.rs` (is it a repeat at all), `relate.rs` (class from relatives), `ltrclass.rs` (composites taken apart, LTR elements without proteins), `library.rs` and `hotspots.rs` (redundancy, joining, chimeras, hidden insertions), `names.rs` (last word on names, after the annotation; cannot change the mask).
- `src/annotate.rs`: final search and labelling. Host genes are given back by `src/frames.rs` (tandem, simple and low-complexity rows, satellite families), `src/genes.rs` (genes and duplicated blocks inside families, also taken out of the library) and `src/exons.rs` (single pieces between exons), in this order. `src/output.rs`: files.
- `eval/`: benchmarks; `eval/hpc/`: the comparison with RepeatModeler2 on a cluster (`docs/BENCHMARK.md`). Never look at results of refrain on its sealed genomes while developing. `data/`, `scratch/`, `tools/` and `incoming/` are local and not in git.

## Rules
- Results may not depend on thread count or hash order (`tests/cli.rs` checks this).
- Coordinates are global `u32`, 0-based, end-exclusive; convert with `Genome::local`.
- Null rates come from the data (decoys, permutation, local composition). Do not add fixed cutoffs where one can be measured.
- A reversed genome is no null for repeats: repeats, LTR pairs and inverted repeats survive reversal.
- Global coordinates reach 2^32: write `a + (b - a) / 2`, never `(a + b) / 2`.
- Masking host genes is the worst error, because the output feeds gene prediction. Check `eval/cds.py` as well as F1.
- Codon scores depend on GC content and genome; use the measured `Codons::likely` and `sure`, no fixed cut-off.
- Anything recursive needs a depth limit; worker threads have deep stacks because Rayon nests tasks.

## Testing
- `cargo test --release`: unit and command-line tests, under a minute.
- `eval/sims.sh BINARY OUTDIR`: simulated genomes with known truth, including one without repeats, which must stay at 0 bp. Run it after every change to a stage.
- `eval/bench.sh NAME OUTDIR [BINARY]`: a real genome against its reference (`dev2`, `citrus`, `rice`, `dm6`; keep `ce11` and `hg38` for final checks, not tuning).
- `eval/confusion.py` shows which families annotate a reference class; `eval/rejected.py` what kept and rejected families really are in a simulation.
- `eval/family_truth.py` lists the reference class at the copies of each family of a finished run; `examples/relabel.rs` names its families anew with the present profiles and rules, `examples/names.rs` applies the last step of naming only, and `eval/protein_labels.py` scores the names. Judge naming on several runs with the sequences shuffled (`eval/hpc/disturb.py`), not on one. This takes seconds instead of a full run.
- Built-in profiles: `assets/PROFILES.md` says how they are made. Check any change on host genes (`eval/cds_fasta.py`, then `examples/protein.rs`).
- `eval/hpc/library_labels.py` checks the class names of a reference library by its own proteins. Run it before tuning names against a new reference: that of *Blumeria* called 21 complete LINEs Gypsy, MULE and so on. Judge a change to it on rice and Citrus, whose names are good.
- `eval/fit_confidence.py` refits `confidence.rs` from `REFRAIN_FEATURES=file` dumps or `examples/features.rs`.
- `eval/cds.py` prints two figures: interspersed repeats only, and "all masked", which is what the masked genome really hides. Judge changes by both. `docs/PLAN.md` holds the plan.
- `eval/cds.py` and `data/genes/*.host.bed` count host genes only (see `eval/gene_set.py`, `eval/conserved.py`, and `eval/more_repeats.py` for a second reference, needed in Arabidopsis); `eval/cutoff.py` sweeps the confidence cut-off of a finished run; `eval/hpc/disputed.py` and `judge.py` judge disputed sequence of two annotations blind; `eval/independent.py` (one-sided) asks a second tool about disputed sequence; `eval/edges.py` splits errors into edges and whole elements.
- `eval/fit_genes.py` checks the weights of `genes.rs` on the tables of `examples/genes.rs`. `examples/rare.rs` replays the judgement of rare elements, and `examples/satellites.rs` lists what speaks for satellite families being proteins.
- After a change to any feature in `confidence.rs`, dump features on all training genomes again and refit. Compare fits at a fixed cut-off, not only by AUC: calibration on small genomes shifts.
- The fly and worm references are our own RepeatMasker runs with Dfam 4.0 (`*.dfam4.out.gz`); the UCSC tracks are outdated.
- The Citrus reference lacks many real families and mislabels most SINEs; "false positives" there need checking before tuning against them.
