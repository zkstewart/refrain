# refrain: notes for working on this repository

De novo repeat annotator in Rust. `README.md` is for users, `docs/DESIGN.md` explains the method, `docs/RESULTS.md` holds benchmark results, `docs/research/` the literature with measured numbers and sources.

## Layout
- `src/pipeline.rs`: the order of the stages; start reading here. `src/main.rs`: arguments only.
- `src/family.rs`: the shared engine (recruit copies, extend them together, place boundaries, call a consensus). `src/align.rs`, `src/band.rs`: scoring and alignment. `src/index.rs`: k-mer index.
- Proposers: `tandem.rs`, `satellites.rs`, `ltr.rs`, `denovo.rs` (repeated k-mers), `lowcopy.rs` (proteins).
- Judges: `termini.rs` (ends, target site duplications, class), `protein.rs` (profile HMMs), `coding.rs` (selection), `confidence.rs` (is it a repeat at all), `relate.rs` (class from relatives), `ltrclass.rs` (composites taken apart, LTR elements without proteins), `library.rs` and `hotspots.rs` (redundancy, joining, chimeras, hidden insertions).
- `src/annotate.rs`: final search and labelling. `src/output.rs`: files.
- `eval/`: benchmarks. `data/`, `scratch/`, `tools/` and `incoming/` are local and not in git.

## Rules
- Results may not depend on thread count or hash order (`tests/cli.rs` checks this).
- Coordinates are global `u32`, 0-based, end-exclusive; convert with `Genome::local`.
- Null rates come from the data (decoys, permutation, local composition). Do not add fixed cutoffs where one can be measured.
- A reversed genome is no null for repeats: repeats, LTR pairs and inverted repeats survive reversal.
- Anything recursive needs a depth limit; worker threads have deep stacks because Rayon nests tasks.

## Testing
- `cargo test --release`: unit and command-line tests, under a minute.
- `eval/sims.sh BINARY OUTDIR`: simulated genomes with known truth, including one without repeats, which must stay at 0 bp. Run it after every change to a stage.
- `eval/bench.sh NAME OUTDIR [BINARY]`: a real genome against its reference (`dev2`, `citrus`, `rice`, `dm6`; keep `ce11` and `hg38` for final checks, not tuning).
- `eval/confusion.py` shows which families annotate a reference class; `eval/rejected.py` what kept and rejected families really are in a simulation.
- `eval/family_truth.py` lists the reference class at the copies of each family of a finished run; `examples/relabel.rs` names its families anew with the present profiles and rules, and `eval/protein_labels.py` scores the names. This takes seconds instead of a full run.
- Built-in profiles: `assets/PROFILES.md` says how they are made. Check any change on host genes (`eval/cds_fasta.py`, then `examples/protein.rs`).
- `eval/fit_confidence.py` refits `confidence.rs` from `REFRAIN_FEATURES=file` dumps or `examples/features.rs`.
- The Citrus reference lacks many real families and mislabels most SINEs; "false positives" there need checking before tuning against them.
