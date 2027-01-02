# refrain

De novo repeat annotation in one step: a genome goes in, and a finished annotation comes out, with a classified repeat library and a soft-masked genome. It finds LTR and non-LTR retrotransposons, DNA transposons and MITEs, Helitrons, pararetroviruses, satellites and simple repeats. It is a single program with no external dependencies.

## Install
```bash
cargo build --release
```
The program is `target/release/refrain`. It needs Rust 1.88 or later and a processor with AVX2 (most since 2013). For other processors, remove the flag in `.cargo/config.toml`.

## Use
```bash
refrain -g genome.fasta -o results/genome
```
| Option | |
|---|---|
| `-g`, `--genome` | genome FASTA, plain or gzipped |
| `-o`, `--output` | prefix of the output files |
| `-t`, `--threads` | threads (default: all) |
| `-l`, `--library` | a library you already trust (names as `id#class`). It is used as it is, and only what it does not describe is discovered. One exception: entries without a class (`Unknown`) do not mask arrays that read as protein, because libraries often hold gene families that way |
| `--hmm` | extra HMMER3 profiles for classification, such as REXdb |
| `--profiles` | HMMER3 profiles to use in place of the built-in ones. `FILE.tsv` beside them gives class and role as in `assets/profiles.tsv` |
| `--min-confidence` | leave out families less likely than this to be real (default 0.8) |
| `--no-masked` | do not write the masked genome |
| `--force` | replace earlier results |

## Output
| File | |
|---|---|
| `.gff3` | the annotation. Pieces of one insertion share `Insertion`; `Nesting` counts the elements around it |
| `.out` | the repeats in RepeatMasker's format, for tools that read it or mask by it (without rows marked `Coding=yes`) |
| `.library.fasta` | consensus sequences as `id#class`, usable with RepeatMasker |
| `.families.tsv` | per family: size, copies, divergence, confidence and the evidence behind it |
| `.rejected.fasta` | families that were found but not trusted, with the reasons |
| `.summary.txt` | totals per class (without rows marked `Coding=yes`) |
| `.masked.fasta` | the genome with repeats in lower case |

Classes follow RepeatMasker (`LTR/Gypsy`, `DNA/hAT`, `RC/Helitron`, ...). `Unknown` means a real repeat family whose class the evidence does not settle. `Satellite` is for families of tandem arrays; `Tandem_repeat` is a local array that belongs to no satellite family. Arrays, simple repeats and low-complexity sequence that may belong to host genes are listed in the GFF3 file only, marked `Coding=yes`, and are not masked. When in doubt they stay visible, so many of them, above all single tandem arrays, lie outside genes.

Transposons with only one or two copies are reported when something shows that they are no host genes, such as a broken reading frame or a terminal repeat. In small assemblies and single chromosomes many are left out for this reason. They are in `.rejected.fasta`, and a lower `--min-confidence` brings some back.

## How it works
Copies of a repeat agree inside the element and stop agreeing at its ends. One engine recruits copies, extends them together and finds those ends for every type of repeat. Structure (terminal repeats, target site duplications, hairpins, tails, encoded proteins) then decides what an element is. Copy number alone is never taken as proof, which keeps gene families out. See [docs/DESIGN.md](docs/DESIGN.md) for the method, [docs/RESULTS.md](docs/RESULTS.md) for benchmarks and limits, and [docs/research](docs/research/SYNTHESIS.md) for the background.

## Tests
```bash
cargo test --release
```

## Credits
The built-in protein profiles come from Pfam, Dfam, RepeatPeps and the Repbase archive (CC0) and from the Citrus repeat library of Giraud et al. 2025 (doi:10.57745/ZVYEBU, Etalab 2.0). See [assets/PROFILES.md](assets/PROFILES.md).
