# Design of `refrain`

One genome in; one finished annotation, classified library and masked genome out. A single compiled
program with no external tools. Reasons and sources for the numbers are in `docs/research/`.

## Principle
Every family type is recognised by the same kind of proof: *independent copies agree inside the
element and stop agreeing at its ends*. Family-specific structure (LTR pair, TIR, TSD, hairpin,
poly-A, protein domains) decides what an element is and refines where it ends; copy number alone is
never proof. So there is one engine (`family.rs`: recruit, grow, place boundaries, call consensus)
and several cheap proposers that feed it.

## Stages
1. **Tandem** (`tandem.rs`): microsatellites by lag-matching; longer periods by recurring k-mers and
   lagged self-alignment. Reported, and hidden from later stages.
2. **LTR** (`ltr.rs`): direct-repeat pairs chained from short k-mers; scored by summed log-odds (edge
   change-points, terminal motif, anchored TSD, PBS, PPT, domains, copies sharing edges with
   different flanks). Accepted elements are excised and the search repeated, to reach nested hosts.
3. **Discovery** (`denovo.rs`): repeated k-mers of what is still unexplained, most frequent first.
4. **Termini and class** (`termini.rs`): on the genomic copies, a TSD permutation test, edge
   change-points, TIR, Helitron, tail and promoter tests; ends are moved to where evidence agrees.
5. **Protein** (`protein.rs`): built-in profile HMM search of consensi (and of the genome, to propose
   low-copy autonomous elements). Host-gene domains are evidence against.
6. **Library** (`library.rs`): merge redundant models, split chimeras, join fragments whose copies are
   repeatedly co-linear, reject duplications and host gene families.
7. **Annotation** (`annotate.rs`): search the library with the shared index, choose one label per base
   by maximum likelihood, join fragments across younger insertions, report nesting.
8. **Confidence**: thresholds are set on composition-matched decoy sequence, so each family has an
   estimated error rate.

## Rules
- Composition-corrected scores everywhere; null rates are computed from the data, not fixed.
- Copies with the same flanks are one insertion (haplotypes, segmental duplications).
- When evidence does not separate two classes, say "Unknown" (or the parent class), not a guess.
- Results do not depend on thread count.
