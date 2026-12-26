# How `refrain` works

One genome in; one finished annotation, classified library and masked genome out. A single compiled program with no external tools. The measurements and sources behind the numbers are in [research/](research/SYNTHESIS.md).

## Principle

Existing tools mostly either count copies (sensitive, but gene families and duplications pass) or search for structure (precise for some types, but short signals occur by chance everywhere). `refrain` asks one question of every candidate, whatever its type: **do independent copies agree inside the element and stop agreeing at its ends?**

- *Independent*: copies that share their flanks are one insertion that was duplicated, and count once.
- *Structure* (terminal repeats, target site duplications, tails, hairpins, encoded proteins) decides what an element is and where exactly it ends. It can also replace copies: one intact LTR element is proof enough.
- Copy number alone is never proof.

So there is one engine (`family.rs`), several cheap ways to propose candidates to it, and several independent judges.

## Stages

1. **Tandem repeats** (`tandem.rs`, `satellites.rs`). Microsatellites are runs of self-matches at a short lag. Longer periods are proposed by recurring k-mers and confirmed by aligning the sequence with itself one period on. Arrays that share a unit form satellite families. Arrays of two to four units stay available to later stages, because dispersed elements often land side by side. Repetitive proteins and arrays of genes are told from satellites later (step 12).
2. **Intact LTR elements** (`ltr.rs`). Pairs of repeats are chained from short spaced seeds. Both edges, the terminal motif, target site duplication, primer binding site and polypurine tract are fitted together and summed as log-odds; none is required. The threshold comes from the same fit at displaced positions. Accepted elements are cut out and the search repeated, which reaches the older elements they interrupt. Pairs that enclose a LINE or a transposase, or whose "LTR" occurs alone hundreds of times as often as in pairs, are discarded.
3. **Recurring sequence** (`denovo.rs`). K-mers of whatever is unexplained are taken most frequent first and grown into families: all copies are aligned at once to a consensus that is chosen base by base. Mismatches cost more when few copies remain, since a consensus fitted to three unrelated sequences still matches over half of them. Growth ends where many copies stop together, or where fewer than three remain. A second pass (`denovo::sweep`) takes 300 bp windows of what is still unexplained and searches each of them sensitively, which finds old families whose copies no longer share any long k-mer. Most of what it finds is not a repeat; that is left to stage 8.
4. **Ends and class** (`termini.rs`). The main test compares both flanks of each copy for a target site duplication, and measures chance by pairing the left flank of one copy with the right flank of another. That null contains composition, target preference and shared flanks without modelling them. Edges are placed by change point. Inverted repeats, Helitron ends, tails, truncation and promoter boxes add log-likelihood. Helitron2 elements (fly DINE-1) are known by the inverted copy of their first bases that lies 22 to 45 bases before their other end, with a hairpin behind it.
5. **Proteins** (`protein.rs`). A built-in profile search (Pfam, and profiles made from Dfam, RepeatPeps, Repbase and the Citrus library) tells superfamilies apart by domain order, and recognises host genes. Accessory proteins alone need stronger matches than enzymes, because host genes resemble them too.
6. **Library** (`library.rs`, `hotspots.rs`). Redundant models are merged, broken ones joined when their copies are repeatedly adjacent, and chimeras split. Insertions hidden inside a consensus are cut out when copies of the host exist without them (an *empty site*), or when the inner stretch has many times the copies of its surroundings and sharp edges.
7. **Rare elements** (`lowcopy.rs`). Transposon proteins in sequence that nothing explains.
8. **Is it a repeat at all?** (`confidence.rs`). A logistic model over 25 kinds of evidence, fitted to three reference annotations and to simulated genomes. What counts most is the number of *places*: copies near each other in the genome are one place, because duplicated genes tend to stay close and transposons do not. Other evidence for: hallmarks of structure, transposon proteins, and similarity to a family already proven (`kin`). Evidence against: host domains, splice signals exactly at both ends (copies of an exon), variation concentrated at third codon positions (`coding.rs`), and copies that read as coding sequence. For the last, a codon model (`codon.rs`) is learned from the long open reading frames of the genome itself; it compares pairs of codons with other sequence of the same GC content, so that GC-rich sequence as such does not look like a gene.
9. **Whose class is it?** (`ltrclass.rs`, `relate.rs`). A model known from one or two copies often contains other elements. Places that most copies do not cross divide models into parts. Each part gets its class from its own proteins, from parts of other models that it resembles, or from a neighbour with which copies connect it. Parts of another class become families of their own; a part that nothing connects is Unknown. Class passes between families only along such parts. Then ends are compared (`termini::pool`): deletion derivatives and families that lost one end resemble their relatives nowhere else, so each sharp end is matched with the ends of all families whose class is established. The score needed is measured on the same ends read backwards: at most 1 % of the names may arise by chance. Then comes similarity over at least half the length (`relate.rs`), unless a family holds a whole element of another class. LTR elements without proteins are finally compared with the classified ones of the same genome by primer, LTR ends and polypurine tract; the lead that a name needs comes from cross-validation in that genome, so a superfamily with fewer than about 20 known families is never given this way.
10. **Annotation** (`annotate.rs`). The library is searched against the genome with spaced seeds at three divergence levels. Each model's threshold comes from simulated sequence with the genome's own composition. One label per base is chosen by maximum likelihood, and pieces of one insertion are joined across younger ones. Last, a family whose consensus joins elements of several classes takes the class of the part that most of its annotated bases belong to, or none.
11. **Release of exons** (`exons.rs`). A copy of a transposon rarely lies between two exons and reads as an exon itself. Annotated pieces that read as coding on one strand, with unmasked coding sequence of that strand on both sides within 1.5 kb, are given back to the gene, unless the family encodes a transposon protein there.
12. **Repeats that belong to genes** (`frames.rs`). Zinc fingers, polyubiquitin, gene arrays and simple repeats inside exons are repeats, but hiding them hides the gene. Each array, simple repeat and low-complexity region is scored with the codon model of the genome: its best stretch in one frame, or a frame that runs through it into sequence on both sides. A stretch of identical units counts once, and copies that differ add what is new in them. A unit without whole codons is read in another frame every time, so only one copy counts. The score has to exceed what 1 % of sequence of that size reaches when read backwards. All arrays of one unit share one decision, taken before annotation: single zinc finger genes fail the test, and single arrays of a satellite pass it. There the bar rises with the number of satellite families, so that one genome in ten loses one by chance. A long open frame alone counts only where the arrays lie together, because some satellites have one: human ACRO1 keeps its frame open in 98 % of its bases.

## What seems to be new

The research found no reviewed tool that does the following:
- One engine and one index for discovery and annotation of every class.
- Empty sites *within one genome* as proof of a nested insertion, used to repair consensus sequences.
- Permuted flanks as the null for target site duplications.
- A confidence for every family that is separate from its class, and the rejected families with reasons.
- Codon-phased variation, splice signals at the ends and a codon model learned from the same genome as evidence that a family is a gene, and the release of single exons after annotation.

This is absence of evidence from a literature search, not proof of priority.

## Rules

- Scores are corrected for composition everywhere, and null rates are measured on the data.
- When evidence does not separate two classes, the answer is "Unknown" or the parent class.
- Results do not depend on the number of threads.
