//! Elements too rare for repetition to reveal: transposon proteins encoded in sequence that nothing
//! else explains. With three or more relatives a locus is grown into a family like any other;
//! otherwise only the coding part, which is all that is certain, becomes a model.
//!
//! Host genes that descend from transposons, or share a fold with their enzymes, look the same. What
//! sets them apart is that they live: their frame is intact, and their relatives are genes too. A model
//! is therefore kept only if the judge of all families accepts it, if most of its copies are
//! broken, or if it lies between the ends of a transposon, LTRs or inverted repeats with target sites,
//! more clearly than host genes do by chance.

use crate::codon::Codons;
use crate::family::*;
use crate::index::for_kmers;
use crate::ltr::LtrElement;
use crate::protein::{self, Db, Locus};
use crate::seq::*;
use crate::types::*;
use crate::{coding, confidence, library, pipeline, relate, termini};
use rayon::prelude::*;

/// Summed bits a locus needs. Half of them have to come from an enzyme or capsid that host genes do not
/// have as well.
const BITS: f32 = 60.0;
/// Bases of a domain that a copy must hold to say anything about it.
const PART: u32 = 90;

/// Breaks of the reading frame, and residues.
type State = (u32, u32);
fn state(db: &Db, dna: &[u8], domains: &[Domain]) -> State { let (v, n) = db.breaks(dna, domains); (v.len() as u32, n) }

/// The same for a locus. It is read in the genome itself, as cutting out what is masked would shift frames.
fn read(g: &Genome, db: &Db, l: &Locus) -> State {
    state(db, g.slice(l.iv), &l.domains.iter().map(|d| Domain { s: d.s - l.iv.s, e: d.e - l.iv.s, ..d.clone() }).collect::<Vec<_>>())
}

/// Breaks per residue in the domains of host genes, most of which live: errors of the assembly, and of
/// alignments across introns. Pseudogenes would spoil a mean, so the share without any break tells.
fn wear(g: &Genome, db: &Db, loci: &[Locus]) -> f64 {
    let v: Vec<State> = loci.par_iter().filter(|l| l.class == "host").map(|l| read(g, db, l)).collect();
    // some loci of the usual kind stand in where there are too few to learn from
    let (n, whole) = (v.len() as f64 + 16.0, v.iter().filter(|x| x.0 == 0).count() as f64 + 15.0);
    -(whole / n).ln() * n / (v.iter().map(|x| x.1 as f64).sum::<f64>() + 16.0 * 200.0)
}

/// Chance that a living gene shows `k` or more breaks when `mean` are expected.
fn alive(k: u32, mean: f64) -> f64 {
    let (mut t, mut s) = ((-mean).exp(), 0.0);
    for i in 0..k { s += t; t *= mean / (i + 1) as f64; }
    (1.0 - s).clamp(0.0, 1.0)
}

/// How sure it is that a family is dead: copies with two thirds of all residues are at least as broken as
/// that. A ruin does not speak for a gene next to it in the family.
fn dead(copies: &[State], wear: f64) -> f64 {
    let mut p: Vec<(f64, u32)> = copies.iter().map(|&(k, n)| (alive(k, wear * n as f64), n)).collect();
    p.sort_by(|a, b| a.0.total_cmp(&b.0));
    let all: u64 = p.iter().map(|x| x.1 as u64).sum();
    let mut seen = 0;
    for (p, n) in p { seen += n as u64; if seen * 3 > 2 * all { return 1.0 - p; } }
    0.0
}

/// Target sites of a kind of transposon with inverted repeats: possible lengths, and the sequence if fixed.
fn target(kind: &str) -> (&'static [usize], &'static [&'static [u8]]) {
    match kind {
        "TcMar" => (&[2], &[&[3, 0]]),
        "PIF" => (&[3], &[&[3, 0, 0], &[3, 3, 0]]),
        "PiggyBac" => (&[4], &[&[3, 3, 0, 0]]),
        "hAT" | "P" => (&[8], &[]),
        "MULE" => (&[8, 9, 10], &[]),
        "Merlin" => (&[8, 9], &[]),
        "CMC" => (&[2, 3, 5], &[]),
        _ => (&[], &[]),
    }
}
/// The kind of ends that elements of a class have, if they have any that can be told around a single locus.
fn kind(class: &str) -> Option<&str> {
    match class.split_once('/')? {
        ("LTR", _) => Some("LTR"),
        ("DNA", c) => c.split('-').next().filter(|k| !target(k).0.is_empty()),
        _ => None,
    }
}

const K: usize = 8;
/// Where each 8-mer of a sequence starts.
fn words(s: &[u8]) -> Vec<Vec<u32>> {
    let mut at = vec![vec![]; 1 << (2 * K)];
    for_kmers(s, 0..(s.len() + 1).saturating_sub(K), K, |i, x| at[x].push(i as u32));
    at
}

/// Best inverted repeat between `l`, indexed in `at`, and the reverse complement `r` of what follows a
/// locus, with a duplicated target site of `kind` outside it: matches of both, less mismatches.
fn inverted(l: &[u8], at: &[Vec<u32>], r: &[u8], kind: &str) -> i32 {
    let (sizes, site) = target(kind);
    let mut best = 0;
    let mut seen = std::collections::HashSet::new();
    for_kmers(r, 0..(r.len() + 1).saturating_sub(K), K, |j, x| for &i in &at[x] {
        let (mut i, mut j) = (i as usize, j);
        while i > 0 && j > 0 && l[i - 1] == r[j - 1] && l[i - 1] < 4 { i -= 1; j -= 1; }
        if !seen.insert((i, j)) { continue; }
        // the repeat seems to go on where target sites match by chance or, like TTAA, always
        for (i, j) in (0..7).map(|k| (i + k, j + k)) {
            let (mut s, mut top) = (0, 0);
            for (a, b) in l[i..].iter().zip(&r[j..]) { s += if a == b && *a < 4 { 1 } else { -2 }; top = top.max(s); if s < top - 6 { break; } }
            for &t in sizes.iter().filter(|&&t| i >= t && j >= t) {
                let (a, b) = (&l[i - t..i], revcomp(&r[j - t..j]));
                let miss = a.iter().zip(&b).filter(|(x, y)| x != y || **x > 3).count();
                if miss <= t / 8 && (site.is_empty() || site.contains(&a)) { best = best.max(top + t as i32 - 3 * miss as i32); }
            }
        }
    });
    best
}

/// Bits of evidence that a pair of repeats around an intact locus are its LTRs. These are the same when an
/// element inserts, and one with an intact frame is young; copies of some other family differ by its age.
fn pair(e: &LtrElement) -> f32 {
    let (young, old) = (0.02f32, 0.2f32);
    e.score + e.ltr5.len() as f32 * (e.ident * ((1.0 - young) / (1.0 - old)).log2() + (1.0 - e.ident) * (young / old).log2())
}

/// How clearly a locus lies between the ends of an element, for each kind of them.
fn between(g: &Genome, l: Iv, kinds: &[&str], pairs: &[LtrElement]) -> Vec<f32> {
    const REACH: u32 = 4000;
    let b = g.bounds(l.s);
    let left = g.slice(Iv::new(l.s.saturating_sub(REACH).max(b.s), l.s));
    let right = revcomp(g.slice(Iv::new(l.e, l.e.saturating_add(REACH).min(b.e))));
    let at = words(left);
    kinds.iter().map(|&k| match k {
        "LTR" => pairs.iter().filter(|p| p.ltr5.e <= l.s && l.e <= p.ltr3.s).map(pair).fold(0.0, f32::max),
        _ => inverted(left, &at, &right, k) as f32,
    }).collect()
}

/// How sure it is for each locus that it lies between the ends of an element. Genes have repeats on both
/// sides as well, such as other elements and copies of themselves, so what counts is whether any of the
/// loci would score as well if all of them were genes like those in `hosts`.
fn ends(g: &Genome, loci: &[(Iv, &str)], hosts: &[Iv], pairs: &[LtrElement]) -> Vec<f64> {
    let kinds: Vec<&str> = loci.iter().filter_map(|l| kind(l.1)).collect::<std::collections::BTreeSet<_>>().into_iter().collect();
    let null: Vec<Vec<f32>> = hosts.par_iter().map(|&l| between(g, l, &kinds, pairs)).collect();
    let p: Vec<Option<f64>> = loci.par_iter().map(|&(l, class)| {
        let k = kinds.iter().position(|&k| Some(k) == kind(class))?;
        let own = between(g, l, &kinds[k..=k], pairs)[0];
        Some((1 + null.iter().filter(|v| v[k] >= own).count()) as f64 / (1 + null.len()) as f64)
    }).collect();
    // what one gene in ten shows is no proof for a single locus either
    let n = p.iter().flatten().count().max(10) as f64;
    p.iter().map(|x| x.map_or(0.0, |x| (1.0 - x * n).max(0.0))).collect()
}

/// A locus made into a model, with what is needed to judge it.
struct Candidate { m: Model, copies: Vec<Copy>, states: Vec<State>, grown: bool }

/// `mask` covers all sequence already explained; growth must not run into it, or the model would
/// take over the neighbouring family. `known` are the accepted families, `pairs` all that may be pairs of
/// LTRs. Returns the models that are repeats with a confidence of at least `min`, and the rest.
#[allow(clippy::too_many_arguments)]
pub fn propose(f: &Finder, db: &Db, mask: &Mask, tandem: &Mask, known: &[Model], pairs: &[LtrElement], codons: Option<&Codons>, min: f32) -> (Vec<Model>, Vec<Model>) {
    let g = f.g;
    let all = protein::loci(g, &db.search_genome(g, Some(mask), 1e-4), 3000);
    let wear = wear(g, db, &all);
    let hosts: Vec<Iv> = all.iter().filter(|l| l.class == "host").map(|l| l.iv).collect();
    let bits = |l: &Locus, ok: fn(&Domain) -> bool| l.domains.iter().filter(|d| ok(d)).map(|d| d.bits).sum::<f32>();
    let loci: Vec<Locus> = all.into_iter()
        .filter(|l| l.class != "host" && l.class != "Unknown" && l.confidence >= 0.5 && l.iv.len() <= 15_000)
        .filter(|l| bits(l, |d| d.role != "host") >= BITS && bits(l, |d| protein::core(d) && protein::telling(d)) >= BITS / 2.0 && !l.domains.iter().any(|d| d.role == "host" && d.bits > 25.0))
        .collect();
    let so = SearchOpts::default();
    let go = GrowOpts { max_len: 15_000, ..Default::default() };
    let v: Vec<Candidate> = loci.par_iter().with_max_len(1).map(|l| {
        // between the domains there may be copies of other elements, already explained
        let mut seed: Vec<u8> = (l.iv.s..l.iv.e).filter(|&p| !mask.get(p as usize)).map(|p| g.codes[p as usize]).collect();
        if l.rev { seed = revcomp(&seed); }
        let whole = g.get(l.iv, l.rev);
        // a gene is not judged by the repeats in its introns
        let copies = |m: &Model| -> (Vec<Domain>, Vec<Copy>) {
            let dom: Vec<Domain> = protein::best(&m.domains).into_iter().filter(|d| d.class != "host").collect();
            let need: Vec<(u32, Vec<Iv>)> = dom.iter().map(|d| (PART.min(d.e - d.s), db.coding(&m.cons, d))).collect();
            let v = library::find(f, &m.cons, Some(tandem)).0.into_iter().filter(|c| need.iter().any(|(n, v)| v.iter().map(|x| x.overlap(&Iv::new(c.qs, c.qe))).sum::<u32>() >= *n)).collect();
            (dom, v)
        };
        let fam = f.build(if seed.len() == whole.len() { &whole } else { &seed }, Some(mask), &so, &go, false)
            .filter(|x| x.copies.len() >= 3 && x.cons.len() >= seed.len() / 2 && f.independent_support(x, 1e-3) >= 3)
            .map(|x| pipeline::describe(f, db, String::new(), &x, tandem)).map(|m| { let c = copies(&m); (m, c) }).filter(|x| x.1.1.len() >= 3);
        let grown = fam.is_some();
        let (mut m, (dom, copies)) = fam.map(|(m, c)| (Model { class: if m.class == "host" { m.class } else { l.class.clone() }, ..m }, c)).unwrap_or_else(|| {
            let m = Model { id: String::new(), class: l.class.clone(), domains: db.search(&seed, 1e-3, 1e6), cons: seed, parts: vec![], ev: Evidence { independent: 1, ..Default::default() }, period: None };
            let c = copies(&m);
            (m, c)
        });
        // the locus itself may be found in pieces, and is judged as a whole
        let mut states: Vec<State> = copies.iter().filter(|c| grown || c.iv.overlap(&l.iv) == 0).take(200).map(|c| {
            let at = |q: u32| { let p = c.locate(q); if c.rev { c.iv.e - p } else { p - c.iv.s } };
            state(db, &g.get(c.iv, c.rev), &dom.iter().filter(|d| c.qe.min(d.e) >= c.qs.max(d.s) + PART).map(|d| Domain { s: at(d.s.max(c.qs)), e: at(d.e.min(c.qe)), ..d.clone() }).collect::<Vec<_>>())
        }).collect();
        if !grown {
            states.push(read(g, db, l));
            if copies.len() >= 2 { m.ev = termini::examine(f, &Family { cons: m.cons.clone(), copies: copies.clone(), searched: 1.0, left: Boundary::default(), right: Boundary::default() }, tandem).ev; }
        }
        m.ev.notes.push(if grown { "grown from coding sequence" } else { "coding part of a rare element" }.into());
        Candidate { m, copies, states, grown }
    }).collect();
    let n = v.len();
    let single: Vec<(Iv, &str)> = loci.iter().zip(&v).filter(|x| !x.1.grown).map(|(l, _)| (l.iv, &l.class[..])).collect();
    let mut placed = ends(g, &single, &hosts, pairs).into_iter();
    let placed: Vec<f64> = v.iter().map(|c| if c.grown { 0.0 } else { placed.next().unwrap() }).collect();
    let lib: Vec<Model> = v.iter().map(|x| x.m.clone()).chain(known.iter().cloned()).collect();
    let new: Vec<bool> = (0..lib.len()).map(|i| i < n).collect();
    let sure: Vec<bool> = lib.iter().zip(&new).map(|(m, n)| !n && confidence::proven(m)).collect();
    let kin = relate::links(&lib, &new, &sure, g.gc());
    let mut v: Vec<Model> = v.into_par_iter().zip(kin).zip(placed).with_max_len(1).map(|((Candidate { mut m, copies, states, .. }, kin), ends)| {
        let broken = states.iter().filter(|s| s.0 > 0).count();
        let share = confidence::coding_share(g, codons, &copies);
        // genes that descend from transposons are related to them as well
        let kin = kin.first().filter(|_| broken > 0 || share < 0.5);
        let x = confidence::features(g, &m, &copies, coding::selection(g, &m.cons, &copies).llr, share, kin);
        let (like, dead) = (confidence::probability(&x), dead(&states, wear));
        m.ev.confidence = like.max(dead as f32).max(ends as f32);
        m.ev.notes.push(format!("reading frame broken in {broken} of {} copies", states.len()));
        if ends >= min as f64 { m.ev.notes.push(format!("between {} of its own", if m.class.starts_with("LTR") { "LTRs" } else { "inverted repeats with target sites" })); }
        if m.class == "host" { m.ev.notes.push("has proteins of host genes".into()); }
        else if m.ev.confidence < min { m.ev.notes.push(format!("may be a host gene: {like:.2} as a repeat, {dead:.2} as a dead one, {ends:.2} by its ends")); }
        m
    }).collect();
    // one model per group of relatives, the longest speaking for the rest
    v.sort_by(|a, b| b.cons.len().cmp(&a.cons.len()).then_with(|| a.cons.cmp(&b.cons)));
    let good: Vec<bool> = v.iter().map(|m| m.class != "host" && m.ev.confidence >= min).collect();
    let all = vec![true; n];
    let links = relate::links(&v, &all, &all, g.gc());
    let mut keep = vec![true; n];
    for i in 0..n { if links[i].iter().any(|l| l.b < i && keep[l.b] && good[l.b] == good[i] && l.cover >= 0.8) { keep[i] = false; } }
    let (mut yes, mut no) = (vec![], vec![]);
    for ((m, good), keep) in v.into_iter().zip(good).zip(keep) { if keep { if good { yes.push(m) } else { no.push(m) } } }
    for (i, m) in yes.iter_mut().chain(&mut no).enumerate() { m.id = format!("rare{}", i + 1); }
    (yes, no)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::align::Scoring;
    use crate::index::KmerIndex;
    use crate::protein::tests::{encoding, gene, DB};

    /// Loci with 20 kb of random sequence after each, host genes with 10 kb, and masked stretches, judged
    /// without other families or a codon model.
    #[derive(Default)]
    struct Test { s: Vec<u8>, at: Vec<Iv>, masked: Vec<Iv> }
    impl Test {
        fn new(r: &mut Rng, hosts: &[Vec<u8>]) -> Test {
            let mut t = Test { s: r.seq(60_000), ..Default::default() };
            for h in hosts { t.s.extend(h); t.s.extend(r.seq(10_000)); }
            t
        }
        fn add(&mut self, r: &mut Rng, x: &[u8]) -> Iv {
            let s = 64 + self.s.len() as u32;
            self.s.extend(x); self.s.extend(r.seq(20_000));
            self.at.push(Iv::new(s, s + x.len() as u32));
            self.at[self.at.len() - 1]
        }
        fn run(&self, min: f32) -> (Vec<Model>, Vec<Model>) {
            let g = Genome::from_seqs(&[("t".into(), self.s.clone())]);
            let ix = KmerIndex::build(&g, 10, None);
            let f = Finder { g: &g, ix: &ix, sc: Scoring::new(0.18, 0.5) };
            let none = Mask::new(g.span());
            let mut mask = none.clone();
            for m in &self.masked { mask.set(*m); }
            let pairs = crate::ltr::find(&g, &f.sc, &none, &Default::default());
            let (yes, no) = propose(&f, &DB, &mask, &none, &[], &pairs, None, min);
            assert!(yes.iter().all(|m| m.ev.confidence >= min) && no.iter().all(|m| m.class == "host" || m.ev.confidence < min));
            (yes, no)
        }
        /// Whether each locus was kept (1), left out (0) or neither (-1).
        fn verdicts(&self, min: f32) -> Vec<i32> {
            let (yes, no) = self.run(min);
            let g = Genome::from_seqs(&[("t".into(), self.s.clone())]);
            let ix = KmerIndex::build(&g, 10, None);
            let f = Finder { g: &g, ix: &ix, sc: Scoring::new(0.18, 0.5) };
            let on = |v: &[Model], l: &Iv| v.iter().any(|m| f.search(&m.cons, None, &SearchOpts::default()).0.iter().any(|c| c.iv.overlap(l) > 100));
            self.at.iter().map(|l| if on(&yes, l) { 1 } else { on(&no, l) as i32 - 1 }).collect()
        }
    }
    fn hosts(r: &mut Rng, n: usize) -> Vec<Vec<u8>> { (0..n).map(|_| gene("host", "host", r)).collect() }
    fn stop(g: &mut [u8], at: usize) { g[at / 3 * 3..at / 3 * 3 + 3].copy_from_slice(&[3, 0, 0]); }
    /// Stop codons at a fifth, two and four fifths of a gene.
    fn broken(mut g: Vec<u8>) -> Vec<u8> { let n = g.len() / 5; for k in [1, 2, 4] { stop(&mut g, k * n); } g }
    /// A gene between two sequences, 300 bases from each.
    fn within(l: &[u8], g: &[u8], e: &[u8], r: &mut Rng) -> Vec<u8> { [l, &r.seq(300), g, &r.seq(300), e].concat() }

    #[test]
    fn a_living_gene_is_no_element_and_a_dead_one_is() {
        let mut r = Rng(31);
        let mut t = Test::new(&mut r, &[]);
        let x = gene("LTR/Copia", "INT", &mut r); t.add(&mut r, &x);
        let x = broken(gene("LTR/Copia", "RT", &mut r)); t.add(&mut r, &x);
        // two genes of one family and the ruin of a third, whose copies they are
        let kin = gene("LTR/Gypsy", "RT", &mut r);
        for x in [&kin, &kin, &broken(kin.clone())] { t.add(&mut r, x); }
        assert_eq!(t.verdicts(0.8), [0, 1, 0, 0, 0]);
    }

    #[test]
    fn ends_count_where_they_stand_out_from_those_around_genes() {
        let mut r = Rng(34);
        let (tir, site) = (r.seq(24), r.seq(8));
        let hat = within(&[&site[..], &tir].concat(), &gene("DNA/hAT", "TPase", &mut r), &[revcomp(&tir), site].concat(), &mut r);
        let ltr = [encode(b"TG"), r.seq(300), encode(b"CA")].concat();
        let site = r.seq(5);
        let copia = within(&[&site[..], &ltr].concat(), &gene("LTR/Copia", "RT", &mut r), &[&ltr[..], &site].concat(), &mut r);
        // two copies of an old family differ too much to be the LTRs of a living element
        let old = r.mutate(&ltr, 0.2, 0.0);
        let gypsy = within(&ltr, &gene("LTR/Gypsy", "RT", &mut r), &old, &mut r);
        // unrelated elements and simple repeats look like ends of a mariner, which has TA for a target
        let ta = [3, 0].repeat(8);
        let (one, end) = (r.seq(30), r.seq(30));
        let mite = [&[3, 0][..], &one, &r.seq(100), &end, &[3, 0]].concat();
        let around = [(ta.clone(), ta), (mite.clone(), revcomp(&mite))];
        let few = hosts(&mut r, 60);
        let many: Vec<Vec<u8>> = few.iter().enumerate().map(|(i, h)| match around.get(i % 4) { Some((a, b)) => within(a, h, b, &mut r), None => h.clone() }).collect();
        let tc: Vec<Vec<u8>> = around.iter().map(|(a, b)| within(a, &gene("DNA/TcMar", "TPase", &mut r), b, &mut r)).collect();
        let mut t = Test::new(&mut r, &many);
        for x in [&hat, &copia, &gypsy, &tc[0]] { t.add(&mut r, x); }
        assert_eq!(t.verdicts(0.8), [1, 1, 0, 0]);
        let mut t = Test::new(&mut r, &many);
        t.add(&mut r, &tc[1]);
        assert_eq!(t.verdicts(0.8), [0]);
        // without genes to compare with nothing is known
        let mut t = Test::new(&mut r, &[]);
        t.add(&mut r, &hat);
        assert_eq!(t.verdicts(0.8), [0]);
    }

    #[test]
    fn the_more_loci_the_clearer_must_ends_be() {
        let mut r = Rng(35);
        let mut s = r.seq(5000);
        let (tir, mut at) = (r.seq(20), vec![]);
        for i in 0..70 {
            // one of 49 host genes and one of the loci have inverted repeats
            let x = if i % 50 == 5 { within(&[&[3, 0], &tir[..]].concat(), &[], &[&revcomp(&tir)[..], &[3, 0]].concat(), &mut r) } else { r.seq(600) };
            let p = 64 + s.len() as u32 + 300;
            at.push(Iv::new(p, p + 44)); s.extend(x); s.extend(r.seq(9000));
        }
        let g = Genome::from_seqs(&[("t".into(), s)]);
        let go = |n: usize, class: &'static str| ends(&g, &at[55 - n / 2..55 + n - n / 2].iter().map(|&l| (l, class)).collect::<Vec<_>>(), &at[..49], &[])[n / 2];
        assert!((go(1, "DNA/TcMar") - 0.6).abs() < 1e-9 && (go(10, "DNA/TcMar-Tc1") - 0.6).abs() < 1e-9 && (go(20, "DNA/TcMar") - 0.2).abs() < 1e-9);
        assert!(go(1, "LINE/L1") == 0.0 && go(1, "DNA/Maverick") == 0.0);
    }

    #[test]
    fn target_sites_are_required() {
        let mut r = Rng(36);
        let tir = r.seq(20);
        let score = |site: &[u8], kind: &str, r: &mut Rng| {
            let (l, e) = ([&r.seq(100)[..], &[1], site, &tir, &r.seq(50)].concat(), [&r.seq(50)[..], &revcomp(&tir), site, &[1], &r.seq(100)].concat());
            inverted(&l, &words(&l), &revcomp(&e), kind)
        };
        for (kind, good, bad) in [("TcMar", &b"TA"[..], &b"TC"[..]), ("PIF", b"TTA", b"TGA"), ("PIF", b"TAA", b"CAA"), ("PiggyBac", b"TTAA", b"TTGA")] {
            assert!(score(&encode(good), kind, &mut r) >= 20 + good.len() as i32, "{kind}");
            assert!(score(&encode(bad), kind, &mut r) < 20, "{kind}");
        }
        assert!(score(&encode(b"ACGGTCAT"), "hAT", &mut r) >= 28 && score(&[], "hAT", &mut r) < 20);
    }

    #[test]
    fn what_is_masked_in_a_gene_does_not_break_it() {
        let mut r = Rng(37);
        let (a, mut b) = (gene("LTR/Copia", "RT", &mut r), gene("LTR/Gypsy", "RT", &mut r));
        let mut t = Test::new(&mut r, &[]);
        let l = t.add(&mut r, &a);
        t.masked.push(Iv::new(l.s + 301, l.s + 321));
        // a stop codon beside an insertion is seen only when both sides are read together
        let n = b.len() / 6 * 3;
        stop(&mut b, n + 51);
        let b = [&b[..n], &r.seq(300), &b[n..]].concat();
        let l = t.add(&mut r, &b);
        t.masked.push(Iv::new(l.s + n as u32, l.s + n as u32 + 300));
        assert_eq!(t.verdicts(0.8), [0, 1]);
    }

    #[test]
    fn repeats_in_introns_do_not_condemn_a_gene() {
        let mut r = Rng(38);
        let (g, x) = (gene("LTR/Copia", "RT", &mut r), r.seq(400));
        let n = g.len() / 6 * 3;
        let mut t = Test::new(&mut r, &[]);
        for _ in 0..12 { let x = r.mutate(&x, 0.08, 0.01); t.add(&mut r, &x); }
        let p = [&g[..n], &[2, 3, 0, 0, 2, 3], &r.seq(60), &x, &r.seq(60), &[1, 0, 2], &g[n..]].concat();
        t.add(&mut r, &p);
        let (yes, no) = t.run(0.8);
        assert_eq!((yes.len(), no.len()), (0, 1));
    }

    #[test]
    fn a_family_of_host_genes_is_none_of_transposons() {
        let mut r = Rng(42);
        let mut t = Test::new(&mut r, &[]);
        // a small domain of a transposon, and far more of a host gene in one frame after it
        let unit = [gene("DNA/hAT", "TPase", &mut r)[..450].to_vec(), r.seq(60), gene("host", "host", &mut r)].concat();
        for _ in 0..5 { let x = r.mutate(&unit, 0.02, 0.0); t.add(&mut r, &x); }
        let (yes, no) = t.run(0.0);
        assert!(yes.is_empty() && no.len() == 1 && no[0].class == "host", "{:?}", yes.iter().chain(&no).map(|m| (&m.class, &m.ev.notes)).collect::<Vec<_>>());
    }

    #[test]
    fn folds_shared_with_hosts_make_no_locus() {
        let mut r = Rng(39);
        let mut t = Test::new(&mut r, &[]);
        for n in ["PIF1", "HEL.RC_Helitron.1"] { let x = broken(encoding(n, &mut r)); t.add(&mut r, &x); }
        assert_eq!(t.verdicts(0.8), [-1, 1]);
    }

    #[test]
    fn frames_must_be_worse_than_those_of_genes() {
        let mut r = Rng(40);
        let mut x = gene("LTR/Copia", "RT", &mut r);
        let n = x.len() / 2;
        stop(&mut x, n);
        let good = hosts(&mut r, 30);
        // an assembly full of errors
        let bad: Vec<Vec<u8>> = good.iter().map(|h| { let mut h = h.clone(); let n = h.len() / 2; stop(&mut h, n); h }).collect();
        for (h, kept) in [(good, 1), (bad, 0)] {
            let mut t = Test::new(&mut r, &h);
            t.add(&mut r, &x);
            assert_eq!(t.verdicts(0.8), [kept]);
        }
    }

    #[test]
    fn a_gene_left_out_does_not_speak_for_a_relative_that_is_kept() {
        let mut r = Rng(41);
        let (tir, site) = (r.seq(24), r.seq(8));
        let g = gene("DNA/hAT", "TPase", &mut r);
        let h = hosts(&mut r, 60);
        let mut t = Test::new(&mut r, &h);
        t.add(&mut r, &g);
        let x = within(&[&site[..], &tir].concat(), &g[..g.len() / 30 * 27], &[revcomp(&tir), site].concat(), &mut r);
        t.add(&mut r, &x);
        let (yes, no) = t.run(0.8);
        assert_eq!((yes.len(), no.len()), (1, 1));
        assert!(yes[0].cons.len() < no[0].cons.len());
    }

    #[test]
    fn min_confidence_applies() {
        let mut r = Rng(32);
        let mut t = Test::new(&mut r, &[]);
        let mut g = gene("LTR/Copia", "RT", &mut r);
        let n = g.len() / 2;
        stop(&mut g, n);
        t.add(&mut r, &g);
        assert_eq!((t.verdicts(0.8), t.verdicts(0.999)), (vec![1], vec![0]));
    }

    #[test]
    fn relatives_among_transposons_do_not_condemn_living_genes() {
        let mut r = Rng(33);
        // most codons may end in C, which the genes of this genome prefer, and all of those in T as well
        let mut a = gene("LTR/Copia", "RT", &mut r);
        for i in (2..a.len()).step_by(3) { if a[i] == 3 { a[i] = 1; } }
        let copy = |r: &mut Rng| { let mut b = a.clone(); for i in (2..b.len()).step_by(3) { if b[i] == 1 && r.below(3) == 0 { b[i] = 3; } } b };
        let known = Model { id: "t".into(), class: "LTR/Copia".into(), domains: DB.search(&a, 1e-3, 1e6), cons: r.mutate(&a, 0.1, 0.0), parts: vec![], ev: Evidence::default(), period: None };
        assert!(confidence::proven(&known));
        let mut s = r.seq(5000);
        for _ in 0..100 { s.extend(crate::codon::tests::gene(&mut r, 400)); s.extend(r.seq(3000)); }
        for _ in 0..3 { s.extend(copy(&mut r)); s.extend(r.seq(60_000)); }
        let g = Genome::from_seqs(&[("t".into(), s)]);
        let (ix, none) = (KmerIndex::build(&g, 10, None), Mask::new(g.span()));
        let f = Finder { g: &g, ix: &ix, sc: Scoring::new(0.18, 0.5) };
        let codons = Codons::train(&g, &none);
        assert!(codons.is_some());
        let (yes, no) = propose(&f, &DB, &none, &none, &[known], &[], codons.as_ref(), 0.5);
        assert_eq!((yes.len(), no.len()), (0, 1));
    }

    #[test]
    fn most_residues_have_to_be_in_broken_copies() {
        let wear = 1e-4;
        assert!(dead(&[(3, 200)], wear) > 0.99);
        assert!(dead(&[(3, 200), (0, 40)], wear) > 0.99);
        assert_eq!(dead(&[(3, 200), (0, 105)], wear), 0.0);
        assert_eq!(dead(&[(0, 200)], wear), 0.0);
        assert_eq!(dead(&[], wear), 0.0);
        // one break in a long protein may be an error
        assert!(dead(&[(1, 150)], wear) > 0.98 && dead(&[(1, 3000)], wear) < 0.8);
        assert!((alive(1, 0.1) - 0.0952).abs() < 1e-3 && alive(0, 5.0) == 1.0);
    }
}
