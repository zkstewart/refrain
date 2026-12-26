//! Elements too rare for repetition to reveal: transposon proteins encoded in sequence that nothing
//! else explains. With three or more relatives a locus is grown into a family like any other;
//! otherwise only the coding part, which is all that is certain, becomes a model.
//!
//! Host genes that descend from transposons, or share a fold with their enzymes, look the same. What
//! sets them apart is that they live: their frame is intact, and their relatives are genes too. A model
//! is therefore kept only if the judge of all families accepts it, if most of its copies are
//! broken, or if it lies between the inverted repeats and target sites of a transposon.

use crate::codon::Codons;
use crate::family::*;
use crate::index::for_kmers;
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

/// Breaks per residue in the domains of host genes, most of which live: errors of the assembly, and of
/// alignments across introns. Pseudogenes would spoil a mean, so the share without any break tells.
fn wear(g: &Genome, db: &Db, loci: &[Locus]) -> f64 {
    let v: Vec<State> = loci.par_iter().filter(|l| l.class == "host").map(|l| {
        state(db, g.slice(l.iv), &l.domains.iter().map(|d| Domain { s: d.s - l.iv.s, e: d.e - l.iv.s, ..d.clone() }).collect::<Vec<_>>())
    }).collect();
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

/// Target site of a transposon with inverted repeats: its possible lengths, and its sequence if fixed.
fn target(class: &str) -> (&'static [usize], &'static [&'static [u8]]) {
    match class.strip_prefix("DNA/").map(|c| c.split('-').next().unwrap()) {
        Some("TcMar") => (&[2], &[&[3, 0]]),
        Some("PIF") => (&[3], &[&[3, 0, 0], &[3, 3, 0]]),
        Some("PiggyBac") => (&[4], &[&[3, 3, 0, 0]]),
        Some("hAT" | "P") => (&[8], &[]),
        Some("MULE") => (&[8, 9, 10], &[]),
        Some("Merlin") => (&[8, 9], &[]),
        Some("CMC") => (&[2, 3, 5], &[]),
        _ => (&[], &[]),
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
/// locus, with a duplicated target site of `class` outside it: matches of both, less mismatches.
fn inverted(l: &[u8], at: &[Vec<u32>], r: &[u8], class: &str) -> i32 {
    let (sizes, site) = target(class);
    let mut best = 0;
    let mut seen = std::collections::HashSet::new();
    for_kmers(r, 0..(r.len() + 1).saturating_sub(K), K, |j, x| for &i in &at[x] {
        let (mut i, mut j) = (i as usize, j);
        while i > 0 && j > 0 && l[i - 1] == r[j - 1] && l[i - 1] < 4 { i -= 1; j -= 1; }
        if !seen.insert((i, j)) { continue; }
        // target sites can match by chance as if the repeat went on
        for (i, j) in (0..4).map(|k| (i + k, j + k)) {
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

/// Chance that what follows some other place would match what precedes a locus as well as its own
/// surroundings do.
fn ends(g: &Genome, l: Iv, class: &str) -> f64 {
    const REACH: u32 = 4000;
    const OTHERS: usize = 200;
    if target(class).0.is_empty() { return 1.0; }
    let after = |p: u32| revcomp(g.slice(Iv::new(p, p.saturating_add(REACH).min(g.bounds(p).e).max(p))));
    let left = g.slice(Iv::new(l.s.saturating_sub(REACH).max(g.bounds(l.s).s), l.s));
    let at = words(left);
    let own = inverted(left, &at, &after(l.e), class);
    let mut v: Vec<i32> = (1..=OTHERS).map(|i| inverted(left, &at, &after((g.span() as u64 * i as u64 / (OTHERS as u64 + 1)) as u32), class)).collect();
    v.sort_unstable();
    // best scores follow a Gumbel distribution. Its quantiles are not disturbed by the few places with
    // repeats that lie on both sides; its scale is at least that of matching random bases
    let (mid, high) = (v[OTHERS / 2] as f64, v[OTHERS * 9 / 10] as f64);
    let (q50, q90) = (0.3665, 2.2504);
    let scale = ((high - mid) / (q90 - q50)).max(1.0 / 4f64.ln());
    -(-(-(own as f64 - mid) / scale - q50).exp()).exp_m1()
}

/// A locus made into a model, with what is needed to judge it.
struct Candidate { m: Model, copies: Vec<Copy>, states: Vec<State>, ends: f64 }

/// `mask` covers all sequence already explained; growth must not run into it, or the model would
/// take over the neighbouring family. `known` are the accepted families. Returns the models that are
/// repeats with a confidence of at least `min`, and the rest.
pub fn propose(f: &Finder, db: &Db, mask: &Mask, tandem: &Mask, known: &[Model], codons: Option<&Codons>, min: f32) -> (Vec<Model>, Vec<Model>) {
    let g = f.g;
    let all = protein::loci(g, &db.search_genome(g, Some(mask), 1e-4), 3000);
    let wear = wear(g, db, &all);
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
        let fam = f.build(if seed.len() == whole.len() { &whole } else { &seed }, Some(mask), &so, &go, false).filter(|x| x.copies.len() >= 3 && x.cons.len() >= seed.len() / 2 && f.independent_support(x, 1e-3) >= 3);
        let grown = fam.is_some();
        let mut m = match fam {
            Some(x) => { let m = pipeline::describe(f, db, String::new(), &x, tandem); Model { class: if m.class == "host" { m.class } else { l.class.clone() }, ..m } }
            None => Model { id: String::new(), class: l.class.clone(), domains: db.search(&seed, 1e-3, 1e6), cons: seed, parts: vec![], ev: Evidence { independent: 1, ..Default::default() }, period: None },
        };
        let dom: Vec<Domain> = protein::best(&m.domains).into_iter().filter(|d| d.class != "host").collect();
        // a gene is not judged by the repeats in its introns
        let copies: Vec<Copy> = library::find(f, &m.cons, Some(tandem)).0.into_iter().filter(|c| dom.iter().any(|d| c.qe.min(d.e) >= c.qs.max(d.s) + PART.min(d.e - d.s))).collect();
        // the locus itself may be found in pieces, and is judged as a whole
        let mut states: Vec<State> = copies.iter().filter(|c| grown || c.iv.overlap(&l.iv) == 0).take(200).map(|c| {
            let at = |q: u32| { let p = c.locate(q); if c.rev { c.iv.e - p } else { p - c.iv.s } };
            state(db, &g.get(c.iv, c.rev), &dom.iter().filter(|d| c.qe.min(d.e) >= c.qs.max(d.s) + PART).map(|d| Domain { s: at(d.s.max(c.qs)), e: at(d.e.min(c.qe)), ..d.clone() }).collect::<Vec<_>>())
        }).collect();
        if !grown {
            states.push(state(db, &m.cons, &dom));
            if copies.len() >= 2 { m.ev = termini::examine(f, &Family { cons: m.cons.clone(), copies: copies.clone(), searched: 1.0, left: Boundary::default(), right: Boundary::default() }, tandem).ev; }
        }
        m.ev.notes.push(if grown { "grown from coding sequence" } else { "coding part of a rare element" }.into());
        Candidate { m, copies, states, ends: if grown { 1.0 } else { ends(g, l.iv, &l.class) } }
    }).collect();
    let n = v.len();
    let lib: Vec<Model> = v.iter().map(|x| x.m.clone()).chain(known.iter().cloned()).collect();
    let new: Vec<bool> = (0..lib.len()).map(|i| i < n).collect();
    let sure: Vec<bool> = lib.iter().zip(&new).map(|(m, n)| !n && confidence::proven(m)).collect();
    let kin = relate::links(&lib, &new, &sure, g.gc());
    let mut v: Vec<Model> = v.into_par_iter().zip(kin).with_max_len(1).map(|(Candidate { mut m, copies, states, ends }, kin)| {
        let broken = states.iter().filter(|s| s.0 > 0).count();
        let share = confidence::coding_share(g, codons, &copies);
        // genes that descend from transposons are related to them as well
        let kin = kin.first().filter(|_| broken > 0 || share < 0.5);
        let x = confidence::features(g, &m, &copies, coding::selection(g, &m.cons, &copies).llr, share, kin);
        let (dead, ends) = (dead(&states, wear), 1.0 - ends * n as f64);
        m.ev.confidence = confidence::probability(&x).max(dead as f32).max(ends as f32);
        if dead >= min as f64 { m.ev.notes.push(format!("reading frame broken in {broken} of {} copies", states.len())); }
        if ends >= min as f64 { m.ev.notes.push("between inverted repeats and target sites".into()); }
        if m.ev.confidence < min { m.ev.notes.push("reading frame intact and no sign of transposition, may be a host gene".into()); }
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
    use crate::protein::tests::{gene, DB};

    /// Loci, each with random sequence around it, judged without other families or a codon model:
    /// whether each was kept.
    fn verdicts(r: &mut Rng, loci: &[&[Vec<u8>]], min: f32) -> Vec<bool> {
        let mut s = r.seq(60_000);
        let mut at = vec![];
        for (i, l) in loci.iter().enumerate() { for x in *l { at.push((i, s.len(), s.len() + x.len())); s.extend(x); s.extend(r.seq(20_000)); } }
        let g = Genome::from_seqs(&[("t".into(), s)]);
        let ix = KmerIndex::build(&g, 10, None);
        let f = Finder { g: &g, ix: &ix, sc: Scoring::new(0.18, 0.5) };
        let none = Mask::new(g.span());
        let (yes, no) = propose(&f, &DB, &none, &none, &[], None, min);
        assert!(yes.iter().all(|m| m.ev.confidence >= min) && no.iter().all(|m| m.ev.confidence < min && !m.ev.notes.is_empty()));
        let on = |v: &[Model], i: usize| v.iter().any(|m| f.search(&m.cons, None, &SearchOpts::default()).0.iter().any(|c| at.iter().any(|a| a.0 == i && c.iv.overlap(&Iv::new(64 + a.1 as u32, 64 + a.2 as u32)) > 100)));
        (0..loci.len()).map(|i| { assert!(on(&yes, i) != on(&no, i), "locus {i}: {} {}", on(&yes, i), on(&no, i)); on(&yes, i) }).collect()
    }
    /// Stop codons at a fifth, two and four fifths of a gene.
    fn broken(mut g: Vec<u8>) -> Vec<u8> { let n = g.len() / 15 * 3; for at in [n, 2 * n, 4 * n] { g.splice(at..at + 3, [3, 0, 0]); } g }

    #[test]
    fn a_living_gene_is_no_element_and_a_dead_one_is() {
        let mut r = Rng(31);
        let (alone, dead) = (gene("LTR/Copia", "INT", &mut r), broken(gene("LTR/Copia", "RT", &mut r)));
        // two genes of one family and the ruin of a third, whose copies they are
        let kin = gene("LTR/Gypsy", "RT", &mut r);
        let family = [kin.clone(), r.mutate(&kin, 0.0, 0.0), broken(kin)];
        // an intact transposase within its transposon
        let tir = r.seq(24);
        let site = r.seq(8);
        let whole = [&site[..], &tir, &r.seq(300), &gene("DNA/hAT", "TPase", &mut r), &r.seq(400), &revcomp(&tir), &site].concat();
        assert_eq!(verdicts(&mut r, &[&[alone], &[dead], &family, &[whole]], 0.8), [false, true, false, true]);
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
        let (yes, no) = propose(&f, &DB, &none, &none, &[known], codons.as_ref(), 0.5);
        assert_eq!((yes.len(), no.len()), (0, 1));
    }

    #[test]
    fn min_confidence_applies() {
        let mut r = Rng(32);
        let mut g = gene("LTR/Copia", "RT", &mut r);
        let n = g.len() / 6 * 3;
        g.splice(n..n + 3, [3, 0, 0]);
        assert_eq!(verdicts(&mut r, &[&[g.clone()]], 0.8), [true]);
        assert_eq!(verdicts(&mut r, &[&[g]], 0.999), [false]);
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
