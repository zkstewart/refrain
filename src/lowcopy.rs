//! Elements too rare for repetition to reveal: transposon proteins encoded in sequence that nothing
//! else explains. With three or more relatives a locus is grown into a family like any other;
//! otherwise only the coding part, which is all that is certain, becomes a model.

use crate::family::*;
use crate::protein;
use crate::relate;
use crate::seq::*;
use crate::types::*;
use rayon::prelude::*;

/// Summed bits a locus needs, with an enzyme or capsid among them. Single old domains and accessory
/// proteins are left alone: genes descended from transposons look the same.
const BITS: f32 = 60.0;

/// `mask` covers all sequence already explained; growth must not run into it, or the model would
/// take over the neighbouring family.
pub fn propose(f: &Finder, db: &protein::Db, mask: &Mask) -> Vec<Model> {
    let hits = db.search_genome(f.g, Some(mask), 1e-4);
    let loci: Vec<protein::Locus> = protein::loci(f.g, &hits, 3000).into_iter()
        .filter(|l| l.class != "host" && l.class != "Unknown" && l.confidence >= 0.5 && l.iv.len() <= 15_000)
        .filter(|l| l.domains.iter().filter(|d| d.role != "host").map(|d| d.bits).sum::<f32>() >= BITS && l.domains.iter().any(protein::core) && !l.domains.iter().any(|d| d.role == "host" && d.bits > 25.0))
        .collect();
    let so = SearchOpts::default();
    let go = GrowOpts { max_len: 15_000, ..Default::default() };
    let mut v: Vec<Model> = loci.par_iter().with_max_len(1).map(|l| {
        // between the domains there may be copies of other elements, already explained
        let mut seed: Vec<u8> = (l.iv.s..l.iv.e).filter(|&p| !mask.get(p as usize)).map(|p| f.g.codes[p as usize]).collect();
        if l.rev { seed = revcomp(&seed); }
        let whole = f.g.get(l.iv, l.rev);
        let fam = f.build(if seed.len() == whole.len() { &whole } else { &seed }, Some(mask), &so, &go, false).filter(|x| x.copies.len() >= 3 && x.cons.len() >= seed.len() / 2 && f.independent_support(x, 1e-3) >= 3);
        let (cons, n, note) = match fam { Some(x) => (x.cons, x.copies.len() as u32, "grown from coding sequence"), None => (seed, 1, "coding part of a rare element") };
        let bits: f32 = l.domains.iter().map(|d| d.bits).sum();
        let ev = Evidence { independent: n, confidence: (0.7 + bits / 1000.0).min(0.95), notes: vec![note.into()], ..Default::default() };
        let domains = db.search(&cons, 1e-3, 1e6);
        Model { id: String::new(), class: l.class.clone(), cons, parts: vec![], domains, ev, period: None }
    }).collect();
    // one model per group of relatives, the longest speaking for the rest
    v.sort_by(|a, b| b.cons.len().cmp(&a.cons.len()).then_with(|| a.cons.cmp(&b.cons)));
    let all = vec![true; v.len()];
    let links = relate::links(&v, &all, &all, f.g.gc());
    let mut keep = vec![true; v.len()];
    for i in 0..v.len() { if links[i].iter().any(|l| l.b < i && keep[l.b] && l.cover >= 0.8) { keep[i] = false; } }
    let mut it = keep.iter();
    v.retain(|_| *it.next().unwrap());
    for (i, m) in v.iter_mut().enumerate() { m.id = format!("rare{}", i + 1); }
    v
}
