//! Satellite families: tandem arrays in different places that share a repeat unit. Arrays without
//! relatives and of modest size are local tandem duplications and keep no family.

use crate::align::Scoring;
use crate::family::*;
use crate::index::KmerIndex;
use crate::seq::*;
use crate::tandem::{self, Array};
use crate::types::*;
use rayon::prelude::*;
use std::collections::HashMap;

/// Bases a unit needs across the genome, or in one array, to be called a satellite.
const TOTAL: u64 = 10_000;
const SINGLE: u32 = 3_000;

/// Copies that make an array long enough to be the work of tandem amplification. Dispersed elements
/// often land next to each other in twos and threes.
const LONG: f32 = 5.0;

/// Whether an array should be kept from the search for dispersed repeats: long arrays, and short
/// units, which cannot be dispersed elements.
pub fn exclusive(a: &Array) -> bool { a.period < 60 || a.copies >= LONG }

/// Group arrays by unit; one model per family, holding a single unit (`period` = its length).
pub fn families(g: &Genome, arrays: &[Array]) -> Vec<Model> {
    let mut ord: Vec<usize> = (0..arrays.len()).filter(|&i| arrays[i].unit.len() >= 10 && !tandem::coding(g, &arrays[i])).collect();
    ord.sort_by_key(|&i| (std::cmp::Reverse(arrays[i].iv.len()), arrays[i].iv.s));
    if ord.is_empty() { return vec![]; }
    // units are circular: two rounds of each, at least 80 bp, contain every rotation
    let turns = |u: &[u8]| -> Vec<u8> { let n = (2 * u.len()).max(80); u.iter().cycle().take(n).copied().collect() };
    let lib = Genome::from_seqs(&ord.iter().map(|&i| (String::new(), turns(&arrays[i].unit))).collect::<Vec<_>>());
    let ix = KmerIndex::build(&lib, 8, None);
    let f = Finder { g: &lib, ix: &ix, sc: Scoring::new(0.2, g.gc()) };
    let so = SearchOpts { min_score: 200, max_evalue: 1e-3, max_seeds: usize::MAX, max_masked: 1.0, ..Default::default() };
    // related units of every array: most of the longer unit aligns
    let near = |i: usize| -> Vec<usize> {
        let unit = &arrays[i].unit;
        let mut v: Vec<usize> = f.search(&turns(unit), None, &so).0.iter().filter_map(|c| {
            let j = lib.seq_of(c.iv.s);
            let u = arrays[ord[j]].unit.len().max(unit.len()) as u32;
            (c.iv.len().max(c.qe - c.qs) * 10 >= u * 8 && c.ident >= 0.7).then_some(j)
        }).collect();
        v.sort_unstable();
        v.dedup();
        v
    };
    let mut taken = vec![false; ord.len()];
    let mut out = vec![];
    // the longest array left leads the next family
    // only leaders need their relatives: comparing every array with every other would take time and
    // memory with the square of the number of arrays of one satellite
    let (mut ready, mut at, mut size): (HashMap<usize, Vec<usize>>, usize, usize) = (HashMap::new(), 0, 1);
    for a in 0..ord.len() {
        if taken[a] { continue; }
        if a >= at {
            let mut next = vec![];
            at = a;
            while at < ord.len() && next.len() < size { if !taken[at] { next.push(at); } at += 1; }
            ready = next.into_par_iter().with_max_len(1).map(|k| (k, near(ord[k]))).collect();
            size = (2 * size).min(64);
        }
        let kin = ready.remove(&a).expect("computed with its batch");
        taken[a] = true;
        let seed = &arrays[ord[a]];
        let (mut bases, mut n, mut top) = (0u64, 0u32, 0);
        let mut long = 0;
        for j in std::iter::once(a).chain(kin.iter().copied().filter(|&j| j != a)) {
            if j != a && taken[j] { continue; }
            taken[j] = true;
            let x = &arrays[ord[j]];
            let l = x.iv.len();
            bases += l as u64; n += 1; top = top.max(l);
            if x.copies >= LONG { long += l as u64; }
        }
        if (bases < TOTAL && top < SINGLE) || long * 2 < bases { continue; }
        let id = format!("sat{}_{}", out.len() + 1, seed.unit.len());
        out.push(Model { id, class: "Satellite".into(), cons: seed.unit.clone(), parts: vec![(Part::Unit, 0, seed.unit.len() as u32)], domains: vec![], period: Some(seed.unit.len() as u32),
            ev: Evidence { independent: n, confidence: 1.0, notes: vec![format!("{n} arrays, {bases} bp")], ..Default::default() } });
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::tandem::{arrays, TandemOpts};

    #[test]
    fn arrays_group_by_unit() {
        let mut r = Rng(3);
        let (u, v) = (r.seq(170), r.seq(60));
        let mut parts = vec![];
        for (i, (unit, n)) in [(&u, 60), (&v, 4), (&u, 25), (&u, 12)].into_iter().enumerate() {
            parts.push(r.seq(4000));
            let a: Vec<u8> = (0..n).flat_map(|_| r.mutate(unit, 0.08, 0.005)).collect();
            parts.push(if i == 2 { revcomp(&a) } else { a });
        }
        parts.push(r.seq(4000));
        let g = Genome::from_seqs(&[("t".into(), parts.concat())]);
        let a = arrays(&g, &Scoring::new(0.18, 0.5), &Mask::new(g.span()), &TandemOpts::default());
        assert_eq!(a.len(), 4);
        let m = families(&g, &a);
        assert_eq!(m.len(), 1, "{:?}", m.iter().map(|x| &x.ev.notes).collect::<Vec<_>>());
        assert_eq!(m[0].ev.independent, 3);
        assert_eq!(m[0].period, Some(170));
    }
}
