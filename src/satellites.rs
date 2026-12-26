//! Satellite families: tandem arrays in different places that share a repeat unit. Arrays without
//! relatives and of modest size are local tandem duplications and keep no family.

use crate::align::Scoring;
use crate::codon::Codons;
use crate::family::*;
use crate::frames;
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

/// Arrays that share a unit.
#[derive(Clone)]
pub struct Kin {
    /// a single unit (`period` = its length)
    pub model: Model,
    pub arrays: Vec<usize>,
    /// enough of them have no long open frame
    pub closed: bool,
}

/// Group arrays by unit, and keep the groups that are large enough for a family.
pub fn families(g: &Genome, arrays: &[Array]) -> Vec<Kin> {
    let mut ord: Vec<usize> = (0..arrays.len()).filter(|&i| arrays[i].unit.len() >= 10).collect();
    if ord.is_empty() { return vec![]; }
    // what can be a protein does not lead arrays that cannot
    let open: Vec<bool> = arrays.par_iter().map(|a| tandem::coding(g, a)).collect();
    ord.sort_by_key(|&i| (open[i], std::cmp::Reverse(arrays[i].iv.len()), arrays[i].iv.s));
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
        // bases, longest array, bases in long arrays: of all, and of those without an open frame
        let (mut all, mut size, mut top, mut long) = (vec![], [0u64; 2], [0; 2], [0; 2]);
        for j in std::iter::once(a).chain(kin.iter().copied().filter(|&j| j != a)) {
            if j != a && taken[j] { continue; }
            taken[j] = true;
            let x = &arrays[ord[j]];
            let l = x.iv.len();
            all.push(ord[j]);
            for k in 0..2 - open[ord[j]] as usize { size[k] += l as u64; top[k] = top[k].max(l); if x.copies >= LONG { long[k] += l as u64; } }
        }
        let enough = |k: usize| (size[k] >= TOTAL || top[k] >= SINGLE) && long[k] * 2 >= size[k];
        if !enough(0) { continue; }
        let id = format!("sat{}_{}", out.len() + 1, seed.unit.len());
        let (n, bases) = (all.len() as u32, size[0]);
        out.push(Kin { model: Model { id, class: "Satellite".into(), cons: seed.unit.clone(), parts: vec![(Part::Unit, 0, seed.unit.len() as u32)], domains: vec![], period: Some(seed.unit.len() as u32),
            ev: Evidence { independent: n, confidence: 1.0, notes: vec![format!("{n} arrays, {bases} bp")], ..Default::default() } }, arrays: all, closed: enough(1) });
    }
    out
}

/// Tell which families stand, and mark the arrays of those that read as protein. One decision for all
/// arrays of a unit: single zinc finger genes can fail the test, and single arrays of a true satellite
/// pass it. Where only open frames speak for a protein, and in one place, there is no family either, but
/// each array is on its own.
pub fn judge(g: &Genome, m: Option<&Codons>, arrays: &mut [Array], sats: &[Kin]) -> Vec<bool> {
    let margin = m.map_or(0.0, |m| frames::margin(m, sats.len()));
    // a transposon in tandem arrays encodes protein, too
    let gene: Vec<(bool, bool)> = sats.par_iter().map(|x| {
        let v: Vec<&Array> = x.arrays.iter().map(|&i| &arrays[i]).collect();
        let together = frames::together(g, &v);
        let gene = x.model.class == "Satellite" && frames::protein(g, m, &v, margin, together);
        (gene, gene || together && !x.closed)
    }).collect();
    let mut free = vec![true; arrays.len()];
    for (x, (gene, out)) in sats.iter().zip(&gene) { for &i in &x.arrays { arrays[i].coding = *gene; free[i] = *out; } }
    arrays.par_iter_mut().zip(free).filter(|x| x.1).for_each(|(a, _)| a.coding |= frames::alone(g, m, a));
    gene.into_iter().map(|x| !x.1).collect()
}

/// Remove the last `keep.len()` models that are not to be kept, and what they annotate.
pub fn remove(models: &mut Vec<Model>, annots: &mut Vec<Annot>, keep: &[bool]) {
    let first = models.len() - keep.len();
    let mut n = first as u32;
    let to: Vec<Option<u32>> = keep.iter().map(|k| k.then(|| { n += 1; n - 1 })).collect();
    annots.retain_mut(|a| (a.model as usize) < first || to[a.model as usize - first].map(|i| a.model = i).is_some());
    let mut i = 0;
    models.retain(|_| { i += 1; i <= first || keep[i - 1 - first] });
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
        assert_eq!(m.len(), 1, "{:?}", m.iter().map(|x| &x.model.ev.notes).collect::<Vec<_>>());
        assert_eq!((m[0].model.ev.independent, m[0].model.period, m[0].closed), (3, Some(170), true));
    }

    #[test]
    fn families_of_proteins_are_left_out() {
        use crate::codon::tests::gene;
        use crate::frames::tests::taught;
        let mut r = Rng(31);
        // a unit of 40 codons in genes, some of them dead, and a satellite of the same length with an open frame
        let finger = gene(&mut r, 40);
        let open = loop { let u = r.seq(120); if !u.repeat(2).chunks(3).any(crate::codon::stop) { break u; } };
        let mut parts = vec![];
        for i in 0..36 {
            let u = if i % 3 == 0 { &open } else { &finger };
            let whole = i % 6 != 1;
            // codons that change do so into other codons of genes
            let x: Vec<u8> = (0..16 * 40).flat_map(|k| { let c = &u[3 * (k % 40)..][..3]; if i % 3 == 0 || !whole { r.mutate(c, 0.08, 0.0) } else if r.below(6) == 0 { gene(&mut r, 1) } else { c.to_vec() } }).collect();
            parts.push([r.seq(400), if i % 2 == 0 { x } else { revcomp(&x) }, r.seq(400)].concat());
        }
        let (g, m) = taught(&mut r, parts);
        let a = arrays(&g, &Scoring::new(0.18, 0.5), &Mask::new(g.span()), &TandemOpts::default());
        let f = families(&g, &a);
        assert_eq!(f.iter().map(|x| x.arrays.len()).max(), Some(24));
        assert_eq!(f.len(), 2);
        // without a codon model open frames have to do
        for m in [Some(&m), None] {
            let mut a = a.clone();
            let keep = judge(&g, m, &mut a, &f);
            assert_eq!(keep, f.iter().map(|x| x.arrays.len() < 24).collect::<Vec<_>>());
            let mut models: Vec<Model> = [&f[0], &f[0], &f[1]].map(|x| x.model.clone()).to_vec();
            let annot = |model| Annot { iv: Iv::new(0, 1), rev: false, model, ms: 0, me: 1, score: 0, div: 0.0, copy: 0, nest: 0 };
            let mut v = vec![annot(0), annot(1), annot(2), annot(1)];
            remove(&mut models, &mut v, &keep);
            assert_eq!((models.len(), v.iter().map(|x| x.model).collect::<Vec<_>>()), (2, if keep[0] { vec![0, 1, 1] } else { vec![0, 1] }));
            // every array of the finger is marked, the dead ones too, and none of the satellite
            let marked: Vec<usize> = a.iter().filter(|x| x.coding).map(|x| g.seq_of(x.iv.s)).collect();
            assert_eq!(marked, (0..36).filter(|i| i % 3 != 0).collect::<Vec<_>>());
        }
    }

    #[test]
    fn open_frames_alone_are_no_proteins_in_many_places() {
        use crate::frames::tests::taught;
        let mut r = Rng(41);
        // copies change, but never to a stop codon
        let codon = |r: &mut Rng| loop { let c = r.seq(3); if !crate::codon::stop(&c) { break c; } };
        let u: Vec<Vec<u8>> = (0..37).map(|_| codon(&mut r)).collect();
        let parts: Vec<Vec<u8>> = (0..8).map(|_| {
            let x: Vec<u8> = (0..20 * 37).flat_map(|k| if r.below(6) == 0 { codon(&mut r) } else { u[k % 37].clone() }).collect();
            [r.seq(400), x, r.seq(400)].concat()
        }).collect();
        let (g, m) = taught(&mut r, [vec![parts.concat()], parts].concat());
        let near = Genome::from_seqs(&[(String::new(), g.slice(g.bounds(g.offs[0])).to_vec())]);
        let far = Genome::from_seqs(&(1..9).map(|i| (i.to_string(), g.slice(g.bounds(g.offs[i])).to_vec())).collect::<Vec<_>>());
        for (g, kept) in [(far, true), (near, false)] {
            let mut a = arrays(&g, &Scoring::new(0.18, 0.5), &Mask::new(g.span()), &TandemOpts::default());
            assert!(a.iter().all(|a| tandem::coding(&g, a)));
            let f = families(&g, &a);
            assert_eq!((f.len(), f[0].closed), (1, false));
            assert_eq!(judge(&g, Some(&m), &mut a, &f), [kept]);
            assert!(a.iter().all(|a| !a.coding));
        }
    }
}
