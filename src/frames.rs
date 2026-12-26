//! Tandem arrays, simple repeats and low-complexity sequence that belong to host genes. Exons hold all
//! three, and masking them hides the gene. A reading frame that follows the codon use of this genome
//! tells them apart: inside the array, or running through it from one side to the other.

use crate::codon::*;
use crate::seq::*;
use crate::tandem::{self, Array};
use crate::types::*;
use rayon::prelude::*;

/// Sequence read on either side of an array.
const REACH: u32 = 600;
/// Arrays closer than this can belong to one gene.
const GENE: u32 = 100_000;

/// Bases among `n` in a row that say something new: one unit, and what changed from copy to copy.
fn fresh(a: &Array, n: f32) -> f32 { let p = a.period as f32; if n <= p { n } else { p + (n - p) * (3.0 * (1.0 - a.ident)).min(1.0) } }

/// Whether copies follow each other at a distance of whole codons. The length of the unit says so, but
/// that of a long unit can be off by one.
fn whole(g: &Genome, a: &Array) -> bool {
    let (x, p) = (g.slice(a.iv), a.period as usize);
    let same = |d: usize| x.iter().zip(&x[d.min(x.len())..]).filter(|(a, b)| a == b).count() as f64 / x.len().saturating_sub(d).max(1) as f64;
    p % 3 == 0 || p >= 10 && same(if p % 3 == 1 { p - 1 } else { p + 1 }) > same(p)
}

/// Share of the score of `n` bases of one frame that counts. Without `whole` codons in the unit each copy
/// is read in another frame, which no repetitive protein does, so that only one copy can be a gene.
fn weight(a: &Array, whole: bool, n: f32) -> f32 { if n <= a.period as f32 { 1.0 } else if whole { fresh(a, n) / n } else { a.period as f32 / n } }

/// Score units by which chance hits become e times rarer.
fn slope(m: &Codons) -> f32 { ((m.sure - m.likely) / 5f32.ln()).max(0.5) }

/// How far the best of `n` units may exceed what one array in a hundred reaches, so that one genome in
/// ten holds a unit that does better by chance.
pub fn margin(m: &Codons, n: usize) -> f32 { slope(m) * (n as f32 / 10.0).max(1.0).ln() }

/// Codon evidence of an array, less the score that one in a hundred of its size reaches by chance:
/// that of its best stretch, and that of a frame which runs through it. The second counts what lies
/// on both sides up to the next element (`other`), but not the score of further arrays (`tandem`).
fn read(g: &Genome, m: &Codons, a: &Array, masks: Option<(&Mask, &Mask)>) -> f32 {
    let b = g.bounds(a.iv.s);
    let w = Iv::new(a.iv.s.saturating_sub(REACH).max(b.s), a.iv.e.saturating_add(REACH).min(b.e));
    let mut x = g.slice(w).to_vec();
    let n = x.len();
    let (mut s, mut e) = ((a.iv.s - w.s) as usize, (a.iv.e - w.s) as usize);
    let halt = |c: &[u8]| stop(c) || c.iter().any(|&b| b > 3);
    let (mut best, whole) = (0f32, whole(g, a));
    for rev in [false, true] {
        if rev { x = revcomp(&x); (s, e) = (n - e, n - s); }
        // score of the codon at `i`, given the one before it
        let codon = |i: usize| if i >= 3 { m.pair(&x[i - 3..i + 3]) } else { 0.0 };
        let hidden = |k: &Mask, i: usize| { let at = |i: usize| w.s as usize + if rev { n - 1 - i } else { i }; k.get(at(i)) || k.get(at(i + 2)) };
        for f in 0..3 {
            let first = s + (f + 3 - s % 3) % 3;
            let (mut sum, mut run, mut from, mut open) = (0f32, 0f32, first, true);
            let mut i = first;
            while i + 3 <= e {
                let v = codon(i);
                sum += v;
                run += v;
                open &= !halt(&x[i..i + 3]);
                i += 3;
                if run <= 0.0 { run = 0.0; from = i; } else { best = best.max(run * weight(a, whole, (i - from) as f32)); }
            }
            let (Some((other, tandem)), true) = (masks, open && i > first) else { continue };
            let side = |v: &mut dyn Iterator<Item = usize>| {
                let (mut c, mut top) = (0f32, 0f32);
                for j in v { if halt(&x[j..j + 3]) || hidden(other, j) { break; } if !hidden(tandem, j) { c += codon(j); top = top.max(c); } }
                top
            };
            let (l, r) = (side(&mut (f..first).step_by(3).rev()), side(&mut (i..n.saturating_sub(2)).step_by(3)));
            best = best.max(l + sum * weight(a, whole, (i - first) as f32) + r);
        }
    }
    // `sure` is what 1 % of windows of 200 bases reach
    best - m.sure - slope(m) * (fresh(a, a.iv.len() as f32) / 200.0).max(1.0).ln()
}

/// Share of the bases of arrays that lie in those for which `f` holds.
fn share(arrays: &[&Array], f: impl Fn(&Array) -> bool) -> f64 {
    let sum = |v: &mut dyn Iterator<Item = &&Array>| v.map(|a| a.iv.len() as f64).sum::<f64>();
    sum(&mut arrays.iter().filter(|a| f(a))) / sum(&mut arrays.iter()).max(1.0)
}

/// Whether the arrays of a unit are a repetitive protein or an array of genes: most of their bases lie
/// in arrays whose codons say so by more than `margin`. Where most of them can belong to one gene, a long
/// open frame that likely codons support is enough. Satellites with a frame that stays open by chance
/// exist, but in many places.
pub fn protein(g: &Genome, m: Option<&Codons>, arrays: &[&Array], margin: f32) -> bool {
    let Some(m) = m else { return share(arrays, |a| tandem::coding(g, a)) >= 0.5 };
    let codons = |a: &Array| read(g, m, a, None);
    if share(arrays, |a| codons(a) >= margin) >= 0.5 { return true; }
    let Some(top) = arrays.iter().max_by_key(|a| (a.iv.len(), a.iv.s)).map(|a| a.iv) else { return false };
    share(arrays, |a| g.seq_of(a.iv.s) == g.seq_of(top.s) && a.iv.s.max(top.s).saturating_sub(a.iv.e.min(top.e)) < GENE) >= 0.5
        && share(arrays, |a| tandem::coding(g, a) && codons(a) >= m.likely - m.sure) >= 0.5
}

/// Whether an array is a repetitive protein by itself: a long open frame, and the codons agree.
pub fn alone(g: &Genome, m: Option<&Codons>, a: &Array) -> bool { tandem::coding(g, a) && m.is_none_or(|m| read(g, m, a, None) >= 0.0) }

/// Drop annotated pieces that lie on arrays of repetitive proteins. The units also turn up at the ends of
/// families that grew from the rest of such genes, and in satellites that resemble them. What the model
/// encodes there tells a transposon with repeats in its own protein. `like` is what else resembled their
/// units, where only families of unknown nature give way.
pub fn spare(g: &Genome, arrays: &[Array], like: &Mask, models: &[Model], annots: &mut Vec<Annot>) {
    let mut genes = Mask::new(g.span());
    for a in arrays.iter().filter(|a| a.coding) { genes.set(a.iv); }
    annots.retain(|a| {
        let m = &models[a.model as usize];
        genes.frac(a.iv) <= 0.5 && (m.class != "Unknown" || like.frac(a.iv) <= 0.5)
            || m.domains.iter().any(|d| !matches!(d.class.as_str(), "host" | "Ambiguous" | "Unknown") && d.bits >= 20.0 && d.s < a.me && a.ms < d.e)
    });
}

/// Mark what belongs to host genes among sequence that no family (`annots`) accounts for. Returns the
/// number of arrays marked and their bases.
pub fn mark(g: &Genome, m: Option<&Codons>, annots: &[Annot], sets: &mut [&mut Vec<Array>]) -> (usize, u64) {
    let (mut other, mut tandem) = (Mask::new(g.span()), Mask::new(g.span()));
    for a in annots { other.set(a.iv); }
    for a in sets.iter().flat_map(|v| v.iter()) { tandem.set(a.iv); }
    sets.iter_mut().map(|v| v.par_iter_mut().map(|a| {
        // microsatellites that change length by other than whole codons do not last in exons, but they
        // often begin where an exon ends
        if other.frac(a.iv) > 0.5 || a.period < 10 && a.period % 3 != 0 { return (0, 0); }
        a.coding |= tandem::coding(g, a) || m.is_some_and(|m| read(g, m, a, Some((&other, &tandem))) >= 0.0);
        if a.coding { (1, a.iv.len() as u64) } else { (0, 0) }
    }).reduce(|| (0, 0), |x, y| (x.0 + y.0, x.1 + y.1))).fold((0, 0), |x, y| (x.0 + y.0, x.1 + y.1))
}

#[cfg(test)]
pub(crate) mod tests {
    use super::*;
    use crate::codon::tests::gene;

    /// The given pieces, each as a sequence of its own, and codon use learned from other genes.
    pub fn taught(r: &mut Rng, pieces: Vec<Vec<u8>>) -> (Genome, Codons) {
        let g = Genome::from_seqs(&[("genes".into(), (0..100).flat_map(|_| [gene(r, 400), r.seq(5000)].concat()).collect())]);
        let m = Codons::train(&g, &Mask::new(g.span())).unwrap();
        (Genome::from_seqs(&pieces.into_iter().enumerate().map(|(i, x)| (format!("c{i}"), x)).collect::<Vec<_>>()), m)
    }
    /// The array that fills sequence `i` from `s` on.
    pub fn array(g: &Genome, i: usize, s: u32, len: u32, unit: &[u8], ident: f32) -> Array {
        let o = g.offs[i] + s;
        Array { iv: Iv::new(o, o + len), period: unit.len() as u32, unit: unit.to_vec(), copies: len as f32 / unit.len().max(1) as f32, ident, score: 0, coding: false }
    }
    fn marked(g: &Genome, m: Option<&Codons>, a: Array) -> bool { let mut v = vec![a]; mark(g, m, &[], &mut [&mut v]); v[0].coding }

    #[test]
    fn repeats_inside_exons_are_marked() {
        let mut r = Rng(21);
        let (left, right) = (gene(&mut r, 60), gene(&mut r, 60));
        let cag = b"CAG".map(|c| ENC[c as usize]).repeat(10);
        let inside = [&left[..], &cag, &right].concat();
        // the same repeat behind the end of a gene, and far from any
        let behind = [&left[..], &encode(b"TAA"), &r.seq(58), &cag, &r.seq(180)].concat();
        let alone = [&r.seq(180)[..], &cag, &r.seq(180)].concat();
        let t = [&left[..], &[3; 30], &right].concat();
        let (g, m) = taught(&mut r, vec![revcomp(&inside), inside, behind, alone, t]);
        let at = |i, s, unit: &[u8]| marked(&g, Some(&m), array(&g, i, s, 30, &encode(unit), 1.0));
        assert_eq!([at(0, 180, b"CAG"), at(1, 180, b"CAG"), at(2, 241, b"CAG"), at(3, 180, b"CAG"), at(4, 180, b"T")], [true, true, false, false, false]);
        // a family of repeats that accounts for the array has the last word
        let a = array(&g, 1, 180, 30, &encode(b"CAG"), 1.0);
        let annot = Annot { iv: a.iv, rev: false, model: 0, ms: 0, me: 30, score: 0, div: 0.0, copy: 0, nest: 0 };
        let mut v = vec![a];
        assert_eq!(mark(&g, Some(&m), &[annot], &mut [&mut v]), (0, 0));
        assert!(!v[0].coding);
    }

    #[test]
    fn identical_units_count_once() {
        let mut r = Rng(22);
        // ten equal rounds of a gene of 76 codons, of a short one, and of sequence that is no gene
        let (long, short) = (gene(&mut r, 76), gene(&mut r, 8));
        let open = loop { let u = r.seq(90); if !u.repeat(2).chunks(3).any(stop) { break u; } };
        let (g, m) = taught(&mut r, vec![long.repeat(10), short.repeat(40), open.repeat(20), [&long[..], &[1]].concat().repeat(10)]);
        let see = |i: usize, u: &[u8]| marked(&g, Some(&m), array(&g, i, 0, g.lens[i], u, 1.0));
        assert_eq!([see(0, &long), see(1, &short), see(2, &open)], [true, false, false]);
        // copies that differ and still keep to the frame add to the evidence
        let mut a = array(&g, 0, 0, g.lens[0], &long, 1.0);
        let same = read(&g, &m, &a, None);
        a.ident = 0.8;
        assert!(read(&g, &m, &a, None) > same + 10.0);
        // the length of the unit may be off by one
        let whole = read(&g, &m, &a, None);
        a.period += 1;
        assert!((read(&g, &m, &a, None) - whole).abs() < 1.0);
        // a unit without whole codons is read in another frame every time
        assert!(read(&g, &m, &array(&g, 3, 0, g.lens[3], &[&long[..], &[1]].concat(), 0.8), None) < whole - 10.0);
    }

    #[test]
    fn pieces_on_protein_arrays_are_dropped() {
        let mut r = Rng(23);
        let u = gene(&mut r, 28);
        let g = Genome::from_seqs(&[("a".into(), [u.repeat(10), r.seq(1000)].concat())]);
        let mut a = array(&g, 0, 0, 840, &u, 0.9);
        a.coding = true;
        let dom = |class: &str| vec![Domain { name: "x".into(), class: class.into(), role: "RT".into(), s: 0, e: 300, rev: false, bits: 80.0, evalue: 1e-20, cover: 1.0 }];
        let model = |domains| Model { id: "m".into(), class: "Unknown".into(), cons: r.clone().seq(900), parts: vec![], domains, ev: Evidence::default(), period: None };
        let models = [model(vec![]), model(dom("host")), model(dom("LTR/Gypsy")), Model { class: "SINE/tRNA".into(), ..model(vec![]) }];
        let annot = |model: u32, s: u32, ms: u32| Annot { iv: Iv::new(g.offs[0] + s, g.offs[0] + s + 400), rev: false, model, ms, me: ms + 400, score: 0, div: 0.1, copy: 0, nest: 0 };
        let all = vec![annot(0, 100, 0), annot(0, 900, 0), annot(1, 100, 0), annot(2, 100, 0), annot(2, 100, 400), annot(3, 900, 0)];
        let left = |like: &Mask| { let mut v = all.clone(); spare(&g, &[a.clone()], like, &models, &mut v); v.iter().map(|x| (x.model, x.iv.s - g.offs[0], x.ms)).collect::<Vec<_>>() };
        let mut like = Mask::new(g.span());
        assert_eq!(left(&like), [(0, 900, 0), (2, 100, 0), (3, 900, 0)]);
        like.set(Iv::new(g.offs[0] + 900, g.offs[0] + 1300));
        assert_eq!(left(&like), [(2, 100, 0), (3, 900, 0)]);
    }
}
