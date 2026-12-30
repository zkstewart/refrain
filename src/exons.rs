//! Last check on the annotation: pieces that are exons. A copy that reads as host coding sequence and
//! lies between further coding stretches of the same strand, which are not repeats, is far more
//! likely part of that gene than a transposon. So is one through which a reading frame runs that goes on as a
//! gene beside it. Masking it would hide it from gene prediction.

use crate::codon::*;
use crate::frames::{around, Reader, RARE};
use crate::genes::PROTEIN;
use crate::protein::{telling, Db};
use crate::seq::*;
use crate::types::*;
use rayon::prelude::*;

/// Distance to neighbouring exons that still counts as the same gene.
const REACH: u32 = 1500;
/// Longest stretch of sequence searched for exons at once.
const WIN: u32 = 600;

/// Coding stretches of the unmasked genome: (start, end, reverse strand), sorted.
pub struct Exons<'a> { g: &'a Genome, v: Vec<(u32, u32, bool)> }

impl<'a> Exons<'a> {
    pub fn find(g: &'a Genome, mask: &Mask, m: &Codons) -> Exons<'a> {
        let v = (0..g.names.len()).into_par_iter().flat_map_iter(|i| {
            let end = g.offs[i] + g.lens[i];
            let mut v = vec![];
            let mut p = g.offs[i];
            while p < end {
                let mut q = p;
                while q < end && q - p < WIN && !mask.get(q as usize) { q += 1; }
                if q - p >= 60 { for b in m.both(&g.codes[p as usize..q as usize]) { if b.score >= m.sure { v.push((p + b.s, p + b.e, b.rev)); } } }
                p = if q - p >= WIN { q - 100 } else { q + 1 };
            }
            v.sort_unstable();
            v
        }).collect();
        Exons { g, v }
    }

    /// Whether a place lies between exons of one strand, both near enough to belong to its gene.
    pub fn beside(&self, iv: Iv, rev: bool) -> bool {
        let b = self.g.bounds(iv.s);
        // sorted by start, and none longer than a window
        let any = |lo: u32, hi: u32| self.v[self.v.partition_point(|x| x.0 + WIN <= lo)..].iter().take_while(|x| x.0 < hi).any(|x| x.2 == rev && x.1 > lo);
        any(iv.s.saturating_sub(REACH).max(b.s), iv.s) && any(iv.e, iv.e.saturating_add(REACH).min(b.e))
    }
}

/// Shortest piece that is asked whether a frame runs through it.
const SHORT: u32 = 30;

/// Remove annotated pieces, or the part of them, that belong to a host gene: whole pieces through which a
/// frame runs that goes on as a gene beside them, and what reads as coding between other exons. Coding
/// copies of transposon proteins are expected, so they stay, and so does a piece beside which `db` finds one: the
/// frame then goes on in the rest of the element. Without `codons` or `r` the test that needs it is left out.
/// Returns the number of pieces changed and the bases released.
pub fn release(g: &Genome, annots: &mut Vec<Annot>, models: &[Model], extra: &Mask, codons: Option<&Codons>, r: Option<&Reader>, db: &Db) -> (usize, u64) {
    let mut mask = extra.clone();
    for a in annots.iter() { mask.set(a.iv); }
    let ex = codons.map(|m| (m, Exons::find(g, &mask, m)));
    let old = std::mem::take(annots);
    let new: Vec<(Vec<Annot>, u64)> = old.into_par_iter().map(|a| {
        let md = &models[a.model as usize];
        if a.iv.len() < SHORT || md.period.is_some() { return (vec![a], 0); }
        let (lo, hi) = (a.ms.min(a.me), a.ms.max(a.me));
        let te: f32 = md.domains.iter().filter(|d| !matches!(d.class.as_str(), "host" | "Ambiguous" | "Unknown") && d.s < hi && lo < d.e).map(|d| d.bits).sum();
        if te >= PROTEIN { return (vec![a], 0); }
        // the frame says nothing about the piece itself, so it cannot overrule the user's library
        let transposon = || { let d = db.search(g.slice(around(g, a.iv)), 1e-3, 1e6); d.iter().filter(|d| telling(d)).map(|d| d.bits).sum::<f32>() >= PROTEIN };
        if !md.given() && r.is_some_and(|r| r.beside(g, &mask, a.iv) >= RARE) && !transposon() { let n = a.iv.len() as u64; return (vec![], n); }
        let Some((m, ex)) = ex.as_ref().filter(|_| a.iv.len() >= 50) else { return (vec![a], 0) };
        // short exons can score on either strand; all parts have to agree on one
        let mut both = m.both(g.slice(a.iv));
        both.sort_by(|x, y| y.score.total_cmp(&x.score).then(x.rev.cmp(&y.rev)));
        let Some(b) = both.into_iter().find(|b| b.score >= m.likely && ex.beside(a.iv, b.rev)) else { return (vec![a], 0) };
        let x = Iv::new(a.iv.s + b.s, a.iv.s + b.e);
        if b.len() * 2 >= a.iv.len() { let n = a.iv.len() as u64; return (vec![], n); }
        // the rest of the piece stands
        let mut v = vec![];
        for iv in [Iv::new(a.iv.s, x.s), Iv::new(x.e, a.iv.e)] {
            if iv.len() < 30 { continue; }
            let f = |p: u32| ((p - a.iv.s) as u64 * (hi - lo) as u64 / a.iv.len() as u64) as u32;
            let (s, e) = if a.rev { (hi - f(iv.e), hi - f(iv.s)) } else { (lo + f(iv.s), lo + f(iv.e)) };
            v.push(Annot { iv, ms: s, me: e, score: (a.score as i64 * iv.len() as i64 / a.iv.len() as i64) as i32, ..a.clone() });
        }
        let left: u64 = v.iter().map(|x| x.iv.len() as u64).sum();
        let n = a.iv.len() as u64 - left;
        (v, n)
    }).collect();
    let n = new.iter().filter(|x| x.1 > 0).count();
    let bp = new.iter().map(|x| x.1).sum();
    annots.extend(new.into_iter().flat_map(|x| x.0));
    (n, bp)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::codon::tests::gene;
    use crate::protein::tests::DB;

    #[test]
    fn exons_are_released_and_repeats_kept() {
        let mut r = Rng(17);
        let mut s = r.seq(5000);
        for _ in 0..100 { s.extend(gene(&mut r, 400)); s.extend(r.seq(3000)); }
        // a gene of three exons, and the same coding sequence alone, far from any other
        let e: Vec<Vec<u8>> = (0..3).map(|_| gene(&mut r, 140)).collect();
        let at = s.len() as u32;
        s.extend([&e[0][..], &r.seq(300), &e[1], &r.seq(300), &e[2]].concat());
        s.extend(r.seq(6000));
        let lone = s.len() as u32;
        s.extend(&e[1]);
        s.extend(r.seq(6000));
        let g = Genome::from_seqs(&[("t".into(), s)]);
        let o = g.offs[0];
        let model = Model { id: "a".into(), class: "Unknown".into(), cons: e[1].clone(), parts: vec![], domains: vec![], ev: Evidence::default(), period: None };
        let annot = |s: u32, e: u32| Annot { iv: Iv::new(o + s, o + e), rev: false, model: 0, ms: 0, me: 420, score: 900, div: 0.1, copy: 0, nest: 0 };
        let mut v = vec![annot(at + 720, at + 1140), annot(lone, lone + 420)];
        let none = Mask::new(g.span());
        let m = Codons::train(&g, &none).unwrap();
        assert_eq!(release(&g, &mut v, &[model], &none, Some(&m), None, &DB), (1, 420));
        assert_eq!(v.len(), 1);
        assert_eq!(v[0].iv.s, o + lone);
    }

    #[test]
    fn frames_that_run_through_a_piece_release_it() {
        let mut r = Rng(29);
        let (left, mid, stop) = (gene(&mut r, 90), gene(&mut r, 40), encode(b"TAA"));
        // the exon ends behind it, so there are none on both sides
        let right = [&stop[..], &r.seq(267)].concat();
        // a piece within an exon, on either strand; with a stop in it; and beside what is no gene
        let exon = [&left[..], &mid, &right].concat();
        let dead = [&left[..], &mid[..60], &stop, &mid[63..], &right].concat();
        let lone = [&r.seq(267)[..], &stop, &mid, &stop, &r.seq(267)].concat();
        let (g, _) = taught(&mut r, vec![exon.clone(), revcomp(&exon), dead, lone, exon.clone(), exon]);
        let none = Mask::new(g.span());
        let (m, reader) = (Codons::train(&g, &none).unwrap(), Reader::new(&g, &none).unwrap());
        let at = |i: usize, s: u32, e: u32, model: u32| Annot { iv: Iv::new(g.offs[i] + s, g.offs[i] + e), rev: false, model, ms: 0, me: e - s, score: 900, div: 0.1, copy: 0, nest: 0 };
        let mut v: Vec<Annot> = (1..5).map(|i| at(i, 270, 390, 0)).collect();
        // where other repeats cover the exon, it is theirs; and the user's own repeats stay
        v.extend([at(5, 270, 390, 0), at(5, 0, 270, 1), at(5, 390, 660, 1), at(6, 270, 390, 1)]);
        let given = Model { ev: Evidence { notes: vec!["given library".into()], ..Default::default() }, ..unknown() };
        assert_eq!(release(&g, &mut v, &[unknown(), given], &none, Some(&m), Some(&reader), &DB), (2, 240));
        assert_eq!(v.iter().map(|a| g.seq_of(a.iv.s)).collect::<Vec<_>>(), [3, 4, 5, 5, 5, 6]);
    }

    #[test]
    fn scraps_of_a_transposon_stay_beside_its_protein() {
        let mut r = Rng(37);
        // an open frame that no repeat covers, which is that of a transposase in one case
        let mid = gene(&mut r, 40);
        let te = crate::protein::tests::gene("DNA/hAT", "TPase", &mut r);
        let te = te[te.len() - 540..].to_vec();
        let host = gene(&mut r, 180);
        let tail = [encode(b"TAA"), r.seq(600)].concat();
        let (g, _) = taught(&mut r, [host, te].map(|x| [&x[..], &mid, &tail].concat()).to_vec());
        let none = Mask::new(g.span());
        let reader = Reader::new(&g, &none).unwrap();
        let v: Vec<Annot> = (1..3).map(|i| Annot { iv: Iv::new(g.offs[i] + 540, g.offs[i] + 660), rev: false, model: 0, ms: 0, me: 120, score: 900, div: 0.1, copy: 0, nest: 0 }).collect();
        assert_eq!(release(&g, &mut v.clone(), &[unknown()], &none, None, Some(&reader), &DB), (1, 120));
        let d = DB.search(g.slice(around(&g, v[1].iv)), 1e-3, 1e6);
        assert!(d.iter().filter(|d| telling(d)).map(|d| d.bits).sum::<f32>() >= PROTEIN);
    }

    /// Genes to learn from, then the given pieces as sequences of their own.
    fn taught(r: &mut Rng, more: Vec<Vec<u8>>) -> (Genome, Codons) {
        let mut s = r.seq(5000);
        for _ in 0..100 { s.extend(gene(r, 400)); s.extend(r.seq(3000)); }
        let mut v = vec![("genes".to_string(), s)];
        for (i, x) in more.into_iter().enumerate() { v.push((format!("c{i}"), x)); }
        let g = Genome::from_seqs(&v);
        let m = Codons::train(&g, &Mask::new(g.span())).unwrap();
        (g, m)
    }
    fn unknown() -> Model { Model { id: "a".into(), class: "Unknown".into(), cons: vec![0; 420], parts: vec![], domains: vec![], ev: Evidence::default(), period: None } }

    #[test]
    fn other_contigs_are_no_neighbours() {
        let mut r = Rng(17);
        let e: Vec<Vec<u8>> = (0..3).map(|_| gene(&mut r, 140)).collect();
        let (g, m) = taught(&mut r, vec![e[0].clone(), e[1].clone(), e[2].clone()]);
        let mut v = vec![Annot { iv: g.bounds(g.offs[2]), rev: false, model: 0, ms: 0, me: 420, score: 900, div: 0.1, copy: 0, nest: 0 }];
        assert_eq!(release(&g, &mut v, &[unknown()], &Mask::new(g.span()), Some(&m), None, &DB), (0, 0));
    }

    #[test]
    fn neighbours_are_sorted() {
        let mut r = Rng(5);
        // one window holds an exon of the reverse strand before one of the forward strand
        let mut more = vec![];
        for _ in 0..40 { let (a, b) = (gene(&mut r, 60), gene(&mut r, 60)); more.push([r.seq(60), revcomp(&a), r.seq(60), b, r.seq(60)].concat()); }
        let (g, m) = taught(&mut r, more);
        let ex = Exons::find(&g, &Mask::new(g.span()), &m).v;
        let bad = ex.windows(2).filter(|w| w[0].0 > w[1].0).count();
        let ends = ex.windows(2).filter(|w| w[1].1 + WIN < w[0].1).count();
        assert_eq!((bad, ends), (0, 0), "of {}", ex.len());
    }
}
