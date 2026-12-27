//! What host coding sequence looks like in this genome. Codon pairs are counted in long open frames
//! outside repeats, which are almost all genes, and compared with the hexamers of the rest of the
//! genome. No annotation or protein database is involved, and every genome teaches its own model.

use crate::index::for_kmers;
use crate::seq::*;
use rayon::prelude::*;

/// Shortest open frame used for training, in codons.
const LONG: usize = 200;
/// Cost of reading through a stop codon or an ambiguous base (nats).
const STOP: f32 = -7.0;
const PAIRS: usize = 4096;
/// Classes of local GC content in which the rest of the genome is counted.
const GCS: usize = 20;
/// Window in which sequence that is not coding is scored.
pub const W: usize = 200;

pub struct Codons {
    s: Vec<f32>,
    /// codon pairs the model was trained on
    pub seen: u64,
    /// score that 5 % and 1 % of 200 bp windows reach when read backwards, which keeps their
    /// composition but not their codons
    pub likely: f32,
    pub sure: f32,
}

/// The best coding stretch of a sequence.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Stretch { pub score: f32, pub s: u32, pub e: u32, pub rev: bool }
impl Stretch { pub fn len(&self) -> u32 { self.e - self.s } pub fn is_empty(&self) -> bool { self.e <= self.s } }

pub fn stop(c: &[u8]) -> bool { matches!(c, [3, 0, 0] | [3, 0, 2] | [3, 2, 0]) }

impl Codons {
    /// Learn from open frames of the unmasked genome. `None` when there is too little to learn from.
    pub fn train(g: &Genome, mask: &Mask) -> Option<Codons> {
        // long genes often leave a frame open on the other strand too. Frames without a rival teach a
        // first model, which then tells the gene from its shadow
        let first = Self::learn(g, mask, None);
        let mut m = Self::learn(g, mask, first.as_ref())?;
        m.calibrate(g, mask);
        Some(m)
    }

    /// Score of a codon in sight of the one before it: `w` holds both.
    pub fn pair(&self, w: &[u8]) -> f32 { if w.iter().any(|&b| b > 3) { STOP } else { self.s[w.iter().fold(0, |h, &b| h << 2 | b as usize)] } }

    /// Mean score per codon pair of a frame, without looking for its best part.
    fn mean(&self, x: &[u8], rev: bool) -> f32 {
        let y = if rev { revcomp(x) } else { x.to_vec() };
        let n = y.len() / 3;
        if n < 2 { return 0.0; }
        (0..n - 1).map(|i| self.pair(&y[3 * i..3 * i + 6])).sum::<f32>() / (n - 1) as f32
    }

    fn learn(g: &Genome, mask: &Mask, guide: Option<&Codons>) -> Option<Codons> {
        const TILE: usize = 1 << 20;
        let n = g.span();
        let zero = || (vec![0f64; PAIRS * GCS], vec![0f64; PAIRS * GCS]);
        let (cod, non) = (0..n.div_ceil(TILE)).into_par_iter().map(|t| {
            let (mut c, mut b) = zero();
            let (lo, hi) = (t * TILE, ((t + 1) * TILE).min(n));
            // open frames may cross tiles: read on, but count only frames that start here
            let end = (hi + 30_000).min(n);
            let s = &g.codes[lo..end];
            // GC class of the 300 bases around a position
            let mut at = vec![0u32; s.len() + 1];
            for (i, &x) in s.iter().enumerate() { at[i + 1] = at[i] + (x == 1 || x == 2) as u32; }
            let gc = |p: usize| { let (a, b) = (p.saturating_sub(150), (p + 150).min(s.len())); ((at[b] - at[a]) as usize * GCS / (b - a)).min(GCS - 1) * PAIRS };
            let bad = |i: usize| s[i] > 3 || mask.get(lo + i);
            let mut open: Vec<(usize, usize, bool)> = vec![];
            for rev in [false, true] { for f in 0..3 {
                let (mut a, mut i) = (f, f);
                while i + 3 <= s.len() {
                    let w = &s[i..i + 3];
                    let halt = if rev { matches!(w, [3, 3, 0] | [1, 3, 0] | [3, 1, 0]) } else { stop(w) };
                    if halt || bad(i) || bad(i + 2) || i + 6 > s.len() {
                        if (i - a) / 3 >= LONG && lo + a < hi && (a > f || lo == 0) { open.push((a, i, rev)); }
                        if lo + i >= hi { break; }
                        a = i + 3;
                    }
                    i += 3;
                }
            } }
            let rivals = |x: &(usize, usize, bool), y: &(usize, usize, bool)| x.1 > y.0 + 60 && y.1 > x.0 + 60;
            let mut used = vec![false; hi - lo];
            let worth: Vec<f32> = open.iter().map(|x| guide.map_or(0.0, |m| m.mean(&s[x.0..x.1], x.2))).collect();
            for k in 0..open.len() {
                let (a, i, rev) = open[k];
                if (0..open.len()).any(|j| j != k && rivals(&open[j], &open[k]) && (guide.is_none() || (worth[j], j) > (worth[k], k))) { continue; }
                // the ends may lie outside the gene
                for p in (a + 30..i.saturating_sub(33)).step_by(3) {
                    let mut x = 0;
                    if rev { for q in (0..6).rev() { x = x << 2 | comp(s[p + q]) as usize; } } else { for q in 0..6 { x = x << 2 | s[p + q] as usize; } }
                    c[gc(p) + x] += 1.0;
                }
                for u in &mut used[a..i.min(hi - lo)] { *u = true; }
            }
            for_kmers(s, 0..hi - lo, 6, |p, x| if !used[p] {
                let k = gc(p);
                b[k + x] += 1.0;
                let mut r = 0;
                let mut y = x;
                for _ in 0..6 { r = r << 2 | (3 - (y & 3)); y >>= 2; }
                b[k + r] += 1.0;
            });
            (c, b)
        }).reduce(zero, |mut a, b| { for (x, y) in a.0.iter_mut().zip(&b.0) { *x += y; } for (x, y) in a.1.iter_mut().zip(&b.1) { *x += y; } a });
        // genes differ from the rest of the genome in GC content; that alone must not look like coding,
        // so the rest is weighted to the GC distribution of the genes
        let (by, rest) = (cod, non);
        let (mut cod, mut non) = (vec![0f64; PAIRS], vec![0f64; PAIRS]);
        for (c, b) in by.chunks(PAIRS).zip(rest.chunks(PAIRS)) {
            let (nc, nb) = (c.iter().sum::<f64>(), b.iter().sum::<f64>());
            for i in 0..PAIRS { cod[i] += c[i]; if nb > 0.0 { non[i] += b[i] * nc / nb; } }
        }
        let seen = cod.iter().sum::<f64>() as u64;
        if seen < 20_000 { return None; }
        // probability of the second codon given the first, leaning on overall codon use where pairs are rare
        let given = |v: &[f64]| -> Vec<f64> {
            let mut one = [0f64; 64];
            for (i, x) in v.iter().enumerate() { one[i & 63] += x; }
            let t: f64 = one.iter().sum::<f64>().max(1.0);
            (0..PAIRS).map(|i| { let r = &v[i & !63..(i & !63) + 64]; (v[i] + 20.0 * (one[i & 63] + 0.1) / (t + 6.4)) / (r.iter().sum::<f64>() + 20.0) }).collect()
        };
        let (p, q) = (given(&cod), given(&non));
        let s = (0..PAIRS).map(|i| { let c = [(i >> 4 & 3) as u8, (i >> 2 & 3) as u8, (i & 3) as u8]; if stop(&c) { STOP } else { (p[i] / q[i]).ln() as f32 } }).collect();
        Some(Codons { s, seen, likely: LIKELY, sure: SURE })
    }

    /// Windows of the genome read backwards, which keeps their composition but not their codons, with `side`
    /// bases more on both sides, where `N` stands for repeats. Exons keep their rhythm in reverse and are
    /// left out.
    pub fn silent(&self, g: &Genome, mask: &Mask, side: usize, step: usize) -> Vec<Vec<u8>> {
        let step = (g.span() / 100_000).max(step);
        (0..g.span().saturating_sub(W + 2 * side) / step).into_par_iter().filter_map(|i| {
            let p = side + i * step;
            if (p..p + W).any(|q| mask.get(q) || g.codes[q] > 3) || self.best(&g.codes[p - side..p + W + side]).score >= self.likely { return None; }
            Some((p - side..p + W + side).rev().map(|q| if mask.get(q) { N } else { g.codes[q] }).collect())
        }).collect()
    }

    /// Measure how high sequence scores that is not coding.
    fn calibrate(&mut self, g: &Genome, mask: &Mask) {
        let mut v: Vec<f32> = self.silent(g, mask, 0, W).par_iter().map(|x| self.best(x).score).collect();
        if v.len() < 1000 { return; }
        v.sort_unstable_by(f32::total_cmp);
        let top = |share: usize| v[v.len() - 1 - v.len() / share];
        (self.likely, self.sure) = (top(20).max(3.0), top(100).max(4.0));
    }

    /// Best coding stretch of each strand over its three frames, in nats.
    pub fn both(&self, x: &[u8]) -> [Stretch; 2] {
        let mut o = [Stretch::default(), Stretch { rev: true, ..Default::default() }];
        let n = x.len();
        let r = revcomp(x);
        for (o, x) in o.iter_mut().zip([x, &r[..]]) {
            for f in 0..3 {
                let (mut c, mut from) = (0f32, f);
                let mut i = f;
                while i + 6 <= n {
                    c += self.pair(&x[i..i + 6]);
                    if c <= 0.0 { c = 0.0; from = i + 3; }
                    else if c > o.score { (o.score, o.s, o.e) = if o.rev { (c, (n - i - 6) as u32, (n - from) as u32) } else { (c, from as u32, i as u32 + 6) }; }
                    i += 3;
                }
            }
        }
        o
    }

    /// Best coding stretch over both strands.
    pub fn best(&self, x: &[u8]) -> Stretch { let [a, b] = self.both(x); if b.score > a.score { b } else { a } }
}

/// Scores above which a stretch is likely or surely coding, where they cannot be measured.
const LIKELY: f32 = 6.0;
const SURE: f32 = 9.0;

#[cfg(test)]
pub(crate) mod tests {
    use super::*;

    /// Codons with a bias at every position, as in real genes; the opposite strand meets stops.
    pub fn gene(r: &mut Rng, n: usize) -> Vec<u8> {
        (0..n).flat_map(|_| loop { let c = [[0u8, 2, 2, 2, 1, 3][r.below(6)], [0, 1, 3, 3, 0, 2][r.below(6)], [1, 1, 1, 3, 2, 0][r.below(6)]]; if !stop(&c) { break c; } }).collect()
    }

    #[test]
    fn learns_genes_and_finds_them() {
        let mut r = Rng(9);
        let mut s = r.seq(20_000);
        for i in 0..120 { let c = gene(&mut r, 400); s.extend(if i % 2 == 0 { c } else { revcomp(&c) }); s.extend(r.seq(4000)); }
        let g = Genome::from_seqs(&[("t".into(), s)]);
        let m = Codons::train(&g, &Mask::new(g.span())).unwrap();
        assert!(m.seen > 35_000);
        for rev in [false, true] {
            let e = gene(&mut r, 70);
            let x = [r.seq(101), if rev { revcomp(&e) } else { e }, r.seq(100)].concat();
            let b = m.best(&x);
            assert!(b.score > 15.0 && b.s.abs_diff(101) < 90 && b.e.abs_diff(311) < 90, "{b:?}");
        }
        let n = (0..200).filter(|_| m.best(&r.seq(300)).score > SURE).count();
        assert!(n <= 4, "{n}");
        assert!(Codons::train(&Genome::from_seqs(&[("t".into(), r.seq(5000))]), &Mask::new(6000)).is_none());
    }
}
