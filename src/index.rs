//! Exact k-mer position index of the genome (forward strand; queries are searched on both strands).

use crate::seq::{Genome, Mask};
use rayon::prelude::*;
use std::sync::atomic::{AtomicU32, Ordering::Relaxed};

pub struct KmerIndex {
    pub k: usize,
    off: Vec<u32>,
    pos: Vec<u32>,
    /// matches per base, both strands together, that sequence of this genome has by chance
    pub chance: f64,
}

/// Call `f(start position, k-mer code)` for every N-free k-mer starting in `range`.
#[inline(always)]
pub fn for_kmers<F: FnMut(usize, usize)>(codes: &[u8], range: std::ops::Range<usize>, k: usize, mut f: F) {
    let m = if k * 2 >= usize::BITS as usize { usize::MAX } else { (1usize << (2 * k)) - 1 };
    let (mut x, mut l) = (0usize, 0usize);
    let end = (range.end + k - 1).min(codes.len());
    for i in range.start..end {
        let c = codes[i];
        if c > 3 { l = 0; x = 0; continue; }
        x = (x << 2 | c as usize) & m;
        l += 1;
        if l >= k { f(i + 1 - k, x); }
    }
}

pub fn rc_kmer(mut x: usize, k: usize) -> usize {
    let mut r = 0;
    for _ in 0..k { r = r << 2 | (3 - (x & 3)); x >>= 2; }
    r
}

/// K-mers made of a repeated unit of up to 3 bases seed only spurious alignments.
pub fn is_simple(x: usize, k: usize) -> bool {
    (1..=3).any(|p| { let m = (1usize << (2 * (k - p))) - 1; (x >> (2 * p)) & m == x & m })
}

fn chunks(n: usize) -> Vec<std::ops::Range<usize>> {
    let c = 1 << 20;
    (0..n.div_ceil(c)).map(|i| i * c..((i + 1) * c).min(n)).collect()
}

impl KmerIndex {
    /// Index every k-mer whose first and last base are unmasked.
    pub fn build(g: &Genome, k: usize, mask: Option<&Mask>) -> KmerIndex {
        let n = 1usize << (2 * k);
        let cnt: Vec<AtomicU32> = (0..n + 1).into_par_iter().map(|_| AtomicU32::new(0)).collect();
        let keep = |p: usize| mask.is_none_or(|m| !m.get(p) && !m.get(p + k - 1));
        let ch = chunks(g.span());
        ch.par_iter().for_each(|r| for_kmers(&g.codes, r.clone(), k, |p, x| if p < r.end && !is_simple(x, k) && keep(p) { cnt[x].fetch_add(1, Relaxed); }));
        let mut off = vec![0u32; n + 1];
        let mut s = 0u32;
        for i in 0..n { off[i] = s; s += cnt[i].load(Relaxed); cnt[i].store(off[i], Relaxed); }
        off[n] = s;
        let pos: Vec<AtomicU32> = (0..s as usize).into_par_iter().map(|_| AtomicU32::new(0)).collect();
        ch.par_iter().for_each(|r| for_kmers(&g.codes, r.clone(), k, |p, x| if p < r.end && !is_simple(x, k) && keep(p) {
            pos[cnt[x].fetch_add(1, Relaxed) as usize].store(p as u32, Relaxed);
        }));
        drop(cnt);
        let mut pos: Vec<u32> = pos.into_iter().map(|a| a.into_inner()).collect();
        // concurrent filling leaves buckets unordered; sort them so results are deterministic
        let mut parts: Vec<&mut [u32]> = Vec::new();
        let mut rest: &mut [u32] = &mut pos;
        let step = 1 << 12;
        let mut bounds = Vec::new();
        for b in (0..n).step_by(step) {
            let e = (b + step).min(n);
            let (a, r) = rest.split_at_mut((off[e] - off[b]) as usize);
            parts.push(a); bounds.push(b); rest = r;
        }
        parts.into_par_iter().zip(bounds).for_each(|(p, b)| {
            let base = off[b] as usize;
            for x in b..(b + step).min(n) { p[off[x] as usize - base..off[x + 1] as usize - base].sort_unstable(); }
        });
        let mut ix = KmerIndex { k, off, pos, chance: 0.0 };
        ix.chance = ix.chance_matches(g);
        ix
    }

    /// Windows spread over the genome are looked up backwards, without taking the complement. That keeps
    /// their composition, but nothing descends from a sequence read backwards, so that even windows full
    /// of repeats match by chance only. Even composition would give 2 n / 4^k; real genomes have several
    /// times that. The median is taken because simple repeats and satellites that read alike in both
    /// directions do match themselves, and may fill a tenth of a complete genome.
    fn chance_matches(&self, g: &Genome) -> f64 {
        const WIN: usize = 1000;
        let n = g.span().div_ceil(WIN).min(8192);
        let mut v: Vec<f64> = (0..n).into_par_iter().filter_map(|i| {
            let s = (i as u64 * g.span() as u64 / n as u64) as usize;
            let w: Vec<u8> = g.codes[s..(s + WIN).min(g.span())].iter().rev().copied().collect();
            let (mut hits, mut len) = (0, 0);
            for_kmers(&w, 0..w.len(), self.k, |_, x| { hits += self.get(x).len() + self.get(rc_kmer(x, self.k)).len(); len += 1; });
            (len * 2 >= WIN).then_some(hits as f64 / len as f64)
        }).collect();
        v.sort_unstable_by(f64::total_cmp);
        if v.is_empty() { return 2.0 * self.len() as f64 / 4f64.powi(self.k as i32); }
        v[v.len() / 2]
    }
    #[inline(always)]
    pub fn get(&self, x: usize) -> &[u32] { &self.pos[self.off[x] as usize..self.off[x + 1] as usize] }
    pub fn len(&self) -> usize { self.pos.len() }
    pub fn is_empty(&self) -> bool { self.pos.is_empty() }
}

/// Saturating counts of canonical k-mers, skipping masked bases.
pub fn count_kmers(g: &Genome, k: usize, mask: Option<&Mask>) -> Vec<u16> {
    let c: Vec<std::sync::atomic::AtomicU16> = (0..1usize << (2 * k)).into_par_iter().map(|_| 0.into()).collect();
    chunks(g.span()).par_iter().for_each(|r| {
        let m = (1usize << (2 * k)) - 1;
        let (mut f, mut v, mut l) = (0usize, 0usize, 0usize);
        for i in r.start..(r.end + k - 1).min(g.span()) {
            let b = g.codes[i];
            if b > 3 || mask.is_some_and(|m| m.get(i)) { l = 0; continue; }
            f = (f << 2 | b as usize) & m;
            v = v >> 2 | (3 - b as usize) << (2 * (k - 1));
            l += 1;
            if l >= k {
                let a = &c[f.min(v)];
                if a.load(Relaxed) < u16::MAX - 64 { a.fetch_add(1, Relaxed); }
            }
        }
    });
    c.into_iter().map(|a| a.into_inner()).collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::seq::{revcomp, Rng, Iv};
    #[test]
    fn index_finds_all_positions() {
        let mut r = Rng(3);
        let s = r.seq(50_000);
        let g = Genome::from_seqs(&[("a".into(), s.clone()), ("b".into(), revcomp(&s))]);
        let ix = KmerIndex::build(&g, 8, None);
        let mut n = 0;
        for_kmers(&g.codes, 0..g.span(), 8, |p, x| if !is_simple(x, 8) { n += 1; assert!(ix.get(x).binary_search(&(p as u32)).is_ok()); });
        assert_eq!(n, ix.len());
        let c = count_kmers(&g, 8, None);
        for_kmers(&s, 0..s.len(), 8, |_, x| assert!(c[x.min(rc_kmer(x, 8))] >= 2));
        let mut m = Mask::new(g.span());
        m.set(Iv::new(0, 40_000));
        assert!(KmerIndex::build(&g, 8, Some(&m)).len() < n - 39_000);
    }

    #[test]
    fn chance_is_measured_beside_repeats_and_mirrored_satellites() {
        // three quarters A and T, as in many genomes
        let mut r = Rng(4);
        let mut at = |n: usize| -> Vec<u8> { (0..n).map(|_| { let x = r.f(); if x < 0.38 { 0 } else if x < 0.5 { 1 } else if x < 0.62 { 2 } else { 3 } }).collect() };
        let (mut s, family, other) = (at(800_000), at(2000), at(100_000));
        for _ in 0..80 { s.extend(&family); }
        s.extend([0, 0, 3, 0, 3].repeat(24_000));
        let ix = KmerIndex::build(&Genome::from_seqs(&[("a".into(), s)]), 8, None);
        // what an unrelated sequence of this composition finds
        let mut hits = 0;
        for_kmers(&other, 0..other.len(), 8, |_, x| hits += ix.get(x).len() + ix.get(rc_kmer(x, 8)).len());
        let (true_rate, even) = (hits as f64 / other.len() as f64, 2.0 * ix.len() as f64 / 4f64.powi(8));
        assert!(ix.chance > 1.5 * even && (0.7..1.2).contains(&(ix.chance / true_rate)), "{} measured, {true_rate} true, {even} if composition were even", ix.chance);
    }
}
