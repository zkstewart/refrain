//! Discovery of interspersed families without structural assumptions: repeated k-mers, most frequent
//! first, are grown into families with the shared engine; copies are masked before moving on.

use crate::family::*;
use crate::seq::*;
use rayon::prelude::*;
use std::collections::HashMap;

#[derive(Clone, Debug)]
pub struct DenovoOpts {
    /// seed length; chosen from the genome size when 0
    pub k: usize,
    pub min_count: u32,
    pub min_copies: usize,
    pub min_len: usize,
    pub batch: usize,
}
impl Default for DenovoOpts { fn default() -> Self { DenovoOpts { k: 0, min_count: 3, min_copies: 3, min_len: 60, batch: 512 } } }

#[derive(Clone, Copy)]
struct Seed { x: u64, n: u32 }

fn code(s: &[u8]) -> Option<u64> { let mut x = 0; for &c in s { if c > 3 { return None; } x = x << 2 | c as u64; } Some(x) }
fn rc(mut x: u64, k: usize) -> u64 { let mut r = 0; for _ in 0..k { r = r << 2 | (3 - (x & 3)); x >>= 2; } r }

/// Unmasked occurrences of a seed on both strands, as (position, reverse).
fn occurrences(f: &Finder, x: u64, k: usize, mask: &Mask) -> Vec<(u32, bool)> {
    let s = f.ix.k;
    let mut o = vec![];
    let r = rc(x, k);
    for (y, rev) in [(x, false), (r, true)] {
        if rev && r == x { break; }
        for &p in f.ix.get((y >> (2 * (k - s))) as usize) {
            let p0 = p as usize;
            if p0 + k <= f.g.span() && code(&f.g.codes[p0..p0 + k]) == Some(y) && !mask.get(p0) && !mask.get(p0 + k - 1) { o.push((p, rev)); }
        }
    }
    o
}

/// All k-mers seen at least `min` times outside the mask, counting both strands, from the shorter
/// k-mer index: each index bucket is grouped by the bases that follow.
fn seeds(f: &Finder, k: usize, min: u32, mask: &Mask) -> Vec<Seed> {
    let s = f.ix.k;
    let ext = k - s;
    let g = f.g;
    let low = |x: u64| { let s: Vec<u8> = (0..k).map(|i| (x >> (2 * i)) as u8 & 3).collect(); tri_entropy(&s) < 2.6 };
    // decided bucket by bucket: k-mers that occur twice by chance outnumber the seeds many times over
    let mut v: Vec<Seed> = (0..1usize << (2 * s)).into_par_iter().with_min_len(1 << 12).flat_map_iter(|b| {
        let mut e: Vec<u64> = f.ix.get(b).iter().filter_map(|&p| {
            let p = p as usize;
            if p + k > g.span() || mask.get(p) || mask.get(p + k - 1) { return None; }
            code(&g.codes[p + s..p + k])
        }).collect();
        e.sort_unstable();
        let mut o = vec![];
        for r in e.chunk_by(|a, b| a == b) {
            let (x, n) = ((b as u64) << (2 * ext) | r[0], r.len() as u32);
            // with three or more copies one strand always repeats
            if n < min.div_ceil(2) || low(x) { continue; }
            let y = rc(x, k);
            let m = if y == x { 0 } else { f.ix.get((y >> (2 * ext)) as usize).iter().filter(|&&p| { let p = p as usize; p + k <= g.span() && code(&g.codes[p..p + k]) == Some(y) && !mask.get(p) && !mask.get(p + k - 1) }).count() as u32 };
            // the strand with more occurrences represents the seed; ties go to the smaller code
            if m > n || (m == n && y < x) || n + m < min { continue; }
            o.push(Seed { x, n: n + m });
        }
        o
    }).collect();
    v.shrink_to_fit();
    v.par_sort_unstable_by_key(|s| (std::cmp::Reverse(s.n), s.x));
    v
}

/// Shortest seed with at least seven times as many different words as the genome has bases. With fewer,
/// most seeds seen three times are chance: their number grows with the square of that ratio.
pub fn seed_length(genome: usize) -> usize { ((7.0 * genome as f64).ln() / 4f64.ln()).ceil().clamp(12.0, 18.0) as usize }

/// Discover families in the unmasked genome. Copies of accepted families are added to `mask`.
pub fn discover(f: &Finder, mask: &mut Mask, o: &DenovoOpts, so: &SearchOpts, go: &GrowOpts, log: &dyn Fn(String)) -> Vec<Family> {
    let k = if o.k > 0 { o.k } else { seed_length(f.g.span()) }.max(f.ix.k);
    let list = seeds(f, k, o.min_count, mask);
    log(format!("{} seeds of length {k} with {} or more copies", list.len(), o.min_count));
    let mut tried = Mask::new(f.g.span());
    let mut out: Vec<Family> = vec![];
    let mut at = 0;
    let mut nb = 0;
    while at < list.len() {
        // assemble a batch of seeds that lie in different places
        let mut batch: Vec<Vec<(u32, bool)>> = vec![];
        let mut near: HashMap<u32, u32> = HashMap::new();
        let mut looked = 0;
        while at < list.len() && batch.len() < o.batch && looked < 40 * o.batch {
            let chunk = &list[at..(at + 4 * o.batch).min(list.len())];
            let occ: Vec<Vec<(u32, bool)>> = chunk.par_iter().map(|s| {
                let v = occurrences(f, s.x, k, mask);
                let fresh = v.iter().filter(|p| !tried.get(p.0 as usize + k / 2)).count();
                if v.len() >= o.min_count as usize && fresh * 2 > v.len() { v } else { vec![] }
            }).collect();
            for v in occ {
                at += 1; looked += 1;
                if v.is_empty() { continue; }
                let id = batch.len() as u32;
                let clash = v.iter().filter(|p| near.contains_key(&(p.0 >> 11))).count();
                if clash * 3 > v.len() { continue; } // left for the next pass over these positions
                for p in &v { let b = p.0 >> 11; for q in b.saturating_sub(1)..=b + 1 { near.insert(q, id); } }
                batch.push(v);
                if batch.len() >= o.batch { break; }
            }
        }
        if batch.is_empty() { continue; }
        nb += 1;
        let m = &*mask;
        let mut fams: Vec<(usize, Option<Family>)> = batch.par_iter().enumerate().with_max_len(1).map(|(i, v)| {
            let x = from_seed(f, v, k, m, so, go);
            (i, x)
        }).collect();
        fams.sort_by_key(|(i, x)| (std::cmp::Reverse(x.as_ref().map_or(0, |x| x.copies.iter().map(|c| c.iv.len() as u64).sum::<u64>())), *i));
        let mut acc = vec![];
        for (i, fam) in fams {
            for p in &batch[i] { tried.set(Iv::new(p.0, p.0 + k as u32)); }
            let Some(fam) = fam else { continue };
            for c in &fam.copies { tried.set(c.iv); }
            if fam.cons.len() < o.min_len || fam.copies.len() < o.min_copies { continue; }
            // copies may have been claimed by a better family of this batch
            let live = fam.copies.iter().filter(|c| mask.frac(c.iv) < 0.5).count();
            if live < o.min_copies || live * 2 < fam.copies.len() { continue; }
            for c in &fam.copies { mask.set(c.iv); }
            acc.push(fam);
        }
        // sampled families still have unseen copies: mask those too
        let rest: Vec<Vec<Copy>> = acc.par_iter().with_max_len(1).map(|x| if x.searched < 1.0 { f.search_all(&x.cons, Some(&*mask), so) } else { vec![] }).collect();
        for v in rest { for c in v { mask.set(c.iv); } }
        if nb % 20 == 0 || nb < 4 { log(format!("  batch {nb}: seed {at} of {}, {} families, {:.1} Mb masked", list.len(), out.len() + acc.len(), mask.count() as f64 / 1e6)); }
        out.extend(acc);
    }
    out
}

fn from_seed(f: &Finder, occ: &[(u32, bool)], k: usize, mask: &Mask, so: &SearchOpts, go: &GrowOpts) -> Option<Family> {
    let mut a: Vec<(u32, bool)> = if occ.len() > go.max_copies { (0..go.max_copies).map(|i| occ[i * occ.len() / go.max_copies]).collect() } else { occ.to_vec() };
    // anchor at the seed centre
    let h = (k / 2) as u32;
    for p in &mut a { p.0 += if p.1 { k as u32 - h } else { h }; }
    let g = GrowOpts { grace: 60, sharp: 0.8, ..go.clone() };
    let (r, _) = f.grow_side(&a, true, go.max_len / 2, Some(mask), &g);
    let (mut l, _) = f.grow_side(&a, false, go.max_len / 2, Some(mask), &g);
    l.reverse();
    l.extend(r);
    if l.len() < 50 { return None; }
    let fam = f.build(&l, Some(mask), so, go, false)?;
    if fam.copies.len() <= 12 && f.independent_support(&fam, 0.001) < 3 { return None; }
    Some(fam)
}

/// A second, more sensitive pass over what k-mer seeding leaves: old copies rarely share a long exact
/// word. Windows of unexplained sequence are searched against the genome with short seeds and gapped
/// alignment, and those with enough relatives are grown into families.
pub fn sweep(f: &Finder, mask: &mut Mask, min_copies: usize, so: &SearchOpts, go: &GrowOpts, log: &dyn Fn(String)) -> Vec<Family> {
    const WIN: u32 = 300;
    let mut wins: Vec<Iv> = vec![];
    for (o, l) in f.g.offs.iter().zip(&f.g.lens) {
        let mut s = *o;
        while s + WIN / 2 <= o + l { wins.push(Iv::new(s, (s + WIN).min(o + l))); s += WIN; }
    }
    // spread the work, so that neighbours of one new family are not all grown at once
    wins.sort_by_key(|w| (w.s / WIN).wrapping_mul(0x9E37_79B1));
    let quick = SearchOpts { max_seeds: 60_000, max_evalue: 1e-3, ..so.clone() };
    let mut out: Vec<Family> = vec![];
    let mut looked = 0;
    for batch in wins.chunks(1 << 14) {
        let m = &*mask;
        let mut fams: Vec<(usize, Family)> = batch.par_iter().enumerate().with_max_len(8).filter_map(|(i, w)| {
            // longest unexplained stretch of the window
            let (mut best, mut at) = (Iv::new(w.s, w.s), w.s);
            for p in w.s..=w.e { if p == w.e || m.get(p as usize) || f.g.codes[p as usize] > 3 { if p - at > best.len() { best = Iv::new(at, p); } at = p + 1; } }
            if best.len() < 100 { return None; }
            let q = f.g.slice(best).to_vec();
            if tri_entropy(&q) < 4.2 { return None; }
            let (c, frac) = f.search(&q, Some(m), &quick);
            // copies nearby are tandem duplications
            let far = c.iter().filter(|c| c.iv.s.abs_diff(best.s) > 20_000).count();
            if (far as f64 / frac) < min_copies as f64 - 1.0 { return None; }
            let x = f.build(&q, Some(m), so, go, false)?;
            (x.copies.len() >= min_copies && x.cons.len() >= 80 && f.independent_support(&x, 1e-3) >= min_copies.min(4)).then_some((i, x))
        }).collect();
        looked += batch.len();
        fams.sort_by_key(|(i, x)| (std::cmp::Reverse(x.copies.iter().map(|c| c.iv.len() as u64).sum::<u64>()), *i));
        let mut acc = vec![];
        for (_, x) in fams {
            let live = x.copies.iter().filter(|c| mask.frac(c.iv) < 0.5).count();
            if live < min_copies || live * 2 < x.copies.len() { continue; }
            for c in &x.copies { mask.set(c.iv); }
            acc.push(x);
        }
        let rest: Vec<Vec<Copy>> = acc.par_iter().with_max_len(1).map(|x| if x.searched < 1.0 { f.search_all(&x.cons, Some(&*mask), so) } else { vec![] }).collect();
        for v in rest { for c in v { mask.set(c.iv); } }
        out.extend(acc);
    }
    log(format!("{looked} windows of unexplained sequence swept: {} more families, {:.1} Mb masked", out.len(), mask.count() as f64 / 1e6));
    out
}
