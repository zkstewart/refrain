//! From raw families to a compact library: join fragments of one element, split chimeras, merge
//! redundant models, take nested elements out of their hosts, and reject duplications that are not
//! transposition (segmental duplications, clustered gene families).
//!
//! All decisions rest on one table: every model's copies in the genome (`Entry`). Only models that
//! change are searched again.

use crate::align::*;
use crate::family::*;
use crate::index::{for_kmers, is_simple, rc_kmer, KmerIndex};
use crate::seq::*;
use crate::types::*;
use rayon::prelude::*;
use std::collections::{HashMap, HashSet};

/// A model with its copies in the genome, in genomic order. Alignment operations are dropped.
#[derive(Clone, Debug)]
pub struct Entry {
    pub model: Model,
    pub copies: Vec<Copy>,
    /// in blocks with a `block_hash` above this, abundant parts of the model were not searched for
    pub cut: u32,
    pub sup: Support,
    /// encodes proteins of transposable elements; survives changes of the consensus
    te: bool,
    /// for each copy, the genomic points `EDGE` bases inside the left and right model end (or `NONE`)
    inner: Vec<[u32; 2]>,
}

const EDGE: u32 = 24;
const NONE: u32 = u32::MAX;

/// What the copies say about a model's ends and independence.
#[derive(Clone, Copy, Debug, Default)]
pub struct Support {
    /// copies reaching each end of the model
    pub reach: [u32; 2],
    /// fraction of pairs of those copies that stay homologous beyond the end
    pub leak: [f32; 2],
    pub full: u32,
    /// insertions, counting once those that share a flank; pieces of an interrupted copy are linked
    pub independent: u32,
    /// separate places in the genome: groups of copies further apart than `cluster_gap`
    pub clusters: u32,
    /// the same where the model is well covered: at least a quarter of it is seen in this many places.
    /// Unlike `clusters` it is not inflated by a small abundant repeat within a duplication
    pub places: u32,
    /// the same with `NEAR`, the usual spacing in arrays of duplicated genes
    pub arrays: u32,
    /// -ln p of a target site duplication at the ends
    pub tsd: f32,
    pub tsd_len: u8,
    pub tir: u32,
    /// lengths of the direct terminal repeat and of the poly-A (or poly-T) tail
    pub ltr: u32,
    pub tail: u32,
}

impl Support {
    /// The ends look like those of a transposed element.
    pub fn terminal(&self) -> bool { self.tsd > 7.0 || self.tir > 0 || self.ltr > 0 || self.tail > 0 }
    /// Copies that end where the model ends, at its less certain end.
    fn ends(&self) -> f64 { (0..2).map(|i| self.reach[i] as f64 * (1.0 - self.leak[i] as f64)).fold(f64::MAX, f64::min) }
}

/// Bases by which a copy may miss a model end and still count as reaching it.
const TOL: u32 = 15;
const FLANK: usize = 150;
/// score of an alignment continuing beyond an end; chance exceeds it once in about 10^4 pairs
const LEAK: i32 = 100;
const NEAR: u32 = 15_000;
/// Copies closer than this may stem from one local duplication; smaller in genomes too small to
/// hold many such windows.
fn cluster_gap(g: &Genome) -> u32 { (g.span() / 200).clamp(1_000, 50_000) as u32 }
/// A model has to explain this many times its own length that better models do not explain. With 1.5,
/// 3 and 6 a 20 Mb piece of rice kept 897, 749 and 325 models at a base sensitivity of 81, 80 and 73%.
const WORTH: f64 = 2.5;
/// longest sequence missing between two joined fragments
const GAP: i64 = 2_000;

/// A plain model from a discovered family.
pub fn from_family(id: String, fam: &Family) -> Model {
    let full = fam.copies.iter().filter(|c| c.qs <= TOL && c.qe + TOL >= fam.cons.len() as u32).count() as u32;
    Model { id, class: "Unknown".into(), cons: fam.cons.clone(), parts: vec![], domains: vec![], period: None,
        ev: Evidence { independent: fam.copies.len() as u32, full_length: full, ..Default::default() } }
}

/// Copies of a sequence, best first, and the `block_hash` up to which they are complete.
///
/// Abundant sequence is searched in a sample of the genome that is large enough to settle every question
/// asked here. What is not abundant is searched everywhere: a rare element that carries a piece of an
/// abundant one would otherwise be judged by the few of its copies that happen to be in the sample.
pub fn find(f: &Finder, q: &[u8], mask: Option<&Mask>) -> (Vec<Copy>, u32) {
    /// k-mer matches per base of an abundant sequence that make a sufficient sample, chance aside
    const DEPTH: f64 = 60.0;
    /// 64-kb blocks a sample has to contain
    const BLOCKS: f64 = 60.0;
    let k = f.ix.k;
    let mut hits = vec![0usize; q.len()];
    if q.len() >= k { for_kmers(q, 0..q.len() + 1 - k, k, |i, x| hits[i] = f.ix.get(x).len() + f.ix.get(rc_kmer(x, k)).len()); }
    let tot: usize = hits.iter().sum();
    // about as many seeds as 150 complete copies have, on top of chance matches
    const ENOUGH: usize = 120_000;
    let chance = f.by_chance(q.len());
    let most = ENOUGH + chance as usize;
    let common = 40 + (2.0 * f.ix.chance) as usize;
    if tot <= most { return (f.search(q, mask, &SearchOpts { max_seeds: usize::MAX, ..Default::default() }).0, u32::MAX); }
    // stretches in which k-mers are common on average, and what borders on them
    let mut sum: Vec<usize> = Vec::with_capacity(hits.len() + 1);
    sum.push(0);
    for &h in &hits { sum.push(sum[sum.len() - 1] + h); }
    let at = |i: usize| { let (a, b) = (i.saturating_sub(40), (i + 41).min(hits.len())); sum[b] - sum[a] > common * (b - a) };
    let abundant = merge((0..hits.len()).filter(|&i| at(i)).map(|i| Iv::new((i as u32).saturating_sub(40), (i as u32 + 41).min(q.len() as u32))).collect(), 0);
    let len: usize = abundant.iter().map(|i| i.len() as usize).sum();
    let mut depth: Vec<usize> = abundant.iter().flat_map(|i| hits[i.s as usize..i.e as usize].iter().copied()).collect();
    depth.sort_unstable();
    let mut frac = most as f64 / tot as f64;
    if let Some(&d) = depth.get(depth.len() / 4) { frac = frac.min((DEPTH / (d as f64 - f.ix.chance).max(1.0)).max(BLOCKS * 65536.0 / f.g.span() as f64)); }
    let (mut v, frac) = f.search(q, mask, &SearchOpts { max_seeds: ((tot as f64 - chance) * frac) as usize, ..Default::default() });
    if len > 0 && q.len() >= len + 100 {
        v.extend(f.search(q, mask, &SearchOpts { max_seeds: ENOUGH, unseeded: abundant, ..Default::default() }).0);
        v.sort_by_key(|c| (-c.score, c.iv.s, c.rev));
        v = resolve(v);
    }
    (v, (frac * u32::MAX as f64) as u32)
}

fn copies_of(f: &Finder, q: &[u8], mask: Option<&Mask>) -> (Vec<Copy>, Vec<[u32; 2]>, u32) {
    let (mut v, cut) = find(f, q, mask);
    v.sort_unstable_by_key(|c| (c.iv, c.rev, c.qs));
    let n = q.len() as u32;
    let at = |c: &Copy, p: u32| if n > 2 * EDGE && c.qs + 8 <= p && c.qe >= p + 8 { c.locate(p) } else { NONE };
    let inner = v.iter().map(|c| [at(c, EDGE), at(c, n.saturating_sub(EDGE))]).collect();
    for c in &mut v { c.ops = vec![]; }
    (v, inner, cut)
}

/// Find the copies of a model and assess them.
pub fn entry(f: &Finder, model: Model, mask: Option<&Mask>) -> Entry {
    let (copies, inner, cut) = copies_of(f, &model.cons, mask);
    let te = codes_te(&model.domains);
    let mut e = Entry { model, copies, cut, sup: Support::default(), te, inner };
    e.sup = assess(f, &e);
    e
}

/// `entry` for many models in parallel, keeping their order.
pub fn entries(f: &Finder, fams: Vec<Model>, mask: &Mask) -> Vec<Entry> {
    fams.into_par_iter().with_max_len(1).map(|m| entry(f, m, Some(mask))).collect()
}

/// Sequence next to a copy, read away from it, `left` meaning the consensus left end.
fn flank(g: &Genome, c: &Copy, left: bool, n: usize) -> Vec<u8> {
    let b = g.bounds(c.iv.s);
    if left == c.rev { g.slice(Iv::new(c.iv.e, c.iv.e.saturating_add(n as u32).min(b.e))).iter().map(|&x| if left { comp(x) } else { x }).collect() }
    else { g.slice(Iv::new(c.iv.s.saturating_sub(n as u32).max(b.s), c.iv.s)).iter().rev().map(|&x| if left { x } else { comp(x) }).collect() }
}

fn same_flank(a: &[u8], b: &[u8], sc: &Scoring) -> bool {
    let x = with_buf(|bf| extend::<false>(a, b, sc, bf, false));
    x.score >= LEAK && x.score - composition_bonus(&a[..x.q], &sc.bg, sc.unit) >= LEAK
}

/// Evenly spaced sample of at most `n` items.
fn sample<T: Clone>(v: &[T], n: usize) -> Vec<T> { if v.len() <= n { v.to_vec() } else { (0..n).map(|i| v[i * v.len() / n].clone()).collect() } }

struct Union(Vec<usize>);
impl Union {
    fn new(n: usize) -> Union { Union((0..n).collect()) }
    fn find(&mut self, mut x: usize) -> usize { while self.0[x] != x { self.0[x] = self.0[self.0[x]]; x = self.0[x]; } x }
    fn join(&mut self, a: usize, b: usize) { let (a, b) = (self.find(a), self.find(b)); self.0[a.max(b)] = a.min(b); }
    fn groups(&mut self) -> usize { (0..self.0.len()).filter(|&i| self.find(i) == i).count() }
}

/// Number of groups of copies once those closer than `gap` are linked.
fn clusters<'c>(copies: impl IntoIterator<Item = &'c Copy>, gap: u32) -> usize {
    let mut p: Vec<u32> = copies.into_iter().map(|c| c.iv.s).collect();
    p.sort_unstable();
    p.windows(2).filter(|w| w[1] - w[0] > gap).count() + !p.is_empty() as usize
}

fn assess(f: &Finder, e: &Entry) -> Support {
    let n = e.model.cons.len() as u32;
    let mut s = Support { clusters: clusters(&e.copies, cluster_gap(f.g)) as u32, arrays: clusters(&e.copies, NEAR.min(cluster_gap(f.g))) as u32, ..Default::default() };
    let mut at: Vec<u32> = (0..15u64).map(|i| ((2 * i + 1) * n as u64 / 30) as u32).map(|p| clusters(e.copies.iter().filter(|c| c.qs <= p && p < c.qe), cluster_gap(f.g)) as u32).collect();
    at.sort_unstable();
    s.places = at[at.len() * 3 / 4];
    let hit = |c: &Copy, left: bool| if left { c.qs <= TOL } else { c.qe + TOL >= n };
    for (i, left) in [(0, true), (1, false)] {
        let at: Vec<&Copy> = e.copies.iter().filter(|c| hit(c, left)).collect();
        s.reach[i] = at.len() as u32;
        let fl: Vec<Vec<u8>> = sample(&at, 14).into_iter().map(|c| flank(f.g, c, left, FLANK)).collect();
        let (mut same, mut all) = (0, 0);
        for a in 0..fl.len() { for b in a + 1..fl.len() { all += 1; same += same_flank(&fl[a], &fl[b], &f.sc) as u32; } }
        s.leak[i] = same as f32 / all.max(1) as f32;
    }
    // duplicated insertions share both their extent and a flank; what follows a piece is no flank if
    // it is the next piece of the same copy
    let v = sample(&(0..e.copies.len()).collect::<Vec<_>>(), 40);
    let fl: Vec<[Vec<u8>; 2]> = v.iter().map(|&i| {
        let c = &e.copies[i];
        let near = |j: Option<usize>| j.and_then(|j| e.copies.get(j)).is_some_and(|x| x.iv.s < c.iv.e.saturating_add(FLANK as u32) && c.iv.s < x.iv.e.saturating_add(FLANK as u32));
        let (dn, up) = (near(i.checked_sub(1)), near(Some(i + 1)));
        [true, false].map(|left| if if left == c.rev { up } else { dn } { vec![] } else { flank(f.g, c, left, FLANK) })
    }).collect();
    let v: Vec<&Copy> = v.into_iter().map(|i| &e.copies[i]).collect();
    let mut u = Union::new(v.len());
    for a in 0..v.len() { for b in a + 1..v.len() {
        if v[a].qs.abs_diff(v[b].qs) > 30 || v[a].qe.abs_diff(v[b].qe) > 30 { continue; }
        if u.find(a) != u.find(b) && (0..2).any(|i| same_flank(&fl[a][i], &fl[b][i], &f.sc)) { u.join(a, b); }
    } }
    s.independent = (u.groups() * insertions(e, 12_000).len()).div_ceil(v.len().max(1)) as u32;
    let full: Vec<&Copy> = e.copies.iter().filter(|c| hit(c, true) && hit(c, false)).collect();
    s.full = full.len() as u32;
    (s.tsd, s.tsd_len) = tsd(f.g, &sample(&full, 40), n);
    let q = &e.model.cons;
    s.tir = tir(q, &f.sc);
    if let Some(l) = lag(q, &f.sc) { if l.a.s <= 20 && l.b.e + 20 >= n && l.a.e <= l.b.s { s.ltr = l.a.len(); } }
    s.tail = tail(q);
    s
}

/// Direct duplication of the target site: exact matches between the bases left and right of the same
/// copy, against the rate between different copies. Returns -ln p after correction for the number of
/// offsets and lengths tried, and the length.
fn tsd(g: &Genome, full: &[&Copy], n: u32) -> (f32, u8) {
    const IN: usize = 3;
    const K: usize = 16;
    if full.len() < 2 { return (0.0, 0); }
    // last K bases before, and first K after, each candidate end position, two bits per base
    let code = |s: &[u8]| s.iter().try_fold(0u32, |x, &c| if c < 4 { Some(x << 2 | c as u32) } else { None });
    let mut l = vec![];
    let mut r = vec![];
    for c in full {
        let b = g.bounds(c.iv.s);
        let pad = (IN + K) as u32 + TOL;
        if c.iv.s < b.s + pad || c.iv.e + pad > b.e || c.iv.len() < 2 * TOL + 20 { continue; }
        // project the model ends onto the genome so that all copies are read at the same point
        let (a, z) = if c.rev { (c.iv.s - (n - c.qe), c.iv.e + c.qs) } else { (c.iv.s - c.qs, c.iv.e + (n - c.qe)) };
        let s = g.get(Iv::new(a - (IN + K) as u32, z + (IN + K) as u32), c.rev);
        let m = s.len();
        l.push((0..=2 * IN).map(|o| code(&s[o..o + K])).collect::<Vec<_>>());
        r.push((0..=2 * IN).map(|o| code(&s[m - K - o..m - o])).collect::<Vec<_>>());
    }
    let m = l.len();
    if m < 2 { return (0.0, 0); }
    let lens = [3usize, 4, 5, 6, 7, 8, 9, 10, 11];
    let eq = |a: Option<u32>, b: Option<u32>, k: usize| match (a, b) { (Some(a), Some(b)) => a & ((1u32 << (2 * k)) - 1) == b >> (2 * (K - k)), _ => false };
    // the last statistic accepts any length of at least 7 (LINEs and SINEs)
    let hits = |a: Option<u32>, b: Option<u32>| -> [bool; 10] { std::array::from_fn(|i| if i < 9 { eq(a, b, lens[i]) } else { (7..K).any(|k| eq(a, b, k)) }) };
    let (mut best, mut len) = (0.0, 0);
    let tests = ((2 * IN + 1).pow(2) * 10) as f64;
    for x in 0..=2 * IN { for y in 0..=2 * IN {
        let (mut obs, mut null, mut pairs) = ([0u32; 10], [0u32; 10], 0u32);
        for i in 0..m {
            for (o, h) in obs.iter_mut().zip(hits(l[i][x], r[i][y])) { *o += h as u32; }
            for d in 1..m.min(12) { pairs += 1; for (o, h) in null.iter_mut().zip(hits(l[i][x], r[(i + d) % m][y])) { *o += h as u32; } }
        }
        for t in 0..10 {
            if obs[t] < 2 { continue; }
            let floor = if t < 9 { 0.27f64.powi(lens[t] as i32) } else { 9.0 * 0.27f64.powi(7) };
            let p = (null[t] as f64 + 2.0 * floor) / (pairs as f64 + 2.0);
            let v = -(binom_tail(m as u32, obs[t], p.max(floor).min(0.99)).max(1e-300) * tests).ln();
            if v > best { best = v; len = if t < 9 { lens[t] as u8 } else { 7 }; }
        }
    } }
    (best as f32, len)
}

/// P(X >= k) for X ~ Binomial(n, p).
fn binom_tail(n: u32, k: u32, p: f64) -> f64 {
    let mut lc = 0.0; // ln of the binomial coefficient
    let mut s = 0.0;
    for i in 0..=n {
        if i > 0 { lc += ((n - i + 1) as f64 / i as f64).ln(); }
        if i >= k { s += (lc + i as f64 * p.ln() + (n - i) as f64 * (1.0 - p).ln()).exp(); }
    }
    s.min(1.0)
}

/// Length of a terminal inverted repeat, or 0.
fn tir(q: &[u8], sc: &Scoring) -> u32 {
    if q.len() < 60 { return 0; }
    let n = (q.len() / 2).min(200);
    let (a, b) = (&q[..n], revcomp(&q[q.len() - n..]));
    let mut o = 0;
    for (i, j) in [(0, 0), (1, 0), (0, 1), (2, 0), (0, 2), (3, 0), (0, 3)] {
        let x = with_buf(|bf| extend::<false>(&a[i..], &b[j..], sc, bf, false));
        if x.score - composition_bonus(&a[i..i + x.q], &sc.bg, sc.unit) >= 110 { o = o.max(x.q as u32); }
    }
    o
}

/// Length of a terminal poly-A (or, reversed, leading poly-T), or 0.
fn tail(q: &[u8]) -> u32 {
    let run = |it: &mut dyn Iterator<Item = bool>| { let (mut s, mut b, mut at) = (0i32, 0, 0); for (i, x) in it.take(80).enumerate() { s += if x { 1 } else { -3 }; if s > b { b = s; at = i + 1; } if s < b - 8 { break; } } if b >= 9 { at as u32 } else { 0 } };
    run(&mut q.iter().rev().map(|&c| c == 0)).max(run(&mut q.iter().map(|&c| c == 3)))
}

/// The strongest repeat of a sequence with itself on the same strand: `a` aligns to `b`.
#[derive(Clone, Copy, Debug)]
struct Lag { a: Iv, b: Iv }

fn lag(q: &[u8], sc: &Scoring) -> Option<Lag> {
    const KM: usize = 11;
    if q.len() < 200 { return None; }
    let mut v: Vec<(usize, u32)> = vec![];
    for_kmers(q, 0..q.len() + 1 - KM, KM, |p, x| if !is_simple(x, KM) { v.push((x, p as u32)); });
    v.sort_unstable();
    let mut d: Vec<(u32, u32)> = vec![];
    for i in 0..v.len() { for j in i + 1..(i + 6).min(v.len()) { if v[j].0 != v[i].0 { break; } let g = v[j].1 - v[i].1; if g >= 100 { d.push((g, v[i].1)); } } }
    if d.is_empty() { return None; }
    d.sort_unstable();
    let (mut at, mut top, mut i) = (0, 0, 0);
    for j in 0..d.len() { while d[j].0 - d[i].0 > 30 { i += 1; } if j + 1 - i > top { top = j + 1 - i; at = i; } }
    let w = &d[at..at + top];
    if w.len() < 4 { return None; }
    let (mut best, mut o) = (300, None);
    for m in [w[w.len() / 2], w[0], w[w.len() - 1]] {
        let (p, g) = (m.1 as usize, m.0 as usize);
        let mut s2 = sc.clone();
        s2.xdrop = 400; // repeats of old elements have drifted apart
        let x = with_buf(|bf| { let old = bf.drift; bf.drift = ((g / 2).max(50), (g / 2).max(50)); let x = align_at(q, q, p, p + g, &s2, bf, false); bf.drift = old; x });
        if x.score > best { best = x.score; o = Some(Lag { a: Iv::new(x.qs as u32, x.qe as u32), b: Iv::new(x.ts as u32, x.te as u32) }); }
    }
    o
}

// ---------------------------------------------------------------------------------------------
// relations between models

/// Alignment of model `a` to model `b`, chained across insertions and deletions of any length.
#[derive(Clone, Debug)]
pub struct Rel {
    pub a: usize,
    pub b: usize,
    pub rev: bool,
    /// extent on each model, and aligned bases
    pub ia: Iv,
    pub ib: Iv,
    pub aligned: u32,
    pub ident: f32,
}

/// All significant alignments between different models (each unordered pair is seen from both sides).
pub fn relate(seqs: &[&[u8]], sc: &Scoring) -> Vec<Rel> {
    let total: usize = seqs.iter().map(|s| s.len()).sum();
    if total == 0 { return vec![]; }
    let g = Genome::from_seqs(&seqs.iter().map(|s| (String::new(), s.to_vec())).collect::<Vec<_>>());
    let ix = KmerIndex::build(&g, if total < 1_000_000 { 9 } else if total < 4_000_000 { 10 } else { 11 }, None);
    let f = Finder { g: &g, ix: &ix, sc: sc.clone() };
    let so = SearchOpts { min_score: 180, max_evalue: 1e-3, min_hsp: 150, weak_hsp: 120, max_seeds: usize::MAX, ..Default::default() };
    seqs.par_iter().enumerate().with_max_len(1).flat_map_iter(|(a, s)| {
        let mut by: HashMap<(usize, bool), Vec<Copy>> = HashMap::new();
        for c in f.search(s, None, &so).0 { let b = g.seq_of(c.iv.s); if b != a { by.entry((b, c.rev)).or_default().push(c); } }
        let mut o: Vec<Rel> = by.into_iter().flat_map(|((b, rev), v)| chains(v).into_iter().take(3).map(move |v| (b, rev, v))).map(|(b, rev, v)| {
            let al: u32 = v.iter().map(|c| c.iv.len().min(c.qe - c.qs)).sum();
            let id = v.iter().map(|c| c.ident * c.iv.len() as f32).sum::<f32>() / v.iter().map(|c| c.iv.len()).sum::<u32>() as f32;
            let hull = |x: &dyn Fn(&Copy) -> (u32, u32)| Iv::new(v.iter().map(|c| x(c).0).min().unwrap(), v.iter().map(|c| x(c).1).max().unwrap());
            Rel { a, b, rev, ia: hull(&|c| (c.qs, c.qe)), ib: hull(&|c| (c.iv.s - g.offs[b], c.iv.e - g.offs[b])), aligned: al, ident: id }
        }).collect();
        o.sort_unstable_by_key(|r| (r.b, std::cmp::Reverse(r.aligned), r.rev, r.ib, r.ia));
        o
    }).collect()
}

/// Group the pieces of one alignment into co-linear chains, best first.
fn chains(mut v: Vec<Copy>) -> Vec<Vec<Copy>> {
    const SLACK: u32 = 20;
    v.sort_unstable_by_key(|c| (-c.score, c.iv, c.qs));
    let mut o: Vec<Vec<Copy>> = vec![];
    for c in v {
        let follows = |x: &Copy, y: &Copy| x.iv.e <= y.iv.s + SLACK && if c.rev { x.qs + SLACK >= y.qe } else { x.qe <= y.qs + SLACK };
        match o.iter_mut().find(|ch| ch.iter().all(|x| follows(x, &c) || follows(&c, x))) { Some(ch) => ch.push(c), None => o.push(vec![c]) }
    }
    o
}

impl Rel {
    fn cover_a(&self, n: usize) -> f64 { self.aligned as f64 / n.max(1) as f64 }
    /// one is the other with a piece missing: aligned at both ends of the extent on `b` but not between
    fn deleted(&self) -> bool { self.ib.len() >= self.aligned + 50 && self.aligned as f64 <= 0.8 * self.ib.len() as f64 }
}

/// Copies overlapping an interval; `v` is in genomic order and `longest` bounds the copy length.
fn over<'c>(v: &'c [Copy], longest: u32, iv: Iv) -> impl Iterator<Item = &'c Copy> {
    let i = v.partition_point(|c| c.iv.s.saturating_add(longest) <= iv.s);
    v[i..].iter().take_while(move |c| c.iv.s < iv.e).filter(move |c| c.iv.e > iv.s)
}

fn longest(e: &Entry) -> u32 { e.copies.iter().map(|c| c.iv.len()).max().unwrap_or(0) + 1 }

/// Of the full-length copies of `a`, those not embedded in a copy of `b` that continues beyond them
/// wherever the consensus of `b` does: (free, all).
fn free(a: &Entry, b: &Entry, r: &Rel) -> (u32, u32) {
    const BEYOND: u32 = 25;
    let (na, nb) = (a.model.cons.len() as u32, b.model.cons.len() as u32);
    let far = longest(b);
    // room for b beyond a, on the left and right as seen in the orientation of a
    let (mut l, mut r_) = (r.ib.s, nb - r.ib.e.min(nb));
    if r.rev { std::mem::swap(&mut l, &mut r_); }
    let (l, r_) = (l > r.ia.s + 2 * BEYOND, r_ > na - r.ia.e.min(na) + 2 * BEYOND);
    let (mut free, mut all) = (0, 0);
    let cut = a.cut.min(b.cut);
    for c in &a.copies {
        if c.qs > TOL || c.qe + TOL < na || block_hash(c.iv.s) > cut { continue; }
        all += 1;
        let embedded = over(&b.copies, far, c.iv).any(|x| {
            let (dn, up) = (x.iv.s + BEYOND <= c.iv.s, x.iv.e >= c.iv.e + BEYOND);
            let (xl, xr) = if c.rev { (up, dn) } else { (dn, up) };
            (l && xl) || (r_ && xr)
        });
        if !embedded { free += 1; }
    }
    (free, all)
}

/// `a` lies in `b` but transposes on its own: most of its complete copies are elsewhere.
fn stands_alone(a: &Entry, b: &Entry, r: &Rel) -> bool {
    let (f, n) = free(a, b, r);
    f >= 4 && f as f64 >= 0.6 * n as f64 && a.sup.leak[0].max(a.sup.leak[1]) < 0.3
}

/// Pairwise relations, with those of model `i` at `first[i]..first[i + 1]`.
struct Related { rels: Vec<Rel>, first: Vec<usize> }
impl Related {
    fn new(v: &[Entry], sc: &Scoring) -> Related {
        let rels = relate(&v.iter().map(|e| &e.model.cons[..]).collect::<Vec<_>>(), sc);
        let first = (0..=v.len()).map(|i| rels.partition_point(|r| r.a < i)).collect();
        Related { rels, first }
    }
    fn of(&self, a: usize) -> &[Rel] { &self.rels[self.first[a]..self.first[a + 1]] }
    /// Relations among the models that are kept, renumbered.
    fn keep(self, k: &[bool]) -> Related {
        let at: Vec<usize> = k.iter().scan(0, |n, &x| { *n += x as usize; Some(*n - x as usize) }).collect();
        let rels: Vec<Rel> = self.rels.into_iter().filter(|r| k[r.a] && k[r.b]).map(|r| Rel { a: at[r.a], b: at[r.b], ..r }).collect();
        let n = k.iter().filter(|x| **x).count();
        let first = (0..=n).map(|i| rels.partition_point(|r| r.a < i)).collect();
        Related { rels, first }
    }
}

/// `a` equals both ends of `b`, on the same strand: it is the long terminal repeat of `b`.
fn is_ltr_of(rels: &[Rel], b: usize, nb: usize) -> bool {
    [false, true].iter().any(|&s| {
        let v: Vec<&Rel> = rels.iter().filter(|r| r.b == b && r.rev == s).collect();
        v.len() >= 2 && v.iter().any(|r| r.ib.s <= 40) && v.iter().any(|r| r.ib.e as usize + 40 >= nb)
    })
}

/// Merge models of the same family: at least 80% identity over 80% of both, where a deletion inside
/// a model counts against it only if the shorter form is a subfamily of its own. The model with the
/// best supported ends stays; a model that finds copies the other cannot is kept too.
pub fn merge_redundant(f: &Finder, v: Vec<Entry>) -> Vec<Entry> { let r = Related::new(&v, &f.sc); merge_with(v, r).0 }

/// `merge_redundant`, then `remove_contained`, aligning the models only once. Models that have but a
/// part of their own go to `aside`, if given: while pieces are extended and joined they would only
/// stand in the way, and grow into composites themselves.
fn purge(f: &Finder, v: Vec<Entry>, mask: &Mask, aside: Option<&mut Vec<Entry>>) -> Vec<Entry> {
    let r = Related::new(&v, &f.sc);
    let (v, r) = merge_with(v, r);
    contained_with(f, v, r, mask, aside)
}

fn merge_with(v: Vec<Entry>, rel: Related) -> (Vec<Entry>, Related) {
    let mut order: Vec<usize> = (0..v.len()).collect();
    let quality = |e: &Entry| (e.sup.ends() + 0.5) * if e.sup.terminal() { 2.0 } else { 1.0 };
    let bases = |e: &Entry| e.copies.iter().map(|c| c.iv.len() as u64).sum::<u64>();
    let key: Vec<(f64, u64)> = v.par_iter().map(|e| (quality(e), bases(e))).collect();
    order.sort_by(|&a, &b| settled(&v[b]).cmp(&settled(&v[a])).then(key[b].0.total_cmp(&key[a].0)).then(key[b].1.cmp(&key[a].1)).then(a.cmp(&b)));
    let mut kept = vec![false; v.len()];
    let mut v = v;
    for &a in &order {
        let n = v[a].model.cons.len();
        let dup = rel.of(a).iter().find(|r| kept[r.b] && r.ident >= 0.8 && r.cover_a(n) >= 0.8 && r.cover_a(v[r.b].model.cons.len()) >= 0.8 && covered(&v[a], &v[r.b]) >= 0.85);
        kept[a] = dup.is_none();
        if let Some(r) = dup { if v[r.b].model.class == "Unknown" { v[r.b].model.class = v[a].model.class.clone(); } }
    }
    (keep(v, &kept), rel.keep(&kept))
}

fn keep(v: Vec<Entry>, k: &[bool]) -> Vec<Entry> { v.into_iter().zip(k).filter(|x| *x.1).map(|x| x.0).collect() }

/// Fraction of the copies of `a` that lie, by at least 70% of their length, in copies of `b`.
fn covered(a: &Entry, b: &Entry) -> f64 {
    let far = longest(b);
    let cut = a.cut.min(b.cut);
    let (mut n, mut hit) = (0u32, 0u32);
    for c in &a.copies {
        if block_hash(c.iv.s) > cut { continue; }
        n += 1;
        let p: Vec<Iv> = over(&b.copies, far, c.iv).map(|x| Iv::new(x.iv.s.max(c.iv.s), x.iv.e.min(c.iv.e))).collect();
        if merge(p, 0).iter().map(|i| i.len()).sum::<u32>() * 10 >= c.iv.len() * 7 { hit += 1; }
    }
    if n == 0 { 1.0 } else { hit as f64 / n as f64 }
}

/// Remove models whose copies are found by better ones: fragments, solo LTRs and shadows of merged
/// families. Models that only happen to lie inside another (`stands_alone`), deletion derivatives and
/// models with a part of their own (`own_part`) stay.
pub fn remove_contained(f: &Finder, v: Vec<Entry>, mask: &Mask) -> Vec<Entry> { let r = Related::new(&v, &f.sc); contained_with(f, v, r, mask, None) }

fn contained_with(f: &Finder, v: Vec<Entry>, rel: Related, mask: &Mask, mut aside: Option<&mut Vec<Entry>>) -> Vec<Entry> {
    let bases = |e: &Entry| e.copies.iter().map(|c| c.iv.len() as f64).sum::<f64>() / (e.cut.max(1) as f64 / u32::MAX as f64) * if e.sup.terminal() { 1.3 } else { 1.0 };
    let key: Vec<f64> = v.par_iter().map(bases).collect();
    let mut order: Vec<usize> = (0..v.len()).collect();
    order.sort_by(|&a, &b| settled(&v[b]).cmp(&settled(&v[a])).then(key[b].total_cmp(&key[a])).then(a.cmp(&b)));
    // models that must not count as an explanation of `a`
    let apart: Vec<Vec<usize>> = (0..v.len()).into_par_iter().map(|a| {
        let n = v[a].model.cons.len();
        rel.of(a).iter().filter(|r| r.cover_a(n) >= 0.8 && !is_ltr_of(rel.of(a), r.b, v[r.b].model.cons.len()) && v[a].sup.full >= 3
            && (r.deleted() || stands_alone(&v[a], &v[r.b], r))).map(|r| r.b).collect()
    }).collect();
    let mut paint = Mask::new(f.g.span());
    let mut kept = vec![false; v.len()];
    for &a in &order {
        let e = &v[a];
        let hot: Vec<&Entry> = apart[a].iter().filter(|&&b| kept[b]).map(|&b| &v[b]).collect();
        let far: Vec<u32> = hot.iter().map(|e| longest(e)).collect();
        // where a related model was not searched for, its copies are not painted; there it is taken to
        // explain what it aligns to
        let blind: Vec<(u32, Iv)> = rel.of(a).iter().filter(|r| kept[r.b] && v[r.b].cut < u32::MAX && !apart[a].contains(&r.b)).map(|r| (v[r.b].cut, r.ia)).collect();
        // copies not explained yet and their unexplained bases
        let (mut n, mut bp, mut known) = (0, 0.0, 0.0);
        for c in &e.copies {
            let mut left = 1.0 - paint.frac(c.iv);
            let h = block_hash(c.iv.s);
            if blind.iter().any(|b| h > b.0) {
                let p = blind.iter().filter(|b| h > b.0).map(|b| Iv::new(b.1.s.max(c.qs), b.1.e.min(c.qe))).collect();
                left = left.min(1.0 - merge(p, 0).iter().map(|i| i.len()).sum::<u32>() as f64 / (c.qe - c.qs).max(1) as f64);
            }
            if left < 0.5 && hot.iter().zip(&far).any(|(h, &l)| over(&h.copies, l, c.iv).any(|x| x.iv.overlap(&c.iv) * 2 > c.iv.len())) { left = 1.0; }
            if left >= 0.5 { n += 1; bp += left * c.iv.len() as f64; if h <= e.cut { known += left * c.iv.len() as f64; } }
        }
        let bp = bp.max(known * (u32::MAX as f64 / e.cut.max(1) as f64));
        // a model has to explain clearly more sequence than it takes to write it down
        kept[a] = if vouched(e) { bp * 2.0 >= e.model.cons.len() as f64 } else { n >= 3 && bp >= WORTH * e.model.cons.len() as f64 };
        if !kept[a] && own_part(f, e, &paint, &blind, mask) {
            if let Some(o) = &mut aside { o.push(e.clone()); } else { kept[a] = true; }
        }
        if kept[a] { for c in &e.copies { paint.set(c.iv); } }
    }
    keep(v, &kept)
}

/// Does a model deserve to stay for a part of its own, although better ones find most of each copy?
/// Families that share a core differ in the rest, and what is dropped here is in no other model. The
/// part is where most copies are unexplained: what better models miss here and there because a copy
/// is old lies elsewhere in each. The whole model stays, not the part alone, which would lose ends,
/// proteins and class. So the part has to pay for the whole model. The places of the core prove nothing
/// for it, since it may be a gene or a duplicated block beside the core.
fn own_part(f: &Finder, e: &Entry, paint: &Mask, blind: &[(u32, Iv)], mask: &Mask) -> bool {
    const LEAST: u32 = 60; // no model is shorter
    let n = e.model.cons.len();
    // unexplained pieces of the copies, on the consensus
    let mut open: Vec<(usize, Iv)> = vec![];
    let (mut left, mut all) = (vec![0i32; n + 1], vec![0i32; n + 1]);
    for (i, c) in e.copies.iter().enumerate() {
        let known: Vec<Iv> = blind.iter().filter(|b| block_hash(c.iv.s) > b.0).map(|b| b.1).collect();
        let at = |p: u32| { let k = ((p - c.iv.s) as u64 * (c.qe - c.qs) as u64 / c.iv.len() as u64) as u32; if c.rev { c.qe - k } else { c.qs + k } };
        let free = |p: u32| !paint.get(p as usize) && !mask.get(p as usize);
        all[c.qs as usize] += 1;
        all[c.qe as usize] -= 1;
        let mut p = c.iv.s;
        while p < c.iv.e {
            let (s, x) = (p, free(p));
            while p < c.iv.e && free(p) == x { p += 1; }
            if !x { continue; }
            let (a, b) = (at(s), at(p));
            for x in without(Iv::new(a.min(b), a.max(b)), &known) { left[x.s as usize] += 1; left[x.e as usize] -= 1; open.push((i, x)); }
        }
    }
    for i in 0..n { left[i + 1] += left[i]; all[i + 1] += all[i]; }
    // columns of the part before each column
    let few = if vouched(e) { 1 } else { 3 };
    let mut sum = vec![0u32; n + 1];
    for i in 0..n { sum[i + 1] = sum[i] + (left[i] >= few && left[i] * 2 >= all[i]) as u32; }
    let len = sum[n];
    if len < LEAST { return false; }
    let mut bases = vec![0u32; e.copies.len()];
    for (i, x) in open { bases[i] += sum[x.e as usize] - sum[x.s as usize]; }
    let bp = bases.iter().map(|&b| b as f64).sum::<f64>();
    if bp < if vouched(e) { 0.5 } else { WORTH } * n as f64 { return false; }
    // a copy that shows but the edge of the part is no witness; a protein usually lies on the core and
    // says as little about the rest as the places of the core do
    let seen = e.copies.iter().zip(&bases).filter(|x| *x.1 * 2 >= len).map(|x| x.0);
    settled(e) || e.sup.tsd > 7.0 || clusters(seen, cluster_gap(f.g)) as u32 >= places_needed(f.g.total() as usize)
}

/// What is left of an interval outside others.
fn without(iv: Iv, v: &[Iv]) -> Vec<Iv> {
    let (mut at, mut o) = (iv.s, vec![]);
    for x in merge(v.to_vec(), 0) {
        if x.s.min(iv.e) > at { o.push(Iv::new(at, x.s.min(iv.e))); }
        at = at.max(x.e);
    }
    if at < iv.e { o.push(Iv::new(at, iv.e)); }
    o
}

// ---------------------------------------------------------------------------------------------
// changes to single models

/// Copies that continue one another within `reach` bases, linked: (first, last consensus base).
fn insertions(e: &Entry, reach: u32) -> Vec<(u32, u32)> {
    let mut o: Vec<(u32, u32)> = vec![];
    let mut open: Vec<(usize, &Copy)> = vec![]; // insertion and its latest piece
    for c in &e.copies {
        open.retain(|x| x.1.iv.e.saturating_add(reach) > c.iv.s);
        // bases of the consensus missing between neighbours are a deletion (or an insertion that only
        // the consensus has); at a distance only pieces that fit together are linked
        let fit = |p: &Copy| {
            let miss = if c.iv.s < p.iv.e + 300 { u32::MAX / 2 } else { 60 };
            p.rev == c.rev && if c.rev { c.qe <= p.qs + 40 && p.qs <= c.qe + miss } else { p.qe <= c.qs + 40 && c.qs <= p.qe + miss }
        };
        match open.iter().rposition(|x| fit(x.1)) {
            Some(i) => { let k = open[i].0; o[k] = (o[k].0.min(c.qs), o[k].1.max(c.qe)); open[i].1 = c; }
            None => { o.push((c.qs, c.qe)); open.push((o.len() - 1, c)); }
        }
    }
    o
}

/// Cut a consensus where many copies end on both sides and hardly any runs through: two elements
/// that were joined by a few loci where they happen to be adjacent.
pub fn split_chimeras(f: &Finder, v: Vec<Entry>, mask: &Mask, log: &dyn Fn(String)) -> Vec<Entry> {
    let cuts: Vec<Vec<usize>> = v.par_iter().map(|e| {
        let n = e.model.cons.len();
        if n < 160 || e.copies.len() < 8 || settled(e) { return vec![]; }
        let mut h: Vec<(u32, u32)> = insertions(e, 300);
        let (mut st, mut en) = (vec![0u32; n + 1], vec![0u32; n + 1]);
        for c in &h { st[c.0 as usize] += 1; en[c.1 as usize] += 1; }
        h.sort_unstable();
        let mut o: Vec<usize> = vec![];
        let near = |v: &[u32], x: usize| v[x.saturating_sub(12)..(x + 13).min(n + 1)].iter().sum::<u32>();
        let mut x = 60;
        while x + 60 <= n {
            let (s, t) = (near(&st, x), near(&en, x));
            if s.min(t) >= 5 {
                let through = h.iter().take_while(|c| (c.0 as usize) + 40 <= x).filter(|c| c.1 as usize >= x + 40).count() as u32;
                if through * 10 <= s.min(t) || through < 3 {
                    // both windows hold the most ends over a stretch centred on the junction
                    let w = |y: usize| near(&st, y).min(near(&en, y));
                    let y = x..=(x + 30).min(n - 60);
                    let top = y.clone().map(w).max().unwrap_or(0);
                    let p: Vec<usize> = y.filter(|&y| w(y) == top).collect();
                    let at = p[p.len() / 2];
                    o.push(at); x = at + 60; continue;
                }
            }
            x += 6;
        }
        o
    }).collect();
    let n = cuts.iter().filter(|c| !c.is_empty()).count();
    if n == 0 { return v; }
    log(format!("  {n} chimeras split"));
    v.into_par_iter().zip(cuts).with_max_len(1).flat_map_iter(|(e, c)| {
        if c.is_empty() { return vec![e]; }
        let mut b = vec![0]; b.extend(c); b.push(e.model.cons.len());
        b.windows(2).enumerate().map(|(i, w)| {
            let mut x = derived(f, &e.model, e.model.cons[w[0]..w[1]].to_vec(), &format!("{}", (b'a' + i as u8 % 26) as char), "part of a split chimera", mask);
            x.te = codes_te(&e.model.domains.iter().filter(|d| d.s as usize >= w[0] && d.e as usize <= w[1]).cloned().collect::<Vec<_>>());
            x
        }).filter(|e| e.copies.len() >= 3).collect()
    }).collect()
}

/// A model with a new consensus, searched afresh. Structure noted for the old one no longer applies.
fn derived(f: &Finder, m: &Model, cons: Vec<u8>, suffix: &str, note: &str, mask: &Mask) -> Entry {
    let mut m = m.clone();
    m.id = format!("{}{suffix}", m.id);
    m.cons = cons; m.parts.clear(); m.domains.clear();
    m.ev = Evidence { notes: m.ev.notes, ..Default::default() };
    if !note.is_empty() && !m.ev.notes.iter().any(|x| x == note) { m.ev.notes.push(note.into()); }
    entry(f, m, Some(mask))
}

/// Growth from within an LTR element, or through a tandem pair, yields a consensus that starts and
/// ends anywhere in the cycle LTR - internal - LTR - internal. Where copies start and stop tells
/// where the element does; the consensus is rewritten as LTR - internal - LTR, or as one monomer.
pub fn unroll(f: &Finder, v: Vec<Entry>, mask: &Mask, log: &dyn Fn(String)) -> Vec<Entry> {
    let n0 = std::sync::atomic::AtomicUsize::new(0);
    let o = v.into_par_iter().with_max_len(1).map(|e| {
        let q = &e.model.cons;
        let n = q.len();
        if settled(&e) { return e; }
        let Some(l) = lag(q, &f.sc) else { return e };
        let d = (l.b.s - l.a.s) as usize; // period of the cycle
        // the repeat has to account for the whole consensus beyond one period
        if e.copies.len() < 3 || (n - d) as f64 > 1.15 * l.a.len() as f64 + 40.0 { return e; }
        let mut st = vec![0u32; d]; let mut en = vec![0u32; d];
        for c in &e.copies {
            // an end of the consensus is not an end of the element
            if c.qs > TOL { st[c.qs as usize % d] += 1; }
            if c.qe as usize + (TOL as usize) < n { en[c.qe as usize % d] += 1; }
        }
        let peak = |v: &[u32]| { let w = |i: usize| (0..21).map(|k| v[(i + d + k - 10) % d]).sum::<u32>(); let i = (0..d).max_by_key(|&i| (w(i), v[i], std::cmp::Reverse(i))).unwrap(); (i, w(i)) };
        let ((p, ns), (z, ne)) = (peak(&st), peak(&en));
        if ns < 3 || ne < 3 || (ns + ne) as usize * 5 < e.copies.len() { return e; }
        let ltr = (z + d - p) % d;
        // the consensus may break off within the repeat, so that more than one turn back is needed
        let at = |i: usize| q[if i < n { i } else { i - (i - n + 1).div_ceil(d) * d }];
        let len = if ltr < 40 || ltr + 40 > d { d } else if (80..=d * 7 / 10).contains(&ltr) { d + ltr } else { return e };
        if n.abs_diff(len) < 30 && p < 30 { return e; }
        let c: Vec<u8> = (p..p + len).map(at).collect();
        let mut x = derived(f, &e.model, polish(f, &c, mask), "u", "unrolled", mask);
        x.te = e.te;
        // the new form has to be seen complete
        if x.sup.full < 1.max(e.sup.full) && x.sup.reach[0].min(x.sup.reach[1]) < 3 { return e; }
        n0.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
        x
    }).collect();
    log(format!("  {} circular consensi rewritten", n0.into_inner()));
    o
}

/// Take complete elements out of the models they are inserted in. An element counts as inserted when
/// it transposes on its own, i.e. most of its complete copies lie outside the host.
pub fn annotate_nested(f: &Finder, v: Vec<Entry>, mask: &Mask, log: &dyn Fn(String)) -> Vec<Entry> {
    let rel = Related::new(&v, &f.sc);
    let mut cut: Vec<Vec<(Iv, usize)>> = vec![vec![]; v.len()];
    for (a, e) in v.iter().enumerate() {
        let n = e.model.cons.len();
        for r in rel.of(a) {
            let host = &v[r.b];
            let nb = host.model.cons.len();
            if r.cover_a(n) < 0.9 || r.ident < 0.8 || r.deleted() || nb < n + 100 || is_ltr_of(rel.of(a), r.b, nb) || !stands_alone(e, host, r) { continue; }
            let inside = r.ib.s >= 50 && r.ib.e as usize + 50 <= nb;
            // at an end of the host: keep them together if the pair is common compared with the element alone
            let x = if r.ib.s >= 50 { r.ib.s } else { r.ib.e };
            let both = e.cut.min(host.cut);
            let seen = |c: &&Copy| block_hash(c.iv.s) <= both;
            let through = host.copies.iter().filter(seen).filter(|c| c.qs + 40 <= x && c.qe >= x + 40).count();
            if inside || through * 7 <= e.copies.iter().filter(seen).count() { cut[r.b].push((r.ib, a)); }
        }
    }
    let n = cut.iter().filter(|c| !c.is_empty()).count();
    log(format!("  {n} models freed of nested or attached elements"));
    if n == 0 { return v; }
    let ids: Vec<String> = v.iter().map(|e| e.model.id.clone()).collect();
    v.into_par_iter().zip(cut).with_max_len(1).filter_map(|(e, c)| {
        if c.is_empty() { return Some(e); }
        let q = &e.model.cons;
        let who: Vec<&str> = c.iter().map(|x| &ids[x.1][..]).collect();
        let mut o = vec![];
        let mut gone: Vec<(u32, u32)> = vec![];
        let mut at = 0;
        for iv in merge(c.iter().map(|x| x.0).collect(), 0) {
            let (s, mut z) = (iv.s as usize, iv.e as usize);
            o.extend_from_slice(&q[at..s.max(at)]);
            // the insertion duplicated its target site
            if let Some(k) = (4..=20).rev().find(|&k| s >= k && z + k <= q.len() && q[s - k..s] == q[z..z + k]) { z += k; }
            z = z.max(at);
            gone.push((at.max(s).min(z) as u32, z as u32));
            at = z;
        }
        o.extend_from_slice(&q[at.min(q.len())..]);
        if o.len() < 60 { return None; }
        let mut x = derived(f, &e.model, o, "x", &format!("removed insertion {}", who.join(",")), mask);
        // what lay outside the insertions is still there
        let m = |p: u32| p - gone.iter().map(|g| p.clamp(g.0, g.1) - g.0).sum::<u32>();
        x.model.parts = e.model.parts.iter().map(|p| (p.0, m(p.1), m(p.2))).filter(|p| p.2 > p.1).collect();
        x.model.domains = e.model.domains.iter().filter(|d| m(d.e) - m(d.s) == d.e - d.s).cloned().map(|mut d| { (d.s, d.e) = (m(d.s), m(d.e)); d }).collect();
        x.te = codes_te(&x.model.domains);
        if vouched(&e) { x.model.ev = Evidence { notes: x.model.ev.notes, ..e.model.ev.clone() }; }
        (x.copies.len() >= 3 || vouched(&x)).then_some(x)
    }).collect()
}

// ---------------------------------------------------------------------------------------------
// joining

/// A model end seen in the genome. `up`: the genome beyond the end lies at higher coordinates.
#[derive(Clone, Copy)]
struct End { pos: u32, node: u32, up: bool, far: u32 }

/// Two model ends that face each other at a constant distance in several places.
#[derive(Clone, Debug)]
struct Edge { x: u32, y: u32, n: u32, share: f64, gap: i64, at: (u32, u32), bridged: bool }

/// Ends are numbered 2 * model + side (0 left, 1 right).
fn edges(f: &Finder, v: &[Entry]) -> Vec<Edge> {
    const LAP: i64 = 2_500;
    let apart = cluster_gap(f.g);
    let mut ev: Vec<End> = v.par_iter().enumerate().filter(|x| !settled(x.1)).flat_map_iter(|(i, e)| {
        let n = e.model.cons.len() as u32;
        let tol = 30.min(n / 4);
        e.copies.iter().flat_map(move |c| {
            let mut o = vec![];
            // positions are those the model end projects to
            if c.qs <= tol { o.push(End { pos: if c.rev { c.iv.e + c.qs } else { c.iv.s.saturating_sub(c.qs) }, node: 2 * i as u32, up: c.rev, far: if c.rev { c.iv.s } else { c.iv.e } }); }
            if n - c.qe <= tol { o.push(End { pos: if c.rev { c.iv.s.saturating_sub(n - c.qe) } else { c.iv.e + n - c.qe }, node: 2 * i as u32 + 1, up: !c.rev, far: if c.rev { c.iv.e } else { c.iv.s } }); }
            o
        })
    }).collect();
    ev.par_sort_unstable_by_key(|e| (e.pos, e.node, e.up, e.far));
    let down: Vec<End> = ev.iter().filter(|e| !e.up).copied().collect();
    let mut hit: Vec<(u32, u32, i32, u32)> = ev.par_iter().filter(|e| e.up).flat_map_iter(|x| {
        let b = f.g.bounds(x.pos.min(x.far));
        let i = down.partition_point(|y| (y.pos as i64) < x.pos as i64 - LAP);
        down[i..].iter().take(200).take_while(move |y| y.pos as i64 <= x.pos as i64 + GAP && y.pos <= b.e).filter_map(move |y| {
            let gap = y.pos as i64 - x.pos as i64;
            // overlapping copies must each extend well beyond the overlap
            if y.node == x.node || (gap < 0 && (y.far as i64 - x.pos as i64) < -gap || gap < 0 && (y.pos as i64 - x.far as i64) < -gap) { return None; }
            Some(if x.node < y.node { (x.node, y.node, gap as i32, x.pos) } else { (y.node, x.node, gap as i32, x.pos) })
        }).collect::<Vec<_>>()
    }).collect();
    hit.par_sort_unstable();
    let mut o = vec![];
    let mut i = 0;
    while i < hit.len() {
        let j = i + hit[i..].partition_point(|h| (h.0, h.1) == (hit[i].0, hit[i].1));
        let h = &hit[i..j];
        i = j;
        let (x, y) = (h[0].0, h[0].1);
        if h.len() < 3 { continue; }
        // commonest distance
        let (mut a, mut top, mut from) = (0, 0, 0);
        for k in 0..h.len() { while h[k].2 - h[a].2 > 30 + h[k].2.abs() / 10 { a += 1; } if k + 1 - a > top { top = k + 1 - a; from = a; } }
        let w = &h[from..from + top];
        let mut p: Vec<u32> = w.iter().map(|h| h.3).collect();
        p.sort_unstable();
        let loci = 1 + p.windows(2).filter(|w| w[1] - w[0] > apart).count();
        if loci < 3 { continue; }
        let (ex, ey) = (&v[x as usize / 2], &v[y as usize / 2]);
        let cut = ex.cut.min(ey.cut);
        let count = |e: &Entry, side: u32| { let n = e.model.cons.len() as u32; let tol = 30.min(n / 4); e.copies.iter().filter(|c| block_hash(c.iv.s) <= cut && if side == 0 { c.qs <= tol } else { n - c.qe <= tol }).count() as f64 };
        let (nx, ny) = (count(ex, x & 1).max(1.0), count(ey, y & 1).max(1.0));
        let m = w[w.len() / 2];
        let top = w.iter().filter(|h| block_hash(h.3) <= cut).count() as f64;
        if top < 3.0 || top < 0.4 * nx.min(ny) { continue; }
        o.push(Edge { x, y, n: loci as u32, share: top / nx.max(ny), gap: m.2 as i64, at: (m.3, (m.3 as i64 + m.2 as i64) as u32), bridged: false });
    }
    o
}

/// Join families that are pieces of one element: their ends face each other at a constant distance
/// in at least three places, and this is how a good part of either family occurs. The joined
/// consensus is called again from the genome; the pieces are returned as well for `remove_contained`.
pub fn join_fragments(f: &Finder, v: Vec<Entry>, mask: &Mask, log: &dyn Fn(String)) -> Vec<Entry> {
    let mut shelf: Vec<Entry> = vec![];
    let mut v = v;
    let mut tried: HashSet<Vec<String>> = HashSet::new();
    for round in 0..4 {
        let mut e = edges(f, &v);
        // an LTR and its internal region face each other at both ends
        let pair: HashSet<(u32, u32)> = e.iter().map(|e| (e.x, e.y)).collect();
        for e in &mut e { let o = (e.x ^ 1, e.y ^ 1); e.bridged = pair.contains(&o) && e.x & 1 != e.y & 1; }
        e.retain(|e| e.share >= 0.2 || e.bridged);
        e.sort_by(|a, b| (b.n as f64 * b.share.sqrt()).total_cmp(&(a.n as f64 * a.share.sqrt())).then((a.x, a.y).cmp(&(b.x, b.y))));
        let mut mate: Vec<Option<usize>> = vec![None; 2 * v.len()];
        for (i, e) in e.iter().enumerate() { if mate[e.x as usize].is_none() && mate[e.y as usize].is_none() && e.x / 2 != e.y / 2 { mate[e.x as usize] = Some(i); mate[e.y as usize] = Some(i); } }
        // walk the paths; a cycle is an LTR element and is opened at its commonest piece, the LTR
        let mut used = vec![false; v.len()];
        let mut paths: Vec<Vec<u32>> = vec![]; // nodes at which each model is entered
        let mut start: Vec<u32> = (0..2 * v.len() as u32).filter(|&n| mate[n as usize].is_none()).collect();
        let mut rest: Vec<u32> = (0..v.len() as u32).map(|i| 2 * i).collect();
        rest.sort_by_key(|&n| (std::cmp::Reverse(v[n as usize / 2].copies.len()), n));
        start.extend(rest);
        for &s in &start {
            if used[s as usize / 2] { continue; }
            let mut p = vec![];
            let mut at = s;
            loop {
                used[at as usize / 2] = true;
                p.push(at);
                let Some(k) = mate[at as usize ^ 1] else { break };
                at = if e[k].x == at ^ 1 { e[k].y } else { e[k].x };
                if at == s { p.push(s); break; }
                if used[at as usize / 2] { break; }
            }
            if p.len() > 1 { paths.push(p); }
        }
        let jobs: Vec<(Vec<u32>, Vec<String>)> = paths.into_iter().map(|p| { let k: Vec<String> = p.iter().map(|&n| format!("{}{}", v[n as usize / 2].model.id, n & 1)).collect(); (p, k) }).filter(|j| tried.insert(j.1.clone())).collect();
        if jobs.is_empty() { break; }
        let done: Vec<Option<Entry>> = jobs.par_iter().with_max_len(1).map(|(p, _)| {
            let seq = assemble(f, &v, p, &e, &mate)?;
            if seq.len() > GrowOpts::default().max_len { return None; }
            let cons = polish(f, &seq, mask);
            if (cons.len() as f64) < 0.8 * seq.len() as f64 { return None; }
            let big = p.iter().max_by_key(|&&n| (v[n as usize / 2].model.cons.len(), std::cmp::Reverse(n))).unwrap();
            let ids: Vec<&str> = p.iter().map(|&n| &v[n as usize / 2].model.id[..]).collect();
            let mut m = v[*big as usize / 2].model.clone();
            if m.class == "Unknown" { if let Some(n) = p.iter().find(|&&n| v[n as usize / 2].model.class != "Unknown") { m.class = v[*n as usize / 2].model.class.clone(); } }
            let mut x = derived(f, &m, cons, "j", &format!("joined {}", ids.join("+")), mask);
            x.te = p.iter().any(|&n| v[n as usize / 2].te);
            (weakest(&x) >= 3).then_some(x)
        }).collect();
        let mut gone = vec![false; v.len()];
        let mut new = vec![];
        for (j, d) in jobs.iter().zip(done) { if let Some(d) = d { for &n in &j.0 { gone[n as usize / 2] = true; } new.push(d); } }
        log(format!("  joining round {}: {} of {} chains joined from {} models", round + 1, new.len(), jobs.len(), gone.iter().filter(|x| **x).count()));
        if new.is_empty() { break; }
        let mut next = vec![];
        for (e, g) in v.into_iter().zip(gone) { if g { shelf.push(e); } else { next.push(e); } }
        next.extend(new);
        v = next;
    }
    v.extend(shelf);
    v
}

/// Consensus of the copies of a sequence, over its whole length.
fn polish(f: &Finder, q: &[u8], mask: &Mask) -> Vec<u8> {
    let (v, _) = find(f, q, Some(mask));
    Pileup::new(f.g, q.len(), &select(&v, q.len(), 60, 400)).consensus(q, 0, q.len())
}

/// Smallest number of insertions running through any inner point of a model.
fn weakest(e: &Entry) -> u32 {
    let n = e.model.cons.len();
    let mut d = vec![0i32; n + 1];
    for (a, b) in insertions(e, 300) { let (a, b) = (a as usize + 30, (b as usize).saturating_sub(30)); if a < b { d[a] += 1; d[b] -= 1; } }
    let mut s = 0;
    let c: Vec<i32> = d.iter().map(|x| { s += x; s }).collect();
    c[(n / 20).max(35).min(n)..(n - n / 20).min(n.saturating_sub(35)).max((n / 20).max(35).min(n))].iter().copied().min().unwrap_or(0).max(0) as u32
}

/// Concatenate the consensi along a path, filling gaps from a typical locus.
fn assemble(f: &Finder, v: &[Entry], path: &[u32], e: &[Edge], mate: &[Option<usize>]) -> Option<Vec<u8>> {
    let mut o: Vec<u8> = vec![];
    for (i, &n) in path.iter().enumerate() {
        let c = &v[n as usize / 2].model.cons;
        let c = if n & 1 == 0 { c.clone() } else { revcomp(c) };
        let mut skip = 0;
        if i > 0 {
            let out = path[i - 1] ^ 1;
            let g = &e[mate[out as usize]?];
            if g.gap < 0 { skip = (-g.gap) as usize; } else if g.gap > 0 {
                let iv = Iv::new(g.at.0, g.at.1);
                let b = f.g.bounds(iv.s);
                if iv.e > b.e || iv.s < b.s { return None; }
                // the path may run against the genome at the locus: the outgoing end tells
                let fwd = v[out as usize / 2].copies.iter().any(|c| { let n = v[out as usize / 2].model.cons.len() as u32; (out & 1 == 1) != c.rev && if c.rev { c.iv.e + c.qs == iv.s } else { c.iv.e + n - c.qe == iv.s } });
                o.extend(f.g.get(iv, !fwd));
            }
        }
        o.extend_from_slice(&c[skip.min(c.len())..]);
    }
    Some(o)
}

/// Growth that runs into a far more abundant neighbour is not part of the element. Given the bases
/// added on both sides, returns how many of them to keep: up to where copies multiply.
fn intrusion(e: &Entry, left: usize, right: usize) -> (usize, usize) {
    const BIN: usize = 25;
    let n = e.model.cons.len();
    let mut d = vec![0i32; n / BIN + 2];
    for c in &e.copies { d[(c.qs as usize).div_ceil(BIN)] += 1; d[c.qe as usize / BIN] -= 1; }
    let mut t = 0;
    let depth: Vec<i32> = d.iter().map(|x| { t += x; t.max(0) }).collect();
    let mut core: Vec<i32> = depth[(left / BIN).min(n / BIN)..((n - right) / BIN).max(left / BIN + 1).min(depth.len())].to_vec();
    core.sort_unstable();
    let most = (core[core.len() / 2] * 3).max(core[core.len() / 2] + 10);
    let keep = |bins: Vec<usize>, all: usize| bins.iter().position(|&b| depth[b] > most).map_or(all, |k| (k * BIN).min(all));
    let l = keep((0..left / BIN).rev().collect(), left);
    let r = keep((((n - right) / BIN + 1)..n / BIN).collect(), right);
    (l, r)
}

/// Extend models whose copies stay homologous beyond the model's ends: pieces left over when
/// discovery masked their neighbourhood. Many pieces grow into the same element; only the first to
/// do so is followed up, and `remove_contained` takes the rest. Only models chosen by `which` are
/// tried.
pub fn regrow(f: &Finder, v: Vec<Entry>, mask: &Mask, which: impl Fn(&Entry) -> bool, log: &dyn Fn(String)) -> Vec<Entry> {
    const KM: usize = 14;
    let go = GrowOpts::default();
    let open = |e: &Entry, i: usize| e.sup.reach[i] >= 3 && e.sup.leak[i] >= 0.2;
    let bases = |e: &Entry| e.copies.iter().map(|c| c.iv.len() as u64).sum::<u64>();
    let words = |q: &[u8]| { let mut o = vec![]; if q.len() >= KM { for_kmers(q, 0..q.len() + 1 - KM, KM, |_, x| o.push(x.min(rc_kmer(x, KM)) as u32)); } o };
    let grow = |e: &Entry| -> Option<(Vec<u8>, usize, usize)> {
        let q = &e.model.cons;
        if e.sup.clusters < 3 || q.len() < 2 * EDGE as usize + 10 { return None; }
        let room = go.max_len.saturating_sub(q.len());
        let side = |s: usize| -> Vec<u8> {
            if !open(e, s) { return vec![]; }
            let mut a: Vec<(i32, u32, bool)> = e.copies.iter().zip(&e.inner).filter(|x| x.1[s] != NONE).map(|(c, x)| (-c.score, x[s], c.rev)).collect();
            a.sort_unstable();
            let a: Vec<(u32, bool)> = a.iter().take(go.max_copies).map(|x| (x.1, x.2)).collect();
            if a.len() < go.min_active { return vec![]; }
            let x = f.grow_side(&a, s == 1, room, Some(mask), &go).0;
            if x.len() < EDGE as usize + 20 { vec![] } else { x[EDGE as usize..].to_vec() }
        };
        let (mut l, r) = (side(0), side(1));
        if l.is_empty() && r.is_empty() { return None; }
        l.reverse();
        let (nl, nr) = (l.len(), r.len());
        l.extend_from_slice(q); l.extend(r);
        Some((l, nl, nr))
    };
    let mut v = v;
    let mut done = vec![false; v.len()];
    let mut todo: Vec<usize> = (0..v.len()).filter(|&i| which(&v[i]) && !settled(&v[i])).collect();
    todo.sort_by_key(|&i| (std::cmp::Reverse(bases(&v[i])), i));
    let mut seen: HashSet<u32> = HashSet::new();
    let (mut n, mut same) = (0, 0);
    for _ in 0..3 {
        let mut again = vec![];
        for batch in todo.chunks(256) {
            let mut new: Vec<(usize, (Vec<u8>, usize, usize))> = batch.par_iter().with_max_len(1).filter_map(|&i| grow(&v[i]).map(|x| (i, x))).collect();
            new.sort_by_key(|x| (std::cmp::Reverse(x.1.0.len()), x.0));
            let mut here: HashSet<u32> = HashSet::new();
            let mut wait: Vec<(usize, Vec<u32>)> = vec![];
            let known = |w: &[u32], a: &HashSet<u32>, b: &HashSet<u32>| w.iter().filter(|k| a.contains(k) || b.contains(k)).count() * 2 > w.len();
            new.retain(|x| {
                let w = words(&x.1.0);
                if known(&w, &seen, &here) { wait.push((x.0, w)); return false; }
                here.extend(w);
                true
            });
            let got: Vec<(usize, Option<Entry>)> = new.into_par_iter().with_max_len(1).map(|(i, (q, l, r))| {
                let make = |q: Vec<u8>| { let mut x = derived(f, &v[i].model, q, if done[i] { "" } else { "g" }, "", mask); x.te = v[i].te; x };
                let mut x = make(q);
                let (a, b) = intrusion(&x, l, r);
                if (a, b) != (l, r) {
                    if a + b < 20 { return (i, None); }
                    let n = x.model.cons.len();
                    x = make(x.model.cons[l - a..n - (r - b)].to_vec());
                }
                (i, (x.copies.len() >= 3 && weakest(&x) >= 3).then_some(x))
            }).collect();
            for (i, x) in got { if let Some(x) = x { seen.extend(words(&x.model.cons)); n += !done[i] as u32; done[i] = true; again.push(i); v[i] = x; } }
            // those that waited for a model that failed get another chance
            for (i, w) in wait { if known(&w, &seen, &HashSet::new()) { same += 1; } else { again.push(i); } }
        }
        todo = again;
    }
    log(format!("  {n} open-ended models extended; {same} times into a known element"));
    v
}

// ---------------------------------------------------------------------------------------------
// rejecting duplications

/// Separate places in which a family without terminal evidence must be seen, `size` being the length
/// of the genome. A whole genome has many families of paralogous genes with up to ten members
/// whatever its size; a small `size` usually means a piece of a genome.
/// Few places are only a reason to doubt a family; `confidence` weighs them with everything else.
pub fn places_needed(_size: usize) -> u32 { 4 }

/// Why a family is not a repeat family in its own right, if so. `need` comes from `places_needed`.
///
/// The number of separate places was the best single predictor of whether a family without terminal
/// evidence is in the curated library (AUC 0.75 in rice and in citrus; adding copy number, length,
/// flank sharing, completeness, GC and coding potential did not transfer from one to the other).
/// Known are, for 3 to 5, 6 to 9, 10 to 19 and 20 to 49 places, 6, 14, 25 and 42% in Arabidopsis
/// and about 10, 15, 22 and 33% in citrus (whole genomes), and 39, 61, 76 and 86% in two
/// chromosomes of rice. A target site duplication makes up for few copies; inverted repeats do so
/// only in part (of those with fewer than ten places, none of 14 is known in Arabidopsis and 6 of 12
/// in rice), a tail not at all.
/// Shared flanks say no more once the number of places is known. Families of under 100 insertions
/// with 2.5 or more per 15 kb neighbourhood are taken for gene arrays; LTR families crowded into the
/// pericentromere come close to this, so the rule must not be made stricter.
pub fn rejection(e: &Entry, need: u32) -> Option<&'static str> {
    let s = &e.sup;
    if e.copies.len() < 2 { return Some("no copies"); }
    if vouched(e) || s.tsd > 7.0 { return None; }
    if s.places <= 2 { return Some("one or two places"); }
    let repeat = s.tir > 0 || s.ltr > 0;
    if s.places < if repeat { need / 2 } else { need } { return Some("few places, no target site duplication"); }
    if !repeat && s.independent < 100 && 5 * s.arrays < 2 * s.independent { return Some("clustered"); }
    None
}

/// Another stage has established this consensus and its ends, so they are not to be changed.
fn settled(e: &Entry) -> bool { e.model.ev.confidence >= 0.5 }

/// Another stage has established that this is (part of) a transposable element. A model with nothing
/// but coding sequence to show may still be a fragment.
fn vouched(e: &Entry) -> bool { settled(e) || e.te }

/// Domains of a class that host genes share ("Ambiguous") prove nothing.
fn codes_te(d: &[Domain]) -> bool { d.iter().any(|d| d.evalue <= 1e-5 && !matches!(d.class.as_str(), "host" | "Ambiguous" | "Unknown")) }

/// Drop families explained by few duplication events: all copies in one or two places, copies that
/// share their flanks, or copies clustered like tandem gene families.
pub fn drop_duplications(f: &Finder, v: Vec<Entry>, log: &dyn Fn(String)) -> Vec<Entry> {
    let need = places_needed(f.g.total() as usize);
    let mut why: std::collections::BTreeMap<&str, u32> = Default::default();
    let o = v.into_iter().filter(|e| match rejection(e, need) { Some(w) => { *why.entry(w).or_default() += 1; false } None => true }).collect();
    if !why.is_empty() { log(format!("  dropped: {why:?}")); }
    o
}

/// Turn raw families into a compact library. `mask` marks tandem repeats. Models with a `period`
/// pass through untouched.
pub fn reduce(f: &Finder, fams: Vec<Model>, mask: &Mask, log: &dyn Fn(String)) -> Vec<Model> {
    let (tandem, fams): (Vec<Model>, Vec<Model>) = fams.into_iter().partition(|m| m.period.is_some());
    let mut v = entries(f, fams, mask);
    let say = |s: &str, v: &[Entry]| log(format!("library: {s}: {} models", v.len()));
    say("searched", &v);
    // pieces of an element occur in about as many places as the whole, but some allowance is needed
    let few = places_needed(f.g.total() as usize) / 2;
    v.retain(|e| vouched(e) || e.sup.tsd > 7.0 || e.sup.clusters >= few && e.copies.len() >= 3);
    say("in several places", &v);
    v = unroll(f, v, mask, log);
    v = split_chimeras(f, v, mask, log);
    let mut aside = vec![];
    v = purge(f, v, mask, Some(&mut aside));
    say("without redundancy", &v);
    v = regrow(f, v, mask, |_| true, log);
    v = purge(f, v, mask, Some(&mut aside));
    say("extended", &v);
    v = join_fragments(f, v, mask, log);
    v = regrow(f, v, mask, |_| true, log);
    v = unroll(f, v, mask, log);
    v.extend(aside);
    v = annotate_nested(f, v, mask, log);
    v = purge(f, v, mask, None);
    say("joined", &v);
    v = drop_duplications(f, v, log);
    say("kept", &v);
    v.into_iter().map(finish).chain(tandem).collect()
}

/// Record the support found here in the model, without overriding what other stages have measured.
fn finish(e: Entry) -> Model {
    let mut m = e.model;
    if m.period.is_some() || m.ev.confidence >= 0.5 && m.ev.independent > 0 { return m; }
    m.ev.independent = e.sup.independent;
    m.ev.full_length = e.sup.full;
    if m.ev.tsd_llr == 0.0 { m.ev.tsd_llr = e.sup.tsd; m.ev.tsd_len = e.sup.tsd_len; }
    if m.ev.tir_len == 0 { m.ev.tir_len = e.sup.tir; }
    if m.ev.ltr_len == 0 { m.ev.ltr_len = e.sup.ltr; }
    m
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn growth_stops_at_an_abundant_neighbour() {
        let mut r = Rng(77);
        let (rare, common) = (r.seq(1500), r.seq(900));
        let mut s = r.seq(3000);
        for i in 0..70 {
            // most rare copies happen to lie beside a common one
            let e: Vec<u8> = if i < 6 { [&rare[..], &common].concat() } else if i < 9 { rare.clone() } else { common.clone() };
            s.extend(r.mutate(&e, 0.04, 0.004));
            let k = 1500 + r.below(800);
            s.extend(r.seq(k));
        }
        let g = Genome::from_seqs(&[("t".into(), s)]);
        let ix = KmerIndex::build(&g, 10, None);
        let f = Finder { g: &g, ix: &ix, sc: Scoring::new(0.18, 0.5) };
        let m = Mask::new(g.span());
        let whole = [&rare[..], &common].concat();
        let model = |c: &[u8]| Model { id: "a".into(), class: "Unknown".into(), cons: c.to_vec(), parts: vec![], domains: vec![], ev: Evidence::default(), period: None };
        let e = entry(&f, model(&whole), Some(&m));
        let (l, r2) = intrusion(&e, 0, 1000);
        assert!(l == 0 && r2 >= 50 && r2 <= 150, "{l} {r2}");
        let e = entry(&f, model(&rare), Some(&m));
        assert_eq!(intrusion(&e, 100, 200), (100, 200));
    }


    /// Random background with room for elements at random places.
    struct World { r: Rng, bg: Vec<u8>, items: Vec<(usize, Vec<u8>)> }
    impl World {
        fn new(seed: u64) -> World { let mut r = Rng(seed); let bg = r.seq(900_000); World { r, bg, items: vec![] } }
        /// Insert `n` mutated copies, each duplicating `tsd` bases of its target.
        fn add(&mut self, e: &[u8], n: usize, div: f64, tsd: usize) {
            for i in 0..n {
                let at = 1000 + self.r.below(self.bg.len() - 2000);
                let mut c = self.r.mutate(e, div, div * 0.1);
                if i % 2 == 1 { c = revcomp(&c); }
                c.extend_from_slice(&self.bg[at - tsd..at]);
                self.items.push((at, c));
            }
        }
        fn genome(mut self) -> Genome {
            self.items.sort();
            let mut s = vec![];
            let mut last = 0;
            for (at, c) in self.items { s.extend_from_slice(&self.bg[last..at]); s.extend(c); last = at; }
            s.extend_from_slice(&self.bg[last..]);
            Genome::from_seqs(&[("t".into(), s)])
        }
    }

    fn model(id: &str, q: Vec<u8>) -> Model { from_family(id.into(), &Family { cons: q, copies: vec![], searched: 1.0, left: Default::default(), right: Default::default() }) }

    fn run(g: &Genome, m: Vec<(&str, Vec<u8>)>) -> Vec<Model> {
        let ix = KmerIndex::build(g, 10, None);
        let f = Finder { g, ix: &ix, sc: Scoring::new(0.18, 0.5) };
        reduce(&f, m.into_iter().map(|(i, q)| model(i, q)).collect(), &Mask::new(g.span()), &|s| eprintln!("{s}"))
    }

    /// Is the element recovered: one model of its length, aligned throughout?
    fn has(v: &[Model], e: &[u8]) -> bool {
        let sc = Scoring::new(0.18, 0.5);
        v.iter().any(|m| m.cons.len().abs_diff(e.len()) <= 25 && [e.to_vec(), revcomp(e)].iter().any(|e| { let a = with_buf(|b| local(&m.cons, e, &sc, b)); a.qe - a.qs + 25 >= e.len() && a.stats(&m.cons, e).identity() > 0.95 }))
    }

    #[test]
    fn redundant_models_and_fragments_become_one() {
        let mut w = World::new(1);
        let a = w.r.seq(1500);
        w.add(&a, 14, 0.06, 5);
        // the same element without its middle is a subfamily of its own
        let small = [&a[..200], &a[1250..]].concat();
        w.add(&small, 16, 0.05, 5);
        let near = w.r.mutate(&a, 0.05, 0.005);
        let g = w.genome();
        let v = run(&g, vec![("a", a.clone()), ("rc", revcomp(&near)), ("frag", a[300..900].to_vec()), ("small", small.clone())]);
        assert_eq!(v.len(), 2, "{:?}", v.iter().map(|m| (&m.id, m.cons.len())).collect::<Vec<_>>());
        assert!(has(&v, &a) && has(&v, &small));
        assert!(v.iter().all(|m| m.ev.tsd_llr > 7.0 && m.ev.full_length >= 10 && m.ev.independent >= 13));
    }

    #[test]
    fn families_that_share_a_core_both_stay() {
        // the smaller family has less than half of its length to itself, whichever is dropped
        for (na, nb) in [(60, 120), (250, 300)] {
            let mut w = World::new(14);
            let core = w.r.seq(600);
            let (a, b) = ([&core[..], &w.r.seq(400)].concat(), [&core[..], &w.r.seq(300)].concat());
            w.add(&a, na, 0.05, 6);
            w.add(&b, nb, 0.05, 6);
            let g = w.genome();
            let v = run(&g, vec![("a", a.clone()), ("b", b.clone())]);
            assert!(v.len() == 2 && has(&v, &a) && has(&v, &b), "{:?}", v.iter().map(|m| (&m.id, m.cons.len())).collect::<Vec<_>>());
        }
    }

    #[test]
    fn a_core_with_nothing_of_its_own_goes() {
        let mut w = World::new(15);
        let a = w.r.seq(1500);
        w.add(&a, 60, 0.2, 5);
        // a piece of the element and what lies beside it in one duplicated place, or beside a few
        let (dup, few) = (w.r.seq(500), w.r.seq(500));
        let (block, pair) = ([&a[300..1000], &dup].concat(), [&a[500..1200], &few].concat());
        let near = w.r.mutate(&block, 0.02, 0.0);
        let array = (0..8).flat_map(|_| { let k = 200 + w.r.below(100); [w.r.mutate(&near, 0.03, 0.0), w.r.seq(k)].concat() }).collect::<Vec<u8>>();
        w.add(&array, 1, 0.0, 0);
        w.add(&pair, 2, 0.03, 0);
        let variant = w.r.mutate(&a[200..1200], 0.1, 0.01);
        let g = w.genome();
        let v = run(&g, vec![("a", a.clone()), ("variant", variant), ("block", block.clone()), ("pair", pair)]);
        assert!(v.len() == 1 && has(&v, &a), "{:?}", v.iter().map(|m| (&m.id, m.cons.len())).collect::<Vec<_>>());
        // a transposon protein on the core does not speak for the block
        let ix = KmerIndex::build(&g, 10, None);
        let f = Finder { g: &g, ix: &ix, sc: Scoring::new(0.18, 0.5) };
        let mut b = model("block", block);
        b.domains = vec![Domain { name: "RT".into(), class: "LTR/Gypsy".into(), role: "RT".into(), s: 0, e: 600, rev: false, bits: 90.0, evalue: 1e-20, cover: 1.0 }];
        let v = reduce(&f, vec![model("a", a.clone()), b], &Mask::new(g.span()), &|_| ());
        assert!(v.len() == 1 && has(&v, &a), "{:?}", v.iter().map(|m| (&m.id, m.cons.len())).collect::<Vec<_>>());
    }

    #[test]
    fn a_family_is_found_whole_where_composition_makes_chance_matches_dense() {
        let mut r = Rng(17);
        let mut at = |n: usize| -> Vec<u8> { (0..n).map(|_| { let x = r.f(); if x < 0.38 { 0 } else if x < 0.5 { 1 } else if x < 0.62 { 2 } else { 3 } }).collect() };
        let q = at(3000);
        let bg: Vec<Vec<u8>> = (0..31).map(|_| at(25_000)).collect();
        let mut s = bg[0].clone();
        for b in &bg[1..] { s.extend(r.mutate(&q, 0.05, 0.005)); s.extend(b); }
        let g = Genome::from_seqs(&[("t".into(), s)]);
        let ix = KmerIndex::build(&g, 7, None);
        let f = Finder { g: &g, ix: &ix, sc: Scoring::new(0.18, 0.5) };
        let (v, cut) = find(&f, &q, None);
        assert_eq!((v.iter().filter(|c| c.iv.len() > 2800).count(), cut), (30, u32::MAX));
    }

    #[test]
    fn a_part_is_own_where_most_copies_are_unexplained() {
        let mut w = World::new(16);
        let a = w.r.seq(1000);
        w.add(&a, 40, 0.05, 6);
        let g = w.genome();
        let ix = KmerIndex::build(&g, 10, None);
        let f = Finder { g: &g, ix: &ix, sc: Scoring::new(0.18, 0.5) };
        let none = Mask::new(g.span());
        let e = entry(&f, model("a", a), None);
        // everything but 300 bases of each copy is explained
        let (mut same, mut anywhere, mut part, mut r) = (none.clone(), none.clone(), none.clone(), Rng(3));
        for c in &e.copies {
            for (m, at) in [(&mut same, if c.rev { c.iv.e - 350 } else { c.iv.s + 50 }), (&mut anywhere, c.iv.s + r.below(c.iv.len() as usize - 300) as u32)] {
                m.set(Iv::new(c.iv.s, at));
                m.set(Iv::new(at + 300, c.iv.e));
            }
            part.set(c.iv);
        }
        assert!(own_part(&f, &e, &same, &[], &none));
        // holes that lie elsewhere in every copy are no part
        assert!(!own_part(&f, &e, &anywhere, &[], &none));
        // nor is a tandem array, or what a relative explains that was not searched for here
        assert!(!own_part(&f, &e, &same, &[], &part));
        assert!(!own_part(&f, &e, &same, &[(0, Iv::new(0, 400))], &none));
        assert!(own_part(&f, &e, &same, &[(0, Iv::new(400, 1000))], &none));
        // seven copies do not pay for the model with 300 bases each, nine do
        for (n, pays) in [(7, false), (9, true)] {
            let few = Entry { copies: e.copies[..n].to_vec(), ..e.clone() };
            assert_eq!(own_part(&f, &few, &same, &[], &none), pays);
        }
        // whole in three places and less than half in three others: too few witnesses
        let mut edge = same.clone();
        for (i, c) in e.copies[3..6].iter().enumerate() {
            let at = if c.rev { c.iv.e - 350 } else { c.iv.s + 50 };
            edge.set(if i % 2 == 0 { Iv::new(at, at + 170) } else { Iv::new(at + 130, at + 300) });
        }
        let mut e = Entry { copies: e.copies[..6].to_vec(), te: true, ..e };
        e.sup.tsd = 0.0;
        assert!(own_part(&f, &e, &same, &[], &none));
        assert!(!own_part(&f, &e, &edge, &[], &none));
    }

    #[test]
    fn pieces_are_joined() {
        let mut w = World::new(2);
        let a = w.r.seq(4000);
        w.add(&a, 12, 0.08, 5);
        let g = w.genome();
        let v = run(&g, vec![("p1", a[..1500].to_vec()), ("p2", revcomp(&a[1560..2700])), ("p3", a[2650..].to_vec())]);
        assert_eq!(v.len(), 1);
        assert!(has(&v, &a));
    }

    #[test]
    fn chimera_is_split_and_insertion_removed() {
        let mut w = World::new(3);
        let (a, b, h, t) = (w.r.seq(900), w.r.seq(1100), w.r.seq(2500), w.r.seq(400));
        for (e, n) in [(&a, 14), (&b, 12), (&h, 10), (&t, 20)] { w.add(e, n, 0.05, 6); }
        let fused = [&a[..], &b[..]].concat();
        let host = [&h[..1200], &t[..], &h[1194..]].concat();
        w.add(&fused, 1, 0.02, 0);
        w.add(&host, 2, 0.02, 6);
        let g = w.genome();
        let v = run(&g, vec![("fused", fused), ("host", host), ("t", t.clone())]);
        assert_eq!(v.len(), 4, "{:?}", v.iter().map(|m| (&m.id, m.cons.len())).collect::<Vec<_>>());
        for e in [&a, &b, &h, &t] { assert!(has(&v, e)); }
        assert!(v.iter().any(|m| m.ev.notes.iter().any(|n| n == "removed insertion t")));
    }

    #[test]
    fn circular_ltr_consensus_is_unrolled() {
        let mut w = World::new(4);
        let (l, i) = (w.r.seq(400), w.r.seq(2200));
        let e = [&l[..], &i[..], &l[..]].concat();
        w.add(&e, 9, 0.05, 5);
        w.add(&l, 14, 0.05, 5);
        let g = w.genome();
        let v = run(&g, vec![("cycle", [&i[..], &l[..], &i[..]].concat())]);
        assert_eq!(v.len(), 1);
        assert!(has(&v, &e) && v[0].ev.ltr_len.abs_diff(400) < 20);
    }

    #[test]
    fn duplications_are_rejected() {
        let mut w = World::new(5);
        let (gene, dup, te) = (w.r.seq(1200), w.r.seq(9000), w.r.seq(700));
        let mut array = vec![];
        for _ in 0..12 { let s = w.r.mutate(&gene, 0.1, 0.01); array.extend(s); let k = 900 + w.r.below(1500); array.extend(w.r.seq(k)); }
        w.add(&array, 1, 0.0, 0);
        w.add(&dup, 3, 0.03, 0);
        w.add(&te, 9, 0.1, 5);
        let g = w.genome();
        let v = run(&g, vec![("gene", gene), ("dup", dup[3000..5000].to_vec()), ("te", te.clone())]);
        assert_eq!(v.iter().map(|m| &m.id[..]).collect::<Vec<_>>(), ["te"]);
    }

    #[test]
    fn known_elements_are_kept_as_they_are() {
        let mut w = World::new(6);
        let a = w.r.seq(3000);
        w.add(&a, 2, 0.02, 5);
        let g = w.genome();
        let ix = KmerIndex::build(&g, 10, None);
        let f = Finder { g: &g, ix: &ix, sc: Scoring::new(0.18, 0.5) };
        let mut m = model("ltr1", a.clone());
        m.class = "LTR/Copia".into(); m.ev.confidence = 0.9; m.parts = vec![(Part::Ltr5, 0, 300)];
        let v = reduce(&f, vec![m, model("piece", a[500..900].to_vec())], &Mask::new(g.span()), &|_| ());
        assert_eq!(v.len(), 1);
        assert_eq!((&v[0].cons, &v[0].class[..], v[0].parts.len()), (&a, "LTR/Copia", 1));
    }

    #[test]
    fn an_abundant_relative_does_not_hide_a_rare_family() {
        let mut w = World::new(8);
        let alu = w.r.seq(300);
        // seven copies of an element that carries a piece of a SINE with thousands of copies
        let rare = [&w.r.seq(700)[..], &alu[..150], &w.r.seq(900)].concat();
        w.add(&alu, 8000, 0.02, 0);
        w.add(&rare, 7, 0.03, 6);
        let g = w.genome();
        let v = run(&g, vec![("alu", alu.clone()), ("rare", rare.clone())]);
        assert!(v.iter().any(|m| m.id.starts_with("rare") && m.cons.len() > 1500), "{:?}", v.iter().map(|m| (&m.id, m.cons.len(), &m.ev)).collect::<Vec<_>>());
        assert!(has(&v, &alu));
    }

    #[test]
    fn circular_consensus_that_breaks_off_in_the_ltr_is_unrolled() {
        let mut w = World::new(10);
        let (l, i) = (w.r.seq(600), w.r.seq(800));
        let e = [&l[..], &i[..], &l[..]].concat();
        w.add(&e, 9, 0.04, 5);
        w.add(&l, 14, 0.04, 5);
        let g = w.genome();
        let ix = KmerIndex::build(&g, 10, None);
        let f = Finder { g: &g, ix: &ix, sc: Scoring::new(0.18, 0.5) };
        let mask = Mask::new(g.span());
        let v = unroll(&f, entries(&f, vec![model("cycle", [&l[380..], &i[..], &l[..460]].concat())], &mask), &mask, &|_| ());
        let q = &v[0].model.cons;
        assert!(q.len().abs_diff(e.len()) < 20 && !q.windows(30).any(|w| w.iter().all(|&c| c == w[0])), "{} {}", v[0].model.id, decode(q));
        assert!(has(&[v[0].model.clone()], &e));
    }

    #[test]
    fn chimeras_are_cut_at_the_junction() {
        let mut w = World::new(11);
        let (a, b) = (w.r.seq(700), w.r.seq(800));
        w.add(&a, 30, 0.05, 6);
        w.add(&b, 30, 0.05, 6);
        let g = w.genome();
        let ix = KmerIndex::build(&g, 10, None);
        let f = Finder { g: &g, ix: &ix, sc: Scoring::new(0.18, 0.5) };
        let mask = Mask::new(g.span());
        let v = split_chimeras(&f, entries(&f, vec![model("ab", [&a[..], &b[..]].concat())], &mask), &mask, &|_| ());
        assert_eq!(v.len(), 2);
        assert!(v[0].model.cons.len().abs_diff(700) <= 3, "{}", v[0].model.cons.len());
    }

    #[test]
    fn coding_fragments_are_joined_but_not_rejected() {
        let mut w = World::new(12);
        let a = w.r.seq(4000);
        // too few places for a family without a target site duplication
        w.add(&a, 3, 0.05, 0);
        let g = w.genome();
        let ix = KmerIndex::build(&g, 10, None);
        let f = Finder { g: &g, ix: &ix, sc: Scoring::new(0.18, 0.5) };
        let dom = |class: &str, evalue: f64| Domain { name: "x".into(), class: class.into(), role: "RT".into(), s: 100, e: 700, rev: false, bits: 90.0, evalue, cover: 0.9 };
        for (d, n) in [(dom("LTR/Copia", 1e-20), 1), (dom("Ambiguous", 1e-20), 0), (dom("LTR/Copia", 1e-4), 0)] {
            let mut m = vec![model("p1", a[..1500].to_vec()), model("p2", a[1560..].to_vec())];
            m[0].domains = vec![d];
            let v = reduce(&f, m, &Mask::new(g.span()), &|_| ());
            assert_eq!(v.len(), n, "{:?}", v.iter().map(|m| (&m.id, m.cons.len())).collect::<Vec<_>>());
            assert!(n == 0 || has(&v, &a));
        }
    }

    #[test]
    fn places_of_a_nested_repeat_do_not_count() {
        let mut w = World::new(13);
        let sine = w.r.seq(300);
        let dup = [&w.r.seq(3000)[..], &sine, &w.r.seq(3000)].concat();
        w.add(&sine, 60, 0.05, 0);
        w.add(&dup, 3, 0.03, 0);
        let g = w.genome();
        let ix = KmerIndex::build(&g, 10, None);
        let f = Finder { g: &g, ix: &ix, sc: Scoring::new(0.18, 0.5) };
        let e = entry(&f, model("dup", dup), None);
        assert!(e.sup.clusters > 20 && e.sup.places == 3, "{:?}", e.sup);
        assert!(rejection(&e, 4).is_some());
        assert!(rejection(&entry(&f, model("sine", sine), None), 4).is_none());
    }

    #[test]
    fn odd_input() {
        for s in [vec![], vec![N; 5000], vec![0; 50], Rng(1).seq(50)] {
            let g = Genome::from_seqs(&[("x".into(), s.clone())]);
            assert!(run(&g, vec![("a", s), ("e", vec![]), ("n", vec![N; 300]), ("s", vec![0, 1, 2]), ("r", Rng(9).seq(500))]).is_empty());
            assert!(run(&g, vec![]).is_empty());
        }
    }

    #[test]
    fn target_site_duplications_are_told_from_chance() {
        assert!((binom_tail(10, 3, 0.2) - 0.3222).abs() < 1e-3);
        for (tsd_len, yes) in [(8, true), (0, false)] {
            let mut w = World::new(7);
            let a = w.r.seq(500);
            w.add(&a, 10, 0.05, tsd_len);
            let g = w.genome();
            let ix = KmerIndex::build(&g, 10, None);
            let f = Finder { g: &g, ix: &ix, sc: Scoring::new(0.18, 0.5) };
            let s = entry(&f, model("a", a), None).sup;
            assert_eq!(s.tsd > 7.0, yes, "{s:?}");
            if yes { assert_eq!(s.tsd_len, 8); }
        }
    }
}
