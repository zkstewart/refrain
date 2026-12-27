//! The shared family engine: given any initial sequence (a repeated k-mer, a structural candidate or
//! a protein-anchored region), recruit its genomic copies, extend them outwards together, place the
//! boundaries where copies stop agreeing, and call a consensus.

use crate::align::*;
use crate::index::{for_kmers, KmerIndex};
use crate::seq::*;

/// One genomic copy of a query. `qs..qe` are query (consensus) coordinates; when `rev`, the query
/// aligns to the reverse complement of `iv`.
#[derive(Clone, Debug)]
pub struct Copy {
    pub iv: Iv,
    pub rev: bool,
    pub qs: u32,
    pub qe: u32,
    pub score: i32,
    pub ident: f32,
    /// alignment operations in query orientation
    pub ops: Vec<(Op, u32)>,
}

#[derive(Clone, Debug)]
pub struct SearchOpts {
    pub min_score: i32,
    pub max_evalue: f64,
    /// ungapped score needed before a gapped alignment is attempted
    pub min_hsp: i32,
    /// weaker ungapped matches count only when another lies nearby on a similar diagonal
    pub weak_hsp: i32,
    /// with more k-mer matches than this on top of what chance gives, a sample of the genome is searched
    pub max_seeds: usize,
    /// ignore copies with more than this fraction of masked bases
    pub max_masked: f64,
    /// query ranges in which no seed may start; alignments run through them all the same
    pub unseeded: Vec<Iv>,
}
impl Default for SearchOpts {
    fn default() -> Self { SearchOpts { min_score: 200, max_evalue: 0.01, min_hsp: 185, weak_hsp: 140, max_seeds: 400_000, max_masked: 0.5, unseeded: vec![] } }
}

impl SearchOpts {
    /// Whether the k-mer at `i` of the query (or of its reverse complement) may seed.
    fn seeds_at(&self, i: usize, rev: bool, n: usize, k: usize) -> bool {
        let i = if rev { n - k - i } else { i } as u32;
        self.unseeded.iter().all(|r| i < r.s || i >= r.e)
    }
}

pub struct Finder<'a> { pub g: &'a Genome, pub ix: &'a KmerIndex, pub sc: Scoring }

thread_local! { static BUF: std::cell::RefCell<Buf> = std::cell::RefCell::new(Buf::default()); }
pub fn with_buf<R>(f: impl FnOnce(&mut Buf) -> R) -> R { BUF.with(|b| f(&mut b.borrow_mut())) }

/// Order in which 64 kb blocks enter a subsampled search: a search of fraction `x` sees blocks below
/// `x * 2^32`.
pub fn block_hash(p: u32) -> u32 { (p >> 16).wrapping_mul(0x9E3779B1) }

/// Seeds that a search holds at a time.
const PART: usize = 1 << 19;

#[inline(always)]
fn prefetch(v: &[u8], i: usize) {
    #[cfg(target_arch = "x86_64")]
    // a hint to the processor, harmless for any address
    unsafe { std::arch::x86_64::_mm_prefetch::<{ std::arch::x86_64::_MM_HINT_T0 }>(v.as_ptr().wrapping_add(i) as *const i8) }
    #[cfg(not(target_arch = "x86_64"))]
    let _ = (v, i);
}

impl<'a> Finder<'a> {
    /// Find copies of `q` anywhere in the genome. Also returns the fraction of the genome searched
    /// (below 1 when very abundant families are subsampled).
    pub fn search(&self, q: &[u8], mask: Option<&Mask>, o: &SearchOpts) -> (Vec<Copy>, f64) {
        let more = self.seeds(q, o) as f64 - self.by_chance(q.len() - o.unseeded.iter().map(|r| r.len() as usize).sum::<usize>().min(q.len()));
        let frac = if more > o.max_seeds as f64 { o.max_seeds as f64 / more } else { 1.0 };
        (self.search_part(q, mask, o, 0, (frac * u32::MAX as f64) as u32), frac)
    }

    /// Find every copy, working through the genome in parts so that memory stays bounded.
    pub fn search_all(&self, q: &[u8], mask: Option<&Mask>, o: &SearchOpts) -> Vec<Copy> {
        let parts = self.seeds(q, o).div_ceil(o.max_seeds.max(4_000_000)).max(1) as u64;
        let edge = |i: u64| (i * (u32::MAX as u64 + 1) / parts) as u32;
        let mut v: Vec<Copy> = (0..parts).flat_map(|i| self.search_part(q, mask, o, edge(i), if i + 1 == parts { u32::MAX } else { edge(i + 1) - 1 })).collect();
        if parts > 1 { v.sort_by_key(|c| (-c.score, c.iv.s, c.rev)); v = resolve(v); }
        v
    }

    /// Most k-mer matches that a sequence of length `n` without any relatives has in this genome. In a
    /// large one these are hundreds per base; if they counted as copies, long families would never be
    /// searched in all of it. Composition varies, hence half as many again as on average.
    pub fn by_chance(&self, n: usize) -> f64 { 1.5 * self.ix.chance * n as f64 }

    fn seeds(&self, q: &[u8], o: &SearchOpts) -> usize {
        let k = self.ix.k;
        if q.len() < k { return 0; }
        let mut tot = 0;
        for (rev, s) in [(false, q), (true, &revcomp(q)[..])] { for_kmers(s, 0..s.len() + 1 - k, k, |i, x| if o.seeds_at(i, rev, s.len(), k) { tot += self.ix.get(x).len() }); }
        tot
    }

    fn search_part(&self, q: &[u8], mask: Option<&Mask>, o: &SearchOpts, lo: u32, hi: u32) -> Vec<Copy> {
        let k = self.ix.k;
        if q.len() < k { return vec![]; }
        let rq = revcomp(q);
        let whole = lo == 0 && hi == u32::MAX;
        let mut out = vec![];
        for (rev, s) in [(false, q), (true, &rq[..])] {
            let mut rest: Vec<(u32, &[u32])> = vec![];
            for_kmers(s, 0..s.len() + 1 - k, k, |i, x| if o.seeds_at(i, rev, s.len(), k) { rest.push((i as u32, self.ix.get(x))) });
            // seeds as (diagonal, target position), a range of diagonals at a time: the chance matches of
            // a long sequence in a large genome would take 100 MB in every thread
            let parts = rest.iter().map(|r| r.1.len()).sum::<usize>().div_ceil(PART) as u64;
            let mut hits: Vec<(u32, u32)> = Vec::new();
            let mut raw: Vec<(u32, u32, u32, i32)> = vec![]; // diagonal, target start, end, score
            let mut hsp: Vec<(u32, u32, i32, u32, u32)> = vec![]; // target start, end, score, anchor q, anchor t
            for part in 1..=parts {
                let (from, end) = ((part - 1) * self.g.span() as u64 / parts, if part == parts { u64::MAX } else { part * self.g.span() as u64 / parts });
                hits.clear();
                for (i, v) in &mut rest {
                    let n = if part == parts { v.len() } else { v.iter().take_while(|&&p| (p as u64) < end + *i as u64).count() };
                    let (now, later) = v.split_at(n);
                    *v = later;
                    for &p in now {
                        if (whole || (lo..=hi).contains(&block_hash(p))) && !mask.is_some_and(|m| m.get(p as usize + k / 2)) { hits.push((p.wrapping_sub(*i), p)); }
                    }
                }
                hits.sort_unstable();
                let (mut ld, mut le) = (u32::MAX, 0u32);
                raw.clear();
                for (n, &(d, p)) in hits.iter().enumerate() {
                    // nearly every seed lies in a part of the genome that is not in any cache
                    if let Some(h) = hits.get(n + 16) { prefetch(&self.g.codes, h.1 as usize); }
                    if d == ld && p < le { continue; }
                    let i = p.wrapping_sub(d) as usize;
                    let (sco, l, r) = ungapped(s, &self.g.codes, i + k / 2, p as usize + k / 2, &self.sc, 90);
                    ld = d; le = p + (k / 2) as u32 + r as u32;
                    if sco >= o.weak_hsp { raw.push((d, p + (k / 2) as u32 - l as u32, le, sco)); }
                }
                // most of these are chance matches of little more than a seed; those that are too weak to
                // stand alone and have no neighbour go before their composition is looked at
                let edge = |d: u64| part > 1 && d < from + 40 || d + 40 >= end;
                for (n, &(d, a, b, sco)) in raw.iter().enumerate() {
                    let near = |g: &(u32, u32, u32, i32)| g.0 != d && g.1 < b.saturating_add(150) && g.2.saturating_add(150) > a;
                    let up = raw[n + 1..].iter().take_while(|g| g.0 - d <= 40).take(64);
                    let down = raw[..n].iter().rev().take_while(|g| d - g.0 <= 40).take(64);
                    if sco < o.min_hsp && up.clone().count() < 64 && down.clone().count() < 64 && !up.chain(down).any(near) && !edge(d as u64) { continue; }
                    let q0 = a.wrapping_sub(d) as usize;
                    let sco = sco - composition_bonus(&s[q0..q0 + (b - a) as usize], &self.sc.bg, self.sc.unit);
                    if sco < o.weak_hsp { continue; }
                    let mid = a + (b - a) / 2;
                    hsp.push((a, b, sco, mid.wrapping_sub(d), mid));
                }
            }
            hsp.sort_unstable();
            let ok: Vec<bool> = (0..hsp.len()).map(|i| {
                let h = hsp[i];
                if h.2 >= o.min_hsp { return true; }
                let near = |g: &(u32, u32, i32, u32, u32)| {
                    let (d1, d2) = (h.4.wrapping_sub(h.3) as i32, g.4.wrapping_sub(g.3) as i32);
                    d1 != d2 && d1.wrapping_sub(d2).abs() <= 40
                };
                hsp[i + 1..].iter().take_while(|g| g.0 < h.1 + 150).take(50).any(near) || hsp[..i].iter().rev().take(50).take_while(|g| g.0 + 400 > h.0).any(|g| g.1 + 150 > h.0 && near(g))
            }).collect();
            let mut it = ok.iter();
            hsp.retain(|_| *it.next().unwrap());
            // process neighbourhoods of HSPs, best first; copies found so far are looked up by 1-kb bin,
            // because with interspersed repeats in the query one neighbourhood can span a chromosome
            let mut bins: std::collections::HashMap<u32, Vec<u32>> = Default::default();
            let mut i = 0;
            while i < hsp.len() {
                let (mut j, mut end) = (i + 1, hsp[i].1);
                while j < hsp.len() && hsp[j].0 < end.saturating_add(s.len() as u32) { end = end.max(hsp[j].1); j += 1; }
                let mut grp: Vec<_> = hsp[i..j].to_vec();
                i = j;
                grp.sort_unstable_by_key(|h| (-h.2, h.0, h.3));
                let base = out.len();
                for h in grp {
                    let (hq, ht) = (h.3 as usize, h.4);
                    let known = |b: u32| bins.get(&b).into_iter().flatten().filter(|&&i| i as usize >= base).map(|&i| i as usize);
                    if known(ht >> 10).any(|i| {
                        let c: &Copy = &out[i];
                        let (cs, ce) = if rev { (s.len() as u32 - c.qe, s.len() as u32 - c.qs) } else { (c.qs, c.qe) };
                        c.iv.s <= ht && ht < c.iv.e && cs <= hq as u32 && (hq as u32) < ce
                    }) { continue; }
                    let b = self.g.bounds(ht);
                    let win = (s.len() + s.len() / 4 + 200) as u32;
                    let w = Iv::new(ht.saturating_sub(win).max(b.s), ht.saturating_add(win).min(b.e));
                    let t = self.g.slice(w);
                    let a = with_buf(|bf| align_at(s, t, hq, (ht - w.s) as usize, &self.sc, bf, true));
                    let need = o.min_score.max(self.sc.score_for_evalue(o.max_evalue, s.len() as f64, 2.0 * self.g.span() as f64));
                    if a.score < need { continue; }
                    // only borderline scores can be overturned by the composition correction
                    if a.score < 6 * need && a.score - composition_bonus(&s[a.qs..a.qe], &self.sc.bg, self.sc.unit) < need { continue; }
                    let iv = Iv::new(w.s + a.ts as u32, w.s + a.te as u32);
                    if (iv.s >> 10..=iv.e >> 10).flat_map(known).any(|i| out[i].iv.overlap(&iv) * 10 > iv.len() * 8) { continue; }
                    if mask.is_some_and(|m| m.frac(iv) > o.max_masked) { continue; }
                    let ident = a.stats(s, t).identity() as f32;
                    let n = s.len();
                    for b in iv.s >> 10..=iv.e >> 10 { bins.entry(b).or_default().push(out.len() as u32); }
                    out.push(if rev {
                        let mut ops = a.ops; ops.reverse();
                        Copy { iv, rev, qs: (n - a.qe) as u32, qe: (n - a.qs) as u32, score: a.score, ident, ops }
                    } else { Copy { iv, rev, qs: a.qs as u32, qe: a.qe as u32, score: a.score, ident, ops: a.ops } });
                }
            }
        }
        out.sort_by_key(|c| (-c.score, c.iv.s, c.rev));
        resolve(out)
    }

    /// Sequence read outwards from a genomic point: `up` walks towards higher coordinates starting at
    /// `at`, otherwise towards lower ones starting at `at - 1`. `rev` complements. Masked bases read as N.
    fn outward(&self, at: u32, up: bool, rev: bool, max: usize, mask: Option<&Mask>) -> Vec<u8> {
        let b = self.g.bounds(if up || at == 0 { at } else { at - 1 });
        let get = |p: u32| {
            let c = if mask.is_some_and(|m| m.get(p as usize)) { N } else { self.g.codes[p as usize] };
            if rev { comp(c) } else { c }
        };
        if up { (at..at.saturating_add(max as u32).min(b.e)).map(get).collect() }
        else { (at.saturating_sub(max as u32).max(b.s)..at).rev().map(get).collect() }
    }

    /// Extend anchored copies away from a consensus point. `right` grows towards the consensus right
    /// end; left-going growth is returned in outward order (reversed relative to the consensus).
    pub fn grow_side(&self, anchors: &[(u32, bool)], right: bool, max: usize, mask: Option<&Mask>, p: &GrowOpts) -> (Vec<u8>, Boundary) {
        let read = |a: &(u32, bool), n: usize| self.outward(a.0, right != a.1, a.1, n, mask);
        let mut full = 512;
        let mut seqs: Vec<Vec<u8>> = anchors.iter().map(|a| read(a, full)).collect();
        let mut st = Growth::new(seqs.len());
        loop {
            if st.run(&seqs, full - W, max, p) { break; }
            for (s, a) in seqs.iter_mut().zip(anchors) { if s.len() == full { *s = read(a, full * 2); } }
            full *= 2;
        }
        st.finish(p)
    }
}

impl Copy {
    /// Genomic boundary corresponding to the point just before consensus position `q` (which must lie
    /// within the copy).
    pub fn locate(&self, q: u32) -> u32 {
        let (mut i, mut j) = (self.qs, 0u32);
        for &(op, n) in &self.ops {
            if i >= q { break; }
            match op {
                Op::M => { let k = n.min(q - i); i += k; j += k; }
                Op::I => i += n.min(q - i),
                Op::D => j += n,
            }
        }
        if self.rev { self.iv.e - j } else { self.iv.s + j }
    }
}

#[derive(Clone, Debug)]
pub struct GrowOpts {
    /// growth ends when fewer copies than this still agree with the consensus
    pub min_active: usize,
    /// a boundary is called where at least this fraction of the copies still aligned end together
    pub sharp: f64,
    /// sharp boundaries are not accepted within this many bases of the anchor
    pub grace: u32,
    pub max_len: usize,
    pub max_copies: usize,
}
impl Default for GrowOpts {
    fn default() -> Self { GrowOpts { min_active: 3, sharp: 0.6, grace: 0, max_len: 25_000, max_copies: 96 } }
}

/// Evidence for one consensus end: `ended` of `at_risk` copies stop within a few bases of it.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Boundary { pub at_risk: u32, pub ended: u32, pub sharp: bool }
impl Boundary { pub fn hazard(&self) -> f64 { if self.at_risk == 0 { 0.0 } else { self.ended as f64 / self.at_risk as f64 } } }

/// Half band width of the simultaneous extension, in bases.
const W: usize = 12;
const BAND: usize = 2 * W + 1;
const MATCH: i16 = 4;
// A consensus fitted to a handful of unrelated sequences still matches over half of their bases, so
// mismatches must cost clearly more than matches earn or growth never stops.
// The fewer the copies, the better a consensus can fit them by chance, so penalties depend on how
// many are still aligned: (transition, transversion, gap).
fn penalties(active: usize) -> (i16, i16, i16) {
    match active { 0..=3 => (-11, -14, -18), 4..=5 => (-9, -11, -15), 6..=9 => (-7, -9, -13), _ => (-6, -8, -11) }
}
/// a copy is dropped once it falls this far below its own best score
const CAP: i16 = 80;
const LOW: i16 = -3000;

/// Simultaneous banded alignment of many copies against a consensus chosen base by base to maximise
/// the summed score of the copies still aligned.
struct Growth {
    n: usize,
    /// copies still aligned
    na: usize,
    /// band scores, laid out offset-major so the per-copy loop vectorises
    s: Vec<i16>,
    base: Vec<i32>,
    best: Vec<i32>,
    cur: Vec<i32>,
    best_at: Vec<u32>,
    active: Vec<bool>,
    cons: Vec<u8>,
    /// mean score gained per aligned copy at each consensus base
    gain: Vec<f32>,
}

impl Growth {
    fn new(n: usize) -> Growth {
        let mut s = vec![LOW; BAND * n];
        let gap = penalties(n).2;
        for o in W..BAND { for i in 0..n { s[o * n + i] = (o - W) as i16 * gap; } }
        Growth { n, na: n, s, base: vec![0; n], best: vec![0; n], cur: vec![0; n], best_at: vec![0; n], active: vec![true; n], cons: vec![], gain: vec![] }
    }

    /// Advance until the consensus reaches `upto` or too few copies remain (returns true).
    fn run(&mut self, seqs: &[Vec<u8>], upto: usize, max: usize, p: &GrowOpts) -> bool {
        let n = self.n;
        let mut win = vec![N; BAND * n];
        let mut cand: [Vec<i16>; 4] = std::array::from_fn(|_| vec![LOW; BAND * n]);
        while self.cons.len() < upto.min(max) {
            let y = self.cons.len(); // consensus base being decided; offset o aligns sequence base y + o - W
            for o in 0..BAND { for i in 0..n {
                let q = y as isize + o as isize - W as isize;
                win[o * n + i] = if q >= 0 && (q as usize) < seqs[i].len() { seqs[i][q as usize] } else { N };
            } }
            let mut tot = [0i64; 4];
            let (tsv, tvv, gap) = penalties(self.na);
            for c in 0..4u8 {
                let v = &mut cand[c as usize];
                for o in 0..BAND {
                    let sub: [i16; 5] = std::array::from_fn(|b| if b == 4 { tvv } else if b as u8 == c { MATCH } else if (b as u8).abs_diff(c) == 2 { tsv } else { tvv });
                    let (lo, hi) = v.split_at_mut(o * n);
                    let cur = &mut hi[..n];
                    let d = &self.s[o * n..(o + 1) * n];
                    let w = &win[o * n..(o + 1) * n];
                    for i in 0..n { cur[i] = d[i].saturating_add(sub[w[i] as usize]); }
                    if o + 1 < BAND { let u = &self.s[(o + 1) * n..(o + 2) * n]; for i in 0..n { cur[i] = cur[i].max(u[i].saturating_add(gap)); } }
                    if o > 0 { let l = &lo[(o - 1) * n..]; for i in 0..n { cur[i] = cur[i].max(l[i].saturating_add(gap)); } }
                }
                let mut m = vec![LOW; n];
                for o in 0..BAND { let r = &v[o * n..(o + 1) * n]; for i in 0..n { m[i] = m[i].max(r[i]); } }
                for i in 0..n { if self.active[i] { tot[c as usize] += (m[i] as i64 + self.base[i] as i64 - self.best[i] as i64).max(-(CAP as i64)); } }
            }
            let c = (0..4).max_by_key(|&c| (tot[c], std::cmp::Reverse(c))).unwrap();
            self.cons.push(c as u8);
            std::mem::swap(&mut self.s, &mut cand[c]);
            let (mut na, mut sum, mut was) = (0, 0i32, 0);
            for i in 0..n {
                if !self.active[i] { continue; }
                let mut m = LOW;
                for o in 0..BAND { m = m.max(self.s[o * n + i]); }
                let t = self.base[i] + m as i32;
                sum += t - self.cur[i]; was += 1; self.cur[i] = t;
                if t > self.best[i] { self.best[i] = t; self.best_at[i] = y as u32 + 1; }
                if t < self.best[i] - CAP as i32 { self.active[i] = false; } else { na += 1; }
                if m > 8000 { for o in 0..BAND { let v = &mut self.s[o * n + i]; *v = (*v - m).max(LOW); } self.base[i] += m as i32; }
            }
            self.na = na;
            self.gain.push(sum as f32 / was.max(1) as f32);
            if na < p.min_active { return true; }
        }
        self.cons.len() >= max
    }

    /// Refine a sharp boundary to the base where the mean gain per copy changes from its level inside
    /// the family to the level that unrelated sequence reaches by chance.
    fn edge(&self, pos: usize) -> usize {
        let inner = &self.gain[pos.saturating_sub(300)..pos.saturating_sub(20).max(1).min(pos)];
        if inner.len() < 20 { return pos; }
        let thr = 0.45 * inner.iter().sum::<f32>() / inner.len() as f32;
        let (lo, hi) = (pos.saturating_sub(40), (pos + 25).min(self.gain.len()));
        let (mut s, mut best, mut at) = (0f32, 0f32, lo);
        for i in lo..hi { s += self.gain[i] - thr; if s > best { best = s; at = i + 1; } }
        at
    }

    /// Choose the boundary from the distribution of where copies stopped agreeing.
    fn finish(self, p: &GrowOpts) -> (Vec<u8>, Boundary) {
        let mut ends: Vec<u32> = self.best_at.clone();
        ends.sort_unstable();
        let n = ends.len();
        let len = self.cons.len() as u32;
        let tol = 12u32;
        // walk distinct end positions; at each, count how many of those still aligned end nearby
        let mut i = 0;
        while i < n {
            let x = ends[i];
            let at = n - i;
            let j = ends.partition_point(|&e| e <= x + 2 * tol);
            let ended = j - i;
            let pos = ends[i + ended / 2];
            let b = Boundary { at_risk: at as u32, ended: ended as u32, sharp: ended >= p.min_active && ended as f64 >= p.sharp * at as f64 };
            if b.sharp && pos >= p.grace && pos + tol < len { let pos = self.edge(pos as usize); let mut c = self.cons; c.truncate(pos); return (c, b); }
            i += 1;
        }
        // no abrupt loss of copies before growth stopped: end where the copies still aligned stopped
        // gaining, and see whether they did so together
        let (mut t, mut top, mut pos) = (0f32, 0f32, 0usize);
        for (i, &g) in self.gain.iter().enumerate() { t += g; if t > top { top = t; pos = i + 1; } }
        let pos = self.edge(pos);
        let at = ends.iter().filter(|&&e| e + tol >= pos as u32).count();
        let b = Boundary { at_risk: at as u32, ended: at as u32, sharp: at > p.min_active && pos as u32 + tol < len };
        let mut c = self.cons;
        c.truncate(pos);
        (c, b)
    }
}

/// Drop copies that mostly overlap a better one (e.g. the other strand of a palindromic element).
/// Input must be sorted best first.
pub fn resolve(v: Vec<Copy>) -> Vec<Copy> {
    let mut o: Vec<Copy> = Vec::with_capacity(v.len());
    let mut occ: std::collections::BTreeMap<u32, u32> = Default::default(); // disjoint intervals
    for c in v {
        let mut ov = 0;
        let mut hit = vec![];
        for (&s, &e) in occ.range(..c.iv.e).rev() {
            if e <= c.iv.s { break; }
            ov += Iv::new(s, e).overlap(&c.iv);
            hit.push((s, e));
        }
        if ov * 2 > c.iv.len() { continue; }
        let (mut s, mut e) = (c.iv.s, c.iv.e);
        for (a, b) in hit { occ.remove(&a); s = s.min(a); e = e.max(b); }
        occ.insert(s, e);
        o.push(c);
    }
    o
}

/// Pick a subset of copies that covers the consensus evenly, preferring high scores.
pub fn select<'c>(copies: &'c [Copy], qlen: usize, depth: u32, max: usize) -> Vec<&'c Copy> {
    let bins = qlen / 50 + 1;
    let mut cov = vec![0u32; bins];
    let mut o = vec![];
    for c in copies {
        let r = c.qs as usize / 50..=((c.qe as usize).saturating_sub(1) / 50).min(bins - 1);
        if cov[r.clone()].iter().all(|&x| x >= depth) { continue; }
        for x in &mut cov[r] { *x += 1; }
        o.push(c);
        if o.len() >= max { break; }
    }
    o
}

/// Per-position column counts of copies aligned to a consensus.
pub struct Pileup { pub base: Vec<[u32; 4]>, pub del: Vec<u32>, ins: Vec<Vec<Vec<u8>>>, pub cov: Vec<u32> }

impl Pileup {
    pub fn new(g: &Genome, qlen: usize, copies: &[&Copy]) -> Pileup {
        let mut p = Pileup { base: vec![[0; 4]; qlen], del: vec![0; qlen], ins: vec![vec![]; qlen + 1], cov: vec![0; qlen] };
        for c in copies {
            let t = g.get(c.iv, c.rev);
            let (mut i, mut j) = (c.qs as usize, 0usize);
            for &(op, n) in &c.ops {
                let n = n as usize;
                match op {
                    Op::M => { for x in 0..n { if t[j + x] < 4 { p.base[i + x][t[j + x] as usize] += 1; } p.cov[i + x] += 1; } i += n; j += n; }
                    Op::I => { for x in 0..n { p.del[i + x] += 1; p.cov[i + x] += 1; } i += n; }
                    Op::D => { p.ins[i].push(t[j..j + n].to_vec()); j += n; }
                }
            }
        }
        p
    }

    /// Consensus call. TG/CA dinucleotide mixtures are called as CG when they look like decayed CpGs.
    /// Only columns `lo..hi` are reported.
    pub fn consensus(&self, old: &[u8], lo: usize, hi: usize) -> Vec<u8> {
        let n = old.len();
        let mut call: Vec<u8> = (0..n).map(|i| {
            if self.cov[i] == 0 { return old[i]; }
            if self.del[i] * 2 > self.cov[i] { return 5; }
            let b = &self.base[i];
            let m = *b.iter().max().unwrap();
            if m == 0 || (old[i] < 4 && b[old[i] as usize] == m) { old[i] } else { b.iter().position(|&x| x == m).unwrap() as u8 }
        }).collect();
        for i in 0..n.saturating_sub(1) {
            let (a, b) = (&self.base[i], &self.base[i + 1]);
            let (ta, tb) = (a.iter().sum::<u32>(), b.iter().sum::<u32>());
            if ta < 6 || tb < 6 || call[i] > 3 || call[i + 1] > 3 { continue; }
            // expected signature: C or T at the first base, G or A at the second, with both ancestral
            // and decayed states present at each
            let (c, t, gg, aa) = (a[1] as f64, a[3] as f64, b[2] as f64, b[0] as f64);
            if (c + t) >= 0.85 * ta as f64 && (gg + aa) >= 0.85 * tb as f64 && c >= 0.2 * ta as f64 && gg >= 0.2 * tb as f64
                && (c / ta as f64) + (gg / tb as f64) >= 0.9 { call[i] = 1; call[i + 1] = 2; }
        }
        let mut o = Vec::with_capacity(n + 16);
        for i in lo..=hi {
            let cov = if i == lo || i == hi { 0 } else { self.cov[i - 1].min(self.cov[i]) };
            if cov > 0 && self.ins[i].len() as u32 * 2 > cov {
                let v = &self.ins[i];
                let mut l: Vec<usize> = v.iter().map(|x| x.len()).collect();
                l.sort_unstable();
                let l = l[l.len() / 2];
                for x in 0..l {
                    let mut b = [0u32; 4];
                    for s in v { if s.len() > x && s[x] < 4 { b[s[x] as usize] += 1; } }
                    o.push((0..4).max_by_key(|&k| (b[k], std::cmp::Reverse(k))).unwrap() as u8);
                }
            }
            if i < hi && call[i] < 5 { o.push(call[i]); }
        }
        o
    }
}

/// A repeat family: consensus, supporting copies and boundary evidence.
#[derive(Clone, Debug)]
pub struct Family {
    pub cons: Vec<u8>,
    pub copies: Vec<Copy>,
    /// fraction of the genome searched when copies were collected
    pub searched: f64,
    pub left: Boundary,
    pub right: Boundary,
}

impl<'a> Finder<'a> {
    /// Build a family from an initial sequence. `fixed` keeps the given ends (structural
    /// candidates whose termini are already known) and only refines the consensus.
    pub fn build(&self, seed: &[u8], mask: Option<&Mask>, so: &SearchOpts, go: &GrowOpts, fixed: bool) -> Option<Family> {
        let mut cons = seed.to_vec();
        let (mut left, mut right) = (Boundary::default(), Boundary::default());
        let mut best: Option<Family> = None;
        for round in 0..6 {
            let (copies, searched) = self.search(&cons, mask, so);
            if copies.len() < 2 { return best; }
            let sel = select(&copies, cons.len(), 60, 400);
            let pile = Pileup::new(self.g, cons.len(), &sel);
            let n = cons.len();
            let (mut gl, mut gr) = (0isize, 0isize);
            let next = if fixed || n < 4 * EDGE { pile.consensus(&cons, 0, n) } else {
                // copies that reach an end take part in extending it, from a point just inside it
                let (lo, hi) = (EDGE as u32, (n - EDGE) as u32);
                let pick = |q: u32| -> Vec<(u32, bool)> {
                    copies.iter().filter(|c| c.qs + 8 <= q && c.qe >= q + 8).take(go.max_copies).map(|c| (c.locate(q), c.rev)).collect()
                };
                let room = go.max_len.saturating_sub(n) + EDGE;
                let (al, ar) = (pick(lo), pick(hi));
                let mut v = vec![];
                let mut from = 0;
                if al.len() >= go.min_active {
                    let (mut x, b) = self.grow_side(&al, false, room, mask, go);
                    gl = x.len() as isize - EDGE as isize; left = b; from = EDGE;
                    x.reverse(); v = x;
                }
                let mut to = n;
                let mut tail = vec![];
                if ar.len() >= go.min_active {
                    let (x, b) = self.grow_side(&ar, true, room, mask, go);
                    gr = x.len() as isize - EDGE as isize; right = b; to = n - EDGE; tail = x;
                }
                v.extend(pile.consensus(&cons, from, to));
                v.extend(tail);
                v
            };
            let same = next == cons;
            best = Some(Family { cons: cons.clone(), copies, searched, left, right });
            if same || (round >= 2 && gl.abs() < 10 && gr.abs() < 10) { break; }
            if next.len() < self.ix.k + 4 { break; }
            cons = next;
        }
        // copies must refer to the final consensus
        let f = best.as_mut().unwrap();
        if f.cons != cons { let (c, s) = self.search(&cons, mask, so); if c.len() < 2 { return best; } f.cons = cons; f.copies = c; f.searched = s; }
        best
    }
}

impl<'a> Finder<'a> {
    /// Number of copies that align significantly to another copy directly, not just to a consensus
    /// that was fitted to them. Only informative for small families.
    pub fn independent_support(&self, fam: &Family, max_evalue: f64) -> usize {
        let n = fam.copies.len().min(12);
        let seqs: Vec<Vec<u8>> = fam.copies[..n].iter().map(|c| self.g.get(c.iv, c.rev)).collect();
        let mut ok = vec![false; n];
        for i in 0..n {
            for j in i + 1..n {
                if ok[i] && ok[j] { continue; }
                // anchor at the middle of the consensus range both copies share
                let (a, b) = (&fam.copies[i], &fam.copies[j]);
                let (lo, hi) = (a.qs.max(b.qs), a.qe.min(b.qe));
                if hi < lo + 40 { continue; }
                let off = |c: &Copy, q: u32| { let p = c.locate(q); (if c.rev { c.iv.e - p } else { p - c.iv.s }) as usize };
                let need = self.sc.score_for_evalue(max_evalue, fam.cons.len() as f64, 2.0 * self.g.span() as f64);
                for q in [(lo + hi) / 2, lo + (hi - lo) / 4, lo + (hi - lo) * 3 / 4] {
                    let x = with_buf(|bf| align_at(&seqs[i], &seqs[j], off(a, q), off(b, q), &self.sc, bf, false));
                    if x.score >= need && x.score - composition_bonus(&seqs[i][x.qs..x.qe], &self.sc.bg, self.sc.unit) >= need { ok[i] = true; ok[j] = true; break; }
                }
            }
        }
        ok.iter().filter(|&&x| x).count()
    }
}

/// Distance inside each consensus end from which it is re-extended.
const EDGE: usize = 24;

#[cfg(test)]
mod tests {
    use super::*;

    /// Plant `n` mutated copies of `e` (every other one reversed) in random sequence.
    pub fn plant(r: &mut Rng, e: &[u8], n: usize, div: f64, cut: impl Fn(&mut Rng, usize) -> std::ops::Range<usize>) -> (Genome, Vec<Iv>) {
        let mut s = r.seq(3000);
        let mut v = vec![];
        for i in 0..n {
            let w = cut(r, e.len());
            let mut c = r.mutate(&e[w], div, div * 0.12);
            if i % 2 == 1 { c = revcomp(&c); }
            v.push(Iv::new(s.len() as u32, (s.len() + c.len()) as u32));
            s.extend(c);
            let k = 800 + r.below(2500);
            s.extend(r.seq(k));
        }
        let g = Genome::from_seqs(&[("t".into(), s)]);
        let o = g.offs[0];
        for i in &mut v { i.s += o; i.e += o; }
        (g, v)
    }

    #[test]
    fn grows_to_true_boundaries() {
        let mut r = Rng(11);
        for (len, n, div) in [(600, 12, 0.08), (2500, 30, 0.15), (300, 60, 0.22), (5000, 5, 0.03)] {
            let e = r.seq(len);
            let (g, truth) = plant(&mut r, &e, n, div, |_, l| 0..l);
            let ix = KmerIndex::build(&g, 10, None);
            let f = Finder { g: &g, ix: &ix, sc: Scoring::new(0.18, 0.5) };
            // start from a fragment in the middle of one copy
            let m = (truth[0].s + truth[0].e) / 2;
            let fam = f.build(g.slice(Iv::new(m - 100, m + 100)), None, &SearchOpts::default(), &GrowOpts::default(), false).unwrap();
            assert!(fam.cons.len().abs_diff(len) <= if n < 10 { 15 } else { 10 }, "len {len} got {}", fam.cons.len());
            assert!(fam.copies.len() >= n * 95 / 100 && fam.copies.len() <= n, "{} copies of {n}", fam.copies.len());
            assert!(fam.left.sharp && fam.right.sharp);
            let a = with_buf(|b| local(&fam.cons, &e, &f.sc, b));
            assert!(a.stats(&fam.cons, &e).identity() > 0.97, "consensus identity");
            let hit = truth.iter().filter(|t| fam.copies.iter().any(|c| c.iv.s.abs_diff(t.s) < 12 && c.iv.e.abs_diff(t.e) < 12)).count();
            assert!(hit * 10 >= n * 8, "{hit} of {n} copies have exact ends");
        }
    }

    #[test]
    fn long_families_of_few_copies_survive_dense_chance_matches() {
        // a word of 7 bases gives 250 chance matches per base here, as one of 13 does in 2 Gb of human sequence
        let mut r = Rng(3);
        let (fams, copies, len) = (6, 4, 6000);
        let e: Vec<Vec<u8>> = (0..fams).map(|_| r.seq(len)).collect();
        let mut s = vec![];
        let mut at = vec![];
        for i in 0..fams * copies {
            s.extend(r.seq(80_000));
            let c = r.mutate(&e[i % fams], 0.05, 0.005);
            at.push(s.len() as u32);
            s.extend(if i / fams % 2 == 1 { revcomp(&c) } else { c });
        }
        // an abundant one must still be searched in a sample
        let common = r.seq(300);
        for _ in 0..3000 { s.extend(r.seq(20)); s.extend(r.mutate(&common, 0.02, 0.0)); }
        let g = Genome::from_seqs(&[("t".into(), s)]);
        let ix = KmerIndex::build(&g, 7, None);
        let even = 2.0 * ix.len() as f64 / 4f64.powi(7);
        assert!((0.8..1.3).contains(&(ix.chance / even)), "{} chance matches, {even} expected", ix.chance);
        let f = Finder { g: &g, ix: &ix, sc: Scoring::new(0.18, 0.5) };
        for (i, e) in e.iter().enumerate() {
            let x = f.build(&e[2900..3200], None, &SearchOpts::default(), &GrowOpts::default(), false).unwrap();
            assert!(x.searched == 1.0 && x.cons.len().abs_diff(len) <= 20, "searched {}, length {}", x.searched, x.cons.len());
            for c in (i..fams * copies).step_by(fams) { assert!(x.copies.iter().any(|x| x.iv.s.abs_diff(g.offs[0] + at[c]) < 20), "copy at {} missing", at[c]); }
        }
        assert!(f.search(&common, None, &SearchOpts::default()).1 < 0.8);
    }

    #[test]
    fn five_prime_truncated_family_is_extended() {
        let mut r = Rng(5);
        let e = r.seq(4000);
        let (g, _) = plant(&mut r, &e, 60, 0.08, |r, l| { let x = r.f(); (if x < 0.15 { 0 } else { (l as f64 * (1.0 - x * x * 0.9)) as usize - 60 })..l });
        let ix = KmerIndex::build(&g, 10, None);
        let f = Finder { g: &g, ix: &ix, sc: Scoring::new(0.18, 0.5) };
        let mut b = Buf::default();
        let mut cons = vec![];
        for rev in [false, true] {
            let s = g.slice(g.bounds(100));
            let q = if rev { revcomp(s) } else { s.to_vec() };
            let a = local(&e[3850..3950], &q, &f.sc, &mut b);
            let fam = f.build(&q[a.ts..a.te], None, &SearchOpts::default(), &GrowOpts::default(), false).unwrap();
            if fam.cons.len() > cons.len() { cons = fam.cons; }
        }
        assert!(cons.len() > 3900 && cons.len() < 4100, "{}", cons.len());
    }
}
