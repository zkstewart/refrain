//! LTR retrotransposons with both terminal repeats, found by structure alone.
//!
//! 1. Spaced seeds shared by two places up to 30 kb apart are chained along diagonals; every earlier
//!    occurrence is used, not just the nearest, so neighbouring relatives do not break the signal.
//! 2. Chains are aligned and both ends of the repeat pair are moved jointly to where homology ends
//!    and terminal motif, target site duplication (TSD), primer binding site (PBS) and polypurine
//!    tract (PPT) fit best. All evidence is summed as log-odds in bits; none of it is required.
//! 3. The same optimisation at displaced positions of the same repeats gives the score distribution
//!    of false ends, from which the acceptance threshold follows.
//! 4. Other copies that share edges and internal sequence but not flanks support an element.
//! 5. Accepted elements are cut out and the search repeated around the cuts, to reach their hosts.

use crate::align::*;
use crate::family::*;
use crate::index::{for_kmers, KmerIndex};
use crate::types::*;
use crate::seq::*;
use rayon::prelude::*;
use std::collections::HashMap;

#[derive(Clone, Debug)]
pub struct LtrOpts {
    pub min_ltr: u32,
    pub max_ltr: u32,
    pub min_inner: u32,
    /// longest element (after younger insertions have been removed)
    pub max_len: u32,
    /// lowest identity of the repeat pair
    pub min_ident: f32,
    /// tolerated share of accepted elements whose ends fit no better than displaced ones do
    pub fdr: f64,
    /// lowest summed evidence in bits, whatever the estimated error rate
    pub min_score: f32,
    /// rounds of excision
    pub rounds: usize,
}
impl Default for LtrOpts {
    fn default() -> Self { LtrOpts { min_ltr: 50, max_ltr: 8000, min_inner: 30, max_len: 30_000, min_ident: 0.6, fdr: 0.01, min_score: 6.0, rounds: 5 } }
}

/// A pair of long terminal repeats with what lies between them. Coordinates are global.
#[derive(Clone, Debug)]
pub struct LtrElement {
    pub iv: Iv,
    pub ltr5: Iv,
    pub ltr3: Iv,
    /// orientation, when PBS and PPT tell; `ltr5` is always the one at the lower coordinate
    pub rev: Option<bool>,
    pub ident: f32,
    pub kimura: f32,
    /// length of the target site duplication, 0 when none was recognised
    pub tsd: u8,
    /// first and last two bases of the LTRs
    pub motif: [u8; 4],
    /// primer tRNA and mismatches to it
    pub pbs: Option<(&'static str, u8)>,
    /// bits of evidence from the polypurine tract
    pub ppt: f32,
    /// bits in favour of homology ending at each edge: start and end of the first LTR, then of the
    /// second (one pair can only tell that both copies end, so the two LTRs carry the same values)
    pub edges: [f32; 4],
    /// summed evidence in bits
    pub score: f32,
    /// other copies with the same edges and internal sequence but other flanks
    pub support: u32,
    /// younger insertions inside, each including one copy of its target site duplication
    pub nested: Vec<Iv>,
    pub accepted: bool,
}

/// First 12 bases of primer binding sites (complement of tRNA 3' ends).
const PBS: [(&str, &[u8; 12]); 16] = [
    ("iMet", b"TGGTATCAGAGC"), ("Met", b"TGGTATCAGATT"), ("Lys", b"TGGCGCCGTCTG"), ("Lys", b"TGGCGCCGTCCG"),
    ("Asp", b"TGGCGCCGTTGC"), ("Arg", b"TGGCGCGCCAGG"), ("Arg", b"TGGCGACTCCGC"), ("Thr", b"TGGTGCTTTCAT"),
    ("Arg", b"TGGCACGCCCAG"), ("iMet", b"TGGTAGCAGAGG"), ("Lys", b"TGGCGCCCGAAC"), ("Lys", b"TGGCGCCCAACG"),
    ("Pro", b"TGGGGGCTCGTC"), ("Trp", b"TGGTGACCCCGA"), ("Phe", b"TGGTGCCGAAAC"), ("His", b"TGGTGCCGTGAC"),
];
const PBS_OFF: usize = 10;

/// 111010010100110111 as a mask over 2-bit bases
const SPAN: usize = 18;
const SEED: u64 = { let p = b"111010010100110111"; let (mut m, mut i) = (0u64, 0); while i < SPAN { m = m << 2 | if p[i] == b'1' { 3 } else { 0 }; i += 1; } m };

/// Columns looked at outside and inside an edge, and how far the edge may move from the alignment end.
const OUT: usize = 72;
const INNER: usize = 100;
const FLANK: usize = 50;
/// chance similarity carries alignments past the true end more often than they stop short of it
const BACK: usize = 20;
const FWD: usize = 60;
const MOVES: usize = BACK + FWD + 1;

/// A stretch of genome, possibly with insertions cut out. `segs` maps it back: (position here, global position).
struct View { codes: Vec<u8>, soft: Vec<bool>, segs: Vec<(u32, u32)>, own: (u32, u32), cut: bool }

impl View {
    fn new(g: &Genome, mask: &Mask, parts: &[Iv], own: (u32, u32)) -> View {
        let n = parts.iter().map(|p| p.len() as usize).sum();
        let mut v = View { codes: Vec::with_capacity(n), soft: Vec::with_capacity(n), segs: vec![], own, cut: parts.len() > 1 };
        for p in parts {
            v.segs.push((v.codes.len() as u32, p.s));
            v.codes.extend_from_slice(g.slice(*p));
            v.soft.extend((p.s..p.e).map(|i| mask.get(i as usize)));
        }
        v
    }
    fn at(&self, p: u32) -> u32 { let i = self.segs.partition_point(|s| s.0 <= p) - 1; self.segs[i].1 + (p - self.segs[i].0) }
    fn iv(&self, s: u32, e: u32) -> Iv { Iv::new(self.at(s), self.at(e - 1) + 1) }
    fn base(&self, p: i64) -> u8 { if p < 0 { N } else { self.codes.get(p as usize).copied().unwrap_or(N) } }
}

/// Homologous stretch `qs..qe` ~ `ts..te` of one view, the first left of the second.
struct Piece { a: Aln, score: i32 }
impl Piece { fn d(&self) -> i64 { self.a.ts as i64 - self.a.qs as i64 } fn d2(&self) -> i64 { self.a.te as i64 - self.a.qe as i64 } }

/// Pairs of places sharing seeds on nearly the same diagonal; returns (position in the first, distance, bases covered).
fn chains(v: &View, o: &LtrOpts) -> Vec<(u32, u32, u32)> {
    const NONE: u32 = u32::MAX;
    #[derive(Clone, Copy)]
    struct Ch { d: u32, last: u32, cov: u32, ap: u32, ad: u32, good: bool, set: u32, sd: u32 }
    let n = v.codes.len();
    let mut out = vec![];
    if n < 2 * SPAN { return out; }
    // assemblies can have very many short sequences
    let table = (n.ilog2() + 1).clamp(8, 18);
    let mut head = vec![NONE; 1 << table];
    let mut prev = vec![NONE; n];
    let mut hash = vec![0u32; n];
    let dmin = (o.min_ltr + o.min_inner).max(80);
    let dmax = o.max_len;
    let mut act = vec![Ch { d: 0, last: 0, cov: 0, ap: 0, ad: 0, good: false, set: 0, sd: 0 }; (dmax >> 5) as usize + 3];
    let emit = |c: &Ch, out: &mut Vec<(u32, u32, u32)>| if c.cov >= SPAN as u32 + 5 { out.push((c.ap - c.ad + SPAN as u32 / 2, c.ad, c.cov)); };
    let full = (1u64 << (2 * SPAN)) - 1;
    let (mut x, mut l) = (0u64, 0usize);
    for e in 0..n {
        let c = v.codes[e];
        if c > 3 { l = 0; continue; }
        x = (x << 2 | c as u64) & full;
        l += 1;
        if l < SPAN { continue; }
        let i = e + 1 - SPAN;
        if v.soft[i + SPAN / 2] || (1..=4).any(|p| x >> (2 * p) == x & (full >> (2 * p))) { continue; }
        let h = ((x & SEED).wrapping_mul(0x9E37_79B9_7F4A_7C15) >> 32) as u32;
        let b = (h >> (32 - table)) as usize;
        let i = i as u32;
        let (mut q, mut hits) = (head[b], 0);
        while q != NONE && i - q <= dmax && hits < 64 {
            let d = i - q;
            if hash[q as usize] == h && d >= dmin {
                hits += 1;
                let k = (d >> 5) as usize + 1;
                let near = (k - 1..=k + 1).filter(|&j| { let c = &act[j]; c.cov > 0 && i - c.last <= 300 && c.d.abs_diff(d) <= 40 }).max_by_key(|&j| (act[j].last, act[j].cov, std::cmp::Reverse(j)));
                match near {
                    Some(j) => {
                        let c = &mut act[j];
                        // the anchor should be a seed confirmed by another on the same diagonal
                        if !c.good { c.ap = i; c.ad = d; c.good = c.d == d; c.set = i; c.sd = d; }
                        else if c.d == d && (i - c.last > 60 || i - c.set > if c.sd == d { 500 } else { 60 }) {
                            // a chain may run through several alignments, so give it more anchors
                            c.set = i; c.sd = d;
                            emit(&Ch { ap: i, ad: d, ..*c }, &mut out);
                        }
                        c.cov += (i - c.last).min(SPAN as u32);
                        c.last = i; c.d = d;
                    }
                    None => { emit(&act[k], &mut out); act[k] = Ch { d, last: i, cov: SPAN as u32, ap: i, ad: d, good: false, set: i, sd: d }; }
                }
            }
            q = prev[q as usize];
        }
        hash[i as usize] = h; prev[i as usize] = head[b]; head[b] = i;
    }
    for c in &act { if c.cov > 0 { emit(c, &mut out); } }
    out.sort_unstable_by_key(|&(q, d, c)| (std::cmp::Reverse(c), q, d));
    out
}

/// Align chains, best first, skipping those already inside an alignment.
fn pieces(v: &View, sc: &Scoring, o: &LtrOpts) -> Vec<Piece> {
    let mut out: Vec<Piece> = vec![];
    let mut by: HashMap<(u32, u32), Vec<u32>> = HashMap::new(); // alignments by diagonal and position
    let cell = |d: i64, q: u32| ((d >> 8) as u32, q >> 11);
    let m = o.max_ltr as usize + 200;
    let list = chains(v, o);
    // among crowds of short repeats, long gaps are worth the time only once an alignment is long
    let fast = Scoring { xdrop: sc.xdrop * 6 / 10, ..sc.clone() };
    let mut crowd = vec![0u32; (v.codes.len() >> 10) + 1];
    for c in &list { crowd[c.0 as usize >> 10] += 1; }
    for (q, d, _) in list {
        let known = (-1..=1).any(|k| by.get(&{ let c = cell(d as i64, q); (c.0.wrapping_add_signed(k), c.1) }).is_some_and(|l| l.iter().any(|&i| {
            let (p, q, t) = (&out[i as usize], q as usize, (q + d) as usize);
            let a = &p.a;
            // near its ends an alignment may only graze what lies beyond on another diagonal
            let grazed = |near: bool, e: i64| near && (e - d as i64).abs() > 5;
            a.qs <= q && q < a.qe && a.ts <= t && t < a.te && !grazed(q < a.qs + 30 || t < a.ts + 30, p.d()) && !grazed(q + 30 > a.qe || t + 30 > a.te, p.d2())
        })));
        if known { continue; }
        let (qi, tj) = (q as usize, (q + d) as usize);
        let (q0, t0) = (qi.saturating_sub(m), tj.saturating_sub(m));
        let (qs, ts) = (&v.codes[q0..(qi + m).min(v.codes.len())], &v.codes[t0..(tj + m).min(v.codes.len())]);
        let quick = crowd[qi >> 10] >= 8;
        let mut a = with_buf(|b| align_at(qs, ts, qi - q0, tj - t0, if quick { &fast } else { sc }, b, true));
        if quick && a.qe - a.qs > 350 { a = with_buf(|b| align_at(qs, ts, qi - q0, tj - t0, sc, b, true)); }
        if a.qe - a.qs < 30 || a.score < 220 { continue; }
        let stats = a.stats(qs, ts);
        let score = a.score - composition_bonus(&qs[a.qs..a.qe], &sc.bg, sc.unit);
        a.qs += q0; a.qe += q0; a.ts += t0; a.te += t0;
        if score < 180 || stats.identity() < o.min_ident as f64 { continue; }
        let p = Piece { a, score };
        let id = out.len() as u32;
        let (d1, d2) = (p.d().min(p.d2()), p.d().max(p.d2()));
        for x in (d1 >> 8)..=(d2 >> 8) { for y in p.a.qs as u32 >> 11..=(p.a.qe as u32) >> 11 { by.entry((x as u32, y)).or_default().push(id); } }
        out.push(p);
    }
    out.sort_by_key(|p| (p.a.qs, p.a.ts, p.a.qe));
    out
}

/// Rates of the signals in this genome's own sequence, and the log-odds that follow.
struct Null { di: [f64; 16], pbs: [f64; 4], ppt: [f64; 4], bg: [f64; 4], same: f64 }

fn pack(s: &[u8]) -> Option<u32> { let mut x = 0; for &c in s { if c > 3 { return None; } x = x << 2 | c as u32; } Some(x) }
fn pbs_kmers() -> Vec<u32> { PBS.iter().map(|p| pack(&encode(p.1)).unwrap()).collect() }
/// Fewest mismatches of a 12-mer to any primer site, and which.
fn pbs_at(s: &[u8], ks: &[u32]) -> (u8, u8) {
    let Some(x) = pack(s) else { return (12, 0) };
    ks.iter().enumerate().map(|(i, k)| { let y = x ^ k; (((y | y >> 1) & 0x555555).count_ones() as u8, i as u8) }).min().unwrap_or((12, 0))
}
/// Best primer binding site at the start of an interior: mismatches, offset, and index of the site.
pub fn primer(inner: &[u8]) -> Option<(u8, usize, u8)> {
    let ks = pbs_kmers();
    (0..=PBS_OFF).filter(|&o| o + 12 <= inner.len()).map(|o| { let (m, i) = pbs_at(&inner[o..o + 12], &ks); (m, o, i) }).min()
}
/// Amino acid of the tRNA behind a primer binding site.
pub fn trna(i: u8) -> &'static str { PBS[i as usize].0.trim_start_matches('i') }
/// Most purines in any 10 of the 15 bases before the end of `s`.
fn purines(s: &[u8]) -> usize {
    let r = s.iter().rev().take(15).fold(0u32, |x, &c| x << 1 | (c == 0 || c == 2) as u32);
    (0..6).map(|i| (r >> i & 0x3ff).count_ones() as usize).max().unwrap_or(0)
}
fn ppt_class(n: usize) -> usize { match n { 10 => 0, 9 => 1, 8 => 2, _ => 3 } }

impl Null {
    fn measure(g: &Genome, bg: [f64; 4], ks: &[u32]) -> Null {
        let n = g.span();
        let step = (n / 60_000).max(7);
        let mut o = Null { di: [1.0; 16], pbs: [0.05, 0.05, 0.2, 5.0], ppt: [1.0, 2.0, 5.0, 20.0], bg, same: bg.iter().map(|x| x * x).sum() };
        let (mut np, mut nq, mut nt) = (5.3, 28.0, 16.0);
        for i in (0..n.saturating_sub(40)).step_by(step) {
            let w = &g.codes[i..i + PBS_OFF + 12];
            if w.iter().any(|&c| c > 3) { continue; }
            let m = (0..PBS_OFF).map(|x| pbs_at(&w[x..x + 12], ks).0).min().unwrap();
            o.pbs[m.min(3) as usize] += 1.0; np += 1.0;
            o.ppt[ppt_class(purines(&w[..15]))] += 1.0; nq += 1.0;
            o.di[(w[0] << 2 | w[1]) as usize] += 1.0; nt += 1.0;
        }
        for x in &mut o.pbs { *x /= np; }
        for x in &mut o.ppt { *x /= nq; }
        for x in &mut o.di { *x /= nt; }
        o
    }
    /// Log-odds of a primer site with `m` (3 = more than 2) mismatches in an element whose LTRs differ by `k`.
    fn pbs_bits(&self, k: f64) -> [f32; 4] {
        let fresh = [0.62, 0.20, 0.05];
        let q = (1.0 - k / 2.0).powi(12);
        let (p1, p2) = (12.0 * k / 2.0 * (1.0 - k / 2.0).powi(11), 66.0 * (k / 2.0).powi(2) * (1.0 - k / 2.0).powi(10));
        let p = [fresh[0] * q, fresh[0] * p1 + fresh[1] * q, fresh[0] * p2 + fresh[1] * p1 + fresh[2] * q];
        let rest = 1.0 - p.iter().sum::<f64>();
        std::array::from_fn(|i| bits(if i < 3 { p[i] } else { rest }, self.pbs[i]))
    }
    fn ppt_bits(&self) -> [f32; 4] { let p = [0.375, 0.32, 0.16, 0.145]; std::array::from_fn(|i| bits(p[i], self.ppt[i])) }
    /// Log-odds of every combination of first and last two bases, for repeats differing by `k`.
    fn motif_bits(&self) -> [[f32; 16]; 16] {
        let code = |a: u8, b: u8| ((ENC[a as usize] << 2) | ENC[b as usize]) as usize;
        let mut p = [[0.012 / 256.0; 16]; 16];
        // one unusual base is commoner than two
        for i in 0..4 { for j in 0..16 { if j >> 2 == i || j & 3 == i { p[code(b'T', b'G')][j] += 0.0005; p[j][code(b'C', b'A')] += 0.0005; } } }
        for (m, x) in [(b"TGCA", 0.90), (b"TGTA", 0.025), (b"TACA", 0.012), (b"TGGA", 0.01), (b"TGCT", 0.01), (b"TGTT", 0.006), (b"AACA", 0.004), (b"TCCA", 0.003), (b"TATA", 0.003)] {
            p[code(m[0], m[1])][code(m[2], m[3])] = x;
        }
        std::array::from_fn(|i| std::array::from_fn(|j| bits(p[i][j], self.di[i] * self.di[j]).clamp(-6.0, 8.0)))
    }
    fn tsd_rates(&self, k: f64) -> TsdRates {
        let keep = (1.0 - k).max(0.3);
        TsdRates {
            full: [(5, bits(0.80 * keep.powi(5), 1.0)), (4, bits(0.06 * keep.powi(4), 1.0)), (6, bits(0.04 * keep.powi(6), 1.0))],
            near: bits(4.0 * (1.0 - keep) * keep.powi(4) + 0.02, 5.0 * (1.0 - self.same)),
            none: bits(1.08 - 0.9 * keep.powi(5) - 4.0 * (1.0 - keep) * keep.powi(4), 1.0).max(-3.5),
            base: std::array::from_fn(|i| if i < 4 { bits(1.0, self.bg[i]) } else { 0.0 }),
        }
    }
}

/// Log-odds terms for target site duplications: by length, with one mismatch, or absent; and the
/// information in each matching base.
struct TsdRates { full: [(i64, f32); 3], near: f32, none: f32, base: [f32; 5] }

impl TsdRates {
    /// Target site duplication just left of `s` and right of `e`: (length, log-odds).
    fn at(&self, v: &View, s: i64, e: i64) -> (u8, f32) {
        for (n, b) in self.full {
            let mut p = b;
            if (0..n).all(|i| { let (x, y) = (v.base(s - n + i), v.base(e + i)); p += self.base[x as usize]; x < 4 && x == y }) { return (n as u8, p); }
        }
        let (mut p, mut miss) = (self.near, 0);
        for i in 0..5 { let (x, y) = (v.base(s - 5 + i), v.base(e + i)); if x < 4 && x == y { p += self.base[x as usize]; } else { miss += 1; } }
        if miss == 1 { (0, p.min(3.0)) } else { (0, self.none) }
    }
}
fn bits(p: f64, q: f64) -> f32 { (p.max(1e-4) / q.max(1e-6)).log2() as f32 }

/// One end of a repeat pair: aligned position pairs ordered from outside to inside.
struct Edge { pairs: Vec<Pair>, pos: [f32; MOVES], leak: [f32; MOVES], ctx: [f32; MOVES] }
/// two aligned positions, and the length of the gap separating them from the pair before
type Pair = (i64, i64, u32);

/// Aligned pairs from one end of an alignment inwards, starting `skip` pairs inside it.
fn walk(a: &Aln, left: bool, skip: usize, n: usize) -> Vec<Pair> {
    let mut o = Vec::with_capacity(n.min(INNER));
    let (mut i, mut j) = if left { (a.qs as i64, a.ts as i64) } else { (a.qe as i64 - 1, a.te as i64 - 1) };
    let s = if left { 1 } else { -1 };
    let (mut k, mut gap) = (0, 0);
    let mut step = |&(op, l): &(Op, u32)| -> bool {
        match op {
            Op::M => for _ in 0..l { if k >= skip { o.push((i, j, gap)); if o.len() >= n { return true; } } gap = 0; k += 1; i += s; j += s; },
            Op::I => { i += s * l as i64; gap += l; }
            Op::D => { j += s * l as i64; gap += l; }
        }
        false
    };
    if left { let _ = a.ops.iter().any(&mut step); } else { let _ = a.ops.iter().rev().any(&mut step); }
    o
}

/// `OUT` pairs continuing the diagonal outwards, then those inside.
fn with_outside(inside: Vec<Pair>, left: bool) -> Vec<Pair> {
    let Some(&(i, j, _)) = inside.first() else { return vec![] };
    let s = if left { 1 } else { -1 };
    (1..=OUT as i64).rev().map(|k| (i - s * k, j - s * k, 0)).chain(inside).collect()
}

/// Aligned pairs by which an alignment overshoots the end of a repeat: weak similarity of the flanks
/// can carry it hundreds of bases further. The end is where the evidence for homology as close as
/// that of the best quarter of the alignment begins to rise for good.
fn overshoot(v: &View, a: &Aln, left: bool, nl: &Null) -> usize {
    let p = walk(a, left, 0, usize::MAX);
    let same = |p: &Pair| { let (x, y) = (v.base(p.0), v.base(p.1)); x < 4 && x == y };
    let m = p.chunks((p.len() / 4).max(1)).take(4).map(|c| c.iter().filter(|p| same(p)).count() as f64 / c.len() as f64).fold(0.0, f64::max).clamp(0.62, 0.97);
    let (hit, miss) = (bits(m, nl.same), bits(1.0 - m, 1.0 - nl.same));
    let (mut c, mut low, mut at) = (0f32, 0f32, 0);
    for (k, p) in p.iter().enumerate() {
        c += if same(p) { hit } else { miss } - gap_bits(p.2);
        if c < low { low = c; at = k + 1; }
    }
    at
}
fn gap_bits(gap: u32) -> f32 { if gap > 0 { (3.5 + gap as f32 * 0.8).min(9.0) } else { 0.0 } }

/// Matches and mismatches of alignments between two positions of the first repeat copy.
fn between<'a>(v: &View, al: impl Iterator<Item = &'a Aln>, lo: i64, hi: i64) -> Stats {
    let mut s = Stats::default();
    for a in al { for (i, j, _) in walk(a, true, 0, usize::MAX) {
        let (x, y) = (v.base(i), v.base(j));
        if i < lo || i >= hi || x > 3 || y > 3 { continue; }
        if x == y { s.matches += 1; } else if x.abs_diff(y) == 2 { s.ts += 1; } else { s.tv += 1; }
    } }
    s
}

impl Edge {
    /// The edge is looked for around the pair `skip` steps inside the alignment.
    fn new(v: &View, a: &Aln, left: bool, skip: usize, ident: f64, nl: &Null) -> Option<Edge> {
        let pairs = with_outside(walk(a, left, skip, INNER), left);
        if pairs.len() < OUT + 35 { return None; }
        let m = ident.clamp(0.62, 0.97);
        let (hit, miss) = (bits(m, nl.same), bits(1.0 - m, 1.0 - nl.same));
        let expect = (nl.same as f32 * hit + (1.0 - nl.same as f32) * miss).abs();
        let inside = m as f32 * hit + (1.0 - m as f32) * miss;
        let mut cum = vec![0f32; pairs.len() + 1];
        let mut known = vec![0u32; pairs.len() + 1];
        for (c, &(i, j, gap)) in pairs.iter().enumerate() {
            let (x, y) = (v.base(i), v.base(j));
            let ok = x < 4 && y < 4;
            cum[c + 1] = cum[c] + if !ok { 0.0 } else if x == y { hit } else { miss } - gap_bits(gap);
            known[c + 1] = known[c] + ok as u32;
        }
        let mut e = Edge { pairs, pos: [-99.0; MOVES], leak: [0.0; MOVES], ctx: [0.0; MOVES] };
        let most = MOVES.min(e.pairs.len() - 30 + BACK - OUT);
        let low = (0..most).map(|k| cum[OUT - BACK + k]).fold(f32::MAX, f32::min);
        for k in 0..most {
            let x = OUT - BACK + k;
            e.pos[k] = low - cum[x];
            // both relative to what unrelated and homologous sequence are expected to give
            let nk = known[x] - known[x - FLANK];
            e.leak[k] = cum[x - FLANK] - cum[x];
            let r_out = if nk < 25 { 0.6 } else { e.leak[k] / (expect * nk as f32) };
            let y = (x + 40).min(e.pairs.len());
            let r_in = (cum[y] - cum[x]) / (inside * (y - x) as f32);
            e.ctx[k] = (8.0 * (r_out - 0.75)).clamp(-9.0, 2.0) + (4.0 * (r_in - 0.7)).clamp(-4.0, 1.0);
        }
        Some(e)
    }
    fn p(&self, k: usize) -> (i64, i64) { let p = self.pairs[(OUT - BACK + k).min(self.pairs.len() - 1)]; (p.0, p.1) }
}

/// Outcome of fitting both ends jointly.
#[derive(Clone, Copy, Default)]
#[derive(Debug)]
struct Fit { score: f32, x: usize, y: usize, rev: bool, tsd: u8, pbs: (u8, u8), ppt: f32, lead: f32 }

/// Bits for 0..=4 further bases of terminal inverted repeat beyond the first two.
const TIR_BITS: [f32; 5] = [-2.6, 0.3, 1.4, 2.2, 3.4];

/// What to look for at the ends, with its log-odds in this genome.
struct Signals<'a> { size: f64, nl: &'a Null, ks: &'a [u32], ppt: [f32; 4], motif: [[f32; 16]; 16] }

impl Signals<'_> {
    /// Choose the edge positions that maximise the summed evidence on either strand.
    fn fit(&self, v: &View, l: &Edge, r: &Edge, k: f64) -> Fit {
        let (pb, tr) = (self.nl.pbs_bits(k), self.nl.tsd_rates(k));
        // terminal bases of the two copies may differ after mutation; either may testify
        let di = |a: (i64, i64), off: i64| -> [u8; 2] { [a.0, a.1].map(|p| { let (x, y) = (v.base(p + off), v.base(p + off + 1)); if x < 4 && y < 4 { x << 2 | y } else { 16 } }) };
        // primer site and purine tract next to an internal edge, for either strand; edge positions
        // overlap in what they look at, so primer matches are computed once per position
        let read = |s: i64, n: usize, rc: bool| -> [u8; 16] { let mut b = [N; 16]; for i in 0..n { b[i] = if rc { comp(v.base(s + (n - 1 - i) as i64)) } else { v.base(s + i as i64) }; } b };
        let scan = |lo: i64, hi: i64, up: bool| -> Vec<(u8, u8)> { (lo..hi).map(|p| pbs_at(&read(if up { p } else { p - 12 }, 12, !up)[..12], self.ks)).collect() };
        let off = PBS_OFF as i64;
        let (l0, l1) = (l.p(0).1.min(l.p(MOVES - 1).1) - off, l.p(0).1.max(l.p(MOVES - 1).1) + 1);
        let (r0, r1) = (r.p(0).0.min(r.p(MOVES - 1).0) + 1, r.p(0).0.max(r.p(MOVES - 1).0) + 2 + off);
        let (pl, pr) = (scan(l0, l1, false), scan(r0, r1, true));
        let near = |inner: i64, up: bool| -> (f32, (u8, u8), f32) {
            let p = if up { let i = (inner - r0) as usize; pr[i..i + PBS_OFF].iter().min() } else { let i = (inner - l0) as usize; pl[i + 1 - PBS_OFF..=i].iter().min() };
            let p = *p.unwrap();
            let t = read(if up { inner } else { inner - 15 }, 15, up);
            (pb[p.0.min(3) as usize], p, self.ppt[ppt_class(purines(&t[..15]))])
        };
        let ls: Vec<_> = (0..MOVES).map(|x| { let a = l.p(x); (di(a, 0), near(a.1, false), l.pos[x] + l.ctx[x]) }).collect();
        let rs: Vec<_> = (0..MOVES).map(|y| { let a = r.p(y); (di(a, -1), near(a.0 + 1, true), r.pos[y] + r.ctx[y]) }).collect();
        let mut best = Fit { score: f32::MIN, ..Default::default() };
        // most promising positions first, so that the search can stop when no pair can do better:
        // a pair's motif scores at most the mean of what its two halves could reach
        let m5: [f32; 17] = std::array::from_fn(|i| if i < 16 { self.motif[i].iter().fold(-6f32, |a, &b| a.max(b)) } else { -6.0 });
        let m3: [f32; 17] = std::array::from_fn(|j| if j < 16 { (0..16).fold(-6f32, |a, i| a.max(self.motif[i][j])) } else { -6.0 });
        let order = |v: &Vec<([u8; 2], (f32, (u8, u8), f32), f32)>, m: &[f32; 17]| {
            let mut o: Vec<(f32, usize)> = v.iter().enumerate().map(|(i, a)| (a.2 + a.1 .0.max(a.1 .2) + 0.5 * m[a.0[0] as usize].max(m[a.0[1] as usize]), i)).filter(|a| a.0 > -60.0).collect();
            o.sort_by(|a, b| b.0.total_cmp(&a.0).then(a.1.cmp(&b.1)));
            o
        };
        let (ox, oy) = (order(&ls, &m5), order(&rs, &m3));
        let slack = TIR_BITS[4] + tr.full[0].1 + 5.0 * tr.base.iter().fold(0f32, |a, &b| a.max(b));
        let Some(&(top, _)) = oy.first() else { return best };
        for &(px, x) in &ox {
            if px + top + slack < best.score { break; }
            let a = l.p(x);
            for &(py, y) in &oy {
                if px + py + slack < best.score { break; }
                let b = r.p(y);
                let fwd = rs[y].1 .0 + ls[x].1 .2;
                let bwd = ls[x].1 .0 + rs[y].1 .2;
                let s0 = ls[x].2 + rs[y].2 + fwd.max(bwd) - 1.0;
                let (p, q) = (ls[x].0, rs[y].0);
                let mut mo = -6f32;
                for i in 0..2 { for j in 0..2 { if p[i] < 16 && q[j] < 16 { mo = mo.max(self.motif[p[i] as usize][q[j] as usize] - (p[0] != p[1]) as u8 as f32 - (q[0] != q[1]) as u8 as f32); } } }
                // the terminal inverted repeat usually goes beyond the first two bases
                let t = (2..6).take_while(|&i| { let (p, q) = (v.base(a.0 + i), v.base(b.0 - i)); p < 4 && p == comp(q) }).count();
                let (tl, ts) = tr.at(v, a.0, b.1 + 1);
                let s = s0 + mo + TIR_BITS[t] + ts;
                if s > best.score {
                    let rev = bwd > fwd;
                    let (h, u) = if rev { (ls[x].1, rs[y].1 .2) } else { (rs[y].1, ls[x].1 .2) };
                    best = Fit { score: s, x, y, rev, tsd: tl, pbs: h.1, ppt: u, lead: (fwd - bwd).abs() };
                }
            }
        }
        best
    }
}

/// How much likelier a retrotransposon is than an arbitrary pair at this spacing, in bits.
fn spacing(inner: u32) -> f32 {
    match inner { 0..=99 => -3.0, 100..=1499 => 0.0, 1500..=11_999 => 1.7, 12_000..=16_999 => 0.0, 17_000..=22_999 => -3.0, _ => -5.0 }
}

struct Cand { el: LtrElement, /* evidence without support */ base: f32 }

/// Scores of displaced (false) ends as (score, weight, length class), and how many hypotheses of
/// each class were tested: not all of them can be displaced.
#[derive(Default)]
struct Decoys { scores: Vec<(f32, f32, usize)>, tested: [f64; 4] }

/// Candidates of one view and the scores of displaced ends.
fn scan(v: &View, sc: &Scoring, o: &LtrOpts, md: &Signals, seed: u64) -> (Vec<Cand>, Decoys) {
    let ps = pieces(v, sc, o);
    let mut rng = Rng(seed);
    let room_bits = (md.size as f32).log2();
    let (mut out, mut null) = (vec![], Decoys::default());
    // where short repeats crowd, look at fewer combinations and fewer false ends (with more weight)
    let dense = ps.len() > v.codes.len() / 400;
    let decoys = if dense { 1 } else { 4 };
    let rare = if dense { 3 } else { 1 };
    // hypotheses: single pieces, and runs of pieces separated by an insertion or deletion in one copy
    let mut hyp: Vec<Vec<usize>> = (0..ps.len()).map(|i| vec![i]).collect();
    let longest = ps.iter().map(|p| p.a.qe - p.a.qs).max().unwrap_or(0);
    // a piece that homology continues from is probably not the whole repeat
    let (mut more_r, mut more_l) = (vec![false; ps.len()], vec![false; ps.len()]);
    let mut at = 0;
    while at < hyp.len() {
        let h = hyp[at].clone();
        at += 1;
        if h.len() >= if dense { 2 } else { 3 } { continue; }
        let a = &ps[*h.last().unwrap()].a;
        // tandem repeats inside a repeat let neighbouring pieces overlap
        let from = ps.partition_point(|p| p.a.qs + 600 < a.qe);
        let mut next: Vec<(i64, usize)> = ps[from..].iter().enumerate().take_while(|(_, p)| p.a.qs < a.qe + 2500).filter_map(|(i, p)| {
            let (gq, gt) = (p.a.qs as i64 - a.qe as i64, p.a.ts as i64 - a.te as i64);
            (gt > -600 && gt < 2500 && gq.min(gt) < 150 && p.a.qs > a.qs && p.a.qe > a.qe + 30 && p.a.te > a.te + 30 && p.a.qe < ps[h[0]].a.ts).then_some((gq.abs().max(gt.abs()), from + i))
        }).collect();
        next.sort_unstable();
        for (_, i) in next.into_iter().take(if dense || h.len() > 1 { 1 } else { 2 }) { more_r[*h.last().unwrap()] = true; more_l[i] = true; let mut x = h.clone(); x.push(i); hyp.push(x); }
    }
    for h in hyp {
        let (f, z) = (&ps[h[0]], &ps[*h.last().unwrap()]);
        let (s5, mut e5, s3, e3) = (f.a.qs, z.a.qe, f.a.ts, z.a.te);
        let mut right_a = None;
        if e5 > s3 {
            // three or more LTRs in a row align to themselves shifted by one unit
            let l = e5 - s3;
            if h.len() > 1 || l < o.min_ltr as usize || s3 - s5 < l + o.min_inner as usize || f.a.ops.len() > 60 { continue; }
            // the first LTR ends where the second copy of it does
            let mut c = f.a.clone();
            trim(&mut c, s5 + l);
            e5 = c.qe; right_a = Some(c);
        }
        let (n5, n3) = (e5 - s5, right_a.as_ref().map_or(e3, |c| c.te) - s3);
        if n5.min(n3) + 10 < o.min_ltr as usize || n5.max(n3) > o.max_ltr as usize || s3 < e5 + o.min_inner as usize || e3 - s5 > o.max_len as usize { continue; }
        // when tiled, neighbours find the same pairs; near-owned starts are kept and deduplicated later
        if (s5 as u32) + 100 < v.own.0 || s5 as u32 >= v.own.1 + 100 { continue; }
        if v.cut && !v.segs[1..].iter().any(|s| (s5 as u32) < s.0 && s.0 < e3 as u32) { continue; }
        let r_aln = right_a.as_ref().unwrap_or(&z.a);
        let (skip_l, skip_r) = (overshoot(v, &f.a, true, md.nl), overshoot(v, r_aln, false, md.nl));
        let inside = |a: &Aln, left: bool, k: usize| walk(a, left, k, 1).first().map(|p| p.0);
        let pieces_of = || h.iter().map(|&i| if right_a.is_some() { r_aln } else { &ps[i].a });
        let mut st = match (inside(&f.a, true, skip_l), inside(r_aln, false, skip_r)) { (Some(a), Some(b)) => between(v, pieces_of(), a, b + 1), _ => Stats::default() };
        // where little would be left, the similarity is no closer anywhere: take it as it is
        if st.aligned() < 30 { st = between(v, pieces_of(), 0, i64::MAX); }
        let (ident, kim) = (st.identity(), st.kimura());
        let score: i32 = h.iter().map(|&i| ps[i].score).sum();
        let soft = |s: usize, e: usize| v.soft[s..e].iter().filter(|&&b| b).count() as f64 / (e - s) as f64;
        let tandem = soft(s5, e5).max(soft(s3, if right_a.is_some() { s3 + n3 } else { e3 }));
        if tandem > 0.95 { continue; }
        // where an alignment seems to begin long before the repeat does, consider that place as well
        let edges = |a: &Aln, left: bool, skip: usize| -> Vec<(usize, Edge)> {
            [0, skip.saturating_sub(30)].into_iter().take(if skip > FWD - 15 { 2 } else { 1 }).filter_map(|k| Some((k, Edge::new(v, a, left, k, ident, md.nl)?))).collect()
        };
        let (els, ers) = (edges(&f.a, true, skip_l), edges(r_aln, false, skip_r));
        let mut best: Option<(Fit, usize, usize)> = None;
        for (i, l) in els.iter().enumerate() { for (j, r) in ers.iter().enumerate() {
            let x = md.fit(v, &l.1, &r.1, kim);
            if best.is_none_or(|b| x.score > b.0.score) { best = Some((x, i, j)); }
        } }
        let Some((fit, i, j)) = best else { continue };
        let ((kl, l), (kr, r)) = (&els[i], &ers[j]);
        let mut fixed = -5.0 + spacing((s3 - e5) as u32) - h.windows(2).map(|w| 1.5 + (ps[w[0]].d2() - ps[w[1]].d()).abs().min(1500) as f32 / 300.0).sum::<f32>()
            - (if n5.max(n3) > 4000 { 2.5 } else { 0.0 }) - (if n5.min(n3) > s3 - e5 && n5 > 1000 { 1.5 } else { 0.0 })
            // short or weak repeats arise by chance somewhere in the search space
            + (sc.bits(score) as f32 - room_bits - ((s3 - s5) as f32).log2()).clamp(-12.0, 0.0) - ((0.75 - ident as f32) * 20.0).max(0.0);
        // homology that resumes beyond an edge on the same diagonal: duplicated genes or segments
        let reach = 4000 + longest;
        let lo = ps.partition_point(|p| p.a.qs + reach < s5);
        let (mut left, mut right) = (false, false);
        for (i, p) in ps[lo..].iter().enumerate().take_while(|(_, p)| p.a.qs < e5 + 4000) {
            if h.contains(&(lo + i)) { continue; }
            if p.a.qe <= s5 + 20 && p.a.ts + 20 >= e5 && p.a.te <= s3 + 20 && s5 - p.a.qe.min(s5) < 4000 { let g = s5.saturating_sub(p.a.qe) as i64; left |= (p.d2() - f.d()).abs() <= 30 + g / 5; }
            if p.a.qs + 20 >= e5 && p.a.qe <= s3 + 20 && p.a.ts + 20 >= e3 { let g = p.a.qs.saturating_sub(e5) as i64; right |= (p.d() - z.d2()).abs() <= 30 + g / 5; }
        }
        // a target site duplication right at the ends says that they are ends nevertheless, as when
        // an element sits in another of its family
        let goes_on = 5.0 * (left as u8 + right as u8) as f32 + 3.0 * (more_l[h[0]] as u8 + more_r[*h.last().unwrap()] as u8) as f32;
        let total = |f: &Fit| f.score - goes_on * if f.tsd > 0 { 0.4 } else { 1.0 };
        // LTRs may hold tandem repeats, but tandem repeats also look like LTRs
        fixed -= ((tandem as f32 - 0.6) * 20.0).max(0.0);
        let (a, b) = (l.p(fit.x), r.p(fit.y));
        let (c5, d5, c3) = (a.0, b.0 + 1, a.1);
        let last = if right_a.is_some() { e3 as i64 + (b.1 + 1 - r_aln.te as i64) } else { b.1 + 1 };
        if c5 < 0 || d5 - c5 < o.min_ltr as i64 || b.1 + 1 - c3 < o.min_ltr as i64 || c3 - d5 < o.min_inner as i64 || last as usize > v.codes.len() { continue; }
        let mut base = fixed + total(&fit) - alone(v, (c5, d5), (c3, b.1 + 1), &fit);
        if v.codes[c5 as usize..d5 as usize].iter().chain(&v.codes[c3 as usize..last as usize]).filter(|&&c| c > 3).count() > 10 { base -= 10.0; }
        null.tested[class(n5 as u32)] += 1.0;
        // the same optimisation at false ends: bases from inside the repeat, homology profile kept
        let room = n5.min(n3).saturating_sub(60) / 2;
        if room >= 60 && !v.cut && (!dense || h.len() == 1) && rng.below(rare) == 0 {
            for _ in 0..decoys {
                let (sl, sr) = (40 + rng.below(room.min(400) - 40), 40 + rng.below(room.min(400) - 40));
                let mv = |e: &Edge, a: &Aln, left: bool, by: usize| Edge { pairs: with_outside(walk(a, left, by, INNER), left), pos: e.pos, leak: e.leak, ctx: e.ctx };
                let (dl, dr) = (mv(l, &f.a, true, kl + sl), mv(r, r_aln, false, kr + sr));
                if dl.pairs.len() < OUT + 40 || dr.pairs.len() < OUT + 40 { continue; }
                null.scores.push((fixed + total(&md.fit(v, &dl, &dr, kim)), rare as f32 / decoys as f32, class(n5 as u32)));
            }
        }
        // even full support could not save it
        if base < o.min_score - 8.0 { continue; }
        let m = |p: i64| v.base(p);
        let (ll, rl) = (l.leak[fit.x], r.leak[fit.y]);
        let st = between(v, pieces_of(), c5, d5);
        let (ident, kim) = (st.identity(), st.kimura());
        out.push(Cand {
            el: LtrElement {
                iv: v.iv(c5 as u32, last as u32), ltr5: v.iv(c5 as u32, d5 as u32), ltr3: if right_a.is_some() { v.iv((last - (d5 - c5)).max(c3) as u32, last as u32) } else { v.iv(c3 as u32, last as u32) },
                rev: (fit.lead >= 2.0).then_some(fit.rev), ident: ident as f32, kimura: kim as f32, tsd: fit.tsd,
                motif: [m(c5), m(c5 + 1), m(d5 - 2), m(d5 - 1)],
                pbs: (fit.pbs.0 <= 2).then(|| (PBS[fit.pbs.1 as usize].0, fit.pbs.0)), ppt: fit.ppt,
                edges: [ll, rl, ll, rl], score: base, support: 0, nested: vec![], accepted: false,
            },
            base,
        });
    }
    (out, null)
}

/// Cut an alignment off at query position `q`.
fn trim(a: &mut Aln, q: usize) {
    let (mut i, mut j) = (a.qs, a.ts);
    let mut ops = vec![];
    for &(op, n) in &a.ops {
        if i >= q { break; }
        let n = n as usize;
        match op {
            Op::M => { let k = n.min(q - i); i += k; j += k; ops.push((op, k as u32)); }
            Op::I => { let k = n.min(q - i); i += k; ops.push((op, k as u32)); }
            Op::D => { j += n; ops.push((op, n as u32)); }
        }
    }
    a.qe = i; a.te = j; a.ops = ops;
}

/// Penalty for repeats that look like separate insertions: each has its own target site
/// duplication (two solo LTRs, two transposons), or long terminal inverted repeats of its own.
fn alone(v: &View, a: (i64, i64), b: (i64, i64), fit: &Fit) -> f32 {
    // evidence that only a complete element can have overrules this
    let w = if fit.tsd > 0 { 0.0 } else if fit.pbs.0 <= 1 { 0.5 } else { 1.0 };
    let own = |r: (i64, i64)| [5i64, 8, 9, 10].iter().any(|&n| {
        let w: Vec<u8> = (0..n).map(|i| v.base(r.0 - n + i)).collect();
        (0..n).all(|i| w[i as usize] < 4 && w[i as usize] == v.base(r.1 + i)) && tri_entropy(&w) > 1.0
    });
    let n = own(a) as u8 + own(b) as u8;
    let mut p = [0.0, 5.0, 13.0][n as usize];
    let tir = |r: (i64, i64)| (0..16).filter(|&i| { let (x, y) = (v.base(r.0 + i), v.base(r.1 - 1 - i)); x < 4 && x == comp(y) }).count();
    let t = tir(a).max(tir(b));
    if t >= 12 { p += 7.0; } else if t >= 11 { p += 3.0; }
    p * w
}

/// Flanking sequence of both ends of an element, read as if it were on the forward strand. Either
/// LTR may have lost or gained bases near an end, so both are kept.
struct Tags { ltr_s: [Vec<u8>; 2], ltr_e: [Vec<u8>; 2], in_s: Vec<u8>, in_e: Vec<u8>, out_l: Vec<u8>, out_r: Vec<u8> }
const TAG: u32 = 40;

fn tags(g: &Genome, e: &LtrElement, rev: bool) -> Tags {
    let b = g.bounds(e.iv.s);
    let r = |s: u32, up: bool| -> Vec<u8> { // towards higher coordinates, or lower
        (0..TAG).map(|i| { let p = if up { s as i64 + i as i64 } else { s as i64 - 1 - i as i64 }; let c = if p >= b.s as i64 && p < b.e as i64 { g.codes[p as usize] } else { N }; if rev { comp(c) } else { c } }).collect()
    };
    // every tag starts at the edge and is read away from it
    let (a, z) = (e.ltr5, e.ltr3);
    let t = [r(a.s, true), r(a.e, false), r(a.e, true), r(z.s, false), r(a.s, false), r(z.e, true), r(z.s, true), r(z.e, false)];
    let [ls, le, is, ie, ol, or, ls3, le3] = t;
    if rev { Tags { ltr_s: [le3, le], ltr_e: [ls3, ls], in_s: ie, in_e: is, out_l: or, out_r: ol } } else { Tags { ltr_s: [ls, ls3], ltr_e: [le, le3], in_s: is, in_e: ie, out_l: ol, out_r: or } }
}

/// Homologous from the edge on: best prefix alignment (match 1, mismatch -1, gap -2) within three
/// diagonals of the edge. Unrelated sequence reaches 11 about once in 100,000 comparisons.
fn alike(a: &[u8], b: &[u8]) -> bool {
    const R: usize = 3;
    let mut h = [-50i32; 2 * R + 3]; // h[k + 1]: diagonal k - R
    for k in 0..=2 * R { h[k + 1] = -(k.abs_diff(R).saturating_sub(1) as i32); } // the edge itself may be off by one or two
    for i in 0..a.len() {
        for k in 0..=2 * R {
            let j = i as i64 + k as i64 - R as i64;
            let d = if j < 0 || j >= b.len() as i64 { -50 } else { h[k + 1] + if a[i] < 4 && a[i] == b[j as usize] { 1 } else { -1 } };
            // h[k] is already this row (base of b skipped), h[k + 2] the row before (base of a skipped)
            h[k + 1] = d.max(h[k] - 2).max(h[k + 2] - 2);
            if h[k + 1] >= 11 { return true; }
        }
    }
    false
}

/// Compare candidates with each other: copies agreeing at the edges and inside but not outside
/// support them; agreement outside as well means the pair lies within something larger.
fn support(g: &Genome, c: &mut [Cand]) {
    const K: usize = 9;
    let tg: Vec<[Tags; 2]> = c.par_iter().map(|x| [tags(g, &x.el, false), tags(g, &x.el, true)]).collect();
    let mut ix: Vec<(u64, u32)> = tg.par_iter().enumerate().flat_map_iter(|(i, t)| {
        let mut v = vec![];
        for (r, t) in t.iter().enumerate() {
            for (side, s) in t.ltr_s.iter().map(|s| (0, s)).chain(t.ltr_e.iter().map(|s| (1, s))) {
                for_kmers(s, 0..TAG as usize + 1 - K, K, |p, x| v.push(((x as u64) << 8 | (p as u64) << 1 | side as u64, (i as u32) << 1 | r as u32)));
            }
        }
        v
    }).collect();
    ix.par_sort_unstable();
    let ivs: Vec<Iv> = c.iter().map(|x| x.el.iv).collect();
    let res: Vec<(u32, u32, u32, u32)> = tg.par_iter().enumerate().map(|(i, t)| {
        let t = &t[0];
        let mut ids: Vec<u32> = vec![];
        for (side, s) in t.ltr_s.iter().map(|s| (0, s)).chain(t.ltr_e.iter().map(|s| (1, s))) {
            for_kmers(s, 0..TAG as usize + 1 - K, K, |p, x| {
                for p in p.saturating_sub(2)..=p + 2 {
                    let key = (x as u64) << 8 | (p as u64) << 1 | side as u64;
                    let a = ix.partition_point(|e| e.0 < key);
                    let n = ix[a..].partition_point(|e| e.0 == key);
                    // a spread sample of large families is enough
                    let st = n.div_ceil(24).max(1);
                    ids.extend(ix[a..a + n].iter().step_by(st).map(|e| e.1));
                }
            });
        }
        // those sharing most seeds are the likeliest relatives
        ids.sort_unstable();
        let mut votes: Vec<(u32, u32)> = vec![];
        for id in ids { match votes.last_mut() { Some(l) if l.1 == id => l.0 += 1, _ => votes.push((1, id)) } }
        votes.sort_unstable_by_key(|v| (std::cmp::Reverse(v.0), v.1));
        votes.truncate(64);
        let mut ids: Vec<u32> = votes.into_iter().map(|v| v.1).collect();
        ids.sort_unstable();
        let (mut ok, mut half, mut part, mut dup) = (0u32, 0u32, 0u32, 0u32);
        // overlapping candidates are one locus; the sample is in order of score, not position
        let mut counted: Vec<Iv> = vec![];
        for id in ids {
            let j = (id >> 1) as usize;
            if j == i || ivs[j].overlap(&ivs[i]) > 0 { continue; }
            let u = &tg[j][(id & 1) as usize];
            let any = |a: &[Vec<u8>; 2], b: &[Vec<u8>; 2]| a.iter().any(|a| b.iter().any(|b| alike(a, b)));
            if !any(&t.ltr_s, &u.ltr_s) || !any(&t.ltr_e, &u.ltr_e) { continue; }
            let inn = alike(&t.in_s, &u.in_s) as u8 + alike(&t.in_e, &u.in_e) as u8;
            if inn == 0 { continue; }
            match alike(&t.out_l, &u.out_l) as u8 + alike(&t.out_r, &u.out_r) as u8 {
                // with only one junction shared it may just be a repeat that the edge cuts through
                0 => if counted.iter().all(|c| c.overlap(&ivs[j]) == 0) { if inn == 2 { ok += 1 } else { half += 1 } counted.push(ivs[j]); },
                1 => part += 1,
                _ => dup += 1,
            }
            if ok >= 12 { break; }
        }
        (ok, half, part, dup)
    }).collect();
    for (x, (ok, half, part, dup)) in c.iter_mut().zip(res) {
        x.el.support = ok;
        let s = [0.0f32, 2.0, 4.0, 5.5, 7.0, 8.5, 10.0][(2 * ok + half.min(2)).min(6) as usize];
        let p = if part > ok + half { 6.0 } else if part * 2 > ok + half { 3.0 } else if dup >= 2 && ok + half == 0 { 5.0 } else { 0.0 };
        x.el.score = x.base + s - p;
    }
}

/// May two elements coexist: apart, or one within the interior or within one LTR of the other.
fn compatible(a: &LtrElement, b: &LtrElement) -> bool {
    if a.iv.overlap(&b.iv) == 0 { return true; }
    let within = |x: &LtrElement, y: &LtrElement| {
        let inn = |o: Iv| o.s <= x.iv.s && x.iv.e <= o.e;
        // strictly inside, so shared edges never count as nesting
        (x.iv.s > y.iv.s + 4 && x.iv.e + 4 < y.iv.e) && (inn(Iv::new(y.ltr5.e, y.ltr3.s)) || inn(Iv::new(y.ltr5.s + 5, y.ltr5.e)) || inn(Iv::new(y.ltr3.s, y.ltr3.e.saturating_sub(5))))
    };
    within(a, b) || within(b, a)
}

/// Find LTR elements. Accepted ones come with `accepted` set; the rest are plausible pairs that lack
/// evidence, for later stages that may know more (e.g. protein domains). Sorted by position.
pub fn find(g: &Genome, sc: &Scoring, mask: &Mask, o: &LtrOpts) -> Vec<LtrElement> {
    let sc = Scoring { xdrop: 200, ..Scoring::new(0.15, (sc.bg[1] + sc.bg[2]).clamp(0.2, 0.8)) };
    let ks = pbs_kmers();
    let nl = Null::measure(g, sc.bg, &ks);
    let md = Signals { size: g.total().max(1000) as f64, nl: &nl, ks: &ks, ppt: nl.ppt_bits(), motif: nl.motif_bits() };
    // tiles overlap so that every element lies completely in the tile owning its start
    let (tile, before, after) = (1u32 << 20, o.max_ltr + 500, o.max_len + 500);
    let mut tiles = vec![];
    for (&s, &l) in g.offs.iter().zip(&g.lens) {
        for a in (0..l).step_by(tile as usize) {
            let (b, c) = (a.saturating_sub(before), (a.saturating_add(tile).saturating_add(after)).min(l));
            tiles.push((Iv::new(s + b, s + c), (a - b, (a + tile).min(l) - b)));
        }
    }
    let res: Vec<(Vec<Cand>, Decoys)> = tiles.par_iter().with_max_len(1).map(|(iv, own)| scan(&View::new(g, mask, &[*iv], *own), &sc, o, &md, iv.s as u64)).collect();
    let mut null = Decoys::default();
    let mut cands: Vec<Cand> = vec![];
    for (c, n) in res { cands.extend(c); null.scores.extend(n.scores); for k in 0..4 { null.tested[k] += n.tested[k]; } }
    let mut acc: Vec<LtrElement> = vec![];
    let thr = thresholds(&cands, &null, o);
    let mut rest = settle(g, cands, &mut acc, thr, o);
    let mut fresh: Vec<Iv> = acc.iter().map(cut_iv).collect();
    for _ in 0..o.rounds {
        if fresh.is_empty() { break; }
        let cuts = merge(acc.iter().map(cut_iv).collect(), 0);
        let views: Vec<_> = around(g, &cuts, &merge(fresh, 0), o.max_len + 2000).iter().flat_map(|p| split(p, tile, before, after)).collect();
        let cands: Vec<Cand> = views.par_iter().with_max_len(1).flat_map_iter(|(p, own)| scan(&View::new(g, mask, p, *own), &sc, o, &md, 0).0).collect();
        let n = acc.len();
        let more = settle(g, cands, &mut acc, thr, o);
        fresh = acc[n..].iter().map(cut_iv).collect();
        rest.extend(more);
    }
    let taken: std::collections::HashSet<Iv> = acc.iter().map(|a| a.iv).collect();
    rest.retain(|r| !taken.contains(&r.iv));
    let mut all: Vec<LtrElement> = acc;
    all.sort_by_key(|e| (e.iv.s, std::cmp::Reverse(e.iv.e)));
    // record what lies inside: walk the intervals in order, keeping the open ones on a stack
    let cut: Vec<Iv> = all.iter().map(cut_iv).collect();
    let mut open: Vec<usize> = vec![];
    for i in 0..all.len() {
        while open.last().is_some_and(|&j| all[j].iv.e <= all[i].iv.s) { open.pop(); }
        if let Some(&j) = open.last() { all[j].nested.push(cut[i]); }
        open.push(i);
    }
    let mut last: Option<Iv> = None;
    rest.sort_by(|a, b| (a.iv.s, a.iv.e).cmp(&(b.iv.s, b.iv.e)).then(b.score.total_cmp(&a.score)));
    rest.retain(|r| { let k = last != Some(r.iv); last = Some(r.iv); k });
    all.extend(rest);
    all.sort_by_key(|e| (e.iv.s, std::cmp::Reverse(e.iv.e)));
    all
}

/// An element together with one copy of its target site duplication, as inserted.
fn cut_iv(e: &LtrElement) -> Iv { Iv::new(e.iv.s, e.iv.e + e.tsd as u32) }

/// Lengths dividing repeat pairs into classes with thresholds of their own: some are swamped by
/// pairs of short interspersed repeats, others hardly at all.
fn class(ltr: u32) -> usize { [220, 350, 800].partition_point(|&x| x <= ltr) }

/// Score at which displaced ends would make up at most the tolerated share of what is accepted.
fn thresholds(c: &[Cand], null: &Decoys, o: &LtrOpts) -> [f32; 4] {
    let made: [f64; 4] = std::array::from_fn(|k| null.scores.iter().filter(|x| x.2 == k).map(|x| x.1 as f64).sum());
    std::array::from_fn(|k| {
        // very short repeats cannot be displaced: where too few were, borrow from the next class
        let from = (k..4).find(|&j| made[j] >= 0.05 * null.tested[k]).unwrap_or(k);
        let scale = (null.tested[k] / made[from].max(1.0)).max(1.0).min(null.tested[k].max(1.0));
        let s: Vec<f32> = c.iter().filter(|x| class(x.el.ltr5.len()) == k).map(|x| x.base).collect();
        let mut t = o.min_score;
        while t < 40.0 {
            let fp = scale * null.scores.iter().filter(|x| x.2 == from && x.0 >= t).map(|x| x.1 as f64).sum::<f64>();
            if fp <= o.fdr * s.iter().filter(|&&x| x >= t).count() as f64 { break; }
            t += 0.5;
        }
        t
    })
}

/// Score candidates together, then accept the best that do not contradict each other.
/// Returns the undecided ones.
fn settle(g: &Genome, mut c: Vec<Cand>, acc: &mut Vec<LtrElement>, thrs: [f32; 4], o: &LtrOpts) -> Vec<LtrElement> {
    c.sort_by(|a, b| b.base.total_cmp(&a.base).then((a.el.iv, a.el.ltr5, a.el.ltr3).cmp(&(b.el.iv, b.el.ltr5, b.el.ltr3))));
    let mut seen = std::collections::HashSet::new();
    c.retain(|x| seen.insert((x.el.iv, x.el.ltr5.e, x.el.ltr3.s)));
    support(g, &mut c);
    c.sort_by(|a, b| b.el.score.total_cmp(&a.el.score).then((a.el.iv, a.el.ltr5, a.el.ltr3).cmp(&(b.el.iv, b.el.ltr5, b.el.ltr3))));
    // accepted elements by 32 kb bin, to look up neighbours
    let bins = |iv: Iv| iv.s >> 15..=iv.e >> 15;
    let mut near: HashMap<u32, Vec<u32>> = HashMap::new();
    for (i, e) in acc.iter().enumerate() { for b in bins(e.iv) { near.entry(b).or_default().push(i as u32); } }
    let mut rest = vec![];
    for mut x in c {
        let e = &x.el;
        let thr = thrs[class(e.ltr5.len())];
        // support alone does not make an LTR element: some structure must be there too
        let ok = x.base >= thr || (e.support >= 1 && e.score >= thr + 2.0 && x.base >= thr - 8.0);
        if e.score < thr - 10.0 { continue; }
        if !bins(e.iv).all(|b| near.get(&b).is_none_or(|l| l.iter().all(|&i| compatible(&acc[i as usize], e)))) { continue; }
        if ok && e.score >= o.min_score {
            x.el.accepted = true;
            for b in bins(x.el.iv) { near.entry(b).or_default().push(acc.len() as u32); }
            acc.push(x.el);
        } else { rest.push(x.el); }
    }
    rest.retain(|e| bins(e.iv).all(|b| near.get(&b).is_none_or(|l| l.iter().all(|&i| compatible(&acc[i as usize], e)))));
    rest
}

/// Sequence remaining around fresh cuts, `reach` bases to each side, as lists of genomic parts.
fn around(g: &Genome, cuts: &[Iv], fresh: &[Iv], reach: u32) -> Vec<Vec<Iv>> {
    // each window is a run of consecutive parts between cuts
    let mut out: Vec<Vec<Iv>> = vec![];
    let mut i = 0;
    while i < fresh.len() {
        let b = g.bounds(fresh[i].s);
        let c = cuts.partition_point(|c| c.e <= fresh[i].s);
        // leftwards
        let (mut left, mut need, mut e, mut k) = (vec![], reach, cuts[c].s.min(fresh[i].s), c);
        loop {
            let s = if k > 0 && cuts[k - 1].e > b.s { cuts[k - 1].e } else { b.s };
            let t = s.max(e.saturating_sub(need));
            if e > t { left.push(Iv::new(t, e)); need -= e - t; }
            if need == 0 || s == b.s { break; }
            k -= 1; e = cuts[k].s;
        }
        left.reverse();
        // rightwards, restarting the count at every further fresh cut within reach
        let (mut need, mut k) = (reach, c);
        loop {
            let s = cuts[k].e.min(b.e);
            let e = if k + 1 < cuts.len() && cuts[k + 1].s < b.e { cuts[k + 1].s } else { b.e };
            let t = e.min(s.saturating_add(need));
            if t > s { left.push(Iv::new(s, t)); need -= t - s; }
            if need == 0 || e >= b.e { break; }
            k += 1;
            while i + 1 < fresh.len() && fresh[i + 1].s < cuts[k].e { i += 1; if fresh[i].s >= cuts[k].s { need = reach; } }
        }
        while i + 1 < fresh.len() && fresh[i + 1].s < left.last().map_or(0, |p| p.e) { i += 1; }
        if left.len() > 1 { out.push(left); }
        i += 1;
    }
    out
}

/// Divide a window into overlapping tiles, each owning the elements that start in `tile` bases of it:
/// where insertions are dense, one window can run through a whole chromosome.
fn split(parts: &[Iv], tile: u32, before: u32, after: u32) -> Vec<(Vec<Iv>, (u32, u32))> {
    let n: u32 = parts.iter().map(|p| p.len()).sum();
    (0..n).step_by(tile as usize).filter_map(|a| {
        let (lo, hi) = (a.saturating_sub(before), a.saturating_add(tile).saturating_add(after).min(n));
        let mut at = 0;
        let v: Vec<Iv> = parts.iter().filter_map(|p| {
            let (s, e) = (lo.max(at), hi.min(at + p.len()));
            let iv = (s < e).then(|| Iv::new(p.s + s - at, p.s + e - at));
            at += p.len();
            iv
        }).collect();
        // unbroken stretches have been searched before
        (v.len() > 1).then_some((v, (a - lo, a.saturating_add(tile).min(n) - lo)))
    }).collect()
}

/// An element without its nested insertions, read along its own strand: first LTR, interior, last LTR.
fn sequences(g: &Genome, e: &LtrElement, rev: bool) -> [Vec<u8>; 3] {
    let cut = |iv: Iv| -> Vec<u8> {
        let (mut o, mut p) = (Vec::with_capacity(iv.len() as usize), iv.s);
        for n in &e.nested {
            if n.e <= p || n.s >= iv.e { continue; }
            if n.s > p { o.extend_from_slice(g.slice(Iv::new(p, n.s))); }
            p = n.e.min(iv.e);
        }
        if p < iv.e { o.extend_from_slice(g.slice(Iv::new(p, iv.e))); }
        if rev { revcomp(&o) } else { o }
    };
    let (a, m, b) = (cut(e.ltr5), cut(Iv::new(e.ltr5.e, e.ltr3.s)), cut(e.ltr3));
    if rev { [b, m, a] } else { [a, m, b] }
}

/// Members of one family as (element, reversed relative to the first member).
struct Cluster { lead: usize, ltr: Vec<u8>, inner: Vec<u32>, members: Vec<(usize, bool)> }

fn sketch(s: &[u8]) -> Vec<u32> {
    let mut v = vec![];
    if s.len() >= 11 { for_kmers(s, 0..s.len() - 10, 11, |_, x| v.push(x as u32)); }
    v.sort_unstable();
    v.dedup();
    v
}
fn shared(a: &[u32], b: &[u32]) -> usize {
    let (mut i, mut j, mut n) = (0, 0, 0);
    while i < a.len() && j < b.len() { match a[i].cmp(&b[j]) { std::cmp::Ordering::Less => i += 1, std::cmp::Ordering::Greater => j += 1, _ => { n += 1; i += 1; j += 1; } } }
    n
}

/// Same family: LTRs align over most of both, and interiors, where long enough to tell, are related.
fn related(sc: &Scoring, c: &Cluster, ltr: &[u8], inner: &[u32], anchor: (usize, usize)) -> bool {
    let a = with_buf(|b| align_at(&c.ltr, ltr, anchor.0, anchor.1, sc, b, true));
    if (a.qe - a.qs) * 10 < c.ltr.len() * 8 || (a.te - a.ts) * 10 < ltr.len() * 8 || a.stats(&c.ltr, ltr).identity() < 0.72 { return false; }
    let n = c.inner.len().min(inner.len());
    n < 80 || shared(&c.inner, inner) * 100 >= n * 3
}

/// Group accepted elements by LTR (and interior), best-supported element first.
fn cluster(g: &Genome, sc: &Scoring, els: &[LtrElement]) -> Vec<Cluster> {
    const K: usize = 11;
    let mut order: Vec<usize> = (0..els.len()).filter(|&i| els[i].accepted).collect();
    order.sort_by(|&a, &b| els[b].score.total_cmp(&els[a].score).then(els[a].iv.cmp(&els[b].iv)));
    let mut out: Vec<Cluster> = vec![];
    let mut ix: HashMap<u32, Vec<(u32, u32)>> = HashMap::new(); // k-mer -> (cluster, position)
    // best cluster at or after `from` for an element, trying both strands
    let place = |out: &[Cluster], ix: &HashMap<u32, Vec<(u32, u32)>>, seqs: &[([Vec<u8>; 3], Vec<u32>); 2], from: u32| -> Option<(usize, bool)> {
        let mut found: Vec<(usize, u32, bool, (usize, usize))> = vec![];
        for (r, (s, _)) in seqs.iter().enumerate() {
            let l = &s[0];
            if l.len() < K { continue; }
            let mut hits: Vec<(u32, i64, u32)> = vec![]; // cluster, diagonal band, position here
            let step = (l.len() / 400).max(1);
            for_kmers(l, 0..l.len() + 1 - K, K, |p, x| if p % step == 0 { if let Some(v) = ix.get(&(x as u32)) { for &(c, q) in v { if c >= from { hits.push((c, (q as i64 - p as i64) >> 6, p as u32)); } } } });
            hits.sort_unstable();
            let mut i = 0;
            while i < hits.len() {
                let mut j = i;
                while j < hits.len() && (hits[j].0, hits[j].1) == (hits[i].0, hits[i].1) { j += 1; }
                let p = hits[(i + j) / 2].2 as usize;
                let mut q = None;
                for_kmers(l, p..p + 1, K, |_, x| q = ix[&(x as u32)].iter().find(|h| h.0 == hits[i].0 && (h.1 as i64 - p as i64) >> 6 == hits[i].1).map(|h| h.1));
                if let Some(q) = q { if j - i >= 2 { found.push((j - i, hits[i].0, r == 1, (q as usize, p))); } }
                i = j;
            }
        }
        found.sort_unstable_by_key(|f| (std::cmp::Reverse(f.0), f.1, f.2, f.3));
        let mut tried: Vec<(u32, bool)> = vec![];
        for (_, c, r, at) in found {
            if tried.contains(&(c, r)) { continue; }
            if tried.len() >= 6 { break; }
            tried.push((c, r));
            let s = &seqs[r as usize];
            if related(sc, &out[c as usize], &s.0[0], &s.1, at) { return Some((c as usize, r)); }
        }
        None
    };
    for batch in order.chunks(256) {
        let base = out.len() as u32;
        let work: Vec<_> = batch.par_iter().map(|&i| {
            let r = els[i].rev.unwrap_or(false);
            let v = [r, !r].map(|r| { let s = sequences(g, &els[i], r); let k = sketch(&s[1]); (s, k) });
            let p = place(&out, &ix, &v, 0);
            (i, v, p)
        }).collect();
        for (i, v, p) in work {
            if let Some((c, r)) = p.or_else(|| place(&out, &ix, &v, base)) { out[c].members.push((i, r)); continue; }
            let id = out.len() as u32;
            let [(s, k), _] = v;
            let [l, _, _] = s;
            if l.len() >= K { for_kmers(&l, 0..l.len() + 1 - K, K, |p, x| ix.entry(x as u32).or_default().push((id, p as u32))); }
            out.push(Cluster { lead: i, ltr: l, inner: k, members: vec![(i, false)] });
        }
    }
    out
}

/// Majority sequence of `seqs` laid along the first of them.
fn majority(sc: &Scoring, seqs: Vec<Vec<u8>>, rounds: usize) -> Vec<u8> {
    let n = seqs.len();
    let mut cons = seqs[0].clone();
    if n < 3 || cons.len() < 40 { return cons; }
    let g = Genome::from_seqs(&seqs.into_iter().map(|s| (String::new(), s)).collect::<Vec<_>>());
    let ix = KmerIndex::build(&g, 8, None);
    let f = Finder { g: &g, ix: &ix, sc: sc.clone() };
    let so = SearchOpts { max_seeds: usize::MAX / 2, ..Default::default() };
    for _ in 0..rounds {
        let (c, _) = f.search(&cons, None, &so);
        let fwd: Vec<&Copy> = c.iter().filter(|c| !c.rev).collect();
        if fwd.len() < 3 { break; }
        let next = Pileup::new(&g, cons.len(), &fwd).consensus(&cons, 0, cons.len());
        if next == cons || next.len() < 40 { break; }
        cons = next;
    }
    cons
}

/// One model per family of accepted elements: consensus LTR, interior, LTR with nested insertions
/// left out, oriented where primer site and purine tract tell. Largest families first.
pub fn families(f: &Finder, els: &[LtrElement], mask: &Mask) -> Vec<Model> {
    let g = f.g;
    let cl = cluster(g, &f.sc, els);
    let mut v: Vec<(usize, Iv, Model)> = cl.par_iter().with_max_len(1).map(|c| {
        let lead = &els[c.lead];
        let mut m: Vec<(&LtrElement, bool, [Vec<u8>; 3])> = c.members.iter().take(60).map(|&(i, r)| {
            // strand along which this member reads like the lead
            let own = els[i].rev.unwrap_or(false) != r;
            (&els[i], own, sequences(g, &els[i], own))
        }).collect();
        // start from a member of typical length, so that private insertions stay out
        let len = |x: &[Vec<u8>; 3]| x[1].len();
        let mut l: Vec<usize> = m.iter().map(|x| len(&x.2)).collect();
        l.sort_unstable();
        let mid = l[l.len() / 2];
        let at = (0..m.len()).min_by_key(|&i| (len(&m[i].2).abs_diff(mid), i)).unwrap();
        m.swap(0, at);
        let ltr = majority(&f.sc, m.iter().flat_map(|x| [x.2[0].clone(), x.2[2].clone()]).collect(), 3);
        let inner = majority(&f.sc, m.iter().map(|x| x.2[1].clone()).collect(), 2);
        // orientation by vote of the members that know theirs
        let vote: i32 = c.members.iter().map(|&(i, r)| if els[i].rev.is_none() { 0 } else if r { -1 } else { 1 }).sum();
        let (ltr, inner) = if vote < 0 { (revcomp(&ltr), revcomp(&inner)) } else { (ltr, inner) };
        let ln = ltr.len() as u32;
        let mut cons = ltr.clone();
        cons.extend_from_slice(&inner);
        cons.extend_from_slice(&ltr);
        let n = cons.len() as u32;
        // lone LTRs elsewhere (in a sample of the genome when there are very many), and how many
        // places have flanks of their own
        let ivs: Vec<Iv> = c.members.iter().map(|&(i, _)| els[i].iv).collect();
        let (hits, seen_part) = f.search(&ltr, Some(mask), &SearchOpts { max_seeds: 60_000, ..Default::default() });
        let whole: Vec<&Copy> = hits.iter().filter(|h| h.qs <= 8 && h.qe + 8 >= ln).collect();
        let solo: Vec<Iv> = whole.iter().map(|h| h.iv).filter(|h| ivs.iter().all(|i| i.overlap(h) == 0)).collect();
        let flank = |p: u32| -> Vec<u8> { let b = g.bounds(p); (0..30u32).map(|i| if p >= b.s + 1 + i { g.codes[(p - 1 - i) as usize] } else { N }).collect() };
        let mut seen: Vec<Vec<u8>> = vec![];
        let mut distinct = |v: &[Iv]| { let mut n = 0; for iv in v.iter().take(60) { let s = flank(iv.s); if !seen.iter().any(|t| alike(&s, t)) { n += 1; seen.push(s); } } n };
        let full = distinct(&ivs);
        let alone = distinct(&solo);
        let mut t = [0u32; 8];
        for &(i, _) in &c.members { t[(els[i].tsd as usize).min(7)] += 1; }
        let tl = (4..7).max_by_key(|&i| (t[i], i == 5)).unwrap();
        let (with, all) = ((t[4] + t[5] + t[6]) as f32, ivs.len() as f32);
        let same: f64 = f.sc.bg.iter().map(|x| x * x).sum();
        let edges = |k: usize| c.members.iter().map(|&(i, _)| els[i].edges[k]).sum::<f32>() * std::f32::consts::LN_2;
        // share of correct elements by score as seen in rice; agreement between copies halves the doubt
        let p = 0.97 - 0.22 * (-(lead.score - 6.0).max(0.0) / 4.0).exp();
        let mut notes = vec![format!("intact={}", ivs.len()), format!("solo_ltr={:.0}", solo.len() as f64 / seen_part.max(1e-9))];
        if let Some(p) = c.members.iter().find_map(|&(i, _)| els[i].pbs.filter(|p| p.1 <= 1)) { notes.push(format!("pbs={}", p.0)); }
        if vote == 0 { notes.push("strand=unknown".into()); }
        let model = Model {
            id: String::new(), class: "LTR/Unknown".into(), parts: vec![(Part::Ltr5, 0, ln), (Part::Internal, ln, n - ln), (Part::Ltr3, n - ln, n)], cons, domains: vec![],
            ev: Evidence {
                independent: full + alone, full_length: ivs.len() as u32, tsd_len: if with > 0.0 { tl as u8 } else { 0 },
                tsd_llr: with * (0.8 / same.powi(tl as i32) as f32).ln() + (all - with) * 0.25f32.ln(),
                edge5_llr: edges(0), edge3_llr: edges(1), tir_len: 0, ltr_len: ln,
                confidence: if full >= 2 { 1.0 - (1.0 - p) / 2.0 } else { p }, notes,
            },
            period: None,
        };
        (ivs.len(), lead.iv, model)
    }).collect();
    v.sort_by_key(|x| (std::cmp::Reverse(x.0), x.1));
    v.into_iter().enumerate().map(|(i, (_, _, mut m))| { m.id = format!("ltr{:04}", i + 1); m }).collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    const TSD: usize = 5;

    /// LTR + primer site + interior + purine tract + LTR.
    fn element(r: &mut Rng, ltr: usize, inner: usize, ends: (&[u8], &[u8])) -> Vec<u8> {
        let mut l = encode(ends.0);
        l.extend(r.seq(ltr - 4));
        l.extend(encode(ends.1));
        let mut e = l.clone();
        e.extend(encode(b"ATTGGTATCAGAGCCATGG"));
        e.extend(r.seq(inner));
        e.extend(encode(b"AAGGGGGAGAAGG"));
        e.extend(l);
        e
    }
    /// Insert `e` at `p`, duplicating the target site; returns the interval of the element.
    fn insert(s: &mut Vec<u8>, p: usize, e: &[u8]) -> Iv {
        let mut x = e.to_vec();
        x.extend_from_slice(&s[p - TSD..p]);
        s.splice(p..p, x);
        Iv::new(p as u32, (p + e.len()) as u32)
    }
    fn run(s: Vec<u8>) -> (Genome, Vec<LtrElement>) {
        let g = Genome::from_seqs(&[("t".into(), s)]);
        let e = find(&g, &Scoring::new(0.18, 0.5), &Mask::new(g.span()), &LtrOpts::default());
        (g, e)
    }
    fn close(g: &Genome, e: &LtrElement, t: Iv, tol: u32) -> bool { let o = g.offs[0]; (e.iv.s - o).abs_diff(t.s) <= tol && (e.iv.e - o).abs_diff(t.e) <= tol }

    #[test]
    fn finds_elements_of_different_age_strand_and_size() {
        let mut r = Rng(1);
        for (i, (ltr, inner, div)) in [(400, 5000, 0.0), (1500, 7000, 0.03), (150, 400, 0.02), (300, 4000, 0.08), (5000, 3500, 0.01), (120, 150, 0.0)].into_iter().enumerate() {
            let e = element(&mut r, ltr, inner, (b"TG", b"CA"));
            let mut e = r.mutate(&e, div, div * 0.1);
            if i % 2 == 1 { e = revcomp(&e); }
            let mut s = r.seq(60_000);
            let t = insert(&mut s, 30_000, &e);
            let (g, v) = run(s);
            let a: Vec<_> = v.iter().filter(|e| e.accepted).collect();
            assert_eq!(a.len(), 1, "case {i}: {v:?}");
            assert!(close(&g, a[0], t, 2), "case {i}: {:?} {t:?}", a[0]);
            assert_eq!(a[0].rev, Some(i % 2 == 1));
            assert_eq!(a[0].tsd, 5);
        }
    }

    #[test]
    fn nested_elements_are_peeled_off() {
        let mut r = Rng(2);
        let (outer, mid, inner) = (element(&mut r, 500, 6000, (b"TG", b"CA")), element(&mut r, 900, 5000, (b"TG", b"CA")), element(&mut r, 300, 4500, (b"TG", b"CA")));
        let mut s = r.seq(120_000);
        let outer = r.mutate(&outer, 0.04, 0.004);
        let mut a = insert(&mut s, 50_000, &outer);
        // into the first LTR, then into the interior of that one
        let mut b = insert(&mut s, 50_250, &mid);
        let c = insert(&mut s, 54_000, &inner);
        b.e += c.len() + TSD as u32;
        a.e += b.len() + TSD as u32;
        let (g, v) = run(s);
        let v: Vec<_> = v.into_iter().filter(|e| e.accepted).collect();
        assert_eq!(v.len(), 3, "{v:?}");
        for t in [a, b, c] { assert!(v.iter().any(|e| close(&g, e, t, 2)), "{t:?} {v:?}"); }
        let o = v.iter().find(|e| close(&g, e, a, 2)).unwrap();
        assert_eq!(o.nested.len(), 1);
        assert_eq!(sequences(&g, o, false).concat().len(), outer.len());
    }

    #[test]
    fn unrelated_homology_upstream_does_not_hide_an_element() {
        // a chain that begins in another repeat on nearly the same diagonal must still lead to the LTRs
        let mut r = Rng(6);
        let (x, e) = (r.seq(150), element(&mut r, 1200, 4000, (b"TG", b"CA")));
        let mut s = r.seq(60_000);
        let at = insert(&mut s, 30_000, &e);
        let ltr3 = at.e as usize - 1200;
        s.splice(at.s as usize - 400..at.s as usize - 250, x.clone());
        s.splice(ltr3 - 420..ltr3 - 270, x);
        let (g, v) = run(s);
        assert!(v.iter().any(|e| e.accepted && close(&g, e, at, 2)), "{v:?}");
    }

    #[test]
    fn short_repeats_behind_unrelated_homology_get_their_own_anchor() {
        // another pair of similar places runs into the repeat on a diagonal 36 bases away
        let mut r = Rng(12);
        let (x, l) = (r.seq(150), r.seq(300));
        let s = [r.seq(500), x.clone(), r.seq(30), l.clone(), r.seq(3000), x, r.seq(66), l, r.seq(500)].concat();
        let g = Genome::from_seqs(&[("t".into(), s)]);
        let v = View::new(&g, &Mask::new(g.span()), &[g.bounds(100)], (0, 5000));
        let c = chains(&v, &LtrOpts::default());
        assert!(c.iter().any(|c| c.1 == 150 + 66 + 300 + 3000 && (680..980).contains(&c.0)), "{c:?}");
    }

    #[test]
    fn repeat_end_grazed_by_an_alignment_is_aligned_itself() {
        // the first copy has 60 more bases before its last 105, similar enough to those that the
        // alignment of the main part runs on just past where the last part begins
        let mut r = Rng(17);
        let (u, a, b, c) = (r.seq(300), r.seq(15), r.seq(45), r.seq(30));
        let w = [a.clone(), b, a, c].concat();
        let s = [r.seq(500), u.clone(), r.mutate(&w[..60], 0.25, 0.0), w.clone(), r.seq(3000), u, w.clone(), r.seq(500)].concat();
        let g = Genome::from_seqs(&[("t".into(), s)]);
        let v = View::new(&g, &Mask::new(g.span()), &[g.bounds(100)], (0, 5000));
        let p = pieces(&v, &Scoring { xdrop: 200, ..Scoring::new(0.15, 0.5) }, &LtrOpts::default());
        assert!(p.iter().any(|p| p.a.qe >= 955 && p.d2() == 105 + 3000 + 300), "{:?}", p.iter().map(|p| (p.a.qs, p.a.qe, p.a.ts, p.a.te)).collect::<Vec<_>>());
    }

    #[test]
    fn similar_flanks_do_not_hide_an_element() {
        // what precedes the element remotely resembles what precedes its second LTR, and carries the
        // alignment far beyond the end
        let mut r = Rng(13);
        let mut found = 0;
        for _ in 0..8 {
            let n = 110;
            let e = element(&mut r, 400, 4000, (b"TG", b"CA"));
            let mut s = r.seq(60_000);
            let at = insert(&mut s, 30_000, &e);
            let (a, z) = (at.s as usize, at.e as usize);
            let l = r.mutate(&e[e.len() - 400 - n..e.len() - 400], 0.36, 0.0);
            s[a - n..a].copy_from_slice(&l);
            for i in 0..5 { s[z + i] = s[a - 5 + i]; }
            let (g, v) = run(s);
            // similar flanks are no part of the LTRs either
            found += v.iter().any(|e| e.accepted && close(&g, e, at, 2) && e.ident > 0.99) as usize;
        }
        assert!(found >= 6, "{found} of 8");
    }

    #[test]
    fn every_independent_copy_supports_an_element() {
        let mut r = Rng(14);
        let e = element(&mut r, 400, 2000, (b"TG", b"CA"));
        let mut s = r.seq(150_000);
        // scores fall from the first copy to the last and rise again: order of score is not order of position
        for i in 0..10 { let c = r.mutate(&e, 0.01 + 0.01 * ((i * 7) % 5) as f64, 0.002); insert(&mut s, 10_000 + i * 13_000, &c); }
        let (_, v) = run(s);
        let n: Vec<u32> = v.iter().filter(|e| e.accepted).map(|e| e.support).collect();
        assert!(n.len() == 10 && n.iter().all(|&n| n >= 7), "{n:?}");
    }

    #[test]
    fn elements_at_the_ends_of_a_sequence_are_kept() {
        let mut r = Rng(16);
        let e = element(&mut r, 400, 3000, (b"TG", b"CA"));
        let (a, b) = (r.seq(3000), r.seq(3000));
        for s in [e.clone(), [e.clone(), a].concat(), [b, e.clone()].concat()] {
            let at = if s.ends_with(&e) { s.len() - e.len() } else { 0 } as u32;
            let (g, v) = run(s);
            assert!(v.iter().any(|x| x.accepted && close(&g, x, Iv::new(at, at + e.len() as u32), 2)), "{v:?}");
        }
    }

    #[test]
    fn split_windows_cover_everything_with_overlap() {
        let parts = [Iv::new(100, 1100), Iv::new(2000, 2050), Iv::new(3000, 8000), Iv::new(9000, 9500)];
        let v = split(&parts, 1000, 200, 500);
        let mut owned = 0;
        for (p, own) in &v {
            assert!(p.len() > 1 && p.iter().map(|p| p.len()).sum::<u32>() >= own.1);
            owned += own.1 - own.0;
        }
        // of 6550 bases, only stretches of the long part have no cut in or near them
        assert_eq!(owned, 6550 - 3000);
        assert_eq!(split(&parts, 1 << 20, 8500, 30_500), vec![(parts.to_vec(), (0, 6550))]);
    }

    #[test]
    fn look_alikes_are_rejected() {
        let mut r = Rng(3);
        // tandem gene copies with diverged spacers
        let (gene, gap) = (r.seq(1500), r.seq(3000));
        let mut s = r.seq(20_000);
        for _ in 0..5 { s.extend(r.mutate(&gene, 0.05, 0.005)); s.extend(r.mutate(&gap, 0.5, 0.05)); }
        s.extend(r.seq(20_000));
        // a segmental duplication
        let d = r.seq(6000);
        s.extend_from_slice(&d); s.extend(r.seq(5000)); s.extend(r.mutate(&d, 0.02, 0.002)); s.extend(r.seq(20_000));
        // two solo LTRs with their own duplications
        let e = element(&mut r, 600, 3000, (b"TG", b"CA"));
        let p = s.len() - 8000;
        insert(&mut s, p, &e[..600]);
        insert(&mut s, p + 4000, &e[..600]);
        s.extend(r.seq(20_000));
        // two copies of a transposon with inverted repeats
        let t = r.seq(28);
        let mut m = t.clone(); m.extend(r.seq(300)); m.extend(revcomp(&t));
        let p = s.len() - 8000;
        insert(&mut s, p, &m);
        insert(&mut s, p + 3000, &m);
        // a satellite the mask missed
        let u = r.seq(700);
        for _ in 0..40 { s.extend(r.mutate(&u, 0.03, 0.003)); }
        s.extend(r.seq(20_000));
        let (g, v) = run(s);
        let v: Vec<_> = v.iter().filter(|e| e.accepted).map(|e| (e.iv.s - g.offs[0], e.iv.e - g.offs[0], e.score)).collect();
        assert!(v.is_empty(), "{v:?}");
    }

    #[test]
    fn odd_input_and_thread_count() {
        for s in [vec![], vec![N; 5000], encode(b"ACGTACGTTGCATGCATGCAAACGTTGCATGCAGTCGATGCATGCATGC"), vec![0; 3000]] { assert!(run(s).1.is_empty()); }
        let mut r = Rng(4);
        let e = element(&mut r, 400, 2000, (b"TG", b"CA"));
        let mut s = r.seq(150_000);
        for i in 0..12 { let c = r.mutate(&e, 0.05, 0.005); insert(&mut s, 10_000 + i * 11_000, &c); }
        // an element touching both ends of its sequence
        let edge = Genome::from_seqs(&[("a".into(), s.clone()), ("b".into(), e.clone())]);
        let go = |n: usize| rayon::ThreadPoolBuilder::new().num_threads(n).build().unwrap().install(|| format!("{:?}", find(&edge, &Scoring::new(0.18, 0.5), &Mask::new(edge.span()), &LtrOpts::default())));
        assert_eq!(go(1), go(4));
    }

    #[test]
    fn family_consensus_is_recovered() {
        let mut r = Rng(5);
        // non-canonical ends, and a second family sharing nothing with the first
        let (e, d) = (element(&mut r, 350, 4000, (b"TG", b"GA")), element(&mut r, 200, 500, (b"TG", b"CA")));
        let mut s = r.seq(260_000);
        for i in 0..16 {
            let c = r.mutate(if i % 2 == 0 { &e } else { &d }, 0.05, 0.004);
            let c = if i % 3 == 0 { revcomp(&c) } else { c };
            insert(&mut s, 8_000 + i * 16_000, &c);
        }
        insert(&mut s, 3_000, &e[..350]);
        let (g, v) = run(s);
        let ix = KmerIndex::build(&g, 9, None);
        let f = Finder { g: &g, ix: &ix, sc: Scoring::new(0.18, 0.5) };
        let m = families(&f, &v, &Mask::new(g.span()));
        assert_eq!(m.len(), 2, "{:?}", m.iter().map(|m| (m.cons.len(), &m.ev)).collect::<Vec<_>>());
        for t in [&e, &d] {
            let x = m.iter().min_by_key(|m| m.cons.len().abs_diff(t.len())).unwrap();
            assert!(x.cons.len().abs_diff(t.len()) <= 4, "{} {}", x.cons.len(), t.len());
            let a = with_buf(|b| align_at(&x.cons, t, 100, 100, &f.sc, b, true));
            assert!(a.stats(&x.cons, t).identity() > 0.985 && a.qe - a.qs + 10 > t.len());
            assert!(x.ev.full_length >= 7 && x.ev.independent >= 7 && x.ev.tsd_len == 5);
            assert_eq!(x.parts[2].2 as usize, x.cons.len());
        }
    }
}
