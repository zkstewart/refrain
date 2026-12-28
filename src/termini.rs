//! True ends and structural class of a family, from its genomic copies.
//!
//! Every test compares the copies with a null taken from the same copies: a target site duplication
//! (TSD) must agree within a copy more often than between copies, an edge must be where independent
//! copies stop agreeing. Hallmarks (inverted repeats, terminal motifs, tails, promoters) add
//! log-likelihood ratios to competing class models; none of them is required on its own.

use crate::align::*;
use crate::family::*;
use crate::seq::*;
use crate::types::*;

/// Ends, orientation and class of a family.
#[derive(Clone, Debug, Default)]
pub struct Termini {
    /// new ends relative to the old consensus ends, in its old orientation: a negative `new_start`
    /// or positive `new_end` means the element extends beyond the old consensus
    pub new_start: i32,
    pub new_end: i32,
    /// consensus with corrected ends, reverse complemented when `flipped`
    pub cons: Vec<u8>,
    pub flipped: bool,
    /// None when the evidence does not separate classes; "DNA/Unknown" when only the superfamily
    /// of a terminal-inverted-repeat element is open
    pub class: Option<Class>,
    /// class evidence of the best model in nats, relative to "repeat without recognisable termini"
    pub score: f32,
    /// distance to the best model of another class
    pub margin: f32,
    pub runner_up: Option<(Class, f32)>,
    pub ev: Evidence,
    pub parts: Vec<(Part, u32, u32)>,
}

/// Columns inspected inside and outside each end.
const IN: i32 = 30;
const OUT: i32 = 40;
/// Largest joint shift of an end tried by the TSD scan.
const S: i32 = 7;
const NS: usize = 2 * S as usize + 1;
/// Longest fixed-length TSD.
const K: usize = 11;
/// Longest extension of a consensus that turns out to be too short.
const MAX_REGROW: usize = 3000;
/// Copies used by the pairwise tests.
const MAX_COPIES: usize = 240;

/// Scoring constants that decide when a class is reported.
const MIN_SCORE: f32 = 7.0;
const MIN_MARGIN: f32 = 3.0;

/// A copy with what the end tests need to know.
struct Cp<'a> { c: &'a Copy, l: bool, r: bool }

struct Ctx<'a, 'g> { f: &'a Finder<'g>, n: i32, repair: bool }

fn ln(x: f64) -> f64 { x.max(1e-300).ln() }

/// Log-likelihood ratio of `m` successes in `n` against success probability `p`, zero unless enriched.
fn binom(m: f64, n: f64, p: f64) -> f64 {
    if n <= 0.0 || m <= n * p { return 0.0; }
    let q = m / n;
    m * ln(q / p) + if m < n { (n - m) * ln((1.0 - q) / (1.0 - p)) } else { 0.0 }
}

impl Ctx<'_, '_> {
    /// Bases of a copy at consensus columns `lo..hi`, continuing without gaps beyond the ends of its
    /// alignment. Deleted and missing bases read as N.
    fn row(&self, c: &Copy, lo: i32, hi: i32) -> Vec<u8> {
        let g = self.f.g;
        let mut o = vec![N; (hi - lo).max(0) as usize];
        if o.is_empty() { return o; }
        let b = g.bounds(c.iv.s);
        // base at an offset from the start of the copy, read along the consensus strand
        let at = |j: i64| {
            let p = if c.rev { c.iv.e as i64 - 1 - j } else { c.iv.s as i64 + j };
            if p < b.s as i64 || p >= b.e as i64 { N } else { let x = g.codes[p as usize]; if c.rev { comp(x) } else { x } }
        };
        let (qs, qe) = (c.qs as i32, c.qe as i32);
        for q in lo..hi.min(qs) { o[(q - lo) as usize] = at((q - qs) as i64); }
        for q in lo.max(qe)..hi { o[(q - lo) as usize] = at(c.iv.len() as i64 + (q - qe) as i64); }
        let (mut i, mut j) = (qs, 0i64);
        for &(op, n) in &c.ops {
            if i >= hi { break; }
            match op {
                Op::M => {
                    for x in (lo - i).max(0)..(n as i32).min(hi - i) { o[(i + x - lo) as usize] = at(j + x as i64); }
                    i += n as i32; j += n as i64;
                }
                Op::I => i += n as i32,
                Op::D => j += n as i64,
            }
        }
        o
    }
}

/// One consensus end. Columns are counted outwards: column 0 is the first one beyond the edge.
#[derive(Clone, Debug, Default)]
struct Edge {
    /// consensus coordinate of the boundary
    q: i32,
    llr: f64,
    at_risk: u32,
    ended: u32,
    /// the copies still agree at the outermost column inspected
    open: bool,
    /// majority bases at columns `-IN..OUT` around the boundary, outwards
    cols: Vec<u8>,
}

impl Ctx<'_, '_> {
    /// Outward view of a copy: (its end, its other end) as distances beyond boundary `q`.
    fn reach(&self, c: &Copy, right: bool, q: i32) -> (i32, i32) {
        if right { (c.qe as i32 - q, c.qs as i32 - q) } else { (q - c.qs as i32, q - c.qe as i32) }
    }

    /// Bases at outward columns `a..b` from boundary `q`.
    fn out(&self, c: &Copy, right: bool, q: i32, a: i32, b: i32) -> Vec<u8> {
        if right { self.row(c, q + a, q + b) } else { let mut v = self.row(c, q - b, q - a); v.reverse(); v }
    }

    /// Where to look for a boundary: the consensus end, or a point inside it where nearly all copies
    /// stop although a few (sharing their surroundings) go on.
    fn start_edge(&self, copies: &[Cp], right: bool) -> i32 {
        let q0 = if right { self.n } else { 0 };
        let mut e: Vec<(i32, i32)> = copies.iter().map(|c| self.reach(c.c, right, q0)).collect();
        e.sort_unstable_by_key(|x| std::cmp::Reverse(*x));
        let outer = e.iter().filter(|x| x.0 >= -12 && x.1 <= -40).count();
        let mut best = (0usize, 0i32);
        for i in 0..e.len() {
            let u = e[i].0;
            if u > -20 { continue; }
            let risk = e.iter().filter(|x| x.0 >= u - 10 && x.1 <= u - 40).count();
            let ended = e.iter().filter(|x| (x.0 - u).abs() <= 10 && x.1 <= u - 40).count();
            if ended >= 4 && ended * 4 >= risk * 3 && outer * 5 <= risk && ended > best.0 { best = (ended, u); }
        }
        if best.0 == 0 { return q0; }
        // median end of that pile
        let v: Vec<i32> = e.iter().filter(|x| (x.0 - best.1).abs() <= 10).map(|x| x.0).collect();
        let u = v[v.len() / 2];
        if right { q0 + u } else { q0 - u }
    }

    /// Place the boundary where the copies stop predicting each other, by leave-one-out likelihood
    /// against the composition further out.
    fn edge(&self, copies: &[Cp], right: bool, q0: i32) -> Edge {
        let mut q = q0;
        let mut e = Edge::default();
        // no alignment reaches past the consensus, so copies are judged by where it ends
        let lim = |q: i32| (if right { self.n - q } else { q }).min(0) - 15;
        for _ in 0..4 {
            let use_: Vec<&Copy> = copies.iter().map(|c| c.c).filter(|c| { let (a, b) = self.reach(c, right, q); a >= lim(q) && b <= lim(q) - 15 }).take(96).collect();
            let rows: Vec<Vec<u8>> = use_.iter().map(|c| self.out(c, right, q, -IN, OUT + 60)).collect();
            let w = (IN + OUT) as usize;
            let mut bg = [1f64; 4];
            for r in &rows { for &b in &r[w - 10..] { if b < 4 { bg[b as usize] += 1.0; } } }
            let t: f64 = bg.iter().sum();
            for x in &mut bg { *x = (*x / t).max(0.05); }
            let mut cnt = vec![[0f64; 4]; w];
            for r in &rows { for j in 0..w { if r[j] < 4 { cnt[j][r[j] as usize] += 1.0; } } }
            let gain = |b: u8, j: usize| {
                let c = &cnt[j];
                let n: f64 = c.iter().sum();
                if b > 3 || n < 2.0 { return 0.0; }
                let f = bg[b as usize];
                ln((c[b as usize] - 1.0 + 4.0 * f) / (n - 1.0 + 4.0) / f)
            };
            let (mut s, mut best, mut at) = (0f64, 0f64, 0usize);
            for j in 0..w {
                for r in &rows { if r[j] < 4 { s += gain(r[j], j) - 0.3; } }
                if s > best { best = s; at = j + 1; }
            }
            let d = at as i32 - IN;
            let nq = if right { q + d } else { q - d };
            // majority bases, for the consensus just outside and at the very end
            let cols = |shift: i32| -> Vec<u8> {
                (-IN..OUT).map(|j| {
                    let j = j + shift + IN;
                    if j < 0 || j >= w as i32 { return N; }
                    let c = &cnt[j as usize];
                    let m = (0..4).max_by(|&a, &b| c[a].total_cmp(&c[b]).then(b.cmp(&a))).unwrap();
                    if c[m] < 1.0 { N } else { m as u8 }
                }).collect()
            };
            if rows.len() < 2 { break; }
            if d >= OUT - 4 { e.q = q; e.open = true; e.at_risk = rows.len() as u32; e.cols = cols(0); return e; }
            // the end lies outside the window: move the window and look again
            if d <= -IN + 2 && q0.abs_diff(q) < 200 { q += if right { -25 } else { 25 }; if (right && q < 60) || (!right && q > self.n - 60) { break; } continue; }
            if d.abs() > 12 { q = nq; continue; }
            e.q = nq; e.cols = cols(d);
            // does each copy end here, or does it go on resembling the others?
            let own_end = |c: &Copy| self.reach(c, right, nq);
            let (mut m, mut n) = (0f64, 0f64);
            for (c, r) in use_.iter().zip(&rows) {
                if own_end(c).1 > -40 { continue; }
                n += 1.0;
                let from = (at + 2).min(w - 1);
                let go: f64 = (from..(from + 18).min(w)).map(|j| gain(r[j], j)).sum();
                if go < 5.0 { m += 1.0; }
            }
            // copies that stopped well before the boundary measure how often ends occur anyway
            let (mut ends, mut len) = (1f64, 3000f64);
            for c in copies { let (a, b) = own_end(c.c); if a < -25 { ends += 1.0; } len += (a.min(0) - b).max(0) as f64; }
            // among copies covering a point just inside, those ending before the edge do not support it
            let early = copies.iter().filter(|c| { let (a, b) = own_end(c.c); (-40..-15).contains(&a) && b <= -80 }).count() as f64;
            let p = (1.0 - (1.0 - ends / len).powi(20)).clamp(0.01, 0.9);
            // the consensus always ends where its last copies end, so one copy proves nothing
            e.at_risk = (n + early) as u32; e.ended = m as u32;
            e.llr = binom((m - 1.0).max(0.0), (n + early - 1.0).max(0.0), p);
            return e;
        }
        Edge { q: q0, cols: vec![N; (IN + OUT) as usize], ..Default::default() }
    }
}

// ---- independent insertions ------------------------------------------------------------------

/// Pack 32 bases into two bits each; None when the word is of low complexity or has Ns.
fn word(s: &[u8]) -> Option<u64> {
    if s.len() < 32 || s[..32].iter().any(|&c| c > 3) || tri_entropy(&s[..32]) < 3.0 { return None; }
    Some(s[..32].iter().fold(0, |x, &c| x << 2 | c as u64))
}
fn same(a: u64, b: u64) -> u32 { let x = a ^ b; 32 - ((x | x >> 1) & 0x5555_5555_5555_5555).count_ones() }

fn root(p: &mut [usize], mut i: usize) -> usize { while p[i] != i { p[i] = p[p[i]]; i = p[i]; } i }

impl Ctx<'_, '_> {
    /// Keep one copy per insertion: copies whose flank on either side is the same sequence are
    /// duplicates of one locus. Returns the indices kept (best copies first).
    fn independent(&self, copies: &[Cp], ql: i32, qr: i32) -> Vec<usize> {
        let n = copies.len();
        let mut p: Vec<usize> = (0..n).collect();
        for right in [false, true] {
            // two windows, so that an indel or a repeat in one of them does not hide a duplicate
            for off in [14, 60] {
                let mut w: Vec<(usize, u64, Vec<u64>)> = vec![];
                for (i, c) in copies.iter().enumerate() {
                    if !(if right { c.r } else { c.l }) { continue; }
                    let s = self.out(c.c, right, if right { qr } else { ql }, off - 3, off + 35);
                    let Some(x) = word(&s[3..]) else { continue };
                    w.push((i, x, (0..7).filter_map(|d| word(&s[d..])).collect()));
                }
                for a in 0..w.len() { for b in a + 1..w.len() {
                    if w[b].2.iter().any(|&y| same(w[a].1, y) >= 25) {
                        let (x, y) = (root(&mut p, w[a].0), root(&mut p, w[b].0));
                        p[x.max(y)] = x.min(y);
                    }
                } }
            }
        }
        // represent each insertion by its first copy that reaches both ends, if any does
        let mut rep: Vec<Option<usize>> = vec![None; n];
        for i in 0..n {
            let r = root(&mut p, i);
            let full = |i: usize| copies[i].l && copies[i].r;
            match rep[r] { None => rep[r] = Some(i), Some(j) if !full(j) && full(i) => rep[r] = Some(i), _ => {} }
        }
        let mut v: Vec<usize> = rep.into_iter().flatten().collect();
        v.sort_unstable();
        v
    }
}

// ---- TSD permutation test --------------------------------------------------------------------

/// Joint scan over end shifts and TSD lengths. A TSD of length k at shifts (dl, dr) pairs left column
/// `x` with right column `x + d`, where d depends only on dr - dl + k, so per-copy match scores are
/// accumulated once per d and every length and shift reads differences of prefix sums.
struct Tsd { llr: Vec<f32>, lf: Vec<Vec<u8>>, rf: Vec<Vec<u8>> }

/// Columns of a flank block: every shift of an end plus the longest TSD.
const FL: usize = NS - 1 + K;
/// Per-base decay of a duplication since insertion.
const EPS: [f64; 3] = [0.03, 0.12, 0.26];
type Sums = [[f64; FL + 1]; EPS.len()];

impl Tsd {
    fn at(&self, dl: usize, dr: usize, k: usize) -> f64 { self.llr[(dl * NS + dr) * (K + 1) + k] as f64 }

    /// `lf`: bases around the left boundary, columns -K-S..S; `rf`: around the right one, -S..S+K.
    fn new(lf: Vec<Vec<u8>>, rf: Vec<Vec<u8>>, bg: [f64; 4]) -> Tsd {
        let n = lf.len();
        let mut llr = vec![0.0; NS * NS * (K + 1)];
        if n < 2 { return Tsd { llr, lf, rf }; }
        let h: f64 = bg.iter().map(|x| x * x).sum::<f64>();
        let nf = n as f64;
        // base counts per column, for the agreement expected between copies
        let count = |v: &[Vec<u8>]| -> Vec<[f64; 4]> { (0..FL).map(|j| { let mut c = [0f64; 4]; for s in v { if s[j] < 4 { c[s[j] as usize] += 1.0; } } c }).collect() };
        let (cl, cr) = (count(&lf), count(&rf));
        for d in 2 - FL as i32..FL as i32 - 1 {
            // (block columns) a TSD starting at left column x0 starts at right column x0 + d = dr
            let starts: Vec<usize> = (0..NS + K - 2).filter(|&x| (0..NS as i32).contains(&(x as i32 + d))).collect();
            if starts.is_empty() { continue; }
            let right = |x: usize| { let y = x as i32 + d; (0..FL as i32).contains(&y).then_some(y as usize) };
            let mut w = [[[0f64; 2]; FL]; EPS.len()];
            for x in 0..FL {
                let Some(y) = right(x) else { continue };
                let same = (0..n).filter(|&i| lf[i][x] < 4 && lf[i][x] == rf[i][y]).count() as f64;
                let pairs: f64 = (0..4).map(|b| cl[x][b] * cr[y][b]).sum::<f64>() - same;
                let q = ((pairs + 6.0 * h) / (nf * (nf - 1.0) + 6.0)).clamp(0.8 * h, 0.995);
                for (e, eps) in EPS.iter().enumerate() {
                    let p = (1.0 - eps).max(q);
                    w[e][x] = [ln((1.0 - p) / (1.0 - q)), ln(p / q)];
                }
            }
            // per-copy prefix sums for each copy with the right flank of the s-th next one
            let sums = |s: usize| -> Vec<Sums> {
                (0..n).map(|i| {
                    let r = &rf[(i + s) % n];
                    let mut o = [[0f64; FL + 1]; EPS.len()];
                    for e in 0..EPS.len() { for x in 0..FL {
                        let v = match right(x) { Some(y) if lf[i][x] < 4 && r[y] < 4 => w[e][x][usize::from(lf[i][x] == r[y])], _ => 0.0 };
                        o[e][x + 1] = o[e][x] + v;
                    } }
                    o
                }).collect()
            };
            // some copies kept a recognisable duplication (fraction r), others did not
            let mix = |p: &[Sums], a: usize, b: usize, e: usize, r: f64| -> f64 { p.iter().map(|o| ln(1.0 - r + r * (o[e][b] - o[e][a]).exp())).sum() };
            let real = sums(0);
            let mut null: Vec<Vec<Sums>> = vec![];
            for &x0 in &starts {
                let dr = (x0 as i32 + d) as usize;
                for k in 2..=K {
                    let x1 = x0 + k;
                    if x1 < K || x1 - K >= NS { continue; }
                    // cheap bound before taking logarithms
                    let ub: f64 = real.iter().map(|o| (o[0][x1] - o[0][x0]).max(o[2][x1] - o[2][x0]).max(0.0)).sum();
                    if ub < 5.0 { continue; }
                    let mut best = (0f64, 0, 0.0);
                    for e in 0..EPS.len() { for r in [0.25, 0.55, 0.9] { let v = mix(&real, x0, x1, e, r); if v > best.0 { best = (v, e, r); } } }
                    if best.0 < 3.0 { continue; }
                    // neighbouring positions can be correlated (arrays, shared targets): what
                    // mismatched partners score is not evidence
                    if null.is_empty() { null = (1..n).take(4).map(sums).collect(); }
                    let z = null.iter().map(|p| mix(p, x0, x1, best.1, best.2)).fold(0f64, f64::max);
                    llr[((x1 - K) * NS + dr) * (K + 1) + k] = (best.0 - z - 1.5).max(0.0) as f32;
                }
            }
        }
        Tsd { llr, lf, rf }
    }

    /// Fraction of copies with the same member of `set` (length k) on both sides.
    fn target(&self, dl: usize, dr: usize, set: &[Vec<u8>]) -> f64 {
        let k = set[0].len();
        let m = self.lf.iter().zip(&self.rf).filter(|(l, r)| { let a = &l[dl + K - k..dl + K]; a == &r[dr..dr + k] && set.iter().any(|w| w == a) }).count();
        m as f64 / self.lf.len().max(1) as f64
    }
}

// ---- class models ----------------------------------------------------------------------------

struct Sup {
    name: &'static str,
    /// log prior relative to an unremarkable superfamily
    prior: f64,
    tsd: &'static [(usize, f64)],
    /// fixed or strongly preferred target sites
    target: &'static [&'static str],
    /// 5' ends read inwards; the 3' end is the reverse complement
    motifs: &'static [&'static str],
    /// probability that curated consensi show an inverted repeat
    tir: f64,
}

/// TSD lengths, targets and termini of cut-and-paste superfamilies (docs/research/dna.md, tables
/// 1.1 to 1.4), as priors.
const SUPS: &[Sup] = &[
    Sup { name: "DNA/TcMar", prior: 0.0, tsd: &[(2, 0.97)], target: &["TA"], tir: 0.9,
        motifs: &["CTCCCTCCGTYC", "CTCYCTCY", "CAGKNRNNCCYC", "CCGTATTTY", "CAGTNNANYC", "CAGTNG", "YRNKRK", "TACAGT"] },
    Sup { name: "DNA/hAT", prior: 0.0, tsd: &[(8, 0.82), (7, 0.05), (6, 0.06), (5, 0.05)], target: &[], tir: 0.75,
        motifs: &["YAGRGNTG", "CAGNGGT", "CAGKGSYG", "CAGGGTKY", "TAGGGNTG", "YARNG"] },
    Sup { name: "DNA/MULE-MuDR", prior: 0.0, tsd: &[(9, 0.62), (8, 0.18), (10, 0.12), (11, 0.03), (7, 0.04)], target: &[], tir: 0.7,
        motifs: &["GRRWNWWK", "GGGAAWAWT", "GR", "GAG"] },
    Sup { name: "DNA/PIF-Harbinger", prior: 0.0, tsd: &[(3, 0.95)], target: &["TTA", "TAA"], tir: 0.85,
        motifs: &["GGSNNYGTTTGG", "GRNNNNSTTYR", "GGSCNNTTTG", "GGNCNNTT", "GRG"] },
    Sup { name: "DNA/CMC-EnSpm", prior: 0.0, tsd: &[(3, 0.85), (2, 0.12), (4, 0.03)], target: &[], tir: 0.6,
        motifs: &["CACTACWASARA", "CACTGGTGGAGA", "CACTRNNRRAAW", "CACTR", "CACTR"] },
    Sup { name: "DNA/CMC-Transib", prior: -3.5, tsd: &[(5, 0.95)], target: &[], tir: 0.6, motifs: &["CACWATG", "CRCNNYRS"] },
    Sup { name: "DNA/PiggyBac", prior: -1.5, tsd: &[(4, 0.97)], target: &["TTAA"], tir: 0.7, motifs: &["CCCT", "CCYT", "AGGG", "YY"] },
    Sup { name: "DNA/Kolobok", prior: -3.5, tsd: &[(4, 0.97)], target: &["TTAA"], tir: 0.6, motifs: &["AGR", "RR"] },
    Sup { name: "DNA/P", prior: -3.5, tsd: &[(8, 0.6), (7, 0.35)], target: &[], tir: 0.6, motifs: &["CANRG"] },
    Sup { name: "DNA/Merlin", prior: -3.5, tsd: &[(8, 0.55), (9, 0.4)], target: &[], tir: 0.6, motifs: &["GGNRMNTNYR"] },
    Sup { name: "DNA/Zator", prior: -4.5, tsd: &[(3, 0.9), (4, 0.1)], target: &[], tir: 0.8, motifs: &["GGGGCCGTYCAC"] },
];

fn iupac(c: u8) -> u8 {
    match c { b'A' => 1, b'C' => 2, b'G' => 4, b'T' => 8, b'R' => 5, b'Y' => 10, b'W' => 9, b'S' => 6, b'K' => 12, b'M' => 3, b'V' => 7, b'D' => 13, b'H' => 11, b'B' => 14, _ => 15 }
}

/// Log-odds of a sequence for an IUPAC motif whose positions are followed with probability `p`.
fn motif(s: &[u8], m: &str, bg: &[f64; 4], p: f64) -> f64 {
    let mut t = 0.0;
    for (i, c) in m.bytes().enumerate() {
        let set = iupac(c);
        if set == 15 { continue; }
        let b = s.get(i).copied().unwrap_or(N);
        if b > 3 { t += ln(1.0 - p); continue; }
        let q: f64 = (0..4).filter(|&x| set >> x & 1 == 1).map(|x| bg[x]).sum();
        t += if set >> b & 1 == 1 { ln(p / q) } else { ln((1.0 - p) / (1.0 - q)) };
    }
    t
}

fn log_mean_exp(v: impl Iterator<Item = f64>) -> f64 {
    let v: Vec<f64> = v.collect();
    let m = v.iter().cloned().fold(f64::MIN, f64::max);
    m + ln(v.iter().map(|x| (x - m).exp()).sum::<f64>() / v.len() as f64)
}

/// Cost in nats of an end lying `d` bases from the change-point (measured agreement of the two).
fn drift(d: i32) -> f64 { let d = d.unsigned_abs() as usize; [0.6, 2.0, 3.0, 3.4, 4.6, 5.2].get(d).copied().unwrap_or(5.2 + 0.5 * (d as f64 - 5.0)) }

/// Scoring for terminal repeats: strict about gaps, which random ends otherwise use to align.
fn strict(sc: &Scoring) -> Scoring { Scoring { go: 50, ge: 15, xdrop: 70, ..Scoring::new(0.15, sc.bg[1] * 2.0) } }

/// Alignment score in nats of two sequences from a common start, corrected for composition.
fn anchored(a: &[u8], b: &[u8], sc: &Scoring) -> (f64, Ext) {
    let e = with_buf(|bf| extend::<false>(a, b, sc, bf, true));
    if e.score <= 0 { return (0.0, e); }
    let s = e.score - composition_bonus(&a[..e.q], &sc.bg, sc.unit);
    ((s.max(0)) as f64 * sc.unit, e)
}

/// Best class model found so far at each level of naming.
#[derive(Clone, Debug)]
struct Hyp { class: &'static str, s: f64, dl: usize, dr: usize, k: usize, tsd: f64, flip: bool, tir: f64, notes: Vec<String>, var: bool }

fn keep(v: &mut Vec<Hyp>, h: Hyp) {
    match v.iter_mut().find(|x| x.class == h.class) { Some(x) => if h.s > x.s { *x = h; }, None => v.push(h) }
}

// ---- retroposon signals ----------------------------------------------------------------------

/// ln P(length) of target site duplications left by target-primed reverse transcription.
fn retro_len(k: usize) -> f64 { ln(match k { 0..=4 => 0.002, 5..=6 => 0.012, 7..=9 => 0.05, 10..=12 => 0.06, 13..=17 => 0.085, 18..=20 => 0.045, 21..=24 => 0.01, _ => 0.002 }) }

/// Best shared word between the sequence before a copy (`l`, ending `pad` bases inside it) and after
/// it (`r`, starting `pad` bases inside). Returns (score in nats, length, end in l, start in r).
fn shared_word(l: &[u8], r: &[u8], pad: usize, bg: &[f64; 4]) -> (f64, usize, usize, usize) {
    let mut best = (0.0, 0, 0, 0);
    let (n, m) = (l.len(), r.len());
    // walk each diagonal; matches earn their information, a mismatch costs 3.5
    for d in 0..n + m - 1 {
        let (mut i, mut j) = if d < n { (n - 1 - d, 0) } else { (0, d + 1 - n) };
        let (mut s, mut i0, mut j0) = (0.0, i, j);
        while i < n && j < m {
            let (a, b) = (l[i], r[j]);
            if a == b && a < 4 { if s <= 0.0 { s = 0.0; i0 = i; j0 = j; } s += -ln(bg[a as usize]); } else { s -= 3.5; }
            i += 1; j += 1;
            if s <= best.0 { continue; }
            let gap = (n - pad).abs_diff(i) as f64 * 0.5 + (j0 as f64 - pad as f64).abs() * 0.12;
            if s - gap > best.0 { best = (s - gap, i - i0, i, j0); }
        }
    }
    best
}

#[derive(Default, Clone, Debug)]
struct Retro { v: f64, len: usize, tail: f64, unit: usize, box_ab: f64, head: Option<&'static str>, trunc: f64 }

/// Score in nats of a sequence start for being a tail (runs of A, or of a short repeated unit),
/// and where the tail stops.
fn tail_run(s: &[u8], unit: Option<&[u8]>, bg: &[f64; 4]) -> (f64, usize) {
    let (mut t, mut best, mut at) = (0.0, 0.0, 0);
    let mut miss = 0;
    for (i, &b) in s.iter().enumerate() {
        if b > 3 { break; }
        let want = match unit { None => 0, Some(u) => u[i % u.len()] };
        t += if b == want { ln(0.88 / bg[b as usize]) } else { miss += 1; ln(0.12 / (1.0 - bg[want as usize])) };
        if t > best { best = t; at = i + 1; }
        if t < best - 5.0 || miss > 8 { break; }
    }
    (best, at)
}

const S7SL: &[u8] = b"GCCGGGCGCGGTGGCGCGTGCCTGTAGTCCCAGCTACTCGGGAGGCTGAGGTGGGAGGATCGCTTGAGCCCAGGAGTTC";
const S5S: [&[u8]; 2] = [b"GTCTACGGCCATACCACCCTGAACGCGCCCGATCTCGTCTGATCTCGGAAGCTAAGCAGGGTCGGGCCTGGTTAGTACTTGGATGGGAGACC",
    b"GGATGCGATCATACCAGCACTAATGCACCGGATCCCATCAGAACTCCGCAGTTAAGCGTGCTTGGGCGAGAGTAGTACTAGGATGGGTGACC"];

/// Log-odds of RNA polymerase III boxes A and B at their usual spacing near the start.
fn boxes(s: &[u8], bg: &[f64; 4]) -> f64 {
    let mut best = f64::MIN;
    for a in 0..s.len().saturating_sub(50).min(30) {
        let sa = motif(&s[a..], "TRGYNNARBGG", bg, 0.85);
        if sa < 1.0 { continue; }
        for gap in 26..=56 {
            let b = a + 11 + gap;
            if b + 11 > s.len() { break; }
            let pg = if (30..=35).contains(&gap) { 0.11 } else if (38..=52).contains(&gap) { 0.018 } else { 0.006 };
            let pa: f64 = if (4..=15).contains(&a) { 0.07 } else { 0.012 };
            best = best.max(sa + motif(&s[b..], "GGTTCRANYCY", bg, 0.85) + ln(pg) + ln(pa));
        }
    }
    best.max(0.0)
}

impl Ctx<'_, '_> {
    /// Signals of target-primed reverse transcription with the tail at the right end (or at the left
    /// end, read on the other strand, when `flip`).
    fn retro(&self, copies: &[Cp], idx: &[usize], el: &Edge, er: &Edge, cons: &[u8], bg0: &[f64; 4], flip: bool) -> Retro {
        let mut o = Retro::default();
        let bg = if flip { [bg0[3], bg0[2], bg0[1], bg0[0]] } else { *bg0 };
        let (q3, q5) = if flip { (el.q, er.q) } else { (er.q, el.q) };
        let len = (er.q - el.q).max(1);
        let use_: Vec<&Copy> = idx.iter().map(|&i| &copies[i]).filter(|c| if flip { c.l } else { c.r }).map(|c| c.c).take(120).collect();
        let strand = |s: Vec<u8>| if flip { s.iter().map(|&c| comp(c)).collect() } else { s };
        // sequences read along the element strand, from 20 bases inside the 3' end outwards
        let after: Vec<Vec<u8>> = use_.iter().map(|c| strand(self.out(c, !flip, q3, -20, 60))).collect();
        // each copy starts where its own alignment starts (truncated copies are the rule)
        const PAD: usize = 6;
        let before: Vec<Vec<u8>> = use_.iter().map(|c| {
            let near = self.reach(c, flip, q5).0 >= -20;
            let q = if near { q5 } else if flip { c.qe as i32 } else { c.qs as i32 };
            let mut s = strand(self.out(c, flip, q, -(PAD as i32), 26));
            s.reverse(); s
        }).collect();
        let n = use_.len();
        if n < 2 { return o; }
        // tail: poly-A, or a repeated unit taken from the consensus end
        let mut tails: Vec<(f64, usize)> = vec![(0.0, 0); n];
        let med = |v: &[(f64, usize)]| { let mut x: Vec<f64> = v.iter().map(|t| t.0).collect(); x.sort_by(f64::total_cmp); x[x.len() / 2] };
        let best_tail = |unit: Option<&[u8]>| -> Vec<(f64, usize)> {
            after.iter().map(|s| (6..26).map(|i| { let (t, e) = tail_run(&s[i..], unit, &bg); (t - 0.15 * (i as f64 - 20.0).abs(), i + e) }).fold((0.0, 20), |a, b| if b.0 > a.0 { b } else { a })).collect()
        };
        let t = best_tail(None);
        let m = med(&t);
        // half of the copies have a run at least this good; background sequence reaches about 2.5
        if m > 3.5 { o.tail = ((m - 2.5) * 1.2).min(12.0); o.unit = 1; tails = t; }
        let e3: Vec<u8> = if flip { revcomp(&cons[..cons.len().min(40)]) } else { cons[cons.len().saturating_sub(40)..].to_vec() };
        for p in 2..=6usize {
            for back in 0..p {
                if e3.len() < 3 * p + back { continue; }
                let u = &e3[e3.len() - back - p..e3.len() - back];
                if u.iter().any(|&c| c > 3) || u.iter().all(|&c| c == u[0]) { continue; }
                // the unit must recur in the consensus end itself
                let rec = (0..2 * p).filter(|&i| e3[e3.len() - back - p - 1 - i] == u[p - 1 - i % p]).count();
                if rec * 10 < 2 * p * 9 { continue; }
                let t = best_tail(Some(u));
                let m = med(&t);
                let v = if u.contains(&1) || u.contains(&2) { (m - 3.0).min(10.0) } else { ((m - 4.0) * 0.8).min(4.0) };
                if v > o.tail + 1.0 { o.tail = v; o.unit = p; tails = t; }
            }
        }
        // variable-length duplication next to each copy, against flanks of other copies
        let r: Vec<Vec<u8>> = after.iter().zip(&tails).map(|(s, t)| { let e = if o.unit > 0 { t.1.max(8) } else { 20 }; let e = e.min(48); s[e - PAD..(e + 28).min(s.len())].to_vec() }).collect();
        // where the consensus merely runs out of copies, those reaching its start go on beyond it
        let e5 = if flip { er.llr } else { el.llr };
        let ends: Vec<usize> = (0..n).filter(|&i| e5 >= 6.0 || self.reach(use_[i], flip, q5).0 < -20).collect();
        let (n, before, r): (usize, Vec<_>, Vec<_>) = (ends.len(), ends.iter().map(|&i| before[i].clone()).collect(), ends.iter().map(|&i| r[i].clone()).collect());
        let shift = |i: usize, s: usize| (i + s) % n;
        let w: Vec<(f64, usize, usize, usize)> = (0..n).map(|i| shared_word(&before[if self.repair { shift(i, 1) } else { i }], &r[i], PAD, &bg)).collect();
        let sh = n.saturating_sub(1).min(6);
        let mut null: Vec<f64> = vec![];
        for s in 1..=sh { for i in 0..n { null.push(shared_word(&before[shift(i, s + usize::from(self.repair && n > 2))], &r[i], PAD, &bg).0); } }
        null.sort_by(f64::total_cmp);
        let nn = null.len();
        let mut cut = 0.0;
        for t in if n < 2 { [1e9; 7] } else { [7.0, 8.0, 9.0, 10.5, 12.0, 14.0, 17.0] } {
            let c = nn - null.partition_point(|&x| x < t);
            // the chance rate falls by e per nat; small samples cannot show rates this low
            let p0 = ((c as f64 + 0.3) / (nn as f64 + 0.3)).max(300.0 * (-t as f64).exp()).max(1e-3);
            let v = binom(w.iter().filter(|x| x.0 >= t).count() as f64, n as f64, p0) - 2.0;
            if v > o.v { o.v = v; cut = t; }
        }
        if o.v > 0.0 {
            // lengths concentrated on one value point to a transposase, not to target priming
            let mut h = [0f64; 40];
            let hits: Vec<&(f64, usize, usize, usize)> = w.iter().filter(|x| x.0 >= cut).collect();
            for x in &hits { h[x.1.min(39)] += 1.0; }
            let m = hits.len() as f64;
            let ll: f64 = (0..40).filter(|&k| h[k] > 0.0).map(|k| h[k] * (retro_len(k) - ln((h[k] + 0.5) / (m + 1.0)))).sum();
            let mut l: Vec<usize> = hits.iter().map(|x| x.1).collect();
            l.sort_unstable();
            o.len = l[l.len() / 2];
            o.v += ll + 0.5 * m.min(6.0);
            // L1-type endonucleases leave duplications that begin Y|AA
            let aa: f64 = w.iter().zip(&before).filter(|x| x.0.0 >= cut && x.0.2 > x.0.1).map(|(x, s)| motif(&s[x.2 - x.1 - 1..], "YAA", &bg, 0.8)).sum::<f64>() / m;
            o.v += (aa * m.min(4.0) * 0.6).max(0.0);
        }
        // truncated starts with intact 3' ends, far more often than the reverse
        let (mut a, mut b) = (0f64, 0f64);
        for &i in idx {
            let c = copies[i].c;
            let (r3, r5) = (self.reach(c, !flip, q3).0 >= -25, self.reach(c, flip, q5).0 >= -25);
            if r3 && !r5 { a += 1.0; } else if r5 && !r3 { b += 1.0; }
        }
        if a > b { o.trunc = (binom(a, a + b, 0.5) - 1.0).clamp(0.0, 12.0) * ((len as f64) / 400.0).min(1.0); }
        // promoter-derived head
        let h: Vec<u8> = if flip { revcomp(&cons[cons.len().saturating_sub(170)..]) } else { cons[..cons.len().min(170)].to_vec() };
        o.box_ab = boxes(&h, &bg);
        for (name, refs) in [("SINE/7SL", &[S7SL][..]), ("SINE/5S", &S5S[..])] {
            for s in refs {
                let q = encode(s);
                let a = with_buf(|bf| local(&q, &h, &self.f.sc, bf));
                if a.qs < 25 && a.ts < 25 && a.score > 260 { o.head = Some(name); }
            }
        }
        o
    }
}

// ---- Helitron --------------------------------------------------------------------------------

/// Log-odds of a hairpin shortly before a 3' end (the end itself excluded: `s` ends at CTRR), with
/// its offsets from the end of `s`.
fn hairpin(s: &[u8]) -> (f64, usize, usize) {
    let mut best = (-0.4, 0, 0);
    let n = s.len();
    for sp in 2..=15usize {
        for loop_ in 2..=8usize {
            for stem in 5..=12usize {
                if sp + 2 * stem + loop_ > n { break; }
                let e = n - sp;
                let (mut pair, mut gc, mut mm) = (0f64, 0f64, 0f64);
                for i in 0..stem {
                    let (a, b) = (s[e - 1 - i], s[e - 2 * stem - loop_ + i]);
                    if a < 4 && b < 4 && a == 3 - b { pair += 1.0; if a == 1 || a == 2 { gc += 1.0; } } else { mm += 1.0; }
                }
                let v = pair + gc - 3.0 * mm;
                // share of curated tails and of shuffled ones reaching each score (dna.md, 3.2)
                let l = if v >= 15.0 { 4.6 } else if v >= 13.0 { 3.8 } else if v >= 11.0 { 3.0 } else if v >= 9.0 { 1.2 } else { continue };
                if l > best.0 { best = (l, sp, 2 * stem + loop_); }
            }
        }
    }
    best
}

// ---- the examination -------------------------------------------------------------------------

/// Establish ends, orientation and class of a family. `mask` must hold tandem and simple repeats
/// only, not earlier families: copies more than half masked are ignored, because arrays imitate
/// duplications, whereas insertion into another repeat is good evidence.
pub fn examine(f: &Finder, fam: &Family, mask: &Mask) -> Termini { examine_with(f, fam, mask, false) }

/// As `examine`; with `repair` the 5' flank of every copy is exchanged for that of another copy,
/// which leaves everything but the TSDs intact (a null for calibration).
pub fn examine_with(f: &Finder, fam: &Family, mask: &Mask, repair: bool) -> Termini { examine_from(f, fam, mask, repair, 0) }

/// `depth` counts how often the consensus has been halved or extended already; both can alternate
/// without end on sequence with internal repeats.
fn examine_from(f: &Finder, fam: &Family, mask: &Mask, repair: bool, depth: usize) -> Termini {
    let cut = examine_at(f, fam, mask, repair, depth, true);
    // giving up a large part of the consensus takes more than frequent fragments (solo LTRs, for
    // one): the short version must have a class of its own, and the long one none or far weaker
    let n = fam.cons.len() as i32;
    if cut.new_start.max(-cut.new_end) <= 300.min(n / 2) { return cut; }
    let whole = examine_at(f, fam, mask, repair, depth, false);
    if cut.class.is_some() && (whole.class.is_none() || cut.score > whole.score + 20.0) { cut } else { whole }
}

/// Extend a consensus whose copies go on agreeing beyond its ends, and recruit copies again. Returns
/// the bases added on each side as well.
fn regrow(f: &Finder, fam: &Family, mask: &Mask, left: bool, right: bool) -> Option<(Family, i32, i32)> {
    let n = fam.cons.len() as u32;
    let inner = 24.min(n / 3);
    let mut cons = fam.cons.clone();
    let mut add = [0i32; 2];
    for r in [true, false] {
        if !(if r { right } else { left }) { continue; }
        let q = if r { n - inner } else { inner };
        let a: Vec<(u32, bool)> = fam.copies.iter().filter(|c| c.qs + 8 <= q && c.qe >= q + 8).take(48).map(|c| (c.locate(q), c.rev)).collect();
        if a.len() < 3 { continue; }
        let (x, b) = f.grow_side(&a, r, MAX_REGROW, Some(mask), &GrowOpts::default());
        // agreement without end is a duplicated region
        if !b.sharp || x.len() as u32 <= inner + 10 { continue; }
        add[usize::from(r)] = x.len() as i32 - inner as i32;
        if r { cons.truncate(q as usize); cons.extend(x); } else { let mut v = x; v.reverse(); v.extend_from_slice(&cons[q as usize..]); cons = v; }
    }
    if add == [0, 0] { return None; }
    let (copies, searched) = f.search(&cons, Some(mask), &SearchOpts { max_seeds: 100_000, ..Default::default() });
    if copies.len() < 3 { return None; }
    Some((Family { cons, copies, searched, left: fam.left, right: fam.right }, add[0], add[1]))
}

/// Copies free of tandem repeats, longest first; of very many a sample spread over all lengths and
/// dominated by complete copies.
fn sample<'a>(f: &Finder, copies: &'a [Copy], mask: &Mask) -> Vec<Cp<'a>> {
    let clean = |c: &&Copy| { let w = Iv::new(c.iv.s.saturating_sub(25), (c.iv.e + 25).min(f.g.span() as u32)); mask.frac(w) < 0.5 };
    let mut all: Vec<Cp> = copies.iter().filter(clean).map(|c| Cp { c, l: false, r: false }).collect();
    all.sort_by_key(|c| (std::cmp::Reverse(c.c.qe - c.c.qs), -c.c.score, c.c.iv.s));
    if all.len() > 3 * MAX_COPIES {
        let k = all.len();
        let mut i = 0;
        all.retain(|_| { i += 1; i <= 2 * MAX_COPIES || (i * MAX_COPIES / k) != ((i - 1) * MAX_COPIES / k) });
    }
    all
}

/// One examination; `shrink` allows ends inside the consensus where nearly all copies stop.
fn examine_at(f: &Finder, fam: &Family, mask: &Mask, repair: bool, depth: usize, shrink: bool) -> Termini {
    let n = fam.cons.len() as i32;
    let mut out = Termini { cons: fam.cons.clone(), ..Default::default() };
    if n < 30 || fam.copies.len() < 2 { return out; }
    if depth < 2 { if let Some(t) = dimer(f, fam, mask, repair, depth + 1) { return t; } }
    let cx = Ctx { f, n, repair };
    let mut all = sample(f, &fam.copies, mask);
    if all.len() < 2 { return out; }
    let (mut ql, mut qr) = if !shrink || direct_repeat(&fam.cons, &f.sc).is_some() { (0, n) } else { (cx.start_edge(&all, false), cx.start_edge(&all, true)) };
    if qr - ql < 30 { ql = 0; qr = n; }
    let (mut el, mut er) = (Edge::default(), Edge::default());
    let mut keep_: Vec<usize> = vec![];
    for round in 0..2 {
        let v: Vec<Cp> = if round == 0 { all.iter().map(|c| Cp { c: c.c, l: true, r: true }).collect() } else { keep_.iter().map(|&i| Cp { c: all[i].c, l: true, r: true }).collect() };
        // with too few independent copies the first impression stands, without support
        for (e, right, q) in [(&mut el, false, ql), (&mut er, true, qr)] {
            let x = cx.edge(&v, right, q);
            if round == 0 || x.at_risk > 0 { *e = x; } else { (e.llr, e.at_risk, e.ended) = (0.0, 0, 0); }
        }
        if er.q - el.q < 30 { el = Edge { q: ql, ..Default::default() }; er = Edge { q: qr, ..Default::default() }; }
        ql = el.q; qr = er.q;
        if round == 0 {
            if (el.open || er.open) && depth < 2 {
                if let Some((g, a, b)) = regrow(f, fam, mask, el.open, er.open) {
                    let mut t = examine_at(f, &g, mask, repair, depth + 1, shrink);
                    t.new_start -= a; t.new_end += b;
                    return t;
                }
            }
            for c in &mut all { c.l = cx.reach(c.c, false, ql).0 >= -20; c.r = cx.reach(c.c, true, qr).0 >= -20; }
            keep_ = cx.independent(&all, ql, qr);
        }
    }
    let ix: Vec<usize> = keep_.clone();
    let full: Vec<&Copy> = ix.iter().map(|&i| &all[i]).filter(|c| c.l && c.r).map(|c| c.c).take(MAX_COPIES).collect();
    out.ev.independent = ix.len() as u32;
    out.ev.full_length = full.len() as u32;
    out.ev.edge5_llr = el.llr as f32;
    out.ev.edge3_llr = er.llr as f32;

    // consensus with a margin on each side; terminal bases are called from the columns
    let pad = OUT;
    let mut wide: Vec<u8> = Vec::with_capacity((qr - ql + 2 * pad) as usize);
    let col = |e: &Edge, j: i32| e.cols.get((j + IN) as usize).copied().unwrap_or(N);
    for q in ql - pad..qr + pad {
        let (a, b) = (ql - 1 - q, q - qr); // outward columns
        let old = if q >= 0 && q < n { fam.cons[q as usize] } else { N };
        let c = if a >= -8 || q < 0 { col(&el, a) } else if b >= -8 || q >= n { col(&er, b) } else { N };
        wide.push(if c < 4 { c } else { old });
    }
    let len = qr - ql;
    let start = |dl: usize| (pad + dl as i32 - S) as usize; // index in `wide` of the shifted ends
    let end = |dr: usize| (pad + len + dr as i32 - S) as usize;

    // flanks and their composition
    let lf: Vec<Vec<u8>> = full.iter().map(|c| cx.row(c, ql - S - K as i32, ql + S)).collect();
    let mut rf: Vec<Vec<u8>> = full.iter().map(|c| cx.row(c, qr - S, qr + S + K as i32)).collect();
    if repair && !rf.is_empty() { rf.rotate_left(1); }
    let mut bg = [2f64; 4];
    for c in ix.iter().map(|&i| &all[i]).take(100) {
        if c.l { for b in cx.row(c.c, ql - 80, ql - 12) { if b < 4 { bg[b as usize] += 1.0; } } }
        if c.r { for b in cx.row(c.c, qr + 12, qr + 80) { if b < 4 { bg[b as usize] += 1.0; } } }
    }
    let t: f64 = bg.iter().sum();
    for b in &mut bg { *b = (*b / t).clamp(0.08, 0.6); }
    let tsd = Tsd::new(lf, rf, bg);

    // how often fixed target sites flank the copies
    let sites: Vec<(usize, Vec<Vec<u8>>, Vec<f64>)> = SUPS.iter().enumerate().filter(|u| !u.1.target.is_empty()).map(|(i, u)| {
        let set: Vec<Vec<u8>> = u.target.iter().map(|s| encode(s.as_bytes())).collect();
        let v = (0..NS * NS).map(|i| tsd.target(i / NS, i % NS, &set)).collect();
        (i, set, v)
    }).collect();

    // terminal repeats of the consensus
    let rc = revcomp(&wide);
    let tight = strict(&f.sc);
    let mut tirs = vec![0f64; NS * NS];
    let lim = 400.min(len as usize * 2 / 3);
    for dl in 0..NS { for dr in 0..NS {
        let (s, e) = (start(dl), end(dr));
        if e < s + 40 { continue; }
        let r0 = wide.len() - e;
        tirs[dl * NS + dr] = anchored(&wide[s..(s + lim).min(e)], &rc[r0..(r0 + lim).min(wide.len() - s)], &tight).0;
    } }
    let tdr = direct_repeat(&wide[start(S as usize)..end(S as usize)], &f.sc);
    let lost = if full.len() >= 8 { -2.5 } else { -1.2 }; // no TSD found although the class makes one
    let mut hyps: Vec<Hyp> = vec![];

    // cut-and-paste superfamilies and LTR elements; two ends that no two insertions have together do
    // not belong to one element
    let apart = if full.len() < 2 { -25.0 } else if full.len() < 3 { -3.0 } else { 0.0 };
    let m5: Vec<Vec<f64>> = SUPS.iter().map(|s| (0..NS).map(|d| log_mean_exp(s.motifs.iter().map(|m| motif(&wide[start(d)..], m, &bg, 0.88)))).collect()).collect();
    let rbg = [bg[3], bg[2], bg[1], bg[0]];
    let m3: Vec<Vec<f64>> = SUPS.iter().map(|s| (0..NS).map(|d| log_mean_exp(s.motifs.iter().map(|m| motif(&rc[wide.len() - end(d)..], m, &rbg, 0.88)))).collect()).collect();
    for dl in 0..NS { for dr in 0..NS {
        let (a, b) = (dl as i32 - S, dr as i32 - S);
        if end(dr) < start(dl) + 40 { continue; }
        // `t` shared target bases next to the element extend the similarity beyond its end
        let place = |t: i32| -drift(a.abs().min((a - t).abs())) - drift(b.abs().min((b + t).abs()));
        let tir = tirs[dl * NS + dr];
        for (i, s) in SUPS.iter().enumerate() {
            let (x, y) = (m5[i][dl], m3[i][dr]);
            // either an inverted repeat with one informative motif, or two separate motif matches
            let ends = (tir + 0.5 * (x + y) + ln(s.tir)).max(x + y + ln(1.0 - s.tir));
            let mut ts = (lost, 0usize);
            for &(k, p) in s.tsd {
                let mut v = tsd.at(dl, dr, k) + ln(p);
                if let Some((_, set, at)) = sites.iter().find(|z| z.0 == i) {
                    // a conserved site is shared by all copies, so it is one observation however many
                    // copies there are: seen in the copies or, for old families, in the consensus
                    let cons = set.iter().any(|t| *t == wide[start(dl) - k..start(dl)]) && set.iter().any(|t| *t == wide[end(dr)..end(dr) + k]);
                    let frac = at[dl * NS + dr].max(if cons { 0.45 } else { 0.0 });
                    let p0: f64 = set.iter().map(|t| t.iter().map(|&c| bg[c as usize] * bg[c as usize]).product::<f64>()).sum();
                    v += if frac > 0.2 { -ln(p0) * (frac * 1.6).min(1.0) } else { -3.0 };
                } else if tsd.at(dl, dr, k) <= 0.0 { continue; }
                if v > ts.0 { ts = (v, k); }
            }
            let t = if s.target.is_empty() { 0 } else { s.tsd[0].0 as i32 };
            let v = s.prior + ends + ts.0 + place(t) + apart;
            keep(&mut hyps, Hyp { class: s.name, s: v, dl, dr, k: ts.1, tsd: ts.0, flip: false, tir, notes: vec![], var: false });
        }
        // a transposon of no recognisable superfamily: any TSD length, no motif
        let (k, v) = (2..=K).map(|k| (k, tsd.at(dl, dr, k))).fold((0, 0.0), |a, b| if b.1 > a.1 { b } else { a });
        let place0 = place(0);
        let any = if v > 0.0 { v + ln(0.08) } else { lost };
        keep(&mut hyps, Hyp { class: "DNA/Unknown", s: -1.0 + tir + ln(0.6) + any + place0 + apart, dl, dr, k: if v > 0.0 { k } else { 0 }, tsd: v, flip: false, tir, notes: vec![], var: false });
        // LTR retrotransposon or solo LTR
        let s = &wide[start(dl)..end(dr)];
        let (h, e) = (s, &s[s.len() - 3..]);
        // nine families in ten have TG..CA, mostly within TGT..RYA or ACA
        let tg = ln(0.9 * (motif(h, "TG", &bg, 0.98) + motif(e, "NCA", &bg, 0.98) + motif(h, "NNT", &bg, 0.75) + motif(e, "A", &bg, 0.75)).exp() + 0.1);
        let (k, v) = [(5, 0.93), (4, 0.05), (6, 0.02)].iter().map(|&(k, p)| (k, tsd.at(dl, dr, k), p)).filter(|x| x.1 > 0.0).map(|x| (x.0, x.1 + ln(x.2))).fold((0, lost), |a, b| if b.1 > a.1 { b } else { a });
        let mut note = vec![];
        // most LTRs extend TG..CA to an inverted repeat of 3 to 8 bases
        let mut z = v + tg + place0 + tir.min(6.0);
        // two copies of a common element side by side, or a tandem repeat, show the same pair; but only
        // what was inserted as one piece has one duplication around both
        if let Some((_, l)) = tdr { if k > 0 { z += 10.0; note.push(format!("terminal direct repeat {l}")); } } else { note.push("solo LTR".into()); }
        if s.len() < 80 { z -= 4.0; }
        keep(&mut hyps, Hyp { class: "LTR/Unknown", s: z + apart, dl, dr, k, tsd: v, flip: false, tir: 0.0, notes: note, var: false });
    } }
    let top_tsd = (0..NS * NS * (K + 1)).map(|i| tsd.llr[i]).fold(0f32, f32::max) as f64;

    // Helitron: fixed end motifs between A and T, no TSD
    let mut hp = (0.0, 0, 0);
    // the A and the T it lies between are shared by all copies and look like part of the element
    let near = |d: i32, t: i32| drift(d.abs().min((d - t).abs()));
    // one end of a CACTA or hAT element happens to satisfy the end motifs as well
    let other = ["CACTACWASAA", "YAGRGNTGG"].iter().any(|m| (0..NS).any(|d| motif(&wide[start(d)..], m, &bg, 0.88).max(motif(&rc[wide.len() - end(d)..], m, &rbg, 0.88)) > 5.5));
    for flip in [false, true] {
        let (w, b): (&[u8], [f64; 4]) = if flip { (&rc, rbg) } else { (&wide, bg) };
        for x in 0..NS { for y in 0..NS {
            let (s, e) = if flip { (w.len() - end(y), w.len() - start(x)) } else { (start(x), end(y)) };
            if e < s + 100 || s < 1 || e >= w.len() { continue; }
            let m = motif(&w[s..], "TC", &b, 0.93) + motif(&w[e - 4..], "CTRR", &b, 0.93) + motif(&w[s - 1..], "A", &b, 0.9) + motif(&w[e..], "T", &b, 0.9)
                + ln(0.6 + 0.4 * motif(&w[s + 2..], "TMTAYTA", &b, 0.8).exp()) + (motif(&w[e - 4..], "CTAG", &b, 0.8) - motif(&w[e - 4..], "CTRR", &b, 0.93)).clamp(-0.5, 0.5);
            if m < 4.0 { continue; }
            let h = hairpin(&w[(e - 4).saturating_sub(45)..e - 4]);
            let (dl, dr) = (x, y);
            let v = apart + m + h.0 + ln(0.5) - near(x as i32 - S, 1) - near(y as i32 - S, -1) - 0.7 * (top_tsd - 6.0).max(0.0) - 0.7 * (tirs[dl * NS + dr] - 4.0).max(0.0) - if tdr.is_some() { 8.0 } else { 0.0 }
                - if other { 6.0 } else { 0.0 } + (el.llr.min(er.llr) - 6.0).clamp(-6.0, 0.0);
            let better = hyps.iter().find(|z| z.class == "RC/Helitron").is_none_or(|z| v > z.s);
            if better { hp = h; }
            keep(&mut hyps, Hyp { class: "RC/Helitron", s: v, dl, dr, k: 0, tsd: 0.0, flip, tir: 0.0, notes: vec![], var: false });
        } }
    }

    for flip in [false, true] {
        let w = &wide[pad as usize..(pad + len) as usize];
        let v = helitron2(&if flip { revcomp(w) } else { w.to_vec() });
        if v < 4.0 { continue; }
        let v = v - 0.7 * (top_tsd - 6.0).max(0.0) - if tdr.is_some() { 8.0 } else { 0.0 } + (el.llr.min(er.llr) - 6.0).clamp(-6.0, 0.0);
        hp = (0.0, 0, 0);
        keep(&mut hyps, Hyp { class: "RC/Helitron", s: v, dl: S as usize, dr: S as usize, k: 0, tsd: 0.0, flip, tir: 0.0, notes: vec!["subterminal inverted repeat (Helitron2)".into()], var: false });
    }

    // non-LTR retrotransposons
    let core = &wide[pad as usize..(pad + len) as usize];
    for flip in [false, true] {
        let r = cx.retro(&all, &ix, &el, &er, core, &bg, flip);
        let base = r.v.max(lost) + r.tail + ln(0.5);
        // an A-rich end or uneven coverage is common in any fragment: two different signals are needed
        let boxed = r.box_ab >= 5.0 || r.head.is_some();
        let sine_ok = if (r.v >= 4.0 && (r.tail > 0.0 || boxed)) || (boxed && r.tail >= 6.0 && r.unit == 1 && (r.box_ab >= 7.0 || r.head.is_some())) { 0.0 } else { -12.0 };
        let (e5, e3) = if flip { (er.llr, el.llr) } else { (el.llr, er.llr) };
        // without a significant TSD, at least a trace of one with a plausible length
        let hint = (10..=22).contains(&r.len) && r.v > -3.0;
        let one_sided = r.tail >= 9.0 && e3 >= 9.0 && e5 < 0.75 * e3 && len > 300;
        let line_ok = if (r.v >= 4.0 && r.tail > 0.0) || (hint && (one_sided || (r.tail >= 7.0 && r.trunc >= 5.0 && len > 300))) { 0.0 } else { -14.0 };
        let c = S as usize;
        let mut notes = vec![];
        if r.tail > 0.0 { notes.push(if r.unit == 1 { "poly-A tail".to_string() } else { format!("tail of period {}", r.unit) }); }
        if r.v > 3.0 { notes.push(format!("variable TSD, median {}", r.len)); }
        // complete 5' ends that coincide distinguish short SINEs from truncated LINEs
        let l = len as f64;
        let short = if l < 90.0 { -2.0 } else if l <= 450.0 { 0.0 } else if l <= 750.0 { -2.5 } else { -12.0 };
        let sine = base + sine_ok + short + (e5 - 6.0).clamp(-6.0, 0.0) + (r.box_ab * 0.9).min(9.0) - 0.4 * r.trunc - if r.box_ab < 3.0 && r.head.is_none() { 1.5 } else { 0.0 } + if r.head.is_some() { 8.0 } else { 0.0 };
        let name = r.head.unwrap_or(if r.box_ab >= 5.0 { "SINE/tRNA" } else { "SINE/Unknown" });
        let mut nn = notes.clone();
        if r.box_ab >= 5.0 { nn.push("pol III boxes A and B".into()); }
        keep(&mut hyps, Hyp { class: name, s: sine, dl: c, dr: c, k: r.len, tsd: r.v, flip, tir: 0.0, notes: nn, var: true });
        let long = if l < 200.0 { -5.0 } else if l < 450.0 { -2.5 } else { 0.0 };
        // a fragment of a LINE has a 3' end only; without truncated copies little speaks for one
        // while the sequence of a short piece goes on in longer copies: a start shared by many is a true one
        let whole = if (90.0..=450.0).contains(&l) { (0.4 * (e5 - 10.0)).clamp(0.0, 15.0) } else { 0.0 };
        let line = base + line_ok + long - whole + r.trunc.min(6.0) - if r.trunc < 1.0 { 1.5 } else { 0.0 } - 0.5 * r.box_ab.min(6.0);
        if r.trunc > 1.0 { notes.push("5' truncated copies".into()); }
        keep(&mut hyps, Hyp { class: "LINE/Unknown", s: line, dl: c, dr: c, k: r.len, tsd: r.v, flip, tir: 0.0, notes, var: true });
    }
    hyps.sort_by(|a, b| b.s.total_cmp(&a.s).then(a.class.cmp(b.class)));
    let best = decide(&mut out, &hyps);
    // without a class, a convincing duplication still fixes the ends; failing that the change-points do
    let h = match best { Some(h) => Some(h), None => hyps.iter().filter(|h| !h.var && h.tsd >= 12.0).max_by(|a, b| a.s.total_cmp(&b.s)) };
    let c = S as usize;
    let (dl, dr) = h.map_or((c, c), |h| (h.dl, h.dr));
    let (s, e) = (start(dl), end(dr));
    out.new_start = ql + dl as i32 - S;
    out.new_end = qr + dr as i32 - S - n;
    // columns no copy covers hold no information
    let cut = |v: &[u8]| v.iter().map(|&c| if c > 3 { 0 } else { c }).collect::<Vec<u8>>();
    out.cons = cut(&wide[s..e]);
    if let Some(h) = h { out.ev.tsd_len = h.k as u8; out.ev.tsd_llr = h.tsd as f32; }
    let len = out.cons.len();
    if let Some(h) = best {
        out.flipped = h.flip;
        if h.flip { out.cons = revcomp(&out.cons); }
        out.ev.notes.extend(h.notes.iter().cloned());
        if h.class.starts_with("DNA/") && h.tir > 4.0 {
            let half = len / 2;
            let (_, x) = anchored(&out.cons[..half], &revcomp(&out.cons)[..half], &tight);
            out.ev.tir_len = x.q as u32;
            out.parts = vec![(Part::Tir5, 0, x.q as u32), (Part::Tir3, (len - x.t) as u32, len as u32)];
        }
        if h.class.starts_with("DNA/") && len <= 800 { out.ev.notes.push("MITE".into()); }
        if h.class == "LTR/Unknown" {
            if let Some((a, l)) = direct_repeat(&out.cons, &f.sc) {
                out.ev.ltr_len = l;
                out.parts = vec![(Part::Ltr5, 0, a), (Part::Internal, a, len as u32 - l), (Part::Ltr3, len as u32 - l, len as u32)];
            }
        }
        if h.class == "RC/Helitron" && hp.0 > 0.0 && len > hp.1 + hp.2 + 4 { let e = len - 4 - hp.1; out.parts.push((Part::Hairpin, (e - hp.2) as u32, e as u32)); }
        if h.var {
            let r: Vec<u8> = out.cons.iter().rev().take(60).copied().collect();
            let t = tail_run(&r, None, &[0.3, 0.2, 0.2, 0.3]).1;
            if t >= 5 { out.parts.push((Part::Tail, (len - t) as u32, len as u32)); }
        }
    }
    // Class calls: share found correct on planted families and on rice against its curated library,
    // by score. Without a class this only says how well both ends are supported.
    out.ev.confidence = if out.class.is_some() {
        (0.97 - 0.15 * (-(out.score - 5.5).max(0.0) / 8.0).exp()) * (1.0 - 0.1 * (-out.margin / 3.0).exp())
    } else {
        0.5 * (1.0 - (-el.llr.min(er.llr) as f32 / 10.0).exp())
    };
    out
}

/// Name the class if one model stands out, and record score, margin and runner-up.
fn decide<'h>(out: &mut Termini, hyps: &'h [Hyp]) -> Option<&'h Hyp> {
    let fam = |c: &str| if c.starts_with("SINE") { "SINE" } else if c.starts_with("DNA/") { "DNA" } else { &c[..c.len().min(3)] }.to_string();
    let best = hyps.first()?;
    let second = hyps.iter().find(|h| h.class != best.class && (!h.class.starts_with("SINE") || !best.class.starts_with("SINE")))?;
    let rival = hyps.iter().find(|h| fam(h.class) != fam(best.class));
    let over = rival.map_or(best.s, |r| best.s - r.s) as f32;
    out.score = best.s as f32;
    out.margin = (best.s - second.s) as f32;
    out.runner_up = Some((second.class.to_string(), second.s as f32));
    // a Helitron has little to show beyond its end motifs, and little is mistaken for them
    let need = if best.class == "RC/Helitron" { MIN_SCORE - 1.5 } else { MIN_SCORE };
    if out.score < need || over < MIN_MARGIN { return None; }
    if best.class.starts_with("DNA/") && (out.margin < if best.tsd < 6.0 { MIN_MARGIN + 2.0 } else { MIN_MARGIN } || best.class == "DNA/Unknown") {
        if best.tir < 6.0 { return None; }
        out.class = Some("DNA/Unknown".into());
        out.margin = over;
    } else { out.class = Some(best.class.to_string()); }
    Some(best)
}

// ---- ends shared between families --------------------------------------------------------------

/// Columns kept outside and inside an end when ends of different families are compared.
const EOUT: usize = 12;
const EIN: usize = 60;

/// One end of a family, read inwards from `EOUT` bases outside.
#[derive(Clone, Debug)]
pub struct End { pub model: usize, pub right: bool, pub llr: f64, pub s: Vec<u8> }

/// What the ends of families with an established class say about one end, or both ends of a family:
/// for each class, best first, the log-likelihood ratio (nats) that the end descends from one of
/// theirs, and the family with the most similar end.
#[derive(Clone, Debug, Default)]
pub struct Kin { pub class: Vec<(Class, f64)>, pub from: Option<usize>, top: f64 }

impl Kin {
    /// Class, score and lead of the best class over all others.
    pub fn best(&self) -> Option<(&str, f64, f64)> { self.class.first().map(|b| (b.0.as_str(), b.1, b.1 - self.class.get(1).map_or(0.0, |x| x.1))) }

    fn sort(&mut self) { self.class.sort_by(|a, b| b.1.total_cmp(&a.1).then(a.0.cmp(&b.0))); }

    /// The stronger of two ends for each class.
    fn join(&self, o: &Kin) -> Kin {
        let (mut k, o) = if self.top >= o.top { (self.clone(), o) } else { (o.clone(), self) };
        for x in &o.class { match k.class.iter_mut().find(|y| y.0 == x.0) { Some(y) => y.1 = y.1.max(x.1), None => k.class.push(x.clone()) } }
        k.sort();
        k
    }

    /// The best class at a level where it stands out: superfamily or, failing that, order.
    fn name(&self, min: f64) -> Option<Class> {
        let (c, s, lead) = self.best()?;
        if s < min { return None; }
        if lead >= SURE { return Some(c.to_string()); }
        let order = |c: &str| c.split('/').next().unwrap().to_string();
        let o = order(c);
        let rival = self.class.iter().find(|x| order(&x.0) != o).map_or(0.0, |x| x.1);
        (["DNA", "LTR"].contains(&o.as_str()) && s - rival >= SURE).then(|| format!("{o}/Unknown"))
    }
}

/// The ends of a family as its copies show them.
pub fn ends(f: &Finder, model: usize, cons: &[u8], copies: &[Copy], mask: &Mask) -> Vec<End> {
    let n = cons.len() as i32;
    if n < 40 || copies.len() < 3 { return vec![]; }
    let cx = Ctx { f, n, repair: false };
    let mut all = sample(f, copies, mask);
    let mut v = vec![];
    let (mut q, mut e) = ([0, n], [Edge::default(), Edge::default()]);
    for i in 0..2 { e[i] = cx.edge(&all, i == 1, q[i]); q[i] = e[i].q; }
    if q[1] - q[0] < 40 { return vec![]; }
    for c in &mut all { c.l = cx.reach(c.c, false, q[0]).0 >= -20; c.r = cx.reach(c.c, true, q[1]).0 >= -20; }
    let few: Vec<Cp> = cx.independent(&all, q[0], q[1]).into_iter().map(|i| Cp { c: all[i].c, l: true, r: true }).collect();
    for (i, right) in [(0, false), (1, true)] {
        let x = cx.edge(&few, right, q[i]);
        if x.at_risk == 0 || x.open { continue; }
        let s = (0..EOUT + EIN).map(|j| {
            let j = EOUT as i32 - 1 - j as i32; // outward column
            let b = x.cols.get((j + IN) as usize).copied().unwrap_or(N);
            let p = if right { x.q + j } else { x.q - 1 - j };
            let b = if b > 3 && p >= 0 && p < n { cons[p as usize] } else { b };
            if right { comp(b) } else { b }
        }).collect();
        v.push(End { model, right, llr: x.llr, s });
    }
    v
}

/// Log-odds (nats, corrected for the places tried) for the ends of a Helitron2 or Helentron: the
/// first 11 to 20 bases return as an inverted copy 22 to 45 bases before the other end, with a
/// hairpin behind it. `s` is the element in its own orientation. Of the consensi in Repbase 148 of
/// 2,202 Helitrons, and 18 of 123,453 others, score 5.5 or more: a likelihood ratio of about 6 nats.
fn helitron2(s: &[u8]) -> f64 {
    if s.len() < 150 { return 0.0; }
    let r = revcomp(&s[s.len() - 90..]);
    let mut bg = [2f64; 4];
    for &b in s[..30].iter().chain(&r) { if b < 4 { bg[b as usize] += 1.0; } }
    let t: f64 = bg.iter().sum();
    let pair = |i: usize, j: usize| {
        let (mut v, mut best, mut len) = (0.0, 0.0, 0);
        for (k, (&a, &b)) in s[i..i + 30].iter().zip(&r[j..j + 30]).enumerate() {
            v += if a == b && a < 4 { ln(0.93 * t / bg[a as usize]) } else { -2.5 };
            if v > best { best = v; len = k + 1; } else if v < best - 5.0 { break; }
        }
        (best, len)
    };
    // an inverted repeat at both very ends is another kind of transposon
    if (0..4).any(|i| (0..4).any(|j| pair(i, j).0 > 8.0)) { return 0.0; }
    let (mut best, mut at) = ((0.0, 0), 0);
    for i in 0..7 { for j in 22..46 { let p = pair(i, j); if p.0 > best.0 { best = p; at = j; } } }
    if !(10..=20).contains(&best.1) { return 0.0; }
    // the stem ends 8 to 30 bases before the end
    let tail = revcomp(&r[..at + 4]);
    let h = (6..at.saturating_sub(10)).map(|e| hairpin(&tail[..tail.len() - e]).0).fold(0.0, f64::max);
    if h <= 0.0 { return 0.0; }
    best.0 - 10.0 + h
}

/// Log-odds of an end (read inwards from column `i`) for being the 3' end of a Helitron: CTRR before
/// a T, and the hairpin.
fn helitron3(s: &[u8], i: usize, bg: &[f64; 4]) -> f64 {
    let m = motif(&s[i..], "YYAG", bg, 0.93) + motif(&s[i - 1..], "A", bg, 0.9);
    if m < 3.0 { return m; }
    m + hairpin(&revcomp(&s[i + 4..(i + 49).min(s.len())])).0
}

/// The first 20 bases from `i` in two bits each.
fn pack(s: &[u8], i: usize) -> u64 { s[i..i + 20].iter().fold(0, |x, &c| x << 2 | (c & 3) as u64) }

/// Compare ends with those of families of known class (`class[model]`). Ends of the same family are
/// not compared.
pub fn compare(query: &[End], known: &[End], class: &[&str], gc: f64) -> Vec<Kin> {
    use rayon::prelude::*;
    let words: Vec<[u64; 5]> = known.iter().map(|e| std::array::from_fn(|a| pack(&e.s, EOUT + a - 2))).collect();
    let all = [(1.0 - gc) / 2.0, gc / 2.0, gc / 2.0, (1.0 - gc) / 2.0];
    let p: f64 = 0.85;
    query.par_iter().map(|u| {
        // agreement is worth less where the sequence is made of few letters
        let mut bg = all.map(|x| 10.0 * x);
        for &c in &u.s[EOUT..EOUT + 30] { if c < 4 { bg[c as usize] += 1.0; } }
        let t: f64 = bg.iter().sum();
        let bg = bg.map(|x| x / t);
        let hit: Vec<f64> = bg.iter().map(|q| ln(p / q).max(0.1)).collect();
        let miss: Vec<f64> = bg.iter().map(|q| ln((1.0 - p) / (1.0 - q)).min(-1.0)).collect();
        let mut by: std::collections::BTreeMap<&str, f64> = Default::default();
        let mut from = (0.0, None);
        let own: [u64; 19] = std::array::from_fn(|d| pack(&u.s, EOUT + d - 8));
        for (e, w) in known.iter().zip(&words) {
            if e.model == u.model { continue; }
            let mut t = 0.0;
            for (a, y) in w.iter().enumerate() { for (d, x) in own.iter().enumerate() {
                // most pairs share nothing: look at the first 12 and 20 bases before aligning
                let z = x ^ y;
                let z = !(z | z >> 1) & 0x55_5555_5555;
                if z.count_ones() < 12 && (z >> 16).count_ones() < 8 { continue; }
                let (d, i, j) = (d as i32 - 8, EOUT + d - 8, EOUT + a - 2);
                let (mut s, mut best) = (0.0, 0.0);
                for (x, y) in u.s[i..].iter().zip(&e.s[j..]) {
                    if *x > 3 || *y > 3 { s -= 0.5; } else { s += if x == y { hit[*x as usize] } else { miss[*x as usize] }; }
                    if s > best { best = s; } else if s < best - 6.0 { break; }
                }
                let v = best - drift(d);
                if v > 3.0 { t += v.exp(); }
                if v > from.0 { from = (v, Some(e.model)); }
            } }
            if t > 0.0 { *by.entry(class[e.model]).or_default() += t; }
        }
        // what is known about the ends of a superfamily wherever it occurs counts as one more family
        for d in -8i32..=10 {
            let w = &u.s[(EOUT as i32 + d) as usize..];
            for x in SUPS { for m in x.motifs.iter().filter(|m| m.len() > 6) { *by.entry(x.name).or_default() += (motif(w, m, &bg, 0.88) + x.prior - drift(d)).exp(); } }
            *by.entry("RC/Helitron").or_default() += (helitron3(&u.s, (EOUT as i32 + d) as usize, &bg) - drift(d)).exp();
        }
        let mut k = Kin { class: by.into_iter().map(|(c, t)| (c.to_string(), ln(t).max(0.0))).collect(), from: from.1, top: from.0 };
        k.sort();
        k
    }).collect()
}

/// Smallest margin (nats) over the next class at which an end names one.
const SURE: f64 = 3.0;

/// Name families after those with which they share an end. Families that lost their middle or one
/// end, and most non-autonomous ones, resemble their relatives nowhere else. Returns for each model
/// the class its ends call for, with the model it was learned from.
///
/// The score needed is measured: the same ends, and stretches from inside the same families, read
/// backwards show how often a match arises by chance; at most one call in a hundred may be of that kind.
pub fn pool(f: &Finder, models: &[Model], copies: &[&[Copy]], mask: &Mask, log: &dyn Fn(String)) -> Vec<Option<(Class, usize)>> {
    use rayon::prelude::*;
    let own: Vec<End> = models.par_iter().zip(copies).with_max_len(4).enumerate().map(|(i, (m, c))| ends(f, i, &m.cons, c, mask)).collect::<Vec<_>>().concat().into_iter().filter(|e| e.llr >= 6.0).collect();
    let gc = f.g.gc();
    let names: Vec<&str> = models.iter().map(|m| m.class.as_str()).collect();
    // a piece of an LTR element named by its proteins does not have the ends of one, and of a LINE
    // only the tail is an end; where it starts depends on the copies
    let whole = |m: &Model| m.ev.ltr_len > 0 || m.ev.notes.iter().any(|n| n.starts_with("intact="));
    let tail = |e: &End| { let t: Vec<u8> = e.s[EOUT - 4..].iter().map(|&c| comp(c)).collect(); (0..8).any(|i| tail_run(&t[i..], None, &[0.3, 0.2, 0.2, 0.3]).0 > 5.0) };
    // a piece cut out of another family ends where it was cut, unless its own ends show more
    let cut = |m: &Model| m.ev.tir_len == 0 && m.ev.tsd_len == 0 && m.ev.notes.iter().any(|n| n.starts_with("part of ") || n.starts_with("from inside "));
    let witness = |e: &End| match names[e.model] { "host" => false, c if c.ends_with("Unknown") => false, c if c.starts_with("LTR") => whole(&models[e.model]), c if c.starts_with("LINE") => tail(e), c if c.starts_with("DNA") => !cut(&models[e.model]), _ => true };
    let mut known: Vec<End> = own.iter().filter(|e| witness(e)).cloned().collect();
    // an end that resembles those of another class belongs to an element inside or next to this one
    for _ in 0..4 {
        let k = compare(&known, &known, &names, gc);
        let n = known.len();
        known = known.into_iter().zip(k).filter(|(e, k)| k.best().is_none_or(|b| b.1 < 12.0 || b.2 < SURE || b.0 == names[e.model])).map(|x| x.0).collect();
        if known.len() == n { break; }
    }
    let mut out: Vec<Option<(Class, usize)>> = vec![None; models.len()];
    let open: Vec<End> = own.iter().filter(|e| names[e.model].ends_with("Unknown")).cloned().collect();
    if open.is_empty() { return out; }
    // one family, one group: its ends stand next to each other
    let groups: Vec<std::ops::Range<usize>> = (0..open.len()).filter(|&i| i == 0 || open[i - 1].model != open[i].model).map(|i| i..if open.get(i + 1).is_some_and(|e| e.model == open[i].model) { i + 2 } else { i + 1 }).collect();
    let both = |k: &[Kin]| if let [a, b] = k { a.join(b) } else { k[0].clone() };
    let clear = |k: &Kin| k.best().filter(|b| b.2 >= SURE).map(|b| b.1);
    let single = compare(&open, &known, &names, gc);
    let k: Vec<Kin> = groups.iter().map(|p| both(&single[p.clone()])).collect();
    // read backwards, a sequence keeps its composition and its runs but is no relative
    let mut r = Rng(1);
    let mut chance: Vec<f64> = vec![];
    let turns = (2000 / groups.len()).clamp(4, 100);
    for turn in 0..turns {
        let null: Vec<End> = open.iter().map(|e| {
            let c = &models[e.model].cons;
            let mut s = if turn == 0 || c.len() < 200 { e.s[EOUT..].to_vec() } else { let p = r.below(c.len() - EOUT - EIN); c[p..p + EOUT + EIN].to_vec() };
            s.reverse(); s.resize(EOUT + EIN, N);
            End { s, ..e.clone() }
        }).collect();
        let n = compare(&null, &known, &names, gc);
        chance.extend(groups.iter().filter_map(|p| clear(&both(&n[p.clone()]))));
    }
    let hits: Vec<f64> = k.iter().filter_map(clear).collect();
    let above = |v: &[f64], t: f64| v.iter().filter(|x| **x >= t).count() as f64;
    let Some(t) = (10..40).map(f64::from).find(|&t| (above(&chance, t) + 1.0) / turns as f64 <= 0.01 * above(&hits, t)) else { return out };
    for (p, k) in groups.iter().zip(&k) {
        let m = open[p.start].model;
        // what is known already is refined, not contradicted; the two ends may not disagree. A tail
        // like that of a LINE makes no LINE
        let order = names[m].strip_suffix("Unknown").unwrap_or("");
        let Some(c) = k.name(t).filter(|c| c.starts_with(order) && c != names[m] && !(order.is_empty() && c.starts_with("LINE"))) else { continue };
        if single[p.clone()].iter().any(|x| x.name(t).is_some_and(|y| !y.ends_with("Unknown") && y != c)) { continue; }
        out[m] = Some((c, k.from.unwrap_or(m)));
    }
    log(format!("ends shared with {} known ones name {} families (score {t}; by chance {:.1})", known.len(), out.iter().flatten().count(), above(&chance, t) / turns as f64));
    out
}

/// Most common offset between equal 10-mers of a sequence within a range, by votes in bins of 8.
fn best_lag(s: &[u8], lo: usize, hi: usize) -> Option<(usize, usize)> {
    let k = 10;
    if s.len() < k + lo || hi <= lo { return None; }
    let mut w: Vec<(u32, u32)> = vec![];
    crate::index::for_kmers(s, 0..s.len() + 1 - k, k, |p, x| if !crate::index::is_simple(x, k) { w.push((x as u32, p as u32)); });
    w.sort_unstable();
    let mut votes = vec![0u32; (hi - lo) / 8 + 2];
    for i in 0..w.len() {
        for j in w[i + 1..].iter().take(8).take_while(|y| y.0 == w[i].0) {
            let d = (j.1 - w[i].1) as usize;
            if d >= lo && d < hi { let b = (d - lo) / 8; votes[b] += 1; votes[b + 1] += 1; }
        }
    }
    let b = (0..votes.len()).max_by_key(|&b| (votes[b], std::cmp::Reverse(b)))?;
    Some((lo + b * 8, votes[b] as usize))
}

/// Direct repeat of both ends of a sequence: (length of the first arm, of the second).
fn direct_repeat(s: &[u8], sc: &Scoring) -> Option<(u32, u32)> {
    let n = s.len();
    if n < 180 { return None; }
    let (d, v) = best_lag(s, n / 2, n - 70)?;
    if v < 6 { return None; }
    // where does the first base of the sequence recur?
    let from = d.saturating_sub(60);
    let a = with_buf(|b| local(&s[..120.min(n / 2)], &s[from..(d + 180).min(n)], sc, b));
    if a.qs > 10 || a.score < 250 { return None; }
    let at = (from + a.ts).saturating_sub(a.qs);
    let (_, x) = anchored(&s[..(n - at + 100).min(n)], &s[at..], sc);
    if at + x.t + 12 < n || x.q > at + 20 { return None; }
    // with next to nothing in between, the arms must still not overlap
    Some(((x.q + n - at - x.t).min(at) as u32, (n - at) as u32))
}

/// A consensus that is the same unit twice is examined as that unit.
fn dimer(f: &Finder, fam: &Family, mask: &Mask, repair: bool, depth: usize) -> Option<Termini> {
    let s = &fam.cons;
    let n = s.len();
    if n < 120 { return None; }
    let slack = 20.max(n * 3 / 100);
    let (d, v) = best_lag(s, n / 2 - slack, n / 2 + slack)?;
    if v < 6 { return None; }
    let a = with_buf(|b| local(&s[..d.min(1500)], &s[d..(d + 1700).min(n)], &f.sc, b));
    if (a.qe - a.qs) * 10 < d.min(1500) * 8 { return None; }
    let unit = s[..n / 2].to_vec();
    let (copies, searched) = f.search(&unit, Some(mask), &SearchOpts { max_seeds: 100_000, ..Default::default() });
    if copies.len() < 2 { return None; }
    let mut iv: Vec<Iv> = copies.iter().map(|c| c.iv).collect();
    iv.sort_unstable();
    let near = iv.windows(2).filter(|w| w[1].s.saturating_sub(w[0].e) < 30).count();
    let sub = Family { cons: unit, copies, searched, left: Boundary::default(), right: Boundary::default() };
    let mut t = examine_from(f, &sub, mask, repair, depth);
    t.new_end -= (n - n / 2) as i32;
    t.ev.notes.push("dimer".into());
    if near * 2 > iv.len() { t.ev.notes.push("tandem".into()); }
    if t.parts.is_empty() { let l = t.cons.len() as u32; t.parts.push((Part::Unit, 0, l)); }
    Some(t)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::index::KmerIndex;

    /// Background with `n` copies of `e`, each next to its own duplicated target of length `k(i)`;
    /// element and duplication decay alike. `cut` may truncate a copy at its start.
    fn plant(r: &mut Rng, e: &[u8], n: usize, div: f64, k: impl Fn(&mut Rng) -> usize, target: Option<&[u8]>, cut: impl Fn(&mut Rng, usize) -> usize) -> Genome {
        let mut s = r.seq(1500);
        for i in 0..n {
            let from = cut(r, e.len());
            let mut c = r.mutate(&e[from..], div, div * 0.1);
            if i % 2 == 1 { c = revcomp(&c); }
            let site = match target { Some(t) => t.to_vec(), None => { let k = k(r); r.seq(k) } };
            s.extend(r.mutate(&site, div, 0.0));
            s.extend(c);
            s.extend(r.mutate(&site, div, 0.0));
            let l = 500 + r.below(700);
            s.extend(r.seq(l));
        }
        Genome::from_seqs(&[("t".into(), s)])
    }

    /// Examine a genome's copies of `q`.
    fn run(g: &Genome, q: &[u8], repair: bool) -> Termini {
        let ix = KmerIndex::build(g, 9, None);
        let f = Finder { g, ix: &ix, sc: Scoring::new(0.18, 0.5) };
        let (copies, searched) = f.search(q, None, &SearchOpts::default());
        let fam = Family { cons: q.to_vec(), copies, searched, left: Boundary::default(), right: Boundary::default() };
        examine_with(&f, &fam, &Mask::new(g.span()), repair)
    }

    fn tir(r: &mut Rng, m: &[u8], extra: usize, body: usize) -> Vec<u8> {
        let t = [encode(m), r.seq(extra)].concat();
        [t.clone(), r.seq(body), revcomp(&t)].concat()
    }

    #[test]
    fn transposons_get_class_and_exact_ends_from_loose_consensi() {
        let mut r = Rng(3);
        for (class, m, k, target) in [("DNA/hAT", &b"CAGGGGTGGCA"[..], 8, None), ("DNA/MULE-MuDR", b"GGGAAATTTTCGAC", 9, None),
            ("DNA/PIF-Harbinger", b"GGGTGCGTTTGG", 3, Some(&b"TTA"[..])), ("DNA/TcMar", b"CTCCCTCCGTCC", 2, Some(b"TA")), ("DNA/CMC-EnSpm", b"CACTACAAGAAA", 3, None)] {
            let e = tir(&mut r, m, 8, 260);
            let t: Option<Vec<u8>> = target.map(encode);
            let g = plant(&mut r, &e, 20, 0.08, |_| k, t.as_deref(), |_, _| 0);
            // one consensus is 9 bases short at the left, the other 6 too long at the right
            let q = [e.clone(), r.seq(6)].concat();
            for (q, a, b) in [(&e[9..], -9, 0), (&q[..], 0, -6)] {
                let t = run(&g, q, false);
                assert_eq!(t.class.as_deref(), Some(class), "{t:?}");
                assert_eq!((t.new_start, t.new_end), (a, b), "{class}");
                assert_eq!(t.cons, e);
                assert!(t.ev.tir_len >= 11 && t.ev.tsd_len as usize == k && t.ev.independent >= 18, "{class} {:?}", t.ev);
                assert!(t.ev.notes.iter().any(|n| n == "MITE"));
            }
        }
    }

    #[test]
    fn tsd_evidence_disappears_when_flanks_are_paired_at_random() {
        let mut r = Rng(8);
        let e = [encode(b"TGTTG"), r.seq(400), encode(b"CTACA")].concat();
        let g = plant(&mut r, &e, 15, 0.05, |_| 5, None, |_, _| 0);
        let (t, z) = (run(&g, &e, false), run(&g, &e, true));
        assert_eq!(t.class.as_deref(), Some("LTR/Unknown"));
        assert!(t.ev.tsd_len == 5 && t.ev.tsd_llr > 40.0 && z.ev.tsd_llr < 8.0, "{} {}", t.ev.tsd_llr, z.ev.tsd_llr);
    }

    #[test]
    fn retrotransposons_are_told_apart_and_oriented() {
        let mut r = Rng(5);
        let line = [r.seq(1500), vec![0; 14]].concat();
        let g = plant(&mut r, &line, 40, 0.05, |r| 11 + r.below(7), None, |r, l| if r.f() < 0.2 { 0 } else { r.below(l - 200) });
        let t = run(&g, &revcomp(&line), false);
        assert_eq!((t.class.as_deref(), t.flipped), (Some("LINE/Unknown"), true), "{t:?}");
        assert!(t.cons.ends_with(&[0; 8]));
        let sine = [r.seq(8), encode(b"TGGCTCAGTGG"), r.seq(32), encode(b"GGTTCGAATCC"), r.seq(90), vec![0; 12]].concat();
        let g = plant(&mut r, &sine, 30, 0.08, |r| 11 + r.below(7), None, |_, _| 0);
        let t = run(&g, &sine, false);
        assert_eq!((t.class.as_deref(), t.flipped), (Some("SINE/tRNA"), false), "{t:?}");
        let ltr = [encode(b"TGTA"), r.seq(200), encode(b"TACA")].concat();
        let full = [ltr.clone(), r.seq(900), ltr].concat();
        let g = plant(&mut r, &full, 12, 0.04, |_| 5, None, |_, _| 0);
        let t = run(&g, &full, false);
        assert_eq!(t.class.as_deref(), Some("LTR/Unknown"));
        assert!(t.ev.ltr_len.abs_diff(208) < 4 && t.parts.len() == 3, "{t:?}");
    }

    #[test]
    fn two_copies_in_a_row_are_no_ltr_element() {
        let mut r = Rng(15);
        // pairs of a common element at one distance; by chance it begins and ends with bases of an LTR
        let (e, gap) = ([encode(b"TGCA"), r.seq(260), encode(b"TGCA")].concat(), r.seq(90));
        let old = [encode(b"TGCA"), r.mutate(&e[4..264], 0.1, 0.0), encode(b"TGCA")].concat();
        let pair = [&e[..], &gap, &old].concat();
        let mut s = r.seq(1000);
        for i in 0..60 {
            s.extend(r.mutate(if i % 2 == 0 { &pair } else { &e }, 0.05, 0.003));
            let l = 500 + r.below(300); s.extend(r.seq(l));
        }
        let t = run(&Genome::from_seqs(&[("t".into(), s)]), &pair, false);
        assert!(direct_repeat(&pair, &Scoring::new(0.18, 0.5)).is_some());
        assert_eq!((t.class.as_deref(), t.ev.ltr_len), (None, 0), "{t:?}");
    }

    #[test]
    fn helitron_needs_its_ends() {
        let mut r = Rng(4);
        let e = [encode(b"TCTCTACTA"), r.seq(500), encode(b"GCCGCGGCTTTGCCGCGGCATTCATCTAG")].concat();
        let mut s = r.seq(1000);
        for i in 0..15 {
            s.push(0);
            s.extend(r.mutate(&e, 0.05, 0.005));
            s.push(3);
            let l = 600 + 10 * i; s.extend(r.seq(l));
        }
        let g = Genome::from_seqs(&[("t".into(), s)]);
        for q in [e.clone(), revcomp(&e)] {
            let t = run(&g, &q, false);
            assert_eq!(t.class.as_deref(), Some("RC/Helitron"), "{t:?}");
            assert_eq!((t.new_start, t.new_end, t.flipped), (0, 0, q != e));
            assert!(t.parts.iter().any(|p| p.0 == Part::Hairpin));
        }
    }

    #[test]
    fn helitron2_is_known_by_its_displaced_inverted_repeat() {
        let mut r = Rng(12);
        // subterminal repeat 2 bases from the 5' end and 40 before the 3' end, hairpin between
        let sub = encode(b"ACCCGTTACTCGTG");
        let mk = |r: &mut Rng, back: Vec<u8>| [encode(b"TT"), sub.clone(), r.seq(420), back, encode(b"CTGATAGTCGGGGAACTCGACTATAGCTTCTCTTG")].concat();
        let (e, plain) = (mk(&mut r, revcomp(&sub)), { let x = r.seq(14); mk(&mut r, x) });
        let mut call = |e: &[u8]| {
            let g = plant(&mut r, e, 25, 0.06, |_| 0, None, |_, _| 0);
            let (a, b) = (run(&g, e, false), run(&g, &revcomp(e), false));
            (a, b)
        };
        let (a, b) = call(&e);
        assert_eq!((a.class.as_deref(), a.flipped, b.class.as_deref(), b.flipped), (Some("RC/Helitron"), false, Some("RC/Helitron"), true), "{a:?}");
        assert_eq!(call(&plain).0.class, None);
    }

    #[test]
    fn families_are_named_after_those_that_share_their_ends() {
        let mut r = Rng(31);
        let (hat, mule) = (r.seq(28), r.seq(28));
        let el = |r: &mut Rng, a: &[u8], b: &[u8], n: usize| [r.mutate(a, 0.05, 0.0), r.seq(n), revcomp(&r.mutate(b, 0.05, 0.0))].concat();
        let (x, y, z) = (r.seq(28), r.seq(28), r.seq(28));
        // known: one of each class; open: a deletion derivative of each, one that kept a single end,
        // one with an end of either class, two that share nothing
        let q = [el(&mut r, &hat, &hat, 700), el(&mut r, &mule, &mule, 700), el(&mut r, &hat, &hat, 250), el(&mut r, &mule, &mule, 250),
            el(&mut r, &x, &hat, 300), el(&mut r, &hat, &mule, 300), el(&mut r, &y, &z, 300), r.seq(400)];
        let mut s = r.seq(1000);
        for e in &q { for _ in 0..12 { s.extend(r.mutate(e, 0.08, 0.005)); let l = 300 + r.below(300); s.extend(r.seq(l)); } }
        let g = Genome::from_seqs(&[("t".into(), s)]);
        let ix = KmerIndex::build(&g, 9, None);
        let f = Finder { g: &g, ix: &ix, sc: Scoring::new(0.18, 0.5) };
        let copies: Vec<Vec<Copy>> = q.iter().map(|q| f.search(q, None, &SearchOpts::default()).0).collect();
        let model = |i: usize, c: &str| Model { id: i.to_string(), class: c.into(), cons: q[i].clone(), parts: vec![], domains: vec![], ev: Evidence::default(), period: None };
        let m: Vec<Model> = (0..8).map(|i| model(i, ["DNA/hAT", "DNA/MULE-MuDR"].get(i).unwrap_or(&"Unknown"))).collect();
        let c: Vec<&[Copy]> = copies.iter().map(|x| &x[..]).collect();
        let v = pool(&f, &m, &c, &Mask::new(g.span()), &|_| ());
        let names: Vec<Option<&str>> = v.iter().map(|x| x.as_ref().map(|x| x.0.as_str())).collect();
        assert_eq!(names, [None, None, Some("DNA/hAT"), Some("DNA/MULE-MuDR"), Some("DNA/hAT"), None, None, None]);
        // cut out of something else, the first has no ends to show, except with an inverted repeat of its own
        let mut m = m;
        m[0].ev.notes.push("part of x:1-756".into());
        for (tir, found) in [(0, None), (28, Some("DNA/hAT"))] {
            m[0].ev.tir_len = tir;
            assert_eq!(pool(&f, &m, &c, &Mask::new(g.span()), &|_| ())[2].as_ref().map(|x| x.0.as_str()), found);
        }
    }

    #[test]
    fn target_bases_shared_by_all_copies_do_not_count_against_a_helitron() {
        // no hairpin: end motifs and the A|T site must do, though A and T look like part of the element
        let mut r = Rng(6);
        let e = [encode(b"TCACGG"), r.seq(500), encode(b"GATCCTAACTAG")].concat();
        let mut s = r.seq(1000);
        for i in 0..20 {
            s.push(0); s.extend(r.mutate(&e, 0.05, 0.005)); s.push(3);
            let l = 600 + 10 * i; s.extend(r.seq(l));
        }
        let t = run(&Genome::from_seqs(&[("t".into(), s)]), &e, false);
        assert_eq!((t.class.as_deref(), t.new_start, t.new_end), (Some("RC/Helitron"), 0, 0), "{t:?}");
    }

    #[test]
    fn short_family_with_common_full_length_copies_is_no_line() {
        let mut r = Rng(7);
        let e = [r.seq(250), vec![0; 12]].concat();
        let g = plant(&mut r, &e, 60, 0.08, |r| 12 + r.below(6), None, |r, l| if r.f() < 0.35 { 0 } else { r.below(l - 80) });
        let t = run(&g, &e, false);
        assert_eq!(t.class.as_deref(), Some("SINE/Unknown"), "{} {} {:?} {:?}", t.score, t.margin, t.runner_up, t.ev);
    }

    #[test]
    fn repeats_without_hallmarks_stay_unclassified_and_duplicates_count_once() {
        let mut r = Rng(21);
        for i in 0..12 {
            let e = r.seq(200 + 150 * i);
            let g = plant(&mut r, &e, 4 + 2 * i, 0.1, |_| 0, None, |_, _| 0);
            let t = run(&g, &e, false);
            assert_eq!(t.class, None, "{t:?}");
        }
        // two loci duplicated with their surroundings are two insertions, not eight
        let e = r.seq(300);
        let (a, b) = ([r.seq(400), e.clone(), r.seq(400)].concat(), [r.seq(400), e.clone(), r.seq(400)].concat());
        let mut s = vec![];
        for i in 0..8 { s.extend(r.mutate(if i % 2 == 0 { &a } else { &b }, 0.04, 0.003)); s.extend(r.seq(300)); }
        let t = run(&Genome::from_seqs(&[("t".into(), s)]), &e, false);
        assert_eq!(t.ev.independent, 2);
    }

    #[test]
    fn dimer_is_reduced_to_its_unit() {
        let mut r = Rng(9);
        let e = tir(&mut r, b"CAGGGGTGGCA", 6, 200);
        let g = plant(&mut r, &e, 14, 0.05, |_| 8, None, |_, _| 0);
        let t = run(&g, &[e.clone(), e.clone()].concat(), false);
        assert_eq!((t.cons.len(), t.new_start, t.new_end), (e.len(), 0, -(e.len() as i32)));
        assert_eq!(t.class.as_deref(), Some("DNA/hAT"));
        assert!(t.ev.notes.iter().any(|n| n == "dimer"));
    }

    #[test]
    fn odd_input_is_harmless() {
        let mut r = Rng(1);
        let e = r.seq(50);
        let small = Genome::from_seqs(&[("a".into(), e.clone()), ("b".into(), e.clone()), ("c".into(), vec![N; 90]), ("d".into(), vec![])]);
        for q in [&e[..], &[], &[N; 60], &[0; 60], &e[..12]] {
            let ix = KmerIndex::build(&small, 8, None);
            let f = Finder { g: &small, ix: &ix, sc: Scoring::new(0.18, 0.5) };
            let o = SearchOpts { min_score: 50, max_evalue: 10.0, min_hsp: 50, weak_hsp: 40, ..Default::default() };
            let (copies, searched) = f.search(q, None, &o);
            let fam = Family { cons: q.to_vec(), copies, searched, left: Boundary::default(), right: Boundary::default() };
            assert_eq!(examine(&f, &fam, &Mask::new(small.span())).class, None);
        }
    }
}
