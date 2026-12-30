//! Nucleotide scoring and gapped alignment kernels.
//!
//! Matrices are log-odds scores computed from an HKY-style substitution model at a target
//! divergence and the genome's own base composition, so AT-rich genomes do not earn score from
//! composition alone.

#[derive(Clone, Debug)]
pub struct Scoring {
    pub m: [[i32; 5]; 5],
    /// cost of the first and of each further gapped base (positive numbers)
    pub go: i32,
    pub ge: i32,
    pub xdrop: i32,
    /// nats per score unit and Karlin-Altschul K for gapped scores
    pub lambda: f64,
    pub k: f64,
    pub bg: [f64; 4],
    pub unit: f64,
}

/// Transition/transversion rate ratio; 4 gives twice as many transitions as transversions.
const KAPPA: f64 = 4.0;

impl Scoring {
    /// `div`: expected substitutions per site between query and target; `gc`: background GC fraction.
    pub fn new(div: f64, gc: f64) -> Scoring {
        let unit = 0.1; // nats per score unit
        let gc = gc.clamp(0.2, 0.8);
        let bg = [(1.0 - gc) / 2.0, gc / 2.0, gc / 2.0, (1.0 - gc) / 2.0];
        let rate = |i: usize, j: usize| if i.abs_diff(j) == 2 { KAPPA } else { 1.0 };
        let mut z = 0.0;
        for i in 0..4 { for j in 0..4 { if i != j { z += bg[i] * bg[j] * rate(i, j); } } }
        let c = div / z;
        let mut m = [[-10i32; 5]; 5];
        for i in 0..4 {
            let stay = 1.0 - (0..4).filter(|&j| j != i).map(|j| c * bg[j] * rate(i, j)).sum::<f64>();
            for j in 0..4 {
                let odds = if i == j { stay.max(0.05) / bg[i] } else { c * rate(i, j) };
                m[i][j] = (odds.ln() / unit).round() as i32;
            }
        }
        Scoring { m, go: 30, ge: 6, xdrop: 160, lambda: unit * 0.92, k: 0.05, bg, unit }
    }
    #[inline(always)]
    pub fn s(&self, a: u8, b: u8) -> i32 { self.m[a as usize][b as usize] }
    pub fn bits(&self, score: i32) -> f64 { (self.lambda * score as f64 - self.k.ln()) / std::f64::consts::LN_2 }
    /// Expected number of chance alignments scoring at least `score` in a search space of m x n.
    pub fn evalue(&self, score: i32, m: f64, n: f64) -> f64 { self.k * m * n * (-self.lambda * score as f64).exp() }
    pub fn score_for_evalue(&self, e: f64, m: f64, n: f64) -> i32 { ((self.k * m * n / e).ln() / self.lambda).ceil() as i32 }
}

/// M: aligned pair; I: query base opposite a gap in the target; D: target base opposite a gap in the query.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Op { M, I, D }

#[derive(Clone, Debug, Default)]
pub struct Ext { pub score: i32, pub q: usize, pub t: usize, pub ops: Vec<(Op, u32)> }

/// Reusable scratch space for the alignment kernels; keep one per thread. `drift` limits how far an
/// extension may stray from its starting diagonal (needed when aligning a sequence with itself): bases by
/// which `t` may be ahead, and bases by which `q` may be.
pub struct Buf { h: Vec<i32>, e: Vec<i32>, tb: Vec<u8>, rows: Vec<(usize, usize)>, pub drift: (usize, usize) }
pub const FREE: (usize, usize) = (usize::MAX / 4, usize::MAX / 4);
impl Default for Buf { fn default() -> Self { Buf { h: vec![], e: vec![], tb: vec![], rows: vec![], drift: FREE } } }

const NEG: i32 = i32::MIN / 4;

/// Gapped X-drop extension of an alignment starting before q[0], t[0] (or, with REV, after the last
/// bases and growing leftwards). Returns the best-scoring end point and, with `tb`, the operations
/// in growth order (from the anchor outwards).
pub fn extend<const REV: bool>(q: &[u8], t: &[u8], sc: &Scoring, b: &mut Buf, tb: bool) -> Ext {
    let (n, m) = (q.len(), t.len());
    if n == 0 || m == 0 { return Ext::default(); }
    let qa = |i: usize| if REV { q[n - 1 - i] } else { q[i] };
    let ta = |j: usize| if REV { t[m - 1 - j] } else { t[j] };
    let (go, ge, x) = (sc.go, sc.ge, sc.xdrop);
    let Buf { h, e, tb: tbv, rows, drift } = b;
    let (ahead, behind) = *drift;
    h.clear(); e.clear(); tbv.clear(); rows.clear();
    h.push(0); e.push(NEG);
    if tb { tbv.push(0); }
    for j in 1..=m {
        let v = -go - (j as i32 - 1) * ge;
        if v < -x || j > ahead { break; }
        h.push(v); e.push(NEG);
        if tb { tbv.push(2 | if j > 1 { 8 } else { 0 }); }
    }
    let (mut lo, mut hi) = (0usize, h.len()); // live columns of the previous row
    if tb { rows.push((0, 0)); }
    let (mut best, mut bi, mut bj) = (0i32, 0usize, 0usize);
    for i in 1..=n {
        let row = &sc.m[qa(i - 1) as usize];
        if tb { rows.push((tbv.len(), lo)); }
        let floor = best - x;
        let (mut diag, mut f, mut fbit) = (NEG, NEG, 0u8);
        let (mut nlo, mut nhi) = (usize::MAX, 0usize);
        let mut j = lo;
        let m = m.min(i + ahead);
        // j == hi is reachable diagonally; beyond that only through F
        while j <= m && (j <= hi || f >= floor) {
            if j >= h.len() { h.push(NEG); e.push(NEG); }
            let (up, eu) = if j < hi { (h[j], e[j]) } else { (NEG, NEG) };
            let (eo, ex) = (up - go, eu - ge);
            let (ev, ebit) = if ex > eo { (ex, 4u8) } else { (eo, 0) };
            let mut v = if j > lo && diag > NEG { diag + row[ta(j - 1) as usize] } else { NEG };
            let mut src = 0u8;
            if ev > v { v = ev; src = 1; }
            if f > v { v = f; src = 2; }
            if tb { tbv.push(src | ebit | fbit); }
            diag = up;
            if v < floor || j + behind < i {
                h[j] = NEG; e[j] = NEG;
                f -= ge; fbit = 8;
            } else {
                h[j] = v; e[j] = ev;
                if nlo == usize::MAX { nlo = j; }
                nhi = j + 1;
                if v > best { best = v; bi = i; bj = j; }
                if f - ge > v - go { f -= ge; fbit = 8; } else { f = v - go; fbit = 0; }
            }
            if f < NEG { f = NEG; }
            j += 1;
        }
        if nlo == usize::MAX { break; }
        lo = nlo; hi = nhi;
    }
    let mut o = Ext { score: best, q: bi, t: bj, ops: vec![] };
    if tb && best > 0 {
        let (mut i, mut j, mut st) = (bi, bj, 0u8);
        while i > 0 || j > 0 {
            let (s, l) = rows[i];
            let c = tbv[s + j - l];
            if st == 0 { st = c & 3; }
            let op = match st {
                0 => { i -= 1; j -= 1; Op::M }
                1 => { if c & 4 == 0 { st = 0; } i -= 1; Op::I }
                _ => { if c & 8 == 0 { st = 0; } j -= 1; Op::D }
            };
            push_op(&mut o.ops, op, 1);
        }
        o.ops.reverse();
    }
    o
}

pub fn push_op(v: &mut Vec<(Op, u32)>, op: Op, n: u32) {
    if n == 0 { return; }
    match v.last_mut() { Some(l) if l.0 == op => l.1 += n, _ => v.push((op, n)) }
}

/// A local alignment of q[qs..qe] with t[ts..te].
#[derive(Clone, Debug, Default)]
pub struct Aln { pub score: i32, pub qs: usize, pub qe: usize, pub ts: usize, pub te: usize, pub ops: Vec<(Op, u32)> }

#[derive(Clone, Copy, Debug, Default)]
pub struct Stats { pub matches: u32, pub ts: u32, pub tv: u32, pub ins: u32, pub del: u32, pub gaps: u32, pub cpg: u32 }
impl Stats {
    pub fn aligned(&self) -> u32 { self.matches + self.ts + self.tv }
    /// Fraction of aligned pairs that match.
    pub fn identity(&self) -> f64 { let a = self.aligned(); if a == 0 { 0.0 } else { self.matches as f64 / a as f64 } }
    /// Kimura two-parameter distance, capped at 1.
    pub fn kimura(&self) -> f64 {
        let a = self.aligned() as f64;
        if a == 0.0 { return 1.0; }
        let (p, q) = (self.ts as f64 / a, self.tv as f64 / a);
        let (w1, w2) = (1.0 - 2.0 * p - q, 1.0 - 2.0 * q);
        if w1 <= 0.0 || w2 <= 0.0 { return 1.0; }
        (-0.5 * w1.ln() - 0.25 * w2.ln()).clamp(0.0, 1.0)
    }
}

/// Score that aligned sequence would earn from its own composition: `n` times the divergence (in
/// nats) of its base composition from the background, and of its dinucleotides from independence,
/// each less its small-sample expectation. Subtracting it stops AT-rich and simple sequence from
/// looking like homology.
pub fn composition_bonus(s: &[u8], bg: &[f64; 4], unit: f64) -> i32 {
    let (mut c, mut d, mut n, mut nd) = ([0f64; 4], [[0f64; 4]; 4], 0f64, 0f64);
    let mut p = 4u8;
    for &x in s {
        if x < 4 { c[x as usize] += 1.0; n += 1.0; if p < 4 { d[p as usize][x as usize] += 1.0; nd += 1.0; } }
        p = x;
    }
    if n < 10.0 { return 0; }
    let k1: f64 = (0..4).filter(|&i| c[i] > 0.0).map(|i| c[i] * (c[i] / n / bg[i]).ln()).sum();
    let mut k2 = 0.0;
    for i in 0..4 { for j in 0..4 { if d[i][j] > 0.0 { k2 += d[i][j] * (d[i][j] / nd / (c[i] / n * c[j] / n)).ln(); } } }
    (((k1 - 1.5).max(0.0) + (k2 - 4.5).max(0.0)) / unit) as i32
}

impl Aln {
    pub fn stats(&self, q: &[u8], t: &[u8]) -> Stats {
        let mut s = Stats::default();
        let (mut i, mut j) = (self.qs, self.ts);
        for &(op, n) in &self.ops {
            match op {
                Op::M => {
                    for _ in 0..n {
                        let (a, b) = (q[i], t[j]);
                        if a < 4 && b < 4 {
                            if a == b { s.matches += 1; } else if a.abs_diff(b) == 2 { s.ts += 1; } else { s.tv += 1; }
                        }
                        i += 1; j += 1;
                    }
                }
                Op::I => { s.ins += n; s.gaps += 1; i += n as usize; }
                Op::D => { s.del += n; s.gaps += 1; j += n as usize; }
            }
        }
        s
    }
}

/// Ungapped X-drop extension both ways from the pair (qi, tj); returns (score, start offset back
/// from the pair, end offset forward from it, exclusive).
pub fn ungapped(q: &[u8], t: &[u8], qi: usize, tj: usize, sc: &Scoring, x: i32) -> (i32, usize, usize) {
    let (mut best, mut cur, mut r) = (0i32, 0i32, 0usize);
    let nr = (q.len() - qi).min(t.len() - tj);
    for k in 0..nr {
        cur += sc.s(q[qi + k], t[tj + k]);
        if cur > best { best = cur; r = k + 1; } else if cur < best - x { break; }
    }
    let (mut lb, mut l) = (0i32, 0usize);
    cur = 0;
    for k in 1..=qi.min(tj) {
        cur += sc.s(q[qi - k], t[tj - k]);
        if cur > lb { lb = cur; l = k; } else if cur < lb - x { break; }
    }
    (best + lb, l, r)
}

/// Full gapped local alignment through an anchor pair.
pub fn align_at(q: &[u8], t: &[u8], qi: usize, tj: usize, sc: &Scoring, b: &mut Buf, tb: bool) -> Aln {
    let l = extend::<true>(&q[..qi], &t[..tj], sc, b, tb);
    let r = extend::<false>(&q[qi..], &t[tj..], sc, b, tb);
    let mut ops: Vec<(Op, u32)> = l.ops.into_iter().rev().collect();
    for (op, n) in r.ops { push_op(&mut ops, op, n); }
    Aln { score: l.score + r.score, qs: qi - l.q, qe: qi + r.q, ts: tj - l.t, te: tj + r.t, ops }
}

/// Best local alignment of two short sequences by full dynamic programming (no heuristics).
/// Returns score and end-exclusive coordinates; traceback through `align_at` from the best cell.
pub fn local(q: &[u8], t: &[u8], sc: &Scoring, b: &mut Buf) -> Aln {
    let m = t.len();
    let mut h = vec![0i32; m + 1];
    let mut e = vec![NEG; m + 1];
    let (mut best, mut bi, mut bj) = (0, 0, 0);
    for i in 1..=q.len() {
        let row = &sc.m[q[i - 1] as usize];
        let (mut diag, mut f) = (0, NEG);
        for j in 1..=m {
            e[j] = (e[j] - sc.ge).max(h[j] - sc.go);
            f = (f - sc.ge).max(h[j - 1] - sc.go);
            let v = (diag + row[t[j - 1] as usize]).max(e[j]).max(f).max(0);
            diag = h[j];
            h[j] = v;
            if v > best { best = v; bi = i; bj = j; }
        }
    }
    if best == 0 { return Aln::default(); }
    let mut s2 = sc.clone();
    s2.xdrop = best + 1;
    let l = extend::<true>(&q[..bi], &t[..bj], &s2, b, true);
    Aln { score: l.score, qs: bi - l.q, qe: bi, ts: bj - l.t, te: bj, ops: l.ops.into_iter().rev().collect() }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::seq::{encode, Rng};

    fn rescore(a: &Aln, q: &[u8], t: &[u8], sc: &Scoring) -> i32 {
        let (mut i, mut j, mut s) = (a.qs, a.ts, 0);
        for &(op, n) in &a.ops {
            match op {
                Op::M => for _ in 0..n { s += sc.s(q[i], t[j]); i += 1; j += 1; },
                Op::I => { s -= sc.go + (n as i32 - 1) * sc.ge; i += n as usize; }
                Op::D => { s -= sc.go + (n as i32 - 1) * sc.ge; j += n as usize; }
            }
        }
        assert_eq!((i, j), (a.qe, a.te));
        s
    }

    #[test]
    fn matrix_is_symmetric_and_sane() {
        let s = Scoring::new(0.2, 0.37);
        for i in 0..4 { for j in 0..4 { assert_eq!(s.m[i][j], s.m[j][i]); if i == j { assert!(s.m[i][j] > 5) } else { assert!(s.m[i][j] < -3) } } }
        assert!(s.m[1][1] > s.m[0][0]);
    }

    #[test]
    fn traceback_matches_score() {
        let sc = Scoring::new(0.2, 0.5);
        let mut b = Buf::default();
        let mut r = Rng(7);
        for _ in 0..300 {
            let n = 30 + r.below(400);
            let a = r.seq(n);
            let (sub, ind) = (r.f() * 0.25, r.f() * 0.08);
            let mut c = r.seq(20);
            c.extend(r.mutate(&a, sub, ind));
            c.extend(r.seq(20));
            let l = local(&a, &c, &sc, &mut b);
            assert_eq!(rescore(&l, &a, &c, &sc), l.score);
            // anchor in the middle of an aligned pair of the optimum and recover it
            let mid = l.ops.iter().scan((l.qs, l.ts), |p, &(op, n)| { let s = *p; match op { Op::M => { p.0 += n as usize; p.1 += n as usize } Op::I => p.0 += n as usize, Op::D => p.1 += n as usize } Some((s, op, n)) })
                .filter(|x| x.1 == Op::M).max_by_key(|x| x.2).unwrap().0;
            let x = align_at(&a, &c, mid.0, mid.1, &sc, &mut b, true);
            assert_eq!(rescore(&x, &a, &c, &sc), x.score);
            assert!(x.score <= l.score && x.score as f64 > 0.95 * l.score as f64, "{} {}", x.score, l.score);
        }
    }

    #[test]
    fn simple_sequence_earns_nothing() {
        let sc = Scoring::new(0.18, 0.38);
        let mut r = Rng(2);
        let score = |s: &[u8]| s.iter().map(|&c| sc.s(c, c)).sum::<i32>() - composition_bonus(s, &sc.bg, sc.unit);
        let at: Vec<u8> = (0..100).map(|i| if i % 2 == 0 { 0 } else { 3 }).collect();
        assert!(score(&at) < 250, "{}", score(&at));
        assert!(score(&[0u8; 60]) < 150);
        assert!(score(&r.seq(100)) > 850);
    }

    #[test]
    fn gap_is_found() {
        let sc = Scoring::new(0.1, 0.5);
        let q = encode(b"ACGTTGCATGCCATAGGCTAACGATCGGATCTTAGC");
        let mut t = q.clone();
        t.splice(18..18, encode(b"TTTT"));
        let a = align_at(&q, &t, 0, 0, &sc, &mut Buf::default(), true);
        assert_eq!((a.qe, a.te), (q.len(), t.len()));
        let s = a.stats(&q, &t);
        assert_eq!((s.del, s.ins, s.gaps, s.matches), (4, 0, 1, 36));
    }
}
