//! Fast gapped X-drop extension: affine-gap dynamic programming over anti-diagonals in a band of
//! fixed width that follows the best path. No cell of an anti-diagonal depends on another, so the
//! compiler turns the inner loop into vector code; it is about ten times faster than `align::extend`
//! and bridges gaps of up to about `LANES` bases.

use crate::align::{push_op, Aln, Ext, Op, Scoring};

const LANES: usize = 64;
const LOW: i16 = -20_000;
/// Base code beyond the end of a sequence; no alignment can enter it.
const OUT: i16 = 64;

/// One value per lane with a cell of padding on both sides, so neighbours can be read by offset.
#[derive(Clone, Copy)]
#[repr(align(32))]
struct Row([i16; LANES + 2]);
const EMPTY: Row = Row([LOW; LANES + 2]);
impl Row {
    #[inline(always)]
    fn from(&self, k: usize) -> &[i16; LANES] { self.0[k..k + LANES].try_into().unwrap() }
}

/// Reusable traceback storage; keep one per thread.
#[derive(Default)]
pub struct Band { tb: Vec<[u8; LANES]>, left: Vec<u32> }

thread_local! { static BAND: std::cell::RefCell<Band> = std::cell::RefCell::new(Band::default()); }

/// Extend an alignment that starts before q[0], t[0] (or, with REV, after the last bases and growing
/// leftwards) until every path has fallen `x` below the best score. Operations are in growth order.
pub fn extend<const REV: bool>(q: &[u8], t: &[u8], sc: &Scoring, x: i32, b: &mut Band) -> Ext {
    let (n, m) = (q.len(), t.len());
    if n == 0 || m == 0 { return Ext::default(); }
    let qa = |i: usize| if i >= n { OUT } else if REV { q[n - 1 - i] as i16 } else { q[i] as i16 };
    let ta = |j: usize| if j >= m { OUT } else if REV { t[m - 1 - j] as i16 } else { t[j] as i16 };
    let c = |v: i32| v as i16;
    let (at, gc, ts, tv, nn) = (c(sc.m[0][0]), c(sc.m[1][1]), c(sc.m[0][2]), c(sc.m[0][1]), c(sc.m[4][0]));
    let (go, ge) = (c(sc.go), c(sc.ge));
    b.tb.clear(); b.left.clear();
    // lane k of anti-diagonal a holds the cell j = left + k - HALF, i = a - j
    const HALF: usize = LANES / 2;
    let (mut h1, mut h2, mut d1, mut i1) = (EMPTY, EMPTY, EMPTY, EMPTY);
    h1.0[1 + HALF] = 0;
    let (mut qv, mut tv_) = ([OUT; LANES], [OUT; LANES]);
    // bases of the first anti-diagonal: q[i - 1] and t[j - 1]
    for k in HALF + 1..LANES { tv_[k] = ta(k - HALF - 1); }
    for k in 0..HALF { qv[k] = qa(HALF - k - 1); }
    let mut left = 0usize;
    let mut last_right = 0usize;
    let mut offset = 0i32; // true score = stored + offset
    let (mut best, mut best_a, mut best_row) = (0i32, 0usize, h1);
    let mut before = 0i32; // best score of the previous anti-diagonal
    let mut towards = false;
    let mut a = 0usize;
    loop {
        a += 1;
        let right = towards as usize;
        if right == 1 {
            left += 1;
            tv_.copy_within(1.., 0);
            tv_[LANES - 1] = ta(left + LANES - 1 - HALF - 1);
        } else {
            qv.copy_within(..LANES - 1, 1);
            qv[0] = qa((a + HALF - left).wrapping_sub(1));
        }
        let (hl, dl) = (h1.from(right), d1.from(right));
        let (hu, iu) = (h1.from(right + 1), i1.from(right + 1));
        let hd = h2.from((right + last_right).min(2));
        let (mut h, mut dd, mut ii) = (EMPTY, EMPTY, EMPTY);
        let mut code = [0i16; LANES];
        {
            let ho: &mut [i16; LANES] = (&mut h.0[1..LANES + 1]).try_into().unwrap();
            let doo: &mut [i16; LANES] = (&mut dd.0[1..LANES + 1]).try_into().unwrap();
            let io: &mut [i16; LANES] = (&mut ii.0[1..LANES + 1]).try_into().unwrap();
            for k in 0..LANES {
                let (qb, tb) = (qv[k], tv_[k]);
                let hit = if qb == 1 || qb == 2 { gc } else { at };
                let miss = if qb ^ tb == 2 { ts } else { tv };
                let s = if qb == tb { hit } else { miss };
                let s = if (qb | tb) >= 4 { if (qb | tb) >= OUT { LOW } else { nn } } else { s };
                let (o, e) = (hl[k].saturating_sub(go), dl[k].saturating_sub(ge));
                let dv = if e > o { e } else { o };
                let dbit = if e > o { 8 } else { 0 };
                let (o, e) = (hu[k].saturating_sub(go), iu[k].saturating_sub(ge));
                let iv = if e > o { e } else { o };
                let ibit = if e > o { 4 } else { 0 };
                let mut v = hd[k].saturating_add(s);
                let mut src = 0;
                if iv > v { v = iv; src = 1; }
                if dv > v { v = dv; src = 2; }
                ho[k] = v; doo[k] = dv; io[k] = iv;
                code[k] = src | dbit | ibit;
            }
        }
        let mut bytes = [0u8; LANES];
        for k in 0..LANES { bytes[k] = code[k] as u8; }
        b.tb.push(bytes);
        b.left.push(left as u32);
        let (mut lo, mut hi) = (LOW, LOW);
        for k in 0..HALF { lo = lo.max(h.0[1 + k]); }
        for k in HALF..LANES { hi = hi.max(h.0[1 + k]); }
        let top = lo.max(hi) as i32 + offset;
        if top > best { best = top; best_a = a; best_row = h; }
        if top.max(before) < best - x || a >= n + m { break; }
        before = top;
        // follow the better half; ties alternate
        towards = if hi != lo { hi > lo } else { !towards };
        last_right = right;
        h2 = h1; h1 = h; d1 = dd; i1 = ii;
        if top - offset > 12_000 {
            let k = (top - offset) as i16;
            for r in [&mut h1, &mut h2, &mut d1, &mut i1] { for v in &mut r.0 { *v = v.saturating_sub(k).max(LOW); } }
            offset += k as i32;
        }
    }
    let mut out = Ext { score: best, ..Default::default() };
    if best == 0 { return out; }
    let k = (0..LANES).max_by_key(|&k| (best_row.0[1 + k], LANES - k)).unwrap();
    let mut j = b.left[best_a - 1] as usize + k - HALF;
    let mut i = best_a - j;
    out.q = i; out.t = j;
    let mut st = 0u8;
    while i + j > 0 {
        let a = i + j - 1;
        let c = b.tb[a][j + HALF - b.left[a] as usize];
        if st == 0 { st = c & 3; }
        let op = match st {
            0 => { i -= 1; j -= 1; Op::M }
            1 => { if c & 4 == 0 { st = 0; } i -= 1; Op::I }
            _ => { if c & 8 == 0 { st = 0; } j -= 1; Op::D }
        };
        push_op(&mut out.ops, op, 1);
    }
    out.ops.reverse();
    out
}

/// Gapped local alignment through an anchor pair.
pub fn align_at(q: &[u8], t: &[u8], qi: usize, tj: usize, sc: &Scoring, x: i32) -> Aln {
    BAND.with(|b| {
        let b = &mut b.borrow_mut();
        let l = extend::<true>(&q[..qi], &t[..tj], sc, x, b);
        let r = extend::<false>(&q[qi..], &t[tj..], sc, x, b);
        let mut ops: Vec<(Op, u32)> = l.ops.into_iter().rev().collect();
        for (op, n) in r.ops { push_op(&mut ops, op, n); }
        Aln { score: l.score + r.score, qs: qi - l.q, qe: qi + r.q, ts: tj - l.t, te: tj + r.t, ops }
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::align;
    use crate::seq::Rng;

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
    fn agrees_with_exact_extension() {
        let mut r = Rng(11);
        let mut b = align::Buf::default();
        for i in 0..200 {
            let mut sc = Scoring::new([0.12, 0.2, 0.28][i % 3], 0.4);
            sc.xdrop = 160;
            let n = 40 + r.below(3000);
            let q = r.seq(n);
            let (sub, ind) = (r.f() * 0.2, r.f() * 0.04);
            let mut t = r.seq(50);
            t.extend(r.mutate(&q, sub, ind));
            t.extend(r.seq(50));
            let (x, y) = (align::align_at(&q, &t, 0, 50, &sc, &mut b, true), align_at(&q, &t, 0, 50, &sc, 160));
            assert_eq!(rescore(&y, &q, &t, &sc), y.score);
            assert!(y.score as f64 >= 0.98 * x.score as f64 - 60.0, "{} {}", y.score, x.score);
            let e = (q.len(), t.len());
            let y = align_at(&q, &t, e.0, e.1 - 50, &sc, 160);
            assert_eq!(rescore(&y, &q, &t, &sc), y.score);
        }
    }

    #[test]
    fn odd_input() {
        let sc = Scoring::new(0.2, 0.4);
        assert_eq!(align_at(&[], &[], 0, 0, &sc, 200).score, 0);
        assert_eq!(align_at(&[4; 50], &[4; 90], 20, 30, &sc, 200).score, 0);
        let s = Rng(5).seq(30_000);
        let a = align_at(&s, &s, 15_000, 15_000, &sc, 200);
        assert_eq!((a.qs, a.te, a.ops.len()), (0, 30_000, 1));
        assert_eq!(a.score, rescore(&a, &s, &s, &sc));
    }
}
