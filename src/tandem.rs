//! Tandem repeats. Microsatellites are maximal-scoring runs of self-matches at a short lag. Longer
//! periods are proposed by distances between recurring k-mers and confirmed by aligning the sequence
//! with itself shifted by one period, which gives array limits and a proper score in one step.

use crate::align::*;
use crate::codon::stop;
use crate::family::with_buf;
use crate::seq::*;
use rayon::prelude::*;

#[derive(Clone, Debug)]
pub struct Array {
    pub iv: Iv,
    pub period: u32,
    pub unit: Vec<u8>,
    pub copies: f32,
    /// mean identity of the array to its unit consensus
    pub ident: f32,
    pub score: i32,
    /// part of a host gene, not a repeat to mask
    pub coding: bool,
}

#[derive(Clone, Debug)]
pub struct TandemOpts { pub max_simple: usize, pub simple_score: i32, pub max_period: usize, pub min_copies: f32 }
impl Default for TandemOpts { fn default() -> Self { TandemOpts { max_simple: 9, simple_score: 16, max_period: 2500, min_copies: 2.5 } } }

/// Overlapping chunks of every sequence: (start, end, start of the part this chunk owns, its end).
fn tiles(g: &Genome, size: u32, lap: u32) -> Vec<(u32, u32, u32, u32)> {
    let mut v = vec![];
    for (o, l) in g.offs.iter().zip(&g.lens) {
        let mut s = 0;
        while s < *l { let e = (s + size).min(*l); v.push((o + s.saturating_sub(lap), o + (e + lap).min(*l), o + s, o + e)); s = e; }
    }
    v
}

/// Bases of the longest open frame, and whether it is on the other strand.
pub fn longest(s: &[u8]) -> (usize, bool) {
    let r = revcomp(s);
    let mut best = (0, false);
    for (s, rev) in [(s, false), (&r[..], true)] { for f in 0..3 {
        let mut run = 0;
        for c in s[f.min(s.len())..].chunks_exact(3) {
            run = if stop(c) { 0 } else { run + 3 };
            if run > best.0 { best = (run, rev); }
        }
    } }
    best
}

/// Whether an array is part of a repetitive protein, not a satellite: a frame stays free of stops
/// over much of it although its copies differ.
pub fn coding(g: &Genome, a: &Array) -> bool {
    let len = a.iv.len();
    if a.unit.is_empty() || !(300..=200_000).contains(&len) { return false; }
    let s = g.slice(a.iv);
    let (best, rev) = longest(s);
    // chance of a stop codon given the bases of this strand
    let p = |b: u8| s.iter().filter(|&&c| c == if rev { 3 - b } else { b }).count() as f64 / len as f64;
    let rate = p(3) * p(0) * (p(0) + 2.0 * p(2));
    if best * 5 < len as usize * 2 { return false; }
    // Identical copies of a unit say nothing new: codons that count are those of one round of the
    // frame through the unit and those that changed between copies. High GC
    // content or strand asymmetry alone can keep a frame open.
    let unit = a.period as f64 / if a.period % 3 == 0 { 3.0 } else { 1.0 };
    let codons = best as f64 / 3.0;
    let n = codons.min(unit + (codons - unit).max(0.0) * (3.0 * (1.0 - a.ident as f64)).min(1.0));
    // chance that no stop interrupts the frame. Units of proteins are whole codons long; those of
    // minisatellites are so only by chance, and have to be more than poor in stops
    let open = |rate: f64| 6.0 * (len as f64 / best as f64) * (1.0 - rate).powf(n) < 0.02;
    open(3.0 / 64.0) && (a.period % 3 == 0 && a.period >= 10 || open(rate))
}

/// Microsatellites: at each lag, runs scored +1 per self-match and -4 per mismatch.
pub fn simple(g: &Genome, o: &TandemOpts) -> Vec<Array> {
    let mut v: Vec<Array> = tiles(g, 1 << 20, 2000).into_par_iter().flat_map_iter(|(s, e, os, oe)| {
        let c = g.slice(Iv::new(s, e));
        let mut hits: Vec<(i32, u32, u32, u32)> = vec![];
        for d in 1..=o.max_simple {
            let (mut cur, mut st, mut best, mut be) = (0i32, 0usize, 0i32, 0usize);
            for i in d..=c.len() {
                let sc = if i == c.len() { -1000 } else if c[i] < 4 && c[i] == c[i - d] { 1 } else { -4 };
                if cur == 0 { st = i; }
                cur += sc;
                if cur > best { best = cur; be = i + 1; }
                if cur <= 0 || cur < best - 12 {
                    // a unit must repeat at least three times
                    if best >= o.simple_score.max(2 * d as i32) { hits.push((best, (st - d) as u32, be as u32, d as u32)); }
                    cur = 0; best = 0;
                }
            }
        }
        hits.sort_unstable_by_key(|h| (h.1, std::cmp::Reverse(h.0), h.3));
        let mut keep: Vec<(i32, u32, u32, u32)> = vec![];
        for h in hits {
            if let Some(l) = keep.last_mut() {
                let ov = l.2.min(h.2).saturating_sub(h.1);
                if ov * 2 > (h.2 - h.1).min(l.2 - l.1) {
                    // multiples of the true period score slightly less; a clearly better period wins
                    if h.0 as f32 > 1.15 * l.0 as f32 && h.2 - h.1 > l.2 - l.1 { *l = h; }
                    continue;
                }
            }
            keep.push(h);
        }
        keep.into_iter().filter(move |h| { let a = s + h.1; a >= os && a < oe }).map(|h| {
            let iv = Iv::new(s + h.1, s + h.2);
            let unit = canonical(&unit_vote(g.slice(iv), h.3 as usize));
            let l = iv.len() as f32;
            Array { iv, period: unit.len() as u32, copies: l / unit.len() as f32, unit, ident: 1.0 - ((l - h.3 as f32 - h.0 as f32) / 5.0) / l, score: h.0 * 10, coding: false }
        }).collect::<Vec<_>>()
    }).collect();
    v.sort_by_key(|a| a.iv);
    v
}

fn unit_vote(s: &[u8], d: usize) -> Vec<u8> {
    let mut c = vec![[0u32; 5]; d];
    for (i, &b) in s.iter().enumerate() { c[i % d][b as usize] += 1; }
    c.iter().map(|x| (0..4).max_by_key(|&k| (x[k], std::cmp::Reverse(k))).unwrap() as u8).collect()
}

/// Smallest rotation over both strands, after reducing to the primitive period.
pub fn canonical(u: &[u8]) -> Vec<u8> {
    let n = u.len();
    let p = (1..=n).find(|&p| n % p == 0 && (p..n).all(|i| u[i] == u[i - p])).unwrap_or(n);
    let u = &u[..p];
    let r = revcomp(u);
    let mut best: Option<Vec<u8>> = None;
    for s in [u, &r[..]] {
        for k in 0..p {
            let v: Vec<u8> = s[k..].iter().chain(&s[..k]).copied().collect();
            if best.as_ref().is_none_or(|b| v < *b) { best = Some(v); }
        }
    }
    best.unwrap()
}

/// Low-complexity sequence that is not periodic enough to be a tandem repeat: windows whose base and
/// dinucleotide composition is far from the genome's own. They are arrays of one copy, without a unit.
pub fn low_complexity(g: &Genome, sc: &Scoring, known: &Mask) -> Vec<Array> {
    const W: usize = 40;
    const NEED: i32 = 230; // score units (23 nats)
    let v: Vec<Iv> = tiles(g, 1 << 20, 0).into_par_iter().flat_map_iter(|(s, e, _, _)| {
        let c = g.slice(Iv::new(s, e));
        (0..c.len().saturating_sub(W)).step_by(8).filter_map(|i| {
            let iv = Iv::new(s + i as u32, s + (i + W) as u32);
            (known.count_in(iv) == 0 && composition_bonus(&c[i..i + W], &sc.bg, sc.unit) >= NEED).then_some(iv)
        }).collect::<Vec<_>>()
    }).collect();
    merge(v, 0).into_iter().map(|iv| Array { iv, period: iv.len(), unit: vec![], copies: 1.0, ident: 1.0, score: iv.len() as i32, coding: false }).collect()
}

const K: usize = 8;

/// Minisatellites and satellites with periods above the microsatellite range.
pub fn arrays(g: &Genome, sc: &Scoring, simple: &Mask, o: &TandemOpts) -> Vec<Array> {
    let mut v: Vec<Array> = tiles(g, 1 << 20, 0).into_par_iter().flat_map_iter(|(_, _, os, oe)| scan(g, sc, simple, o, os, oe)).collect();
    v.sort_by_key(|a| (a.iv, a.period));
    // arrays crossing tile limits are found from both sides
    let mut out: Vec<Array> = vec![];
    for a in v {
        if let Some(l) = out.last_mut() {
            let ov = l.iv.overlap(&a.iv);
            if ov * 2 > a.iv.len().min(l.iv.len()) {
                if a.iv.len() > l.iv.len() || (a.iv.len() * 10 > l.iv.len() * 9 && a.period < l.period) { let iv = Iv::new(l.iv.s.min(a.iv.s), l.iv.e.max(a.iv.e)); *l = a; l.iv = iv; } else { l.iv.e = l.iv.e.max(a.iv.e); }
                l.copies = l.iv.len() as f32 / l.period as f32;
                continue;
            }
        }
        out.push(a);
    }
    out
}

fn scan(g: &Genome, sc: &Scoring, simple: &Mask, o: &TandemOpts, os: u32, oe: u32) -> Vec<Array> {
    const WIN: u32 = 1024;
    let b = g.bounds(os);
    let mut last = vec![0u32; 1 << (2 * K)];
    let mut out: Vec<Array> = vec![];
    let mut ev: Vec<(u32, u32)> = vec![]; // (lag, position)
    let mut covered = os;
    let from = os.saturating_sub(o.max_period as u32).max(b.s);
    let (mut x, mut l) = (0usize, 0usize);
    let mut wend = os + WIN;
    let mut p = from;
    while p <= oe {
        if p >= wend || p == oe {
            // look for a lag shared by several recurring k-mers of this window
            ev.sort_unstable();
            let mut cand: Vec<(usize, u32, u32)> = vec![];
            let mut i = 0;
            while i < ev.len() {
                let j = i + ev[i..].partition_point(|e| e.0 <= ev[i].0 + 1 + ev[i].0 / 64);
                if j - i >= 6 { let m = (i + j) / 2; cand.push((j - i, ev[m].0, ev[m].1)); i = j; } else { i += 1; }
            }
            cand.sort_unstable_by_key(|c| (std::cmp::Reverse(c.0), c.1));
            let mut tried = 0;
            for (_, d, at) in cand {
                if at < covered { continue; }
                tried += 1;
                if tried > 3 { break; }
                if let Some(a) = confirm(g, sc, o, b, at, d) {
                    covered = covered.max(a.iv.e);
                    out.push(a);
                }
            }
            ev.clear();
            wend += WIN;
            if p == oe { break; }
            // jump over what has just been explained
            if covered > p + WIN { let q = covered.min(oe); if q > p { p = q.saturating_sub(K as u32).max(p); l = 0; x = 0; while wend <= p { wend += WIN; } } }
        }
        let c = g.codes[p as usize];
        if c > 3 { l = 0; x = 0; p += 1; continue; }
        x = (x << 2 | c as usize) & ((1 << (2 * K)) - 1);
        l += 1;
        if l >= K {
            let q = p + 1 - K as u32;
            let prev = last[x];
            last[x] = q;
            if prev >= from && prev < q && q >= os {
                let d = q - prev;
                if d > o.max_simple as u32 && d <= o.max_period as u32 && !simple.get(q as usize + K / 2) { ev.push((d, q)); }
            }
        }
        p += 1;
    }
    out
}

/// Extension of a self-alignment whose lag may grow and shrink by so many bases.
fn shifted<const REV: bool>(a: &[u8], b: &[u8], sc: &Scoring, (grow, shrink): (u32, u32)) -> Ext {
    with_buf(|bf| {
        bf.drift = if REV { (shrink as usize, grow as usize) } else { (grow as usize, shrink as usize) };
        let e = extend::<REV>(a, b, sc, bf, false);
        bf.drift = FREE;
        e
    })
}

/// Align the sequence with itself one period on, then derive the unit consensus.
fn confirm(g: &Genome, sc: &Scoring, o: &TandemOpts, b: Iv, at: u32, d: u32) -> Option<Array> {
    // the k-mer at `at` recurs at `at - d`
    let (mut lo, mut hi) = (at, at);
    let mut score = 0;
    // extend in steps so that very long arrays need little memory
    let step = 20_000u32;
    // half a period from the first lag, over all steps: a lag that shrinks step by step ends at none, where
    // everything is alike
    let left = |q: u32, t: u32| ((d + d / 2).saturating_sub(t - q), (t - q).saturating_sub(d - d / 2));
    let (mut q, mut t) = (at - d, at);
    loop { // rightwards
        let s1 = g.slice(Iv::new(q, (q + step).min(b.e)));
        let s2 = g.slice(Iv::new(t, (t + step).min(b.e)));
        let e = shifted::<false>(s1, s2, sc, left(q, t));
        score += e.score;
        q += e.q as u32; t += e.t as u32; hi = hi.max(t);
        if e.t < step as usize - 2000 || t - q < d / 2 { break; }
        if t >= b.e { break; }
    }
    let (mut q, mut t) = (at - d, at);
    loop { // leftwards
        let s1 = g.slice(Iv::new(q.saturating_sub(step).max(b.s), q));
        let s2 = g.slice(Iv::new(t.saturating_sub(step).max(b.s), t));
        let e = shifted::<true>(s1, s2, sc, left(q, t));
        score += e.score;
        q -= e.q as u32; t -= e.t as u32; lo = lo.min(q);
        if e.t < step as usize - 2000 || t - q < d / 2 || q <= b.s { break; }
    }
    lo = lo.min(at - d);
    let iv = Iv::new(lo, hi);
    let need = sc.score_for_evalue(0.001, o.max_period as f64, g.span() as f64);
    let len = iv.len();
    let copies = len as f32 / d as f32;
    let min = if d > 500 { 4.0 } else { o.min_copies };
    if copies < min || score < need || score - composition_bonus(&g.slice(iv)[..(len as usize).min(3000)], &sc.bg, sc.unit) < need { return None; }
    let (unit, ident) = unit_consensus(g, sc, iv, d)?;
    if ident < 0.6 { return None; }
    Some(Array { iv, period: unit.len() as u32, copies: len as f32 / unit.len() as f32, unit, ident, score, coding: false })
}

/// Align the array with a perfect repetition of a unit, vote per unit position, and repeat; then
/// reduce units that are themselves repeats of a shorter one.
fn unit_consensus(g: &Genome, sc: &Scoring, iv: Iv, d: u32) -> Option<(Vec<u8>, f32)> {
    let span = iv.len().min((d * 40).max(3000));
    let s = iv.s + iv.len() / 2 - span / 2;
    let t = g.slice(Iv::new(s, s + span));
    let mid = t.len() / 2;
    let at = mid.min(t.len() - d as usize);
    let mut unit = t[at..at + d as usize].to_vec();
    let mut ident = 0.0;
    for round in 0..3 {
        let n = unit.len();
        let reps = t.len() / n + 2;
        let q: Vec<u8> = unit.iter().cycle().take(reps * n).copied().collect();
        let start = (at / n).min(reps - 1) * n;
        let a = with_buf(|b| align_at(&q, t, start, at, sc, b, true));
        ident = a.stats(&q, t).identity() as f32;
        let mut base = vec![[0u32; 4]; n];
        let (mut del, mut cov) = (vec![0u32; n], vec![0u32; n]);
        let mut ins: Vec<Vec<(usize, usize)>> = vec![vec![]; n];
        let (mut i, mut j) = (a.qs, a.ts);
        for &(op, l) in &a.ops {
            let l = l as usize;
            match op {
                Op::M => { for x in 0..l { cov[(i + x) % n] += 1; if t[j + x] < 4 { base[(i + x) % n][t[j + x] as usize] += 1; } } i += l; j += l; }
                Op::I => { for x in 0..l { cov[(i + x) % n] += 1; del[(i + x) % n] += 1; } i += l; }
                Op::D => { ins[i % n].push((j, l)); j += l; }
            }
        }
        let mut u = vec![];
        for x in 0..n {
            if ins[x].len() as u32 * 2 > cov[x] && cov[x] > 1 {
                let mut l: Vec<usize> = ins[x].iter().map(|y| y.1).collect();
                l.sort_unstable();
                let l = l[l.len() / 2];
                if let Some(y) = ins[x].iter().find(|y| y.1 == l) { u.extend_from_slice(&t[y.0..y.0 + l]); }
            }
            if cov[x] > 0 && del[x] * 2 > cov[x] { continue; }
            u.push(if cov[x] == 0 { unit[x] } else { (0..4).max_by_key(|&k| (base[x][k], (unit[x] as usize == k) as u8)).unwrap() as u8 });
        }
        if u.len() < 5 { return None; }
        if round == 2 || u == unit { unit = u; break; }
        unit = u;
    }
    // a period that is a multiple of the true one shows up as a nearly perfect sub-period
    let n = unit.len();
    for parts in (2..=(n / 10).clamp(1, 12)).rev() {
        let p = (n as f64 / parts as f64).round() as usize;
        if p < 10 { continue; }
        let q: Vec<u8> = unit.iter().cycle().take(n + p).copied().collect();
        let a = with_buf(|b| align_at(&q[..n], &q[p..], 0, 0, sc, b, true));
        let st = a.stats(&q[..n], &q[p..]);
        // a large gap would merely restore the full period
        if a.qe * 10 > n * 9 && st.identity() > 0.75 && ((st.ins + st.del) as usize) < p / 2 { return Some((unit[..p].to_vec(), ident)); }
    }
    Some((unit, ident))
}

#[cfg(test)]
mod tests {
    use super::*;
    fn genome(parts: Vec<Vec<u8>>) -> Genome { Genome::from_seqs(&[("t".into(), parts.concat())]) }

    #[test]
    fn microsatellites() {
        let mut r = Rng(4);
        let g = genome(vec![r.seq(5000), encode("CA".repeat(15).as_bytes()), r.seq(5000), encode("AATG".repeat(9).as_bytes()), r.seq(3000), encode("A".repeat(24).as_bytes()), r.seq(100)]);
        let v = simple(&g, &TandemOpts::default());
        assert_eq!(v.len(), 3, "{v:?}");
        assert_eq!(decode(&v[0].unit), "AC");
        assert!(v[0].iv.s.abs_diff(g.offs[0] + 5000) <= 2 && v[0].iv.len().abs_diff(30) <= 3);
        assert_eq!(v[1].period, 4);
        assert_eq!(v[2].period, 1);
    }

    #[test]
    fn satellites_of_many_periods() {
        for (seed, p, n, div) in [(1, 171, 300, 0.12), (2, 33, 12, 0.05), (3, 12, 9, 0.0), (4, 700, 8, 0.08), (5, 181, 5, 0.15), (6, 1900, 6, 0.05)] {
            let mut r = Rng(seed);
            let u = r.seq(p);
            let arr: Vec<u8> = (0..n).flat_map(|_| r.mutate(&u, div, div * 0.1)).collect();
            let al = arr.len();
            let g = genome(vec![r.seq(20_000), arr, r.seq(20_000)]);
            let v = arrays(&g, &Scoring::new(0.18, 0.5), &Mask::new(g.span()), &TandemOpts::default());
            assert_eq!(v.len(), 1, "period {p}: {:?}", v.iter().map(|a| (a.iv, a.period)).collect::<Vec<_>>());
            assert!((v[0].period as i64 - p as i64).abs() <= 1 + p as i64 / 100, "period {p} got {}", v[0].period);
            assert!(v[0].iv.s.abs_diff(g.offs[0] + 20_000) < 30 && (v[0].iv.len() as i64 - al as i64).abs() < 60, "{:?} {al}", v[0].iv);
        }
    }

    #[test]
    fn arrays_end_where_their_lag_would_vanish() {
        // neighbours are more alike than units a few copies apart, so shorter lags score better and better
        for (seed, p, div, len, lag) in [(1, 5, 0.02, 33_000, 20), (2, 6, 0.02, 33_000, 36), (3, 19, 0.04, 34_000, 114), (4, 10, 0.08, 27_000, 20)] {
            let mut r = Rng(seed);
            let (mut u, mut arr) = (r.seq(p), vec![]);
            while arr.len() < len { arr.extend(&u); u = r.mutate(&u, div, 0.0); }
            let g = genome(vec![arr, r.seq(60_000)]);
            let b = g.bounds(g.offs[0]);
            let a = confirm(&g, &Scoring::new(0.18, 0.5), &TandemOpts::default(), b, b.s + 9000, lag);
            assert!(a.is_none_or(|a| a.iv.e < b.s + len as u32 + 1500), "period {p}");
        }
    }

    #[test]
    fn arrays_go_on_behind_displaced_copies() {
        // many copies lack a third, so that the lag is often out of step where a part of the search ends
        for (seed, p, cut) in [(1, 12, 4), (2, 20, 7), (3, 32, 10)] {
            let mut r = Rng(seed);
            let u = r.seq(p);
            let mut arr = vec![];
            while arr.len() < 300_000 { arr.extend(&u[if r.below(6) == 0 { cut } else { 0 }..]); }
            let n = arr.len() as u32;
            let g = genome(vec![r.seq(1000), arr, r.seq(1000)]);
            let b = g.bounds(g.offs[0]);
            let a = confirm(&g, &Scoring::new(0.18, 0.5), &TandemOpts::default(), b, b.s + 5000, p as u32).unwrap();
            assert!(a.iv.len() > n / 10 * 9, "unit {p}: {} of {n}", a.iv.len());
        }
    }

    #[test]
    fn repetitive_proteins_are_told_apart() {
        let mut r = Rng(12);
        let mut u = vec![];
        while u.len() < 420 { let c = r.seq(3); if !matches!(c[..], [3, 0, 0] | [3, 0, 2] | [3, 2, 0]) { u.extend(c); } }
        let arr = |u: &[u8]| Array { iv: Iv::new(0, 0), period: u.len() as u32, unit: u.to_vec(), copies: 20.0, ident: 1.0, score: 0, coding: false };
        for (unit, want) in [(u.clone(), true), (revcomp(&u), true), (r.seq(420), false), (u[..60].to_vec(), false)] {
            let g = genome(vec![unit.repeat(20)]);
            let mut a = arr(&unit);
            a.iv = g.bounds(g.offs[0]);
            assert_eq!(coding(&g, &a), want);
        }
        // sequence that has hardly a chance of a stop codon is no protein for the lack of one
        for unit in ["GGGACACAGGGCTGTGGTGAGGGGGGGGTGGGGG", "GGAA", "CA"] {
            let u = encode(unit.as_bytes());
            let x: Vec<u8> = (0..3000 / u.len()).flat_map(|_| r.mutate(&u, 0.08, 0.0)).collect();
            let g = genome(vec![x]);
            let mut a = arr(&u);
            (a.iv, a.ident) = (g.bounds(g.offs[0]), 0.92);
            assert!(!coding(&g, &a), "{unit}");
        }
    }

    #[test]
    fn random_sequence_has_none() {
        let mut r = Rng(8);
        let g = genome(vec![r.seq(2_000_000)]);
        assert!(arrays(&g, &Scoring::new(0.18, 0.5), &Mask::new(g.span()), &TandemOpts::default()).is_empty());
        assert!(simple(&g, &TandemOpts::default()).len() <= 1);
    }
}
