//! Selection test. Copies of host genes are held by purifying selection, so differences between them
//! gather at third codon positions; copies of transposable elements mostly decay neutrally after
//! insertion, whatever they encode. This separates multi-copy gene families from repeats without
//! any protein database.

use crate::family::*;
use crate::seq::*;

/// Outcome of the test: log-likelihood ratio (nats) for codon-phased against uniform variation, bases
/// in the reading frames that showed it, and the third-position share of the variation there.
#[derive(Clone, Copy, Debug, Default)]
pub struct Selection { pub llr: f32, pub bases: u32, pub third: f32 }

/// Open stretches (at least `min` bases without a stop) of one strand and frame: (start, end).
fn open(s: &[u8], frame: usize, min: usize) -> Vec<(usize, usize)> {
    let mut v = vec![];
    let mut a = frame;
    let mut i = frame;
    while i + 3 <= s.len() {
        let stop = s[i] == 3 && ((s[i + 1] == 0 && (s[i + 2] == 0 || s[i + 2] == 2)) || (s[i + 1] == 2 && s[i + 2] == 0));
        if stop { if i - a >= min { v.push((a, i)); } a = i + 3; }
        i += 3;
    }
    if i > a && i - a >= min { v.push((a, i)); }
    v
}

pub fn selection(g: &Genome, cons: &[u8], copies: &[Copy]) -> Selection {
    let sel = select(copies, cons.len(), 40, 200);
    if sel.len() < 2 { return Selection::default(); }
    let p = Pileup::new(g, cons.len(), &sel);
    let n = cons.len();
    // Substitutions shared by descent are not independent, so each column counts the number of
    // different alternative bases rather than the number of copies carrying them.
    let var: Vec<f64> = (0..n).map(|i| (0..4).filter(|&b| b != cons[i] as usize && p.base[i][b] > 0).count() as f64).collect();
    let rc = revcomp(cons);
    let mut found: Vec<(f64, usize, usize, f64)> = vec![];
    for rev in [false, true] {
        let s = if rev { &rc[..] } else { cons };
        for f in 0..3 {
            for (a, b) in open(s, f, 90) {
                // best sub-stretch by windows, since an open frame usually overshoots the exon
                let w = 90;
                let mut run: Option<(usize, usize, [f64; 3], [f64; 3])> = None;
                let close = |r: &mut Option<(usize, usize, [f64; 3], [f64; 3])>, found: &mut Vec<(f64, usize, usize, f64)>| {
                    if let Some((x, y, m, c)) = r.take() {
                        let l = llr(&m, &c);
                        let t = m[0] + m[1] + m[2];
                        if l > 0.0 { let (x, y) = if rev { (n - y, n - x) } else { (x, y) }; found.push((l, x, y, m[2] / t.max(1.0))); }
                    }
                };
                for x in (a..b).step_by(w) {
                    let y = (x + w).min(b);
                    let (mut m, mut c) = ([0.0; 3], [0.0; 3]);
                    for k in x..y { let i = if rev { n - 1 - k } else { k }; if p.cov[i] >= 2 { m[(k - a) % 3] += var[i]; c[(k - a) % 3] += 1.0; } }
                    let phased = m[2] > m[0] && m[2] > m[1];
                    if phased {
                        match &mut run { Some(r) => { r.1 = y; for j in 0..3 { r.2[j] += m[j]; r.3[j] += c[j]; } } None => run = Some((x, y, m, c)) }
                    } else { close(&mut run, &mut found); }
                }
                close(&mut run, &mut found);
            }
        }
    }
    // keep the best non-overlapping stretches; each carries the cost of having been searched for
    found.sort_by(|a, b| b.0.total_cmp(&a.0).then(a.1.cmp(&b.1)));
    let mut used: Vec<(usize, usize)> = vec![];
    let (mut t, mut bases, mut third) = (0.0, 0, 0.0);
    for (l, a, b, th) in found {
        if l < 4.0 || used.iter().any(|u| u.0 < b && a < u.1) { continue; }
        used.push((a, b));
        t += l - 3.0; bases += b - a; third += th * (b - a) as f64;
    }
    Selection { llr: t as f32, bases: bases as u32, third: if bases > 0 { (third / bases as f64) as f32 } else { 0.0 } }
}

/// Likelihood gain from letting the third position vary at its own (higher) rate.
fn llr(m: &[f64; 3], c: &[f64; 3]) -> f64 {
    let (m12, c12, m3, c3) = (m[0] + m[1], c[0] + c[1], m[2], c[2]);
    let (mt, ct) = (m12 + m3, c12 + c3);
    if c3 < 10.0 || m3 / c3 <= m12 / c12 { return 0.0; }
    let term = |m: f64, c: f64| if m > 0.0 { m * (m / c).ln() } else { 0.0 };
    term(m12, c12) + term(m3, c3) - term(mt, ct)
}
