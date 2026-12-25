//! How likely a family is to be a genuine repeat, whatever its class: a logistic model over the
//! evidence. Weights were fitted to reference annotations (`eval/fit_confidence.py`).

use crate::family::*;
use crate::types::*;

pub const NAMES: [&str; 16] = ["independent", "full_length", "edge_low", "edge_high", "tsd", "structure", "te_domains", "host_domains", "selection", "spread", "identity", "length", "full_share", "coverage_even", "low_copy", "te_any"];

/// Evidence in the order of `NAMES`, scaled to roughly 0..3.
pub fn features(m: &Model, copies: &[Copy], selection: f32) -> [f32; NAMES.len()] {
    let e = &m.ev;
    let n = e.independent.max(1) as f32;
    let bits = |host: bool| m.domains.iter().filter(|d| (d.role == "host") == host && d.evalue < 1e-5).map(|d| d.bits).sum::<f32>();
    let (lo, hi) = (e.edge5_llr.min(e.edge3_llr), e.edge5_llr.max(e.edge3_llr));
    // copies gathered in few places are tandem or segmental duplications rather than insertions
    let mut p: Vec<u32> = copies.iter().map(|c| c.iv.s).collect();
    p.sort_unstable();
    let places = p.windows(2).filter(|w| w[1] - w[0] > 50_000).count() + 1;
    let len = m.cons.len() as f32;
    let id = copies.iter().map(|c| c.ident).sum::<f32>() / copies.len().max(1) as f32;
    // how evenly copies cover the consensus: low when a few long copies carry most of its length
    let mut cov = vec![0f32; 20];
    for c in copies { for b in 0..20 { let x = (b as f32 + 0.5) / 20.0 * len; if c.qs as f32 <= x && x < c.qe as f32 { cov[b] += 1.0; } } }
    let top = cov.iter().cloned().fold(1.0, f32::max);
    let even = cov.iter().sum::<f32>() / 20.0 / top;
    let (te, host) = (bits(false), bits(true));
    [
        n.ln() / 2.0,
        (1.0 + e.full_length as f32).ln() / 2.0,
        (lo.max(0.0) / 30.0).min(2.0),
        (hi.max(0.0) / 30.0).min(2.0),
        (e.tsd_llr.max(0.0) / 15.0).min(2.0),
        if e.tir_len >= 8 || e.ltr_len >= 80 || (m.class != "Unknown" && m.domains.is_empty()) { 1.0 } else { 0.0 },
        (te / 50.0).min(3.0),
        (host / 50.0).min(3.0),
        (selection / 20.0).min(2.0),
        places as f32 / copies.len().max(1) as f32,
        (id - 0.7) * 5.0,
        (len / 100.0).max(0.1).ln(),
        (e.full_length as f32 / n).min(1.0),
        even,
        if n < 5.0 { 1.0 } else { 0.0 },
        if te > 25.0 { 1.0 } else { 0.0 },
    ]
}

/// Intercept and weights in the order of `NAMES`.
const BIAS: f32 = -1.007;
const W: [f32; NAMES.len()] = [1.226, 0.855, -0.560, 0.835, 0.234, 1.201, 1.202, -1.356, -0.455, 2.624, 0.686, -0.143, -0.828, -2.825, 0.568, 0.830];

pub fn probability(x: &[f32; NAMES.len()]) -> f32 {
    let z = BIAS + x.iter().zip(&W).map(|(a, b)| a * b).sum::<f32>();
    1.0 / (1.0 + (-z).exp())
}
