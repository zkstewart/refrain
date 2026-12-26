//! How likely a family is to be a genuine repeat, whatever its class: a logistic model over the
//! evidence. Weights were fitted to reference annotations (`eval/fit_confidence.py`).

use crate::codon::Codons;
use crate::family::*;
use crate::relate::{self, Link};
use crate::seq::*;
use crate::types::*;

pub const NAMES: [&str; 25] = ["independent", "full_length", "edge_low", "edge_high", "tsd", "structure", "te_domains", "host_domains", "selection", "spread", "identity", "length", "full_share", "coverage_even", "low_copy", "te_any", "open_frame", "splice", "selection_no_te", "unclassed", "reads_as_gene", "reads_as_gene_te", "places", "kin", "kin_score"];

/// Evidence in the order of `NAMES`, scaled to roughly 0..3.
pub fn features(g: &Genome, m: &Model, copies: &[Copy], selection: f32, coding: f32, kin: Option<&Link>) -> [f32; NAMES.len()] {
    let e = &m.ev;
    let n = e.independent.max(1) as f32;
    let bits = |host: bool| m.domains.iter().filter(|d| (d.role == "host") == host && d.evalue < 1e-5).map(|d| d.bits).sum::<f32>();
    let (lo, hi) = (e.edge5_llr.min(e.edge3_llr), e.edge5_llr.max(e.edge3_llr));
    // copies gathered in few places are tandem or segmental duplications rather than insertions
    let mut p: Vec<u32> = copies.iter().map(|c| c.iv.s).collect();
    p.sort_unstable();
    // (in a small genome even scattered copies lie close together)
    let apart = (g.total() / 2000).clamp(4_000, 50_000) as u32;
    let places = p.windows(2).filter(|w| w[1] - w[0] > apart).count() + 1;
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
        if te > 25.0 { 0.0 } else { open_frame(&m.cons) },
        splice(g, m, copies),
        if te > 25.0 { 0.0 } else { (selection / 10.0).min(3.0) },
        if m.class == "Unknown" { 1.0 } else { 0.0 },
        // the same number of copies means less in a larger genome; not extrapolated beyond the sizes
        // the weights were fitted on
        // coding sequence like that of the host's own genes; expected in transposons that encode proteins
        if te > 25.0 { 0.0 } else { (coding * 2.0).min(1.5) },
        if te > 25.0 { (coding * 2.0).min(1.5) } else { 0.0 },
        (places as f32).ln() / 2.0,
        // resemblance to families whose nature is proven
        kin.map_or(0.0, |k| k.cover),
        kin.map_or(0.0, |k| (k.score as f32 / 300.0).ln().clamp(0.0, 3.0) + 0.3),
    ]
}

/// Whether a family is a transposon beyond reasonable doubt, by proteins, structure or target sites.
pub fn proven(m: &Model) -> bool {
    let te: f32 = m.domains.iter().filter(|d| d.evalue < 1e-5 && !matches!(d.class.as_str(), "host" | "Ambiguous" | "Unknown")).map(|d| d.bits).sum();
    let intact = m.ev.notes.iter().find_map(|n| n.strip_prefix("intact=")).and_then(|n| n.parse::<u32>().ok()).unwrap_or(0);
    te >= 50.0 || intact >= 3 || m.ev.tsd_llr >= 18.6
}

/// What the structure of an intact LTR element is worth by itself: the confidence it was found with,
/// unless it encodes a host protein or its copies read like host genes, two of which can pass for LTRs.
pub fn structure(m: &Model, coding: f32) -> f32 {
    let host = m.domains.iter().any(|d| d.role == "host" && d.evalue < 1e-5);
    let intact = m.ev.ltr_len > 0 && m.ev.notes.iter().any(|n| n.starts_with("intact="));
    if intact && (coding < 0.2 && !host || proven(m)) { m.ev.confidence } else { 0.0 }
}

/// For every family, its closest relative among the proven ones (itself excluded).
pub fn kinship(models: &[Model], gc: f64) -> Vec<Option<Link>> {
    let p: Vec<bool> = models.iter().map(proven).collect();
    let all = vec![true; models.len()];
    relate::links(models, &all, &p, gc).into_iter().map(|v| v.into_iter().next()).collect()
}

/// Share of a family's sequence, over a sample of its copies, that reads as host coding sequence.
pub fn coding_share(g: &Genome, codons: Option<&Codons>, copies: &[Copy]) -> f32 {
    let Some(m) = codons else { return 0.0 };
    let long: Vec<&Copy> = copies.iter().filter(|c| c.iv.len() >= 60).collect();
    let step = long.len().div_ceil(60).max(1);
    let (mut n, mut k) = (0u64, 0u64);
    for c in long.iter().step_by(step) {
        let b = m.best(g.slice(c.iv));
        n += c.iv.len() as u64;
        // long sequence has more chances
        if b.score >= if c.iv.len() < 400 { m.likely } else { m.sure } { k += b.len() as u64; }
    }
    if n == 0 { 0.0 } else { k as f32 / n as f32 }
}

/// Surprise (in units of 5 nats, at most 3) of the longest stop-free stretch over all six frames.
fn open_frame(s: &[u8]) -> f32 {
    let r = revcomp(s);
    let gc = s.iter().filter(|&&c| c == 1 || c == 2).count() as f32 / s.len().max(1) as f32;
    let (at, gc) = ((1.0 - gc) / 2.0, gc / 2.0);
    let stop = (at * at * at + 2.0 * at * at * gc).max(0.005); // TAA, TAG, TGA
    let mut best = 0;
    for s in [s, &r[..]] { for f in 0..3 {
        let mut run = 0;
        for c in s[f.min(s.len())..].chunks_exact(3) {
            run = if matches!(c, [3, 0, 0] | [3, 0, 2] | [3, 2, 0]) { 0 } else { run + 1 };
            best = best.max(run);
        }
    } }
    let l = -(best as f32) * (1.0 - stop).ln() - (2.0 * s.len() as f32).max(1.0).ln();
    (l.max(0.0) / 5.0).min(3.0)
}

/// Share of complete copies lying exactly between splice signals (AG before, GT after, on either
/// strand), beyond what chance placement gives: copies of an exon rather than of an element.
fn splice(g: &Genome, m: &Model, copies: &[Copy]) -> f32 {
    let n = m.cons.len() as u32;
    let full: Vec<&Copy> = copies.iter().filter(|c| c.qs <= 12 && c.qe + 12 >= n).take(60).collect();
    if full.len() < 3 { return 0.0; }
    // sequence around each end in consensus orientation; the ends may be off by a few bases, but by
    // the same amount in every copy
    let end = |c: &Copy, right: bool| -> Vec<u8> {
        let b = g.bounds(c.iv.s);
        let up = right != c.rev;
        let p = if up { c.iv.e + if right { n - c.qe } else { c.qs } } else { c.iv.s.saturating_sub(if right { n - c.qe } else { c.qs }) };
        let at = |k: i64| { let q = p as i64 + k; if q < b.s as i64 || q >= b.e as i64 { N } else { g.codes[q as usize] } };
        let v: Vec<u8> = (-10i64..10).map(at).collect();
        if c.rev { revcomp(&v) } else { v }
    };
    let (l, r): (Vec<_>, Vec<_>) = full.iter().map(|c| (end(c, false), end(c, true))).unzip();
    let share = |v: &[Vec<u8>], w: [u8; 2]| (3..16).map(|i| v.iter().filter(|s| s[i..i + 2] == w).count()).max().unwrap_or(0) as f32 / v.len() as f32;
    // sense: AG|exon|GT; antisense: AC|exon|CT
    let sense = share(&l, [0, 2]).min(share(&r, [2, 3]));
    let anti = share(&l, [0, 1]).min(share(&r, [1, 3]));
    ((sense.max(anti) - 0.35) / 0.65).max(0.0)
}

/// Intercept and weights in the order of `NAMES`.
const BIAS: f32 = -6.590;
const W: [f32; NAMES.len()] = [-0.891, -0.422, -0.381, 0.234, 1.067, 1.585, 0.564, -1.741, -0.140, 0.764, -0.105, 0.372, 0.519, 0.987, 0.087, 1.865, -0.102, 0.269, -0.380, 0.820, -2.426, -1.194, 3.793, 1.334, 0.480];

pub fn probability(x: &[f32; NAMES.len()]) -> f32 {
    let z = BIAS + x.iter().zip(&W).map(|(a, b)| a * b).sum::<f32>();
    1.0 / (1.0 + (-z).exp())
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn host_proteins_outweigh_a_single_pair_of_ltrs() {
        let model = |intact: u32, domains: Vec<Domain>| Model { id: "m".into(), class: "LTR/Unknown".into(), cons: vec![0; 4000], parts: vec![], domains, period: None,
            ev: Evidence { ltr_len: 300, confidence: 0.9, notes: vec![format!("intact={intact}")], ..Default::default() } };
        let dom = |class: &str, role: &str, bits: f32| Domain { name: role.into(), class: class.into(), role: role.into(), s: 500, e: 900, rev: false, bits, evalue: 1e-12, cover: 0.9 };
        assert_eq!(structure(&model(1, vec![]), 0.1), 0.9);
        assert_eq!(structure(&model(1, vec![]), 0.3), 0.0);
        assert_eq!(structure(&model(1, vec![dom("host", "host", 60.0)]), 0.1), 0.0);
        // proven elements may have caught a piece of a gene
        assert_eq!(structure(&model(3, vec![dom("host", "host", 60.0)]), 0.1), 0.9);
        assert_eq!(structure(&model(1, vec![dom("host", "host", 60.0), dom("LTR/Gypsy", "RT", 90.0)]), 0.3), 0.9);
    }
}
