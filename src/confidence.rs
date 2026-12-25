//! How likely a family is to be a genuine repeat, whatever its class: a logistic model over the
//! evidence. Weights were fitted to reference annotations (`eval/fit_confidence.py`).

use crate::codon::{Codons, CODING};
use crate::family::*;
use crate::relate::{self, Link};
use crate::seq::*;
use crate::types::*;

pub const NAMES: [&str; 29] = ["independent", "full_length", "edge_low", "edge_high", "tsd", "structure", "te_domains", "host_domains", "selection", "spread", "identity", "length", "full_share", "coverage_even", "low_copy", "te_any", "open_frame", "splice", "selection_no_te", "unclassed", "genome_size", "reads_as_gene", "reads_as_gene_te", "places", "kin", "kin_score", "beside", "between", "beside_excess"];

/// Position of the coding share among them.
pub const GENE: usize = 21;

/// Evidence in the order of `NAMES`, scaled to roughly 0..3.
pub fn features(g: &Genome, m: &Model, copies: &[Copy], selection: f32, coding: f32, kin: Option<&Link>, company: Company) -> [f32; NAMES.len()] {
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
        (g.total().clamp(47_000_000, 500_000_000) as f32 / 1e8).ln() / 2.0,
        // coding sequence like that of the host's own genes; expected in transposons that encode proteins
        if te > 25.0 { 0.0 } else { (coding * 2.0).min(1.5) },
        if te > 25.0 { (coding * 2.0).min(1.5) } else { 0.0 },
        (places as f32).ln() / 2.0,
        // resemblance to families whose nature is proven
        kin.map_or(0.0, |k| k.cover),
        kin.map_or(0.0, |k| (k.score as f32 / 300.0).ln().clamp(0.0, 3.0) + 0.3),
        company.beside,
        company.between,
        company.beside - company.chance,
    ]
}

/// Whether a family is a transposon beyond reasonable doubt, by proteins, structure or target sites.
pub fn proven(m: &Model) -> bool {
    let te: f32 = m.domains.iter().filter(|d| d.evalue < 1e-5 && !matches!(d.class.as_str(), "host" | "Ambiguous" | "Unknown")).map(|d| d.bits).sum();
    let intact = m.ev.notes.iter().find_map(|n| n.strip_prefix("intact=")).and_then(|n| n.parse::<u32>().ok()).unwrap_or(0);
    te >= 50.0 || intact >= 3 || m.ev.tsd_llr >= 18.6
}

/// For every family, its closest relative among the proven ones (itself excluded).
pub fn kinship(models: &[Model], gc: f64) -> Vec<Option<Link>> {
    let p: Vec<bool> = models.iter().map(proven).collect();
    let all = vec![true; models.len()];
    relate::links(models, &all, &p, gc).into_iter().map(|v| v.into_iter().next()).collect()
}

/// Where a family's copies lie relative to well-established elements. Missing parts of elements lie
/// against them; chance duplications do not.
#[derive(Clone, Copy, Debug, Default)]
pub struct Company { /** share of copies touching another element */ pub beside: f32, /** share touching one on both sides */ pub between: f32, /** share expected at random places */ pub chance: f32 }

/// `solid` holds the annotation of the established families: start, end, model, sorted by start.
pub fn company(copies: &[Copy], solid: &[(u32, u32, u32)], own: u32, chance: f32) -> Company {
    const NEAR: u32 = 40;
    if copies.is_empty() { return Company::default(); }
    let step = copies.len().div_ceil(300).max(1);
    let (mut n, mut one, mut two) = (0, 0, 0);
    for c in copies.iter().step_by(step) {
        let touch = |lo: u32, hi: u32| {
            let i = solid.partition_point(|x| x.1 <= lo);
            solid[i..].iter().take_while(|x| x.0 < hi).any(|x| x.2 != own)
        };
        let (l, r) = (touch(c.iv.s.saturating_sub(NEAR), c.iv.s), touch(c.iv.e, c.iv.e.saturating_add(NEAR)));
        n += 1; one += (l || r) as u32; two += (l && r) as u32;
    }
    Company { beside: one as f32 / n as f32, between: two as f32 / n as f32, chance }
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
        if b.score >= CODING { k += b.len() as u64; }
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

/// Intercept and weights in the order of `NAMES`, for the first judgement, which knows nothing about
/// a family's neighbours yet, and for the final one.
const BIAS: [f32; 2] = [-7.019, -7.019];
const W: [[f32; NAMES.len()]; 2] = [
    [-1.339, -0.391, -0.523, 0.292, 0.587, 1.741, 0.522, -0.854, 0.070, 0.028, 1.263, 0.220, 0.273, 0.449, 0.214, 1.090, 0.208, 0.021, -0.604, 1.362, -1.891, -1.180, 0.097, 4.884, 0.757, 0.528, 0.0, 0.0, 0.0],
    [-1.339, -0.391, -0.523, 0.292, 0.587, 1.741, 0.522, -0.854, 0.070, 0.028, 1.263, 0.220, 0.273, 0.449, 0.214, 1.090, 0.208, 0.021, -0.604, 1.362, -1.891, -1.180, 0.097, 4.884, 0.757, 0.528, 0.0, 0.0, 0.0],
];

/// Probability that a family is genuine; `last` selects the final judgement.
pub fn probability(x: &[f32; NAMES.len()], last: bool) -> f32 {
    let z = BIAS[last as usize] + x.iter().zip(&W[last as usize]).map(|(a, b)| a * b).sum::<f32>();
    1.0 / (1.0 + (-z).exp())
}
