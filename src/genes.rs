//! Host genes in the library. A family can be accepted for one part of its consensus and carry the
//! genes of a gene family in another: a transposon joined with the gene beside it, a gene between two
//! copies of an LTR, a duplicated block of the genome with transposons in it. One copy rarely gives
//! this away, but all copies of one stretch of the consensus together do. They read like the genes of
//! this genome and have avoided stop codons, lie between other exons, or share their surroundings,
//! as copies of a duplicated block do and copies of a transposon do not.

use crate::align::*;
use crate::codon::{stop, Codons};
use crate::exons::Exons;
use crate::family::with_buf;
use crate::ltrclass::joints;
use crate::seq::*;
use crate::types::*;
use rayon::prelude::*;

pub const NAMES: [&str; 7] = ["reading", "apart", "crossed", "places", "bare", "kept_open", "beside"];

/// A part of a model between two places that most copies do not cross.
#[derive(Clone, Debug)]
pub struct Stretch {
    pub model: usize,
    pub at: Iv,
    /// evidence in the order of `NAMES`
    pub x: [f32; NAMES.len()],
    /// bits of transposon proteins on it
    pub te: f32,
    /// annotated bases
    pub bases: u64,
    pub pieces: usize,
    /// pieces that read as coding, and how many of them lie between exons of their strand and of the other
    count: [f32; 3],
}

/// Bits that prove a transposon protein.
const PROTEIN: f32 = 20.0;
/// Pieces examined per stretch: for what they encode, and for all that takes longer.
const READ: usize = 240;
const SAMPLE: usize = 80;
/// Distance to which surroundings are compared, and how far they may be out of step.
const AROUND: u32 = 2000;
const DRIFT: i32 = 300;

/// The piece reduced to a part of the consensus, or nothing if hardly anything is left.
fn within(a: &Annot, q: Iv) -> Option<Annot> {
    let (s, e) = (q.s.max(a.ms), q.e.min(a.me));
    if e <= s { return None; }
    let f = |p: u32| ((p - a.ms) as u64 * a.iv.len() as u64 / (a.me - a.ms) as u64) as u32;
    let (b, c) = if a.rev { (a.iv.e - f(e), a.iv.e - f(s)) } else { (a.iv.s + f(s), a.iv.s + f(e)) };
    (c >= b + 30).then(|| Annot { iv: Iv::new(b, c), ms: s, me: e, score: (a.score as i64 * (c - b) as i64 / a.iv.len() as i64) as i32, ..a.clone() })
}

/// Number of groups of pieces that share their surroundings, and the unmasked share of these.
/// Chance matches of masked sequence, which is repeats, do not count.
fn surroundings(g: &Genome, mask: &Mask, v: &[&Annot]) -> (usize, f32) {
    const K: u32 = 12;
    const STEP: i32 = 50;
    const MATCHES: u16 = 10;
    let mut words: Vec<(u32, u16, u16)> = vec![];
    let (mut bare, mut all) = (0u64, 0u64);
    for (i, a) in v.iter().enumerate() {
        let b = g.bounds(a.iv.s);
        for right in [false, true] {
            let up = right != a.rev;
            let iv = if up { Iv::new(a.iv.e, a.iv.e.saturating_add(AROUND).min(b.e)) } else { Iv::new(a.iv.s.saturating_sub(AROUND).max(b.s), a.iv.s) };
            all += iv.len() as u64;
            let (mut h, mut l) = (0u32, 0);
            // outwards from the piece, on the strand of the model
            for k in 0..iv.len() {
                let p = if up { iv.s + k } else { iv.e - 1 - k };
                let c = if mask.get(p as usize) { N } else { g.codes[p as usize] };
                if c > 3 { l = 0; continue; }
                bare += 1;
                h = (h << 2 | if a.rev { comp(c) } else { c } as u32) & ((1 << (2 * K)) - 1);
                l += 1;
                if l >= K { words.push((h << 1 | right as u32, i as u16, k as u16)); }
            }
        }
    }
    words.sort_unstable();
    let n = v.len();
    let bins = (2 * DRIFT / STEP + 2) as usize;
    let mut hits = vec![0u16; n * n * 2 * bins];
    let mut root: Vec<usize> = (0..n).collect();
    fn top(r: &mut [usize], mut i: usize) -> usize { while r[i] != i { r[i] = r[r[i]]; i = r[i]; } i }
    for w in words.chunk_by(|a, b| a.0 == b.0) {
        // simple sequence tells nothing
        if w.len() > 2 * n { continue; }
        for (k, a) in w.iter().enumerate() { for b in &w[k + 1..] {
            let d = a.2 as i32 - b.2 as i32;
            if a.1 == b.1 || d.abs() >= DRIFT { continue; }
            // overlapping bins, so that no border splits the matches of one diagonal
            for x in 0..2 {
                let h = &mut hits[((a.1 as usize * n + b.1 as usize) * 2 + (a.0 & 1) as usize) * bins + ((d + DRIFT) / STEP) as usize + x];
                *h = h.saturating_add(1);
                if *h == MATCHES { let (p, q) = (top(&mut root, a.1 as usize), top(&mut root, b.1 as usize)); root[p.max(q)] = p.min(q); }
            }
        } }
    }
    ((0..n).filter(|&i| root[i] == i).count(), bare as f32 / all.max(1) as f32)
}

/// A copy laid out along the consensus: the first column it covers, and its base in each.
struct Row { s: usize, b: Vec<u8> }

fn row(g: &Genome, sc: &Scoring, cons: &[u8], a: &Annot) -> Option<Row> {
    let (q, t) = (&cons[a.ms as usize..a.me as usize], g.get(a.iv, a.rev));
    let x = with_buf(|b| extend::<false>(q, &t, sc, b, true));
    if x.q * 10 < q.len() * 7 { return None; }
    let mut b = vec![N; x.q];
    let (mut i, mut j) = (0, 0);
    for (op, n) in x.ops { let n = n as usize; match op {
        Op::M => { b[i..i + n].copy_from_slice(&t[j..j + n]); i += n; j += n; }
        Op::I => i += n,
        Op::D => j += n,
    } }
    Some(Row { s: a.ms as usize, b })
}

/// Chance that a codon whose bases changed where `b` differs from `a` has become a stop, transitions
/// being the more frequent changes.
fn risk(a: &[u8], b: &[u8]) -> f32 {
    [[3u8, 0, 0], [3, 0, 2], [3, 2, 0]].iter().map(|c| (0..3).map(|k| match (a[k] == b[k], a[k].abs_diff(c[k])) { (true, 0) => 1.0, (true, _) | (false, 0) => 0.0, (false, 2) => 0.6, _ => 0.2 }).product::<f32>()).sum()
}

/// Log-odds that copies avoid stop codons in an open frame of the consensus, against changes that hit
/// stops as often as any other codon. Changes shared by descent count once. Copies of transposons
/// have as many stops as chance predicts, whatever they encode, because they decay once inserted.
fn kept_open(cons: &[u8], at: Iv, rev: bool, rows: &[Row]) -> f32 {
    /// stops that slip into the copies of a gene, relative to chance
    const LEAK: f32 = 0.3;
    let (lo, hi) = (at.s as usize, at.e as usize);
    let mut seen: Vec<(u32, [u8; 3], [u8; 3])> = vec![];
    for r in rows {
        for p in (lo..hi).step_by(3) {
            if p < r.s || p + 3 > r.s + r.b.len() { continue; }
            let (c, y) = (&cons[p..p + 3], &r.b[p - r.s..p - r.s + 3]);
            if c == y || c.iter().chain(y).any(|&x| x > 3) { continue; }
            let f = |z: &[u8]| if rev { [3 - z[2], 3 - z[1], 3 - z[0]] } else { [z[0], z[1], z[2]] };
            seen.push((p as u32, f(c), f(y)));
        }
    }
    seen.sort_unstable();
    seen.dedup();
    let (want, got) = seen.iter().fold((0.0, 0.0), |s, x| (s.0 + risk(&x.1, &x.2), s.1 + stop(&x.2) as u32 as f32));
    want * (1.0 - LEAK) + got * LEAK.ln()
}

/// The open frame of a stretch that reads most like a gene, or the longest where codon use is unknown:
/// its place, strand and score. What is known to encode a transposon protein is passed over.
fn frame(m: &Model, at: Iv, codons: Option<&Codons>) -> Option<(Iv, bool, f32)> {
    const SHORTEST: usize = 90;
    let s = &m.cons[at.s as usize..at.e as usize];
    let n = s.len();
    let r = revcomp(s);
    let mut best: Option<(Iv, bool, f32)> = None;
    for rev in [false, true] { for f in 0..3 {
        let x = if rev { &r } else { s };
        let mut a = f;
        for i in (f..n + 3).step_by(3) {
            if i + 3 <= n && !stop(&x[i..i + 3]) { continue; }
            // the last codon may be incomplete
            let e = a + (i.min(n).saturating_sub(a)) / 3 * 3;
            if e >= a + SHORTEST {
                let (b, c) = if rev { (n - e, n - a) } else { (a, e) };
                let iv = Iv::new(at.s + b as u32, at.s + c as u32);
                // what reads like a gene may do so in another frame, which has its own turn
                let v = codons.map_or((e - a) as f32, |m| { let b = m.both(&x[a..e])[0]; if b.s % 3 == 0 { b.score } else { 0.0 } });
                if best.as_ref().is_none_or(|b| v > b.2) && bits(m, iv) < PROTEIN { best = Some((iv, rev, v)); }
            }
            a = i + 3;
        }
    } }
    best
}

/// Bits of the transposon proteins on a stretch.
fn bits(m: &Model, at: Iv) -> f32 {
    m.domains.iter().filter(|d| !matches!(d.class.as_str(), "host" | "Ambiguous" | "Unknown") && Iv::new(d.s, d.e).overlap(&at) >= 30).map(|d| d.bits).sum()
}

/// The stretches of all models that were annotated at least twice, with what their pieces show.
pub fn stretches(g: &Genome, models: &[Model], annots: &[Annot], mask: &Mask, codons: Option<&Codons>) -> Vec<Stretch> {
    let ex = codons.map(|m| Exons::find(g, mask, m));
    let sc = Scoring { xdrop: 600, ..Scoring::new(0.25, g.gc()) };
    // surroundings are compared with the genome's average: genes lie where there are fewer repeats
    let mean = g.acgt().saturating_sub(mask.count()) as f32 / g.total().max(1) as f32;
    let mut by: Vec<Vec<u32>> = vec![vec![]; models.len()];
    for (i, a) in annots.iter().enumerate() { if a.me > a.ms { by[a.model as usize].push(i as u32); } }
    let order = |a: &Annot| (a.iv.s.wrapping_mul(0x9E3779B1), a.iv.s);
    // as in `confidence::features`: in a small genome even scattered copies lie close together
    let apart = (g.total() / 2000).clamp(4_000, 50_000) as u32;
    let mut v: Vec<Stretch> = models.par_iter().zip(by).enumerate().with_max_len(4).flat_map_iter(|(k, (m, own))| {
        let n = m.cons.len();
        if m.period.is_some() || own.len() < 2 { return vec![]; }
        let mut v: Vec<&Annot> = own.iter().map(|&i| &annots[i as usize]).collect();
        let j = joints(&v.iter().map(|a| (a.ms, a.me)).collect::<Vec<_>>(), n);
        let at: Vec<u32> = std::iter::once(0).chain(j.iter().map(|x| x.0 as u32)).chain([n as u32]).collect();
        v.sort_unstable_by_key(|a| order(a));
        // enough copies everywhere
        let mut depth = vec![0u8; n / 50 + 1];
        let rows: Vec<Row> = v.iter().filter(|a| {
            let r = a.ms as usize / 50..(a.me as usize - 1) / 50 + 1;
            if a.iv.len() < 60 || depth[r.clone()].iter().all(|&d| d as usize >= SAMPLE) { return false; }
            for d in &mut depth[r] { *d = d.saturating_add(1); }
            true
        }).filter_map(|a| row(g, &sc, &m.cons, a)).collect();
        at.windows(2).enumerate().filter_map(|(i, w)| {
            let at = Iv::new(w[0], w[1]);
            let on = |a: &Annot| at.overlap(&Iv::new(a.ms, a.me));
            let mine: Vec<&Annot> = v.iter().copied().filter(|a| a.iv.len() >= 50 && on(a) * 2 >= a.me - a.ms).collect();
            if mine.len() < 2 { return None; }
            let some = &mine[..mine.len().min(SAMPLE)];
            let (groups, bare) = surroundings(g, mask, some);
            let read = &mine[..mine.len().min(READ)];
            let mut count = [0f32; 3];
            if let (Some(m), Some(ex)) = (codons, &ex) { for a in read {
                let b = m.best(g.slice(a.iv));
                if b.score < m.likely { continue; }
                count[0] += 1.0;
                for (k, r) in [(1, b.rev), (2, !b.rev)] { if ex.beside(a.iv, r) { count[k] += 1.0; } }
            } }
            let mut p: Vec<u32> = mine.iter().map(|a| a.iv.s).collect();
            p.sort_unstable();
            let places = p.windows(2).filter(|w| w[1] - w[0] > apart).count() + 1;
            let f = frame(m, at, codons);
            // stops in what is no gene anyway only tell how many copies there are
            let kept = f.as_ref().map_or(0.0, |f| { let v = kept_open(&m.cons, f.0, f.1, &rows).clamp(-8.0, 12.0); match codons { Some(m) if f.2 < m.sure => 0.0, Some(_) => v, None => v.max(0.0) } });
            let x = [
                (count[0] + 0.1) / (read.len() as f32 + 1.0),
                groups as f32 / some.len() as f32,
                j.get(i).map_or(0.0, |x| x.1).max(if i > 0 { j[i - 1].1 } else { 0.0 }),
                (places as f32).ln(),
                bare - mean,
                kept,
                0.0,
            ];
            let bases = v.iter().map(|a| on(a) as u64 * a.iv.len() as u64 / (a.me - a.ms) as u64).sum();
            Some(Stretch { model: k, at, x, te: bits(m, at), bases, pieces: mine.len(), count })
        }).collect()
    }).collect();
    // log-odds that half of what reads as coding lies between other exons of its strand, against what
    // is seen of proven transposons (one in ten where none are known) and of the opposite strand
    let (n, k) = v.iter().filter(|x| x.te >= PROTEIN).fold((20.0, 2.0), |s, x| (s.0 + x.count[0], s.1 + x.count[1]));
    for x in &mut v {
        let [n1, same, anti] = x.count;
        let by_chance = (k / n).max((anti + 0.5) / (n1 + 2.0)).min(0.45);
        x.x[6] = same * (0.5 / by_chance).ln() + (n1 - same) * (0.5 / (1.0 - by_chance)).ln();
    }
    v
}

/// Intercept and weights of the first of `NAMES`, fitted to reference annotations (`eval/fit_genes.py`).
const BIAS: f32 = 1.635;
const W: [f32; 5] = [4.973, -3.302, 2.058, -0.251, 5.746];
/// Log-odds with which open frames and the place between exons are enough by themselves.
const ENOUGH: f32 = 5.0;
/// Share of the bases of proven transposons that look as much like genes as what is taken for one.
const ERROR: f64 = 0.02;
/// Least log-odds of a gene: hiding one costs more than missing a repeat.
const LEAST: f32 = -0.85;

/// Which stretches are host genes. How much a transposon can look like one differs between genomes:
/// in some they lie among genes, in others they fill large blocks and read like nothing else. The
/// stretches with transposon proteins tell. The weighted sum stays unused if there are too few of these,
/// or if codon use is unknown: duplicated blocks without it may be anything.
fn judge(v: &[Stretch], codons: bool) -> Vec<bool> {
    let sum = |x: &Stretch| BIAS + x.x.iter().zip(&W).map(|(a, b)| a * b).sum::<f32>();
    let mut p: Vec<(f32, u64)> = v.iter().filter(|x| x.te >= PROTEIN).map(|x| (sum(x), x.bases)).collect();
    p.sort_by(|a, b| b.0.total_cmp(&a.0).then(b.1.cmp(&a.1)));
    let all: u64 = p.iter().map(|x| x.1).sum();
    let mut n = 0;
    let cut = p.iter().find(|x| { n += x.1; n as f64 > ERROR * all as f64 }).filter(|_| codons && p.len() >= 30).map_or(f32::MAX, |x| x.0.max(LEAST));
    v.iter().map(|x| x.te < PROTEIN && (sum(x) > cut || x.x[5] + x.x[6].max(0.0) >= ENOUGH)).collect()
}

/// Take host genes out of the library and out of the annotation: every piece loses what lies on them,
/// convincing by itself or not, and a family that consists of nothing else goes. Returns these families,
/// the number of stretches, and the bases released.
pub fn remove(g: &Genome, models: &mut Vec<Model>, annots: &mut Vec<Annot>, extra: &Mask, codons: Option<&Codons>) -> (Vec<Model>, usize, u64) {
    let mut mask = extra.clone();
    for a in annots.iter() { mask.set(a.iv); }
    let v = stretches(g, models, annots, &mask, codons);
    let mut cuts: Vec<Vec<Iv>> = vec![vec![]; models.len()];
    let mut n = 0;
    // what the user calls a repeat is one
    let given = |m: &Model| m.ev.notes.iter().any(|n| n == "given library");
    for (x, gene) in v.iter().zip(judge(&v, codons.is_some())) { if gene && !given(&models[x.model]) { cuts[x.model].push(x.at); n += 1; } }
    if n == 0 { return (vec![], 0, 0); }
    let mut bases = 0;
    let old = std::mem::take(annots);
    for a in old {
        let c = &cuts[a.model as usize];
        // what is cut out before a piece moves it along the consensus
        let moved = |b: Annot| { let d: u32 = c.iter().filter(|x| x.e <= b.ms).map(|x| x.len()).sum(); Annot { ms: b.ms - d, me: b.me - d, ..b } };
        if c.iter().all(|x| x.overlap(&Iv::new(a.ms, a.me)) == 0) { annots.push(moved(a)); continue; }
        bases += a.iv.len() as u64;
        let ends = std::iter::once(0).chain(c.iter().map(|x| x.e));
        let starts = c.iter().map(|x| x.s).chain([u32::MAX]);
        let mut rest: Vec<Annot> = ends.zip(starts).filter_map(|(s, e)| within(&a, Iv::new(s, e))).map(moved).collect();
        if a.rev { rest.reverse(); }
        bases -= rest.iter().map(|b| b.iv.len() as u64).sum::<u64>();
        annots.extend(rest);
    }
    for (m, c) in models.iter_mut().zip(&cuts) {
        for x in c.iter().rev() {
            m.ev.notes.push(format!("host gene at {}-{} removed", x.s + 1, x.e));
            if x.len() as usize == m.cons.len() { break; }
            m.excise(*x);
        }
    }
    // a family of which nothing is left in the genome was found for the sake of these genes
    let mut used: Vec<bool> = cuts.iter().map(|c| c.is_empty()).collect();
    for a in annots.iter() { used[a.model as usize] = true; }
    let mut at = 0;
    let to: Vec<u32> = used.iter().map(|&u| { at += u as u32; at.wrapping_sub(1) }).collect();
    for a in annots.iter_mut() { a.model = to[a.model as usize]; }
    let (kept, gone): (Vec<_>, Vec<_>) = std::mem::take(models).into_iter().zip(used).partition(|x| x.1);
    *models = kept.into_iter().map(|x| x.0).collect();
    (gone.into_iter().map(|(m, _)| Model { class: "host".into(), ..m }).collect(), n, bases)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Codons as in real genes: with a bias at every position, and unlike those of the other strand.
    fn gene(r: &mut Rng, n: usize) -> Vec<u8> {
        (0..n).flat_map(|_| loop { let c = [[0u8, 2, 2, 2, 1, 3][r.below(6)], [0, 1, 3, 3, 0, 2][r.below(6)], [2, 2, 2, 1, 0, 3][r.below(6)]]; if !stop(&c) { break c; } }).collect()
    }
    fn model(id: &str, cons: Vec<u8>) -> Model { Model { id: id.into(), class: "Unknown".into(), cons, parts: vec![], domains: vec![], ev: Evidence::default(), period: None } }
    /// A copy as old as the family; one of a gene lost those changes that made a stop.
    fn aged(r: &mut Rng, s: &[u8], sub: f64, gene: bool) -> Vec<u8> {
        s.chunks(3).flat_map(|c| { let x = r.mutate(c, sub, 0.0); if gene && x.len() == 3 && stop(&x) { c.to_vec() } else { x } }).collect()
    }
    /// Genes to learn from, then the pieces, each with its place on the model and random surroundings.
    struct Site { g: Genome, a: Vec<Annot> }
    fn site(r: &mut Rng, v: Vec<(u32, u32, u32, bool, Vec<u8>)>, around: impl Fn(&mut Rng, usize) -> (Vec<u8>, Vec<u8>)) -> Site {
        let mut s = r.seq(3000);
        for _ in 0..100 { s.extend(gene(r, 400)); s.extend(r.seq(3000)); }
        let mut a = vec![];
        for (i, (model, ms, me, rev, x)) in v.into_iter().enumerate() {
            let (l, m) = around(r, i);
            s.extend(l);
            let at = s.len() as u32;
            s.extend(if rev { revcomp(&x) } else { x });
            a.push(Annot { iv: Iv::new(at, s.len() as u32), rev, model, ms, me, score: 900, div: 0.1, copy: i as u32, nest: 0 });
            s.extend(m);
        }
        let g = Genome::from_seqs(&[("t".into(), s)]);
        for x in &mut a { x.iv = Iv::new(x.iv.s + g.offs[0], x.iv.e + g.offs[0]); }
        Site { g, a }
    }
    fn alone(r: &mut Rng, _: usize) -> (Vec<u8>, Vec<u8>) { (r.seq(4000), r.seq(4000)) }
    fn learn(x: &Site) -> Codons {
        let mut m = Mask::new(x.g.span());
        for a in &x.a { m.set(a.iv); }
        Codons::train(&x.g, &m).unwrap()
    }

    #[test]
    fn a_gene_joined_to_a_transposon_is_cut_out() {
        let mut r = Rng(3);
        let (te, exon) = (r.seq(900), gene(&mut r, 300));
        // the first family joins the two, the other is the gene alone, the last a transposon that decays
        let models = vec![model("joined", [&te[..], &exon, &te[..300]].concat()), model("gene", exon.clone()), model("other", exon.clone())];
        let mut v = vec![];
        for i in 0..30 {
            let rev = i % 2 == 1;
            v.push((0, 0, 900, rev, aged(&mut r, &te, 0.15, false)));
            v.push((0, 900, 1800, rev, aged(&mut r, &exon, 0.15, true)));
            v.push((1, 0, 900, rev, aged(&mut r, &exon, 0.15, true)));
            v.push((2, 0, 900, rev, aged(&mut r, &exon, 0.15, false)));
            v.push((0, 1800, 2100, rev, aged(&mut r, &te[..300], 0.15, false)));
        }
        // one copy of it all
        v.push((0, 0, 2100, true, models[0].cons.clone()));
        let mut x = site(&mut r, v, alone);
        let (m, whole) = (learn(&x), x.a.last().unwrap().iv);
        let none = Mask::new(x.g.span());
        // not if the user calls them repeats
        let mut left: Vec<Model> = models.iter().cloned().map(|mut m| { m.ev.notes.push("given library".into()); m }).collect();
        assert_eq!(remove(&x.g, &mut left, &mut x.a, &none, Some(&m)).1, 0);
        let mut left = models;
        let (gone, n, bp) = remove(&x.g, &mut left, &mut x.a, &none, Some(&m));
        assert_eq!((gone.iter().map(|m| (m.id.as_str(), m.class.as_str())).collect::<Vec<_>>(), n, bp), (vec![("gene", "host")], 2, 61 * 900));
        assert_eq!(left.iter().map(|m| (m.id.as_str(), m.cons.len())).collect::<Vec<_>>(), [("joined", 1200), ("other", 900)]);
        assert!(left[0].cons == [&te[..], &te[..300]].concat());
        assert_eq!([0, 1].map(|k| x.a.iter().filter(|a| a.model == k).count()), [62, 30]);
        // what lay behind the gene moved up
        assert_eq!(x.a.iter().filter(|a| a.model == 0 && (a.ms, a.me) == (900, 1200)).count(), 31);
        // the long copy falls into two, in the order of the genome and on the shortened consensus
        let v: Vec<_> = x.a.iter().rev().take(2).rev().map(|a| (a.iv.s - whole.s, a.iv.e - whole.s, a.ms, a.me)).collect();
        assert_eq!(v, [(0, 300, 900, 1200), (1200, 2100, 0, 900)]);
    }

    #[test]
    fn proven_transposons_set_the_bar() {
        // reading as coding and sharing surroundings, to a degree
        let stretch = |te: f32, much: f32| Stretch { model: 0, at: Iv::new(0, 500), x: [much, 1.0 - much, 0.0, 3.0, 0.0, 0.0, 0.0], te, bases: 1000, pieces: 20, count: [0.0; 3] };
        let found = |proven: usize, alike: usize, codons: bool| {
            let mut v: Vec<Stretch> = (0..proven).map(|i| stretch(90.0, if i < alike { 0.9 } else { 0.1 })).collect();
            v.extend([stretch(0.0, 0.8), stretch(0.0, 0.1), stretch(90.0, 1.0)]);
            judge(&v, codons)[proven..].to_vec()
        };
        assert_eq!(found(100, 0, true), [true, false, false]);
        // some that look like more of a gene are allowed, but not many, and too few prove nothing
        assert_eq!(found(100, 1, true), [true, false, false]);
        assert_eq!(found(100, 5, true), [false; 3]);
        assert_eq!(found(20, 0, true), [false; 3]);
        assert_eq!(found(100, 0, false), [false; 3]);
    }

    #[test]
    fn stops_are_counted_on_both_strands_without_codon_use() {
        let mut r = Rng(8);
        let e = gene(&mut r, 200);
        for rev in [false, true] {
            let turn = |x: Vec<u8>| if rev { revcomp(&x) } else { x };
            let cons = [r.seq(101), turn(e.clone()), r.seq(100)].concat();
            let mut rows = |gene: bool| (0..12).map(|_| Row { s: 101, b: turn(aged(&mut r, &e, 0.15, gene)) }).collect::<Vec<_>>();
            let (kept, lost) = (rows(true), rows(false));
            let m = model("m", cons);
            let f = frame(&m, Iv::new(0, 801), None).unwrap();
            assert!(f.1 == rev && f.0.overlap(&Iv::new(101, 701)) >= 590, "{f:?}");
            assert!(kept_open(&m.cons, f.0, rev, &kept) > 5.0 && kept_open(&m.cons, f.0, rev, &lost) < -2.0);
        }
    }

    #[test]
    fn pieces_of_a_transposon_that_became_exons_are_left() {
        let mut r = Rng(12);
        // a stretch of a transposon that reads as coding, in 20 genes and in 60 other places; the
        // same without the genes; and an element that lies near exons, but on either strand
        let word = gene(&mut r, 40);
        let next: Vec<Vec<u8>> = (0..60).map(|_| gene(&mut r, 80)).collect();
        for (k, want) in [(0, 0), (1, 1), (2, 0)] {
            let v: Vec<_> = (0..60).map(|i| (0, 0, 120, i % 2 == 1, aged(&mut r, &word, 0.02, false))).collect();
            let mut x = site(&mut r, v, |r, i| {
                let e = &next[i];
                let turned = if k == 1 { i % 2 == 1 } else { i % 4 > 1 };
                let near = || if turned { revcomp(e) } else { e.clone() };
                if k > 0 && i < 40 { ([r.seq(4000), near(), r.seq(200)].concat(), [r.seq(200), near(), r.seq(4000)].concat()) } else { alone(r, i) }
            });
            let m = learn(&x);
            let none = Mask::new(x.g.span());
            assert_eq!(remove(&x.g, &mut vec![model("m", word.clone())], &mut x.a, &none, Some(&m)).1, want, "case {k}");
        }
    }

    #[test]
    fn copies_of_a_block_share_their_surroundings() {
        let mut r = Rng(5);
        let block = r.seq(4000);
        let x = site(&mut r, (0..20).map(|i| (0, 0, 300, i % 2 == 1, vec![0; 300])).collect(), |r, i| {
            if i < 10 { return alone(r, i); }
            let v = [r.mutate(&block[..2000], 0.1, 0.01), r.mutate(&block[2000..], 0.1, 0.01)];
            let [a, b] = if i % 2 == 1 { [revcomp(&v[1]), revcomp(&v[0])] } else { v };
            ([r.seq(3000), a].concat(), [b, r.seq(3000)].concat())
        });
        let v: Vec<&Annot> = x.a.iter().collect();
        let mut mask = Mask::new(x.g.span());
        assert_eq!(surroundings(&x.g, &mask, &v), (11, 1.0));
        // what is masked is no evidence
        mask.set(x.g.bounds(x.g.offs[0]));
        assert_eq!(surroundings(&x.g, &mask, &v), (20, 0.0));
    }
}
