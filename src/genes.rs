//! Host genes in the library. A family can be accepted for one part of its consensus and carry the
//! genes of a gene family in another: a transposon joined with the gene beside it, a gene between two
//! copies of an LTR, a duplicated block of the genome with transposons in it. One copy rarely gives
//! this away, but all copies of one stretch of the consensus together do. They read like the genes of
//! this genome and have avoided stop codons, lie between other exons, end where an exon goes on, or share
//! their surroundings, as copies of a duplicated block do and copies of a transposon do not. Where most
//! copies have decayed, all together no longer prove it; the few that still read as genes are then released
//! one by one.

use crate::align::*;
use crate::codon::{stop, Codons};
use crate::exons::Exons;
use crate::family::with_buf;
use crate::ltrclass::joints;
use crate::protein::{hosting, telling, Db};
use crate::seq::*;
use crate::types::*;
use rayon::prelude::*;
use std::collections::HashSet;

pub const NAMES: [&str; 8] = ["reading", "apart", "crossed", "places", "bare", "kept_open", "beside", "runs_on"];

/// A part of a model between two places that most copies do not cross.
#[derive(Clone, Debug)]
pub struct Stretch {
    pub model: usize,
    pub at: Iv,
    /// evidence in the order of `NAMES`
    pub x: [f32; NAMES.len()],
    /// bits of transposon proteins on it, or right behind it where frames run on
    pub te: f32,
    /// of a rare element, which was found because it reads as a protein: it says little about other transposons
    pub rare: bool,
    /// annotated bases
    pub bases: u64,
    /// those that read as coding and are not kept anyway, here and where they run on beyond the stretch
    pub coding: u64,
    pub pieces: usize,
    /// pieces that read as coding, and how many of them lie between exons of their strand and of the other
    count: [f32; 3],
    /// pieces with bare sequence at an end, and how many run on there as coding, on either strand of the model
    onward: [f32; 3],
    /// what follows those that do
    beyond: Vec<Iv>,
}

/// Bits that prove a transposon protein.
pub const PROTEIN: f32 = 20.0;
/// Pieces examined per stretch: for what they encode, and for all that takes longer.
const READ: usize = 240;
const SAMPLE: usize = 80;
/// Sequence searched for transposon proteins where frames run on, and in how many pieces.
const BEYOND: u32 = 1500;
const LOOK: usize = 40;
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

/// Where a piece reads as coding with at least the score `bar`, on the consensus.
fn coding(g: &Genome, m: &Codons, a: &Annot, bar: f32) -> Vec<Iv> {
    let x = g.slice(a.iv);
    let n = a.iv.len();
    let f = |p: u32| ((p as u64 * (a.me - a.ms) as u64 + n as u64 / 2) / n as u64) as u32;
    let (mut v, mut left) = (vec![], vec![(0, n)]);
    while let Some((s, e)) = left.pop() {
        let b = m.best(&x[s as usize..e as usize]);
        if b.score < bar { continue; }
        let (p, q) = (s + b.s, s + b.e);
        v.push(if a.rev { Iv::new(a.me - f(q), a.me - f(p)) } else { Iv::new(a.ms + f(p), a.ms + f(q)) });
        left.extend([(s, p), (q, e)]);
    }
    v.sort_unstable();
    v
}

/// Number of groups of pieces that share their surroundings, and the unmasked share of these.
/// Masked sequence does not count: repeats lie everywhere. How many matches chance can bring depends
/// on the composition. The left side of one piece compared with the right side of another tells: read
/// outwards from the pieces they run in opposite directions, so that only chance matches them.
pub fn surroundings(g: &Genome, mask: &Mask, v: &[&Annot]) -> (usize, f32) {
    const K: u32 = 12;
    const STEP: i32 = 50;
    const LEAST: u16 = 10;
    let mut words: Vec<(u32, bool, u16, u16)> = vec![];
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
                if l >= K { words.push((h, right, i as u16, k as u16)); }
            }
        }
    }
    words.sort_unstable();
    let n = v.len();
    let bins = (2 * DRIFT / STEP + 2) as usize;
    // for every two pieces: the matches of equal sides, and those of opposite sides
    let mut hits = vec![[0u16; 3]; n * n * bins];
    for w in words.chunk_by(|a, b| a.0 == b.0) {
        // simple sequence tells nothing
        let right = w.partition_point(|x| !x.1);
        if right.max(w.len() - right) > 2 * n { continue; }
        for (k, a) in w.iter().enumerate() { for b in &w[k + 1..] {
            let d = a.3 as i32 - b.3 as i32;
            if a.2 == b.2 || d.abs() >= DRIFT { continue; }
            let kind = if a.1 != b.1 { 2 } else { a.1 as usize };
            // overlapping bins, so that no border splits the matches of one diagonal
            for x in 0..2 { let h = &mut hits[(a.2 as usize * n + b.2 as usize) * bins + ((d + DRIFT) / STEP) as usize + x][kind]; *h = h.saturating_add(1); }
        } }
    }
    let need = hits.iter().map(|h| h[2].saturating_add(1)).max().unwrap_or(0).max(LEAST);
    let mut root: Vec<usize> = (0..n).collect();
    fn top(r: &mut [usize], mut i: usize) -> usize { while r[i] != i { r[i] = r[r[i]]; i = r[i]; } i }
    for (k, h) in hits.iter().enumerate() {
        if h[0].max(h[1]) >= need { let k = k / bins; let (p, q) = (top(&mut root, k / n), top(&mut root, k % n)); root[p.max(q)] = p.min(q); }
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

/// Whether an open frame that goes through the last bases of a piece reads as coding right behind it, on
/// the strands of the model; nothing if there is no bare sequence to tell.
fn runs_on(g: &Genome, mask: &Mask, m: &Codons, a: &Annot, right: bool) -> Option<[bool; 2]> {
    const IN: u32 = 60;
    const OUT: u32 = 300;
    let b = g.bounds(a.iv.s);
    let up = right != a.rev;
    let far = if up { b.e - a.iv.e } else { a.iv.s - b.s }.min(OUT);
    let n = (0..far).find(|&k| mask.get(if up { a.iv.e + k } else { a.iv.s - 1 - k } as usize)).unwrap_or(far);
    if n < IN || a.iv.len() < IN { return None; }
    // from the piece outwards
    let x = g.get(if up { Iv::new(a.iv.e - IN, a.iv.e + n) } else { Iv::new(a.iv.s - n, a.iv.s + IN) }, !up);
    let r = revcomp(&x);
    let mut o = [false; 2];
    for (y, back) in [(&x, false), (&r, true)] { for f in 0..3 {
        let mut c = 0f32;
        for p in (f..x.len() - 5).step_by(3) {
            let w = if back { &y[x.len() - p - 6..x.len() - p] } else { &y[p..p + 6] };
            if stop(&w[..3]) || stop(&w[3..]) || w.iter().any(|&b| b > 3) { break; }
            if p >= IN as usize { c += m.pair(w); }
            if c >= m.likely { o[(back == right) as usize] = true; break; }
        }
    } }
    Some(o)
}

/// Chance that a codon whose bases changed where `b` differs from `a` has become a stop, transitions
/// being the more frequent changes.
fn risk(a: &[u8], b: &[u8]) -> f32 {
    [[3u8, 0, 0], [3, 0, 2], [3, 2, 0]].iter().map(|c| (0..3).map(|k| match (a[k] == b[k], a[k].abs_diff(c[k])) { (true, 0) => 1.0, (true, _) | (false, 0) => 0.0, (false, 2) => 0.6, _ => 0.2 }).product::<f32>()).sum()
}

/// Log-odds that copies avoid stop codons in an open frame of the consensus, against changes that hit
/// stops as often as any other codon. Only changes that a single copy shows count, because they arose
/// in it. A transposon decays once inserted, but what its copies have in common was selected as in a
/// gene: it comes from the active elements they descend from.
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
    let (want, got) = seen.chunk_by(|a, b| a == b).filter(|c| c.len() == 1).map(|c| c[0]).fold((0.0, 0.0), |s, x| (s.0 + risk(&x.1, &x.2), s.1 + stop(&x.2) as u32 as f32));
    want * (1.0 - LEAK) + got * LEAK.ln()
}

/// The open frame of a stretch that reads most like a gene, or the longest where codon use is unknown:
/// its place, strand and score.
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
                if best.as_ref().is_none_or(|b| v > b.2) { best = Some((iv, rev, v)); }
            }
            a = i + 3;
        }
    } }
    best
}

/// Bits of the proteins on a stretch that only transposons have.
pub fn bits(m: &Model, at: Iv) -> f32 {
    m.domains.iter().filter(|d| telling(d) && Iv::new(d.s, d.e).overlap(&at) >= 30).map(|d| d.bits).sum()
}

/// Parts of a stretch that encode a host protein and no transposon protein. A gene and the transposon beside
/// it can be one stretch, if most copies hold both: a gene in tandem copies, for one, that took it along. The
/// part then ends where the proteins of the transposon begin. What lies between two of them is the middle of
/// one element, unless it is longer than such elements have, and LTRs are its ends.
fn hosts(m: &Model, at: Iv) -> Vec<Iv> {
    /// distance between domains of one element, and the least that is worth cutting out
    const JOIN: u32 = 3000;
    const LEAST: u32 = 300;
    let ltr = |k: Part| m.parts.iter().find(|p| p.0 == k).map(|p| (p.1, p.2));
    let at = match (ltr(Part::Ltr5), ltr(Part::Ltr3)) { (Some(a), Some(b)) if a.1 <= b.0 => Iv::new(at.s.max(a.1), at.e.min(b.0)), _ => at };
    if at.e <= at.s { return vec![]; }
    let mut te: Vec<Iv> = merge(m.domains.iter().filter(|d| telling(d)).map(|d| Iv::new(d.s, d.e)).collect(), JOIN);
    te.retain(|x| x.overlap(&at) > 0 && bits(m, *x) >= PROTEIN);
    let ends = std::iter::once(at.s).chain(te.iter().map(|x| x.e));
    let starts = te.iter().map(|x| x.s).chain([at.e]);
    ends.zip(starts).filter(|(s, e)| s + LEAST <= *e).map(|(s, e)| Iv::new(s, e)).filter(|x| {
        // weak signs of a transposon have to be weaker than those of the host
        let te = bits(m, *x);
        te < PROTEIN && m.domains.iter().any(|d| hosting(d) && d.bits >= PROTEIN.max(2.0 * te) && Iv::new(d.s, d.e).overlap(x) * 2 >= d.e - d.s)
    }).collect()
}

/// The stretches of all models that were annotated at least twice, with what their pieces show. `mask` holds
/// all repeats, `open` leaves out arrays that belong to genes: these are neighbours of their other exons,
/// but alike between genes that have nothing else in common.
pub fn stretches(g: &Genome, models: &[Model], annots: &[Annot], mask: &Mask, open: &Mask, codons: Option<&Codons>, db: &Db) -> Vec<Stretch> {
    let ex = codons.map(|m| Exons::find(g, open, m));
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
        let exons: Vec<(&Annot, Vec<Iv>)> = codons.map_or(vec![], |c| v.iter().map(|&a| (a, coding(g, c, a, c.likely))).collect());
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
            let mut mine: Vec<&Annot> = v.iter().copied().filter(|a| a.iv.len() >= 50 && on(a) * 2 >= a.me - a.ms).collect();
            // some have no pieces of their own, but are crossed by longer ones
            let crossed = mine.len() < 2;
            let part = |a: &Annot| if crossed { within(a, at).map_or(Iv::new(a.iv.s, a.iv.s), |x| x.iv) } else { a.iv };
            if crossed { mine = v.iter().copied().filter(|a| part(a).len() >= 50).collect(); }
            if mine.len() < 2 { return None; }
            let some = &mine[..mine.len().min(SAMPLE)];
            let (groups, bare) = surroundings(g, mask, some);
            let read = &mine[..mine.len().min(READ)];
            let mut count = [0f32; 3];
            if let (Some(m), Some(ex)) = (codons, &ex) { for a in read {
                let iv = part(a);
                let b = m.best(g.slice(iv));
                if b.score < m.likely { continue; }
                count[0] += 1.0;
                for (k, r) in [(1, b.rev), (2, !b.rev)] { if ex.beside(iv, r) { count[k] += 1.0; } }
            } }
            let (mut onward, mut beyond) = ([0f32; 3], vec![]);
            if let Some(m) = codons { for a in read {
                // only ends that lie on this stretch
                let v: Vec<(bool, [bool; 2])> = [(a.ms, false), (a.me, true)].into_iter().filter(|x| at.s <= x.0 && x.0 <= at.e).filter_map(|x| Some((x.1, runs_on(g, open, m, a, x.1)?))).collect();
                onward[0] += !v.is_empty() as u32 as f32;
                for k in 0..2 { onward[k + 1] += v.iter().any(|x| x.1[k]) as u32 as f32; }
                let b = g.bounds(a.iv.s);
                for x in v.iter().filter(|x| x.1 != [false; 2]) { beyond.push(if x.0 != a.rev { Iv::new(a.iv.e, a.iv.e.saturating_add(BEYOND).min(b.e)) } else { Iv::new(a.iv.s.saturating_sub(BEYOND).max(b.s), a.iv.s) }); }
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
                0.0,
            ];
            let bases = v.iter().map(|a| on(a) as u64 * a.iv.len() as u64 / (a.me - a.ms) as u64).sum();
            let lost = |a: &Annot| !(proven(m) && crosses(a, at, n));
            let coding = exons.iter().filter(|x| lost(x.0)).flat_map(|x| &x.1).filter(|x| x.overlap(&at) >= CROSS).map(|x| x.len() as u64).sum();
            Some(Stretch { model: k, at, x, te: bits(m, at), rare: m.id.starts_with("rare"), bases, coding, pieces: mine.len(), count, onward, beyond })
        }).collect()
    }).collect();
    // log-odds that half of what reads as coding lies between other exons of its strand, and that half of
    // the pieces end within an exon, against what is seen of proven transposons (one in ten where none are
    // known; never of rare elements) and of the opposite strand
    let usual = |f: &dyn Fn(&Stretch) -> [f32; 3]| { let (n, k) = v.iter().filter(|x| x.te >= PROTEIN && !x.rare).map(f).fold((20.0, 2.0), |s, x| (s.0 + x[0], s.1 + x[1])); k / n };
    let strands = |x: &Stretch| { let [n, a, b] = x.onward; [n, a.max(b), a.min(b)] };
    let usual = [usual(&|x| x.count), usual(&strands)];
    let odds = |[n, same, anti]: [f32; 3], usual: f32| {
        let by_chance = usual.max((anti + 0.5) / (n + 2.0)).min(0.45);
        same * (0.5 / by_chance).ln() + (n - same) * (0.5 / (1.0 - by_chance)).ln()
    };
    for x in &mut v { (x.x[6], x.x[7]) = (odds(x.count, usual[0]), odds(strands(x), usual[1])); }
    // where the model of a transposon breaks off, its protein runs on as well. The profiles know most of these
    v.par_iter_mut().with_max_len(1).filter(|x| x.te < PROTEIN && x.x[7] >= 2.0 * ENOUGH).for_each(|x| {
        let mut found: Vec<f32> = x.beyond.iter().take(LOOK).map(|&iv| {
            let s: Vec<u8> = (iv.s..iv.e).map(|p| if open.get(p as usize) { N } else { g.codes[p as usize] }).collect();
            db.search(&s, 1e-3, 1e6).iter().filter(|d| telling(d)).map(|d| d.bits).sum()
        }).collect();
        found.sort_unstable_by(|a, b| b.total_cmp(a));
        // one alone may be a transposon in a gene
        x.te = x.te.max(found.get(1).copied().unwrap_or(0.0));
    });
    v
}

/// Intercept and weights of the first of `NAMES`, fitted to reference annotations (`eval/fit_genes.py`)
/// before chance matches of surroundings were measured. A new fit was no better on genomes left out.
const BIAS: f32 = 1.635;
const W: [f32; 5] = [4.973, -3.302, 2.058, -0.251, 5.746];
/// Least log-odds with which open frames and the place between exons are enough by themselves; twice as
/// much where no transposons tell how far these can be trusted.
const ENOUGH: f32 = 5.0;
/// Share of the bases of proven transposons that may be lost because they look as much like genes as what
/// is taken for one, and the number of stretches needed to measure this.
const ERROR: f64 = 0.01;
const ENOUGH_PROVEN: usize = 30;

/// Whether a copy holds a stretch as a part of its own: it reaches this far beyond both ends, or to the end
/// of the consensus of length `n` where the stretch does.
const CROSS: u32 = 30;
fn crosses(a: &Annot, x: Iv, n: usize) -> bool {
    let n = n as u32;
    if x.s == 0 && x.e == n { return false; } // all of an element is no part of it
    (a.ms + CROSS <= x.s || x.s == 0 && a.ms <= CROSS) && (a.me >= x.e + CROSS || x.e == n && a.me + CROSS >= n)
}
/// Whether an element has the intact copies that show what belongs to it.
fn proven(m: &Model) -> bool { m.intact().unwrap_or(0) >= 3 }

/// Why a stretch is no repeat: it has the marks of a gene, or it resembles genes and duplicated blocks
/// more than transposons do. Or it does so enough to release single pieces that read as coding.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Why { Gene, Block, Single }

/// Which stretches are host genes. How much a transposon can look like one differs between genomes:
/// in some they lie among genes, in others they fill large blocks and read like nothing else; and where
/// many lines are active, their frames are as free of stops as those of genes. The stretches with
/// transposon proteins tell. The weighted sum stays unused if there are too few of these, or if codon
/// use is unknown: duplicated blocks without it may be anything. What open frames say for a gene is added
/// to it, for either kind, and what is more like a repeat to begin with is left alone. Frames that run on
/// beyond the ends are a witness of their own, and have to say twice as much: so do those of transposon
/// proteins that no profile knows. Rare elements were found by their proteins and read like genes more often
/// than others, so they are asked only where the rest are too few.
///
/// Decayed copies of a gene outvote those that are intact. Where the sum does not reach its bar, single
/// pieces can still go if they read as coding. That costs less where it is wrong, so the bar is lower. It is
/// measured on what no profile matches in families that have transposon proteins elsewhere: this is what
/// may be taken for a gene, whereas the proteins themselves are known. A gene is one place, and an error
/// is made at every place, so the odds are divided by their number.
fn judge(v: &[Stretch], codons: bool) -> Vec<Option<Why>> {
    let own = |x: &Stretch| x.x[5] + x.x[6].max(0.0);
    let sum = |x: &Stretch| BIAS + x.x.iter().zip(&W).map(|(a, b)| a * b).sum::<f32>() + x.x[5].max(0.0);
    let single = |x: &Stretch| sum(x) - x.x[3];
    let few = v.iter().filter(|x| x.te >= PROTEIN && !x.rare).count() < ENOUGH_PROVEN;
    let proven: Vec<&Stretch> = v.iter().filter(|x| x.te >= PROTEIN && (few || !x.rare)).collect();
    let reached = |v: &[&Stretch], f: &dyn Fn(&Stretch) -> f32, loss: &dyn Fn(&Stretch) -> u64| {
        let mut p: Vec<(f32, u64)> = v.iter().map(|x| (f(x), loss(x))).collect();
        p.sort_by(|a, b| b.0.total_cmp(&a.0).then(b.1.cmp(&a.1)));
        let all: u64 = v.iter().map(|x| x.bases).sum();
        let mut n = 0;
        // nothing reaches it where all that could be lost is less
        (v.len() >= ENOUGH_PROVEN).then(|| p.into_iter().find(|x| { n += x.1; n as f64 > ERROR * all as f64 }).map_or(f32::NEG_INFINITY, |x| x.0))
    };
    // where exons lie beside the pieces less often than chance has it, frames that run on are no exons either
    let on = |x: &Stretch| x.x[7] + x.x[6].min(0.0);
    let bases = |x: &Stretch| x.bases;
    let (a, b, c) = (reached(&proven, &own, &bases), reached(&proven, &sum, &bases).filter(|_| codons), reached(&proven, &on, &bases));
    let mut why: Vec<Option<Why>> = v.iter().map(|x| {
        if x.te >= PROTEIN { None }
        else if a.map_or(own(x) >= 2.0 * ENOUGH, |a| own(x) >= ENOUGH && own(x) > a) || on(x) >= 2.0 * ENOUGH && c.is_none_or(|c| on(x) > c) { Some(Why::Gene) }
        else if b.is_some_and(|b| sum(x) > b.max(0.0)) { Some(Why::Block) }
        else { None }
    }).collect();
    let known: HashSet<usize> = proven.iter().map(|x| x.model).collect();
    let rest: Vec<&Stretch> = v.iter().zip(&why).filter(|(x, w)| w.is_none() && x.te < PROTEIN && known.contains(&x.model)).map(|x| x.0).collect();
    if let Some(d) = reached(&rest, &single, &|x| x.coding).filter(|_| codons) {
        for (x, w) in v.iter().zip(&mut why) { if w.is_none() && x.te < PROTEIN && sum(x) > 0.0 && single(x) > d { *w = Some(Why::Single); } }
    }
    why
}

/// What a single piece on `at` of the consensus loses, where it reads as coding in `read`, resembles genes
/// on the stretches `on` and has transposon proteins on `te`. An exon does not end where a stretch does.
fn freed(mut read: Vec<Iv>, on: &[Iv], te: &[Iv], at: Iv) -> Vec<Iv> {
    let any = |v: &[Iv], r: &Iv| v.iter().any(|x| x.overlap(r) >= CROSS);
    read.retain(|r| any(on, r) && !any(te, r));
    // little is left of a stretch that is mostly coding
    for x in on {
        let part = Iv::new(x.s.max(at.s), x.e.min(at.e));
        if part.s < part.e && read.iter().map(|r| r.overlap(&part)).sum::<u32>() * 2 >= part.len() { read.push(part); }
    }
    read
}

/// Which pieces hold a part of what is cut out of their model, or lie next to a piece on their strand that does.
fn beside(g: &Genome, annots: &[Annot], cuts: &[Vec<(Iv, Why)>]) -> Vec<bool> {
    /// Bases between the pieces of one copy.
    const GAP: u32 = 300;
    let hit: Vec<bool> = annots.iter().map(|a| cuts[a.model as usize].iter().any(|x| x.0.overlap(&Iv::new(a.ms, a.me)) >= 2 * CROSS)).collect();
    let mut by: Vec<usize> = (0..annots.len()).filter(|&i| !cuts[annots[i].model as usize].is_empty()).collect();
    by.sort_unstable_by_key(|&i| (annots[i].model, annots[i].rev, annots[i].iv.s, annots[i].iv.e));
    let mut o = hit.clone();
    for w in by.windows(2) {
        let (a, b) = (&annots[w[0]], &annots[w[1]]);
        if (a.model, a.rev) != (b.model, b.rev) || b.iv.s.saturating_sub(a.iv.e) > GAP || b.iv.s >= g.bounds(a.iv.s).e { continue; }
        if hit[w[0]] { o[w[1]] = true; }
        if hit[w[1]] { o[w[0]] = true; }
    }
    o
}

/// Take host genes out of the library and out of the annotation: every piece loses what lies on them,
/// convincing by itself or not, and a family that consists of nothing else goes. Whole copies of an
/// element of proven structure stay as they are. On some stretches only single pieces go, as far as they read
/// as coding, and the library keeps them. Other repeats are in `extra`, and in `bare` without arrays
/// that belong to genes. Returns these families, the number of stretches, and the bases released.
pub fn remove(g: &Genome, models: &mut Vec<Model>, annots: &mut Vec<Annot>, extra: &Mask, bare: &Mask, codons: Option<&Codons>, db: &Db) -> (Vec<Model>, usize, u64) {
    let [mask, open] = [extra, bare].map(|m| { let mut m = m.clone(); for a in annots.iter() { m.set(a.iv); } m });
    let v = stretches(g, models, annots, &mask, &open, codons, db);
    let mut cuts: Vec<Vec<(Iv, Why)>> = vec![vec![]; models.len()];
    // where single pieces go, and where transposon proteins are
    let [mut some, mut te] = [(); 2].map(|_| vec![vec![]; models.len()]);
    let mut n = 0;
    // what the user calls a repeat is one
    for (x, why) in v.iter().zip(judge(&v, codons.is_some())) {
        if x.te >= PROTEIN { te[x.model].push(x.at); }
        if models[x.model].given() { continue; }
        if !matches!(why, Some(Why::Gene | Why::Block)) {
            // proteins of transposons that lie behind the model speak for all of it
            let v = if x.te >= PROTEIN && bits(&models[x.model], x.at) < PROTEIN { vec![] } else { hosts(&models[x.model], x.at) };
            n += v.len();
            cuts[x.model].extend(v.into_iter().map(|p| (p, Why::Gene)));
        }
        let Some(why) = why else { continue };
        if why == Why::Single { some[x.model].push(x.at); } else { cuts[x.model].push((x.at, why)); }
        n += 1;
    }
    if n == 0 { return (vec![], 0, 0); }
    // a stretch that copies of a proven element cross is a part of it, even if genes have the same
    // sequence, such as runs of CAG. Those copies keep it, and so does the consensus
    let mut own: Vec<Vec<bool>> = cuts.iter().map(|c| vec![false; c.len()]).collect();
    for a in annots.iter().filter(|a| proven(&models[a.model as usize])) {
        for (x, o) in cuts[a.model as usize].iter().zip(&mut own[a.model as usize]) { *o |= crosses(a, x.0, models[a.model as usize].cons.len()); }
    }
    // what is cut ends where most copies end, and a gene can reach beyond: copies right beside a part that
    // goes lose what reads as coding on the stretches around it
    let mut rest: Vec<Vec<Iv>> = vec![vec![]; models.len()];
    for x in v.iter().filter(|x| x.te < PROTEIN && !cuts[x.model].is_empty()) {
        if cuts[x.model].iter().all(|c| c.0.overlap(&x.at) == 0) && !some[x.model].contains(&x.at) { rest[x.model].push(x.at); }
    }
    let beside = beside(g, annots, &cuts);
    let mut bases = 0;
    let mut loses: Vec<Vec<bool>> = some.iter().zip(&rest).map(|(v, w)| vec![false; v.len() + w.len()]).collect();
    let old = std::mem::take(annots);
    for (a, beside) in old.into_iter().zip(beside) {
        let k = a.model as usize;
        let mut c: Vec<(Iv, bool)> = cuts[k].iter().zip(&own[k]).filter(|(x, o)| !(**o && crosses(&a, x.0, models[k].cons.len()))).map(|(x, &o)| (x.0, o)).collect();
        if let Some(m) = codons.filter(|_| !some[k].is_empty() || beside && !rest[k].is_empty()) {
            let whole = |x: &Iv| proven(&models[k]) && crosses(&a, *x, models[k].cons.len());
            let on: Vec<Iv> = some[k].iter().copied().filter(|x| !whole(x)).collect();
            let mut go = if on.is_empty() { vec![] } else { freed(coding(g, m, &a, m.likely), &on, &te[k], Iv::new(a.ms, a.me)) };
            // where nothing but the neighbour speaks for a gene, a frame that one window in twenty has is not
            // enough, nor is one that the gene beside it lends
            for &x in rest[k].iter().filter(|x| beside && !whole(x)) {
                if let Some(p) = within(&a, x) { go.extend(freed(coding(g, m, &p, m.sure), &[x], &te[k], Iv::new(p.ms, p.me))); }
            }
            for (x, l) in some[k].iter().chain(&rest[k]).zip(&mut loses[k]) { *l |= go.iter().any(|r| r.overlap(x) >= CROSS); }
            c.extend(go.into_iter().map(|r| (r, true)));
            c.sort_unstable();
            c.dedup_by(|b, a| { let join = b.0.s < a.0.e; if join { a.0.e = a.0.e.max(b.0.e); } join });
        }
        // what is cut out before a piece moves it along the consensus
        let moved = |b: Annot| { let d: u32 = cuts[k].iter().zip(&own[k]).filter(|(x, o)| !**o && x.0.e <= b.ms).map(|x| x.0).map(|x| x.0.len()).sum(); Annot { ms: b.ms - d, me: b.me - d, ..b } };
        if c.iter().all(|x| x.0.overlap(&Iv::new(a.ms, a.me)) == 0) { annots.push(moved(a)); continue; }
        bases += a.iv.len() as u64;
        let ends = std::iter::once(0).chain(c.iter().map(|x| x.0.e));
        let starts = c.iter().map(|x| x.0.s).chain([u32::MAX]);
        let mut left: Vec<Annot> = ends.zip(starts).filter_map(|(s, e)| within(&a, Iv::new(s, e))).map(moved).collect();
        if a.rev { left.reverse(); }
        bases -= left.iter().map(|b| b.iv.len() as u64).sum::<u64>();
        annots.extend(left);
    }
    // whoever masks with this consensus hides them again
    for (((m, v), w), l) in models.iter_mut().zip(&some).zip(&rest).zip(loses) { for (x, _) in v.iter().chain(w).zip(l).filter(|x| x.1) { m.ev.notes.push(format!("copies that read as genes released at {}-{}", x.s + 1, x.e)); } }
    for ((m, c), own) in models.iter_mut().zip(&cuts).zip(own) {
        for (&(x, why), own) in c.iter().zip(own).rev() {
            let what = if why == Why::Gene { "host gene" } else { "duplicated block" };
            if own { m.ev.notes.push(format!("{what} resembles {}-{}", x.s + 1, x.e)); continue; }
            m.ev.notes.push(format!("{what} at {}-{} removed", x.s + 1, x.e));
            if x.len() as usize == m.cons.len() { break; }
            m.excise(x);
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
    let gene = |m: &Model| m.ev.notes.iter().any(|n| n.starts_with("host gene"));
    (gone.into_iter().map(|(m, _)| if gene(&m) { Model { class: "host".into(), ..m } } else { m }).collect(), n, bases)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::protein::tests::{gene as transposase, DB};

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
    fn host_proteins_beside_those_of_a_transposon_are_cut_out() {
        let d = |name: &str, class: &str, s: u32, e: u32, bits: f32| Domain { name: name.into(), class: class.into(), role: "x".into(), s, e, rev: false, bits, evalue: 1e-9, cover: 1.0 };
        let cut = |v: Vec<Domain>| hosts(&Model { domains: v, ..model("m", vec![0; 6000]) }, Iv::new(500, 6000));
        let line = || vec![d("RVT_1", "LINE/R1", 4000, 4700, 90.0), d("Exo", "LINE/R1", 3000, 3600, 40.0)];
        let with = |x: Domain| { let mut v = line(); v.push(x); v };
        assert_eq!(cut(with(d("WD40", "host", 1000, 1400, 30.0))), [Iv::new(500, 3000)]);
        // behind the transposon, and alone
        assert_eq!(cut(with(d("WD40", "host", 5200, 5500, 30.0))), [Iv::new(4700, 6000)]);
        assert_eq!(cut(vec![d("WD40", "host", 5200, 5500, 30.0)]), [Iv::new(500, 6000)]);
        // too weak, between the domains of the transposon, elsewhere, or known from transposons, too
        for x in [d("WD40", "host", 1000, 1400, 15.0), d("WD40", "host", 3650, 3900, 30.0), d("WD40", "host", 0, 400, 30.0), d("FAR1", "host", 1000, 1400, 60.0)] { assert_eq!(cut(with(x)), []); }
        // the middle of an element, unless it is very long
        let two = |end: u32| hosts(&Model { domains: vec![d("GAG", "LTR/Gypsy", 600, 1500, 90.0), d("WD40", "host", 2300, 2600, 22.0), d("RVT_1", "LTR/Gypsy", end, end + 700, 200.0)], ..model("m", vec![0; 9000]) }, Iv::new(0, 9000));
        assert_eq!((two(4000), two(7000)), (vec![], vec![Iv::new(1500, 7000)]));
        // not an LTR, and not where something weak speaks for a transposon
        let ltr = Model { parts: vec![(Part::Ltr5, 0, 900), (Part::Ltr3, 5100, 6000)], domains: vec![d("WD40", "host", 1000, 1400, 30.0)], ..model("m", vec![0; 6000]) };
        assert_eq!(hosts(&ltr, Iv::new(0, 6000)), [Iv::new(900, 5100)]);
        assert_eq!(cut(vec![d("WD40", "host", 1000, 1400, 30.0), d("RVT_1", "LINE/R1", 4000, 4700, 18.0)]), []);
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
        assert_eq!(remove(&x.g, &mut left, &mut x.a, &none, &none, Some(&m), &DB).1, 0);
        let mut left = models;
        let (gone, n, bp) = remove(&x.g, &mut left, &mut x.a, &none, &none, Some(&m), &DB);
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
    fn whole_copies_of_a_proven_element_stay_whole() {
        let mut r = Rng(29);
        let (te, exon) = (r.seq(1200), gene(&mut r, 300));
        let cons = [&te[..900], &exon, &te[900..]].concat();
        let mut m = model("roo", cons.clone());
        let mut v = vec![];
        for i in 0..30 { v.push((0, 900, 1800, i % 2 == 0, aged(&mut r, &exon, 0.15, true))); v.push((0, 0, 900, i % 2 == 0, aged(&mut r, &te[..900], 0.15, false))); }
        for k in 0..5 { v.push((0, 0, 2100, k % 2 == 0, cons.clone())); }
        let x = site(&mut r, v, alone);
        let (codons, none) = (learn(&x), Mask::new(x.g.span()));
        for (intact, len, whole) in [(2, 1200, 0), (3, 2100, 5)] {
            m.ev.notes = vec![format!("intact={intact}")];
            let (mut models, mut a) = (vec![m.clone()], x.a.clone());
            let (gone, n, bp) = remove(&x.g, &mut models, &mut a, &none, &none, Some(&codons), &DB);
            // beside the gene, five equal copies lose 54 bases that read as coding by chance; those of a proven element do not
            assert_eq!((gone.len(), n, bp), (0, 1, (35 - whole) * 900 + if whole == 0 { 5 * 54 } else { 0 }));
            assert_eq!((models[0].cons.len(), a.iter().filter(|a| (a.ms, a.me) == (0, 2100)).count() as u64), (len, whole));
            // the single pieces of the gene go either way
            assert!(!a.iter().any(|a| a.ms >= 900 && a.me <= 1800 && len == 2100));
        }
    }

    #[test]
    fn whole_copies_stay_whole_to_their_ends() {
        let mut r = Rng(37);
        let (te, exon) = (r.seq(900), gene(&mut r, 300));
        let cons = [&te[..], &exon].concat();
        let mut m = model("copia", cons.clone());
        m.ev.notes = vec!["intact=3".into()];
        let mut v: Vec<_> = (0..30).map(|i| (0, 900, 1800, i % 2 == 0, aged(&mut r, &exon, 0.15, true))).collect();
        for i in 0..30 { v.push((0, 0, 900, i % 2 == 0, aged(&mut r, &te, 0.15, false))); }
        for k in 0..5 { v.push((0, 0, 1800, k % 2 == 0, cons.clone())); }
        let mut x = site(&mut r, v, alone);
        let (codons, none) = (learn(&x), Mask::new(x.g.span()));
        let mut models = vec![m];
        assert_eq!(remove(&x.g, &mut models, &mut x.a, &none, &none, Some(&codons), &DB).2, 30 * 900);
        assert_eq!((models[0].cons.len(), x.a.iter().filter(|a| (a.ms, a.me) == (0, 1800)).count()), (1800, 5));
    }

    #[test]
    fn a_gene_that_is_all_of_a_family_goes_however_intact() {
        let mut r = Rng(38);
        let exon = gene(&mut r, 300);
        let v = (0..40).map(|i| (0, 0, 900, i % 2 == 0, aged(&mut r, &exon, 0.15, true))).collect();
        let x = site(&mut r, v, alone);
        let (codons, none) = (learn(&x), Mask::new(x.g.span()));
        let mut m = model("gene", exon);
        m.ev.notes = vec!["intact=3".into()];
        let (mut models, mut a) = (vec![m], x.a.clone());
        let (gone, _, bp) = remove(&x.g, &mut models, &mut a, &none, &none, Some(&codons), &DB);
        assert_eq!((gone.len(), bp, a.len()), (1, 40 * 900, 0));
    }

    #[test]
    fn proteins_that_hosts_share_protect_nothing() {
        let mut m = model("m", vec![0; 900]);
        m.domains = ["PIF1", "Helitron_like_N"].map(|n| Domain { name: n.into(), class: "RC/Helitron".into(), role: "Hel".into(), s: 0, e: 600, rev: false, bits: 60.0, evalue: 1e-12, cover: 0.9 }).to_vec();
        assert_eq!(bits(&m, Iv::new(0, 900)), 60.0);
    }

    fn stretch(te: f32, x: [f32; NAMES.len()]) -> Stretch { Stretch { model: 0, at: Iv::new(0, 500), x, te, rare: false, bases: 1000, coding: 0, pieces: 20, count: [0.0; 3], onward: [0.0; 3], beyond: vec![] } }

    #[test]
    fn proven_transposons_set_the_bar() {
        // reading as coding and sharing surroundings, to a degree; and avoiding stops
        let some = |te: f32, much: f32, open: f32| stretch(te, [much, 1.0 - much, 0.0, 3.0, 0.0, open, 0.0, 0.0]);
        let found = |proven: usize, alike: usize, open: f32, codons: bool| {
            let mut v: Vec<Stretch> = (0..proven).map(|i| if i < alike { some(90.0, 0.9, open) } else { some(90.0, 0.1, -3.0) }).collect();
            v.extend([some(0.0, 0.8, 0.0), some(0.0, 0.1, 6.0), some(0.0, 0.1, 0.0), some(90.0, 1.0, 9.0)]);
            judge(&v, codons)[proven..].to_vec()
        };
        let (gene, block) = (Some(Why::Gene), Some(Why::Block));
        assert_eq!(found(200, 0, 0.0, true), [block, gene, None, None]);
        // some that look like more of a gene are allowed, but not many, and too few prove nothing
        assert_eq!(found(200, 1, 0.0, true), [block, gene, None, None]);
        assert_eq!(found(200, 5, 0.0, true), [None, gene, None, None]);
        // unless these were found by their proteins, which are open like genes
        let mut v: Vec<Stretch> = (0..200).map(|i| Stretch { rare: i < 5, ..if i < 5 { some(90.0, 0.9, 0.0) } else { some(90.0, 0.1, -3.0) } }).collect();
        v.push(some(0.0, 0.8, 0.0));
        assert_eq!(judge(&v, true)[200..], [block]);
        // where there are too few others, they are better than nothing
        let mut v: Vec<Stretch> = (0..34).map(|i| Stretch { rare: i < 5, ..some(90.0, 0.1, -3.0) }).collect();
        v.push(some(0.0, 0.8, 0.0));
        assert_eq!(judge(&v, true)[34..], [block]);
        let few = |n: usize| { let mut v = vec![some(0.0, 0.8, 0.0), some(0.0, 0.1, 9.0), some(0.0, 0.1, 11.0)]; v.extend((0..n).map(|_| some(90.0, 0.1, -3.0))); judge(&v, true)[..3].to_vec() };
        assert_eq!((few(0), few(29), few(30)), (vec![None, None, gene], vec![None, None, gene], vec![block, gene, gene]));
        assert_eq!(found(200, 0, 0.0, false), [None, gene, None, None]);
        // where transposons keep their frames open, this tells nothing
        assert_eq!(found(200, 5, 8.0, true), [None; 4]);
        assert_eq!(found(200, 5, 8.0, false), [None; 4]);
        // frames that run on have to say more, and more than those of proven transposons do
        for (much, usual, want) in [(9.0, 0.0, None), (11.0, 0.0, gene), (11.0, 12.0, None)] {
            let on = |te: f32, much: f32| stretch(te, [0.1, 0.9, 0.0, 3.0, 0.0, 0.0, 0.0, much]);
            let mut v: Vec<Stretch> = (0..200).map(|_| on(90.0, usual)).collect();
            v.push(on(0.0, much));
            assert_eq!(judge(&v, true)[200], want);
        }
        // and nothing if exons lie beside the pieces less often than by chance
        for (beside, want) in [(-1.0, gene), (-11.0, None)] {
            let on = |te: f32, much: f32, beside: f32| stretch(te, [0.1, 0.9, 0.0, 3.0, 0.0, 0.0, beside, much]);
            let mut v: Vec<Stretch> = (0..200).map(|_| on(90.0, 0.0, 0.0)).collect();
            v.push(on(0.0, 14.0, beside));
            assert_eq!(judge(&v, true)[200], want);
        }
        // transposons unlike any gene do not make one of what is only less unlike
        let mut v: Vec<Stretch> = (0..200).map(|_| some(90.0, 0.0, 0.0)).collect();
        v.push(some(0.0, 0.2, 0.0));
        assert_eq!(judge(&v, true)[200], None);
    }

    #[test]
    fn single_pieces_have_a_bar_of_their_own() {
        let some = |model: usize, te: f32, much: f32, places: f32, coding: u64| Stretch { model, coding, ..stretch(te, [much, 1.0 - much, 0.0, places, 0.0, 0.0, 0.0, 0.0]) };
        // transposons whose proteins look like genes, what else belongs to them, and families without proteins
        let found = |rest: usize, alike: f32, codons: bool, kin: usize| {
            let mut v: Vec<Stretch> = (0..40).map(|i| some(i, 90.0, 0.95, 3.0, 1000)).collect();
            v.extend((0..rest).map(|i| if i < 5 { some(i + kin, 0.0, alike, 3.0, 1000) } else { some(i + kin, 0.0, 0.1, 3.0, 0) }));
            // one of them is taken out as a whole, and lost anyway
            v.insert(0, some(0, 0.0, 1.0, 3.0, 1000));
            v.extend([some(90, 0.0, 0.7, 3.0, 500), some(90, 0.0, 0.7, 4.0, 500), some(90, 0.0, 0.1, 3.0, 500), some(91, 90.0, 0.7, 3.0, 500)]);
            judge(&v, codons)[41 + rest..].to_vec()
        };
        let one = Some(Why::Single);
        assert_eq!(found(40, 0.1, true, 0), [one, one, None, None]);
        // an error in more places costs more
        assert_eq!(found(40, 0.6, true, 0), [one, None, None, None]);
        assert_eq!(found(40, 0.9, true, 0), [None; 4]);
        // what cannot be lost does not count, however much of it looks like genes
        let mut v: Vec<Stretch> = (0..40).map(|i| some(i, 90.0, 0.95, 3.0, 1000)).collect();
        v.extend((0..40).map(|i| some(i, 0.0, 0.9, 3.0, 0)));
        v.push(some(90, 0.0, 0.7, 3.0, 500));
        assert_eq!(judge(&v, true)[80], one);
        // too few to tell, unknown codon use, and none that belong to a transposon
        for (rest, codons, kin) in [(29, true, 0), (40, false, 0), (40, true, 100)] { assert_eq!(found(rest, 0.1, codons, kin), [None; 4]); }
    }

    #[test]
    fn all_evidence_counts() {
        let x = [0.5, 0.5, 0.3, 2.0, 0.0, 0.0, 0.0, 0.0];
        for (k, by) in [(0, 0.0), (0, 0.2), (1, -0.2), (2, 0.2), (3, -1.0), (4, 0.1), (5, 1.0)] {
            let mut v: Vec<Stretch> = (0..100).map(|_| stretch(90.0, x)).collect();
            let mut y = x;
            y[k] += by;
            v.push(stretch(0.0, y));
            assert_eq!(judge(&v, true)[100], (by != 0.0).then_some(Why::Block), "{} {by}", NAMES[k]);
        }
    }

    #[test]
    fn a_duplicated_block_is_told_from_transposons_that_read_like_genes() {
        let mut r = Rng(21);
        let mut models: Vec<Model> = (0..33).map(|i| model(&format!("m{i}"), gene(&mut r, 300))).collect();
        for m in &mut models[..30] { m.domains = vec![Domain { name: "RT".into(), class: "LTR/Gypsy".into(), role: "RT".into(), s: 0, e: 900, rev: false, bits: 90.0, evalue: 1e-20, cover: 1.0 }]; }
        // six copies of each, none under selection. One family is copied with all that lies around it,
        // the next without; the last encodes nothing
        let (block, lone, still) = (30, 31, 32);
        models[still].cons = r.seq(900);
        let v = (0..198).map(|i| (i as u32 / 6, 0, 900, i % 2 == 1, aged(&mut r, &models[i / 6].cons, 0.05, false))).collect();
        let sides = [r.seq(2000), r.seq(2000)];
        let mut x = site(&mut r, v, |r, i| {
            if i / 6 != block { return alone(r, i); }
            let [a, b] = [r.mutate(&sides[0], 0.05, 0.005), r.mutate(&sides[1], 0.05, 0.005)];
            let (a, b) = if i % 2 == 1 { (revcomp(&b), revcomp(&a)) } else { (a, b) };
            ([r.seq(3000), a].concat(), [b, r.seq(3000)].concat())
        });
        let m = learn(&x);
        let mut none = Mask::new(x.g.span());
        let mut mask = none.clone();
        for a in &x.a { mask.set(a.iv); }
        let mean = 1.0 - mask.count() as f32 / x.g.total() as f32;
        let v = stretches(&x.g, &models, &x.a, &mask, &mask, Some(&m), &DB);
        let close = |a: f32, b: f32| (a - b).abs() < 0.1;
        for (k, reading, apart, kept) in [(0, 0.87, 1.0, true), (block, 0.87, 1.0 / 6.0, true), (lone, 0.87, 1.0, true), (still, 0.0, 1.0, false)] {
            let s = &v[k];
            assert!(s.model == k && close(s.x[0], reading) && close(s.x[1], apart) && (s.x[4] - 1.0 + mean).abs() < 0.01 && (s.x[5] < 0.0) == kept, "{s:?}");
        }
        let (gone, n, bp) = remove(&x.g, &mut models.clone(), &mut x.a.clone(), &none, &none, Some(&m), &DB);
        assert_eq!((n, bp), (1, 6 * 900));
        // which does not make it a gene
        assert!(gone.len() == 1 && gone[0].id == "m30" && gone[0].class == "Unknown" && gone[0].ev.notes == ["duplicated block at 1-900 removed"], "{:?}", gone[0].ev.notes);
        // repeats around it speak against a block
        for a in x.a.iter().filter(|a| a.model == block as u32) { none.set(Iv::new(a.iv.s - 4000, a.iv.s)); none.set(Iv::new(a.iv.e, a.iv.e + 4000)); }
        assert_eq!(remove(&x.g, &mut models, &mut x.a, &none, &none, Some(&m), &DB).1, 0);
    }

    #[test]
    fn genes_among_decayed_copies_are_released_one_by_one() {
        let mut r = Rng(41);
        // stops in every frame of both strands
        let dead = |x: &[u8]| x.chunks(20).flat_map(|c| [&c[..8], &encode(b"TTAATTAATTAA")].concat()).collect::<Vec<u8>>();
        let rt = Domain { name: "RT".into(), class: "LTR/Gypsy".into(), role: "RT".into(), s: 0, e: 600, rev: false, bits: 90.0, evalue: 1e-20, cover: 1.0 };
        // transposons with a protein in one half, and a family with a gene in one half. Another one has a protein there
        let mut models: Vec<Model> = (0..32).map(|i| model(&format!("m{i}"), if i < 30 { [gene(&mut r, 200), dead(&r.seq(600))].concat() } else { [dead(&r.seq(600)), gene(&mut r, 200)].concat() })).collect();
        for m in &mut models[..30] { m.domains = vec![rt.clone()]; }
        models[31].domains = vec![Domain { s: 600, e: 1200, ..rt }];
        let mut v = vec![];
        for (k, m) in models.iter().enumerate() {
            for i in 0..8 {
                // three of eight are dead
                let (old, rev) = (k >= 30 && i < 3, i % 2 == 1);
                v.push((k as u32, 0, 600, rev, r.mutate(&m.cons[..600], 0.02, 0.0)));
                v.push((k as u32, 600, 1200, rev, if old { dead(&m.cons[600..]) } else { m.cons[600..].to_vec() }));
            }
            if k >= 30 { v.push((k as u32, 0, 1200, true, m.cons.clone())); }
        }
        let mut x = site(&mut r, v, alone);
        let (m, old) = (learn(&x), x.a.clone());
        let none = Mask::new(x.g.span());
        let mut left = models.clone();
        let (gone, n, bp) = remove(&x.g, &mut left, &mut x.a, &none, &none, Some(&m), &DB);
        assert_eq!((gone.len(), n), (0, 1));
        assert!(left.iter().zip(&models).all(|(a, b)| a.cons == b.cons));
        let of = |v: &[Annot], k: u32| v.iter().filter(|a| a.model == k).map(|a| (a.ms, a.me)).collect::<Vec<_>>();
        assert!((0..32).filter(|&k| k != 30).all(|k| of(&x.a, k) == of(&old, k)));
        // the dead stay, and so does what the whole copy has beside the gene
        let now = of(&x.a, 30);
        assert_eq!((now.iter().filter(|a| **a == (600, 1200)).count(), now.iter().filter(|a| **a == (0, 600)).count(), now.len(), bp), (3, 9, 12, 6 * 600), "{now:?}");
        assert!(left[30].ev.notes == ["copies that read as genes released at 601-1200"] && left[31].ev.notes.is_empty());
        // whole copies of a proven element lose nothing
        let (mut left, mut a) = (models.clone(), old.clone());
        left[30].cons.extend(dead(&r.seq(200)));
        left[30].ev.notes = vec!["intact=3".into()];
        let n = left[30].cons.len() as u32;
        let last = a.iter().rposition(|a| a.model == 30).unwrap();
        a[last].me = n;
        let whole = a[last].iv;
        remove(&x.g, &mut left, &mut a, &none, &none, Some(&m), &DB);
        assert!(a.iter().any(|a| a.iv == whole), "{:?}", of(&a, 30));
    }

    #[test]
    fn exons_go_on_beyond_a_stretch_but_not_into_transposon_proteins() {
        let iv = |v: &[(u32, u32)]| v.iter().map(|x| Iv::new(x.0, x.1)).collect::<Vec<_>>();
        let f = |read: &[(u32, u32)], te: &[(u32, u32)], at: (u32, u32)| freed(iv(read), &iv(&[(500, 800)]), &iv(te), Iv::new(at.0, at.1));
        assert_eq!(f(&[(100, 300), (400, 600), (790, 900)], &[], (0, 2000)), iv(&[(400, 600)]));
        assert_eq!(f(&[(400, 600)], &[(0, 500)], (0, 2000)), iv(&[]));
        assert_eq!(f(&[(400, 600)], &[(0, 420)], (0, 2000)), iv(&[(400, 600)]));
        // what is mostly coding goes as far as the piece reaches
        assert_eq!(f(&[(400, 700)], &[], (0, 780)), iv(&[(400, 700), (500, 780)]));
    }

    fn none_of(x: &Site) -> Mask { Mask::new(x.g.span()) }
    #[test]
    fn a_stretch_without_pieces_of_its_own_is_judged_by_those_that_cross_it() {
        let mut r = Rng(43);
        let cons = [r.seq(600), gene(&mut r, 100), r.seq(600)].concat();
        let mut v = vec![];
        for i in 0..5 { for (s, e) in [(0, 600), (900, 1500)] { v.push((0, s, e, i % 2 == 1, r.mutate(&cons[s as usize..e as usize], 0.05, 0.0))); } }
        for i in 0..3 { v.push((0, 0, 1500, i % 2 == 1, aged(&mut r, &cons, 0.02, true))); }
        let x = site(&mut r, v, alone);
        let (m, none) = (learn(&x), Mask::new(x.g.span()));
        let v = stretches(&x.g, &[model("m", cons)], &x.a, &none, &none, Some(&m), &DB);
        assert_eq!(v.iter().map(|s| (s.at.s, s.at.e, s.pieces)).collect::<Vec<_>>(), [(0, 600, 5), (600, 900, 3), (900, 1500, 5)]);
        assert!(v[1].x[0] > 0.7 && v[1].coding > 500 && v[0].x[0] < 0.2, "{v:?}");
        // and by no more of them than lies on it
        let cons = [r.seq(600), gene(&mut r, 150), r.seq(450), r.seq(600)].concat();
        let mut v = vec![];
        for i in 0..5 { for (s, e) in [(0, 1050), (1350, 2100)] { v.push((0, s, e, i % 2 == 1, r.mutate(&cons[s as usize..e as usize], 0.05, 0.0))); } }
        for i in 0..3 { v.push((0, 0, 2100, i % 2 == 1, aged(&mut r, &cons, 0.02, true))); }
        let x = site(&mut r, v, alone);
        let v = stretches(&x.g, &[model("m", cons)], &x.a, &none_of(&x), &none_of(&x), Some(&learn(&x)), &DB);
        let mid = v.iter().find(|s| s.at.s >= 1000 && s.at.e <= 1400).unwrap();
        assert!(mid.x[0] < 0.2 && mid.coding == 0, "{mid:?}");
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
    fn what_copies_have_in_common_proves_nothing() {
        let mut r = Rng(4);
        let e = gene(&mut r, 200);
        // ten lines that kept their frame since they parted. Copies of a transposon decay from there
        let lines: Vec<Vec<u8>> = (0..10).map(|_| aged(&mut r, &e, 0.2, true)).collect();
        for (gene, want) in [(true, true), (false, false)] {
            let rows: Vec<Row> = (0..40).map(|i| Row { s: 0, b: aged(&mut r, &lines[i % 10], 0.02, gene) }).collect();
            let v = kept_open(&e, Iv::new(0, 600), false, &rows);
            assert_eq!(v > ENOUGH, want, "{v}");
        }
    }

    #[test]
    fn pieces_of_a_transposon_that_became_exons_are_left() {
        let mut r = Rng(12);
        // a stretch that reads as coding, far from any exon; the same in 50 genes and 10 other places; and
        // one that lies near exons, but on either strand
        let word = gene(&mut r, 40);
        let next: Vec<Vec<u8>> = (0..60).map(|_| gene(&mut r, 80)).collect();
        for (k, want) in [(0, 0), (1, 1), (2, 0)] {
            let v: Vec<_> = (0..60).map(|i| (0, 0, 120, i % 2 == 1, aged(&mut r, &word, 0.02, false))).collect();
            let mut x = site(&mut r, v, |r, i| {
                let e = &next[i];
                let turned = if k == 1 { i % 2 == 1 } else { i % 4 > 1 };
                let near = || if turned { revcomp(e) } else { e.clone() };
                if k > 0 && i < 50 { ([r.seq(4000), near(), r.seq(200)].concat(), [r.seq(200), near(), r.seq(4000)].concat()) } else { alone(r, i) }
            });
            let m = learn(&x);
            let none = Mask::new(x.g.span());
            assert_eq!(remove(&x.g, &mut vec![model("m", word.clone())], &mut x.a, &none, &none, Some(&m), &DB).1, want, "case {k}");
        }
    }

    #[test]
    fn what_is_left_of_a_gene_beside_a_cut_goes_where_it_reads_as_one() {
        let mut r = Rng(47);
        let dead = |x: &[u8]| x.chunks(20).flat_map(|c| [&c[..8], &encode(b"TTAATTAATTAA")].concat()).collect::<Vec<u8>>();
        let (te, one, two) = (r.seq(900), gene(&mut r, 300), gene(&mut r, 200));
        let models = vec![model("joined", [&te[..], &one, &two].concat())];
        let mut v = vec![];
        for i in 0..30 {
            v.push((0, 0, 900, i % 2 == 1, aged(&mut r, &te, 0.15, false)));
            v.push((0, 900, 1800, i % 2 == 1, aged(&mut r, &one, 0.15, true)));
            // the end of the gene is mostly dead, so that it is not cut out
            v.push((0, 1800, 2400, i % 2 == 1, if i > 0 { dead(&two) } else { two.clone() }));
        }
        for i in 0..6 { v.push((0, 900, 2400, i % 2 == 1, [&one[..], &if i < 3 { two.clone() } else { dead(&two) }].concat())); }
        let mut x = site(&mut r, v, alone);
        let (m, none) = (learn(&x), Mask::new(x.g.span()));
        let mut left = models;
        let (gone, n, bp) = remove(&x.g, &mut left, &mut x.a, &none, &none, Some(&m), &DB);
        assert_eq!((gone.len(), n, bp), (0, 1, 36 * 900 + 3 * 600));
        // the library keeps it, and so do the dead copies beside the cut and the living one elsewhere
        assert_eq!((left[0].cons.len(), x.a.iter().filter(|a| (a.ms, a.me) == (900, 1500)).count(), x.a.len()), (1500, 33, 63));
        assert_eq!(left[0].ev.notes, ["copies that read as genes released at 1801-2400", "host gene at 901-1800 removed"]);
    }

    #[test]
    fn neighbours_of_a_cut_are_on_its_strand_and_sequence() {
        let g = Genome::from_seqs(&[("a".into(), vec![0; 2000]), ("b".into(), vec![0; 2000])]);
        let at = |o: usize, s: u32, rev: bool, ms: u32| Annot { iv: Iv::new(g.offs[o] + s, g.offs[o] + s + 300), rev, model: 0, ms, me: ms + 300, score: 1, div: 0.0, copy: 0, nest: 0 };
        let v = [at(0, 0, false, 0), at(0, 350, false, 600), at(0, 700, true, 0), at(0, 1100, false, 0), at(0, 1700, true, 600), at(1, 0, true, 0), at(1, 350, true, 600)];
        assert_eq!(beside(&g, &v, &[vec![(Iv::new(500, 1000), Why::Gene)]]), [true, true, false, false, true, true, true]);
        assert_eq!(beside(&g, &v[..6], &[vec![(Iv::new(500, 1000), Why::Gene)]]), [true, true, false, false, true, false]);
        assert_eq!(beside(&g, &v, &[vec![]]), [false; 7]);
    }

    #[test]
    fn copies_that_end_within_exons_belong_to_genes() {
        let mut r = Rng(31);
        // nothing on the family itself reads as coding, but it has an open frame up to its end
        let part = loop { let x = r.seq(300); if !x.chunks(3).any(stop) && (1..3).all(|f| x[240 + f..].chunks(3).any(stop)) { break x; } };
        // what follows goes on in frame, begins in another one, is a repeat, is no gene, is an array of a gene, or goes on
        // to the protein of a transposon
        for (k, want) in [(0, 1), (1, 0), (2, 0), (3, 0), (4, 1), (5, 0)] {
            let v: Vec<_> = (0..40).map(|i| (0, 0, 300, i % 2 == 1, r.mutate(&part, 0.02, 0.0))).collect();
            let mut x = site(&mut r, v, |r, i| {
                let e = match k { 3 => r.seq(600), 5 => [gene(r, 100), transposase("LINE/L1", "RT", r)].concat(), _ => gene(r, 200) };
                let b = [if k == 1 { vec![0, 1] } else { vec![] }, e, r.seq(4000)].concat();
                if i % 2 == 1 { (revcomp(&b), r.seq(4000)) } else { (r.seq(4000), b) }
            });
            let m = learn(&x);
            let none = Mask::new(x.g.span());
            let mut mask = none.clone();
            if k == 2 || k == 4 { for a in &x.a { mask.set(if a.rev { Iv::new(a.iv.s - 600, a.iv.s) } else { Iv::new(a.iv.e, a.iv.e + 600) }); } }
            assert_eq!(remove(&x.g, &mut vec![model("m", part.clone())], &mut x.a, &mask, if k == 4 { &none } else { &mask }, Some(&m), &DB).1, want, "case {k}");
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

    #[test]
    fn a_common_composition_is_no_common_surrounding() {
        let mut r = Rng(9);
        // nine of ten bases are A or T
        let rich = |r: &mut Rng, n: usize| -> Vec<u8> { (0..n).map(|_| if r.below(10) > 0 { 3 * r.below(2) as u8 } else { 1 + r.below(2) as u8 }).collect() };
        let x = site(&mut r, (0..40).map(|i| (0, 0, 300, i % 2 == 1, vec![1; 300])).collect(), |r, _| (rich(r, 2500), rich(r, 2500)));
        let n = surroundings(&x.g, &Mask::new(x.g.span()), &x.a.iter().collect::<Vec<_>>()).0;
        assert!(n >= 38, "{n}");
    }
}
