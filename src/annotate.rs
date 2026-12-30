//! Final annotation: search every library model against the genome, choose one label per base, and
//! join the pieces of one insertion.
//!
//! The library (both strands) is indexed with two or three spaced seeds and the genome is streamed
//! over it.
//! All scores are log-odds in tenths of a nat, so "is this a copy of model f?" is a comparison of an
//! alignment's score with the prior odds of a copy starting there. That prior is the per-model
//! threshold: it is measured on simulated sequence of the genome's own local composition and lowered
//! for families with many clear copies, and next to a clear copy whose missing part would fit.

use crate::align::*;
use crate::seq::*;
use crate::tandem::Array;
use crate::types::*;
use rayon::prelude::*;

#[derive(Clone, Debug)]
pub struct AnnotOpts {
    /// expected false copies per accepted copy, for every model
    pub fdr: f64,
    /// shortest piece reported on its own
    pub min_len: u32,
    /// alignments below this composition-corrected score are never considered (tenths of a nat)
    pub floor: i32,
    /// size of the simulated sequence used to set thresholds (less for genomes smaller than this)
    pub decoy: usize,
    /// longest genomic distance bridged when joining pieces of one insertion
    pub max_join: u32,
    pub seed: u64,
}
impl Default for AnnotOpts {
    fn default() -> Self { AnnotOpts { fdr: 0.01, min_len: 25, floor: 220, decoy: 32_000_000, max_join: 100_000, seed: 1 } }
}

// ---------------------------------------------------------------------------------------------
// Library index

/// Separator between library entries; long enough to stop every ungapped extension.
const GAP: usize = 24;
/// Seeds of weight 11; the second and third were chosen (by simulation at 20-30% divergence) to
/// complement the ones before. The window also covers flanks and "don't care" bases (0): the 16
/// bases outside the seed are stored next to each library position, so most chance hits are
/// rejected without touching the library sequence.
const SEEDS: [&[u8; WINDOW]; 3] = [b"000001110100101001101110000", b"000001111100110101011000000", b"000001111000101111011000000"];
/// library bases times genome bases above which the third seed is left out
const LARGE: f64 = 6e15;
const WINDOW: usize = 27;
/// first and last window base that the seeds use
const CARE: (usize, usize) = (5, 23);
/// matches needed among the 16 other bases: 99% of pairs at 30% divergence pass, 10% of random ones
const OTHERS: u32 = 7;

/// One strand of one model. Tandem units are repeated so that every junction can be aligned.
struct Entry { off: u32, len: u32, model: u32, rev: bool }

/// Shift-and-mask steps that gather chosen bases of a window word.
type Gather = Vec<(u32, u64)>;

fn gather(p: &[u8], which: u8) -> Gather {
    let (mut g, mut out, mut i) = (vec![], 0u32, p.len());
    while i > 0 {
        if p[i - 1] != which { i -= 1; continue; }
        let e = i;
        while i > 0 && p[i - 1] == which { i -= 1; }
        g.push((2 * (p.len() - e) as u32 - out, ((1u64 << (2 * (e - i))) - 1) << out));
        out += 2 * (e - i) as u32;
    }
    g
}
#[inline(always)]
fn collect(g: &Gather, w: u64) -> u32 {
    let mut x = 0;
    for &(s, m) in g { x |= w >> s & m; }
    x as u32
}
#[inline(always)]
fn same_bases(a: u32, b: u32) -> u32 { let x = a ^ b; 16 - ((x | x >> 1) & 0x5555_5555).count_ones() }

struct Seed { key: Gather, other: Gather, off: Vec<u32>, pos: Vec<(u32, u32)> }

struct Lib { seq: Vec<u8>, ctx: Vec<u8>, ent: Vec<Entry>, seeds: Vec<Seed> }

/// Call `f(start, word)` for every window starting in `s..e` whose seed part has no N; Ns elsewhere
/// read as A.
#[inline(always)]
fn for_words(c: &[u8], s: usize, e: usize, mut f: impl FnMut(usize, u64)) {
    const TAIL: usize = WINDOW - CARE.1;
    let (mut w, mut run) = (0u64, [0usize; TAIL + 1]);
    for (i, &b) in c.iter().enumerate().take((e + WINDOW - 1).min(c.len())).skip(s) {
        w = (w << 2 | (b & 3) as u64) & ((1 << (2 * WINDOW)) - 1);
        run.copy_within(1.., 0);
        run[TAIL] = if b > 3 { 0 } else { run[TAIL - 1] + 1 };
        if i + 1 >= s + WINDOW && run[0] >= CARE.1 - CARE.0 { f(i + 1 - WINDOW, w); }
    }
}

impl Lib {
    fn new(models: &[Model], genome: f64) -> Lib {
        let mut seq = vec![N; GAP];
        let mut ent = vec![];
        for (i, m) in models.iter().enumerate() {
            let mut c = m.cons.clone();
            if let (Some(_), true) = (m.period, !c.is_empty()) {
                let n = (2 * c.len()).max(400).min(c.len() + 4000);
                c = m.cons.iter().copied().cycle().take(n).collect();
            }
            for rev in [false, true] {
                ent.push(Entry { off: seq.len() as u32, len: c.len() as u32, model: i as u32, rev });
                if rev { seq.extend(revcomp(&c)); } else { seq.extend_from_slice(&c); }
                seq.extend([N; GAP]);
            }
        }
        // C and G of CpG sites get their own codes: methylated genomes lose them to TG and CA
        let mut ctx = seq.clone();
        for i in 1..seq.len() { if seq[i - 1] == 1 && seq[i] == 2 { ctx[i - 1] = 5; ctx[i] = 6; } }
        let mut low = Mask::new(seq.len());
        let lg = Genome { names: vec!["lib".into()], offs: vec![0], lens: vec![seq.len() as u32], codes: seq };
        for a in crate::tandem::simple(&lg, &Default::default()) { low.set(a.iv); }
        let seq = lg.codes;
        let n = if seq.len() as f64 / 2.0 * genome > LARGE { 2 } else { 3 };
        let seeds = SEEDS[..n].par_iter().map(|p| {
            let mut s = Seed { key: gather(*p, b'1'), other: gather(*p, b'0'), off: vec![0u32; (1 << 22) + 1], pos: vec![] };
            let ok = |i: usize| !low.get(i + CARE.0) && !low.get(i + CARE.1 - 1);
            for_words(&seq, 0, seq.len(), |i, w| if ok(i) { s.off[collect(&s.key, w) as usize + 1] += 1; });
            for i in 0..1 << 22 { s.off[i + 1] += s.off[i]; }
            let mut at = s.off.clone();
            s.pos = vec![(0, 0); at[1 << 22] as usize];
            for_words(&seq, 0, seq.len(), |i, w| if ok(i) { let c = collect(&s.key, w) as usize; s.pos[at[c] as usize] = ((i + CARE.0) as u32, collect(&s.other, w)); at[c] += 1; });
            s
        }).collect();
        Lib { seq, ctx, ent, seeds }
    }
    fn entry_at(&self, p: u32) -> u32 { (self.ent.partition_point(|e| e.off <= p).max(1) - 1) as u32 }
}

// ---------------------------------------------------------------------------------------------
// Scoring at several divergence levels and local compositions

const LEVELS: [f64; 3] = [0.12, 0.20, 0.28];
const GC0: f64 = 0.24;
const GCSTEP: f64 = 0.04;
const NGC: usize = 11;

/// Score that sequence earns by differing from the background in base composition alone, less its
/// small-sample expectation. (Unlike `align::composition_bonus` this leaves dinucleotides alone:
/// taxing them costs more true AT-rich copies than it removes false ones, because the thresholds
/// already come from sequence with the genome's oligonucleotide frequencies.)
fn composition_tax(s: &[u8], bg: &[f64; 4], unit: f64) -> i32 {
    let mut c = [0u32; 8];
    for &x in s { c[(x & 7) as usize] += 1; }
    let n = c[..4].iter().sum::<u32>() as f64;
    if n < 10.0 { return 0; }
    let k: f64 = (0..4).filter(|&i| c[i] > 0).map(|i| c[i] as f64 * (c[i] as f64 / n / bg[i]).ln()).sum();
    ((k - 1.5).max(0.0) / unit) as i32
}

/// Alignment scoring plus a matrix with CpG rows for the final score.
struct Mat { sc: Scoring, m: [[i32; 5]; 7] }

fn matrices() -> Vec<[Mat; 3]> {
    (0..NGC).map(|g| LEVELS.map(|d| {
        let sc = Scoring::new(d, GC0 + GCSTEP * g as f64);
        let mut m = [[0; 5]; 7];
        m[..5].copy_from_slice(&sc.m);
        // methylated CpG decays several times faster than other sites
        let p = |i: usize, j: usize| sc.bg[j] * (sc.m[i][j] as f64 * sc.unit).exp();
        for (row, from, to) in [(5, 1, 3), (6, 2, 0)] {
            m[row] = sc.m[from];
            let old = p(from, to);
            let new = (5.0 * old).min(0.5);
            m[row][to] = ((new / sc.bg[to]).ln() / sc.unit).round() as i32;
            m[row][from] = (((p(from, from) - (new - old)).max(0.05) / sc.bg[from]).ln() / sc.unit).round() as i32;
        }
        Mat { sc, m }
    })).collect()
}

fn gc_bin(s: &[u8]) -> u8 {
    let (mut n, mut gc) = (0u32, 0u32);
    for &c in s { if c < 4 { n += 1; gc += (c == 1 || c == 2) as u32; } }
    if n < 100 { return 4; }
    ((gc as f64 / n as f64 - GC0) / GCSTEP).round().clamp(0.0, (NGC - 1) as f64) as u8
}

// ---------------------------------------------------------------------------------------------
// Search

/// Alignment of an entry (in entry coordinates) with the forward strand of the genome.
#[derive(Clone, Debug)]
struct Hit {
    s: u32, e: u32, ent: u32, qs: u32, qe: u32,
    /// composition-corrected score, and the raw score it came from
    score: i32, raw: i32,
    gc: u8, lev: u8,
    /// operation in the top two bits, length below; empty for a labelled tandem array
    ops: Box<[u16]>,
}

fn pack(ops: &[(Op, u32)]) -> Vec<u16> {
    let mut v = Vec::with_capacity(ops.len());
    for &(op, mut n) in ops {
        let t = match op { Op::M => 0u16, Op::I => 1 << 14, Op::D => 2 << 14 };
        while n > 0 { let k = n.min(0x3fff); v.push(t | k as u16); n -= k; }
    }
    v
}
fn unpack(x: u16) -> (Op, u32) { (match x >> 14 { 0 => Op::M, 1 => Op::I, _ => Op::D }, (x & 0x3fff) as u32) }

/// Best-scoring stretch of an alignment under one matrix.
#[derive(Clone, Copy, Default)]
struct Best { score: i32, from: (u32, u32), to: (u32, u32) }

/// Walk an alignment, restricted to target `ts..te`, and find its best stretch under each matrix.
fn best_stretch<const K: usize>(ops: &[u16], q: &[u8], t: &[u8], qs: u32, s: u32, ts: u32, te: u32, ms: [&Mat; K]) -> [Best; K] {
    let mut b = [Best::default(); K];
    let mut cur = [(0i32, (qs, s)); K];
    let (mut i, mut j) = (qs, s);
    for &x in ops {
        if j >= te { break; }
        let (op, n) = unpack(x);
        match op {
            Op::M => {
                let skip = ts.saturating_sub(j).min(n);
                let stop = n.min(te - j);
                for k in skip..stop {
                    let (a, c) = (q[(i + k) as usize] as usize, t[(j + k) as usize] as usize);
                    for l in 0..K {
                        let v = &mut cur[l];
                        if v.0 <= 0 { *v = (0, (i + k, j + k)); }
                        v.0 += ms[l].m[a][c];
                        if v.0 > b[l].score { b[l] = Best { score: v.0, from: v.1, to: (i + k + 1, j + k + 1) }; }
                    }
                }
                i += n; j += n;
            }
            _ => {
                if j >= ts { for l in 0..K { cur[l].0 -= ms[l].sc.go + (n as i32 - 1) * ms[l].sc.ge; } }
                if op == Op::I { i += n } else { j += n }
            }
        }
    }
    b
}

/// Score loss that separates two blocks of an alignment, and what a block must add beyond it.
const VALLEY: i32 = 80;
const RESUME: i32 = 50;

/// Correct an alignment for composition block by block and drop outer blocks that then no longer
/// pay for the poor stretch before them. Without this, alignments run on through AT-rich flanks.
fn trim(ops: &[u16], q: &[u8], plain: &[u8], t: &[u8], b: Best, m: &Mat) -> (Best, i32) {
    let mut blocks: Vec<Best> = vec![];
    let mut dips: Vec<i32> = vec![];
    // the open block, or the lowest point since the last one closed
    let (mut cum, mut peak, mut low, mut open) = (0i32, 0i32, 0i32, true);
    let (mut from, mut to) = (b.from, b.from);
    let (mut i, mut j) = b.from;
    for &x in ops {
        let (op, n) = unpack(x);
        if op != Op::M { cum -= m.sc.go + (n as i32 - 1) * m.sc.ge; if op == Op::I { i += n } else { j += n } }
        for _ in 0..if op == Op::M { n } else { 1 } {
            if op == Op::M { cum += m.m[q[i as usize] as usize][t[j as usize] as usize]; i += 1; j += 1; }
            if open {
                if cum > peak { peak = cum; to = (i, j); }
                else if peak - cum > VALLEY { blocks.push(Best { score: peak - low, from, to }); open = false; low = cum; from = (i, j); }
            } else if cum < low { low = cum; from = (i, j); }
            else if cum - low > VALLEY { dips.push(peak - low); open = true; peak = cum; to = (i, j); }
        }
    }
    if open { blocks.push(Best { score: peak - low, from, to }); }
    let fair: Vec<i32> = blocks.iter().map(|b| {
        b.score - composition_tax(&t[b.from.1 as usize..b.to.1 as usize], &m.sc.bg, m.sc.unit).max(composition_tax(&plain[b.from.0 as usize..b.to.0 as usize], &m.sc.bg, m.sc.unit))
    }).collect();
    let (mut best, mut cur) = ((0, 0, 0), (0, 0)); // (score, first, last), (score, first)
    for k in 0..blocks.len() {
        let on = cur.0 - if k > 0 { dips[k - 1] + RESUME } else { 0 };
        cur = if k > 0 && on > 0 { (on + fair[k], cur.1) } else { (fair[k], k) };
        if cur.0 > best.0 { best = (cur.0, cur.1, k); }
    }
    let (score, a, z) = best;
    if score <= 0 { return (Best::default(), 0); }
    let raw = blocks[a..=z].iter().map(|b| b.score).sum::<i32>() - dips[a..z].iter().sum::<i32>();
    let whole = Iv::new(blocks[a].from.1, blocks[z].to.1);
    let score = (score + RESUME * (z - a) as i32).min(raw - composition_tax(&t[whole.s as usize..whole.e as usize], &m.sc.bg, m.sc.unit));
    (Best { score: raw, from: blocks[a].from, to: blocks[z].to }, score)
}

/// Operations of the part of an alignment between two aligned points.
fn crop(ops: &[u16], qs: u32, s: u32, from: (u32, u32), to: (u32, u32)) -> Vec<(Op, u32)> {
    let (mut i, mut j) = (qs, s);
    let mut out = vec![];
    for &x in ops {
        let (op, n) = unpack(x);
        match op {
            Op::M => {
                let (a, b) = (j.max(from.1), (j + n).min(to.1));
                if b > a { push_op(&mut out, op, b - a); }
                i += n; j += n;
            }
            Op::I => { if i >= from.0 && i < to.0 && j > from.1 && j < to.1 { push_op(&mut out, op, n); } i += n; }
            Op::D => { if j >= from.1 && j < to.1 { push_op(&mut out, op, n); } j += n; }
        }
    }
    out
}

#[derive(Clone, Copy, Debug)]
struct Hsp { ent: u32, s: u32, e: u32, q: u32, score: i32, matches: u32 }

/// Ungapped matches at least this strong start a gapped alignment; weaker ones need a colinear neighbour.
const STRONG: i32 = 170;
const WEAK: i32 = 140;
const XUNG: i32 = 60;
/// score a gapped alignment may lose on its way; bridges gaps of about 30 bases
const XDROP: i32 = 220;
const BLOCK: u32 = 1 << 14;
const TILE: u32 = 1 << 18;
const BIN: u32 = 16;
/// advantage a candidate must have over the alignments already made at its locus
const GAIN: i32 = 200;

/// Ungapped extension from a seed start; returns score, start back-off, end offset.
#[inline]
fn ungapped_from(q: &[u8], t: &[u8], i: usize, j: usize, m: &[[i32; 5]; 5]) -> (i32, u32, u32) {
    let (mut best, mut cur, mut r) = (0, 0, 0usize);
    for (k, (&a, &b)) in q[i..].iter().zip(&t[j..]).enumerate() {
        cur += m[a as usize][b as usize];
        if cur > best { best = cur; r = k + 1; } else if cur < best - XUNG { break; }
    }
    let (mut lb, mut l) = (0, 0usize);
    cur = 0;
    for (k, (&a, &b)) in q[..i].iter().rev().zip(t[..j].iter().rev()).enumerate() {
        cur += m[a as usize][b as usize];
        if cur > lb { lb = cur; l = k + 1; } else if cur < lb - XUNG { break; }
    }
    (best + lb, l as u32, r as u32)
}

/// Whether an aligned pair lies on or close to an alignment of `t` with `q`, judged by its diagonal.
fn on_path(t: &Iv, q: &Iv, tp: u32, qp: u32) -> bool {
    let (a, b, d) = (t.s as i64 - q.s as i64, t.e as i64 - q.e as i64, tp as i64 - qp as i64);
    t.s <= tp && tp < t.e && q.s <= qp && qp < q.e && d >= a.min(b) - 30 && d <= a.max(b) + 30
}

struct Search<'a> { g: &'a Genome, lib: &'a Lib, mats: &'a [[Mat; 3]], skip: &'a Mask, floor: i32 }

impl Search<'_> {
    fn mat(&self, h: &Hit) -> &Mat { &self.mats[(h.gc as usize).min(NGC - 1)][h.lev as usize] }

    /// Every alignment worth considering, in genome order. Work is split into tiles of fixed size,
    /// so the outcome does not depend on the number of threads.
    fn run(&self) -> Vec<Hit> {
        let mut tiles = vec![];
        for (o, l) in self.g.offs.iter().zip(&self.g.lens) {
            let mut s = 0;
            while s < *l { let e = s.saturating_add(TILE).min(*l); tiles.push(Iv::new(o + s, o + e)); s = e; }
        }
        let mut v: Vec<Hit> = tiles.par_iter().map_init(|| vec![(0u32, 0u32); 1 << 16], |tab, t| self.tile(*t, tab)).flatten_iter().collect();
        v.par_sort_unstable_by_key(|h| (h.s, h.e, h.ent, h.qs, h.score));
        // elements crossing a tile limit are found from both sides
        let mut keep = vec![true; v.len()];
        for i in 0..v.len() {
            for j in i + 1..v.len() {
                if v[j].s > v[i].s + 32 || !keep[i] { break; }
                let (a, b) = (&v[i], &v[j]);
                if a.ent == b.ent && (a.s as i64 - a.qs as i64 - b.s as i64 + b.qs as i64).abs() < 64 && b.e.min(a.e) - b.s.min(a.e) > (a.e - a.s).max(b.e - b.s) / 10 * 9 {
                    if b.score > a.score { keep[i] = false; } else { keep[j] = false; }
                }
            }
        }
        let mut k = keep.iter();
        v.retain(|_| *k.next().unwrap());
        v
    }

    fn tile(&self, t: Iv, tab: &mut [(u32, u32)]) -> Vec<Hit> {
        tab.fill((0, 0));
        let b = self.g.bounds(t.s);
        // best score so far of any alignment, per bin of the tile and its surroundings
        let base = (t.s.saturating_sub(TILE / 2).max(b.s)) / BIN;
        let mut top = vec![0i32; ((t.e.saturating_add(TILE / 2).min(b.e)) / BIN - base + 1) as usize];
        let mut out = vec![];
        // alignments that may reach into the current block, to recognise their other matches
        let mut done: Vec<(u32, Iv, Iv)> = vec![];
        let mut s = t.s;
        while s < t.e {
            done.retain(|a| a.1.e > s);
            let e = s.saturating_add(BLOCK).min(t.e);
            let gc = gc_bin(self.g.slice(Iv::new(s.saturating_sub(BLOCK / 4).max(b.s), e.saturating_add(BLOCK / 4).min(b.e))));
            let mut h = self.hsps(s, e, gc, tab);
            self.extend(&mut h, gc, b, base, &mut top, &mut done, &mut out);
            s = e;
        }
        out
    }

    /// Ungapped matches of the library with seeds in `s..e`. Works in batches of positions, one step
    /// at a time: each step's memory reads are then independent of each other and overlap, where
    /// following one position through all steps would wait for every cache miss in turn.
    fn hsps(&self, s: u32, e: u32, gc: u8, tab: &mut [(u32, u32)]) -> Vec<Hsp> {
        const BATCH: usize = 256;
        let sc = &self.mats[gc as usize][1].sc;
        let (q, t) = (&self.lib.seq[..], &self.g.codes[..]);
        let mut out = vec![];
        let mut words: Vec<(u32, u64)> = Vec::with_capacity(BATCH);
        let mut lists: Vec<(u32, u32, u32, u32)> = vec![]; // (seed, start, end, other bases)
        let mut pairs: Vec<(u32, u32)> = vec![]; // (library, genome)
        let mut flush = |words: &mut Vec<(u32, u64)>| {
            lists.clear();
            pairs.clear();
            for &(_, w) in words.iter() {
                for (k, sd) in self.lib.seeds.iter().enumerate() {
                    let x = collect(&sd.key, w) as usize;
                    lists.push((k as u32, sd.off[x], sd.off[x + 1], collect(&sd.other, w)));
                }
            }
            let mut touch = 0;
            for &(k, a, z, _) in &lists { if z > a { touch ^= self.lib.seeds[k as usize].pos[a as usize].0; } }
            for (i, &(k, a, z, other)) in lists.iter().enumerate() {
                let p = words[i / self.lib.seeds.len()].0;
                for &(lp, o) in &self.lib.seeds[k as usize].pos[a as usize..z as usize] {
                    if same_bases(o, other) >= OTHERS { pairs.push((lp, p)); }
                }
            }
            for &(lp, _) in &pairs { touch ^= q[lp as usize] as u32; }
            std::hint::black_box(touch);
            for &(lp, p) in &pairs {
                let d = lp.wrapping_sub(p);
                let slot = &mut tab[(d.wrapping_mul(0x9E3779B1) >> 16) as usize];
                if slot.0 == d && p < slot.1 { continue; }
                let (sco, l, r) = ungapped_from(q, t, lp as usize, p as usize, &sc.m);
                *slot = (d, p + r);
                if sco < WEAK { continue; }
                let (a, z, qa) = (p - l, p + r, lp - l);
                let site = &t[a as usize..z as usize];
                // half the tax: a gapped alignment has more to show and is taxed in full
                let score = sco - composition_tax(site, &sc.bg, sc.unit) / 2;
                if score < WEAK { continue; }
                let matches = q[qa as usize..].iter().zip(site).filter(|(x, y)| x == y).count() as u32;
                out.push(Hsp { ent: self.lib.entry_at(lp), s: a, e: z, q: qa, score, matches });
            }
            words.clear();
        };
        for_words(t, s as usize, e as usize, |p, w| {
            let p = p + CARE.0;
            if self.skip.get(p + (CARE.1 - CARE.0) / 2) { return; }
            words.push((p as u32, w));
            if words.len() == BATCH { flush(&mut words); }
        });
        flush(&mut words);
        out
    }

    /// Chain ungapped matches into candidates, then align candidates best first. A candidate that is
    /// nowhere better than alignments already made is dropped, so a locus shared by hundreds of
    /// related models costs a handful of alignments.
    fn extend(&self, h: &mut Vec<Hsp>, gc: u8, b: Iv, base: u32, top: &mut [i32], done: &mut Vec<(u32, Iv, Iv)>, out: &mut Vec<Hit>) {
        h.sort_unstable_by_key(|h| (h.ent, h.s, h.q, h.e));
        h.dedup_by_key(|h| (h.ent, h.s, h.q));
        let mut chain: Vec<(i32, usize)> = vec![]; // (score, last member)
        let mut of = vec![0usize; h.len()];
        let mut first = 0;
        for i in 0..h.len() {
            if i > 0 && h[i].ent != h[i - 1].ent { first = chain.len(); }
            let x = h[i];
            let near = (first..chain.len()).rev().take(16).find(|&c| {
                let y = h[chain[c].1];
                let gap = x.s as i64 - y.e as i64;
                let shift = (x.q as i64 - y.q as i64) - (x.s as i64 - y.s as i64);
                gap < 300 && x.q > y.q && x.e > y.e && shift != 0 && shift.abs() <= 40 + gap.max(0) / 4
            });
            match near {
                Some(c) => { chain[c].0 += x.score; chain[c].1 = i; of[i] = c; }
                None => { of[i] = chain.len(); chain.push((x.score, i)); }
            }
        }
        let mut order: Vec<usize> = (0..h.len()).filter(|&i| chain[of[i]].0 >= STRONG).collect();
        order.sort_unstable_by_key(|&i| (-chain[of[i]].0, of[i], -h[i].score, h[i].s));
        let level = &self.mats[gc as usize][1];
        let mut todo: Vec<(i32, usize, u32)> = vec![];
        for c in order.chunk_by(|&x, &y| of[x] == of[y]) {
            // what this candidate would add to the alignments already made, match by match
            todo.clear();
            for &i in c { let (g, at) = self.gain(&h[i], &level.sc, base, top); if g > 0 { todo.push((g, i, at)); } }
            if todo.iter().map(|x| x.0).sum::<i32>() < GAIN { continue; }
            todo.sort_unstable_by_key(|x| (-x.0, x.1));
            let first = out.len();
            for &(g, i, mid) in &todo {
                let x = &h[i];
                if g < GAIN / 4 { break; }
                if out[first..].iter().any(|a: &Hit| a.s <= mid && mid < a.e) || done.iter().any(|a| a.0 == x.ent && on_path(&a.1, &a.2, mid, x.q + mid - x.s)) { continue; }
                if let Some(a) = self.gapped(x, mid, gc, b) {
                    self.raise(&a, level, base, top);
                    let o = self.lib.ent[a.ent as usize].off;
                    done.push((a.ent, Iv::new(a.s, a.e), Iv::new(o + a.qs, o + a.qe)));
                    out.push(a);
                }
            }
        }
    }

    /// Largest advantage of an ungapped match over the alignments already made, on any stretch of it,
    /// and the middle of that stretch.
    fn gain(&self, x: &Hsp, sc: &Scoring, base: u32, top: &[i32]) -> (i32, u32) {
        let (q, t) = (&self.lib.seq[x.q as usize..], &self.g.codes[..]);
        let (mut cur, mut from, mut gain, mut mid, mut p) = (0, x.s, 0, x.s, x.s);
        while p < x.e {
            let e = ((p / BIN + 1) * BIN).min(x.e);
            let a = (p - x.s) as usize;
            let n = (e - p) as i32;
            let s: i32 = q[a..a + n as usize].iter().zip(&t[p as usize..e as usize]).map(|(&a, &b)| sc.m[a as usize][b as usize]).sum();
            if cur == 0 { from = p; }
            cur = (cur + s - top.get((p / BIN).wrapping_sub(base) as usize).map_or(0, |t| t * n / BIN as i32)).max(0);
            if cur > gain { gain = cur; mid = from + (e - from) / 2; }
            p = e;
        }
        (gain, mid)
    }

    /// Record how well an alignment explains each bin, on the scale used for ungapped matches.
    fn raise(&self, a: &Hit, m: &Mat, base: u32, top: &mut [i32]) {
        let (mut bin, mut sum) = (u32::MAX, 0i32);
        let mut put = |bin: u32, sum: i32| if let Some(t) = top.get_mut(bin.wrapping_sub(base) as usize) { *t = (*t).max(sum); };
        self.per_base(a, m, |j, v| {
            if j / BIN != bin { if bin != u32::MAX { put(bin, sum); } bin = j / BIN; sum = 0; }
            sum += v;
        });
        if bin != u32::MAX { put(bin, sum); }
    }

    /// Score contributed by each target base; insertions in the model are charged to the base before.
    #[inline(always)]
    fn per_base(&self, a: &Hit, m: &Mat, mut f: impl FnMut(u32, i32)) {
        if a.ops.is_empty() { let v = a.raw / (a.e - a.s).max(1) as i32; for j in a.s..a.e { f(j, v); } return; }
        let q = &self.lib.ctx[self.lib.ent[a.ent as usize].off as usize..];
        let (mut i, mut j) = (a.qs as usize, a.s);
        for &x in a.ops.iter() {
            let (op, n) = unpack(x);
            match op {
                Op::M => for _ in 0..n { f(j, m.m[q[i] as usize][self.g.codes[j as usize] as usize]); i += 1; j += 1; },
                Op::I => { f(j.max(a.s + 1) - 1, -(m.sc.go + (n as i32 - 1) * m.sc.ge)); i += n as usize; }
                Op::D => for k in 0..n { f(j, if k == 0 { -m.sc.go } else { -m.sc.ge }); j += 1; },
            }
        }
    }

    /// Gapped alignment through target base `tj` of an ungapped match.
    fn gapped(&self, x: &Hsp, tj: u32, gc: u8, b: Iv) -> Option<Hit> {
        let e = &self.lib.ent[x.ent as usize];
        let q = &self.lib.seq[e.off as usize..(e.off + e.len) as usize];
        let ctx = &self.lib.ctx[e.off as usize..(e.off + e.len) as usize];
        let id = x.matches as f64 / (x.e - x.s) as f64;
        let lev = if id > 0.88 { 0 } else if id > 0.75 { 1 } else { 2 };
        let mats = &self.mats[gc as usize];
        let qi = (x.q + tj - x.s - e.off) as usize;
        let room = |n: usize| (n + n / 4 + 200) as u32;
        let w = Iv::new(tj.saturating_sub(room(qi)).max(b.s), tj.saturating_add(room(q.len() - qi)).min(b.e));
        let a = crate::band::align_at(q, self.g.slice(w), qi, (tj - w.s) as usize, &mats[lev].sc, XDROP);
        if a.score < self.floor { return None; }
        let ops = pack(&a.ops);
        let (qs, s) = (a.qs as u32, w.s + a.ts as u32);
        let r = best_stretch(&ops, ctx, &self.g.codes, qs, s, 0, u32::MAX, [&mats[0], &mats[1], &mats[2]]);
        let lev = (0..3).max_by_key(|&l| (r[l].score, 3 - l)).unwrap();
        let r = r[lev];
        if r.score < self.floor { return None; }
        let ops = pack(&crop(&ops, qs, s, r.from, r.to));
        let q0 = r.from;
        let (r, score) = trim(&ops, ctx, q, &self.g.codes, r, &mats[lev]);
        if score < self.floor { return None; }
        let ops = pack(&crop(&ops, q0.0, q0.1, r.from, r.to)).into_boxed_slice();
        Some(Hit { s: r.from.1, e: r.to.1, ent: x.ent, qs: r.from.0, qe: r.to.0, score, raw: r.score, gc, lev: lev as u8, ops })
    }
}

// ---------------------------------------------------------------------------------------------
// Null model

/// Simulated sequence following the genome's local composition: an order-4 Markov chain per GC class,
/// walking through the GC classes of consecutive windows of real sequence.
pub fn decoy(g: &Genome, skip: &Mask, size: usize, seed: u64) -> Genome {
    const WIN: u32 = 2000;
    const CHUNK: usize = 500; // windows per simulated sequence
    let wins: Vec<Iv> = g.offs.iter().zip(&g.lens).flat_map(|(&o, &l)| {
        // a genome in small pieces has to be measured as well: a short sequence is one window
        let n = if l >= 100 { (l / WIN).max(1) } else { 0 };
        (0..n).map(move |i| Iv::new(o + i * WIN, o + ((i + 1) * WIN).min(l)))
    }).collect();
    let bins: Vec<u8> = wins.par_iter().map(|w| if g.slice(*w).iter().filter(|&&c| c > 3).count() > w.len() as usize / 10 { 255 } else { gc_bin(g.slice(*w)) }).collect();
    let good: Vec<usize> = (0..wins.len()).filter(|&i| bins[i] != 255).collect();
    if good.is_empty() { return Genome::from_seqs(&[]); }
    let count = |r: &[usize]| {
        let mut c = vec![[0u32; 4]; NGC * 256];
        for &i in r {
            let (mut x, mut l) = (0usize, 0);
            for p in wins[i].s..wins[i].e {
                let b = g.codes[p as usize];
                if b > 3 || skip.get(p as usize) { l = 0; continue; }
                if l >= 4 { c[bins[i] as usize * 256 + x][b as usize] += 1; }
                x = (x << 2 | b as usize) & 255; l += 1;
            }
        }
        c
    };
    let c = good.par_chunks(4096).map(count).reduce(|| vec![[0u32; 4]; NGC * 256], |mut a, b| { for (x, y) in a.iter_mut().zip(b) { for k in 0..4 { x[k] = x[k].saturating_add(y[k]); } } a });
    let cum: Vec<[f64; 3]> = c.iter().map(|x| { let n = x.iter().map(|&v| v as f64 + 1.0).sum::<f64>(); let f = |k: usize| (x[k] as f64 + 1.0) / n; [f(0), f(0) + f(1), f(0) + f(1) + f(2)] }).collect();
    let total = size.min(good.iter().map(|&i| wins[i].len() as usize).sum::<usize>().max(4_000_000));
    let seqs: Vec<(String, Vec<u8>)> = (0..total.div_ceil(CHUNK * WIN as usize)).into_par_iter().map(|k| {
        let mut r = Rng(seed.wrapping_mul(1_000_003).wrapping_add(k as u64));
        let from = r.below(good.len());
        let n = CHUNK.min((total - k * CHUNK * WIN as usize).div_ceil(WIN as usize));
        let mut s = Vec::with_capacity(n * WIN as usize);
        let mut x = r.below(256);
        for i in 0..n {
            let b = bins[good[(from + i) % good.len()]] as usize * 256;
            for _ in 0..WIN {
                let (u, t) = (r.f(), &cum[b + x]);
                let c = (u >= t[0]) as usize + (u >= t[1]) as usize + (u >= t[2]) as usize;
                s.push(c as u8);
                x = (x << 2 | c) & 255;
            }
        }
        (format!("decoy{k}"), s)
    }).collect();
    Genome::from_seqs(&seqs)
}

/// Copies granted to every model in advance when its error rate is computed. The library is evidence
/// that the family exists, and a few chance hits per hundred rare families is a negligible number of bases.
const GRACE: f64 = 3.0;

/// Chance behaviour of each model: expected hits per searched base at the score floor, and the
/// exponential slope (per score unit) with which they thin out above it.
struct Null { rate: Vec<f64>, slope: Vec<f64>, floor: i32 }

impl Null {
    fn measure(lib: &Lib, n_models: usize, len: &[f64], hits: &[Hit], bases: f64, floor: i32) -> Null {
        const PRIOR: f64 = 2.0;
        let mut n = vec![0f64; n_models];
        let mut ex = vec![0f64; n_models];
        for h in hits { let m = lib.ent[h.ent as usize].model as usize; n[m] += 1.0; ex[m] += (h.score - floor) as f64 + 0.5; }
        let (tn, tx, tl) = (n.iter().sum::<f64>(), ex.iter().sum::<f64>(), len.iter().sum::<f64>().max(1.0));
        let bases = bases.max(1.0);
        // with few chance hits to measure, lean on Karlin-Altschul theory
        let theory = 0.092f64;
        let slope0 = ((tn + 20.0) / (tx + 20.0 / theory)).clamp(0.05, 0.11);
        let per0 = (tn + 1.0) / (tl * bases + 1.0 / (0.1 * (-theory * floor as f64).exp()));
        let rate = (0..n_models).map(|m| (n[m] + PRIOR) / (bases + PRIOR / (per0 * len[m].max(1.0)))).collect();
        let slope = (0..n_models).map(|m| ((n[m] + 20.0) / (ex[m] + 20.0 / slope0)).clamp(0.03, 0.11)).collect();
        Null { rate, slope, floor }
    }
    /// Score at which `fdr` chance hits of model `m` are expected in `space` bases.
    fn cut(&self, m: usize, space: f64, fdr: f64) -> i32 {
        self.floor + ((self.rate[m] * space / fdr).ln() / self.slope[m]).ceil().max(0.0) as i32
    }
}

/// Minimum score of an isolated copy of each model, before allowing for how common the model is.
pub fn thresholds(g: &Genome, models: &[Model], tandem: &[Array], simple: &[Array], o: &AnnotOpts) -> Vec<i32> {
    let lib = Lib::new(models, g.total() as f64);
    let mats = matrices();
    let (skip, _) = seed_mask(g, tandem, simple, &lib, models, &mats);
    let null = calibrate(g, &lib, models, &skip, &mats, o).0;
    let space = (g.acgt() as f64 - skip.count() as f64).max(1.0);
    (0..models.len()).map(|m| null.cut(m, space, o.fdr * GRACE)).collect()
}

fn calibrate(g: &Genome, lib: &Lib, models: &[Model], skip: &Mask, mats: &[[Mat; 3]], o: &AnnotOpts) -> (Null, Genome, Vec<Hit>) {
    let d = decoy(g, skip, o.decoy, o.seed);
    let hits = Search { g: &d, lib, mats, skip: &Mask::new(d.span()), floor: o.floor }.run();
    let len: Vec<f64> = models.iter().map(|m| m.cons.len() as f64).collect();
    (Null::measure(lib, models.len(), &len, &hits, d.total() as f64, o.floor), d, hits)
}

/// Positions where no search is started: simple repeats, and arrays long enough to be costly.
/// The latter are labelled as a whole from their unit; the labels are returned as alignments. An
/// array whose unit is only partly explained by the library is searched like other sequence.
fn seed_mask(g: &Genome, tandem: &[Array], simple: &[Array], lib: &Lib, models: &[Model], mats: &[[Mat; 3]]) -> (Mask, Vec<Hit>) {
    let mut m = Mask::new(g.span());
    for a in simple { m.set(a.iv); }
    let big: Vec<&Array> = tandem.iter().filter(|a| a.copies >= 5.0 && a.iv.len() >= 1000 && !a.unit.is_empty()).collect();
    let units = Genome::from_seqs(&big.iter().map(|a| (String::new(), a.unit.iter().copied().cycle().take((2 * a.unit.len()).max(200)).collect())).collect::<Vec<_>>());
    let hits = Search { g: &units, lib, mats, skip: &Mask::new(units.span()), floor: 250 }.run();
    // how much of each unit the alignments of one model cover together
    let mut cover: std::collections::HashMap<(usize, u32), (u32, u32)> = Default::default();
    for h in &hits {
        let c = cover.entry((units.seq_of(h.s), lib.ent[h.ent as usize].model)).or_insert((0, 0));
        c.0 += h.e.saturating_sub(h.s.max(c.1));
        c.1 = c.1.max(h.e);
    }
    let mut best: Vec<Option<(bool, i32, usize)>> = vec![None; big.len()];
    for (k, h) in hits.iter().enumerate() {
        let id = lib.ent[h.ent as usize].model;
        let md = &models[id as usize];
        let i = units.seq_of(h.s);
        let sat = md.period.is_some() || md.class.starts_with("Satellite");
        // a satellite that is only a part of a longer unit has no claim to the rest of it; other
        // models must explain most of the unit in one piece
        let whole = if sat { cover[&(i, id)].0 * 2 >= units.lens[i] } else { (h.e - h.s) * 10 >= units.lens[i] * 8 };
        let x = (sat && whole, if whole { h.score } else { 0 }, k);
        if best[i].is_none_or(|b| (x.0, x.1) > (b.0, b.1)) { best[i] = Some(x); }
    }
    let mut out = vec![];
    for (a, b) in big.iter().zip(best) {
        if let Some((_, score, k)) = b {
            if score == 0 { continue; }
            let h = &hits[k];
            let score = (h.score / (h.e - h.s) as i32).max(1).saturating_mul(a.iv.len() as i32);
            // no alignment is kept, so the divergence (in percent) travels in the unused matrix field
            out.push(Hit { s: a.iv.s, e: a.iv.e, ent: h.ent, qs: h.qs, qe: h.qe, score, raw: score, gc: ((1.0 - a.ident) * 100.0).clamp(0.0, 100.0) as u8, lev: 0, ops: Box::new([]) });
        }
        m.set(a.iv);
    }
    (m, out)
}

// ---------------------------------------------------------------------------------------------
// One label per base

/// A stretch of the genome assigned to one alignment.
#[derive(Clone, Debug)]
struct Seg { s: u32, e: u32, ent: u32, qs: u32, qe: u32, score: i32, div: f32, hit: u32 }

const NONE: u32 = u32::MAX;

impl Search<'_> {
    /// Most probable labelling of the bases covered by `ids` (sorted by start). Unlabelled sequence
    /// scores 0, a label its log-odds, and starting a label costs its prior odds `cost`.
    fn label(&self, hits: &[Hit], ids: &[u32], cost: &[i32]) -> Vec<Seg> {
        let mut cuts: Vec<u32> = ids.iter().flat_map(|&i| [hits[i as usize].s, hits[i as usize].e]).collect();
        let mut end = 0;
        for &i in ids { // a grid where alignments compete
            let h = &hits[i as usize];
            let (a, b) = (h.s, h.e.min(end));
            let mut p = (a / BIN + 1) * BIN;
            while p < b { cuts.push(p); p += BIN; }
            end = end.max(h.e);
        }
        cuts.sort_unstable();
        cuts.dedup();
        if cuts.len() < 2 { return vec![]; }
        // cumulative score of each alignment at the cuts it spans
        let mut at = Vec::with_capacity(ids.len() + 1);
        let mut cum: Vec<i32> = vec![];
        for &i in ids {
            let h = &hits[i as usize];
            let c0 = cuts.partition_point(|&c| c < h.s);
            at.push((c0, cum.len()));
            let f = h.score as f64 / h.raw.max(1) as f64;
            let m = self.mat(h);
            let (mut k, mut sum) = (c0, 0i64);
            self.per_base(h, m, |j, v| {
                while cuts[k] <= j && k + 1 < cuts.len() && cuts[k] < h.e { cum.push((sum as f64 * f) as i32); k += 1; }
                sum += v as i64;
            });
            while k < cuts.len() && cuts[k] <= h.e { cum.push((sum as f64 * f) as i32); k += 1; }
        }
        let n = cuts.len() - 1;
        let mut arg = vec![NONE; n];
        let mut entered = vec![false; cum.len()];
        let mut active: Vec<(u32, i64)> = vec![];
        let (mut next, mut best) = (0, 0i64);
        for k in 0..n {
            active.retain(|a| hits[ids[a.0 as usize] as usize].e > cuts[k]);
            while next < ids.len() && at[next].0 == k { active.push((next as u32, i64::MIN / 4)); next += 1; }
            let prev = best;
            for a in &mut active {
                let (c0, o) = at[a.0 as usize];
                let p = o + k - c0;
                let into = prev - cost[ids[a.0 as usize] as usize] as i64;
                if into > a.1 { a.1 = into; entered[p] = true; }
                a.1 += (cum[p + 1] - cum[p]) as i64;
                if a.1 > best { best = a.1; arg[k] = a.0; }
            }
        }
        let mut path: Vec<(u32, u32, u32)> = vec![]; // (hit, start, end), last first
        let mut k = n as i64 - 1;
        while k >= 0 {
            let a = arg[k as usize];
            if a == NONE { k -= 1; continue; }
            let e = cuts[k as usize + 1];
            let (c0, o) = at[a as usize];
            while !entered[o + k as usize - c0] { k -= 1; }
            path.push((ids[a as usize], cuts[k as usize], e));
            k -= 1;
        }
        path.reverse();
        for i in 1..path.len() {
            let ((a, _, ae), (b, bs, _)) = (path[i - 1], path[i]);
            if ae == bs { let p = self.border(&hits[a as usize], &hits[b as usize], ae, path[i - 1].1, path[i].2); path[i - 1].2 = p; path[i].1 = p; }
        }
        path.into_iter().filter_map(|(i, s, e)| self.segment(&hits[i as usize], i, s, e)).collect()
    }

    /// Exact base at which the label should pass from one alignment to the next.
    fn border(&self, a: &Hit, b: &Hit, p: u32, from: u32, to: u32) -> u32 {
        let lo = p.saturating_sub(BIN).max(b.s).max(from + 1);
        let hi = (p + BIN).min(a.e).min(to.saturating_sub(1));
        if lo >= hi || lo > p || hi < p { return p; }
        let mut d = vec![0i32; (hi - lo) as usize];
        let inside = |j: u32| j >= lo && j < hi;
        self.per_base(a, self.mat(a), |j, v| if inside(j) { d[(j - lo) as usize] += v; });
        self.per_base(b, self.mat(b), |j, v| if inside(j) { d[(j - lo) as usize] -= v; });
        let (mut best, mut at, mut s) = (0, lo, 0);
        for (k, v) in d.iter().enumerate() { s += v; if s > best { best = s; at = lo + k as u32 + 1; } }
        at
    }

    fn segment(&self, h: &Hit, id: u32, s: u32, e: u32) -> Option<Seg> {
        if h.ops.is_empty() {
            let score = (h.raw / (h.e - h.s).max(1) as i32) * (e - s) as i32;
            return Some(Seg { s, e, ent: h.ent, qs: h.qs, qe: h.qe, score, div: h.gc as f32 / 100.0, hit: id });
        }
        let en = &self.lib.ent[h.ent as usize];
        let (q, ctx) = (&self.lib.seq[en.off as usize..], &self.lib.ctx[en.off as usize..]);
        let m = self.mat(h);
        let [r] = best_stretch(&h.ops, ctx, &self.g.codes, h.qs, h.s, s, e, [m]);
        if r.score <= 0 { return None; }
        let ops = crop(&h.ops, h.qs, h.s, r.from, r.to);
        let a = Aln { score: 0, qs: r.from.0 as usize, qe: r.to.0 as usize, ts: 0, te: 0, ops };
        let div = a.stats(q, &self.g.codes[r.from.1 as usize..r.to.1 as usize]).kimura() as f32 + 0.0; // no negative zero
        let score = (r.score as f64 * h.score as f64 / h.raw.max(1) as f64) as i32;
        Some(Seg { s: r.from.1, e: r.to.1, ent: h.ent, qs: r.from.0, qe: r.to.0, score, div, hit: id })
    }

    /// Label the whole genome. Alignments that could not pay their own cost are left out.
    fn label_all(&self, hits: &[Hit], cost: &[i32]) -> Vec<Seg> {
        let ids: Vec<u32> = (0..hits.len() as u32).filter(|&i| hits[i as usize].score > cost[i as usize]).collect();
        let mut comps = vec![];
        let (mut st, mut end) = (0, 0);
        for (k, &i) in ids.iter().enumerate() {
            let h = &hits[i as usize];
            if k > st && h.s >= end { comps.push(st..k); st = k; }
            end = end.max(h.e);
        }
        if st < ids.len() { comps.push(st..ids.len()); }
        comps.into_par_iter().flat_map_iter(|c| self.label(hits, &ids[c], cost)).collect()
    }
}

// ---------------------------------------------------------------------------------------------
// Joining pieces of one insertion

/// Offset between the two LTRs of a model and their ranges, in entry coordinates.
fn ltrs(m: &Model, e: &Entry) -> Option<([(u32, u32); 2], u32)> {
    let find = |p: Part| m.parts.iter().find(|x| x.0 == p).map(|x| if e.rev { (e.len.saturating_sub(x.2), e.len.saturating_sub(x.1)) } else { (x.1, x.2) });
    let (mut a, mut b) = (find(Part::Ltr5)?, find(Part::Ltr3)?);
    if a.0 > b.0 { std::mem::swap(&mut a, &mut b); }
    Some(([a, b], b.0 - a.0))
}

/// Link colinear segments of one model whose separation is better explained by a younger insertion or
/// an internal deletion than by a second copy that happens to lie nearby. Returns, for every
/// segment, the next segment of the same insertion. Links never cross.
fn link(v: &mut [Seg], lib: &Lib, models: &[Model], density: &[f64], max_join: u32) -> Vec<u32> {
    let mut gap = vec![0u64; v.len()]; // running total of unlabelled bases
    for i in 1..v.len() { gap[i] = gap[i - 1] + v[i].s.saturating_sub(v[i - 1].e) as u64; }
    let mut cand: Vec<(i64, u32, u32, bool, i32, i32)> = vec![];
    for i in 0..v.len() {
        let e = &lib.ent[v[i].ent as usize];
        let m = &models[e.model as usize];
        if m.period.is_some() { continue; }
        let lt = ltrs(m, e);
        // a piece that lies within an LTR may belong to either end
        const EDGE: u32 = 30;
        let alt = |x: &Seg| -> [i32; 2] {
            let Some((r, d)) = lt else { return [0, 0] };
            let within = |(s, e): (u32, u32), d: i64| x.qs as i64 + d + EDGE as i64 >= s as i64 && x.qe as i64 + d <= (e + EDGE) as i64;
            // the two can differ in length, and what one has beyond the other has no place there
            let fits = |to: (u32, u32), d: i64| (x.qe as i64 + d).min(to.1 as i64) - (x.qs as i64 + d).max(to.0 as i64) > (x.qe - x.qs) as i64 / 2;
            let d = d as i64;
            if within(r[0], 0) { [0, if fits(r[1], d) { d as i32 } else { 0 }] } else if within(r[1], 0) && fits(r[0], -d) { [0, -d as i32] } else { [0, 0] }
        };
        for j in i + 1..v.len().min(i + 200) {
            let (a, b) = (&v[i], &v[j]);
            if b.s > a.e.saturating_add(max_join) { break; }
            if b.ent != a.ent { continue; }
            let dist = b.s.saturating_sub(a.e) as f64;
            let bare = (gap[j] - gap[i]) as f64;
            let near = 1.0 / a.e.saturating_sub(a.s).min(b.e - b.s).max(1) as f64;
            let dd = (a.div - b.div) as f64;
            // divergence varies between parts of one copy, the more so the older it is
            let spread = 0.03 + 0.1 * (a.div + b.div) as f64;
            let base = -(density[e.model as usize] * (dist + 200.0) + 1e-4).ln() - dd * dd / (2.0 * (spread * spread + 0.2 * near)) - if bare > 40.0 { 1.5 + bare / 2000.0 } else { 0.0 };
            for (x, da) in alt(a).into_iter().enumerate() {
                for (y, db) in alt(b).into_iter().enumerate() {
                    if (x > 0 && da == 0) || (y > 0 && db == 0) { continue; }
                    let c = (b.qs as i64 + db as i64 - a.qe as i64 - da as i64) as f64;
                    // each piece must reach further than the one before, whichever strand is read
                    let shift = db as i64 - da as i64;
                    if c < -150.0 || b.qs as i64 + shift <= a.qs as i64 || b.qe as i64 + shift <= a.qe as i64 { continue; }
                    let p = if c < -30.0 { 1.0 - c / 30.0 } else if c > 30.0 { 1.0 + c / 3000.0 } else { 0.0 };
                    if base - p > 1.5 { cand.push((((p - base) * 1000.0) as i64, i as u32, j as u32, x + y > 0, da, db)); }
                }
            }
        }
    }
    cand.sort_unstable();
    let (mut next, mut prev) = (vec![NONE; v.len()], vec![NONE; v.len()]);
    let mut moved = vec![0i32; v.len()]; // how far each linked segment was moved to its other LTR
    for (_, a, b, _, da, db) in cand {
        let (i, j) = (a as usize, b as usize);
        if next[i] != NONE || prev[j] != NONE { continue; }
        // a segment linked on one side has settled in one of the LTRs
        if (prev[i] != NONE && da != moved[i]) || (next[j] != NONE && db != moved[j]) { continue; }
        let inside = |x: u32| x == NONE || (x > a && x < b);
        if (i + 1..j).any(|k| !inside(next[k]) || !inside(prev[k])) { continue; }
        next[i] = b; prev[j] = a;
        for (k, d) in [(i, da), (j, db)] {
            if moved[k] == d { continue; }
            moved[k] = d;
            let len = lib.ent[v[k].ent as usize].len as i64;
            v[k].qs = (v[k].qs as i64 + d as i64).clamp(0, len) as u32;
            v[k].qe = (v[k].qe as i64 + d as i64).clamp(0, len) as u32;
        }
    }
    next
}

/// A local alignment stops short of the true end when one of the last bases differs. Pieces that
/// come this close to an end of their model are taken to reach it.
fn complete(v: &mut [Seg], bounds: Iv, lib: &Lib, models: &[Model]) {
    const SHORT: u32 = 10;
    for i in 0..v.len() {
        let e = &lib.ent[v[i].ent as usize];
        if models[e.model as usize].period.is_some() { continue; }
        let before = if i > 0 { v[i - 1].e } else { bounds.s };
        let after = if i + 1 < v.len() { v[i + 1].s } else { bounds.e };
        let x = &mut v[i];
        if x.qs <= SHORT && x.s >= before + x.qs { x.s -= x.qs; x.qs = 0; }
        let rest = e.len - x.qe;
        if rest <= SHORT && x.e + rest <= after { x.e += rest; x.qe = e.len; }
    }
}

/// Join, number and convert the segments of one sequence. Copy ids start at 0.
fn assemble(mut v: Vec<Seg>, bounds: Iv, lib: &Lib, models: &[Model], density: &[f64], o: &AnnotOpts) -> (Vec<Annot>, u32) {
    complete(&mut v, bounds, lib, models);
    let next = link(&mut v, lib, models, density, o.max_join);
    let mut depth = vec![0i32; v.len() + 1];
    let mut linked = vec![false; v.len()];
    for (i, &n) in next.iter().enumerate() {
        if n == NONE { continue; }
        linked[i] = true; linked[n as usize] = true;
        depth[i + 1] += 1; depth[n as usize] -= 1;
    }
    let mut id = vec![NONE; v.len()];
    let (mut ids, mut nest) = (0, 0);
    let mut out: Vec<Annot> = vec![];
    let mut last = usize::MAX;
    for i in 0..v.len() {
        nest += depth[i];
        let x = &v[i];
        if x.e - x.s < o.min_len && !linked[i] { continue; }
        let e = &lib.ent[x.ent as usize];
        let m = &models[e.model as usize];
        let (ms, me) = if e.rev { (e.len - x.qe, e.len - x.qs) } else { (x.qs, x.qe) };
        // units were repeated for searching; a piece across a junction touches both ends of the unit
        let (ms, me) = if m.period.is_some() { let n = m.cons.len() as u32; if ms % n + (me - ms) > n { (0, n) } else { (ms % n, ms % n + (me - ms)) } } else { (ms, me) };
        let same = out.last().is_some_and(|l: &Annot| {
            let gap = x.s.saturating_sub(l.iv.e);
            l.model == e.model && l.rev == e.rev && match m.period { Some(p) => gap <= 50.max(p / 2), None => last != usize::MAX && next[last] == i as u32 && gap <= 50 }
        });
        if id[i] == NONE { if same { id[i] = out[out.len() - 1].copy; } else { id[i] = ids; ids += 1; } }
        if next[i] != NONE { id[next[i] as usize] = id[i]; }
        last = i;
        if same {
            let l = out.last_mut().unwrap();
            let (a, b) = (l.iv.len() as f32, (x.e - x.s) as f32);
            l.div = (l.div * a + x.div * b) / (a + b);
            l.iv.e = x.e; l.ms = l.ms.min(ms); l.me = l.me.max(me);
            l.score = l.score.saturating_add(x.score);
        } else {
            out.push(Annot { iv: Iv::new(x.s, x.e), rev: e.rev, model: e.model, ms, me, score: x.score, div: x.div, copy: id[i], nest: nest.clamp(0, 255) as u8 });
        }
    }
    (out, ids)
}

// ---------------------------------------------------------------------------------------------

/// Annotate the genome with a library. `tandem` and `simple` are the arrays found earlier: searches
/// do not start inside simple repeats or long arrays; the latter are labelled as a whole.
pub fn annotate(g: &Genome, models: &[Model], tandem: &[Array], simple: &[Array], o: &AnnotOpts, log: &dyn Fn(String)) -> Vec<Annot> {
    let lib = Lib::new(models, g.total() as f64);
    if lib.seeds.iter().all(|s| s.pos.is_empty()) || g.total() == 0 { return vec![]; }
    let mats = matrices();
    let (skip, arrays) = seed_mask(g, tandem, simple, &lib, models, &mats);
    let (null, d, dhits) = calibrate(g, &lib, models, &skip, &mats, o);
    let space = (g.acgt() as f64 - skip.count() as f64).max(1.0);
    log(format!("annotate: {} chance alignments of the library in {:.1} Mb of simulated sequence", dhits.len(), d.total() as f64 / 1e6));

    let s = Search { g, lib: &lib, mats: &mats, skip: &skip, floor: o.floor };
    let mut hits = s.run();
    hits.extend(arrays);
    hits.par_sort_by_key(|h| (h.s, h.e, h.ent, h.qs));
    log(format!("annotate: {} candidate alignments", hits.len()));

    // first pass: every model needs the evidence of a singleton
    let model = |h: &Hit| lib.ent[h.ent as usize].model as usize;
    let cut: Vec<i32> = (0..models.len()).map(|m| null.cut(m, space, o.fdr * GRACE)).collect();
    let mut cost: Vec<i32> = hits.iter().map(|h| cut[model(h)]).collect();
    let segs = s.label_all(&hits, &cost);
    let mut count = vec![0f64; models.len()];
    for x in &segs { count[lib.ent[x.ent as usize].model as usize] += 1.0; }

    // second pass: common families need less, and so do pieces that continue an accepted copy
    let cut: Vec<i32> = (0..models.len()).map(|m| null.cut(m, space, o.fdr * (count[m] + GRACE))).collect();
    for (c, h) in cost.iter_mut().zip(&hits) { *c = cut[model(h)]; }
    support(&mut cost, &hits, &segs, &lib, models, &null, o);
    let segs = s.label_all(&hits, &cost);

    let ds = Search { g: &d, lib: &lib, mats: &mats, skip: &skip, floor: o.floor };
    let dcost: Vec<i32> = dhits.iter().map(|h| cut[model(h)]).collect();
    let wrong: u64 = ds.label_all(&dhits, &dcost).iter().map(|x| (x.e - x.s) as u64).sum();
    log(format!("annotate: {:.4}% of simulated sequence is labelled at the final thresholds (median {})", 100.0 * wrong as f64 / d.total().max(1) as f64, { let mut c = cut.clone(); c.sort_unstable(); c[c.len() / 2] }));

    let mut density = vec![0f64; models.len()];
    for x in &segs { density[lib.ent[x.ent as usize].model as usize] += 1.0 / space; }
    let mut per: Vec<Vec<Seg>> = vec![vec![]; g.names.len()];
    for x in segs { per[g.seq_of(x.s)].push(x); }
    let parts: Vec<(Vec<Annot>, u32)> = per.into_par_iter().enumerate().map(|(i, v)| assemble(v, Iv::new(g.offs[i], g.offs[i] + g.lens[i]), &lib, models, &density, o)).collect();
    let mut out = vec![];
    let mut base = 0;
    for (v, n) in parts { out.extend(v.into_iter().map(|mut a| { a.copy += base; a })); base += n; }
    log(format!("annotate: {} pieces of {} copies, {:.2} Mb", out.len(), base, out.iter().map(|a| a.iv.len() as f64).sum::<f64>() / 1e6));
    out
}

/// Lower the cost of alignments that continue an accepted segment of the same model colinearly: the
/// space searched for them is the neighbourhood, not the genome.
fn support(cost: &mut [i32], hits: &[Hit], segs: &[Seg], lib: &Lib, models: &[Model], null: &Null, o: &AnnotOpts) {
    const NEAR: u32 = 30_000;
    let mut by: Vec<u32> = (0..hits.len() as u32).collect();
    by.par_sort_unstable_by_key(|&i| (hits[i as usize].ent, i));
    let mut rank = vec![0u32; hits.len()];
    for (r, &i) in by.iter().enumerate() { rank[i as usize] = r as u32; }
    let cut: Vec<i32> = (0..models.len()).map(|m| null.cut(m, NEAR as f64, o.fdr)).collect();
    for x in segs {
        let m = lib.ent[x.ent as usize].model as usize;
        if models[m].period.is_some() { continue; }
        let r = rank[x.hit as usize] as usize;
        let mut lower = |i: u32| { let c = &mut cost[i as usize]; *c = (*c).min(cut[m]); };
        for &i in by[r + 1..].iter().take(64) {
            let h = &hits[i as usize];
            if h.ent != x.ent || h.s > x.e.saturating_add(NEAR) { break; }
            if h.s + 30 >= x.e && h.qs + 30 >= x.qe { lower(i); }
        }
        for &i in by[..r].iter().rev().take(64) {
            let h = &hits[i as usize];
            if h.ent != x.ent || h.e.saturating_add(NEAR) < x.s { break; }
            if h.e <= x.s + 30 && h.qe <= x.qs + 30 { lower(i); }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn model(id: &str, cons: Vec<u8>, class: &str) -> Model {
        let period = class.starts_with("Satellite").then_some(cons.len() as u32);
        Model { id: id.into(), class: class.into(), cons, parts: vec![], domains: vec![], ev: Default::default(), period }
    }
    fn opts() -> AnnotOpts { AnnotOpts { decoy: 500_000, ..Default::default() } }
    fn run(g: &Genome, m: &[Model]) -> Vec<Annot> { annotate(g, m, &[], &[], &opts(), &|_| ()) }

    /// Background with copies at regular distances; returns the truth as (start, end, model, rev).
    fn planted(r: &mut Rng, m: &[Model], n: usize, sub: f64) -> (Vec<u8>, Vec<(u32, u32, u32, bool)>) {
        let (mut s, mut t) = (r.seq(3000), vec![]);
        for i in 0..n {
            let k = i % m.len();
            let c = r.mutate(&m[k].cons, sub, 0.02);
            let rev = i % 3 == 0;
            t.push((s.len() as u32, (s.len() + c.len()) as u32, k as u32, rev));
            s.extend(if rev { revcomp(&c) } else { c });
            s.extend(r.seq(3000));
        }
        (s, t)
    }

    #[test]
    fn planted_copies_are_found_and_placed() {
        let mut r = Rng(1);
        let m = vec![model("a", r.seq(900), "DNA/hAT"), model("b", r.seq(250), "SINE/tRNA"), model("c", r.seq(3000), "LINE/L1")];
        let (s, t) = planted(&mut r, &m, 30, 0.18);
        let g = Genome::from_seqs(&[("x".into(), s)]);
        let v = run(&g, &m);
        assert_eq!(v.len(), t.len());
        for (a, t) in v.iter().zip(&t) {
            assert_eq!((a.model, a.rev, a.nest), (t.2, t.3, 0));
            let o = g.offs[0];
            assert!(a.iv.s.abs_diff(o + t.0) <= 45 && a.iv.e.abs_diff(o + t.1) <= 45, "{a:?} {t:?}");
            assert!(a.ms <= 45 && a.me as usize + 45 >= m[a.model as usize].cons.len());
            assert!((a.div - 0.21).abs() < 0.09, "{}", a.div);
        }
    }

    #[test]
    fn nested_insertion_splits_and_joins() {
        let mut r = Rng(2);
        let m = vec![model("host", r.seq(2000), "LTR/Gypsy"), model("guest", r.seq(1500), "LTR/Copia")];
        let (h, y) = (r.mutate(&m[0].cons, 0.12, 0.02), revcomp(&r.mutate(&m[1].cons, 0.03, 0.0)));
        let s = [r.seq(20_000), h[..900].to_vec(), y, h[895..].to_vec(), r.seq(20_000)].concat();
        let v = run(&Genome::from_seqs(&[("x".into(), s)]), &m);
        assert_eq!(v.iter().map(|a| (a.model, a.nest, a.rev)).collect::<Vec<_>>(), [(0, 0, false), (1, 1, true), (0, 0, false)]);
        assert_eq!(v[0].copy, v[2].copy);
        assert_ne!(v[0].copy, v[1].copy);
    }

    #[test]
    fn half_an_ltr_joins_either_end() {
        let mut r = Rng(8);
        let (ltr, inner) = (r.seq(600), r.seq(1500));
        let mut host = model("host", [ltr.clone(), inner, ltr].concat(), "LTR/Gypsy");
        host.parts = vec![(Part::Ltr5, 0, 600), (Part::Internal, 600, 2100), (Part::Ltr3, 2100, 2700)];
        let m = vec![host, model("guest", r.seq(1500), "DNA/hAT")];
        let h = &m[0].cons;
        let s = [r.seq(20_000), h[..2400].to_vec(), m[1].cons.clone(), h[2400..].to_vec(), r.seq(9000)].concat();
        for s in [s.clone(), revcomp(&s)] {
            let mut v = run(&Genome::from_seqs(&[("x".into(), s)]), &m);
            assert_eq!(v.iter().map(|a| (a.model, a.nest)).collect::<Vec<_>>(), [(0, 0), (1, 1), (0, 0)]);
            assert_eq!(v[0].copy, v[2].copy);
            v.sort_by_key(|a| a.ms);
            assert!(v[2].ms.abs_diff(2400) < 15 && v[2].me == 2700, "{v:?}");
        }
    }

    #[test]
    fn an_ltr_fragment_settles_in_one_place() {
        let mut m = model("x", Rng(9).seq(2700), "LTR/Gypsy");
        m.parts = vec![(Part::Ltr5, 0, 600), (Part::Internal, 600, 2100), (Part::Ltr3, 2100, 2700)];
        let m = [m];
        let lib = Lib::new(&m, 1e6);
        let seg = |s: u32, qs: u32, qe: u32| Seg { s, e: s + qe - qs, ent: 0, qs, qe, score: 1000, div: 0.1, hit: 0 };
        // the middle piece may end the first copy or start the second, not both
        let mut v = vec![seg(1000, 1900, 2050), seg(1200, 2200, 2400), seg(1600, 700, 1000)];
        let next = link(&mut v, &lib, &m, &[1e-6], 100_000);
        assert_eq!(next.iter().filter(|&&n| n != NONE).count(), 1);
        assert!(v[1].qs == if next[0] == NONE { 100 } else { 2200 });
    }

    #[test]
    fn what_one_ltr_has_beyond_the_other_stays() {
        let mut m = model("x", Rng(10).seq(5500), "LTR/Gypsy");
        // the last 1,200 bases of the first LTR have no counterpart
        m.parts = vec![(Part::Ltr5, 0, 2350), (Part::Internal, 2350, 4350), (Part::Ltr3, 4350, 5500)];
        let m = [m];
        let lib = Lib::new(&m, 1e6);
        let seg = |s: u32, qs: u32, qe: u32| Seg { s, e: s + qe - qs, ent: 0, qs, qe, score: 1000, div: 0.1, hit: 0 };
        for (qs, qe) in [(1250, 2300), (1140, 1160), (100, 900)] {
            let mut v = vec![seg(1000, 3000, 4340), seg(2400, qs, qe)];
            let next = link(&mut v, &lib, &m, &[1e-6], 100_000);
            let moved = v[1].qs != qs;
            assert_eq!((v[1].qe - v[1].qs, moved, next[0] != NONE), (qe - qs, qs == 100, qs == 100), "{:?}", (v[1].qs, v[1].qe));
        }
    }

    #[test]
    fn a_repeated_part_is_another_copy() {
        let m = [model("x", Rng(9).seq(2000), "LINE/L1")];
        let lib = Lib::new(&m, 1e6);
        let seg = |s: u32, qs: u32, qe: u32| Seg { s, e: s + qe - qs, ent: 0, qs, qe, score: 1000, div: 0.1, hit: 0 };
        for (qs, qe, joined) in [(900, 980, false), (600, 700, false), (1010, 1100, true)] {
            let mut v = vec![seg(1000, 600, 1000), seg(1500, qs, qe)];
            assert_eq!(link(&mut v, &lib, &m, &[1e-6], 100_000)[0] == 1, joined, "{qs}-{qe}");
        }
    }

    #[test]
    fn random_sequence_stays_unlabelled() {
        let mut r = Rng(3);
        let m: Vec<Model> = (0..20).map(|i| model(&i.to_string(), r.seq(2000), "Unknown")).collect();
        let g = Genome::from_seqs(&[("x".into(), r.seq(1_000_000))]);
        let n: u32 = run(&g, &m).iter().map(|a| a.iv.len()).sum();
        assert!(n < 500, "{n}");
        let t = thresholds(&g, &m, &[], &[], &opts());
        assert!(t.iter().all(|&t| (220..400).contains(&t)), "{t:?}");
    }

    #[test]
    fn a_satellite_does_not_claim_a_longer_unit() {
        let mut r = Rng(12);
        let m = vec![model("sat", r.seq(170), "Satellite")];
        let (inner, flank) = (r.seq(1300), r.seq(5000));
        let unit = [inner, m[0].cons.clone()].concat();
        let s = [flank.clone(), unit.repeat(10), flank].concat();
        let g = Genome::from_seqs(&[("x".into(), s)]);
        let a = Array { iv: Iv::new(g.offs[0] + 5000, g.offs[0] + 19_700), period: 1470, unit, copies: 10.0, ident: 1.0, score: 1000, coding: false };
        let n: u32 = annotate(&g, &m, &[a], &[], &opts(), &|_| ()).iter().map(|a| a.iv.len()).sum();
        assert!(n.abs_diff(1700) < 200, "{n}");
    }

    #[test]
    fn small_contigs_are_simulated_too() {
        let mut r = Rng(7);
        let at: Vec<(String, Vec<u8>)> = (0..400).map(|i| (i.to_string(), r.seq(1500).into_iter().map(|c| if c == 1 { 0 } else { c }).collect())).collect();
        let g = Genome::from_seqs(&at);
        let d = decoy(&g, &Mask::new(g.span()), 1_000_000, 1);
        assert!(d.total() == 1_000_000 && (d.gc() - g.gc()).abs() < 0.02, "{} {}", d.total(), d.gc());
    }

    #[test]
    fn arrays_are_labelled_whole() {
        let mut r = Rng(4);
        let m = vec![model("te", r.seq(1000), "DNA/hAT"), model("sat", r.seq(170), "Satellite")];
        let mut s = r.seq(5000);
        let from = s.len() as u32;
        for _ in 0..60 { s.extend(r.mutate(&m[1].cons, 0.08, 0.0)); }
        let to = s.len() as u32;
        s.extend(r.seq(5000));
        let g = Genome::from_seqs(&[("x".into(), s)]);
        let iv = Iv::new(g.offs[0] + from, g.offs[0] + to);
        let mut unit = m[1].cons.clone();
        unit.rotate_left(60);
        let a = Array { iv, period: 170, unit, copies: 60.0, ident: 0.92, score: 1000, coding: false };
        for arrays in [vec![a], vec![]] { // given, or found by the search itself
            let v = annotate(&g, &m, &arrays, &[], &opts(), &|_| ());
            assert_eq!(v.len(), 1, "{v:?}");
            assert!(v[0].model == 1 && v[0].iv.s.abs_diff(iv.s) < 30 && v[0].iv.e.abs_diff(iv.e) < 30);
        }
    }

    #[test]
    fn odd_input_and_threads() {
        let mut r = Rng(5);
        let m = vec![model("a", r.seq(700), "DNA/hAT"), model("empty", vec![], "Unknown"), model("n", vec![4; 300], "Unknown"), model("tiny", r.seq(8), "Satellite")];
        for g in [vec![], vec![("e".into(), vec![])], vec![("n".into(), vec![4; 5000])], vec![("s".into(), m[0].cons[..50].to_vec()), ("t".into(), r.seq(7))]] {
            run(&Genome::from_seqs(&g), &m);
        }
        assert!(run(&Genome::from_seqs(&[("x".into(), r.seq(5000))]), &[]).is_empty());
        let (mut s, _) = planted(&mut r, &m[..1], 100, 0.2);
        s.extend(m[0].cons.repeat(3));
        let g = Genome::from_seqs(&[("x".into(), s)]);
        let on = |n: usize| rayon::ThreadPoolBuilder::new().num_threads(n).build().unwrap().install(|| format!("{:?}", run(&g, &m)));
        assert_eq!(on(1), on(5));
    }

    #[test]
    fn trimming_removes_biased_tails() {
        let mut r = Rng(6);
        let mats = matrices();
        let (q, mut t) = (r.seq(600), vec![]);
        t.extend(r.mutate(&q[..300], 0.1, 0.0));
        t.extend(r.seq(300));
        let b = Best { score: 0, from: (0, 0), to: (600, 600) };
        let (x, s) = trim(&pack(&[(Op::M, 600)]), &q, &q, &t, b, &mats[6][1]);
        assert!(x.from.0 <= 5 && x.to.0.abs_diff(300) < 12 && s > 1500, "{:?}", x.to);
    }

    /// What must hold for any annotation, whatever the input.
    fn check(g: &Genome, m: &[Model], v: &[Annot]) -> Result<(), String> {
        for w in v.windows(2) { if w[1].iv.s < w[0].iv.e { return Err(format!("overlap {w:?}")); } }
        let mut by: std::collections::BTreeMap<u32, Vec<usize>> = Default::default();
        for (i, a) in v.iter().enumerate() {
            let b = g.bounds(a.iv.s);
            if a.iv.is_empty() || a.iv.s < b.s || a.iv.e > b.e { return Err(format!("outside its sequence {a:?} {b:?}")); }
            if a.ms >= a.me || a.me as usize > m[a.model as usize].cons.len() { return Err(format!("model range {a:?} of {}", m[a.model as usize].cons.len())); }
            by.entry(a.copy).or_default().push(i);
        }
        let mut depth = vec![0; v.len()];
        for ids in by.values() {
            for w in ids.windows(2) {
                let (a, b) = (&v[w[0]], &v[w[1]]);
                if (a.model, a.rev, g.seq_of(a.iv.s)) != (b.model, b.rev, g.seq_of(b.iv.s)) { return Err(format!("mixed copy {a:?} {b:?}")); }
                let (x, y) = if a.rev { (b, a) } else { (a, b) };
                if m[a.model as usize].period.is_none() && (y.ms < x.ms || y.me < x.me || y.ms + 170 < x.me) { return Err(format!("not colinear {a:?} {b:?}")); }
                for d in &mut depth[w[0] + 1..w[1]] { *d += 1; }
            }
        }
        for (a, d) in v.iter().zip(depth) { if a.nest as i32 != d { return Err(format!("nest {a:?} is {d}")); } }
        Ok(())
    }

    /// Random libraries (with relatives, fragments, LTRs, satellites) and genomes (nesting, gaps, tiny contigs).
    fn jumble(seed: u64) -> (Genome, Vec<Model>) {
        let mut r = Rng(seed);
        let mut m = vec![];
        for i in 0..3 {
            let ltr = { let n = 100 + r.below(500); r.seq(n) };
            let inner = { let n = 300 + r.below(1500); r.seq(n) };
            let (l, k) = (ltr.len() as u32, inner.len() as u32);
            // in some, one LTR has lost its end
            let short = if i % 2 == 1 { l } else { l / 2 };
            let mut x = model(&format!("ltr{i}"), [&ltr[..], &inner, &ltr[..short as usize]].concat(), "LTR/Gypsy");
            x.parts = vec![(Part::Ltr5, 0, l), (Part::Internal, l, l + k), (Part::Ltr3, l + k, l + k + short)];
            m.push(x);
        }
        for i in 0..4 { let n = 60 + r.below(1500); m.push(model(&format!("d{i}"), r.seq(n), "DNA/hAT")); }
        for i in 0..2 { let n = 20 + r.below(300); m.push(model(&format!("s{i}"), r.seq(n), "Satellite")); }
        let (c, a) = (r.mutate(&m[0].cons, 0.1, 0.02), r.mutate(&revcomp(&m[4].cons), 0.05, 0.0));
        m.push(model("cousin", c, "LTR/Gypsy"));
        m.push(model("anti", a, "Unknown"));
        let piece = |r: &mut Rng| -> Vec<u8> {
            let x = &m[r.below(m.len())];
            let (sub, ind) = (r.f() * 0.25, r.f() * 0.04);
            let whole = if x.period.is_some() { x.cons.repeat(2 + r.below(30)) } else { x.cons.clone() };
            let mut c = r.mutate(&whole, sub, ind);
            if r.below(2) == 0 { let s = r.below(c.len() / 2 + 1); c.drain(..s); }
            if r.below(3) == 0 { let n = c.len() / 2 + r.below(c.len() / 2 + 1); c.truncate(n); }
            if r.below(2) == 0 { revcomp(&c) } else { c }
        };
        let mut seqs = vec![];
        for k in 0..12 {
            let n = [30, 200, 5000, 20_000][r.below(4)];
            let mut s = r.seq(n);
            for _ in 0..n / 700 + 1 {
                let c = if r.below(12) == 0 { vec![N; r.below(300)] } else { piece(&mut r) };
                let at = r.below(s.len() + 1);
                s.splice(at..at, c);
            }
            seqs.push((format!("c{k}"), s));
        }
        (Genome::from_seqs(&seqs), m)
    }

    #[test]
    fn output_is_always_consistent() {
        let n: u64 = std::env::var("FUZZ").ok().and_then(|x| x.parse().ok()).unwrap_or(4);
        let bad: Vec<String> = (0..n).into_par_iter().filter_map(|i| {
            let (g, m) = jumble(100 + i);
            let sc = Scoring::new(0.18, 0.5);
            let o = AnnotOpts { decoy: 1000, ..Default::default() };
            let ssr = crate::tandem::simple(&g, &Default::default());
            let mut sm = Mask::new(g.span());
            for a in &ssr { sm.set(a.iv); }
            let arr = if i % 2 == 0 { crate::tandem::arrays(&g, &sc, &sm, &Default::default()) } else { vec![] };
            check(&g, &m, &annotate(&g, &m, &arr, &ssr, &o, &|_| ())).err().map(|e| format!("{i}: {e}"))
        }).collect();
        assert!(bad.is_empty(), "{} of {n}\n{}", bad.len(), bad[..bad.len().min(30)].join("\n"));
    }
}
