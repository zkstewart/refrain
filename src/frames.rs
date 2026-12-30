//! Tandem arrays, simple repeats and low-complexity sequence that belong to host genes. Exons hold all
//! three, and masking them hides the gene. A reading frame that follows the codon use of this genome
//! tells them apart: inside the array, or running through it from one side to the other.

use crate::align::*;
use crate::codon::*;
use crate::family::with_buf;
use crate::genes::{bits, PROTEIN};
use crate::seq::*;
use crate::tandem::{self, Array};
use crate::types::*;
use rayon::prelude::*;
use std::collections::BTreeMap;
use std::collections::HashSet;

/// Sequence read on either side of an array.
const REACH: u32 = 600;
/// Bases beside an array that show whether it lies within a transposon.
const BESIDE: u32 = 100;
/// Middle part of an array in which its copies are compared.
const PART: u32 = 20_000;
/// Chance (as -ln) at which a satellite may be taken for a protein: 1 in 500, which is the share of
/// satellites that the annotation can afford to lose.
pub const RARE: f32 = 6.2;
/// The same for single arrays, 1 in 10: to hide a gene is worse than to show a few bases of a satellite.
pub const ODD: f32 = 2.3;
/// Stop codons that genes gain, as a share of what chance brings: some of their relatives are dead.
const DEAD: f64 = 0.2;

/// The reading of frames in one genome: its codon use, and how sequence that is not coding scores by it.
pub struct Reader {
    m: Codons,
    sc: Scoring,
    /// units, by the best stretch in them
    units: Null,
    /// frames that run through an array, by the bases of it that count
    across: Null,
    /// the same by what follows on both sides alone
    beyond: Null,
    /// units, by whether a frame is open all through: length, -ln of the chance
    open: Vec<(f32, f32)>,
}

/// Scores of sequence that is not coding: length, score that 5 % reach, mean excess of those.
struct Null(Vec<(f32, f32, f32)>);

/// Place of `p` among sorted lengths, on a logarithmic scale: index of the next one, and share of it.
fn place(v: impl Iterator<Item = f32>, p: usize) -> (usize, f32) {
    let v: Vec<f32> = v.map(f32::ln).collect();
    let i = v.partition_point(|&x| x < (p as f32).ln()).clamp(1, v.len() - 1);
    (i, (((p as f32).ln() - v[i - 1]) / (v[i] - v[i - 1])).clamp(0.0, 1.0))
}

impl Null {
    fn new(v: impl Iterator<Item = (usize, Vec<f32>)>) -> Null {
        Null(v.map(|(p, mut v)| {
            v.sort_unstable_by(|a, b| b.total_cmp(a));
            let (top, q) = (&v[..v.len() / 20], v[v.len() / 20]);
            (p as f32, q, (top.iter().map(|x| x - q).sum::<f32>() / top.len() as f32).max(0.1))
        }).collect())
    }

    /// Chance (as -ln) that `p` bases which are not coding score this high.
    fn chance(&self, p: usize, score: f32) -> f32 {
        if let [(_, q, excess)] = self.0[..] { return (20f32.ln() + (score - q) / excess).max(0.0); }
        let (i, t) = place(self.0.iter().map(|x| x.0), p);
        let (a, b) = (self.0[i - 1], self.0[i]);
        let (q, excess) = (a.1 + t * (b.1 - a.1), a.2 + t * (b.2 - a.2));
        (20f32.ln() + (score - q) / excess - (p as f32 / self.0[self.0.len() - 1].0).max(1.0).ln()).max(0.0)
    }
}

/// Best stretch of at most one round of a unit. A pair of codons counts once in it, because units that
/// are repeats themselves have only one chance, too.
fn round(m: &Codons, unit: &[u8]) -> f32 {
    let (p, far) = (unit.len(), unit.len() / 3);
    let mut best = 0f32;
    for u in [unit.to_vec(), revcomp(unit)] { for f in 0..3 {
        let x: Vec<u8> = u.iter().cycle().skip(f).take(2 * p + 3 - f).copied().collect();
        let v: Vec<(usize, f32)> = (3..x.len().saturating_sub(2)).step_by(3).map(|i| (pack(&x[i - 3..i + 3]), m.pair(&x[i - 3..i + 3]))).collect();
        let mut last = vec![0; 4097];
        // one more than where the pair was before
        let before: Vec<usize> = v.iter().enumerate().map(|(i, c)| std::mem::replace(&mut last[c.0], i + 1)).collect();
        for s in (0..v.len().min(far + 1)).filter(|&s| v[s].1 > 0.0) {
            let mut run = 0f32;
            for i in s..(s + far).min(v.len()) {
                if before[i] <= s { run += v[i].1; }
                if run <= 0.0 { break; }
                best = best.max(run);
            }
        }
    } }
    best
}

/// Bases as a number; all codon pairs with ambiguous bases share one.
fn pack(w: &[u8]) -> usize { if w.iter().any(|&b| b > 3) { 1 << (2 * w.len()) } else { w.iter().fold(0, |h, &b| h << 2 | b as usize) } }

/// Of each base of an array the one a copy before, if they align.
fn before(x: &[u8], period: usize, sc: &Scoring) -> Vec<Option<usize>> {
    let mut o = vec![None; x.len()];
    let (q, t) = (&x[..x.len() - period], &x[period..]);
    let a = with_buf(|b| { b.drift = ((period / 2).max(1), (period / 2).max(1)); let a = align_at(q, t, q.len() / 2, q.len() / 2, sc, b, true); b.drift = FREE; a });
    let (mut i, mut j) = (a.qs, a.ts);
    for &(op, n) in &a.ops {
        let n = n as usize;
        if op == Op::M { for k in 0..n { o[period + j + k] = Some(i + k); } }
        if op != Op::D { i += n; }
        if op != Op::I { j += n; }
    }
    o
}

/// Base `k` of a codon packed into a number, and the codon on the other strand.
fn at(c: usize, k: usize) -> usize { c >> (2 * k) & 3 }
fn turn(c: usize) -> usize { 63 - (at(c, 0) << 4 | at(c, 1) << 2 | at(c, 2)) }
fn halts(c: usize) -> bool { matches!(c, 48 | 50 | 56) }
/// Amino acid of a packed codon.
fn amino(c: usize) -> u8 { b"KNKNTTTTRSRSIIMIQHQHPPPPRRRRLLLLEDEDAAAAGGGGVVVV*Y*YSSSS*CWCLFLF"[c] }

/// Codons that differ from the copy before in arrays of one unit: frame (0-2 on this strand, 3-5 on the
/// other), codon before, codon now, and whether it is old: the same bases changed into each other, in either
/// direction, beside the same six bases on one side. A change that one copy alone has shows again, backwards,
/// in the next, and columns that change often do so in every array. Each array has its own. What was seen before in the same column of
/// the unit, or in the same surroundings in another array, is an old change that was copied.
struct Changes { v: Vec<Vec<(usize, usize, usize, bool)>>, from: [f64; 4], to: [[f64; 4]; 4] }

impl Changes {
    fn new(g: &Genome, arrays: &[&Array], sc: &Scoring) -> Changes {
        let mut o = Changes { v: vec![], from: [0.0; 4], to: [[0.0; 4]; 4] };
        let (mut known, mut near) = (HashSet::new(), HashSet::new());
        for a in arrays {
            let cut = a.iv.len().saturating_sub(PART);
            let x = g.slice(Iv::new(a.iv.s + cut / 2, a.iv.e - (cut - cut / 2)));
            let mut v = vec![];
            if a.unit.len() >= 3 && x.len() >= 2 * a.unit.len() {
                let old = before(x, a.unit.len(), sc);
                let mut col: Vec<usize> = (0..x.len()).collect();
                for i in 0..x.len() { if let Some(j) = old[i] { col[i] = col[j]; } }
                let mut seen = HashSet::new();
                for i in 6..x.len().saturating_sub(8) {
                    let Some(j) = old[i] else { continue };
                    if x[j] < 4 { o.from[x[j] as usize] += 1.0; }
                    let (c, n, w) = (pack(&x[j..j + 3]), pack(&x[i..i + 3]), pack(&x[i - 6..i + 9]));
                    if c == n || c > 63 || w >> 30 > 0 || (i - j) % 3 != 0 || (1..3).any(|k| old[i + k] != Some(j + k)) { continue; }
                    if !seen.insert((col[i], n)) || !known.insert(w.min(pack(&revcomp(&x[i - 6..i + 9])))) { continue; }
                    for k in 0..3 { if at(c, k) != at(n, k) { o.to[at(c, k)][at(n, k)] += 1.0; } }
                    // place in the codon, the two bases, six bases on one side: as read on this strand and on the other
                    let mut old = false;
                    let (l, r) = (&x[i - 6..i], &x[i + 3..i + 9]);
                    for k in (0..3).filter(|&k| at(c, k) != at(n, k)) {
                        let (a, b) = (at(c, k).min(at(n, k)), at(c, k).max(at(n, k)));
                        for (side, s) in [(false, l), (true, r)] {
                            old |= !near.insert((side, k, a, b, pack(s)));
                            near.insert((!side, 2 - k, 3 - b, 3 - a, pack(&revcomp(s))));
                        }
                    }
                    v.push((i % 3, c, n, old));
                    v.push((3 + i % 3, turn(c), turn(n), old));
                }
            }
            o.v.push(v);
        }
        o
    }

    /// Mean of a property of codons over those that a codon may become when it changes in as many bases as
    /// it did, given how often each base turned into each other. By strand, codon before and codon now.
    fn mean(&self, of: impl Fn(usize, usize) -> f64) -> [Vec<f64>; 2] {
        let mean = (self.to.iter().flatten().sum::<f64>() + 1.0) / (self.from.iter().sum::<f64>() + 1.0);
        // five changes of the usual kind stand for each base where few were seen; transitions are twice as frequent
        let rate = |a: usize, b: usize| (self.to[a][b] + if a.abs_diff(b) == 2 { 2.5 } else { 1.25 }) / (self.from[a] + 5.0 / mean);
        let r: Vec<f64> = (0..16).map(|i| rate(i >> 2, i & 3)).collect();
        [false, true].map(|rev| (0..4096).map(|i| {
            let far = |x: usize| (0..3).filter(move |&k| at(i >> 6, k) != at(x, k));
            let odds = |x: usize| far(x).map(|k| { let (a, b) = (at(i >> 6, k), at(x, k)); r[if rev { 15 - (a << 2 | b) } else { a << 2 | b }] }).product::<f64>();
            let like = (0..64).filter(|&x| far(x).count() == far(i & 63).count());
            let (all, sum) = like.fold((0.0, 0.0), |s, x| (s.0 + odds(x), s.1 + odds(x) * of(i >> 6, x)));
            sum / all
        }).collect())
    }

    /// How often a codon becomes a stop codon.
    fn risks(&self) -> [Vec<f64>; 2] { self.mean(|_, x| halts(x) as u8 as f64).map(|v| v.into_iter().map(|x| x.min(0.9)).collect()) }

    /// How much more likely the changes are if amino acids were spared than by chance, as a logarithm. By
    /// chance its exponential is 1 on average, so it is this large once in as many families, unless the places
    /// of a triplet change at very different rates. Other amino acids pass more or less often. Stop codons are left to `kept`. Each array may have any frame, or be dead.
    fn spared(&self) -> f32 {
        let risks = self.risks();
        let each = [0.1, 0.3, 0.6].map(|pass: f64| {
            let of = |c: usize, x: usize| if halts(x) { 0.0 } else if amino(c) == amino(x) { 1.0 } else { pass };
            let usual = self.mean(of);
            self.v.iter().map(|v| {
                let mut s = [0f64; 6];
                for &(f, c, n, old) in v { if !old && !halts(n) { let i = c << 6 | n; s[f] += (of(c, n) * (1.0 - risks[f / 3][i]) / usual[f / 3][i]).ln(); } }
                let top = s.into_iter().fold(f64::MIN, f64::max);
                (0.5 + (top + (s.iter().map(|x| (x - top).exp()).sum::<f64>() / 12.0).ln()).min(600.0).exp()).ln()
            }).sum::<f64>()
        });
        let top = each.into_iter().fold(f64::MIN, f64::max);
        (top + (each.iter().map(|x| (x - top).exp()).sum::<f64>() / 3.0).ln()) as f32
    }

    /// How much more likely the changes are in genes than by chance, as a logarithm. In genes, they make
    /// few stop codons. Each array may keep any frame, or be dead.
    fn kept(&self) -> f32 {
        let r = self.risks();
        self.v.iter().map(|v| {
            let mut s = [0f64; 6];
            for &(f, c, n, _) in v { let e = r[f / 3][c << 6 | n]; s[f] += if halts(n) { DEAD.ln() } else { ((1.0 - DEAD * e) / (1.0 - e)).ln() }; }
            (0.5 + s.into_iter().fold(f64::MIN, f64::max).exp() / 12.0).ln()
        }).sum::<f64>() as f32
    }
}

/// Median of a property of arrays, by their bases.
fn median(arrays: &[&Array], f: impl Fn(&Array) -> f32 + Sync) -> f32 {
    let mut v: Vec<(f32, u64)> = arrays.par_iter().map(|a| (f(a), a.iv.len() as u64)).collect();
    v.sort_unstable_by(|a, b| b.0.total_cmp(&a.0));
    let (all, mut n) = (v.iter().map(|x| x.1).sum::<u64>(), 0);
    v.iter().find(|x| { n += x.1; 2 * n >= all }).map_or(0.0, |x| x.0)
}

/// Whether most of what the arrays of a unit cover has a long open frame.
pub fn open(g: &Genome, arrays: &[&Array]) -> bool { median(arrays, |a| tandem::coding(g, a) as u8 as f32) > 0.0 }

impl Reader {
    /// Learn codon use from what `mask` leaves. `None` when there is too little to learn from.
    pub fn new(g: &Genome, mask: &Mask) -> Option<Reader> {
        let m = Codons::train(g, mask)?;
        // the rhythm of an exon can reach beyond the part that scores; compact genomes have little else
        let (side, w, far) = [(REACH as usize, 1), (W, 1), (0, 1), (0, 8)].into_iter().map(|(side, k)| { let w = m.silent(g, mask, side, W / k); (side, w, k) }).find(|w| w.1.len() >= 1000)?;
        // long units are made of windows that follow each other
        let unit = |p: usize, i: usize| -> Vec<u8> { (i..i + p.div_ceil(W)).flat_map(|k| &w[(i + (k - i) * far) % w.len()][side..side + W]).take(p).copied().collect() };
        let long = [12, 25, 50, 100, W, 2 * W, 4 * W, 8 * W];
        let free = |x: Vec<u8>| [revcomp(&x), x].iter().any(|x| (0..3).any(|f| (0..x.len() / 3).all(|k| !stop(&[0, 1, 2].map(|j| x[(f + 3 * k + j) % x.len()])))));
        Some(Reader {
            units: Null::new(long.into_iter().map(|p| (p, (0..w.len()).into_par_iter().map(|i| round(&m, &unit(p, i))).collect()))),
            across: Null::new(long.into_iter().filter(|&p| p <= W).map(|p| (p, w.par_iter().map(|x| through(&m, x.to_vec(), side, side + p, p as f32, &[])).collect()))),
            beyond: Null::new(std::iter::once((W, w.par_iter().map(|x| through(&m, x.to_vec(), side, side + 12, 0.0, &[])).collect()))),
            open: long.into_iter().map(|p| { let n = (0..w.len()).into_par_iter().filter(|&i| free(unit(p, i))).count(); (p as f32, -((n + 1) as f32 / (w.len() + 1) as f32).ln()) }).collect(),
            sc: Scoring::new(0.18, g.gc()), m
        })
    }

    /// How surely the unit of these arrays is coding by its codons (-ln of the chance). They count once,
    /// because copies say nothing new about them.
    fn codons(&self, g: &Genome, arrays: &[&Array]) -> f32 {
        median(arrays, |a| { let u = if a.unit.is_empty() { g.slice(a.iv) } else { &a.unit }; self.units.chance(u.len(), round(&self.m, u)) })
    }

    /// How surely arrays of one unit are a repetitive protein or an array of genes (-ln of the chance).
    /// Where most have long open frames, those count: that the unit has one, and that copies changed and kept it.
    pub fn protein(&self, g: &Genome, arrays: &[&Array]) -> f32 {
        let [codons, unit, kept] = self.evidence(g, arrays);
        codons + (unit + kept).max(0.0)
    }

    /// What speaks for a protein: the codons of the unit, its open frame, and the frame kept while copies
    /// changed (both 0 unless most arrays have a long one).
    pub fn evidence(&self, g: &Genome, arrays: &[&Array]) -> [f32; 3] {
        let codons = self.codons(g, arrays);
        if !open(g, arrays) { return [codons, 0.0, 0.0]; }
        let unit = median(arrays, |a| { let (i, t) = place(self.open.iter().map(|x| x.0), a.unit.len()); self.open[i - 1].1 + t * (self.open[i].1 - self.open[i - 1].1) });
        [codons, unit, Changes::new(g, arrays, &self.sc).kept()]
    }

    /// How surely a frame that is open all through a place goes on as a gene beside it (-ln of the chance).
    /// Frames end where other repeats (`other`) begin: a transposon codes as well. The codons of the place
    /// itself can only speak against it: next to an exon, short repeats in introns are often open.
    pub fn beside(&self, g: &Genome, other: &Mask, iv: Iv) -> f32 { self.goes_on(g, other, iv, -1.0) }
    fn goes_on(&self, g: &Genome, other: &Mask, iv: Iv, new: f32) -> f32 {
        let (x, s, e) = shown(g, other, iv);
        self.beyond.chance(W, through(&self.m, x, s, e, new, &[]))
    }

    /// The same for the arrays of a unit, whatever its codons: proteins made of one short unit have odd ones.
    /// Satellites seldom lie within an exon.
    pub fn flanks(&self, g: &Genome, other: &Mask, arrays: &[&Array]) -> f32 { median(arrays, |a| self.goes_on(g, other, a.iv, 0.0)) }

    /// How surely the copies in these arrays kept their amino acids while they changed (-ln of the chance).
    pub fn spared(&self, g: &Genome, arrays: &[&Array]) -> f32 { Changes::new(g, arrays, &self.sc).spared() }

    /// Whether an array belongs to a gene: a protein by itself, or part of an exon. Exons end where the
    /// next element (`other`) begins; further arrays (`tandem`) may lie in them but do not count. Of the
    /// array, one round counts, and of the other copies what changed in them: small genes consist of little
    /// else, and here more is lost by hiding one than by showing a satellite.
    fn gene(&self, g: &Genome, a: &Array, other: &Mask, tandem: &Mask) -> bool {
        if self.protein(g, &[a]) >= ODD { return true; }
        let (w, (x, s, e)) = (around(g, a.iv), shown(g, other, a.iv));
        let skip: Vec<bool> = (w.s..w.e).map(|i| tandem.get(i as usize)).collect();
        let p = a.period as f32;
        let new = p + (a.iv.len() as f32 - p).max(0.0) * (3.0 * (1.0 - a.ident)).min(1.0);
        self.across.chance(new as usize, through(&self.m, x, s, e, new, &skip)) >= ODD
    }
}

/// A place and what lies beside it.
pub fn around(g: &Genome, iv: Iv) -> Iv {
    let b = g.bounds(iv.s);
    Iv::new(iv.s.saturating_sub(REACH).max(b.s), iv.e.saturating_add(REACH).min(b.e))
}

/// The same as sequence without other repeats beside the place, and where in it the place lies.
fn shown(g: &Genome, other: &Mask, iv: Iv) -> (Vec<u8>, usize, usize) {
    let w = around(g, iv);
    let (s, e) = ((iv.s - w.s) as usize, (iv.e - w.s) as usize);
    let mut x = g.slice(w).to_vec();
    for (i, b) in x.iter_mut().enumerate() { if (i < s || i >= e) && other.get(w.s as usize + i) { *b = N; } }
    (x, s, e)
}

/// Score of the best frame that runs through an array (`s` to `e`), of which `new` bases count (all, but only
/// against it, if negative), and the
/// best that follows on both sides, without what `skip` marks there.
fn through(m: &Codons, mut x: Vec<u8>, mut s: usize, mut e: usize, new: f32, skip: &[bool]) -> f32 {
    let n = x.len();
    let halt = |c: &[u8]| stop(c) || c.iter().any(|&b| b > 3);
    let mut best = 0f32;
    for rev in [false, true] {
        if rev { x = revcomp(&x); (s, e) = (n - e, n - s); }
        // score of the codon at `i`, given the one before it
        let codon = |i: usize| if i >= 3 { m.pair(&x[i - 3..i + 3]) } else { 0.0 };
        let old = |i: usize| skip.get(if rev { n - 1 - i } else { i }) == Some(&true);
        for f in 0..3 {
            let first = s + (f + 3 - s % 3) % 3;
            let end = first + e.saturating_sub(first) / 3 * 3;
            if end == first || x[first..end].chunks(3).any(halt) { continue; }
            let all = (first..end).step_by(3).map(codon).sum::<f32>();
            let inside = if new < 0.0 { all.min(0.0) } else { all * (new / (end - first) as f32).min(1.0) };
            let side = |v: &mut dyn Iterator<Item = usize>| {
                let (mut c, mut top) = (0f32, 0f32);
                for j in v { if halt(&x[j..j + 3]) { break; } if !old(j) && !old(j + 2) { c += codon(j); top = top.max(c); } }
                top
            };
            best = best.max(side(&mut (f..first).step_by(3).rev()) + inside + side(&mut (end..n.saturating_sub(2)).step_by(3)));
        }
    }
    best
}

/// Whether an array is a repetitive protein by itself: a long open frame, for which codons and changes
/// speak rather than against it.
pub fn alone(g: &Genome, r: Option<&Reader>, a: &Array) -> bool { tandem::coding(g, a) && r.is_none_or(|r| r.codons(g, &[a]) + Changes::new(g, &[a], &r.sc).kept() > 0.0) }

/// Drop pieces of families that lie on arrays of genes. Families of unknown nature grew from genes of that
/// kind with few units, or from what lies beside the arrays. A family whose class is known may have repeats
/// in its own protein, but then its pieces run through several units. If pieces of single units make up most of
/// the array and read as coding, the gene is repeated and not a part of a transposon: a transposon came to carry
/// it. What does not read so may be a transposon between the genes, and a few pieces are transposons in some of
/// them. Families without a class give way in a library of the user as well: such libraries often contain gene
/// families that way. What the user calls a transposon is one.
pub fn spare(g: &Genome, arrays: &[Array], models: &[Model], annots: &mut Vec<Annot>, codons: Option<&Codons>) {
    let mut genes = Mask::new(g.span());
    let mut v: Vec<(Iv, u32)> = arrays.iter().filter(|a| a.coding).map(|a| (a.iv, a.period)).collect();
    v.sort_unstable();
    for a in &v { genes.set(a.0); }
    let longest = v.iter().map(|a| a.0.len()).max().unwrap_or(0);
    let single = |a: &Annot| {
        let first = v.partition_point(|x| x.0.s.saturating_add(longest) <= a.iv.s);
        v[first..].iter().take_while(|x| x.0.s < a.iv.e).position(|x| a.iv.len() <= x.1 && x.0.overlap(&a.iv) * 2 > a.iv.len()).map(|i| first + i)
    };
    // how much of each array the single pieces of each family make up
    let mut share: BTreeMap<(usize, u32), u32> = BTreeMap::new();
    for a in annots.iter() { if let Some(i) = single(a) { *share.entry((i, a.model)).or_default() += v[i].0.overlap(&a.iv); } }
    annots.retain(|a| {
        let m = &models[a.model as usize];
        if genes.frac(a.iv) <= 0.5 { return true; }
        if m.class == "Unknown" { return false; }
        let carried = single(a).is_some_and(|i| share[&(i, a.model)] * 2 > v[i].0.len());
        !carried || m.given() || bits(m, Iv::new(a.ms, a.me)) >= PROTEIN || codons.is_some_and(|c| c.best(g.slice(a.iv)).score < c.likely)
    });
}

/// Mark what belongs to host genes among sequence that no family (`annots`) accounts for. Returns the
/// number of arrays marked and their bases.
pub fn mark(g: &Genome, r: Option<&Reader>, annots: &[Annot], sets: &mut [&mut Vec<Array>]) -> (usize, u64) {
    let (mut other, mut tandem) = (Mask::new(g.span()), Mask::new(g.span()));
    for a in annots { other.set(a.iv); }
    for a in sets.iter().flat_map(|v| v.iter()) { tandem.set(a.iv); }
    // what lies between two pieces of transposons is a part of them, whether it reads as protein or not
    let within = |a: &Array| {
        let b = g.bounds(a.iv.s);
        let (mut s, mut e) = (a.iv.s, a.iv.e);
        while s > b.s && tandem.get(s as usize - 1) { s -= 1; }
        while e < b.e && tandem.get(e as usize) { e += 1; }
        other.frac(Iv::new(s.saturating_sub(BESIDE).max(b.s), s)) > 0.5 && other.frac(Iv::new(e, e.saturating_add(BESIDE).min(b.e))) > 0.5
    };
    sets.iter_mut().map(|v| v.par_iter_mut().map(|a| {
        // microsatellites that change length by other than whole codons do not last in exons, but they
        // often begin where an exon ends
        if other.frac(a.iv) > 0.5 || a.period < 10 && a.period % 3 != 0 || !a.coding && within(a) { return (0, 0); }
        a.coding |= tandem::coding(g, a) || r.is_some_and(|r| r.gene(g, a, &other, &tandem));
        if a.coding { (1, a.iv.len() as u64) } else { (0, 0) }
    }).reduce(|| (0, 0), |x, y| (x.0 + y.0, x.1 + y.1))).fold((0, 0), |x, y| (x.0 + y.0, x.1 + y.1))
}

#[cfg(test)]
pub(crate) mod tests {
    use super::*;
    use crate::codon::tests::gene;

    /// The given pieces, each as a sequence of its own, and what other genes teach.
    pub fn taught(r: &mut Rng, pieces: Vec<Vec<u8>>) -> (Genome, Reader) {
        let g = Genome::from_seqs(&[("genes".into(), (0..100).flat_map(|_| [gene(r, 400), r.seq(5000)].concat()).collect())]);
        let m = Reader::new(&g, &Mask::new(g.span())).unwrap();
        (Genome::from_seqs(&pieces.into_iter().enumerate().map(|(i, x)| (format!("c{i}"), x)).collect::<Vec<_>>()), m)
    }
    #[test]
    fn compact_genomes_can_teach() {
        let mut r = Rng(47);
        let g = Genome::from_seqs(&[("dense".into(), (0..300).flat_map(|_| { let n = 200 + r.below(150); [gene(&mut r, 400), r.seq(n)].concat() }).collect())]);
        assert!(Reader::new(&g, &Mask::new(g.span())).is_some());
    }

    /// The array that fills sequence `i` from `s` on.
    pub fn array(g: &Genome, i: usize, s: u32, len: u32, unit: &[u8], ident: f32) -> Array {
        let o = g.offs[i] + s;
        Array { iv: Iv::new(o, o + len), period: unit.len() as u32, unit: unit.to_vec(), copies: len as f32 / unit.len().max(1) as f32, ident, score: 0, coding: false }
    }
    /// Copies of a unit in which one codon of six is another one from `new`.
    fn vary(r: &mut Rng, u: &[u8], n: usize, new: impl Fn(&mut Rng) -> Vec<u8>) -> Vec<u8> {
        (0..n).flat_map(|_| u.chunks(3).flat_map(|c| if r.below(6) == 0 { new(r) } else { c.to_vec() }).collect::<Vec<_>>()).collect()
    }
    /// Random sequence without stop codons in its first frame, also when repeated.
    pub fn open_unit(r: &mut Rng, n: usize) -> Vec<u8> { loop { let u = r.seq(n); if !u.chunks(3).any(stop) { break u; } } }
    fn annot(iv: Iv) -> Annot { Annot { iv, rev: false, model: 0, ms: 0, me: iv.len(), score: 0, div: 0.0, copy: 0, nest: 0 } }

    #[test]
    fn repeats_inside_exons_are_marked() {
        let mut r = Rng(21);
        let (left, right) = (gene(&mut r, 60), gene(&mut r, 60));
        let cag = b"CAG".map(|c| ENC[c as usize]).repeat(10);
        let inside = [&left[..], &cag, &right].concat();
        // the same repeat behind the end of a gene, and far from any
        let behind = [&left[..], &encode(b"TAA"), &r.seq(58), &cag, &r.seq(180)].concat();
        let alone = [&r.seq(180)[..], &cag, &r.seq(180)].concat();
        let t = [&left[..], &[3; 30], &right].concat();
        // units of a gene that need no neighbours
        let long = gene(&mut r, 76);
        let array_of = [r.seq(200), long.repeat(4), r.seq(200)].concat();
        // a small gene that is little but repeats which vary
        let small = { let u = gene(&mut r, 4); let x = vary(&mut r, &u, 20, |r| gene(r, 1)); [r.seq(197), encode(b"TAA"), x, encode(b"TAA"), r.seq(200)].concat() };
        let (g, m) = taught(&mut r, vec![revcomp(&inside), inside, behind, alone, t, array_of, small]);
        let see = |a: Array, annots: &[Annot]| { let mut v = vec![a]; mark(&g, Some(&m), annots, &mut [&mut v]); v[0].coding };
        let marked = |i, s, unit: &[u8], annots: &[Annot]| see(array(&g, i, s, 30, &encode(unit), 1.0), annots);
        assert_eq!([marked(0, 180, b"CAG", &[]), marked(1, 180, b"CAG", &[]), marked(2, 241, b"CAG", &[]), marked(3, 180, b"CAG", &[]), marked(4, 180, b"T", &[])], [true, true, false, false, false]);
        // copies count as far as they changed
        assert_eq!([0.8, 1.0].map(|ident| see(array(&g, 6, 200, 240, &long[..12], ident), &[])), [true, false]);
        // a family of repeats that accounts for the array has the last word
        let at = |i: usize, s: u32, e: u32| annot(Iv::new(g.offs[i] + s, g.offs[i] + e));
        assert!(!marked(1, 180, b"CAG", &[at(1, 180, 210)]));
        // what lies between two pieces of repeats is part of them, but not what lies beside one
        let whole = |annots: &[Annot]| see(array(&g, 5, 200, 912, &long, 1.0), annots);
        assert_eq!([whole(&[]), whole(&[at(5, 0, 200)]), whole(&[at(5, 0, 200), at(5, 1112, 1312)])], [true, true, false]);
    }

    #[test]
    fn copies_of_a_unit_count_once() {
        let mut r = Rng(22);
        // equal rounds of a gene of 76 codons, of a short one, and of a long unit that repeats the short one
        let (long, short) = (gene(&mut r, 76), gene(&mut r, 8));
        let (g, m) = taught(&mut r, vec![long.repeat(10), long.repeat(40), short.repeat(90), short.repeat(40)]);
        let see = |i: usize, u: &[u8]| m.protein(&g, &[&array(&g, i, 0, g.lens[i], u, 1.0)]);
        assert!(see(0, &long) > RARE && see(0, &long) == see(1, &long));
        assert!(see(2, &short) < RARE && see(3, &short.repeat(10)) < RARE);
    }

    #[test]
    fn frames_go_on_beside_arrays_of_genes() {
        let mut r = Rng(23);
        let u = open_unit(&mut r, 33).repeat(100);
        let mut parts = vec![];
        for i in 0..60 {
            let (a, b) = if i < 20 { (gene(&mut r, 60), gene(&mut r, 60)) } else { (r.seq(180), r.seq(180)) };
            let x = [r.seq(420), a, u.clone(), b, r.seq(420)].concat();
            parts.push(if i % 2 == 0 { x } else { revcomp(&x) });
        }
        let (g, m) = taught(&mut r, parts);
        let v: Vec<Array> = (0..60).map(|i| array(&g, i, 600, 3300, &u[..33], 1.0)).collect();
        let none = Mask::new(g.span());
        let n = |v: &[Array]| v.iter().filter(|a| m.flanks(&g, &none, &[a]) >= ODD).count();
        assert!(n(&v[..20]) >= 19 && n(&v[20..]) <= 6, "{} {}", n(&v[..20]), n(&v[20..]));
    }

    #[test]
    fn amino_acids_are_spared_in_genes_only() {
        let mut r = Rng(26);
        // bases change, but never to a stop codon, and in one kind of array never to another amino acid
        let row = |r: &mut Rng, u: &[u8], same: bool| (0..40).flat_map(|_| u.chunks(3).flat_map(|c| { let x = r.mutate(c, 0.08, 0.0); if stop(&x) || same && amino(pack(&x)) != amino(pack(c)) { c.to_vec() } else { x } }).collect::<Vec<_>>()).collect::<Vec<u8>>();
        let mut told = [0; 2];
        for _ in 0..20 { for same in [true, false] {
            let u = gene(&mut r, 30);
            let x = row(&mut r, &u, same);
            let n = x.len() as u32;
            let g = Genome::from_seqs(&[("a".into(), if r.below(2) == 0 { x } else { revcomp(&x) })]);
            let a = array(&g, 0, 0, n, &u, 0.85);
            let v = Changes::new(&g, &[&a], &Scoring::new(0.18, 0.5)).spared();
            told[same as usize] += (v >= RARE) as u32;
        } }
        assert_eq!(told, [0, 20]);
    }

    #[test]
    fn columns_that_change_often_are_no_sign_of_a_protein() {
        let mut r = Rng(27);
        let mut told = 0;
        for _ in 0..30 {
            // all arrays of a satellite change in the same places
            let u = r.seq(60);
            let fast: Vec<f64> = (0..60).map(|_| if r.below(10) == 0 { 0.36 } else { 0.03 }).collect();
            let v: Vec<Vec<u8>> = (0..40).map(|_| (0..15 * 60).map(|k| r.mutate(&u[k % 60..k % 60 + 1], fast[k % 60], 0.0)[0]).collect()).collect();
            let g = Genome::from_seqs(&v.into_iter().enumerate().map(|(i, x)| (format!("c{i}"), x)).collect::<Vec<_>>());
            let a: Vec<Array> = (0..40).map(|i| array(&g, i, 0, 900, &u, 0.9)).collect();
            told += (Changes::new(&g, &a.iter().collect::<Vec<_>>(), &Scoring::new(0.18, 0.5)).spared() >= RARE) as u32;
        }
        assert_eq!(told, 0);
    }

    #[test]
    fn changes_tell_a_kept_frame_from_a_lucky_one() {
        let mut r = Rng(24);
        let u = open_unit(&mut r, 90);
        // copies change, in one array never to a stop codon
        let kept = vary(&mut r, &u, 60, |r| open_unit(r, 3));
        let lucky = vary(&mut r, &u, 60, |r| r.seq(3));
        // the third array holds no more changes than two copies of them, however often they are repeated
        let copied = lucky[..180].repeat(30);
        // of the rest, half keep the frame and half lost it
        let mut all = vec![kept, lucky, copied];
        for i in 0..8 { all.push(if i % 2 == 0 { vary(&mut r, &u, 40, |r| open_unit(r, 3)) } else { r.mutate(&u.repeat(40), 0.15, 0.0) }); }
        let (g, m) = taught(&mut r, all);
        let array = |i: usize| array(&g, i, 0, g.lens[i], &u, 0.85);
        let changes = |i: usize| Changes::new(&g, &[&array(i)], &m.sc);
        let kept = |i: usize| changes(i).kept();
        assert!(kept(0) > 5.0 && kept(1) < 2.0 && kept(2) < 0.0, "{} {} {}", kept(0), kept(1), kept(2));
        let n = [0, 1, 2].map(|i| changes(i).v[0].len() / 2);
        assert!(n[0] > 500 && n[1] > 500 && n[2] < 100, "{n:?}");
        // the whole evidence follows them
        let all = |i: usize| m.protein(&g, &[&array(i)]);
        assert!(all(0) > RARE && all(1) < ODD && all(2) < ODD, "{} {} {}", all(0), all(1), all(2));
        let one = |i: usize| (tandem::coding(&g, &array(i)), alone(&g, Some(&m), &array(i)));
        assert_eq!([one(0), one(2)], [(true, true), (true, false)]);
        // the length of a long unit may be off by one
        assert!(Changes::new(&g, &[&super::tests::array(&g, 0, 0, g.lens[0], &[&u[..], &[1]].concat(), 0.9)], &m.sc).kept() > 5.0);
        // dead relatives do not outweigh arrays that keep the frame
        let v: Vec<Array> = (3..11).map(array).collect();
        assert!(Changes::new(&g, &v.iter().collect::<Vec<_>>(), &m.sc).kept() > 3.0);
    }

    #[test]
    fn satellites_are_seldom_taken_for_proteins() {
        let mut r = Rng(25);
        // 500 units of whole codons, each repeated with changes over 6 kb
        let units: Vec<Vec<u8>> = (0..500).map(|i| { let n = [24, 60, 171, 300][i % 4]; r.seq(n) }).collect();
        let pieces = units.iter().map(|u| (0..6000 / u.len()).flat_map(|_| r.mutate(u, 0.05, 0.0)).collect()).collect();
        let (g, m) = taught(&mut r, pieces);
        let n = units.par_iter().enumerate().filter(|(i, u)| m.protein(&g, &[&array(&g, *i, 0, g.lens[*i], u, 0.95)]) >= RARE).count();
        assert!(n <= 4, "{n} of 500");
        // and genes seldom for satellites
        let genes: Vec<Vec<u8>> = (0..100).map(|_| gene(&mut r, 100)).collect();
        let g = Genome::from_seqs(&genes.iter().map(|u| (String::new(), u.repeat(4))).collect::<Vec<_>>());
        assert!(genes.iter().enumerate().filter(|(i, u)| m.protein(&g, &[&array(&g, *i, 0, g.lens[*i], u, 1.0)]) >= RARE).count() >= 95);
    }

    #[test]
    fn pieces_on_protein_arrays_are_dropped() {
        let mut r = Rng(23);
        let u = gene(&mut r, 28);
        let g = Genome::from_seqs(&[("a".into(), [u.repeat(10), r.seq(1000)].concat())]);
        let a = Array { coding: true, ..array(&g, 0, 0, 840, &u, 0.9) };
        let models = ["Unknown", "LTR/Gypsy"].map(|c| Model { id: c.into(), class: c.into(), cons: r.seq(900), parts: vec![], domains: vec![], ev: Evidence::default(), period: None });
        let annot = |model: u32, s: u32| Annot { model, ..annot(Iv::new(g.offs[0] + s, g.offs[0] + s + 400)) };
        let mut v = vec![annot(0, 100), annot(0, 900), annot(1, 100)];
        spare(&g, &[a], &models, &mut v, None);
        assert_eq!(v.iter().map(|x| (x.model, x.iv.s - g.offs[0])).collect::<Vec<_>>(), [(0, 900), (1, 100)]);
    }

    #[test]
    fn a_transposon_does_not_hide_an_array_of_genes_it_carries() {
        let mut r = Rng(27);
        // a gene in eight copies. Each has a piece of the family of its own, or one piece runs through all
        let codons = taught(&mut r, vec![]).1.m;
        let gap = loop { let x = r.seq(500); if codons.best(&x).score < codons.likely { break x; } };
        let u = [gene(&mut r, 200), gap].concat();
        let g = Genome::from_seqs(&[("a".into(), u.repeat(8))]);
        let a = Array { coding: true, ..array(&g, 0, 0, 8800, &u, 0.9) };
        let dom = Domain { name: "RVT_1".into(), class: "LINE/I".into(), role: "RT".into(), s: 100, e: 500, rev: false, bits: 80.0, evalue: 1e-20, cover: 0.9 };
        let model = |class: &str, domains: Vec<Domain>| Model { id: class.into(), class: class.into(), cons: r.clone().seq(9000), parts: vec![], domains, ev: Evidence::default(), period: None };
        let models = [model("DNA/P", vec![]), model("LINE/I", vec![dom])];
        let annot = |model: u32, s: u32, e: u32| Annot { model, ms: 0, me: e - s, ..annot(Iv::new(g.offs[0] + s, g.offs[0] + e)) };
        for (model, n, len, left) in [(0, 8, 600, 0), (0, 1, 8800, 1), (1, 8, 600, 8)] {
            let mut v: Vec<Annot> = (0..n).map(|i| annot(model, i * 1100, i * 1100 + len)).collect();
            spare(&g, &[a.clone()], &models, &mut v, Some(&codons));
            assert_eq!(v.len(), left, "{model} {len}");
            v = vec![annot(model, 0, 600)];
            spare(&g, &[Array { coding: false, ..a.clone() }], &models, &mut v, Some(&codons));
            assert_eq!(v.len(), 1);
        }
        // pieces in a few of the genes, or on little of each, are transposons in them; and the user knows
        let given = { let mut m = models[0].clone(); m.ev.notes.push("given library".into()); [m] };
        let v = |n: u32, len: u32| (0..n).map(|i| annot(0, i * 1100, i * 1100 + len)).collect::<Vec<_>>();
        for (models, n, len) in [(&models[..], 3, 600), (&models[..], 8, 200), (&given[..], 8, 600)] {
            let mut v = v(n, len);
            spare(&g, &[a.clone()], models, &mut v, Some(&codons));
            assert_eq!(v.len(), n as usize, "{n} {len}");
        }
        // what lies between the genes is no part of them, and neither is what does not read as coding, unless nothing can tell
        let mut v: Vec<Annot> = (0..8).map(|i| annot(0, i * 1100 + 610, i * 1100 + 1090)).collect();
        spare(&g, &[a.clone()], &models, &mut v, Some(&codons));
        assert_eq!(v.len(), 8);
        let still = Genome::from_seqs(&[("a".into(), [r.seq(200), encode(b"TAATTAATTAA").repeat(40), r.seq(460)].concat().repeat(8))]);
        for (m, left) in [(Some(&codons), 8), (None, 0)] {
            let mut v: Vec<Annot> = (0..8).map(|i| annot(0, i * 1100, i * 1100 + 640)).collect();
            spare(&still, &[a.clone()], &models, &mut v, m);
            assert_eq!(v.len(), left);
        }
    }
}
