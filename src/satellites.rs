//! Satellite families: tandem arrays in different places that share a repeat unit. Arrays without
//! relatives and of modest size are local tandem duplications and keep no family.

use crate::align::Scoring;
use crate::family::*;
use crate::frames::{self, Reader, ODD, RARE};
use crate::genes::surroundings;
use crate::index::KmerIndex;
use crate::protein::Db;
use crate::relate::vague;
use crate::seq::*;
use crate::tandem::{self, Array};
use crate::types::*;
use rayon::prelude::*;
use std::collections::{BTreeMap, HashMap, HashSet};

/// Bases a unit needs across the genome, or in one array, to be called a satellite.
const TOTAL: u64 = 10_000;
const SINGLE: u32 = 3_000;

/// Copies that make an array long enough to be the work of tandem amplification. Dispersed elements
/// often land next to each other in twos and threes.
const LONG: f32 = 5.0;

/// Whether an array should be kept from the search for dispersed repeats: long arrays, and short
/// units, which cannot be dispersed elements.
pub fn exclusive(a: &Array) -> bool { a.period < 60 || a.copies >= LONG }

/// Units are circular: two rounds, at least 80 bp, contain every rotation.
fn turns(u: &[u8]) -> Vec<u8> { let n = (2 * u.len()).max(80); u.iter().cycle().take(n).copied().collect() }

/// Units of this length are long enough to be asked for proteins themselves.
pub const UNIT: usize = 500;
/// Bases of an array that are searched for proteins.
const PART: u32 = 20_000;
/// Arrays of a family that are compared with each other, the longest first.
pub const MOST: usize = 40;

/// Arrays that share a unit.
#[derive(Clone)]
pub struct Kin {
    /// a single unit (`period` = its length)
    pub model: Model,
    pub arrays: Vec<usize>,
    /// enough of them have no long open frame
    pub closed: bool,
}

/// Group arrays by unit, and keep the groups that are large enough for a family.
pub fn families(g: &Genome, arrays: &[Array]) -> Vec<Kin> {
    let mut ord: Vec<usize> = (0..arrays.len()).filter(|&i| arrays[i].unit.len() >= 10).collect();
    if ord.is_empty() { return vec![]; }
    // what can be a protein does not lead arrays that cannot
    let open: Vec<bool> = arrays.par_iter().map(|a| tandem::coding(g, a)).collect();
    ord.sort_by_key(|&i| (open[i], std::cmp::Reverse(arrays[i].iv.len()), arrays[i].iv.s));
    let lib = Genome::from_seqs(&ord.iter().map(|&i| (String::new(), turns(&arrays[i].unit))).collect::<Vec<_>>());
    let ix = KmerIndex::build(&lib, 8, None);
    let f = Finder { g: &lib, ix: &ix, sc: Scoring::new(0.2, g.gc()) };
    let so = SearchOpts { min_score: 200, max_evalue: 1e-3, max_seeds: usize::MAX, max_masked: 1.0, ..Default::default() };
    // related units of every array: most of the longer unit aligns
    let near = |i: usize| -> Vec<usize> {
        let unit = &arrays[i].unit;
        let mut v: Vec<usize> = f.search(&turns(unit), None, &so).0.iter().filter_map(|c| {
            let j = lib.seq_of(c.iv.s);
            let u = arrays[ord[j]].unit.len().max(unit.len()) as u32;
            (c.iv.len().max(c.qe - c.qs) * 10 >= u * 8 && c.ident >= 0.7).then_some(j)
        }).collect();
        v.sort_unstable();
        v.dedup();
        v
    };
    let mut taken = vec![false; ord.len()];
    let mut out = vec![];
    // the longest array left leads the next family
    // only leaders need their relatives: comparing every array with every other would take time and
    // memory with the square of the number of arrays of one satellite
    let (mut ready, mut at, mut size): (HashMap<usize, Vec<usize>>, usize, usize) = (HashMap::new(), 0, 1);
    for a in 0..ord.len() {
        if taken[a] { continue; }
        if a >= at {
            let mut next = vec![];
            at = a;
            while at < ord.len() && next.len() < size { if !taken[at] { next.push(at); } at += 1; }
            ready = next.into_par_iter().with_max_len(1).map(|k| (k, near(ord[k]))).collect();
            size = (2 * size).min(64);
        }
        let kin = ready.remove(&a).expect("computed with its batch");
        taken[a] = true;
        let seed = &arrays[ord[a]];
        // bases, longest array, bases in long arrays: of all, and of those without an open frame
        let (mut all, mut size, mut top, mut long) = (vec![], [0u64; 2], [0; 2], [0; 2]);
        for j in std::iter::once(a).chain(kin.iter().copied().filter(|&j| j != a)) {
            if j != a && taken[j] { continue; }
            taken[j] = true;
            let x = &arrays[ord[j]];
            let l = x.iv.len();
            all.push(ord[j]);
            for k in 0..2 - open[ord[j]] as usize { size[k] += l as u64; top[k] = top[k].max(l); if x.copies >= LONG { long[k] += l as u64; } }
        }
        let enough = |k: usize| (size[k] >= TOTAL || top[k] >= SINGLE) && long[k] * 2 >= size[k];
        if !enough(0) { continue; }
        let id = format!("sat{}_{}", out.len() + 1, seed.unit.len());
        let (n, bases) = (all.len() as u32, size[0]);
        out.push(Kin { model: Model { id, class: "Satellite".into(), cons: seed.unit.clone(), parts: vec![(Part::Unit, 0, seed.unit.len() as u32)], domains: vec![], period: Some(seed.unit.len() as u32),
            ev: Evidence { independent: n, confidence: 1.0, notes: vec![format!("{n} arrays, {bases} bp")], ..Default::default() } }, arrays: all, closed: enough(1) });
    }
    out
}

/// Units too short to show a protein by themselves: a finger is 28 residues, and a unit that is one base
/// short of its codons breaks the frame. So the longest arrays of a family are asked, and it belongs to
/// genes if profiles of host proteins match most of them, in two places or more.
pub fn ask(g: &Genome, db: &Db, arrays: &[Array], sats: &mut [Kin]) {
    sats.par_iter_mut().with_max_len(1).filter(|x| x.model.class == "Satellite" && x.model.cons.len() < UNIT).for_each(|x| {
        let mut v: Vec<Iv> = x.arrays.iter().map(|&i| arrays[i].iv).collect();
        v.sort_unstable_by_key(|a| (std::cmp::Reverse(a.len()), a.s));
        v.truncate(5);
        let host = v.iter().filter(|a| {
            let d = db.search(g.slice(Iv::new(a.s, a.e.min(a.s.saturating_add(PART)))), 1e-5, 1e6);
            d.iter().filter(|d| d.class == "host").count() >= 2 && d.iter().all(|d| d.class == "host" || d.class == "Ambiguous")
        }).count();
        if host * 2 > v.len() { x.model.class = "host".into(); x.model.ev.notes.push("gene in tandem arrays".into()); }
    });
}

/// Whether the arrays of a unit are one protein in several copies of a gene: they are open from end to end,
/// their words recur in whole codons, and what lies beside them, apart from repeats (`all`), falls into at most
/// half as many kinds as there are arrays. Short
/// satellites can have all three, where the genome holds a place several times (both copies of a chromosome,
/// polyploids), so this is asked only of families whose frames are longer than chance allows.
pub fn duplicated(g: &Genome, all: &Mask, v: &[&Array]) -> bool {
    const WORD: usize = 12;
    if v.len() < 3 { return false; }
    let part = |a: &Array| g.slice(Iv::new(a.iv.s, a.iv.e.min(a.iv.s.saturating_add(PART))));
    let (bases, open) = v.iter().map(|a| { let s = part(a); (s.len(), if tandem::longest(s).0 * 10 >= s.len() * 9 { s.len() } else { 0 }) }).fold((0, 0), |s, x| (s.0 + x.0, s.1 + x.1));
    if open * 10 < bases * 9 { return false; }
    let words = |s: &[u8], k: usize| -> Vec<(u32, usize)> { s.windows(k).enumerate().filter(|w| w.1.iter().all(|&b| b < 4)).map(|(i, w)| (w.iter().fold(0, |h, &b| h << 2 | b as u32), i)).collect() };
    let (mut far, mut whole) = (0u32, 0u32);
    for a in v {
        let mut last: HashMap<u32, usize> = HashMap::new();
        for (w, i) in words(part(a), WORD) {
            let Some(j) = last.insert(w, i) else { continue };
            // a run of one base recurs everywhere
            if i - j >= 9 { far += 1; whole += ((i - j) % 3 == 0) as u32; }
        }
    }
    if whole * 5 < far * 4 { return false; }
    // surroundings are read on the strand of the unit
    let unit: HashSet<u32> = words(&turns(&v[0].unit), 8).into_iter().map(|w| w.0).collect();
    let like = |s: &[u8]| words(s, 8).iter().filter(|w| unit.contains(&w.0)).count();
    let at: Vec<Annot> = v.iter().map(|a| { let s = part(a); Annot { iv: a.iv, rev: like(&revcomp(s)) > like(s), model: 0, ms: 0, me: a.period, score: 0, div: 0.0, copy: 0, nest: 0 } }).collect();
    surroundings(g, all, &at.iter().collect::<Vec<_>>()).0 * 2 <= v.len()
}

/// Tell which families stand, and mark the arrays of those that read as protein. One decision for all
/// arrays of a unit: single zinc finger genes can fail the test, and single arrays of a true satellite
/// pass it. Where few arrays lack a long open frame, weak evidence is enough, from the arrays or from
/// what lies beside them, and without a codon model the open frames themselves decide. In any family, a
/// frame that runs through the arrays and goes on as a gene beside them is enough, and so are amino acids
/// kept while the copies changed. Where most arrays have long open frames, so are arrays that came with the
/// gene around them. What the unit encodes
/// settles it: a transposon in tandem arrays reads as protein, too. `other` marks dispersed repeats, and
/// `all` everything that recurs.
pub fn judge(g: &Genome, r: Option<&Reader>, arrays: &mut [Array], sats: &[Kin], other: &Mask, all: &Mask) -> Vec<bool> {
    let told: Vec<(bool, bool)> = sats.par_iter().with_max_len(1).map(|x| {
        if x.model.class != "Satellite" { let gene = x.model.class == "host"; return (gene, !gene); }
        let mut v: Vec<&Array> = x.arrays.iter().map(|&i| &arrays[i]).collect();
        v.sort_unstable_by_key(|a| (std::cmp::Reverse(a.iv.len()), a.iv.s));
        let most = &v[..v.len().min(MOST)];
        let open = !x.closed && frames::open(g, &v);
        let gene = r.map_or(open, |r| r.protein(g, &v) >= if open { ODD } else { RARE } || r.flanks(g, other, &v) >= ODD || r.spared(g, most) >= RARE) || open && duplicated(g, all, most);
        (gene, !gene && (x.closed || open))
    }).collect();
    let mut free = vec![true; arrays.len()];
    for (x, &(gene, keep)) in sats.iter().zip(&told) { for &i in &x.arrays { arrays[i].coding = gene; free[i] = !keep; } }
    arrays.par_iter_mut().zip(free).filter(|x| x.1).for_each(|(a, _)| a.coding |= frames::alone(g, r, a));
    told.into_iter().map(|x| x.1).collect()
}

/// Families of unknown class whose consensus is a row of units of a satellite are that satellite: copies
/// outside the long arrays, or too old for its unit, found again as recurring sequence. A single unit
/// proves nothing, because satellites also arise from transposons. `models` holds the satellites, too.
/// Returns how many were named.
pub fn absorb(models: &mut [Model], gc: f64) -> usize {
    let ask: Vec<usize> = (0..models.len()).filter(|&i| { let m = &models[i]; m.period.is_none() && vague(&m.class) && m.domains.is_empty() && !m.given() }).collect();
    if ask.is_empty() { return 0; }
    let lib = Genome::from_seqs(&ask.iter().map(|&i| (String::new(), models[i].cons.clone())).collect::<Vec<_>>());
    let ix = KmerIndex::build(&lib, 8, None);
    let f = Finder { g: &lib, ix: &ix, sc: Scoring::new(0.2, gc) };
    let so = SearchOpts { min_score: 200, max_evalue: 1e-3, max_seeds: usize::MAX, max_masked: 1.0, ..Default::default() };
    // stretches of each family that resemble each satellite
    let found: Vec<(usize, usize, u32)> = models.par_iter().enumerate().filter(|m| m.1.period.is_some()).flat_map_iter(|(s, m)| {
        let unit = m.cons.len() as u32;
        let mut by: BTreeMap<usize, Vec<Iv>> = BTreeMap::new();
        for c in f.search(&turns(&m.cons), None, &so).0 { by.entry(lib.seq_of(c.iv.s)).or_default().push(c.iv); }
        by.into_iter().filter_map(|(j, v)| {
            let n = merge(v, 0).iter().map(|x| x.len()).sum::<u32>();
            // some were reduced to a single unit when it showed that they repeat it
            let row = n * 2 >= unit * 3 || n * 10 >= unit * 8 && models[ask[j]].ev.notes.iter().any(|x| x == "dimer" || x == "unrolled");
            (n * 10 >= lib.lens[j] * 8 && row).then_some((ask[j], s, n))
        }).collect::<Vec<_>>()
    }).collect();
    let mut best: BTreeMap<usize, (u32, usize)> = BTreeMap::new();
    for (i, s, n) in found { let b = best.entry(i).or_insert((n, s)); if n > b.0 { *b = (n, s); } }
    for (&i, &(_, s)) in &best {
        models[i].class = models[s].class.clone();
        let why = format!("units of {}", models[s].id);
        models[i].ev.notes.push(why);
    }
    best.len()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::tandem::{arrays, TandemOpts};

    #[test]
    fn arrays_group_by_unit() {
        let mut r = Rng(3);
        let (u, v) = (r.seq(170), r.seq(60));
        let mut parts = vec![];
        for (i, (unit, n)) in [(&u, 60), (&v, 4), (&u, 25), (&u, 12)].into_iter().enumerate() {
            parts.push(r.seq(4000));
            let a: Vec<u8> = (0..n).flat_map(|_| r.mutate(unit, 0.08, 0.005)).collect();
            parts.push(if i == 2 { revcomp(&a) } else { a });
        }
        parts.push(r.seq(4000));
        let g = Genome::from_seqs(&[("t".into(), parts.concat())]);
        let a = arrays(&g, &Scoring::new(0.18, 0.5), &Mask::new(g.span()), &TandemOpts::default());
        assert_eq!(a.len(), 4);
        let m = families(&g, &a);
        assert_eq!(m.len(), 1, "{:?}", m.iter().map(|x| &x.model.ev.notes).collect::<Vec<_>>());
        assert_eq!((m[0].model.ev.independent, m[0].model.period, m[0].closed), (3, Some(170), true));
    }

    #[test]
    fn families_of_proteins_are_left_out() {
        use crate::codon::tests::gene;
        use crate::frames::tests::{open_unit, taught};
        let mut r = Rng(31);
        // a unit of 40 codons in genes, some of them dead, and a satellite of the same length with an open frame
        let (finger, open) = (gene(&mut r, 40), open_unit(&mut r, 120));
        let mut parts = vec![];
        for i in 0..36 {
            let u = if i % 3 == 0 { &open } else { &finger };
            let whole = i % 6 != 1;
            // codons that change do so into other codons of genes
            let x: Vec<u8> = (0..16 * 40).flat_map(|k| { let c = &u[3 * (k % 40)..][..3]; if i % 3 == 0 || !whole { r.mutate(c, 0.08, 0.0) } else if r.below(6) == 0 { gene(&mut r, 1) } else { c.to_vec() } }).collect();
            parts.push([r.seq(400), if i % 2 == 0 { x } else { revcomp(&x) }, r.seq(400)].concat());
        }
        let (g, m) = taught(&mut r, parts);
        let mut a = arrays(&g, &Scoring::new(0.18, 0.5), &Mask::new(g.span()), &TandemOpts::default());
        let f = families(&g, &a);
        assert_eq!(f.iter().map(|x| x.arrays.len()).max(), Some(24));
        assert_eq!(f.len(), 2);
        let keep = judge(&g, Some(&m), &mut a, &f, &Mask::new(g.span()), &Mask::new(g.span()));
        assert_eq!(keep, f.iter().map(|x| x.arrays.len() < 24).collect::<Vec<_>>());
        // every array of the finger is marked, the dead ones too, and none of the satellite
        let marked: Vec<usize> = a.iter().filter(|x| x.coding).map(|x| g.seq_of(x.iv.s)).collect();
        assert_eq!(marked, (0..36).filter(|i| i % 3 != 0).collect::<Vec<_>>());
    }

    #[test]
    fn short_units_are_judged_by_their_arrays() {
        let mut r = Rng(51);
        // the same protein again and again, with a base too few in the unit that was called
        let x = crate::protein::tests::gene("host", "host", &mut r);
        let u = r.seq(90);
        let g = Genome::from_seqs(&[("t".into(), [r.seq(900), x.repeat(8), r.seq(900), u.repeat(40), r.seq(900)].concat())]);
        let n = x.len() as u32;
        let array = |s: u32, len: u32| Array { iv: Iv::new(s, s + len), period: 90, unit: g.slice(Iv::new(s, s + 89)).to_vec(), copies: len as f32 / 90.0, ident: 1.0, score: 0, coding: false };
        let a = [array(900, 8 * n), array(1800 + 8 * n, 3600)];
        let kin = |i: usize| Kin { model: Model { id: "m".into(), class: "Satellite".into(), cons: a[i].unit.clone(), parts: vec![], domains: vec![], period: Some(90), ev: Evidence::default() }, arrays: vec![i], closed: false };
        let mut f = [kin(0), kin(1)];
        ask(&g, &Db::bundled(), &a, &mut f);
        assert_eq!(f.iter().map(|x| x.model.class.as_str()).collect::<Vec<_>>(), ["host", "Satellite"]);
    }

    #[test]
    fn open_frames_decide_where_few_arrays_lack_them() {
        use crate::{codon::stop, frames::tests::{open_unit, taught}};
        let mut r = Rng(41);
        // copies change, but in some arrays never to a stop codon
        let u: Vec<Vec<u8>> = (0..37).map(|_| open_unit(&mut r, 3)).collect();
        let array = |r: &mut Rng, n: usize, stops: bool| {
            let x: Vec<u8> = (0..n * 37).flat_map(|k| { let x = r.mutate(&u[k % 37], 0.09, 0.0); if !stops && stop(&x) { u[k % 37].clone() } else { x } }).collect();
            [r.seq(400), x, r.seq(400)].concat()
        };
        let open: Vec<Vec<u8>> = (0..8).map(|_| array(&mut r, 16, false)).collect();
        let closed: Vec<Vec<u8>> = (0..14).map(|_| array(&mut r, 16, true)).collect();
        let longest = array(&mut r, 24, false);
        // one that lost the frame goes with the others
        for (parts, kept) in [([&open[..], &[longest.clone()], &closed[..1]].concat(), false), ([open, vec![longest], closed].concat(), true)] {
            let (g, m) = taught(&mut r, parts);
            let a = arrays(&g, &Scoring::new(0.18, 0.5), &Mask::new(g.span()), &TandemOpts::default());
            assert!(a.iter().filter(|a| tandem::coding(&g, a)).count() >= 9);
            let f = families(&g, &a);
            assert_eq!((f.len(), f[0].closed), (1, kept));
            // an array that cannot be a protein lends its unit, although it is not the longest
            assert!(!tandem::coding(&g, &a[f[0].arrays[0]]));
            // so it is without a codon model, too
            for m in [Some(&m), None] {
                let mut a = a.clone();
                assert_eq!(judge(&g, m, &mut a, &f, &Mask::new(g.span()), &Mask::new(g.span())), [kept]);
                assert!(a.iter().all(|a| a.coding != kept));
            }
        }
        // what the unit encodes settles it
        let (g, m) = taught(&mut r, vec![array(&mut Rng(42), 90, true)]);
        let mut a = arrays(&g, &Scoring::new(0.18, 0.5), &Mask::new(g.span()), &TandemOpts::default());
        let mut f = families(&g, &a);
        for (class, kept) in [("Satellite", true), ("host", false), ("DNA/hAT", true)] {
            f[0].model.class = class.into();
            assert_eq!(judge(&g, Some(&m), &mut a, &f, &Mask::new(g.span()), &Mask::new(g.span())), [kept]);
        }
        // young copies of a transposon have no stops yet
        let (g, m) = taught(&mut r, vec![array(&mut Rng(43), 90, false)]);
        let mut a = arrays(&g, &Scoring::new(0.18, 0.5), &Mask::new(g.span()), &TandemOpts::default());
        f[0] = Kin { model: Model { class: "DNA/hAT".into(), ..f[0].model.clone() }, arrays: vec![0], closed: false };
        for m in [Some(&m), None] { assert_eq!((judge(&g, m, &mut a, &f, &Mask::new(g.span()), &Mask::new(g.span())), a[0].coding), (vec![true], false)); }
    }

    #[test]
    fn arrays_that_came_with_their_gene_are_none() {
        use crate::frames::tests::open_unit;
        let mut r = Rng(61);
        for (shared, open, want) in [(true, true, true), (false, true, false), (true, false, false)] {
            let u = if open { open_unit(&mut r, 63) } else { [encode(b"TAACTAGCTGA"), r.seq(52)].concat() };
            let (left, right) = (r.seq(1500), r.seq(1500));
            let (v, at): (Vec<(String, Vec<u8>)>, Vec<u32>) = (0..6).map(|i| {
                let (a, b) = if shared { (r.mutate(&left, 0.03, 0.002), r.mutate(&right, 0.03, 0.002)) } else { (r.seq(1500), r.seq(1500)) };
                let at = if i % 2 == 0 { a.len() } else { b.len() } as u32;
                let x = [a, u.repeat(20), b].concat();
                ((format!("c{i}"), if i % 2 == 0 { x } else { revcomp(&x) }), at)
            }).unzip();
            let g = Genome::from_seqs(&v);
            let a: Vec<Array> = at.iter().enumerate().map(|(i, s)| Array { iv: Iv::new(g.offs[i] + s, g.offs[i] + s + 1260), period: 63, unit: u.clone(), copies: 20.0, ident: 1.0, score: 0, coding: false }).collect();
            assert_eq!(duplicated(&g, &Mask::new(g.span()), &a.iter().collect::<Vec<_>>()), want, "{shared} {open}");
        }
    }

    #[test]
    fn rows_of_units_are_the_satellite_they_come_from() {
        let mut r = Rng(51);
        let (unit, other) = (r.seq(170), r.seq(600));
        let model = |id: &str, class: &str, cons: Vec<u8>, period: Option<u32>| Model { id: id.into(), class: class.into(), cons, parts: vec![], domains: vec![], ev: Evidence::default(), period };
        let row = |r: &mut Rng, n: usize| { let u: Vec<u8> = unit.iter().cycle().skip(60).take(n).copied().collect(); r.mutate(&u, 0.15, 0.01) };
        let mut m = vec![model("three", "Unknown", revcomp(&row(&mut r, 510)), None), model("pair", "LTR/Unknown", row(&mut r, 330), None), model("one", "Unknown", row(&mut r, 170), None),
            model("part", "Unknown", [row(&mut r, 400), other.clone()].concat(), None), model("known", "DNA/hAT", row(&mut r, 510), None), model("other", "Unknown", other, None), model("sat", "Satellite", unit.clone(), Some(170))];
        m.push(Model { ev: Evidence { notes: vec!["unrolled".into()], ..Default::default() }, ..m[2].clone() });
        // a protein, or whoever gave the library, knows better
        let gag = Domain { name: "Gag".into(), class: "LTR/Unknown".into(), role: "GAG".into(), s: 0, e: 300, rev: false, bits: 90.0, evalue: 1e-20, cover: 0.9 };
        m.push(Model { domains: vec![gag], ..m[0].clone() });
        m.push(Model { ev: Evidence { notes: vec!["given library".into()], ..Default::default() }, ..m[0].clone() });
        assert_eq!(absorb(&mut m, 0.5), 3);
        assert_eq!(m.iter().map(|m| m.class.as_str()).collect::<Vec<_>>(), ["Satellite", "Satellite", "Unknown", "Unknown", "DNA/hAT", "Unknown", "Satellite", "Satellite", "Unknown", "Unknown"]);
    }
}
