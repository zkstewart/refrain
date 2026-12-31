//! The last word on names, given when library and annotation are finished: nothing that is masked depends on it.
//!
//! Two kinds of names go wrong often. A consensus that joins a common element with something else is named
//! after its ends, while nearly all of its copies belong to the common element: the name has to follow the
//! bases. And a name learned from a relative is only as good as the family at the head of the chain: one small
//! family with a doubtful name gave it to hundreds of others.

use crate::relate::{links, source, vague, Link, PART};
use crate::seq::*;
use crate::types::*;
use std::collections::{BTreeMap, BTreeSet};

/// Share of the annotated bases of a family that must resemble proven families of one class.
const MOST: f64 = 0.6;
/// Share that is enough to keep a learned name of the same order.
const SOME: f64 = 0.3;
/// Columns of a consensus that are counted together.
const BIN: usize = 10;
/// Bits a protein domain needs to prove a name.
const BITS: f32 = 25.0;
/// Score (nats) of a target site duplication and length of an inverted repeat that prove a DNA transposon together.
const TSD: f32 = 6.0;
const TIR: u32 = 10;

/// Share of the weight of the best class that another of the same order, or of another order, may have.
const RIVAL: f64 = 0.8;
const OTHER: f64 = 0.7;
/// Families that have their name from one without proof lose it if together they have this many times its bases: a common
/// element is not named after a rare one.
const TREE: f64 = 10.0;
/// SINEs that are known by the RNA gene they begin with.
const HEADS: [&str; 2] = ["SINE/7SL", "SINE/5S"];

/// What a name rests on.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Basis {
    /// proteins, LTRs, the head of an RNA gene or a duplication around a SINE, inverted repeat with duplication; or the user's word
    Proven,
    /// inverted repeat without a duplication, or the part of a composite that has most copies: may name others, but these no more
    Fair,
    /// end motifs or a duplication alone
    Weak,
    /// taken from the family with this name
    From(usize),
    /// no name, only an order, or a relative that is no longer there
    None,
}

fn order(c: &str) -> &str { c.split('/').next().unwrap_or("") }
fn protein(m: &Model) -> bool { m.domains.iter().any(|d| d.bits >= BITS && order(&d.class) == order(&m.class)) }

/// The relative that gave a family its name, if that was the last thing said about it.
fn parent(m: &Model) -> Option<&str> {
    m.ev.notes.iter().rev().find_map(|n| {
        if n == PART || n.starts_with("composite: ") || n.starts_with("class from the ") { return Some(None); }
        source(n).map(Some)
    }).flatten()
}

/// Whether a class says what an element is. Libraries of users hold many other words.
fn clear(c: &str) -> bool {
    match c.split_once('/') {
        Some((o, s)) => ["LTR", "LINE", "SINE", "DNA", "RC", "PLE", "MITE", "TIR"].contains(&o) && !s.is_empty() && !s.to_lowercase().contains("unknown") && !s.contains('?'),
        None => ["PLE", "Pararetrovirus"].contains(&c),
    }
}

fn basis(m: &Model, at: &BTreeMap<&str, usize>) -> Basis {
    if vague(&m.class) || m.class == "host" || m.class.starts_with("Satellite") { return Basis::None; }
    if m.given() { return if clear(&m.class) { Basis::Proven } else { Basis::None }; }
    if protein(m) { return Basis::Proven; }
    if let Some(p) = parent(m) { return at.get(p).map_or(Basis::None, |&i| Basis::From(i)); }
    let note = |k: &str| m.ev.notes.iter().any(|n| n.starts_with(k));
    // named after a part or as a piece of another family
    if note(PART) || note("composite: ") || m.ev.notes.iter().any(|n| n.starts_with("part of ") && n.contains(':')) { return Basis::Fair; }
    let e = &m.ev;
    match order(&m.class) {
        "SINE" if HEADS.contains(&m.class.as_str()) || e.tsd_llr >= TSD => Basis::Proven,
        // these have no proteins that could be asked for
        "SINE" => Basis::Fair,
        "LTR" if e.ltr_len > 0 || note("class from the ends") => Basis::Proven,
        "DNA" if e.tir_len >= TIR => if e.tsd_llr >= TSD { Basis::Proven } else { Basis::Fair },
        _ => Basis::Weak,
    }
}

/// For each class of proven families, the share of the bases (`w` by bins of the consensus) that resembles them, and the largest part
/// of one of them that takes part in it.
fn shares<'a>(models: &'a [Model], v: &[&Link], w: &[f64]) -> BTreeMap<&'a str, (f64, f64)> {
    let mut by: BTreeMap<&str, (Vec<bool>, f32)> = BTreeMap::new();
    for x in v {
        let e = by.entry(&models[x.b].class).or_insert_with(|| (vec![false; w.len()], 0.0));
        e.1 = e.1.max(x.cover_b);
        for iv in &x.at { e.0[iv.s as usize / BIN..=(iv.e as usize - 1) / BIN].fill(true); }
    }
    let all: f64 = w.iter().sum::<f64>().max(1.0);
    by.into_iter().map(|(c, (hit, full))| (c, (w.iter().zip(hit).filter(|x| x.1).map(|x| x.0).sum::<f64>() / all, full as f64))).collect()
}

/// Rename families that bear the name of something their bases do not belong to, and take back names that nothing proven stands
/// behind. Returns how many were renamed and how many lost their name.
pub fn settle(models: &mut [Model], annots: &[Annot], gc: f64) -> (usize, usize) {
    let mut w: Vec<Vec<f64>> = models.iter().map(|m| vec![0.0; m.cons.len().div_ceil(BIN)]).collect();
    for a in annots {
        let w = &mut w[a.model as usize];
        for b in a.ms as usize / BIN..(a.me as usize).div_ceil(BIN).min(w.len()) { w[b] += (a.me as usize).min((b + 1) * BIN).saturating_sub((a.ms as usize).max(b * BIN)) as f64; }
    }
    let at: BTreeMap<&str, usize> = models.iter().enumerate().map(|(i, m)| (m.id.as_str(), i)).collect();
    let base: Vec<Basis> = models.iter().map(|m| basis(m, &at)).collect();
    let proven: Vec<bool> = base.iter().map(|b| *b == Basis::Proven).collect();
    // in question: names of an order only, which come from few signs, learned names, and those that only ends or a part speak for
    let weak: Vec<bool> = models.iter().zip(&base).map(|(m, b)| matches!(b, Basis::Weak | Basis::Fair) && parent(m).is_none()).collect();
    let ask: Vec<bool> = models.iter().map(|m| !m.given() && m.period.is_none() && m.class != "Unknown" && m.class != "host" && (vague(&m.class) || parent(m).is_some() && !protein(m))).zip(&weak).map(|(a, b)| a || *b).collect();
    // a complete element of another order inside a longer one does not speak for that one
    let within = links(models, &proven, &proven, gc);
    let n = models.len();
    let mut both = models.to_vec();
    both.extend(models.iter().zip(&within).map(|(m, v)| {
        let mut m = m.clone();
        for x in v {
            let o = &models[x.b];
            if order(&o.class) != order(&m.class) && x.cover_b >= 0.8 && x.cover < 0.7 && o.cons.len() < m.cons.len() { for iv in &x.at { m.cons[iv.s as usize..iv.e as usize].fill(N); } }
        }
        m
    }));
    let near = links(&both, &(0..2 * n).map(|i| i < n && ask[i]).collect::<Vec<_>>(), &(0..2 * n).map(|i| i >= n && proven[i - n]).collect::<Vec<_>>(), gc);
    let near: Vec<Vec<Link>> = near.into_iter().take(n).map(|v| v.into_iter().map(|mut x| { x.b -= n; x }).collect()).collect();
    // superfamilies whose proteins this genome has
    let mut coded: BTreeSet<&str> = models.iter().filter(|m| protein(m)).map(|m| m.class.as_str()).collect();
    // users may call them something else
    coded.extend(models.iter().filter(|m| m.given()).flat_map(|m| &m.domains).filter(|d| d.bits >= BITS).map(|d| d.class.as_str()));
    // A name from the ends of a part, or from what a part resembles, says little by itself. Where such an element should have
    // proteins, a family of this genome has to encode them; SINEs have none, but those of 7SL and 5S RNA all share their head
    // and would resemble the proven ones.
    let heads: BTreeSet<&str> = models.iter().zip(&proven).filter(|x| *x.1 && HEADS.contains(&x.0.class.as_str())).map(|x| x.0.class.as_str()).collect();
    let bare: Vec<bool> = models.iter().zip(&base).map(|(m, b)| *b == Basis::Fair && m.ev.notes.iter().any(|n| n == PART) && match order(&m.class) {
        "SINE" => heads.contains(m.class.as_str()),
        "LTR" => false,
        _ => !coded.contains(m.class.as_str()),
    }).collect();
    let own: Vec<f64> = w.iter().map(|w| w.iter().sum()).collect();
    let mut set: Vec<(usize, Class, String)> = vec![];
    // names without proof, with the family each came from, and the bases of all that have it from there
    let mut loose: Vec<(usize, usize)> = vec![];
    let mut named = vec![0.0; n];
    for i in (0..n).filter(|&i| ask[i]) {
        let m = &models[i];
        // the signs of an end are found on true elements, too, that others carry inside them: against those only relatives
        // speak that are the same as a whole
        let near: Vec<&Link> = near[i].iter().filter(|x| !weak[i] || x.cover_b >= 0.5).collect();
        let s = shares(models, &near, &w[i]);
        let alike = s.iter().any(|x| order(x.0) == order(&m.class) && x.1.0 >= SOME);
        if vague(&m.class) || weak[i] {
            // a complete relative counts more than a stretch of a long one
            let mut v: Vec<(&str, f64, f64)> = s.iter().map(|(c, x)| (*c, x.0, x.0 * (1.0 + x.1))).collect();
            v.sort_by(|a, b| b.2.total_cmp(&a.2).then(a.0.cmp(b.0)));
            let found = v.first().copied().filter(|&(c, share, most)| {
                if share < MOST || v[1..].iter().any(|x| x.2 > most * if order(x.0) == order(c) { RIVAL } else { OTHER }) { return false; }
                if order(c) == order(&m.class) { return true; }
                // Against the order it has, one relative is not enough, which may be wrong itself; the signs of a SINE are the
                // weakest. An element known from one copy may be a composite: only as a whole does it speak for others.
                if order(&m.class) != "SINE" && near.iter().filter(|x| models[x.b].class == c).count() < 2 { return false; }
                let sound: Vec<&Link> = near.iter().copied().filter(|x| x.cover_b >= 0.5 || models[x.b].intact() != Some(1)).collect();
                shares(models, &sound, &w[i]).get(c).is_some_and(|x| x.0 >= MOST)
            });
            match found {
                Some((c, share, _)) => if c != m.class { set.push((i, c.to_string(), format!("{:.0} % of its bases resemble {c}, was {}", share * 100.0, m.class))); },
                None => if bare[i] && !alike { loose.push((i, i)); },
            }
            continue;
        }
        if alike { continue; }
        // follow the name to where it came from
        let (mut j, mut steps) = (i, 0);
        while let Basis::From(k) = base[j] { if steps > 20 { break; } j = k; steps += 1; }
        // one that is gone counts as a step, too
        let gone = base[j] == Basis::None && parent(&models[j]).is_some();
        if gone { steps += 1; }
        let keep = match base[j] { Basis::Proven => true, _ if bare[j] => false, Basis::Fair => steps <= 1, _ => steps <= 1 && coded.contains(m.class.as_str()) };
        if base[j] != Basis::Proven { named[j] += own[i]; }
        if !keep { loose.push((i, j)); }
    }
    for (i, j) in loose {
        if !bare[j] && matches!(base[j], Basis::Fair | Basis::Weak) && named[j] < TREE * own[j].max(1.0) { continue; }
        let m = &models[i];
        // an inverted repeat of its own still makes it a DNA transposon
        let left = if order(&m.class) == "DNA" && m.ev.tir_len >= TIR { "DNA/Unknown" } else { "Unknown" };
        set.push((i, left.into(), format!("name without proof, was {}", m.class)));
    }
    let lost = set.iter().filter(|x| vague(&x.1)).count();
    let n = set.len() - lost;
    for (i, c, why) in set {
        let m = &mut models[i];
        // ends and orientation of another kind of element
        if order(&c) != order(&m.class) { m.parts.clear(); }
        m.class = c;
        m.ev.notes.push(why);
    }
    (n, lost)
}

#[cfg(test)]
mod tests {
    use super::*;
    fn model(id: &str, class: &str, cons: Vec<u8>, notes: &[&str]) -> Model {
        Model { id: id.into(), class: class.into(), cons, parts: vec![(Part::Tail, 0, 9)], domains: vec![], period: None, ev: Evidence { notes: notes.iter().map(|x| x.to_string()).collect(), ..Default::default() } }
    }
    fn coded(mut m: Model) -> Model {
        m.domains = vec![Domain { name: "x".into(), class: m.class.clone(), role: "TPase".into(), s: 0, e: 300, rev: false, bits: 90.0, evalue: 1e-20, cover: 0.9 }];
        m
    }
    fn piece(model: u32, ms: u32, me: u32) -> Annot { Annot { iv: Iv::new(0, 1), rev: false, model, ms, me, score: 0, div: 0.0, copy: 0, nest: 0 } }
    fn names(m: &[Model]) -> Vec<&str> { m.iter().map(|m| m.class.as_str()).collect() }

    #[test]
    fn a_part_names_no_helitron_where_nothing_encodes_one() {
        let mut r = Rng(5);
        // bases enough that the size of the tree does not decide
        let v: Vec<Annot> = (0..50).map(|_| piece(0, 0, 2000)).chain((0..5).map(|_| piece(1, 0, 600))).collect();
        let ask = |m: &[Model]| { let mut m = m.to_vec(); settle(&mut m, &v, 0.5); m.iter().map(|m| m.class.clone()).collect::<Vec<_>>() };
        let mut m = vec![model("w", "RC/Helitron", r.seq(2000), &[PART]), model("a", "RC/Helitron", r.seq(600), &["class from part of w"])];
        assert_eq!(ask(&m), ["Unknown", "Unknown"]);
        // one protein anywhere in the genome shows that there are such elements
        m.push(coded(model("p", "RC/Helitron", r.seq(6000), &[])));
        assert_eq!(ask(&m), ["RC/Helitron"; 3]);
        // heads of tRNAs differ, those of 7SL RNA do not: with a proven one, others have to resemble it
        for (c, left) in [("SINE/tRNA", "SINE/tRNA"), ("SINE/7SL", "Unknown")] {
            let mut m = vec![model("w", c, r.seq(2000), &[PART]), model("a", c, r.seq(600), &["class from part of w"])];
            assert_eq!(ask(&m), [c; 2]);
            m.push(model("p", c, r.seq(300), &[]));
            m[2].ev.tsd_llr = 50.0;
            assert_eq!(ask(&m), [left, left, c]);
        }
    }

    #[test]
    fn a_name_follows_the_bases() {
        let mut r = Rng(1);
        let (alu, other, l1) = (r.seq(300), r.seq(900), r.seq(5000));
        let joined = [&other[..], &r.mutate(&revcomp(&alu), 0.1, 0.01)].concat();
        let n = joined.len() as u32;
        // the L1 has lost no insertion that anybody noticed: it holds an Alu, too
        let host = [&l1[..3000], &r.mutate(&alu, 0.05, 0.0)[..], &l1[3000..]].concat();
        let mut m = vec![model("a", "SINE/7SL", alu.clone(), &[]), model("j", "LINE/Unknown", joined, &["poly-A tail"]), coded(model("l", "LINE/L1", host, &[])), model("b", "SINE/7SL", r.mutate(&alu, 0.05, 0.0), &[])];
        // most copies hold the Alu only
        let mut v: Vec<Annot> = (0..50).map(|_| piece(1, n - 290, n)).collect();
        v.push(piece(1, 0, n));
        let old = m.clone();
        assert_eq!(settle(&mut m, &v, 0.5), (1, 0));
        assert_eq!(names(&m), ["SINE/7SL", "SINE/7SL", "LINE/L1", "SINE/7SL"]);
        assert!(m[1].parts.is_empty() && !m[0].parts.is_empty());
        // most hold the rest, of which nothing is known
        let mut m = old.clone();
        assert_eq!(settle(&mut m, &(0..50).map(|_| piece(1, 0, 850)).collect::<Vec<_>>(), 0.5), (0, 0));
        // one relative does not outweigh the order it has, unless that was a SINE without a head
        let mut m = old[..3].to_vec();
        assert_eq!(settle(&mut m, &v, 0.5), (0, 0));
        m[1].class = "SINE/Unknown".into();
        assert_eq!(settle(&mut m, &v, 0.5), (1, 0));
        // nor do elements known from one copy that share a part of themselves only
        let mut m = old.clone();
        for i in [0, 3] { let more = r.seq(900); m[i].cons.extend(more); m[i].ev.notes.push("intact=1".into()); }
        assert_eq!(settle(&mut m, &v, 0.5), (0, 0));
        // the user's names stay, whatever the bases say
        let mut m = old;
        m[1].ev.notes.push("given library".into());
        assert_eq!(settle(&mut m, &v, 0.5), (0, 0));
    }

    #[test]
    fn ends_alone_give_way_to_what_the_bases_are() {
        let mut r = Rng(8);
        let alu = r.seq(300);
        // called a transposon for a duplication of fixed length, but the same as two families with the head of 7SL RNA
        let same = vec![model("x", "DNA/MULE-MuDR", alu.clone(), &["MITE"]), model("a", "SINE/7SL", r.mutate(&alu, 0.05, 0.0), &[]), model("b", "SINE/7SL", r.mutate(&alu, 0.05, 0.0), &[])];
        let ask = |m: &[Model]| { let mut m = m.to_vec(); let n = m.len() as u32; settle(&mut m, &(0..30).map(|i| piece(i % n, 0, 300)).collect::<Vec<_>>(), 0.5); m[0].class.clone() };
        assert_eq!(ask(&same), "SINE/7SL");
        // one such family is not enough, and an inverted repeat with a duplication is proof
        assert_eq!(ask(&same[..2]), "DNA/MULE-MuDR");
        let mut m = same.clone();
        (m[0].ev.tir_len, m[0].ev.tsd_llr) = (30, 50.0);
        assert_eq!(ask(&m), "DNA/MULE-MuDR");
        // an element that long ones carry inside them is not one of them
        let mut m = same;
        for x in &mut m[1..] { x.cons = [r.seq(2500), x.cons.clone(), r.seq(2500)].concat(); x.class = "LTR/Gypsy".into(); *x = coded(x.clone()); }
        m[0].class = "RC/Helitron".into();
        assert_eq!(ask(&m), "RC/Helitron");
    }

    #[test]
    fn a_name_is_as_good_as_its_source() {
        let mut r = Rng(2);
        // w took its name from its end motifs only; a and b, which it does not resemble, have it from there
        let mut m = vec![model("w", "RC/Helitron", r.seq(150), &[]), model("a", "RC/Helitron", r.seq(160), &["ends as w"]), model("b", "RC/Helitron", r.seq(170), &["class from part of a"])];
        let v: Vec<Annot> = (0..30).map(|i| piece(if i == 0 { 0 } else { i % 2 + 1 }, 0, 150)).collect();
        let ask = |m: &[Model]| { let mut m = m.to_vec(); settle(&mut m, &v, 0.5); m.iter().map(|m| m.class.clone()).collect::<Vec<_>>() };
        assert_eq!(ask(&m), ["RC/Helitron", "Unknown", "Unknown"]);
        // the genome has the proteins of such elements: believed once, but not down a chain
        m.push(coded(model("p", "RC/Helitron", r.seq(6000), &[])));
        assert_eq!(ask(&m)[..3], ["RC/Helitron", "RC/Helitron", "Unknown"]);
        // proteins prove it for all; a source that is gone proves nothing
        m[0] = coded(m[0].clone());
        assert_eq!(ask(&m)[..3], ["RC/Helitron"; 3]);
        m[2].ev.notes = vec!["class from gone".into()];
        m.remove(3); m[0].domains.clear();
        assert_eq!(ask(&m)[2], "Unknown");
        // SINEs have no proteins; an inverted repeat of its own leaves the order
        let mut m = vec![model("s", "SINE/tRNA", r.seq(200), &[]), model("t", "SINE/tRNA", r.seq(200), &["class from s"]), model("d", "DNA/PIF-Harbinger", r.seq(200), &["class from gone"])];
        m[2].ev.tir_len = 40;
        assert_eq!(ask(&m), ["SINE/tRNA", "SINE/tRNA", "DNA/Unknown"]);
    }

    #[test]
    fn a_few_named_after_a_larger_family_keep_the_name() {
        let mut r = Rng(4);
        let m = vec![model("w", "RC/Helitron", r.seq(150), &[]), model("a", "RC/Helitron", r.seq(160), &["ends as w"]), model("b", "RC/Helitron", r.seq(170), &["ends as gone"])];
        let ask = |k: usize| { let mut m = m.clone(); settle(&mut m, &(0..k + 10).map(|i| piece(if i < 5 { 0 } else if i < 10 { 2 } else { 1 }, 0, 150)).collect::<Vec<_>>(), 0.5); m.iter().map(|m| m.class.clone()).collect::<Vec<_>>() };
        assert_eq!(ask(49), ["RC/Helitron", "RC/Helitron", "Unknown"]);
        assert_eq!(ask(50), ["RC/Helitron", "Unknown", "Unknown"]);
    }

    #[test]
    fn superfamilies_that_are_alike_leave_the_order() {
        let mut r = Rng(5);
        let l = r.seq(3000);
        let ask = |k: usize| {
            let mut m = vec![coded(model("i", "LINE/I", l.clone(), &[])), coded(model("t", "LINE/Tad1", l[..k].to_vec(), &[])), model("x", "LINE/Unknown", l[..2000].to_vec(), &[])];
            settle(&mut m, &[piece(2, 0, 2000)], 0.5);
            m[2].class.clone()
        };
        assert_eq!((ask(1900).as_str(), ask(600).as_str()), ("LINE/Unknown", "LINE/I"));
    }

    #[test]
    fn words_of_the_user_that_say_nothing_name_nobody() {
        let mut r = Rng(6);
        let s = r.seq(1200);
        let ask = |c: &str| {
            let mut u = model("u", c, s.clone(), &["given library"]);
            u.domains = coded(model("h", "RC/Helitron", vec![], &[])).domains;
            let mut m = vec![u, model("x", "LTR/Unknown", s.clone(), &[]), model("w", "RC/Helitron", r.clone().seq(150), &[]), model("y", "RC/Helitron", Rng(7).seq(150), &["ends as w"])];
            settle(&mut m, &(0..20).map(|i| piece((i + 1).min(3), 0, 150)).collect::<Vec<_>>(), 0.5);
            // the proteins of a family count, whatever the user calls it
            assert_eq!(m[3].class, "RC/Helitron");
            m[1].class.clone()
        };
        for c in ["LTR/unknown", "LTR", "unknown", "Unspecified", "Simple_repeat", "tRNA", "LTR/Gypsy?", ""] { assert_eq!(ask(c), "LTR/Unknown", "{c}"); }
        assert_eq!(ask("LTR/Gypsy"), "LTR/Gypsy");
    }

    #[test]
    fn families_that_name_each_other_end() {
        let mut r = Rng(3);
        let mut m = vec![model("a", "DNA/hAT", r.seq(200), &["ends as b"]), model("b", "DNA/hAT", r.seq(200), &["class from a"]), model("c", "DNA/hAT", vec![0; 5], &["class from c"])];
        assert_eq!(settle(&mut m, &[], 0.5), (0, 3));
    }
}
