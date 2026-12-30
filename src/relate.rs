//! Class transfer between related families: a non-autonomous or unclassified family that shares
//! sequence with a classified one belongs to the same class.

use crate::align::Scoring;
use crate::family::*;
use crate::index::KmerIndex;
use crate::seq::*;
use crate::types::*;
use rayon::prelude::*;

/// A relation between two models: `a` aligns over `cover` of its length to model `b`, which takes
/// part with `cover_b` of its own; `at` lists the aligned stretches of `a`.
#[derive(Clone, Debug)]
pub struct Link { pub b: usize, pub score: i32, pub bases: u32, pub cover: f32, pub cover_b: f32, pub at: Vec<Iv> }

/// Significant similarities of each model in `query` to the models flagged in `target`.
pub fn links(models: &[Model], query: &[bool], target: &[bool], gc: f64) -> Vec<Vec<Link>> {
    let tid: Vec<usize> = (0..models.len()).filter(|&i| target[i] && models[i].cons.len() >= 40).collect();
    if tid.is_empty() { return vec![vec![]; models.len()]; }
    let g = Genome::from_seqs(&tid.iter().map(|&i| (String::new(), models[i].cons.clone())).collect::<Vec<_>>());
    let ix = KmerIndex::build(&g, 9, None);
    let f = Finder { g: &g, ix: &ix, sc: Scoring::new(0.22, gc) };
    let so = SearchOpts { max_evalue: 1e-6, min_score: 200, max_seeds: usize::MAX, ..Default::default() };
    (0..models.len()).into_par_iter().map(|i| {
        if !query[i] { return vec![]; }
        let n = models[i].cons.len() as f32;
        let mut by: std::collections::BTreeMap<usize, (i32, u32, u32, Vec<Iv>)> = Default::default();
        for c in f.search(&models[i].cons, None, &so).0 {
            let j = tid[g.seq_of(c.iv.s)];
            if j == i { continue; }
            let e = by.entry(j).or_default();
            e.0 += c.score; e.1 += c.qe - c.qs; e.2 += c.iv.len(); e.3.push(Iv::new(c.qs, c.qe));
        }
        let mut v: Vec<Link> = by.into_iter().map(|(b, (score, bases, other, at))| Link { b, score, bases, cover: (bases as f32 / n).min(1.0), cover_b: (other as f32 / models[b].cons.len() as f32).min(1.0), at }).collect();
        v.sort_by_key(|l| (-l.score, l.b));
        v
    }).collect()
}

/// Whether a class still lacks its superfamily ("Unknown", "LTR/Unknown", ...).
pub fn vague(c: &str) -> bool { c.ends_with("Unknown") }

/// Note of a class learned from a relative, followed by its name.
pub const LEARNED: &str = "class from ";
/// Goes before that name if only a small part of the relative is alike.
const SMALL: &str = "part of ";
/// The family that a note says a name came from.
pub fn source(note: &str) -> Option<&str> {
    let x = note.strip_prefix("ends as ").or_else(|| note.strip_prefix(LEARNED).filter(|x| !x.starts_with("the ")))?;
    Some(x.strip_prefix(SMALL).unwrap_or(x))
}

/// Give families new names, in their notes about each other, too.
pub fn rename<'a>(models: impl Iterator<Item = &'a mut Model>, new: &dyn Fn(&str) -> Option<String>) {
    for m in models {
        if let Some(x) = new(&m.id) { m.id = x; }
        for n in &mut m.ev.notes {
            let Some((len, x)) = source(n).and_then(|x| Some((x.len(), new(x)?))) else { continue };
            n.truncate(n.len() - len);
            n.push_str(&x);
        }
    }
}

/// Note of a family that `ltrclass::dissect` named after one of its parts.
pub const PART: &str = "class from the part with most copies";

/// Whether what gave a family its class can be named, so that the class may pass to others. A name learned
/// from a relative counts if most of that relative is alike, it was accepted (`sure`) and is a witness itself, for
/// errors spread along chains that begin with a doubtful family or with a remnant of another element in a long one. An LTR element or LINE without a protein that explains its
/// superfamily is none if it has lost an insertion or was named after one of its parts: it may bear the name of
/// what was cut out, or of its neighbour.
fn witness(models: &[Model], mut i: usize, sure: f32) -> bool {
    let order = |c: &str| c.split('/').next().unwrap_or("").to_string();
    for _ in 0..8 {
        let m = &models[i];
        if vague(&m.class) || m.class == "host" { return false; }
        if m.given() { return true; }
        let note = |f: &dyn Fn(&str) -> bool| m.ev.notes.iter().any(|n| f(n));
        let Some(from) = m.ev.notes.iter().filter_map(|n| n.strip_prefix(LEARNED)).find(|n| !n.starts_with("the ")) else {
            let own = order(&m.class);
            let coded = !["LTR", "LINE"].contains(&own.as_str()) || m.intact().is_some() || m.domains.iter().any(|d| order(&d.class) == own);
            return coded || !note(&|n| n.starts_with("removed insertion") || n.contains(" bp ") && n.ends_with("removed") || n == PART);
        };
        match models.iter().position(|x| x.id == from) {
            Some(j) if models[j].ev.confidence >= sure && models[j].class == m.class => i = j,
            _ => return false,
        }
    }
    false
}

/// Give models without a (full) class the class of the classified models they resemble, when those
/// agree and one of them is a witness; the others can only object. Stretches in `doubt` (one list per
/// model, or none at all) are no evidence, nor are those of a newly classified model that its relatives do
/// not share. A known order ("LTR/Unknown") is only ever refined. Classes spread through at most `rounds`
/// relatives.
pub fn transfer(models: &mut [Model], doubt: &[Vec<Iv>], gc: f64, sure: f32, rounds: usize) -> usize {
    let mut n = 0;
    let mut doubt = doubt.to_vec();
    doubt.resize(models.len(), vec![]);
    for _ in 0..rounds {
        // a gene may hold a transposon, which is no gene for that
        let known: Vec<bool> = models.iter().map(|m| !vague(&m.class) && m.class != "host").collect();
        let unk: Vec<bool> = models.iter().map(|m| vague(&m.class)).collect();
        // stretches that may not testify are blanked out while models are compared
        let hidden: Vec<usize> = (0..models.len()).filter(|&i| known[i] && !doubt[i].is_empty()).collect();
        let whole: Vec<Vec<u8>> = hidden.iter().map(|&i| models[i].cons.clone()).collect();
        for &i in &hidden { for iv in &doubt[i] { models[i].cons[iv.s as usize..iv.e as usize].fill(N); } }
        let l = links(models, &unk, &known, gc);
        for (&i, c) in hidden.iter().zip(whole) { models[i].cons = c; }
        let mut set: Vec<(usize, Class, String, Vec<Iv>)> = vec![];
        for (i, v) in l.iter().enumerate() {
            if !unk[i] || v.is_empty() { continue; }
            let mut votes: std::collections::BTreeMap<&str, i64> = Default::default();
            let note = |m: &Model, k: &str| m.ev.notes.iter().find_map(|n| n.strip_prefix(k).map(str::to_string));
            // Copia elements that use a complete tRNA as primer use that of methionine
            let primer = note(&models[i], "pbs=").is_some_and(|p| !p.contains("Met"));
            // an element known from one copy may be a composite: only as a whole does it speak for others
            let fit = |x: &Link| { let m = &models[x.b]; (match note(m, "intact=").as_deref() { Some("1") => x.cover_b >= 0.5 && !m.ev.notes.iter().any(|n| n.starts_with("insertion of")), _ => true }) && !(primer && m.class.contains("Copia")) };
            let order = models[i].class.strip_suffix("Unknown").unwrap_or("");
            let good: Vec<&Link> = v.iter().filter(|x| (x.cover >= 0.5 || (order.is_empty() && x.cover >= 0.3 && x.bases >= 400)) && models[x.b].class.starts_with(order) && fit(x)).collect();
            for x in &good { *votes.entry(&models[x.b].class).or_default() += x.score as i64; }
            let tot: i64 = votes.values().sum();
            let Some((c, s)) = votes.into_iter().max_by_key(|x| x.1) else { continue };
            if s * 10 < tot * 7 { continue; }
            // a whole element of another kind inside makes this a composite, whose name would be a guess
            if order.is_empty() && v.iter().any(|x| x.cover_b >= 0.8 && x.cover < 0.8 && models[x.b].class != c) { continue; }
            let Some(x) = good.iter().find(|x| models[x.b].class == c && witness(models, x.b, sure)) else { continue };
            // what lies between and beside the shared stretches remains unknown
            let (mut at, mut rest) = (0, vec![]);
            for iv in merge(good.iter().filter(|x| models[x.b].class == c).flat_map(|x| x.at.clone()).collect(), 50) { if iv.s > at { rest.push(Iv::new(at, iv.s)); } at = iv.e; }
            let end = models[i].cons.len() as u32;
            if at < end { rest.push(Iv::new(at, end)); }
            set.push((i, c.to_string(), format!("{LEARNED}{}{}", if x.cover_b < 0.5 { SMALL } else { "" }, models[x.b].id), rest));
        }
        if set.is_empty() { break; }
        n += set.len();
        for (i, c, why, rest) in set { models[i].class = c; models[i].ev.notes.push(why); doubt[i] = rest; }
    }
    n
}

#[cfg(test)]
mod tests {
    use super::*;
    fn model(id: &str, class: &str, cons: Vec<u8>) -> Model { Model { id: id.into(), class: class.into(), cons, parts: vec![], domains: vec![], ev: Evidence::default(), period: None } }
    fn protein(class: &str) -> Domain { Domain { name: "RT".into(), class: class.into(), role: "RT".into(), s: 0, e: 300, rev: false, bits: 90.0, evalue: 1e-20, cover: 0.9 } }
    #[test]
    fn class_follows_similarity() {
        let mut r = Rng(1);
        let (a, b) = (r.seq(3000), r.seq(3000));
        let d = r.mutate(&revcomp(&a[..500]), 0.12, 0.01);
        let mut chain = d[300..].to_vec();
        chain.extend(r.seq(300));
        let x = r.seq(600);
        let mut m = vec![model("a", "DNA/hAT", a), model("b", "LTR/Gypsy", b), model("d", "Unknown", d), model("x", "Unknown", x)];
        assert_eq!(transfer(&mut m, &[], 0.5, 0.0, 1), 1);
        m[1].domains = vec![protein("LTR/Gypsy")];
        m.push(model("l", "LTR/Unknown", r.mutate(&m[1].cons[100..900].to_vec(), 0.1, 0.01)));
        m.push(model("w", "LTR/Unknown", r.mutate(&m[0].cons[100..900].to_vec(), 0.1, 0.01)));
        assert_eq!(transfer(&mut m, &[], 0.5, 0.0, 1), 1);
        assert_eq!((m[4].class.as_str(), m[5].class.as_str()), ("LTR/Gypsy", "LTR/Unknown"));
        assert_eq!((m[2].class.as_str(), m[3].class.as_str()), ("DNA/hAT", "Unknown"));
        // most of it resembles one class, but all of another element lies inside
        let small = r.seq(200);
        m.push(model("s", "DNA/TcMar", small.clone()));
        m.push(model("c", "Unknown", [m[0].cons[..400].to_vec(), small].concat()));
        assert_eq!((transfer(&mut m, &[], 0.5, 0.0, 1), m[7].class.as_str()), (0, "Unknown"));
    }

    #[test]
    fn only_shared_parts_speak_for_a_class() {
        // x is known by its first part; y resembles the other one; z what a composite holds
        let mut r = Rng(4);
        let (a, b, c) = (r.seq(1500), r.seq(900), r.seq(900));
        let x = [r.mutate(&a[..1000], 0.1, 0.005), b.clone()].concat();
        let host = [&c[..], &a[..]].concat();
        let mut m = vec![model("h", "DNA/hAT", host), model("x", "Unknown", x), model("y", "Unknown", r.mutate(&b, 0.1, 0.005)), model("z", "Unknown", r.mutate(&c, 0.1, 0.005))];
        assert_eq!(transfer(&mut m, &[vec![Iv::new(0, 900)]], 0.5, 0.0, 1), 1);
        assert_eq!(m.iter().map(|m| m.class.as_str()).collect::<Vec<_>>(), ["DNA/hAT", "DNA/hAT", "Unknown", "Unknown"]);
        assert!(m.iter().all(|m| m.cons.iter().all(|&c| c < 4)));
    }

    #[test]
    fn a_gene_with_a_mite_in_it_does_not_make_the_mite_a_gene() {
        let mut r = Rng(9);
        let mite = r.seq(400);
        let gene = [r.seq(2000), r.mutate(&mite, 0.08, 0.0), r.seq(1500)].concat();
        let mut m = vec![model("g", "host", gene), model("mite", "Unknown", mite)];
        m[1].ev.independent = 500; m[1].ev.confidence = 1.0;
        transfer(&mut m, &[], 0.5, 0.0, 1);
        assert_eq!(m[1].class, "Unknown");
    }

    #[test]
    fn bare_orders_are_refined() {
        let mut r = Rng(10);
        let a = r.seq(3000);
        let mut m = vec![model("a", "LINE/L1", a.clone()), model("b", "LINE/Unknown", r.mutate(&a[1000..2500], 0.08, 0.0)), model("c", "Unknown", r.mutate(&a[1200..2300], 0.08, 0.0))];
        m[0].domains = vec![protein("LINE/L1")];
        transfer(&mut m, &[], 0.5, 0.0, 1);
        assert_eq!(m[1].class, "LINE/L1");
    }

    #[test]
    fn a_name_passes_on_only_from_those_that_can_prove_it() {
        let mut r = Rng(12);
        let (a, b) = (r.seq(1200), r.seq(900));
        // x resembles a at first; y resembles one half of x or the other
        let x = [r.mutate(&a[400..], 0.08, 0.0), b[..600].to_vec()].concat();
        let chain = || vec![model("a", "DNA/hAT", a.clone()), model("x", "Unknown", x.clone()), model("y", "Unknown", [&x[300..800], &b[..100]].concat())];
        let named = |m: &[Model]| m.iter().map(|m| m.class.clone()).collect::<Vec<_>>();
        // a name goes down a chain only if the family at its head was accepted
        for (sure, note, last) in [(1.0, "class from a", "DNA/hAT"), (0.2, "class from a", "Unknown"), (1.0, "class from part of a", "Unknown")] {
            let mut m = chain();
            m[0].ev.confidence = sure;
            m[1].ev.confidence = 1.0;
            m[2].cons = [&r.mutate(&x[790..], 0.02, 0.0)[..], &b[600..900]].concat();
            m[1].class = "DNA/hAT".into();
            m[1].ev.notes = vec![note.into()];
            transfer(&mut m, &[], 0.5, 0.5, 1);
            assert_eq!(named(&m)[2], last);
        }
        // a small part of a long relative may be a remnant of another element in it: a name learned from it stays
        let mut m = chain();
        m[0].cons.extend(r.seq(4000));
        transfer(&mut m, &[], 0.5, 0.0, 1);
        assert_eq!(m[1].ev.notes, ["class from part of a"]);
        // the part of x that a does not share says nothing about y
        let mut m = chain();
        m[2].cons = r.mutate(&b[..600], 0.08, 0.0);
        transfer(&mut m, &[], 0.5, 0.0, 3);
        assert_eq!(named(&m), ["DNA/hAT", "DNA/hAT", "Unknown"]);
    }

    #[test]
    fn an_insertion_that_is_gone_leaves_no_name() {
        let mut r = Rng(13);
        let a = r.seq(1200);
        let base = vec![model("a", "LINE/L2", a.clone()), model("z", "Unknown", r.mutate(&a[300..1100], 0.08, 0.0))];
        let ask = |f: &dyn Fn(&mut Vec<Model>)| { let mut m = base.clone(); f(&mut m); transfer(&mut m, &[], 0.5, 0.0, 1); m[1].class.clone() };
        let gone = |m: &mut Vec<Model>| m[0].ev.notes.push("insertion of 900 bp removed".into());
        assert_eq!(ask(&|_| ()), "LINE/L2");
        assert_eq!(ask(&|m| gone(m)), "Unknown");
        assert_eq!(ask(&|m| m[0].ev.notes.push(PART.into())), "Unknown");
        assert_eq!(ask(&|m| { gone(m); m[0].domains = vec![protein("LINE/L2")]; }), "LINE/L2");
        assert_eq!(ask(&|m| { gone(m); m[0].ev.notes.push("given library".into()); }), "LINE/L2");
        // it can still object to another name
        let mut other = model("l", "LTR/ERVL", r.mutate(&a, 0.02, 0.0));
        other.domains = vec![protein("LTR/ERVL")];
        assert_eq!(ask(&|m| m.push(other.clone())), "Unknown");
    }

    #[test]
    fn new_names_are_known_to_all() {
        let m = |id: &str, notes: &[&str]| Model { id: id.into(), class: "DNA/hAT".into(), cons: vec![], parts: vec![], domains: vec![], period: None, ev: Evidence { notes: notes.iter().map(|x| x.to_string()).collect(), ..Default::default() } };
        let mut v = vec![m("D5", &["class from the ends of the LTRs"]), m("D7", &["ends as D5", "class from D55"]), m("D8", &["poly-A tail", "class from part of D5"])];
        rename(v.iter_mut(), &|x| (x == "D5").then(|| "D5_2".into()));
        assert_eq!(v.iter().map(|m| m.id.as_str()).collect::<Vec<_>>(), ["D5_2", "D7", "D8"]);
        assert_eq!(v.iter().flat_map(|m| m.ev.notes.clone()).collect::<Vec<_>>(), ["class from the ends of the LTRs", "ends as D5_2", "class from D55", "poly-A tail", "class from part of D5_2"]);
    }
}
