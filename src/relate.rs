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

/// Whether a family shows by itself what it is, so that its class may pass to others. One named after a
/// relative does not: along a chain of relatives errors only grow. Nor does an LTR element or LINE whose
/// superfamily no protein in it explains: it may be the name of an insertion that has been cut out.
fn witness(m: &Model) -> bool {
    let order = |c: &str| c.split('/').next().unwrap_or("").to_string();
    let own = order(&m.class);
    let learned = m.ev.notes.iter().any(|n| n.starts_with("class from ") && !n.starts_with("class from the "));
    let coded = !["LTR", "LINE"].contains(&own.as_str()) || m.intact().is_some() || m.domains.iter().any(|d| order(&d.class) == own);
    !vague(&m.class) && !learned && coded
}

/// Give models without a (full) class the class of the classified models they resemble, when those
/// agree and one of them is a witness; the others can only object. Stretches in `doubt` (one list per
/// model, or none at all) are no evidence. A known order ("LTR/Unknown") is only ever refined.
pub fn transfer(models: &mut [Model], doubt: &[Vec<Iv>], gc: f64) -> usize {
    // a gene may hold a transposon, which is no gene for that
    let known: Vec<bool> = models.iter().map(|m| !vague(&m.class) && m.class != "host").collect();
    let unk: Vec<bool> = models.iter().map(|m| vague(&m.class)).collect();
    // stretches that may not testify are blanked out while models are compared
    let hidden: Vec<usize> = (0..models.len()).filter(|&i| known[i] && doubt.get(i).is_some_and(|d| !d.is_empty())).collect();
    let whole: Vec<Vec<u8>> = hidden.iter().map(|&i| models[i].cons.clone()).collect();
    for &i in &hidden { for iv in &doubt[i] { models[i].cons[iv.s as usize..iv.e as usize].fill(N); } }
    let l = links(models, &unk, &known, gc);
    for (&i, c) in hidden.iter().zip(whole) { models[i].cons = c; }
    let mut set: Vec<(usize, Class, String)> = vec![];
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
        let Some(x) = good.iter().find(|x| models[x.b].class == c && witness(&models[x.b])) else { continue };
        set.push((i, c.to_string(), format!("class from {}", models[x.b].id)));
    }
    let n = set.len();
    for (i, c, why) in set { models[i].class = c; models[i].ev.notes.push(why); }
    n
}

/// The class that a stretch of a consensus has as an element of its own, and the family that shows it:
/// what families say that lie in it with most of their length. Longer relatives may only hold the same
/// element.
pub fn element(models: &[Model], stretch: &[Link]) -> Option<(Class, usize)> {
    let v: Vec<&Link> = stretch.iter().filter(|x| x.cover >= 0.5 && x.cover_b >= 0.5 && witness(&models[x.b])).collect();
    let mut votes: std::collections::BTreeMap<&str, i64> = Default::default();
    for x in &v { *votes.entry(&models[x.b].class).or_default() += x.score as i64; }
    let tot: i64 = votes.values().sum();
    let (c, s) = votes.into_iter().max_by_key(|x| x.1)?;
    (s * 10 >= tot * 7).then(|| (c.to_string(), v.iter().find(|x| models[x.b].class == c).unwrap().b))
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
        assert_eq!(transfer(&mut m, &[], 0.5), 1);
        m[1].domains = vec![protein("LTR/Gypsy")];
        m.push(model("l", "LTR/Unknown", r.mutate(&m[1].cons[100..900].to_vec(), 0.1, 0.01)));
        m.push(model("w", "LTR/Unknown", r.mutate(&m[0].cons[100..900].to_vec(), 0.1, 0.01)));
        assert_eq!(transfer(&mut m, &[], 0.5), 1);
        assert_eq!((m[4].class.as_str(), m[5].class.as_str()), ("LTR/Gypsy", "LTR/Unknown"));
        assert_eq!((m[2].class.as_str(), m[3].class.as_str()), ("DNA/hAT", "Unknown"));
        // most of it resembles one class, but all of another element lies inside
        let small = r.seq(200);
        m.push(model("s", "DNA/TcMar", small.clone()));
        m.push(model("c", "Unknown", [m[0].cons[..400].to_vec(), small].concat()));
        assert_eq!((transfer(&mut m, &[], 0.5), m[7].class.as_str()), (0, "Unknown"));
    }

    #[test]
    fn only_shared_parts_speak_for_a_class() {
        // x is known by its first part; y resembles the other one; z what a composite holds
        let mut r = Rng(4);
        let (a, b, c) = (r.seq(1500), r.seq(900), r.seq(900));
        let x = [r.mutate(&a[..1000], 0.1, 0.005), b.clone()].concat();
        let host = [&c[..], &a[..]].concat();
        let mut m = vec![model("h", "DNA/hAT", host), model("x", "Unknown", x), model("y", "Unknown", r.mutate(&b, 0.1, 0.005)), model("z", "Unknown", r.mutate(&c, 0.1, 0.005))];
        assert_eq!(transfer(&mut m, &[vec![Iv::new(0, 900)]], 0.5), 1);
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
        transfer(&mut m, &[], 0.5);
        assert_eq!(m[1].class, "Unknown");
    }

    #[test]
    fn bare_orders_are_refined() {
        let mut r = Rng(10);
        let a = r.seq(3000);
        let mut m = vec![model("a", "LINE/L1", a.clone()), model("b", "LINE/Unknown", r.mutate(&a[1000..2500], 0.08, 0.0)), model("c", "Unknown", r.mutate(&a[1200..2300], 0.08, 0.0))];
        m[0].domains = vec![protein("LINE/L1")];
        transfer(&mut m, &[], 0.5);
        assert_eq!(m[1].class, "LINE/L1");
    }

    #[test]
    fn a_name_passes_on_only_from_those_that_show_it() {
        let mut r = Rng(12);
        let (a, b) = (r.seq(1200), r.seq(900));
        // y resembles the second half of x, which resembles a
        let x = [r.mutate(&a[400..], 0.08, 0.0), b[..600].to_vec()].concat();
        let mut m = vec![model("a", "DNA/hAT", a.clone()), model("x", "Unknown", x), model("y", "Unknown", r.mutate(&b[..600], 0.08, 0.0))];
        for _ in 0..2 { transfer(&mut m, &[], 0.5); }
        assert_eq!(m.iter().map(|m| m.class.as_str()).collect::<Vec<_>>(), ["DNA/hAT", "DNA/hAT", "Unknown"]);
        // the protein that gave the superfamily went with an insertion
        let mut m = vec![model("a", "LINE/L2", a.clone()), model("z", "Unknown", r.mutate(&a[300..1100], 0.08, 0.0))];
        assert_eq!(transfer(&mut m, &[], 0.5), 0);
        m[0].domains = vec![protein("LINE/L2")];
        assert_eq!((transfer(&mut m, &[], 0.5), m[1].class.as_str()), (1, "LINE/L2"));
        // a relative that may not testify can still object
        m[1].class = "Unknown".into();
        m[1].ev.notes.clear();
        m.push(model("l", "LTR/ERVL", r.mutate(&a, 0.02, 0.0)));
        assert_eq!(transfer(&mut m, &[], 0.5), 0);
    }
}
