//! Superfamilies of LTR elements beyond what proteins say. Two tasks: models that contain other
//! elements are taken apart, so that every part has the class of what it is; and elements without
//! proteins are compared with the classified ones of the same genome.

use crate::family::Copy;
use crate::{ltr, protein};
use crate::relate::{links, vague};
use crate::seq::*;
use crate::types::*;

fn order(c: &str) -> &str { c.split('/').next().unwrap_or("") }
/// Copies behind an LTR model's structure, if it is one.
fn intact(m: &Model) -> Option<u32> { m.ev.notes.iter().find_map(|n| n.strip_prefix("intact=")).and_then(|n| n.parse().ok()) }

/// Positions of a consensus that most copies on one side do not cross, and the share that does.
fn joints(copies: &[Copy], n: usize) -> Vec<(usize, f32)> {
    const REACH: i64 = 50;
    const APART: usize = 100;
    if n < 300 { return vec![]; }
    // copies reaching a position from the left, from the right, and running across
    let mut d = vec![[0i32; 3]; n + 2];
    let mut add = |k: usize, s: i64, e: i64| { let (s, e) = (s.clamp(0, n as i64 + 1), e.clamp(0, n as i64 + 1)); if e > s { d[s as usize][k] += 1; d[e as usize][k] -= 1; } };
    for c in copies {
        let (s, e) = (c.qs as i64, c.qe as i64);
        add(0, s + REACH, e + REACH);
        add(1, s - REACH, e - REACH);
        add(2, s + REACH, e - REACH);
    }
    let mut t = [0i32; 3];
    let mut v: Vec<(i32, usize, bool, f32)> = vec![];
    for (p, x) in d.iter().enumerate().take(n - 100) {
        for k in 0..3 { t[k] += x[k]; }
        let most = t[0].max(t[1]);
        if p >= 100 && most >= 4 && t[2] * 2 <= most { v.push((most - t[2], p, t[1] > t[0], t[2] as f32 / most as f32)); }
    }
    v.sort_by_key(|x| (-x.0, x.1));
    let mut o: Vec<(usize, f32)> = vec![];
    for (_, p, start, cross) in v {
        if o.iter().any(|x| x.0.abs_diff(p) < APART) { continue; }
        // where most of them stop
        let mut e: Vec<usize> = copies.iter().map(|c| if start { c.qs } else { c.qe } as usize).filter(|x| x.abs_diff(p) <= REACH as usize).collect();
        e.sort_unstable();
        let p = e.get(e.len() / 2).copied().unwrap_or(p);
        if o.iter().all(|x| x.0.abs_diff(p) >= APART) && p >= APART && p + APART <= n { o.push((p, cross)); }
    }
    o.sort_by_key(|x| x.0);
    o
}

/// Share of copies running across a joint below which its sides are taken for different elements.
const JOINED: f32 = 0.15;

/// A part of a model between two joints. `cross` is the share of copies running on into the next part, `coded` whether proteins gave the class.
struct Seg { m: usize, s: u32, e: u32, class: Option<Class>, cross: f32, coded: bool }

/// Take models apart where parts of different classes meet at places that copies do not cross: such
/// a model is one rare copy of an element with others inside. The class of a part comes from its own
/// proteins or from the parts of other models that it resembles, so that a composite is no witness
/// for another. Families without a class get that of the part most of their copies cover. Parts of another class than the model become models of their own, appended with their
/// indices starting at the former length. Returns the indices of the models they were cut from, and
/// for every model the stretches that nothing connects with its class: they stay, but should not
/// speak for relatives.
pub fn dissect(models: &mut Vec<Model>, copies: &[Vec<Copy>], gc: f64) -> (Vec<usize>, Vec<Vec<Iv>>) {
    let mut segs: Vec<Seg> = vec![];
    for (i, m) in models.iter().enumerate() {
        let n = m.cons.len() as u32;
        let whole = m.period.is_some() || m.class == "host";
        let j = if whole { vec![] } else { joints(&copies[i], n as usize) };
        let at: Vec<u32> = std::iter::once(0).chain(j.iter().map(|x| x.0 as u32)).chain([n]).collect();
        // where each domain counts: at the middle of the best one at its place
        let mids: Vec<u32> = if j.is_empty() { vec![] } else { m.domains.iter().map(|d| {
            let b = m.domains.iter().filter(|b| b.e.min(d.e).saturating_sub(b.s.max(d.s)) * 2 >= (d.e - d.s).min(b.e - b.s)).max_by(|a, b| a.bits.total_cmp(&b.bits).then(b.s.cmp(&a.s))).unwrap_or(d);
            (b.s + b.e) / 2
        }).collect() };
        // without proteins it was the ends that gave the class
        let by_ends = m.class != "Unknown" && !m.class.starts_with("LTR") && !m.domains.iter().any(|d| d.class == m.class);
        for (k, w) in at.windows(2).enumerate() {
            let edge = by_ends && (k == 0 || k + 2 == at.len());
            let class = if edge { Some(m.class.clone()) } else if at.len() == 2 { (!vague(&m.class)).then(|| m.class.clone()) } else {
                let d: Vec<Domain> = m.domains.iter().zip(&mids).filter(|x| (w[0]..w[1]).contains(x.1)).map(|x| x.0.clone()).collect();
                protein::classify(&d, (w[1] - w[0]) as usize).filter(|(c, p, _)| *p >= 0.5 && (c.contains('/') || c == "Pararetrovirus") && !vague(c)).map(|x| x.0)
            };
            let coded = class.is_some() && !edge;
            segs.push(Seg { m: i, s: w[0], e: w[1], class, coded, cross: j.get(k).map_or(0.0, |x| x.1) });
        }
    }
    let as_models: Vec<Model> = segs.iter().map(|x| Model { id: String::new(), class: String::new(), cons: models[x.m].cons[x.s as usize..x.e as usize].to_vec(), parts: vec![], domains: vec![], ev: Evidence::default(), period: None }).collect();
    let split: Vec<bool> = (0..segs.len()).map(|i| (i > 0 && segs[i - 1].m == segs[i].m) || segs.get(i + 1).is_some_and(|x| x.m == segs[i].m)).collect();
    // short similarities count when they confirm what the model says
    for _ in 0..3 {
        let ask: Vec<bool> = segs.iter().zip(&split).map(|(x, s)| *s && x.class.is_none()).collect();
        let tell: Vec<bool> = segs.iter().map(|x| x.class.as_deref().is_some_and(|c| !vague(c) && c != "host")).collect();
        let l = links(&as_models, &ask, &tell, gc);
        let mut set = vec![];
        for (i, v) in l.iter().enumerate() {
            let mut votes: std::collections::BTreeMap<&str, i64> = Default::default();
            for x in v.iter().filter(|x| segs[x.b].m != segs[i].m && (x.cover >= 0.5 || x.bases >= 400 || segs[x.b].class.as_ref() == Some(&models[segs[i].m].class))) { *votes.entry(segs[x.b].class.as_deref().unwrap_or("")).or_default() += x.score as i64; }
            let tot: i64 = votes.values().sum();
            if let Some((c, s)) = votes.into_iter().max_by_key(|x| x.1) { if s * 10 >= tot * 7 { set.push((i, c.to_string())); } }
        }
        if set.is_empty() { break; }
        for (i, c) in set { segs[i].class = Some(c); }
    }
    // unclassified parts belong to the neighbour with which most copies connect them; but where all
    // that is known is a pair of LTRs, that is what they are
    let mut j: Vec<usize> = (0..segs.len()).filter(|&i| split[i] && segs.get(i + 1).is_some_and(|x| x.m == segs[i].m) && segs[i].cross >= JOINED).collect();
    j.sort_by(|&a, &b| segs[b].cross.total_cmp(&segs[a].cross).then(a.cmp(&b)));
    let spreads = |i: usize, segs: &[Seg]| {
        let c = segs[i].class.as_ref().xor(segs[i + 1].class.as_ref());
        c.is_some_and(|c| models[segs[i].m].class != "LTR/Unknown" || c.starts_with("LTR"))
    };
    while let Some(&i) = j.iter().find(|&&i| spreads(i, &segs)) {
        let c = segs[i].class.clone().or(segs[i + 1].class.clone());
        segs[i].class = c.clone();
        segs[i + 1].class = c;
    }
    let mut from = vec![];
    let mut doubt: Vec<Vec<Iv>> = vec![vec![]; models.len()];
    let mut at = segs.len();
    while at > 0 {
        let hi = at;
        let i = segs[at - 1].m;
        while at > 0 && segs[at - 1].m == i { at -= 1; }
        let v = &segs[at..hi];
        let c = models[i].class.clone();
        if v.len() < 2 || c == "host" { continue; }
        if c == "Unknown" {
            // most of its copies are copies of one part, and what that is they are
            let mut w: std::collections::BTreeMap<Option<&Class>, u64> = Default::default();
            for x in v { *w.entry(x.class.as_ref()).or_default() += copies[i].iter().map(|c| c.qe.min(x.e).saturating_sub(c.qs.max(x.s)) as u64).sum::<u64>(); }
            let tot: u64 = w.values().sum();
            if let Some((Some(c), n)) = w.into_iter().max_by_key(|x| x.1) { if n * 10 >= tot * 7 {
                models[i].class = c.clone();
                models[i].ev.notes.push("class from the part with most copies".into());
                doubt[i] = v.iter().filter(|x| x.class.as_ref() != Some(c)).map(|x| Iv::new(x.s, x.e)).collect();
            } }
            continue;
        }
        // something has to be left that is what the model says it is
        if !vague(&c) && !v.iter().any(|x| x.class.as_deref() == Some(&c)) { continue; }
        doubt[i] = v.iter().filter(|x| x.class.is_none() || !vague(&c) && x.class.as_ref() != Some(&c)).map(|x| Iv::new(x.s, x.e)).collect();
        // several intact copies prove that it all belongs together, whatever it is
        if intact(&models[i]).is_some_and(|x| x >= 3) { continue; }
        let other = |x: &Seg| x.class.as_ref().is_some_and(|k| if vague(&c) || !k.contains('/') { order(k) != order(&c) } else { *k != c });
        // copied from few places as a whole, unlike models grown from many copies, which only proteins
        // show to be composite
        let inside = models[i].ev.notes.iter().any(|n| n.starts_with("from inside"));
        let rare = intact(&models[i]).is_some();
        let mut k = 0;
        let mut cuts: Vec<(u32, u32, Class)> = vec![];
        while k < v.len() {
            // the end of a stretch of one class, with shorter unclassified parts between its own (both
            // LTRs may hold one insertion, and the interior is no part of it)
            let mut l = k;
            let mut own = v[k].e - v[k].s;
            for j in k + 1..v.len() {
                if v[j].class.is_none() { continue; }
                if v[j].class != v[k].class || v[j].s - v[l].e > own + v[j].e - v[j].s { break; }
                l = j;
                own += v[j].e - v[j].s;
            }
            if other(&v[k]) { if rare || inside || v[k..=l].iter().any(|x| x.coded) { cuts.push((v[k].s, v[l].e, v[k].class.clone().unwrap())); } }
            else if v[k].class.is_none() {
                // connected with nothing: an element, but not known which
                l = k;
                while l + 1 < v.len() && v[l + 1].class.is_none() && v[l].cross >= JOINED { l += 1; }
                // no insertion holds an edge of the LTRs around it
                let edge = models[i].parts.iter().any(|p| { let x = match p.0 { Part::Ltr5 => p.2, Part::Ltr3 => p.1, _ => return false }; v[k].s + 30 < x && x + 30 < v[l].e });
                if rare && !edge && k > 0 && l + 1 < v.len() && v[k - 1].cross < JOINED && v[l].cross < JOINED { cuts.push((v[k].s, v[l].e, "Unknown".into())); }
            } else { l = k; }
            k = l + 1;
        }
        // nothing of its own: the largest part is the model
        if cuts.iter().map(|c| (c.1 - c.0) as usize).sum::<usize>() == models[i].cons.len() {
            let b = (0..cuts.len()).max_by_key(|&k| (cuts[k].1 - cuts[k].0, std::cmp::Reverse(k))).unwrap();
            let m = &mut models[i];
            m.class = cuts.remove(b).2;
            m.parts.clear();
            m.ev.notes.push(format!("class {c} rejected"));
        }
        let first = models.len();
        for (q, (s, e, class)) in cuts.into_iter().enumerate().rev() {
            let m = &mut models[i];
            let cons: Vec<u8> = m.cons.drain(s as usize..e as usize).collect();
            for p in &mut m.parts { for x in [&mut p.1, &mut p.2] { *x = if *x >= e { *x - (e - s) } else { (*x).min(s) }; } }
            m.parts.retain(|p| p.2 > p.1);
            doubt[i].retain(|x| x.e <= s || x.s >= e);
            for x in doubt[i].iter_mut().filter(|x| x.s >= e) { *x = Iv::new(x.s - (e - s), x.e - (e - s)); }
            m.domains.clear();
            m.ev.notes.push(format!("{} bp of {class} removed", e - s));
            let piece = Model { id: format!("{}p{}", m.id, q + 1), class, cons, parts: vec![], domains: vec![], ev: Evidence { notes: vec![format!("part of {}:{}-{}", m.id, s + 1, e)], ..Default::default() }, period: None };
            // both LTRs hold the same insertion
            let mid = &piece.cons[piece.cons.len() / 2 - 30..][..60];
            if !models[first..].iter().any(|p| p.class == piece.class && p.cons.len() * 10 >= piece.cons.len() * 9 && p.cons.windows(60).any(|w| w == mid)) { models.push(piece); from.push(i); }
        }
    }
    doubt.resize(models.len(), vec![]);
    (from, doubt)
}

/// Traits of an LTR element that relatives share even where one of them has lost its genes: the
/// primer and the bases after its binding site, the ends of the LTR, and the purine tract. 0 is unknown.
const TRAITS: usize = 41;
struct Ends { t: [u8; TRAITS], primer: bool, len: usize }

fn ends(m: &Model) -> Option<Ends> {
    let part = |p: Part| m.parts.iter().find(|x| x.0 == p).map(|x| m.cons[x.1 as usize..(x.2 as usize).min(m.cons.len())].to_vec());
    let (mut ltr, mut inner) = (part(Part::Ltr5)?, part(Part::Internal)?);
    if ltr.len() < 14 || inner.len() < 40 { return None; }
    // proteins tell the strand best, then the primer
    let bits = |rev: bool| m.domains.iter().filter(|d| d.rev == rev && d.class.starts_with("LTR")).map(|d| d.bits).sum::<f32>();
    let turned = revcomp(&inner);
    let near = |s: &[u8]| ltr::primer(s).filter(|p| p.0 <= 2);
    let rev = match bits(false) - bits(true) { x if x != 0.0 => x < 0.0, _ => near(&turned).map_or(99, |p| p.0) < near(&inner).map_or(99, |p| p.0) };
    if rev { ltr = revcomp(&ltr); inner = turned; }
    let p = near(&inner);
    let mut t = [0u8; TRAITS];
    if let Some((_, at, i)) = p {
        // all sites of one amino acid count as the same
        t[0] = 1 + (0..16).find(|&k| ltr::trna(k) == ltr::trna(i)).unwrap();
        t[1] = 1 + at as u8;
        for k in 0..8 { t[2 + k] = 1 + inner.get(at + 12 + k).copied().unwrap_or(N); }
    }
    for k in 0..8 { t[10 + k] = 1 + ltr[2 + k]; }
    for k in 0..10 { t[18 + k] = 1 + ltr[ltr.len() - 3 - k]; }
    for k in 0..12 { t[28 + k] = 1 + inner[inner.len() - 1 - k]; }
    t[40] = 1 + ltr.len().ilog2() as u8;
    Some(Ends { t, primer: p.is_some(), len: m.cons.len() })
}

/// Log-likelihood of traits under each class, from the families with a weight of their own.
fn fit(x: &Ends, known: &[(usize, &Ends)], classes: usize, use_it: impl Fn(&Ends) -> bool) -> Vec<f64> {
    let mut same = vec![[0u32; TRAITS]; classes];
    let mut n = vec![0u32; classes];
    for (c, k) in known.iter().filter(|k| use_it(k.1)) {
        n[*c] += 1;
        for i in 0..TRAITS { same[*c][i] += (k.t[i] == x.t[i]) as u32; }
    }
    (0..classes).map(|c| same[c].iter().map(|&s| ((s as f64 + 1.0) / (n[c] as f64 + 4.0)).ln()).sum()).collect()
}

/// Best class and its lead over the next.
fn lead(s: &[f64]) -> (usize, f64) {
    let b = (0..s.len()).max_by(|&a, &b| s[a].total_cmp(&s[b]).then(b.cmp(&a))).unwrap();
    (b, s[b] - (0..s.len()).filter(|&i| i != b).map(|i| s[i]).fold(f64::MIN, f64::max))
}

/// Name the superfamily of LTR elements that lack proteins by what surrounds the genes, learned from
/// the families of this genome whose proteins are known. The lead a class needs is where, for known
/// families judged without themselves and their close relatives, at most one call in twenty is
/// wrong; a class with too few known families to show that is never given. Returns how many were named.
pub fn classify(models: &mut [Model]) -> usize {
    const ERROR: f64 = 0.05;
    let x: Vec<Option<Ends>> = models.iter().map(ends).collect();
    let sure = |m: &Model| m.class.starts_with("LTR/") && !vague(&m.class) && m.domains.iter().any(|d| d.class == m.class);
    let mut names: Vec<String> = models.iter().zip(&x).filter(|(m, x)| x.is_some() && sure(m)).map(|(m, _)| m.class.clone()).collect();
    names.sort_unstable();
    let count = |c: &String| names.iter().filter(|x| *x == c).count();
    let mut classes: Vec<String> = names.iter().filter(|c| count(c) >= 5).cloned().collect();
    classes.dedup();
    if classes.len() < 2 { return 0; }
    let known: Vec<(usize, &Ends)> = models.iter().zip(&x).filter(|(m, _)| sure(m)).filter_map(|(m, x)| Some((classes.iter().position(|c| *c == m.class)?, x.as_ref()?))).collect();
    // relatives share most traits, unrelated families of one class about a third
    let kin = |a: &Ends, b: &Ends| a.t.iter().zip(&b.t).filter(|(p, q)| p == q).count() * 5 >= TRAITS * 3;
    let mut trial: Vec<(f64, usize, bool)> = known.iter().map(|(c, k)| { let (b, l) = lead(&fit(k, &known, classes.len(), |o| !kin(k, o))); (l, b, b == *c) }).collect();
    trial.sort_by(|a, b| b.0.total_cmp(&a.0).then((a.1, a.2).cmp(&(b.1, b.2))));
    let need: Vec<f64> = (0..classes.len()).map(|c| {
        let (mut n, mut bad, mut t) = (1.0, 1.0, f64::INFINITY);
        for (l, _, ok) in trial.iter().filter(|x| x.1 == c) {
            n += 1.0;
            if !ok { bad += 1.0; }
            if bad / n <= ERROR { t = *l; }
        }
        // no lead below what the likelihoods themselves ask for
        t.max((1.0 / ERROR - 1.0).ln())
    }).collect();
    // shorter elements than those with genes are a world of their own (TRIM)
    let mut len: Vec<usize> = known.iter().map(|k| k.1.len).collect();
    len.sort_unstable();
    let least = len[len.len() / 20];
    let set: Vec<(usize, usize)> = models.iter().zip(&x).enumerate().filter_map(|(i, (m, x))| {
        let x = x.as_ref()?;
        if m.class != "LTR/Unknown" || x.len < least || !(x.primer || intact(m).unwrap_or(0) >= 2) { return None; }
        let (b, l) = lead(&fit(x, &known, classes.len(), |_| true));
        (l >= need[b]).then_some((i, b))
    }).collect();
    for &(i, b) in &set { models[i].class = classes[b].clone(); models[i].ev.notes.push("class from the ends of the LTRs".into()); }
    set.len()
}

#[cfg(test)]
mod tests {
    use super::*;

    fn model(id: &str, class: &str, cons: Vec<u8>) -> Model { Model { id: id.into(), class: class.into(), cons, parts: vec![], domains: vec![], ev: Evidence::default(), period: None } }
    fn domain(class: &str, s: u32, e: u32) -> Domain { Domain { name: class.into(), class: class.into(), role: "RT".into(), s, e, rev: false, bits: 200.0, evalue: 1e-60, cover: 1.0 } }
    fn copies(n: usize, s: u32, e: u32) -> Vec<Copy> { vec![Copy { iv: Iv::new(0, e - s), rev: false, qs: s, qe: e, score: 1000, ident: 0.9, ops: vec![] }; n] }

    /// LTR 400, own sequence to 2000, a known transposon to 4000, own sequence to 6000, something
    /// common but unknown to 7000, own sequence and LTR to 8400.
    fn composite(r: &mut Rng) -> (Vec<Model>, Vec<Vec<Copy>>) {
        let s = r.seq(8000);
        let mut m = model("ltr", "LTR/Copia", [&s[..], &s[..400]].concat());
        m.parts = vec![(Part::Ltr5, 0, 400), (Part::Internal, 400, 8000), (Part::Ltr3, 8000, 8400)];
        m.domains = vec![domain("LTR/Copia", 600, 1400), domain("LTR/Copia", 4500, 5300)];
        m.ev.notes = vec!["intact=1".into()];
        let tir = model("tir", "DNA/CMC-EnSpm", r.mutate(&s[2000..4000], 0.1, 0.005));
        let own = [copies(1, 0, 8400), copies(3, 0, 1900), copies(30, 2000, 4000), copies(3, 4100, 6000), copies(20, 6000, 7000), copies(3, 7000, 8400)].concat();
        (vec![m, tir], vec![own, copies(40, 0, 2000)])
    }

    #[test]
    fn composites_are_taken_apart() {
        let (mut v, c) = composite(&mut Rng(3));
        let whole = v[0].cons.clone();
        let (from, doubt) = dissect(&mut v, &c, 0.5);
        assert_eq!(from, vec![0, 0]);
        let mut got: Vec<(&str, &[u8])> = v[2..].iter().map(|m| (m.class.as_str(), &m.cons[..])).collect();
        got.sort_unstable();
        assert!(got == vec![("DNA/CMC-EnSpm", &whole[2000..4000]), ("Unknown", &whole[6000..7000])], "{:?}", got.iter().map(|x| (x.0, x.1.len())).collect::<Vec<_>>());
        assert!(v[0].cons == [&whole[..2000], &whole[4000..6000], &whole[7000..]].concat());
        assert_eq!(v[0].parts[2], (Part::Ltr3, 5000, 5400));
        assert!(doubt[0].iter().all(|d| d.e as usize <= v[0].cons.len()));
        // a pair of LTRs with nothing of its own is what it consists of
        let (mut v, mut c) = composite(&mut Rng(3));
        v[0].cons = [&whole[2000..4000], &whole[2000..4000]].concat();
        v[0].class = "LTR/Unknown".into();
        v[0].domains.clear();
        c[0] = [copies(1, 0, 4000), copies(30, 0, 2000), copies(30, 2000, 4000)].concat();
        assert!(dissect(&mut v, &c, 0.5).0.is_empty());
        assert_eq!((v[0].class.as_str(), v[0].cons.len()), ("DNA/CMC-EnSpm", 4000));
        // several intact copies prove that it all belongs together
        let (mut v, c) = composite(&mut Rng(3));
        v[0].ev.notes[0] = "intact=4".into();
        assert!(dissect(&mut v, &c, 0.5).0.is_empty());
    }

    #[test]
    fn interior_between_two_insertions_stays() {
        // both LTRs (700) hold the same MITE at 200..450; copies of the element elsewhere lack it
        let mut r = Rng(3);
        let (ltr, inner, mite) = (r.seq(450), r.seq(6000), r.seq(250));
        let l = [&ltr[..200], &mite, &ltr[200..]].concat();
        let mut m = model("ltr", "LTR/Unknown", [&l[..], &inner, &l].concat());
        m.parts = vec![(Part::Ltr5, 0, 700), (Part::Internal, 700, 6700), (Part::Ltr3, 6700, 7400)];
        m.ev.notes = vec!["intact=1".into()];
        let own = [copies(1, 0, 7400), copies(8, 0, 200), copies(60, 200, 450), copies(8, 450, 6900), copies(60, 6900, 7150), copies(8, 7150, 7400)].concat();
        let mut v = vec![m];
        dissect(&mut v, &[own], 0.5);
        assert!(v[0].cons.len() >= 6500, "own interior cut out as {}", v[1].class);
    }

    #[test]
    fn parts_of_another_class_do_not_testify() {
        // a DNA/hAT model grown from many copies holds a part that resembles a Copia family
        let mut r = Rng(5);
        let (a, b, c) = (r.seq(2000), r.seq(500), r.seq(700));
        let mut m = model("x", "DNA/hAT", [&a[..], &b, &c].concat());
        m.domains = vec![domain("DNA/hAT", 400, 1400)];
        let cop = model("copia", "LTR/Copia", [r.seq(3000), r.mutate(&b, 0.05, 0.0)].concat());
        // z resembles only the rest of the foreign part
        let z = model("z", "Unknown", r.mutate(&c, 0.05, 0.0));
        let mut v = vec![m, cop, z];
        let own = [copies(20, 0, 2000), copies(20, 2000, 3200)].concat();
        let (_, doubt) = dissect(&mut v, &[own, vec![], vec![]], 0.5);
        crate::relate::transfer(&mut v, &doubt, 0.5, 3);
        assert_ne!(v[2].class, "DNA/hAT");
    }

    #[test]
    fn inner_proteins_count_where_ends_gave_the_class() {
        // class from the ends; the inner part encodes a Copia polyprotein and copies never cross
        let mut r = Rng(6);
        let mut m = model("x", "DNA/MULE-MuDR", r.seq(5000));
        m.domains = vec![domain("LTR/Copia", 1500, 3500)];
        let mut v = vec![m];
        let own = [copies(20, 0, 1000), copies(20, 1000, 4000), copies(20, 4000, 5000)].concat();
        let (from, doubt) = dissect(&mut v, &[own], 0.5);
        assert!(!from.is_empty() || !doubt[0].is_empty());
    }

    /// Families of two superfamilies that differ in the ends of LTR and interior, a quarter of these
    /// bases being noise; every sixth family lacks proteins.
    fn families(r: &mut Rng, mixed: bool) -> Vec<Model> {
        let (head, tail, tract) = ([r.seq(8), r.seq(8)], [r.seq(10), r.seq(10)], [r.seq(12), r.seq(12)]);
        (0..72).map(|i| {
            let k = i % 2;
            let ltr = [&encode(b"TG")[..], &r.mutate(&head[k], 0.25, 0.0), &r.seq(300), &r.mutate(&tail[k], 0.25, 0.0), &encode(b"CA")].concat();
            let inner = [&r.seq(k * 2)[..], &encode(b"TGGTATCAGAGC"), &r.seq(4000), &r.mutate(&tract[k], 0.25, 0.0)].concat();
            let (a, n) = (ltr.len() as u32, (2 * ltr.len() + inner.len()) as u32);
            let mut m = model(&format!("{k}"), "LTR/Unknown", [&ltr[..], &inner, &ltr].concat());
            m.parts = vec![(Part::Ltr5, 0, a), (Part::Internal, a, n - a), (Part::Ltr3, n - a, n)];
            if i / 2 % 6 > 0 {
                m.class = ["LTR/Copia", "LTR/Gypsy"][if mixed { r.below(2) } else { k }].into();
                m.domains = vec![domain(&m.class, 1000, 1800)];
            }
            m
        }).collect()
    }

    #[test]
    fn ends_name_the_superfamily_only_where_they_can() {
        let mut r = Rng(8);
        let mut v = families(&mut r, false);
        // neither a stranger nor a dwarf gets a name
        let mut odd = v[0].clone();
        odd.cons = r.seq(odd.cons.len());
        let mut small = v[0].clone();
        small.cons.drain(1000..4000);
        small.parts[1].2 -= 3000;
        for p in &mut small.parts[2..] { p.1 -= 3000; p.2 -= 3000; }
        v.extend([odd, small]);
        assert!(classify(&mut v) >= 10);
        for m in &v[..72] { assert!(vague(&m.class) || m.class == ["LTR/Copia", "LTR/Gypsy"][m.id.parse::<usize>().unwrap()]); }
        assert!(v[72..].iter().all(|m| vague(&m.class)));
        // where the ends do not follow the proteins, nothing is learned from them
        assert_eq!(classify(&mut families(&mut r, true)), 0);
    }
}
