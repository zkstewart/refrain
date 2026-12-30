//! Insertions hidden inside a consensus. When a family is known from few complete copies, a foreign
//! element sitting in them becomes part of its consensus and then attracts every copy of that
//! element. It shows as an inner stretch with many times the copies of its surroundings, most of
//! them ending at its two edges.

use crate::family::*;
use crate::seq::*;
use crate::types::*;
use rayon::prelude::*;

const BIN: usize = 10;

/// Inner stretch of `lo..hi` with at least `FOLD` times the depth of the rest and copies ending at
/// both its edges.
fn find(copies: &[Copy], n: usize, lo: usize, hi: usize) -> Option<(usize, usize)> {
    const FOLD: f64 = 4.0;
    const NEAR: usize = 30;
    if hi < lo + 400 { return None; }
    let bins = n / BIN + 1;
    let mut d = vec![0i32; bins + 1];
    for c in copies { d[(c.qs as usize).div_ceil(BIN).min(bins)] += 1; d[(c.qe as usize / BIN).min(bins)] -= 1; }
    let mut t = 0;
    let depth: Vec<f64> = d.iter().map(|x| { t += x; t.max(0) as f64 }).collect();
    let (a, b) = (lo.div_ceil(BIN), hi / BIN);
    let mut s: Vec<f64> = depth[a..b].to_vec();
    s.sort_by(f64::total_cmp);
    // the stretch may be most of the consensus, so the surroundings are judged by the lower depths
    let base = s[s.len() / 5].max(1.0);
    let need = (FOLD * base).max(base + 8.0);
    let mut best: Option<(f64, usize, usize)> = None;
    let mut i = a;
    while i < b {
        if depth[i] < need { i += 1; continue; }
        let mut j = i;
        while j < b && depth[j] >= need { j += 1; }
        let (s, e) = (i * BIN, j * BIN);
        if s > lo + 50 && e + 50 < hi && e - s >= 70 {
            let mean = depth[i..j].iter().sum::<f64>() / (j - i) as f64;
            let ends = |p: usize, start: bool| copies.iter().filter(|c| (if start { c.qs } else { c.qe } as usize).abs_diff(p) <= NEAR).count() as f64;
            // copies may be fragments, but each edge has to be where many of them stop
            if ends(s, true) >= 0.25 * (depth[i] - base) && ends(e, false) >= 0.25 * (depth[j - 1] - base) && best.is_none_or(|x| mean > x.0) { best = Some((mean, s, e)); }
        }
        i = j;
    }
    let (_, s, e) = best?;
    // place both cuts where most copies start and stop
    let mode = |p: usize, start: bool| {
        let mut v: Vec<usize> = copies.iter().map(|c| if start { c.qs } else { c.qe } as usize).filter(|x| x.abs_diff(p) <= NEAR).collect();
        v.sort_unstable();
        v[v.len() / 2]
    };
    let (s, e) = (mode(s, true), mode(e, false));
    (e > s + 50).then_some((s, e))
}

/// A common element attached to one end of a consensus: a terminal stretch with many times the
/// copies of the rest and an abrupt inner edge. The gradual rise towards the 3' end of 5'-truncated
/// families does not qualify. Returns the stretch.
fn attached(copies: &[Copy], n: usize) -> Option<(usize, usize)> {
    const FOLD: usize = 8;
    const NEAR: usize = 15;
    if n < 150 || copies.len() < 20 { return None; }
    let depth = |p: usize| copies.iter().filter(|c| c.qs as usize <= p && p < c.qe as usize).count();
    let mut best: Option<(usize, usize, usize)> = None;
    for start in [true, false] {
        let mut ends = vec![0usize; n + 1];
        for c in copies { ends[(if start { c.qe } else { c.qs } as usize).min(n)] += 1; }
        // the inner edge is where most copies stop
        let near = |p: usize| ends[p.saturating_sub(NEAR)..(p + NEAR + 1).min(n + 1)].iter().sum::<usize>();
        let Some(p) = (60..n - 60).max_by_key(|&p| (near(p), std::cmp::Reverse(p))) else { continue };
        let (hot, cold) = if start { (depth(p - 30), depth((p + 30).min(n - 1))) } else { (depth((p + 30).min(n - 1)), depth(p - 30)) };
        if hot < 20 || hot < 3 * cold || near(p) * 2 < hot - cold || best.is_some_and(|x| hot <= x.0) { continue; }
        // where the edge is a run of A, many copies go on a little beyond it, so the rest counts as well
        let rest = || { let mut d: Vec<usize> = (if start { p..n } else { 0..p }).step_by(10).map(depth).collect(); d.sort_unstable(); d[d.len() / 2] };
        if hot >= FOLD * cold.max(1) || hot >= FOLD * rest().max(1) {
            // median of the ends near the edge
            let mut v: Vec<usize> = copies.iter().map(|c| if start { c.qe } else { c.qs } as usize).filter(|x| x.abs_diff(p) <= NEAR).collect();
            v.sort_unstable();
            let p = v[v.len() / 2];
            best = Some(if start { (hot, 0, p) } else { (hot, p, n) });
        }
    }
    best.map(|x| (x.1, x.2))
}

/// Positions in `lo..hi` where copies reach from both sides but hardly any runs across.
fn junctions(copies: &[Copy], n: usize, lo: usize, hi: usize) -> Vec<usize> {
    const REACH: u32 = 40;
    let mut v: Vec<(usize, usize)> = vec![]; // (copies ending or starting here, position)
    let (mut starts, mut stops) = (vec![0usize; n + 1], vec![0usize; n + 1]);
    for c in copies { starts[(c.qs as usize).min(n)] += 1; stops[(c.qe as usize).min(n)] += 1; }
    let sum = |x: &[usize], p: usize| x[p.saturating_sub(12)..(p + 13).min(n + 1)].iter().sum::<usize>();
    for p in (lo + 60..hi.saturating_sub(60)).step_by(4) {
        let (a, b) = (sum(&stops, p), sum(&starts, p));
        if a < 3 || b < 3 { continue; }
        let q = p as u32;
        let left = copies.iter().filter(|c| c.qs + REACH <= q && c.qe + 12 >= q).count();
        let right = copies.iter().filter(|c| c.qs <= q + 12 && c.qe >= q + REACH).count();
        let across = copies.iter().filter(|c| c.qs + REACH <= q && c.qe >= q + REACH).count();
        if across * 5 <= left.min(right) { v.push((a.min(b), p)); }
    }
    // keep the strongest of neighbouring positions
    v.sort_by_key(|x| (std::cmp::Reverse(x.0), x.1));
    let mut o: Vec<usize> = vec![];
    for (_, p) in v { if o.iter().all(|x| x.abs_diff(p) > 60) && o.len() < 8 { o.push(p); } }
    o.sort_unstable();
    o
}

/// An insertion between two junctions, proven by its empty site: other copies of the host in which
/// the sequences on both sides are joined.
fn insertion(f: &Finder, cons: &[u8], copies: &[Copy], lo: usize, hi: usize, mask: &Mask) -> Option<(usize, usize)> {
    const ARM: usize = 160;
    let j = junctions(copies, cons.len(), lo, hi);
    let mut best: Option<(usize, usize, usize)> = None;
    for a in 0..j.len() { for b in a + 1..j.len() {
        if j[b] - j[a] < 70 { continue; }
        // junctions are known to a few bases, and the insertion carries a duplicated target site
        let left = &cons[j[a].saturating_sub(ARM)..j[a]];
        let q = [left, &cons[j[b]..(j[b] + ARM).min(cons.len())]].concat();
        let at = left.len() as u32;
        let n = f.search(&q, Some(mask), &SearchOpts::default()).0.iter().filter(|c| c.qs + 40 <= at && c.qe >= at + 40).count();
        if n >= 3 && best.is_none_or(|x| (n, j[b] - j[a]) > (x.0, x.2 - x.1)) { best = Some((n, j[a], j[b])); }
    } }
    best.map(|x| (x.1, x.2))
}

/// Cut hidden insertions and attached elements out of the models. What is cut becomes a model of its
/// own, to be examined and compared with the rest of the library. Returns the number of cuts.
pub fn excise(f: &Finder, models: &mut Vec<Model>, mask: &Mask) -> usize {
    let mut n = pass(f, models, mask, 0);
    // pieces may be composite themselves
    for _ in 0..2 {
        let from = models.len() - n.min(models.len());
        if n == 0 || from == models.len() { break; }
        let mut pieces = models.split_off(from);
        let more = pass(f, &mut pieces, mask, 1);
        models.extend(pieces);
        n += more;
        if more == 0 { break; }
    }
    n
}

fn pass(f: &Finder, models: &mut Vec<Model>, mask: &Mask, level: usize) -> usize {
    let so = SearchOpts::default();
    let cut: Vec<(Model, Vec<Model>)> = std::mem::take(models).into_par_iter().with_max_len(1).map(|mut m| {
        let mut out = vec![];
        if m.period.is_some() || m.cons.len() < 150 { return (m, out); }
        for round in 0..8 {
            let (copies, _) = f.search(&m.cons, Some(mask), &so);
            // terminal repeats have solo copies and are covered twice by complete ones
            let inner = m.parts.iter().find(|p| p.0 == Part::Internal).map_or((0, m.cons.len()), |p| (p.1 as usize, (p.2 as usize).min(m.cons.len())));
            let Some((s, e)) = insertion(f, &m.cons, &copies, inner.0, inner.1, mask).or_else(|| find(&copies, m.cons.len(), inner.0, inner.1))
                .or_else(|| if m.parts.iter().any(|p| p.0 == Part::Internal) { None } else { attached(&copies, m.cons.len()) }) else { break };
            let piece = m.cons[s..e].to_vec();
            m.cons.drain(s..e);
            let gone = (e - s) as u32;
            // without an interior, the border of the two LTRs may lie in what is cut out
            let moved = |x: u32| if x as usize >= e { x - gone } else { x.min(s as u32) };
            for p in &mut m.parts { (p.1, p.2) = (moved(p.1), moved(p.2)); }
            m.parts.retain(|p| p.2 > p.1);
            if m.cons.len() < 50 { m.cons.clear(); }
            m.domains.clear();
            if !m.ev.notes.iter().any(|n| n.starts_with("intact=")) { m.ev.confidence = 0.0; }
            m.ev.notes.push(format!("insertion of {gone} bp removed"));
            out.push(Model { id: format!("{}{}{}", m.id, if level == 0 { "n" } else { "m" }, round + 1), class: "Unknown".into(), cons: piece, parts: vec![], domains: vec![], ev: Evidence { notes: vec![format!("from inside {}", m.id)], ..Default::default() }, period: None });
        }
        (m, out)
    }).collect();
    // pieces go last, so that the caller can tell them apart by position
    let (host, piece): (Vec<Model>, Vec<Vec<Model>>) = cut.into_iter().unzip();
    models.extend(host.into_iter().filter(|m| !m.cons.is_empty()));
    let piece: Vec<Model> = piece.into_iter().flatten().collect();
    let n = piece.len();
    models.extend(piece);
    n
}

/// LTR elements known from one or two copies may hold parts of other elements that no copy of their
/// own exposes. Families of another superfamily with many independent copies overrule them: what
/// those explain is cut out of the interior. Returns the indices of changed models.
pub fn overrule(models: &mut [Model], gc: f64) -> Vec<usize> {
    let weak: Vec<bool> = models.iter().map(|m| m.intact().is_some_and(|n| n <= 2) && m.parts.iter().any(|p| p.0 == Part::Internal)).collect();
    let strong: Vec<usize> = (0..models.len()).filter(|&i| {
        let m = &models[i];
        !weak[i] && m.period.is_none() && m.class != "host" && !m.class.ends_with("Unknown") && m.ev.confidence >= 0.7 && (m.ev.independent >= 10 || m.intact().unwrap_or(0) >= 3)
    }).collect();
    if strong.is_empty() { return vec![]; }
    let lib = Genome::from_seqs(&strong.iter().map(|&i| (String::new(), models[i].cons.clone())).collect::<Vec<_>>());
    let ix = crate::index::KmerIndex::build(&lib, 9, None);
    let f = Finder { g: &lib, ix: &ix, sc: crate::align::Scoring::new(0.22, gc) };
    let so = SearchOpts { max_evalue: 1e-6, min_score: 300, max_seeds: usize::MAX, max_masked: 1.0, ..Default::default() };
    let cut: Vec<(usize, Vec<Iv>)> = (0..models.len()).into_par_iter().filter(|&i| weak[i]).map(|i| {
        let m = &models[i];
        let inner = m.parts.iter().find(|p| p.0 == Part::Internal).map_or(Iv::new(0, 0), |p| Iv::new(p.1, p.2.min(m.cons.len() as u32)));
        // where relatives of the same superfamily match as well, they keep the sequence
        let (mut own, mut other) = (vec![], vec![]);
        let hits = f.search(&m.cons, None, &so).0;
        // families with a whole LTR inside the interior are nested in this element
        let nested: std::collections::BTreeSet<usize> = hits.iter().filter(|c| c.qs + 30 >= inner.s && c.qe <= inner.e + 30).filter_map(|c| {
            let (j, p) = lib.local(c.iv.s);
            let h = Iv::new(p, p + c.iv.len());
            models[strong[j]].parts.iter().any(|p| matches!(p.0, Part::Ltr5 | Part::Ltr3) && Iv::new(p.1, p.2).overlap(&h) * 10 >= (p.2 - p.1) * 8).then_some(j)
        }).collect();
        for c in hits {
            let iv = Iv::new(c.qs.max(inner.s), c.qe.min(inner.e));
            if iv.len() < 80 { continue; }
            // a relative that would name an unclassified element is no intruder
            let j = lib.seq_of(c.iv.s);
            let k = &models[strong[j]].class;
            if *k == m.class || m.class == "LTR/Unknown" && k.starts_with("LTR/") && !nested.contains(&j) { own.push(iv); } else { other.push(iv); }
        }
        let own = merge(own, 0);
        let mut o = vec![];
        for iv in merge(other, 60) {
            let mut at = iv.s;
            for k in own.iter().filter(|k| k.overlap(&iv) > 0) { if k.s > at { o.push(Iv::new(at, k.s)); } at = at.max(k.e); }
            if at < iv.e { o.push(Iv::new(at, iv.e)); }
        }
        o.retain(|x| x.len() >= 150);
        (i, o)
    }).filter(|x| !x.1.is_empty()).collect();
    let mut changed = vec![];
    for (i, v) in cut {
        let m = &mut models[i];
        for iv in v.iter().rev() {
            m.cons.drain(iv.s as usize..iv.e as usize);
            for p in &mut m.parts { if p.1 >= iv.e { p.1 -= iv.len(); } if p.2 >= iv.e { p.2 -= iv.len(); } }
        }
        m.parts.retain(|p| p.2 > p.1);
        m.domains.clear();
        m.ev.notes.push(format!("{} bp of other elements removed", v.iter().map(|x| x.len()).sum::<u32>()));
        changed.push(i);
    }
    changed
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::align::Scoring;
    use crate::index::KmerIndex;

    #[test]
    fn well_known_families_overrule_a_single_copy() {
        let mut r = Rng(5);
        let (ltr, body, tir) = (r.seq(400), r.seq(3000), r.seq(2000));
        let whole = [&ltr[..], &body[..1000], &r.mutate(&tir, 0.08, 0.005), &body[1000..], &ltr].concat();
        let n = whole.len() as u32;
        let model = |id: &str, class: &str, cons: Vec<u8>, ind: u32| Model { id: id.into(), class: class.into(), cons, parts: vec![], domains: vec![], ev: Evidence { independent: ind, confidence: 1.0, ..Default::default() }, period: None };
        let mut a = model("ltr", "LTR/Copia", whole, 1);
        a.parts = vec![(Part::Ltr5, 0, 400), (Part::Internal, 400, n - 400), (Part::Ltr3, n - 400, n)];
        a.ev.notes.push("intact=1".into());
        let mut v = vec![a.clone(), model("tir", "DNA/CMC-EnSpm", tir.clone(), 50)];
        assert_eq!(overrule(&mut v, 0.5), vec![0]);
        assert!(v[0].cons.len().abs_diff(3800) <= 30, "{}", v[0].cons.len());
        assert_eq!(v[0].parts[2].2 as usize, v[0].cons.len());
        // a model with several intact copies stands
        a.ev.notes[0] = "intact=5".into();
        let mut v = vec![a, model("tir", "DNA/CMC-EnSpm", tir, 50)];
        assert!(overrule(&mut v, 0.5).is_empty());
    }

    #[test]
    fn relatives_do_not_hollow_out_an_unclassified_element() {
        let mut r = Rng(5);
        let (ltr, body, ltr2) = (r.seq(400), r.seq(5000), r.seq(500));
        let model = |id: &str, class: &str, cons: Vec<u8>, ind: u32| Model { id: id.into(), class: class.into(), cons, parts: vec![], domains: vec![], ev: Evidence { independent: ind, confidence: 1.0, ..Default::default() }, period: None };
        let mut a = model("rare", "LTR/Unknown", [&ltr[..], &r.mutate(&body, 0.12, 0.005), &ltr].concat(), 1);
        let n = a.cons.len() as u32;
        a.parts = vec![(Part::Ltr5, 0, 400), (Part::Internal, 400, n - 400), (Part::Ltr3, n - 400, n)];
        a.ev.notes.push("intact=2".into());
        let mut b = model("common", "LTR/Gypsy", [&ltr2[..], &body, &ltr2].concat(), 40);
        b.ev.notes.push("intact=12".into());
        let mut v = vec![a, b];
        overrule(&mut v, 0.5);
        crate::relate::transfer(&mut v, &[], 0.5, 0.0, 1);
        assert!(v[0].cons.len() > 5000);
        assert_eq!(v[0].class, "LTR/Gypsy");
    }

    #[test]
    fn hidden_insertion_is_cut_out() {
        let mut r = Rng(21);
        let (host, guest) = (r.seq(4000), r.seq(600));
        let with: Vec<u8> = [&host[..1500], &guest, &host[1500..]].concat();
        let mut s = r.seq(3000);
        for i in 0..44 {
            let e: &[u8] = if i < 2 { &with } else if i < 4 { &host } else { &guest };
            s.extend(r.mutate(e, 0.05, 0.005));
            let k = 1500 + r.below(1000);
            s.extend(r.seq(k));
        }
        let g = Genome::from_seqs(&[("t".into(), s)]);
        let ix = KmerIndex::build(&g, 10, None);
        let f = Finder { g: &g, ix: &ix, sc: Scoring::new(0.18, 0.5) };
        let model = |c: &[u8]| Model { id: "a".into(), class: "LTR/Gypsy".into(), cons: c.to_vec(), parts: vec![(Part::Ltr3, 4400, 4600)], domains: vec![], ev: Evidence::default(), period: None };
        let mask = Mask::new(g.span());
        let mut v = vec![model(&with)];
        assert_eq!(excise(&f, &mut v, &mask), 1);
        assert!(v[0].cons.len().abs_diff(4000) <= 6 && v[1].cons.len().abs_diff(600) <= 6, "{} {}", v[0].cons.len(), v[1].cons.len());
        assert!(v[0].parts[0].1.abs_diff(3800) <= 6);
        // two LTRs without an interior, with their border in the insertion
        let mut v = vec![model(&with)];
        v[0].parts = vec![(Part::Ltr5, 0, 1700), (Part::Ltr3, 1700, 2200)];
        excise(&f, &mut v, &mask);
        let p = &v[0].parts;
        assert!(p[0].2 == p[1].1 && p[0].2.abs_diff(1500) <= 6 && p[1].2.abs_diff(1600) <= 6, "{p:?}");
        // host and guest equally common: only the empty sites give the insertion away
        let mut s = r.seq(3000);
        for i in 0..41 {
            let e: &[u8] = if i < 1 { &with } else if i % 2 == 0 { &host } else { &guest };
            s.extend(r.mutate(e, 0.05, 0.005));
            let k = 1500 + r.below(1000);
            s.extend(r.seq(k));
        }
        let g2 = Genome::from_seqs(&[("t".into(), s)]);
        let ix2 = KmerIndex::build(&g2, 10, None);
        let f2 = Finder { g: &g2, ix: &ix2, sc: Scoring::new(0.18, 0.5) };
        let mut v = vec![model(&with)];
        assert_eq!(excise(&f2, &mut v, &Mask::new(g2.span())), 1);
        assert!(v[0].cons.len().abs_diff(4000) <= 16, "{}", v[0].cons.len());
        // truncated copies crowding one end are no insertion
        let mut v = vec![model(&host)];
        v[0].parts.clear();
        assert_eq!(excise(&f, &mut v, &mask), 0);
        // a common element attached to the start of a rare one
        let both: Vec<u8> = [&guest[..], &host[..800]].concat();
        let mut v = vec![model(&both)];
        v[0].parts.clear();
        assert_eq!(excise(&f, &mut v, &mask), 1);
        assert!(v[0].cons.len().abs_diff(800) <= 6 && v[1].cons.len().abs_diff(600) <= 6, "{} {}", v[0].cons.len(), v[1].cons.len());
    }

    #[test]
    fn a_common_element_with_a_tail_is_found_attached() {
        let mut r = Rng(23);
        let (host, guest) = (r.seq(1500), r.seq(300));
        let tail = |n: usize| vec![0u8; n];
        // one tail in six is long enough to cover what lies beside the edge
        let mut s = r.seq(2000);
        for i in 0..92 {
            let e = if i < 2 { [&host[..], &tail(60), &guest].concat() } else { [tail(if i % 6 == 0 { 60 } else { r.below(12) }), guest.clone()].concat() };
            s.extend(r.mutate(&e, 0.05, 0.0));
            let k = 500 + r.below(500);
            s.extend(r.seq(k));
        }
        let g = Genome::from_seqs(&[("t".into(), s)]);
        let ix = KmerIndex::build(&g, 10, None);
        let f = Finder { g: &g, ix: &ix, sc: Scoring::new(0.18, 0.5) };
        let mut v = vec![Model { id: "a".into(), class: "LINE/L1".into(), cons: [&host[..], &tail(60), &guest].concat(), parts: vec![], domains: vec![], ev: Evidence::default(), period: None }];
        assert_eq!(excise(&f, &mut v, &Mask::new(g.span())), 1);
        assert!(v[0].cons.len().abs_diff(1560) <= 20, "{}", v[0].cons.len());
    }
}
