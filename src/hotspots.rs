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

/// Cut hidden insertions out of the models. What is cut becomes a model of its own, to be examined
/// and compared with the rest of the library. Returns the number of insertions removed.
pub fn excise(f: &Finder, models: &mut Vec<Model>, mask: &Mask) -> usize {
    let so = SearchOpts::default();
    let cut: Vec<(Model, Vec<Model>)> = std::mem::take(models).into_par_iter().with_max_len(1).map(|mut m| {
        let mut out = vec![];
        if m.period.is_some() || m.cons.len() < 600 { return (m, out); }
        for round in 0..4 {
            let (copies, _) = f.search(&m.cons, Some(mask), &so);
            // terminal repeats have solo copies and are covered twice by complete ones
            let inner = m.parts.iter().find(|p| p.0 == Part::Internal).map_or((0, m.cons.len()), |p| (p.1 as usize, (p.2 as usize).min(m.cons.len())));
            let Some((s, e)) = find(&copies, m.cons.len(), inner.0, inner.1) else { break };
            let piece = m.cons[s..e].to_vec();
            m.cons.drain(s..e);
            let gone = (e - s) as u32;
            for p in &mut m.parts { if p.1 as usize >= e { p.1 -= gone; } if p.2 as usize >= e { p.2 -= gone; } }
            m.domains.clear();
            if !m.ev.notes.iter().any(|n| n.starts_with("intact=")) { m.ev.confidence = 0.0; }
            m.ev.notes.push(format!("insertion of {gone} bp removed"));
            out.push(Model { id: format!("{}n{}", m.id, round + 1), class: "Unknown".into(), cons: piece, parts: vec![], domains: vec![], ev: Evidence { notes: vec![format!("from inside {}", m.id)], ..Default::default() }, period: None });
        }
        (m, out)
    }).collect();
    let mut n = 0;
    for (m, v) in cut { models.push(m); n += v.len(); models.extend(v); }
    n
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::align::Scoring;
    use crate::index::KmerIndex;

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
        // truncated copies crowding one end are no insertion
        let mut v = vec![model(&host)];
        v[0].parts.clear();
        assert_eq!(excise(&f, &mut v, &mask), 0);
    }
}
