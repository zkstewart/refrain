//! Recompute the confidence features of a finished run, for refitting the model without rerunning it:
//! features GENOME RUN_PREFIX > features.tsv
use rayon::prelude::*;
use refrain::{align::*, codon, coding, confidence::*, family::*, index::*, protein, seq::*, tandem, types::*};
use std::collections::HashMap;

fn main() {
    let a: Vec<String> = std::env::args().collect();
    let g = Genome::read(&a[1]).unwrap();
    let ix = KmerIndex::build(&g, if g.span() < 60_000_000 { 11 } else { 12 }, None);
    let f = Finder { g: &g, ix: &ix, sc: Scoring::new(0.18, g.gc()) };
    let to = tandem::TandemOpts::default();
    let mut m = Mask::new(g.span());
    for x in tandem::simple(&g, &to) { m.set(x.iv); }
    let sm = m.clone();
    for x in tandem::arrays(&g, &f.sc, &sm, &to) { m.set(x.iv); }
    // everything the run annotated is hidden from training
    let mut t = m.clone();
    for l in std::fs::read_to_string(format!("{}.gff3", a[2])).unwrap().lines().filter(|l| !l.starts_with('#')) {
        let w: Vec<&str> = l.split('\t').collect();
        let i = g.names.iter().position(|n| n == w[0]).unwrap();
        t.set(Iv::new(g.offs[i] + w[3].parse::<u32>().unwrap() - 1, g.offs[i] + w[4].parse::<u32>().unwrap()));
    }
    let codons = codon::Codons::train(&g, &t);
    eprintln!("{} training codons", codons.as_ref().map_or(0, |c| c.seen));
    let db = protein::Db::bundled();
    let mut ev: HashMap<String, Evidence> = HashMap::new();
    for l in std::fs::read_to_string(format!("{}.families.tsv", a[2])).unwrap().lines().skip(1) {
        let t: Vec<&str> = l.split('\t').collect();
        let n = |i: usize| t[i].parse::<f32>().unwrap_or(0.0);
        ev.insert(t[0].into(), Evidence { independent: n(7) as u32, full_length: n(8) as u32, tsd_len: n(9) as u8, tsd_llr: n(10), edge5_llr: n(11), edge3_llr: n(12), tir_len: n(13) as u32, ltr_len: n(14) as u32, ..Default::default() });
    }
    let mut v: Vec<Model> = vec![];
    for file in ["library", "rejected"] {
        for (h, s) in read_fasta(&format!("{}.{file}.fasta", a[2])).unwrap() {
            let (id, class) = h.split_whitespace().next().unwrap().split_once('#').unwrap();
            if class == "Satellite" || id.starts_with("rare") { continue; }
            let e = ev.remove(id).unwrap_or_else(|| {
                let k = |n: &str| h.split(&format!(" {n}=")).nth(1).and_then(|x| x.split(' ').next()).unwrap_or("0").to_string();
                let p = |s: &str| s.parse::<f32>().unwrap_or(0.0);
                let (e, t) = (k("edges"), k("tsd"));
                Evidence { independent: p(&k("independent_copies")) as u32, full_length: p(&k("full_length")) as u32, edge5_llr: p(e.split('/').next().unwrap_or("0")), edge3_llr: p(e.split('/').nth(1).unwrap_or("0")),
                    tsd_len: p(t.split(':').next().unwrap_or("0")) as u8, tsd_llr: p(t.split(':').nth(1).unwrap_or("0")), tir_len: p(&k("tir")) as u32, ltr_len: p(&k("ltr")) as u32, ..Default::default() }
            });
            v.push(Model { id: id.into(), class: class.into(), cons: s, parts: vec![], domains: vec![], ev: e, period: None });
        }
    }
    println!("id\tclass\t{}\tcopies", NAMES.join("\t"));
    v.par_iter_mut().with_max_len(1).for_each(|x| x.domains = db.search(&x.cons, 1e-3, 1e6));
    let kin = kinship(&v, g.gc());
    let o: Vec<String> = v.into_par_iter().zip(kin).with_max_len(1).map(|(x, kin)| {
        let (c, _) = f.search(&x.cons, Some(&m), &SearchOpts::default());
        let y = features(&g, &x, &c, coding::selection(&g, &x.cons, &c).llr, coding_share(&g, codons.as_ref(), &c), kin.as_ref(), Default::default());
        let mut l = format!("{}\t{}\t{}\t", x.id, x.class, y.iter().map(|v| format!("{v:.4}")).collect::<Vec<_>>().join("\t"));
        for y in c.iter().take(200) { let (s, q) = g.local(y.iv.s); l += &format!("{}:{}-{},", g.names[s], q, q + y.iv.len()); }
        l
    }).collect();
    for l in o { println!("{l}"); }
}
