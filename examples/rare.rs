//! Rare elements of a finished run judged anew: rare GENOME RUN_PREFIX [MIN_CONFIDENCE]
//! Can differ from the run: here the mask is the finished annotation (without what was given back to genes) with the places
//! of rejected families other than satellites, and codon use is learned outside this mask.
//! One line per model: whether it is kept, id, class, length, confidence, notes, places not yet explained.
use rayon::prelude::*;
use refrain::{align::*, codon::*, family::*, index::*, library, lowcopy, ltr, protein, satellites, seq::*, tandem, types::*};

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let g = Genome::read(&a[0]).unwrap();
    let ix = KmerIndex::build(&g, if g.span() < 60_000_000 { 11 } else if g.span() < 1_500_000_000 { 12 } else { 13 }, None);
    let f = Finder { g: &g, ix: &ix, sc: Scoring::new(0.18, g.gc()) };
    let db = protein::Db::bundled();
    let to = tandem::TandemOpts::default();
    let mut tmask = Mask::new(g.span());
    for x in tandem::simple(&g, &to) { tmask.set(x.iv); }
    for x in tandem::arrays(&g, &f.sc, &tmask.clone(), &to).iter().filter(|x| satellites::exclusive(x)) { tmask.set(x.iv); }
    // explained is what the run annotated, and what it found and rejected
    let mut mask = tmask.clone();
    for l in std::fs::read_to_string(format!("{}.gff3", a[1])).unwrap().lines().filter(|l| !l.starts_with('#') && !l.contains("Name=rare")) {
        let w: Vec<&str> = l.split('\t').collect();
        let i = g.names.iter().position(|n| n == w[0]).unwrap();
        mask.set(Iv::new(g.offs[i] + w[3].parse::<u32>().unwrap() - 1, g.offs[i] + w[4].parse::<u32>().unwrap()));
    }
    let read = |file: &str| -> Vec<Model> {
        read_fasta(&format!("{}.{file}.fasta", a[1])).unwrap().into_iter().filter(|x| !x.0.starts_with("rare") && !x.0.contains("#Satellite")).map(|(h, cons)| {
            let (id, class) = h.split_whitespace().next().unwrap().split_once('#').unwrap();
            Model { id: id.into(), class: class.into(), cons, parts: vec![], domains: vec![], ev: Evidence::default(), period: None }
        }).collect()
    };
    let old: Vec<Copy> = read("rejected").par_iter().with_max_len(1).flat_map_iter(|m| library::find(&f, &m.cons, Some(&tmask)).0).collect();
    for c in old { mask.set(c.iv); }
    let mut known = read("library");
    known.par_iter_mut().with_max_len(4).for_each(|m| m.domains = db.search(&m.cons, 1e-3, 1e6));
    let pairs = ltr::find(&g, &f.sc, &tmask, &ltr::LtrOpts::default());
    let min = a.get(2).map_or(0.8, |x| x.parse().unwrap());
    let (yes, no) = lowcopy::propose(&f, &db, &mask, &tmask, &known, &pairs, Codons::train(&g, &mask).as_ref(), min);
    for (k, v) in [("kept", yes), ("left out", no)] { for m in v {
        let at: Vec<String> = library::find(&f, &m.cons, Some(&tmask)).0.iter().filter(|c| mask.frac(c.iv) < 0.5).map(|c| { let (s, p) = g.local(c.iv.s); format!("{}:{p}-{}", g.names[s], p + c.iv.len()) }).collect();
        println!("{k}\t{}\t{}\t{}\t{:.3}\t{}\t{}", m.id, m.class, m.cons.len(), m.ev.confidence, m.ev.notes.join("; "), at.join(","));
    } }
}
