//! Print the selection test for every family of a library: refrain-example GENOME LIBRARY
use rayon::prelude::*;
use refrain::{align::*, coding::*, family::*, index::*, seq::*};
fn main() {
    let a: Vec<String> = std::env::args().collect();
    let g = Genome::read(&a[1]).unwrap();
    let ix = KmerIndex::build(&g, 12, None);
    let f = Finder { g: &g, ix: &ix, sc: Scoring::new(0.18, g.gc()) };
    let lib = read_fasta(&a[2]).unwrap();
    let o: Vec<String> = lib.par_iter().map(|(n, s)| {
        let (c, _) = f.search(s, None, &SearchOpts::default());
        let t = selection(&g, s, &c);
        let id = c.iter().map(|x| x.ident as f64).sum::<f64>() / c.len().max(1) as f64;
        let mut l = format!("{}\t{}\t{}\t{:.3}\t{:.1}\t{}\t{:.2}\t", n.split(' ').next().unwrap(), s.len(), c.len(), id, t.llr, t.bases, t.third);
        for x in c.iter().take(60) { let (q, p) = g.local(x.iv.s); l += &format!("{}:{}-{},", g.names[q], p, p + x.iv.len()); }
        l
    }).collect();
    for l in o { println!("{l}"); }
}
