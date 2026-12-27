//! Tandem and low-complexity repeats of a FASTA as BED: refrain-example GENOME
use refrain::{align::*, seq::*, tandem::*};
fn main() {
    let g = Genome::read(&std::env::args().nth(1).unwrap()).unwrap();
    let sc = Scoring::new(0.18, g.gc());
    let o = TandemOpts::default();
    let s = simple(&g, &o);
    let mut m = Mask::new(g.span());
    for a in &s { m.set(a.iv); }
    let a = arrays(&g, &sc, &m, &o);
    for x in &a { m.set(x.iv); }
    let l = low_complexity(&g, &sc, &m);
    let bp = |v: &mut dyn Iterator<Item = u32>| v.sum::<u32>();
    eprintln!("simple {} {} bp; arrays {} {} bp; low {} {} bp of {}", s.len(), bp(&mut s.iter().map(|x| x.iv.len())), a.len(), bp(&mut a.iter().map(|x| x.iv.len())), l.len(), bp(&mut l.iter().map(|x| x.iv.len())), g.total());
    for (c, v) in [("Simple_repeat", &s), ("Satellite", &a)] { for x in v { let (q, p) = g.local(x.iv.s); println!("{}\t{}\t{}\t{c}\tp{}x{:.1}", g.names[q], p, p + x.iv.len(), x.period, x.copies); } }
    for x in &l { let (q, p) = g.local(x.iv.s); println!("{}\t{}\t{}\tLow_complexity\t{}", g.names[q], p, p + x.iv.len(), decode(g.slice(x.iv))); }
}
