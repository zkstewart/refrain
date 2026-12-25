use refrain::{align::*, denovo::*, family::*, index::*, seq::*, tandem};
use std::time::Instant;
fn main() {
    let a: Vec<String> = std::env::args().collect();
    let t = Instant::now();
    let g = Genome::read(&a[1]).unwrap();
    eprintln!("[{:.1}s] read {} bp gc {:.3}", t.elapsed().as_secs_f64(), g.total(), g.gc());
    let ix = KmerIndex::build(&g, if g.span() < 100_000_000 { 11 } else { 12 }, None);
    eprintln!("[{:.1}s] index {}", t.elapsed().as_secs_f64(), ix.len());
    let f = Finder { g: &g, ix: &ix, sc: Scoring::new(0.18, g.gc()) };
    let mut mask = Mask::new(g.span());
    let to = tandem::TandemOpts::default();
    let ssr = tandem::simple(&g, &to);
    let mut sm = Mask::new(g.span());
    for a in &ssr { sm.set(a.iv); }
    let arr = tandem::arrays(&g, &f.sc, &sm, &to);
    for a in &arr { mask.set(a.iv); }
    eprintln!("[{:.1}s] {} simple repeats {:.2} Mb; {} arrays {:.2} Mb", t.elapsed().as_secs_f64(), ssr.len(), sm.count() as f64 / 1e6, arr.len(), mask.count() as f64 / 1e6);
    let mut tb = std::io::BufWriter::new(std::fs::File::create(format!("{}.tandem.bed", a[2])).unwrap());
    { use std::io::Write; for (l, v) in [("Simple_repeat", &ssr), ("Satellite", &arr)] { for a in v { let (s, p) = g.local(a.iv.s); writeln!(tb, "{}\t{}\t{}\t{l}\tp{}\t{:.1}\t{:.2}\t{}", g.names[s], p, p + a.iv.len(), a.period, a.copies, a.ident, decode(&a.unit)).unwrap(); } } tb.flush().unwrap(); }
    mask.or(&sm);
    let fams = discover(&f, &mut mask, &DenovoOpts::default(), &SearchOpts::default(), &GrowOpts::default(), &|s| eprintln!("[{:.1}s] {s}", t.elapsed().as_secs_f64()));
    eprintln!("[{:.1}s] {} families, {:.2} Mb masked", t.elapsed().as_secs_f64(), fams.len(), mask.count() as f64 / 1e6);
    use std::io::Write;
    let mut o = std::io::BufWriter::new(std::fs::File::create(format!("{}.lib.fasta", a[2])).unwrap());
    let mut b = std::io::BufWriter::new(std::fs::File::create(format!("{}.bed", a[2])).unwrap());
    for (i, x) in fams.iter().enumerate() {
        write_fasta(&mut o, &format!("f{i} copies={} left={:?} right={:?}", x.copies.len(), x.left, x.right), &x.cons).unwrap();
        for c in &x.copies { let (s, p) = g.local(c.iv.s); writeln!(b, "{}\t{}\t{}\tUnknown\tf{i}\t{}", g.names[s], p, p + c.iv.len(), if c.rev { "-" } else { "+" }).unwrap(); }
    }
}
