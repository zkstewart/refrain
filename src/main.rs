use refrain::{align::*, denovo::*, family::*, index::*, seq::*};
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
