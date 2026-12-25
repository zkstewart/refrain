//! Run the LTR stage alone: `ltr genome.fasta out-prefix`. Writes PREFIX.bed (all candidates with
//! their evidence) and PREFIX.lib.fasta (family consensi).
use refrain::{align::Scoring, family, index, ltr, seq::*, tandem};
use std::io::Write;
fn main() {
    let a: Vec<String> = std::env::args().collect();
    let t = std::time::Instant::now();
    let g = Genome::read(&a[1]).unwrap();
    let sc = Scoring::new(0.18, g.gc());
    let to = tandem::TandemOpts::default();
    let mut mask = Mask::new(g.span());
    for x in tandem::simple(&g, &to) { mask.set(x.iv); }
    let arr = tandem::arrays(&g, &sc, &mask, &to);
    for x in &arr { mask.set(x.iv); }
    eprintln!("[{:.1}s] tandem repeats masked", t.elapsed().as_secs_f64());
    let els = ltr::find(&g, &sc, &mask, &ltr::LtrOpts::default());
    eprintln!("[{:.1}s] {} elements accepted, {} undecided", t.elapsed().as_secs_f64(), els.iter().filter(|e| e.accepted).count(), els.iter().filter(|e| !e.accepted).count());
    let ix = index::KmerIndex::build(&g, if g.span() < 100_000_000 { 11 } else { 12 }, None);
    eprintln!("[{:.1}s] indexed", t.elapsed().as_secs_f64());
    let fams = ltr::families(&family::Finder { g: &g, ix: &ix, sc: sc.clone() }, &els, &mask);
    eprintln!("[{:.1}s] {} families", t.elapsed().as_secs_f64(), fams.len());
    let mut o = std::io::BufWriter::new(std::fs::File::create(format!("{}.lib.fasta", a[2])).unwrap());
    for m in &fams {
        let e = &m.ev;
        write_fasta(&mut o, &format!("{}#{} ltr={} independent={} tsd={}:{:.0} edges={:.0},{:.0} confidence={:.2} {}", m.id, m.class, e.ltr_len, e.independent, e.tsd_len, e.tsd_llr, e.edge5_llr, e.edge3_llr, e.confidence, e.notes.join(" ")), &m.cons).unwrap();
    }
    drop(o);
    let mut o = std::io::BufWriter::new(std::fs::File::create(format!("{}.bed", a[2])).unwrap());
    for e in &els {
        let (s, p) = g.local(e.iv.s);
        let off = g.offs[s];
        writeln!(o, "{}\t{}\t{}\t{}\t{:.1}\t{}\t{}\t{}\t{}\t{}\t{:.3}\t{:.3}\t{}\t{}\t{}\t{:.1}\t{:.0},{:.0}\t{}\t{}",
            g.names[s], p, p + e.iv.len(), if e.accepted { "LTR" } else { "maybe" }, e.score, match e.rev { Some(true) => '-', Some(false) => '+', None => '.' },
            e.ltr5.s - off, e.ltr5.e - off, e.ltr3.s - off, e.ltr3.e - off, e.ident, e.kimura, e.tsd, decode(&e.motif),
            e.pbs.map_or("-".into(), |p| format!("{}:{}", p.0, p.1)), e.ppt, e.edges[0], e.edges[1], e.support,
            e.nested.iter().map(|n| format!("{}-{}", n.s - off, n.e - off)).collect::<Vec<_>>().join(",")).unwrap();
    }
}
