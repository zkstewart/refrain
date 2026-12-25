//! Reduce a raw library: `library GENOME.fa OUT [RAW.fasta]`. Without RAW, families are discovered
//! first. Writes OUT.lib.fasta, OUT.bed (copies) and OUT.tsv (support per model).
use refrain::{align::*, denovo::*, family::*, index::*, library, protein, seq::*, tandem};
use rayon::prelude::*;
use std::io::Write;
use std::time::Instant;

fn main() {
    let a: Vec<String> = std::env::args().collect();
    let t = Instant::now();
    let log = |s: String| eprintln!("[{:.1}s] {s}", t.elapsed().as_secs_f64());
    let g = Genome::read(&a[1]).unwrap();
    let ix = KmerIndex::build(&g, if g.span() < 100_000_000 { 11 } else { 12 }, None);
    let f = Finder { g: &g, ix: &ix, sc: Scoring::new(0.18, g.gc()) };
    let to = tandem::TandemOpts::default();
    let mut mask = Mask::new(g.span());
    for a in &tandem::simple(&g, &to) { mask.set(a.iv); }
    for a in &tandem::arrays(&g, &f.sc, &mask, &to) { mask.set(a.iv); }
    log(format!("{} bp, tandem {:.2} Mb", g.total(), mask.count() as f64 / 1e6));
    let raw: Vec<_> = match a.get(3) {
        Some(p) => read_fasta(p).unwrap().into_iter().map(|(n, s)| {
            let id = n.split_whitespace().next().unwrap_or("").to_string();
            let conf = n.split(" conf=").nth(1).and_then(|x| x.split(' ').next()).and_then(|x| x.parse().ok()).unwrap_or(0.0);
            let mut m = library::from_family(id, &Family { cons: s, copies: vec![], searched: 1.0, left: Default::default(), right: Default::default() });
            m.ev.confidence = conf;
            m
        }).collect(),
        None => { let mut m = mask.clone(); discover(&f, &mut m, &DenovoOpts::default(), &SearchOpts::default(), &GrowOpts::default(), &log).iter().enumerate().map(|(i, x)| library::from_family(format!("f{i}"), x)).collect() }
    };
    // coding evidence, as the pipeline provides it
    let db = protein::Db::bundled();
    let mut raw = raw;
    raw.par_iter_mut().for_each(|m: &mut refrain::types::Model| m.domains = db.search(&m.cons, 1e-3, 1e6));
    log(format!("{} raw models", raw.len()));
    let models = if std::env::var("RAW").is_ok() { raw } else { library::reduce(&f, raw, &mask, &log) };
    log(format!("{} models", models.len()));
    let file = |x: &str| std::io::BufWriter::new(std::fs::File::create(format!("{}.{x}", a[2])).unwrap());
    let (mut o, mut b, mut s) = (file("lib.fasta"), file("bed"), file("tsv"));
    writeln!(s, "id\tlen\tcopies\tfull\tindep\tclusters\treach5\treach3\tleak5\tleak3\ttsd\ttsd_len\ttir\tltr\ttail\tarrays").unwrap();
    let all: Vec<Vec<Copy>> = models.par_iter().with_max_len(1).map(|m| f.search_all(&m.cons, Some(&mask), &SearchOpts::default())).collect();
    for (e, all) in library::entries(&f, models, &mask).into_iter().zip(all) {
        let (m, p) = (&e.model, &e.sup);
        write_fasta(&mut o, &format!("{} copies={} {}", m.id, all.len(), m.ev.notes.join(";")), &m.cons).unwrap();
        writeln!(s, "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.2}\t{:.2}\t{:.1}\t{}\t{}\t{}\t{}\t{}", m.id, m.cons.len(), e.copies.len(), p.full, p.independent, p.clusters, p.reach[0], p.reach[1], p.leak[0], p.leak[1], p.tsd, p.tsd_len, p.tir, p.ltr, p.tail, p.arrays).unwrap();
        for c in &all { let (q, x) = g.local(c.iv.s); writeln!(b, "{}\t{}\t{}\t{}\t{}\t{}", g.names[q], x, x + c.iv.len(), m.class, m.id, if c.rev { "-" } else { "+" }).unwrap(); }
    }
    log("written".into());
}
