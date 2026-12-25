//! protein <in.fasta> [genome|seqs|raw] [E-value] [profiles.hmm] [z] [copies.tsv]: domains and classes as TSV.
//! copies.tsv gives name, start and end on the consensus for each copy; composites then take the class of
//! the part with most bases.
use rayon::prelude::*;
use refrain::{protein, seq::*};
use std::io::Write;
fn main() {
    let a: Vec<String> = std::env::args().collect();
    let arg = |i: usize, d: &str| a.get(i).cloned().unwrap_or_else(|| d.into());
    let t = std::time::Instant::now();
    let db = match arg(4, "").as_str() { "" | "-" => protein::Db::bundled(), p => protein::Db::load(p).unwrap_or_else(|e| { eprintln!("{e}"); std::process::exit(1) }) };
    eprintln!("[{:.2}s] {} profiles", t.elapsed().as_secs_f64(), db.len());
    let ev: f64 = arg(3, "1e-5").parse().expect("E-value");
    let mut o = std::io::BufWriter::new(std::io::stdout().lock());
    let mut put = |n: &str, off: u32, d: &refrain::types::Domain| writeln!(o, "{n}\t{}\t{}\t{}\t{:.1}\t{}\t{}\t{}\t{:.2e}\t{:.2}", d.s - off, d.e - off, d.name, d.bits, if d.rev { "-" } else { "+" }, d.class, d.role, d.evalue, d.cover).unwrap();
    if arg(2, "seqs") == "genome" {
        let g = Genome::read(&a[1]).unwrap();
        let v = db.search_genome(&g, None, ev);
        eprintln!("[{:.2}s] {} bases, {} domains", t.elapsed().as_secs_f64(), g.total(), v.len());
        for d in &v { let i = g.seq_of(d.s); put(&g.names[i], g.offs[i], d); }
        for l in protein::loci(&g, &v, 2500) {
            let i = g.seq_of(l.iv.s);
            writeln!(o, "#locus\t{}\t{}\t{}\t{}\t{}\t{:.3}\t{}", g.names[i], l.iv.s - g.offs[i], l.iv.e - g.offs[i], l.class, if l.rev { "-" } else { "+" }, l.confidence, l.domains.len()).unwrap();
        }
    } else {
        let v = read_fasta(&a[1]).unwrap();
        let nt: u64 = v.iter().map(|x| x.1.len() as u64).sum();
        let z = arg(5, "0").parse::<f64>().ok().filter(|z| *z > 0.0).unwrap_or(protein::Db::targets(nt));
        let r: Vec<_> = v.par_iter().map(|(_, s)| if arg(2, "") == "raw" { db.search_raw(s, ev, z) } else { db.search(s, ev, z) }).collect();
        eprintln!("[{:.2}s] {} bases, {} domains", t.elapsed().as_secs_f64(), nt, r.iter().map(|x| x.len()).sum::<usize>());
        for ((n, _), d) in v.iter().zip(&r) { let n = n.split_whitespace().next().unwrap_or(""); for d in d { put(n, 0, d); } }
        let mut copies: std::collections::HashMap<String, Vec<(u32, u32)>> = Default::default();
        if let Some(p) = a.get(6) {
            for l in std::fs::read_to_string(p).unwrap().lines() {
                let f: Vec<&str> = l.split('\t').collect();
                copies.entry(f[0].into()).or_default().push((f[1].parse().unwrap(), f[2].parse().unwrap()));
            }
        }
        for ((n, s), d) in v.iter().zip(&r) {
            let n = n.split_whitespace().next().unwrap_or("");
            if let Some((c, p)) = copies.get(n.split('#').next().unwrap()).and_then(|x| protein::prevailing(d, s.len(), x)) {
                writeln!(o, "#class\t{n}\t{}\t{}\t{p:.3}\tcomposite", s.len(), if p >= 0.6 { &c } else { "Unknown" }).unwrap();
                continue;
            }
            match protein::classify(d, s.len()) {
                Some((c, f, w)) => writeln!(o, "#class\t{n}\t{}\t{c}\t{f:.3}\t{}", s.len(), w.join(" ")).unwrap(),
                None => writeln!(o, "#class\t{n}\t{}\t-\t0\t", s.len()).unwrap(),
            }
        }
    }
}
