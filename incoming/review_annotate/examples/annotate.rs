//! Annotate a FASTA with a library: `annotate genome.fa library.fa out.bed [--reverse] [--class-map tsv]`.
//! Library names are `>id#class`; LTR limits are read from `parts=Ltr5:1-300,...` if present. `--reverse` reverses (without complementing) the genome first, as a null test.
use refrain::{align::Scoring, annotate::*, seq::*, tandem, types::*};
use std::io::Write;
fn main() {
    let a: Vec<String> = std::env::args().collect();
    let t = std::time::Instant::now();
    let log = |s: String| eprintln!("[{:.1}s] {s}", t.elapsed().as_secs_f64());
    let arg = |k: &str| a.iter().position(|x| x == k).and_then(|i| a.get(i + 1).cloned());
    let mut g = Genome::read(&a[1]).unwrap();
    if let Some(s) = arg("--seqs") {
        let keep: Vec<_> = (0..g.names.len()).filter(|&i| s.split(',').any(|x| x == g.names[i])).map(|i| (g.names[i].clone(), g.codes[g.offs[i] as usize..(g.offs[i] + g.lens[i]) as usize].to_vec())).collect();
        g = Genome::from_seqs(&keep);
    }
    if a.iter().any(|x| x == "--reverse") {
        g = Genome::from_seqs(&(0..g.names.len()).map(|i| (g.names[i].clone(), g.codes[g.offs[i] as usize..(g.offs[i] + g.lens[i]) as usize].iter().rev().copied().collect())).collect::<Vec<_>>());
    }
    let map: std::collections::HashMap<String, String> = arg("--class-map").map(|p| std::fs::read_to_string(p).unwrap().lines().filter_map(|l| l.split_once('\t').map(|(a, b)| (a.to_string(), b.to_string()))).collect()).unwrap_or_default();
    let models: Vec<Model> = read_fasta(&a[2]).unwrap().into_iter().map(|(h, cons)| {
        let n = h.split_whitespace().next().unwrap_or("");
        let (id, class) = n.split_once('#').unwrap_or((n, "Unknown"));
        let class = map.get(id).cloned().unwrap_or(class.to_string());
        let period = (class.starts_with("Satellite") && cons.len() < 1000).then_some(cons.len() as u32);
        // structure as written in the library that refrain puts out
        let parts = h.split_whitespace().find_map(|x| x.strip_prefix("parts=")).unwrap_or("").split(',').filter_map(|x| {
            let (k, r) = x.split_once(':')?;
            let (a, b) = r.split_once('-')?;
            let k = match k { "Ltr5" => Part::Ltr5, "Internal" => Part::Internal, "Ltr3" => Part::Ltr3, _ => return None };
            Some((k, a.parse::<u32>().ok()?.checked_sub(1)?, b.parse().ok()?))
        }).collect();
        Model { id: id.into(), class, cons, parts, domains: vec![], ev: Default::default(), period }
    }).collect();
    let to = tandem::TandemOpts::default();
    let ssr = tandem::simple(&g, &to);
    let mut sm = Mask::new(g.span());
    for x in &ssr { sm.set(x.iv); }
    let arr = tandem::arrays(&g, &Scoring::new(0.18, g.gc()), &sm, &to);
    log(format!("{} bp, {} models, {} simple repeats, {} arrays", g.total(), models.len(), ssr.len(), arr.len()));
    let mut o = AnnotOpts::default();
    if let Some(x) = arg("--fdr") { o.fdr = x.parse().unwrap(); }
    if let Some(x) = arg("--floor") { o.floor = x.parse().unwrap(); }
    let v = annotate(&g, &models, &arr, &ssr, &o, &log);
    let mut w = std::io::BufWriter::new(std::fs::File::create(&a[3]).unwrap());
    for x in &v {
        let (s, p) = g.local(x.iv.s);
        let m = &models[x.model as usize];
        writeln!(w, "{}\t{}\t{}\t{}\t{}\t{}\t{:.3}\t{}\t{}\t{}\t{}\t{}", g.names[s], p, p + x.iv.len(), m.class, m.id, if x.rev { '-' } else { '+' }, x.div, x.copy, x.nest, x.ms, x.me, x.score).unwrap();
    }
}
