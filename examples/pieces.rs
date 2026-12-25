//! Coding evidence for every annotated piece of a finished run: pieces GENOME RUN_PREFIX > pieces.tsv
//! Columns: seq, start, end, family, class, score and stretch of the genomic copy, score of the model
//! where it aligns, bits of transposon domains there, completeness of the copy, divergence.
use rayon::prelude::*;
use refrain::{codon::*, protein, seq::*};
use std::collections::HashMap;
fn main() {
    let a: Vec<String> = std::env::args().collect();
    let g = Genome::read(&a[1]).unwrap();
    let db = protein::Db::bundled();
    let lib: HashMap<String, (Vec<u8>, Vec<(u32, u32, f32)>)> = read_fasta(&format!("{}.library.fasta", a[2])).unwrap().into_par_iter().with_max_len(4).map(|(h, s)| {
        let d = db.search(&s, 1e-3, 1e6).into_iter().filter(|d| !matches!(d.class.as_str(), "host" | "Ambiguous" | "Unknown")).map(|d| (d.s, d.e, d.bits)).collect();
        (h.split('#').next().unwrap().to_string(), (s, d))
    }).collect();
    let gff = std::fs::read_to_string(format!("{}.gff3", a[2])).unwrap();
    let at: HashMap<&str, u32> = g.names.iter().zip(&g.offs).map(|(n, o)| (n.as_str(), *o)).collect();
    let rows: Vec<(Iv, &str, String, String, u32, u32, &str)> = gff.lines().filter(|l| !l.starts_with('#')).map(|l| {
        let t: Vec<&str> = l.split('\t').collect();
        let k = |k: &str| t[8].split(k).nth(1).unwrap_or("").split(';').next().unwrap().to_string();
        let tg = k("Target=");
        let w: Vec<&str> = tg.split(' ').collect();
        let o = at[t[0]];
        (Iv::new(o + t[3].parse::<u32>().unwrap() - 1, o + t[4].parse::<u32>().unwrap()), t[0], k("Name="), k("Classification="), w[1].parse().unwrap_or(1), w[2].parse().unwrap_or(1), l)
    }).collect();
    let mut mask = Mask::new(g.span());
    for r in &rows { mask.set(r.0); }
    let m = Codons::train(&g, &mask).unwrap();
    // coding stretches outside annotated repeats, as context
    let ctx: Vec<(u32, u32, f32, bool)> = (0..g.names.len()).into_par_iter().flat_map_iter(|i| {
        let (o, l) = (g.offs[i], g.lens[i]);
        let mut v = vec![];
        let mut p = o;
        while p < o + l {
            let mut q = p;
            while q < o + l && !mask.get(q as usize) && q - p < 600 { q += 1; }
            if q - p >= 60 { let b = m.best(&g.codes[p as usize..q as usize]); if b.score >= 10.0 { v.push((p + b.s, p + b.e, b.score, b.rev)); } }
            p = if q - p >= 600 { q - 100 } else { q + 1 };
        }
        v
    }).collect();
    let near = |iv: Iv, rev: bool| -> (f32, f32) {
        let side = |lo: u32, hi: u32| { let i = ctx.partition_point(|x| x.1 < lo); ctx[i..].iter().take_while(|x| x.0 < hi).filter(|x| x.3 == rev).map(|x| x.2).fold(0.0f32, f32::max) };
        (side(iv.s.saturating_sub(1500), iv.s), side(iv.e, iv.e + 1500))
    };
    let o: Vec<String> = rows.par_iter().filter(|r| r.0.len() >= 50 && lib.contains_key(&r.2) && !r.3.starts_with("Satellite")).map(|r| {
        let (cons, dom) = &lib[&r.2];
        let b = m.best(g.slice(r.0));
        let (s, e) = ((r.4 - 1).min(cons.len() as u32), r.5.min(cons.len() as u32));
        let q = m.best(&cons[s as usize..e.max(s) as usize]);
        let bits: f32 = dom.iter().filter(|d| d.0 < e && s < d.1).map(|d| d.2).sum();
        let (_, p) = g.local(r.0.s);
        let (n1, n2) = near(r.0, b.rev);
        let div = r.6.split("Divergence=").nth(1).unwrap_or("0").split(';').next().unwrap();
        format!("{}\t{}\t{}\t{}\t{}\t{:.1}\t{}\t{:.1}\t{:.0}\t{:.3}\t{}\t{n1:.0}\t{n2:.0}", r.1, p, p + r.0.len(), r.2, r.3, b.score, b.len(), q.score, bits, (e - s) as f32 / cons.len() as f32, div)
    }).collect();
    for l in o { println!("{l}"); }
}
