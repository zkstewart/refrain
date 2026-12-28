//! What the pieces on every stretch of a library show, to fit the weights in `genes.rs` (`eval/fit_genes.py`):
//! genes GENOME RUN.gff3 LIBRARY.fasta PIECES.bed [PROFILES] > stretches.tsv, with the pieces from the annotate
//! example. Profiles built without the organism at hand (`assets/PROFILES.md`) tell how the rules fare in one
//! whose transposons are known less well: they also protect these from being taken for genes.
use rayon::prelude::*;
use refrain::{codon::*, genes, protein, seq::*, types::*};
use std::collections::HashMap;
fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let g = Genome::read(&a[0]).unwrap();
    let id: HashMap<&str, usize> = g.names.iter().enumerate().map(|(i, n)| (n.as_str(), i)).collect();
    let db = match a.get(4) { Some(p) => protein::Db::load(p).unwrap(), None => protein::Db::bundled() };
    let models: Vec<Model> = read_fasta(&a[2]).unwrap().into_par_iter().with_max_len(1).map(|(h, cons)| {
        let (i, c) = h.split_whitespace().next().unwrap().split_once('#').unwrap();
        Model { id: i.into(), class: c.into(), parts: vec![], domains: db.search(&cons, 1e-3, 1e6), ev: Evidence::default(), period: c.starts_with("Satellite").then_some(cons.len() as u32), cons }
    }).collect();
    let of: HashMap<&str, usize> = models.iter().enumerate().map(|(i, m)| (m.id.as_str(), i)).collect();
    let lines = |p: &str| std::io::BufRead::lines(std::io::BufReader::new(std::fs::File::open(p).unwrap())).map(|l| l.unwrap());
    let at = |s: &str, b: &str, e: &str, k: u32| { let o = g.offs[id[s]]; Iv::new(o + b.parse::<u32>().unwrap() - k, o + e.parse::<u32>().unwrap()) };
    // arrays, simple repeats and low complexity come from the run
    let mut mask = Mask::new(g.span());
    for l in lines(&a[1]).filter(|l| !l.starts_with('#')) {
        let t: Vec<&str> = l.split('\t').collect();
        let name = t[8].split("Name=").nth(1).unwrap().split(';').next().unwrap();
        if !of.contains_key(name) { mask.set(at(t[0], t[3], t[4], 1)); }
    }
    let annots: Vec<Annot> = lines(&a[3]).map(|l| {
        let t: Vec<&str> = l.split('\t').collect();
        Annot { iv: at(t[0], t[1], t[2], 0), rev: t[5] == "-", model: of[t[4]] as u32, ms: t[9].parse().unwrap(), me: t[10].parse().unwrap(), score: t[11].parse().unwrap(), div: 0.0, copy: 0, nest: 0 }
    }).collect();
    for x in &annots { mask.set(x.iv); }
    let codons = Codons::train(&g, &mask);
    println!("family\tclass\tstart\tend\tpieces\tbases\ttransposon\t{}", genes::NAMES.join("\t"));
    for s in genes::stretches(&g, &models, &annots, &mask, &mask, codons.as_ref(), &db) {
        let m = &models[s.model];
        println!("{}\t{}\t{}\t{}\t{}\t{}\t{:.0}\t{}", m.id, m.class, s.at.s, s.at.e, s.pieces, s.bases, s.te, s.x.map(|v| format!("{v:.3}")).join("\t"));
    }
}
