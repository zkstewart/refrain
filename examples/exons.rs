//! Exon release on a finished run: exons GENOME RUN.gff3 RUN.library.fasta CDS.bed TRUTH.bed
use refrain::{codon::*, exons, protein, seq::*, types::*};
use rayon::prelude::*;
use std::collections::HashMap;
fn bed(p: &str, id: &HashMap<&str, usize>, g: &Genome) -> Mask {
    let mut m = Mask::new(g.span());
    for l in std::fs::read_to_string(p).unwrap().lines() { let t: Vec<&str> = l.split('\t').collect(); if let Some(&i) = id.get(t[0]) { m.set(Iv::new(g.offs[i] + t[1].parse::<u32>().unwrap(), g.offs[i] + t[2].parse::<u32>().unwrap())); } }
    m
}
fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let g = Genome::read(&a[0]).unwrap();
    let id: HashMap<&str, usize> = g.names.iter().enumerate().map(|(i, n)| (n.as_str(), i)).collect();
    let db = protein::Db::bundled();
    let models: Vec<Model> = read_fasta(&a[2]).unwrap().into_par_iter().map(|(h, cons)| { let (i, c) = h.split_whitespace().next().unwrap().split_once('#').unwrap(); let domains = db.search(&cons, 1e-3, 1e6); Model { id: i.into(), class: c.into(), cons, parts: vec![], domains, ev: Evidence::default(), period: c.starts_with("Satellite").then_some(1) } }).collect();
    let of: HashMap<&str, usize> = models.iter().enumerate().map(|(i, m)| (m.id.as_str(), i)).collect();
    let (mut v, mut simple) = (vec![], Mask::new(g.span()));
    for l in std::fs::read_to_string(&a[1]).unwrap().lines().filter(|l| !l.starts_with('#')) {
        let t: Vec<&str> = l.split('\t').collect();
        let i = id[t[0]];
        let iv = Iv::new(g.offs[i] + t[3].parse::<u32>().unwrap() - 1, g.offs[i] + t[4].parse::<u32>().unwrap());
        let get = |k: &str| t[8].split(';').find_map(|x| x.strip_prefix(k));
        match get("Name=").and_then(|n| of.get(n)) {
            Some(&m) => { let q: Vec<u32> = get("Target=").unwrap().split(' ').skip(1).take(2).map(|x| x.parse().unwrap()).collect(); v.push(Annot { iv, rev: t[6] == "-", model: m as u32, ms: q[0] - 1, me: q[1], score: 0, div: 0.0, copy: 0, nest: 0 }); }
            None => simple.set(iv),
        }
    }
    let (cds, te) = (bed(&a[3], &id, &g), bed(&a[4], &id, &g));
    let mut mask = simple.clone();
    for x in &v { mask.set(x.iv); }
    let r = refrain::frames::Reader::new(&g, &mask);
    let c = Codons::train(&g, &mask).expect("too little coding sequence");
    let count = |m: &Mask| { let (mut c0, mut t0, mut o) = (0, 0, 0); for p in 0..g.span() { if m.get(p) { if cds.get(p) { c0 += 1; } else if te.get(p) { t0 += 1; } else { o += 1; } } } (c0, t0, o) };
    let before = count(&mask);
    let (n, bp) = exons::release(&g, &mut v, &models, &simple, Some(&c), r.as_ref(), &db);
    let mut m = simple; for x in &v { m.set(x.iv); }
    let after = count(&m);
    println!("cut-offs {:.1} {:.1}; {n} pieces, {bp} bp; masked host CDS {} -> {}, reference repeats {} -> {}, other {} -> {}", c.likely, c.sure, before.0, after.0, before.1, after.1, before.2, after.2);
}
