//! Scores of the codon model: codon GENOME MASK.bed CLASS=FILE.bed ...
//! Quantiles of the best coding stretch in pieces of 60-400 bp of each file, and of the unmasked genome read backwards.
use refrain::{codon::*, seq::*};
use rayon::prelude::*;
use std::collections::HashMap;
fn bed(p: &str, id: &HashMap<&str, usize>, g: &Genome) -> Vec<Iv> {
    std::fs::read_to_string(p).unwrap().lines().filter_map(|l| { let t: Vec<&str> = l.split('\t').collect(); let i = *id.get(t[0])?; Some(Iv::new(g.offs[i] + t[1].parse::<u32>().ok()?, g.offs[i] + t[2].parse::<u32>().ok()?)) }).collect()
}
fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let g = Genome::read(&a[0]).unwrap();
    let id: HashMap<&str, usize> = g.names.iter().enumerate().map(|(i, n)| (n.as_str(), i)).collect();
    let mut m = Mask::new(g.span());
    for iv in bed(&a[1], &id, &g) { m.set(iv); }
    let c = Codons::train(&g, &m).expect("too little coding sequence");
    let mut sets: Vec<(String, Vec<(Iv, bool)>)> = a[2..].iter().map(|x| { let (n, p) = x.split_once('=').unwrap(); (n.to_string(), bed(p, &id, &g).into_iter().map(|v| (v, false)).collect()) }).collect();
    let mut back = vec![];
    for i in 0..g.names.len() { let mut p = g.offs[i]; while p + 200 <= g.offs[i] + g.lens[i] { if (p..p + 200).all(|q| !m.get(q as usize) && g.codes[q as usize] < 4) { back.push((Iv::new(p, p + 200), true)); } p += 2000; } }
    sets.push(("backwards".into(), back));
    for (n, v) in sets {
        for (lo, hi) in [(60, 120), (120, 250), (250, 400)] {
            let mut s: Vec<f32> = v.par_iter().filter(|x| (lo..hi).contains(&x.0.len())).map(|x| { let mut y = g.slice(x.0).to_vec(); if x.1 { y.reverse(); } c.best(&y).score }).collect();
            if s.len() < 50 { continue; }
            s.sort_by(f32::total_cmp);
            let above = |t: f32| 100.0 * (s.len() - s.partition_point(|&x| x < t)) as f64 / s.len() as f64;
            println!("{n:12} {lo}-{hi} bp n {:6}: median {:5.1} | above 2: {:5.1}% 3: {:5.1}% 4: {:5.1}% 5: {:5.1}% 6: {:5.1}% 8: {:5.1}% 10: {:5.1}%", s.len(), s[s.len() / 2], above(2.), above(3.), above(4.), above(5.), above(6.), above(8.), above(10.));
        }
    }
}
