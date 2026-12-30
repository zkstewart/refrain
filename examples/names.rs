//! names PREFIX: the last step of naming (names.rs) on a finished run made without it. Reads PREFIX.library.fasta, .families.tsv and .gff3;
//! prints family, class and, where it changed, the old class and why. Takes seconds.
use rayon::prelude::*;
use refrain::{names, protein, seq::*, types::*};
use std::collections::HashMap;
fn main() {
    let p = std::env::args().nth(1).unwrap();
    let db = protein::Db::bundled();
    let text = |x: &str| std::fs::read_to_string(format!("{p}.{x}")).unwrap();
    let info: HashMap<String, Vec<String>> = text("families.tsv").lines().map(|l| { let f: Vec<String> = l.split('\t').map(str::to_string).collect(); (f[0].clone(), f) }).collect();
    let mut models: Vec<Model> = read_fasta(&format!("{p}.library.fasta")).unwrap().into_par_iter().map(|(h, cons)| {
        let (id, class) = h.split_whitespace().next().unwrap().split_once('#').unwrap();
        let f = &info[id];
        let num = |i: usize| f[i].parse::<f32>().unwrap_or(0.0);
        let domains = if class.starts_with("Satellite") { vec![] } else { db.search(&cons, 1e-3, 1e6) };
        let ev = Evidence { confidence: num(6), independent: num(7) as u32, full_length: num(8) as u32, tsd_len: num(9) as u8, tsd_llr: num(10), edge5_llr: num(11), edge3_llr: num(12), tir_len: num(13) as u32, ltr_len: num(14) as u32,
            notes: f[16].split("; ").map(str::to_string).collect() };
        Model { id: id.into(), class: class.into(), period: class.starts_with("Satellite").then_some(cons.len() as u32), cons, parts: vec![], domains, ev }
    }).collect();
    let at: HashMap<&str, u32> = models.iter().enumerate().map(|(i, m)| (m.id.as_str(), i as u32)).collect();
    let annots: Vec<Annot> = text("gff3").lines().filter_map(|l| {
        let t: Vec<&str> = l.split_once("Target=")?.1.split([' ', ';']).collect();
        let (s, e): (u32, u32) = (t[1].parse().ok()?, t[2].parse().ok()?);
        (e >= s && s > 0).then_some(Annot { iv: Iv::new(0, 1), rev: false, model: *at.get(t[0])?, ms: s - 1, me: e, score: 0, div: 0.0, copy: 0, nest: 0 })
    }).collect();
    let old: Vec<String> = models.iter().map(|m| m.class.clone()).collect();
    let (n, lost) = names::settle(&mut models, &annots, 0.42);
    eprintln!("{p}: {} families, {n} renamed, {lost} without a name now", models.len());
    for (m, old) in models.iter().zip(old) { println!("{}\t{}{}", m.id, m.class, if m.class == old { String::new() } else { format!("\t{old}\t{}", m.ev.notes.last().unwrap()) }); }
}
