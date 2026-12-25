//! relabel PREFIX [profiles.hmm]: what the present profiles and rules would call the families of a finished run.
//! Reads PREFIX.library.fasta, .families.tsv and .gff3; prints family, class, old class and reasons.
use rayon::prelude::*;
use refrain::{pipeline, protein, seq::*, types::*};
use std::collections::HashMap;
fn main() {
    let a: Vec<String> = std::env::args().collect();
    let db = match a.get(2) { Some(p) => protein::Db::load(p).unwrap(), None => protein::Db::bundled() };
    let text = |x: &str| std::fs::read_to_string(format!("{}.{x}", a[1])).unwrap();
    let info: HashMap<String, Vec<String>> = text("families.tsv").lines().map(|l| { let f: Vec<String> = l.split('\t').map(str::to_string).collect(); (f[0].clone(), f) }).collect();
    let lib = read_fasta(&format!("{}.library.fasta", a[1])).unwrap();
    let order = |c: &str| c.split('/').next().unwrap_or("").to_string();
    let mut models: Vec<Model> = lib.par_iter().map(|(h, cons)| {
        let (id, old) = h.split_whitespace().next().unwrap().split_once('#').unwrap();
        let f = info.get(id);
        let num = |i: usize| f.and_then(|f| f[i].parse::<f32>().ok()).unwrap_or(0.0);
        let mut notes: Vec<String> = f.map_or(vec![], |f| f[16].split("; ").map(str::to_string).collect());
        let domains = if old.starts_with("Satellite") { vec![] } else { db.search(cons, 1e-3, 1e6) };
        let mut class = old.to_string();
        if let Some((c, p, why)) = protein::classify(&domains, cons.len()) {
            if c != "host" && c != class && !(c.ends_with("Unknown") && class != "Unknown") && (class == "Unknown" || order(&c) == order(old) || p >= 0.5) { class = c; notes.extend(why); }
        }
        Model { id: id.into(), class, cons: cons.clone(), parts: vec![], domains, ev: Evidence { confidence: num(6), independent: num(7) as u32, ltr_len: num(14) as u32, notes, ..Default::default() }, period: None }
    }).collect();
    let at: HashMap<String, u32> = models.iter().enumerate().map(|(i, m)| (m.id.clone(), i as u32)).collect();
    let annots: Vec<Annot> = text("gff3").lines().filter_map(|l| {
        let t: Vec<&str> = l.split_once("Target=")?.1.split([' ', ';']).collect();
        Some(Annot { iv: Iv::new(0, 1), rev: false, model: *at.get(t[0])?, ms: t[1].parse::<u32>().ok()? - 1, me: t[2].parse().ok()?, score: 0, div: 0.0, copy: 0, nest: 0 })
    }).collect();
    let n = pipeline::name_composites(&mut models, &annots, 0.42);
    eprintln!("{} families, {n} composites renamed", models.len());
    for (m, (h, _)) in models.iter().zip(&lib) {
        let old = h.split_whitespace().next().unwrap().split_once('#').unwrap().1;
        println!("{}\t{}{}", m.id, m.class, if m.class == old { String::new() } else { format!("\t{old}\t{}", m.ev.notes.join("; ")) });
    }
}
