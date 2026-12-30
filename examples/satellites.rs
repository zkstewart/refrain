//! Evidence that the satellite families of a finished run are proteins: satellites GENOME RUN.gff3 > families.tsv
//! Arrays are found again, and the run tells what is repeat and what may teach codon use.
use refrain::{align::*, frames, protein, satellites, seq::*, tandem::*};
use std::{collections::HashMap, io::BufRead};
fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let g = Genome::read(&a[0]).unwrap();
    let (sc, o) = (Scoring::new(0.18, g.gc()), TandemOpts::default());
    let mut m = Mask::new(g.span());
    for a in simple(&g, &o) { m.set(a.iv); }
    let mut tandems = arrays(&g, &sc, &m, &o);
    tandems.sort_by_key(|a| a.iv);
    for a in &tandems { m.set(a.iv); }
    let id: HashMap<&str, usize> = g.names.iter().enumerate().map(|(i, n)| (n.as_str(), i)).collect();
    for l in std::io::BufReader::new(std::fs::File::open(&a[1]).unwrap()).lines().map(|l| l.unwrap()).filter(|l| !l.starts_with('#')) {
        let t: Vec<&str> = l.split('\t').collect();
        let o = g.offs[id[t[0]]];
        m.set(Iv::new(o + t[3].parse::<u32>().unwrap() - 1, o + t[4].parse::<u32>().unwrap()));
    }
    // dispersed repeats alone
    let mut other = Mask::new(g.span());
    for l in std::io::BufReader::new(std::fs::File::open(&a[1]).unwrap()).lines().map(|l| l.unwrap()).filter(|l| l.contains("Target=") && !l.contains("Name=sat")) {
        let t: Vec<&str> = l.split('\t').collect();
        let o = g.offs[id[t[0]]];
        other.set(Iv::new(o + t[3].parse::<u32>().unwrap() - 1, o + t[4].parse::<u32>().unwrap()));
    }
    let r = frames::Reader::new(&g, &m).expect("too little to learn from");
    println!("family\tunit\tarrays\tbases\tclosed\topen\tcodons\tframe\tkept\tflanks\tspared\tduplicated\tplaces\tclass");
    let mut sats = satellites::families(&g, &tandems);
    satellites::ask(&g, &protein::Db::bundled(), &tandems, &mut sats);
    for x in sats {
        let mut v: Vec<&Array> = x.arrays.iter().map(|&i| &tandems[i]).collect();
        v.sort_unstable_by_key(|a| (std::cmp::Reverse(a.iv.len()), a.iv.s));
        let most = &v[..v.len().min(satellites::MOST)];
        let ([c, u, k], t, s, d) = (r.evidence(&g, &v), r.flanks(&g, &other, &v), r.spared(&g, most), satellites::duplicated(&g, &m, most));
        let at: Vec<String> = v.iter().map(|a| { let (q, p) = g.local(a.iv.s); format!("{}:{}-{}", g.names[q], p, p + a.iv.len()) }).collect();
        println!("{}\t{}\t{}\t{}\t{}\t{}\t{c:.1}\t{u:.1}\t{k:.1}\t{t:.1}\t{s:.1}\t{}\t{}\t{}", x.model.id, x.model.cons.len(), v.len(), v.iter().map(|a| a.iv.len() as u64).sum::<u64>(), x.closed as u8, frames::open(&g, &v) as u8, d as u8, at.join(","), x.model.class);
    }
}
