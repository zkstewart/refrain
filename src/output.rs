//! Output files: GFF3, RepeatMasker-style .out, classified library, family table, summary and
//! soft-masked genome.

use crate::seq::*;
use crate::tandem::Array;
use crate::types::*;
use std::collections::BTreeMap;
use std::io::{BufRead, BufWriter, Write};

/// Everything a run produces.
pub struct Results<'a> {
    pub g: &'a Genome,
    pub models: &'a [Model],
    pub annots: &'a [Annot],
    pub arrays: &'a [Array],
    pub simple: &'a [Array],
    pub low: &'a [Array],
}

/// A file that only takes its final name once complete, so an interrupted run never leaves
/// something that looks finished.
struct Out { w: BufWriter<std::fs::File>, tmp: String, path: String }
impl Out {
    fn new(path: String) -> std::io::Result<Out> {
        let tmp = format!("{path}.incomplete");
        Ok(Out { w: BufWriter::with_capacity(1 << 20, std::fs::File::create(&tmp)?), tmp, path })
    }
    fn done(mut self) -> std::io::Result<()> { self.w.flush()?; std::fs::rename(&self.tmp, &self.path) }
}

/// Families that were found but not trusted, with the evidence, so that the decision can be reviewed.
pub fn write_rejected(v: &[Model], prefix: &str) -> std::io::Result<()> {
    let mut o = Out::new(format!("{prefix}.rejected.fasta"))?;
    for m in v {
        write_fasta(&mut o.w, &format!("{}#{} confidence={:.2} independent_copies={} full_length={} edges={:.1}/{:.1} tsd={}:{:.1} tir={} ltr={} notes={}", m.id, m.class, m.ev.confidence, m.ev.independent, m.ev.full_length,
            m.ev.edge5_llr, m.ev.edge3_llr, m.ev.tsd_len, m.ev.tsd_llr, m.ev.tir_len, m.ev.ltr_len, m.ev.notes.join("; ")), &m.cons)?;
    }
    o.done()
}

pub const SUFFIXES: [&str; 7] = ["rejected.fasta", "gff3", "out", "library.fasta", "families.tsv", "summary.txt", "masked.fasta"];

/// GFF3 feature type (Sequence Ontology term) for a class.
fn so_term(c: &str) -> &'static str {
    let l = c.to_ascii_lowercase();
    if l.starts_with("ltr/copia") { "Copia_LTR_retrotransposon" }
    else if l.starts_with("ltr/gypsy") { "Gypsy_LTR_retrotransposon" }
    else if l.starts_with("ltr") { "LTR_retrotransposon" }
    else if l.starts_with("line") { "LINE_element" }
    else if l.starts_with("sine") { "SINE_element" }
    else if l.contains("helitron") { "helitron" }
    else if l.starts_with("dna") || l.starts_with("tir") { "terminal_inverted_repeat_element" }
    else if l.starts_with("pararetro") { "endogenous_retroviral_sequence" }
    else if l.starts_with("satellite") { "satellite_DNA" }
    else if l.starts_with("tandem") { "tandem_repeat" }
    else if l.starts_with("simple") { "microsatellite" }
    else if l.starts_with("low") { "low_complexity_region" }
    else if l.starts_with("rrna") { "rRNA_gene" }
    else { "repeat_region" }
}

/// Class label of a tandem array that no library model describes.
pub fn array_class(a: &Array) -> &'static str { if a.unit.is_empty() { "Low_complexity" } else if a.period < 10 { "Simple_repeat" } else { "Tandem_repeat" } }

/// `gene`: part of a host gene, which nobody should mask
/// `ms`, `me`: first and last base in the repeat, counted from 1
struct Row { gene: bool, iv: Iv, rev: bool, name: String, class: String, score: i32, div: f32, ms: u32, me: u32, mlen: u32, copy: u32, attrs: String }

fn rows(r: &Results) -> Vec<Row> {
    let mut v: Vec<Row> = vec![];
    for a in r.annots {
        let m = &r.models[a.model as usize];
        v.push(Row { gene: false, iv: a.iv, rev: a.rev, name: m.id.clone(), class: m.class.clone(), score: a.score, div: a.div, ms: a.ms + 1, me: a.me, mlen: m.cons.len() as u32, copy: a.copy,
            attrs: format!("Insertion=I{};Nesting={}", a.copy, a.nest) });
    }
    let mut covered = Mask::new(r.g.span());
    for a in r.annots { covered.set(a.iv); }
    let base = r.annots.iter().map(|a| a.copy + 1).max().unwrap_or(0);
    let mut n = 0;
    for a in r.arrays.iter().chain(r.simple) {
        // arrays already labelled through a satellite family are not listed twice
        if covered.frac(a.iv) > 0.5 { continue; }
        covered.set(a.iv);
        let u = decode(&a.unit);
        let name = if a.unit.len() <= 12 { format!("({u})n") } else { format!("tandem_{}bp", a.period) };
        v.push(Row { gene: a.coding, iv: a.iv, rev: false, name, class: array_class(a).into(), score: a.score, div: 1.0 - a.ident, ms: 1, me: a.iv.len(), mlen: a.iv.len(), copy: base + n,
            attrs: format!("Period={};Copies={:.1}{}{}", a.period, a.copies, if a.coding { ";Coding=yes" } else { "" }, if a.unit.len() > 12 && a.unit.len() <= 400 { format!(";Unit={u}") } else { String::new() }) });
        n += 1;
    }
    for a in r.low {
        if covered.frac(a.iv) > 0.5 { continue; }
        v.push(Row { gene: a.coding, iv: a.iv, rev: false, name: "low_complexity".into(), class: array_class(a).into(), score: a.score, div: 0.0, ms: 1, me: a.iv.len(), mlen: a.iv.len(), copy: base + n, attrs: if a.coding { "Coding=yes".into() } else { String::new() } });
        n += 1;
    }
    v.sort_by(|a, b| (a.iv, &a.name).cmp(&(b.iv, &b.name)));
    v
}

pub fn write_all(r: &Results, prefix: &str, mask: Option<&str>) -> std::io::Result<()> {
    let rows = rows(r);
    let g = r.g;

    let mut o = Out::new(format!("{prefix}.gff3"))?;
    writeln!(o.w, "##gff-version 3")?;
    for (n, l) in g.names.iter().zip(&g.lens) { writeln!(o.w, "##sequence-region {n} 1 {l}")?; }
    for (i, x) in rows.iter().enumerate() {
        let (s, p) = g.local(x.iv.s);
        writeln!(o.w, "{}\trefrain\t{}\t{}\t{}\t{}\t{}\t.\tID=R{};Name={};Classification={};Target={} {} {};Divergence={:.3}{}{}",
            g.names[s], so_term(&x.class), p + 1, p + x.iv.len(), x.score, if x.rev { '-' } else { '+' }, i + 1, x.name, x.class, x.name, x.ms, x.me, x.div,
            if x.attrs.is_empty() { "" } else { ";" }, x.attrs)?;
    }
    o.done()?;
    // everything else is about repeats: tools that mask by it would hide the genes
    let repeats: Vec<&Row> = rows.iter().filter(|x| !x.gene).collect();

    let mut o = Out::new(format!("{prefix}.out"))?;
    writeln!(o.w, "   SW   perc perc perc  query     position in query           matching   repeat          position in repeat\nscore   div. del. ins.  sequence  begin end          (left)   repeat     class/family  begin  end    (left)  ID\n")?;
    for x in &repeats {
        let (s, p) = g.local(x.iv.s);
        let (b, e) = (p + 1, p + x.iv.len());
        let left = format!("({})", x.mlen.saturating_sub(x.me));
        let (c1, c2, c3) = if x.rev { (left, x.me.to_string(), x.ms.to_string()) } else { (x.ms.to_string(), x.me.to_string(), left) };
        writeln!(o.w, "{:>6} {:>5.1}  0.0  0.0  {} {} {} ({}) {} {} {} {} {} {} {}", x.score, x.div * 100.0, g.names[s], b, e, g.lens[s] - e, if x.rev { 'C' } else { '+' }, x.name, x.class, c1, c2, c3, x.copy + 1)?;
    }
    o.done()?;

    let mut o = Out::new(format!("{prefix}.library.fasta"))?;
    for m in r.models {
        let parts: Vec<String> = m.parts.iter().map(|p| format!("{:?}:{}-{}", p.0, p.1 + 1, p.2)).collect();
        write_fasta(&mut o.w, &format!("{}#{} confidence={:.2} independent_copies={}{}", m.id, m.class, m.ev.confidence, m.ev.independent, if parts.is_empty() { String::new() } else { format!(" parts={}", parts.join(",")) }), &m.cons)?;
    }
    o.done()?;

    // per-family table
    let mut fam: Vec<(u64, std::collections::HashSet<u32>, f64)> = vec![Default::default(); r.models.len()];
    for a in r.annots { let f = &mut fam[a.model as usize]; f.0 += a.iv.len() as u64; f.1.insert(a.copy); f.2 += a.div as f64 * a.iv.len() as f64; }
    let mut o = Out::new(format!("{prefix}.families.tsv"))?;
    writeln!(o.w, "family\tclass\tlength\tinsertions\tbases\tmean_divergence\tconfidence\tindependent_copies\tfull_length\ttsd_length\ttsd_llr\tedge5_llr\tedge3_llr\ttir_length\tltr_length\tdomains\tnotes")?;
    for (m, f) in r.models.iter().zip(&fam) {
        let mut d: Vec<String> = vec![];
        for x in &m.domains { let s = format!("{}:{}", x.class, x.role); if !d.contains(&s) { d.push(s); } }
        writeln!(o.w, "{}\t{}\t{}\t{}\t{}\t{:.4}\t{:.2}\t{}\t{}\t{}\t{:.1}\t{:.1}\t{:.1}\t{}\t{}\t{}\t{}", m.id, m.class, m.cons.len(), f.1.len(), f.0, if f.0 > 0 { f.2 / f.0 as f64 } else { 0.0 },
            m.ev.confidence, m.ev.independent, m.ev.full_length, m.ev.tsd_len, m.ev.tsd_llr, m.ev.edge5_llr, m.ev.edge3_llr, m.ev.tir_len, m.ev.ltr_len, d.join(","), m.ev.notes.join("; "))?;
    }
    o.done()?;

    let mut o = Out::new(format!("{prefix}.summary.txt"))?;
    o.w.write_all(summary(r, &repeats).as_bytes())?;
    o.done()?;

    if let Some(genome) = mask {
        let mut m = Mask::new(g.span());
        for x in &repeats { m.set(x.iv); }
        let mut o = Out::new(format!("{prefix}.masked.fasta"))?;
        // stream the original so that headers, line lengths and ambiguity codes survive
        let mut r = open(genome)?;
        let mut line = Vec::new();
        let (mut i, mut p) = (0, 0usize);
        while { line.clear(); r.read_until(b'\n', &mut line)? > 0 } {
            if line[0] == b'>' { p = g.offs[i] as usize; i += 1; }
            else { for c in line.iter_mut().filter(|c| c.is_ascii_alphabetic() || **c == b'*' || **c == b'-') { *c = if m.get(p) { c.to_ascii_lowercase() } else { c.to_ascii_uppercase() }; p += 1; } }
            o.w.write_all(&line)?;
        }
        o.done()?;
    } else {
        // one of an earlier run would not fit the new annotation
        let old = format!("{prefix}.masked.fasta");
        if std::path::Path::new(&old).exists() { std::fs::remove_file(old)?; }
    }
    Ok(())
}

fn summary(r: &Results, rows: &[&Row]) -> String {
    use std::fmt::Write;
    let n = r.g.acgt().max(1) as f64;
    let mut t: BTreeMap<&str, BTreeMap<&str, (std::collections::HashSet<u32>, u64)>> = BTreeMap::new();
    let mut m = Mask::new(r.g.span());
    let mut inter = Mask::new(r.g.span());
    for x in rows {
        let top = x.class.split('/').next().unwrap();
        let e = t.entry(top).or_default().entry(&x.class).or_default();
        e.0.insert(x.copy); e.1 += x.iv.len() as u64;
        m.set(x.iv);
        if !matches!(top, "Satellite" | "Tandem_repeat" | "Simple_repeat" | "Low_complexity") { inter.set(x.iv); }
    }
    let mut s = String::new();
    let _ = writeln!(s, "sequences: {}\ntotal length: {} bp ({} bp excluding N)\nGC: {:.2} %\nfamilies: {}\n", r.g.names.len(), r.g.total(), r.g.acgt(), r.g.gc() * 100.0, r.models.len());
    let _ = writeln!(s, "{:<28}{:>12}{:>16}{:>10}", "class", "insertions", "bases", "% genome");
    for (top, sub) in &t {
        let (c, b) = sub.values().fold((0, 0), |a, x| (a.0 + x.0.len(), a.1 + x.1));
        let _ = writeln!(s, "{top:<28}{c:>12}{b:>16}{:>10.2}", b as f64 / n * 100.0);
        if sub.len() > 1 || !sub.contains_key(top) { for (k, x) in sub { let _ = writeln!(s, "  {k:<26}{:>12}{:>16}{:>10.2}", x.0.len(), x.1, x.1 as f64 / n * 100.0); } }
    }
    let _ = writeln!(s, "\ninterspersed repeats: {} bp ({:.2} %)\nall repeats: {} bp ({:.2} %)", inter.count(), inter.count() as f64 / n * 100.0, m.count(), m.count() as f64 / n * 100.0);
    s
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn what_belongs_to_genes_is_listed_and_stays_visible() {
        let g = Genome::from_seqs(&[("a".into(), Rng(4).seq(300))]);
        let array = |s: u32, e: u32, unit: &[u8], coding: bool| Array { iv: Iv::new(g.offs[0] + s, g.offs[0] + e), period: 15, unit: unit.to_vec(), copies: 3.0, ident: 1.0, score: 100, coding };
        let (arrays, low) = ([array(20, 65, &[0; 15], true), array(80, 125, &[1; 15], false)], [array(150, 190, &[], true), array(210, 250, &[], false)]);
        let d = std::env::temp_dir().join(format!("refrain_output_{}", std::process::id()));
        std::fs::create_dir_all(&d).unwrap();
        let (fa, out) = (d.join("g.fa"), d.join("o"));
        std::fs::write(&fa, format!(">a\n{}\n", decode(g.slice(g.bounds(g.offs[0]))))).unwrap();
        let model = Model { id: "m".into(), class: "Unknown".into(), cons: vec![0; 60], parts: vec![], domains: vec![], ev: Evidence::default(), period: None };
        let annots = [false, true].map(|rev| Annot { iv: Iv::new(g.offs[0] + 260, g.offs[0] + 270), rev, model: 0, ms: 5, me: 15, score: 90, div: 0.1, copy: 0, nest: 0 });
        // positions in the repeat count from 1
        let one = |a: &[Annot]| { write_all(&Results { g: &g, models: std::slice::from_ref(&model), annots: a, arrays: &[], simple: &[], low: &[] }, out.to_str().unwrap(), None).unwrap(); ["o.gff3", "o.out"].map(|x| std::fs::read_to_string(d.join(x)).unwrap()) };
        for (a, last) in annots.iter().zip([["6", "15", "(45)"], ["(45)", "15", "6"]]) {
            let [gff, table] = one(std::slice::from_ref(a));
            assert!(gff.contains("Target=m 6 15;"), "{gff}");
            assert_eq!(table.lines().last().unwrap().split_whitespace().skip(11).take(3).collect::<Vec<_>>(), last);
        }
        write_all(&Results { g: &g, models: &[], annots: &[], arrays: &arrays, simple: &[], low: &low }, out.to_str().unwrap(), fa.to_str()).unwrap();
        let read = |x: &str| std::fs::read_to_string(d.join(x)).unwrap();
        let gff = read("o.gff3");
        let starts: Vec<String> = read("o.out").lines().skip(3).map(|l| l.split_whitespace().nth(5).unwrap().to_string()).collect();
        assert_eq!(starts, ["81", "211"]);
        assert!(read("o.summary.txt").contains("all repeats: 85 bp"));
        assert_eq!(gff.lines().filter(|l| !l.starts_with('#')).map(|l| l.contains("Coding=yes")).collect::<Vec<_>>(), [true, false, true, false], "{gff}");
        let low: Vec<usize> = read("o.masked.fasta").lines().nth(1).unwrap().bytes().enumerate().filter(|x| x.1.is_ascii_lowercase()).map(|x| x.0).collect();
        assert_eq!(low, (80..125).chain(210..250).collect::<Vec<_>>());
        // a run without masked genome leaves none that does not fit
        one(&annots[..1]);
        assert!(!d.join("o.masked.fasta").exists());
        std::fs::remove_dir_all(&d).unwrap();
    }
}
