//! End-to-end tests of the command-line program on small genomes with planted repeats.
use refrain::seq::*;
use std::collections::BTreeMap;
use std::path::PathBuf;
use std::process::{Command, Output};

fn dir(name: &str) -> PathBuf {
    let d = PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join(name);
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).unwrap();
    d
}
fn run(args: &[&str]) -> Output { Command::new(env!("CARGO_BIN_EXE_refrain")).args(args).output().unwrap() }
fn text(p: PathBuf) -> String { std::fs::read_to_string(p).unwrap() }

/// 700 kb with 40 copies of a hAT-like MITE, 5 intact LTR elements with 8 solo LTRs and a satellite array.
fn genome() -> (String, usize) {
    let mut r = Rng(2024);
    let tir = encode(b"CAGGGCCGTTAGTCC");
    let mite = [&tir[..], &r.seq(260), &revcomp(&tir)].concat();
    let ltr = [encode(b"TG"), r.seq(380), encode(b"CA")].concat();
    let whole = [&ltr[..], &encode(b"TTGGTATCAGAGCCATG"), &r.seq(3800), &encode(b"AGGGGGAGAAGG"), &ltr].concat();
    let unit = r.seq(171);
    let mut s = r.seq(8000);
    let mut planted = 0;
    let mut put = |s: &mut Vec<u8>, r: &mut Rng, e: &[u8], tsd: usize, div: f64| {
        let c = r.mutate(e, div, div * 0.1);
        let c = if r.below(2) == 0 { c } else { revcomp(&c) };
        planted += c.len();
        let t = s[s.len() - tsd..].to_vec();
        s.extend(c); s.extend(t);
        let n = 6000 + r.below(9000);
        let x = r.seq(n); s.extend(x);
    };
    for i in 0..40 { put(&mut s, &mut r, &mite, 8, 0.06); if i % 8 == 0 { put(&mut s, &mut r, &whole, 5, 0.02); } if i % 5 == 1 { put(&mut s, &mut r, &ltr, 5, 0.04); } }
    let a: Vec<u8> = (0..120).flat_map(|_| r.mutate(&unit, 0.05, 0.003)).collect();
    planted += a.len();
    s.extend(a); s.extend(r.seq(5000));
    let mut t = decode(&s);
    t.replace_range(100..105, "nRykN"); // ambiguity codes and lower case have to survive
    let (a, b) = t.split_at(t.len() / 2);
    let fold = |s: &str| s.as_bytes().chunks(70).map(|c| std::str::from_utf8(c).unwrap().to_string()).collect::<Vec<_>>().join("\n");
    (format!(">one first half\n{}\n>two\n{}\n>tiny\nACGTAGCTAGCAT\n>blank\n{}\n", fold(a), fold(b), "N".repeat(500)), planted)
}

#[test]
fn whole_run() {
    let d = dir("whole");
    let (fa, planted) = genome();
    let g = d.join("g.fa"); std::fs::write(&g, &fa).unwrap();
    let (g, o) = (g.to_str().unwrap(), d.join("out"));
    let o = o.to_str().unwrap();
    let r = run(&["-g", g, "-o", o, "-t", "4"]);
    assert!(r.status.success(), "{}", String::from_utf8_lossy(&r.stderr));

    let lib = text(d.join("out.library.fasta"));
    assert!(lib.contains("#DNA/hAT"), "MITE not classified: {lib}");
    assert!(lib.lines().any(|l| l.contains("#LTR") && l.contains("Ltr5")), "no LTR element: {lib}");
    assert!(lib.contains("#Satellite"));
    let gff = text(d.join("out.gff3"));
    let mut bases: BTreeMap<String, u64> = BTreeMap::new();
    let mut last = ("".to_string(), 0);
    for l in gff.lines().filter(|l| !l.starts_with('#')) {
        let t: Vec<&str> = l.split('\t').collect();
        assert_eq!(t.len(), 9);
        let (s, e): (u64, u64) = (t[3].parse().unwrap(), t[4].parse().unwrap());
        assert!(s >= 1 && s <= e);
        if t[0] == last.0 { assert!(s >= last.1, "not sorted"); }
        last = (t[0].into(), s);
        *bases.entry(t[8].split("Classification=").nth(1).unwrap().split(';').next().unwrap().split('/').next().unwrap().into()).or_default() += e - s + 1;
    }
    let inter: u64 = bases.iter().filter(|(k, _)| matches!(k.as_str(), "DNA" | "LTR" | "Satellite")).map(|x| x.1).sum();
    assert!((inter as f64 / planted as f64 - 1.0).abs() < 0.04, "{bases:?} of {planted}");

    // the masked genome is the input except for case
    let m = text(d.join("out.masked.fasta"));
    let body = |s: &str| s.lines().map(|l| if l.starts_with('>') { l.to_string() } else { l.to_ascii_uppercase() }).collect::<Vec<_>>();
    assert_eq!(body(&m), body(&fa));
    let low = m.lines().filter(|l| !l.starts_with('>')).flat_map(|l| l.bytes()).filter(u8::is_ascii_lowercase).count();
    assert!(low as f64 > 0.95 * planted as f64 && (low as f64) < 1.1 * planted as f64);

    // .out has the columns RepeatMasker users expect
    let out = text(d.join("out.out"));
    assert!(out.lines().skip(3).all(|l| l.split_whitespace().count() == 15));

    // earlier results are safe, and other thread counts give the same answer
    let r = run(&["-g", g, "-o", o]);
    assert!(!r.status.success() && String::from_utf8_lossy(&r.stderr).contains("--force"));
    let p = d.join("single"); let p = p.to_str().unwrap();
    assert!(run(&["-g", g, "-o", p, "-t", "1", "--no-masked"]).status.success());
    for s in ["gff3", "library.fasta", "families.tsv", "summary.txt"] { assert_eq!(text(d.join(format!("single.{s}"))), text(d.join(format!("out.{s}"))), "{s} depends on threads"); }
    assert!(!d.join("single.masked.fasta").exists());

    // a given library is used and takes the place of what it describes
    let first = lib.split('>').find(|x| x.contains("#DNA/hAT")).unwrap();
    let seq: String = first.lines().skip(1).collect();
    let l = d.join("mine.fa"); std::fs::write(&l, format!(">mine#DNA/hAT-Ac\n{seq}\n")).unwrap();
    let q = d.join("lib"); let q = q.to_str().unwrap();
    assert!(run(&["-g", g, "-o", q, "-l", l.to_str().unwrap(), "--no-masked"]).status.success());
    let lib2 = text(d.join("lib.library.fasta"));
    assert!(lib2.contains(">mine#DNA/hAT-Ac") && lib2.matches("#DNA/hAT").count() == 1, "{lib2}");
}

#[test]
fn odd_input() {
    let d = dir("odd");
    for (n, s, ok) in [("empty", "", false), ("text", "hello\n", false), ("noseq", ">a\n>b\n", true), ("allN", &format!(">a\n{}\n", "N".repeat(3000)), true), ("short", ">a\nACGT\n", true),
        ("twice", ">a\nACGT\n>a\nACGT\n", false), ("polyA", &format!(">a\n{}\n", "A".repeat(20_000)), true), ("crlf", ">a\r\nACGTACGGT\r\nACCA\r\n", true)] {
        let f = d.join(format!("{n}.fa")); std::fs::write(&f, s).unwrap();
        let r = run(&["-g", f.to_str().unwrap(), "-o", d.join(n).to_str().unwrap()]);
        let e = String::from_utf8_lossy(&r.stderr).to_string();
        assert_eq!(r.status.success(), ok, "{n}: {e}");
        assert!(ok || e.contains("error:"), "{n}: {e}");
        if ok { assert_eq!(text(d.join(format!("{n}.masked.fasta"))).to_ascii_uppercase(), s.to_ascii_uppercase(), "{n}"); }
    }
    assert!(!run(&["-g", d.join("missing.fa").to_str().unwrap(), "-o", d.join("x").to_str().unwrap()]).status.success());
}

/// Genes of repeated units stay visible, although some of their relatives are dead, and satellites do not.
#[test]
fn repetitive_genes_are_not_masked() {
    let mut r = Rng(77);
    // codons with a bias at every position
    let codon = |r: &mut Rng| loop { let c = [[0u8, 2, 2, 2, 1, 3][r.below(6)], [0, 1, 3, 3, 0, 2][r.below(6)], [1, 1, 1, 3, 2, 0][r.below(6)]]; if !matches!(c, [3, 0, 0] | [3, 0, 2] | [3, 2, 0]) { break c; } };
    let unit: Vec<[u8; 3]> = (0..200).map(|_| codon(&mut r)).collect();
    let sat = r.seq(120);
    let (mut s, mut genes, mut repeats) = (r.seq(5000), vec![], vec![]);
    for i in 0..300 {
        let x: Vec<u8> = match i % 15 {
            0 if i % 4 == 1 => { let u = unit.concat(); (0..6).flat_map(|_| r.mutate(&u, 0.1, 0.01)).collect() }
            0 => (0..6 * 200).flat_map(|k| if r.below(6) == 0 { codon(&mut r) } else { unit[k % 200] }).collect(),
            1 => (0..30).flat_map(|_| r.mutate(&sat, 0.08, 0.005)).collect(),
            _ => (0..400).flat_map(|_| codon(&mut r)).collect(),
        };
        let v = match i % 15 { 0 if i % 4 != 1 => Some(&mut genes), 1 => Some(&mut repeats), _ => None };
        if let Some(v) = v { v.push(s.len()..s.len() + x.len()); }
        s.extend(if r.below(2) == 0 { x } else { revcomp(&x) });
        s.extend(r.seq(5000));
    }
    let d = dir("genes");
    let (g, o) = (d.join("g.fa"), d.join("out"));
    std::fs::write(&g, format!(">a\n{}\n", decode(&s))).unwrap();
    // a family that grew from such genes does not hide them either
    let l = d.join("known.fa");
    std::fs::write(&l, format!(">known#Unknown\n{}\n", decode(&unit.concat().repeat(3)))).unwrap();
    assert!(run(&["-g", g.to_str().unwrap(), "-o", o.to_str().unwrap(), "--library", l.to_str().unwrap()]).status.success());
    let m = text(d.join("out.masked.fasta")).lines().nth(1).unwrap().as_bytes().to_vec();
    let hidden = |v: &[std::ops::Range<usize>]| v.iter().flat_map(|x| &m[x.clone()]).filter(|c| c.is_ascii_lowercase()).count() as f64 / v.iter().map(|x| x.len()).sum::<usize>() as f64;
    assert!(hidden(&genes) < 0.02 && hidden(&repeats) > 0.98, "{} {}", hidden(&genes), hidden(&repeats));
    assert!(text(d.join("out.gff3")).contains("Coding=yes"));
}
