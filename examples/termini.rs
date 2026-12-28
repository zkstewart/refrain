//! Run `termini::examine` on a library or benchmark it on planted families.
//!
//!   termini lib GENOME.fasta LIB.fasta [repair]   families = library sequences with their copies
//!   termini pool GENOME.fasta LIB.fasta           classes before and after each step that passes them on
//!   termini ends GENOME.fasta LIB.fasta           which classes the ends of each family resemble
//!   termini bench BACKGROUND.fasta SEED [reps]    plant families of known type into real sequence
//!
//! `lib` prints one TSV line per family; stderr has timings. `repair` re-pairs flanks between copies.
//! `pool` and `ends` want headers as REFRAIN_STAGES writes them; "Unknown" families are the ones named.
//! TERMINI_CACHE=FILE keeps the recruited copies for the next run.
use rayon::prelude::*;
use refrain::{align::*, family::*, index::*, relate, seq::*, protein, tandem, termini::*, types::*};

fn tandem_mask(g: &Genome, sc: &Scoring) -> Mask {
    let o = tandem::TandemOpts::default();
    let mut m = Mask::new(g.span());
    for a in tandem::simple(g, &o) { m.set(a.iv); }
    let sm = m.clone();
    for a in tandem::arrays(g, sc, &sm, &o) { m.set(a.iv); }
    m
}

/// Copies of a library as little-endian words: the mask, then for each family its copies.
fn save(p: &str, m: &Mask, v: &[Family]) -> std::io::Result<()> {
    use std::io::Write;
    let mut o = std::io::BufWriter::new(std::fs::File::create(p)?);
    let mut w = |x: u32| o.write_all(&x.to_le_bytes());
    w(m.n as u32)?;
    for x in &m.bits { w(*x as u32)?; w((x >> 32) as u32)?; }
    for f in v {
        w(f.copies.len() as u32)?; w((f.searched as f32).to_bits())?;
        for c in &f.copies {
            for x in [c.iv.s, c.iv.e, c.rev as u32, c.qs, c.qe, c.score as u32, c.ident.to_bits(), c.ops.len() as u32] { w(x)?; }
            for x in &c.ops { w((x.0 as u32) << 30 | x.1)?; }
        }
    }
    Ok(())
}
fn load(p: &str, lib: &[(String, Vec<u8>)]) -> Option<(Mask, Vec<Family>)> {
    let b = std::fs::read(p).ok()?;
    let mut i = 0;
    let mut r = || { i += 4; u32::from_le_bytes(b[i - 4..i].try_into().unwrap()) };
    let mut m = Mask::new(r() as usize);
    for x in &mut m.bits { *x = r() as u64 | (r() as u64) << 32; }
    let v = lib.iter().map(|(_, s)| {
        let (n, searched) = (r(), f32::from_bits(r()) as f64);
        let copies = (0..n).map(|_| {
            let iv = Iv::new(r(), r());
            let (rev, qs, qe, score, ident, k) = (r() == 1, r(), r(), r() as i32, f32::from_bits(r()), r());
            Copy { iv, rev, qs, qe, score, ident, ops: (0..k).map(|_| { let x = r(); ([Op::M, Op::I, Op::D][(x >> 30) as usize], x & 0x3fff_ffff) }).collect() }
        }).collect();
        Family { cons: s.clone(), copies, searched, left: Boundary::default(), right: Boundary::default() }
    }).collect();
    Some((m, v))
}

fn line(t: &Termini) -> String {
    let e = &t.ev;
    format!("{}\t{:.1}\t{:.1}\t{}\t{}\t{}\t{}\t{}\t{:.1}\t{:.1}\t{:.1}\t{}\t{}\t{}\t{}\t{:.2}\t{}\t{}..{}\t{}",
        t.class.as_deref().unwrap_or("-"), t.score, t.margin, t.runner_up.as_ref().map_or("-".into(), |r| format!("{}:{:.1}", r.0, r.1)),
        t.new_start, t.new_end, if t.flipped { '-' } else { '+' }, e.tsd_len, e.tsd_llr, e.edge5_llr, e.edge3_llr, e.independent, e.full_length, e.tir_len, e.ltr_len, e.confidence,
        t.cons.len(), decode(&t.cons[..t.cons.len().min(14)]), decode(&t.cons[t.cons.len().saturating_sub(14)..]), e.notes.join("; "))
}

fn main() {
    let a: Vec<String> = std::env::args().collect();
    if a.len() < 4 { eprintln!("usage: termini lib GENOME LIB [repair] | bench BACKGROUND SEED [reps]"); std::process::exit(2); }
    if a[1] == "bench" { bench(&a[2], a[3].parse().unwrap_or(1), a.get(4).and_then(|x| x.parse().ok()).unwrap_or(2)); return; }
    let t = std::time::Instant::now();
    let g = Genome::read(&a[2]).unwrap_or_else(|e| { eprintln!("{e}"); std::process::exit(1) });
    let lib = read_fasta(&a[3]).unwrap_or_else(|e| { eprintln!("{e}"); std::process::exit(1) });
    let ix = KmerIndex::build(&g, if g.span() < 60_000_000 { 11 } else { 12 }, None);
    let f = Finder { g: &g, ix: &ix, sc: Scoring::new(0.18, g.gc()) };
    // recruiting copies takes most of the time; with TERMINI_CACHE=FILE that is done once
    let cache = std::env::var("TERMINI_CACHE").ok();
    let (mask, fams) = match cache.as_deref().and_then(|p| load(p, &lib)) { Some(x) => x, None => {
        let mask = tandem_mask(&g, &f.sc);
        eprintln!("[{:.1}s] ready", t.elapsed().as_secs_f64());
        let fams: Vec<Family> = lib.par_iter().with_max_len(1).map(|(_, s)| {
            let (copies, searched) = f.search(s, Some(&mask), &SearchOpts::default());
            Family { cons: s.clone(), copies, searched, left: Boundary::default(), right: Boundary::default() }
        }).collect();
        if let Some(p) = &cache { save(p, &mask, &fams).expect("cache"); }
        (mask, fams)
    } };
    eprintln!("[{:.1}s] {} families recruited", t.elapsed().as_secs_f64(), fams.len());
    if a[1] == "pool" { name(&f, &mask, &lib, &fams); return; }
    if a[1] == "ends" { compare_ends(&f, &mask, &lib, &fams); return; }
    let t1 = std::time::Instant::now();
    let repair = a.get(4).is_some_and(|x| x == "repair");
    let r: Vec<(Termini, f64)> = fams.par_iter().with_max_len(1).map(|x| { let t = std::time::Instant::now(); (examine_with(&f, x, &mask, repair), t.elapsed().as_secs_f64()) }).collect();
    let cpu: f64 = r.iter().map(|x| x.1).sum();
    eprintln!("examined {} families in {:.1}s ({cpu:.1}s of thread time, slowest {:.2}s)", r.len(), t1.elapsed().as_secs_f64(), r.iter().map(|x| x.1).fold(0.0, f64::max));
    println!("family\tcopies\tlen\tclass\tscore\tmargin\trunner_up\tnew_start\tnew_end\tstrand\ttsd\ttsd_llr\tedge5\tedge3\tindep\tfull\ttir\tltr\tconf\tnewlen\tends\tnotes\tcons\tloci");
    for ((n, _), (x, (t, _))) in lib.iter().zip(fams.iter().zip(&r)) {
        let loci: Vec<String> = x.copies.iter().take(200).map(|c| { let (s, p) = g.local(c.iv.s); format!("{}:{}-{}{}", g.names[s], p, p + c.iv.len(), if c.rev { '-' } else { '+' }) }).collect();
        println!("{}\t{}\t{}\t{}\t{}\t{}", n.split_whitespace().next().unwrap_or(""), x.copies.len(), x.cons.len(), line(t), decode(&t.cons), loci.join(","));
    }
}

/// Classes before and after each step that names families: second look, shared ends, similarity.
fn name(f: &Finder, mask: &Mask, lib: &[(String, Vec<u8>)], fams: &[Family]) {
    let model = |(h, s): &(String, Vec<u8>)| {
        let (id, rest) = h.split_once('#').unwrap();
        let (class, rest) = rest.split_once(' ').unwrap_or((rest, ""));
        let notes = rest.split_once(' ').and_then(|x| x.1.split_once(' ')).map_or("", |x| x.1);
        Model { id: id.into(), class: class.into(), cons: s.clone(), parts: vec![], domains: vec![], ev: Evidence { notes: notes.split("; ").map(String::from).collect(), ..Default::default() }, period: None }
    };
    let start: Vec<Model> = lib.iter().map(model).collect();
    let gc = f.g.gc();
    let mut a = start.clone();
    relate::transfer(&mut a, &[], gc, 0.0, 3);
    let mut b = start.clone();
    let db = protein::Db::bundled();
    b.par_iter_mut().zip(fams).with_max_len(1).filter(|x| ["Unknown", "SINE/Unknown", "LINE/Unknown"].contains(&x.0.class.as_str()) && db.search(&x.0.cons, 1e-3, 1e6).is_empty())
        .for_each(|(m, x)| m.class = examine_with(f, x, mask, false).class.unwrap_or("Unknown".into()));
    let mut c = b.clone();
    let t = std::time::Instant::now();
    let copies: Vec<&[Copy]> = fams.iter().map(|x| &x.copies[..]).collect();
    let p = pool(f, &c, &copies, mask, &|s| eprintln!("{s}"));
    eprintln!("pooled in {:.1}s", t.elapsed().as_secs_f64());
    for (m, x) in c.iter_mut().zip(&p) { if let Some(x) = x { m.class = x.0.clone(); } }
    let mut d = c.clone();
    relate::transfer(&mut d, &[], gc, 0.0, 3);
    for i in 0..start.len() { println!("{}\t{}\t{}\t{}\t{}\t{}\t{}", start[i].id, start[i].class, a[i].class, b[i].class, c[i].class, d[i].class, p[i].as_ref().map_or("-", |x| &start[x.1].id)); }
}

/// Which classes the ends of every family resemble, and the ends of windows inside families.
fn compare_ends(f: &Finder, mask: &Mask, lib: &[(String, Vec<u8>)], fams: &[Family]) {
    let class: Vec<&str> = lib.iter().map(|x| x.0.split('#').nth(1).unwrap_or("").split_whitespace().next().unwrap_or("")).collect();
    let own: Vec<End> = fams.par_iter().enumerate().flat_map_iter(|(i, x)| ends(f, i, &x.cons, &x.copies, mask)).collect();
    let known: Vec<End> = own.iter().filter(|e| e.llr >= 6.0 && !class[e.model].ends_with("Unknown") && class[e.model] != "host").cloned().collect();
    let mut r = Rng(1);
    let null: Vec<End> = own.iter().filter_map(|e| {
        let c = &fams[e.model].cons;
        if c.len() < 230 { return None; }
        let p = 60 + r.below(c.len() - 190);
        let w = &c[p..p + 72];
        Some(End { s: if e.right { revcomp(w) } else { w.to_vec() }, ..e.clone() })
    }).collect();
    for (what, v) in [("end", &own), ("null", &null)] {
        for (e, k) in v.iter().zip(compare(v, &known, &class, f.g.gc())) {
            let show = |x: Option<&(String, f64)>| x.map_or("-\t0".into(), |x| format!("{}\t{:.1}", x.0, x.1));
            println!("{what}\t{}\t{}\t{}\t{:.1}\t{}\t{}\t{}\t{}", lib[e.model].0.split('#').next().unwrap(), class[e.model], if e.right { 'R' } else { 'L' }, e.llr, show(k.class.first()), show(k.class.get(1)),
                k.from.map_or("-", |i| lib[i].0.split('#').next().unwrap()), decode(&e.s[..40]));
        }
    }
}

const KINDS: &[&str] = &["DNA/TcMar", "DNA/hAT", "DNA/MULE-MuDR", "DNA/PIF-Harbinger", "DNA/CMC-EnSpm", "DNA/PiggyBac", "RC/Helitron", "LINE/L1", "LINE/RTE", "SINE/tRNA", "LTR/solo", "LTR/full", "none/repeat", "none/gene", "none/notsd"];

fn rnd(r: &mut Rng, n: usize, gc: f64) -> Vec<u8> { (0..n).map(|_| { let x = r.f(); if x < gc { 1 + (r.next() >> 33) as u8 % 2 } else { 3 * ((r.next() >> 33) as u8 % 2) } }).collect() }
fn pat(r: &mut Rng, m: &str) -> Vec<u8> {
    m.bytes().map(|c| { let s: &[u8] = match c { b'A' => &[0], b'C' => &[1], b'G' => &[2], b'T' => &[3], b'R' => &[0, 2], b'Y' => &[1, 3], b'W' => &[0, 3], b'S' => &[1, 2], b'K' => &[2, 3], b'M' => &[0, 1], _ => &[0, 1, 2, 3] }; s[r.below(s.len())] }).collect()
}
fn between(r: &mut Rng, a: usize, b: usize) -> usize { a + r.below(b - a + 1) }

/// A consensus of the given kind.
fn invent(r: &mut Rng, kind: &str) -> Vec<u8> {
    let tir = |r: &mut Rng, m: &str, lo: usize, hi: usize| {
        let mut t = pat(r, m);
        let l = between(r, lo, hi).max(t.len());
        let extra = rnd(r, l - t.len(), 0.4); t.extend(extra);
        let b = if r.f() < 0.7 { between(r, 80, 500) } else { between(r, 900, 2500) };
        let body = rnd(r, b, 0.35);
        // the arms of real elements differ a little
        let arm = r.mutate(&t, 0.05, 0.0);
        let mut arm = arm; let k = 3.min(t.len()); arm[..k].copy_from_slice(&t[..k]);
        [t, body, revcomp(&arm)].concat()
    };
    match kind {
        "DNA/TcMar" => { let m = ["CTCCCTCCGTCC", "CAGTTGACTCCC", "CCGTATTTCTCG", "CAGTGGCGGATC"][r.below(4)]; tir(r, m, 18, 40) }
        "DNA/hAT" => { let m = ["CAGGGGTGNNNN", "TAGGGNTGNNNN", "CAGNGGTNNNNN", "CARNGNNNNNN"][r.below(4)]; tir(r, m, 11, 20) }
        "DNA/MULE-MuDR" => tir(r, "GRRWNWWKNNNNNN", 25, 120),
        "DNA/PIF-Harbinger" => { let m = ["GGCCTTGTTTGG", "GGGTGCGTTTGG", "GAGCATCTCCAA", "GGCCTTTTGNNN"][r.below(4)]; tir(r, m, 14, 30) }
        "DNA/CMC-EnSpm" => { let m = ["CACTACAAGAAA", "CACTGGTGGAGA", "CACTATAGNNNN"][r.below(3)]; tir(r, m, 13, 28) }
        "DNA/PiggyBac" => tir(r, "CCCTTTNNNNNNN", 13, 19),
        "RC/Helitron" => {
            let k = between(r, 6, 8); let st = rnd(r, k, 0.75); let l = between(r, 2, 5);
            let n = between(r, 250, 1800);
            [pat(r, "TCTNTANTAN"), rnd(r, n, 0.35), st.clone(), rnd(r, l, 0.3), revcomp(&st), { let k = between(r, 5, 9); rnd(r, k, 0.4) }, pat(r, "CTRR")].concat()
        }
        "LINE/L1" => { let n = between(r, 1500, 5000); [rnd(r, n, 0.42), vec![0; 14]].concat() }
        "LINE/RTE" => { let n = between(r, 1200, 3200); [rnd(r, n, 0.42), pat(r, "TTGTTGTTGTTGTTG")].concat() }
        "SINE/tRNA" => { let (p, s, b) = (between(r, 5, 13), between(r, 30, 35), between(r, 50, 200)); [rnd(r, p, 0.5), pat(r, "TRGCTCARTGG"), rnd(r, s, 0.5), pat(r, "GGTTCGANTCC"), rnd(r, b, 0.42), vec![0; 12]].concat() }
        "LTR/solo" => { let n = between(r, 200, 1400); [pat(r, "TGTN"), rnd(r, n, 0.4), pat(r, "NACA")].concat() }
        "LTR/full" => { let (n, m) = (between(r, 150, 700), between(r, 400, 3500)); let l = [pat(r, "TGTN"), rnd(r, n, 0.4), pat(r, "NACA")].concat(); [l.clone(), rnd(r, m, 0.42), l].concat() }
        _ => { let n = between(r, 250, 3000); rnd(r, n, 0.42) }
    }
}

fn bench(path: &str, seed: u64, reps: usize) {
    let bg = Genome::read(path).unwrap();
    // unique-looking background: a slice of the real genome
    let b = bg.bounds(bg.offs[0]);
    let at = b.s + b.len() / 3;
    let mut base: Vec<u8> = bg.slice(Iv::new(at, (at + 12_000_000).min(b.e))).to_vec();
    base.retain(|&c| c < 4);
    let mut r = Rng(seed);
    struct F { kind: &'static str, cons: Vec<u8>, n: usize, div: f64, at: Vec<(u32, u32, bool)> }
    let mut fams: Vec<F> = vec![];
    for &kind in KINDS { for n in [3usize, 5, 10, 30, 100] { for div in [0.02, 0.08, 0.15, 0.22] { for _ in 0..reps {
        let cons = invent(&mut r, kind);
        fams.push(F { kind, cons, n, div, at: vec![] });
    } } } }
    // insertions in random order at random places of the background
    let mut ins: Vec<(usize, usize)> = vec![];
    for (i, f) in fams.iter().enumerate() { for _ in 0..f.n { ins.push((r.below(base.len() - 200) + 100, i)); } }
    ins.sort_unstable();
    let mut s: Vec<u8> = Vec::with_capacity(base.len() * 3);
    let mut last = 0;
    for (p, i) in ins {
        if p < last + 60 { continue; }
        let f = &mut fams[i];
        let sites: Option<(usize, &[&[u8]])> = match f.kind { "DNA/TcMar" => Some((2, &[&[3, 0]])), "DNA/PIF-Harbinger" => Some((3, &[&[3, 3, 0], &[3, 0, 0]])), "DNA/PiggyBac" => Some((4, &[&[3, 3, 0, 0]])), "RC/Helitron" => Some((1, &[&[0, 3]])), _ => None };
        let mut p = p;
        if let Some((k, t)) = sites {
            // the site ends at the insertion point (for Helitrons the point lies within A|T)
            while p + 30 < base.len() && !t.iter().any(|t| if f.kind == "RC/Helitron" { base[p - 1..p + 1] == **t } else { base[p - k..p] == **t }) { p += 1; }
        } else if f.kind.starts_with("LINE") || f.kind.starts_with("SINE") {
            // target-primed insertion prefers Y|AA
            for _ in 0..40 { if base[p + 1] == 0 && base[p + 2] == 0 && (base[p] & 1) == 1 { break; } p += 1; }
            p += 1;
        }
        if p < last + 60 || p + 60 > base.len() { continue; }
        let mut c = f.cons.clone();
        let k = match f.kind {
            "DNA/TcMar" => 2, "DNA/hAT" => 8, "DNA/MULE-MuDR" => 9, "DNA/PIF-Harbinger" | "DNA/CMC-EnSpm" => 3, "DNA/PiggyBac" => 4,
            "LTR/solo" | "LTR/full" => 5, "none/repeat" => 0, "none/gene" => 0, "none/notsd" => 0, "RC/Helitron" => 0,
            _ => { 9 + r.below(5) + r.below(6) }
        };
        if f.kind == "LTR/full" && r.f() < 0.3 { let l = (0..c.len()).rev().find(|&l| 2 * l < c.len() && c[..l] == c[c.len() - l..]).unwrap_or(c.len()); c.truncate(l); }
        if f.kind.starts_with("LINE") && r.f() < 0.8 { let x = r.f(); let l = c.len(); let cut = ((l - 100) as f64 * (1.0 - x * x)) as usize; c = c[cut..].to_vec(); }
        if f.kind.starts_with("LINE") || f.kind.starts_with("SINE") { let e = r.below(12); let u: Vec<u8> = c[c.len() - 3..].to_vec(); for i in 0..e { c.push(u[i % 3]); } }
        if f.kind.starts_with("DNA") && r.f() < 0.15 || f.kind == "none/repeat" && r.f() < 0.4 { let l = c.len(); if r.f() < 0.5 { c.truncate(l / 3 + r.below(l / 2)); } else { let q = r.below(l / 2); c.drain(..q); } }
        // mutation since insertion hits the element and its duplicated site alike
        let d = f.div * (0.6 + 0.8 * r.f());
        let mut c = r.mutate(&c, d, d * 0.12);
        let rev = r.f() < 0.5 && !matches!(sites, Some((_, _)) if f.kind == "RC/Helitron");
        if rev { c = revcomp(&c); }
        // retroposon sites read on the strand of the element
        let q = if k > 0 && (f.kind.starts_with("LINE") || f.kind.starts_with("SINE")) && !rev { (p + k).min(base.len() - 40) } else { p };
        s.extend_from_slice(&base[last..q - k]);
        let (l, rr) = (r.mutate(&base[q - k..q], d, 0.0), r.mutate(&base[q - k..q], d, 0.0));
        s.extend(l);
        let a = s.len() as u32;
        s.extend_from_slice(&c);
        f.at.push((a, s.len() as u32, rev));
        s.extend(rr);
        last = q;
    }
    s.extend_from_slice(&base[last..]);
    let g = Genome::from_seqs(&[("b".into(), s)]);
    eprintln!("{} families, {:.1} Mb", fams.len(), g.total() as f64 / 1e6);
    let ix = KmerIndex::build(&g, 11, None);
    let f = Finder { g: &g, ix: &ix, sc: Scoring::new(0.18, g.gc()) };
    let mask = tandem_mask(&g, &f.sc);
    let t0 = std::time::Instant::now();
    let r: Vec<Option<(Family, Termini, Termini)>> = fams.par_iter().with_max_len(1).map(|x| {
        // as discovery would: grow from an inner fragment
        let l = x.cons.len();
        let seed = &x.cons[(l * 3 / 10).min(400)..l - (l * 3 / 10).min(400)];
        let seed = if l < 260 { &x.cons[l / 10..l - l / 10] } else { seed };
        let seed = if x.kind.starts_with("LINE") { &x.cons[l - 500..l - 60] } else { seed };
        let fam = f.build(seed, None, &SearchOpts::default(), &GrowOpts::default(), false)?;
        let t = examine(&f, &fam, &mask);
        let null = examine_with(&f, &fam, &mask, true);
        Some((fam, t, null))
    }).collect();
    eprintln!("built and examined in {:.1}s", t0.elapsed().as_secs_f64());
    println!("kind\tn\tdiv\tplanted\tcopies\tlen\ttruelen\td5\td3\told5\told3\tnullclass\tnullscore\tnulltsd\tclass\tscore\tmargin\trunner_up\tnew_start\tnew_end\tstrand\ttsd\ttsd_llr\tedge5\tedge3\tindep\tfull\ttir\tltr\tconf\tnewlen\tends\tnotes");
    for (x, y) in fams.iter().zip(&r) {
        let Some((fam, t, null)) = y else { println!("{}\t{}\t{}\t{}\t0", x.kind, x.n, x.div, x.at.len()); continue };
        // error of each end against the true consensus, by aligning the two end regions
        let err = |c: &[u8], tail: i32| -> (i32, i32) {
            let one = |c: &[u8], t: &[u8]| { let a = with_buf(|b| local(&c[..c.len().min(400)], &t[..t.len().min(500)], &f.sc, b)); if a.score < 150 { 999 } else { a.qs as i32 - a.ts as i32 } };
            let p = (one(c, &x.cons), one(&revcomp(c), &revcomp(&x.cons)));
            let q = { let rc = revcomp(c); (one(&rc, &x.cons), one(&revcomp(&rc), &revcomp(&x.cons))) };
            let _ = tail;
            if p.0.abs().min(999) + p.1.abs().min(999) <= q.0.abs() + q.1.abs() { p } else { q }
        };
        let (n, o) = (err(&t.cons, 0), err(&fam.cons, 0));
        println!("{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.1}\t{:.1}\t{}", x.kind, x.n, x.div, x.at.len(), fam.copies.len(), fam.cons.len(), x.cons.len(), n.0, n.1, o.0, o.1,
            null.class.as_deref().unwrap_or("-"), null.score, null.ev.tsd_llr, line(t));
    }
}
