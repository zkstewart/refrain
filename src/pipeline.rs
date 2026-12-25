//! The whole run: from genome to finished annotation.

use crate::{align::*, annotate, codon::Codons, coding, confidence, denovo, exons, family::*, hotspots, index::*, library, lowcopy, ltr, output, protein, relate, satellites, seq::*, tandem, termini, types::*};
use rayon::prelude::*;
use std::time::Instant;

#[derive(Clone, Debug)]
pub struct Config {
    /// path of the genome, read again to write the masked copy with its original letters
    pub genome: String,
    pub prefix: String,
    /// extra profile database (HMMER3 text), used in addition to the built-in one
    pub hmm: Option<String>,
    /// annotate with this library as well as what is discovered
    pub library: Option<String>,
    pub masked: bool,
    /// families below this confidence are left out of the annotation
    pub min_confidence: f32,
}

/// Progress messages with elapsed time.
pub struct Log(Instant);
impl Log {
    pub fn new() -> Log { Log(Instant::now()) }
    pub fn say(&self, s: impl AsRef<str>) { eprintln!("[{:>7.1}s] {}", self.0.elapsed().as_secs_f64(), s.as_ref()); }
}
impl Default for Log { fn default() -> Self { Self::new() } }

/// Choose between what the termini and what the encoded proteins say.
fn settle(t: &termini::Termini, prot: &Option<(Class, f32, Vec<String>)>) -> (Class, Vec<String>) {
    let order = |c: &str| c.split('/').next().unwrap().to_string();
    let mut notes = vec![];
    let class = match (&t.class, prot) {
        (_, Some((p, _, why))) if p == "host" => { notes.extend(why.iter().cloned()); "host".to_string() }
        (Some(s), Some((p, conf, _))) => {
            if order(s) == order(p) { if p.contains("Unknown") { s.clone() } else { p.clone() } }
            else {
                notes.push(format!("termini suggest {s}, proteins {p}"));
                // an element can carry another one inside it; termini belong to the outer element
                if *conf >= 0.5 || t.ev.tsd_llr < 18.6 { p.clone() } else { s.clone() }
            }
        }
        (Some(s), None) => s.clone(),
        (None, Some((p, _, _))) => p.clone(),
        (None, None) => "Unknown".to_string(),
    };
    (class, notes)
}

/// A library in FASTA format with names of the form id#class; a missing class is "Unknown".
fn read_library(path: &str) -> Result<Vec<Model>, String> {
    let mut seen = std::collections::HashSet::new();
    let mut v = vec![];
    for (h, cons) in read_fasta(path)? {
        let name = h.split_whitespace().next().unwrap_or("").to_string();
        let (id, class) = name.split_once('#').unwrap_or((&name, "Unknown"));
        if id.is_empty() || !seen.insert(id.to_string()) { return Err(format!("{path}: missing or repeated name '{id}'")); }
        if cons.is_empty() { return Err(format!("{path}: {id} has no sequence")); }
        v.push(Model { id: id.into(), class: class.into(), cons, parts: vec![], domains: vec![], ev: Evidence { confidence: 1.0, notes: vec!["given library".into()], ..Default::default() }, period: None });
    }
    if v.is_empty() { return Err(format!("{path}: no sequences found")); }
    Ok(v)
}

/// For development: with REFRAIN_STAGES=PREFIX the library is written after every stage.
fn dump(stage: &str, v: &[Model]) {
    let Ok(p) = std::env::var("REFRAIN_STAGES") else { return };
    let mut s = String::new();
    for m in v { s += &format!(">{}#{} conf={:.2} indep={} {}\n{}\n", m.id, m.class, m.ev.confidence, m.ev.independent, m.ev.notes.join("; "), decode(&m.cons)); }
    let _ = std::fs::write(format!("{p}.{stage}.fasta"), s);
}

/// Examine a family's ends and coding content and describe it as a library model.
fn describe(f: &Finder, db: &protein::Db, id: String, x: &Family, tmask: &Mask) -> Model {
    let t = termini::examine(f, x, tmask);
    let sel = coding::selection(f.g, &x.cons, &x.copies);
    let dom = db.search(&t.cons, 1e-3, 1e6);
    let (class, mut notes) = settle(&t, &protein::classify(&dom, t.cons.len()));
    if sel.llr > 5.0 { notes.push(format!("codon-phased variation {:.0}", sel.llr)); }
    let mut ev = t.ev.clone();
    ev.notes.extend(notes);
    Model { id, class, cons: t.cons, parts: t.parts, domains: dom, ev, period: None }
}

pub fn run(g: &Genome, cfg: &Config, log: &Log) -> Result<(), String> {
    let gc = g.gc();
    log.say(format!("{} sequences, {} bp, GC {:.1} %", g.names.len(), g.total(), gc * 100.0));
    let sc = Scoring::new(0.18, gc);

    // tandem repeats
    let to = tandem::TandemOpts::default();
    let simple = tandem::simple(g, &to);
    let mut smask = Mask::new(g.span());
    for a in &simple { smask.set(a.iv); }
    let (arrays, loose): (Vec<_>, Vec<_>) = tandem::arrays(g, &sc, &smask, &to).into_iter().partition(satellites::exclusive);
    let mut tmask = smask.clone();
    for a in &arrays { tmask.set(a.iv); }
    let low = tandem::low_complexity(g, &sc, &tmask);
    log.say(format!("{} simple repeats, {} tandem arrays, {} low-complexity regions: {:.2} Mb", simple.len(), arrays.len() + loose.len(), low.len(), tmask.count() as f64 / 1e6));


    let k = if g.span() < 60_000_000 { 11 } else if g.span() < 1_500_000_000 { 12 } else { 13 };
    let ix = KmerIndex::build(g, k, None);
    let f = Finder { g, ix: &ix, sc: sc.clone() };
    let mut db = protein::Db::bundled();
    if let Some(p) = &cfg.hmm {
        let more = protein::Db::load(p)?;
        log.say(format!("{} additional profiles", more.len()));
        db.extend(more);
    }
    let db = db;

    // some transposons lie in tandem arrays; what the unit encodes tells
    let mut sats = { let mut all = arrays.clone(); all.extend(loose.iter().cloned()); all.sort_by_key(|a| a.iv); satellites::families(g, &all) };
    sats.par_iter_mut().filter(|m| m.cons.len() >= 500).for_each(|m| {
        let two = m.cons.repeat(2);
        if let Some((c, p, _)) = protein::classify(&db.search(&two, 1e-6, 1e6), m.cons.len()) { if c != "host" && c != "Unknown" && p >= 0.5 { m.class = c; m.ev.notes.push("transposon in tandem arrays".into()); } }
    });
    log.say(format!("{} satellite families", sats.len()));

    // what the user already knows need not be discovered again
    let user = match &cfg.library { Some(p) => read_library(p)?, None => vec![] };
    let mut known = Mask::new(g.span());
    if !user.is_empty() {
        let o = annotate::AnnotOpts { decoy: 8_000_000, ..Default::default() };
        for a in annotate::annotate(g, &user, &arrays, &simple, &o, &|_| ()) { known.set(a.iv); }
        log.say(format!("{} families of the given library explain {:.2} Mb", user.len(), known.count() as f64 / 1e6));
    }

    // intact LTR retrotransposons
    let els = ltr::find(g, &sc, &tmask, &ltr::LtrOpts::default());
    let mut models = ltr::families(&f, &els, &tmask);
    // two copies of another element can pass for a pair of LTRs; what lies between them, or how
    // often the "LTR" occurs alone, gives them away
    models.par_iter_mut().for_each(|m| m.domains = db.search(&m.cons, 1e-3, 1e6));
    let n = models.len();
    models.retain(|m| {
        let count = |k: &str| m.ev.notes.iter().find_map(|x| x.strip_prefix(k)).and_then(|x| x.parse::<f64>().ok()).unwrap_or(0.0);
        let alone = count("solo_ltr=") > 1000.0_f64.max(300.0 * count("intact="));
        let foreign = protein::classify(&m.domains, m.cons.len()).is_some_and(|(c, p, _)| p >= 0.5 && ["LINE", "SINE", "DNA", "RC", "PLE"].contains(&c.split('/').next().unwrap_or("")));
        !(alone || foreign)
    });
    if models.len() < n { log.say(format!("{} pairs of other elements discarded", n - models.len())); }
    log.say(format!("{} intact LTR elements in {} families", els.iter().filter(|e| e.accepted).count(), models.len()));

    // everything else that recurs
    let mut mask = tmask.clone();
    mask.or(&known);
    for iv in &low { mask.set(*iv); }
    let (so, go) = (SearchOpts::default(), GrowOpts::default());
    if !models.is_empty() {
        let o = annotate::AnnotOpts { decoy: 8_000_000, ..Default::default() };
        for a in annotate::annotate(g, &models, &arrays, &simple, &o, &|_| ()) { mask.set(a.iv); }
    }
    log.say(format!("{:.2} Mb explained so far", mask.count() as f64 / 1e6));
    let fams = denovo::discover(&f, &mut mask, &denovo::DenovoOpts::default(), &so, &go, &|s| log.say(s));
    log.say(format!("{} families from recurring sequence", fams.len()));
    let mut fams = fams;
    fams.extend(denovo::sweep(&f, &mut mask, 3, &so, &go, &|s| log.say(s)));

    // where families end, and what that says about them
    let base = models.len();
    let ex: Vec<Model> = fams.par_iter().with_max_len(4).enumerate().map(|(i, x)| describe(&f, &db, format!("D{}", base + i + 1), x, &tmask)).collect();
    models.par_iter_mut().for_each(|m| {
        if let Some((c, _, _)) = protein::classify(&m.domains, m.cons.len()) { if c != "host" { m.class = c; } }
    });
    // single-copy genes are what is left when everything that recurs is hidden
    let codons = Codons::train(g, &mask);
    match &codons { Some(c) => log.say(format!("codon use learned from {} codons", c.seen)), None => log.say("too few genes to learn codon use from") }
    // a first, lenient judgement: building the library from thousands of hopeless families takes
    // long, and they end up in chimeras with real ones
    let n = ex.len();
    let all: Vec<Model> = models.iter().cloned().chain(ex).collect();
    let kin = confidence::kinship(&all, gc);
    let ex: Vec<Model> = all.into_par_iter().zip(kin).enumerate().skip(base).with_max_len(8).filter_map(|(i, (m, kin))| {
        let c = &fams[i - base].copies;
        let x = confidence::features(g, &m, c, coding::selection(g, &fams[i - base].cons, c).llr, confidence::coding_share(g, codons.as_ref(), c), kin.as_ref(), Default::default());
        (confidence::proven(&m) || confidence::probability(&x, false) >= 0.05).then_some(m)
    }).collect();
    log.say(format!("{} of them unlikely to be elements", n - ex.len()));
    models.extend(ex);
    dump("1raw", &models);
    let mut models = library::reduce(&f, models, &tmask, &|s| log.say(s));
    dump("2reduced", &models);
    let n = hotspots::excise(&f, &mut models, &tmask);
    dump("3excised", &models);
    if n > 0 {
        log.say(format!("{n} hidden insertions cut out of consensi"));
        // most of them are known families; the rest join the library
        let new: Vec<bool> = models.iter().map(|m| m.ev.notes.first().is_some_and(|x| x.starts_with("from inside"))).collect();
        let old: Vec<bool> = new.iter().map(|x| !x).collect();
        let l = relate::links(&models, &new, &old, gc);
        let mut i = 0;
        models.retain(|_| { i += 1; !(new[i - 1] && l[i - 1].first().is_some_and(|x| x.cover >= 0.8)) });
    }
    // rewriting a consensus invalidates what was known about its ends
    let (mut models, feats): (Vec<Model>, Vec<(String, Vec<Copy>)>) = models.into_par_iter().with_max_len(2).map(|mut m| {
        let (mut copies, searched) = f.search(&m.cons, Some(&tmask), &so);
        if m.ev.confidence == 0.0 && copies.len() >= 2 {
            let fam = Family { cons: m.cons.clone(), copies, searched, left: Boundary::default(), right: Boundary::default() };
            let mut n = describe(&f, &db, m.id.clone(), &fam, &tmask);
            n.ev.notes.extend(m.ev.notes);
            if n.class == "Unknown" { n.class = m.class; }
            copies = if n.cons == fam.cons { fam.copies } else { f.search(&n.cons, Some(&tmask), &so).0 };
            m = n;
        }
        // models from which an insertion was cut lost their domains with it
        if m.domains.is_empty() {
            m.domains = db.search(&m.cons, 1e-3, 1e6);
            if let Some((c, _, _)) = protein::classify(&m.domains, m.cons.len()) {
                let order = |c: &str| c.split('/').next().unwrap_or("").to_string();
                if c != "host" && !c.ends_with("Unknown") && (m.class == "Unknown" || order(&c) == order(&m.class)) { m.class = c; }
            }
        }
        let id = m.id.clone();
        (m, (id, copies))
    }).unzip();
    let kin = confidence::kinship(&models, gc);
    let mut feats: Vec<(String, [f32; confidence::NAMES.len()], Vec<Copy>)> = models.par_iter().zip(feats).zip(&kin).with_max_len(4).map(|((m, (id, copies)), kin)| {
        let gene = confidence::coding_share(g, codons.as_ref(), &copies);
        (id, confidence::features(g, m, &copies, coding::selection(g, &m.cons, &copies).llr, gene, kin.as_ref(), Default::default()), copies)
    }).collect();
    // families beyond doubt are placed first; the others are then judged by the company they keep
    let solid: Vec<usize> = (0..models.len()).filter(|&i| models[i].class != "host" && confidence::probability(&feats[i].1, false) >= 0.95).collect();
    let placed: Vec<(u32, u32, u32)> = {
        let v: Vec<Model> = solid.iter().map(|&i| models[i].clone()).collect();
        let o = annotate::AnnotOpts { decoy: 8_000_000, ..Default::default() };
        let mut a: Vec<(u32, u32, u32)> = annotate::annotate(g, &v, &arrays, &simple, &o, &|_| ()).iter().map(|a| (a.iv.s, a.iv.e, solid[a.model as usize] as u32)).collect();
        a.sort_unstable();
        a
    };
    let chance = (placed.iter().map(|x| (x.1 - x.0) as u64).sum::<u64>() as f64 / g.acgt().max(1) as f64) as f32;
    log.say(format!("{} families beyond doubt cover {:.1} % of the genome", solid.len(), chance * 100.0));
    models.par_iter_mut().zip(&mut feats).enumerate().with_max_len(16).for_each(|(i, (m, (_, x, copies)))| {
        let c = confidence::company(copies, &placed, i as u32, chance);
        let n = confidence::NAMES.len();
        x[n - 3..].copy_from_slice(&[c.beside, c.between, c.beside - c.chance]);
        // an intact LTR element is proven by its structure, unless it reads like a pair of host genes
        let gene = x[confidence::GENE] / 2.0;
        let own = if (gene < 0.2 || confidence::proven(m)) && m.ev.ltr_len > 0 && m.ev.notes.iter().any(|n| n.starts_with("intact=")) { m.ev.confidence } else { 0.0 };
        m.ev.confidence = confidence::probability(x, true).max(own);
    });
    if let Ok(p) = std::env::var("REFRAIN_FEATURES") {
        let mut o = format!("id\tclass\t{}\tcopies\n", confidence::NAMES.join("\t"));
        for (m, (id, x, c)) in models.iter().zip(&feats) {
            o += &format!("{id}\t{}\t{}\t", m.class, x.iter().map(|v| format!("{v:.4}")).collect::<Vec<_>>().join("\t"));
            for y in c.iter().take(200) { let (s, q) = g.local(y.iv.s); o += &format!("{}:{}-{},", g.names[s], q, q + y.iv.len()); }
            o.push('\n');
        }
        std::fs::write(p, o).map_err(|e| e.to_string())?;
    }
    dump("4described", &models);
    // composites first, so that they do not pass on a wrong class
    let changed = hotspots::overrule(&mut models, gc);
    if !changed.is_empty() {
        log.say(format!("{} LTR elements known from one or two copies freed of parts of other families", changed.len()));
        let mut hit = vec![false; models.len()];
        for i in changed { hit[i] = true; }
        models.par_iter_mut().zip(hit).filter(|x| x.1).for_each(|(m, _)| {
            m.domains = db.search(&m.cons, 1e-3, 1e6);
            m.class = protein::classify(&m.domains, m.cons.len()).map(|x| x.0).filter(|c| c.starts_with("LTR") || c.starts_with("Pararetro")).unwrap_or("LTR/Unknown".into());
        });
    }
    let n = relate::transfer(&mut models, gc, 3);
    log.say(format!("{} families in the library; class of {n} from relatives", models.len()));
    let (models, out): (Vec<Model>, Vec<Model>) = models.into_iter().partition(|m| m.class != "host" && m.ev.confidence >= cfg.min_confidence);
    log.say(format!("{} families kept, {} left out as uncertain or host genes", models.len(), out.len()));
    output::write_rejected(&out, &cfg.prefix).map_err(|e| format!("writing results: {e}"))?;

    let mut models = models;
    let rare = lowcopy::propose(&f, &db, &mask);
    log.say(format!("{} rare elements from their proteins", rare.len()));
    models.extend(rare);
    if !user.is_empty() {
        // discovered families that the given library already describes give way to it
        let n = models.len();
        models.extend(user);
        let new: Vec<bool> = (0..models.len()).map(|i| i < n).collect();
        let old: Vec<bool> = new.iter().map(|x| !x).collect();
        let l = relate::links(&models, &new, &old, gc);
        let mut i = 0;
        models.retain(|_| { i += 1; !(new[i - 1] && l[i - 1].first().is_some_and(|x| x.cover >= 0.8)) });
    }
    models.extend(sats);
    let mut annots = annotate::annotate(g, &models, &arrays, &simple, &annotate::AnnotOpts::default(), &|s| log.say(s));
    if let Some(m) = &codons {
        let (n, bp) = exons::release(g, &mut annots, &models, &tmask, m);
        log.say(format!("{n} pieces released as exons of host genes, {bp} bp"));
    }
    log.say(format!("{} annotated pieces", annots.len()));
    // short arrays are reported where no dispersed element accounts for them
    let mut arrays = arrays;
    arrays.extend(loose);
    arrays.sort_by_key(|a| a.iv);
    let r = output::Results { g, models: &models, annots: &annots, arrays: &arrays, simple: &simple, low: &low };
    output::write_all(&r, &cfg.prefix, cfg.masked.then_some(cfg.genome.as_str())).map_err(|e| format!("writing results: {e}"))?;
    log.say("done");
    Ok(())
}
