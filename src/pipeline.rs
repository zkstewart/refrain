//! The whole run: from genome to finished annotation.

use crate::{align::*, annotate, codon::Codons, coding, confidence, denovo, exons, family::*, frames, genes, hotspots, index::*, library, lowcopy, ltr, ltrclass, output, protein, relate, satellites, seq::*, tandem, termini, types::*};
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
        (Some(s), Some((p, ..))) if p == "Unknown" => s.clone(),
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

/// Class of a part cut out as `was` once it is a family of its own: it may have grown beyond the cut, and
/// then its proteins know better than what was next to it.
fn part_class(was: &str, m: &Model) -> Class {
    let order = |c: &str| c.split('/').next().unwrap_or("").to_string();
    let own = protein::classify(&m.domains, m.cons.len()).filter(|x| x.1 >= 0.5 && x.0 != "host" && !relate::vague(&x.0)).map(|x| x.0);
    match own {
        _ if was == "Unknown" => m.class.clone(),
        Some(c) => if order(&c) != order(was) { c } else { was.into() },
        // its own ends contradict
        None if m.class != "Unknown" && order(&m.class) != order(was) => "Unknown".into(),
        None => was.into(),
    }
}

/// Families whose consensus joins elements of several classes take the class of the part that most of
/// their annotated bases belong to, or none if no part prevails. An LTR element known from one or two
/// copies may also hold a common stretch without domains; what the domains of its rare part say does not
/// apply to it, so that its class has to come from relatives. In other families such a stretch may be a
/// solo LTR or the 3' end of a LINE, and only a known element of another class there changes the name.
/// Returns how many changed.
pub fn name_composites(models: &mut [Model], annots: &[Annot], gc: f64) -> usize {
    let mut span: Vec<Vec<(u32, u32)>> = vec![vec![]; models.len()];
    for a in annots { span[a.model as usize].push((a.ms, a.me)); }
    let order = |c: &str| c.split('/').next().unwrap_or("").to_string();
    let (mut n, mut parts, mut inner) = (0, vec![], vec![]);
    let piece = |m: &Model, class: &str, iv: Iv| Model { id: m.id.clone(), class: class.into(), cons: m.cons[iv.s as usize..iv.e as usize].to_vec(), parts: vec![], domains: vec![], ev: Evidence::default(), period: None };
    for (i, (m, v)) in models.iter_mut().zip(&span).enumerate() {
        if m.class.starts_with("Satellite") { continue; }
        let intact = m.intact();
        let (new, why) = if let Some((c, share)) = protein::prevailing(&m.domains, m.cons.len(), v) {
            let new = if share >= 0.6 { c.clone() } else if order(&c) == order(&m.class) { format!("{}/Unknown", order(&c)) } else { "Unknown".into() };
            if c == m.class { continue; }
            (new, format!("{:.0} % of its bases are {c}", share * 100.0))
        } else if m.class.ends_with("Unknown") || m.given() { continue; } else if let Some(1..=2) = intact {
            let ltr = m.ev.ltr_len.min(m.cons.len() as u32 / 2);
            let Some(iv) = protein::unproven(&m.domains, Iv::new(ltr, m.cons.len() as u32 - ltr), m.cons.len(), v, 0.8) else { continue };
            parts.push((i, piece(m, "LTR/Unknown", iv)));
            ("LTR/Unknown".into(), format!("most of its copies match {}-{} only", iv.s, iv.e))
        } else {
            // without proteins it was the ends that gave the class
            let len = m.cons.len() as u32;
            let end = |s: u32| Domain { name: String::new(), class: m.class.clone(), role: String::new(), s, e: s + 60.min(len), rev: false, bits: 0.0, evalue: 0.0, cover: 1.0 };
            let told = if m.domains.iter().any(|d| order(&d.class) == order(&m.class)) { m.domains.clone() } else { vec![end(0), end(len.saturating_sub(60))] };
            if let Some(iv) = protein::unproven(&told, Iv::new(0, len), len as usize, v, 0.6) { inner.push((i, piece(m, "Unknown", iv), iv)); }
            continue;
        };
        if new == m.class { continue; }
        m.ev.notes.push(format!("composite: {why}, was {}", m.class));
        m.class = new;
        n += 1;
    }
    let named = |models: &[Model]| -> Vec<Model> { models.iter().filter(|m| !m.class.ends_with("Unknown")).cloned().collect() };
    if !parts.is_empty() {
        let (at, mut lib): (Vec<usize>, Vec<Model>) = parts.into_iter().unzip();
        let k = lib.len();
        lib.extend(named(models));
        relate::transfer(&mut lib[..], &[], gc);
        for (i, p) in at.into_iter().zip(lib.drain(..k)) {
            if p.class != models[i].class { models[i].ev.notes.extend(p.ev.notes); models[i].class = p.class; }
        }
    }
    if !inner.is_empty() {
        let mut lib: Vec<Model> = inner.iter().map(|x| x.1.clone()).collect();
        let k = lib.len();
        lib.extend(named(models));
        let ask: Vec<bool> = (0..lib.len()).map(|i| i < k).collect();
        let l = relate::links(&lib, &ask, &ask.iter().map(|x| !x).collect::<Vec<_>>(), gc);
        for ((i, p, iv), mut v) in inner.into_iter().zip(l) {
            v.retain(|x| lib[x.b].id != p.id);
            let m = &mut models[i];
            let Some((c, b)) = relate::element(&lib, &v).filter(|x| x.0 != m.class) else { continue };
            m.ev.notes.push(format!("composite: most of its copies match {}-{} only, like {}, was {}", iv.s, iv.e, lib[b].id, m.class));
            m.class = c;
            n += 1;
        }
    }
    n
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
pub(crate) fn describe(f: &Finder, db: &protein::Db, id: String, x: &Family, tmask: &Mask) -> Model {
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
    let mut simple = tandem::simple(g, &to);
    let mut smask = Mask::new(g.span());
    for a in &simple { smask.set(a.iv); }
    let (arrays, loose): (Vec<_>, Vec<_>) = tandem::arrays(g, &sc, &smask, &to).into_iter().partition(satellites::exclusive);
    let mut tmask = smask.clone();
    for a in &arrays { tmask.set(a.iv); }
    let mut low = tandem::low_complexity(g, &sc, &tmask);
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

    // some transposons and genes lie in tandem arrays; what the unit encodes tells
    let mut tandems = [&arrays[..], &loose].concat();
    tandems.sort_by_key(|a| a.iv);
    let mut sats = satellites::families(g, &tandems);
    sats.par_iter_mut().map(|x| &mut x.model).filter(|m| m.cons.len() >= 500).for_each(|m| {
        let two = m.cons.repeat(2);
        let found = db.search(&two, 1e-3, 1e6);
        // proteins that hosts have as well leave the decision to codon use
        if let Some((c, p, _)) = protein::classify(&found, m.cons.len()) { if c != "Unknown" && p >= 0.5 && (c == "host" || found.iter().any(protein::telling)) { m.ev.notes.push(format!("{} in tandem arrays", if c == "host" { "gene" } else { "transposon" })); m.class = c; } }
    });
    log.say(format!("{} satellite families", sats.len()));

    // what the user already knows need not be discovered again
    let mut user = match &cfg.library { Some(p) => read_library(p)?, None => vec![] };
    user.par_iter_mut().with_max_len(1).for_each(|m| m.domains = db.search(&m.cons, 1e-3, 1e6));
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
    for a in &low { mask.set(a.iv); }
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
        if let Some((c, _, _)) = protein::classify(&m.domains, m.cons.len()) { if c != "host" && !c.ends_with("Unknown") { m.class = c; } }
    });
    // single-copy genes are what is left when everything that recurs is hidden
    let codons = Codons::train(g, &mask);
    match &codons { Some(c) => log.say(format!("codon use learned from {} codons", c.seen)), None => log.say("too few genes to learn codon use from") }
    // a first, lenient judgement: building the library from thousands of hopeless families takes
    // long, and they end up in chimeras with real ones
    let n = ex.len();
    let all: Vec<Model> = models.iter().cloned().chain(ex).collect();
    // proven families pass whatever they resemble; aligning them all with each other would take most
    // of the time
    let sure: Vec<bool> = all.iter().map(confidence::proven).collect();
    let ask: Vec<bool> = sure.iter().enumerate().map(|(i, p)| i >= base && !p).collect();
    let kin: Vec<Option<relate::Link>> = relate::links(&all, &ask, &sure, gc).into_iter().map(|v| v.into_iter().next()).collect();
    let ex: Vec<Model> = all.into_par_iter().zip(kin).enumerate().skip(base).with_max_len(8).filter_map(|(i, (m, kin))| {
        let c = &fams[i - base].copies;
        // copies are aligned to the consensus from before its ends were placed
        let old = Model { cons: fams[i - base].cons.clone(), ..m.clone() };
        let x = confidence::features(g, &old, c, coding::selection(g, &fams[i - base].cons, c).llr, confidence::coding_share(g, codons.as_ref(), c), kin.as_ref());
        (confidence::proven(&m) || confidence::probability(&x) >= 0.1).then_some(m)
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
    // chance matches of a long consensus alone would use up the seeds of a plain search in a large genome
    let find = |q: &[u8]| { let (v, cut) = library::find(&f, q, Some(&tmask)); (v, (cut as f64 + 1.0) / (u32::MAX as f64 + 1.0)) };
    // rewriting a consensus invalidates what was known about its ends
    let (mut models, feats): (Vec<Model>, Vec<(String, Vec<Copy>)>) = models.into_par_iter().with_max_len(2).map(|mut m| {
        let (mut copies, searched) = find(&m.cons);
        // with better ends, a second look finds what the first missed, and calls that the ends alone
        // supported have to stand it
        let (stale, weak) = (m.ev.confidence == 0.0, m.domains.is_empty() && ["Unknown", "SINE/Unknown", "LINE/Unknown"].contains(&m.class.as_str()));
        if (stale || weak) && copies.len() >= 2 {
            let fam = Family { cons: m.cons.clone(), copies, searched, left: Boundary::default(), right: Boundary::default() };
            let mut n = describe(&f, &db, m.id.clone(), &fam, &tmask);
            if weak && !stale && n.class == "Unknown" { m.class = n.class; copies = fam.copies; } else {
                n.ev.notes.extend(m.ev.notes);
                if n.class == "Unknown" && !weak { n.class = m.class; }
                copies = if n.cons == fam.cons { fam.copies } else { find(&n.cons).0 };
                m = n;
            }
        }
        // models from which an insertion was cut lost their domains with it
        if m.domains.is_empty() {
            m.domains = db.search(&m.cons, 1e-3, 1e6);
            if let Some((c, _, _)) = protein::classify(&m.domains, m.cons.len()) {
                let order = |c: &str| c.split('/').next().unwrap_or("").to_string();
                if c != "host" && (m.class == "Unknown" || !c.ends_with("Unknown") && order(&c) == order(&m.class)) { m.class = c; }
            }
        }
        let id = m.id.clone();
        (m, (id, copies))
    }).unzip();
    let kin = confidence::kinship(&models, gc);
    let judge = |m: &mut Model, copies: &[Copy], kin: Option<&relate::Link>| {
        let gene = confidence::coding_share(g, codons.as_ref(), copies);
        let x = confidence::features(g, m, copies, coding::selection(g, &m.cons, copies).llr, gene, kin);
        m.ev.confidence = confidence::probability(&x).max(confidence::structure(m, gene));
        x
    };
    let feats: Vec<(String, [f32; confidence::NAMES.len()], Vec<Copy>)> = models.par_iter_mut().zip(feats).zip(kin).with_max_len(4).map(|((m, (id, copies)), kin)| {
        let x = judge(m, &copies, kin.as_ref());
        (id, x, copies)
    }).collect();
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
    let mut copies: Vec<Vec<Copy>> = feats.into_iter().map(|x| x.2).collect();
    // what is left of a model has the class of the proteins left in it
    let renew = |m: &mut Model| {
        m.domains = db.search(&m.cons, 1e-3, 1e6);
        if m.class.starts_with("LTR") { m.class = protein::classify(&m.domains, m.cons.len()).map(|x| x.0).filter(|c| c.starts_with("LTR/") || c.starts_with("Pararetro")).unwrap_or("LTR/Unknown".into()); }
    };
    let flags = |v: &[usize], n: usize| { let mut h = vec![false; n]; for &i in v { h[i] = true; } h };
    let changed = hotspots::overrule(&mut models, gc);
    if !changed.is_empty() {
        log.say(format!("{} LTR elements known from one or two copies freed of parts of other families", changed.len()));
        let hit = flags(&changed, models.len());
        models.par_iter_mut().zip(&mut copies).zip(hit).filter(|x| x.1).for_each(|((m, c), _)| { renew(m); *c = find(&m.cons).0; });
    }
    let old = models.len();
    let (mut from, mut doubt) = ltrclass::dissect(&mut models, &copies, gc);
    let cut = flags(&from, old);
    log.say(format!("{} parts of other classes separated from {} families", from.len(), cut.iter().filter(|x| **x).count()));
    // most parts are known families
    let new: Vec<bool> = (0..models.len()).map(|i| i >= old).collect();
    let l = relate::links(&models, &new, &new.iter().map(|x| !x).collect::<Vec<_>>(), gc);
    let keep: Vec<bool> = (0..models.len()).map(|i| !l[i].iter().any(|x| x.cover >= 0.8 && x.b != from[i - old] && models[x.b].class != "host" && models[x.b].ev.confidence >= cfg.min_confidence)).collect();
    let pick = |i: &mut usize| { *i += 1; keep[*i - 1] };
    let (mut i, mut j, mut k) = (0, old, 0);
    models.retain(|_| pick(&mut i));
    from.retain(|_| pick(&mut j));
    doubt.retain(|_| pick(&mut k));
    models.par_iter_mut().zip(&cut).filter(|x| *x.1).for_each(|(m, _)| renew(m));
    let trust: Vec<f32> = from.iter().map(|&i| models[i].ev.confidence).collect();
    copies.extend(models[old..].par_iter_mut().zip(trust).with_max_len(1).map(|(m, trust)| {
        let (mut copies, searched) = find(&m.cons);
        if copies.len() >= 2 {
            let fam = Family { cons: m.cons.clone(), copies, searched, left: Boundary::default(), right: Boundary::default() };
            let mut n = describe(&f, &db, m.id.clone(), &fam, &tmask);
            n.ev.notes.extend(std::mem::take(&mut m.ev.notes));
            n.class = part_class(&m.class, &n);
            *m = n;
            copies = if m.cons == fam.cons { fam.copies } else { find(&m.cons).0 };
            judge(m, &copies, None);
        }
        // it was accepted as a part, and stays so; but a single stretch of unknown nature is no family
        if copies.len() >= 2 || m.class != "Unknown" { m.ev.confidence = m.ev.confidence.max(trust); }
        copies
    }).collect::<Vec<_>>());
    dump("5dissected", &models);
    // families that share an end share a class, whatever lies between their ends
    let seen: Vec<&[Copy]> = copies.iter().enumerate().map(|(i, c)| if i < old && cut[i] { &[][..] } else { &c[..] }).collect();
    let named = termini::pool(&f, &models, &seen, &tmask, &|s| log.say(s));
    for (i, x) in named.into_iter().enumerate() {
        if let Some((c, from)) = x { let why = format!("ends as {}", models[from].id); models[i].class = c; models[i].ev.notes.push(why); }
    }
    drop(copies);
    let n = relate::transfer(&mut models, &doubt, gc);
    let e = ltrclass::classify(&mut models);
    log.say(format!("{} families in the library; class of {n} from relatives, of {e} from the ends of LTRs", models.len()));
    let (mut models, mut out): (Vec<Model>, Vec<Model>) = models.into_iter().partition(|m| m.class != "host" && m.ev.confidence >= cfg.min_confidence);
    log.say(format!("{} families kept, {} left out as uncertain or host genes", models.len(), out.len()));
    let (rare, more) = lowcopy::propose(&f, &db, &mask, &tmask, &models, &els, codons.as_ref(), cfg.min_confidence);
    log.say(format!("{} rare elements from their proteins, {} loci left out as possible host genes", rare.len(), more.len()));
    out.extend(more);
    drop((ix, fams, mask)); // four bytes per base and more, which the annotation can use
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
        // a library that this program made earlier has the same names
        let given: std::collections::HashSet<String> = models.iter().filter(|m| m.given()).map(|m| m.id.clone()).collect();
        for m in models.iter_mut().filter(|m| !m.given()).chain(sats.iter_mut().map(|x| &mut x.model)) {
            if given.contains(&m.id) { m.id = (2..).map(|k| format!("{}_{k}", m.id)).find(|x| !given.contains(x)).unwrap(); }
        }
    }
    let n = models.len();
    models.extend(sats.iter().map(|x| x.model.clone()));
    let label = |models: &[Model]| annotate::annotate(g, models, &arrays, &simple, &annotate::AnnotOpts::default(), &|s| log.say(s));
    let mut annots = label(&models);
    // while families were sought, all that recurs was hidden, gene families too. Now more genes can teach
    let reader = {
        let mut m = tmask.clone();
        for iv in annots.iter().map(|a| a.iv).chain(loose.iter().chain(&low).map(|a| a.iv)) { m.set(iv); }
        frames::Reader::new(g, &m)
    };
    let keep = satellites::judge(g, reader.as_ref(), &mut tandems, &sats);
    if keep.contains(&false) {
        log.say(format!("{} satellite families are repetitive proteins or arrays of genes", keep.iter().filter(|k| !**k).count()));
        models.truncate(n);
        for (x, &keep) in sats.into_iter().zip(&keep) {
            let mut m = x.model;
            if keep { models.push(m); continue; }
            m.ev.notes.push("repetitive protein, array of genes, or too few arrays without an open frame".into());
            out.push(m);
        }
        // part of what they covered belongs to other families
        annots = label(&models);
    }
    frames::spare(g, &tandems, &models, &mut annots, codons.as_ref());
    // arrays that belong to genes are neighbours of their other exons
    for a in tandems.iter().filter(|a| !a.coding && satellites::exclusive(a)) { smask.set(a.iv); }
    let (gone, n, bp) = genes::remove(g, &mut models, &mut annots, &tmask, &smask, codons.as_ref(), &db);
    log.say(format!("{n} stretches of families are or hold host genes or duplicated blocks, {bp} bp released; {} families consist of nothing else", gone.len()));
    out.extend(gone);
    output::write_rejected(&out, &cfg.prefix).map_err(|e| format!("writing results: {e}"))?;
    if let Some(m) = &codons {
        let (n, bp) = exons::release(g, &mut annots, &models, &smask, m);
        log.say(format!("{n} pieces released as exons of host genes, {bp} bp"));
    }
    log.say(format!("{} annotated pieces", annots.len()));
    let n = name_composites(&mut models, &annots, gc);
    if n > 0 { log.say(format!("{n} composite families named after their prevailing part")); }
    let n = satellites::absorb(&mut models, gc);
    if n > 0 { log.say(format!("{n} families are rows of units of a satellite")); }
    let (n, bp) = frames::mark(g, reader.as_ref(), &annots, &mut [&mut tandems, &mut simple, &mut low]);
    log.say(format!("{n} arrays, simple repeats and low-complexity regions belong to host genes, {bp} bp"));
    // short arrays are reported where no dispersed element accounts for them
    let r = output::Results { g, models: &models, annots: &annots, arrays: &tandems, simple: &simple, low: &low };
    output::write_all(&r, &cfg.prefix, cfg.masked.then_some(cfg.genome.as_str())).map_err(|e| format!("writing results: {e}"))?;
    log.say("done");
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn composites_are_named_after_their_common_part() {
        let mut r = Rng(9);
        let (ltr, common, rare) = (r.seq(400), r.seq(3000), r.seq(3000));
        let dom = |class: &str, s: u32| Domain { name: class.into(), class: class.into(), role: "RT".into(), s, e: s + 600, rev: false, bits: 200.0, evalue: 1e-40, cover: 1.0 };
        let model = |id: &str, class: &str, cons: Vec<u8>, domains: Vec<Domain>, notes: &[&str]| Model { id: id.into(), class: class.into(), cons, parts: vec![], domains,
            ev: Evidence { ltr_len: 400, notes: notes.iter().map(|x| x.to_string()).collect(), ..Default::default() }, period: None };
        let whole = [&ltr[..], &common, &rare, &ltr].concat();
        let annot = |model: u32, ms: u32, me: u32| Annot { iv: Iv::new(0, 1), rev: false, model, ms, me, score: 0, div: 0.0, copy: 0, nest: 0 };
        let relative = [&r.seq(500)[..], &r.mutate(&common, 0.1, 0.01), &r.seq(1500)].concat();
        let mut v = vec![
            // the common part has a relative, has domains of its own, or neither
            model("a", "LTR/Copia", whole, vec![dom("LTR/Copia", 4500)], &["intact=1"]),
            model("b", "LTR/Copia", r.seq(6800), vec![dom("DNA/hAT", 1500), dom("LTR/Copia", 4500)], &["intact=1"]),
            model("c", "LTR/Copia", r.seq(6800), vec![dom("LTR/Copia", 4500)], &["intact=1"]),
            // proven by many intact copies, or by copies that have the domains
            model("d", "LTR/Copia", r.seq(6800), vec![dom("LTR/Copia", 4500)], &["intact=9"]),
            model("e", "LTR/Copia", r.seq(6800), vec![dom("LTR/Copia", 4500)], &["intact=1"]),
            model("f", "LTR/Gypsy", relative, vec![], &["intact=5"]),
        ];
        let mut x = vec![];
        for m in 0..4 { x.push(annot(m, 0, 6800)); for i in 0..60 { x.push(annot(m, 400 + i, 3400)); } }
        for _ in 0..60 { x.push(annot(4, 0, 6800)); }
        assert_eq!(name_composites(&mut v, &x, 0.5), 3);
        assert_eq!(v.iter().map(|m| m.class.as_str()).collect::<Vec<_>>(), ["LTR/Gypsy", "DNA/hAT", "LTR/Unknown", "LTR/Copia", "LTR/Copia", "LTR/Gypsy"]);
    }

    #[test]
    fn a_common_stretch_is_named_by_its_relatives() {
        let mut r = Rng(19);
        let (body, common) = (r.seq(2500), r.seq(600));
        let dom = Domain { name: "RT".into(), class: "LTR/Gypsy".into(), role: "RT".into(), s: 300, e: 1200, rev: false, bits: 200.0, evalue: 1e-40, cover: 1.0 };
        let model = |id: &str, class: &str, cons: Vec<u8>, domains: Vec<Domain>| Model { id: id.into(), class: class.into(), cons, parts: vec![], domains, ev: Evidence::default(), period: None };
        let annot = |model: u32, ms: u32, me: u32| Annot { iv: Iv::new(0, 1), rev: false, model, ms, me, score: 0, div: 0.0, copy: 0, nest: 0 };
        let mut v = vec![
            model("a", "LTR/Gypsy", [&body[..], &r.mutate(&common, 0.08, 0.0)].concat(), vec![dom.clone()]),
            // nothing is known about the common part of this one
            model("b", "LTR/Gypsy", r.seq(3100), vec![dom]),
            model("c", "RC/Helitron", common, vec![]),
        ];
        let mut x = vec![];
        for m in 0..2 { x.push(annot(m, 0, 3100)); for i in 0..60 { x.push(annot(m, 2500 + i, 3100)); } }
        assert_eq!(name_composites(&mut v, &x, 0.5), 1);
        assert_eq!(v.iter().map(|m| m.class.as_str()).collect::<Vec<_>>(), ["RC/Helitron", "LTR/Gypsy", "RC/Helitron"]);
        // the same where the ends gave the class
        v[0].class = "DNA/hAT".into();
        v[0].domains.clear();
        for a in x.iter_mut().filter(|a| a.ms > 0) { a.me -= 80; }
        assert_eq!((name_composites(&mut v, &x, 0.5), &v[0].class[..]), (1, "RC/Helitron"));
    }

    #[test]
    fn proteins_name_a_part_that_has_grown() {
        let dom = |class: &str| Domain { name: "TPase".into(), class: class.into(), role: "TPase".into(), s: 300, e: 1100, rev: false, bits: 250.0, evalue: 1e-70, cover: 1.0 };
        let model = |domains: Vec<Domain>| Model { id: "p".into(), class: "SINE/tRNA".into(), cons: vec![0; 1800], parts: vec![], domains, ev: Evidence::default(), period: None };
        assert_eq!(part_class("RC/Helitron", &model(vec![dom("DNA/TcMar")])), "DNA/TcMar");
        assert_eq!(part_class("DNA/hAT", &model(vec![dom("DNA/TcMar")])), "DNA/hAT");
        // the ends say SINE
        assert_eq!(["RC/Helitron", "SINE/7SL", "Unknown"].map(|c| part_class(c, &model(vec![]))), ["Unknown", "SINE/7SL", "SINE/tRNA"]);
    }
}
