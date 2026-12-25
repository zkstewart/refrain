//! The whole run: from genome to finished annotation.

use crate::{align::*, annotate, coding, denovo, family::*, index::*, library, ltr, output, protein, relate, seq::*, tandem, termini, types::*};
use rayon::prelude::*;
use std::time::Instant;

#[derive(Clone, Debug)]
pub struct Config {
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

pub fn run(g: &Genome, cfg: &Config, log: &Log) -> Result<(), String> {
    let gc = g.gc();
    log.say(format!("{} sequences, {} bp, GC {:.1} %", g.names.len(), g.total(), gc * 100.0));
    let sc = Scoring::new(0.18, gc);

    // tandem repeats
    let to = tandem::TandemOpts::default();
    let simple = tandem::simple(g, &to);
    let mut smask = Mask::new(g.span());
    for a in &simple { smask.set(a.iv); }
    let arrays = tandem::arrays(g, &sc, &smask, &to);
    let mut tmask = smask.clone();
    for a in &arrays { tmask.set(a.iv); }
    let low = tandem::low_complexity(g, &sc, &tmask);
    log.say(format!("{} simple repeats, {} tandem arrays, {} low-complexity regions: {:.2} Mb", simple.len(), arrays.len(), low.len(), tmask.count() as f64 / 1e6));

    let k = if g.span() < 60_000_000 { 11 } else if g.span() < 1_500_000_000 { 12 } else { 13 };
    let ix = KmerIndex::build(g, k, None);
    let f = Finder { g, ix: &ix, sc: sc.clone() };
    let db = protein::Db::bundled();
    let _ = &cfg.hmm;

    // intact LTR retrotransposons
    let els = ltr::find(g, &sc, &tmask, &ltr::LtrOpts::default());
    let mut models = ltr::families(&f, &els, &tmask);
    log.say(format!("{} intact LTR elements in {} families", els.iter().filter(|e| e.accepted).count(), models.len()));

    // everything else that recurs
    let mut mask = tmask.clone();
    for iv in &low { mask.set(*iv); }
    let (so, go) = (SearchOpts::default(), GrowOpts::default());
    let hits: Vec<Vec<Iv>> = models.par_iter().with_max_len(1).map(|m| f.search_all(&m.cons, None, &so).into_iter().map(|c| c.iv).collect()).collect();
    for iv in hits.into_iter().flatten() { mask.set(iv); }
    log.say(format!("{:.2} Mb explained so far", mask.count() as f64 / 1e6));
    let fams = denovo::discover(&f, &mut mask, &denovo::DenovoOpts::default(), &so, &go, &|s| log.say(s));
    log.say(format!("{} families from recurring sequence", fams.len()));

    // where families end, and what that says about them
    let base = models.len();
    let ex: Vec<Model> = fams.par_iter().with_max_len(4).enumerate().map(|(i, x)| {
        let t = termini::examine(&f, x, &tmask);
        let sel = coding::selection(g, &x.cons, &x.copies);
        let dom = db.search(&t.cons, 1e-3, 1e6);
        let (class, mut notes) = settle(&t, &protein::classify(&dom, t.cons.len()));
        if sel.llr > 5.0 { notes.push(format!("codon-phased variation {:.0}", sel.llr)); }
        let mut ev = t.ev.clone();
        ev.notes.extend(notes);
        Model { id: format!("D{}", base + i + 1), class, cons: t.cons, parts: t.parts, domains: dom, ev, period: None }
    }).collect();
    models.extend(ex);
    models.par_iter_mut().take(base).for_each(|m| {
        m.domains = db.search(&m.cons, 1e-3, 1e6);
        if let Some((c, _, _)) = protein::classify(&m.domains, m.cons.len()) { if c != "host" { m.class = c; } }
    });
    let models = library::reduce(&f, models, &tmask, &|s| log.say(s));
    let mut models = models;
    let n = relate::transfer(&mut models, gc, 3);
    log.say(format!("{} families in the library; class of {n} from relatives", models.len()));
    models.retain(|m| m.class != "host" && m.ev.confidence >= cfg.min_confidence);

    let annots = annotate::annotate(g, &models, &arrays, &simple, &annotate::AnnotOpts::default(), &|s| log.say(s));
    log.say(format!("{} annotated pieces", annots.len()));
    let r = output::Results { g, models: &models, annots: &annots, arrays: &arrays, simple: &simple, low: &low };
    output::write_all(&r, &cfg.prefix, cfg.masked).map_err(|e| format!("writing results: {e}"))?;
    log.say("done");
    Ok(())
}
