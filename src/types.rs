//! Types shared by the detectors, the library stage and the annotator.

use crate::seq::Iv;

/// Repeat class in RepeatMasker "class/family" notation, e.g. "LTR/Gypsy", "DNA/hAT", "MITE/Stowaway",
/// "RC/Helitron", "LINE/L1", "SINE/tRNA", "Satellite", "Pararetrovirus", "Unknown".
pub type Class = String;

/// A protein domain match on nucleotide sequence. Coordinates are 0-based, end-exclusive, on the
/// forward strand of whatever sequence was searched.
#[derive(Clone, Debug)]
pub struct Domain {
    pub name: String,
    /// what the profile testifies to: a repeat class such as "LTR/Copia", or "host"
    pub class: Class,
    /// functional role: "GAG", "PROT", "RT", "RH", "INT", "TPase", "REP", "HEL", "EN", ..., or "host"
    pub role: String,
    pub s: u32,
    pub e: u32,
    pub rev: bool,
    pub bits: f32,
    pub evalue: f64,
    /// fraction of the profile covered
    pub cover: f32,
}

/// Structure within a consensus or an element.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Part { Ltr5, Internal, Ltr3, Tir5, Tir3, Tail, Hairpin, Unit }

/// How well the termini of a family are established. Log-likelihood ratios are in nats.
#[derive(Clone, Debug, Default)]
pub struct Evidence {
    /// copies with independent flanks (duplicated loci count once)
    pub independent: u32,
    pub full_length: u32,
    pub tsd_len: u8,
    pub tsd_llr: f32,
    pub edge5_llr: f32,
    pub edge3_llr: f32,
    pub tir_len: u32,
    pub ltr_len: u32,
    /// calibrated confidence in 0..1 that this is a genuine, correctly classed repeat family
    pub confidence: f32,
    pub notes: Vec<String>,
}

/// A library entry.
#[derive(Clone, Debug)]
pub struct Model {
    pub id: String,
    pub class: Class,
    pub cons: Vec<u8>,
    pub parts: Vec<(Part, u32, u32)>,
    pub domains: Vec<Domain>,
    pub ev: Evidence,
    /// period when the consensus is a repeated tandem unit
    pub period: Option<u32>,
}

impl Model {
    /// Cut a stretch out of the consensus and return it; what lies behind it moves up.
    pub fn excise(&mut self, at: Iv) -> Vec<u8> {
        let cut = self.cons.drain(at.s as usize..at.e as usize).collect();
        let moved = |x: u32| if x >= at.e { x - at.len() } else { x.min(at.s) };
        for p in &mut self.parts { (p.1, p.2) = (moved(p.1), moved(p.2)); }
        self.parts.retain(|p| p.2 > p.1);
        self.domains.retain(|d| Iv::new(d.s, d.e).overlap(&at) == 0);
        for d in &mut self.domains { (d.s, d.e) = (moved(d.s), moved(d.e)); }
        cut
    }
}

/// One annotated piece of the genome (global coordinates).
#[derive(Clone, Debug)]
pub struct Annot {
    pub iv: Iv,
    pub rev: bool,
    /// index into the model list
    pub model: u32,
    pub ms: u32,
    pub me: u32,
    pub score: i32,
    /// Kimura divergence from the consensus
    pub div: f32,
    /// pieces of one insertion interrupted by a younger one share this id
    pub copy: u32,
    pub nest: u8,
}
