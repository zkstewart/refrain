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
    /// Copies with complete structure behind an LTR element, if it is one.
    pub fn intact(&self) -> Option<u32> { self.ev.notes.iter().find_map(|n| n.strip_prefix("intact=")).and_then(|n| n.parse().ok()) }

    /// Whether the user gave it.
    pub fn given(&self) -> bool { self.ev.notes.iter().any(|n| n == "given library") }

    /// Length of the shorter of the two LTRs among the parts, 0 if one is missing.
    fn shorter_ltr(&self) -> u32 { let l = |k| self.parts.iter().filter(|p| p.0 == k).map(|p| p.2 - p.1).max().unwrap_or(0); l(Part::Ltr5).min(l(Part::Ltr3)) }

    /// Cut a stretch out of the consensus and return it; what lies behind it moves up.
    pub fn excise(&mut self, at: Iv) -> Vec<u8> {
        let cut = self.cons.drain(at.s as usize..at.e as usize).collect();
        let ltr = self.shorter_ltr();
        let moved = |x: u32| if x >= at.e { x - at.len() } else { x.min(at.s) };
        for p in &mut self.parts { (p.1, p.2) = (moved(p.1), moved(p.2)); }
        self.parts.retain(|p| p.2 > p.1);
        let left = self.shorter_ltr();
        if left < ltr { self.ev.ltr_len = left; }
        // most of a domain has to be left
        self.domains.retain(|d| Iv::new(d.s, d.e).overlap(&at) * 2 < d.e - d.s);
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

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn what_lies_behind_a_cut_moves_up() {
        let dom = |s, e| Domain { name: "x".into(), class: "LTR/Gypsy".into(), role: "RT".into(), s, e, rev: false, bits: 90.0, evalue: 1e-20, cover: 1.0 };
        let mut m = Model { id: "m".into(), class: "LTR/Gypsy".into(), cons: (0..100).map(|i| (i / 10 % 4) as u8).collect(), period: None, ev: Evidence { ltr_len: 20, ..Default::default() },
            parts: vec![(Part::Ltr5, 0, 20), (Part::Internal, 20, 80), (Part::Ltr3, 80, 100)], domains: vec![dom(5, 32), dom(28, 44), dom(35, 60), dom(70, 90)] };
        let whole = m.cons.clone();
        assert_eq!(m.excise(Iv::new(30, 50)), whole[30..50]);
        assert_eq!(m.cons, [&whole[..30], &whole[50..]].concat());
        assert_eq!(m.parts, [(Part::Ltr5, 0, 20), (Part::Internal, 20, 60), (Part::Ltr3, 60, 80)]);
        assert_eq!(m.domains.iter().map(|d| (d.s, d.e)).collect::<Vec<_>>(), [(5, 30), (50, 70)]);
        assert_eq!(m.ev.ltr_len, 20);
        assert_eq!({ let mut m = m.clone(); m.excise(Iv::new(0, 5)); m.ev.ltr_len }, 15);
        m.excise(Iv::new(0, 25));
        assert_eq!(m.parts, [(Part::Internal, 0, 35), (Part::Ltr3, 35, 55)]);
        assert_eq!(m.ev.ltr_len, 0);
    }
}
