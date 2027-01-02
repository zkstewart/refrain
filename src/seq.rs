//! Sequence store: every input sequence is concatenated into one code array, addressed by
//! global u32 coordinates. Codes are 0..3 = ACGT and 4 = anything else (including separators).

use std::io::{BufRead, BufReader, Read, Write};

pub const N: u8 = 4;
/// Ns placed between sequences so that no k-mer or alignment can span two of them.
const PAD: usize = 64;

const fn enc_table() -> [u8; 256] {
    let mut t = [N; 256];
    t[b'A' as usize] = 0; t[b'a' as usize] = 0;
    t[b'C' as usize] = 1; t[b'c' as usize] = 1;
    t[b'G' as usize] = 2; t[b'g' as usize] = 2;
    t[b'T' as usize] = 3; t[b't' as usize] = 3;
    t[b'U' as usize] = 3; t[b'u' as usize] = 3;
    t
}
pub static ENC: [u8; 256] = enc_table();
pub const DEC: [u8; 5] = *b"ACGTN";

#[inline(always)]
pub fn comp(c: u8) -> u8 { if c < 4 { 3 - c } else { N } }

pub fn revcomp(s: &[u8]) -> Vec<u8> { s.iter().rev().map(|&c| comp(c)).collect() }
pub fn encode(s: &[u8]) -> Vec<u8> { s.iter().map(|&c| ENC[c as usize]).collect() }
pub fn decode(s: &[u8]) -> String { s.iter().map(|&c| DEC[c.min(4) as usize] as char).collect() }

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct Iv { pub s: u32, pub e: u32 }
impl Iv {
    pub fn new(s: u32, e: u32) -> Self { Iv { s, e } }
    pub fn len(&self) -> u32 { self.e.saturating_sub(self.s) }
    pub fn is_empty(&self) -> bool { self.e <= self.s }
    pub fn overlap(&self, o: &Iv) -> u32 { self.e.min(o.e).saturating_sub(self.s.max(o.s)) }
}

/// Sort and merge intervals that overlap or lie within `gap` of each other.
pub fn merge(mut v: Vec<Iv>, gap: u32) -> Vec<Iv> {
    v.retain(|i| !i.is_empty());
    v.sort_unstable();
    let mut o: Vec<Iv> = Vec::with_capacity(v.len());
    for i in v {
        match o.last_mut() {
            Some(l) if i.s <= l.e.saturating_add(gap) => l.e = l.e.max(i.e),
            _ => o.push(i),
        }
    }
    o
}

pub struct Genome {
    pub names: Vec<String>,
    pub offs: Vec<u32>,
    pub lens: Vec<u32>,
    pub codes: Vec<u8>,
}

/// Open a plain or gzipped file for reading.
pub fn open(path: &str) -> std::io::Result<Box<dyn BufRead>> {
    let mut f = std::fs::File::open(path)?;
    let mut m = [0u8; 2];
    let n = f.read(&mut m)?;
    let f = std::fs::File::open(path)?;
    Ok(if n == 2 && m == [0x1f, 0x8b] {
        Box::new(BufReader::with_capacity(1 << 20, flate2::read::MultiGzDecoder::new(f)))
    } else {
        Box::new(BufReader::with_capacity(1 << 20, f))
    })
}

/// Append the next line with its end to `line`; 0 at the end of the file. Lines may end in LF, in CR LF (an empty
/// line follows then) or, as on old Macs, in CR alone.
pub fn read_line(r: &mut dyn BufRead, line: &mut Vec<u8>) -> std::io::Result<usize> {
    let mut n = 0;
    loop {
        let b = match r.fill_buf() { Ok(b) => b, Err(e) if e.kind() == std::io::ErrorKind::Interrupted => continue, Err(e) => return Err(e) };
        let end = b.iter().position(|&c| c == b'\n' || c == b'\r');
        let k = end.map_or(b.len(), |i| i + 1);
        line.extend_from_slice(&b[..k]);
        r.consume(k);
        n += k;
        if end.is_some() || k == 0 { return Ok(n); }
    }
}

impl Genome {
    pub fn read(path: &str) -> Result<Genome, String> {
        let mut r = open(path).map_err(|e| format!("cannot open {path}: {e}"))?;
        let mut g = Genome { names: vec![], offs: vec![], lens: vec![], codes: vec![N; PAD] };
        let mut line = Vec::new();
        let mut seen = std::collections::HashSet::new();
        loop {
            line.clear();
            if read_line(&mut *r, &mut line).map_err(|e| format!("reading {path}: {e}"))? == 0 { break; }
            while matches!(line.last(), Some(b'\n' | b'\r' | b' ' | b'\t')) { line.pop(); }
            if line.first() == Some(&b'>') {
                g.close();
                let h = String::from_utf8_lossy(&line[1..]).to_string();
                let name = h.split_whitespace().next().unwrap_or("").to_string();
                if name.is_empty() { return Err(format!("{path}: a sequence has no name")); }
                if !seen.insert(name.clone()) { return Err(format!("{path}: duplicate sequence name {name}")); }
                g.names.push(name);
                g.offs.push(g.codes.len() as u32);
            } else if !line.is_empty() {
                if g.names.is_empty() { return Err(format!("{path}: not a FASTA file (no '>' before sequence)")); }
                // blanks inside lines are not bases
                g.codes.extend(line.iter().filter(|c| c.is_ascii_alphabetic() || **c == b'*' || **c == b'-').map(|&c| ENC[c as usize]));
            }
            if g.codes.len() > u32::MAX as usize - 1024 { return Err("genomes over 4.29 Gb are not supported".into()); }
        }
        g.close();
        if g.names.is_empty() { return Err(format!("{path}: no sequences found")); }
        Ok(g)
    }

    fn close(&mut self) {
        if let Some(&o) = self.offs.last() {
            if self.lens.len() < self.offs.len() {
                self.lens.push(self.codes.len() as u32 - o);
                self.codes.extend(std::iter::repeat(N).take(PAD));
            }
        }
    }

    /// Build from already encoded sequences (tests, decoys).
    pub fn from_seqs(seqs: &[(String, Vec<u8>)]) -> Genome {
        let mut g = Genome { names: vec![], offs: vec![], lens: vec![], codes: vec![N; PAD] };
        for (n, s) in seqs {
            g.names.push(n.clone());
            g.offs.push(g.codes.len() as u32);
            g.codes.extend_from_slice(s);
            g.close();
        }
        g
    }

    /// Total length of all input sequences, excluding padding.
    pub fn total(&self) -> u64 { self.lens.iter().map(|&l| l as u64).sum() }
    /// Length of the global coordinate space, including padding.
    pub fn span(&self) -> usize { self.codes.len() }
    pub fn acgt(&self) -> u64 { self.codes.iter().filter(|&&c| c < 4).count() as u64 }
    pub fn gc(&self) -> f64 {
        let (mut gc, mut n) = (0u64, 0u64);
        for &c in &self.codes { if c < 4 { n += 1; if c == 1 || c == 2 { gc += 1; } } }
        if n == 0 { 0.5 } else { gc as f64 / n as f64 }
    }
    /// Index of the sequence holding a global position.
    pub fn seq_of(&self, p: u32) -> usize { self.offs.partition_point(|&o| o <= p).saturating_sub(1) }
    /// Global coordinate bounds of the sequence holding `p`.
    pub fn bounds(&self, p: u32) -> Iv {
        let i = self.seq_of(p);
        Iv::new(self.offs[i], self.offs[i] + self.lens[i])
    }
    /// (sequence index, local position) of a global position.
    pub fn local(&self, p: u32) -> (usize, u32) { let i = self.seq_of(p); (i, p - self.offs[i]) }
    pub fn slice(&self, iv: Iv) -> &[u8] { &self.codes[iv.s as usize..iv.e as usize] }
    /// Sequence of an interval read along the given strand.
    pub fn get(&self, iv: Iv, rev: bool) -> Vec<u8> {
        if rev { revcomp(self.slice(iv)) } else { self.slice(iv).to_vec() }
    }
}

/// One bit per global position.
#[derive(Clone)]
pub struct Mask { pub bits: Vec<u64>, pub n: usize }
impl Mask {
    pub fn new(n: usize) -> Mask { Mask { bits: vec![0; n / 64 + 1], n } }
    #[inline(always)]
    pub fn get(&self, p: usize) -> bool { self.bits[p >> 6] >> (p & 63) & 1 == 1 }
    pub fn set(&mut self, iv: Iv) {
        let (s, e) = (iv.s as usize, (iv.e as usize).min(self.n));
        if s >= e { return; }
        let (a, b) = (s >> 6, (e - 1) >> 6);
        let lo = !0u64 << (s & 63);
        let hi = !0u64 >> (63 - ((e - 1) & 63));
        if a == b { self.bits[a] |= lo & hi; return; }
        self.bits[a] |= lo;
        for w in &mut self.bits[a + 1..b] { *w = !0; }
        self.bits[b] |= hi;
    }
    pub fn count_in(&self, iv: Iv) -> u32 {
        let (s, e) = (iv.s as usize, (iv.e as usize).min(self.n));
        if s >= e { return 0; }
        let (a, b) = (s >> 6, (e - 1) >> 6);
        let lo = !0u64 << (s & 63);
        let hi = !0u64 >> (63 - ((e - 1) & 63));
        if a == b { return (self.bits[a] & lo & hi).count_ones(); }
        (self.bits[a] & lo).count_ones() + (self.bits[b] & hi).count_ones()
            + self.bits[a + 1..b].iter().map(|w| w.count_ones()).sum::<u32>()
    }
    pub fn frac(&self, iv: Iv) -> f64 { if iv.is_empty() { 0.0 } else { self.count_in(iv) as f64 / iv.len() as f64 } }
    pub fn count(&self) -> u64 { self.bits.iter().map(|w| w.count_ones() as u64).sum() }
    pub fn or(&mut self, o: &Mask) { for (a, b) in self.bits.iter_mut().zip(&o.bits) { *a |= b; } }
}

pub fn write_fasta<W: Write>(w: &mut W, name: &str, s: &[u8]) -> std::io::Result<()> {
    writeln!(w, ">{name}")?;
    for c in s.chunks(80) { writeln!(w, "{}", decode(c))?; }
    Ok(())
}

/// Read a FASTA as (header, codes) pairs.
pub fn read_fasta(path: &str) -> Result<Vec<(String, Vec<u8>)>, String> {
    let mut r = open(path).map_err(|e| format!("cannot open {path}: {e}"))?;
    let mut o: Vec<(String, Vec<u8>)> = vec![];
    let mut line = Vec::new();
    loop {
        line.clear();
        if read_line(&mut *r, &mut line).map_err(|e| e.to_string())? == 0 { break; }
        while matches!(line.last(), Some(b'\n' | b'\r' | b' ')) { line.pop(); }
        if line.first() == Some(&b'>') { o.push((String::from_utf8_lossy(&line[1..]).to_string(), vec![])); }
        else if let Some(l) = o.last_mut() { l.1.extend(line.iter().map(|&c| ENC[c as usize])); }
        else if !line.is_empty() { return Err(format!("{path}: not a FASTA file")); }
    }
    Ok(o)
}

/// Fraction of a sequence explained by its most common short words; near 1 for low complexity.
/// Returns linguistic entropy of trinucleotides in bits (max 6; random sequence of 100 bp is ~5.3).
pub fn tri_entropy(s: &[u8]) -> f64 {
    let mut c = [0u32; 64];
    let mut n = 0u32;
    for w in s.windows(3) {
        if w[0] < 4 && w[1] < 4 && w[2] < 4 { c[(w[0] as usize) << 4 | (w[1] as usize) << 2 | w[2] as usize] += 1; n += 1; }
    }
    if n == 0 { return 0.0; }
    -c.iter().filter(|&&x| x > 0).map(|&x| { let p = x as f64 / n as f64; p * p.log2() }).sum::<f64>()
}

/// Small deterministic generator (splitmix64); results must not depend on thread count.
#[derive(Clone)]
pub struct Rng(pub u64);
impl Rng {
    pub fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E3779B97F4A7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58476D1CE4E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D049BB133111EB);
        z ^ (z >> 31)
    }
    pub fn below(&mut self, n: usize) -> usize { if n == 0 { 0 } else { (self.next() % n as u64) as usize } }
    pub fn f(&mut self) -> f64 { (self.next() >> 11) as f64 / (1u64 << 53) as f64 }
    pub fn seq(&mut self, n: usize) -> Vec<u8> { (0..n).map(|_| (self.next() >> 40) as u8 & 3).collect() }
    pub fn mutate(&mut self, s: &[u8], sub: f64, indel: f64) -> Vec<u8> {
        let mut o = Vec::with_capacity(s.len());
        for &c in s {
            let x = self.f();
            if x < sub { o.push((c + 1 + self.below(3) as u8) & 3); }
            else if x < sub + indel / 2.0 { continue; }
            else if x < sub + indel { o.push(c); let k = 1 + self.below(3); o.extend(self.seq(k)); }
            else { o.push(c); }
        }
        o
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn mask_ranges() {
        let mut m = Mask::new(1000);
        m.set(Iv::new(10, 200)); m.set(Iv::new(300, 301)); m.set(Iv::new(64, 128));
        assert_eq!(m.count(), 191);
        assert_eq!(m.count_in(Iv::new(0, 100)), 90);
        assert_eq!(m.count_in(Iv::new(199, 301)), 2);
        assert!(m.get(300) && !m.get(301) && !m.get(9) && m.get(10));
    }
    #[test]
    fn genome_coords() {
        let g = Genome::from_seqs(&[("a".into(), encode(b"ACGT")), ("b".into(), encode(b"GGGNA"))]);
        assert_eq!(g.total(), 9);
        let p = g.offs[1] + 4;
        assert_eq!(g.local(p), (1, 4));
        assert_eq!(g.codes[p as usize], 0);
        assert_eq!(decode(&g.get(g.bounds(p), true)), "TNCCC");
    }
    #[test]
    fn merging() {
        let v = merge(vec![Iv::new(5, 9), Iv::new(1, 3), Iv::new(3, 4), Iv::new(20, 20)], 0);
        assert_eq!(v, vec![Iv::new(1, 4), Iv::new(5, 9)]);
    }
}
