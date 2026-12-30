//! Profile-HMM search of six-frame translated DNA, and classification from the domains found.
//!
//! Pipeline per profile: ungapped 8-bit diagonal filter (SSV) on each reading frame, 16-bit Viterbi on
//! the windows that pass, then, best windows first, a Viterbi and a Forward pass over nucleotides in
//! which a match may also consume 2 or 4 bases, so that one alignment runs through frameshifts. Stop
//! codons cost a fixed penalty instead of ending the search. Scores and E-values follow HMMER3 (local,
//! one domain per alignment, null2 composition correction), so the STATS lines of HMMER3 files remain
//! valid. On reversed genomic sequence E-values are conservative by an order of magnitude.

use crate::seq::{comp, Genome, Iv, Mask, N};
use crate::types::{Class, Domain};
use rayon::prelude::*;
use std::collections::{BTreeSet, HashMap};
use std::io::Read;

/// Amino-acid order used by HMMER.
const AA: &[u8; 20] = b"ACDEFGHIKLMNPQRSTVWY";
/// HMMER3 background frequencies (Swiss-Prot 50.8).
const BG: [f32; 20] = [
    0.0787945, 0.0151600, 0.0535222, 0.0668298, 0.0397062, 0.0695071, 0.0229198, 0.0590092, 0.0594422, 0.0963728,
    0.0237718, 0.0414386, 0.0482904, 0.0395639, 0.0540978, 0.0683364, 0.0540687, 0.0673417, 0.0114135, 0.0304133,
];
const STOP: u8 = 20;
const ANY: u8 = 21;
/// codon that no alignment may use: undetermined, masked or beyond the end
const OFF: u8 = 22;
const NAA: usize = 23;

/// Nats for a stop codon inside a domain, and for a codon of 2 or 4 bases.
const STOP_COST: f32 = -2.5;
const SHIFT_COST: f32 = -5.0;
/// Length the length model and the E-value unit refer to, in residues.
const L: f32 = 400.0;
const SSV_SCALE: f32 = 3.0 / std::f32::consts::LN_2;
/// 1/40 bit, so that 16 bits hold any score that matters
const VIT_SCALE: f32 = 40.0 / std::f32::consts::LN_2;
/// residues between looks at the SSV maximum; sets the resolution of filter hits
const BLOCK: usize = 64;
/// residues searched on either side of a filter hit; alignments that reach the edge are extended
const REACH: usize = 110;
/// Bases of a short intron.
const INTRON: usize = 90;
/// Residues on either side of a break that must score so many nats.
const BESIDE: usize = 20;
const GOOD: f32 = -SHIFT_COST;
const LOW: f32 = -1e9;

const fn codon_table() -> [u8; 64] {
    // codes 0..3 = ACGT, first base most significant
    let t = b"KNKNTTTTRSRSIIMIQHQHPPPPRRRRLLLLEDEDAAAAGGGGVVVV*Y*YSSSS*CWCLFLF";
    let mut o = [STOP; 64];
    let mut i = 0;
    while i < 64 {
        let mut j = 0;
        while j < 20 { if AA[j] == t[i] { o[i] = j as u8; } j += 1; }
        i += 1;
    }
    o
}
static CODON: [u8; 64] = codon_table();

/// One profile with its score tables.
struct Profile {
    name: String,
    class: Class,
    role: String,
    /// false for profiles that are only tried where a relative of the same role was seen
    scout: bool,
    m: usize,
    /// match log-odds in nats, `NAA` rows of `m + 1` (column 0 unused)
    mat: Vec<f32>,
    /// ln transitions leaving node k: mm mi md im ii dm dd, each `m + 1` long
    tr: [Vec<f32>; 7],
    /// ln probability of entering at node k
    entry: Vec<f32>,
    /// 8-bit match scores, `NAA` rows of `n8 + 4`: node k at 3 + k, the rest at the floor
    e8: Vec<i8>,
    n8: usize,
    /// 16-bit tables for the Viterbi filter, laid out like the float ones but padded to `n16 + 1`
    n16: usize,
    e16: Vec<i16>,
    t16: [Vec<i16>; 7],
    entry16: Vec<i16>,
    /// if no open deletion can beat a fresh start, deletions need no extension
    dd_bound: i32,
    vit: (f32, f32),
    msv: (f32, f32),
    fwd: (f32, f32),
}

const MM: usize = 0; const MI: usize = 1; const MD: usize = 2; const IM: usize = 3;
const II: usize = 4; const DM: usize = 5; const DD: usize = 6;

/// ln-odds of the null model for a sequence of length `L`.
fn null_len() -> f32 { L * (L / (L + 1.0)).ln() - (L + 1.0).ln() }
/// Score needed for a Gumbel tail probability of `p`, in bits.
fn gumbel_inv(p: f64, (mu, la): (f32, f32)) -> f32 { mu - (-(-p).ln_1p()).ln() as f32 / la }

impl Profile {
    /// Parse one record of a HMMER3 ASCII file.
    fn parse(rec: &str) -> Result<Profile, String> {
        let mut it = rec.lines();
        let (mut name, mut m) = (String::new(), 0usize);
        let mut st = [None; 3];
        for l in it.by_ref() {
            let mut w = l.split_whitespace();
            match w.next() {
                Some("NAME") => name = w.next().unwrap_or("").into(),
                Some("LENG") => m = w.next().and_then(|x| x.parse().ok()).unwrap_or(0),
                Some("ALPH") => if w.next().map(|a| a.eq_ignore_ascii_case("amino")) != Some(true) { return Err(format!("profile {name}: only protein profiles are supported")); },
                Some("STATS") => {
                    let v: Vec<&str> = w.collect();
                    if v.len() == 4 {
                        let i = match v[1] { "MSV" => 0, "VITERBI" => 1, _ => 2 };
                        if let (Ok(a), Ok(b)) = (v[2].parse::<f32>(), v[3].parse::<f32>()) { st[i] = Some((a, b)); }
                    }
                }
                Some("HMM") => break,
                _ => {}
            }
        }
        let bad = |w: &str| format!("profile {name}: {w}");
        let [Some(msv), Some(vit), Some(fwd)] = st else { return Err(bad("no STATS lines (not calibrated by hmmbuild)")) };
        if m == 0 || m > 20_000 { return Err(bad("missing or unusable length")); }
        it.next();
        // numbers are negative natural logs, '*' is probability zero
        let num = |x: &str| -> Option<f32> { if x == "*" { Some(LOW) } else { x.parse::<f32>().ok().map(|v| -v) } };
        let mut mat = vec![LOW; NAA * (m + 1)];
        let mut tr: [Vec<f32>; 7] = std::array::from_fn(|_| vec![LOW; m + 1]);
        let mut line = it.next().ok_or_else(|| bad("truncated"))?;
        if line.trim_start().starts_with("COMPO") { line = it.next().ok_or_else(|| bad("truncated"))?; }
        for k in 0..=m {
            if k > 0 {
                let mut w = line.split_whitespace();
                if w.next().and_then(|x| x.parse::<usize>().ok()) != Some(k) { return Err(bad(&format!("node {k} expected"))); }
                for a in 0..20 {
                    let v = w.next().and_then(num).ok_or_else(|| bad(&format!("bad emission at node {k}")))?;
                    mat[a * (m + 1) + k] = (v - BG[a].ln()).max(-20.0);
                }
                mat[STOP as usize * (m + 1) + k] = STOP_COST;
                mat[ANY as usize * (m + 1) + k] = -0.7;
                line = it.next().ok_or_else(|| bad("truncated"))?;
            }
            // `line` holds insert emissions, which HMMER scores as zero
            let t = it.next().ok_or_else(|| bad("truncated"))?;
            for (j, x) in t.split_whitespace().take(7).enumerate() { tr[j][k] = num(x).ok_or_else(|| bad("bad transition"))?; }
            if k < m { line = it.next().ok_or_else(|| bad("truncated"))?; }
        }
        let mut occ = vec![0f32; m + 1];
        for k in 1..=m {
            let (a, b) = (tr[MM][k - 1].exp() + tr[MI][k - 1].exp(), tr[DM][k - 1].exp());
            occ[k] = if k == 1 { a } else { occ[k - 1] * a + (1.0 - occ[k - 1]) * b };
        }
        let z: f32 = (1..=m).map(|k| occ[k] * (m - k + 1) as f32).sum();
        let mut entry = vec![LOW; m + 1];
        for k in 1..=m { entry[k] = (occ[k] / z).max(1e-30).ln(); }
        // leaving the last node only ends the alignment
        for t in &mut tr { t[m] = LOW; }

        let n8 = (m + 3).div_ceil(32) * 32;
        let mut e8 = vec![i8::MIN; NAA * (n8 + 4)];
        for a in 0..NAA - 1 { for k in 1..=m {
            e8[a * (n8 + 4) + 3 + k] = (mat[a * (m + 1) + k] * SSV_SCALE).round().clamp(-127.0, 127.0) as i8;
        } }
        let s16 = |x: f32| (x * VIT_SCALE).round().clamp(-32768.0, 32767.0) as i16;
        let n16 = m.div_ceil(16) * 16;
        let pad = |v: &[f32]| -> Vec<i16> { v.iter().map(|&x| s16(x)).chain(std::iter::repeat(i16::MIN)).take(n16 + 1).collect() };
        let t16: [Vec<i16>; 7] = std::array::from_fn(|j| pad(&tr[j]));
        let entry16 = pad(&entry);
        let dd_bound = (1..m.saturating_sub(1)).map(|k| t16[DD][k] as i32 + t16[DM][k + 1] as i32 - entry16[k + 2] as i32).max().unwrap_or(0);
        Ok(Profile { name, class: String::new(), role: String::new(), scout: true, m, e16: mat.chunks(m + 1).flat_map(pad).collect(), mat, tr, entry, e8, n8, n16, t16, entry16, dd_bound, vit, msv, fwd })
    }

    /// Smallest 8-bit SSV value (as stored, offset by -128) with tail probability `p`.
    fn ssv_threshold(&self, p: f64) -> i8 {
        let m = self.m as f32;
        let s = gumbel_inv(p, self.msv) * std::f32::consts::LN_2 + null_len()
            - (2.0 / (m * (m + 1.0))).ln() - 0.5f32.ln() - 2.0 * (3.0 / (L + 3.0)).ln() + 3.0;
        ((s * SSV_SCALE).ceil() - 128.0).clamp(-127.0, 127.0) as i8
    }
    /// 16-bit Viterbi value with tail probability `p`.
    fn vit_threshold(&self, p: f64) -> i16 {
        let s = gumbel_inv(p, self.vit) * std::f32::consts::LN_2 + null_len() - 0.5f32.ln() - 2.0 * (3.0 / (L + 3.0)).ln() + 3.0;
        (s * VIT_SCALE).clamp(-32767.0, 32767.0) as i16
    }
}

/// Buffers reused between searches of one thread.
#[derive(Default)]
struct Work { a: Vec<i8>, b: Vec<i8>, v: [Vec<i16>; 7], back: Vec<i16>, f: [Vec<f64>; 4] }

/// Vector helpers. The plain loops are what these do; on AVX2 the matching instruction is named
/// explicitly because the compiler splits some of the loops into scalar code.
mod simd {
    pub type V8 = [i8; 32];
    pub type V16 = [i16; 16];
    macro_rules! lanes {
        ($name:ident, $t:ident, $avx:ident, |$a:ident, $b:ident| $e:expr) => {
            #[inline(always)]
            pub fn $name(a: &$t, b: &$t) -> $t {
                #[cfg(target_feature = "avx2")]
                // SAFETY: AVX2 is enabled for the whole build, and both types are 32 plain bytes.
                return unsafe { std::mem::transmute(std::arch::x86_64::$avx(std::mem::transmute(*a), std::mem::transmute(*b))) };
                #[cfg(not(target_feature = "avx2"))]
                return std::array::from_fn(|i| { let ($a, $b) = (a[i], b[i]); $e });
            }
        };
    }
    lanes!(add8, V8, _mm256_adds_epi8, |x, y| x.saturating_add(y));
    lanes!(max8, V8, _mm256_max_epi8, |x, y| x.max(y));
    lanes!(add16, V16, _mm256_adds_epi16, |x, y| x.saturating_add(y));
    lanes!(max16, V16, _mm256_max_epi16, |x, y| x.max(y));
    lanes!(or16, V16, _mm256_or_si256, |x, y| x | y);
    lanes!(and16, V16, _mm256_and_si256, |x, y| x & y);
    lanes!(eq16, V16, _mm256_cmpeq_epi16, |x, y| -((x == y) as i16));
    lanes!(gt16, V16, _mm256_cmpgt_epi16, |x, y| -((x > y) as i16));
    lanes!(andnot16, V16, _mm256_andnot_si256, |x, y| !x & y);
    /// `yes` where the mask is set, otherwise `no`.
    #[inline(always)]
    pub fn pick(mask: &V16, yes: &V16, no: &V16) -> V16 { or16(&and16(mask, yes), &andnot16(mask, no)) }
    #[inline(always)]
    pub fn top16(a: &V16) -> i16 { a.iter().fold(i16::MIN, |m, &v| m.max(v)) }
}
use simd::*;

/// Highest-scoring ungapped diagonal in each `BLOCK` of residues; pushes the blocks that reach `thr`.
/// Four residues are processed per pass, so a cell costs one addition and one maximum but only a
/// quarter of a load and store. Values start at the floor of i8, which plays the part of zero.
fn ssv(p: &Profile, x: &[u8], thr: i8, w: &mut Work, hits: &mut Vec<usize>) {
    let (n, st) = (p.n8, p.n8 + 4);
    for b in [&mut w.a, &mut w.b] { b.clear(); b.resize(st, i8::MIN); }
    let (mut src, mut dst) = (&mut w.a, &mut w.b);
    let row = |r: u8, off: usize| p.e8[r as usize * st + off..][..n].as_chunks::<32>().0;
    for (bi, bl) in x.chunks(BLOCK).enumerate() {
        let mut acc = [i8::MIN; 32];
        for q in bl.chunks(4) {
            let g = |i: usize| q.get(i).copied().unwrap_or(OFF);
            let (e0, e1, e2, e3) = (row(g(0), 1), row(g(1), 2), row(g(2), 3), row(g(3), 4));
            let s = src[..n].as_chunks::<32>().0;
            let d = dst[4..].as_chunks_mut::<32>().0;
            for (((((s, d), e0), e1), e2), e3) in s.iter().zip(d).zip(e0).zip(e1).zip(e2).zip(e3) {
                let a = add8(s, e0);
                let b = add8(&a, e1);
                let c = add8(&b, e2);
                let e = add8(&c, e3);
                acc = max8(&acc, &max8(&max8(&a, &b), &max8(&c, &e)));
                *d = e;
            }
            std::mem::swap(&mut src, &mut dst);
        }
        if acc.iter().any(|&v| v >= thr) { hits.push(bi); }
    }
}

/// Best local gapped score of one frame segment (16-bit, saturating). Tables are padded so that
/// nodes 1..=n16 fill whole vectors.
fn viterbi16(p: &Profile, x: &[u8], w: &mut Work) -> i16 {
    let (n, st) = (p.n16, p.n16 + 1);
    for v in &mut w.v { v.clear(); v.resize(st, i16::MIN); }
    let [mp, ip, dp, mc, ic, dc, ext] = &mut w.v;
    // vectors over nodes k = 1.., and over their predecessors k - 1
    fn at(v: &[i16]) -> &[V16] { v[1..].as_chunks().0 }
    fn before(v: &[i16]) -> &[V16] { v[..v.len() - 1].as_chunks().0 }
    fn out(v: &mut [i16]) -> &mut [V16] { v[1..].as_chunks_mut().0 }
    let t = &p.t16;
    let nv = n / 16;
    let (tmm, tim, tdm, tmd, tdd) = (&before(&t[MM])[..nv], &before(&t[IM])[..nv], &before(&t[DM])[..nv], &before(&t[MD])[..nv], &before(&t[DD])[..nv]);
    let (tmi, tii, en) = (&at(&t[MI])[..nv], &at(&t[II])[..nv], &at(&p.entry16)[..nv]);
    let floor = (-p.dd_bound).clamp(-32767, 32767) as i16;
    let mut best = i16::MIN;
    for &c in x {
        let e = &at(&p.e16[c as usize * st..][..st])[..nv];
        let pen = [if c == OFF { i16::MIN } else if c == STOP { (STOP_COST * VIT_SCALE) as i16 } else { 0 }; 16];
        let mut row = [i16::MIN; 16];
        {
            let (m0, i0, d0) = (&before(mp)[..nv], &before(ip)[..nv], &before(dp)[..nv]);
            let (m1, i1) = (&at(mp)[..nv], &at(ip)[..nv]);
            let (mo, io) = (&mut out(mc)[..nv], &mut out(ic)[..nv]);
            for k in 0..nv {
                let v = max16(&max16(&add16(&m0[k], &tmm[k]), &add16(&i0[k], &tim[k])), &max16(&add16(&d0[k], &tdm[k]), &en[k]));
                mo[k] = add16(&v, &e[k]);
                row = max16(&row, &mo[k]);
                io[k] = add16(&max16(&add16(&m1[k], &tmi[k]), &add16(&i1[k], &tii[k])), &pen);
            }
        }
        let mut dm = [i16::MIN; 16];
        {
            let (m0, o) = (&before(mc)[..nv], &mut out(dc)[..nv]);
            for k in 0..nv { o[k] = add16(&m0[k], &tmd[k]); dm = max16(&dm, &o[k]); }
        }
        // Lengthen deletions one node per sweep while that can still matter; long ones are rare and
        // handled by the serial loop.
        let mut sweeps = 0;
        while top16(&dm) > floor {
            if sweeps == 6 {
                let mut v = i32::from(i16::MIN);
                for (d, &t) in dc[1..].iter_mut().zip(&t[DD]) { v = (v + i32::from(t)).max(i32::from(*d)); *d = v as i16; }
                break;
            }
            {
                let (s, o) = (&before(dc)[..nv], &mut out(ext)[..nv]);
                for k in 0..nv { o[k] = add16(&s[k], &tdd[k]); }
            }
            dm = [i16::MIN; 16];
            let (s, o) = (&at(ext)[..nv], &mut out(dc)[..nv]);
            for k in 0..nv {
                dm = max16(&dm, &pick(&gt16(&s[k], &o[k]), &s[k], &[i16::MIN; 16]));
                o[k] = max16(&o[k], &s[k]);
            }
            sweeps += 1;
        }
        best = best.max(top16(&row));
        std::mem::swap(mp, mc); std::mem::swap(ip, ic); std::mem::swap(dp, dc);
    }
    best
}

/// One alignment: nucleotide range within the window, node range, the (node, residue) pairs matched, how
/// many of them precede each stop codon and frame shift and where that is, the stretches of bases between
/// matched ones, and how many codons were read in each frame.
struct Ali { s: usize, e: usize, hs: usize, he: usize, path: Vec<(usize, u8)>, odd: Vec<(usize, usize)>, extra: Vec<(usize, usize)>, frame: [u32; 3] }

/// Codon starting at nucleotide `i` of `cod`, or an unusable one beyond the end.
#[inline(always)]
fn codon(cod: &[u8], i: usize) -> u8 { cod.get(i).copied().unwrap_or(OFF) }

/// Viterbi over nucleotides with codons of 3 (or 2 or 4) bases. `cod[i]` is the codon starting at base
/// `i`; the window has `cod.len() + 2` bases. Returns the score in nats and the alignment.
///
/// Each cell keeps six bits: where its match came from (0 start, 1/2/3 codon of 3/2/4 bases), the best
/// state to leave it from (0 match, 1 insert, 2 delete), and whether its insert and delete were extended.
fn shift_viterbi(p: &Profile, cod: &[u8], w: &mut Work) -> Option<(f32, Ali)> {
    let (n, st) = (p.n16, p.n16 + 1);
    let nv = n / 16;
    let rows = cod.len() + 3;
    for v in &mut w.v[..3] { v.clear(); v.resize(5 * st, i16::MIN); }
    for v in &mut w.v[3..5] { v.clear(); v.resize(st, i16::MIN); }
    w.back.clear();
    w.back.resize(rows * n, 0);
    let [mm, ii, pp, dc, ext, ..] = &mut w.v;
    fn at(v: &[i16], nv: usize) -> &[V16] { &v[1..].as_chunks().0[..nv] }
    fn before(v: &[i16], nv: usize) -> &[V16] { &v.as_chunks().0[..nv] }
    fn out(v: &mut [i16], nv: usize) -> &mut [V16] { &mut v[1..].as_chunks_mut().0[..nv] }
    let t = &p.t16;
    let [mut m, mut i] = [vec![i16::MIN; st], vec![i16::MIN; st]];
    let shift = [(SHIFT_COST * VIT_SCALE) as i16; 16];
    let floor = (-p.dd_bound).clamp(-32767, 32767) as i16;
    let mut best = (0i16, 0usize, 0usize);
    for r in 3..rows {
        let slot = (r % 5) * st;
        let c = codon(cod, r - 3);
        if c == OFF {
            for v in [&mut *mm, &mut *ii, &mut *pp] { v[slot..slot + st].fill(i16::MIN); }
            continue;
        }
        let back = &mut w.back[r * n..][..n].as_chunks_mut::<16>().0[..nv];
        let old = |v: usize| ((r + 5 - v) % 5) * st;
        let mut row = [i16::MIN; 16];
        {
            let e = at(&p.e16[c as usize * st..], nv);
            let (p3, p2, p4) = (before(&pp[old(3)..], nv), before(&pp[old(2)..], nv), before(&pp[old(4)..], nv));
            let (m3, i3) = (at(&mm[old(3)..], nv), at(&ii[old(3)..], nv));
            let (en, tmi, tii) = (at(&p.entry16, nv), at(&t[MI], nv), at(&t[II], nv));
            let pen = [if c == STOP { (STOP_COST * VIT_SCALE) as i16 } else { 0 }; 16];
            let (mo, io) = (out(&mut m, nv), out(&mut i, nv));
            for k in 0..nv {
                let (a, b, x, y) = (add16(&en[k], &e[k]), add16(&p3[k], &e[k]), add16(&p2[k], &shift), add16(&p4[k], &shift));
                let v = max16(&max16(&a, &b), &max16(&x, &y));
                let (im, ie) = (add16(&add16(&m3[k], &tmi[k]), &pen), add16(&add16(&i3[k], &tii[k]), &pen));
                let q = pick(&eq16(&v, &a), &[0; 16], &pick(&eq16(&v, &b), &[1; 16], &pick(&eq16(&v, &x), &[2; 16], &[3; 16])));
                mo[k] = v;
                io[k] = max16(&im, &ie);
                back[k] = or16(&q, &and16(&gt16(&ie, &im), &[16; 16]));
                row = max16(&row, &v);
            }
        }
        {
            let (o, tmd) = (out(dc, nv), before(&t[MD], nv));
            let m0 = before(&m, nv);
            let mut dm = [i16::MIN; 16];
            for k in 0..nv { o[k] = add16(&m0[k], &tmd[k]); dm = max16(&dm, &o[k]); }
            if top16(&dm) > floor {
                ext[1..].copy_from_slice(&dc[1..]);
                let mut v = i32::from(i16::MIN);
                for (d, &t) in dc[1..].iter_mut().zip(&t[DD]) { v = (v + i32::from(t)).max(i32::from(*d)); *d = v as i16; }
                let (a, b) = (at(ext, nv), at(dc, nv));
                for k in 0..nv { back[k] = or16(&back[k], &and16(&gt16(&b[k], &a[k]), &[32; 16])); }
            }
        }
        {
            let (mo, io, d) = (at(&m, nv), at(&i, nv), at(dc, nv));
            let (tmm, tim, tdm) = (at(&t[MM], nv), at(&t[IM], nv), at(&t[DM], nv));
            let o = out(&mut pp[slot..], nv);
            for k in 0..nv {
                let (a, b, x) = (add16(&mo[k], &tmm[k]), add16(&io[k], &tim[k]), add16(&d[k], &tdm[k]));
                let v = max16(&max16(&a, &b), &x);
                back[k] = or16(&back[k], &pick(&eq16(&v, &a), &[0; 16], &pick(&eq16(&v, &b), &[4; 16], &[8; 16])));
                o[k] = v;
            }
        }
        mm[slot..][..st].copy_from_slice(&m);
        ii[slot..][..st].copy_from_slice(&i);
        let mx = top16(&row);
        if mx > best.0 { best = (mx, r, m.iter().position(|&v| v == mx).unwrap_or(0)); }
    }
    let (score, mut r, mut k) = best;
    if k == 0 { return None; }
    let (e, he) = (r, k);
    let (mut path, mut odd, mut extra, mut frame) = (vec![], vec![], Vec::<(usize, usize)>::new(), [0; 3]);
    let bits = |r: usize, k: usize| w.back[r * n + k - 1];
    let mut state = 0;
    loop {
        match state {
            0 => {
                let from = bits(r, k) & 3;
                if from < 2 { path.push((k, codon(cod, r - 3))); frame[r % 3] += 1; }
                if from >= 2 || codon(cod, r - 3) == STOP { odd.push((path.len(), r - 3)); }
                r -= [3, 3, 2, 4][from as usize];
                if from == 0 { break; }
                k -= 1;
                state = bits(r, k) >> 2 & 3;
            }
            1 => {
                state = bits(r, k) >> 4 & 1;
                r -= 3;
                if codon(cod, r) == STOP { odd.push((path.len(), r)); }
                match extra.last_mut() { Some(x) if x.0 == r => x.0 = r - 3, _ => extra.push((r - 3, r)) }
            }
            _ => { state = if bits(r, k) & 32 != 0 { 2 } else { 0 }; k -= 1; }
        }
    }
    path.reverse();
    for x in &mut odd { x.0 = path.len() - x.0; }
    Some((score as f32 / VIT_SCALE, Ali { s: r, e, hs: k, he, path, odd, extra, frame }))
}

/// Forward score (nats) of the same model over a window.
fn shift_forward(p: &Profile, cod: &[u8], w: &mut Work) -> f64 {
    let n = p.m + 1;
    let ring = 5 * n;
    for v in &mut w.f { v.clear(); v.resize(ring, 0.0); }
    let [mm, ii, pp, lin] = &mut w.f;
    // linear-space tables for this profile
    lin.clear();
    for t in &p.tr { lin.extend(t.iter().map(|&x| (x as f64).exp())); }
    lin.extend(p.entry.iter().map(|&x| (x as f64).exp()));
    let t = |j: usize| &lin[j * n..][..n];
    let mut em = vec![0f64; NAA * n];
    let mut known = [false; NAA];
    let shift = (SHIFT_COST as f64).exp();
    let (mut total, mut scale) = (0f64, 0f64);
    let (mut mrow, mut irow, mut drow, mut prow) = (vec![0f64; n], vec![0f64; n], vec![0f64; n], vec![0f64; n]);
    for r in 3..cod.len() + 3 {
        let c = codon(cod, r - 3) as usize;
        let slot = |x: usize| (x % 5) * n;
        if c == OFF as usize {
            for v in [&mut *mm, &mut *ii, &mut *pp] { v[slot(r)..][..n].fill(0.0); }
            continue;
        }
        if !known[c] {
            known[c] = true;
            for k in 1..n { em[c * n + k] = (p.mat[c * n + k] as f64).exp(); }
        }
        let e = &em[c * n..][..n];
        let (p3, p2, p4) = (&pp[slot(r - 3)..][..n], &pp[slot(r - 2)..][..n], &pp[slot(r + 1)..][..n]);
        let en = t(7);
        let bg = (-scale).exp();
        for k in 1..n { mrow[k] = e[k] * (p3[k - 1] + en[k] * bg) + shift * (p2[k - 1] + p4[k - 1]); }
        let (m3, i3) = (&mm[slot(r - 3)..][..n], &ii[slot(r - 3)..][..n]);
        let pen = if c == STOP as usize { (STOP_COST as f64).exp() } else { 1.0 };
        let (a, b) = (t(MI), t(II));
        for k in 0..n { irow[k] = (m3[k] * a[k] + i3[k] * b[k]) * pen; }
        let (a, b) = (t(MD), t(DD));
        for k in 2..n { drow[k] = mrow[k - 1] * a[k - 1] + drow[k - 1] * b[k - 1]; }
        let (a, b, d) = (t(MM), t(IM), t(DM));
        for k in 0..n { prow[k] = mrow[k] * a[k] + irow[k] * b[k] + drow[k] * d[k]; }
        total += mrow.iter().sum::<f64>() + drow.iter().sum::<f64>();
        mm[slot(r)..][..n].copy_from_slice(&mrow);
        ii[slot(r)..][..n].copy_from_slice(&irow);
        pp[slot(r)..][..n].copy_from_slice(&prow);
        if total > 1e200 {
            for v in [&mut *mm, &mut *ii, &mut *pp] { for x in v.iter_mut() { *x *= 1e-200; } }
            total *= 1e-200;
            scale += 1e200f64.ln();
        }
    }
    total.max(1e-300).ln() + scale
}

/// A domain with its place on the profile, in strand coordinates of the searched sequence.
struct Hit { prof: u32, rev: bool, s: usize, e: usize, hs: usize, he: usize, bits: f32, lnp: f64 }

/// A stretch of one reading frame (in nucleotides of the strand) that passed the filters.
struct Seed { score: i16, prof: u32, s: usize, e: usize }

/// Set of profiles ready for searching.
pub struct Db {
    prof: Vec<Profile>,
    /// roles that have profiles waiting for a scout
    led: BTreeSet<String>,
}

/// Strand of a sequence, translated.
struct Strand { cod: Vec<u8>, frames: [Vec<u8>; 3] }

fn translate(s: impl Iterator<Item = u8>) -> Strand {
    let s: Vec<u8> = s.collect();
    let cod: Vec<u8> = s.windows(3).map(|w| {
        if w.iter().all(|&c| c < 4) { CODON[(w[0] as usize) << 4 | (w[1] as usize) << 2 | w[2] as usize] }
        else if w.iter().filter(|&&c| c >= 4).count() == 1 { ANY } else { OFF }
    }).collect();
    let frames = std::array::from_fn(|f| cod.iter().skip(f).step_by(3).copied().collect());
    Strand { cod, frames }
}

impl Db {
    /// The profiles shipped with the program (see assets/PROFILES.md for sources and licences).
    pub fn bundled() -> Db {
        let gz: &[u8] = include_bytes!("../assets/profiles.hmm.gz");
        let mut t = String::new();
        flate2::read::MultiGzDecoder::new(gz).read_to_string(&mut t).expect("bundled profiles are intact");
        Db::parse(&t, include_str!("../assets/profiles.tsv")).expect("bundled profiles are valid")
    }

    /// Read HMMER3 ASCII profiles (optionally gzipped). Class and role come from `<path>.tsv`
    /// (name, class, role, and optionally "member" for
    /// profiles to try only near hits of others with the same role) when present, otherwise from REXdb, TEsorter or GyDB style names.
    pub fn load(path: &str) -> Result<Db, String> {
        let raw = std::fs::read(path).map_err(|e| format!("cannot open {path}: {e}"))?;
        let mut t = String::new();
        if raw.starts_with(&[0x1f, 0x8b]) { flate2::read::MultiGzDecoder::new(&raw[..]).read_to_string(&mut t).map_err(|e| format!("{path}: {e}"))?; }
        else { t = String::from_utf8_lossy(&raw).into_owned(); }
        Db::parse(&t, &std::fs::read_to_string(format!("{path}.tsv")).unwrap_or_default()).map_err(|e| format!("{path}: {e}"))
    }

    /// Like `load`, but every profile must be described in `<path>.tsv`: guessed classes will do for
    /// additions, not for a whole set, whose host genes would pass for transposons. A file cut short is
    /// refused, too: fewer profiles would go unnoticed.
    pub fn load_described(path: &str) -> Result<Db, String> {
        let tsv = std::fs::read_to_string(format!("{path}.tsv")).map_err(|e| format!("cannot open {path}.tsv: {e}"))?;
        let known: std::collections::HashSet<&str> = tsv.lines().filter(|l| !l.starts_with('#') && l.split('\t').count() > 2).filter_map(|l| l.split('\t').next()).collect();
        let d = Db::load(path)?;
        match d.prof.iter().find(|p| !known.contains(p.name.as_str())) { Some(p) => Err(format!("{path}.tsv does not describe profile {}", p.name)), None if d.len() != known.len() => Err(format!("{path} holds {} of the {} profiles that {path}.tsv describes", d.len(), known.len())), None => Ok(d) }
    }

    fn parse(text: &str, tsv: &str) -> Result<Db, String> {
        let side: HashMap<&str, (&str, &str, bool)> = tsv.lines().filter(|l| !l.starts_with('#')).filter_map(|l| {
            let mut f = l.split('\t');
            Some((f.next()?, (f.next()?, f.next()?, f.next() != Some("member"))))
        }).collect();
        let mut recs = vec![];
        let mut at = 0;
        while let Some(i) = text[at..].find("\n//") {
            let r = &text[at..at + i + 1];
            if let Some(h) = r.find("HMMER3/") { recs.push(&r[h..]); }
            at += i + 3;
        }
        if recs.is_empty() { return Err("no HMMER3 profiles found".into()); }
        let prof = recs.par_iter().map(|r| {
            let mut p = Profile::parse(r)?;
            (p.class, p.role, p.scout) = match side.get(p.name.as_str()) {
                Some(&(c, r, scout)) => (c.into(), r.into(), scout),
                None => { let (c, r) = name_class(&p.name); (c, r, true) }
            };
            Ok(p)
        }).collect::<Result<Vec<_>, String>>()?;
        let led = prof.iter().filter(|p: &&Profile| !p.scout).map(|p| p.role.clone()).collect();
        Ok(Db { prof, led })
    }

    /// Add the profiles of another database.
    pub fn extend(&mut self, o: Db) { self.prof.extend(o.prof); self.led.extend(o.led); }
    /// Number of profiles.
    pub fn len(&self) -> usize { self.prof.len() }
    pub fn is_empty(&self) -> bool { self.prof.is_empty() }

    /// Number of search targets (`z`) that `nt` bases of DNA amount to: six frames in units of 400 residues.
    pub fn targets(nt: u64) -> f64 { (nt as f64 * 2.0 / L as f64).max(1.0) }

    /// Domains in one sequence (0..3 = ACGT), sorted by position. An E-value is the number of equally
    /// good matches expected per profile in `z` targets; use `Db::targets(total bases searched)`.
    /// Overlapping matches of different classes are all reported when comparable, for `classify` to
    /// weigh; `best` reduces them to one per place.
    pub fn search(&self, dna: &[u8], max_evalue: f64, z: f64) -> Vec<Domain> { self.find(dna, max_evalue, z, true) }

    /// Like `search`, but with every match of every profile, however redundant.
    pub fn search_raw(&self, dna: &[u8], max_evalue: f64, z: f64) -> Vec<Domain> { self.find(dna, max_evalue, z, false) }

    fn find(&self, dna: &[u8], max_evalue: f64, z: f64, prune: bool) -> Vec<Domain> {
        let mut w = Work::default();
        let mut h = self.region(dna.iter().copied(), dna.iter().rev().map(|&c| comp(c)), dna.len(), max_evalue / z.max(1e-300), prune, &mut w);
        h.retain(|h| self.telling(h));
        if prune { self.prune(h) } else { h }.into_iter().map(|h| self.domain(h, 0, z)).collect()
    }

    /// Domains of a whole genome in global coordinates. Masked bases are not searched.
    pub fn search_genome(&self, g: &Genome, mask: Option<&Mask>, max_evalue: f64) -> Vec<Domain> {
        const TILE: u32 = 1 << 18;
        const PAD: u32 = 6000;
        let free: u64 = g.acgt().saturating_sub(mask.map_or(0, |m| m.count()));
        let z = Db::targets(free);
        let mut tiles = vec![];
        for (&o, &l) in g.offs.iter().zip(&g.lens) {
            let mut s = o;
            while s < o + l {
                // a short remainder joins the last tile
                let e = if o + l - s < TILE + TILE / 2 { o + l } else { s + TILE };
                tiles.push((Iv::new(s, e), Iv::new(s.saturating_sub(PAD).max(o), (e as u64 + PAD as u64).min((o + l) as u64) as u32)));
                s = e;
            }
        }
        let base = |p: u32| if mask.is_some_and(|m| m.get(p as usize)) { N } else { g.codes[p as usize] };
        let v: Vec<Vec<Domain>> = tiles.par_iter().map_init(Work::default, |w, &(core, t)| {
            // gaps of an assembly take as long as sequence would
            if (t.s..t.e).all(|p| base(p) > 3) { return vec![]; }
            let mut h = self.region((t.s..t.e).map(base), (t.s..t.e).rev().map(|p| comp(base(p))), t.len() as usize, max_evalue / z, true, w);
            h.retain(|h| self.telling(h));
            self.prune(h).into_iter().map(|h| self.domain(h, t.s, z))
                .filter(|d| { let c = d.s + (d.e - d.s) / 2; core.s <= c && c < core.e }).collect()
        }).collect();
        let mut v: Vec<Domain> = v.into_iter().flatten().collect();
        v.sort_by(|a, b| (a.s, a.e, &a.name).cmp(&(b.s, b.e, &b.name)));
        v
    }

    /// Whether a match says what its profile stands for. Transposases of Ginger begin with the zinc-binding
    /// part of integrases, up to a fifth of the profile, which host genes (NOL4, ZBTB11) have as well.
    fn telling(&self, h: &Hit) -> bool {
        let p = &self.prof[h.prof as usize];
        p.class != "DNA/Ginger" || (h.he + 1 - h.hs) as f32 >= 0.25 * p.m as f32
    }

    fn domain(&self, h: Hit, off: u32, z: f64) -> Domain {
        let p = &self.prof[h.prof as usize];
        Domain {
            name: p.name.clone(), class: p.class.clone(), role: p.role.clone(), s: off + h.s as u32, e: off + h.e as u32,
            rev: h.rev, bits: h.bits, evalue: (h.lnp.exp() * z).max(1e-300), cover: (h.he + 1 - h.hs) as f32 / p.m as f32,
        }
    }

    /// Alignments of a domain found in `dna`, more than one where a long intron divides it. Positions count
    /// from the start of the domain on its strand.
    fn aligned(&self, dna: &[u8], d: &Domain) -> Option<(&Profile, Vec<u8>, Vec<Ali>)> {
        let p = self.prof.iter().find(|p| p.name == d.name)?;
        let x = &dna[d.s as usize..d.e as usize];
        let cod = if d.rev { translate(x.iter().rev().map(|&c| comp(c))) } else { translate(x.iter().copied()) }.cod;
        let (mut v, mut todo): (Vec<Ali>, _) = (vec![], vec![(0, cod.len())]);
        while let Some((s, e)) = todo.pop() {
            if e < s + 30 { continue; }
            let Some((score, mut a)) = shift_viterbi(p, &cod[s..e], &mut Work::default()) else { continue };
            if !v.is_empty() && self.tail(p, score as f64, a.e - a.s, 0.0).1 > 1e-3f64.ln() { continue; }
            a.s += s;
            a.e += s;
            for x in &mut a.odd { x.1 += s; }
            for x in &mut a.extra { *x = (x.0 + s, x.1 + s); }
            a.frame.rotate_right(s % 3);
            todo.extend([(s, a.s.saturating_sub(2)), (a.e, e)]);
            v.push(a);
        }
        v.sort_by_key(|a| a.s);
        Some((p, cod, v))
    }

    /// The parts of a domain found in `dna` that encode it, without introns.
    pub fn coding(&self, dna: &[u8], d: &Domain) -> Vec<Iv> {
        let mut v = vec![];
        for a in self.aligned(dna, d).map_or(vec![], |x| x.2) {
            let mut s = a.s;
            for &(b, e) in a.extra.iter().rev().filter(|e| e.1 - e.0 >= INTRON / 3) { v.push((s, b)); s = e; }
            v.push((s, a.e));
        }
        v.into_iter().map(|(s, e)| if d.rev { Iv::new(d.e - e as u32, d.e - s as u32) } else { Iv::new(d.s + s as u32, d.s + e as u32) }).collect()
    }

    /// Where the reading frames of domains found in `dna` are broken by stop codons or shifts, and how many
    /// residues they have. An intron without a counterpart in a profile makes breaks as well, so only those
    /// count that lie between well matched residues, not beside unmatched bases, and further apart than a
    /// short intron is long; and none where the frame with most of the residues is open throughout.
    pub fn breaks(&self, dna: &[u8], domains: &[Domain]) -> (Vec<u32>, u32) {
        let (mut v, mut n) = (vec![], 0);
        for d in domains {
            let Some((p, cod, alis)) = self.aligned(dna, d) else { continue };
            for a in alis {
                n += a.path.len() as u32;
                let main = (0..3).max_by_key(|&f| a.frame[f]).unwrap();
                let read: Vec<u8> = (a.s..a.e - 2).filter(|i| i % 3 == main).map(|i| cod[i]).collect();
                let open = read.split(|&c| c == STOP).map(|r| r.len()).max().unwrap_or(0);
                if open * 30 >= (a.e - a.s) * 9 { continue; }
                let good = |v: &[(usize, u8)]| v.len() == BESIDE && v.iter().filter(|x| x.1 != STOP).map(|&(k, c)| p.mat[c as usize * (p.m + 1) + k]).sum::<f32>() > GOOD;
                v.extend(a.odd.iter().filter(|(i, at)| !a.extra.iter().any(|e| e.1 - e.0 >= INTRON / 3 && at + INTRON / 2 >= e.0 && *at <= e.1 + INTRON / 2)
                    && good(&a.path[i.saturating_sub(BESIDE)..*i]) && good(&a.path[*i..(i + BESIDE).min(a.path.len())])).map(|x| if d.rev { d.e - x.1 as u32 } else { d.s + x.1 as u32 }));
            }
        }
        v.sort_unstable();
        v.dedup_by(|b, a| *b - *a <= INTRON as u32);
        (v, n)
    }

    /// Search both strands of one stretch; hits are in forward coordinates of it. With `lean`, places
    /// already explained by a better match of the same class, or by a far better one, are not aligned.
    fn region(&self, fwd: impl Iterator<Item = u8>, rev: impl Iterator<Item = u8>, len: usize, pmax: f64, lean: bool, w: &mut Work) -> Vec<Hit> {
        if len < 30 || !(pmax > 0.0) { return vec![]; }
        // looser filters only pay when weaker matches may be reported
        let (f1, f2) = (pmax.powf(0.25).clamp(1e-3, 0.01), pmax.sqrt().clamp(1e-5, 1e-3));
        // a scout need not pass itself to call in its relatives
        let f3 = (f2 * 10.0).min(1e-3);
        let mut hits: Vec<Hit> = vec![];
        for (st, rev) in [(translate(fwd), false), (translate(rev), true)] {
            let (mut bl, mut seeds) = (vec![], vec![]);
            // places where scouts saw something, per role: (role, frame, first residue, end)
            let mut seen: Vec<(&str, usize, usize, usize)> = vec![];
            for (pi, p) in self.prof.iter().enumerate().filter(|x| x.1.scout) {
                let (t1, t2, t3) = (p.ssv_threshold(f1), p.vit_threshold(f2), p.vit_threshold(f3));
                let reach = p.m.min(REACH) + 20;
                for (f, x) in st.frames.iter().enumerate() {
                    bl.clear();
                    ssv(p, x, t1, w, &mut bl);
                    let mut i = 0;
                    while i < bl.len() {
                        let mut j = i;
                        while j + 1 < bl.len() && bl[j + 1] - bl[j] <= 1 { j += 1; }
                        let (s, e) = (bl[i] * BLOCK, ((bl[j] + 1) * BLOCK).min(x.len()));
                        let v = viterbi16(p, &x[s.saturating_sub(reach)..(e + reach).min(x.len())], w);
                        if v >= t3 && self.led.contains(&p.role) { seen.push((&p.role, f, s, e)); }
                        if v >= t2 { seeds.push(Seed { score: v, prof: pi as u32, s: s * 3 + f, e: e * 3 + f }); }
                        i = j + 1;
                    }
                }
            }
            seen.sort_unstable();
            seen.dedup_by(|b, a| {
                let same = a.0 == b.0 && a.1 == b.1 && b.2 <= a.3;
                if same { a.3 = a.3.max(b.3); }
                same
            });
            for (pi, p) in self.prof.iter().enumerate().filter(|x| !x.1.scout) {
                let (t2, reach) = (p.vit_threshold(f2), p.m.min(REACH) + 20);
                for &(_, f, s, e) in seen.iter().filter(|x| x.0 == p.role) {
                    let x = &st.frames[f];
                    let v = viterbi16(p, &x[s.saturating_sub(reach)..(e + reach).min(x.len())], w);
                    if v >= t2 { seeds.push(Seed { score: v, prof: pi as u32, s: s * 3 + f, e: e * 3 + f }); }
                }
            }
            seeds.sort_unstable_by_key(|x| (std::cmp::Reverse(x.score), x.prof, x.s));
            let mut done: HashMap<usize, Vec<usize>> = HashMap::new();
            let note = |done: &mut HashMap<usize, Vec<usize>>, i: usize, h: &Hit| {
                let (s, e) = if rev { (len - h.e, len - h.s) } else { (h.s, h.e) };
                for b in s >> 10..=e >> 10 { done.entry(b).or_default().push(i); }
            };
            let first = hits.len();
            // Seeds that a hit already explains are set aside. That hit may itself be dropped for a better
            // one which does not reach the seed, so they are looked at again with the hits that last.
            let mut todo: Vec<&Seed> = seeds.iter().collect();
            let mut lasting = vec![];
            for _ in 0..4 {
                let (mut wait, before) = (vec![], hits.len());
                for q in todo {
                    let p = &self.prof[q.prof as usize];
                    let near = || done.get(&(q.s >> 10)).into_iter().chain(done.get(&(q.e >> 10))).flatten().filter(|&&i| {
                        let h = &hits[i];
                        let (s, e) = if rev { (len - h.e, len - h.s) } else { (h.s, h.e) };
                        e.min(q.e).saturating_sub(s.max(q.s)) * 2 > (q.e - q.s).min(e - s)
                    });
                    if near().any(|&i| hits[i].prof == q.prof) { continue; }
                    if lean && near().filter(|&&i| lasting.get(i - first) != Some(&false)).any(|&i| {
                        // filter scores are in 1/40 bit and exceed the final ones by up to 25 bits
                        let h = &hits[i];
                        let least = if self.prof[h.prof as usize].class == p.class { h.bits + 25.0 } else { 0.4 * h.bits };
                        (q.score as f32) < 40.0 * least
                    }) { wait.push(q); continue; }
                    let reach = 3 * (p.m.min(REACH) + 20);
                    let from = hits.len();
                    self.align(q.prof, &st, (q.s, q.e), q.s.saturating_sub(reach), (q.e + reach).min(st.cod.len()), rev, len, pmax, w, &mut hits);
                    for i in from..hits.len() { note(&mut done, i, &hits[i]); }
                }
                if hits.len() == before { break; }
                // neighbouring seeds of one profile may have led to the same alignment
                let mut new = hits.split_off(first);
                new.sort_by(|a, b| (a.prof, a.s).cmp(&(b.prof, b.s)).then(b.bits.total_cmp(&a.bits)));
                for h in new {
                    match hits[first..].last_mut() {
                        Some(l) if l.prof == h.prof && h.s < l.e && (l.e.min(h.e) - h.s) * 2 > (h.e - h.s).min(l.e - l.s) => if h.bits > l.bits { *l = h; },
                        _ => hits.push(h),
                    }
                }
                if wait.is_empty() { break; }
                done.clear();
                for (i, h) in hits.iter().enumerate().skip(first) { note(&mut done, i, h); }
                lasting = self.lasting(&hits[first..]);
                todo = wait;
            }
        }
        self.join(hits)
    }

    /// Report the significant domains of one window, best first, each found after hiding the last.
    #[allow(clippy::too_many_arguments)]
    fn align(&self, pi: u32, st: &Strand, seed: (usize, usize), a: usize, b: usize, rev: bool, len: usize, pmax: f64, w: &mut Work, hits: &mut Vec<Hit>) {
        let p = &self.prof[pi as usize];
        // (start, end) of codon starts still to be searched
        let mut todo = vec![(a, b, true)];
        while let Some((mut a, mut b, open)) = todo.pop() {
            if b < a + 30 { continue; }
            let Some((score, mut al)) = shift_viterbi(p, &st.cod[a..b], w) else { continue };
            // Viterbi within 2 bits of anything Forward could rescue; saves the second pass on noise
            if self.tail(p, score as f64 + 4.0, al.e - al.s, 0.0).1 > pmax.ln() { continue; }
            // the profile runs on past the window: widen it
            let more = 3 * p.m.min(400);
            for _ in 0..4 {
                let (l, r) = (open && al.s < 30 && al.hs > 5 && a > 0, open && al.e + 30 > b - a && al.he + 5 < p.m && b < st.cod.len());
                if !l && !r { break; }
                if l { a = a.saturating_sub(more); }
                if r { b = (b + more).min(st.cod.len()); }
                match shift_viterbi(p, &st.cod[a..b], w) { Some((_, x)) => al = x, None => break }
            }
            let (fa, fb) = (al.s.saturating_sub(45), (al.e + 45).min(b - a));
            let env = &st.cod[a + fa..a + fb.max(fa + 1)];
            let f = shift_forward(p, env, w);
            // null2 from the trace: the average emission of the states used
            let mut nu = [0f32; 20];
            for x in 0..20 {
                let o = &p.mat[x * (p.m + 1)..];
                nu[x] = (al.path.iter().map(|&(k, _)| o[k].exp()).sum::<f32>() / al.path.len().max(1) as f32).max(1e-6).ln();
            }
            let corr: f32 = al.path.iter().filter(|q| q.1 < 20).map(|q| nu[q.1 as usize]).sum();
            let (bits, lnp) = self.tail(p, f, al.e - al.s, corr as f64);
            if lnp > pmax.ln() { continue; }
            let (s, e) = (a + al.s, a + al.e);
            let (fs, fe) = if rev { (len - e, len - s) } else { (s, e) };
            hits.push(Hit { prof: pi, rev, s: fs, e: fe, hs: al.hs, he: al.he, bits, lnp });
            // a second copy of the domain is worth looking for where the filter saw something
            if s > seed.0.max(a) + 90 { todo.push((a, s - 2, false)); }
            if e + 90 < seed.1.min(b) { todo.push((e, b, false)); }
        }
    }

    /// Bits and ln P of a raw score (nats) for an alignment of `nt` bases with ln null2 odds `corr`.
    fn tail(&self, p: &Profile, raw: f64, nt: usize, corr: f64) -> (f32, f64) {
        let l = L as f64;
        let bias = (corr - 256f64.ln()).exp().ln_1p();
        let bias = if bias.is_finite() { bias } else { corr - 256f64.ln() };
        let len = 2.0 * (2.0 / (l + 2.0)).ln() + (l - nt as f64 / 3.0).max(0.0) * (l / (l + 3.0)).ln();
        let bits = (raw + len - null_len() as f64 - bias) / std::f64::consts::LN_2;
        (bits as f32, (-(p.fwd.1 as f64) * (bits - p.fwd.0 as f64)).min(0.0))
    }

    /// Join pieces of one domain split by an insertion: same profile and strand, in order on both.
    fn join(&self, mut v: Vec<Hit>) -> Vec<Hit> {
        v.sort_by_key(|h| (h.prof, h.rev, h.s, h.e));
        let mut o: Vec<Hit> = Vec::with_capacity(v.len());
        for h in v {
            if let Some(l) = o.last_mut() {
                let (x, y) = if h.rev { (&h, &*l) } else { (&*l, &h) };
                if l.prof == h.prof && l.rev == h.rev && h.s < l.e + 600 && y.hs + 10 > x.he && y.hs < x.he + 60 {
                    let (hs, he) = (x.hs, y.he);
                    *l = Hit { prof: l.prof, rev: l.rev, s: l.s, e: l.e.max(h.e), hs, he, bits: l.bits + h.bits, lnp: l.lnp + h.lnp };
                    continue;
                }
            }
            o.push(h);
        }
        o
    }

    /// Of overlapping hits keep the best of each class, and drop those far weaker than the best.
    fn prune(&self, v: Vec<Hit>) -> Vec<Hit> {
        let k = self.lasting(&v);
        let mut keep: Vec<Hit> = v.into_iter().zip(k).filter(|x| x.1).map(|x| x.0).collect();
        keep.sort_by_key(|h| (h.s, h.e, h.prof));
        keep
    }

    /// Which hits `prune` keeps.
    fn lasting(&self, v: &[Hit]) -> Vec<bool> {
        let mut order: Vec<usize> = (0..v.len()).collect();
        order.sort_by(|&a, &b| { let (a, b) = (&v[a], &v[b]); b.bits.total_cmp(&a.bits).then((a.prof, a.s, a.rev).cmp(&(b.prof, b.s, b.rev))) });
        let mut keep = vec![false; v.len()];
        // kept hits by 1-kb bin, so that long stretches stay linear
        let mut bins: HashMap<usize, Vec<usize>> = HashMap::new();
        'h: for x in order {
            let h = &v[x];
            for b in h.s >> 10..=h.e >> 10 {
                for &i in bins.get(&b).map_or(&[][..], |x| x) {
                    let k = &v[i];
                    let ov = h.e.min(k.e).saturating_sub(h.s.max(k.s));
                    if ov * 2 < (h.e - h.s).min(k.e - k.s) { continue; }
                    let same = self.prof[h.prof as usize].class == self.prof[k.prof as usize].class;
                    if (same && h.rev == k.rev) || h.bits < k.bits * if h.rev == k.rev { 0.5 } else { 0.8 } { continue 'h; }
                }
            }
            for b in h.s >> 10..=h.e >> 10 { bins.entry(b).or_default().push(x); }
            keep[x] = true;
        }
        keep
    }
}

/// Class and role from the names used by REXdb/TEsorter ("Class_I/LTR/Ty1_copia/Ale:Ty1-RT") and GyDB ("RT_athila").
fn name_class(name: &str) -> (Class, String) {
    const REX: [(&str, &str); 29] = [
        ("ty1_copia", "LTR/Copia"), ("ty3_gypsy", "LTR/Gypsy"), ("bel-pao", "LTR/Pao"), ("pararetro", "Pararetrovirus"), ("retrovirus", "LTR/ERV"), ("dirs", "LTR/DIRS"),
        ("penelope", "PLE"), ("line", "LINE"), ("cacta", "DNA/CMC-EnSpm"), ("tir/cmc", "DNA/CMC-EnSpm"), ("tir/hat", "DNA/hAT"), ("mudr", "DNA/MULE-MuDR"), ("mule", "DNA/MULE-MuDR"),
        ("harbinger", "DNA/PIF-Harbinger"), ("mariner", "DNA/TcMar"), ("piggybac", "DNA/PiggyBac"), ("helitron", "RC/Helitron"), ("maverick", "DNA/Maverick"), ("crypton", "DNA/Crypton"),
        ("sola1", "DNA/Sola-1"), ("sola2", "DNA/Sola-2"), ("sola3", "DNA/Sola-3"), ("academ", "DNA/Academ"), ("ginger", "DNA/Ginger"), ("kolobok", "DNA/Kolobok"), ("merlin", "DNA/Merlin"),
        ("transib", "DNA/CMC-Transib"), ("zator", "DNA/Zator"), ("tir/p", "DNA/P"),
    ];
    const GYDB: [(&str, &[&str]); 5] = [
        ("LTR/Copia", &["1731", "copia", "ty1/copia", "sire", "oryco", "retrofit", "tork", "pcretro", "osser", "pseudovirus", "hydra", "galea", "codi"]),
        ("LTR/Gypsy", &["17_6", "412_mdg1", "412-mdg1", "athila", "tat", "crm", "del", "galadriel", "reina", "csrn1", "gmr1", "gypsy", "maggy", "micropia_mdg3", "osvaldo", "pyggy", "pyret", "tf", "cer2-3", "cer2_3", "errantiviridae"]),
        ("LTR/Pao", &["bel", "pao", "sinbad", "suzu", "tas"]),
        ("Pararetrovirus", &["badnavirus", "caulimovirus", "caulimoviruses", "caulimoviridae", "cavemovirus", "soymovirus"]),
        ("LTR/ERV", &["retroviridae", "lentiviridae"]),
    ];
    let l = name.to_ascii_lowercase();
    if let Some((path, r)) = l.rsplit_once(':') {
        let class = REX.iter().find(|x| path.contains(x.0)).map_or("Unknown", |x| x.1);
        let role = match r.rsplit('-').next().unwrap_or(r) { "endo" => "EN".into(), "hel1" | "hel2" => "HEL".into(), "tpase" => "TPase".into(), x => x.to_ascii_uppercase() };
        return (class.into(), role);
    }
    let (r, el) = l.split_once('_').unwrap_or(("", &l));
    let class = GYDB.iter().find(|x| x.1.iter().any(|&t| el == t || el.ends_with(t) && t.ends_with("dae") || el.starts_with(t) && matches!(t, "codi" | "caulimoviridae")));
    let role = match r { "ap" => "PROT".into(), "rnaseh" => "RH".into(), "mov" => "MP".into(), "chr" => "CHD".into(), _ => r.to_ascii_uppercase() };
    (class.map_or("Unknown", |x| x.0).into(), role)
}

/// Reduce overlapping domains to the best one per place, ignoring strand.
pub fn best(domains: &[Domain]) -> Vec<Domain> {
    let mut v: Vec<&Domain> = domains.iter().collect();
    v.sort_by(|a, b| b.bits.total_cmp(&a.bits).then((a.s, a.e, &a.name).cmp(&(b.s, b.e, &b.name))));
    let mut keep: Vec<&Domain> = vec![];
    let mut bins: HashMap<u32, Vec<usize>> = HashMap::new();
    'd: for d in v {
        for b in d.s >> 10..=d.e >> 10 {
            for &i in bins.get(&b).map_or(&[][..], |x| x) {
                let k = keep[i];
                if d.e.min(k.e).saturating_sub(d.s.max(k.s)) * 2 >= (d.e - d.s).min(k.e - k.s) { continue 'd; }
            }
        }
        for b in d.s >> 10..=d.e >> 10 { bins.entry(b).or_default().push(keep.len()); }
        keep.push(d);
    }
    keep.sort_by_key(|d| (d.s, d.e));
    keep.into_iter().cloned().collect()
}

/// A stretch of the genome whose neighbouring domains make one coding element or gene.
#[derive(Clone, Debug)]
pub struct Locus {
    /// from the first to the last domain; the element itself extends further on both sides
    pub iv: Iv,
    pub rev: bool,
    pub class: Class,
    pub confidence: f32,
    /// matches that led to the call, one per place
    pub domains: Vec<Domain>,
}

/// Chain the domains found by `search_genome` into candidate elements and host genes. Neighbours join
/// when they are on one strand of one sequence, at most `gap` apart, and speak for the same order
/// (LTR, LINE, DNA, ..., host); undecided domains join either.
pub fn loci(g: &Genome, domains: &[Domain], gap: u32) -> Vec<Locus> {
    let one = best(domains);
    let kind = |d: &Domain| match d.class.as_str() { "Ambiguous" | "Unknown" | "Retroelement" => None, c => Some(parent(c).to_string()) };
    let mut groups: Vec<(Vec<Domain>, Option<String>)> = vec![];
    for d in one {
        let k = kind(&d);
        match groups.last_mut() {
            Some((v, o)) if v[v.len() - 1].rev == d.rev && d.s <= v.iter().map(|x| x.e).max().unwrap_or(0).saturating_add(gap)
                && g.seq_of(v[0].s) == g.seq_of(d.s) && (o.is_none() || k.is_none() || *o == k) => { if o.is_none() { *o = k; } v.push(d); }
            _ => groups.push((vec![d], k)),
        }
    }
    groups.into_iter().filter_map(|(v, _)| {
        let iv = Iv::new(v[0].s, v.iter().map(|d| d.e).max()?);
        // weigh all alternatives reported for these places
        let from = domains.partition_point(|d| d.s.saturating_add(10_000) < iv.s);
        let all: Vec<Domain> = domains[from..].iter().take_while(|d| d.s < iv.e).filter(|d| d.rev == v[0].rev && d.e > iv.s).cloned().collect();
        let (class, confidence, _) = classify(&all, iv.len() as usize)?;
        Some(Locus { iv, rev: v[0].rev, class, confidence, domains: v })
    }).collect()
}

/// Order a class belongs to; classes of one order may be merged to it when they cannot be told apart.
fn parent(c: &str) -> &str { if c == "Pararetrovirus" { "Pararetrovirus" } else { c.split('/').next().unwrap_or(c) } }

/// Whether class `c` is `general` or one of its members: "LINE/L1" is in "LINE", but "DNA/PIF-Harbinger" is not in
/// "DNA/P". The profiles of LINE/I come from that group alone, so "LINE/I-Jockey" is not in it.
fn within(c: &str, general: &str) -> bool {
    c.strip_prefix(general).is_some_and(|r| r.is_empty() || r.starts_with('/') || r.starts_with('-') && general != "LINE/I" || general == "LTR/ERV")
}

/// Bits of domains on one strand that lie side by side, as when one class explains a stretch by integrase and
/// envelope and another by a single long profile. Of overlapping ones the best counts.
fn together<'a>(v: impl Iterator<Item = &'a Domain>) -> f32 {
    let mut v: Vec<&Domain> = v.collect();
    v.sort_by(|a, b| b.bits.total_cmp(&a.bits).then((a.s, &a.name).cmp(&(b.s, &b.name))));
    let mut keep: Vec<&Domain> = vec![];
    for d in v {
        if keep.iter().all(|k| k.rev == d.rev && k.e.min(d.e).saturating_sub(k.s.max(d.s)) * 5 < (k.e - k.s).min(d.e - d.s)) { keep.push(d); }
    }
    keep.iter().map(|d| d.bits).sum()
}

/// Whether a domain belongs to an enzyme of the element, or to the capsid or movement protein of LTR
/// elements and viruses. Other
/// proteins resemble each other, and are exchanged, across the superfamilies of an order, and are less
/// well conserved, so that weak matches to them also occur in host genes.
pub fn core(d: &Domain) -> bool {
    ["RT", "RH", "INT", "EN", "PROT", "TPase", "HEL", "REP", "YR", "CP", "MP"].contains(&d.role.split('-').next().unwrap_or("")) || d.role == "GAG" && d.class.starts_with("LTR")
}

/// Pfam families built on host proteins that descend from transposons (THAP9, KCTD1, ZSWIM, yeast Gcr1 and
/// Ndc10), share an enzyme with them (Pif1) or were taken up by them (LAP2-alpha). They name an element
/// whose nature is known, and say little about that nature.
const SHARED: [&str; 8] = ["PIF1", "Pif1_2B_dom", "LAP2alpha", "ZSWIM1-3_RNaseH-like", "THAP9_C", "DUF3504", "GCR1_C", "NDC10_II"];

/// Whether a match can tell a transposon from a host gene.
pub fn telling(d: &Domain) -> bool { !matches!(d.class.as_str(), "host" | "Ambiguous" | "Unknown") && !SHARED.contains(&d.name.as_str()) }

/// Profiles of host proteins that also match transposons: each matches four or more consensi of curated
/// libraries of transposons (Repbase and Dfam for rice, *Arabidopsis*, worm, fly and fishes), or a known part
/// of retroviruses (G-patch).
const CARRIED: [&str; 7] = ["SCAN", "FAR1", "PNMA", "Myb_DNA-bind_4", "SAP", "zf-RING_2", "G-patch"];

/// Whether a match can tell a host gene from a transposon.
pub fn hosting(d: &Domain) -> bool { d.class == "host" && !CARRIED.contains(&d.name.as_str()) }

/// Class of an element or consensus of `len` bases from its domains, with a confidence in 0..1 and
/// the reasons. `None` without informative domains; "host" when ordinary genes explain them better;
/// "LTR/Unknown", "LINE/Unknown", "DNA/Unknown" or "Unknown" (some retroelement) when that is all they show.
pub fn classify(domains: &[Domain], len: usize) -> Option<(Class, f32, Vec<String>)> {
    const VAGUE: [&str; 2] = ["Ambiguous", "Retroelement"];
    // places, each with the best bits per class
    let mut sorted: Vec<&Domain> = domains.iter().filter(|d| d.class != "Ambiguous" && d.class != "Unknown").collect();
    sorted.sort_by(|a, b| b.bits.total_cmp(&a.bits).then((a.s, &a.name).cmp(&(b.s, &b.name))));
    let mut loci: Vec<(&Domain, Vec<&Domain>)> = vec![];
    for d in sorted {
        match loci.iter_mut().find(|(t, _)| d.e.min(t.e).saturating_sub(d.s.max(t.s)) * 2 >= (d.e - d.s).min(t.e - t.s)) {
            Some((t, v)) => if d.rev == t.rev { v.push(d) },
            None => loci.push((d, vec![d])),
        }
    }
    if loci.is_empty() { return None; }
    loci.sort_by_key(|(t, _)| (t.s, t.e));
    let mut why: Vec<String> = loci.iter().map(|(t, _)| format!("{}({}):{}{}-{}:{:.0}bits", t.role, t.class, if t.rev { "-" } else { "+" }, t.s, t.e, t.bits)).collect();

    let host: f32 = loci.iter().filter(|(t, _)| t.class == "host").map(|(t, _)| t.bits).sum();
    let te: f32 = loci.iter().filter(|(t, _)| t.class != "host").map(|(t, _)| t.bits).sum();
    if host > te {
        // a short host domain in a long element may be a captured piece of a gene
        let part = loci.iter().filter(|(t, _)| t.class == "host").map(|(t, _)| t.e - t.s).sum::<u32>() as f32 / len.max(1) as f32;
        let c = host / (host + te) * (1.0 - (-host / 40.0).exp()) * (0.5 + 0.5 * (4.0 * part).min(1.0));
        return Some(("host".into(), c, why));
    }

    if te < 40.0 && loci.iter().all(|(t, _)| !core(t)) { return Some(("Unknown".into(), 0.0, why)); }

    // candidate classes and, per place, how much worse each explains it than the best one (bits)
    let mut cand: Vec<&str> = loci.iter().flat_map(|(_, v)| v.iter().map(|d| d.class.as_str())).filter(|c| *c != "host" && !VAGUE.contains(c)).collect();
    cand.sort_unstable();
    cand.dedup();
    if cand.is_empty() {
        let c = if loci.iter().any(|(t, _)| t.role == "INT") { "LTR/Unknown" } else { "Unknown" };
        return Some((c.into(), 0.5 * (1.0 - (-te / 20.0).exp()), why));
    }
    let places = |role: &str| -> Vec<(bool, u32)> { loci.iter().filter(|(t, _)| t.role == role && t.class != "host").map(|(t, _)| (t.rev, t.s + (t.e - t.s) / 2)).collect() };
    // reading order of reverse transcriptase and integrase, if both are there on one strand
    let (rt, int) = (places("RT"), places("INT"));
    let int_first = rt.iter().flat_map(|r| int.iter().filter(|i| i.0 == r.0).map(|i| (i.1 < r.1) != r.0)).fold((0, 0), |a, x| if x { (a.0 + 1, a.1) } else { (a.0, a.1 + 1) });
    let score = |c: &str| -> f64 {
        let mut s = 0.0;
        for (t, v) in &loci {
            if t.class == "host" { continue; }
            let sp = cand.iter().map(|k| together(v.iter().copied().filter(|d| within(k, &d.class)))).fold(0f32, f32::max);
            // a match to a general class ("LINE") also supports its members
            let b = together(v.iter().copied().filter(|d| within(c, &d.class)));
            s -= ((sp - b) as f64 * 0.5).min(40.0);
        }
        let ltr = matches!(c, "LTR/Gypsy" | "LTR/Pao") || c.starts_with("LTR/ERV");
        if int_first.0 > int_first.1 && ltr || int_first.1 > int_first.0 && c == "LTR/Copia" { s -= 12.0; }
        if !int.is_empty() && !rt.is_empty() && !ltr && c != "LTR/Copia" { s -= 12.0; }
        s
    };
    let sc: Vec<f64> = cand.iter().map(|c| score(c)).collect();
    let top = sc.iter().cloned().fold(f64::MIN, f64::max);
    let z: f64 = sc.iter().map(|s| (s - top).exp2()).sum();
    let bi = sc.iter().position(|&s| s == top)?;
    let mut class = cand[bi].to_string();
    let mut post = 1.0 / z;
    if post < 0.8 {
        // the order may be clear even when the superfamily is not
        let pr = parent(&class).to_string();
        let sum: f64 = cand.iter().zip(&sc).filter(|(c, _)| parent(c) == pr).map(|(_, s)| (s - top).exp2()).sum::<f64>() / z;
        if post < 0.6 && sum > post + 0.1 {
            why.push(format!("superfamily unclear: {}", cand.iter().zip(&sc).filter(|(_, s)| top - **s < 7.0).map(|(c, _)| *c).collect::<Vec<_>>().join(" or ")));
            class = pr;
            post = sum;
        }
    }
    let order = parent(&class).to_string();
    // profiles found throughout an order name no superfamily
    if class == order && matches!(class.as_str(), "LTR" | "LINE" | "DNA" | "SINE") { class += "/Unknown"; }
    if int_first.0 > int_first.1 { why.push("INT before RT".into()); } else if int_first.1 > 0 { why.push("RT before INT".into()); }
    // places that the chosen class does not explain at all speak for a chimera or a nested insertion
    let (mut own, mut other) = (0f32, 0f32);
    for (t, v) in &loci {
        if t.class == "host" || v.iter().any(|d| VAGUE.contains(&d.class.as_str()) || parent(&d.class) == order) { own += t.bits; } else { other += t.bits; }
    }
    if other > 25.0 && other > own * 0.3 { why.push(format!("mixture: {other:.0} of {:.0} bits belong to another order", own + other)); }
    let strength = 1.0 - (-(own.max(0.0)) / 15.0).exp();
    let small = if len > 0 && loci.iter().map(|(t, _)| (t.e - t.s) as usize).sum::<usize>() * 50 < len { 0.7 } else { 1.0 };
    let conf = post as f32 * strength * small * (own / (own + other + host).max(1.0));
    Some((class, conf, why))
}

/// Class that most bases of a family's copies belong to, with their share, when the domains on its
/// consensus come from elements of different classes. Such composites are mostly LTR elements known from
/// one copy with another element inside, and that element's copies then outnumber those of the host by
/// far, whatever has the better domains. `copies` holds the stretch of the consensus each copy covers.
/// `None` if the domains do not disagree.
pub fn prevailing(domains: &[Domain], len: usize, copies: &[(u32, u32)]) -> Option<(Class, f32)> {
    let named: Vec<Domain> = domains.iter().filter(|d| d.evalue <= 1e-5 && !["host", "Ambiguous", "Unknown", "Retroelement"].contains(&d.class.as_str())).cloned().collect();
    // where enzymes tell the superfamily, accessory proteins are not asked
    let sure: BTreeSet<&str> = named.iter().filter(|d| core(d)).map(|d| parent(&d.class)).collect();
    let named: Vec<Domain> = named.iter().filter(|d| core(d) || !sure.contains(parent(&d.class))).cloned().collect();
    // stretches of one class: (class, start, end); where the class of the whole does nearly as well as
    // the best one, there is no disagreement
    let whole = classify(domains, len)?.0;
    let mut v: Vec<(&str, usize, usize)> = vec![];
    let mut named = best(&named);
    for d in &mut named {
        let own = together(domains.iter().filter(|x| within(&whole, &x.class) && x.e.min(d.e).saturating_sub(x.s.max(d.s)) * 2 >= (x.e - x.s).min(d.e - d.s)));
        if own > d.bits - 20.0 { d.class = whole.clone(); }
    }
    for d in &named {
        match v.last_mut() {
            Some(l) if within(&d.class, l.0) || within(l.0, &d.class) => { if d.class.len() > l.0.len() { l.0 = &d.class; } l.2 = l.2.max(d.e as usize); }
            _ => v.push((&d.class, d.s as usize, d.e as usize)),
        }
    }
    if v.len() < 2 || copies.is_empty() { return None; }
    // bases of copies up to each position of the consensus
    let mut depth = vec![0i64; len + 1];
    for &(s, e) in copies { depth[(s as usize).min(len)] += 1; depth[(e as usize).min(len)] -= 1; }
    let (mut now, mut sum) = (0, vec![0i64]);
    for d in &depth[..len] { now += d; sum.push(sum[sum.len() - 1] + now); }
    // elements meet where the number of copies changes most
    const W: usize = 20;
    let jump = |p: usize| if p < W || p + W > len { 0 } else { (2 * sum[p] - sum[p - W] - sum[p + W]).abs() };
    let mut share: std::collections::BTreeMap<&str, i64> = Default::default();
    let mut from = 0;
    for (i, x) in v.iter().enumerate() {
        let to = match v.get(i + 1) {
            Some(y) => { let (a, b) = (x.2.min(y.1), x.2.max(y.1).min(len)); (a..=b).max_by_key(|&p| (jump(p), std::cmp::Reverse(p.abs_diff((a + b) / 2)))).unwrap_or(b) }
            None => len,
        }.max(from);
        *share.entry(x.0).or_default() += sum[to] - sum[from];
        from = to;
    }
    let (c, n) = share.iter().max_by_key(|x| x.1)?;
    (share.len() > 1).then(|| (c.to_string(), *n as f32 / sum[len].max(1) as f32))
}

/// The stretch within `inner` where copies are at least five times as many as at any domain, if it holds
/// the share `most` of all their bases: the domains then say nothing about most of the family.
pub fn unproven(domains: &[Domain], inner: Iv, len: usize, copies: &[(u32, u32)], most: f64) -> Option<Iv> {
    let mut depth = vec![0i64; len + 1];
    for &(s, e) in copies { depth[(s as usize).min(len)] += 1; depth[(e as usize).min(len)] -= 1; }
    for i in 1..=len { depth[i] += depth[i - 1]; }
    let known = domains.iter().filter(|d| d.class != "host" && d.e > d.s).map(|d| {
        let mut v = depth[d.s as usize..(d.e as usize).min(len)].to_vec();
        v.sort_unstable();
        v[v.len() / 2]
    }).max()?;
    let hot = |p: &usize| depth[*p] > 5 * known.max(1);
    let (s, e) = (inner.s as usize, (inner.e as usize).min(len));
    let bases: i64 = (s..e).filter(hot).map(|p| depth[p]).sum();
    if (bases as f64) < depth[..len].iter().sum::<i64>() as f64 * most { return None; }
    Some(Iv::new((s..e).find(hot)? as u32, (s..e).rev().find(hot)? as u32 + 1))
}

#[cfg(test)]
pub(crate) mod tests {
    use super::*;
    use crate::seq::{revcomp, Rng};
    use std::sync::LazyLock;

    /// The bundled profiles of the kinds used below, and some of the rest.
    pub static DB: LazyLock<Db> = LazyLock::new(|| {
        let mut db = Db::bundled();
        assert!(db.len() > 500 && db.prof.iter().all(|p| p.class != "Unknown" && !p.role.is_empty()));
        let mut i = 0;
        db.prof.retain(|p| { i += 1; i % 8 == 0 || p.role == "RT" || p.role == "INT" || ["DNA/hAT", "DNA/TcMar", "RC/Helitron"].contains(&p.class.as_str()) });
        db
    });

    /// DNA encoding the most likely protein of the best profile for a class and role.
    pub fn gene(class: &str, role: &str, r: &mut Rng) -> Vec<u8> {
        let p = DB.prof.iter().filter(|p| p.class == class && p.role == role && !SHARED.contains(&p.name.as_str())).max_by_key(|p| p.m).unwrap();
        encoding(&p.name, r)
    }
    pub fn encoding(name: &str, r: &mut Rng) -> Vec<u8> {
        let p = DB.prof.iter().find(|p| p.name == name).unwrap();
        (1..=p.m).flat_map(|k| {
            let a = (0..20).max_by(|&a, &b| p.mat[a * (p.m + 1) + k].total_cmp(&p.mat[b * (p.m + 1) + k])).unwrap();
            let c: Vec<usize> = (0..64).filter(|&c| CODON[c] == a as u8).collect();
            let c = c[r.below(c.len())];
            [(c >> 4) as u8, (c >> 2 & 3) as u8, (c & 3) as u8]
        }).collect()
    }
    fn element(parts: &[&[u8]], r: &mut Rng) -> Vec<u8> {
        let mut o = r.seq(400);
        for p in parts { o.extend_from_slice(p); o.extend(r.seq(150)); }
        o.extend(r.seq(400));
        o
    }
    #[test]
    fn domains_side_by_side_count_together() {
        // Gypsy explains by integrase and envelope what one longer profile of Ginger covers with more bits than either
        let d = |class: &str, role: &str, s: u32, e: u32, bits: f32| Domain { name: format!("{role}.{class}"), class: class.into(), role: role.into(), s, e, rev: false, bits, evalue: 1e-15, cover: 0.8 };
        let v = [d("LTR/Gypsy", "RT", 3000, 3600, 150.0), d("LTR/Gypsy", "INT", 5057, 5417, 109.0), d("LTR/Gypsy", "ENV", 5498, 5795, 69.0), d("DNA/Ginger", "TPase", 5108, 5801, 132.0)];
        assert_eq!(classify(&v[1..], 7000).unwrap().0, "LTR/Gypsy");
        assert!(prevailing(&v, 7000, &[(4800, 7000); 9]).is_none());
        // the same place matched twice counts once
        assert_eq!(together([&v[1], &Domain { s: 5060, bits: 90.0, ..v[1].clone() }].into_iter()), 109.0);
    }

    #[test]
    fn zinc_binding_part_is_no_ginger() {
        let (mut r, db) = (Rng(5), Db::bundled());
        let p = db.prof.iter().filter(|p| p.class == "DNA/Ginger" && p.role == "TPase").max_by_key(|p| p.m).unwrap();
        let mut part = |share: usize| {
            let dna: Vec<u8> = (1..=p.m * share / 100).flat_map(|k| {
                let a = (0..20).max_by(|&a, &b| p.mat[a * (p.m + 1) + k].total_cmp(&p.mat[b * (p.m + 1) + k])).unwrap();
                let c = (0..64usize).find(|&c| CODON[c] == a as u8).unwrap();
                [(c >> 4) as u8, (c >> 2 & 3) as u8, (c & 3) as u8]
            }).collect();
            db.search(&element(&[&dna], &mut r), 1e-3, 1e4).iter().any(|d| d.class == "DNA/Ginger")
        };
        assert_eq!((part(18), part(60)), (false, true));
    }

    fn class_of(s: &[u8]) -> String { classify(&DB.search(s, 1e-3, 1e4), s.len()).map_or("-".into(), |c| c.0) }

    #[test]
    fn odd_input() {
        for s in [vec![], vec![N; 50], vec![N; 5000], vec![0; 50], vec![0; 3000]] { assert!(DB.search(&s, 1e-3, 1.0).is_empty()); }
        let g = Genome::from_seqs(&[("a".into(), vec![2; 50]), ("b".into(), vec![]), ("c".into(), vec![N; 300])]);
        assert!(DB.search_genome(&g, None, 1e-3).is_empty());
        assert!(classify(&[], 100).is_none());
        assert!(Db::parse("HMMER3/f\nNAME x\nLENG 5\n//\n", "").is_err());
        assert!(Db::parse("", "").is_err());
    }
    #[test]
    fn random_dna_is_silent() {
        let mut r = Rng(5);
        assert!(DB.search(&r.seq(100_000), 0.01, Db::targets(100_000)).is_empty());
    }
    #[test]
    fn frameshift_and_stop_are_bridged_on_both_strands() {
        let mut r = Rng(1);
        let mut rt = gene("LTR/Copia", "RT", &mut r);
        let n = rt.len();
        rt.remove(n / 3);
        let at = n / 2 / 3 * 3 - 1;
        rt.splice(at..at + 3, [3, 0, 0]);
        let s = element(&[&rt], &mut r);
        for rev in [false, true] {
            let q = if rev { revcomp(&s) } else { s.clone() };
            let d = best(&DB.search(&q, 1e-5, 1e4));
            let d: Vec<_> = d.iter().filter(|d| d.role == "RT").collect();
            assert_eq!(d.len(), 1, "{d:?}");
            let (a, b) = if rev { (q.len() - d[0].e as usize, q.len() - d[0].s as usize) } else { (d[0].s as usize, d[0].e as usize) };
            assert!(d[0].rev == rev && a.abs_diff(400) < 30 && b.abs_diff(400 + rt.len()) < 30, "{d:?}");
        }
    }
    #[test]
    fn breaks_are_told_from_introns() {
        let mut r = Rng(8);
        let g = gene("LTR/Copia", "RT", &mut r);
        let n = g.len() / 9 * 3;
        let (mut stops, mut shift, mut edge) = (g.clone(), g.clone(), g.clone());
        for at in [n, 2 * n] { stops.splice(at..at + 3, [3, 0, 0]); }
        shift.remove(n + 1);
        // so close to the end an alignment may run on by chance
        for at in [n, g.len() - 30] { edge.splice(at..at + 3, [3, 0, 0]); }
        let intron = |n: usize, r: &mut Rng| [vec![2, 3, 0, 0, 2, 3], r.seq(n - 9), vec![1, 0, 2]].concat();
        // a stop codon too many, two that may be one short intron, and a stretch in another frame without any
        let (mut more, mut close, mut slip) = (g.clone(), g.clone(), vec![]);
        more.splice(n..n, [3, 0, 0]);
        for at in [n, n + 60] { close.splice(at..at + 3, [3, 0, 0]); }
        let mut at = None;
        while at.is_none() {
            slip = gene("LTR/Copia", "RT", &mut r);
            at = (90..slip.len() - 200).step_by(3).find(|&at| translate(slip[at + 1..at + 100].iter().copied()).frames[0].iter().all(|&c| c != STOP));
        }
        slip.remove(at.unwrap());
        slip.insert(at.unwrap() + 98, 1);
        let split = [&g[..n], &intron(62, &mut r), &g[n..2 * n + 1], &intron(160, &mut r), &g[2 * n + 1..]].concat();
        for (s, breaks) in [(&g, 0), (&stops, 2), (&shift, 1), (&edge, 1), (&more, 1), (&close, 1), (&slip, 0), (&split, 0)] {
            for rev in [false, true] {
                let q = element(&[s], &mut r);
                let q = if rev { revcomp(&q) } else { q };
                let d: Vec<Domain> = best(&DB.search(&q, 1e-5, 1e4)).into_iter().filter(|d| d.role == "RT").collect();
                let (v, aa) = DB.breaks(&q, &d);
                assert!(v.len() == breaks && aa as usize * 6 > g.len(), "{v:?} of {breaks}, {aa} residues of {}", g.len() / 3);
            }
        }
    }
    #[test]
    fn introns_hide_no_part_of_a_domain_and_are_none() {
        let mut r = Rng(10);
        let whole = encoding("RT.LTR_Copia.1", &mut r);
        // an alignment may cross the shorter one
        for (len, rev, shift) in [(200, false, true), (200, true, false), (500, false, false), (500, true, true)] {
            let (mut g, mut n) = (whole.clone(), whole.len() / 5 * 3 / 3 * 3);
            if shift { g.remove(n / 2); n -= 1; } else { g[n / 6 * 3..n / 6 * 3 + 3].copy_from_slice(&[3, 0, 0]); }
            let q = element(&[&[&g[..n], &[2, 3, 0, 0, 2, 3], &r.seq(len), &[1, 0, 2], &g[n..]].concat()], &mut r);
            let q = if rev { revcomp(&q) } else { q };
            let at = |p: usize| if rev { (q.len() - p) as u32 } else { p as u32 };
            let (a, b) = (at(400), at(409 + g.len() + len));
            let d = Domain { name: "RT.LTR_Copia.1".into(), class: "LTR/Copia".into(), role: "RT".into(), s: a.min(b), e: a.max(b), rev, bits: 0.0, evalue: 0.0, cover: 1.0 };
            let (v, aa) = DB.breaks(&q, std::slice::from_ref(&d));
            assert!(v.len() == 1 && aa as usize * 3 + 60 > g.len(), "{v:?} {aa}");
            let part = |s: usize, e: usize| { let (a, b) = (at(400 + s), at(400 + e)); DB.coding(&q, &d).iter().map(|x| x.overlap(&Iv::new(a.min(b), a.max(b)))).sum::<u32>() };
            assert!(part(0, n) as usize > n - 60 && part(n + 60, n + len - 40) == 0 && part(n + len + 9, g.len() + len + 9) as usize > g.len() - n - 60);
            // the part after the intron is read in the frame it has within the domain
            let a = DB.aligned(&q, &d).unwrap().2.pop().unwrap();
            assert!(a.frame[a.e % 3] * 3 > (g.len() - n) as u32 / 2, "{:?}", a.frame);
        }
    }
    #[test]
    fn an_open_frame_that_encodes_nothing_hides_no_stops() {
        let mut r = Rng(9);
        let g = loop {
            let mut g = encoding("HEL.RC_Helitron.1", &mut r);
            let n = g.len() / 5 / 3 * 3;
            for k in [1, 2, 4] { g[k * n..k * n + 3].copy_from_slice(&[3, 0, 0]); }
            if (1..3).any(|f| translate(g[f..].iter().copied()).frames[0].iter().all(|&c| c != STOP)) { break g; }
        };
        let d = Domain { name: "HEL.RC_Helitron.1".into(), class: "RC/Helitron".into(), role: "HEL".into(), s: 0, e: g.len() as u32, rev: false, bits: 0.0, evalue: 0.0, cover: 1.0 };
        assert_eq!(DB.breaks(&g, &[d]).0.len(), 3);
    }
    #[test]
    fn shared_folds_tell_nothing() {
        let d = |name: &str, class: &str| Domain { name: name.into(), class: class.into(), role: "HEL".into(), s: 0, e: 600, rev: false, bits: 200.0, evalue: 1e-50, cover: 1.0 };
        assert!(telling(&d("HEL.RC_Helitron.1", "RC/Helitron")) && !telling(&d("PIF1", "RC/Helitron")) && !telling(&d("RVT_3", "Ambiguous")) && !telling(&d("Kinesin", "host")));
        let model = |name: &str| crate::types::Model { id: String::new(), class: "RC/Helitron".into(), cons: vec![0; 900], parts: vec![], domains: vec![d(name, "RC/Helitron")], ev: Default::default(), period: None };
        assert!(crate::confidence::proven(&model("HEL.RC_Helitron.1")) && !crate::confidence::proven(&model("PIF1")));
        // they still name an element
        assert_eq!(classify(&[d("PIF1", "RC/Helitron")], 900).unwrap().0, "RC/Helitron");
        // each name is that of a profile
        let db = Db::bundled();
        assert!(SHARED.iter().all(|n| db.prof.iter().any(|p| p.name == *n)));
    }
    #[test]
    fn genome_and_single_search_agree() {
        let mut r = Rng(2);
        let t = gene("DNA/hAT", "TPase", &mut r);
        let s = element(&[&t], &mut r);
        let mut big = r.seq(300_000);
        big.splice(262_000..262_000, s.iter().copied());
        let g = Genome::from_seqs(&[("x".into(), r.seq(1000)), ("y".into(), big)]);
        let v = best(&DB.search_genome(&g, None, 1e-3));
        assert_eq!(v.len(), 1, "{v:?}");
        assert!(v[0].class == "DNA/hAT" && g.local(v[0].s).0 == 1 && g.local(v[0].s).1.abs_diff(262_400) < 60);
        let l = loci(&g, &DB.search_genome(&g, None, 1e-3), 2000);
        assert!(l.len() == 1 && l[0].class == "DNA/hAT" && l[0].iv == Iv::new(v[0].s, v[0].e), "{l:?}");
        let mut m = Mask::new(g.span());
        m.set(Iv::new(v[0].s, v[0].e));
        assert!(DB.search_genome(&g, Some(&m), 1e-3).is_empty());
    }
    #[test]
    fn domain_order_and_kind_decide() {
        let mut r = Rng(3);
        let mut d = |c: &str, x: &str| gene(c, x, &mut r);
        let (crt, cin, grt, gin) = (d("LTR/Copia", "RT"), d("LTR/Copia", "INT"), d("LTR/Gypsy", "RT"), d("LTR/Gypsy", "INT"));
        let (l1, hat, kin) = (d("LINE/L1", "RT"), d("DNA/hAT", "TPase"), d("host", "host"));
        let mut r = Rng(4);
        assert_eq!(class_of(&element(&[&cin, &crt], &mut r)), "LTR/Copia");
        assert_eq!(class_of(&revcomp(&element(&[&grt, &gin], &mut r))), "LTR/Gypsy");
        assert_eq!(class_of(&element(&[&grt], &mut r)), "LTR/Gypsy");
        assert_eq!(class_of(&element(&[&l1], &mut r)), "LINE/L1");
        assert_eq!(class_of(&element(&[&hat], &mut r)), "DNA/hAT");
        assert_eq!(class_of(&element(&[&kin], &mut r)), "host");
        assert_eq!(class_of(&element(&[], &mut r)), "-");
    }
    #[test]
    fn a_beaten_hit_hides_nothing() {
        // three domains of one class: the second overlaps both others, scores between them and is pruned
        let db = Db::bundled();
        let p = |n: &str| db.prof.iter().find(|p| p.name == n).unwrap();
        let mut r = Rng(6);
        let gene = |p: &Profile, k: std::ops::RangeInclusive<usize>, r: &mut Rng| -> Vec<u8> {
            k.flat_map(|k| {
                let a = (0..20).max_by(|&a, &b| p.mat[a * (p.m + 1) + k].total_cmp(&p.mat[b * (p.m + 1) + k])).unwrap();
                let c: Vec<usize> = (0..64).filter(|&c| CODON[c] == a as u8).collect();
                let c = c[r.below(c.len())];
                [(c >> 4) as u8, (c >> 2 & 3) as u8, (c & 3) as u8]
            }).collect()
        };
        let (short, mid, top) = (p("Transpos_assoc"), p("TPase.DNA_CMC-EnSpm.1"), p("TPase.DNA_CMC-EnSpm.3"));
        let g = [gene(short, 1..=short.m, &mut r), gene(mid, 1..=mid.m / 2, &mut r), gene(top, 1..=top.m, &mut r)];
        for pad in [0, 60, 120] {
            let s = [r.seq(600 + pad), g.concat(), r.seq(600)].concat();
            let d = db.search(&s, 1e-3, 1e5);
            assert!(d.iter().any(|d| d.s.abs_diff(600 + pad as u32) < 30), "{pad} {d:?}");
        }
    }
    #[test]
    fn weak_accessory_proteins_name_no_class() {
        let d = |role: &str, class: &str, bits: f32| Domain { name: role.into(), class: class.into(), role: role.into(), s: 100, e: 400, rev: false, bits, evalue: 1e-4, cover: 0.9 };
        let class = |d: Domain| classify(&[d], 900).unwrap().0;
        assert_eq!((class(d("ORF3", "LINE/L1", 30.0)), class(d("ORF3", "LINE/L1", 60.0))), ("Unknown".into(), "LINE/L1".into()));
        assert_eq!((class(d("RT", "LINE/L1", 30.0)), class(d("GAG", "LTR/Gypsy", 30.0))), ("LINE/L1".into(), "LTR/Gypsy".into()));
        assert_eq!((class(d("ORF3", "LINE", 60.0)), class(d("ENV", "LTR", 60.0))), ("LINE/Unknown".into(), "LTR/Unknown".into()));
    }
    #[test]
    fn copies_decide_between_the_parts_of_a_composite() {
        let d = |class: &str, s: u32, e: u32| Domain { name: class.into(), class: class.into(), role: "RT".into(), s, e, rev: false, bits: 200.0, evalue: 1e-30, cover: 0.9 };
        let v = [d("DNA/CMC-EnSpm", 1500, 1700), d("LTR/Copia", 5000, 5700), d("LTR/Copia", 6000, 6300)];
        // one copy of the whole, many of the stretch up to 3000
        let mut copies = vec![(0, 8000)];
        copies.extend((0..50).map(|i| (i * 10, 3000)));
        let (c, p) = prevailing(&v, 8000, &copies).unwrap();
        assert!(c == "DNA/CMC-EnSpm" && p > 0.95, "{c} {p}");
        // fragments of the transposon do not outweigh a common host
        let host: Vec<(u32, u32)> = (0..50).map(|_| (0, 8000)).chain([(1400, 1800); 20]).collect();
        assert_eq!(prevailing(&v, 8000, &host).unwrap().0, "LTR/Copia");
        let hot = unproven(&v[1..], Iv::new(300, 7700), 8000, &copies, 0.8).unwrap();
        assert!(hot.s < 500 && hot.e == 3000 && unproven(&v, Iv::new(300, 7700), 8000, &copies, 0.8).is_none(), "{hot:?}");
        assert!(prevailing(&v[1..], 8000, &copies).is_none() && prevailing(&[d("LINE", 0, 500), d("LINE/L1", 900, 1500)], 2000, &[(0, 2000)]).is_none());
    }
    #[test]
    fn similar_names_are_not_related_classes() {
        let d = |class: &str, bits: f32| Domain { name: class.into(), class: class.into(), role: "TPase".into(), s: 100, e: 700, rev: false, bits, evalue: 1e-20, cover: 0.9 };
        assert_eq!(classify(&[d("DNA/P", 150.0), d("DNA/PIF-Harbinger", 90.0)], 900).unwrap().0, "DNA/P");
        assert_eq!(classify(&[d("DNA/P", 150.0), d("DNA/PiggyBac", 80.0)], 900).unwrap().0, "DNA/P");
        assert!(!within("LINE/I-Jockey", "LINE/I") && within("DNA/CMC-EnSpm", "DNA/CMC") && within("LINE/L1", "LINE") && within("LTR/ERVK", "LTR/ERV") && within("LTR/ERV", "LTR/ERV"));
        assert!(!within("DNA/PIF-Harbinger", "DNA/P") && !within("LINE", "LINE/L1"));
    }
    #[test]
    fn foreign_profile_names() {
        for (n, c, r) in [("Class_I/LTR/Ty3_gypsy/chromovirus/Reina:Ty3-RT", "LTR/Gypsy", "RT"), ("Class_I/LTR/Ty1_copia/Ale:Ty1-INT", "LTR/Copia", "INT"),
            ("Class_II/Subclass_1/TIR/MuDR_Mutator:MuDR-TPase", "DNA/MULE-MuDR", "TPase"), ("Class_II/Subclass_1/TIR/P:P-TPase", "DNA/P", "TPase"),
            ("Class_I/LINE:LINE-ENDO", "LINE", "EN"), ("Class_I/pararetrovirus:PARA-RT", "Pararetrovirus", "RT"), ("AP_athila", "LTR/Gypsy", "PROT"), ("RT_caulimovirus", "Pararetrovirus", "RT")] {
            assert_eq!(name_class(n), (c.to_string(), r.to_string()), "{n}");
        }
    }
}
