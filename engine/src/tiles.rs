//! gl1seq tiles: content-defined calling tiles of a reference (call/bcftools-mpileup/4, DESIGN §3).
//!
//!   gl1seq tiles --fasta REF.fa --out REF.tiles [--mean 250000] [--k 32]
//!
//! A tile boundary falls before position p when the 32-mer starting at p is all ACGT (any case)
//! and its hash is smaller than the hash of every other such 32-mer within D = mean/2 positions:
//! a local rule (the boundary moves with its content), boundaries at least D + 1 apart, and none
//! inside exact tandem arrays (equal hashes are not smaller). Sequence ends are boundaries.
//! Output: "#gl1seq-tiles/1" header, then "name<TAB>start<TAB>end" per tile, 0-based half-open.

use crate::bgzf::Stream;
use crate::hash::{mix64, Sha256};
use crate::json::J;
use crate::util::{Args, Clock, Result};
use std::collections::VecDeque;

/// Streaming boundary detection for one sequence.
struct Bounds {
    d: u64,
    k: usize,
    v: u64,
    l: usize,
    pos: u64,
    dq: VecDeque<(u64, u64, bool)>, // (position, hash, alive), hashes increasing from front
    out: Vec<u64>,
}

impl Bounds {
    fn new(d: u64, k: usize) -> Bounds {
        Bounds { d, k, v: 0, l: 0, pos: 0, dq: VecDeque::new(), out: Vec::new() }
    }

    #[inline]
    fn push_base(&mut self, c: u8) {
        let code = match c {
            b'A' | b'a' => 0u64,
            b'C' | b'c' => 1,
            b'G' | b'g' => 2,
            b'T' | b't' => 3,
            _ => 4,
        };
        let i = self.pos; // index of this base
        self.pos += 1;
        if code > 3 {
            self.l = 0;
            return;
        }
        self.v = (self.v << 2) | code; // k = 32: the whole word
        if self.k < 32 {
            self.v &= (1u64 << (2 * self.k)) - 1;
        }
        self.l += 1;
        if self.l < self.k {
            return;
        }
        let p = i + 1 - self.k as u64; // start of this k-mer
        let h = mix64(self.v ^ 0x5bd1_e995_9e37_79b9);
        // evict positions that have seen their whole right window
        while let Some(&(q, _, alive)) = self.dq.front() {
            if q + self.d < p {
                if alive {
                    self.out.push(q);
                }
                self.dq.pop_front();
            } else {
                break;
            }
        }
        let mut alive = true;
        while let Some(&(_, hb, _)) = self.dq.back() {
            if hb >= h {
                if hb == h {
                    alive = false;
                }
                self.dq.pop_back();
            } else {
                break;
            }
        }
        if !self.dq.is_empty() {
            alive = false; // a smaller hash within D on the left
        }
        self.dq.push_back((p, h, alive));
    }

    fn finish(mut self, len: u64) -> Vec<u64> {
        // remaining entries: their right windows are cut by the sequence end
        while let Some((q, _, alive)) = self.dq.pop_front() {
            if alive {
                self.out.push(q);
            }
        }
        let mut b: Vec<u64> = self.out.into_iter().filter(|&x| x > 0 && x < len).collect();
        b.sort_unstable();
        b.dedup();
        b
    }
}

pub struct Tiles {
    pub seqs: Vec<(String, u64, Vec<(u64, u64)>)>,
    pub header: String,
}

impl Tiles {
    pub fn load(path: &str) -> Result<Tiles> {
        let text = String::from_utf8(crate::util::read_all(path)?).map_err(|_| crate::util::Error::new(format!("{} is not text", path)))?;
        let mut seqs: Vec<(String, u64, Vec<(u64, u64)>)> = Vec::new();
        let mut header = String::new();
        for line in text.lines() {
            if line.starts_with('#') {
                header.push_str(line);
                header.push('\n');
                continue;
            }
            let f: Vec<&str> = line.split('\t').collect();
            ensure!(f.len() == 3, "{}: bad tile line {}", path, line);
            let (s, e): (u64, u64) = (f[1].parse().map_err(|_| crate::util::Error::new("bad tile"))?, f[2].parse().map_err(|_| crate::util::Error::new("bad tile"))?);
            if seqs.last().map(|x| x.0 != f[0]).unwrap_or(true) {
                ensure!(s == 0, "{}: the first tile of {} does not start at 0", path, f[0]);
                seqs.push((f[0].to_string(), 0, Vec::new()));
            }
            let last = seqs.last_mut().unwrap();
            ensure!(last.2.last().map(|x| x.1 == s).unwrap_or(true) && e > s, "{}: tiles of {} are not contiguous", path, f[0]);
            last.2.push((s, e));
            last.1 = e;
        }
        Ok(Tiles { seqs, header })
    }
}

pub fn main(a: &Args) -> Result<()> {
    let clock = Clock::start();
    let fasta = a.req("fasta")?;
    let out = a.req("out")?;
    let mean: u64 = a.num("mean", 250_000)?;
    let k: usize = a.num("k", 32)?;
    a.finish()?;
    ensure!((8..=32).contains(&k), "tiles: k must lie in 8..=32");
    ensure!(mean >= 1000, "tiles: --mean must be at least 1000");
    let d = mean / 2;
    let mut s = Stream::open_opts(&fasta, 2, false)?;
    let mut sha = Sha256::new();
    let mut seqs: Vec<(String, u64, Vec<u64>)> = Vec::new();
    let mut cur: Option<(String, Bounds)> = None;
    let mut in_header = false;
    let mut name = Vec::new();
    let mut at_line_start = true;
    while let Some(chunk) = s.next_chunk()? {
        sha.update(&chunk);
        for &c in &chunk {
            if at_line_start && c == b'>' {
                if let Some((nm, b)) = cur.take() {
                    let len = b.pos;
                    seqs.push((nm, len, b.finish(len)));
                }
                in_header = true;
                name.clear();
                at_line_start = false;
                continue;
            }
            at_line_start = c == b'\n';
            if in_header {
                if c == b'\n' {
                    in_header = false;
                    let full = String::from_utf8_lossy(&name).into_owned();
                    let nm = full.split_whitespace().next().unwrap_or("").to_string();
                    cur = Some((nm, Bounds::new(d, k)));
                } else {
                    name.push(c);
                }
                continue;
            }
            if c == b'\n' || c == b'\r' {
                continue;
            }
            if let Some((_, b)) = cur.as_mut() {
                b.push_base(c);
            }
        }
    }
    if let Some((nm, b)) = cur.take() {
        let len = b.pos;
        seqs.push((nm, len, b.finish(len)));
    }
    let fasta_sha = sha.hex();
    let mut text = format!("#gl1seq-tiles/1\tmean={}\tk={}\tfasta_sha256={}\n", mean, k, fasta_sha);
    let mut ntiles = 0usize;
    let mut longest = 0u64;
    for (nm, len, b) in &seqs {
        let mut st = 0u64;
        for &x in b.iter().chain(std::iter::once(len)) {
            if x > st {
                text.push_str(&format!("{}\t{}\t{}\n", nm, st, x));
                ntiles += 1;
                longest = longest.max(x - st);
                st = x;
            }
        }
        if *len == 0 {
            continue;
        }
    }
    crate::util::write_atomic(&out, text.as_bytes())?;
    let mut rep = J::obj();
    rep.set("format", "gl1seq-tiles/1").set("fasta", fasta.as_str()).set("fasta_sha256", fasta_sha.as_str()).set("sequences", seqs.len()).set("tiles", ntiles).set("longest", longest).set("mean", mean).set("seconds", clock.s());
    println!("{}", rep.to_string());
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn bounds(seq: &[u8], d: u64) -> Vec<u64> {
        let mut b = Bounds::new(d, 32);
        for &c in seq {
            b.push_base(c);
        }
        let n = b.pos;
        b.finish(n)
    }

    #[test]
    fn local_and_shift_invariant() {
        let mut s = 1u64;
        let seq: Vec<u8> = (0..400_000)
            .map(|_| {
                s = mix64(s.wrapping_add(7));
                b"ACGT"[(s & 3) as usize]
            })
            .collect();
        let d = 5000;
        let b0 = bounds(&seq, d);
        assert!(b0.len() > 20, "{}", b0.len());
        for w in b0.windows(2) {
            assert!(w[1] - w[0] > d);
        }
        // brute force check of the definition on a prefix
        let pre = &seq[..60_000];
        let bp = bounds(pre, d);
        let h: Vec<Option<u64>> = (0..pre.len() - 31).map(|p| {
            let mut v = 0u64;
            for &c in &pre[p..p + 32] {
                v = (v << 2) | match c { b'A' => 0, b'C' => 1, b'G' => 2, _ => 3 };
            }
            Some(mix64(v ^ 0x5bd1_e995_9e37_79b9))
        }).collect();
        let mut brute = Vec::new();
        for p in 1..h.len() {
            let lo = p.saturating_sub(d as usize);
            let hi = (p + d as usize).min(h.len() - 1);
            if (lo..=hi).filter(|&q| q != p).all(|q| h[q].unwrap() > h[p].unwrap()) {
                brute.push(p as u64);
            }
        }
        assert_eq!(bp, brute);
        // insert 1000 bases at 200k: boundaries far from the insertion move by 1000
        let mut seq2 = seq[..200_000].to_vec();
        seq2.extend(std::iter::repeat(b'C').take(1000));
        seq2.extend_from_slice(&seq[200_000..]);
        let b1 = bounds(&seq2, d);
        for &x in &b0 {
            if x < 200_000 - 2 * d {
                assert!(b1.contains(&x));
            } else if x > 200_000 + 2 * d {
                assert!(b1.contains(&(x + 1000)));
            }
        }
        // a tandem array has no boundary inside
        let unit = &seq[1000..1171];
        let arr: Vec<u8> = unit.iter().cycle().take(100_000).cloned().collect();
        let ba = bounds(&arr, 2000);
        assert!(ba.iter().all(|&x| x < 2300 || x > 100_000 - 2300), "{:?}", ba);
    }
}
