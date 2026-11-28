//! FASTQ pairs: two files read in lockstep and cut into numbered batches of whole records, and the
//! parsing of one record (name, sequence) as aligners read it.

use crate::bgzf::Stream;
use crate::util::{Args, Error, Result};
use std::io::Write;

/// Count newlines in `b` (SWAR, eight bytes at a time).
#[inline]
pub fn count_nl(b: &[u8]) -> usize {
    const ONES: u64 = 0x0101010101010101;
    const HIGH: u64 = 0x8080808080808080;
    let mut n = 0usize;
    let mut chunks = b.chunks_exact(8);
    for c in &mut chunks {
        let v = u64::from_le_bytes(c.try_into().unwrap()) ^ (ONES * b'\n' as u64);
        // exact zero-byte detection (no false positives): high bit of each byte that was zero
        let t = ((v & !HIGH).wrapping_add(!HIGH) | v) & HIGH;
        n += (8 - t.count_ones()) as usize;
    }
    n + chunks.remainder().iter().filter(|&&x| x == b'\n').count()
}

/// The offset just past the `k`-th newline of `b` (k >= 1), if there are that many.
pub fn nth_nl_end(b: &[u8], k: usize) -> Option<usize> {
    if k == 0 {
        return Some(0);
    }
    let mut seen = 0usize;
    let mut i = 0usize;
    // skip whole 4 KiB blocks by counting
    while i + 4096 <= b.len() {
        let c = count_nl(&b[i..i + 4096]);
        if seen + c >= k {
            break;
        }
        seen += c;
        i += 4096;
    }
    while i < b.len() {
        if b[i] == b'\n' {
            seen += 1;
            if seen == k {
                return Some(i + 1);
            }
        }
        i += 1;
    }
    None
}

/// One FASTQ file cut into batches of whole records.
pub struct FqFile {
    pub s: Stream,
    buf: Vec<u8>,
    eof: bool,
    pub label: String,
}

impl FqFile {
    pub fn open(path: &str, threads: usize) -> Result<FqFile> {
        Ok(FqFile { s: Stream::open(path, threads)?, buf: Vec::new(), eof: false, label: path.to_string() })
    }

    /// The next `n` records (fewer at the end of the file) as one byte buffer, and their number.
    pub fn take(&mut self, n: usize) -> Result<(Vec<u8>, usize)> {
        loop {
            if let Some(end) = nth_nl_end(&self.buf, 4 * n) {
                let rest = self.buf.split_off(end);
                return Ok((std::mem::replace(&mut self.buf, rest), n));
            }
            if self.eof {
                if !self.buf.is_empty() && *self.buf.last().unwrap() != b'\n' {
                    self.buf.push(b'\n');
                }
                let lines = count_nl(&self.buf);
                if lines % 4 != 0 {
                    return Err(Error::new(format!("{}: the file does not end with a whole FASTQ record", self.label)));
                }
                let out = std::mem::take(&mut self.buf);
                return Ok((out, lines / 4));
            }
            match self.s.next_chunk()? {
                Some(c) => {
                    if self.buf.is_empty() {
                        self.buf = c;
                    } else {
                        self.buf.extend_from_slice(&c);
                    }
                }
                None => self.eof = true,
            }
        }
    }
}

/// One FASTQ record inside a batch buffer: its byte range, the name (first word of the header
/// without a trailing /1 or /2) and the sequence line.
#[derive(Clone, Copy, Debug)]
pub struct Rec {
    pub start: usize,
    pub end: usize,
    pub name: (usize, usize),
    pub seq: (usize, usize),
}

/// Parse the records of a batch buffer (strict: '@' header, '+' separator, equal sequence and
/// quality lengths).
/// The position of the first newline in `b` at or after `from` (eight bytes at a time).
#[inline]
pub fn find_nl(b: &[u8], from: usize) -> Option<usize> {
    const ONES: u64 = 0x0101010101010101;
    const HIGH: u64 = 0x8080808080808080;
    let mut i = from;
    while i + 8 <= b.len() {
        let v = u64::from_le_bytes(b[i..i + 8].try_into().unwrap()) ^ (ONES * b'\n' as u64);
        // high bit set for every byte that is not a newline (exact, as in count_nl)
        let t = ((v & !HIGH).wrapping_add(!HIGH) | v) & HIGH;
        let m = !t & HIGH;
        if m != 0 {
            return Some(i + (m.trailing_zeros() / 8) as usize);
        }
        i += 8;
    }
    b[i..].iter().position(|&c| c == b'\n').map(|e| i + e)
}

pub fn parse_records(b: &[u8], label: &str, first_record: u64, out: &mut Vec<Rec>) -> Result<()> {
    out.clear();
    let mut p = 0usize;
    let mut k = 0u64;
    while p < b.len() {
        let start = p;
        let mut lines = [(0usize, 0usize); 4];
        for l in lines.iter_mut() {
            let e = match find_nl(b, p) {
                Some(e) => e,
                None => return Err(Error::new(format!("{}: record {} is incomplete", label, first_record + k + 1))),
            };
            let mut ee = e;
            if ee > p && b[ee - 1] == b'\r' {
                ee -= 1;
            }
            *l = (p, ee);
            p = e + 1;
        }
        let (h0, h1) = lines[0];
        if h1 <= h0 || b[h0] != b'@' {
            return Err(Error::new(format!("{}: record {} does not start with '@'", label, first_record + k + 1)));
        }
        if lines[2].1 <= lines[2].0 || b[lines[2].0] != b'+' {
            return Err(Error::new(format!("{}: record {} has no '+' line", label, first_record + k + 1)));
        }
        if lines[1].1 - lines[1].0 != lines[3].1 - lines[3].0 {
            return Err(Error::new(format!("{}: record {} has sequence and quality of different lengths", label, first_record + k + 1)));
        }
        let mut ne = h0 + 1;
        while ne < h1 && b[ne] != b' ' && b[ne] != b'\t' {
            ne += 1;
        }
        let mut n1 = ne;
        if n1 - (h0 + 1) >= 2 && b[n1 - 2] == b'/' && (b[n1 - 1] == b'1' || b[n1 - 1] == b'2') {
            n1 -= 2;
        }
        out.push(Rec { start, end: p, name: (h0 + 1, n1), seq: lines[1] });
        k += 1;
    }
    Ok(())
}

pub use crate::hash::name_fp;

/// gl1seq fastq-names --r1 X [--r2 Y] --out names.fp : name fingerprints per pair ordinal.
pub fn names_main(a: &Args) -> Result<()> {
    let r1 = a.req("r1")?;
    let r2 = a.opt("r2");
    let out = a.req("out")?;
    let threads = crate::util::threads(a)?;
    a.finish()?;
    let mut f1 = FqFile::open(&r1, threads.max(2) / 2)?;
    let mut f2 = match &r2 {
        Some(p) => Some(FqFile::open(p, threads.max(2) / 2)?),
        None => None,
    };
    let mut w = crate::util::create(&format!("{}.tmp", out))?;
    let mut recs = Vec::new();
    let mut recs2 = Vec::new();
    let mut n = 0u64;
    w.write_all(b"GL1NAME1")?;
    w.write_all(&0u64.to_le_bytes())?;
    loop {
        let (b1, k1) = f1.take(65536)?;
        if k1 == 0 {
            if let Some(f) = f2.as_mut() {
                let (_, k2) = f.take(1)?;
                if k2 != 0 {
                    bail!("{} has more records than {}", r2.unwrap(), r1);
                }
            }
            break;
        }
        parse_records(&b1, &r1, n, &mut recs)?;
        if let Some(f) = f2.as_mut() {
            let (b2, k2) = f.take(k1)?;
            if k2 != k1 {
                bail!("{} has fewer records than {}", r2.as_ref().unwrap(), r1);
            }
            parse_records(&b2, r2.as_ref().unwrap(), n, &mut recs2)?;
            for (x, y) in recs.iter().zip(recs2.iter()) {
                if b1[x.name.0..x.name.1] != b2[y.name.0..y.name.1] {
                    bail!("pair {}: the two files name it differently", n + 1);
                }
            }
        }
        for x in &recs {
            w.write_all(&name_fp(&b1[x.name.0..x.name.1]).to_le_bytes())?;
        }
        n += k1 as u64;
    }
    w.flush()?;
    drop(w);
    // the header carries the count
    let mut f = std::fs::OpenOptions::new().write(true).open(format!("{}.tmp", out))?;
    use std::io::{Seek, SeekFrom};
    f.seek(SeekFrom::Start(8))?;
    f.write_all(&n.to_le_bytes())?;
    drop(f);
    std::fs::rename(format!("{}.tmp", out), &out)?;
    println!("{}", crate::json::J::obj().set("pairs", n).set("names", out.as_str()).to_string());
    Ok(())
}

/// A name-fingerprint file: "GL1NAME1", u64 count, then u32 per ordinal.
pub struct NameFps {
    pub fp: Vec<u32>,
}

impl NameFps {
    pub fn load(path: &str) -> Result<NameFps> {
        Ok(NameFps { fp: crate::util::read_values(path, b"GL1NAME1", 4, crate::util::le_u32)? })
    }
}

#[cfg(test)]
mod tests {
    #[test]
    fn find_nl_matches_scan() {
        let mut x: u64 = 7;
        for len in 0..80usize {
            for _ in 0..50 {
                let mut b = vec![0u8; len];
                for c in b.iter_mut() {
                    x ^= x << 13; x ^= x >> 7; x ^= x << 17;
                    *c = [b'A', b'\n', 0x8a, 0x0a ^ 0x80, b'C', 255][(x % 6) as usize];
                }
                for from in 0..=len {
                    let want = b[from..].iter().position(|&c| c == b'\n').map(|e| e + from);
                    assert_eq!(super::find_nl(&b, from), want);
                }
            }
        }
    }

    use super::*;

    #[test]
    fn newline_counting() {
        let s: Vec<u8> = (0..10000).map(|i| if i % 7 == 0 { b'\n' } else { b'A' + (i % 26) as u8 }).collect();
        assert_eq!(count_nl(&s), s.iter().filter(|&&c| c == b'\n').count());
        for k in [1, 5, 100, 1000, 1429] {
            let e = nth_nl_end(&s, k).unwrap();
            assert_eq!(count_nl(&s[..e]), k);
            assert_eq!(s[e - 1], b'\n');
        }
        assert!(nth_nl_end(&s, 5000).is_none());
        let t = [0x8au8, 0x0a, 0x0b, 0x8a, 0x0a, 0x00, 0xff, 0x0a, 0x0a];
        assert_eq!(count_nl(&t), 4);
    }

    #[test]
    fn records() {
        let b = b"@r1/1 x\nACGT\n+\nIIII\n@r2\nAC\n+r2\nII\n";
        let mut v = Vec::new();
        parse_records(b, "t", 0, &mut v).unwrap();
        assert_eq!(v.len(), 2);
        assert_eq!(&b[v[0].name.0..v[0].name.1], b"r1");
        assert_eq!(&b[v[0].seq.0..v[0].seq.1], b"ACGT");
        assert_eq!(&b[v[1].name.0..v[1].name.1], b"r2");
        assert!(parse_records(b"@r\nAC\n+\nI\n", "t", 0, &mut v).is_err());
        assert!(parse_records(b"r\nAC\n+\nII\n", "t", 0, &mut v).is_err());
    }
}

/// gl1seq fastq-sample --r1 X --r2 Y --fraction F --key HEX --out1 A --out2 B : a keyed random
/// subsample of the pairs (a pair is kept when the keyed BLAKE2b hash of its name is below F),
/// written as plain FASTQ in input order; the same pairs for every arm that reads it.
pub fn sample_main(a: &Args) -> Result<()> {
    let clock = crate::util::Clock::start();
    let r1 = a.req("r1")?;
    let r2 = a.req("r2")?;
    let fraction: f64 = a.req_num("fraction")?;
    let key = crate::util::from_hex(&a.req("key")?)?;
    let o1 = a.req("out1")?;
    let o2 = a.req("out2")?;
    let threads = crate::util::threads(a)?;
    a.finish()?;
    ensure!(fraction > 0.0 && fraction <= 1.0, "fastq-sample: --fraction must lie in (0, 1]");
    let thr = if fraction >= 1.0 { u64::MAX } else { (fraction * 18446744073709551616.0) as u64 };
    let mut f1 = FqFile::open(&r1, (threads / 2).max(1))?;
    let mut f2 = FqFile::open(&r2, (threads / 2).max(1))?;
    let mut w1 = crate::util::create(&format!("{}.tmp", o1))?;
    let mut w2 = crate::util::create(&format!("{}.tmp", o2))?;
    let (mut recs1, mut recs2) = (Vec::new(), Vec::new());
    let (mut n, mut kept) = (0u64, 0u64);
    loop {
        let (b1, k1) = f1.take(65536)?;
        let (b2, k2) = f2.take(if k1 == 0 { 1 } else { k1 })?;
        if k1 == 0 {
            ensure!(k2 == 0, "{} has more records than {}", r2, r1);
            break;
        }
        ensure!(k2 == k1, "{} has fewer records than {}", r2, r1);
        parse_records(&b1, &r1, n, &mut recs1)?;
        parse_records(&b2, &r2, n, &mut recs2)?;
        for (x, y) in recs1.iter().zip(recs2.iter()) {
            let nm = &b1[x.name.0..x.name.1];
            ensure!(nm == &b2[y.name.0..y.name.1], "pair {}: the two files name it differently", n + 1);
            if crate::hash::audit_hash(&key, nm) < thr || thr == u64::MAX {
                w1.write_all(&b1[x.start..x.end])?;
                w2.write_all(&b2[y.start..y.end])?;
                kept += 1;
            }
            n += 1;
        }
    }
    w1.flush()?;
    w2.flush()?;
    drop(w1);
    drop(w2);
    std::fs::rename(format!("{}.tmp", o1), &o1)?;
    std::fs::rename(format!("{}.tmp", o2), &o2)?;
    println!("{}", crate::json::J::obj().set("pairs", n).set("kept", kept).set("fraction", fraction).set("seconds", clock.s()).to_string());
    Ok(())
}
