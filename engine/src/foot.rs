//! Footprints of the original mapping (minimap2 2.28-gsq-ht4 and -ht5, DESIGN §2.5, §2.8): per read
//! pair, where the chains that went on to alignment lie, and where the chain that decided minimap2's
//! re-chaining test lies, as reference intervals of the old reference; with ht5, also where the last
//! two anchors at one reference position of each chaining pass lie.
//!
//! File "GL1FOOT2" (5.1; "GL1FOOT1" from 4.1 is still read): u64 pairs, u64 stride, u64 data
//! length; the data; then one u64 offset into the data for every `stride` pairs (the first pair of
//! each block). Per pair: a varint `n << 12 | flags` (GL1FOOT1: `n << 10 | flags`), then n intervals
//! of three varints (sequence id, start, length), then, with flag 1024, per chaining pass (the first,
//! then the re-chaining pass) a varint t and, when t > 0, a varint: t - 1 is the sequence id and the
//! second the position of the pass's last tie (two anchors at one reference position, ht5); t = 0
//! when the pass met none or did not run. Flags: 1 the first interval is the re-chaining test's
//! chain; 2 the test ran on no chain; 4 the pair had no report (then n = 0); and the report's bits
//! (`HT_*`): 8 the re-chaining pass ran, 16 the first pass's seed selection ranked frequent seeds by
//! count, 32 mm_gen_regs sorted more than 64 chains with two of one key, 64 mm_select_sub_multi
//! dropped a candidate while a child had a primary other than the first, 128 two chain ends of one
//! score under the unstable sort share an anchor on their backtracking paths, 256 two anchors at one
//! reference position, 512 more than 64 chain ends with two of one score; 1024 the ht5 tie fields
//! follow (GL1FOOT2 only).

use crate::util::{le_u64, Error, Result};
use std::io::{Read, Seek, SeekFrom, Write};

pub const STRIDE: u64 = 16384;

pub const HT_RECHAIN: u16 = 8;
pub const HT_SELECT: u16 = 16;
pub const HT_REGS_SORT: u16 = 32;
pub const HT_STALE_PARENT: u16 = 64;
pub const HT_Z_PATHS: u16 = 128;
pub const HT_DUP_ANCHORS: u16 = 256;
pub const HT_Z_SORT: u16 = 512;
const HT_MASK: u16 = 8 | 16 | 32 | 64 | 128 | 256 | 512;
/// GL1FOOT2: the ht5 tie fields follow the intervals
const HT5_TIES: u64 = 1024;

/// The report bits from minimap2-gsq-ht4's bit set (mm_ht_flag).
pub fn ht_flags(bits: u32) -> u16 {
    let mut f = 0u16;
    for (b, x) in [(2048u32, HT_RECHAIN), (4096, HT_SELECT), (8192, HT_REGS_SORT), (16384, HT_STALE_PARENT), (32768, HT_Z_PATHS), (32, HT_DUP_ANCHORS), (128, HT_Z_SORT)] {
        if bits & b != 0 {
            f |= x;
        }
    }
    f
}

#[derive(Clone, Debug, Default, PartialEq)]
pub struct Foot {
    pub report: bool,
    pub flags: u16,                    // HT_* bits
    pub best: Option<(u32, u32, u32)>, // the re-chaining test's chain (rid, start, end)
    pub best_none: bool,
    pub kept: Vec<(u32, u32, u32)>,    // chains that went on to alignment (rid, start, end)
    /// ht5: the report says where each chaining pass's ties lie (`tie`)
    pub ht5: bool,
    /// ht5: per pass (first, re-chaining), the largest (sequence id, position) at which two anchors
    /// met, None when the pass met none or did not run
    pub tie: [Option<(u32, u32)>; 2],
}

fn put_varint(out: &mut Vec<u8>, mut v: u64) {
    while v >= 0x80 {
        out.push((v as u8) | 0x80);
        v >>= 7;
    }
    out.push(v as u8);
}

fn get_varint(b: &[u8], pos: &mut usize) -> Result<u64> {
    let mut v = 0u64;
    let mut shift = 0;
    loop {
        ensure!(*pos < b.len(), "a footprint record runs past its block");
        let c = b[*pos];
        *pos += 1;
        ensure!(shift < 64, "a footprint varint is too long");
        v |= ((c & 0x7f) as u64) << shift;
        if c & 0x80 == 0 {
            return Ok(v);
        }
        shift += 7;
    }
}

/// Encode one pair's record (GL1FOOT2).
pub fn encode(out: &mut Vec<u8>, f: &Foot) {
    if !f.report {
        put_varint(out, 4);
        return;
    }
    let n = f.kept.len() as u64 + f.best.is_some() as u64;
    put_varint(out, n << 12 | (f.flags & HT_MASK) as u64 | (f.best_none as u64) << 1 | f.best.is_some() as u64 | if f.ht5 { HT5_TIES } else { 0 });
    for &(rid, s, e) in f.best.iter().chain(f.kept.iter()) {
        put_varint(out, rid as u64);
        put_varint(out, s as u64);
        put_varint(out, e.saturating_sub(s) as u64);
    }
    if f.ht5 {
        for t in f.tie.iter() {
            match t {
                None => put_varint(out, 0),
                Some((rid, p)) => {
                    put_varint(out, *rid as u64 + 1);
                    put_varint(out, *p as u64);
                }
            }
        }
    }
}

/// Decode the GL1FOOT2 record at `pos` into `f` (reusing its vector).
pub fn decode(b: &[u8], pos: &mut usize, f: &mut Foot) -> Result<()> {
    decode_v(b, pos, f, true)
}

/// Decode the record at `pos` of a GL1FOOT2 (`v2`) or GL1FOOT1 file into `f`.
pub fn decode_v(b: &[u8], pos: &mut usize, f: &mut Foot, v2: bool) -> Result<()> {
    let h = get_varint(b, pos)?;
    f.kept.clear();
    f.best = None;
    f.tie = [None, None];
    f.report = h & 4 == 0;
    f.best_none = h & 2 != 0;
    f.flags = (h as u16) & HT_MASK;
    f.ht5 = v2 && h & HT5_TIES != 0;
    ensure!(!v2 || h & 2048 == 0, "a footprint record with an unknown flag");
    let n = if v2 { h >> 12 } else { h >> 10 };
    ensure!(f.report || (n == 0 && !f.ht5), "a footprint record without a report holds intervals");
    for i in 0..n {
        let rid = get_varint(b, pos)?;
        let s = get_varint(b, pos)?;
        let l = get_varint(b, pos)?;
        ensure!(rid < (1 << 32) && s + l < (1 << 32), "a footprint interval is out of range");
        let iv = (rid as u32, s as u32, (s + l) as u32);
        if i == 0 && h & 1 != 0 {
            f.best = Some(iv);
        } else {
            f.kept.push(iv);
        }
    }
    if f.ht5 {
        for t in 0..2 {
            let x = get_varint(b, pos)?;
            if x > 0 {
                let p = get_varint(b, pos)?;
                ensure!(x <= (1 << 32) && p < (1 << 32), "a footprint tie position is out of range");
                f.tie[t] = Some(((x - 1) as u32, p as u32));
            }
        }
    }
    Ok(())
}

/// Streams records to a file: the data first (behind a placeholder header), the index last.
pub struct FootWriter {
    path: String,
    tmp: String,
    f: std::io::BufWriter<std::fs::File>,
    buf: Vec<u8>,
    index: Vec<u64>,
    pairs: u64,
    data: u64,
    pub with_report: u64,
    pub intervals: u64,
}

impl FootWriter {
    pub fn create(path: &str) -> Result<FootWriter> {
        let tmp = format!("{}.tmp", path);
        let mut f = std::io::BufWriter::with_capacity(4 << 20, std::fs::File::create(&tmp).map_err(|e| Error::new(format!("cannot create {}: {}", tmp, e)))?);
        f.write_all(&[0u8; 32])?;
        Ok(FootWriter { path: path.to_string(), tmp, f, buf: Vec::with_capacity(256), index: Vec::new(), pairs: 0, data: 0, with_report: 0, intervals: 0 })
    }

    pub fn push(&mut self, foot: &Foot) -> Result<()> {
        if self.pairs % STRIDE == 0 {
            self.index.push(self.data);
        }
        self.buf.clear();
        encode(&mut self.buf, foot);
        self.f.write_all(&self.buf)?;
        self.data += self.buf.len() as u64;
        self.pairs += 1;
        if foot.report {
            self.with_report += 1;
            self.intervals += foot.kept.len() as u64 + foot.best.is_some() as u64;
        }
        Ok(())
    }

    pub fn finish(mut self) -> Result<(u64, u64)> {
        for o in &self.index {
            self.f.write_all(&o.to_le_bytes())?;
        }
        self.f.flush()?;
        let mut f = self.f.into_inner().map_err(|e| Error::new(format!("writing {}: {}", self.tmp, e)))?;
        f.seek(SeekFrom::Start(0))?;
        let mut h = Vec::with_capacity(32);
        h.extend_from_slice(b"GL1FOOT2");
        h.extend_from_slice(&self.pairs.to_le_bytes());
        h.extend_from_slice(&STRIDE.to_le_bytes());
        h.extend_from_slice(&self.data.to_le_bytes());
        f.write_all(&h)?;
        f.sync_all().ok();
        drop(f);
        std::fs::rename(&self.tmp, &self.path)?;
        Ok((self.pairs, 32 + self.data + 8 * self.index.len() as u64))
    }
}

/// Reads the data block by block, in order (one block = `STRIDE` pairs, the unit classify's
/// batches use).
pub struct FootReader {
    f: std::io::BufReader<std::fs::File>,
    pub pairs: u64,
    /// GL1FOOT2 (5.1), else GL1FOOT1
    pub v2: bool,
    data: u64,
    index: Vec<u64>,
    next_block: usize,
}

impl FootReader {
    pub fn open(path: &str) -> Result<FootReader> {
        let mut file = std::fs::File::open(path).map_err(|e| Error::new(format!("cannot open {}: {}", path, e)))?;
        let size = file.metadata()?.len();
        let mut h = [0u8; 32];
        file.read_exact(&mut h).map_err(|_| Error::new(format!("{} is too short", path)))?;
        ensure!(&h[..8] == b"GL1FOOT1" || &h[..8] == b"GL1FOOT2", "{} is not a gl1seq footprint file", path);
        let v2 = &h[..8] == b"GL1FOOT2";
        let pairs = le_u64(&h[8..]);
        let stride = le_u64(&h[16..]);
        let data = le_u64(&h[24..]);
        ensure!(stride == STRIDE, "{} has blocks of {} pairs, not {}", path, stride, STRIDE);
        let nb = (pairs + STRIDE - 1) / STRIDE;
        ensure!(size == 32 + data + 8 * nb, "{} has the wrong size", path);
        file.seek(SeekFrom::Start(32 + data))?;
        let mut ib = vec![0u8; 8 * nb as usize];
        file.read_exact(&mut ib)?;
        let index: Vec<u64> = ib.chunks_exact(8).map(le_u64).collect();
        ensure!(index.first().map(|&x| x == 0).unwrap_or(true) && index.windows(2).all(|w| w[0] <= w[1]) && index.last().map(|&x| x <= data).unwrap_or(true), "{} has a bad index", path);
        file.seek(SeekFrom::Start(32))?;
        Ok(FootReader { f: std::io::BufReader::with_capacity(4 << 20, file), pairs, v2, data, index, next_block: 0 })
    }

    /// The bytes of the next block (the records of pairs `b * STRIDE ..`), in order.
    pub fn next_block(&mut self) -> Result<Vec<u8>> {
        let b = self.next_block;
        ensure!(b < self.index.len(), "the footprint file ends before the reads ({} pairs)", self.pairs);
        let end = if b + 1 < self.index.len() { self.index[b + 1] } else { self.data };
        let mut v = vec![0u8; (end - self.index[b]) as usize];
        self.f.read_exact(&mut v).map_err(|e| Error::new(format!("reading the footprint file: {}", e)))?;
        self.next_block += 1;
        Ok(v)
    }
}

/// gl1seq foot-compare --old A.foot --new B.foot [--report FILE]
///
/// Compare two footprint files pair by pair: whether each has a report, and the report's bits, the
/// re-chaining test's chain and the kept chains. The ht5 tie positions of either file are counted, not
/// compared: a footprint file written from the gsq-ht5 build carries the gsq-ht4 report of the same
/// mapping and adds them (5.1, bench/minimap2_ht), which this checks before it replaces the original
/// analysis' file. Exit status 3 when a pair differs.
pub fn compare_main(a: &crate::util::Args) -> Result<()> {
    let clock = crate::util::Clock::start();
    let pa = a.req("old")?;
    let pb = a.req("new")?;
    let report = a.opt("report");
    a.finish()?;
    let mut ra = FootReader::open(&pa)?;
    let mut rb = FootReader::open(&pb)?;
    ensure!(ra.pairs == rb.pairs, "{} holds {} pairs, {} holds {}", pa, ra.pairs, pb, rb.pairs);
    let (mut fa, mut fb) = (Foot::default(), Foot::default());
    let (mut differ, mut first): (u64, Option<u64>) = (0, None);
    let (mut ht5, mut tie1, mut tie2, mut reported) = (0u64, 0u64, 0u64, 0u64);
    let blocks = (ra.pairs + STRIDE - 1) / STRIDE;
    let mut pair = 0u64;
    for _ in 0..blocks {
        let ba = ra.next_block()?;
        let bb = rb.next_block()?;
        let (mut ia, mut ib) = (0usize, 0usize);
        while ia < ba.len() || ib < bb.len() {
            ensure!(ia < ba.len() && ib < bb.len(), "pair {}: one file's block ends before the other's", pair + 1);
            decode_v(&ba, &mut ia, &mut fa, ra.v2)?;
            decode_v(&bb, &mut ib, &mut fb, rb.v2)?;
            let same = fa.report == fb.report && fa.flags == fb.flags && fa.best == fb.best && fa.best_none == fb.best_none && fa.kept == fb.kept;
            if !same {
                differ += 1;
                first.get_or_insert(pair);
            }
            reported += fb.report as u64;
            if fb.ht5 {
                ht5 += 1;
                tie1 += fb.tie[0].is_some() as u64;
                tie2 += fb.tie[1].is_some() as u64;
            }
            pair += 1;
        }
    }
    ensure!(pair == ra.pairs, "the files' blocks hold {} pairs, their headers {}", pair, ra.pairs);
    let mut rep = crate::json::J::obj();
    rep.set("format", "gl1seq-foot-compare/1")
        .set("old", pa.as_str())
        .set("new", pb.as_str())
        .set("old_format", if ra.v2 { "GL1FOOT2" } else { "GL1FOOT1" })
        .set("new_format", if rb.v2 { "GL1FOOT2" } else { "GL1FOOT1" })
        .set("pairs", pair)
        .set("pairs_with_report", reported)
        .set("differing_pairs", differ)
        .set("first_difference", first.map(|x| crate::json::J::from(x + 1)).unwrap_or(crate::json::J::Null))
        .set("new_ht5_reports", ht5)
        .set("new_ties_first_pass", tie1)
        .set("new_ties_rechaining_pass", tie2)
        .set("seconds", clock.s());
    if let Some(p) = report {
        crate::util::write_atomic(&p, rep.pretty().as_bytes())?;
    }
    println!("{}", rep.to_string());
    if differ > 0 {
        return Err(Error::check(format!("{} of {} pairs differ (first: pair {})", differ, pair, first.unwrap() + 1)));
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn roundtrip() {
        let dir = std::env::temp_dir().join(format!("gl1seq-foot-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let p = dir.join("x.foot");
        let p = p.to_str().unwrap();
        let mut w = FootWriter::create(p).unwrap();
        let mut all = Vec::new();
        for i in 0..(STRIDE * 2 + 5) {
            let f = match i % 6 {
                0 => Foot { report: false, ..Default::default() },
                1 => Foot { report: true, flags: HT_RECHAIN | HT_Z_SORT, best: None, best_none: false, kept: vec![(0, i as u32, i as u32 + 300)], ..Default::default() },
                2 => Foot { report: true, flags: 0, best: Some((1, 5, 400)), best_none: false, kept: vec![(1, 5, 400), (3, 4_000_000_000, 4_000_000_150)], ..Default::default() },
                3 => Foot { report: true, flags: HT_DUP_ANCHORS, best: None, best_none: true, kept: vec![], ..Default::default() },
                4 => Foot { report: true, flags: HT_DUP_ANCHORS | HT_RECHAIN, best: None, best_none: true, kept: vec![(2, 7, 9)], ht5: true, tie: [Some((0, i as u32)), Some((4_000_000_000, 4_000_000_001))] },
                _ => Foot { report: true, flags: 0, best: Some((0, 1, 2)), best_none: false, kept: vec![], ht5: true, tie: [None, None] },
            };
            w.push(&f).unwrap();
            all.push(f);
        }
        w.finish().unwrap();
        let mut r = FootReader::open(p).unwrap();
        assert_eq!(r.pairs, STRIDE * 2 + 5);
        let mut got = Vec::new();
        for _ in 0..3 {
            let b = r.next_block().unwrap();
            let mut pos = 0;
            while pos < b.len() {
                let mut f = Foot::default();
                decode(&b, &mut pos, &mut f).unwrap();
                got.push(f);
            }
        }
        assert_eq!(got, all);
        assert!(r.next_block().is_err());
        assert!(r.v2);
        std::fs::remove_dir_all(&dir).ok();
    }

    /// GL1FOOT1 records (4.1-5.0, n << 10 | flags) decode as before, without ties.
    #[test]
    fn reads_version_1_records() {
        let mut b = Vec::new();
        put_varint(&mut b, 2 << 10 | (HT_RECHAIN | HT_DUP_ANCHORS) as u64 | 1);
        for v in [0u64, 100, 50, 3, 7, 1] {
            put_varint(&mut b, v);
        }
        put_varint(&mut b, 4);
        let (mut pos, mut f) = (0usize, Foot::default());
        decode_v(&b, &mut pos, &mut f, false).unwrap();
        assert_eq!(f, Foot { report: true, flags: HT_RECHAIN | HT_DUP_ANCHORS, best: Some((0, 100, 150)), best_none: false, kept: vec![(3, 7, 8)], ht5: false, tie: [None, None] });
        decode_v(&b, &mut pos, &mut f, false).unwrap();
        assert!(!f.report && pos == b.len());
    }
}
