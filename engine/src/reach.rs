//! gl1seq reach: how far outside a calling tile the caller reads the reference (DESIGN §3.2,
//! `call/bcftools-mpileup/6`).
//!
//!   gl1seq reach --bam BAM --fasta REF.fa --tiles REF.tiles --out BAM.reach
//!        [--pad 1000] [--margin 250] [--cap 100000] [--threads N] [--report FILE]
//!   gl1seq reach ... --bai BAM.bai --callplan CALLPLAN.tsv --old-reach OLD.reach
//!        (after an update: reused tiles keep the old tile's entry, moved; only the tiles that
//!        were called again are read, through the index)
//!
//! `/4` and `/5` took a tile's calls to depend on the reference within `pad` of the tile. bcftools
//! 1.21's indel caller reads farther in two places (bam2bcf_indel.c), both at a column where a read
//! of the pileup has an insertion or a deletion:
//!
//! - `est_indelreg` (lines 87-98) sets the length of the record's REF allele. From the column it
//!   scans to the right for as long as the reference keeps the indel's period: +1 for a base equal
//!   to the unit, -10 otherwise, until the running score falls below zero or the sequence ends. For
//!   a deletion of l bases the unit is the l reference bases after the column; for an insertion it
//!   is the inserted consensus.
//! - `bcf_cgp_l_run` (lines 411-426) counts the homopolymer around the column, to both sides, until
//!   a base differs. The count sets the indel's sequencing quality.
//!
//! This command gives each tile the interval of the reference those scans can read, from the
//! records themselves: every insertion and deletion of every record, at the column before it, with
//! the length of the operation and of each run of operations of one kind that begins there
//! (htslib's pileup joins such runs). That is a superset of the columns and lengths the caller
//! sees, which come from the same CIGAR strings after its filters. For a deletion the scan is
//! bcftools' own, line for line. For an insertion the inserted consensus depends on which reads the
//! pileup holds, so the scan is bounded instead: no inserted sequence of that length can keep the
//! score at or above zero past the first prefix where even the best unit for that prefix cannot
//! (`ins_bound`). A tile whose interval leaves the tile by more than `margin` is written, with the
//! interval; `call-plan` reuses such a tile only when one copied piece holds the whole interval
//! (callplan.rs). A scan that runs more than `cap` bases past its tile is not followed further: the
//! tile's interval is taken to the end of the sequence.
//!
//! Format "gl1seq-reach/1": header lines "#key<TAB>value", then one line per listed tile:
//! name, tile start, tile end, reach start, reach end (0-based, half-open), indel columns.

use crate::bam;
use crate::bgzf::inflate_block;
use crate::json::J;
use crate::tiles::Tiles;
use crate::util::{le_i32, le_u32, le_u64, read_all, Args, Clock, Error, Result};
use std::collections::{HashMap, HashSet};
use std::fs::File;
use std::io::{Read, Seek, SeekFrom};

pub const FORMAT: &str = "#gl1seq-reach/1";

#[inline]
fn up(c: u8) -> u8 {
    c.to_ascii_uppercase()
}

/// bcftools 1.21 `est_indelreg` for a deletion of `l` bases at column `pos` (bam2bcf_indel.c:87):
/// (indelreg, the last index it read). `limit`: an index past which the scan is given up
/// (None when it ran past it).
pub fn del_scan(seq: &[u8], pos: usize, l: usize, limit: usize) -> Option<(usize, usize)> {
    let (mut max, mut max_i, mut score) = (0i64, pos, 0i64);
    let mut i = pos + 1;
    let mut j = 0usize;
    while i < seq.len() {
        if i > limit {
            return None;
        }
        score += if up(seq[i]) != up(seq[pos + 1 + j % l]) { -10 } else { 1 };
        if score < 0 {
            return Some((max_i - pos, i));
        }
        if max < score {
            max = score;
            max_i = i;
        }
        i += 1;
        j += 1;
    }
    Some((max_i - pos, seq.len().saturating_sub(1).max(pos)))
}

/// A bound on `est_indelreg` for any insertion of `l` bases at column `pos`: the last index a scan
/// with any inserted sequence can read. With unit u the score after m bases is (matches) - 10
/// (m - matches), and matches is at most the sum over the l residues of the count of the commonest
/// of A, C, G, T, N among the bases of that residue, so the score is at most 11 M(m) - 10 m; the
/// scan stops at the first m where its own score is negative, hence no later than the first m
/// where that bound is. None when it ran past `limit`.
pub fn ins_bound(seq: &[u8], pos: usize, l: usize, limit: usize, counts: &mut Vec<[u32; 5]>, best: &mut Vec<u32>) -> Option<usize> {
    counts.clear();
    counts.resize(l, [0u32; 5]);
    best.clear();
    best.resize(l, 0);
    let mut m_sum = 0i64;
    let mut i = pos + 1;
    let mut j = 0usize;
    while i < seq.len() {
        if i > limit {
            return None;
        }
        let b = match up(seq[i]) {
            b'A' => 0,
            b'C' => 1,
            b'G' => 2,
            b'T' => 3,
            b'N' => 4,
            _ => 5,
        };
        let r = j % l;
        if b < 5 {
            counts[r][b] += 1;
            if counts[r][b] > best[r] {
                best[r] = counts[r][b];
                m_sum += 1;
            }
        }
        if 11 * m_sum - 10 * (j as i64 + 1) < 0 {
            return Some(i);
        }
        i += 1;
        j += 1;
    }
    Some(seq.len().saturating_sub(1).max(pos))
}

/// bcftools 1.21 `bcf_cgp_l_run` at column `pos` (bam2bcf_indel.c:411): the first and the last
/// index it reads, (l_run, lo, hi). `lo_limit`, `hi_limit`: indexes past which a side is given up
/// (that side comes back as None).
pub fn l_run(seq: &[u8], pos: usize, lo_limit: usize, hi_limit: usize) -> (usize, Option<usize>, Option<usize>) {
    if pos + 1 >= seq.len() {
        return (1, Some(pos.min(seq.len().saturating_sub(1))), Some(seq.len().saturating_sub(1)));
    }
    let c = up(seq[pos + 1]);
    // seq_nt16_table gives 15 to N and to every letter that is no IUPAC code; a letter with
    // another code compares by that code. Comparing upper-case letters is the same test except
    // for U (T's code) and for '=' (0), which a reference does not hold next to T or alone.
    if !matches!(c, b'A' | b'C' | b'G' | b'T') && nt16(c) == 15 {
        return (1, Some(pos + 1), Some(pos + 1));
    }
    let code = nt16(c);
    let mut i = pos + 2;
    let mut hi = Some(seq.len() - 1);
    while i < seq.len() {
        if i > hi_limit {
            hi = None;
            break;
        }
        if nt16(seq[i]) != code {
            hi = Some(i);
            break;
        }
        i += 1;
    }
    let run_end = i;
    let mut lo = Some(0usize);
    let mut k = pos as i64;
    while k >= 0 {
        if (k as usize) < lo_limit {
            lo = None;
            break;
        }
        if nt16(seq[k as usize]) != code {
            lo = Some(k as usize);
            break;
        }
        k -= 1;
    }
    let run = run_end as i64 - (k + 1);
    (run.max(0) as usize, lo, hi)
}

/// htslib's seq_nt16_table for the letters a reference holds (others 15).
#[inline]
fn nt16(c: u8) -> u8 {
    match up(c) {
        b'=' => 0,
        b'A' => 1,
        b'C' => 2,
        b'M' => 3,
        b'G' => 4,
        b'R' => 5,
        b'S' => 6,
        b'V' => 7,
        b'T' | b'U' => 8,
        b'W' => 9,
        b'Y' => 10,
        b'H' => 11,
        b'K' => 12,
        b'D' => 13,
        b'B' => 14,
        _ => 15,
    }
}

/// The sequences of a plain FASTA file: name, where its bases begin and end in the file.
pub struct Fasta {
    path: String,
    pub seqs: Vec<(String, u64, u64)>,
    index: HashMap<String, usize>,
}

impl Fasta {
    pub fn open(path: &str) -> Result<Fasta> {
        let mut f = File::open(path).map_err(|e| Error::new(format!("cannot open {}: {}", path, e)))?;
        let mut head = [0u8; 2];
        let n = crate::util::read_full(&mut f, &mut head)?;
        ensure!(n == 2 && head[0] == b'>', "{} is not a plain FASTA file (reach reads the file bcftools reads)", path);
        f.seek(SeekFrom::Start(0))?;
        let mut seqs: Vec<(String, u64, u64)> = Vec::new();
        let mut buf = vec![0u8; 1 << 22];
        let mut off = 0u64;
        let mut at_line_start = true;
        let mut in_header = false;
        let mut name: Vec<u8> = Vec::new();
        loop {
            let n = crate::util::read_full(&mut f, &mut buf)?;
            if n == 0 {
                break;
            }
            let b = &buf[..n];
            let mut i = 0usize;
            while i < n {
                if in_header {
                    match b[i..].iter().position(|&c| c == b'\n') {
                        Some(k) => {
                            name.extend_from_slice(&b[i..i + k]);
                            let full = String::from_utf8_lossy(&name).into_owned();
                            let nm = full.split_whitespace().next().unwrap_or("").to_string();
                            seqs.push((nm, off + (i + k + 1) as u64, 0));
                            in_header = false;
                            at_line_start = true;
                            i += k + 1;
                        }
                        None => {
                            name.extend_from_slice(&b[i..]);
                            i = n;
                        }
                    }
                    continue;
                }
                if at_line_start && b[i] == b'>' {
                    if let Some(last) = seqs.last_mut() {
                        last.2 = off + i as u64;
                    }
                    in_header = true;
                    name.clear();
                    at_line_start = false;
                    i += 1;
                    continue;
                }
                // skip to the end of this line
                match b[i..].iter().position(|&c| c == b'\n') {
                    Some(k) => {
                        i += k + 1;
                        at_line_start = true;
                    }
                    None => {
                        i = n;
                        at_line_start = false;
                    }
                }
            }
            off += n as u64;
        }
        if let Some(last) = seqs.last_mut() {
            last.2 = off;
        }
        let mut index = HashMap::new();
        for (i, s) in seqs.iter().enumerate() {
            ensure!(index.insert(s.0.clone(), i).is_none(), "{}: two sequences named {}", path, s.0);
        }
        Ok(Fasta { path: path.to_string(), seqs, index })
    }

    /// The bases of a sequence (line ends removed, case kept).
    pub fn load(&self, name: &str) -> Result<Vec<u8>> {
        let &i = self.index.get(name).ok_or_else(|| Error::new(format!("{} has no sequence {}", self.path, name)))?;
        let (_, a, b) = &self.seqs[i];
        let mut f = File::open(&self.path)?;
        f.seek(SeekFrom::Start(*a))?;
        let mut raw = vec![0u8; (*b - *a) as usize];
        f.read_exact(&mut raw)?;
        let mut w = 0usize;
        for r in 0..raw.len() {
            let c = raw[r];
            if c != b'\n' && c != b'\r' {
                raw[w] = c;
                w += 1;
            }
        }
        raw.truncate(w);
        Ok(raw)
    }
}

/// The reach file: per sequence, tile (start, end) -> reach (start, end).
pub struct Reach {
    pub margin: u64,
    pub by_seq: HashMap<String, HashMap<(u64, u64), (u64, u64, u64)>>,
    pub tiles_sha256: String,
}

impl Reach {
    pub fn load(path: &str) -> Result<Reach> {
        let text = String::from_utf8(read_all(path)?).map_err(|_| Error::new(format!("{} is not text", path)))?;
        let mut it = text.lines();
        ensure!(it.next() == Some(FORMAT), "{} is not a {} file", path, &FORMAT[1..]);
        let mut margin: Option<u64> = None;
        let mut tiles_sha256 = String::new();
        let mut by_seq: HashMap<String, HashMap<(u64, u64), (u64, u64, u64)>> = HashMap::new();
        for line in it {
            if let Some(h) = line.strip_prefix('#') {
                let f: Vec<&str> = h.split('\t').collect();
                if f.len() == 2 && f[0] == "margin" {
                    margin = Some(f[1].parse().map_err(|_| Error::new("bad margin in the reach file"))?);
                }
                if f.len() == 2 && f[0] == "tiles_sha256" {
                    tiles_sha256 = f[1].to_string();
                }
                continue;
            }
            let f: Vec<&str> = line.split('\t').collect();
            ensure!(f.len() >= 5, "{}: bad line {}", path, line);
            let n = |x: &str| -> Result<u64> { x.parse().map_err(|_| Error::new(format!("{}: bad number in {}", path, line))) };
            let (s, e, a, b) = (n(f[1])?, n(f[2])?, n(f[3])?, n(f[4])?);
            let sites = if f.len() > 5 { n(f[5])? } else { 0 };
            ensure!(a <= s && e <= b && s < e, "{}: a reach that does not hold its tile: {}", path, line);
            ensure!(by_seq.entry(f[0].to_string()).or_default().insert((s, e), (a, b, sites)).is_none(), "{}: a tile twice: {}", path, line);
        }
        Ok(Reach { margin: margin.ok_or_else(|| Error::new(format!("{} names no margin", path)))?, by_seq, tiles_sha256 })
    }

    /// The interval a tile's calls read, when it leaves the tile by more than the margin.
    #[inline]
    pub fn get(&self, name: &str, s: u64, e: u64) -> Option<(u64, u64)> {
        self.by_seq.get(name).and_then(|m| m.get(&(s, e)).map(|x| (x.0, x.1)))
    }

    #[inline]
    fn entry(&self, name: &str, s: u64, e: u64) -> Option<(u64, u64, u64)> {
        self.by_seq.get(name).and_then(|m| m.get(&(s, e)).copied())
    }
}

/// One tile's interval while records are read.
#[derive(Clone, Copy)]
struct Acc {
    lo: u64,
    hi: u64,
    sites: u32,
    sat_lo: bool,
    sat_hi: bool,
}

struct Scanner<'a> {
    tiles: &'a [(u64, u64)],
    acc: Vec<Acc>,
    seq: Vec<u8>,
    cap: u64,
    seen: HashSet<(u32, i32)>,
    seen_col: HashSet<u32>,
    counts: Vec<[u32; 5]>,
    best: Vec<u32>,
    pub n_types: u64,
    pub n_cols: u64,
    pub n_scans: u64,
    pub scan_bases: u64,
    pub saturated: u64,
    /// when set, only these tiles are followed (the others' records are passed by)
    only: Option<Vec<bool>>,
}

impl<'a> Scanner<'a> {
    fn new(tiles: &'a [(u64, u64)], seq: Vec<u8>, cap: u64) -> Scanner<'a> {
        let acc = tiles.iter().map(|&(s, e)| Acc { lo: s, hi: e, sites: 0, sat_lo: false, sat_hi: false }).collect();
        Scanner { tiles, acc, seq, cap, seen: HashSet::new(), seen_col: HashSet::new(), counts: Vec::new(), best: Vec::new(),
                  n_types: 0, n_cols: 0, n_scans: 0, scan_bases: 0, saturated: 0, only: None }
    }

    #[inline]
    fn tile_of(&self, c: u64) -> Option<usize> {
        let i = self.tiles.partition_point(|t| t.1 <= c);
        if i < self.tiles.len() && self.tiles[i].0 <= c {
            Some(i)
        } else {
            None
        }
    }

    /// An indel of signed length `len` (insertion > 0, deletion < 0) at column `c`.
    fn site(&mut self, c: u64, len: i64) {
        if len == 0 || c >= self.seq.len() as u64 {
            return;
        }
        let t = match self.tile_of(c) {
            Some(t) => t,
            None => return,
        };
        if let Some(o) = &self.only {
            if !o[t] {
                return;
            }
        }
        let n = self.seq.len() as u64;
        let (ts, te) = self.tiles[t];
        if self.seen_col.insert(c as u32) {
            self.n_cols += 1;
            self.acc[t].sites += 1;
            let lo_limit = ts.saturating_sub(self.cap) as usize;
            let hi_limit = (te + self.cap).min(n) as usize;
            let a = self.acc[t];
            let (_, lo, hi) = l_run(&self.seq, c as usize, if a.sat_lo { c as usize } else { lo_limit }, if a.sat_hi { c as usize + 2 } else { hi_limit });
            let x = &mut self.acc[t];
            match lo {
                Some(v) => x.lo = x.lo.min(v as u64),
                None if !x.sat_lo => {
                    x.sat_lo = true;
                    x.lo = 0;
                    self.saturated += 1;
                }
                None => {}
            }
            match hi {
                Some(v) => x.hi = x.hi.max(v as u64 + 1),
                None if !x.sat_hi => {
                    x.sat_hi = true;
                    x.hi = n;
                    self.saturated += 1;
                }
                None => {}
            }
        }
        let key = (c as u32, len.clamp(i32::MIN as i64, i32::MAX as i64) as i32);
        if !self.seen.insert(key) {
            return;
        }
        self.n_types += 1;
        if self.acc[t].sat_hi {
            return;
        }
        let limit = (te + self.cap).min(n) as usize;
        self.n_scans += 1;
        let l = len.unsigned_abs() as usize;
        let last = if len < 0 { del_scan(&self.seq, c as usize, l, limit).map(|x| x.1) } else { ins_bound(&self.seq, c as usize, l, limit, &mut self.counts, &mut self.best) };
        let x = &mut self.acc[t];
        match last {
            Some(v) => {
                self.scan_bases += (v as u64).saturating_sub(c);
                x.hi = x.hi.max((v as u64 + 1).min(n));
            }
            None => {
                self.scan_bases += limit as u64 - c.min(limit as u64);
                x.sat_hi = true;
                x.hi = n;
                self.saturated += 1;
            }
        }
    }

    /// Every insertion and deletion of a record: the column before it, its length and the length
    /// of each run of operations of its kind that begins there (insertions also across pads).
    /// `r` is a record with its block_size.
    fn record(&mut self, r: &[u8]) {
        let pos = bam::pos(r);
        if bam::flag(r) & 4 != 0 || bam::ref_id(r) < 0 || pos < 0 {
            return;
        }
        let cig = bam::cigar(r);
        let n = cig.len() / 4;
        let mut rp = pos as i64;
        for k in 0..n {
            let v = le_u32(&cig[4 * k..]);
            let (op, ln) = (v & 15, v >> 4);
            if (op == 1 || op == 2) && rp > pos as i64 {
                let mut sum = 0i64;
                for k2 in k..n {
                    let v2 = le_u32(&cig[4 * k2..]);
                    let (op2, l2) = (v2 & 15, v2 >> 4);
                    if op2 == op {
                        sum += l2 as i64;
                        self.site((rp - 1) as u64, if op == 1 { sum } else { -sum });
                    } else if !(op == 1 && op2 == 6) {
                        break;
                    }
                }
            }
            if matches!(op, 0 | 2 | 3 | 7 | 8) {
                rp += ln as i64;
            }
        }
    }
}

struct Totals {
    records: u64,
    cols: u64,
    types: u64,
    scans: u64,
    scan_bases: u64,
    saturated: u64,
    tiles: u64,
    listed: u64,
    beyond_pad: u64,
    widest: (u64, String),
}

fn flush(nm: &str, len: u64, sc: Scanner, margin: u64, pad: u64, text: &mut String, t: &mut Totals) {
    t.cols += sc.n_cols;
    t.types += sc.n_types;
    t.scans += sc.n_scans;
    t.scan_bases += sc.scan_bases;
    t.saturated += sc.saturated;
    for (i, &(s, e)) in sc.tiles.iter().enumerate() {
        if let Some(o) = &sc.only {
            if !o[i] {
                continue;
            }
        }
        let a = sc.acc[i];
        let out = (s - a.lo).max(a.hi - e);
        if out > t.widest.0 {
            t.widest = (out, format!("{}:{}-{}", nm, s, e));
        }
        if a.lo + pad < s || a.hi > (e + pad).min(len) {
            t.beyond_pad += 1;
        }
        if a.lo + margin < s || a.hi > e + margin {
            text.push_str(&format!("{}\t{}\t{}\t{}\t{}\t{}\n", nm, s, e, a.lo, a.hi, a.sites));
            t.listed += 1;
        }
    }
}

/// The linear index of a BAI file: per reference, the smallest virtual offset of a record that
/// overlaps each 16-kb window (htslib fills an empty window from the next one).
fn bai_linear(path: &str) -> Result<Vec<Vec<u64>>> {
    let b = read_all(path)?;
    ensure!(b.len() >= 8 && &b[..4] == b"BAI\x01", "{} is not a BAI index", path);
    let n_ref = le_i32(&b[4..]) as usize;
    let mut p = 8usize;
    let mut out = Vec::with_capacity(n_ref);
    let need = |p: usize, n: usize| -> Result<()> {
        ensure!(p + n <= b.len(), "{} is truncated", path);
        Ok(())
    };
    for _ in 0..n_ref {
        need(p, 4)?;
        let n_bin = le_i32(&b[p..]) as usize;
        p += 4;
        for _ in 0..n_bin {
            need(p, 8)?;
            let n_chunk = le_i32(&b[p + 4..]) as usize;
            p += 8;
            need(p, 16 * n_chunk)?;
            p += 16 * n_chunk;
        }
        need(p, 4)?;
        let n_intv = le_i32(&b[p..]) as usize;
        p += 4;
        need(p, 8 * n_intv)?;
        out.push((0..n_intv).map(|i| le_u64(&b[p + 8 * i..])).collect());
        p += 8 * n_intv;
    }
    Ok(out)
}

/// Records of a BAM file from a virtual offset on, block by block.
struct Seeker {
    f: File,
    path: String,
    buf: Vec<u8>,
    pos: usize,
    next_block: u64,
    eof: bool,
}

impl Seeker {
    fn open(path: &str) -> Result<Seeker> {
        Ok(Seeker { f: File::open(path).map_err(|e| Error::new(format!("cannot open {}: {}", path, e)))?, path: path.to_string(), buf: Vec::new(), pos: 0, next_block: 0, eof: false })
    }

    fn seek(&mut self, voff: u64) -> Result<()> {
        self.buf.clear();
        self.next_block = voff >> 16;
        self.eof = false;
        self.fill()?;
        self.pos = (voff & 0xffff) as usize;
        ensure!(self.pos <= self.buf.len(), "{}: a virtual offset past its block", self.path);
        Ok(())
    }

    fn fill(&mut self) -> Result<()> {
        let mut head = [0u8; 18];
        self.f.seek(SeekFrom::Start(self.next_block))?;
        let n = crate::util::read_full(&mut self.f, &mut head)?;
        if n == 0 {
            self.eof = true;
            return Ok(());
        }
        ensure!(n == 18 && head[0] == 31 && head[1] == 139 && head[12] == b'B' && head[13] == b'C', "{}: no BGZF block at offset {}", self.path, self.next_block);
        let bsize = u16::from_le_bytes([head[16], head[17]]) as usize + 1;
        let mut block = vec![0u8; bsize];
        block[..18].copy_from_slice(&head);
        self.f.read_exact(&mut block[18..])?;
        inflate_block(&block, &mut self.buf)?;
        self.next_block += bsize as u64;
        Ok(())
    }

    /// The next record (with its block_size), or None at the end of the file.
    fn next(&mut self, out: &mut Vec<u8>) -> Result<bool> {
        loop {
            if self.pos + 4 <= self.buf.len() {
                let bs = le_u32(&self.buf[self.pos..]) as usize;
                ensure!(bs >= 32, "{}: corrupt BAM record", self.path);
                if self.pos + 4 + bs <= self.buf.len() {
                    out.clear();
                    out.extend_from_slice(&self.buf[self.pos..self.pos + 4 + bs]);
                    self.pos += 4 + bs;
                    return Ok(true);
                }
            }
            if self.eof {
                return Ok(false);
            }
            if self.pos > 0 {
                self.buf.drain(..self.pos);
                self.pos = 0;
            }
            let before = self.buf.len();
            self.fill()?;
            if self.eof && self.buf.len() == before {
                ensure!(self.buf.is_empty(), "{}: the file ends inside a record", self.path);
                return Ok(false);
            }
        }
    }
}


pub fn main(a: &Args) -> Result<()> {
    let clock = Clock::start();
    let bam_path = a.req("bam")?;
    let fasta = a.req("fasta")?;
    let tiles_path = a.req("tiles")?;
    let out = a.req("out")?;
    let pad: u64 = a.num("pad", 1000)?;
    let margin: u64 = a.num("margin", 250)?;
    let cap: u64 = a.num("cap", 100_000)?;
    let report = a.opt("report");
    let bai = a.opt("bai");
    let callplan = a.opt("callplan");
    let old_reach = a.opt("old-reach");
    let threads = crate::util::threads(a)?;
    a.finish()?;
    ensure!(margin <= pad, "reach: --margin must not exceed --pad");
    let incremental = callplan.is_some();
    ensure!(incremental == bai.is_some() && incremental == old_reach.is_some(), "reach: --callplan, --bai and --old-reach go together");
    let tiles = Tiles::load(&tiles_path)?;
    let tiles_sha = crate::hash::sha256_file(&tiles_path)?;
    let fa = Fasta::open(&fasta)?;
    let tile_ix: HashMap<&str, usize> = tiles.seqs.iter().enumerate().map(|(i, s)| (s.0.as_str(), i)).collect();
    let mut text = String::new();
    text.push_str(&format!("{}\n#margin\t{}\n#cap\t{}\n#tiles_sha256\t{}\n", FORMAT, margin, cap, tiles_sha));
    let mut t = Totals { records: 0, cols: 0, types: 0, scans: 0, scan_bases: 0, saturated: 0, tiles: 0, listed: 0, beyond_pad: 0, widest: (0, String::new()) };
    let (mut carried, mut read_tiles) = (0u64, 0u64);
    if !incremental {
        let mut rd = bam::Reader::open(&bam_path, threads)?;
        let refs = rd.header.refs.clone();
        let mut batch = bam::Batch::default();
        let mut cur: Option<(usize, Scanner)> = None;
        let mut done: HashSet<usize> = HashSet::new();
        let mut parts: HashMap<usize, String> = HashMap::new();
        loop {
            rd.next_batch(8 << 20, &mut batch)?;
            if batch.is_empty() {
                break;
            }
            for i in 0..batch.len() {
                let r = batch.rec(i);
                t.records += 1;
                let tid = bam::ref_id(r);
                if tid < 0 || bam::flag(r) & 4 != 0 {
                    continue;
                }
                let tid = tid as usize;
                if cur.as_ref().map(|c| c.0 != tid).unwrap_or(true) {
                    if let Some((old_tid, sc)) = cur.take() {
                        let mut part = String::new();
                        flush(&refs[old_tid].0, refs[old_tid].1 as u64, sc, margin, pad, &mut part, &mut t);
                        parts.insert(old_tid, part);
                        done.insert(old_tid);
                    }
                    ensure!(tid < refs.len(), "{}: a record on reference {} of {}", bam_path, tid, refs.len());
                    ensure!(!done.contains(&tid), "{} is not sorted by coordinate (reference {} twice)", bam_path, refs[tid].0);
                    let nm = &refs[tid].0;
                    let &ti = tile_ix.get(nm.as_str()).ok_or_else(|| Error::new(format!("{} has no tiles for {}", tiles_path, nm)))?;
                    let seq = fa.load(nm)?;
                    ensure!(seq.len() as u64 == refs[tid].1 as u64 && tiles.seqs[ti].1 == seq.len() as u64, "{}: {} has {} bases in the FASTA, {} in the BAM header and {} in the tiles", fasta, nm, seq.len(), refs[tid].1, tiles.seqs[ti].1);
                    cur = Some((tid, Scanner::new(&tiles.seqs[ti].2, seq, cap)));
                }
                cur.as_mut().unwrap().1.record(r);
            }
        }
        if let Some((old_tid, sc)) = cur.take() {
            let mut part = String::new();
            flush(&refs[old_tid].0, refs[old_tid].1 as u64, sc, margin, pad, &mut part, &mut t);
            parts.insert(old_tid, part);
        }
        // in the order of the tiles file
        let by_name: HashMap<&str, usize> = refs.iter().enumerate().map(|(i, r)| (r.0.as_str(), i)).collect();
        for (nm, _, v) in &tiles.seqs {
            t.tiles += v.len() as u64;
            if let Some(p) = by_name.get(nm.as_str()).and_then(|i| parts.get(i)) {
                text.push_str(p);
            }
        }
    } else {
        let old = Reach::load(old_reach.as_ref().unwrap())?;
        ensure!(old.margin == margin, "reach: the old reach file has margin {}, this run {}", old.margin, margin);
        let lin = bai_linear(bai.as_ref().unwrap())?;
        let hdr = bam::Reader::open(&bam_path, 1)?.header;
        let cp = String::from_utf8(read_all(callplan.as_ref().unwrap())?).map_err(|_| Error::new("the call plan is not text"))?;
        // per sequence, in the order of the tiles: the decision of each tile
        let mut dec: HashMap<&str, Vec<(u64, u64, Option<(u64, u64)>)>> = HashMap::new();
        for line in cp.lines() {
            let f: Vec<&str> = line.split('\t').collect();
            ensure!(f.len() >= 6, "bad call plan line {}", line);
            let n = |x: &str| -> Result<u64> { x.parse().map_err(|_| Error::new(format!("bad number in the call plan: {}", line))) };
            let src = if f[3] == "call" { None } else { Some((n(f[4])?, n(f[5])?)) };
            dec.entry(f[0]).or_default().push((n(f[1])?, n(f[2])?, src));
        }
        let mut sk = Seeker::open(&bam_path)?;
        let mut rec: Vec<u8> = Vec::new();
        for (nm, len, v) in &tiles.seqs {
            t.tiles += v.len() as u64;
            let d = dec.get(nm.as_str()).ok_or_else(|| Error::new(format!("the call plan has no tiles for {}", nm)))?;
            ensure!(d.len() == v.len() && d.iter().zip(v.iter()).all(|(x, y)| (x.0, x.1) == *y), "the call plan's tiles of {} are not the tiles file's", nm);
            let called: Vec<bool> = d.iter().map(|x| x.2.is_none()).collect();
            let any = called.iter().any(|&x| x);
            let tid = hdr.tid(nm).ok_or_else(|| Error::new(format!("{} has no reference {}", bam_path, nm)))?;
            let mut sc_text = String::new();
            let mut lines: Vec<(u64, String)> = Vec::new();
            // reused tiles: the old tile's entry, moved with the tile
            for &(s2, e2, src) in d.iter() {
                if let Some((s, e)) = src {
                    if let Some((lo, hi, sites)) = old.entry(nm, s, e) {
                        // call-plan reused the tile only with its whole interval inside one piece,
                        // so the interval moves with the tile
                        let d = s2 as i64 - s as i64;
                        ensure!(lo as i64 + d >= 0 && (hi as i64 + d) as u64 <= *len, "the call plan reuses {}:{}-{} although its reach {}-{} does not move with it", nm, s, e, lo, hi);
                        let (nlo, nhi) = ((lo as i64 + d) as u64, (hi as i64 + d) as u64);
                        lines.push((s2, format!("{}\t{}\t{}\t{}\t{}\t{}\n", nm, s2, e2, nlo, nhi, sites)));
                        carried += 1;
                        t.listed += 1;
                        if nlo + pad < s2 || nhi > (e2 + pad).min(*len) {
                            t.beyond_pad += 1;
                        }
                    }
                }
            }
            if any {
                let seq = fa.load(nm)?;
                ensure!(seq.len() as u64 == *len, "{}: {} has {} bases, its tiles {}", fasta, nm, seq.len(), len);
                let mut sc = Scanner::new(v, seq, cap);
                sc.only = Some(called.clone());
                let li = lin.get(tid).cloned().unwrap_or_default();
                let mut i = 0usize;
                while i < v.len() {
                    if !called[i] {
                        i += 1;
                        continue;
                    }
                    // a run of called tiles is read once
                    let mut j = i;
                    while j + 1 < v.len() && called[j + 1] {
                        j += 1;
                    }
                    read_tiles += (j - i + 1) as u64;
                    let (s, e) = (v[i].0, v[j].1);
                    let w = (s >> 14) as usize;
                    if w < li.len() && li[w] != 0 {
                        sk.seek(li[w])?;
                        while sk.next(&mut rec)? {
                            let r = &rec[..];
                            let rt = bam::ref_id(r);
                            if rt != tid as i32 || bam::pos(r) as i64 >= e as i64 {
                                break;
                            }
                            t.records += 1;
                            if (bam::pos(r) as u64 + bam::ref_len(r).max(1)) > s {
                                sc.record(r);
                            }
                        }
                    }
                    i = j + 1;
                }
                let mut part = String::new();
                flush(nm, *len, sc, margin, pad, &mut part, &mut t);
                for l in part.lines() {
                    let s: u64 = l.split('\t').nth(1).unwrap().parse().unwrap();
                    lines.push((s, format!("{}\n", l)));
                }
            }
            lines.sort();
            for (_, l) in lines {
                sc_text.push_str(&l);
            }
            text.push_str(&sc_text);
        }
    }
    crate::util::write_atomic(&out, text.as_bytes())?;
    let mut rep = J::obj();
    rep.set("format", &FORMAT[1..])
        .set("semantics", "call/bcftools-mpileup/6")
        .set("mode", if incremental { "called tiles through the index" } else { "every record" })
        .set("records_read", t.records)
        .set("indel_columns", t.cols)
        .set("indel_types", t.types)
        .set("scans", t.scans)
        .set("scanned_bases", t.scan_bases)
        .set("tiles", t.tiles)
        .set("tiles_listed", t.listed)
        .set("tiles_reaching_beyond_pad", t.beyond_pad)
        .set("tiles_read", read_tiles)
        .set("entries_carried", carried)
        .set("sides_cut_at_cap", t.saturated)
        .set("widest_reach_beyond_a_tile", t.widest.0)
        .set("widest_tile", t.widest.1.as_str())
        .set("pad", pad)
        .set("margin", margin)
        .set("cap", cap)
        .set("tiles_sha256", tiles_sha.as_str())
        .set("seconds", clock.s());
    if let Some(p) = report {
        crate::util::write_atomic(&p, rep.pretty().as_bytes())?;
    }
    println!("{}", rep.to_string());
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn lcg(seed: &mut u64) -> u64 {
        *seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        *seed >> 33
    }

    fn random_seq(seed: &mut u64, n: usize) -> Vec<u8> {
        (0..n).map(|_| b"ACGT"[(lcg(seed) % 4) as usize]).collect()
    }

    /// est_indelreg written as the C reads, on a NUL-terminated copy.
    fn est_indelreg_c(pos: usize, r: &[u8], l: usize, ins4: Option<&[u8]>) -> (usize, usize) {
        let mut z = r.to_vec();
        z.push(0);
        let (mut max, mut max_i, mut score) = (0i64, pos, 0i64);
        let (mut i, mut j) = (pos + 1, 0usize);
        while z[i] != 0 {
            let miss = match ins4 {
                Some(s) => up(z[i]) != b"ACGTN"[s[j % l] as usize],
                None => up(z[i]) != up(z[pos + 1 + j % l]),
            };
            score += if miss { -10 } else { 1 };
            if score < 0 {
                break;
            }
            if max < score {
                max = score;
                max_i = i;
            }
            i += 1;
            j += 1;
        }
        (max_i - pos, i.min(r.len() - 1))
    }

    #[test]
    fn deletion_scan_is_bcftools_scan() {
        let mut seed = 7u64;
        for round in 0..400 {
            let mut s = random_seq(&mut seed, 300);
            let unit = random_seq(&mut seed, 1 + (round % 9));
            let mut arr: Vec<u8> = Vec::new();
            while arr.len() < 900 {
                arr.extend_from_slice(&unit);
            }
            for k in 0..arr.len() {
                if lcg(&mut seed) % 40 == 0 {
                    arr[k] = b"ACGT"[(lcg(&mut seed) % 4) as usize];
                }
            }
            s.extend_from_slice(&arr);
            s.extend(random_seq(&mut seed, 300));
            if round % 5 == 0 {
                for c in s.iter_mut() {
                    if lcg(&mut seed) % 3 == 0 {
                        *c = c.to_ascii_lowercase();
                    }
                }
            }
            for _ in 0..20 {
                let pos = (lcg(&mut seed) % (s.len() as u64 - 2)) as usize;
                let l = 1 + (lcg(&mut seed) % 12) as usize;
                if pos + 1 + l > s.len() {
                    continue;
                }
                let want = est_indelreg_c(pos, &s, l, None);
                assert_eq!(del_scan(&s, pos, l, usize::MAX), Some(want));
                // a limit below the last index read gives the scan up; at or above it, not
                assert_eq!(del_scan(&s, pos, l, want.1), Some(want));
                if want.1 > pos + 1 && want.1 < s.len() - 1 {
                    assert_eq!(del_scan(&s, pos, l, want.1 - 1), None);
                }
            }
        }
    }

    #[test]
    fn insertion_bound_holds_for_every_unit_tried() {
        let mut seed = 11u64;
        let (mut counts, mut best) = (Vec::new(), Vec::new());
        let mut tight = 0u32;
        for round in 0..300 {
            let mut s = random_seq(&mut seed, 200);
            let l = 1 + (round % 7);
            let unit = random_seq(&mut seed, l);
            let mut arr: Vec<u8> = Vec::new();
            while arr.len() < 700 {
                arr.extend_from_slice(&unit);
            }
            for k in 0..arr.len() {
                if lcg(&mut seed) % 30 == 0 {
                    arr[k] = b"ACGTN"[(lcg(&mut seed) % 5) as usize];
                }
            }
            s.extend_from_slice(&arr);
            s.extend(random_seq(&mut seed, 200));
            for _ in 0..10 {
                let pos = 150 + (lcg(&mut seed) % 120) as usize;
                let bound = ins_bound(&s, pos, l, usize::MAX, &mut counts, &mut best).unwrap();
                // the reference's own unit after the column, the array's unit in every rotation, random units
                let mut units: Vec<Vec<u8>> = vec![s[pos + 1..pos + 1 + l].to_vec()];
                for rot in 0..l {
                    units.push((0..l).map(|k| unit[(k + rot) % l]).collect());
                }
                for _ in 0..6 {
                    units.push(random_seq(&mut seed, l));
                }
                for u in units {
                    let ins4: Vec<u8> = u.iter().map(|&c| b"ACGTN".iter().position(|&x| x == up(c)).unwrap() as u8).collect();
                    let (_, last) = est_indelreg_c(pos, &s, l, Some(&ins4));
                    assert!(last <= bound, "a scan read index {} past the bound {}", last, bound);
                    if last == bound {
                        tight += 1;
                    }
                }
            }
        }
        assert!(tight > 100, "the bound is never reached ({})", tight);
    }

    #[test]
    fn homopolymer_run_is_bcftools_run() {
        fn c_run(r: &[u8], pos: usize) -> (usize, usize, usize) {
            let c = nt16(r[pos + 1]);
            if c == 15 {
                return (1, pos + 1, pos + 1);
            }
            let mut i = pos + 2;
            while i < r.len() && nt16(r[i]) == c {
                i += 1;
            }
            let hi = i.min(r.len() - 1);
            let run_end = i;
            let mut k = pos as i64;
            while k >= 0 && nt16(r[k as usize]) == c {
                k -= 1;
            }
            ((run_end as i64 - (k + 1)) as usize, k.max(0) as usize, hi)
        }
        let mut seed = 5u64;
        for _ in 0..300 {
            let mut s: Vec<u8> = Vec::new();
            while s.len() < 400 {
                let b = b"ACGTNacgtn"[(lcg(&mut seed) % 10) as usize];
                let n = 1 + (lcg(&mut seed) % 30) as usize;
                s.extend(std::iter::repeat(b).take(n));
            }
            for pos in 0..s.len() - 1 {
                let (run, lo, hi) = l_run(&s, pos, 0, usize::MAX);
                let want = c_run(&s, pos);
                assert_eq!((run, lo.unwrap(), hi.unwrap()), want, "column {}", pos);
            }
        }
    }

    #[test]
    fn linear_index_and_reach_file_round_trip() {
        let dir = std::env::temp_dir().join(format!("gl1seq-reach-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let p = dir.join("x.reach");
        std::fs::write(&p, format!("{}\n#margin\t250\n#cap\t100000\n#tiles_sha256\tab\nchr1\t100\t200\t0\t900\t3\n", FORMAT)).unwrap();
        let r = Reach::load(p.to_str().unwrap()).unwrap();
        assert_eq!(r.margin, 250);
        assert_eq!(r.get("chr1", 100, 200), Some((0, 900)));
        assert_eq!(r.get("chr1", 100, 201), None);
        std::fs::write(&p, format!("{}\n#margin\t250\nchr1\t100\t200\t150\t900\t3\n", FORMAT)).unwrap();
        assert!(Reach::load(p.to_str().unwrap()).is_err());
        std::fs::remove_dir_all(&dir).unwrap();
    }
}
