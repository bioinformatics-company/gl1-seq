//! `merge --out-format bam`: the merged records written as a BGZF BAM file with its BAI index by
//! the engine (DESIGN §4.5), instead of an uncompressed stream for `samtools view -b`.
//!
//! samtools compresses every block of the output again, although on a coordinate-preserving
//! update almost all of them hold exactly the old BAM's records (on NA12878 under FixItFelix,
//! compression was 4,730 of the merge step's 6,200 CPU-seconds after the re-mapping). Here an old
//! BGZF block is copied as it is when the records the merge writes include all of its records,
//! unchanged, one after the other, and nothing between them; it then starts a new output block,
//! and its compressed bytes are the old ones. Records that are not part of such a run go into new
//! blocks filled as htslib fills them (a record never crosses a block unless it is longer than a
//! block), compressed by worker threads and checked (deflate.rs). The index is built from the
//! records' virtual offsets in the new file as `samtools index` builds it (bai.rs).
//!
//! The decision needs no trust in the merge: a record is offered with the position of its bytes
//! in the old BAM's decompressed stream only when those bytes are the record it writes, and the
//! writer checks the positions follow each other exactly from the block's first byte to its last.

use crate::bai::Bai;
use crate::deflate::{Encoder, BGZF_EOF, BGZF_MAX_INPUT};
use crate::util::{le_u16, le_u32, Error, Result};
use std::collections::BTreeMap;
use std::fs::File;
use std::io::{BufReader, BufWriter, Read, Write};
use std::sync::mpsc::{sync_channel, Receiver, SyncSender};
use std::sync::{Arc, Mutex};
use std::thread::JoinHandle;

/// Not a position in the old BAM: the record's bytes are new.
pub const NEW: u64 = u64::MAX;

/// One record's index fields and its place in its unit's decompressed bytes.
#[derive(Clone, Copy)]
struct Entry {
    within: u32,
    len: u32,
    tid: i32,
    beg: i64,
    end: i64,
    mapped: bool,
}

fn entry(rec: &[u8], within: usize) -> Entry {
    let tid = le_u32(&rec[4..]) as i32;
    let beg = le_u32(&rec[8..]) as i32 as i64;
    let flag = le_u16(&rec[18..]);
    let lname = rec[12] as usize;
    let ncig = le_u16(&rec[16..]) as usize;
    let mut rlen: i64 = 0;
    if flag & 4 == 0 {
        let c0 = 36 + lname;
        for i in 0..ncig {
            let op = le_u32(&rec[c0 + 4 * i..]);
            // M, D, N, =, X consume the reference
            if matches!(op & 0xf, 0 | 2 | 3 | 7 | 8) {
                rlen += (op >> 4) as i64;
            }
        }
    }
    if rlen == 0 {
        rlen = 1;
    }
    Entry { within: within as u32, len: rec.len() as u32, tid, beg, end: beg + rlen, mapped: flag & 4 == 0 }
}

/// A raw BGZF member of the old BAM and where its decompressed bytes sit in the stream.
struct RawBlock {
    raw: Vec<u8>,
    uoff: u64,
    isize: u64,
}

/// The old BAM's members, read in order straight from the file (not decompressed).
struct OldBlocks {
    f: BufReader<File>,
    uoff: u64,
    label: String,
}

impl OldBlocks {
    fn next(&mut self) -> Result<Option<RawBlock>> {
        loop {
            let mut h = [0u8; 18];
            match self.f.read(&mut h[..1])? {
                0 => return Ok(None),
                _ => self.f.read_exact(&mut h[1..])?,
            }
            if h[0] != 0x1f || h[1] != 0x8b || h[3] & 4 == 0 || le_u16(&h[10..]) != 6 || h[12] != b'B' || h[13] != b'C' {
                return Err(Error::new(format!("{}: not a BGZF member at decompressed offset {}", self.label, self.uoff)));
            }
            let bsize = le_u16(&h[16..]) as usize + 1;
            let mut raw = vec![0u8; bsize];
            raw[..18].copy_from_slice(&h);
            self.f.read_exact(&mut raw[18..])?;
            let isize = le_u32(&raw[bsize - 4..]) as u64;
            let b = RawBlock { raw, uoff: self.uoff, isize };
            self.uoff += isize;
            if isize > 0 {
                return Ok(Some(b));
            }
        }
    }
}

enum Kind {
    Raw(Vec<u8>),
    Enc(Vec<u8>),
}

struct Unit {
    seq: u64,
    kind: Kind,
    isize: u32,
    idx: Vec<Entry>,
    header: bool,
}

struct Done {
    seq: u64,
    bytes: Vec<u8>,
    isize: u32,
    idx: Vec<Entry>,
    header: bool,
}

/// The candidate: an old block whose records have come so far, in order.
struct Cand {
    block: RawBlock,
    next: u64,
    idx: Vec<Entry>,
}

#[derive(Default, Clone, Copy)]
pub struct BamOutStats {
    pub blocks_copied: u64,
    pub blocks_written: u64,
    pub bytes_copied: u64,
    pub bytes_written: u64,
    pub records: u64,
    pub records_in_copied_blocks: u64,
    pub deflate_fallbacks: u64,
    pub file_bytes: u64,
}

pub struct BamOut {
    old: Option<OldBlocks>,
    cur: Option<RawBlock>,
    cand: Option<Cand>,
    pend: Vec<u8>,
    pend_idx: Vec<Entry>,
    seq: u64,
    tx: Option<SyncSender<Unit>>,
    workers: Vec<JoinHandle<u64>>,
    output: Option<JoinHandle<Result<(u64, Option<Vec<u8>>)>>>,
    st: BamOutStats,
    // written as PATH.tmp and renamed by finish(): a run that stops leaves no BAM or index
    out: String,
    index: Option<String>,
}

/// Where the output thread announces finished sequences (5.7, `merge --ready DIR`): DIR/stream.bam
/// is a hard link to the BAM being written (it stays valid when the file is renamed at the end).
/// Once every record of sequences 0 ..= t is in the file, the k-th announcement links DIR/sK.bam to
/// it, writes DIR/sK.bam.bai, the index of those sequences (`Bai::partial_bytes`), and then
/// DIR/ready.json, `{"through": t, "bam": "sK.bam"}` (replaced atomically); the last one adds
/// `"final": true` and carries the final index. A reader opens sK.bam with its own index by the usual
/// name, and reads only blocks that are in the file.
pub struct Ready {
    pub dir: String,
}

impl BamOut {
    /// Write `out` (and the index `index`, when given) with `threads` compression threads;
    /// `old_bam` is the BAM whose blocks may be copied (None: every block is new).
    pub fn create(out: &str, index: Option<&str>, old_bam: Option<&str>, n_ref: usize, threads: usize) -> Result<BamOut> {
        Self::create_ready(out, index, old_bam, n_ref, threads, None)
    }

    /// `create`, announcing finished sequences in `ready` (needs the index).
    pub fn create_ready(out: &str, index: Option<&str>, old_bam: Option<&str>, n_ref: usize, threads: usize, ready: Option<Ready>) -> Result<BamOut> {
        let tmp = format!("{}.tmp", out);
        let f = File::create(&tmp).map_err(|e| Error::new(format!("cannot create {}: {}", tmp, e)))?;
        if let Some(r) = &ready {
            if index.is_none() {
                return Err(Error::new("merge --ready needs the index (--index)"));
            }
            std::fs::create_dir_all(&r.dir)?;
            let link = format!("{}/stream.bam", r.dir);
            let _ = std::fs::remove_file(&link);
            std::fs::hard_link(&tmp, &link).map_err(|e| Error::new(format!("cannot link {} to {}: {}", link, tmp, e)))?;
            for e in std::fs::read_dir(&r.dir)? {
                let e = e?;
                let n = e.file_name().to_string_lossy().to_string();
                if n == "ready.json" || (n.starts_with('s') && (n.ends_with(".bam") || n.ends_with(".bam.bai")) && n != "stream.bam") {
                    std::fs::remove_file(e.path())?;
                }
            }
        }
        let old = match old_bam {
            Some(p) => Some(OldBlocks { f: BufReader::with_capacity(1 << 20, File::open(p).map_err(|e| Error::new(format!("cannot open {}: {}", p, e)))?), uoff: 0, label: p.to_string() }),
            None => None,
        };
        let n = threads.max(1);
        let (tx, rx) = sync_channel::<Unit>(4 * n);
        let rx = Arc::new(Mutex::new(rx));
        let (dtx, drx) = sync_channel::<Done>(8 * n);
        let mut workers = Vec::new();
        for _ in 0..n {
            let rx = rx.clone();
            let dtx = dtx.clone();
            workers.push(std::thread::spawn(move || -> u64 {
                let mut enc = Encoder::new();
                loop {
                    let u = match rx.lock().unwrap().recv() {
                        Ok(u) => u,
                        Err(_) => return enc.fallbacks,
                    };
                    let bytes = match u.kind {
                        Kind::Raw(b) => b,
                        Kind::Enc(s) => {
                            let mut o = Vec::with_capacity(s.len() / 3 + 64);
                            enc.bgzf_member(&s, &mut o);
                            o
                        }
                    };
                    if dtx.send(Done { seq: u.seq, bytes, isize: u.isize, idx: u.idx, header: u.header }).is_err() {
                        return enc.fallbacks;
                    }
                }
            }));
        }
        drop(dtx);
        let want_index = index.is_some();
        let out_path = out.to_string();
        let ready_dir = ready.map(|r| r.dir);
        let output = std::thread::spawn(move || write_units(f, drx, want_index, n_ref, out_path, ready_dir));
        Ok(BamOut {
            old,
            cur: None,
            cand: None,
            pend: Vec::new(),
            pend_idx: Vec::new(),
            seq: 0,
            tx: Some(tx),
            workers,
            output: Some(output),
            st: BamOutStats::default(),
            out: out.to_string(),
            index: index.map(|s| s.to_string()),
        })
    }

    fn send(&mut self, kind: Kind, isize: usize, idx: Vec<Entry>, header: bool) -> Result<()> {
        let u = Unit { seq: self.seq, kind, isize: isize as u32, idx, header };
        self.seq += 1;
        self.tx.as_ref().unwrap().send(u).map_err(|_| Error::new("the BAM writer's threads stopped"))
    }

    /// The BAM header (magic, text, references): new blocks, then a block boundary (as htslib).
    pub fn header(&mut self, h: &[u8]) -> Result<()> {
        for c in h.chunks(BGZF_MAX_INPUT) {
            self.send(Kind::Enc(c.to_vec()), c.len(), Vec::new(), true)?;
            self.st.blocks_written += 1;
            self.st.bytes_written += c.len() as u64;
        }
        Ok(())
    }

    fn flush_pend(&mut self) -> Result<()> {
        if !self.pend.is_empty() {
            let s = std::mem::take(&mut self.pend);
            let idx = std::mem::take(&mut self.pend_idx);
            self.st.blocks_written += 1;
            self.st.bytes_written += s.len() as u64;
            let n = s.len();
            self.send(Kind::Enc(s), n, idx, false)?;
        }
        Ok(())
    }

    fn push_pend(&mut self, rec: &[u8]) -> Result<()> {
        if !self.pend.is_empty() && self.pend.len() + rec.len() > BGZF_MAX_INPUT {
            self.flush_pend()?;
        }
        if rec.len() > BGZF_MAX_INPUT {
            // longer than a block: across consecutive blocks, the entry in the first
            let e = entry(rec, 0);
            let mut first = true;
            for c in rec.chunks(BGZF_MAX_INPUT) {
                self.st.blocks_written += 1;
                self.st.bytes_written += c.len() as u64;
                self.send(Kind::Enc(c.to_vec()), c.len(), if first { vec![e] } else { Vec::new() }, false)?;
                first = false;
            }
            return Ok(());
        }
        let e = entry(rec, self.pend.len());
        self.pend.extend_from_slice(rec);
        self.pend_idx.push(e);
        Ok(())
    }

    /// The candidate's records go into new blocks after all (taken from the old block's bytes).
    fn break_cand(&mut self) -> Result<()> {
        if let Some(c) = self.cand.take() {
            let mut d = Vec::with_capacity(c.block.isize as usize);
            crate::bgzf::inflate_block(&c.block.raw, &mut d)?;
            for e in &c.idx {
                let r = d[e.within as usize..(e.within + e.len) as usize].to_vec();
                self.push_pend(&r)?;
            }
        }
        Ok(())
    }

    /// Move the old-block cursor to the block holding decompressed offset `u` (if any is left).
    fn advance(&mut self, u: u64) -> Result<()> {
        let Some(old) = self.old.as_mut() else { return Ok(()) };
        loop {
            match &self.cur {
                Some(b) if b.uoff + b.isize > u => return Ok(()),
                _ => {}
            }
            match old.next()? {
                Some(b) => self.cur = Some(b),
                None => {
                    self.cur = None;
                    self.old = None;
                    return Ok(());
                }
            }
        }
    }

    /// The next record in output order, with the offset of its bytes in the old BAM's
    /// decompressed stream when they are exactly the bytes it writes (else NEW).
    pub fn record(&mut self, rec: &[u8], uoff: u64) -> Result<()> {
        self.st.records += 1;
        if uoff != NEW {
            if let Some(c) = self.cand.as_mut() {
                let end = c.block.uoff + c.block.isize;
                if uoff == c.next && uoff + rec.len() as u64 <= end {
                    c.idx.push(entry(rec, (uoff - c.block.uoff) as usize));
                    c.next += rec.len() as u64;
                    if c.next == end {
                        return self.copy_cand();
                    }
                    return Ok(());
                }
                // another record, or the old record crosses into the next block (a layout htslib
                // does not write): the block is not copied
                self.break_cand()?;
            }
            self.advance(uoff)?;
            let starts = matches!(&self.cur, Some(b) if b.uoff == uoff && rec.len() as u64 <= b.isize);
            if starts {
                self.flush_pend()?;
                let block = self.cur.take().unwrap();
                let mut c = Cand { next: uoff + rec.len() as u64, idx: Vec::with_capacity(256), block };
                c.idx.push(entry(rec, 0));
                let full = c.next == c.block.uoff + c.block.isize;
                self.cand = Some(c);
                if full {
                    return self.copy_cand();
                }
                return Ok(());
            }
        } else if self.cand.is_some() {
            self.break_cand()?;
        }
        self.push_pend(rec)
    }

    fn copy_cand(&mut self) -> Result<()> {
        let c = self.cand.take().unwrap();
        self.st.blocks_copied += 1;
        self.st.bytes_copied += c.block.raw.len() as u64;
        self.st.records_in_copied_blocks += c.idx.len() as u64;
        let isize = c.block.isize as usize;
        self.send(Kind::Raw(c.block.raw), isize, c.idx, false)
    }

    /// Flush, write the end-of-file member and the index; returns the statistics.
    pub fn finish(mut self) -> Result<BamOutStats> {
        self.break_cand()?;
        self.flush_pend()?;
        drop(self.tx.take());
        let mut fallbacks = 0u64;
        for w in self.workers.drain(..) {
            fallbacks += w.join().map_err(|_| Error::new("a BAM compression thread failed"))?;
        }
        let (bytes, bai) = self.output.take().unwrap().join().map_err(|_| Error::new("the BAM output thread failed"))??;
        std::fs::rename(format!("{}.tmp", self.out), &self.out)?;
        if let (Some(p), Some(b)) = (&self.index, bai) {
            crate::util::write_atomic(p, &b)?;
        }
        let mut st = self.st;
        st.deflate_fallbacks = fallbacks;
        st.file_bytes = bytes;
        Ok(st)
    }
}

/// The output thread: members in order, the index from the records' virtual offsets.
fn write_units(f: File, rx: Receiver<Done>, want_index: bool, n_ref: usize, path: String, ready: Option<String>) -> Result<(u64, Option<Vec<u8>>)> {
    let mut w = BufWriter::with_capacity(4 << 20, f);
    let mut pending: BTreeMap<u64, Done> = BTreeMap::new();
    let mut next = 0u64;
    let mut coff = 0u64;
    let mut bai: Option<Bai> = None;
    // the sequence of the last record indexed (-1: none yet; records without coordinates count as
    // sequence n_ref), and the last sequence announced
    let mut last_tid: i64 = -1;
    let mut announced: i64 = -1;
    let mut nk = 0u64;
    let mut announce = |w: &mut BufWriter<File>, index: Vec<u8>, through: i64, fin: bool, bytes: u64| -> Result<()> {
        let Some(dir) = &ready else { return Ok(()) };
        w.flush()?;
        let name = format!("s{}.bam", nk);
        nk += 1;
        let link = format!("{}/{}", dir, name);
        let _ = std::fs::remove_file(&link);
        std::fs::hard_link(format!("{}/stream.bam", dir), &link).map_err(|e| Error::new(format!("cannot link {}: {}", link, e)))?;
        crate::util::write_atomic(&format!("{}.bai", link), &index)?;
        let j = format!("{{\"through\": {}, \"bam\": \"{}\", \"bytes\": {}{}}}\n", through, name, bytes, if fin { ", \"final\": true" } else { "" });
        crate::util::write_atomic(&format!("{}/ready.json", dir), j.as_bytes())
    };
    // a record longer than a block: (tid, beg, end, mapped, bytes still to come)
    let mut carry: Option<(Entry, u64)> = None;
    let mut err: Option<String> = None;
    let write_one = |d: Done, w: &mut BufWriter<File>, coff: &mut u64, bai: &mut Option<Bai>, carry: &mut Option<(Entry, u64)>, pushed: &mut i64| -> Result<()> {
        w.write_all(&d.bytes)?;
        let here = *coff;
        let csize = d.bytes.len() as u64;
        *coff += csize;
        if d.header {
            return Ok(());
        }
        if want_index && bai.is_none() {
            *bai = Some(Bai::new(n_ref, here << 16));
        }
        if let Some(b) = bai.as_mut() {
            if let Some((e, left)) = carry.take() {
                if left > d.isize as u64 {
                    *carry = Some((e, left - d.isize as u64));
                } else {
                    let off = if left == d.isize as u64 { *coff << 16 } else { here << 16 | left };
                    b.push(e.tid, e.beg, e.end, off, e.mapped).map_err(|m| Error::check(format!("{}: index: {}", path, m)))?;
                    *pushed = if e.tid < 0 { n_ref as i64 } else { e.tid as i64 };
                }
            }
            for e in &d.idx {
                let end = e.within as u64 + e.len as u64;
                if end > d.isize as u64 {
                    *carry = Some((*e, end - d.isize as u64));
                    continue;
                }
                let off = if end == d.isize as u64 { *coff << 16 } else { here << 16 | end };
                b.push(e.tid, e.beg, e.end, off, e.mapped).map_err(|m| Error::check(format!("{}: index: {}", path, m)))?;
                *pushed = if e.tid < 0 { n_ref as i64 } else { e.tid as i64 };
            }
        }
        Ok(())
    };
    for d in rx {
        if err.is_some() {
            continue; // drain, so that the workers can finish
        }
        pending.insert(d.seq, d);
        while let Some(d) = pending.remove(&next) {
            next += 1;
            if let Err(e) = write_one(d, &mut w, &mut coff, &mut bai, &mut carry, &mut last_tid) {
                err = Some(e.msg);
                break;
            }
            // the index closes a sequence when it takes a record of a later one (or one without
            // coordinates, which come last), and that record's block is in the file by then
            if ready.is_some() && last_tid - 1 > announced {
                let through = (last_tid - 1).min(n_ref as i64 - 1);
                let index = bai.as_ref().map(|b| b.partial_bytes(through as usize)).unwrap_or_default();
                if let Err(e) = announce(&mut w, index, through, false, coff) {
                    err = Some(e.msg);
                    break;
                }
                announced = last_tid - 1;
            }
        }
    }
    if let Some(e) = err {
        return Err(Error::new(e));
    }
    if !pending.is_empty() {
        return Err(Error::new("BAM output: blocks were lost"));
    }
    w.write_all(&BGZF_EOF)?;
    w.flush()?;
    w.get_ref().sync_all()?;
    let total = coff + BGZF_EOF.len() as u64;
    let idx = if want_index {
        let mut b = bai.unwrap_or_else(|| Bai::new(n_ref, coff << 16));
        b.finish(coff << 16);
        Some(b.to_bytes())
    } else {
        None
    };
    if ready.is_some() {
        // every sequence is complete: the final index (n_no_coor included), the last word
        announce(&mut w, idx.clone().unwrap_or_default(), n_ref as i64 - 1, true, total)?;
    }
    Ok((total, idx))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn rec(tid: i32, pos: i32, name: &str, extra: usize) -> Vec<u8> {
        // a mapped record: one 100M CIGAR op, a sequence of 100 bases, `extra` bytes of aux
        let mut r = Vec::new();
        let nl = name.len() + 1;
        let body = 32 + nl + 4 + 50 + 100 + extra;
        r.extend_from_slice(&(body as u32).to_le_bytes());
        r.extend_from_slice(&tid.to_le_bytes());
        r.extend_from_slice(&pos.to_le_bytes());
        r.push(nl as u8);
        r.push(60);
        r.extend_from_slice(&(crate::bai::reg2bin(pos as i64, pos as i64 + 100) as u16).to_le_bytes());
        r.extend_from_slice(&1u16.to_le_bytes());
        r.extend_from_slice(&0u16.to_le_bytes());
        r.extend_from_slice(&100u32.to_le_bytes());
        r.extend_from_slice(&(-1i32).to_le_bytes());
        r.extend_from_slice(&(-1i32).to_le_bytes());
        r.extend_from_slice(&0i32.to_le_bytes());
        r.extend_from_slice(name.as_bytes());
        r.push(0);
        r.extend_from_slice(&(100u32 << 4).to_le_bytes());
        r.extend(std::iter::repeat(0x12u8).take(50));
        r.extend(std::iter::repeat(30u8).take(100));
        r.extend(std::iter::repeat(b'x').take(extra));
        r
    }

    /// An "old BAM" of `n` records in blocks of whole records (as htslib writes), its records and
    /// their decompressed offsets.
    fn old_bam(path: &str, n: usize) -> (Vec<Vec<u8>>, Vec<u64>, Vec<u8>) {
        let mut hdr = b"BAM\x01".to_vec();
        hdr.extend_from_slice(&0u32.to_le_bytes());
        hdr.extend_from_slice(&1u32.to_le_bytes());
        hdr.extend_from_slice(&5u32.to_le_bytes());
        hdr.extend_from_slice(b"chr1\0");
        hdr.extend_from_slice(&1_000_000u32.to_le_bytes());
        let mut e = Encoder::new();
        let mut f = Vec::new();
        e.bgzf_member(&hdr, &mut f);
        let mut recs = Vec::new();
        let mut uoffs = Vec::new();
        let mut u = hdr.len() as u64;
        let mut blk = Vec::new();
        for i in 0..n {
            let r = rec(0, 100 + 37 * i as i32, &format!("r{}", i), (i * 7) % 40);
            if blk.len() + r.len() > BGZF_MAX_INPUT {
                e.bgzf_member(&blk, &mut f);
                blk.clear();
            }
            uoffs.push(u);
            u += r.len() as u64;
            blk.extend_from_slice(&r);
            recs.push(r);
        }
        e.bgzf_member(&blk, &mut f);
        f.extend_from_slice(&BGZF_EOF);
        std::fs::write(path, &f).unwrap();
        (recs, uoffs, hdr)
    }

    fn decompressed(path: &str) -> Vec<u8> {
        let mut s = crate::bgzf::Stream::open_opts(path, 1, false).unwrap();
        let mut v = Vec::new();
        while let Some(c) = s.next_chunk().unwrap() {
            v.extend_from_slice(&c);
        }
        v
    }

    /// merge --ready: a BAM of three sequences and records without coordinates, written with
    /// announcements; every announced index holds exactly the final index's sections of the
    /// sequences it covers (the others empty), its link is the same file, and the last one is final.
    #[test]
    fn announces_finished_sequences() {
        let d = std::env::temp_dir().join(format!("gl1seq-ready-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&d);
        std::fs::create_dir_all(&d).unwrap();
        let out = d.join("new.bam").to_string_lossy().into_owned();
        let rdir = d.join("ready").to_string_lossy().into_owned();
        let mut hdr = b"BAM\x01".to_vec();
        hdr.extend_from_slice(&0u32.to_le_bytes());
        hdr.extend_from_slice(&3u32.to_le_bytes());
        for nm in ["chr1", "chr2", "chr3"] {
            hdr.extend_from_slice(&5u32.to_le_bytes());
            hdr.extend_from_slice(nm.as_bytes());
            hdr.push(0);
            hdr.extend_from_slice(&50_000_000u32.to_le_bytes());
        }
        let mut w = BamOut::create_ready(&out, Some(&format!("{}.bai", out)), None, 3, 2, Some(Ready { dir: rdir.clone() })).unwrap();
        w.header(&hdr).unwrap();
        let mut n = 0;
        for (t, count) in [(0i32, 4000), (2, 3000)] {
            for i in 0..count {
                w.record(&rec(t, 1000 + 911 * i, &format!("r{}", n), (i as usize * 13) % 300), NEW).unwrap();
                n += 1;
            }
        }
        for i in 0..50 {
            let mut r = rec(-1, -1, &format!("u{}", i), 0);
            r[18..20].copy_from_slice(&4u16.to_le_bytes()); // unmapped
            w.record(&r, NEW).unwrap();
        }
        w.finish().unwrap();
        let fin = std::fs::read(format!("{}.bai", out)).unwrap();
        // the sections of a BAI, per sequence
        fn sections(b: &[u8]) -> Vec<Vec<u8>> {
            let n = u32::from_le_bytes(b[4..8].try_into().unwrap()) as usize;
            let mut p = 8;
            let mut out = Vec::new();
            for _ in 0..n {
                let s = p;
                let nb = u32::from_le_bytes(b[p..p + 4].try_into().unwrap()) as usize;
                p += 4;
                for _ in 0..nb {
                    let nc = u32::from_le_bytes(b[p + 4..p + 8].try_into().unwrap()) as usize;
                    p += 8 + 16 * nc;
                }
                let ni = u32::from_le_bytes(b[p..p + 4].try_into().unwrap()) as usize;
                p += 4 + 8 * ni;
                out.push(b[s..p].to_vec());
            }
            out
        }
        let fs = sections(&fin);
        let mut k = 0;
        let mut throughs = Vec::new();
        while let Ok(x) = std::fs::read(format!("{}/s{}.bam.bai", rdir, k)) {
            let xs = sections(&x);
            let covered = xs.iter().zip(fs.iter()).take_while(|(a, b)| a == b).count();
            for sec in &xs[covered..] {
                assert_eq!(sec, &vec![0u8; 8], "announcement {}: a sequence after the covered ones is not empty", k);
            }
            assert_eq!(std::fs::metadata(format!("{}/s{}.bam", rdir, k)).unwrap().len(), std::fs::metadata(&out).unwrap().len());
            throughs.push(covered);
            k += 1;
        }
        // chr1 alone (closed by chr3's first record, chr2 empty: through 1), then all; the last final
        assert!(k >= 2, "{} announcements", k);
        assert!(throughs.windows(2).all(|w| w[0] <= w[1]));
        assert_eq!(*throughs.last().unwrap(), 3);
        let rj = String::from_utf8(std::fs::read(format!("{}/ready.json", rdir)).unwrap()).unwrap();
        assert!(rj.contains("\"final\": true") && rj.contains("\"through\": 2"), "{}", rj);
        assert_eq!(std::fs::read(format!("{}/s{}.bam.bai", rdir, k - 1)).unwrap(), fin);
        let _ = std::fs::remove_dir_all(&d);
    }

    #[test]
    fn copies_unchanged_blocks_and_rewrites_the_rest() {
        let d = std::env::temp_dir().join(format!("gl1seq-bamout-{}", std::process::id()));
        std::fs::create_dir_all(&d).unwrap();
        let old = d.join("old.bam").to_string_lossy().into_owned();
        let out = d.join("new.bam").to_string_lossy().into_owned();
        let (recs, uoffs, hdr) = old_bam(&old, 3000);
        // the merge: record 1000 changed, a new record after record 2000, record 2500 dropped
        let mut w = BamOut::create(&out, Some(&format!("{}.bai", out)), Some(&old), 1, 3).unwrap();
        w.header(&hdr).unwrap();
        let mut expect = hdr.clone();
        for (i, r) in recs.iter().enumerate() {
            if i == 2500 {
                continue;
            }
            if i == 1000 {
                let mut c = r.clone();
                let l = c.len();
                c[l - 1] = b'y';
                w.record(&c, NEW).unwrap();
                expect.extend_from_slice(&c);
            } else {
                w.record(r, uoffs[i]).unwrap();
                expect.extend_from_slice(r);
            }
            if i == 2000 {
                let n = rec(0, 100 + 37 * 2000, "new", 3);
                w.record(&n, NEW).unwrap();
                expect.extend_from_slice(&n);
            }
        }
        let st = w.finish().unwrap();
        assert_eq!(decompressed(&out), expect);
        // about 10 blocks of records; the three with a change are written, the others copied
        assert!(st.blocks_copied >= 6 && st.records_in_copied_blocks > 1800, "copied {} blocks", st.blocks_copied);
        assert!(st.blocks_written >= 4);
        assert_eq!(st.deflate_fallbacks, 0);
        let bai = std::fs::read(format!("{}.bai", out)).unwrap();
        assert_eq!(&bai[..4], b"BAI\x01");
        // nothing from the old file: every block written
        let out2 = d.join("new2.bam").to_string_lossy().into_owned();
        let mut w = BamOut::create(&out2, None, None, 1, 2).unwrap();
        w.header(&hdr).unwrap();
        for r in &recs {
            w.record(r, NEW).unwrap();
        }
        let st2 = w.finish().unwrap();
        assert_eq!(st2.blocks_copied, 0);
        let mut all = hdr.clone();
        for r in &recs {
            all.extend_from_slice(r);
        }
        assert_eq!(decompressed(&out2), all);
        std::fs::remove_dir_all(&d).ok();
    }

    #[test]
    fn old_blocks_that_cut_records() {
        // an old BAM whose blocks are cut every 50,000 bytes, through records (not htslib's
        // layout): nothing can be copied where a record crosses a cut, and the output is right
        let d = std::env::temp_dir().join(format!("gl1seq-bamout-cut-{}", std::process::id()));
        std::fs::create_dir_all(&d).unwrap();
        let old = d.join("old.bam").to_string_lossy().into_owned();
        let out = d.join("new.bam").to_string_lossy().into_owned();
        let mut hdr = b"BAM\x01".to_vec();
        hdr.extend_from_slice(&0u32.to_le_bytes());
        hdr.extend_from_slice(&1u32.to_le_bytes());
        hdr.extend_from_slice(&5u32.to_le_bytes());
        hdr.extend_from_slice(b"chr1\0");
        hdr.extend_from_slice(&1_000_000u32.to_le_bytes());
        let recs: Vec<Vec<u8>> = (0..2000).map(|i| rec(0, 100 + 37 * i, &format!("q{}", i), (i as usize * 3) % 50)).collect();
        let mut stream = hdr.clone();
        let mut uoffs = Vec::new();
        for r in &recs {
            uoffs.push(stream.len() as u64);
            stream.extend_from_slice(r);
        }
        let mut e = Encoder::new();
        let mut f = Vec::new();
        for c in stream.chunks(50_000) {
            e.bgzf_member(c, &mut f);
        }
        f.extend_from_slice(&BGZF_EOF);
        std::fs::write(&old, &f).unwrap();
        let mut w = BamOut::create(&out, Some(&format!("{}.bai", out)), Some(&old), 1, 2).unwrap();
        w.header(&hdr).unwrap();
        for (i, r) in recs.iter().enumerate() {
            w.record(r, uoffs[i]).unwrap();
        }
        w.finish().unwrap();
        assert_eq!(decompressed(&out), stream);
        std::fs::remove_dir_all(&d).ok();
    }

    #[test]
    fn records_longer_than_a_block_and_a_long_header() {
        let d = std::env::temp_dir().join(format!("gl1seq-bamout-long-{}", std::process::id()));
        std::fs::create_dir_all(&d).unwrap();
        let out = d.join("long.bam").to_string_lossy().into_owned();
        // a header of 3 blocks (many @SQ lines in the text) and a record of 150,000 bytes between
        // ordinary ones: the long record crosses three blocks, the index entry is carried across
        let mut hdr = b"BAM\x01".to_vec();
        let text = "@SQ\tSN:chr1\tLN:1000000\n".repeat(7000);
        hdr.extend_from_slice(&(text.len() as u32).to_le_bytes());
        hdr.extend_from_slice(text.as_bytes());
        hdr.extend_from_slice(&1u32.to_le_bytes());
        hdr.extend_from_slice(&5u32.to_le_bytes());
        hdr.extend_from_slice(b"chr1\0");
        hdr.extend_from_slice(&1_000_000u32.to_le_bytes());
        assert!(hdr.len() > 2 * BGZF_MAX_INPUT);
        let recs = vec![rec(0, 100, "a", 0), rec(0, 200, "long", 150_000), rec(0, 300, "b", 5), rec(0, 70_000, "c", 9)];
        let mut w = BamOut::create(&out, Some(&format!("{}.bai", out)), None, 1, 2).unwrap();
        w.header(&hdr).unwrap();
        let mut all = hdr.clone();
        for r in &recs {
            w.record(r, NEW).unwrap();
            all.extend_from_slice(r);
        }
        let st = w.finish().unwrap();
        assert_eq!(decompressed(&out), all);
        assert!(st.blocks_written >= 6);
        let bai = std::fs::read(format!("{}.bai", out)).unwrap();
        assert_eq!(&bai[..4], b"BAI\x01");
        // the linear index of chr1: window 0 starts at the first record, window 4 (70,000) at "c"
        // (whose start follows the long record's end); n_no_coor 0
        assert_eq!(&bai[bai.len() - 8..], &0u64.to_le_bytes());
        std::fs::remove_dir_all(&d).ok();
    }

    /// Run on request only (`cargo test --release -- --ignored rewrite_bam_from_env`): the BAM at
    /// $GSQ_REWRITE_IN written again as the merge writes, once with every record new (every block
    /// compressed here) and once with every record from the input (every block copied), to
    /// $GSQ_REWRITE_OUT.new.bam and $GSQ_REWRITE_OUT.copy.bam with their indexes, so that
    /// bench/v4/check_bai.py can compare the indexes with htslib's.
    #[test]
    #[ignore]
    fn rewrite_bam_from_env() {
        let (Ok(inp), Ok(out)) = (std::env::var("GSQ_REWRITE_IN"), std::env::var("GSQ_REWRITE_OUT")) else {
            panic!("set GSQ_REWRITE_IN and GSQ_REWRITE_OUT");
        };
        for (mode, old) in [("new", None), ("copy", Some(inp.as_str()))] {
            let mut r = crate::bam::Reader::open(&inp, 2).unwrap();
            let p = format!("{}.{}.bam", out, mode);
            let mut w = BamOut::create(&p, Some(&format!("{}.bai", p)), old, r.header.refs.len(), 3).unwrap();
            w.header(&r.header.encode()).unwrap();
            let mut b = crate::bam::Batch::default();
            loop {
                r.next_batch(1 << 20, &mut b).unwrap();
                if b.is_empty() {
                    break;
                }
                for i in 0..b.len() {
                    w.record(b.rec(i), if old.is_some() { b.uoff0 + b.off[i] as u64 } else { NEW }).unwrap();
                }
            }
            let st = w.finish().unwrap();
            eprintln!("{}: {} records, {} blocks copied, {} written", p, st.records, st.blocks_copied, st.blocks_written);
        }
    }
}
