//! Read pairs from an alignment (5.11). classify, and the full arm, read the original analysis'
//! pairs from its FASTQ files; an archive that keeps only the alignments (a BAM, or a CRAM that
//! samtools decodes) has no FASTQ. Every read is in the alignment it produced, though: minimap2
//! writes one primary record per read with the whole sequence and its qualities (reverse-strand
//! records reverse-complemented), and the ordinal sidecar (.gord) names each record's pair. This
//! module gives the pairs back in the order the aligner read them, as the FASTQ text classify
//! takes (`classify --reads-bam B --reads-ord B.gord`) or as files (`gl1seq reads-from-bam`).
//!
//! Pass 1 reads the BAM once and appends each primary record (name, bases as BAM packs them,
//! qualities, mate, strand) to a bucket file by pair ordinal, BUCKET_PAIRS pairs a bucket;
//! secondary and supplementary records are skipped. Pass 2 takes the buckets in order, puts every
//! record in its (pair, mate) slot, refuses a pair whose mate is missing or held twice, and formats
//! batches of BATCH pairs: "@name", the bases as the aligner read them, "+", the qualities. A
//! primary record without qualities or bases, or with a hard clip, is refused: the read cannot
//! come back from it.
//!
//! The text is canonical: no comments, the name as the aligner read it, and the bases as BAM holds
//! them (htslib's sixteen letters =ACMGRSVTWYHKDBN, upper case). minimap2 reads a lower-case letter
//! as its upper case and every other letter as N for alignment, and BAM keeps neither distinction,
//! so the records the aligner writes from this text are the records it wrote from the FASTQ.
//!
//! The name needs one thing a BAM does not hold. minimap2 writes a pair's name without a trailing
//! "/1" or "/2" (mmpriv.h `mm_qname_len`: '/' and a digit at the end of a name of three letters or
//! more), but it draws its choice among equally good hits from a hash of the first read's name as
//! it stands in the file (map.c `mm_map_frag`: `__ac_X31_hash_string(qname)`). A pair named x/1 and
//! x/2 and the same pair named x and x are therefore placed differently wherever two places are
//! equally good. So the text keeps the name's first word whole, the reads record notes how the
//! names of each file end (`name_suffix`: nothing, or the same "/d" throughout; `NameEnd`), and the
//! pairs given back from an alignment get those endings back (`--reads-suffix`, or the record given
//! as `--expect-reads`). Files whose names end in more than one way cannot be given back, and the
//! record says so. (Found on the stand-in campaign before any release: wgsim names its reads x/1
//! and x/2, and the first version, which dropped the endings, failed its audit on 13% of the
//! audited pairs, every one a pair with two equally good places.)
//!
//! The reads digest names the text: per batch the BLAKE2b-256 of the r1 text and of the r2 text,
//! then the SHA-256 of "gl1seq-reads/1", the pair count and the batch size (u64 little-endian) and
//! every batch's two digests in order. `gl1seq reads-digest` computes it from FASTQ files put in
//! the same canonical form, so the reads an alignment gives back can be checked against the FASTQ
//! they came from (`gl1seq reads-from-bam --expect-digest`, `classify --reads-digest`); a wrong
//! ending fails that check.

use crate::bam;
use crate::fastq::{find_nl, nth_nl_end, FqFile};
use crate::hash::{blake2b, Sha256};
use crate::json::J;
use crate::sidecar::SidecarReader;
use crate::util::{byte_queue, le_u16, le_u32, Args, Clock, Error, Result};
use std::collections::BTreeMap;
use std::io::Write;
use std::sync::mpsc::{sync_channel, Receiver, SyncSender};
use std::sync::{Arc, Mutex};
use std::thread::JoinHandle;

/// Pairs a batch: classify's batch and the footprint stride (foot::STRIDE).
pub const BATCH: usize = 16384;
/// Pairs a bucket of pass 1 (16 batches): pass 2 holds two buckets, about 150 MB each for 30x
/// short reads, so that it adds little to an arm's memory beside the aligner and the merge.
pub const BUCKET_PAIRS: u64 = 1 << 18;
const MAX_BUCKETS: usize = 1 << 14; // 2^32 pairs, the most a u32 ordinal names
/// Bytes a pass-1 worker gathers for one bucket before it appends them to the bucket's file.
const FLUSH: usize = 16 << 10;
/// A bucket record: u32 ordinal, u8 mate (bit 0) and reverse strand (bit 1), u8 name length,
/// u32 read length, then the name, the packed bases and the qualities.
const HEAD: usize = 10;
pub const DIGEST_METHOD: &str = "gl1seq-reads/1";
const NT16: &[u8; 16] = b"=ACMGRSVTWYHKDBN";
/// The complement of a 4-bit base code (A=1, C=2, G=4, T=8: the bits reversed).
const COMP4: [u8; 16] = [0, 8, 4, 12, 2, 10, 6, 14, 1, 9, 5, 13, 3, 11, 7, 15];

/// How the names of one read file end, by minimap2's rule (`mm_qname_len`): a name of three letters
/// or more that ends in '/' and a digit loses both in the records the aligner writes.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum NameEnd {
    /// No name seen.
    Unseen,
    /// No name ends in "/d".
    Plain,
    /// Every name ends in '/' and this digit.
    Slash(u8),
    /// Neither: the endings cannot be put back from one rule.
    Mixed,
}

impl NameEnd {
    pub fn of(name: &[u8]) -> NameEnd {
        let l = name.len();
        if l >= 3 && name[l - 2] == b'/' && name[l - 1].is_ascii_digit() {
            NameEnd::Slash(name[l - 1])
        } else {
            NameEnd::Plain
        }
    }

    pub fn join(self, o: NameEnd) -> NameEnd {
        match (self, o) {
            (NameEnd::Unseen, x) | (x, NameEnd::Unseen) => x,
            (a, b) if a == b => a,
            _ => NameEnd::Mixed,
        }
    }

    /// The ending as the reads record holds it: "" or "/d"; null when the names end in more than
    /// one way.
    pub fn json(self) -> J {
        match self {
            NameEnd::Unseen | NameEnd::Plain => J::from(""),
            NameEnd::Slash(d) => J::from(format!("/{}", d as char)),
            NameEnd::Mixed => J::Null,
        }
    }
}

/// The endings to put back after the names of the pairs an alignment gives back: `explicit`
/// ("A,B", each empty or '/' and a digit, as in "/1,/2"), else those of the reads record
/// (`name_suffix`, written by gl1seq reads-digest), else none.
pub fn name_suffixes(explicit: Option<&str>, record: Option<(&str, &J)>) -> Result<[Vec<u8>; 2]> {
    let ok = |x: &str| x.is_empty() || (x.len() == 2 && x.as_bytes()[0] == b'/' && x.as_bytes()[1].is_ascii_digit());
    if let Some(e) = explicit {
        let p: Vec<&str> = e.split(',').collect();
        ensure!(p.len() == 2 && ok(p[0]) && ok(p[1]), "--reads-suffix takes the endings of the two files' read names, each empty or '/' and a digit (as in /1,/2); got {}", e);
        return Ok([p[0].as_bytes().to_vec(), p[1].as_bytes().to_vec()]);
    }
    let mut out = [Vec::new(), Vec::new()];
    if let Some((path, j)) = record {
        // a record that does not say how the names end cannot be trusted to mean "nothing": its
        // digest would then be met by names without endings, and the aligner would be given those
        let ns = j.get("name_suffix").ok_or_else(|| Error::new(format!("{}: the record does not say how the read names end (name_suffix); write it again with gl1seq reads-digest", path)))?;
        for (i, k) in ["r1", "r2"].iter().enumerate() {
            match ns.get(k).map(|x| x.as_str()) {
                Some(Ok(x)) if ok(x) => out[i] = x.as_bytes().to_vec(),
                _ => bail!("{}: the read names of {} do not end the same way throughout, so an alignment cannot give them back as the aligner read them (its choice among equal hits depends on the name); this update needs the FASTQ files", path, k),
            }
        }
    }
    Ok(out)
}

/// htslib's seq_nt16_table: a letter to its 4-bit code (anything else is N).
fn nt16_code(c: u8) -> u8 {
    match c.to_ascii_uppercase() {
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

/// What pass 1 read and wrote.
#[derive(Clone, Debug, Default)]
pub struct Pass1 {
    pub records: u64,
    pub primary: u64,
    pub secondary_or_supplementary: u64,
    pub pairs: u64,
    pub tmp_bytes: u64,
    pub seconds: f64,
}

struct Buckets {
    dir: String,
    files: Vec<Mutex<Option<std::fs::File>>>,
}

impl Buckets {
    fn path(dir: &str, b: usize) -> String {
        format!("{}/b{:05}.reads", dir, b)
    }

    fn append(&self, b: usize, data: &[u8]) -> Result<()> {
        let mut g = self.files[b].lock().unwrap();
        if g.is_none() {
            let p = Self::path(&self.dir, b);
            *g = Some(std::fs::OpenOptions::new().create(true).write(true).truncate(true).open(&p).map_err(|e| Error::new(format!("cannot create {}: {}", p, e)))?);
        }
        g.as_mut().unwrap().write_all(data).map_err(|e| Error::new(format!("writing {}: {} (is the disk full?)", Self::path(&self.dir, b), e)))
    }
}

#[derive(Default)]
struct WStats {
    primary: u64,
    skipped: u64,
    max_ord: Option<u32>,
    bytes: u64,
}

/// One batch of BAM records into the workers' bucket buffers.
fn scatter(batch: &bam::Batch, ords: &[u32], first: u64, limit: Option<u64>, local: &mut [Vec<u8>], bk: &Buckets, st: &mut WStats, label: &str) -> Result<()> {
    for i in 0..batch.len() {
        let r = batch.rec(i);
        let f = bam::flag(r);
        if f & 0x900 != 0 {
            st.skipped += 1;
            continue;
        }
        let o = ords[i];
        if let Some(l) = limit {
            if o as u64 >= l {
                continue;
            }
        }
        let rn = first + i as u64 + 1;
        let mate: u8 = match f & 0xc0 {
            0x40 => 0,
            0x80 => 1,
            _ => bail!("{}: record {} ({}) is not the first or second read of a pair (flag {}): classify takes paired reads", label, rn, String::from_utf8_lossy(bam::name(r)), f),
        };
        let lname = r[bam::O_LNAME] as usize;
        ensure!(lname >= 2, "{}: record {} has no name", label, rn);
        let ncig = le_u16(&r[bam::O_NCIG..]) as usize;
        let l = le_u32(&r[bam::O_LSEQ..]) as usize;
        let cig = bam::O_NAME + lname;
        let so = cig + 4 * ncig;
        let qo = so + (l + 1) / 2;
        ensure!(qo + l <= r.len(), "{}: record {} is shorter than its fields", label, rn);
        let name = &r[bam::O_NAME..bam::O_NAME + lname - 1];
        ensure!(l > 0, "{}: the primary record {} ({}) holds no bases: its read cannot be given back", label, rn, String::from_utf8_lossy(name));
        ensure!(r[qo] != 0xff, "{}: the primary record {} ({}) holds no qualities: its read cannot be given back", label, rn, String::from_utf8_lossy(name));
        for k in 0..ncig {
            ensure!(le_u32(&r[cig + 4 * k..]) & 15 != 5, "{}: the primary record {} ({}) is hard-clipped: its read cannot be given back", label, rn, String::from_utf8_lossy(name));
        }
        let b = (o as u64 / BUCKET_PAIRS) as usize;
        let v = &mut local[b];
        v.extend_from_slice(&o.to_le_bytes());
        v.push(mate | (((f >> 4) & 1) as u8) << 1);
        v.push((lname - 1) as u8);
        v.extend_from_slice(&(l as u32).to_le_bytes());
        v.extend_from_slice(name);
        v.extend_from_slice(&r[so..qo + l]);
        if v.len() >= FLUSH {
            bk.append(b, v)?;
            st.bytes += v.len() as u64;
            v.clear();
        }
        st.primary += 1;
        st.max_ord = Some(st.max_ord.map_or(o, |m| m.max(o)));
    }
    Ok(())
}

/// Pass 1: every primary record of the BAM into the bucket files of `dir`.
pub fn pass1(bam_path: &str, ord_path: &str, dir: &str, threads: usize, limit: Option<u64>) -> Result<Pass1> {
    let clock = Clock::start();
    std::fs::create_dir_all(dir).map_err(|e| Error::new(format!("cannot create {}: {}", dir, e)))?;
    // the leftovers of an interrupted run would be read as records
    for e in std::fs::read_dir(dir)? {
        let p = e?.path();
        if p.extension().map(|x| x == "reads").unwrap_or(false) {
            std::fs::remove_file(&p)?;
        }
    }
    let mut sr = SidecarReader::open(ord_path)?;
    let workers = (threads / 4).clamp(1, 8);
    let mut br = bam::Reader::open(bam_path, threads.saturating_sub(workers).max(1))?;
    let bk = Arc::new(Buckets { dir: dir.to_string(), files: (0..MAX_BUCKETS).map(|_| Mutex::new(None)).collect() });
    let (tx, rx) = sync_channel::<(bam::Batch, Vec<u32>, u64)>(workers * 2);
    let rx = Arc::new(Mutex::new(rx));
    let mut hs = Vec::new();
    for _ in 0..workers {
        let rx = rx.clone();
        let bk = bk.clone();
        let label = bam_path.to_string();
        hs.push(std::thread::spawn(move || -> Result<WStats> {
            let mut local: Vec<Vec<u8>> = (0..MAX_BUCKETS).map(|_| Vec::new()).collect();
            let mut st = WStats::default();
            loop {
                let job = { rx.lock().unwrap().recv() };
                let (batch, ords, first) = match job {
                    Ok(j) => j,
                    Err(_) => break,
                };
                scatter(&batch, &ords, first, limit, &mut local, &bk, &mut st, &label)?;
            }
            for (b, v) in local.iter().enumerate() {
                if !v.is_empty() {
                    bk.append(b, v)?;
                    st.bytes += v.len() as u64;
                }
            }
            Ok(st)
        }));
    }
    let mut n = 0u64;
    let mut read_err: Option<Error> = None;
    loop {
        let mut batch = bam::Batch::default();
        if let Err(e) = br.next_batch(4 << 20, &mut batch) {
            read_err = Some(e);
            break;
        }
        if batch.is_empty() {
            break;
        }
        let mut ords = Vec::with_capacity(batch.len());
        if let Err(e) = sr.take(batch.len(), &mut ords) {
            read_err = Some(Error::new(format!("{} ({} has more records than this sidecar names): {}", ord_path, bam_path, e.msg)));
            break;
        }
        let k = batch.len() as u64;
        if tx.send((batch, ords, n)).is_err() {
            break; // every worker stopped: their error is reported below
        }
        n += k;
    }
    drop(tx);
    let mut st = WStats::default();
    let mut werr: Option<Error> = None;
    for h in hs {
        match h.join() {
            Ok(Ok(s)) => {
                st.primary += s.primary;
                st.skipped += s.skipped;
                st.bytes += s.bytes;
                st.max_ord = match (st.max_ord, s.max_ord) {
                    (Some(a), Some(b)) => Some(a.max(b)),
                    (a, b) => a.or(b),
                };
            }
            Ok(Err(e)) => {
                if werr.is_none() {
                    werr = Some(e);
                }
            }
            Err(_) => werr = Some(Error::new("a thread of the reads' first pass failed")),
        }
    }
    if let Some(e) = read_err.or(werr) {
        return Err(e);
    }
    for f in bk.files.iter() {
        if let Some(f) = f.lock().unwrap().as_mut() {
            f.flush()?;
        }
    }
    ensure!(sr.exhausted() && n == sr.n, "{} holds {} records and {} names {}: it is not the ordinal sidecar of this BAM", bam_path, n, ord_path, sr.n);
    let found = st.max_ord.map(|m| m as u64 + 1).unwrap_or(0);
    let pairs = match limit {
        Some(l) => l.min(found),
        None => found,
    };
    ensure!(st.primary == 2 * pairs, "{}: {} primary records for {} pairs (each read has exactly one)", bam_path, st.primary, pairs);
    Ok(Pass1 { records: n, primary: st.primary, secondary_or_supplementary: st.skipped, pairs, tmp_bytes: st.bytes, seconds: clock.s() })
}

/// A bucket of pass 2: its records and each (pair, mate) slot's offset.
struct Bucket {
    base: u64,
    np: usize,
    data: Vec<u8>,
    slots: Vec<u64>,
}

fn load_bucket(dir: &str, b: usize, pairs: u64, keep: bool) -> Result<Bucket> {
    let base = b as u64 * BUCKET_PAIRS;
    let np = (pairs - base).min(BUCKET_PAIRS) as usize;
    let p = Buckets::path(dir, b);
    let data = match std::fs::read(&p) {
        Ok(d) => d,
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => Vec::new(),
        Err(e) => return Err(Error::new(format!("cannot read {}: {}", p, e))),
    };
    if !keep {
        let _ = std::fs::remove_file(&p);
    }
    let mut slots = vec![u64::MAX; 2 * np];
    let mut off = 0usize;
    while off < data.len() {
        ensure!(off + HEAD <= data.len(), "{}: a truncated record", p);
        let o = le_u32(&data[off..]) as u64;
        let fl = data[off + 4];
        let ln = data[off + 5] as usize;
        let l = le_u32(&data[off + 6..]) as usize;
        let len = HEAD + ln + (l + 1) / 2 + l;
        ensure!(off + len <= data.len(), "{}: a truncated record", p);
        ensure!(o >= base && o < base + np as u64, "{}: a record of pair {} in the bucket of pairs {}-{}", p, o + 1, base + 1, base + np as u64);
        let s = ((o - base) as usize) * 2 + (fl & 1) as usize;
        if slots[s] != u64::MAX {
            bail!("pair {} ({}): the alignment holds two primary records of read {}", o + 1, String::from_utf8_lossy(&data[off + HEAD..off + HEAD + ln]), (fl & 1) + 1);
        }
        slots[s] = off as u64;
        off += len;
    }
    if let Some(s) = slots.iter().position(|&x| x == u64::MAX) {
        bail!("pair {}: the alignment holds no primary record of read {} (every read needs one)", base + (s / 2) as u64 + 1, s % 2 + 1);
    }
    Ok(Bucket { base, np, data, slots })
}

/// One read as canonical FASTQ text; `suffix`: what the name ended with in the FASTQ file.
#[inline]
fn put_read(out: &mut Vec<u8>, data: &[u8], off: usize, suffix: &[u8]) {
    let fl = data[off + 4];
    let ln = data[off + 5] as usize;
    let l = le_u32(&data[off + 6..]) as usize;
    let n0 = off + HEAD;
    let s0 = n0 + ln;
    let q0 = s0 + (l + 1) / 2;
    let seq = &data[s0..q0];
    let qual = &data[q0..q0 + l];
    out.push(b'@');
    out.extend_from_slice(&data[n0..s0]);
    out.extend_from_slice(suffix);
    out.push(b'\n');
    let at = out.len();
    out.resize(at + l, 0);
    let dst = &mut out[at..];
    if fl & 2 == 0 {
        for (j, &b) in seq[..l / 2].iter().enumerate() {
            dst[2 * j] = NT16[(b >> 4) as usize];
            dst[2 * j + 1] = NT16[(b & 15) as usize];
        }
        if l & 1 == 1 {
            dst[l - 1] = NT16[(seq[l / 2] >> 4) as usize];
        }
    } else {
        for (k, d) in dst.iter_mut().enumerate() {
            let i = l - 1 - k;
            let c = (seq[i >> 1] >> ((!i & 1) << 2)) & 15;
            *d = NT16[COMP4[c as usize] as usize];
        }
    }
    out.extend_from_slice(b"\n+\n");
    if fl & 2 == 0 {
        out.extend(qual.iter().map(|&q| q.wrapping_add(33)));
    } else {
        out.extend(qual.iter().rev().map(|&q| q.wrapping_add(33)));
    }
    out.push(b'\n');
}

/// A batch of pairs as r1 and r2 FASTQ text, with the digests of both.
struct Batch2 {
    first: u64,
    n: usize,
    b1: Vec<u8>,
    b2: Vec<u8>,
    d: [u8; 64],
}

fn digest_pair(b1: &[u8], b2: &[u8]) -> [u8; 64] {
    let mut d = [0u8; 64];
    d[..32].copy_from_slice(&blake2b(b1, &[], 32));
    d[32..].copy_from_slice(&blake2b(b2, &[], 32));
    d
}

fn format_batch(bk: &Bucket, j: usize, suffix: &[Vec<u8>; 2]) -> Batch2 {
    let lo = j * BATCH;
    let hi = ((j + 1) * BATCH).min(bk.np);
    let est = (bk.data.len() / bk.np.max(1)) * (hi - lo) + 16 * (hi - lo);
    let (mut b1, mut b2) = (Vec::with_capacity(est), Vec::with_capacity(est));
    for k in lo..hi {
        put_read(&mut b1, &bk.data, bk.slots[2 * k] as usize, &suffix[0]);
        put_read(&mut b2, &bk.data, bk.slots[2 * k + 1] as usize, &suffix[1]);
    }
    let d = digest_pair(&b1, &b2);
    Batch2 { first: bk.base + lo as u64, n: hi - lo, b1, b2, d }
}

/// Pass 2, on its own thread: the buckets in order (the next one read ahead), each formatted by
/// `fmt` threads, the batches sent in order.
fn gather(dir: String, pairs: u64, fmt: usize, keep: bool, suffix: [Vec<u8>; 2], tx: SyncSender<Result<Batch2>>) {
    let nb = pairs.div_ceil(BUCKET_PAIRS) as usize;
    let (ltx, lrx) = sync_channel::<Result<Bucket>>(1);
    let d = dir.clone();
    let loader = std::thread::spawn(move || {
        for b in 0..nb {
            let r = load_bucket(&d, b, pairs, keep);
            let stop = r.is_err();
            if ltx.send(r).is_err() || stop {
                return;
            }
        }
    });
    'buckets: for _ in 0..nb {
        let bk = match lrx.recv() {
            Ok(Ok(b)) => b,
            Ok(Err(e)) => {
                let _ = tx.send(Err(e));
                break;
            }
            Err(_) => {
                let _ = tx.send(Err(Error::new("the reads' bucket reader stopped")));
                break;
            }
        };
        let nbat = bk.np.div_ceil(BATCH);
        let mut j = 0;
        while j < nbat {
            let wave = (nbat - j).min(fmt);
            let outs: Vec<Batch2> = std::thread::scope(|s| {
                let hs: Vec<_> = (0..wave).map(|w| {
                    let (bk, suffix) = (&bk, &suffix);
                    s.spawn(move || format_batch(bk, j + w, suffix))
                }).collect();
                hs.into_iter().map(|h| h.join().expect("a formatting thread failed")).collect()
            });
            for o in outs {
                if tx.send(Ok(o)).is_err() {
                    break 'buckets; // the reader stopped early (classify --first, or an error)
                }
            }
            j += wave;
        }
    }
    drop(lrx);
    let _ = loader.join();
}

/// The pairs of an alignment, in the aligner's order, as FASTQ text batches.
pub struct AlnPairs {
    rx: Option<Receiver<Result<Batch2>>>,
    gather: Option<JoinHandle<()>>,
    cur: Option<(Vec<u8>, Vec<u8>, usize)>,
    pub pass1: Pass1,
    pub pairs: u64,
    pub delivered: u64,
    pub text_bytes: [u64; 2],
    digests: Vec<u8>,
    pass2: Clock,
    dir: String,
    keep: bool,
    pub bam: String,
    pub ord: String,
    pub suffix: [Vec<u8>; 2],
}

impl AlnPairs {
    /// Pass 1 over `bam_path` (this call's time), then pass 2 on its own threads. `limit`: the
    /// first pairs only (classify --first). `suffix`: what the names of the first and of the
    /// second reads ended with in the FASTQ files (`name_suffixes`).
    pub fn open(bam_path: &str, ord_path: &str, dir: &str, threads: usize, limit: Option<u64>, keep: bool, suffix: [Vec<u8>; 2]) -> Result<AlnPairs> {
        let p1 = pass1(bam_path, ord_path, dir, threads, limit)?;
        let fmt = (threads / 8).clamp(1, 8);
        let (tx, rx) = sync_channel::<Result<Batch2>>(2 * fmt);
        let (d, pairs, sfx) = (dir.to_string(), p1.pairs, suffix.clone());
        let h = std::thread::spawn(move || gather(d, pairs, fmt, keep, sfx, tx));
        Ok(AlnPairs {
            rx: Some(rx),
            gather: Some(h),
            cur: None,
            pairs: p1.pairs,
            pass1: p1,
            delivered: 0,
            text_bytes: [0, 0],
            digests: Vec::new(),
            pass2: Clock::start(),
            dir: dir.to_string(),
            keep,
            bam: bam_path.to_string(),
            ord: ord_path.to_string(),
            suffix,
        })
    }

    /// The next `want` pairs (fewer at the end, none after it) as r1 and r2 FASTQ text, and their
    /// number.
    pub fn take(&mut self, want: usize) -> Result<(Vec<u8>, Vec<u8>, usize)> {
        if want == 0 {
            return Ok((Vec::new(), Vec::new(), 0));
        }
        if self.cur.is_none() {
            let next = self.rx.as_ref().and_then(|r| r.recv().ok());
            match next {
                None => {
                    ensure!(self.delivered == self.pairs, "the reads' second pass stopped after {} of {} pairs", self.delivered, self.pairs);
                    return Ok((Vec::new(), Vec::new(), 0));
                }
                Some(Err(e)) => return Err(e),
                Some(Ok(b)) => {
                    ensure!(b.first == self.delivered, "the reads' second pass gave pair {} where pair {} was due", b.first + 1, self.delivered + 1);
                    self.digests.extend_from_slice(&b.d);
                    self.cur = Some((b.b1, b.b2, b.n));
                }
            }
        }
        let (mut b1, mut b2, n) = self.cur.take().unwrap();
        let k = want.min(n);
        if k < n {
            let e1 = nth_nl_end(&b1, 4 * k).expect("a whole batch");
            let e2 = nth_nl_end(&b2, 4 * k).expect("a whole batch");
            let t1 = b1.split_off(e1);
            let t2 = b2.split_off(e2);
            self.cur = Some((t1, t2, n - k));
        }
        self.delivered += k as u64;
        self.text_bytes[0] += b1.len() as u64;
        self.text_bytes[1] += b2.len() as u64;
        Ok((b1, b2, k))
    }

    /// The reads digest of the batches delivered so far (all of them once `take` returned none).
    pub fn digest(&self) -> String {
        reads_digest(self.delivered, &self.digests)
    }

    /// Stop pass 2 and remove the bucket files; the report.
    pub fn finish(mut self) -> Result<J> {
        drop(self.rx.take());
        if let Some(h) = self.gather.take() {
            h.join().map_err(|_| Error::new("the reads' second pass failed"))?;
        }
        if !self.keep {
            let _ = std::fs::remove_dir_all(&self.dir);
        }
        Ok(self.report())
    }

    pub fn report(&self) -> J {
        let mut j = J::obj();
        j.set("source", "alignment")
            .set("bam", self.bam.as_str())
            .set("ord", self.ord.as_str())
            .set("pairs", self.delivered)
            .set("digest", self.digest())
            .set("digest_method", DIGEST_METHOD)
            .set("name_suffix", J::obj().set("r1", String::from_utf8_lossy(&self.suffix[0]).as_ref()).set("r2", String::from_utf8_lossy(&self.suffix[1]).as_ref()).clone())
            .set("bytes", J::from(self.text_bytes.to_vec()))
            .set("records", self.pass1.records)
            .set("primary_records", self.pass1.primary)
            .set("secondary_or_supplementary", self.pass1.secondary_or_supplementary)
            .set("tmp_bytes", self.pass1.tmp_bytes)
            .set("pass1_seconds", self.pass1.seconds)
            .set("pass2_seconds", self.pass2.s());
        j
    }
}

impl Drop for AlnPairs {
    fn drop(&mut self) {
        drop(self.rx.take());
        if let Some(h) = self.gather.take() {
            let _ = h.join();
        }
    }
}

/// The reads digest from the batches' digests (64 bytes each).
pub fn reads_digest(pairs: u64, batch_digests: &[u8]) -> String {
    let mut h = Sha256::new();
    h.update(DIGEST_METHOD.as_bytes());
    h.update(&pairs.to_le_bytes());
    h.update(&(BATCH as u64).to_le_bytes());
    h.update(batch_digests);
    h.hex()
}

/// FASTQ records (four lines each) in canonical form: "@" and the name (the header's first word,
/// whole: the aligner's choice among equal hits depends on it), the bases as htslib's sixteen
/// letters, "+", the qualities. Returns their number and how their names end.
pub fn canonical_fastq(b: &[u8], label: &str, first: u64, out: &mut Vec<u8>) -> Result<(usize, NameEnd)> {
    let mut p = 0usize;
    let mut k = 0usize;
    let mut end = NameEnd::Unseen;
    while p < b.len() {
        let mut lines = [(0usize, 0usize); 4];
        for l in lines.iter_mut() {
            let e = find_nl(b, p).ok_or_else(|| Error::new(format!("{}: record {} is incomplete", label, first + k as u64 + 1)))?;
            let mut ee = e;
            if ee > p && b[ee - 1] == b'\r' {
                ee -= 1;
            }
            *l = (p, ee);
            p = e + 1;
        }
        let (h0, h1) = lines[0];
        ensure!(h1 > h0 && b[h0] == b'@', "{}: record {} does not start with '@'", label, first + k as u64 + 1);
        ensure!(lines[1].1 - lines[1].0 == lines[3].1 - lines[3].0, "{}: record {} has bases and qualities of different lengths", label, first + k as u64 + 1);
        let mut ne = h0 + 1;
        while ne < h1 && b[ne] != b' ' && b[ne] != b'\t' {
            ne += 1;
        }
        end = end.join(NameEnd::of(&b[h0 + 1..ne]));
        out.extend_from_slice(&b[h0..ne]);
        out.push(b'\n');
        out.extend(b[lines[1].0..lines[1].1].iter().map(|&c| NT16[nt16_code(c) as usize]));
        out.extend_from_slice(b"\n+\n");
        out.extend_from_slice(&b[lines[3].0..lines[3].1]);
        out.push(b'\n');
        k += 1;
    }
    Ok((k, end))
}

/// The reads digest of two FASTQ files (put in canonical form), and their pair count. `limit`:
/// the first pairs only.
pub fn fastq_digest(r1: &str, r2: &str, threads: usize, limit: Option<u64>) -> Result<(u64, String)> {
    fastq_digest_files(r1, r2, threads, limit).map(|x| (x.0, x.1))
}

/// The digest of one read file as classify computes it while it reads the file (bgzf.rs `Stream`):
/// the method, the digest (None for a file not read to its end, or a method that gives none), and
/// the file's size.
pub type FileDigest = (&'static str, Option<String>, u64);

/// `fastq_digest`, each file's own digest, and how each file's names end.
pub fn fastq_digest_files(r1: &str, r2: &str, threads: usize, limit: Option<u64>) -> Result<(u64, String, [FileDigest; 2], [NameEnd; 2])> {
    let inflaters = (threads / 4).max(1);
    let mut f1 = FqFile::open(r1, inflaters)?;
    let mut f2 = FqFile::open(r2, inflaters)?;
    let workers = threads.saturating_sub(2 * inflaters).max(1);
    let (jtx, jrx) = sync_channel::<(u64, u64, Vec<u8>, Vec<u8>)>(2 * workers);
    let jrx = Arc::new(Mutex::new(jrx));
    let (dtx, drx) = sync_channel::<Result<(u64, [u8; 64], [NameEnd; 2])>>(2 * workers);
    let mut hs = Vec::new();
    for _ in 0..workers {
        let jrx = jrx.clone();
        let dtx = dtx.clone();
        let (l1, l2) = (r1.to_string(), r2.to_string());
        hs.push(std::thread::spawn(move || {
            let (mut c1, mut c2) = (Vec::new(), Vec::new());
            loop {
                let job = { jrx.lock().unwrap().recv() };
                let (seq, first, b1, b2) = match job {
                    Ok(j) => j,
                    Err(_) => return,
                };
                c1.clear();
                c2.clear();
                let r = canonical_fastq(&b1, &l1, first, &mut c1)
                    .and_then(|(_, e1)| canonical_fastq(&b2, &l2, first, &mut c2).map(|(_, e2)| [e1, e2]))
                    .map(|ends| (seq, digest_pair(&c1, &c2), ends));
                if dtx.send(r).is_err() {
                    return;
                }
            }
        }));
    }
    drop(dtx);
    let collector = std::thread::spawn(move || -> Result<(Vec<u8>, [NameEnd; 2])> {
        let mut pending: BTreeMap<u64, [u8; 64]> = BTreeMap::new();
        let mut next = 0u64;
        let mut all = Vec::new();
        let mut ends = [NameEnd::Unseen; 2];
        for r in drx {
            let (seq, d, e) = r?;
            ends = [ends[0].join(e[0]), ends[1].join(e[1])];
            pending.insert(seq, d);
            while let Some(d) = pending.remove(&next) {
                all.extend_from_slice(&d);
                next += 1;
            }
        }
        ensure!(pending.is_empty(), "reads-digest: batches were lost");
        Ok((all, ends))
    });
    let mut n = 0u64;
    let mut seq = 0u64;
    let mut err: Option<Error> = None;
    loop {
        let want = match limit {
            Some(l) => ((l - n) as usize).min(BATCH),
            None => BATCH,
        };
        if want == 0 {
            break;
        }
        let r = f1.take(want).and_then(|(b1, k1)| f2.take(if k1 == 0 { 1 } else { k1 }).map(|(b2, k2)| (b1, k1, b2, k2)));
        let (b1, k1, b2, k2) = match r {
            Ok(x) => x,
            Err(e) => {
                err = Some(e);
                break;
            }
        };
        if k1 == 0 {
            if k2 != 0 {
                err = Some(Error::new(format!("{} has more records than {}", r2, r1)));
            }
            break;
        }
        if k2 != k1 {
            err = Some(Error::new(format!("{} has fewer records than {}", r2, r1)));
            break;
        }
        if jtx.send((seq, n, b1, b2)).is_err() {
            break;
        }
        seq += 1;
        n += k1 as u64;
    }
    drop(jtx);
    for h in hs {
        let _ = h.join();
    }
    let all = collector.join().map_err(|_| Error::new("reads-digest: the collector failed"))?;
    if let Some(e) = err {
        return Err(e);
    }
    let (all, ends) = all?;
    ensure!(all.len() as u64 == 64 * seq, "reads-digest: {} batch digests for {} batches", all.len() / 64, seq);
    let fd = |f: &mut FqFile| -> FileDigest { (f.s.digest_method, f.s.sha256(), *f.s.raw_bytes.lock().unwrap()) };
    let files = [fd(&mut f1), fd(&mut f2)];
    Ok((n, reads_digest(n, &all), files, ends))
}

/// gl1seq reads-digest --r1 X --r2 Y [--first N] [--report FILE] : the reads digest of two FASTQ
/// files, (5.11, format /2) each file's own digest, which an update checks while it reads the
/// file (`classify --expect-reads FILE`), and how each file's names end (`name_suffix`: "" or
/// "/d"; null when they end in more than one way), which the pairs given back from an alignment
/// need back.
pub fn digest_main(a: &Args) -> Result<()> {
    let clock = Clock::start();
    let r1 = a.req("r1")?;
    let r2 = a.req("r2")?;
    let first: u64 = a.num("first", 0)?;
    let report = a.opt("report");
    let threads = crate::util::threads(a)?;
    a.finish()?;
    let (n, d, files, ends) = fastq_digest_files(&r1, &r2, threads, if first > 0 { Some(first) } else { None })?;
    let file = |path: &str, f: &FileDigest| -> J {
        J::obj().set("path", path).set("digest_method", f.0).set("digest", f.1.clone().map(J::from).unwrap_or(J::Null)).set("bytes", f.2).clone()
    };
    let mut j = J::obj();
    j.set("format", "gl1seq-reads-digest/2").set("r1", r1.as_str()).set("r2", r2.as_str()).set("pairs", n).set("digest", d).set("digest_method", DIGEST_METHOD)
        .set("files", J::obj().set("r1", file(&r1, &files[0])).set("r2", file(&r2, &files[1])).clone())
        .set("name_suffix", J::obj().set("r1", ends[0].json()).set("r2", ends[1].json()).clone())
        .set("from_alignment", ends[0] != NameEnd::Mixed && ends[1] != NameEnd::Mixed)
        .set("whole", first == 0)
        .set("seconds", clock.s());
    if let Some(p) = report {
        crate::util::write_atomic(&p, j.pretty().as_bytes())?;
    }
    println!("{}", j.to_string());
    Ok(())
}

/// gl1seq reads-from-bam --bam OLD.bam --ord OLD.bam.gord --out1 R1 --out2 R2 [--tmp DIR]
///   [--first N] [--expect-reads RECORD | --expect-digest HEX] [--reads-suffix A,B] [--report R.json] :
/// the pairs of an alignment in the order the aligner read them, as two plain FASTQ files (or
/// FIFOs, for an aligner reading them). --expect-reads: the record of the reads the alignment was
/// made from (gl1seq reads-digest --report): its name endings are put back and its digest is
/// checked. --reads-suffix: the endings alone (as in /1,/2; default none).
pub fn from_bam_main(a: &Args) -> Result<()> {
    let clock = Clock::start();
    let bam_path = a.req("bam")?;
    let ord = a.req("ord")?;
    let o1 = a.req("out1")?;
    let o2 = a.req("out2")?;
    let tmp = a.opt("tmp").unwrap_or_else(|| format!("{}.reads.tmp", o1));
    let first: u64 = a.num("first", 0)?;
    let mut expect = a.opt("expect-digest");
    let record = match a.opt("expect-reads") {
        Some(p) => {
            let j = J::parse(&crate::util::read_all(&p)?)?;
            ensure!(j.req("format")?.as_str()? == "gl1seq-reads-digest/2", "reads-from-bam: {} is not a reads record (gl1seq reads-digest --report)", p);
            Some((p, j))
        }
        None => None,
    };
    let suffix = name_suffixes(a.opt("reads-suffix").as_deref(), record.as_ref().map(|(p, j)| (p.as_str(), j)))?;
    if let (Some((_, j)), true, true) = (&record, expect.is_none(), first == 0) {
        if j.req("whole")?.as_bool()? {
            expect = Some(j.req("digest")?.as_str()?.to_string());
        }
    }
    let report = a.opt("report");
    let threads = crate::util::threads(a)?;
    a.finish()?;
    let mut src = AlnPairs::open(&bam_path, &ord, &tmp, threads, if first > 0 { Some(first) } else { None }, false, suffix)?;
    let (t1, q1) = byte_queue(64 << 20);
    let (t2, q2) = byte_queue(64 << 20);
    let h1 = crate::classify::writer(o1.clone(), q1);
    let h2 = crate::classify::writer(o2.clone(), q2);
    let mut err: Option<Error> = None;
    loop {
        match src.take(BATCH) {
            Ok((b1, b2, n)) => {
                if n == 0 {
                    break;
                }
                if t1.send(b1).is_err() || t2.send(b2).is_err() {
                    err = Some(Error::new(format!("{} or {} was closed before the last pair", o1, o2)));
                    break;
                }
            }
            Err(e) => {
                err = Some(e);
                break;
            }
        }
    }
    drop(t1);
    drop(t2);
    let w1 = h1.join().map_err(|_| Error::new("a writer failed"))?;
    let w2 = h2.join().map_err(|_| Error::new("a writer failed"))?;
    if let Some(e) = err {
        return Err(e);
    }
    w1?;
    w2?;
    let mut j = src.finish()?;
    j.set("format", "gl1seq-reads-from-bam/1").set("out1", o1.as_str()).set("out2", o2.as_str()).set("seconds", clock.s());
    let d = j.get("digest").and_then(|x| x.as_str().ok()).unwrap_or("").to_string();
    if let Some(p) = &report {
        crate::util::write_atomic(p, j.pretty().as_bytes())?;
    }
    println!("{}", j.to_string());
    if let Some(e) = expect {
        if e != d {
            return Err(Error::check(format!("the reads given back have digest {}, the FASTQ files {}: the alignment does not hold the reads as they were read (names that ended in /1 and /2 need their endings back: --expect-reads RECORD, or --reads-suffix /1,/2)", d, e)));
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::deflate::{Encoder, BGZF_EOF, BGZF_MAX_INPUT};

    fn rc(s: &[u8]) -> Vec<u8> {
        s.iter().rev().map(|&c| match c {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            b'T' => b'A',
            b'M' => b'K',
            b'K' => b'M',
            b'R' => b'Y',
            b'Y' => b'R',
            b'V' => b'B',
            b'B' => b'V',
            b'H' => b'D',
            b'D' => b'H',
            x => x,
        }).collect()
    }

    /// A BAM record (block size included) of a read as an aligner writes it.
    fn record(name: &str, flag: u16, tid: i32, pos: i32, seq_fwd: &[u8], qual_fwd: &[u8], cigar: &[(u32, u32)]) -> Vec<u8> {
        let rev = flag & 0x10 != 0;
        let (seq, qual): (Vec<u8>, Vec<u8>) = if rev { (rc(seq_fwd), qual_fwd.iter().rev().cloned().collect()) } else { (seq_fwd.to_vec(), qual_fwd.to_vec()) };
        let l = seq.len();
        let mut r = Vec::new();
        r.extend_from_slice(&0u32.to_le_bytes());
        r.extend_from_slice(&tid.to_le_bytes());
        r.extend_from_slice(&pos.to_le_bytes());
        r.push((name.len() + 1) as u8);
        r.push(60);
        r.extend_from_slice(&0u16.to_le_bytes());
        r.extend_from_slice(&(cigar.len() as u16).to_le_bytes());
        r.extend_from_slice(&flag.to_le_bytes());
        r.extend_from_slice(&(l as u32).to_le_bytes());
        r.extend_from_slice(&(-1i32).to_le_bytes());
        r.extend_from_slice(&(-1i32).to_le_bytes());
        r.extend_from_slice(&0i32.to_le_bytes());
        r.extend_from_slice(name.as_bytes());
        r.push(0);
        for &(op, len) in cigar {
            r.extend_from_slice(&(len << 4 | op).to_le_bytes());
        }
        let mut packed = vec![0u8; l.div_ceil(2)];
        for (i, &c) in seq.iter().enumerate() {
            packed[i / 2] |= nt16_code(c) << if i % 2 == 0 { 4 } else { 0 };
        }
        r.extend_from_slice(&packed);
        if qual.is_empty() {
            r.extend(std::iter::repeat(0xffu8).take(l));
        } else {
            r.extend(qual.iter().map(|&q| q - 33));
        }
        let bs = (r.len() - 4) as u32;
        r[..4].copy_from_slice(&bs.to_le_bytes());
        r
    }

    fn write_bam(path: &str, recs: &[Vec<u8>]) {
        let mut hdr = b"BAM\x01".to_vec();
        hdr.extend_from_slice(&0u32.to_le_bytes());
        hdr.extend_from_slice(&1u32.to_le_bytes());
        hdr.extend_from_slice(&5u32.to_le_bytes());
        hdr.extend_from_slice(b"chr1\0");
        hdr.extend_from_slice(&10_000_000u32.to_le_bytes());
        let mut e = Encoder::new();
        let mut f = Vec::new();
        let mut blk = hdr;
        for r in recs {
            if blk.len() + r.len() > BGZF_MAX_INPUT {
                e.bgzf_member(&blk, &mut f);
                blk.clear();
            }
            blk.extend_from_slice(r);
        }
        e.bgzf_member(&blk, &mut f);
        f.extend_from_slice(&BGZF_EOF);
        std::fs::write(path, &f).unwrap();
    }

    fn write_gord(path: &str, ords: &[u32]) {
        let mut b = b"GL1GORD1".to_vec();
        b.extend_from_slice(&(ords.len() as u64).to_le_bytes());
        b.extend_from_slice(&0u64.to_le_bytes());
        for o in ords {
            b.extend_from_slice(&o.to_le_bytes());
        }
        std::fs::write(path, &b).unwrap();
    }

    struct Rng(u64);
    impl Rng {
        fn next(&mut self) -> u64 {
            self.0 ^= self.0 << 13;
            self.0 ^= self.0 >> 7;
            self.0 ^= self.0 << 17;
            self.0
        }
    }

    /// A set of pairs, their FASTQ text, and a coordinate-sorted BAM of them with supplementary
    /// and secondary records, reverse strands, unmapped reads and odd lengths, and its sidecar.
    fn fixture(d: &str, pairs: usize, seed: u64) -> (Vec<u8>, Vec<u8>) {
        let mut g = Rng(seed);
        let letters = b"ACGTACGTACGTACGTNRY";
        let (mut fq1, mut fq2) = (Vec::new(), Vec::new());
        let mut recs: Vec<(u64, Vec<u8>, u32)> = Vec::new(); // (coordinate key, record, ordinal)
        for o in 0..pairs {
            let name = format!("p{}:{}", o, g.next() % 1000);
            for m in 0..2u16 {
                let l = 40 + (g.next() % 120) as usize;
                let seq: Vec<u8> = (0..l).map(|_| letters[(g.next() % letters.len() as u64) as usize]).collect();
                let qual: Vec<u8> = (0..l).map(|_| 33 + (g.next() % 41) as u8).collect();
                let out = if m == 0 { &mut fq1 } else { &mut fq2 };
                out.extend_from_slice(format!("@{}\n", name).as_bytes());
                out.extend_from_slice(&seq);
                out.extend_from_slice(b"\n+\n");
                out.extend_from_slice(&qual);
                out.push(b'\n');
                let unmapped = g.next() % 10 == 0;
                let rev = !unmapped && g.next() % 2 == 0;
                let flag = 1 | if m == 0 { 0x40 } else { 0x80 } | if unmapped { 4 } else { 0 } | if rev { 0x10 } else { 0 };
                let (tid, pos) = if unmapped { (-1, -1) } else { (0, (g.next() % 1_000_000) as i32) };
                let cig: Vec<(u32, u32)> = if unmapped { vec![] } else { vec![(4, 3), (0, l as u32 - 3)] };
                let key = if unmapped { u64::MAX } else { (pos as u64) << 1 | rev as u64 };
                recs.push((key, record(&name, flag, tid, pos, &seq, &qual, &cig), o as u32));
                if !unmapped && g.next() % 7 == 0 {
                    // a supplementary (hard-clipped, as minimap2 writes them) and a secondary record
                    let p2 = (g.next() % 1_000_000) as i32;
                    recs.push(((p2 as u64) << 1, record(&name, (flag & !0x10) | 0x800, 0, p2, &seq[..20], &qual[..20], &[(5, l as u32 - 20), (0, 20)]), o as u32));
                    let p3 = (g.next() % 1_000_000) as i32;
                    recs.push(((p3 as u64) << 1, record(&name, (flag & !0x10) | 0x100, 0, p3, b"", b"", &[(0, l as u32)]), o as u32));
                }
            }
        }
        recs.sort_by_key(|x| x.0);
        let bam = format!("{}/a.bam", d);
        write_bam(&bam, &recs.iter().map(|x| x.1.clone()).collect::<Vec<_>>());
        write_gord(&format!("{}.gord", bam), &recs.iter().map(|x| x.2).collect::<Vec<_>>());
        (fq1, fq2)
    }

    fn tmpdir(tag: &str) -> String {
        let d = std::env::temp_dir().join(format!("gl1seq-alnreads-{}-{}", tag, std::process::id()));
        let _ = std::fs::remove_dir_all(&d);
        std::fs::create_dir_all(&d).unwrap();
        d.to_string_lossy().into_owned()
    }

    fn canon(b: &[u8]) -> Vec<u8> {
        let mut c = Vec::new();
        canonical_fastq(b, "t", 0, &mut c).unwrap();
        c
    }

    fn plain() -> [Vec<u8>; 2] {
        [Vec::new(), Vec::new()]
    }

    #[test]
    fn gives_the_pairs_back_in_the_aligners_order() {
        let d = tmpdir("order");
        // batches within one bucket, and the split of a batch by a smaller request (several
        // buckets: the chr21 stand-in's 590,205 pairs, bench/v4 alnreads check)
        let (fq1, fq2) = fixture(&d, 40_000, 7);
        let bam = format!("{}/a.bam", d);
        let mut src = AlnPairs::open(&bam, &format!("{}.gord", bam), &format!("{}/tmp", d), 4, None, false, plain()).unwrap();
        assert_eq!(src.pairs, 40_000);
        let (mut t1, mut t2) = (Vec::new(), Vec::new());
        let mut sizes = Vec::new();
        for want in [1000usize, BATCH, BATCH, BATCH, BATCH] {
            let (b1, b2, n) = src.take(want).unwrap();
            if n == 0 {
                break;
            }
            sizes.push(n);
            t1.extend_from_slice(&b1);
            t2.extend_from_slice(&b2);
        }
        assert_eq!(sizes, vec![1000, BATCH - 1000, BATCH, 40_000 - 2 * BATCH]);
        assert_eq!(src.take(BATCH).unwrap().2, 0);
        assert_eq!(t1, canon(&fq1));
        assert_eq!(t2, canon(&fq2));
        let dg = src.digest();
        let j = src.finish().unwrap();
        assert_eq!(j.get("pairs").unwrap().as_u64().unwrap(), 40_000);
        assert!(!std::path::Path::new(&format!("{}/tmp", d)).exists());
        // the same digest from the FASTQ files
        std::fs::write(format!("{}/r1.fq", d), &fq1).unwrap();
        std::fs::write(format!("{}/r2.fq", d), &fq2).unwrap();
        let (n, fd) = fastq_digest(&format!("{}/r1.fq", d), &format!("{}/r2.fq", d), 3, None).unwrap();
        assert_eq!((n, fd), (40_000, dg));
        let _ = std::fs::remove_dir_all(&d);
    }

    #[test]
    fn first_pairs_only() {
        let d = tmpdir("first");
        let (fq1, fq2) = fixture(&d, 5_000, 11);
        let bam = format!("{}/a.bam", d);
        let mut src = AlnPairs::open(&bam, &format!("{}.gord", bam), &format!("{}/tmp", d), 2, Some(1234), false, plain()).unwrap();
        let (b1, _, n) = src.take(BATCH).unwrap();
        assert_eq!(n, 1234);
        assert_eq!(src.take(BATCH).unwrap().2, 0);
        let c = canon(&fq1);
        assert_eq!(b1, &c[..nth_nl_end(&c, 4 * 1234).unwrap()]);
        let dg = src.digest();
        std::fs::write(format!("{}/r1.fq", d), &fq1).unwrap();
        std::fs::write(format!("{}/r2.fq", d), &fq2).unwrap();
        assert_eq!(fastq_digest(&format!("{}/r1.fq", d), &format!("{}/r2.fq", d), 2, Some(1234)).unwrap(), (1234, dg));
        let _ = std::fs::remove_dir_all(&d);
    }

    #[test]
    fn refuses_what_cannot_come_back() {
        let d = tmpdir("refuse");
        let bam = format!("{}/a.bam", d);
        let q = b"IIIIIIIIII";
        let s = b"ACGTACGTAC";
        let open = |recs: Vec<Vec<u8>>, ords: Vec<u32>| -> Result<AlnPairs> {
            write_bam(&bam, &recs);
            write_gord(&format!("{}.gord", bam), &ords);
            let mut x = AlnPairs::open(&bam, &format!("{}.gord", bam), &format!("{}/tmp", d), 2, None, false, plain())?;
            x.take(BATCH)?;
            Ok(x)
        };
        let ok1 = record("a", 0x41, 0, 5, s, q, &[(0, 10)]);
        let ok2 = record("a", 0x81, 0, 9, s, q, &[(0, 10)]);
        assert!(open(vec![ok1.clone(), ok2.clone()], vec![0, 0]).is_ok());
        // a mate missing, a mate twice, no qualities, a hard clip, the sidecar too short or long
        let e = open(vec![ok1.clone()], vec![0]).err().unwrap();
        assert!(e.msg.contains("primary records for") || e.msg.contains("no primary record"), "{}", e.msg);
        let e = open(vec![ok1.clone(), ok1.clone()], vec![0, 0]).err().unwrap();
        assert!(e.msg.contains("two primary records"), "{}", e.msg);
        let e = open(vec![record("a", 0x41, 0, 5, s, b"", &[(0, 10)]), ok2.clone()], vec![0, 0]).err().unwrap();
        assert!(e.msg.contains("no qualities"), "{}", e.msg);
        let e = open(vec![record("a", 0x41, 0, 5, s, q, &[(5, 2), (0, 10)]), ok2.clone()], vec![0, 0]).err().unwrap();
        assert!(e.msg.contains("hard-clipped"), "{}", e.msg);
        let e = open(vec![ok1.clone(), ok2.clone()], vec![0]).err().unwrap();
        assert!(e.msg.contains("more records than this sidecar"), "{}", e.msg);
        let e = open(vec![ok1.clone(), ok2.clone()], vec![0, 0, 0]).err().unwrap();
        assert!(e.msg.contains("not the ordinal sidecar"), "{}", e.msg);
        let e = open(vec![record("a", 0x1, 0, 5, s, q, &[(0, 10)]), ok2.clone()], vec![0, 0]).err().unwrap();
        assert!(e.msg.contains("first or second read"), "{}", e.msg);
        let _ = std::fs::remove_dir_all(&d);
    }

    #[test]
    fn names_keep_their_endings() {
        // the FASTQ names end in /1 and /2 (wgsim, older Illumina): the BAM holds them without, the
        // aligner drew its choice among equal hits from the name with, so the pairs given back
        // need the endings back, and the digest tells a set with from a set without
        let d = tmpdir("suffix");
        let (fq1, fq2) = fixture(&d, 3_000, 5);
        let add = |fq: &[u8], sfx: &str| -> Vec<u8> {
            let mut out = Vec::new();
            for (i, l) in fq.split(|&c| c == b'\n').enumerate() {
                if i % 4 == 0 && !l.is_empty() {
                    out.extend_from_slice(l);
                    out.extend_from_slice(sfx.as_bytes());
                    out.extend_from_slice(b" a comment\n");
                } else if !l.is_empty() || i % 4 != 0 {
                    out.extend_from_slice(l);
                    out.push(b'\n');
                }
            }
            out
        };
        let (s1, s2) = (add(&fq1, "/1"), add(&fq2, "/2"));
        std::fs::write(format!("{}/r1.fq", d), &s1).unwrap();
        std::fs::write(format!("{}/r2.fq", d), &s2).unwrap();
        let (n, dg, _, ends) = fastq_digest_files(&format!("{}/r1.fq", d), &format!("{}/r2.fq", d), 2, None).unwrap();
        assert_eq!(n, 3_000);
        assert_eq!(ends, [NameEnd::Slash(b'1'), NameEnd::Slash(b'2')]);
        let bam = format!("{}/a.bam", d);
        let sfx = name_suffixes(Some("/1,/2"), None).unwrap();
        let mut src = AlnPairs::open(&bam, &format!("{}.gord", bam), &format!("{}/tmp", d), 2, None, false, sfx).unwrap();
        let (mut t1, mut t2) = (Vec::new(), Vec::new());
        loop {
            let (b1, b2, k) = src.take(BATCH).unwrap();
            if k == 0 {
                break;
            }
            t1.extend_from_slice(&b1);
            t2.extend_from_slice(&b2);
        }
        assert_eq!(t1, canon(&s1));
        assert_eq!(t2, canon(&s2));
        assert_eq!(src.digest(), dg);
        // without the endings: other text, another digest (the check that stops a wrong run)
        let mut bare = AlnPairs::open(&bam, &format!("{}.gord", bam), &format!("{}/tmp2", d), 2, None, false, plain()).unwrap();
        while bare.take(BATCH).unwrap().2 > 0 {}
        assert_ne!(bare.digest(), dg);
        // the record supplies the endings; a file whose names end in more than one way is refused
        let rec = J::parse(br#"{"name_suffix": {"r1": "/1", "r2": "/2"}}"#).unwrap();
        assert_eq!(name_suffixes(None, Some(("r.json", &rec))).unwrap(), [b"/1".to_vec(), b"/2".to_vec()]);
        let rec = J::parse(br#"{"name_suffix": {"r1": "", "r2": null}}"#).unwrap();
        assert!(name_suffixes(None, Some(("r.json", &rec))).err().unwrap().msg.contains("do not end the same way"));
        assert_eq!(name_suffixes(None, None).unwrap(), plain());
        let rec = J::parse(br#"{"digest": "ab"}"#).unwrap();
        assert!(name_suffixes(None, Some(("r.json", &rec))).err().unwrap().msg.contains("does not say how the read names end"));
        assert_eq!(name_suffixes(Some("/1,/2"), Some(("r.json", &rec))).unwrap(), [b"/1".to_vec(), b"/2".to_vec()]);
        assert!(name_suffixes(Some("/1"), None).is_err());
        assert!(name_suffixes(Some("_1,_2"), None).is_err());
        assert_eq!(name_suffixes(Some(",/2"), None).unwrap(), [Vec::new(), b"/2".to_vec()]);
        // minimap2's rule: '/' and a digit after at least one other letter
        assert_eq!(NameEnd::of(b"r/1"), NameEnd::Slash(b'1'));
        assert_eq!(NameEnd::of(b"r/9"), NameEnd::Slash(b'9'));
        assert_eq!(NameEnd::of(b"/1"), NameEnd::Plain);
        assert_eq!(NameEnd::of(b"r/a"), NameEnd::Plain);
        assert_eq!(NameEnd::Slash(b'1').join(NameEnd::Plain), NameEnd::Mixed);
        assert_eq!(NameEnd::Slash(b'1').join(NameEnd::Slash(b'2')), NameEnd::Mixed);
        assert_eq!(NameEnd::Unseen.join(NameEnd::Slash(b'1')).join(NameEnd::Slash(b'1')), NameEnd::Slash(b'1'));
        let _ = std::fs::remove_dir_all(&d);
    }

    #[test]
    fn canonical_form() {
        let b = b"@r1/1 comment\r\nacgtNnRu.\r\n+r1\r\nIIIIIIIII\r\n@r2\nAC\n+\nII\n";
        let c = canon(b);
        assert_eq!(c, b"@r1/1\nACGTNNRTN\n+\nIIIIIIIII\n@r2\nAC\n+\nII\n".to_vec());
        let mut o = Vec::new();
        assert_eq!(canonical_fastq(b, "t", 0, &mut o).unwrap(), (2, NameEnd::Mixed));
        // every code reverse-complements as minimap2's table complements the letters
        for c in 0..16u8 {
            let l = NT16[c as usize];
            assert_eq!(NT16[COMP4[c as usize] as usize], rc(&[l])[0], "{}", l as char);
            assert_eq!(nt16_code(l), c);
        }
    }
}
