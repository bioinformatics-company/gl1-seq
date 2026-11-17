//! The ordinal sidecar of a coordinate-sorted BAM: the FASTQ pair ordinal of every record, in the
//! file's order. File: "GL1GORD1", u64 records, u64 digest of the records' (sort key, name
//! fingerprint) sequence, then u32 per record.
//!
//!   gl1seq sidecar-build --keys P.keys --names P.names --bam OLD.bam --out OLD.bam.gord
//!
//! builds it from original-tee's keys: samtools sorts stably on (tid, pos + 1, reverse) (DESIGN
//! §4.4), so a stable sort of the keys in input order gives each record's ordinal. Every record of
//! the BAM is then checked: its key and its name's fingerprint must match.

use crate::bam;
use crate::fastq::NameFps;
use crate::hash::{mix64, name_fp};
use crate::json::J;
use crate::sam::KeyBuckets;
use crate::util::{create, le_u32, le_u64, read_all, Args, Clock, Error, Result};
use std::io::{BufReader, Read, Write};

#[inline]
pub fn digest_step(h: u64, key: u64, fp: u32) -> u64 {
    mix64(h ^ key.rotate_left(17) ^ ((fp as u64) << 1 | 1))
}

pub struct SidecarWriter {
    w: std::io::BufWriter<std::fs::File>,
    path: String,
    pub n: u64,
    pub digest: u64,
}

impl SidecarWriter {
    pub fn create(path: &str) -> Result<SidecarWriter> {
        let mut w = create(&format!("{}.tmp", path))?;
        w.write_all(b"GL1GORD1")?;
        w.write_all(&[0u8; 16])?;
        Ok(SidecarWriter { w, path: path.to_string(), n: 0, digest: 0 })
    }

    #[inline]
    pub fn push(&mut self, ordinal: u32, key: u64, fp: u32) -> Result<()> {
        self.w.write_all(&ordinal.to_le_bytes())?;
        self.n += 1;
        self.digest = digest_step(self.digest, key, fp);
        Ok(())
    }

    pub fn finish(mut self) -> Result<(u64, u64)> {
        self.w.flush()?;
        drop(self.w);
        let tmp = format!("{}.tmp", self.path);
        let mut f = std::fs::OpenOptions::new().write(true).open(&tmp)?;
        use std::io::{Seek, SeekFrom};
        f.seek(SeekFrom::Start(8))?;
        f.write_all(&self.n.to_le_bytes())?;
        f.write_all(&self.digest.to_le_bytes())?;
        drop(f);
        std::fs::rename(&tmp, &self.path)?;
        Ok((self.n, self.digest))
    }
}

pub struct SidecarReader {
    r: BufReader<std::fs::File>,
    pub n: u64,
    pub digest: u64,
    read: u64,
    buf: Vec<u8>,
    off: usize,
    path: String,
}

impl SidecarReader {
    pub fn open(path: &str) -> Result<SidecarReader> {
        let f = std::fs::File::open(path).map_err(|e| Error::new(format!("cannot open {}: {}", path, e)))?;
        let mut r = BufReader::with_capacity(4 << 20, f);
        let mut h = [0u8; 24];
        crate::util::read_exact_or(&mut r, &mut h, path)?;
        ensure!(&h[..8] == b"GL1GORD1", "{} is not a gl1seq ordinal sidecar", path);
        let n = le_u64(&h[8..]);
        let digest = le_u64(&h[16..]);
        let size = crate::util::file_size(path)?;
        ensure!(size == 24 + 4 * n, "{} has the wrong size (records {})", path, n);
        Ok(SidecarReader { r, n, digest, read: 0, buf: Vec::new(), off: 0, path: path.to_string() })
    }

    /// The next `k` ordinals.
    pub fn take(&mut self, k: usize, out: &mut Vec<u32>) -> Result<()> {
        out.clear();
        while out.len() < k {
            if self.off >= self.buf.len() {
                let left = (self.n - self.read) as usize;
                ensure!(left > 0, "{}: fewer ordinals than records", self.path);
                let want = left.min(1 << 20);
                self.buf.resize(want * 4, 0);
                crate::util::read_exact_or(&mut self.r, &mut self.buf, &self.path)?;
                self.read += want as u64;
                self.off = 0;
            }
            let avail = (self.buf.len() - self.off) / 4;
            let t = avail.min(k - out.len());
            for i in 0..t {
                out.push(le_u32(&self.buf[self.off + 4 * i..]));
            }
            self.off += 4 * t;
        }
        Ok(())
    }

    pub fn exhausted(&self) -> bool {
        self.read == self.n && self.off >= self.buf.len()
    }
}

pub fn build_main(a: &Args) -> Result<()> {
    let clock = Clock::start();
    let keys = a.req("keys")?;
    let names = NameFps::load(&a.req("names")?)?;
    let bam_path = a.req("bam")?;
    let out = a.req("out")?;
    let threads = crate::util::threads(a)?;
    a.finish()?;
    let kj = J::parse(&read_all(&format!("{}/keys.json", keys))?)?;
    let counts: Vec<u64> = kj.req("counts")?.as_arr()?.iter().map(|x| x.as_u64()).collect::<Result<_>>()?;
    let total: u64 = counts.iter().sum();
    let mut br = bam::Reader::open(&bam_path, threads)?;
    let mut sw = SidecarWriter::create(&out)?;
    let mut batch = bam::Batch::default();
    let mut bi = 0usize; // index into the current batch
    br.next_batch(4 << 20, &mut batch)?;
    let mut checked = 0u64;
    let mut ord_seen = vec![0u8; names.fp.len()];
    for (i, &c) in counts.iter().enumerate() {
        if c == 0 {
            continue;
        }
        let mut raw = Vec::with_capacity((c * 12) as usize);
        std::fs::File::open(KeyBuckets::path(&keys, i))?.read_to_end(&mut raw)?;
        ensure!(raw.len() as u64 == c * 12, "bucket {} of {} has the wrong size", i, keys);
        let mut v: Vec<(u64, u32)> = (0..c as usize).map(|j| (le_u64(&raw[12 * j..]), le_u32(&raw[12 * j + 8..]))).collect();
        drop(raw);
        v.sort_by_key(|x| x.0); // stable: ties keep input order, as samtools sort does
        for &(key, ord) in &v {
            if bi >= batch.len() {
                br.next_batch(4 << 20, &mut batch)?;
                bi = 0;
                ensure!(!batch.is_empty(), "{} has fewer records ({}) than the original mapping wrote ({})", bam_path, checked, total);
            }
            let r = batch.rec(bi);
            bi += 1;
            let k2 = bam::sort_key(r);
            if k2 != key {
                return Err(Error::check(format!("record {} of {} has sort key {:x}, the stable order of the original mapping gives {:x}: samtools did not sort as expected", checked + 1, bam_path, k2, key)));
            }
            let fp = name_fp(bam::name(r));
            ensure!((ord as usize) < names.fp.len(), "ordinal {} is beyond the {} pairs", ord, names.fp.len());
            if names.fp[ord as usize] != fp {
                return Err(Error::check(format!("record {} of {} ({}) is not of pair {}: the order of tied records differs from the input order", checked + 1, bam_path, String::from_utf8_lossy(bam::name(r)), ord)));
            }
            ord_seen[ord as usize] = 1;
            sw.push(ord, key, fp)?;
            checked += 1;
        }
    }
    if bi < batch.len() {
        return Err(Error::check(format!("{} has more records than the original mapping wrote ({})", bam_path, total)));
    }
    br.next_batch(4 << 20, &mut batch)?;
    ensure!(batch.is_empty(), "{} has more records than the original mapping wrote ({})", bam_path, total);
    let missing = ord_seen.iter().filter(|&&x| x == 0).count();
    ensure!(missing == 0, "{} pairs have no record in {}", missing, bam_path);
    let (n, digest) = sw.finish()?;
    let mut rep = J::obj();
    rep.set("format", "gl1seq-sidecar/1")
        .set("bam", bam_path.as_str())
        .set("bam_bytes", crate::util::file_size(&bam_path)?)
        .set("records", n)
        .set("pairs", names.fp.len())
        .set("digest", format!("{:016x}", digest))
        .set("seconds", clock.s());
    crate::util::write_atomic(&format!("{}.json", out), rep.pretty().as_bytes())?;
    println!("{}", rep.to_string());
    Ok(())
}
