//! Reading gzip, BGZF and plain files as one decompressed byte stream, in order.
//!
//! BGZF files (samtools' FASTQ and BAM output: gzip members of at most 64 KiB, each marked with a
//! `BC` extra field) are decompressed in parallel: a reader thread cuts the file into members and
//! groups them into numbered jobs, worker threads inflate them and check each member's CRC-32 and
//! length, and the consumer receives the jobs back in their order. Any other gzip file is
//! decompressed by `gzip -dc` (one stream, sequential); a file that is not gzip is read as it is.
//! The output is the same bytes whatever the thread count.

use crate::hash::{crc32, Sha256};
use crate::inflate::inflate;
use crate::util::{read_full, Error, Result};
use std::collections::BTreeMap;
use std::fs::File;
use std::io::{self, Read, Write};
use std::process::{Child, Command, Stdio};
use std::sync::mpsc::{sync_channel, Receiver, SyncSender};
use std::sync::{Arc, Mutex};
use std::thread::JoinHandle;

const JOB_BYTES: usize = 4 << 20;

/// Parse a gzip member header at the start of `b`; returns (header length, BGZF block size if the
/// member carries a `BC` field). None when `b` is too short to tell.
pub fn gzip_header(b: &[u8]) -> Result<Option<(usize, Option<usize>)>> {
    if b.len() < 10 {
        return Ok(None);
    }
    if b[0] != 31 || b[1] != 139 || b[2] != 8 {
        return Err(Error::new("not a gzip member"));
    }
    let flg = b[3];
    let mut p = 10;
    let mut bsize = None;
    if flg & 4 != 0 {
        if b.len() < p + 2 {
            return Ok(None);
        }
        let xlen = u16::from_le_bytes([b[p], b[p + 1]]) as usize;
        p += 2;
        if b.len() < p + xlen {
            return Ok(None);
        }
        let mut q = p;
        while q + 4 <= p + xlen {
            let (si1, si2) = (b[q], b[q + 1]);
            let slen = u16::from_le_bytes([b[q + 2], b[q + 3]]) as usize;
            if si1 == 66 && si2 == 67 && slen == 2 && q + 6 <= p + xlen {
                bsize = Some(u16::from_le_bytes([b[q + 4], b[q + 5]]) as usize + 1);
            }
            q += 4 + slen;
        }
        p += xlen;
    }
    for bit in [8u8, 16u8] {
        if flg & bit != 0 {
            match b[p..].iter().position(|&c| c == 0) {
                Some(z) => p += z + 1,
                None => return Ok(None),
            }
        }
    }
    if flg & 2 != 0 {
        p += 2;
    }
    if b.len() < p {
        return Ok(None);
    }
    Ok(Some((p, bsize)))
}

/// Inflate one complete BGZF block (header, deflate data, CRC-32, ISIZE) into `out`.
pub fn inflate_block(block: &[u8], out: &mut Vec<u8>) -> Result<()> {
    let (h, _) = gzip_header(block)?.ok_or_else(|| Error::new("truncated BGZF block header"))?;
    if block.len() < h + 8 {
        return Err(Error::new("truncated BGZF block"));
    }
    let n = block.len();
    let crc = u32::from_le_bytes(block[n - 8..n - 4].try_into().unwrap());
    let isize = u32::from_le_bytes(block[n - 4..].try_into().unwrap()) as usize;
    let start = out.len();
    out.reserve(isize);
    inflate(&block[h..n - 8], out, isize)?;
    if out.len() - start != isize {
        return Err(Error::new("BGZF block length check failed"));
    }
    if crc32(0, &out[start..]) != crc {
        return Err(Error::new("BGZF block CRC-32 check failed"));
    }
    Ok(())
}

type Job = Result<(Vec<u8>, Vec<u8>)>; // decompressed bytes, the members' trailers (CRC-32, ISIZE)

enum Kind {
    Par { rx: Receiver<(u64, Job)>, pending: BTreeMap<u64, Job>, next: u64, handles: Vec<JoinHandle<()>> },
    Proc { child: Child },
    Plain { f: Box<dyn Read + Send> },
}

/// A decompressed stream. When opened with hashing, the stream records a digest of the file once it
/// has been read to the end (`sha256()`): for BGZF, the SHA-256 of every member's trailer (CRC-32 and
/// ISIZE of its decompressed bytes) in file order — free, since every member's CRC is checked
/// anyway, and a function of the decompressed content (`digest_method` "bgzf-trailers-sha256");
/// for a plain file, the SHA-256 of its bytes, computed by a helper thread ("sha256"); none for gzip
/// files decompressed by gzip -dc.
pub struct Stream {
    kind: Kind,
    cur: Vec<u8>,
    off: usize,
    pub digest: Arc<Mutex<Option<String>>>,
    pub raw_bytes: Arc<Mutex<u64>>,
    pub label: String,
    pub digest_method: &'static str,
    done: bool,
    hasher: Option<JoinHandle<()>>,
    trailers: Option<Sha256>,
}

/// The hashing thread: raw chunks in order, then an empty chunk at the true end of the file (only
/// then are the digest and the byte count set).
fn spawn_hasher(digest: Arc<Mutex<Option<String>>>, raw_bytes: Arc<Mutex<u64>>) -> (SyncSender<Vec<u8>>, JoinHandle<()>) {
    let (tx, rx) = sync_channel::<Vec<u8>>(16);
    let h = std::thread::spawn(move || {
        let mut sha = Sha256::new();
        let mut n = 0u64;
        for c in rx {
            if c.is_empty() {
                *digest.lock().unwrap() = Some(sha.hex());
                *raw_bytes.lock().unwrap() = n;
                return;
            }
            sha.update(&c);
            n += c.len() as u64;
        }
    });
    (tx, h)
}

impl Stream {
    /// Open `path` ("-" for standard input) with up to `threads` inflating threads, hashing it.
    pub fn open(path: &str, threads: usize) -> Result<Stream> {
        Self::open_opts(path, threads, true)
    }

    /// The SHA-256 of the raw file (None unless hashed and read to the end; a stream left part-read
    /// is not waited for).
    pub fn sha256(&mut self) -> Option<String> {
        if !self.done {
            return None;
        }
        if let Some(h) = self.hasher.take() {
            let _ = h.join();
        }
        self.digest.lock().unwrap().clone()
    }

    /// Open `path`; `hash` asks for the SHA-256 of its raw bytes.
    pub fn open_opts(path: &str, threads: usize, hash: bool) -> Result<Stream> {
        let digest = Arc::new(Mutex::new(None));
        let raw_bytes = Arc::new(Mutex::new(0u64));
        let mut f: Box<dyn Read + Send> = if path == "-" {
            Box::new(io::stdin())
        } else {
            Box::new(File::open(path).map_err(|e| Error::new(format!("cannot open {}: {}", path, e)))?)
        };
        let mut head = vec![0u8; 1 << 16];
        let n = read_full(&mut f, &mut head)?;
        head.truncate(n);
        let is_gz = n >= 3 && head[0] == 31 && head[1] == 139 && head[2] == 8;
        let bgzf = is_gz && matches!(gzip_header(&head), Ok(Some((_, Some(_)))));
        let label = path.to_string();
        if is_gz && !bgzf {
            if path == "-" {
                return Err(Error::new("standard input is gzip but not BGZF: decompress it first"));
            }
            let child = Command::new("gzip")
                .arg("-dc")
                .arg(path)
                .stdout(Stdio::piped())
                .spawn()
                .map_err(|e| Error::new(format!("cannot run gzip -dc {}: {}", path, e)))?;
            return Ok(Stream { kind: Kind::Proc { child }, cur: Vec::new(), off: 0, digest, raw_bytes, label, digest_method: "none", done: false, hasher: None, trailers: None });
        }
        if !bgzf {
            let (htx, hasher) = if hash {
                let (t, h) = spawn_hasher(digest.clone(), raw_bytes.clone());
                (Some(t), Some(h))
            } else {
                (None, None)
            };
            let reader = HashingReader { inner: f, head: head.clone(), hoff: 0, tx: htx };
            return Ok(Stream { kind: Kind::Plain { f: Box::new(reader) }, cur: Vec::new(), off: 0, digest, raw_bytes, label,
                               digest_method: if hash { "sha256" } else { "none" }, done: false, hasher, trailers: None });
        }
        let threads = threads.max(1);
        let (job_tx, job_rx) = sync_channel::<(u64, Result<(Vec<u8>, Vec<usize>)>)>(threads * 2 + 2);
        let (res_tx, res_rx) = sync_channel::<(u64, Job)>(threads * 2 + 4);
        let job_rx = Arc::new(Mutex::new(job_rx));
        let mut handles = Vec::new();
        {
            let lab = label.clone();
            let r2 = raw_bytes.clone();
            handles.push(std::thread::spawn(move || split_jobs(f, head, job_tx, r2, lab)));
        }
        for _ in 0..threads {
            let jr = job_rx.clone();
            let tx = res_tx.clone();
            handles.push(std::thread::spawn(move || loop {
                let job = { jr.lock().unwrap().recv() };
                let (seq, j) = match job {
                    Ok(x) => x,
                    Err(_) => return,
                };
                let r = j.and_then(|(raw, offs)| {
                    let mut out = Vec::with_capacity(raw.len() * 4);
                    let mut tr = Vec::with_capacity(8 * offs.len());
                    for w in offs.windows(2) {
                        let b = &raw[w[0]..w[1]];
                        inflate_block(b, &mut out)?;
                        tr.extend_from_slice(&b[b.len() - 8..]);
                    }
                    Ok((out, tr))
                });
                if tx.send((seq, r)).is_err() {
                    return;
                }
            }));
        }
        drop(res_tx);
        Ok(Stream {
            kind: Kind::Par { rx: res_rx, pending: BTreeMap::new(), next: 0, handles },
            cur: Vec::new(),
            off: 0,
            digest,
            raw_bytes,
            label,
            digest_method: if hash { "bgzf-trailers-sha256" } else { "none" },
            done: false,
            hasher: None,
            trailers: if hash { Some(Sha256::new()) } else { None },
        })
    }

    /// The next chunk of decompressed bytes (in order), or None at the end.
    pub fn next_chunk(&mut self) -> Result<Option<Vec<u8>>> {
        if self.off < self.cur.len() {
            let v = std::mem::take(&mut self.cur)[self.off..].to_vec();
            self.off = 0;
            return Ok(Some(v));
        }
        if self.done {
            return Ok(None);
        }
        match &mut self.kind {
            Kind::Par { rx, pending, next, .. } => loop {
                if let Some(r) = pending.remove(next) {
                    *next += 1;
                    let (v, tr) = r.map_err(|e| Error::new(format!("{}: {}", self.label, e.msg)))?;
                    if let Some(h) = self.trailers.as_mut() {
                        h.update(&tr);
                    }
                    if v.is_empty() {
                        continue;
                    }
                    return Ok(Some(v));
                }
                match rx.recv() {
                    Ok((seq, r)) => {
                        pending.insert(seq, r);
                    }
                    Err(_) => {
                        if pending.is_empty() {
                            self.done = true;
                            if let Some(h) = self.trailers.take() {
                                *self.digest.lock().unwrap() = Some(h.hex());
                            }
                            return Ok(None);
                        }
                        return Err(Error::new(format!("{}: a decompression job was lost", self.label)));
                    }
                }
            },
            Kind::Proc { child } => {
                let out = child.stdout.as_mut().unwrap();
                let mut v = vec![0u8; JOB_BYTES];
                let n = read_full(out, &mut v)?;
                if n == 0 {
                    let st = child.wait()?;
                    if !st.success() {
                        return Err(Error::new(format!("gzip -dc {} failed ({})", self.label, st)));
                    }
                    self.done = true;
                    return Ok(None);
                }
                v.truncate(n);
                Ok(Some(v))
            }
            Kind::Plain { f } => {
                let mut v = vec![0u8; JOB_BYTES];
                let n = read_full(f, &mut v)?;
                if n == 0 {
                    self.done = true;
                    return Ok(None);
                }
                v.truncate(n);
                Ok(Some(v))
            }
        }
    }

    /// Wait for the helper threads (after the stream is read to the end).
    pub fn finish(mut self) -> Result<()> {
        if let Kind::Par { handles, .. } = &mut self.kind {
            for h in handles.drain(..) {
                let _ = h.join();
            }
        }
        Ok(())
    }
}

impl Read for Stream {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        if self.off >= self.cur.len() {
            match self.next_chunk() {
                Ok(Some(v)) => {
                    self.cur = v;
                    self.off = 0;
                }
                Ok(None) => return Ok(0),
                Err(e) => return Err(io::Error::new(io::ErrorKind::InvalidData, e.msg)),
            }
        }
        let n = buf.len().min(self.cur.len() - self.off);
        buf[..n].copy_from_slice(&self.cur[self.off..self.off + n]);
        self.off += n;
        Ok(n)
    }
}

struct HashingReader {
    inner: Box<dyn Read + Send>,
    head: Vec<u8>,
    hoff: usize,
    tx: Option<SyncSender<Vec<u8>>>,
}

impl Read for HashingReader {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        let n = if self.hoff < self.head.len() {
            let n = buf.len().min(self.head.len() - self.hoff);
            buf[..n].copy_from_slice(&self.head[self.hoff..self.hoff + n]);
            self.hoff += n;
            n
        } else {
            self.inner.read(buf)?
        };
        if let Some(t) = &self.tx {
            // an empty chunk marks the end; a closed hasher only means the digest is not wanted
            let _ = t.send(buf[..n].to_vec());
            if n == 0 {
                self.tx = None;
            }
        }
        Ok(n)
    }
}

fn split_jobs(
    mut f: Box<dyn Read + Send>,
    head: Vec<u8>,
    tx: SyncSender<(u64, Result<(Vec<u8>, Vec<usize>)>)>,
    raw_bytes: Arc<Mutex<u64>>,
    label: String,
) {
    let mut total = head.len() as u64;
    let mut buf = head;
    let mut seq = 0u64;
    let mut eof = false;
    loop {
        // cut complete members out of buf
        let mut offs = vec![0usize];
        let mut p = 0usize;
        let mut err = None;
        loop {
            match gzip_header(&buf[p..]) {
                Ok(Some((_, Some(bs)))) => {
                    if p + bs > buf.len() {
                        break;
                    }
                    p += bs;
                    offs.push(p);
                    if p >= JOB_BYTES {
                        break;
                    }
                }
                Ok(Some((_, None))) => {
                    err = Some(Error::new(format!("{}: a gzip member without a BGZF size field", label)));
                    break;
                }
                Ok(None) => break,
                Err(e) => {
                    if p < buf.len() {
                        err = Some(Error::new(format!("{}: {}", label, e.msg)));
                    }
                    break;
                }
            }
        }
        if let Some(e) = err {
            let _ = tx.send((seq, Err(e)));
            return;
        }
        if p > 0 {
            let rest = buf.split_off(p);
            let job = std::mem::replace(&mut buf, rest);
            if tx.send((seq, Ok((job, offs)))).is_err() {
                return;
            }
            seq += 1;
            continue;
        }
        if eof {
            if !buf.is_empty() {
                let _ = tx.send((seq, Err(Error::new(format!("{}: truncated BGZF file", label)))));
                return;
            }
            *raw_bytes.lock().unwrap() = total;
            return;
        }
        let old = buf.len();
        buf.resize(old + JOB_BYTES, 0);
        match read_full(&mut f, &mut buf[old..]) {
            Ok(n) => {
                buf.truncate(old + n);
                total += n as u64;
                if n == 0 {
                    eof = true;
                }
            }
            Err(e) => {
                let _ = tx.send((seq, Err(Error::new(format!("{}: read error: {}", label, e)))));
                return;
            }
        }
    }
}

/// A writer of uncompressed BGZF (deflate stored blocks): what `samtools view -u` writes. Readers
/// that check CRC-32 accept it; samtools recompresses it.
pub struct StoredWriter<W: Write> {
    w: W,
    buf: Vec<u8>,
}

const STORED_MAX: usize = 0xff00;

impl<W: Write> StoredWriter<W> {
    pub fn new(w: W) -> StoredWriter<W> {
        StoredWriter { w, buf: Vec::with_capacity(STORED_MAX) }
    }

    fn block(&mut self, data: &[u8]) -> io::Result<()> {
        let n = data.len();
        let bsize = 18 + 5 + n + 8 - 1;
        let mut hdr = [0u8; 23];
        hdr[..18].copy_from_slice(&[31, 139, 8, 4, 0, 0, 0, 0, 0, 255, 6, 0, 66, 67, 2, 0, (bsize & 0xff) as u8, (bsize >> 8) as u8]);
        hdr[18] = 1;
        hdr[19] = (n & 0xff) as u8;
        hdr[20] = (n >> 8) as u8;
        hdr[21] = !hdr[19];
        hdr[22] = !hdr[20];
        self.w.write_all(&hdr)?;
        self.w.write_all(data)?;
        let mut tail = [0u8; 8];
        tail[..4].copy_from_slice(&crc32(0, data).to_le_bytes());
        tail[4..].copy_from_slice(&(n as u32).to_le_bytes());
        self.w.write_all(&tail)
    }

    pub fn write(&mut self, mut data: &[u8]) -> io::Result<()> {
        while !data.is_empty() {
            let take = (STORED_MAX - self.buf.len()).min(data.len());
            self.buf.extend_from_slice(&data[..take]);
            data = &data[take..];
            if self.buf.len() == STORED_MAX {
                let b = std::mem::take(&mut self.buf);
                self.block(&b)?;
                self.buf = b;
                self.buf.clear();
            }
        }
        Ok(())
    }

    /// Write what is buffered as a block (a block boundary, as BAM writers place one after the header).
    pub fn flush_block(&mut self) -> io::Result<()> {
        if !self.buf.is_empty() {
            let b = std::mem::take(&mut self.buf);
            self.block(&b)?;
            self.buf = b;
            self.buf.clear();
        }
        Ok(())
    }

    /// Flush, write the BGZF end-of-file marker and return the inner writer.
    pub fn finish(mut self) -> io::Result<W> {
        self.flush_block()?;
        self.w.write_all(&[
            31, 139, 8, 4, 0, 0, 0, 0, 0, 255, 6, 0, 66, 67, 2, 0, 27, 0, 3, 0, 0, 0, 0, 0, 0, 0, 0, 0,
        ])?;
        self.w.flush()?;
        Ok(self.w)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The BGZF members of a file, raw (header to ISIZE).
    pub(crate) fn members(data: &[u8]) -> Vec<&[u8]> {
        let mut out = Vec::new();
        let mut i = 0usize;
        while i + 18 <= data.len() {
            let bsize = u16::from_le_bytes([data[i + 16], data[i + 17]]) as usize + 1;
            out.push(&data[i..i + bsize]);
            i += bsize;
        }
        out
    }

    /// Throughput of inflate and of CRC-32 on every member of $GSQ_BENCH_BGZF (a BAM or any BGZF
    /// file): cargo test --release bench_inflate -- --ignored --nocapture
    #[test]
    #[ignore]
    fn bench_inflate() {
        let p = std::env::var("GSQ_BENCH_BGZF").expect("GSQ_BENCH_BGZF");
        let data = std::fs::read(&p).unwrap();
        let ms = members(&data);
        let mut out = Vec::with_capacity(1 << 17);
        let t0 = std::time::Instant::now();
        let mut total = 0usize;
        for b in &ms {
            out.clear();
            let (h, _) = gzip_header(b).unwrap().unwrap();
            crate::inflate::inflate(&b[h..b.len() - 8], &mut out, 1 << 16).unwrap();
            total += out.len();
        }
        let ti = t0.elapsed().as_secs_f64();
        let t1 = std::time::Instant::now();
        let mut c = 0u32;
        for b in &ms {
            out.clear();
            let (h, _) = gzip_header(b).unwrap().unwrap();
            crate::inflate::inflate(&b[h..b.len() - 8], &mut out, 1 << 16).unwrap();
            c ^= crc32(0, &out);
        }
        let tc = t1.elapsed().as_secs_f64() - ti;
        let t2 = std::time::Instant::now();
        for b in &ms {
            out.clear();
            let (h, _) = gzip_header(b).unwrap().unwrap();
            crate::inflate::inflate_ref(&b[h..b.len() - 8], &mut out, 1 << 16).unwrap();
        }
        let tr = t2.elapsed().as_secs_f64();
        eprintln!("{} members, {:.1} MB: inflate {:.0} MB/s (5.6 decoder {:.0} MB/s); crc32 {:.0} MB/s (check {:x})",
                  ms.len(), total as f64 / 1e6, total as f64 / 1e6 / ti, total as f64 / 1e6 / tr,
                  total as f64 / 1e6 / tc.max(1e-9), c);
    }

    #[test]
    fn stored_roundtrip() {
        let data: Vec<u8> = (0..200_000u32).map(|i| (i * 7 % 251) as u8).collect();
        let mut w = StoredWriter::new(Vec::new());
        w.write(&data[..1000]).unwrap();
        w.flush_block().unwrap();
        w.write(&data[1000..]).unwrap();
        let bytes = w.finish().unwrap();
        let dir = std::env::temp_dir().join(format!("gl1seq_bgzf_{}", std::process::id()));
        std::fs::write(&dir, &bytes).unwrap();
        for t in [1usize, 3] {
            let mut s = Stream::open(dir.to_str().unwrap(), t).unwrap();
            let mut out = Vec::new();
            s.read_to_end(&mut out).unwrap();
            assert_eq!(out, data);
        }
        std::fs::remove_file(&dir).unwrap();
    }
}
