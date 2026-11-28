//! Reading minimap2 indexes (`.mmi`, format "MMI\2", index.c `mm_idx_dump`): the header, the
//! sequence names and lengths, and every stored minimizer hash with its occurrence positions.
//!
//! Layout: magic, u32 w, k, b, n_seq, flag; per sequence u8 name length, name, u32 length; per
//! bucket i < 2^b: u32 n, n u64 positions of multi-occurrence keys, u32 size, size pairs (key,
//! value) of u64. key = (hash >> b) << 1 | single; a single key's value is its position, otherwise
//! value = offset << 32 | count into the bucket's positions. hash = (key >> 1) << b | i. A position
//! is rid << 32 | last-base << 1 | strand. The packed sequence follows unless MM_I_NO_SEQ.

use crate::hash::Sha256;
use crate::util::{le_u32, le_u64, read_exact_or, Error, Result};
use std::fs::File;
use std::io::{BufReader, Read};

pub const MM_I_HPC: u32 = 0x1;

#[derive(Clone, Debug)]
pub struct Header {
    pub w: u32,
    pub k: u32,
    pub b: u32,
    pub n_seq: u32,
    pub flag: u32,
    pub names: Vec<String>,
    pub lens: Vec<u32>,
}

struct HashingRead<R: Read> {
    r: R,
    h: Sha256,
    n: u64,
}

impl<R: Read> Read for HashingRead<R> {
    fn read(&mut self, buf: &mut [u8]) -> std::io::Result<usize> {
        let n = self.r.read(buf)?;
        self.h.update(&buf[..n]);
        self.n += n as u64;
        Ok(n)
    }
}

pub struct Reader {
    r: HashingRead<BufReader<File>>,
    pub header: Header,
    path: String,
}

impl Reader {
    pub fn open(path: &str) -> Result<Reader> {
        let f = File::open(path).map_err(|e| Error::new(format!("cannot open {}: {}", path, e)))?;
        let mut r = HashingRead { r: BufReader::with_capacity(8 << 20, f), h: Sha256::new(), n: 0 };
        let mut b = [0u8; 24];
        read_exact_or(&mut r, &mut b, path)?;
        ensure!(&b[..4] == b"MMI\x02", "{} is not a minimap2 index (MMI\\2)", path);
        let (w, k, bb, n_seq, flag) = (le_u32(&b[4..]), le_u32(&b[8..]), le_u32(&b[12..]), le_u32(&b[16..]), le_u32(&b[20..]));
        ensure!(bb <= 30 && k <= 28 && w < 256, "{}: implausible index parameters", path);
        let mut names = Vec::with_capacity(n_seq as usize);
        let mut lens = Vec::with_capacity(n_seq as usize);
        for _ in 0..n_seq {
            let mut l = [0u8; 1];
            read_exact_or(&mut r, &mut l, path)?;
            let mut nm = vec![0u8; l[0] as usize];
            read_exact_or(&mut r, &mut nm, path)?;
            let mut ln = [0u8; 4];
            read_exact_or(&mut r, &mut ln, path)?;
            names.push(String::from_utf8_lossy(&nm).into_owned());
            lens.push(le_u32(&ln));
        }
        Ok(Reader { r, header: Header { w, k, b: bb, n_seq, flag, names, lens }, path: path.to_string() })
    }

    /// Call `f(hash, positions)` for every stored key, bucket by bucket. Returns the number of keys
    /// and of positions.
    pub fn for_each<F: FnMut(u64, &[u64])>(&mut self, mut f: F) -> Result<(u64, u64)> {
        let b = self.header.b;
        let (mut nkeys, mut npos) = (0u64, 0u64);
        let mut p: Vec<u64> = Vec::new();
        let mut raw: Vec<u8> = Vec::new();
        let mut one = [0u64; 1];
        for bucket in 0..(1u64 << b) {
            let mut x = [0u8; 4];
            read_exact_or(&mut self.r, &mut x, &self.path)?;
            let n = le_u32(&x) as usize;
            raw.resize(n * 8, 0);
            read_exact_or(&mut self.r, &mut raw, &self.path)?;
            p.clear();
            p.extend((0..n).map(|i| le_u64(&raw[8 * i..])));
            read_exact_or(&mut self.r, &mut x, &self.path)?;
            let size = le_u32(&x) as usize;
            raw.resize(size * 16, 0);
            read_exact_or(&mut self.r, &mut raw, &self.path)?;
            for i in 0..size {
                let key = le_u64(&raw[16 * i..]);
                let val = le_u64(&raw[16 * i + 8..]);
                let hash = ((key >> 1) << b) | bucket;
                nkeys += 1;
                if key & 1 == 1 {
                    one[0] = val;
                    npos += 1;
                    f(hash, &one);
                } else {
                    let (off, cnt) = ((val >> 32) as usize, (val & 0xffff_ffff) as usize);
                    ensure!(off + cnt <= p.len(), "{}: a key points outside its bucket", self.path);
                    npos += cnt as u64;
                    f(hash, &p[off..off + cnt]);
                }
            }
        }
        Ok((nkeys, npos))
    }

    /// Read the rest of the file (the packed sequence) and return the file's SHA-256 and size.
    pub fn finish(mut self) -> Result<(String, u64)> {
        let mut buf = vec![0u8; 8 << 20];
        loop {
            let n = self.r.read(&mut buf)?;
            if n == 0 {
                break;
            }
        }
        Ok((self.r.h.hex(), self.r.n))
    }
}

/// Position fields of an index entry.
#[inline(always)]
pub fn pos_rid(y: u64) -> u32 {
    (y >> 32) as u32
}
#[inline(always)]
pub fn pos_last_base(y: u64) -> u64 {
    (y >> 1) & 0x7fff_ffff
}
