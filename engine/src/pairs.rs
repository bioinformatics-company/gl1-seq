//! Read-by-read accuracy of an inexact arm against full recomputation, without name-sorting either
//! BAM (a partitioned hash join on disk).
//!
//!   gl1seq compare-pairs --a FULL.bam --b ARM.bam --tmp DIR [--a-cache DIR] [--report FILE] [--threads N]
//!
//! Each primary record (neither secondary nor supplementary) becomes a 32-byte entry: a 64-bit hash
//! of the read name, a 64-bit hash of its placement (reference, position, strand, CIGAR), a 64-bit
//! hash of its mate fields (RNEXT, PNEXT, TLEN), its FLAG, the mate (FLAG 0x40/0x80), whether it is
//! unmapped, and MAPQ. Entries go to 256 bucket files by name hash; each bucket of both sides is then
//! sorted and the reads compared. A read's kind, the first that applies: mapped_unmapped (a mate
//! mapped in one file only); placement (a mate placed elsewhere: reference, position, strand or
//! CIGAR); flags (FLAG differs otherwise, such as the proper-pair or mate-strand bits, which the
//! caller reads); mate_fields (RNEXT, PNEXT or TLEN only); mapq_only; equal. A read with different
//! primary records (another number, or other mates) is `other`; a read in one file only is
//! `missing`. `proper_pair_differs` counts reads whose FLAG 0x2 differs in some mate, whatever their
//! kind. `--a-cache` keeps FULL's buckets for the next arm. References are compared by name, not by
//! their place in the header: CrossMap, for one, writes its @SQ lines in name order (chr1, chr10,
//! ...), so the same reference has another index there than in full recomputation's file.

use crate::bam::{self, Batch};
use crate::hash::mix64;
use crate::json::J;
use crate::util::{le_u64, Args, Clock, Error, Result};
use std::io::{BufWriter, Read, Write};

const NB: usize = 256;
const ESZ: usize = 32;
const FORMAT: &str = "gl1seq-compare-pairs/4";

#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
struct Ent {
    h: u64,
    seg: u8,
    unm: u8,
    mapq: u8,
    flag: u16,
    plc: u64,
    mate: u64,
}

fn hash_bytes(seed: u64, b: &[u8]) -> u64 {
    let mut h = seed ^ (b.len() as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15);
    let mut c = b.chunks_exact(8);
    for w in &mut c {
        h = mix64(h ^ u64::from_le_bytes(w.try_into().unwrap()));
    }
    let rem = c.remainder();
    let mut t = [0u8; 8];
    t[..rem.len()].copy_from_slice(rem);
    mix64(h ^ u64::from_le_bytes(t) ^ 0xA5A5_0000_0000_0000)
}

/// The identity of each reference of a file, in header order: a hash of its name, so that two files
/// whose @SQ lines are in different orders still compare by reference.
fn ref_keys(h: &bam::Header) -> Vec<u64> {
    h.refs.iter().map(|(name, _)| hash_bytes(0x7C3A_91E5_D2B4_F608, name.as_bytes())).collect()
}

/// A reference index of this file as its name's key (u64::MAX for none, -1).
fn ref_key(keys: &[u64], tid: i32) -> Result<u64> {
    if tid < 0 {
        return Ok(u64::MAX);
    }
    keys.get(tid as usize).copied().ok_or_else(|| Error::new(format!("a record names reference {} of a header with {}", tid, keys.len())))
}

fn entry(r: &[u8], keys: &[u64]) -> Result<Ent> {
    let flag = bam::flag(r);
    let lname = r[bam::O_LNAME] as usize;
    let nc = crate::util::le_u16(&r[bam::O_NCIG..]) as usize;
    let c0 = bam::O_NAME + lname;
    let mut p = [0u8; 13];
    p[..8].copy_from_slice(&ref_key(keys, bam::ref_id(r))?.to_le_bytes());
    p[8..12].copy_from_slice(&bam::pos(r).to_le_bytes());
    p[12] = ((flag & 0x10) != 0) as u8;
    let plc = hash_bytes(hash_bytes(0x1234_5678_9ABC_DEF1, &p), &r[c0..c0 + 4 * nc]);
    let mut q = [0u8; 16];
    q[..8].copy_from_slice(&ref_key(keys, bam::mref(r))?.to_le_bytes());
    q[8..12].copy_from_slice(&bam::mpos(r).to_le_bytes());
    q[12..16].copy_from_slice(&bam::tlen(r).to_le_bytes());
    Ok(Ent {
        h: hash_bytes(0x0F1E_2D3C_4B5A_6978, bam::name(r)),
        seg: ((flag >> 6) & 3) as u8,
        unm: ((flag & 4) != 0) as u8,
        mapq: r[bam::O_MAPQ],
        flag,
        plc,
        mate: hash_bytes(0x5555_AAAA_3333_CCCC, &q),
    })
}

fn encode(e: &Ent, out: &mut [u8]) {
    out[..8].copy_from_slice(&e.h.to_le_bytes());
    out[8..16].copy_from_slice(&e.plc.to_le_bytes());
    out[16..24].copy_from_slice(&e.mate.to_le_bytes());
    out[24..26].copy_from_slice(&e.flag.to_le_bytes());
    out[26] = e.seg;
    out[27] = e.unm;
    out[28] = e.mapq;
    out[29..32].copy_from_slice(&[0, 0, 0]);
}

fn decode(b: &[u8]) -> Ent {
    Ent {
        h: le_u64(&b[..8]),
        plc: le_u64(&b[8..16]),
        mate: le_u64(&b[16..24]),
        flag: crate::util::le_u16(&b[24..26]),
        seg: b[26],
        unm: b[27],
        mapq: b[28],
    }
}

/// Write the entries of a BAM's primary records into DIR/bNNN.bin; returns (records, primary).
fn build(path: &str, dir: &str, threads: usize) -> Result<(u64, u64)> {
    std::fs::create_dir_all(dir)?;
    let mut r = bam::Reader::open(path, threads.max(1))?;
    let keys = ref_keys(&r.header);
    let mut files: Vec<BufWriter<std::fs::File>> = (0..NB)
        .map(|i| crate::util::create(&format!("{}/b{:03}.bin", dir, i)))
        .collect::<Result<_>>()?;
    let mut b = Batch::default();
    let (mut n, mut np) = (0u64, 0u64);
    let mut buf = [0u8; ESZ];
    loop {
        r.next_batch(4 << 20, &mut b)?;
        if b.is_empty() {
            break;
        }
        for j in 0..b.len() {
            let rec = b.rec(j);
            n += 1;
            if bam::flag(rec) & 0x900 != 0 {
                continue;
            }
            np += 1;
            let e = entry(rec, &keys)?;
            encode(&e, &mut buf);
            files[(e.h >> 56) as usize].write_all(&buf)?;
        }
    }
    for f in files.iter_mut() {
        f.flush()?;
    }
    Ok((n, np))
}

fn load(path: &str) -> Result<Vec<Ent>> {
    let mut v = Vec::new();
    let mut f = std::fs::File::open(path).map_err(|e| Error::new(format!("cannot open {}: {}", path, e)))?;
    let mut b = Vec::new();
    f.read_to_end(&mut b)?;
    ensure!(b.len() % ESZ == 0, "{} is truncated", path);
    v.reserve(b.len() / ESZ);
    for c in b.chunks_exact(ESZ) {
        v.push(decode(c));
    }
    v.sort_unstable();
    Ok(v)
}

// kinds of a read (indices into the counts)
const K_EQUAL: usize = 0;
const K_MAPQ: usize = 1;
const K_PLACEMENT: usize = 2;
const K_MAPPED: usize = 3;
const K_FLAGS: usize = 4;
const K_MATE: usize = 5;
const K_OTHER: usize = 6;
const K_MISSING: usize = 7;
const K_PROPER: usize = 8;
const K_READS: usize = 9;
const NK: usize = 10;
const NAMES: [&str; 8] = ["equal", "mapq_only", "placement", "mapped_unmapped", "flags", "mate_fields", "other", "missing"];

/// The kind of one read, from its sorted primary entries in each file, and whether FLAG 0x2 differs.
fn kind(p: &[Ent], q: &[Ent]) -> (usize, bool) {
    if p == q {
        return (K_EQUAL, false);
    }
    if p.len() != q.len() || p.iter().zip(q).any(|(x, y)| x.seg != y.seg) {
        return (K_OTHER, false);
    }
    let (mut mu, mut pl, mut fl, mut mt, mut mq, mut pp) = (false, false, false, false, false, false);
    for (x, y) in p.iter().zip(q) {
        pp |= (x.flag ^ y.flag) & 2 != 0;
        if x.unm != y.unm {
            mu = true;
        } else if x.plc != y.plc {
            pl = true;
        } else if x.flag != y.flag {
            fl = true;
        } else if x.mate != y.mate {
            mt = true;
        } else if x.mapq != y.mapq {
            mq = true;
        }
    }
    let k = if mu {
        K_MAPPED
    } else if pl {
        K_PLACEMENT
    } else if fl {
        K_FLAGS
    } else if mt {
        K_MATE
    } else if mq {
        K_MAPQ
    } else {
        K_EQUAL
    };
    (k, pp)
}

fn join_bucket(a: &[Ent], b: &[Ent]) -> [u64; NK] {
    let mut c = [0u64; NK];
    let (mut i, mut j) = (0, 0);
    while i < a.len() || j < b.len() {
        let ha = if i < a.len() { Some(a[i].h) } else { None };
        let hb = if j < b.len() { Some(b[j].h) } else { None };
        match (ha, hb) {
            (Some(x), Some(y)) if x == y => {
                let i0 = i;
                while i < a.len() && a[i].h == x {
                    i += 1;
                }
                let j0 = j;
                while j < b.len() && b[j].h == x {
                    j += 1;
                }
                let (k, pp) = kind(&a[i0..i], &b[j0..j]);
                c[k] += 1;
                c[K_PROPER] += pp as u64;
                c[K_READS] += 1;
            }
            (Some(x), Some(y)) if x < y => {
                while i < a.len() && a[i].h == x {
                    i += 1;
                }
                c[K_MISSING] += 1;
            }
            (Some(x), None) => {
                while i < a.len() && a[i].h == x {
                    i += 1;
                }
                c[K_MISSING] += 1;
            }
            (_, Some(y)) => {
                while j < b.len() && b[j].h == y {
                    j += 1;
                }
                c[K_MISSING] += 1;
            }
            (None, None) => break,
        }
    }
    c
}

pub fn main(a: &Args) -> Result<()> {
    let clock = Clock::start();
    let pa = a.req("a")?;
    let pb = a.req("b")?;
    let tmp = a.req("tmp")?;
    let cache = a.opt("a-cache");
    let report = a.opt("report");
    let threads = crate::util::threads(a)?;
    a.finish()?;
    let (dir_a, keep_a) = match &cache {
        Some(d) => (d.clone(), true),
        None => (format!("{}/a", tmp), false),
    };
    let dir_b = format!("{}/b", tmp);
    // FULL's buckets: from the cache when it was built from this very file
    let stamp = {
        let m = std::fs::metadata(&pa).map_err(|e| Error::new(format!("cannot stat {}: {}", pa, e)))?;
        format!("{}\t{}\t{}\t{:?}", FORMAT, pa, m.len(), m.modified().ok())
    };
    let done_a = format!("{}/done.txt", dir_a);
    let (mut na, mut npa) = (0u64, 0u64);
    let cached = keep_a && std::fs::read_to_string(&done_a).map(|s| s.lines().next() == Some(stamp.as_str())).unwrap_or(false);
    if cached {
        let s = std::fs::read_to_string(&done_a)?;
        let mut it = s.lines().nth(1).unwrap_or("0 0").split(' ');
        na = it.next().and_then(|x| x.parse().ok()).unwrap_or(0);
        npa = it.next().and_then(|x| x.parse().ok()).unwrap_or(0);
    }
    let t_half = (threads / 2).max(1);
    std::thread::scope(|s| -> Result<()> {
        let ha = if cached {
            None
        } else {
            let (pa, dir_a) = (pa.clone(), dir_a.clone());
            Some(s.spawn(move || build(&pa, &dir_a, t_half)))
        };
        let (nb, npb) = build(&pb, &dir_b, t_half)?;
        if let Some(h) = ha {
            let (x, y) = h.join().map_err(|_| Error::new("a reader thread failed"))??;
            na = x;
            npa = y;
            std::fs::write(&done_a, format!("{}\n{} {}\n", stamp, na, npa))?;
        }
        let _ = (nb, npb);
        Ok(())
    })?;
    // join, bucket by bucket, on all threads
    let next = std::sync::atomic::AtomicUsize::new(0);
    let total = std::sync::Mutex::new([0u64; NK]);
    let err: std::sync::Mutex<Option<Error>> = std::sync::Mutex::new(None);
    std::thread::scope(|s| {
        for _ in 0..threads.max(1) {
            s.spawn(|| loop {
                let i = next.fetch_add(1, std::sync::atomic::Ordering::SeqCst);
                if i >= NB {
                    return;
                }
                let r = (|| -> Result<[u64; NK]> {
                    let x = load(&format!("{}/b{:03}.bin", dir_a, i))?;
                    let y = load(&format!("{}/b{:03}.bin", dir_b, i))?;
                    Ok(join_bucket(&x, &y))
                })();
                match r {
                    Ok(c) => {
                        let mut t = total.lock().unwrap();
                        for k in 0..NK {
                            t[k] += c[k];
                        }
                    }
                    Err(e) => {
                        *err.lock().unwrap() = Some(e);
                        return;
                    }
                }
            });
        }
    });
    if let Some(e) = err.into_inner().unwrap() {
        return Err(e);
    }
    let _ = std::fs::remove_dir_all(&dir_b);
    if !keep_a {
        let _ = std::fs::remove_dir_all(&dir_a);
    }
    let _ = std::fs::remove_dir(&tmp); // only when empty
    let t = total.into_inner().unwrap();
    let mut kinds = J::obj();
    for (k, n) in NAMES.iter().enumerate() {
        kinds.set(n, t[k]);
    }
    // every read in either file: those in both (compared) and those in one only (missing)
    let reads = t[K_READS] + t[K_MISSING];
    let differing = reads - t[K_EQUAL];
    let mut rep = J::obj();
    rep.set("format", FORMAT)
        .set("a", pa.as_str())
        .set("b", pb.as_str())
        .set("records_a", na)
        .set("primary_a", npa)
        .set("reads", reads)
        .set("reads_in_both", t[K_READS])
        .set("kinds", kinds)
        .set("fraction_differing", differing as f64 / reads.max(1) as f64)
        .set("fraction_placement_or_mapping", (t[K_PLACEMENT] + t[K_MAPPED]) as f64 / reads.max(1) as f64)
        .set("proper_pair_differs", t[K_PROPER])
        .set("fraction_proper_pair_differs", t[K_PROPER] as f64 / reads.max(1) as f64)
        .set("cached_a", cached)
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

    fn e(seg: u8, unm: u8, mapq: u8, flag: u16, plc: u64, mate: u64) -> Ent {
        Ent { h: 7, seg, unm, mapq, flag, plc, mate }
    }

    #[test]
    fn kinds_in_order_of_precedence() {
        let a = [e(1, 0, 60, 99, 10, 20), e(2, 0, 60, 147, 11, 21)];
        assert_eq!(kind(&a, &a), (K_EQUAL, false));
        // MAPQ only
        let mut b = a;
        b[1].mapq = 0;
        assert_eq!(kind(&a, &b), (K_MAPQ, false));
        // TLEN only beats MAPQ only
        b[0].mate = 99;
        assert_eq!(kind(&a, &b), (K_MATE, false));
        // the proper-pair bit: FLAG, and counted
        b[0].flag = 97;
        assert_eq!(kind(&a, &b), (K_FLAGS, true));
        // placement beats FLAG
        b[1].plc = 12;
        assert_eq!(kind(&a, &b), (K_PLACEMENT, true));
        // a mate unmapped in one file beats placement
        b[1].unm = 1;
        assert_eq!(kind(&a, &b), (K_MAPPED, true));
        // other primary records
        assert_eq!(kind(&a, &a[..1]), (K_OTHER, false));
    }

    #[test]
    fn join_counts_reads_in_one_file() {
        let mut a = vec![e(1, 0, 60, 99, 1, 1), e(2, 0, 60, 147, 2, 2)];
        let mut b = a.clone();
        let mut x = e(1, 0, 60, 99, 3, 3);
        x.h = 9;
        a.push(x);
        let mut y = e(1, 0, 60, 99, 3, 3);
        y.h = 3;
        b.insert(0, y);
        a.sort_unstable();
        b.sort_unstable();
        let c = join_bucket(&a, &b);
        assert_eq!(c[K_EQUAL], 1);
        assert_eq!(c[K_MISSING], 2);
        assert_eq!(c[K_READS], 1);
    }

    /// A minimal BAM record (with its block size), mapped to `tid` at `pos`, mate on `mtid`.
    fn rec(tid: i32, pos: i32, mtid: i32, name: &[u8]) -> Vec<u8> {
        let mut r = vec![0u8; bam::O_NAME];
        r[bam::O_REF..bam::O_REF + 4].copy_from_slice(&tid.to_le_bytes());
        r[bam::O_POS..bam::O_POS + 4].copy_from_slice(&pos.to_le_bytes());
        r[bam::O_LNAME] = (name.len() + 1) as u8;
        r[bam::O_MAPQ] = 60;
        r[bam::O_NCIG..bam::O_NCIG + 2].copy_from_slice(&1u16.to_le_bytes());
        r[bam::O_FLAG..bam::O_FLAG + 2].copy_from_slice(&99u16.to_le_bytes());
        r[bam::O_MREF..bam::O_MREF + 4].copy_from_slice(&mtid.to_le_bytes());
        r[bam::O_MPOS..bam::O_MPOS + 4].copy_from_slice(&(pos + 200).to_le_bytes());
        r[bam::O_TLEN..bam::O_TLEN + 4].copy_from_slice(&350i32.to_le_bytes());
        r.extend_from_slice(name);
        r.push(0);
        r.extend_from_slice(&(150u32 << 4).to_le_bytes());          // 150M
        r
    }

    #[test]
    fn references_compare_by_name() {
        // full recomputation's header in FASTA order, CrossMap's in name order: the same read on chr2
        // has index 1 in one and 2 in the other, and is still the same placement
        let names = |v: &[&str]| bam::Header { text: Vec::new(), refs: v.iter().map(|n| (n.to_string(), 1000u32)).collect() };
        let fasta = ref_keys(&names(&["chr1", "chr2", "chr10"]));
        let sorted = ref_keys(&names(&["chr1", "chr10", "chr2"]));
        let a = entry(&rec(1, 500, 1, b"r1"), &fasta).unwrap();
        let b = entry(&rec(2, 500, 2, b"r1"), &sorted).unwrap();
        assert!(a == b);
        let c = entry(&rec(1, 500, 1, b"r1"), &sorted).unwrap();      // chr10 there: placed elsewhere
        assert!(a.plc != c.plc && a.mate != c.mate);
        assert!(entry(&rec(5, 500, 1, b"r1"), &fasta).is_err());       // an index the header lacks
        let u = entry(&rec(-1, -1, -1, b"r1"), &fasta).unwrap();       // unplaced: one key whatever the order
        assert!(u == entry(&rec(-1, -1, -1, b"r1"), &sorted).unwrap());
    }

    #[test]
    fn entries_round_trip() {
        let x = Ent { h: 0x0102_0304_0506_0708, seg: 2, unm: 1, mapq: 37, flag: 0x0a93, plc: u64::MAX - 5, mate: 42 };
        let mut b = [0u8; ESZ];
        encode(&x, &mut b);
        assert!(decode(&b) == x);
    }
}
