//! Comparing two alignment files read by read, whatever their order (5.9).
//!
//!   gl1seq diff-reads --a A.bam --b B.bam --tmp DIR [--report FILE] [--list FILE] [--max-list N]
//!        [--threads N]
//!
//! `compare-bam` compares record i of one file with record i of the other: one extra record near the
//! start makes every later position differ, so it says *that* two files differ, not how much. Here
//! every record of both files (secondary, supplementary and unmapped ones included) becomes a 16-byte
//! entry, a 64-bit hash of its read name and a 64-bit hash of its bytes; entries go to 256 bucket
//! files by name hash, each bucket of both sides is sorted and joined, and a read differs when the
//! multisets of its records' hashes differ. A second pass writes the differing reads' records as SAM-like
//! text to --list (the first --max-list reads by name hash; every one is counted), so a difference can
//! be named, counted and looked at. References are compared by index: run it on files with equal @SQ
//! lines (compare-bam reports `sq_equal`).

use crate::bam::{self, Batch};
use crate::hash::mix64;
use crate::json::J;
use crate::util::{le_u16, le_u32, le_u64, Args, Clock, Error, Result};
use std::collections::HashMap;
use std::io::{BufWriter, Read, Write};

const NB: usize = 256;
const ESZ: usize = 16;
const FORMAT: &str = "gl1seq-diff-reads/1";

fn hash_bytes(seed: u64, b: &[u8]) -> u64 {
    let mut h = seed ^ (b.len() as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15);
    let mut c = b.chunks_exact(8);
    for w in &mut c {
        h = mix64(h ^ u64::from_le_bytes(w.try_into().unwrap()));
    }
    let rem = c.remainder();
    let mut t = [0u8; 8];
    t[..rem.len()].copy_from_slice(rem);
    mix64(h ^ u64::from_le_bytes(t) ^ 0x5A5A_0000_0000_0000)
}

#[inline]
fn name_hash(r: &[u8]) -> u64 {
    hash_bytes(0x2B7E_1516_28AE_D2A6, bam::name(r))
}

#[inline]
fn rec_hash(r: &[u8]) -> u64 {
    hash_bytes(0x3243_F6A8_885A_308D, r)
}

/// Write a file's (name hash, record hash) entries into DIR/bNNN.bin; returns its record count.
fn build(path: &str, dir: &str, threads: usize) -> Result<u64> {
    std::fs::create_dir_all(dir)?;
    let mut r = bam::Reader::open(path, threads.max(1))?;
    let mut files: Vec<BufWriter<std::fs::File>> = (0..NB)
        .map(|i| crate::util::create(&format!("{}/b{:03}.bin", dir, i)))
        .collect::<Result<_>>()?;
    let mut b = Batch::default();
    let mut n = 0u64;
    let mut buf = [0u8; ESZ];
    loop {
        r.next_batch(4 << 20, &mut b)?;
        if b.is_empty() {
            break;
        }
        for j in 0..b.len() {
            let rec = b.rec(j);
            n += 1;
            let h = name_hash(rec);
            buf[..8].copy_from_slice(&h.to_le_bytes());
            buf[8..].copy_from_slice(&rec_hash(rec).to_le_bytes());
            files[(h >> 56) as usize].write_all(&buf)?;
        }
    }
    for f in files.iter_mut() {
        f.flush()?;
    }
    Ok(n)
}

fn load(path: &str) -> Result<Vec<(u64, u64)>> {
    let mut f = std::fs::File::open(path).map_err(|e| Error::new(format!("cannot open {}: {}", path, e)))?;
    let mut raw = Vec::new();
    f.read_to_end(&mut raw)?;
    ensure!(raw.len() % ESZ == 0, "{} is not a whole number of entries", path);
    let mut v: Vec<(u64, u64)> = raw.chunks_exact(ESZ).map(|c| (le_u64(&c[..8]), le_u64(&c[8..]))).collect();
    v.sort_unstable();
    Ok(v)
}

/// One read that differs: its name hash, its records in each file, and those without an equal
/// record in the other file.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Diff {
    pub h: u64,
    pub na: u32,
    pub nb: u32,
    pub only_a: u32,
    pub only_b: u32,
}

/// Join one bucket of each side (both sorted by name hash, then record hash). Returns the reads
/// that differ and the number of distinct reads.
pub fn join(a: &[(u64, u64)], b: &[(u64, u64)]) -> (Vec<Diff>, u64) {
    let (mut i, mut j) = (0usize, 0usize);
    let mut out = Vec::new();
    let mut reads = 0u64;
    while i < a.len() || j < b.len() {
        let h = match (a.get(i), b.get(j)) {
            (Some(x), Some(y)) => x.0.min(y.0),
            (Some(x), None) => x.0,
            (None, Some(y)) => y.0,
            (None, None) => break,
        };
        let i1 = i + a[i..].iter().take_while(|x| x.0 == h).count();
        let j1 = j + b[j..].iter().take_while(|y| y.0 == h).count();
        reads += 1;
        // multiset difference of the two sorted lists of record hashes
        let (xs, ys) = (&a[i..i1], &b[j..j1]);
        let (mut p, mut q, mut oa, mut ob) = (0usize, 0usize, 0u32, 0u32);
        while p < xs.len() || q < ys.len() {
            match (xs.get(p), ys.get(q)) {
                (Some(x), Some(y)) if x.1 == y.1 => {
                    p += 1;
                    q += 1;
                }
                (Some(x), Some(y)) if x.1 < y.1 => {
                    oa += 1;
                    p += 1;
                }
                (Some(_), Some(_)) => {
                    ob += 1;
                    q += 1;
                }
                (Some(_), None) => {
                    oa += 1;
                    p += 1;
                }
                (None, Some(_)) => {
                    ob += 1;
                    q += 1;
                }
                (None, None) => break,
            }
        }
        if oa + ob > 0 {
            out.push(Diff { h, na: xs.len() as u32, nb: ys.len() as u32, only_a: oa, only_b: ob });
        }
        i = i1;
        j = j1;
    }
    (out, reads)
}

fn cigar_text(r: &[u8]) -> String {
    let n = le_u16(&r[bam::O_NCIG..]) as usize;
    if n == 0 {
        return "*".to_string();
    }
    let c = bam::O_NAME + r[bam::O_LNAME] as usize;
    let mut s = String::new();
    for i in 0..n {
        let op = le_u32(&r[c + 4 * i..]);
        s.push_str(&(op >> 4).to_string());
        s.push(b"MIDNSHP=X"[(op & 15).min(8) as usize] as char);
    }
    s
}

fn aux_text(r: &[u8]) -> String {
    let mut out = Vec::new();
    if let Ok(f) = bam::aux_fields(r) {
        for (p, len, tag, ty) in f {
            let b = p + 3;
            let t = String::from_utf8_lossy(&tag).into_owned();
            let v = match ty {
                b'A' => format!("{}:A:{}", t, r[b] as char),
                b'c' => format!("{}:i:{}", t, r[b] as i8),
                b'C' => format!("{}:i:{}", t, r[b]),
                b's' => format!("{}:i:{}", t, le_u16(&r[b..]) as i16),
                b'S' => format!("{}:i:{}", t, le_u16(&r[b..])),
                b'i' => format!("{}:i:{}", t, le_u32(&r[b..]) as i32),
                b'I' => format!("{}:i:{}", t, le_u32(&r[b..])),
                b'f' => format!("{}:f:{}", t, f32::from_le_bytes([r[b], r[b + 1], r[b + 2], r[b + 3]])),
                b'Z' | b'H' => format!("{}:{}:{}", t, ty as char, String::from_utf8_lossy(&r[b..p + len - 1])),
                _ => format!("{}:B:({} bytes)", t, len - 3),
            };
            out.push(v);
        }
    }
    out.join("\t")
}

/// A record as one line of SAM-like text (no sequence or qualities, which reuse never changes).
fn record_text(side: &str, r: &[u8], names: &[String]) -> String {
    let rn = |t: i32| if t < 0 { "*".to_string() } else { names.get(t as usize).cloned().unwrap_or_else(|| format!("#{}", t)) };
    let (t, mt) = (bam::ref_id(r), bam::mref(r));
    format!("{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\n", side, String::from_utf8_lossy(bam::name(r)), bam::flag(r), rn(t),
            bam::pos(r) as i64 + 1, r[bam::O_MAPQ], cigar_text(r),
            if mt < 0 { "*".to_string() } else if mt == t { "=".to_string() } else { rn(mt) },
            bam::mpos(r) as i64 + 1, bam::tlen(r), aux_text(r))
}

/// The records of reads in `want` (name hashes), from one file, as text lines.
fn extract(path: &str, side: &str, want: &HashMap<u64, ()>, threads: usize, out: &mut dyn Write, names_seen: &mut Vec<String>) -> Result<u64> {
    let mut r = bam::Reader::open(path, threads.max(1))?;
    let names: Vec<String> = r.header.refs.iter().map(|x| x.0.clone()).collect();
    let mut b = Batch::default();
    let mut n = 0u64;
    loop {
        r.next_batch(4 << 20, &mut b)?;
        if b.is_empty() {
            break;
        }
        for j in 0..b.len() {
            let rec = b.rec(j);
            if want.contains_key(&name_hash(rec)) {
                out.write_all(record_text(side, rec, &names).as_bytes())?;
                n += 1;
                if names_seen.len() < 10 {
                    let nm = String::from_utf8_lossy(bam::name(rec)).into_owned();
                    if !names_seen.contains(&nm) {
                        names_seen.push(nm);
                    }
                }
            }
        }
    }
    Ok(n)
}

pub fn main(a: &Args) -> Result<()> {
    let clock = Clock::start();
    let pa = a.req("a")?;
    let pb = a.req("b")?;
    let tmp = a.req("tmp")?;
    let report = a.opt("report");
    let list = a.opt("list");
    let max_list: usize = a.num("max-list", 10000)?;
    let threads = crate::util::threads(a)?;
    a.finish()?;
    let da = format!("{}/a", tmp);
    let db = format!("{}/b", tmp);
    let t = (threads / 2).max(1);
    let na = build(&pa, &da, t)?;
    let nb = build(&pb, &db, t)?;
    // join the buckets on worker threads (each holds one bucket of each side: about 2 x 48 MB for
    // 760 million records)
    let workers = threads.clamp(1, 8);
    let next = std::sync::atomic::AtomicUsize::new(0);
    let results: std::sync::Mutex<Vec<(Vec<Diff>, u64)>> = std::sync::Mutex::new(Vec::new());
    let err: std::sync::Mutex<Option<Error>> = std::sync::Mutex::new(None);
    std::thread::scope(|s| {
        for _ in 0..workers {
            s.spawn(|| loop {
                let i = next.fetch_add(1, std::sync::atomic::Ordering::SeqCst);
                if i >= NB {
                    return;
                }
                let r = (|| -> Result<(Vec<Diff>, u64)> {
                    let x = load(&format!("{}/b{:03}.bin", da, i))?;
                    let y = load(&format!("{}/b{:03}.bin", db, i))?;
                    Ok(join(&x, &y))
                })();
                match r {
                    Ok(v) => results.lock().unwrap().push(v),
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
    let mut diffs: Vec<Diff> = Vec::new();
    let mut reads = 0u64;
    for (v, n) in results.into_inner().unwrap() {
        diffs.extend(v);
        reads += n;
    }
    diffs.sort_unstable_by_key(|d| d.h);
    for d in [&da, &db] {
        let _ = std::fs::remove_dir_all(d);
    }
    let only_a_reads = diffs.iter().filter(|d| d.nb == 0).count() as u64;
    let only_b_reads = diffs.iter().filter(|d| d.na == 0).count() as u64;
    let rec_only_a: u64 = diffs.iter().map(|d| d.only_a as u64).sum();
    let rec_only_b: u64 = diffs.iter().map(|d| d.only_b as u64).sum();
    let mut listed = 0u64;
    let mut examples: Vec<String> = Vec::new();
    if let Some(p) = &list {
        let want: HashMap<u64, ()> = diffs.iter().take(max_list).map(|d| (d.h, ())).collect();
        let mut w = crate::util::create(&format!("{}.tmp", p))?;
        w.write_all(b"#file\tread\tflag\tref\tpos\tmapq\tcigar\tmate_ref\tmate_pos\ttlen\ttags\n")?;
        if !want.is_empty() {
            listed += extract(&pa, "a", &want, t, &mut w, &mut examples)?;
            listed += extract(&pb, "b", &want, t, &mut w, &mut examples)?;
        }
        w.flush()?;
        drop(w);
        std::fs::rename(format!("{}.tmp", p), p)?;
    }
    let mut rep = J::obj();
    rep.set("format", FORMAT)
        .set("a", pa.as_str())
        .set("b", pb.as_str())
        .set("records_a", na)
        .set("records_b", nb)
        .set("reads", reads)
        .set("reads_differing", diffs.len() as u64)
        .set("reads_only_a", only_a_reads)
        .set("reads_only_b", only_b_reads)
        .set("records_only_a", rec_only_a)
        .set("records_only_b", rec_only_b)
        .set("identical", diffs.is_empty() && na == nb)
        .set("listed_records", listed)
        .set("listed_reads", diffs.len().min(max_list) as u64)
        .set("examples", J::from(examples))
        .set("seconds", clock.s());
    if let Some(p) = &report {
        crate::util::write_atomic(p, rep.pretty().as_bytes())?;
    }
    println!("{}", rep.to_string());
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn join_finds_reads_whose_records_differ() {
        // read 1: equal; read 2: one record placed elsewhere; read 3: an extra supplementary record in
        // b; read 4: only in a; read 5: only in b
        let mut a = vec![(1, 10), (1, 11), (2, 20), (2, 21), (3, 30), (3, 31), (4, 40)];
        let mut b = vec![(1, 11), (1, 10), (2, 20), (2, 29), (3, 30), (3, 31), (3, 32), (5, 50)];
        a.sort_unstable();
        b.sort_unstable();
        let (d, reads) = join(&a, &b);
        assert_eq!(reads, 5);
        assert_eq!(d, vec![
            Diff { h: 2, na: 2, nb: 2, only_a: 1, only_b: 1 },
            Diff { h: 3, na: 2, nb: 3, only_a: 0, only_b: 1 },
            Diff { h: 4, na: 1, nb: 0, only_a: 1, only_b: 0 },
            Diff { h: 5, na: 0, nb: 1, only_a: 0, only_b: 1 },
        ]);
        // a record repeated: multisets, not sets
        let (d, _) = join(&[(7, 1), (7, 1)], &[(7, 1)]);
        assert_eq!(d, vec![Diff { h: 7, na: 2, nb: 1, only_a: 1, only_b: 0 }]);
        assert!(join(&a, &a).0.is_empty());
    }

    fn rec(tid: i32, pos: i32, name: &str, flag: u16, mapq: u8) -> Vec<u8> {
        let nl = name.len() + 1;
        let body = 32 + nl + 4 + 2 + 3 + 8;
        let mut r = Vec::new();
        r.extend_from_slice(&(body as u32).to_le_bytes());
        r.extend_from_slice(&tid.to_le_bytes());
        r.extend_from_slice(&pos.to_le_bytes());
        r.push(nl as u8);
        r.push(mapq);
        r.extend_from_slice(&(crate::bai::reg2bin(pos as i64, pos as i64 + 3) as u16).to_le_bytes());
        r.extend_from_slice(&1u16.to_le_bytes());
        r.extend_from_slice(&flag.to_le_bytes());
        r.extend_from_slice(&3u32.to_le_bytes());
        r.extend_from_slice(&tid.to_le_bytes());
        r.extend_from_slice(&(pos + 10).to_le_bytes());
        r.extend_from_slice(&13i32.to_le_bytes());
        r.extend_from_slice(name.as_bytes());
        r.push(0);
        r.extend_from_slice(&(3u32 << 4).to_le_bytes());
        r.extend_from_slice(&[0x12, 0x40]);
        r.extend_from_slice(&[30, 30, 30]);
        r.extend_from_slice(b"ASC");
        r.push(42);
        r.extend_from_slice(b"tpAP");
        r
    }

    fn write_bam(path: &str, recs: &[Vec<u8>]) {
        let h = bam::Header { text: b"@HD\tVN:1.6\tSO:coordinate\n".to_vec(), refs: vec![("chr1".to_string(), 100000), ("chr2".to_string(), 100000)] };
        let mut w = crate::bamout::BamOut::create(path, None, None, 2, 1).unwrap();
        w.header(&h.encode()).unwrap();
        for r in recs {
            w.record(r, crate::bamout::NEW).unwrap();
        }
        w.finish().unwrap();
    }

    #[test]
    fn diff_reads_names_the_reads_and_ignores_order() {
        let d = std::env::temp_dir().join(format!("gsq_diffreads_{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&d);
        std::fs::create_dir_all(&d).unwrap();
        let p = |x: &str| d.join(x).to_string_lossy().into_owned();
        // b: one extra record at the very start (compare-bam would see every position differ), one
        // read placed elsewhere, the rest equal
        let mut a = Vec::new();
        for i in 0..2000 {
            a.push(rec(0, 1000 + 7 * i, &format!("r{}", i), 65, 60));
        }
        let mut b = vec![rec(0, 999, "extra", 65, 0)];
        b.extend(a.iter().cloned());
        b[501] = rec(1, 5000, "r500", 65, 60);
        b[1..].sort_by_key(|r| bam::sort_key(r));
        write_bam(&p("a.bam"), &a);
        write_bam(&p("b.bam"), &b);
        let args = Args::parse("diff-reads", &["--a", &p("a.bam"), "--b", &p("b.bam"), "--tmp", &p("tmp"), "--report", &p("r.json"),
                                              "--list", &p("l.tsv"), "--threads", "2"].iter().map(|s| s.to_string()).collect::<Vec<_>>(), &[]).unwrap();
        main(&args).unwrap();
        let rep = J::parse(&std::fs::read(p("r.json")).unwrap()).unwrap();
        assert_eq!(rep.get("records_a").unwrap().as_u64().unwrap(), 2000);
        assert_eq!(rep.get("records_b").unwrap().as_u64().unwrap(), 2001);
        assert_eq!(rep.get("reads_differing").unwrap().as_u64().unwrap(), 2);
        assert_eq!(rep.get("reads_only_b").unwrap().as_u64().unwrap(), 1);
        let l = String::from_utf8(std::fs::read(p("l.tsv")).unwrap()).unwrap();
        assert!(l.contains("a\tr500\t65\tchr1\t4501\t60\t3M\t=\t4511\t13\tAS:C:42") || l.contains("a\tr500\t65\tchr1\t4501\t60\t3M\t=\t4511\t13\tAS:i:42"), "{}", l);
        assert!(l.contains("b\tr500\t65\tchr2\t5001\t60\t3M"), "{}", l);
        assert!(l.contains("b\textra\t65\tchr1\t1000\t0"), "{}", l);
        assert_eq!(l.lines().count(), 1 + 3);
        let _ = std::fs::remove_dir_all(&d);
    }
}
