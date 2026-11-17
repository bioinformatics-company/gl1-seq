//! Content digests of an alignment or call file, for exactness checks against a file that is no
//! longer on disk (a replicate against the full arm of its update).
//!
//!   gl1seq digest (--bam FILE | --vcf FILE) [--report FILE] [--threads N]
//!
//! BAM: SHA-256 of the @SQ and @RG header lines followed by every record's bytes in file order
//! (`ordered`: equal digests mean the record sequences and dictionaries compare-bam compares are
//! identical), the order-free sum of record hashes compare-bam reports (`multiset`), and the count.
//! VCF: SHA-256 of the header lines compare-vcf compares and of the record lines, and the count.

use crate::bam::{self, Batch};
use crate::hash::{mix64, Sha256};
use crate::json::J;
use crate::util::{to_hex, Args, Clock, Error, Result};
use std::io::BufRead;

pub fn rec_hash(r: &[u8]) -> u64 {
    let mut h = 0x243F_6A88_85A3_08D3u64 ^ r.len() as u64;
    let mut c = r.chunks_exact(8);
    for w in &mut c {
        h = mix64(h ^ u64::from_le_bytes(w.try_into().unwrap()));
    }
    let rem = c.remainder();
    if !rem.is_empty() {
        let mut b = [0u8; 8];
        b[..rem.len()].copy_from_slice(rem);
        h = mix64(h ^ u64::from_le_bytes(b) ^ 0xff);
    }
    h
}

/// The `ordered` digest of a BAM begun: SHA-256 over its @SQ and its @RG header lines; every
/// record's bytes follow in file order.
pub fn ordered_seed(h: &bam::Header) -> Sha256 {
    let mut s = Sha256::new();
    for l in h.lines("@SQ").iter().chain(h.lines("@RG").iter()) {
        s.update(l.as_bytes());
        s.update(b"\n");
    }
    s
}

/// The VCF header lines compared (as compare-vcf compares them) and the record lines.
pub fn vcf_lines(path: &str, mut f: impl FnMut(bool, &str)) -> Result<()> {
    let r = std::io::BufReader::with_capacity(4 << 20, std::fs::File::open(path).map_err(|e| Error::new(format!("cannot open {}: {}", path, e)))?);
    for l in r.lines() {
        let l = l?;
        if l.starts_with('#') {
            if !(l.starts_with("##bcftools_") || l.starts_with("##fileDate") || l.starts_with("##source=")) {
                f(true, &l);
            }
        } else {
            f(false, &l);
        }
    }
    Ok(())
}

pub fn main(a: &Args) -> Result<()> {
    let clock = Clock::start();
    let bam_path = a.opt("bam");
    let vcf_path = a.opt("vcf");
    let report = a.opt("report");
    let threads = crate::util::threads(a)?;
    a.finish()?;
    let mut rep = J::obj();
    match (bam_path, vcf_path) {
        (Some(p), None) => {
            let mut r = bam::Reader::open(&p, threads)?;
            let mut h = ordered_seed(&r.header);
            let mut b = Batch::default();
            let (mut n, mut m) = (0u64, 0u64);
            loop {
                r.next_batch(4 << 20, &mut b)?;
                if b.is_empty() {
                    break;
                }
                for j in 0..b.len() {
                    let rec = b.rec(j);
                    h.update(rec);
                    m = m.wrapping_add(rec_hash(rec));
                    n += 1;
                }
            }
            rep.set("format", "gl1seq-digest-bam/1")
                .set("file", p.as_str())
                .set("records", n)
                .set("ordered", to_hex(&h.finish()))
                .set("multiset", format!("{:016x}", m));
        }
        (None, Some(p)) => {
            let mut hh = Sha256::new();
            let mut hb = Sha256::new();
            let mut n = 0u64;
            vcf_lines(&p, |header, l| {
                if header {
                    hh.update(l.as_bytes());
                    hh.update(b"\n");
                } else {
                    hb.update(l.as_bytes());
                    hb.update(b"\n");
                    n += 1;
                }
            })?;
            rep.set("format", "gl1seq-digest-vcf/1")
                .set("file", p.as_str())
                .set("records", n)
                .set("header", to_hex(&hh.finish()))
                .set("body", to_hex(&hb.finish()));
        }
        _ => bail!("digest: give one of --bam and --vcf"),
    }
    rep.set("seconds", clock.s());
    if let Some(p) = report {
        crate::util::write_atomic(&p, rep.pretty().as_bytes())?;
    }
    println!("{}", rep.to_string());
    Ok(())
}
