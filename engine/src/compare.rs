//! Comparing alignment files.
//!
//!   gl1seq compare-bam --a A.bam --b B.bam [--strip ht,zo] [--report FILE]
//!
//! compares two coordinate-sorted BAMs record by record, in order (the exactness test: the merged
//! BAM must equal full recomputation's record sequence), and their @SQ and @RG lines; when the
//! sequences differ it also reports whether the multisets agree (a difference of order only).
//!
//! Read-by-read accuracy of inexact arms: `compare-pairs` (pairs.rs). Digests: `digest` (digest.rs).

use crate::bam::{self, Batch};
use crate::digest::rec_hash;
use crate::json::J;
use crate::util::{Args, Clock, Error, Result};

struct Side {
    r: bam::Reader,
    b: Batch,
    i: usize,
    strip: Vec<[u8; 2]>,
    tmp: Vec<u8>,
}

impl Side {
    fn next(&mut self) -> Result<Option<&[u8]>> {
        if self.i >= self.b.len() {
            self.r.next_batch(4 << 20, &mut self.b)?;
            self.i = 0;
            if self.b.is_empty() {
                return Ok(None);
            }
        }
        self.i += 1;
        if self.strip.is_empty() {
            return Ok(Some(self.b.rec(self.i - 1)));
        }
        let mut t = std::mem::take(&mut self.tmp);
        t.clear();
        t.extend_from_slice(self.b.rec(self.i - 1));
        bam::strip_tags(&mut t, &self.strip)?;
        self.tmp = t;
        Ok(Some(&self.tmp))
    }
}

fn describe(r: &[u8]) -> J {
    J::obj()
        .set("name", String::from_utf8_lossy(bam::name(r)).into_owned())
        .set("flag", bam::flag(r) as u64)
        .set("tid", bam::ref_id(r) as i64)
        .set("pos", bam::pos(r) as i64 + 1)
        .clone()
}

pub fn bam_main(a: &Args) -> Result<()> {
    let clock = Clock::start();
    let pa = a.req("a")?;
    let pb = a.req("b")?;
    let strip: Vec<[u8; 2]> = a.opt("strip").unwrap_or_default().split(',').filter(|t| t.len() == 2).map(|t| [t.as_bytes()[0], t.as_bytes()[1]]).collect();
    let report = a.opt("report");
    let threads = crate::util::threads(a)?;
    a.finish()?;
    let t = (threads / 2).max(1);
    let mut sa = Side { r: bam::Reader::open(&pa, t)?, b: Batch::default(), i: 0, strip: strip.clone(), tmp: Vec::new() };
    let mut sb = Side { r: bam::Reader::open(&pb, t)?, b: Batch::default(), i: 0, strip: strip.clone(), tmp: Vec::new() };
    let sq_a = sa.r.header.lines("@SQ");
    let sq_b = sb.r.header.lines("@SQ");
    let rg_a = sa.r.header.lines("@RG");
    let rg_b = sb.r.header.lines("@RG");
    let (mut na, mut nb) = (0u64, 0u64);
    let (mut ma, mut mb) = (0u64, 0u64); // multiset digests (sum of record hashes)
    let mut first: Option<J> = None;
    let mut differing = 0u64;
    loop {
        let x = sa.next()?.map(|r| r.to_vec());
        let y = sb.next()?;
        match (&x, y) {
            (None, None) => break,
            _ => {}
        }
        if let Some(r) = &x {
            na += 1;
            ma = ma.wrapping_add(rec_hash(r));
        }
        if let Some(r) = y {
            nb += 1;
            mb = mb.wrapping_add(rec_hash(r));
        }
        let same = match (&x, y) {
            (Some(p), Some(q)) => p.as_slice() == q,
            _ => false,
        };
        if !same {
            differing += 1;
            if first.is_none() {
                first = Some(J::obj()
                    .set("record", na.max(nb))
                    .set("a", x.as_deref().map(describe).unwrap_or(J::Null))
                    .set("b", y.map(describe).unwrap_or(J::Null))
                    .clone());
            }
        }
    }
    let identical = differing == 0;
    let mut rep = J::obj();
    rep.set("format", "gl1seq-compare-bam/1")
        .set("a", pa.as_str())
        .set("b", pb.as_str())
        .set("records_a", na)
        .set("records_b", nb)
        .set("identical_in_order", identical)
        .set("multisets_equal", na == nb && ma == mb)
        .set("positions_differing", differing)
        .set("sq_equal", sq_a == sq_b)
        .set("rg_equal", rg_a == rg_b)
        .set("stripped_tags", J::from(strip.iter().map(|t| String::from_utf8_lossy(t).into_owned()).collect::<Vec<_>>()))
        .set("digest_a", format!("{:016x}", ma))
        .set("digest_b", format!("{:016x}", mb))
        .set("first_difference", first.unwrap_or(J::Null))
        .set("seconds", clock.s());
    if let Some(p) = report {
        crate::util::write_atomic(&p, rep.pretty().as_bytes())?;
    }
    println!("{}", rep.to_string());
    if !identical || sq_a != sq_b {
        return Err(Error::check("the BAM records differ"));
    }
    Ok(())
}
