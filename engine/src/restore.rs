//! `gl1seq bam-restore`: a BAM decoded from CRAM, put back to the bytes the original BAM had
//! (engine 5.8, DESIGN §4.2a).
//!
//!   samtools view -u --no-PG -T REF.fa --input-fmt-option decode_md=0 X.cram \
//!     | gl1seq bam-restore --in - (--out X.bam | --check-only) [--header ORIGINAL.header]
//!                          [--expect-digest HEX] [--threads N] [--report FILE]
//!
//! CRAM keeps a record's read group in the record itself and its tag list without it, so htslib
//! writes the `RG` tag after every other tag when it decodes; minimap2 writes it first. And a CRAM's
//! header carries `M5` and `UR` on its `@SQ` lines, which samtools adds when it writes the file.
//! Neither changes what a record says, but both change its bytes, and gl1-seq's promise is about
//! bytes: reused records are copied as they are and compared with full recomputation's, and the
//! audit compares re-mapped pairs with their old records byte for byte. So before anything reads
//! a decoded CRAM as "the original BAM", this puts the `RG` tag back first among the aux fields and
//! the header text back to the original analysis' (`--header`, the text `samtools view -H` printed
//! for the original BAM; without it, `M5` and `UR` are dropped from the `@SQ` lines), after
//! checking that the sequences' names and lengths and the `@RG` lines are the same.
//!
//! Whether the result is the original BAM is checked, not assumed. While it writes, this computes
//! the BAM's `ordered` digest (`gl1seq digest --bam`: SHA-256 over the `@SQ` and `@RG` lines and
//! every record's bytes in file order) on a thread of its own and reports it; with
//! `--expect-digest HEX`, the digest the original analysis recorded for its BAM, a different result
//! is removed and the run fails. An archive that keeps the CRAM, the sidecars, the header text and
//! those 32 bytes can therefore know, each time it decodes, that it holds the records the sidecars
//! were made for, with no BAM left to compare with and whatever htslib it decodes with by then.
//! (E10 also compares the restored BAM with the original record for record, once.) `--check-only`
//! writes no BAM: the records are restored and their digest computed and checked, which is how an
//! archive, or E10 for CRAM 3.1, verifies a CRAM without making a BAM of it.

use crate::bam::{self, Batch};
use crate::bamout::{BamOut, NEW};
use crate::json::J;
use crate::util::{to_hex, Args, Clock, Error, Result};
use std::sync::mpsc::sync_channel;

/// Record bytes handed to the digest thread at a time.
const CHUNK: usize = 4 << 20;

/// Move the `RG:Z` field to the front of the aux fields; true when it was moved.
pub fn rg_first(r: &mut Vec<u8>) -> Result<bool> {
    let a0 = bam::aux_off(r);
    for (p, len, t, ty) in bam::aux_fields(r)? {
        if &t == b"RG" && ty == b'Z' {
            if p == a0 {
                return Ok(false);
            }
            let field: Vec<u8> = r[p..p + len].to_vec();
            r.copy_within(a0..p, a0 + len);
            r[a0..a0 + len].copy_from_slice(&field);
            return Ok(true);
        }
    }
    Ok(false)
}

/// The lines of a SAM header text that start with `prefix`.
fn lines_of(text: &[u8], prefix: &str) -> Vec<String> {
    String::from_utf8_lossy(text).lines().filter(|l| l.starts_with(prefix)).map(|l| l.to_string()).collect()
}

/// (SN, LN) of every `@SQ` line, in order.
fn sq_of(text: &[u8]) -> Vec<(String, String)> {
    lines_of(text, "@SQ")
        .iter()
        .map(|l| {
            let f = |k: &str| l.split('\t').find(|x| x.starts_with(k)).map(|x| x[k.len()..].to_string()).unwrap_or_default();
            (f("SN:"), f("LN:"))
        })
        .collect()
}

/// A header text without the `M5` and `UR` fields of its `@SQ` lines.
pub fn strip_sq(text: &[u8]) -> Vec<u8> {
    let mut out = Vec::with_capacity(text.len());
    for l in String::from_utf8_lossy(text).lines() {
        if l.starts_with("@SQ") {
            let kept: Vec<&str> = l.split('\t').filter(|x| !x.starts_with("M5:") && !x.starts_with("UR:")).collect();
            out.extend_from_slice(kept.join("\t").as_bytes());
        } else {
            out.extend_from_slice(l.as_bytes());
        }
        out.push(b'\n');
    }
    out
}

pub fn main(a: &Args) -> Result<()> {
    let clock = Clock::start();
    let inp = a.req("in")?;
    let out = a.opt("out");
    let check_only = a.flag("check-only");
    ensure!(out.is_some() != check_only, "bam-restore: give --out FILE, or --check-only (no BAM written: the records' digest computed and, with --expect-digest, checked)");
    let header = a.opt("header");
    let report = a.opt("report");
    let expect = a.opt("expect-digest");
    let threads = crate::util::threads(a)?;
    a.finish()?;
    if let Some(e) = &expect {
        ensure!(e.len() == 64 && e.bytes().all(|c| c.is_ascii_hexdigit()), "bam-restore: --expect-digest takes the 64 hex digits of the original BAM's ordered digest (gl1seq digest --bam); got {}", e);
    }
    let mut r = bam::Reader::open(&inp, threads)?;
    let text = match &header {
        Some(p) => {
            let t = std::fs::read(p).map_err(|e| Error::new(format!("cannot read {}: {}", p, e)))?;
            // the original header describes the same sequences and read groups as the decoded one
            ensure!(sq_of(&t) == sq_of(&r.header.text), "bam-restore: the @SQ names and lengths of {} are not those of {}", p, inp);
            let (mut x, mut y) = (lines_of(&t, "@RG"), lines_of(&r.header.text, "@RG"));
            x.sort();
            y.sort();
            ensure!(x == y, "bam-restore: the @RG lines of {} are not those of {}", p, inp);
            t
        }
        None => strip_sq(&r.header.text),
    };
    let h = bam::Header { text, refs: r.header.refs.clone() };
    let mut w = match &out {
        Some(o) => {
            let mut w = BamOut::create(o, None, None, h.refs.len(), threads)?;
            w.header(&h.encode())?;
            Some(w)
        }
        None => None,
    };
    // the digest of what is written, on its own thread: the records in order, CHUNK bytes at a
    // time, the emptied buffers handed back
    let seed = crate::digest::ordered_seed(&h);
    let (tx, rx) = sync_channel::<Vec<u8>>(8);
    let (back_tx, back_rx) = sync_channel::<Vec<u8>>(16);
    let hasher = std::thread::spawn(move || {
        let mut hh = seed;
        for mut c in rx {
            hh.update(&c);
            c.clear();
            let _ = back_tx.try_send(c);
        }
        hh.finish()
    });
    let mut chunk: Vec<u8> = Vec::with_capacity(CHUNK + (1 << 16));
    let mut b = Batch::default();
    let mut tmp: Vec<u8> = Vec::new();
    let (mut n, mut moved, mut without) = (0u64, 0u64, 0u64);
    loop {
        r.next_batch(4 << 20, &mut b)?;
        if b.is_empty() {
            break;
        }
        for j in 0..b.len() {
            let rec = b.rec(j);
            n += 1;
            // the tag is last after a decode: look there first, and copy only records that change
            let a0 = bam::aux_off(rec);
            let fields = bam::aux_fields(rec)?;
            let written: &[u8] = match fields.iter().position(|f| &f.2 == b"RG" && f.3 == b'Z') {
                None => {
                    without += 1;
                    rec
                }
                Some(k) if fields[k].0 == a0 => rec,
                Some(_) => {
                    tmp.clear();
                    tmp.extend_from_slice(rec);
                    rg_first(&mut tmp)?;
                    moved += 1;
                    &tmp
                }
            };
            if let Some(w) = w.as_mut() {
                w.record(written, NEW)?;
            }
            chunk.extend_from_slice(written);
            if chunk.len() >= CHUNK {
                let next = back_rx.try_recv().unwrap_or_else(|_| Vec::with_capacity(CHUNK + (1 << 16)));
                tx.send(std::mem::replace(&mut chunk, next)).map_err(|_| Error::new("bam-restore: the digest thread stopped"))?;
            }
        }
    }
    if !chunk.is_empty() {
        tx.send(chunk).map_err(|_| Error::new("bam-restore: the digest thread stopped"))?;
    }
    drop(tx);
    let file_bytes = match w {
        Some(w) => w.finish()?.file_bytes,
        None => 0,
    };
    let ordered = to_hex(&hasher.join().map_err(|_| Error::new("bam-restore: the digest thread failed"))?);
    let equal = expect.as_ref().map(|e| e.eq_ignore_ascii_case(&ordered));
    if equal == Some(false) {
        // not the original analysis' records: nothing may take this file for them
        if let Some(o) = &out {
            let _ = std::fs::remove_file(o);
        }
    }
    let mut rep = J::obj();
    rep.set("format", "gl1seq-bam-restore/1")
        .set("in", inp.as_str())
        .set("out", out.as_deref().map(J::from).unwrap_or(J::Null))
        .set("header", header.as_deref().map(J::from).unwrap_or(J::Null))
        .set("records", n)
        .set("rg_moved_first", moved)
        .set("records_without_rg", without)
        .set("ordered", ordered.as_str())
        .set("expected", expect.as_deref().map(J::from).unwrap_or(J::Null))
        .set("digest_checked", equal == Some(true))
        .set("file_bytes", file_bytes)
        .set("threads", threads)
        .set("seconds", clock.s());
    if let Some(p) = report {
        crate::util::write_atomic(&p, rep.pretty().as_bytes())?;
    }
    println!("{}", rep.to_string());
    if equal == Some(false) {
        return Err(Error::check(format!(
            "bam-restore: {} records restored from {} have ordered digest {}, the original BAM {}: the decoded alignment is not the original analysis' (its sidecars do not apply){}",
            n,
            inp,
            ordered,
            expect.as_deref().unwrap_or(""),
            out.as_ref().map(|o| format!("; {} was removed", o)).unwrap_or_default()
        )));
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A BAM record with the given aux bytes (block size included, as the engine holds records).
    fn rec(aux: &[u8]) -> Vec<u8> {
        let name = b"r1\0";
        let mut r = vec![0u8; 36];
        r[4..8].copy_from_slice(&0i32.to_le_bytes()); // refID
        r[8..12].copy_from_slice(&5i32.to_le_bytes()); // pos
        r[12] = name.len() as u8; // l_read_name
        r[16..18].copy_from_slice(&1u16.to_le_bytes()); // n_cigar_op
        r[20..24].copy_from_slice(&4u32.to_le_bytes()); // l_seq
        r.extend_from_slice(name);
        r.extend_from_slice(&((4u32 << 4) | 0).to_le_bytes()); // 4M
        r.extend_from_slice(&[0x12, 0x48]); // ACGT
        r.extend_from_slice(&[30, 30, 30, 30]);
        r.extend_from_slice(aux);
        let bs = (r.len() - 4) as u32;
        r[..4].copy_from_slice(&bs.to_le_bytes());
        r
    }

    #[test]
    fn rg_goes_back_to_the_front() {
        let first = rec(b"RGZSIM\0NMC\x01ASS\x2c\x01tpAP");
        let last = rec(b"NMC\x01ASS\x2c\x01tpAPRGZSIM\0");
        let mut x = last.clone();
        assert!(rg_first(&mut x).unwrap());
        assert_eq!(x, first);
        let mut y = first.clone();
        assert!(!rg_first(&mut y).unwrap());
        assert_eq!(y, first);
        let middle = rec(b"NMC\x01RGZSIM\0ASS\x2c\x01tpAP");
        let mut z = middle;
        assert!(rg_first(&mut z).unwrap());
        assert_eq!(z, first);
        let none = rec(b"NMC\x01");
        let mut q = none.clone();
        assert!(!rg_first(&mut q).unwrap());
        assert_eq!(q, none);
    }

    #[test]
    fn the_restored_file_is_checked_against_the_originals_digest() {
        use crate::deflate::{Encoder, BGZF_EOF};
        let d = std::env::temp_dir().join(format!("gl1seq-restore-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&d);
        std::fs::create_dir_all(&d).unwrap();
        let p = |x: &str| d.join(x).to_string_lossy().into_owned();
        let bam = |path: &str, text: &[u8], recs: &[Vec<u8>]| {
            let mut blk = b"BAM\x01".to_vec();
            blk.extend_from_slice(&(text.len() as u32).to_le_bytes());
            blk.extend_from_slice(text);
            blk.extend_from_slice(&1u32.to_le_bytes());
            blk.extend_from_slice(&6u32.to_le_bytes());
            blk.extend_from_slice(b"chr21\0");
            blk.extend_from_slice(&46_709_983u32.to_le_bytes());
            for r in recs {
                blk.extend_from_slice(r);
            }
            let mut f = Vec::new();
            Encoder::new().bgzf_member(&blk, &mut f);
            f.extend_from_slice(&BGZF_EOF);
            std::fs::write(path, &f).unwrap();
        };
        // the original (RG first, plain @SQ) and what a CRAM decode gives (RG last, M5 and UR)
        let orig_text = b"@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr21\tLN:46709983\n@RG\tID:SIM\tSM:SIM\n@PG\tID:minimap2\n";
        let dec_text = b"@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr21\tLN:46709983\tM5:2f45\tUR:/x/old.fa\n@RG\tID:SIM\tSM:SIM\n@PG\tID:minimap2\n";
        let orig = vec![rec(b"RGZSIM\0NMC\x01ASS\x2c\x01"), rec(b"RGZSIM\0NMC\x00"), rec(b"NMC\x02")];
        let dec = vec![rec(b"NMC\x01ASS\x2c\x01RGZSIM\0"), rec(b"NMC\x00RGZSIM\0"), rec(b"NMC\x02")];
        bam(&p("orig.bam"), orig_text, &orig);
        bam(&p("dec.bam"), dec_text, &dec);
        std::fs::write(p("orig.header"), orig_text).unwrap();
        // the original's ordered digest, as gl1seq digest --bam computes it
        let want = {
            let r = bam::Reader::open(&p("orig.bam"), 1).unwrap();
            let mut h = crate::digest::ordered_seed(&r.header);
            for x in &orig {
                h.update(x);
            }
            to_hex(&h.finish())
        };
        let run = |extra: &[&str]| -> Result<()> {
            let mut v: Vec<String> = ["--in", &p("dec.bam"), "--out", &p("out.bam"), "--report", &p("out.json"), "--threads", "2"].iter().map(|x| x.to_string()).collect();
            v.extend(extra.iter().map(|x| x.to_string()));
            main(&Args::parse("bam-restore", &v, &["check-only"])?)
        };
        let check = |extra: &[&str]| -> Result<()> {
            let mut v: Vec<String> = ["--in", &p("dec.bam"), "--check-only", "--report", &p("chk.json"), "--threads", "2"].iter().map(|x| x.to_string()).collect();
            v.extend(extra.iter().map(|x| x.to_string()));
            main(&Args::parse("bam-restore", &v, &["check-only"])?)
        };
        let records = |path: &str| -> (Vec<u8>, Vec<Vec<u8>>) {
            let mut r = bam::Reader::open(path, 1).unwrap();
            let mut b = Batch::default();
            let mut out = Vec::new();
            loop {
                r.next_batch(1 << 20, &mut b).unwrap();
                if b.is_empty() {
                    break;
                }
                for j in 0..b.len() {
                    out.push(b.rec(j).to_vec());
                }
            }
            (r.header.text.clone(), out)
        };
        // with the original's header text and its digest: the original's bytes, checked
        run(&["--header", &p("orig.header"), "--expect-digest", &want]).unwrap();
        let (text, recs) = records(&p("out.bam"));
        assert_eq!(text, orig_text.to_vec());
        assert_eq!(recs, orig);
        let j = J::parse(&std::fs::read(p("out.json")).unwrap()).unwrap();
        assert_eq!(j.get("ordered").unwrap().as_str().unwrap(), want);
        assert!(j.get("digest_checked").unwrap().as_bool().unwrap());
        assert_eq!(j.get("rg_moved_first").unwrap().as_u64().unwrap(), 2);
        assert_eq!(j.get("records_without_rg").unwrap().as_u64().unwrap(), 1);
        // without the header text: M5 and UR dropped, the same digest (it covers @SQ and @RG)
        run(&["--expect-digest", &want]).unwrap();
        assert_eq!(records(&p("out.bam")), (orig_text.to_vec(), orig.clone()));
        // without a digest to check: the digest is reported, not checked
        run(&[]).unwrap();
        let j = J::parse(&std::fs::read(p("out.json")).unwrap()).unwrap();
        assert_eq!(j.get("ordered").unwrap().as_str().unwrap(), want);
        assert!(!j.get("digest_checked").unwrap().as_bool().unwrap());
        // another digest (an alignment that is not the original's): a failed check, no file left
        let other = "0".repeat(64);
        let e = run(&["--expect-digest", &other]).err().unwrap();
        assert_eq!(e.code, 3);
        assert!(e.msg.contains("is not the original analysis'"), "{}", e.msg);
        assert!(!std::path::Path::new(&p("out.bam")).exists());
        // the report of the failed check is written all the same: what was found, what was expected
        let j = J::parse(&std::fs::read(p("out.json")).unwrap()).unwrap();
        assert_eq!(j.get("ordered").unwrap().as_str().unwrap(), want);
        assert_eq!(j.get("expected").unwrap().as_str().unwrap(), other);
        assert!(!j.get("digest_checked").unwrap().as_bool().unwrap());
        assert!(run(&["--expect-digest", "abc"]).is_err());
        // --check-only: nothing written, the same digest, the same check; --out and it exclude each other
        check(&["--header", &p("orig.header"), "--expect-digest", &want]).unwrap();
        let j = J::parse(&std::fs::read(p("chk.json")).unwrap()).unwrap();
        assert_eq!(j.get("ordered").unwrap().as_str().unwrap(), want);
        assert!(j.get("digest_checked").unwrap().as_bool().unwrap());
        assert_eq!(j.get("file_bytes").unwrap().as_u64().unwrap(), 0);
        assert_eq!(check(&["--expect-digest", &other]).err().unwrap().code, 3);
        assert!(check(&["--out", &p("x.bam")]).err().unwrap().msg.contains("--check-only"));
        assert!(!std::path::Path::new(&p("x.bam")).exists());
        // a header of other sequences or read groups is refused
        std::fs::write(p("other.header"), b"@SQ\tSN:chr21\tLN:5\n@RG\tID:SIM\tSM:SIM\n").unwrap();
        assert!(run(&["--header", &p("other.header")]).err().unwrap().msg.contains("@SQ names and lengths"));
        std::fs::write(p("other.header"), b"@SQ\tSN:chr21\tLN:46709983\n@RG\tID:B\tSM:SIM\n").unwrap();
        assert!(run(&["--header", &p("other.header")]).err().unwrap().msg.contains("@RG lines"));
        let _ = std::fs::remove_dir_all(&d);
    }

    #[test]
    fn sq_lines_lose_what_cram_added() {
        let dec = b"@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr21\tLN:46709983\tM5:2f45\tUR:/x/old.fa\n@RG\tID:S\tSM:S\n";
        let orig = b"@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr21\tLN:46709983\n@RG\tID:S\tSM:S\n";
        assert_eq!(strip_sq(dec), orig.to_vec());
        assert_eq!(sq_of(dec), sq_of(orig));
        assert_eq!(sq_of(dec), vec![("chr21".to_string(), "46709983".to_string())]);
    }
}
