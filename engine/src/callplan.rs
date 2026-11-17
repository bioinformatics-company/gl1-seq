//! gl1seq call-plan: which tiles of the new reference reuse old calls (DESIGN §3).
//!
//!   gl1seq call-plan --plan plan.json --old-tiles OLD.tiles --new-tiles NEW.tiles
//!        --regions MERGED.regions.bed --out CALLPLAN.tsv [--audit-fraction F --audit-key HEX]
//!        [--report FILE] [--seqs NAME,NAME,...] [--old-reach OLD.bam.reach]
//!
//! With --old-reach (`call/bcftools-mpileup/6`, DESIGN §3.2; reach.rs), a tile whose calls read
//! the reference farther than the pad (the caller's two indel scans) is reused only when one
//! copied piece, copied once, holds the whole interval they read, and the interval ends at an end
//! of the sequence only where its image does.
//!
//! With --seqs (5.7), only the tiles of those sequences, in the same order and with the same
//! decisions: a tile's decision reads only its sequence, its own interval and the regions on it, so
//! the parts of a plan made sequence by sequence (as their regions become known) concatenated in
//! sequence order are the plan made at once.
//!
//! A new tile reuses the old tile it is the exact image of, through one piece copied once, when it
//! meets no region. Output: one line per new tile, in order: name, start, end, "reuse", "audit" or
//! "call", old start, old end (reuse and audit). An audited tile is a reused tile chosen by a keyed
//! hash of its name and interval: it is called too, and vcf-assemble compares the call with the
//! reused records.

use crate::hash::B2Key;
use crate::intervals::IvSet;
use crate::json::J;
use crate::plan::{Plan, SeqPlan};
use crate::reach::Reach;
use crate::tiles::Tiles;
use crate::util::{Args, Clock, Error, Result};
use std::collections::{HashMap, HashSet};

pub fn read_bed(path: &str) -> Result<HashMap<String, Vec<(u64, u64)>>> {
    let text = String::from_utf8(crate::util::read_all(path)?).map_err(|_| Error::new(format!("{} is not text", path)))?;
    let mut m: HashMap<String, Vec<(u64, u64)>> = HashMap::new();
    for line in text.lines() {
        if line.is_empty() || line.starts_with('#') || line.starts_with("track") {
            continue;
        }
        let f: Vec<&str> = line.split('\t').collect();
        ensure!(f.len() >= 3, "{}: bad BED line {}", path, line);
        let (a, b): (u64, u64) = (f[1].parse().map_err(|_| Error::new("bad BED start"))?, f[2].parse().map_err(|_| Error::new("bad BED end"))?);
        m.entry(f[0].to_string()).or_default().push((a, b));
    }
    Ok(m)
}

/// Whether the interval [lo, hi) of the old reference that an old tile's calls read is, in the new
/// reference, the same letters at the tile's offset `d`, with the same sequence ends.
pub fn reach_moves(sp: &SeqPlan, lo: u64, hi: u64, d: i64) -> bool {
    if !sp.changed {
        return true;
    }
    sp.pieces.shift(lo, hi) == Some(d) && (hi < sp.old_len || (hi as i64 + d) as u64 == sp.new_len) && (lo > 0 || d == 0)
}

pub fn main(a: &Args) -> Result<()> {
    let clock = Clock::start();
    let plan = Plan::load(&a.req("plan")?)?;
    let old_t = Tiles::load(&a.req("old-tiles")?)?;
    let new_t = Tiles::load(&a.req("new-tiles")?)?;
    let regions = read_bed(&a.req("regions")?)?;
    let out = a.req("out")?;
    let report = a.opt("report");
    let audit_fraction: f64 = a.num("audit-fraction", 0.0)?;
    let audit_key = crate::util::from_hex(&a.opt("audit-key").unwrap_or_default())?;
    let only: Option<HashSet<String>> = a.opt("seqs").map(|x| x.split(',').filter(|n| !n.is_empty()).map(|n| n.to_string()).collect());
    let old_reach = match a.opt("old-reach") {
        Some(p) => {
            let r = Reach::load(&p)?;
            ensure!(r.margin <= plan.pad, "call-plan: the reach file lists tiles that read more than {} bases beyond them, the plan's pad is {}", r.margin, plan.pad);
            let ts = crate::hash::sha256_file(&a.req("old-tiles")?)?;
            ensure!(r.tiles_sha256 == ts, "call-plan: {} was made for other tiles than {}", p, a.req("old-tiles")?);
            Some(r)
        }
        None => None,
    };
    a.finish()?;
    ensure!((0.0..1.0).contains(&audit_fraction), "call-plan: --audit-fraction must lie in [0, 1)");
    ensure!(audit_fraction == 0.0 || !audit_key.is_empty(), "call-plan: an audit needs --audit-key");
    let threshold: u64 = if audit_fraction > 0.0 { (audit_fraction * 18446744073709551616.0) as u64 } else { 0 };
    let akey = B2Key::new(&audit_key);
    if let Some(o) = &only {
        for n in o {
            ensure!(plan.index.contains_key(n.as_str()), "call-plan: --seqs names {}, which the plan does not hold", n);
        }
    }
    ensure!(new_t.seqs.len() == plan.seqs.len(), "the new tiles cover {} sequences, the plan {}", new_t.seqs.len(), plan.seqs.len());
    let old_by: HashMap<&str, HashSet<(u64, u64)>> = old_t.seqs.iter().map(|(n, _, v)| (n.as_str(), v.iter().cloned().collect())).collect();
    let mut text = String::new();
    let (mut reuse, mut call, mut reuse_bases, mut call_bases) = (0u64, 0u64, 0u64, 0u64);
    let (mut blocked_region, mut blocked_map, mut blocked_reach, mut reach_held) = (0u64, 0u64, 0u64, 0u64);
    let mut audited = 0u64;
    for (i, (nm, len, tiles)) in new_t.seqs.iter().enumerate() {
        let sp = &plan.seqs[i];
        ensure!(nm == &sp.name && *len == sp.new_len, "new tiles: sequence {} is {} ({} bases), the plan has {} ({} bases)", i, nm, len, sp.name, sp.new_len);
        if let Some(o) = &only {
            if !o.contains(nm.as_str()) {
                continue;
            }
        }
        let reg = IvSet::new(regions.get(nm.as_str()).cloned().unwrap_or_default());
        let olds = old_by.get(nm.as_str());
        for &(s2, e2) in tiles {
            let mut src: Option<(u64, u64)> = None;
            if !reg.overlaps(s2, e2) {
                // the old interval this tile copies, through one piece
                let pre = if sp.changed { sp.pieces.preimages(s2, e2) } else { vec![(s2, e2)] };
                if pre.len() == 1 && pre[0].1 - pre[0].0 == e2 - s2 {
                    let (s, e) = pre[0];
                    let unique = sp.shift(s, e) == Some(s2 as i64 - s as i64);
                    if unique && olds.map(|o| o.contains(&(s, e))).unwrap_or(false) {
                        match old_reach.as_ref().and_then(|r| r.get(nm, s, e)) {
                            Some((lo, hi)) if !reach_moves(sp, lo, hi, s2 as i64 - s as i64) => blocked_reach += 1,
                            Some(_) => {
                                reach_held += 1;
                                src = Some((s, e));
                            }
                            None => src = Some((s, e)),
                        }
                    } else {
                        blocked_map += 1;
                    }
                } else {
                    blocked_map += 1;
                }
            } else {
                blocked_region += 1;
            }
            match src {
                Some((s, e)) => {
                    reuse += 1;
                    reuse_bases += e2 - s2;
                    let au = threshold > 0 && akey.hash64(format!("{}:{}-{}", nm, s2, e2).as_bytes()) < threshold;
                    audited += au as u64;
                    text.push_str(&format!("{}\t{}\t{}\t{}\t{}\t{}\n", nm, s2, e2, if au { "audit" } else { "reuse" }, s, e));
                }
                None => {
                    call += 1;
                    call_bases += e2 - s2;
                    text.push_str(&format!("{}\t{}\t{}\tcall\t.\t.\n", nm, s2, e2));
                }
            }
        }
    }
    crate::util::write_atomic(&out, text.as_bytes())?;
    let mut rep = J::obj();
    rep.set("format", "gl1seq-callplan/1")
        .set("semantics", if old_reach.is_some() { "call/bcftools-mpileup/6" } else { "call/bcftools-mpileup/4" })
        .set("tiles", reuse + call)
        .set("reused_tiles", reuse)
        .set("called_tiles", call)
        .set("reused_bases", reuse_bases)
        .set("called_bases", call_bases)
        .set("fraction_reused_bases", reuse_bases as f64 / (reuse_bases + call_bases).max(1) as f64)
        .set("called_for_regions", blocked_region)
        .set("called_without_old_image", blocked_map)
        .set("called_for_reach", blocked_reach)
        .set("reused_with_reach_beyond_pad_margin", reach_held)
        .set("reach_checked", old_reach.is_some())
        .set("audited_tiles", audited)
        .set("audit_fraction", audit_fraction)
        .set("seconds", clock.s());
    if let Some(p) = report {
        crate::util::write_atomic(&p, rep.pretty().as_bytes())?;
    }
    println!("{}", rep.to_string());
    Ok(())
}
