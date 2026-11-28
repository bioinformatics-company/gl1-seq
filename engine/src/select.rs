//! gl1seq select-regions: the pairs a region re-mapping tool re-maps (the FixItFelix-style arm of
//! the benchmark): every pair with an old record overlapping an old interval the update does not
//! copy in place (the plan's changed_old), widened by `pad`, or an extra BED region (old
//! coordinates).
//!
//!   gl1seq select-regions --plan plan.json --old-bam OLD.bam --old-ord OLD.bam.gord
//!        --out SELECT.bits [--pad 1000] [--extra-bed EXTRA.bed] [--report FILE]

use crate::bam::{self, Batch};
use crate::callplan::read_bed;
use crate::intervals::IvSet;
use crate::json::J;
use crate::plan::Plan;
use crate::sidecar::SidecarReader;
use crate::util::{Args, Bits, Clock, Result};

pub fn main(a: &Args) -> Result<()> {
    let clock = Clock::start();
    let plan = Plan::load(&a.req("plan")?)?;
    let old_bam = a.req("old-bam")?;
    let old_ord = a.req("old-ord")?;
    let out = a.req("out")?;
    let pad: u64 = a.num("pad", 1000)?;
    let extra = a.opt("extra-bed").map(|p| read_bed(&p)).transpose()?;
    let report = a.opt("report");
    let threads = crate::util::threads(a)?;
    a.finish()?;
    let regions: Vec<IvSet> = plan
        .seqs
        .iter()
        .map(|s| {
            let mut v: Vec<(u64, u64)> = s.changed_old.iter().map(|&(x, y)| (x.saturating_sub(pad), (y + pad).min(s.old_len))).collect();
            if let Some(e) = &extra {
                if let Some(iv) = e.get(&s.name) {
                    v.extend(iv.iter().cloned());
                }
            }
            IvSet::new(v)
        })
        .collect();
    let mut br = bam::Reader::open(&old_bam, threads)?;
    ensure!(br.header.refs.len() == plan.seqs.len(), "{} does not have the plan's sequences", old_bam);
    let mut sc = SidecarReader::open(&old_ord)?;
    let mut bits = Bits::new(0);
    let mut batch = Batch::default();
    let mut ords = Vec::new();
    let (mut records, mut hits) = (0u64, 0u64);
    loop {
        br.next_batch(4 << 20, &mut batch)?;
        if batch.is_empty() {
            break;
        }
        sc.take(batch.len(), &mut ords)?;
        for j in 0..batch.len() {
            let r = batch.rec(j);
            records += 1;
            let tid = bam::ref_id(r);
            if tid < 0 || bam::pos(r) < 0 {
                continue;
            }
            let reg = &regions[tid as usize];
            if reg.is_empty() {
                continue;
            }
            let p = bam::pos(r) as u64;
            let e = p + if bam::flag(r) & 4 == 0 { bam::ref_len(r).max(1) } else { 1 };
            if reg.overlaps(p, e) {
                let o = ords[j] as u64;
                bits.grow(o + 1);
                bits.set(o);
                hits += 1;
            }
        }
    }
    ensure!(sc.exhausted(), "the sidecar has more entries than {} has records", old_bam);
    bits.save(&out)?;
    let mut rep = J::obj();
    rep.set("format", "gl1seq-select/1")
        .set("records", records)
        .set("records_in_regions", hits)
        .set("pairs_selected", bits.count())
        .set("region_bases", regions.iter().map(|r| r.total()).sum::<u64>())
        .set("pad", pad)
        .set("seconds", clock.s());
    if let Some(p) = report {
        crate::util::write_atomic(&p, rep.pretty().as_bytes())?;
    }
    println!("{}", rep.to_string());
    Ok(())
}
