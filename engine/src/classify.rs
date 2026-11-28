//! gl1seq classify: per read pair, reuse or re-map (align/minimap2-sr/3, /4, /5, /6 and /7, DESIGN §2.1,
//! §2.5, §2.7, §2.8, §2.9),
//! streaming the pairs to re-map, byte for byte, to two files or FIFOs that minimap2 reads.
//!
//!   gl1seq classify --plan plan.json --prep DIR --r1 R1.fq.gz --r2 R2.fq.gz --out DIR
//!   gl1seq classify --plan plan.json --prep DIR --reads-bam OLD.bam --reads-ord OLD.bam.gord --out DIR
//!        [--reads-tmp DIR] [--expect-reads RECORD | --reads-digest HEX [--reads-suffix A,B]]
//!                                             (5.11: the pairs from the original analysis' alignment
//!                                             in the aligner's order, alnreads.rs, for an archive
//!                                             that keeps no FASTQ; the bucket files of its first pass
//!                                             go to --reads-tmp, default OUT/reads.tmp, about the
//!                                             size of the reads uncompressed; --expect-reads: the
//!                                             record of the reads the alignment was made from
//!                                             (gl1seq reads-digest --report): its reads digest is
//!                                             checked and the endings of its names, /1 and /2 where
//!                                             the FASTQ had them, are put back, since the aligner's
//!                                             choice among equal hits depends on them;
//!                                             --reads-digest and --reads-suffix give the two alone)
//!        [--fifo1 P1 --fifo2 P2 [--ord-fifo P3]] [--rule stationary|tie-free] [--ties SAMPLE.ties [--tie-mask N]]
//!        [--zone-rule block|vanish|local5|local6|local [--mid-occ 1000] [--foot SAMPLE.foot] [--unreported BITS]]
//!        [--old-mmi OLD.mmi]                  (local: align/minimap2-sr/7, DESIGN §2.9: /6, and a pair
//!                                             whose ties /6 cannot order is decided after the read
//!                                             pass by replaying minimap2's seed merge in both runs
//!                                             from the old index the prep read (prep.json, or
//!                                             --old-mmi; its SHA-256 is checked); such pairs, when
//!                                             re-mapped, are written after all others;
//!                                             local6: align/minimap2-sr/6, DESIGN §2.8, the zone map
//!                                             of prep 5.1, footprints optional (gsq-ht5's tie
//!                                             positions relax its tie condition);
//!                                             local5: align/minimap2-sr/5, DESIGN §2.7, the zone map
//!                                             of prep 4.3 or later;
//!                                             vanish: align/minimap2-sr/4; needs gsq-ht4 ties;
//!                                             the footprints are positions on the plan's old
//!                                             reference: after an earlier step of a chain that
//!                                             moved coordinates they do not hold, DESIGN §2.6)
//!        [--names SAMPLE.names] [--audit-fraction F [--audit-vanish-fraction F2] --audit-key HEX]
//!        [--first N] [--threads N] [--fifo-buffer-mb 64] (5.10: each output stream queues up to
//!                                             this much while the aligner does not read, as
//!                                             when it loads its index)
//!        [--select BITS]                      (re-map exactly the pairs set in BITS)
//!        [--reasons FILE]                     (diagnostics: one reason code per pair)
//!        [--debug-kmers --block-keys FILE]    (align/minimap2-sr/2 with a Python block set)
//!
//! Writes DIR/remap.bits (every pair written, audited ones included), DIR/audit.bits (and under the
//! vanish rule DIR/audit_vanish.bits, the audited pairs it reused by §2.5, sampled at
//! --audit-vanish-fraction, default the audit fraction),
//! DIR/remap.ord (the written pairs' ordinals in order) and DIR/classify.json. The output does not
//! depend on the thread count.
//!
//! Streaming (DESIGN §4): with --ord-fifo, each written pair's ordinal and name fingerprint
//! (u32 + u32, little-endian) go to a third stream, ahead of its reads, for `gl1seq tag --ord-stream`.
//! The files in DIR are complete, and classify.json is written last, before the output streams
//! close: a step downstream of the aligner (merge --wait-classify) that sees classify.json can read
//! them all.

use crate::fastq::{name_fp, parse_records, FqFile, NameFps, Rec};
use crate::foot::{Foot, FootReader, HT_DUP_ANCHORS, HT_RECHAIN, HT_REGS_SORT, HT_SELECT, HT_STALE_PARENT, HT_Z_PATHS};
use crate::intervals::IvSet;
use crate::hash::name_hash;
use crate::hset::HSet;
use crate::json::J;
use crate::kmer::Sketcher;
use crate::plan::Plan;
use crate::replay;
use crate::vmap::VMap;
use crate::zmap::{r_key, r_last, ZMap, P_INNER, P_UNSTABLE, RPREV_START, RPREV_UNCHANGED};
use crate::util::{create, from_hex, le_u16, read_all, Args, Bits, Clock, Error, Result};
use std::collections::BTreeMap;
use std::io::Write;
use crate::util::{byte_queue, ByteSender};
use std::sync::mpsc::sync_channel;
use std::sync::{Arc, Mutex};

const BATCH: usize = 16384;
// a batch is one block of the footprint file (crate::foot)
const _: () = assert!(BATCH as u64 == crate::foot::STRIDE);

/// Tie bits per pair ordinal: "GL1TIES1", u64 count, u16 each.
pub struct Ties {
    pub v: Vec<u16>,
}

impl Ties {
    pub fn load(path: &str) -> Result<Ties> {
        Ok(Ties { v: crate::util::read_values(path, b"GL1TIES1", 2, le_u16)? })
    }
}

#[derive(Clone, Copy, PartialEq)]
enum Rule {
    None,
    Stationary,
    TieFree,
}

/// How a pair with a minimizer stored near a change is decided: `Block` re-maps it
/// (align/minimap2-sr/3); `Vanish` reuses it when every such minimizer is stored only at old
/// positions the new index no longer stores, isolated, with counts below minimap2's mid_occ, and
/// the original mapping met no two anchors at one position (align/minimap2-sr/4, DESIGN §2.5).
#[derive(Clone, Copy, PartialEq)]
enum ZoneRule {
    Block,
    Vanish,
    /// align/minimap2-sr/5 (DESIGN §2.7): a pair with a minimizer stored near a change is reused when
    /// no chain of either run can hold an anchor near a change, and the minimizers whose occurrence
    /// lists changed keep their standing in minimap2's seed filters; otherwise as `Vanish`.
    Local,
    /// align/minimap2-sr/6 (DESIGN §2.8): /5 with anchors instead of occurrences: an anchor is near
    /// a change when a change lies within the reference its own alignment can read, it is alone when
    /// no anchor of its strand lies within the pair's chaining distance, and ties are allowed before
    /// the first place minimap2's heap meets a changed list (gsq-ht5).
    Local6,
}

/// The tee's "no report" bit of the tie file (bench/minimap2_ht for the others).
const TIE_NO_REPORT: u16 = 0x8000;

/// minimap2 -x sr: max_occ (the re-chaining pass's filter) and max_max_occ (the first pass's cap).
const MAX_OCC: u32 = 5000;
const MAX_MAX_OCC: u32 = 4095;
/// minimap2 -x sr: the band (bw, bw_long) and the farthest two anchors of one chain can lie apart on
/// the reference (mg_lchain_dp's max_dist_x = max_frag_len - qlen_sum, at most max_frag_len = 800).
const SR_BW: u64 = 100;
const SR_MAX_DIST: u64 = 800;
/// minimap2 -x sr (DESIGN §2.8): max_frag_len, max_gap, and mm_align1's extension: with n query
/// bases beyond an anchor on one side, the alignment reads l = n + (n a + end_bonus - q) / e
/// reference bases there when n a + end_bonus > q (a = 2, end_bonus = 10, q = 12, e = 2).
const SR_MAX_FRAG: u64 = 800;
const SR_MAX_GAP: u64 = 100;
const SR_A: u64 = 2;
const SR_END_BONUS: u64 = 10;
const SR_Q: u64 = 12;
const SR_E: u64 = 2;

/// The reference bases minimap2 -x sr's alignment of a chain reads beyond an end anchor of its
/// longest stretch that has n query bases beyond it on that side (align.c `mm_align1`, is_sr).
#[inline(always)]
pub fn sr_reach(n: u64) -> u64 {
    let x = n * SR_A + SR_END_BONUS;
    n + if x > SR_Q { (x - SR_Q) / SR_E } else { 0 }
}

/// Why a pair is reused or re-mapped; `--reasons` writes one code per pair (u8, the discriminant).
#[derive(Clone, Copy, PartialEq, Debug)]
#[repr(u8)]
enum Reason {
    Reused = 0,
    ReusedVanish = 1,
    Many = 2,
    Block = 3,
    VanishAbsent = 4,
    VanishStatus = 5,
    VanishMoved = 6,
    VanishTie = 7,
    VanishFoot = 8,
    Moved = 9,
    Tie = 10,
    Selected = 11,
    ReusedTieFree = 12,
    ReusedIsolated = 13,
    VanishSel = 14,
    ReusedLocal = 15,
    LocalCluster = 16,
    LocalStanding = 17,
    LocalDup = 18,
    LocalLong = 19,
    ReusedLocalFoot = 20,
    /// internal: reused by §2.8 with ties that the ht5 report places before every divergence
    /// (counted, then written as `ReusedLocal`)
    ReusedLocalTies = 21,
    /// §2.8, the moving case: a change between two of the pair's anchors within the distances
    /// minimap2 compares between anchors and regions (re-mapped)
    LocalSeam = 22,
    /// internal: reused by §2.8 and translated by the tie-free rule (counted, audited at the rate of
    /// the local rules, then written as `ReusedTieFree`)
    ReusedLocalMoved = 23,
    /// internal (§2.9): /6 but for its tie condition; decided after the read pass by the replay
    /// (written as `ReusedLocal` or `LocalDup`); under /8 (§2.10) every local_duplicate pair
    Deferred = 24,
    /// internal (§2.10): a local_cluster or local_standing pair of /6, replayed under /8 (written as
    /// `ReusedLocal` or as its /6 reason)
    DeferredCluster = 25,
    #[allow(dead_code)] // /8 of engine 5.3.0 before its release deferred these; kept as a code
    DeferredStanding = 26,
}

/// The name of a reason code (the `--reasons` file; merge tallies changes by it).
pub fn reason_name(c: u8) -> &'static str {
    match c {
        0 => "reused",
        1 => "reused_vanish",
        2 => "many_minimizers",
        3 => "block",
        4 => "vanish_absent",
        5 => "vanish_status",
        6 => "vanish_moved",
        7 => "vanish_tie",
        8 => "vanish_footprint",
        9 => "moved",
        10 => "tie",
        11 => "selected",
        12 => "reused_tie_free",
        13 => "reused_isolated",
        14 => "vanish_selection",
        15 => "reused_local",
        16 => "local_cluster",
        17 => "local_standing",
        18 => "local_duplicate",
        19 => "local_long_read",
        20 => "reused_local_footprint",
        22 => "local_seam",
        24 => "deferred",
        25 => "deferred_cluster",
        26 => "deferred_standing",
        _ => "unknown",
    }
}

impl Reason {
    fn remap(self) -> bool {
        !matches!(self, Reason::Reused | Reason::ReusedVanish | Reason::ReusedTieFree | Reason::ReusedIsolated | Reason::ReusedLocal | Reason::ReusedLocalFoot | Reason::ReusedLocalTies | Reason::ReusedLocalMoved)
    }
}

struct Ctx {
    k: usize,
    w: usize,
    block: HSet,
    moved: HSet,
    near: HSet,
    vanish: Option<VMap>,
    zmap: Option<ZMap>,
    window: u64,
    zone_rule: ZoneRule,
    mid_occ: u32,
    vanish_dist: u64,
    rule: Rule,
    ties: Option<Ties>,
    tie_mask: u16,
    names: Option<NameFps>,
    /// the audit key's BLAKE2b state (5.6: the key block absorbed once)
    audit_b2: crate::hash::B2Key,
    audit_threshold: u64, // audited when audit_hash < threshold
    audit_threshold_vanish: u64, // the same for pairs reused by §2.5
    select: Option<Bits>,
    max_q: usize,
    debug_kmers: bool,
    want_reasons: bool,
    foot: bool,
    foot_v2: bool,
    old_zones: Vec<IvSet>,
    /// the plan's changed intervals of the old reference, per sequence (§2.10's footprint filter)
    old_changes: Vec<IvSet>,
    /// §2.10: pairs whose original alignments read a change are re-mapped without a replay
    replay_prefilter: bool,
    unreported: Option<Bits>,
    /// classify --diagnose: count, for every pair /6 re-maps, the condition that decided it
    diagnose: bool,
    /// align/minimap2-sr/7 (§2.9): pairs whose ties /6 cannot order are replayed
    replay: bool,
    /// align/minimap2-sr/8 (§2.10): every pair /6 re-maps (no candidate in a moved piece) is decided
    /// by replaying minimap2's seed merge and chaining in both runs
    chains: bool,
    /// the old index the prep read (path, SHA-256), for the replay
    old_mmi: Option<(String, String)>,
}

#[derive(Default, Clone)]
struct Counts {
    pairs: u64,
    reused: u64,
    /// deferred pairs written to the sample files (--deferred-sample), per anchor bucket
    deferred_sampled: u64,
    deferred_sampled_by: [u64; 4],
    zone: u64,
    moved: u64,
    tie: u64,
    many: u64,
    selected: u64,
    audited: u64,
    audited_vanish: u64,
    candidates: u64,
    vanish_reused: u64,
    vanish_isolated: u64,
    vanish_absent: u64,
    vanish_status: u64,
    vanish_sel: u64,
    vanish_tie: u64,
    vanish_foot: u64,
    vanish_moved: u64,
    local_reused: u64,
    local_cluster: u64,
    local_standing: u64,
    local_dup: u64,
    local_long: u64,
    local_foot: u64,
    local_ties_ordered: u64,
    local_seam: u64,
    local_moved: u64,
    deferred: u64,
    local_replayed: u64,
    diag: Vec<u64>,
    all_sum: u64,
    remap_sum: u64,
}

impl Counts {
    fn add(&mut self, o: &Counts) {
        self.pairs += o.pairs;
        self.reused += o.reused;
        self.zone += o.zone;
        self.moved += o.moved;
        self.tie += o.tie;
        self.many += o.many;
        self.selected += o.selected;
        self.audited += o.audited;
        self.audited_vanish += o.audited_vanish;
        self.candidates += o.candidates;
        self.vanish_reused += o.vanish_reused;
        self.vanish_isolated += o.vanish_isolated;
        self.vanish_absent += o.vanish_absent;
        self.vanish_status += o.vanish_status;
        self.vanish_sel += o.vanish_sel;
        self.vanish_tie += o.vanish_tie;
        self.vanish_foot += o.vanish_foot;
        self.vanish_moved += o.vanish_moved;
        self.local_reused += o.local_reused;
        self.local_cluster += o.local_cluster;
        self.local_standing += o.local_standing;
        self.local_dup += o.local_dup;
        self.local_long += o.local_long;
        self.local_foot += o.local_foot;
        self.local_ties_ordered += o.local_ties_ordered;
        self.local_seam += o.local_seam;
        self.local_moved += o.local_moved;
        self.deferred += o.deferred;
        self.local_replayed += o.local_replayed;
        if self.diag.len() < o.diag.len() {
            self.diag.resize(o.diag.len(), 0);
        }
        for (i, &x) in o.diag.iter().enumerate() {
            self.diag[i] += x;
        }
        self.all_sum = self.all_sum.wrapping_add(o.all_sum);
        self.remap_sum = self.remap_sum.wrapping_add(o.remap_sum);
    }
}

struct Job {
    seq: u64,
    first: u64,
    b1: Vec<u8>,
    b2: Vec<u8>,
    /// minimap2's name of the read 2 just before this batch (empty for the first batch)
    prev_name: Vec<u8>,
    foot: Vec<u8>,     // the footprint block of these pairs (empty without --foot)
    foot_whole: bool,  // the batch holds every pair of its block
}

struct Done {
    seq: u64,
    out1: Vec<u8>,
    out2: Vec<u8>,
    written: Vec<(u64, bool, u32)>, // (ordinal, audited, name fingerprint)
    vaudit: Vec<u64>,               // audited pairs reused by §2.5
    reasons: Vec<u8>,
    counts: Counts,
    defs: Vec<DefRec>, // pairs deferred to the replay (§2.9), their records in def_buf
    def_buf: Vec<u8>,
}

/// A pair deferred to the replay: its ordinal, name fingerprint and hash, whether it is audited
/// when reused, whether the original run's re-chaining pass ran (or no report says), and its two
/// records and sequences as ranges of a buffer.
#[derive(Clone, Copy)]
struct DefRec {
    o: u64,
    fp: u32,
    nh: u64,
    audited: bool,
    pass2: bool,
    /// the reason /6 gave (written when the replay re-maps the pair)
    base: u8,
    r1: (usize, usize),
    r2: (usize, usize),
    s1: (usize, usize),
    s2: (usize, usize),
}

impl DefRec {
    fn shift(mut self, d: usize) -> DefRec {
        for r in [&mut self.r1, &mut self.r2, &mut self.s1, &mut self.s2] {
            r.0 += d;
            r.1 += d;
        }
        self
    }
}

/// A batch of deferred pairs on its way to the replay thread, and back with a verdict per pair.
struct RBatch {
    arena: Vec<u8>,
    defs: Vec<DefRec>,
}

struct RDone {
    arena: Vec<u8>,
    defs: Vec<DefRec>,
    verdict: Vec<u8>,
    /// the original run's first-pass anchors per pair (the bucket its sample goes to)
    anchors: Vec<u32>,
}

/// What the collector keeps and writes: counts, bit sets, reasons, the ordinal file and the output
/// streams.
struct Sink {
    counts: Counts,
    remap: Bits,
    audit: Bits,
    audit_vanish: Bits,
    all_reasons: Vec<u8>,
    ord: Option<std::io::BufWriter<std::fs::File>>,
    nord: u64,
    bytes: [u64; 2],
    w1t: Option<ByteSender>,
    w2t: Option<ByteSender>,
    w3t: Option<ByteSender>,
    want_reasons: bool,
    /// deferred and reused pairs by /6's reason: local_cluster, local_duplicate, local_standing
    by_base: [[u64; 2]; 3],
    /// --deferred-sample: deferred pairs whose name hash lies below this go to the two files of
    /// their anchor bucket
    sample: Option<(u64, Vec<(std::io::BufWriter<std::fs::File>, std::io::BufWriter<std::fs::File>)>)>,
}

impl Sink {
    /// One classified batch of pairs, in order.
    fn done(&mut self, mut d: Done) -> Result<()> {
        self.counts.add(&d.counts);
        self.all_reasons.append(&mut d.reasons);
        if let Some(&(last, _, _)) = d.written.last() {
            self.remap.grow(last + 1);
            self.audit.grow(last + 1);
        }
        let mut ob: Vec<u8> = Vec::with_capacity(if self.w3t.is_some() { 8 * d.written.len() } else { 0 });
        for &o in &d.vaudit {
            self.audit_vanish.grow(o + 1);
            self.audit_vanish.set(o);
        }
        for &(o, au, fp) in &d.written {
            ensure!(o < (1u64 << 32), "more than 2^32 read pairs");
            self.remap.set(o);
            if au {
                self.audit.set(o);
            }
            if let Some(f) = self.ord.as_mut() {
                f.write_all(&(o as u32).to_le_bytes())?;
            }
            if self.w3t.is_some() {
                ob.extend_from_slice(&(o as u32).to_le_bytes());
                ob.extend_from_slice(&fp.to_le_bytes());
            }
            self.nord += 1;
        }
        // the ordinals first: tag never waits for the ordinal of a pair the aligner returned
        if let Some(t3) = &self.w3t {
            if !ob.is_empty() {
                t3.send(ob).map_err(|_| Error::new("the ordinal stream closed early"))?;
            }
        }
        if let (Some(t1), Some(t2)) = (&self.w1t, &self.w2t) {
            if !d.out1.is_empty() {
                self.bytes[0] += d.out1.len() as u64;
                self.bytes[1] += d.out2.len() as u64;
                t1.send(d.out1).map_err(|_| Error::new("the first output stream closed early"))?;
                t2.send(d.out2).map_err(|_| Error::new("the second output stream closed early"))?;
            }
        }
        Ok(())
    }

    /// A batch of deferred pairs the replay decided: the reused ones counted (audited at the rate
    /// of the local rules), the others written now with their /6 reason, in ordinal order.
    fn batch(&mut self, x: RDone) -> Result<()> {
        let (mut o1, mut o2, mut ob): (Vec<u8>, Vec<u8>, Vec<u8>) = (Vec::new(), Vec::new(), Vec::new());
        let n = x.defs.len();
        for (i, (d, &v)) in x.defs.iter().zip(x.verdict.iter()).enumerate() {
            let reuse = v == replay::V_AGREE;
            if let Some((thr, fs)) = self.sample.as_mut() {
                if d.nh < *thr {
                    let b = replay::anchor_bucket(x.anchors[i] as u64);
                    fs[b].0.write_all(&x.arena[d.r1.0..d.r1.1])?;
                    fs[b].1.write_all(&x.arena[d.r2.0..d.r2.1])?;
                    self.counts.deferred_sampled += 1;
                    self.counts.deferred_sampled_by[b] += 1;
                }
            }
            let bi = if d.base == Reason::LocalCluster as u8 { 0 } else if d.base == Reason::LocalStanding as u8 { 2 } else { 1 };
            self.by_base[bi][0] += 1;
            if reuse {
                self.by_base[bi][1] += 1;
                self.counts.reused += 1;
                self.counts.local_reused += 1;
                self.counts.local_replayed += 1;
            } else {
                match bi {
                    0 => self.counts.local_cluster += 1,
                    2 => self.counts.local_standing += 1,
                    _ => self.counts.local_dup += 1,
                }
            }
            if self.want_reasons {
                self.all_reasons[d.o as usize] = if reuse { Reason::ReusedLocal as u8 } else { d.base };
            }
            let audited = reuse && d.audited;
            if audited {
                self.counts.audited += 1;
                self.counts.audited_vanish += 1;
                self.audit_vanish.grow(d.o + 1);
                self.audit_vanish.set(d.o);
            }
            if !reuse || audited {
                ensure!(d.o < (1u64 << 32), "more than 2^32 read pairs");
                self.counts.remap_sum = self.counts.remap_sum.wrapping_add(d.nh);
                self.remap.grow(d.o + 1);
                self.audit.grow(d.o + 1);
                self.remap.set(d.o);
                if audited {
                    self.audit.set(d.o);
                }
                if let Some(f) = self.ord.as_mut() {
                    f.write_all(&(d.o as u32).to_le_bytes())?;
                }
                if self.w3t.is_some() {
                    ob.extend_from_slice(&(d.o as u32).to_le_bytes());
                    ob.extend_from_slice(&d.fp.to_le_bytes());
                }
                self.nord += 1;
                if self.w1t.is_some() {
                    o1.extend_from_slice(&x.arena[d.r1.0..d.r1.1]);
                    o2.extend_from_slice(&x.arena[d.r2.0..d.r2.1]);
                }
            }
            if o1.len() >= 4 << 20 || ob.len() >= 1 << 20 || (i + 1 == n && (!ob.is_empty() || !o1.is_empty())) {
                if let Some(t3) = &self.w3t {
                    if !ob.is_empty() {
                        t3.send(std::mem::take(&mut ob)).map_err(|_| Error::new("the ordinal stream closed early"))?;
                    }
                }
                if let (Some(t1), Some(t2)) = (&self.w1t, &self.w2t) {
                    if !o1.is_empty() {
                        self.bytes[0] += o1.len() as u64;
                        self.bytes[1] += o2.len() as u64;
                        t1.send(std::mem::take(&mut o1)).map_err(|_| Error::new("the first output stream closed early"))?;
                        t2.send(std::mem::take(&mut o2)).map_err(|_| Error::new("the second output stream closed early"))?;
                    }
                }
            }
        }
        Ok(())
    }
}

/// minimap2's name of the FASTQ record starting at `start`: the header's first word, without a
/// trailing "/D" (D a digit) when it is at least three bytes long (bseq.h mm_qname_len).
fn mm_qname(b: &[u8], start: usize) -> &[u8] {
    let h = start + 1; // after '@'
    let mut e = h;
    while e < b.len() && !matches!(b[e], b' ' | b'\t' | b'\n' | b'\r') {
        e += 1;
    }
    let w = &b[h.min(e)..e];
    let l = w.len();
    if l >= 3 && w[l - 1].is_ascii_digit() && w[l - 2] == b'/' {
        &w[..l - 2]
    } else {
        w
    }
}

/// minimap2's name of the last FASTQ record (four lines) of a batch buffer; empty when there is none.
fn last_mm_qname(b: &[u8]) -> &[u8] {
    if b.is_empty() {
        return &[];
    }
    // the last record starts after the fifth newline from the end (the buffer ends with one)
    let mut k = 0;
    let mut i = b.len();
    while i > 0 {
        i -= 1;
        if b[i] == b'\n' {
            k += 1;
            if k == 5 {
                return mm_qname(b, i + 1);
            }
        }
    }
    mm_qname(b, 0)
}

/// The unkeyed BLAKE2b-64 of the read names (`name_hash`).
static NAME_KEY: std::sync::OnceLock<crate::hash::B2Key> = std::sync::OnceLock::new();

fn work(ctx: &Ctx, job: Job, sk: &mut Sketcher, r1: &mut Vec<Rec>, r2: &mut Vec<Rec>, cand: &mut Vec<u64>, info: &mut Vec<u32>, vpos: &mut Vec<u64>, lbuf: &mut Vec<u64>) -> Result<Done> {
    parse_records(&job.b1, "r1", job.first, r1)?;
    parse_records(&job.b2, "r2", job.first, r2)?;
    ensure!(r1.len() == r2.len(), "the read files have different numbers of records near pair {}", job.first + 1);
    let mut c = Counts::default();
    let mut out1 = Vec::new();
    let mut out2 = Vec::new();
    let mut written = Vec::new();
    let mut reasons = Vec::new();
    let mut vaudit = Vec::new();
    let mut defs: Vec<DefRec> = Vec::new();
    let mut def_buf: Vec<u8> = Vec::new();
    let mut fpos = 0usize;
    let mut ft = Foot::default();
    // 5.10: the pairs' name hashes (BLAKE2b-64) and audit hashes (keyed), four at a time
    let names: Vec<&[u8]> = r1.iter().map(|x| &job.b1[x.name.0..x.name.1]).collect();
    let mut nhs: Vec<u64> = Vec::new();
    NAME_KEY.get_or_init(crate::hash::B2Key::unkeyed).hash64_all(&names, &mut nhs);
    let mut ahs: Vec<u64> = Vec::new();
    if ctx.audit_threshold > 0 || ctx.audit_threshold_vanish > 0 {
        ctx.audit_b2.hash64_all(&names, &mut ahs);
    }
    drop(names);
    for (i, (x, y)) in r1.iter().zip(r2.iter()).enumerate() {
        if ctx.foot {
            crate::foot::decode_v(&job.foot, &mut fpos, &mut ft, ctx.foot_v2).map_err(|e| Error::new(format!("pair {}: {}", job.first + i as u64 + 1, e.msg)))?;
        }
        let o = job.first + i as u64;
        {
            // 5.9: minimap2 maps consecutive reads of one name (mm_qname_same) as one fragment, so two
            // adjacent pairs of one name would be mapped together in full recomputation, which
            // gl1-seq does not model: refused, whatever the rule
            let before: &[u8] = if i == 0 { &job.prev_name } else { mm_qname(&job.b2, r2[i - 1].start) };
            let this = mm_qname(&job.b1, x.start);
            if !before.is_empty() && before == this {
                return Err(Error::new(format!(
                    "pairs {} and {} share the read name {}: minimap2 maps consecutive reads of one name as one fragment, \
                     which gl1-seq does not model; give every pair its own name",
                    o, o + 1, String::from_utf8_lossy(this))));
            }
        }
        let nm = &job.b1[x.name.0..x.name.1];
        if nm != &job.b2[y.name.0..y.name.1] {
            return Err(Error::new(format!("pair {}: the two files name it {} and {}", o + 1, String::from_utf8_lossy(nm), String::from_utf8_lossy(&job.b2[y.name.0..y.name.1]))));
        }
        let nh = nhs[i];
        debug_assert_eq!(nh, name_hash(nm));
        if let Some(n) = &ctx.names {
            ensure!((o as usize) < n.fp.len(), "pair {} is beyond the {} pairs of the original analysis", o + 1, n.fp.len());
            if n.fp[o as usize] != name_fp(nm) {
                return Err(Error::new(format!("pair {} ({}) is not the pair the original analysis mapped there: the read files are not the same files in the same order", o + 1, String::from_utf8_lossy(nm))));
            }
        }
        c.pairs += 1;
        c.all_sum = c.all_sum.wrapping_add(nh);
        let mut local_moved = false;
        let reason = if let Some(sel) = &ctx.select {
            if sel.get(o) {
                Reason::Selected
            } else {
                Reason::Reused
            }
        } else {
            cand.clear();
            info.clear();
            let s1 = &job.b1[x.seq.0..x.seq.1];
            let s2 = &job.b2[y.seq.0..y.seq.1];
            if ctx.debug_kmers {
                sk.all_kmers(s1, cand);
                sk.all_kmers(s2, cand);
            } else if ctx.zone_rule == ZoneRule::Local6 {
                // the strands minimap2 sketches, with each candidate's segment, strand and position
                sk.pair_instances(s1, s2, cand, info);
            } else {
                // the strands minimap2 sketches: read 1 as given, read 2 reverse-complemented
                sk.pair_candidates(s1, s2, cand);
            }
            c.candidates += cand.len() as u64;
            let r = decide(ctx, cand, info, o, vpos, lbuf, [s1.len(), s2.len()], if ctx.foot { Some(&ft) } else { None })?;
            if ctx.diagnose && ctx.zone_rule == ZoneRule::Local6 && matches!(r, Reason::LocalCluster | Reason::LocalDup | Reason::LocalStanding | Reason::Deferred | Reason::DeferredCluster | Reason::DeferredStanding) {
                let rd = match r {
                    Reason::DeferredCluster => Reason::LocalCluster,
                    Reason::DeferredStanding => Reason::LocalStanding,
                    x => x,
                };
                diagnose6(ctx, cand, info, [s1.len(), s2.len()], o, if ctx.foot { Some(&ft) } else { None }, rd, &mut c.diag);
            }
            match r {
                Reason::ReusedLocalTies => {
                    c.local_ties_ordered += 1;
                    Reason::ReusedLocal
                }
                Reason::ReusedLocalMoved => {
                    c.local_moved += 1;
                    local_moved = true;
                    Reason::ReusedTieFree
                }
                _ => r,
            }
        };
        if matches!(reason, Reason::Deferred | Reason::DeferredCluster | Reason::DeferredStanding) {
            // §2.9, §2.10: decided by the replay thread, from minimap2's seed merge (and chaining) in both runs
            c.deferred += 1;
            if ctx.want_reasons {
                reasons.push(reason as u8);
            }
            let report = ctx.foot && ft.report && !ctx.unreported.as_ref().map(|b| b.get(o)).unwrap_or(false);
            let base = def_buf.len();
            def_buf.extend_from_slice(&job.b1[x.start..x.end]);
            let mid = def_buf.len();
            def_buf.extend_from_slice(&job.b2[y.start..y.end]);
            defs.push(DefRec {
                o,
                fp: name_fp(nm),
                nh,
                audited: ctx.audit_threshold_vanish > 0 && ahs[i] < ctx.audit_threshold_vanish,
                pass2: !report || ft.flags & HT_RECHAIN != 0,
                base: match reason {
                    Reason::DeferredCluster => Reason::LocalCluster as u8,
                    Reason::DeferredStanding => Reason::LocalStanding as u8,
                    _ => Reason::LocalDup as u8,
                },
                r1: (base, mid),
                r2: (mid, def_buf.len()),
                s1: (base + x.seq.0 - x.start, base + x.seq.1 - x.start),
                s2: (mid + y.seq.0 - y.start, mid + y.seq.1 - y.start),
            });
            continue;
        }
        match reason {
            Reason::Reused | Reason::ReusedTieFree => {}
            Reason::ReusedVanish => c.vanish_reused += 1,
            Reason::Many => c.many += 1,
            Reason::Block => c.zone += 1,
            Reason::ReusedIsolated => c.vanish_isolated += 1,
            Reason::VanishAbsent => c.vanish_absent += 1,
            Reason::VanishStatus => c.vanish_status += 1,
            Reason::VanishSel => c.vanish_sel += 1,
            Reason::VanishMoved => c.vanish_moved += 1,
            Reason::VanishTie => c.vanish_tie += 1,
            Reason::VanishFoot => c.vanish_foot += 1,
            Reason::Moved => c.moved += 1,
            Reason::Tie => c.tie += 1,
            Reason::Selected => c.selected += 1,
            Reason::ReusedLocal => c.local_reused += 1,
            Reason::LocalCluster => c.local_cluster += 1,
            Reason::LocalStanding => c.local_standing += 1,
            Reason::LocalDup => c.local_dup += 1,
            Reason::LocalLong => c.local_long += 1,
            Reason::ReusedLocalFoot => c.local_foot += 1,
            Reason::LocalSeam => c.local_seam += 1,
            Reason::ReusedLocalTies => unreachable!("written as reused_local"),
            Reason::ReusedLocalMoved => unreachable!("written as reused_tie_free"),
            Reason::Deferred | Reason::DeferredCluster | Reason::DeferredStanding => unreachable!("decided by the replay"),
        }
        if ctx.want_reasons {
            reasons.push(reason as u8);
        }
        let remap = reason.remap();
        let vanish_reused = local_moved || matches!(reason, Reason::ReusedVanish | Reason::ReusedIsolated | Reason::ReusedLocal | Reason::ReusedLocalFoot);
        let thr = if vanish_reused { ctx.audit_threshold_vanish } else { ctx.audit_threshold };
        let audited = !remap && thr > 0 && ahs[i] < thr;
        if audited && vanish_reused {
            c.audited_vanish += 1;
            vaudit.push(o);
        }
        if !remap {
            c.reused += 1;
        }
        if remap || audited {
            if audited {
                c.audited += 1;
            }
            c.remap_sum = c.remap_sum.wrapping_add(nh);
            out1.extend_from_slice(&job.b1[x.start..x.end]);
            out2.extend_from_slice(&job.b2[y.start..y.end]);
            written.push((o, audited, name_fp(nm)));
        }
    }
    if ctx.foot && job.foot_whole {
        ensure!(fpos == job.foot.len(), "pairs {}-{}: the footprint block holds more pairs than the reads", job.first + 1, job.first + r1.len() as u64);
    }
    Ok(Done { seq: job.seq, out1, out2, written, vaudit, reasons, counts: c, defs, def_buf })
}

/// The tie bits of pair `o` from the original mapping (`TIE_NO_REPORT` without a tie file, and for
/// a pair an earlier update of a chain re-mapped, 5.11: its records are stock minimap2's on a later
/// reference, and the original run's report says nothing about ties among them, DESIGN §2.6).
fn tie_bits(ctx: &Ctx, o: u64) -> Result<u16> {
    if ctx.unreported.as_ref().map(|b| b.get(o)).unwrap_or(false) {
        return Ok(TIE_NO_REPORT);
    }
    match &ctx.ties {
        None => Ok(TIE_NO_REPORT),
        Some(t) => match t.v.get(o as usize) {
            Some(&b) => Ok(b),
            None => Err(Error::new(format!("pair {} has no entry in the tie file", o + 1))),
        },
    }
}

/// Reuse or re-map one pair from its candidate minimizers (DESIGN §2.1, §2.5).
fn decide(ctx: &Ctx, cand: &[u64], info: &[u32], o: u64, vpos: &mut Vec<u64>, lbuf: &mut Vec<u64>, lens: [usize; 2], foot: Option<&Foot>) -> Result<Reason> {
    let qlen = lens[0].max(lens[1]);
    if !ctx.debug_kmers && cand.len() > ctx.max_q {
        return Ok(Reason::Many);
    }
    let moved_hit = || ctx.rule != Rule::None && cand.iter().any(|&h| ctx.moved.contains(h));
    let mut base = Reason::Reused;
    match ctx.zone_rule {
        ZoneRule::Block => {
            if cand.iter().any(|&h| ctx.block.contains(h)) {
                return Ok(Reason::Block);
            }
        }
        ZoneRule::Vanish => {
            if cand.iter().any(|&h| ctx.near.contains(h)) {
                return Ok(Reason::Block);
            }
            let vm = ctx.vanish.as_ref().expect("a vanish map");
            if cand.iter().any(|&h| vm.keys.contains(h)) {
                return vanish(ctx, cand, o, vpos, foot, vm, moved_hit());
            }
        }
        ZoneRule::Local => {
            let zm = ctx.zmap.as_ref().expect("a zone map");
            if cand.iter().any(|&h| zm.keys.contains(h)) {
                let r = local(ctx, cand, o, foot, zm, qlen, lbuf)?;
                if r == Reason::LocalCluster && !moved_hit() && local_footprint(ctx, cand, o, foot, zm) {
                    return Ok(Reason::ReusedLocalFoot);
                }
                if r != Reason::ReusedLocal {
                    return Ok(r);
                }
                base = Reason::ReusedLocal;
            }
        }
        ZoneRule::Local6 => {
            let zm = ctx.zmap.as_ref().expect("a zone map");
            if cand.iter().any(|&h| zm.keys.contains(h)) {
                let moved = moved_hit();
                let r = local6(ctx, cand, info, lens, o, foot, zm, moved, lbuf)?;
                if r == Reason::LocalCluster && !moved && foot_untied(ctx, o, foot) && local_footprint(ctx, cand, o, foot, zm)
                    && clean_removal(ctx, cand, info, lens, o, foot, zm, lbuf) {
                    return Ok(Reason::ReusedLocalFoot);
                }
                if ctx.chains && !moved && matches!(r, Reason::LocalCluster | Reason::LocalDup) && !(ctx.replay_prefilter && foot_reads_change(ctx, o, foot, lens)) {
                    // §2.10: what /6 cannot decide from the zone map and the report, the replay of
                    // minimap2's seed merge, chaining and chain_post decides (local_standing stays
                    // re-mapped: a seed whose standing changes changes rep_len, or the seeds kept)
                    return Ok(if r == Reason::LocalCluster { Reason::DeferredCluster } else { Reason::Deferred });
                }
                if r != Reason::ReusedLocal && r != Reason::ReusedLocalTies {
                    return Ok(r);
                }
                if moved {
                    // §2.8, the moving case: the moving rule, then the distances between anchors
                    return match ctx.rule {
                        Rule::Stationary => Ok(Reason::Moved),
                        _ if tie_bits(ctx, o)? & ctx.tie_mask != 0 => Ok(Reason::Tie),
                        _ if !seam_clear(ctx, cand, info, lens, o, foot, zm, lbuf) => Ok(Reason::LocalSeam),
                        _ => Ok(Reason::ReusedLocalMoved),
                    };
                }
                base = r;
            }
        }
    }
    if moved_hit() {
        return match ctx.rule {
            Rule::Stationary => Ok(Reason::Moved),
            _ => {
                if tie_bits(ctx, o)? & ctx.tie_mask != 0 {
                    Ok(Reason::Tie)
                } else {
                    Ok(Reason::ReusedTieFree)
                }
            }
        };
    }
    Ok(base)
}

/// §2.7 (align/minimap2-sr/5): a pair with a candidate stored in a zone of either index. With D the
/// reach of one of its alignments around an anchor (2 x the longer read + minimap2's band + the
/// minimizer window context 2(w + k)), an occurrence of a candidate at most D from a change is
/// *inner*. The pair is reused when
///
/// 1. every candidate whose occurrence list changed has positions in both indexes and keeps its
///    standing in each seed filter that ran (mid_occ in the first pass, the per-streak ranking by
///    count when the report shows one or there is no report, max_occ in the re-chaining pass when
///    it ran or there is no report);
/// 2. while a list changes, no two anchors can meet at one reference position (report bit, or no
///    candidate hash twice among the pair's candidates when there is no report);
/// 3. in each index, no inner zone occurrence lies within minimap2's chaining distance (800) of
///    another zone occurrence of a candidate (an occurrence counted once per time its hash is a
///    candidate: mates' anchors at one position can chain).
///
/// Then no chain of either run holds an inner anchor (a chain links anchors at most 800 apart, and
/// every occurrence within 800 of an inner one lies in a zone, W = 2,000 >= D + 800), so every chain
/// is made of outer anchors that both runs store alike, its alignment reads no changed base, and
/// the inner anchors are lone ones that score below min_chain_score.
fn local(ctx: &Ctx, cand: &[u64], o: u64, foot: Option<&Foot>, zm: &ZMap, qlen: usize, lbuf: &mut Vec<u64>) -> Result<Reason> {
    let d1 = 2 * qlen as u64 + SR_BW + 2 * (ctx.w + ctx.k) as u64;
    if d1 + SR_MAX_DIST > ctx.window {
        return Ok(Reason::LocalLong);
    }
    let report = match foot {
        Some(f) => f.report && !ctx.unreported.as_ref().map(|b| b.get(o)).unwrap_or(false),
        None => false,
    };
    let bits = if report { foot.map(|f| f.flags).unwrap_or(0) } else { 0 };
    let any_changed = match standing(ctx, cand, zm, report, bits) {
        Ok(x) => x,
        Err(r) => return Ok(r),
    };
    if any_changed {
        let dup = if report {
            bits & HT_DUP_ANCHORS != 0
        } else {
            lbuf.clear();
            lbuf.extend_from_slice(cand);
            lbuf.sort_unstable();
            lbuf.windows(2).any(|w| w[0] == w[1])
        };
        if dup {
            return Ok(Reason::LocalDup);
        }
    }
    for old in [true, false] {
        lbuf.clear();
        for &h in cand {
            if let Some((e, ro, rn)) = zm.get(h) {
                if report && filtered(ctx, e, bits) {
                    continue; // never an anchor in either run
                }
                for i in if old { ro } else { rn } {
                    lbuf.push(zm.pos(i) << 1 | (zm.dist(i) as u64 <= d1) as u64);
                }
            }
        }
        if lbuf.len() < 2 {
            continue;
        }
        lbuf.sort_unstable();
        for i in 0..lbuf.len() {
            if lbuf[i] & 1 == 0 {
                continue;
            }
            let p = lbuf[i] >> 1;
            let near = |q: u64| q >> 32 == p >> 32 && q.abs_diff(p) <= SR_MAX_DIST;
            if (i > 0 && near(lbuf[i - 1] >> 1)) || (i + 1 < lbuf.len() && near(lbuf[i + 1] >> 1)) {
                return Ok(Reason::LocalCluster);
            }
        }
    }
    Ok(Reason::ReusedLocal)
}

/// §2.7 condition 1 (shared by /6): every candidate whose occurrence list changed keeps its standing
/// in each seed filter that may run. Returns whether some candidate's list changed, or the reason to
/// re-map.
fn standing(ctx: &Ctx, cand: &[u64], zm: &ZMap, report: bool, bits: u16) -> std::result::Result<bool, Reason> {
    let mut any_changed = false;
    for &h in cand {
        if let Some(e) = zm.entry(h) {
            if !e.changed() {
                continue;
            }
            any_changed = true;
            let (a, b) = (e.n_old, e.n_new);
            if a == 0 || b == 0 {
                return Err(Reason::LocalStanding); // dropped from one run's seed list: streaks change
            }
            if (a <= ctx.mid_occ) != (b <= ctx.mid_occ) {
                return Err(Reason::LocalStanding);
            }
            if a > ctx.mid_occ && a != b {
                // frequent in both: filtered in the first pass unless a streak ranks seeds by count
                let ranked = !report || bits & HT_SELECT != 0;
                if ranked && !(a > MAX_MAX_OCC && b > MAX_MAX_OCC) {
                    return Err(Reason::LocalStanding);
                }
            }
            let rechain = !report || bits & HT_RECHAIN != 0;
            if rechain && (a <= MAX_OCC) != (b <= MAX_OCC) {
                return Err(Reason::LocalStanding);
            }
        }
    }
    Ok(any_changed)
}

/// §2.8 (align/minimap2-sr/6): a pair with a candidate stored in a zone of either index, decided on
/// anchors. A candidate *instance* (its hash, segment, strand z and the k-mer's last base q in that
/// segment) and a zone position of its hash (position word with strand s) make an anchor of strand
/// z ^ s. With u query bases before the k-mer and v after it on the strand the alignment reads (the
/// segment, or its reverse complement for strand 1), the alignment of any chain that holds the
/// anchor reads at most `sr_reach(u)` reference bases before the k-mer and `sr_reach(v)` after it
/// (mm_align1). The anchor is *inner* when its position is not kept in place (removed, added) or a
/// change lies within that window. The pair is reused when
///
/// 1. every candidate whose occurrence list changed keeps its standing (as /5);
/// 2. while a list changes, minimap2's heap orders every tie as before: with an ht5 report (and no
///    candidate in a moved piece), each chaining pass's last tie lies before the divergence
///    predecessor of every changed candidate the pass may keep; with an ht4 report, no tie (bit
///    32); without a report, no hash twice on one strand among the candidates;
/// 3. in each index, no inner anchor has another anchor of the same strand on its sequence within
///    the pair's chaining distance X = max(max_frag_len - qlen_sum, max_gap, bw), counting every
///    instance of every candidate (a position with two instances of one strand is two anchors at one
///    position) and leaving out seeds every pass that runs filters.
///
/// Then every inner anchor is alone in mg_lchain_dp (no window holds it, it holds none; alone it
/// scores its span, k = 21 < min_chain_score), so every chain consists of anchors whose windows hold
/// no change, present in both runs alike, and every alignment reads the same bases.
fn local6(ctx: &Ctx, cand: &[u64], info: &[u32], lens: [usize; 2], o: u64, foot: Option<&Foot>, zm: &ZMap, moved: bool, lbuf: &mut Vec<u64>) -> Result<Reason> {
    ensure!(zm.v2 && zm.unstable, "classify: align/minimap2-sr/6 needs the zone map of gl1seq prep 5.1.0 (GL1ZMAP2 with unstable positions flagged): re-run prep");
    debug_assert_eq!(cand.len(), info.len());
    let k = ctx.k as u64;
    let qsum = (lens[0] + lens[1]) as u64;
    // mg_lchain_dp's max_dist_x: max_frag_len - qlen_sum, at least max_gap (mm_map_frag), at least bw
    let reach_x = SR_MAX_FRAG.saturating_sub(qsum).max(SR_MAX_GAP).max(SR_BW);
    // every anchor within reach_x of an inner one must lie in a zone (W from every change): an inner
    // anchor lies within its alignment window (less than 2 L) of a change, or within the minimizer
    // context 2(w + k) of one
    let lmax = lens[0].max(lens[1]) as u64;
    if reach_x + 2 * lmax + 2 * (ctx.w as u64 + k) > ctx.window {
        return Ok(Reason::LocalLong);
    }
    let report = match foot {
        Some(f) => f.report && !ctx.unreported.as_ref().map(|b| b.get(o)).unwrap_or(false),
        None => false,
    };
    let bits = if report { foot.map(|f| f.flags).unwrap_or(0) } else { 0 };
    let any_changed = match standing(ctx, cand, zm, report, bits) {
        Ok(x) => x,
        Err(r) => return Ok(r),
    };
    let mut ordered_ties = false;
    // /7 (§2.9): a pair whose ties this cannot order is replayed after the read pass, when the rest
    // of /6 holds (it does not hold a hash stored in a moved piece, whose lists the replay cannot
    // derive); a pair that fails condition 3 as well stays local_duplicate
    let mut defer = false;
    if any_changed {
        let ok = match foot {
            Some(f) if report && f.ht5 && !moved => {
                let ok = ht5_ties_ordered(ctx, cand, zm, f, bits);
                ordered_ties = ok && (f.tie[0].is_some() || f.tie[1].is_some());
                ok
            }
            _ if report => bits & HT_DUP_ANCHORS == 0,
            _ => {
                // no report: two anchors at one position need one hash twice on one strand
                lbuf.clear();
                lbuf.extend(cand.iter().zip(info.iter()).map(|(&h, &i)| h << 1 | ((i >> 30) & 1) as u64));
                lbuf.sort_unstable();
                !lbuf.windows(2).any(|w| w[0] == w[1])
            }
        };
        if !ok {
            if !ctx.replay || moved {
                return Ok(Reason::LocalDup);
            }
            defer = true;
        }
    }
    let cluster = if defer { Reason::LocalDup } else { Reason::LocalCluster };
    for old in [true, false] {
        lbuf.clear();
        for (j, &h) in cand.iter().enumerate() {
            let (e, ro, rn) = match zm.get(h) {
                Some(x) => x,
                None => continue,
            };
            if report && filtered(ctx, e, bits) {
                continue; // never an anchor in either run
            }
            let inf = info[j];
            let seg = (inf >> 31) as usize;
            let z = ((inf >> 30) & 1) as u64;
            let q = (inf & 0x3fff_ffff) as u64;
            let l = lens[seg] as u64;
            debug_assert!(q + 1 >= k && q < l);
            // query bases before and after the k-mer on the segment's own strand
            let (before, after) = (sr_reach(q + 1 - k), sr_reach(l - 1 - q));
            for i in if old { ro } else { rn } {
                let r = zm.r[i];
                let rev = (r & 1) ^ z;
                // on the reverse strand the alignment reads the reverse complement: what lies after
                // the k-mer in the segment lies before it on the reference
                let (wl, wr) = if rev == 0 { (before, after) } else { (after, before) };
                let inner = zm.pf[i] & P_INNER != 0 || (zm.dl[i] as u64) < wl || (zm.dr[i] as u64) < wr;
                let rid = r >> 32;
                if rid >= 1 << 30 {
                    return Ok(cluster); // beyond the key's room: re-mapped
                }
                lbuf.push(rid << 34 | rev << 33 | r_last(r) << 1 | inner as u64);
            }
        }
        if lbuf.len() < 2 {
            continue;
        }
        lbuf.sort_unstable();
        for i in 0..lbuf.len() {
            if lbuf[i] & 1 == 0 {
                continue;
            }
            let key = lbuf[i] >> 1; // sequence << 33 | strand << 32 | position
            let near = |x: u64| {
                let y = x >> 1;
                y >> 32 == key >> 32 && (y & 0xffff_ffff).abs_diff(key & 0xffff_ffff) <= reach_x
            };
            if (i > 0 && near(lbuf[i - 1])) || (i + 1 < lbuf.len() && near(lbuf[i + 1])) {
                return Ok(cluster);
            }
        }
    }
    Ok(if defer {
        Reason::Deferred
    } else if ordered_ties {
        Reason::ReusedLocalTies
    } else {
        Reason::ReusedLocal
    })
}

/// §2.8, the footprint case of /6: besides /5's conditions (no added position, a current report,
/// no kept chain and not the re-chaining test's chain in an old zone, bits 32768, 8192 and 16384
/// clear), no anchor the update keeps lies within the pair's chaining distance of an anchor it
/// removes, on the same strand of the same sequence (old index; the new run's anchors are the old
/// run's less the removed ones). No window of a kept anchor then holds a removed one, so every kept
/// anchor's score, predecessor, skip count and window cap are as before, and chains split into
/// chains of removed anchors, which the report shows were dropped, and chains of kept anchors, which
/// are the same. (/5 asked only that kept chains lie outside the zones, reading "a chain in a zone
/// loses anchors, its score can only fall"; mg_lchain_dp's skip heuristic, max_skip, can raise a
/// score when a removed anchor no longer marks another's predecessor, so /6 asks for this instead.)
fn clean_removal(ctx: &Ctx, cand: &[u64], info: &[u32], lens: [usize; 2], o: u64, foot: Option<&Foot>, zm: &ZMap, lbuf: &mut Vec<u64>) -> bool {
    let _ = o;
    let report = foot.map(|f| f.report).unwrap_or(false);
    let bits = if report { foot.map(|f| f.flags).unwrap_or(0) } else { 0 };
    let qsum = (lens[0] + lens[1]) as u64;
    let reach_x = SR_MAX_FRAG.saturating_sub(qsum).max(SR_MAX_GAP).max(SR_BW);
    lbuf.clear();
    for (j, &h) in cand.iter().enumerate() {
        let (e, ro, _) = match zm.get(h) {
            Some(x) => x,
            None => continue,
        };
        if report && filtered(ctx, e, bits) {
            continue;
        }
        let z = ((info[j] >> 30) & 1) as u64;
        for i in ro {
            let r = zm.r[i];
            let rid = r >> 32;
            if rid >= 1 << 30 {
                return false;
            }
            // removed: an old position with no stable image (a kept position over a change, which a
            // piece copied whole while another piece's seam falls inside it, is kept)
            let removed = zm.pf[i] & P_UNSTABLE != 0;
            lbuf.push(rid << 34 | ((r & 1) ^ z) << 33 | r_last(r) << 1 | removed as u64);
        }
    }
    lbuf.sort_unstable();
    // each removed anchor against the nearest kept anchor of its strand and sequence on each side
    let near = |a: u64, b: u64| (a >> 1) >> 32 == (b >> 1) >> 32 && ((a >> 1) & 0xffff_ffff).abs_diff((b >> 1) & 0xffff_ffff) <= reach_x;
    let mut last_kept: Option<u64> = None;
    for &x in lbuf.iter() {
        if x & 1 == 0 {
            last_kept = Some(x);
        } else if last_kept.map(|k| near(k, x)).unwrap_or(false) {
            return false;
        }
    }
    let mut next_kept: Option<u64> = None;
    for &x in lbuf.iter().rev() {
        if x & 1 == 0 {
            next_kept = Some(x);
        } else if next_kept.map(|k| near(k, x)).unwrap_or(false) {
            return false;
        }
    }
    true
}

/// §2.8, the footprint case: no group of anchors at one position that is not alone (with a gsq-ht5
/// report: no tie position in either pass; with ht4: bit 32 clear). Chains of the original run then
/// start at distinct positions, so compact_a's order of them does not depend on its sort's
/// stability (§2.5, 3, as `/4`'s condition 2 gives).
fn foot_untied(ctx: &Ctx, o: u64, foot: Option<&Foot>) -> bool {
    match foot {
        Some(f) if f.report && !ctx.unreported.as_ref().map(|b| b.get(o)).unwrap_or(false) => {
            if f.ht5 {
                f.tie[0].is_none() && f.tie[1].is_none()
            } else {
                f.flags & HT_DUP_ANCHORS == 0
            }
        }
        _ => false,
    }
}

/// The largest right distance a seam check stores (12 bits); S is smaller.
const SEAM_CAP: u64 = 4096;

/// §2.8, the moving case. A pair with a candidate in a moved piece is translated through its pieces
/// (tie-free rule, Proposition 21), which keeps a distance between two positions only when no piece
/// boundary lies between them. minimap2 compares distances between a pair's anchors and regions:
/// mg_lchain_dp links anchors at most X apart; mm_select_sub_multi compares chains whose spans
/// together are shorter than L0 + L1 + X; mm_pair pairs regions at most X apart, and a region reaches
/// at most sr_reach(L - k) beyond the k-mer of its end anchor (mm_align1). Two anchors whose
/// distance one of these reads lie at most S = max(L0 + L1 + X, X + k + 2 sr_reach(Lmax - k)) apart,
/// so the pair is translated only when, in each index, no change (a piece boundary, a base no piece
/// copies) lies between two of its outer anchors on one sequence (of either strand) at most S
/// apart. Inner anchors are alone (condition 3): they hold no chain and no region. Both anchors of
/// such a span lie within S of the change, inside the zones, so the zone map holds them.
fn seam_clear(ctx: &Ctx, cand: &[u64], info: &[u32], lens: [usize; 2], o: u64, foot: Option<&Foot>, zm: &ZMap, lbuf: &mut Vec<u64>) -> bool {
    let k = ctx.k as u64;
    let qsum = (lens[0] + lens[1]) as u64;
    let reach_x = SR_MAX_FRAG.saturating_sub(qsum).max(SR_MAX_GAP).max(SR_BW);
    let lmax = lens[0].max(lens[1]) as u64;
    let span = (qsum + reach_x).max(reach_x + k + 2 * sr_reach(lmax.saturating_sub(k)));
    if span + k > ctx.window || span >= SEAM_CAP {
        return false; // longer than the zones cover: re-mapped
    }
    let report = match foot {
        Some(f) => f.report && !ctx.unreported.as_ref().map(|b| b.get(o)).unwrap_or(false),
        None => false,
    };
    let bits = if report { foot.map(|f| f.flags).unwrap_or(0) } else { 0 };
    for old in [true, false] {
        lbuf.clear();
        for (j, &h) in cand.iter().enumerate() {
            let (e, ro, rn) = match zm.get(h) {
                Some(x) => x,
                None => continue,
            };
            if report && filtered(ctx, e, bits) {
                continue; // never an anchor in either run
            }
            let inf = info[j];
            let seg = (inf >> 31) as usize;
            let z = ((inf >> 30) & 1) as u64;
            let q = (inf & 0x3fff_ffff) as u64;
            let l = lens[seg] as u64;
            let (before, after) = (sr_reach(q + 1 - k), sr_reach(l - 1 - q));
            for i in if old { ro.clone() } else { rn.clone() } {
                let r = zm.r[i];
                let rev = (r & 1) ^ z;
                let (wl, wr) = if rev == 0 { (before, after) } else { (after, before) };
                if zm.pf[i] & P_INNER != 0 || (zm.dl[i] as u64) < wl || (zm.dr[i] as u64) < wr {
                    continue; // inner: alone, in no chain and no region
                }
                let rid = r >> 32;
                if rid >= 1 << 21 {
                    return false; // beyond the key's room: re-mapped
                }
                lbuf.push(rid << 43 | r_last(r) << 12 | (zm.dr[i] as u64).min(SEAM_CAP - 1));
            }
        }
        lbuf.sort_unstable();
        for i in 0..lbuf.len() {
            let (rid, last, dr) = (lbuf[i] >> 43, lbuf[i] >> 12 & 0x7fff_ffff, lbuf[i] & (SEAM_CAP - 1));
            if dr >= span {
                continue; // no change within S on its right
            }
            // the change on its right starts at last + 1 + dr: an anchor at or past it, within S
            for &y in &lbuf[i + 1..] {
                let (rj, lj) = (y >> 43, y >> 12 & 0x7fff_ffff);
                if rj != rid || lj - last > span {
                    break;
                }
                if lj - last > dr {
                    return false;
                }
            }
        }
    }
    true
}

/// `classify --diagnose` (align/minimap2-sr/6): the condition that sent each re-mapped pair there,
/// counted by name in classify.json's "diagnostics". It changes no decision. For `local_cluster`:
/// the first inner anchor that is not alone (in which index, of which kind: unstable, a stable
/// k-mer over a change, or a change within its alignment window; its neighbour inner or outer, at
/// which distance, of the same hash or not), and every condition of the footprint case that fails
/// (`foot.fails.*`, `foot.only.*` when it is the only one, `foot.mask.*` for each combination). For
/// `local_duplicate`: the report kind, and with ht5 the first pass whose tie is not before the
/// divergence predecessor, with where the tie lies from it. For `local_standing`: the filter.
const DIAG_NAMES: &[&str] = &[
    "cluster.pairs", "cluster.run_old", "cluster.run_new", "cluster.inner_unstable", "cluster.inner_over_change", "cluster.inner_window",
    "cluster.neighbour_inner", "cluster.neighbour_outer", "cluster.neighbour_same_position", "cluster.neighbour_1_150", "cluster.neighbour_over_150",
    "cluster.neighbour_same_hash", "cluster.unstable_with_inner", "cluster.unstable_with_outer", "cluster.over_change_with_inner",
    "cluster.over_change_with_outer", "cluster.window_with_inner", "cluster.window_with_outer", "cluster.sequence_beyond_key",
    "foot.fails.moved", "foot.fails.tie", "foot.fails.no_current_report", "foot.fails.order_bits", "foot.fails.added_position",
    "foot.fails.best_chain_in_zone", "foot.fails.kept_chain_in_zone", "foot.fails.kept_beside_removed",
    "foot.only.moved", "foot.only.tie", "foot.only.no_current_report", "foot.only.order_bits", "foot.only.added_position",
    "foot.only.best_chain_in_zone", "foot.only.kept_chain_in_zone", "foot.only.kept_beside_removed",
    "dup.pairs", "dup.no_report", "dup.ht4_bit32", "dup.moved", "dup.pass1", "dup.pass2", "dup.predecessor_at_start",
    "dup.tie_later_sequence", "dup.tie_0_300_after", "dup.tie_300_1k_after", "dup.tie_1k_10k_after", "dup.tie_10k_1m_after", "dup.tie_over_1m_after",
    "standing.pairs", "standing.dropped_from_a_run", "standing.mid_occ", "standing.ranked_by_count", "standing.max_occ",
    "dup.deferred", "dup.cluster",
    "foot.order.regs_sort", "foot.order.stale_parent", "foot.order.z_paths",
    "foot.only_order.regs_sort", "foot.only_order.stale_parent", "foot.only_order.z_paths",
];
const DIAG_MASKS: usize = 96; // foot.mask.* counters start here, after the named ones
const _: () = assert!(DIAG_NAMES.len() <= DIAG_MASKS);
const FOOT_CONDS: [&str; 8] = ["moved", "tie", "no_current_report", "order_bits", "added_position", "best_chain_in_zone", "kept_chain_in_zone", "kept_beside_removed"];

fn diag_bump(d: &mut Vec<u64>, i: usize) {
    if d.len() <= i {
        d.resize(i + 1, 0);
    }
    d[i] += 1;
}

fn diag_ix(name: &str) -> usize {
    DIAG_NAMES.iter().position(|&n| n == name).expect("a diagnostic name")
}

fn diag_json(d: &[u64]) -> J {
    let mut out = J::obj();
    for (i, &x) in d.iter().enumerate() {
        if x == 0 {
            continue;
        }
        if i < DIAG_NAMES.len() {
            out.set(DIAG_NAMES[i], x);
        } else if i >= DIAG_MASKS {
            let m = i - DIAG_MASKS;
            let names: Vec<&str> = (0..8).filter(|b| m >> b & 1 != 0).map(|b| FOOT_CONDS[b]).collect();
            out.set(&format!("foot.mask.{}", names.join("+")), x);
        }
    }
    out
}

fn diagnose6(ctx: &Ctx, cand: &[u64], info: &[u32], lens: [usize; 2], o: u64, foot: Option<&Foot>, r: Reason, d: &mut Vec<u64>) {
    let zm = match ctx.zmap.as_ref() {
        Some(z) => z,
        None => return,
    };
    let k = ctx.k as u64;
    let qsum = (lens[0] + lens[1]) as u64;
    let reach_x = SR_MAX_FRAG.saturating_sub(qsum).max(SR_MAX_GAP).max(SR_BW);
    let report = match foot {
        Some(f) => f.report && !ctx.unreported.as_ref().map(|b| b.get(o)).unwrap_or(false),
        None => false,
    };
    let bits = if report { foot.map(|f| f.flags).unwrap_or(0) } else { 0 };
    let moved = ctx.rule != Rule::None && cand.iter().any(|&h| ctx.moved.contains(h));
    let mut bump = |name: &str| diag_bump(d, diag_ix(name));
    match r {
        Reason::LocalStanding => {
            bump("standing.pairs");
            for &h in cand {
                let e = match zm.entry(h) {
                    Some(e) if e.changed() => e,
                    _ => continue,
                };
                let (a, b) = (e.n_old, e.n_new);
                let name = if a == 0 || b == 0 {
                    "standing.dropped_from_a_run"
                } else if (a <= ctx.mid_occ) != (b <= ctx.mid_occ) {
                    "standing.mid_occ"
                } else if a > ctx.mid_occ && a != b && (!report || bits & HT_SELECT != 0) && !(a > MAX_MAX_OCC && b > MAX_MAX_OCC) {
                    "standing.ranked_by_count"
                } else if (!report || bits & HT_RECHAIN != 0) && (a <= MAX_OCC) != (b <= MAX_OCC) {
                    "standing.max_occ"
                } else {
                    continue;
                };
                bump(name);
                break;
            }
        }
        Reason::LocalDup | Reason::Deferred => {
            // a deferred pair counts here as /6 decided it; classify.json's "replay" says how many
            // the replay reused
            bump("dup.pairs");
            if r == Reason::Deferred {
                bump("dup.deferred");
            } else if ctx.replay && !moved {
                bump("dup.cluster");
            }
            match foot {
                Some(f) if report && f.ht5 && !moved => {
                    for pass in 0..2 {
                        if pass == 1 && bits & HT_RECHAIN == 0 {
                            continue;
                        }
                        let t = match f.tie[pass] {
                            None => continue,
                            Some(t) => (t.0 as u64) << 32 | t.1 as u64,
                        };
                        let mut div = u64::MAX;
                        for &h in cand {
                            let e = match zm.entry(h) {
                                Some(e) if e.changed() => e,
                                _ => continue,
                            };
                            let lo = e.n_old.min(e.n_new);
                            let kept = if pass == 0 { lo <= ctx.mid_occ || (bits & HT_SELECT != 0 && lo <= MAX_MAX_OCC) } else { lo <= MAX_OCC };
                            if !kept {
                                continue;
                            }
                            let p = match e.rprev {
                                RPREV_UNCHANGED => continue,
                                RPREV_START => 0,
                                x => r_key(x),
                            };
                            div = div.min(p);
                        }
                        if t >= div {
                            bump(if pass == 0 { "dup.pass1" } else { "dup.pass2" });
                            let name = if div == 0 {
                                "dup.predecessor_at_start"
                            } else if t >> 32 != div >> 32 {
                                "dup.tie_later_sequence"
                            } else {
                                match (t & 0xffff_ffff) - (div & 0xffff_ffff) {
                                    0..=300 => "dup.tie_0_300_after",
                                    301..=1000 => "dup.tie_300_1k_after",
                                    1001..=10000 => "dup.tie_1k_10k_after",
                                    10001..=1_000_000 => "dup.tie_10k_1m_after",
                                    _ => "dup.tie_over_1m_after",
                                }
                            };
                            bump(name);
                            break;
                        }
                    }
                }
                Some(f) if report && f.ht5 => bump("dup.moved"),
                _ if report => bump("dup.ht4_bit32"),
                _ => bump("dup.no_report"),
            }
        }
        Reason::LocalCluster => {
            bump("cluster.pairs");
            // the first inner anchor that is not alone, as local6 finds it
            let mut found = false;
            for old in [true, false] {
                let mut ent: Vec<(u64, u8, usize)> = Vec::new(); // (rid << 33 | rev << 32 | last, kind (0 outer, 1 unstable, 2 over a change, 3 window), candidate)
                for (j, &h) in cand.iter().enumerate() {
                    let (e, ro, rn) = match zm.get(h) {
                        Some(x) => x,
                        None => continue,
                    };
                    if report && filtered(ctx, e, bits) {
                        continue;
                    }
                    let inf = info[j];
                    let seg = (inf >> 31) as usize;
                    let z = ((inf >> 30) & 1) as u64;
                    let q = (inf & 0x3fff_ffff) as u64;
                    let l = lens[seg] as u64;
                    let (before, after) = (sr_reach(q + 1 - k), sr_reach(l - 1 - q));
                    for i in if old { ro.clone() } else { rn.clone() } {
                        let rw = zm.r[i];
                        let rev = (rw & 1) ^ z;
                        let (wl, wr) = if rev == 0 { (before, after) } else { (after, before) };
                        let kind = if zm.pf[i] & P_UNSTABLE != 0 {
                            1
                        } else if zm.pf[i] & P_INNER != 0 {
                            2
                        } else if (zm.dl[i] as u64) < wl || (zm.dr[i] as u64) < wr {
                            3
                        } else {
                            0
                        };
                        let rid = rw >> 32;
                        if rid >= 1 << 30 {
                            bump("cluster.sequence_beyond_key");
                            found = true;
                            break;
                        }
                        ent.push((rid << 33 | rev << 32 | r_last(rw), kind, j));
                    }
                    if found {
                        break;
                    }
                }
                if found {
                    break;
                }
                ent.sort_unstable();
                for i in 0..ent.len() {
                    if ent[i].1 == 0 {
                        continue;
                    }
                    let key = ent[i].0;
                    let near = |y: u64| y >> 32 == key >> 32 && (y & 0xffff_ffff).abs_diff(key & 0xffff_ffff) <= reach_x;
                    let nb = if i > 0 && near(ent[i - 1].0) { Some(i - 1) } else if i + 1 < ent.len() && near(ent[i + 1].0) { Some(i + 1) } else { None };
                    if let Some(n) = nb {
                        bump(if old { "cluster.run_old" } else { "cluster.run_new" });
                        let (kn, ki) = (ent[n].1 != 0, ent[i].1);
                        bump(["", "cluster.inner_unstable", "cluster.inner_over_change", "cluster.inner_window"][ki as usize]);
                        bump(if kn { "cluster.neighbour_inner" } else { "cluster.neighbour_outer" });
                        let dist = (ent[n].0 & 0xffff_ffff).abs_diff(key & 0xffff_ffff);
                        bump(if dist == 0 { "cluster.neighbour_same_position" } else if dist <= 150 { "cluster.neighbour_1_150" } else { "cluster.neighbour_over_150" });
                        if cand[ent[n].2] == cand[ent[i].2] {
                            bump("cluster.neighbour_same_hash");
                        }
                        bump(match (ki, kn) {
                            (1, true) => "cluster.unstable_with_inner",
                            (1, false) => "cluster.unstable_with_outer",
                            (2, true) => "cluster.over_change_with_inner",
                            (2, false) => "cluster.over_change_with_outer",
                            (_, true) => "cluster.window_with_inner",
                            _ => "cluster.window_with_outer",
                        });
                        found = true;
                        break;
                    }
                }
                if found {
                    break;
                }
            }
            // every condition of the footprint case that fails
            let mut mask = 0usize;
            if moved {
                mask |= 1;
            }
            if !foot_untied(ctx, o, foot) {
                mask |= 2;
            }
            match foot {
                Some(f) if report => {
                    if f.flags & (HT_Z_PATHS | HT_REGS_SORT | HT_STALE_PARENT) != 0 {
                        mask |= 8;
                    }
                    if cand.iter().any(|&h| zm.entry(h).map(|x| x.added()).unwrap_or(false)) {
                        mask |= 16;
                    }
                    let clear = |iv: &(u32, u32, u32)| match ctx.old_zones.get(iv.0 as usize) {
                        Some(z) => !z.overlaps(iv.1 as u64, iv.2 as u64),
                        None => false,
                    };
                    if !f.best.iter().all(clear) {
                        mask |= 32;
                    }
                    if !f.kept.iter().all(clear) {
                        mask |= 64;
                    }
                    let mut lb = Vec::new();
                    if !clean_removal(ctx, cand, info, lens, o, foot, zm, &mut lb) {
                        mask |= 128;
                    }
                }
                _ => mask |= 4,
            }
            for b in 0..8 {
                if mask >> b & 1 != 0 {
                    bump(&format!("foot.fails.{}", FOOT_CONDS[b]));
                    if mask == 1 << b {
                        bump(&format!("foot.only.{}", FOOT_CONDS[b]));
                    }
                }
            }
            // the order conditions one by one (the ht tag's bits 8192, 16384 and 32768)
            if mask & 8 != 0 {
                let fl = foot.map(|f| f.flags).unwrap_or(0);
                for (bit, name) in [(HT_REGS_SORT, "regs_sort"), (HT_STALE_PARENT, "stale_parent"), (HT_Z_PATHS, "z_paths")] {
                    if fl & bit != 0 {
                        bump(&format!("foot.order.{}", name));
                        if mask == 8 {
                            bump(&format!("foot.only_order.{}", name));
                        }
                    }
                }
            }
            diag_bump(d, DIAG_MASKS + mask);
        }
        _ => {}
    }
}

/// §2.8 condition 2 with a gsq-ht5 report: minimap2's heap (`collect_seed_hits_heap`) pops
/// occurrences in the order of their position words and orders two seeds' equal words by its own
/// state. Both runs hold the same seeds in the same order with the same lists except the changed
/// ones (condition 1), so the heap does the same until it pops the predecessor of a changed list's
/// first difference; every tie it pops before that is ordered as in the original run. So each pass
/// that ran must have its last tie strictly before the smallest divergence predecessor among the
/// changed candidates that pass may keep (mid_occ, or max_max_occ when bit 4096 shows a selection by
/// count, in the first pass; max_occ in the re-chaining pass).
fn ht5_ties_ordered(ctx: &Ctx, cand: &[u64], zm: &ZMap, f: &Foot, bits: u16) -> bool {
    for pass in 0..2 {
        if pass == 1 && bits & HT_RECHAIN == 0 {
            continue;
        }
        let t = match f.tie[pass] {
            None => continue,
            Some(t) => (t.0 as u64) << 32 | t.1 as u64,
        };
        let mut div = u64::MAX;
        for &h in cand {
            let e = match zm.entry(h) {
                Some(e) if e.changed() => e,
                _ => continue,
            };
            let lo = e.n_old.min(e.n_new);
            let kept = if pass == 0 { lo <= ctx.mid_occ || (bits & HT_SELECT != 0 && lo <= MAX_MAX_OCC) } else { lo <= MAX_OCC };
            if !kept {
                continue;
            }
            let p = match e.rprev {
                RPREV_UNCHANGED => continue,
                RPREV_START => 0,
                x => r_key(x),
            };
            div = div.min(p);
        }
        if t >= div {
            return false;
        }
    }
    true
}

/// A seed every pass that runs filters, in both runs (conditions 1 of §2.7 hold): above mid_occ in
/// both and not ranked by count in the first pass (or above max_max_occ), and the re-chaining pass
/// did not run (or it is above max_occ in both). Its occurrences never become anchors.
fn filtered(ctx: &Ctx, e: &crate::zmap::ZEntry, bits: u16) -> bool {
    let lo = e.n_old.min(e.n_new);
    let first = lo > ctx.mid_occ && (bits & HT_SELECT == 0 || lo > MAX_MAX_OCC);
    let again = bits & HT_RECHAIN == 0 || lo > MAX_OCC;
    first && again
}

/// §2.7, the footprint case: a pair whose zone occurrences cluster, when the update adds no anchor
/// for any of its candidates (no new zone position that is not the image of an old one) and the
/// original mapping's report is present and current, with no kept chain and not the re-chaining
/// test's chain overlapping an old zone, and none of the order conditions (bits 32768, 8192, 16384)
/// set. Every chain of the new run is then a chain of the original run less some anchors (the
/// removed ones), so a chain in a zone scores no more than it did and stays dropped, as §2.5 shows
/// for removed anchors alone; the kept chains lie outside the zones, more than chaining distance
/// from every removed anchor, and are the same.
fn local_footprint(ctx: &Ctx, cand: &[u64], o: u64, foot: Option<&Foot>, zm: &ZMap) -> bool {
    let f = match foot {
        Some(f) => f,
        None => return false,
    };
    let stale = ctx.unreported.as_ref().map(|b| b.get(o)).unwrap_or(false);
    if !f.report || stale || f.flags & (HT_Z_PATHS | HT_REGS_SORT | HT_STALE_PARENT) != 0 {
        return false;
    }
    if cand.iter().any(|&h| zm.entry(h).map(|x| x.added()).unwrap_or(false)) {
        return false;
    }
    let clear = |iv: &(u32, u32, u32)| match ctx.old_zones.get(iv.0 as usize) {
        Some(z) => !z.overlaps(iv.1 as u64, iv.2 as u64),
        None => false,
    };
    f.best.iter().all(clear) && f.kept.iter().all(clear)
}

/// §2.10's footprint filter: a current report shows a region that went on to alignment in the
/// original run (chain_post's, `[rs, re)` from its first anchor to its last) with a change where one
/// of its reads' alignments can read: within the reach of a read's bases (`sr_reach(L - k)`) of
/// either end, up to one read's length plus the band inside it. A change in the gap between the
/// mates is read by no alignment. The replay would almost always find an inner anchor in such a
/// region; the pair is re-mapped without one (a filter of work only: it never makes a pair reused).
fn foot_reads_change(ctx: &Ctx, o: u64, foot: Option<&Foot>, lens: [usize; 2]) -> bool {
    let f = match foot {
        Some(f) => f,
        None => return false,
    };
    if !f.report || ctx.unreported.as_ref().map(|b| b.get(o)).unwrap_or(false) {
        return false;
    }
    let l = lens[0].max(lens[1]) as u64;
    let reach = sr_reach(l.saturating_sub(ctx.k as u64));
    let read = l + SR_BW;
    f.kept.iter().any(|&(rid, rs, re)| match ctx.old_changes.get(rid as usize) {
        Some(c) => {
            let (rs, re) = (rs as u64, re as u64);
            c.overlaps(rs.saturating_sub(reach), (rs + read).min(re) + reach) || c.overlaps(re.saturating_sub(read).max(rs).saturating_sub(reach), re + reach)
        }
        None => false,
    })
}

/// §2.5: a pair whose candidates include minimizers the old index stores in an old zone (V) and
/// none the new index stores in a new zone. In the new run its seeds keep their counts' standing
/// and its anchors are the old ones less those in old zones; those form clusters no other anchor
/// comes within chaining distance of. The pair is reused when the clusters cannot have mattered:
/// either no chain that went on to alignment (nor the re-chaining test's chain) lies in an old zone
/// and no unstable sort or stale read could order the rest differently (footprint), or no two
/// removed anchors lie within chaining distance, so none of them enters a chain (isolation).
fn vanish(ctx: &Ctx, cand: &[u64], o: u64, vpos: &mut Vec<u64>, foot: Option<&Foot>, vm: &VMap, moved: bool) -> Result<Reason> {
    if moved {
        return Ok(Reason::VanishMoved); // a move as well: re-mapped (conservative)
    }
    let f = foot.expect("the vanish rule reads footprints");
    let stale = ctx.unreported.as_ref().map(|b| b.get(o)).unwrap_or(false);
    if !f.report || stale {
        return Ok(Reason::VanishTie);
    }
    let bits = f.flags;
    let rechain = bits & HT_RECHAIN != 0;
    let select = bits & HT_SELECT != 0;
    for &h in cand.iter() {
        if let Some((e, _)) = vm.get(h) {
            if e.n_new == 0 {
                return Ok(Reason::VanishAbsent); // dropped from the seed list: other seeds' streaks change
            }
            if e.n_old > ctx.mid_occ {
                if e.n_new <= ctx.mid_occ {
                    return Ok(Reason::VanishStatus); // frequent before, not after: streaks change
                }
                if select && !(e.n_old > MAX_MAX_OCC && e.n_new > MAX_MAX_OCC) {
                    return Ok(Reason::VanishSel); // the per-streak heap ranks seeds by count
                }
            }
            if rechain && e.n_old > MAX_OCC {
                return Ok(Reason::VanishStatus); // filtered before, kept after in the re-chaining pass
            }
        }
    }
    if bits & HT_DUP_ANCHORS != 0 {
        return Ok(Reason::VanishTie); // the merge of occurrence lists orders equal positions by other loci
    }
    if bits & (HT_Z_PATHS | HT_REGS_SORT | HT_STALE_PARENT) == 0 {
        let clear = |iv: &(u32, u32, u32)| match ctx.old_zones.get(iv.0 as usize) {
            Some(z) => !z.overlaps(iv.1 as u64, iv.2 as u64),
            None => false,
        };
        if f.best.iter().all(clear) && f.kept.iter().all(clear) {
            return Ok(Reason::ReusedVanish);
        }
    }
    // isolation: the removed anchors of seeds kept in a pass that ran (a frequent seed is filtered
    // in the first pass, and kept in the re-chaining pass)
    vpos.clear();
    for &h in cand.iter() {
        if let Some((e, pos)) = vm.get(h) {
            if e.n_old <= ctx.mid_occ || rechain {
                vpos.extend_from_slice(pos);
            }
        }
    }
    vpos.sort_unstable();
    if vpos.windows(2).any(|w| w[0] >> 32 == w[1] >> 32 && (w[1] & 0xffff_ffff) - (w[0] & 0xffff_ffff) < ctx.vanish_dist) {
        return Ok(Reason::VanishFoot);
    }
    Ok(Reason::ReusedIsolated)
}

/// One output stream on its own thread. A FIFO is written batch by batch with no buffer of its
/// own: the aligner reads one record of r1, then one of r2, and tag waits for the ordinal of every
/// record the aligner returns, so a batch held back in a writer's buffer while another stream blocks
/// would stop all three processes for good. A regular file is written through a buffer.
pub(crate) fn writer<I: IntoIterator<Item = Vec<u8>> + Send + 'static>(path: String, rx: I) -> std::thread::JoinHandle<Result<u64>> {
    std::thread::spawn(move || -> Result<u64> {
        use std::os::unix::fs::FileTypeExt;
        let fifo = std::fs::metadata(&path).map(|m| m.file_type().is_fifo()).unwrap_or(false);
        let f = std::fs::OpenOptions::new().write(true).create(true).truncate(!fifo).open(&path).map_err(|e| Error::new(format!("cannot open {} for writing: {}", path, e)))?;
        let mut w: Box<dyn Write> = if fifo { Box::new(f) } else { Box::new(std::io::BufWriter::with_capacity(1 << 20, f)) };
        let mut n = 0u64;
        for buf in rx {
            w.write_all(&buf).map_err(|e| Error::new(format!("writing {}: {} (did the aligner stop?)", path, e)))?;
            n += buf.len() as u64;
        }
        w.flush().map_err(|e| Error::new(format!("writing {}: {}", path, e)))?;
        Ok(n)
    })
}

/// Where classify reads the pairs: two FASTQ files, or (5.11) the original analysis' alignment
/// and its ordinal sidecar (alnreads.rs), which give the same pairs in the same order.
enum PairSource {
    Fastq(FqFile, FqFile),
    Alignment(crate::alnreads::AlnPairs),
}

impl PairSource {
    /// The next `want` pairs as r1 and r2 FASTQ text, and their number (none at the end).
    fn take(&mut self, want: usize, r1p: &str, r2p: &str) -> Result<(Vec<u8>, Vec<u8>, usize)> {
        match self {
            PairSource::Fastq(f1, f2) => {
                let (b1, n1) = f1.take(want)?;
                let (b2, n2) = f2.take(if n1 == 0 { 1 } else { n1 })?;
                if n1 == 0 {
                    ensure!(n2 == 0, "{} has more records than {}", r2p, r1p);
                } else {
                    ensure!(n2 == n1, "{} has fewer records than {}", r2p, r1p);
                }
                Ok((b1, b2, n1))
            }
            PairSource::Alignment(x) => x.take(want),
        }
    }
}

pub fn main(a: &Args) -> Result<()> {
    let clock = Clock::start();
    let r1o = a.opt("r1");
    let r2o = a.opt("r2");
    let reads_bam = a.opt("reads-bam");
    let reads_ord = a.opt("reads-ord");
    let reads_tmp = a.opt("reads-tmp");
    let mut reads_digest = a.opt("reads-digest");
    let reads_suffix = a.opt("reads-suffix");
    // 5.11: the record of the reads the original analysis mapped (gl1seq reads-digest --report):
    // FASTQ files are checked by their own digests, an alignment's pairs by the reads digest
    let expect_reads = match a.opt("expect-reads") {
        Some(p) => {
            let j = J::parse(&crate::util::read_all(&p)?)?;
            ensure!(j.req("format")?.as_str()? == "gl1seq-reads-digest/2" && j.req("whole")?.as_bool()?, "classify: {} is not the record of a whole read set (gl1seq reads-digest --report)", p);
            Some((p, j))
        }
        None => None,
    };
    if let (Some((_, j)), true, true) = (&expect_reads, reads_digest.is_none(), reads_bam.is_some()) {
        reads_digest = Some(j.req("digest")?.as_str()?.to_string());
    }
    ensure!(r1o.is_some() == r2o.is_some() && reads_bam.is_some() == reads_ord.is_some() && r1o.is_some() != reads_bam.is_some(),
            "classify: give the pairs as --r1 and --r2 (FASTQ files), or as --reads-bam and --reads-ord (the original analysis' BAM and its ordinal sidecar)");
    ensure!(reads_bam.is_some() || (reads_tmp.is_none() && reads_digest.is_none() && reads_suffix.is_none()),
            "classify: --reads-tmp, --reads-digest and --reads-suffix go with --reads-bam (FASTQ files are checked with --expect-reads)");
    // what the read names ended with in the FASTQ files (the BAM holds them without): the
    // aligner's choice among equal hits depends on the name as it stood (alnreads.rs)
    let name_suffix = if reads_bam.is_some() {
        crate::alnreads::name_suffixes(reads_suffix.as_deref(), expect_reads.as_ref().map(|(p, j)| (p.as_str(), j)))?
    } else {
        [Vec::new(), Vec::new()]
    };
    let r1p = r1o.clone().unwrap_or_else(|| reads_bam.clone().unwrap_or_default());
    let r2p = r2o.clone().unwrap_or_else(|| reads_ord.clone().unwrap_or_default());
    let out = a.req("out")?;
    let threads = crate::util::threads(a)?;
    let fifo_buffer: usize = (a.num("fifo-buffer-mb", 64u64)? as usize).max(1) << 20;
    let first: u64 = a.num("first", 0)?;
    let no_output = a.flag("no-output") || first > 0;
    let debug_kmers = a.flag("debug-kmers");
    let diagnose = a.flag("diagnose");
    let select = a.opt("select").map(|p| Bits::load(&p)).transpose()?;
    let rule = match a.opt("rule").as_deref() {
        None | Some("none") => Rule::None,
        Some("stationary") => Rule::Stationary,
        Some("tie-free") => Rule::TieFree,
        Some(x) => bail!("classify: unknown rule {}", x),
    };
    let ties = a.opt("ties").map(|p| Ties::load(&p)).transpose()?;
    // the tie report bits that matter when coordinates move (pipeline.TIE_MASK_HASH / TIE_MASK_ALL)
    let tie_mask: u16 = a.num("tie-mask", 1 | 2 | 4 | 8 | 16 | 64 | 256 | 512 | 32 | 128 | 1024)?;
    let names = a.opt("names").map(|p| NameFps::load(&p)).transpose()?;
    let audit_fraction: f64 = a.num("audit-fraction", 0.0)?;
    let audit_vanish_fraction: f64 = a.num("audit-vanish-fraction", audit_fraction)?;
    let audit_key = from_hex(&a.opt("audit-key").unwrap_or_default())?;
    let max_q: usize = a.num("max-q", 1000)?;
    let (zone_rule, replay_rule, chains_rule) = match a.opt("zone-rule").as_deref() {
        None | Some("block") => (ZoneRule::Block, false, false),
        Some("vanish") => (ZoneRule::Vanish, false, false),
        Some("local5") => (ZoneRule::Local, false, false),
        Some("local6") => (ZoneRule::Local6, false, false),
        Some("local") | Some("local7") => (ZoneRule::Local6, true, false),
        Some("local8") => (ZoneRule::Local6, false, true),
        Some(x) => bail!("classify: unknown zone rule {}", x),
    };
    let old_mmi_arg = a.opt("old-mmi");
    let replay_batch_pairs: usize = a.num("replay-batch", 500_000)?;
    let deferred_sample: f64 = a.num("deferred-sample", 0.0)?;
    let replay_max_anchors: u64 = a.num("replay-max-anchors", 0)?;
    let replay_prefilter = !a.flag("no-replay-prefilter");
    let mid_occ: u32 = a.num("mid-occ", 1000)?;
    let fifo1 = a.opt("fifo1");
    let fifo2 = a.opt("fifo2");
    let ord_fifo = a.opt("ord-fifo");
    let plan_path = a.opt("plan");
    let prep = a.opt("prep");
    let block_keys = a.opt("block-keys");
    let reasons_path = a.opt("reasons");
    let foot_path = a.opt("foot");
    let unreported = a.opt("unreported").map(|p| Bits::load(&p)).transpose()?;
    a.finish()?;
    ensure!((0.0..1.0).contains(&audit_fraction) && (0.0..1.0).contains(&audit_vanish_fraction), "classify: audit fractions must lie in [0, 1)");
    ensure!((0.0..1.0).contains(&deferred_sample), "classify: --deferred-sample must lie in [0, 1)");
    ensure!((audit_fraction == 0.0 && audit_vanish_fraction == 0.0) || !audit_key.is_empty(), "classify: an audit needs --audit-key");
    ensure!(rule != Rule::TieFree || ties.is_some(), "classify: the tie-free rule needs --ties");
    std::fs::create_dir_all(&out)?;
    ensure!(zone_rule == ZoneRule::Block || (select.is_none() && !debug_kmers), "classify: --zone-rule vanish needs a plan and a prep");
    ensure!(zone_rule != ZoneRule::Block || foot_path.is_none(), "classify: --foot goes with --zone-rule vanish or local");
    ensure!(zone_rule != ZoneRule::Vanish || foot_path.is_some(), "classify: the vanish rule needs the footprints of the original mapping (--foot, minimap2-gsq-ht4)");
    let mut old_zones: Vec<IvSet> = Vec::new();
    let mut old_changes: Vec<IvSet> = Vec::new();
    let mut zmap: Option<ZMap> = None;
    let mut old_mmi: Option<(String, String)> = None;
    let (k, w, block, moved, near, vanish, vanish_dist, plan_sha) = if select.is_some() {
        (21, 11, HSet::new(Vec::new(), 42), HSet::new(Vec::new(), 42), HSet::new(Vec::new(), 42), None, 0, String::new())
    } else if debug_kmers {
        let bk = block_keys.ok_or_else(|| Error::new("classify: --debug-kmers needs --block-keys"))?;
        (21, 11, HSet::load(&bk)?, HSet::new(Vec::new(), 42), HSet::new(Vec::new(), 42), None, 0, String::new())
    } else {
        let plan = Plan::load(&plan_path.clone().ok_or_else(|| Error::new("classify: --plan is required"))?)?;
        let prep = prep.ok_or_else(|| Error::new("classify: --prep is required"))?;
        let pj = J::parse(&read_all(&format!("{}/prep.json", prep))?)?;
        ensure!(pj.req("plan_sha256")?.as_str()? == plan.sha256, "the prep in {} was made from another plan", prep);
        ensure!(plan.coordinate_preserving || rule != Rule::None, "this update moves coordinates: choose --rule stationary or tie-free");
        let (near, vanish) = if zone_rule != ZoneRule::Block {
            // a lone anchor scores its span (k) in minimap2's chaining; it must stay below the -x sr
            // min_chain_score (25) so that a lone vanished anchor never enters the backtracking (§2.5)
            ensure!(plan.k < 25, "classify: the vanish rule needs k < 25 (minimap2 -x sr min_chain_score); the plan has k = {}", plan.k);
            ensure!(crate::util::exists(&format!("{}/V.vmap", prep)), "classify: {} has no vanish map (made with --no-vanish?)", prep);
            old_zones = plan.seqs.iter().map(|q| q.old_zones.clone()).collect();
            old_changes = plan.seqs.iter().map(|q| IvSet::new(q.changed_old.clone())).collect();
            if zone_rule == ZoneRule::Local || zone_rule == ZoneRule::Local6 {
                ensure!(crate::util::exists(&format!("{}/Z.zmap", prep)), "classify: {} has no zone map: re-run gl1seq prep (4.3 or later; 5.1 for align/minimap2-sr/6)", prep);
                let z = ZMap::load(&format!("{}/Z.zmap", prep))?;
                ensure!(zone_rule != ZoneRule::Local6 || z.v2, "classify: the zone map in {} was made by gl1seq prep 4.3-5.0 (GL1ZMAP1); align/minimap2-sr/6 and /7 (--zone-rule local6, local) need prep 5.1: re-run prep, or pass --zone-rule local5", prep);
                zmap = Some(z);
                if replay_rule || chains_rule {
                    // §2.9, §2.10: the replay reads the old index the prep read; a missing or resized
                    // file is refused here, a changed one when the replay checks its SHA-256
                    let oi = pj.req("old_index")?;
                    let path = match &old_mmi_arg {
                        Some(p) => p.clone(),
                        None => oi.req("path")?.as_str()?.to_string(),
                    };
                    let sha = oi.req("sha256")?.as_str()?.to_string();
                    let bytes = oi.req("bytes")?.as_u64()?;
                    let m = std::fs::metadata(&path).map_err(|e| Error::new(format!("classify: align/minimap2-sr/7 and /8 (--zone-rule local7, local) replay minimap2's seed merge from the old index the prep read, {}: {} (pass --old-mmi PATH, or --zone-rule local6 for align/minimap2-sr/6)", path, e)))?;
                    ensure!(m.len() == bytes, "classify: {} has {} bytes, the old index the prep read had {} (pass --old-mmi with that index)", path, m.len(), bytes);
                    old_mmi = Some((path, sha));
                }
            }
            (HSet::load(&format!("{}/N.hset", prep))?, Some(VMap::load(&format!("{}/V.vmap", prep))?))
        } else {
            (HSet::new(Vec::new(), 42), None)
        };
        (plan.k, plan.w, HSet::load(&format!("{}/B.hset", prep))?, HSet::load(&format!("{}/M.hset", prep))?, near, vanish, plan.window, plan.sha256.clone())
    };
    let foot_r0 = foot_path.as_ref().map(|p| FootReader::open(p)).transpose()?;
    let foot_v2 = foot_r0.as_ref().map(|r| r.v2).unwrap_or(false);
    let ctx = Arc::new(Ctx {
        k,
        w,
        block,
        moved,
        near,
        vanish,
        zmap,
        window: vanish_dist,
        zone_rule,
        mid_occ,
        vanish_dist,
        rule,
        ties,
        tie_mask: tie_mask | 0x8000, // no tie report, or a sequence of 2^30 bases or more
        names,
        audit_b2: crate::hash::B2Key::new(&audit_key),
        audit_threshold: if audit_fraction > 0.0 { (audit_fraction * 18446744073709551616.0) as u64 } else { 0 },
        audit_threshold_vanish: if audit_vanish_fraction > 0.0 { (audit_vanish_fraction * 18446744073709551616.0) as u64 } else { 0 },
        select,
        max_q,
        debug_kmers,
        want_reasons: reasons_path.is_some(),
        foot: foot_path.is_some(),
        foot_v2,
        old_zones,
        old_changes,
        replay_prefilter,
        unreported,
        diagnose,
        replay: replay_rule,
        chains: chains_rule,
        old_mmi,
    });
    let mut foot_r = foot_r0;
    let inflaters = (threads / 5).max(1);
    let (mut src, workers) = match (&reads_bam, &reads_ord) {
        (Some(b), Some(o)) => {
            // pass 1 runs here (every primary record into the bucket files); pass 2 then formats the
            // batches on (threads / 8).clamp(1, 8) threads of its own while the workers classify
            let tmp = reads_tmp.clone().unwrap_or_else(|| format!("{}/reads.tmp", out));
            let x = crate::alnreads::AlnPairs::open(b, o, &tmp, threads, if first > 0 { Some(first) } else { None }, false, name_suffix.clone())?;
            (PairSource::Alignment(x), threads.saturating_sub((threads / 8).clamp(1, 8)).max(1))
        }
        _ => (PairSource::Fastq(FqFile::open(&r1p, inflaters)?, FqFile::open(&r2p, inflaters)?), threads.saturating_sub(2 * inflaters).max(1)),
    };
    let (job_tx, job_rx) = sync_channel::<Job>(workers * 2);
    let job_rx = Arc::new(Mutex::new(job_rx));
    let (done_tx, done_rx) = sync_channel::<Result<Done>>(workers * 2);
    let mut handles = Vec::new();
    for _ in 0..workers {
        let jr = job_rx.clone();
        let tx = done_tx.clone();
        let c = ctx.clone();
        handles.push(std::thread::spawn(move || {
            let mut sk = Sketcher::new(c.k, c.w);
            let (mut r1, mut r2, mut cand, mut info, mut vpos, mut lbuf) = (Vec::new(), Vec::new(), Vec::new(), Vec::new(), Vec::new(), Vec::new());
            loop {
                let job = { jr.lock().unwrap().recv() };
                let job = match job {
                    Ok(j) => j,
                    Err(_) => return,
                };
                let seq = job.seq;
                let r = work(&c, job, &mut sk, &mut r1, &mut r2, &mut cand, &mut info, &mut vpos, &mut lbuf).map_err(|e| Error::new(format!("batch {}: {}", seq, e.msg)));
                if tx.send(r).is_err() {
                    return;
                }
            }
        }));
    }
    drop(done_tx);
    // output writers
    ensure!(ord_fifo.is_none() || !no_output, "classify: --ord-fifo needs output");
    let (w1, w2) = if no_output {
        (None, None)
    } else {
        let p1 = fifo1.unwrap_or_else(|| format!("{}/remap_1.fq", out));
        let p2 = fifo2.unwrap_or_else(|| format!("{}/remap_2.fq", out));
        // 5.10: up to --fifo-buffer-mb (64) of each stream queued, so that the read pass goes on
        // while the aligner loads its index and reads nothing (5.9: four chunks, then every
        // classify thread waited)
        let (t1, r1) = byte_queue(fifo_buffer);
        let (t2, r2) = byte_queue(fifo_buffer);
        (Some((t1, writer(p1, r1))), Some((t2, writer(p2, r2))))
    };
    // the ordinal stream may run ahead of the reads: its reader (tag) drains it into memory
    let w3 = ord_fifo.map(|p| {
        let (t3, r3) = byte_queue(fifo_buffer / 4);
        (t3, writer(p, r3))
    });
    // §2.9, §2.10: the replay thread decides deferred pairs in batches while the read pass goes on,
    // from the old index the prep read (opened now: its bucket directory, and its SHA-256 on a thread)
    let replay_w = if ctx.replay || ctx.chains {
        let (path, sha) = ctx.old_mmi.clone().ok_or_else(|| Error::new("classify: the replay needs the old index"))?;
        let mut oi = replay::OldIndex::open(&path, &sha)?;
        ensure!(oi.w == ctx.w && oi.k == ctx.k, "{}: k = {}, w = {}, the plan has k = {}, w = {}", path, oi.k, oi.w, ctx.k, ctx.w);
        let (btx, brx) = sync_channel::<RBatch>(1);
        let (dtx, drx) = std::sync::mpsc::channel::<Result<RDone>>();
        let c = ctx.clone();
        let rthreads = threads.max(1);
        let max_anchors = replay_max_anchors;
        let h = std::thread::spawn(move || -> replay::Stats {
            let mut st = replay::Stats::default();
            let mode = if c.chains { replay::Mode::Chains } else { replay::Mode::Anchors };
            let zm = c.zmap.as_ref().expect("a zone map");
            for b in brx {
                let pend: Vec<replay::Pending> = b.defs.iter().map(|d| {
                    let nm = replay::kseq_name(&b.arena[d.r1.0..d.r1.1]);
                    replay::Pending { s1: d.s1, s2: d.s2, name: (d.r1.0 + nm.0, d.r1.0 + nm.1), pass2: d.pass2 }
                }).collect();
                let r = replay::replay_batch(&mut oi, &b.arena, &pend, mode, zm, c.mid_occ, max_anchors, rthreads, &mut st).map(|(verdict, anchors)| RDone { arena: b.arena, defs: b.defs, verdict, anchors });
                let failed = r.is_err();
                if dtx.send(r).is_err() || failed {
                    break;
                }
            }
            st
        });
        Some((btx, drx, h))
    } else {
        None
    };
    let replay_batch_pairs: usize = replay_batch_pairs.max(1);
    // the reader feeds jobs from this thread; a helper thread collects results in order
    // --deferred-sample: a share of the deferred pairs (by name hash), whatever the replay decides,
    // for timing minimap2 on them (bench/v4/dryrun_rule.py)
    let dsample: Option<(f64, String)> = if deferred_sample > 0.0 && (ctx.replay || ctx.chains) { Some((deferred_sample, format!("{}/deferred_sample", out))) } else { None };
    let dsample_c = dsample.clone();
    let collector = {
        let w1t: Option<ByteSender> = w1.as_ref().map(|x| x.0.clone());
        let w2t: Option<ByteSender> = w2.as_ref().map(|x| x.0.clone());
        let w3t: Option<ByteSender> = w3.as_ref().map(|x| x.0.clone());
        let outdir = out.clone();
        let no_out = no_output;
        let want_reasons = ctx.want_reasons;
        let (btx, drx, rh) = match replay_w {
            Some((a, b, c)) => (Some(a), Some(b), Some(c)),
            None => (None, None, None),
        };
        std::thread::spawn(move || -> Result<(Counts, Bits, Bits, u64, [u64; 2], Vec<u8>, Bits, Option<(replay::Stats, [[u64; 2]; 3])>)> {
            let mut defs: Vec<DefRec> = Vec::new();
            let mut arena: Vec<u8> = Vec::new();
            let mut pending: BTreeMap<u64, Done> = BTreeMap::new();
            let mut next = 0u64;
            let mut sk = Sink {
                counts: Counts::default(),
                remap: Bits::new(0),
                audit: Bits::new(0),
                audit_vanish: Bits::new(0),
                all_reasons: Vec::new(),
                ord: if no_out { None } else { Some(create(&format!("{}/remap.ord.tmp", outdir))?) },
                nord: 0,
                bytes: [0u64; 2],
                w1t,
                w2t,
                w3t,
                want_reasons,
                by_base: [[0u64; 2]; 3],
                sample: match &dsample_c {
                    Some((frac, path)) => {
                        let mut fs = Vec::new();
                        for b in 0..4 {
                            fs.push((create(&format!("{}.b{}_1.fq", path, b))?, create(&format!("{}.b{}_2.fq", path, b))?));
                        }
                        Some(((*frac * 18446744073709551616.0) as u64, fs))
                    }
                    None => None,
                },
            };
            if let Some(o) = sk.ord.as_mut() {
                o.write_all(b"GL1ORDS1")?;
                o.write_all(&0u64.to_le_bytes())?;
            }
            let mut err: Option<Error> = None;
            let mut in_flight = 0usize;
            for r in done_rx {
                match r {
                    Err(e) => {
                        if err.is_none() {
                            err = Some(e);
                        }
                        continue;
                    }
                    Ok(d) => {
                        pending.insert(d.seq, d);
                    }
                }
                while let Some(mut d) = pending.remove(&next) {
                    next += 1;
                    let shift = arena.len();
                    arena.append(&mut d.def_buf);
                    defs.extend(d.defs.drain(..).map(|r| r.shift(shift)));
                    sk.done(d)?;
                    if defs.len() >= replay_batch_pairs {
                        if let Some(t) = &btx {
                            t.send(RBatch { arena: std::mem::take(&mut arena), defs: std::mem::take(&mut defs) }).map_err(|_| Error::new("the replay thread stopped"))?;
                            in_flight += 1;
                        }
                    }
                }
                if let Some(rx) = &drx {
                    while let Ok(x) = rx.try_recv() {
                        in_flight -= 1;
                        sk.batch(x?)?;
                    }
                }
            }
            if let Some(e) = err {
                return Err(e);
            }
            ensure!(pending.is_empty(), "classification batches were lost");
            // the last batch, then every verdict still to come; the pairs the replay re-maps are
            // written as their batches finish, after the pairs written before them
            if let Some(t) = btx {
                if !defs.is_empty() {
                    t.send(RBatch { arena: std::mem::take(&mut arena), defs: std::mem::take(&mut defs) }).map_err(|_| Error::new("the replay thread stopped"))?;
                    in_flight += 1;
                }
                drop(t);
            }
            ensure!(defs.is_empty(), "classify: deferred pairs without a replay");
            let mut rstats = None;
            if let (Some(rx), Some(h)) = (drx, rh) {
                while in_flight > 0 {
                    let x = rx.recv().map_err(|_| Error::new("the replay thread stopped"))?;
                    in_flight -= 1;
                    sk.batch(x?)?;
                }
                drop(rx);
                let st = h.join().map_err(|_| Error::new("the replay thread failed"))?;
                rstats = Some((st, sk.by_base));
            }
            drop(arena);
            if let Some((_, fs)) = sk.sample.take() {
                for (mut f1, mut f2) in fs {
                    f1.flush()?;
                    f2.flush()?;
                }
            }
            if let Some(mut f) = sk.ord.take() {
                f.flush()?;
                drop(f);
                let p = format!("{}/remap.ord.tmp", outdir);
                let mut fh = std::fs::OpenOptions::new().write(true).open(&p)?;
                use std::io::{Seek, SeekFrom};
                fh.seek(SeekFrom::Start(8))?;
                fh.write_all(&sk.nord.to_le_bytes())?;
                drop(fh);
                std::fs::rename(&p, format!("{}/remap.ord", outdir))?;
            }
            Ok((sk.counts, sk.remap, sk.audit, sk.nord, sk.bytes, sk.all_reasons, sk.audit_vanish, rstats))
        })
    };
    let mut seq = 0u64;
    let mut ordinal = 0u64;
    let mut read_err: Option<Error> = None;
    let mut prev_name_acc: Vec<u8> = Vec::new();
    loop {
        let want = if first > 0 { ((first - ordinal) as usize).min(BATCH) } else { BATCH };
        if want == 0 {
            break;
        }
        let (b1, b2, n1) = match src.take(want, &r1p, &r2p) {
            Ok(x) => x,
            Err(e) => {
                read_err = Some(e);
                break;
            }
        };
        if n1 == 0 {
            break;
        }
        let (foot, foot_whole) = match foot_r.as_mut() {
            Some(fr) => {
                if ordinal % crate::foot::STRIDE != 0 {
                    read_err = Some(Error::new("classify: a batch does not start a footprint block"));
                    break;
                }
                match fr.next_block() {
                    Ok(b) => (b, first == 0 || (n1 as u64) == crate::foot::STRIDE),
                    Err(e) => {
                        read_err = Some(e);
                        break;
                    }
                }
            }
            None => (Vec::new(), false),
        };
        let next_prev = last_mm_qname(&b2).to_vec();
        let prev_name = std::mem::replace(&mut prev_name_acc, next_prev);
        if job_tx.send(Job { seq, first: ordinal, b1, b2, prev_name, foot, foot_whole }).is_err() {
            break;
        }
        seq += 1;
        ordinal += n1 as u64;
    }
    drop(job_tx);
    let mut worker_failed = false;
    for h in handles {
        worker_failed |= h.join().is_err();
    }
    let res = collector.join().map_err(|_| Error::new("the collector thread failed"))?;
    ensure!(!worker_failed, "a classification thread failed");
    // on an error the output streams close as this function returns (the aligner then sees a short
    // input) and the exit status reports the failure; classify.json is not written
    if let Some(e) = read_err {
        return Err(e);
    }
    let (counts, mut remap, mut audit, nord, out_bytes, all_reasons, mut audit_vanish, rstats) = res?;
    let replay_on = ctx.replay || ctx.chains;
    // every pair read was classified (a batch lost anywhere, even the last, fails the run)
    ensure!(counts.pairs == ordinal, "{} pairs were read but {} classified", ordinal, counts.pairs);
    remap.grow(ordinal);
    audit.grow(ordinal);
    audit_vanish.grow(ordinal);
    let reads_json = match src {
        PairSource::Fastq(mut f1, mut f2) => {
            let sha1 = f1.s.sha256();
            let sha2 = f2.s.sha256();
            let (raw1, raw2) = (*f1.s.raw_bytes.lock().unwrap(), *f2.s.raw_bytes.lock().unwrap());
            let mut checked = false;
            if let (Some((path, j)), true) = (&expect_reads, first == 0) {
                // the files read are the files the original analysis mapped: the same digests by
                // the same method, the same sizes and the same number of pairs
                let files = j.req("files")?;
                for (key, got, method, bytes, mine) in [("r1", &sha1, f1.s.digest_method, raw1, &r1p), ("r2", &sha2, f2.s.digest_method, raw2, &r2p)] {
                    let w = files.req(key)?;
                    let (wm, wd) = (w.req("digest_method")?.as_str()?, w.req("digest")?);
                    let wd = wd.as_str().map_err(|_| Error::new(format!("classify: {} holds no digest of {} (method {}): the read files cannot be checked", path, key, wm)))?;
                    if wm != method || got.as_deref() != Some(wd) || w.req("bytes")?.as_u64()? != bytes {
                        return Err(Error::check(format!("{} is not the read file the original analysis mapped: digest {} by {} ({} bytes), recorded {} by {} ({} bytes) in {}",
                                                        mine, got.as_deref().unwrap_or("none"), method, bytes, wd, wm, w.req("bytes")?.as_u64()?, path)));
                    }
                }
                ensure!(j.req("pairs")?.as_u64()? == ordinal, "the read files hold {} pairs, the original analysis' record {}", ordinal, j.req("pairs")?.as_u64()?);
                checked = true;
            }
            J::obj()
                .set("r1", J::obj().set("path", r1p.as_str()).set("digest", sha1.map(J::from).unwrap_or(J::Null)).set("digest_method", f1.s.digest_method).set("bytes", raw1).clone())
                .set("r2", J::obj().set("path", r2p.as_str()).set("digest", sha2.map(J::from).unwrap_or(J::Null)).set("digest_method", f2.s.digest_method).set("bytes", raw2).clone())
                .set("digest_checked", checked)
                .clone()
        }
        PairSource::Alignment(x) => {
            let d = x.digest();
            let mut j = x.finish()?;
            if let Some(want) = &reads_digest {
                // the FASTQ files' digest (gl1seq reads-digest): the alignment gave back their reads
                if want != &d {
                    return Err(Error::check(format!("the pairs given back by {} have reads digest {}, the FASTQ files {}: the alignment does not hold the reads as they were read (names that ended in /1 and /2 need their endings back: --expect-reads RECORD, or --reads-suffix /1,/2)", r1p, d, want)));
                }
                j.set("digest_checked", true);
            } else {
                j.set("digest_checked", false);
            }
            j
        }
    };
    if let Some(n) = &ctx.names {
        if first == 0 {
            ensure!(n.fp.len() as u64 == ordinal, "the read files hold {} pairs, the original analysis {}", ordinal, n.fp.len());
        }
    }
    if let Some(fr) = &foot_r {
        if first == 0 {
            ensure!(fr.pairs == ordinal, "the read files hold {} pairs, the footprint file {}", ordinal, fr.pairs);
        }
    }

    if !no_output {
        remap.save(&format!("{}/remap.bits", out))?;
        audit.save(&format!("{}/audit.bits", out))?;
        if zone_rule == ZoneRule::Vanish {
            audit_vanish.save(&format!("{}/audit_vanish.bits", out))?;
        }
    }
    if let Some(p) = &reasons_path {
        // diagnostics: "GL1RSNS1", u64 count, one reason code per pair (Reason)
        ensure!(all_reasons.len() as u64 == ordinal, "classify: {} reasons for {} pairs", all_reasons.len(), ordinal);
        let mut b = Vec::with_capacity(16 + all_reasons.len());
        b.extend_from_slice(b"GL1RSNS1");
        b.extend_from_slice(&(all_reasons.len() as u64).to_le_bytes());
        b.extend_from_slice(&all_reasons);
        crate::util::write_atomic(p, &b)?;
    }
    let w_bytes: Vec<u64> = if no_output { Vec::new() } else { out_bytes.to_vec() };
    let to_remap = counts.pairs - counts.reused;
    let mut rep = J::obj();
    rep.set("format", "gl1seq-classify/1")
        .set("semantics", if select_mode(&ctx) { "selected" } else if debug_kmers { "align/minimap2-sr/2 (debug)" } else if zone_rule == ZoneRule::Local6 && ctx.chains { "align/minimap2-sr/8" } else if zone_rule == ZoneRule::Local6 && ctx.replay { "align/minimap2-sr/7" } else if zone_rule == ZoneRule::Local6 { "align/minimap2-sr/6" } else if zone_rule == ZoneRule::Local { "align/minimap2-sr/5" } else if zone_rule == ZoneRule::Vanish { "align/minimap2-sr/4" } else { "align/minimap2-sr/3" })
        .set("zone_rule", match zone_rule {
            ZoneRule::Block => "block",
            ZoneRule::Vanish => "vanish",
            ZoneRule::Local => "local5",
            ZoneRule::Local6 if ctx.chains => "local8",
            ZoneRule::Local6 if ctx.replay => "local",
            ZoneRule::Local6 => "local6",
        })
        .set("plan_sha256", plan_sha.as_str())
        .set("rule", match rule {
            Rule::None => "none",
            Rule::Stationary => "stationary",
            Rule::TieFree => "tie-free",
        })
        .set("pairs", counts.pairs)
        .set("reused", counts.reused)
        .set("to_remap", to_remap)
        .set("fraction_reused", counts.reused as f64 / (counts.pairs.max(1)) as f64)
        .set("audited", counts.audited)
        .set("audited_vanish", counts.audited_vanish)
        .set("written", nord)
        .set("by_reason", J::obj().set("block", counts.zone).set("moved", counts.moved).set("tie", counts.tie).set("many_minimizers", counts.many).set("selected", counts.selected)
            .set("vanish_absent", counts.vanish_absent).set("vanish_status", counts.vanish_status).set("vanish_selection", counts.vanish_sel)
            .set("vanish_tie", counts.vanish_tie).set("vanish_footprint", counts.vanish_foot).set("vanish_moved", counts.vanish_moved)
            .set("local_cluster", counts.local_cluster).set("local_standing", counts.local_standing).set("local_duplicate", counts.local_dup)
            .set("local_long_read", counts.local_long).set("local_seam", counts.local_seam).clone())
        .set("vanish_reused", J::obj().set("footprint", counts.vanish_reused).set("isolated", counts.vanish_isolated).clone())
        .set("local_reused", counts.local_reused)
        .set("local_footprint_reused", counts.local_foot)
        .set("local_reused_with_ordered_ties", counts.local_ties_ordered)
        .set("local_reused_translated", counts.local_moved)
        .set("local_reused_by_replay", counts.local_replayed)
        .set("replay", match &rstats {
            _ if !replay_on => J::Null,
            None => J::obj().set("deferred", 0u64).clone(),
            Some((r, by)) => J::obj()
                .set("compares", if ctx.chains { "regions" } else { "anchors" })
                .set("deferred", counts.deferred)
                .set("reused", r.agree)
                .set("by_reason", J::obj()
                    .set("local_cluster", J::obj().set("deferred", by[0][0]).set("reused", by[0][1]).clone())
                    .set("local_duplicate", J::obj().set("deferred", by[1][0]).set("reused", by[1][1]).clone())
                    .set("local_standing", J::obj().set("deferred", by[2][0]).set("reused", by[2][1]).clone())
                    .clone())
                .set("differ_regions", r.regions)
                .set("inner_anchor", r.inner)
                .set("inner_in_original_run", r.inner_first)
                .set("dp_anchors_reused", r.dp_reused)
                .set("dp_anchors_computed", r.dp_computed)
                .set("differ_first_pass", r.differ_pass1)
                .set("differ_second_pass", r.differ_pass2)
                .set("differ_rep_len", r.rep_len)
                .set("differ_seeds", r.seeds)
                .set("removed_not_alone", r.not_alone)
                .set("list_unavailable", r.unavailable)
                .set("batches", r.batches)
                .set("hashes", r.hashes)
                .set("derived_lists", r.derived)
                .set("positions", r.positions)
                .set("old_index", ctx.old_mmi.as_ref().map(|x| J::from(x.0.as_str())).unwrap_or(J::Null))
                .set("old_index_bytes", r.index_bytes)
                .set("index_seconds", r.index_seconds)
                .set("replay_seconds", r.replay_seconds)
                .set("replay_cpu_seconds", r.replay_cpu_seconds)
                .set("sample", match &dsample {
                    Some((frac, path)) => J::obj().set("fraction", *frac).set("pairs", counts.deferred_sampled)
                        .set("buckets", J::from((0..4).map(|b| J::obj().set("anchors_from", if b == 0 { 0 } else { replay::ANCHOR_EDGES[b - 1] }).set("anchors_to", if b < 3 { J::from(replay::ANCHOR_EDGES[b]) } else { J::Null })
                            .set("pairs", counts.deferred_sampled_by[b]).set("r1", format!("{}.b{}_1.fq", path, b)).set("r2", format!("{}.b{}_2.fq", path, b)).clone()).collect::<Vec<J>>())).clone(),
                    None => J::Null,
                })
                .set("by_anchors", J::from((0..4).map(|b| J::obj().set("anchors_from", if b == 0 { 0 } else { replay::ANCHOR_EDGES[b - 1] }).set("anchors_to", if b < 3 { J::from(replay::ANCHOR_EDGES[b]) } else { J::Null })
                    .set("deferred", r.by_anchors[b][0]).set("reused", r.by_anchors[b][1]).set("replay_wall_seconds", r.by_anchors[b][2] as f64 / 1e9).clone()).collect::<Vec<J>>()))
                .set("max_anchors", replay_max_anchors)
                .set("over_max_anchors", r.heavy)
                .clone(),
        })
        .set("diagnostics", if diagnose { diag_json(&counts.diag) } else { J::Null })
        .set("footprints", foot_path.is_some())
        .set("footprint_format", if foot_path.is_none() { J::Null } else if ctx.foot_v2 { J::from("GL1FOOT2") } else { J::from("GL1FOOT1") })
        .set("candidates_per_pair", counts.candidates as f64 / (counts.pairs.max(1)) as f64)
        .set("block_set", ctx.block.len())
        .set("near_set", ctx.near.len())
        .set("vanish_set", ctx.vanish.as_ref().map(|v| v.len()).unwrap_or(0))
        .set("moved_set", ctx.moved.len())
        .set("names", J::obj().set("all", J::obj().set("count", counts.pairs).set("digest", format!("{:016x}", counts.all_sum)).clone()).set("remap", J::obj().set("count", nord).set("digest", format!("{:016x}", counts.remap_sum)).clone()).clone())
        .set("reads", reads_json)
        .set("output_bytes", J::from(w_bytes))
        .set("first", first)
        .set("audit_fraction", audit_fraction)
        .set("audit_vanish_fraction", audit_vanish_fraction)
        .set("threads", threads)
        .set("seconds", clock.s());
    if no_output {
        // the planner's estimate with a 95% Wilson interval: of a prefix (--first), or of every pair
        // read (--no-output alone; 5.11: a keyed subsample drawn across the whole input)
        let n = counts.pairs as f64;
        let p = to_remap as f64 / n.max(1.0);
        let z = 1.959964;
        let den = 1.0 + z * z / n;
        let c = (p + z * z / (2.0 * n)) / den;
        let h = z * ((p * (1.0 - p) / n + z * z / (4.0 * n * n)).sqrt()) / den;
        rep.set("estimate", J::obj().set("fraction_remap", p).set("low", (c - h).max(0.0)).set("high", (c + h).min(1.0)).clone());
    }
    crate::util::write_atomic(&format!("{}/classify.json", out), rep.pretty().as_bytes())?;
    // close the output streams together, then wait until the aligner and tag have taken them
    let ws: Vec<(ByteSender, std::thread::JoinHandle<Result<u64>>)> = [w1, w2, w3].into_iter().flatten().collect();
    let mut hs = Vec::new();
    for (t, h) in ws {
        drop(t);
        hs.push(h);
    }
    for h in hs {
        h.join().map_err(|_| Error::new("a writer thread failed"))??;
    }
    println!("{}", rep.to_string());
    Ok(())
}

fn select_mode(c: &Ctx) -> bool {
    c.select.is_some()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::foot::{HT_DUP_ANCHORS, HT_RECHAIN, HT_REGS_SORT, HT_SELECT, HT_STALE_PARENT, HT_Z_PATHS};

    #[test]
    fn minimap2_read_names() {
        // bseq.h mm_qname_len: the first word, a trailing "/D" dropped when the word has 3 bytes or more
        let b = b"@A00296:43:H:1:1565:7636:28964 1:N:0\nACGT\n+\nIIII\n@r/1\tc\nA\n+\nI\n@ab/7\nA\n+\nI\n@/1\nA\n+\nI\n";
        assert_eq!(mm_qname(b, 0), b"A00296:43:H:1:1565:7636:28964");
        let i = b.windows(4).position(|w| w == b"@r/1").unwrap();
        assert_eq!(mm_qname(b, i), b"r");
        let i = b.windows(5).position(|w| w == b"@ab/7").unwrap();
        assert_eq!(mm_qname(b, i), b"ab");
        let i = b.windows(3).position(|w| w == b"@/1").unwrap();
        assert_eq!(mm_qname(b, i), b"/1"); // two bytes: kept as it is
        assert_eq!(last_mm_qname(b), b"/1");
        assert_eq!(last_mm_qname(b"@one\r\nAC\r\n+\r\nII\r\n"), b"one");
        assert_eq!(last_mm_qname(b""), b"");
    }

    // hashes: 10 in N; 20 (n 3 -> 2, old-zone position chr0:5000), 21 (n 2 -> 1, chr0:5100),
    // 22 (n 1 -> 0), 23 (n 1500 -> 1200, chr0:9000), 24 (n 1500 -> 800), 25 (n 6000 -> 4500, chr0:20000),
    // 26 (n 4500 -> 4200, chr0:30000), 27 (n 3 -> 2, chr0:8000), 28 (n 5000 -> 3000, chr0:25000);
    // old zone chr0:[4000, 31000)
    fn ctx() -> Ctx {
        let pos = |p: u64| vec![p];
        let v = VMap::new(
            vec![(20, 3, 2, pos(5000)), (21, 2, 1, pos(5100)), (22, 1, 0, pos(5200)), (23, 1500, 1200, pos(9000)), (24, 1500, 800, pos(9100)),
                 (25, 6000, 4500, pos(20000)), (26, 4500, 4200, pos(30000)), (27, 3, 2, pos(8000)), (28, 5000, 3000, pos(25000))],
            42,
        )
        .unwrap();
        Ctx {
            k: 21,
            w: 11,
            block: HSet::new(vec![10, 20, 21, 22, 23, 24, 25, 26, 27, 28], 42),
            moved: HSet::new(vec![], 42),
            near: HSet::new(vec![10], 42),
            vanish: Some(v),
            zmap: None,
            window: 2000,
            zone_rule: ZoneRule::Vanish,
            mid_occ: 1000,
            vanish_dist: 2000,
            rule: Rule::None,
            ties: None,
            tie_mask: 0x8000,
            names: None,
            audit_b2: crate::hash::B2Key::unkeyed(),
            audit_threshold: 0,
            audit_threshold_vanish: 0,
            select: None,
            max_q: 1000,
            debug_kmers: false,
            want_reasons: false,
            foot: true,
            foot_v2: true,
            old_zones: vec![IvSet::new(vec![(4000, 31000)])],
            old_changes: vec![IvSet::new(vec![(17000, 17001)])],
            replay_prefilter: true,
            unreported: None,
            diagnose: false,
            replay: false,
            chains: false,
            old_mmi: None,
        }
    }

    fn foot(flags: u16, best: Option<(u32, u32, u32)>, kept: Vec<(u32, u32, u32)>) -> Foot {
        Foot { report: true, flags, best, best_none: false, kept, ..Default::default() }
    }

    fn d(c: &Ctx, cand: &[u64], f: &Foot) -> Reason {
        dq(c, cand, f, 150)
    }

    fn dq(c: &Ctx, cand: &[u64], f: &Foot, qlen: usize) -> Reason {
        let (mut vpos, mut lbuf) = (Vec::new(), Vec::new());
        decide(c, cand, &[], 0, &mut vpos, &mut lbuf, [qlen, qlen], Some(f)).unwrap()
    }

    /// The zone map of the local tests (positions on sequence 0; distance from the nearest change):
    /// 40 stable, outer (6000, 1500); 41 stable, inner (7000, 100); 42 stable, inner (7300, 400);
    /// 43 changed 3 -> 2, removed at (7500, 10); 44 changed 1 -> 0; 45 changed 1500 -> 900;
    /// 46 changed 1500 -> 1400; 47 changed 6000 -> 4500; 20 and 21 as in the vanish map (inner,
    /// 100 apart, changed); 48 stable, inner (12000, 5) on another sequence position far from all.
    fn local_ctx() -> Ctx {
        use crate::zmap::{ZItem, ZMap};
        let it = |hash: u64, n_old: u32, n_new: u32, changed: bool, old: Vec<(u64, u32)>, new: Vec<(u64, u32)>| {
            let added = changed && new.iter().any(|x| !old.contains(x));
            let removed = changed && old.iter().any(|x| !new.contains(x));
            let old = old.into_iter().map(|(p, d)| crate::zmap::ZPos::v1(p, d)).collect();
            let new = new.into_iter().map(|(p, d)| crate::zmap::ZPos::v1(p, d)).collect();
            ZItem { hash, n_old, n_new, changed, added, removed, rprev: if changed { RPREV_START } else { RPREV_UNCHANGED }, old, new }
        };
        let z = ZMap::new(
            vec![
                it(40, 10, 10, false, vec![(6000, 1500)], vec![(6000, 1500)]),
                it(41, 5, 5, false, vec![(7000, 100)], vec![(7000, 100)]),
                it(42, 5, 5, false, vec![(7300, 400)], vec![(7300, 400)]),
                it(43, 3, 2, true, vec![(7500, 10)], vec![]),
                it(44, 1, 0, true, vec![(9500, 0)], vec![]),
                it(45, 1500, 900, true, vec![(9600, 0)], vec![]),
                it(46, 1500, 1400, true, vec![(15000, 0)], vec![]),
                it(47, 6000, 4500, true, vec![(18000, 0)], vec![]),
                it(20, 3, 2, true, vec![(5000, 0)], vec![]),
                it(21, 2, 1, true, vec![(5100, 0)], vec![]),
                it(48, 4, 4, false, vec![(12000, 5)], vec![(12000, 5)]),
                it(49, 2, 3, true, vec![], vec![(7200, 300)]),
                it(50, 1200, 1200, false, vec![(7100, 200)], vec![(7100, 200)]),
            ],
            42,
        )
        .unwrap();
        let mut c = ctx();
        c.zone_rule = ZoneRule::Local;
        c.zmap = Some(z);
        c
    }

    #[test]
    fn local_decisions() {
        let c = local_ctx();
        let clear = foot(0, None, vec![(0, 50000, 50300)]);
        // no zone hash; a stable outer occurrence; a lone inner occurrence (stable or removed)
        assert_eq!(d(&c, &[1, 2, 3], &clear), Reason::Reused);
        assert_eq!(d(&c, &[1, 40], &clear), Reason::ReusedLocal);
        assert_eq!(d(&c, &[41], &clear), Reason::ReusedLocal);
        assert_eq!(d(&c, &[43, 40], &clear), Reason::ReusedLocal);
        // an inner occurrence with another one 300 bases away; outer ones far apart do not cluster
        assert_eq!(d(&c, &[41, 42], &foot(0, None, vec![(0, 7000, 7300)])), Reason::LocalCluster);
        assert_eq!(d(&c, &[40, 48], &clear), Reason::ReusedLocal);
        // a candidate twice: its inner position counts twice (mates' anchors at one position chain)
        assert_eq!(d(&c, &[41, 41], &foot(0, None, vec![(0, 7000, 7100)])), Reason::LocalCluster);
        assert_eq!(d(&c, &[40, 40], &clear), Reason::ReusedLocal);
        // standing of changed lists: lost; across mid_occ; ranked by count (report bit, or no report)
        assert_eq!(d(&c, &[44], &clear), Reason::LocalStanding);
        assert_eq!(d(&c, &[45], &clear), Reason::LocalStanding);
        assert_eq!(d(&c, &[46], &clear), Reason::ReusedLocal);
        assert_eq!(d(&c, &[46], &foot(HT_SELECT, None, vec![])), Reason::LocalStanding);
        assert_eq!(d(&c, &[46], &Foot::default()), Reason::LocalStanding);
        // across max_occ: matters only when the re-chaining pass runs (bit, or no report)
        assert_eq!(d(&c, &[47], &clear), Reason::ReusedLocal);
        assert_eq!(d(&c, &[47], &foot(HT_RECHAIN, None, vec![])), Reason::LocalStanding);
        // two anchors at one position while a list changes: report bit; without a report, a hash twice
        assert_eq!(d(&c, &[43], &foot(HT_DUP_ANCHORS, None, vec![])), Reason::LocalDup);
        assert_eq!(d(&c, &[43, 99, 99], &Foot::default()), Reason::LocalDup);
        assert_eq!(d(&c, &[43, 99], &Foot::default()), Reason::ReusedLocal);
        assert_eq!(d(&c, &[41, 99, 99], &Foot::default()), Reason::ReusedLocal); // no list changes
        // reads too long for the zone margin
        assert_eq!(dq(&c, &[40], &clear, 600), Reason::LocalLong);
        assert_eq!(dq(&c, &[40], &clear, 500), Reason::ReusedLocal);
        // clustered removed anchors: the footprint case reuses them when no kept chain lies in a zone
        assert_eq!(d(&c, &[20, 21], &clear), Reason::ReusedLocalFoot);
        assert_eq!(d(&c, &[20, 21], &foot(0, None, vec![(0, 4900, 5150)])), Reason::LocalCluster);
        assert_eq!(d(&c, &[20, 21], &foot(HT_Z_PATHS, None, vec![(0, 50000, 50300)])), Reason::LocalCluster);
        assert_eq!(d(&c, &[20, 21], &Foot::default()), Reason::LocalCluster); // no report: no footprint case
        // a cluster of stable inner occurrences (41, 42) with no anchor added: the footprint case
        assert_eq!(d(&c, &[41, 42], &clear), Reason::ReusedLocalFoot);
        // with an added anchor (49 gains a position next to 41) it is re-mapped
        assert_eq!(d(&c, &[41, 49], &clear), Reason::LocalCluster);
        // a frequent seed every pass filters (50: 1200 -> 1200, no ranking, no re-chaining) is not an
        // anchor, so it does not cluster; with the re-chaining pass it is
        assert_eq!(d(&c, &[41, 50], &foot(0, None, vec![(0, 4900, 5150)])), Reason::ReusedLocal);
        assert_eq!(d(&c, &[41, 50], &foot(HT_RECHAIN, None, vec![(0, 4900, 5150)])), Reason::LocalCluster);
        // a moved hash after a local reuse: the moving rule decides
        let mut c3 = local_ctx();
        c3.rule = Rule::Stationary;
        c3.moved = HSet::new(vec![5], 42);
        assert_eq!(d(&c3, &[5, 40], &clear), Reason::Moved);
        assert_eq!(d(&c3, &[40], &clear), Reason::ReusedLocal);
    }

    /// The zone map of the /6 tests (sequence 0 unless said; W = 2,000; reads of 150 unless said,
    /// so X = 800 - 300 = 500):
    /// 60 stable at 10000, strand 0, a change 300 before and 50 after its k-mer;
    /// 61 stable at 10300, strand 0, far from changes; 62 removed (inner for every anchor) at 10100;
    /// 63 stable at 20000, strand 1, a change 30 before its k-mer;
    /// 64 changed 3 -> 2, removed at 40000, divergence predecessor (0, 8000);
    /// 65 stable at 50000 far from changes; 66 changed 1500 -> 1400 (removed at 41000),
    /// predecessor (0, 8000); 67 changed 3 -> 2 diverging at its first position; 68 frequent
    /// (1200 -> 1200, stable, inner at 10050).
    fn local6_ctx() -> Ctx {
        use crate::zmap::{ZItem, ZMap, ZPos, NO_CHANGE, P_UNSTABLE};
        const RM: u8 = P_INNER | P_UNSTABLE; // removed by the update
        let zp = |last: u64, strand: u64, dl: u32, dr: u32, pf: u8| ZPos { r: last << 1 | strand, dl, dr, pf };
        let rw = |rid: u64, last: u64| rid << 32 | last << 1;
        let it = |hash: u64, n_old: u32, n_new: u32, changed: bool, rprev: u64, old: Vec<ZPos>, new: Vec<ZPos>| {
            let added = changed && new.iter().any(|x| !old.contains(x));
            let removed = changed && old.iter().any(|x| !new.contains(x));
            ZItem { hash, n_old, n_new, changed, added, removed, rprev, old, new }
        };
        let z = ZMap::new(
            vec![
                it(60, 4, 4, false, RPREV_UNCHANGED, vec![zp(10000, 0, 300, 50, 0)], vec![zp(10000, 0, 300, 50, 0)]),
                it(61, 4, 4, false, RPREV_UNCHANGED, vec![zp(10300, 0, 900, 1500, 0)], vec![zp(10300, 0, 900, 1500, 0)]),
                it(62, 3, 2, true, rw(0, 9000), vec![zp(10100, 0, 0, 0, RM)], vec![]),
                it(63, 4, 4, false, RPREV_UNCHANGED, vec![zp(20000, 1, 30, NO_CHANGE, 0)], vec![zp(20000, 1, 30, NO_CHANGE, 0)]),
                it(64, 3, 2, true, rw(0, 8000), vec![zp(40000, 0, 0, 0, RM)], vec![]),
                it(65, 4, 4, false, RPREV_UNCHANGED, vec![zp(50000, 0, 1500, 1500, 0)], vec![zp(50000, 0, 1500, 1500, 0)]),
                it(66, 1500, 1400, true, rw(0, 8000), vec![zp(41000, 0, 0, 0, RM)], vec![]),
                it(67, 3, 2, true, RPREV_START, vec![zp(42000, 0, 0, 0, RM)], vec![]),
                it(68, 1200, 1200, false, RPREV_UNCHANGED, vec![zp(10050, 0, 10, 10, 0)], vec![zp(10050, 0, 10, 10, 0)]),
                it(69, 3, 2, true, RPREV_START, vec![zp(40100, 0, 0, 0, RM)], vec![]),
                // kept, over a change (a piece copies its k-mer whole, another piece's seam falls in it)
                it(76, 4, 4, false, RPREV_UNCHANGED, vec![zp(10150, 0, 0, 0, P_INNER)], vec![zp(10150, 0, 0, 0, P_INNER)]),
            ],
            42,
        )
        .unwrap();
        let mut c = ctx();
        c.zone_rule = ZoneRule::Local6;
        c.zmap = Some(z);
        c.old_zones = vec![IvSet::new(vec![(4000, 60000)])];
        c
    }

    /// An instance word: segment, strand z, the k-mer's last base.
    fn inst(seg: u32, z: u32, q: u32) -> u32 {
        seg << 31 | z << 30 | q
    }

    fn d6(c: &Ctx, cand: &[(u64, u32)], f: &Foot, lens: [usize; 2]) -> Reason {
        let (mut vpos, mut lbuf) = (Vec::new(), Vec::new());
        let h: Vec<u64> = cand.iter().map(|x| x.0).collect();
        let i: Vec<u32> = cand.iter().map(|x| x.1).collect();
        decide(c, &h, &i, 0, &mut vpos, &mut lbuf, lens, Some(f)).unwrap()
    }

    #[test]
    fn local6_decisions() {
        let c = local6_ctx();
        let l = [150, 150];
        // a kept chain in a zone: a cluster is re-mapped (the footprint case does not apply)
        let kz = foot(0, None, vec![(0, 10000, 10300)]);
        // the reach of an anchor: 60's k-mer has a change 50 bases after it; at q = 140 the read has 9
        // bases after the k-mer (the alignment reads sr_reach(9) = 17 beyond it: outer), at q = 30 it
        // has 119 (sr_reach = 237: inner)
        assert_eq!((sr_reach(0), sr_reach(1), sr_reach(2), sr_reach(9), sr_reach(119), sr_reach(120)), (0, 1, 3, 17, 237, 239));
        assert_eq!(d6(&c, &[(60, inst(0, 0, 140)), (61, inst(0, 0, 100))], &kz, l), Reason::ReusedLocal);
        assert_eq!(d6(&c, &[(60, inst(0, 0, 30)), (61, inst(0, 0, 100))], &kz, l), Reason::LocalCluster);
        // /5 re-maps both: its inner distance is 2 L + bw + 2(w + k) = 464 and its radius 800, strands aside
        let mut c5 = local6_ctx();
        c5.zone_rule = ZoneRule::Local;
        assert_eq!(dq(&c5, &[60, 61], &kz, 150), Reason::LocalCluster);
        // another strand: no chain links them (60 forward, 61 on the reverse strand: z = 1, s = 0)
        assert_eq!(d6(&c, &[(60, inst(0, 0, 30)), (61, inst(0, 1, 100))], &kz, l), Reason::ReusedLocal);
        // the chaining distance follows the pair's length: 300 apart, X = 800 - 500 = 300 for reads of
        // 250, X = 280 for reads of 260
        assert_eq!(d6(&c, &[(60, inst(0, 0, 30)), (61, inst(0, 0, 100))], &kz, [250, 250]), Reason::LocalCluster);
        assert_eq!(d6(&c, &[(60, inst(0, 0, 30)), (61, inst(0, 0, 100))], &kz, [260, 260]), Reason::ReusedLocal);
        // a removed position is inner for every anchor: 62 at 10100 with 61 200 away, same strand
        assert_eq!(d6(&c, &[(62, inst(0, 0, 140)), (61, inst(0, 0, 100))], &kz, l), Reason::LocalCluster);
        assert_eq!(d6(&c, &[(62, inst(0, 0, 140)), (61, inst(1, 1, 100))], &kz, l), Reason::ReusedLocal);
        // the reverse strand reads the reverse complement: 63 (strand 1) has a change 30 before its
        // k-mer on the reference; an instance with z = 0 makes a reverse anchor, whose bases before
        // the k-mer on the reference are the read's bases after it: q = 140 leaves 9 (outer), q = 30
        // leaves 119 (inner); read 2 at q = 60 leaves 89 (inner), and with read 1's instance it makes
        // two anchors at one position
        assert_eq!(d6(&c, &[(63, inst(0, 0, 140)), (63, inst(1, 0, 60))], &kz, l), Reason::LocalCluster);
        let alone63 = |q: u32| d6(&c, &[(63, inst(0, 0, q)), (65, inst(0, 0, 50))], &kz, l);
        assert_eq!(alone63(140), Reason::ReusedLocal);
        assert_eq!(alone63(30), Reason::ReusedLocal); // inner but alone
        // two instances of one strand at one position are two anchors there (mates' anchors chain)
        assert_eq!(d6(&c, &[(60, inst(0, 0, 30)), (60, inst(1, 0, 80))], &kz, l), Reason::LocalCluster);
        assert_eq!(d6(&c, &[(60, inst(0, 0, 30)), (60, inst(1, 1, 80))], &kz, l), Reason::ReusedLocal);
        // a seed every pass filters is no anchor (68: 1200 in both, no selection, no re-chaining pass)
        assert_eq!(d6(&c, &[(60, inst(0, 0, 30)), (68, inst(0, 0, 90))], &kz, l), Reason::ReusedLocal);
        assert_eq!(d6(&c, &[(60, inst(0, 0, 30)), (68, inst(0, 0, 90))], &foot(HT_RECHAIN, None, vec![(0, 10000, 10300)]), l), Reason::LocalCluster);
        // reads too long for the zones: X + 2 L + 2(w + k) > W
        assert_eq!(d6(&c, &[(65, inst(0, 0, 50))], &kz, [600, 600]), Reason::ReusedLocal);
        assert_eq!(d6(&c, &[(65, inst(0, 0, 50))], &kz, [920, 900]), Reason::LocalLong);
        // ties while a list changes (64 changed, its position alone): without a report, a hash twice
        // on one strand; on two strands it cannot tie
        let nf = Foot::default();
        assert_eq!(d6(&c, &[(64, inst(0, 0, 50)), (65, inst(0, 0, 60)), (65, inst(1, 0, 70))], &nf, l), Reason::LocalDup);
        assert_eq!(d6(&c, &[(64, inst(0, 0, 50)), (65, inst(0, 0, 60)), (65, inst(1, 1, 70))], &nf, l), Reason::ReusedLocal);
        // an ht4 report: bit 32
        assert_eq!(d6(&c, &[(64, inst(0, 0, 50)), (65, inst(0, 0, 60))], &foot(HT_DUP_ANCHORS, None, vec![(0, 10000, 10300)]), l), Reason::LocalDup);
        // an ht5 report: the last tie of the first pass before 64's predecessor (0, 8000): reused
        let t5 = |bits: u16, t0: Option<(u32, u32)>, t1: Option<(u32, u32)>| Foot { report: true, flags: bits, best: None, best_none: false, kept: vec![(0, 10000, 10300)], ht5: true, tie: [t0, t1] };
        let cand64 = [(64, inst(0, 0, 50)), (65, inst(0, 0, 60))];
        assert_eq!(d6(&c, &cand64, &t5(HT_DUP_ANCHORS, Some((0, 5000)), None), l), Reason::ReusedLocalTies);
        assert_eq!(d6(&c, &cand64, &t5(HT_DUP_ANCHORS, Some((0, 8000)), None), l), Reason::LocalDup); // at the predecessor: not before it
        assert_eq!(d6(&c, &cand64, &t5(HT_DUP_ANCHORS, Some((1, 10)), None), l), Reason::LocalDup); // a later sequence
        assert_eq!(d6(&c, &cand64, &t5(0, None, None), l), Reason::ReusedLocal);
        // a list that differs from its first position: no tie is ordered
        assert_eq!(d6(&c, &[(67, inst(0, 0, 50)), (65, inst(0, 0, 60))], &t5(HT_DUP_ANCHORS, Some((0, 10)), None), l), Reason::LocalDup);
        // 66 (1500 -> 1400) is kept only in a re-chaining pass, or by a selection by count
        let cand66 = [(66, inst(0, 0, 50)), (65, inst(0, 0, 60))];
        assert_eq!(d6(&c, &cand66, &t5(HT_DUP_ANCHORS, Some((0, 9000)), None), l), Reason::ReusedLocalTies);
        assert_eq!(d6(&c, &cand66, &t5(HT_DUP_ANCHORS | HT_RECHAIN, Some((0, 9000)), Some((0, 9000))), l), Reason::LocalDup);
        assert_eq!(d6(&c, &cand66, &t5(HT_DUP_ANCHORS | HT_RECHAIN, Some((0, 9000)), Some((0, 7000))), l), Reason::ReusedLocalTies);
        // a candidate in a moved piece: positions translate, so only bit 32 decides
        let mut cm = local6_ctx();
        cm.rule = Rule::Stationary;
        cm.moved = HSet::new(vec![65], 42);
        assert_eq!(d6(&cm, &cand64, &t5(HT_DUP_ANCHORS, Some((0, 5000)), None), l), Reason::LocalDup);
        // standing still decides first; and the footprint case still applies to clusters
        assert_eq!(d6(&c, &[(66, inst(0, 0, 50))], &foot(HT_SELECT, None, vec![]), l), Reason::LocalStanding);
        let far = foot(0, None, vec![(0, 70000, 70300)]);
        assert_eq!(d6(&c, &[(60, inst(0, 0, 30)), (61, inst(0, 0, 100))], &far, l), Reason::ReusedLocalFoot);
        // the footprint case needs the removed anchors clear of kept ones: 62 (removed) has 61 (kept)
        // 200 bases away on its strand: re-mapped under /6 (/5 reused it); on another strand, clear
        assert_eq!(d6(&c, &[(62, inst(0, 0, 140)), (61, inst(0, 0, 100)), (61, inst(1, 0, 20))], &far, l), Reason::LocalCluster);
        assert_eq!(dq(&c5, &[62, 61], &far, 150), Reason::ReusedLocalFoot);
        // removed anchors among themselves (64 and 69, 100 apart): the footprint case reuses them
        assert_eq!(d6(&c, &[(64, inst(0, 0, 50)), (69, inst(0, 0, 60))], &far, l), Reason::ReusedLocalFoot);
        assert_eq!(d6(&c, &[(64, inst(0, 0, 50)), (69, inst(0, 0, 60))], &kz, l), Reason::LocalCluster);
        // a kept anchor over a change is kept: 76 (10150) beside the removed 62 (10100) on its strand
        assert_eq!(d6(&c, &[(62, inst(0, 0, 140)), (76, inst(0, 0, 100))], &far, l), Reason::LocalCluster);
        // the footprint case needs chains that start at distinct positions: no tie that is not alone
        let far_t4 = foot(HT_DUP_ANCHORS, None, vec![(0, 70000, 70300)]);
        assert_eq!(d6(&c, &[(60, inst(0, 0, 30)), (61, inst(0, 0, 100))], &far_t4, l), Reason::LocalCluster);
        let far_t5 = |t0: Option<(u32, u32)>| Foot { report: true, flags: HT_DUP_ANCHORS, best: None, best_none: false, kept: vec![(0, 70000, 70300)], ht5: true, tie: [t0, None] };
        assert_eq!(d6(&c, &[(60, inst(0, 0, 30)), (61, inst(0, 0, 100))], &far_t5(None), l), Reason::ReusedLocalFoot); // every group alone
        assert_eq!(d6(&c, &[(60, inst(0, 0, 30)), (61, inst(0, 0, 100))], &far_t5(Some((0, 10000))), l), Reason::LocalCluster);
    }

    /// /7 (§2.9): a pair whose ties /6 cannot order is deferred to the replay when the rest of /6
    /// holds; with a cluster as well, or a candidate in a moved piece, it stays local_duplicate
    #[test]
    fn local7_defers_ties() {
        let mut c = local6_ctx();
        c.replay = true;
        let l = [150, 150];
        let t5 = |bits: u16, t0: Option<(u32, u32)>| Foot { report: true, flags: bits, best: None, best_none: false, kept: vec![(0, 10000, 10300)], ht5: true, tie: [t0, None] };
        let cand64 = [(64, inst(0, 0, 50)), (65, inst(0, 0, 60))];
        // ties the ht5 rule orders need no replay
        assert_eq!(d6(&c, &cand64, &t5(HT_DUP_ANCHORS, Some((0, 5000))), l), Reason::ReusedLocalTies);
        assert_eq!(d6(&c, &cand64, &t5(0, None), l), Reason::ReusedLocal);
        // ties it cannot order: at the predecessor, on a later sequence; ht4's bit 32; no report
        assert_eq!(d6(&c, &cand64, &t5(HT_DUP_ANCHORS, Some((0, 8000))), l), Reason::Deferred);
        assert_eq!(d6(&c, &cand64, &t5(HT_DUP_ANCHORS, Some((1, 10))), l), Reason::Deferred);
        assert_eq!(d6(&c, &cand64, &foot(HT_DUP_ANCHORS, None, vec![(0, 10000, 10300)]), l), Reason::Deferred);
        assert_eq!(d6(&c, &[(64, inst(0, 0, 50)), (65, inst(0, 0, 60)), (65, inst(1, 0, 70))], &Foot::default(), l), Reason::Deferred);
        // /6 re-maps those
        let c6 = local6_ctx();
        assert_eq!(d6(&c6, &cand64, &t5(HT_DUP_ANCHORS, Some((1, 10))), l), Reason::LocalDup);
        // an inner anchor that is not alone as well: local_duplicate
        let clustered = [(64, inst(0, 0, 50)), (60, inst(0, 0, 30)), (61, inst(0, 0, 100))];
        assert_eq!(d6(&c, &clustered, &t5(HT_DUP_ANCHORS, Some((1, 10))), l), Reason::LocalDup);
        assert_eq!(d6(&c, &clustered, &t5(0, None), l), Reason::LocalCluster);
        // a candidate in a moved piece: its lists cannot be derived, local_duplicate
        let mut cm = local6_ctx();
        cm.replay = true;
        cm.rule = Rule::Stationary;
        cm.moved = HSet::new(vec![65], 42);
        assert_eq!(d6(&cm, &cand64, &t5(HT_DUP_ANCHORS, Some((1, 10))), l), Reason::LocalDup);
        // standing still decides first
        assert_eq!(d6(&c, &[(66, inst(0, 0, 50))], &foot(HT_SELECT, None, vec![]), l), Reason::LocalStanding);
        // diagnostics count a deferred pair as /6's local_duplicate, and say it was deferred
        let (h, i): (Vec<u64>, Vec<u32>) = cand64.iter().cloned().unzip();
        let mut d = Vec::new();
        diagnose6(&c, &h, &i, l, 0, Some(&t5(HT_DUP_ANCHORS, Some((1, 10)))), Reason::Deferred, &mut d);
        let j = diag_json(&d).to_string();
        for want in ["\"dup.pairs\":1", "\"dup.deferred\":1", "\"dup.pass1\":1", "\"dup.tie_later_sequence\":1"] {
            assert!(j.contains(want), "{} in {}", want, j);
        }
    }

    /// classify --diagnose: the order bits one by one
    #[test]
    fn diagnostics_of_order_bits() {
        let c = local6_ctx();
        let far = foot(HT_Z_PATHS | HT_STALE_PARENT, None, vec![(0, 70000, 70300)]);
        let cand = [(60u64, inst(0, 0, 30)), (61u64, inst(0, 0, 100))];
        assert_eq!(d6(&c, &cand, &far, [150, 150]), Reason::LocalCluster);
        let (h, i): (Vec<u64>, Vec<u32>) = cand.iter().cloned().unzip();
        let mut d = Vec::new();
        diagnose6(&c, &h, &i, [150, 150], 0, Some(&far), Reason::LocalCluster, &mut d);
        let j = diag_json(&d).to_string();
        for want in ["\"foot.only.order_bits\":1", "\"foot.order.z_paths\":1", "\"foot.order.stale_parent\":1", "\"foot.only_order.z_paths\":1", "\"foot.only_order.stale_parent\":1"] {
            assert!(j.contains(want), "{} in {}", want, j);
        }
        assert!(!j.contains("regs_sort"), "{}", j);
    }

    /// classify --diagnose: the names fit before the mask counters, and a cluster is explained
    #[test]
    fn diagnostics_of_a_cluster() {
        assert!(DIAG_NAMES.len() <= DIAG_MASKS);
        let mut c = local6_ctx();
        c.diagnose = true;
        let kz = foot(0, None, vec![(0, 10000, 10300)]);
        let cand = [(60u64, inst(0, 0, 30)), (61u64, inst(0, 0, 100))];
        assert_eq!(d6(&c, &cand, &kz, [150, 150]), Reason::LocalCluster);
        let (h, i): (Vec<u64>, Vec<u32>) = cand.iter().cloned().unzip();
        let mut d = Vec::new();
        diagnose6(&c, &h, &i, [150, 150], 0, Some(&kz), Reason::LocalCluster, &mut d);
        let j = diag_json(&d).to_string();
        for want in ["\"cluster.pairs\":1", "\"cluster.inner_window\":1", "\"cluster.neighbour_outer\":1", "\"foot.only.kept_chain_in_zone\":1", "\"foot.mask.kept_chain_in_zone\":1"] {
            assert!(j.contains(want), "{} in {}", want, j);
        }
    }

    /// §2.8, the moving case: outer anchors of a pair on both sides of a change within S, in either run.
    fn seam_ctx() -> Ctx {
        use crate::zmap::{ZItem, ZMap, ZPos, NO_CHANGE};
        let zp = |last: u64, strand: u64, dl: u32, dr: u32| ZPos { r: last << 1 | strand, dl, dr, pf: 0 };
        let it = |hash: u64, old: Vec<ZPos>, new: Vec<ZPos>| ZItem { hash, n_old: 3, n_new: 3, changed: false, added: false, removed: false, rprev: RPREV_UNCHANGED, old, new };
        let z = ZMap::new(
            vec![
                // a change at 10301 (an insertion): 70 left of it, 71 right of it (moved), 72 farther right
                it(70, vec![zp(10000, 0, 900, 300)], vec![zp(10000, 0, 900, 300)]),
                it(71, vec![zp(10600, 0, 279, 900)], vec![zp(10610, 0, 289, 900)]),
                it(72, vec![zp(11500, 0, 1179, NO_CHANGE)], vec![zp(11510, 0, 1189, NO_CHANGE)]),
                it(73, vec![zp(10200, 0, 1100, 100)], vec![zp(10200, 0, 1100, 100)]),
                // a deletion of [32001, 36000): 74 before it, 75 after it, 4,900 apart in the old
                // reference and 901 in the new one
                it(74, vec![zp(31500, 0, 900, 500)], vec![zp(31500, 0, 900, 500)]),
                it(75, vec![zp(36400, 0, 380, NO_CHANGE)], vec![zp(32401, 0, 380, NO_CHANGE)]),
            ],
            42,
        )
        .unwrap();
        let mut c = ctx();
        c.zone_rule = ZoneRule::Local6;
        c.zmap = Some(z);
        c.rule = Rule::TieFree;
        c.ties = Some(Ties { v: vec![0] });
        c.moved = HSet::new(vec![71, 72, 75], 42);
        c.old_zones = vec![IvSet::new(vec![(8000, 40000)])];
        c
    }

    #[test]
    fn seam_decisions() {
        let c = seam_ctx();
        let l = [150, 150];
        let f = foot(0, None, vec![(0, 10000, 10700)]);
        // S = max(L0 + L1 + X, X + k + 2 sr_reach(L - k)) = max(800, 500 + 21 + 2 * 257) = 1,035
        assert_eq!(sr_reach(129), 257);
        // 70 and 71 (outer, 600 apart, the insertion between them): re-mapped; 70 and 72 (1,500): translated
        assert_eq!(d6(&c, &[(70, inst(0, 0, 140)), (71, inst(1, 0, 140))], &f, l), Reason::LocalSeam);
        assert_eq!(d6(&c, &[(70, inst(0, 0, 140)), (72, inst(1, 0, 140))], &f, l), Reason::ReusedLocalMoved);
        // of either strand: mates' regions pair on one strand, but chains of the other strand are near too
        assert_eq!(d6(&c, &[(70, inst(0, 0, 140)), (71, inst(1, 1, 140))], &f, l), Reason::LocalSeam);
        // an inner anchor is alone (condition 3) and holds no region: 73 (a change 100 bases on its right)
        // read with 119 bases after its k-mer is inner, with 9 outer
        assert_eq!(d6(&c, &[(73, inst(0, 0, 30)), (71, inst(1, 1, 140))], &f, l), Reason::ReusedLocalMoved);
        assert_eq!(d6(&c, &[(73, inst(0, 0, 140)), (71, inst(1, 1, 140))], &f, l), Reason::LocalSeam);
        // the new run: a deletion brings 74 and 75 within S
        assert_eq!(d6(&c, &[(74, inst(0, 0, 140)), (75, inst(1, 0, 140))], &f, l), Reason::LocalSeam);
        // one side only: translated
        assert_eq!(d6(&c, &[(71, inst(0, 0, 140)), (72, inst(1, 0, 140))], &f, l), Reason::ReusedLocalMoved);
        // reads longer than the zones cover for S: re-mapped
        assert_eq!(d6(&c, &[(71, inst(0, 0, 500)), (72, inst(1, 0, 500))], &f, [600, 600]), Reason::LocalSeam);
        // the moving rules come first: stationary re-maps, a tie report re-maps
        let mut cs = seam_ctx();
        cs.rule = Rule::Stationary;
        assert_eq!(d6(&cs, &[(70, inst(0, 0, 140)), (72, inst(1, 0, 140))], &f, l), Reason::Moved);
        let mut ct = seam_ctx();
        ct.ties = Some(Ties { v: vec![1] });
        ct.tie_mask = 1;
        assert_eq!(d6(&ct, &[(70, inst(0, 0, 140)), (72, inst(1, 0, 140))], &f, l), Reason::Tie);
        // no candidate in a moved piece: positions stay, nothing to check
        assert_eq!(d6(&c, &[(70, inst(0, 0, 140)), (73, inst(1, 1, 140))], &f, l), Reason::ReusedLocal);
    }

    #[test]
    fn vanish_decisions() {
        let c = ctx();
        let outside = foot(0, None, vec![(0, 50000, 50300)]);
        // no zone hash at all, or an N hash
        assert_eq!(d(&c, &[1, 2, 3], &outside), Reason::Reused);
        assert_eq!(d(&c, &[1, 10, 20], &outside), Reason::Block);
        // footprint clear: reused; a kept chain or the re-chaining test's chain in a zone: footprint
        assert_eq!(d(&c, &[1, 20], &outside), Reason::ReusedVanish);
        assert_eq!(d(&c, &[1, 20], &foot(0, None, vec![(0, 50000, 50300), (0, 4900, 5150)])), Reason::ReusedIsolated);
        assert_eq!(d(&c, &[1, 20, 21], &foot(0, None, vec![(0, 4900, 5150)])), Reason::VanishFoot);
        assert_eq!(d(&c, &[1, 20, 21], &foot(0, Some((0, 30990, 31200)), vec![(0, 50000, 50300)])), Reason::VanishFoot);
        assert_eq!(d(&c, &[1, 20, 21], &foot(0, Some((0, 31000, 31200)), vec![(0, 50000, 50300)])), Reason::ReusedVanish);
        assert_eq!(d(&c, &[1, 20], &foot(0, None, vec![(1, 4900, 5150)])), Reason::ReusedIsolated); // another sequence: not this zone set
        // order conditions fall back to isolation: 20 and 27 are 3,000 apart (isolated), 20 and 21 100 apart
        for b in [HT_Z_PATHS, HT_REGS_SORT, HT_STALE_PARENT] {
            assert_eq!(d(&c, &[20, 27], &foot(b, None, vec![(0, 50000, 50300)])), Reason::ReusedIsolated);
            assert_eq!(d(&c, &[20, 21], &foot(b, None, vec![(0, 50000, 50300)])), Reason::VanishFoot);
        }
        // two anchors at one position; no report; stale report
        assert_eq!(d(&c, &[20], &foot(HT_DUP_ANCHORS, None, vec![])), Reason::VanishTie);
        assert_eq!(d(&c, &[20], &Foot::default()), Reason::VanishTie);
        let mut c2 = ctx();
        let mut b = Bits::new(1);
        b.set(0);
        c2.unreported = Some(b);
        assert_eq!(d(&c2, &[20], &outside), Reason::VanishTie);
        // counts: lost entirely; frequent before but not after; frequent in both runs
        assert_eq!(d(&c, &[22], &outside), Reason::VanishAbsent);
        assert_eq!(d(&c, &[24], &outside), Reason::VanishStatus);
        assert_eq!(d(&c, &[23], &outside), Reason::ReusedVanish);
        // a selection by count ranks 23 (1500 -> 1200) and 28 (above max_max_occ in the old run only);
        // 25 is above max_max_occ in both runs, filtered whatever the selection
        assert_eq!(d(&c, &[23], &foot(HT_SELECT, None, vec![])), Reason::VanishSel);
        assert_eq!(d(&c, &[28], &foot(HT_SELECT, None, vec![])), Reason::VanishSel);
        assert_eq!(d(&c, &[25], &foot(HT_SELECT, None, vec![])), Reason::ReusedVanish);
        // the re-chaining pass ran: 25 was filtered (6000 > max_occ) and is kept now; 26 is kept in both
        assert_eq!(d(&c, &[25], &foot(HT_RECHAIN, None, vec![])), Reason::VanishStatus);
        assert_eq!(d(&c, &[26], &foot(HT_RECHAIN, None, vec![])), Reason::ReusedVanish);
        // isolation counts a frequent seed's positions only when the re-chaining pass ran
        assert_eq!(d(&c, &[23, 27], &foot(HT_Z_PATHS, None, vec![])), Reason::ReusedIsolated); // 23 filtered in pass 1
        // a moved hash as well: re-mapped
        let mut c3 = ctx();
        c3.rule = Rule::Stationary;
        c3.moved = HSet::new(vec![5], 42);
        assert_eq!(d(&c3, &[5, 20], &outside), Reason::VanishMoved);
        assert_eq!(d(&c3, &[5], &outside), Reason::Moved);
    }

    #[test]
    fn block_rule_unchanged() {
        let mut c = ctx();
        c.zone_rule = ZoneRule::Block;
        assert_eq!(d(&c, &[1, 20], &foot(0, None, vec![])), Reason::Block);
        assert_eq!(d(&c, &[1, 2], &foot(0, None, vec![])), Reason::Reused);
    }
}
