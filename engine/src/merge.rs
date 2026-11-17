//! gl1seq merge: the updated alignments in samtools' order (DESIGN §4.1, §4.4).
//!
//!   gl1seq merge --plan plan.json --old-bam OLD.bam --old-ord OLD.bam.gord --names SAMPLE.names
//!        --remap-bam SORTED_REMAP.bam|- --classify DIR [--out -] [--out-ord MERGED.gord]
//!        [--regions MERGED.regions.bed] [--report merge.json] [--strip-old-tags ht] [--threads N]
//!        [--out-format bgzf0|raw] [--wait-classify] [--pg TEXT] [--reasons CLASSIFY_REASONS]
//!        [--ready DIR]
//!
//! With --ready (5.7; --out-format bam with --index), each finished sequence is announced while
//! the merge goes on, so that its calls can start: DIR/regions.T.bed holds sequence T's regions
//! (written when the merge's main loop passes sequence T, every span of it known by then), and the
//! writer links DIR/stream.bam to the BAM it writes and, whenever sequences have finished, links
//! DIR/sK.bam to it, writes DIR/sK.bam.bai (the final index's sections of the finished sequences)
//! and replaces DIR/ready.json, `{"through": T, "bam": "sK.bam", "bytes": N}`; the last
//! announcement carries the final index and `"final": true` (bamout.rs `Ready`, DESIGN §4.6).
//!
//! With --reasons (classify --reasons' file, read once classify is done), the report also tallies,
//! per reason the classifier re-mapped a pair for, the re-mapped pairs, those with a record that
//! changed in some byte, and those with a record that changed as the caller sees it (diagnostics).
//!
//! Old records of pairs classify kept are moved into new coordinates and written; old records of
//! re-mapped pairs are dropped and compared with the re-mapped records at the same key (equal
//! records are not changes; the others' spans become regions); re-mapped records of audited pairs
//! are compared with the kept old records and not written. Output order: samtools' key, ties by
//! pair ordinal. The output is uncompressed BGZF (or raw BAM) for `samtools view -b`.

use crate::bam::{self, Batch, Shifter};
use crate::bamout::{BamOut, NEW};
use crate::bgzf::StoredWriter;
use crate::fastq::NameFps;
use crate::hash::name_fp;
use crate::intervals::merge as merge_iv;
use crate::json::J;
use crate::plan::Plan;
use crate::sidecar::{SidecarReader, SidecarWriter};
use crate::util::{Args, Bits, Clock, Error, Result};
use std::io::Write;
use std::sync::mpsc::sync_channel;

const C_KEPT: u8 = 0;
const C_KEPT_AUDIT: u8 = 1;
const C_DROPPED: u8 = 2;

struct PlanShifter<'a> {
    plan: &'a Plan,
}

impl<'a> Shifter for PlanShifter<'a> {
    fn shift(&self, tid: usize, a: u64, b: u64) -> Option<i64> {
        self.plan.seqs[tid].shift(a, b)
    }
    fn changed(&self, tid: usize) -> bool {
        self.plan.seqs[tid].changed
    }
    fn tid_of(&self, name: &[u8]) -> Option<usize> {
        std::str::from_utf8(name).ok().and_then(|n| self.plan.index.get(n).copied())
    }
    fn name_of(&self, tid: usize) -> &str {
        &self.plan.seqs[tid].name
    }
}

/// Out-of-order pieces per sequence: the input ranges of pieces not on the heaviest run (by bases)
/// whose output starts increase with their input starts, merged into disjoint sorted intervals.
/// Records in them are placed by a first pass (held in memory), so the run keeps as many bases in
/// the streaming pass as possible; input ranges of different pieces may overlap (copies), and the
/// merge makes the membership test exact for nested ranges.
fn out_of_order(plan: &Plan) -> Vec<Vec<(u64, u64)>> {
    plan.seqs
        .iter()
        .map(|s| {
            if !s.changed || s.order_preserving {
                return Vec::new();
            }
            let mut p: Vec<(u64, u64, u64)> = s.pieces.pieces_by_output().iter().map(|&(o0, o1, st)| (st, st + (o1 - o0), o0)).collect();
            p.sort_unstable();
            let keep = heaviest_increasing(&p.iter().map(|x| (x.2, x.1 - x.0)).collect::<Vec<_>>());
            let mut out: Vec<(u64, u64)> = p.iter().zip(keep).filter(|(_, k)| !k).map(|(x, _)| (x.0, x.1)).collect();
            out.sort_unstable();
            let mut merged: Vec<(u64, u64)> = Vec::with_capacity(out.len());
            for (a, b) in out {
                match merged.last_mut() {
                    Some(m) if a <= m.1 => m.1 = m.1.max(b),
                    _ => merged.push((a, b)),
                }
            }
            merged
        })
        .collect()
}

/// For items (key, weight) in order, which items form a strictly increasing run of keys with the
/// greatest total weight (ties: the run found first). O(n log n) with a Fenwick tree of maxima
/// over key ranks.
fn heaviest_increasing(items: &[(u64, u64)]) -> Vec<bool> {
    let n = items.len();
    let mut keys: Vec<u64> = items.iter().map(|x| x.0).collect();
    keys.sort_unstable();
    keys.dedup();
    let m = keys.len();
    // tree[i]: (best total weight, item index) over a range of ranks
    let mut tree: Vec<(u64, usize)> = vec![(0, usize::MAX); m + 1];
    let mut best = vec![0u64; n];
    let mut prev = vec![usize::MAX; n];
    for (i, &(k, w)) in items.iter().enumerate() {
        let r = keys.partition_point(|&x| x < k); // rank of k: items with smaller keys have ranks < r
        // the best run ending at a key below k
        let (mut q, mut j) = (0u64, usize::MAX);
        let mut x = r;
        while x > 0 {
            if tree[x].0 > q {
                q = tree[x].0;
                j = tree[x].1;
            }
            x &= x - 1;
        }
        best[i] = q + w.max(1);
        prev[i] = j;
        let mut x = r + 1;
        while x <= m {
            if best[i] > tree[x].0 {
                tree[x] = (best[i], i);
            }
            x += x & x.wrapping_neg();
        }
    }
    let mut keep = vec![false; n];
    let mut c = (0..n).fold(usize::MAX, |acc, i| if acc == usize::MAX || best[i] > best[acc] { i } else { acc });
    while c != usize::MAX {
        keep[c] = true;
        c = prev[c];
    }
    keep
}

#[derive(Default)]
struct Stats {
    old_records: u64,
    kept: u64,
    kept_audit: u64,
    dropped: u64,
    dropped_unmovable: u64,
    diverted: u64,
    new_records: u64,
    audit_records: u64,
    out_records: u64,
    changed_old: u64,
    changed_new: u64,
    unchanged_pairs_records: u64,
    tag_only_changes: u64,
    caller_changed_old: u64,
    caller_changed_new: u64,
    stripped_old_tags: u64,
    // pair ordinals of records that changed in some byte, and as the caller sees them (diagnostics:
    // tallied by the classifier's reason when --reasons is given)
    changed_ords: Vec<u32>,
    caller_changed_ords: Vec<u32>,
}

/// Records of one stream with their keys, ordinals, name fingerprints and classes.
struct Cursor {
    data: Vec<u8>,
    off: Vec<usize>,
    key: Vec<u64>,
    ord: Vec<u32>,
    fp: Vec<u32>,
    class: Vec<u8>,
    // where the record's bytes sit in the old BAM's decompressed stream when they are exactly the
    // bytes written (bamout::NEW otherwise): lets the BAM writer copy old blocks (§4.5)
    uoff: Vec<u64>,
    i: usize,
}

impl Cursor {
    fn new() -> Cursor {
        Cursor { data: Vec::new(), off: vec![0], key: Vec::new(), ord: Vec::new(), fp: Vec::new(), class: Vec::new(), uoff: Vec::new(), i: 0 }
    }
    fn push(&mut self, rec: &[u8], key: u64, ord: u32, fp: u32, class: u8, uoff: u64) {
        self.data.extend_from_slice(rec);
        self.off.push(self.data.len());
        self.key.push(key);
        self.ord.push(ord);
        self.fp.push(fp);
        self.class.push(class);
        self.uoff.push(uoff);
    }
    /// A record given as its bytes without one aux field [cut, cut_end): block_size fixed.
    fn push_cut(&mut self, rec: &[u8], cut: usize, cut_end: usize, ord: u32, fp: u32, class: u8) {
        let start = self.data.len();
        self.data.extend_from_slice(&rec[..cut]);
        self.data.extend_from_slice(&rec[cut_end..]);
        let bs = (self.data.len() - start - 4) as u32;
        self.data[start..start + 4].copy_from_slice(&bs.to_le_bytes());
        let key = bam::sort_key(&self.data[start..]);
        self.off.push(self.data.len());
        self.key.push(key);
        self.ord.push(ord);
        self.fp.push(fp);
        self.class.push(class);
        self.uoff.push(NEW);
    }
    fn len(&self) -> usize {
        self.key.len()
    }
    fn rec(&self, i: usize) -> &[u8] {
        &self.data[self.off[i]..self.off[i + 1]]
    }
    /// The records `idx` names, in that order (a new cursor at its start).
    fn pick(&self, idx: impl Iterator<Item = usize>) -> Cursor {
        let mut c = Cursor::new();
        for i in idx {
            c.push(self.rec(i), self.key[i], self.ord[i], self.fp[i], self.class[i], self.uoff[i]);
        }
        c
    }
}

/// The re-mapped records of one sorted stream in (sort key, ordinal) order. samtools sort keeps the
/// input order of records with one key, and classify writes pairs in ordinal order except those an
/// align/minimap2-sr/7 replay decides after the read pass, which it writes last (DESIGN §2.9): each
/// run of records with one key is put in ordinal order here, stably, so that one pair's records keep
/// the aligner's order. A run is held back until the next key starts (it may continue in the next
/// batch).
struct Reorder {
    held: Cursor,
}

impl Reorder {
    /// Take a batch of the sorted stream; return what can go on: every record before the batch's
    /// last key, ordered (None when that is nothing). `last`: the stream ended, return all.
    fn take(&mut self, b: Option<Cursor>) -> Option<BOut> {
        let mut c = std::mem::replace(&mut self.held, Cursor::new());
        let last = b.is_none();
        if let Some(b) = b {
            if c.len() == 0 {
                c = b;
            } else {
                for i in b.i..b.len() {
                    c.push(b.rec(i), b.key[i], b.ord[i], b.fp[i], b.class[i], b.uoff[i]);
                }
            }
        }
        let n = c.len();
        if n == 0 {
            return None;
        }
        let mut split = n;
        if !last {
            let k = c.key[n - 1];
            while split > 0 && c.key[split - 1] == k {
                split -= 1;
            }
        }
        if split < n {
            self.held = c.pick(split..n);
        }
        if split == 0 {
            return None;
        }
        let mut idx: Vec<usize> = (c.i..split).collect();
        let ordered = idx.windows(2).all(|w| (c.key[w[0]], c.ord[w[0]]) <= (c.key[w[1]], c.ord[w[1]]));
        if !ordered {
            idx.sort_by_key(|&i| (c.key[i], c.ord[i])); // stable
        }
        let cur = if ordered && split == n && c.i == 0 { c } else { c.pick(idx.into_iter()) };
        let new_records = cur.class.iter().filter(|&&x| x == C_KEPT).count() as u64;
        let audit_records = cur.class.iter().filter(|&&x| x == C_KEPT_AUDIT).count() as u64;
        Some(BOut { cur, new_records, audit_records })
    }
}

/// What every old-side worker reads.
struct ACtx<'a> {
    plan: &'a Plan,
    remap: &'a Bits,
    audit: &'a Bits,
    names: &'a NameFps,
    strip: &'a [[u8; 2]],
    ooo: &'a [Vec<(u64, u64)>],
    diverting: bool, // pass 1: keep only records of out-of-order pieces
    label: &'a str,
}

/// One processed batch of old records.
struct AOut {
    seq: u64,
    cur: Cursor,
    st: Stats,
    spans: Vec<(usize, i64, i64)>,
}

/// Classify, check and move one batch of old records (DESIGN §4.1): pure, so batches run on any
/// thread and come back in order. Diverted records (pieces that change order) are skipped in pass
/// 2 and are the only ones kept in pass 1; dropped records that cannot move give regions.
fn process_batch(ctx: &ACtx, seq: u64, first: u64, raw: &Batch, ords: &[u32]) -> Result<AOut> {
    let mut cur = Cursor::new();
    let mut st = Stats::default();
    let mut spans = Vec::new();
    let sh = PlanShifter { plan: ctx.plan };
    let mut tmp: Vec<u8> = Vec::new();
    for j in 0..raw.len() {
        let r = raw.rec(j);
        let o = ords[j];
        if !ctx.diverting {
            st.old_records += 1;
        }
        let fp = name_fp(bam::name(r));
        if ctx.names.fp.get(o as usize).copied() != Some(fp) {
            return Err(Error::check(format!(
                "record {} of {} ({}) is not of pair {}: the sidecar does not describe this BAM",
                first + j as u64 + 1, ctx.label, String::from_utf8_lossy(bam::name(r)), o
            )));
        }
        let remapped = ctx.remap.get(o as u64);
        let audited = ctx.audit.get(o as u64);
        let class = if !remapped { C_KEPT } else if audited { C_KEPT_AUDIT } else { C_DROPPED };
        let tid = bam::ref_id(r);
        let mut diverted = false;
        if tid >= 0 && bam::pos(r) >= 0 && !ctx.ooo[tid as usize].is_empty() {
            let p = bam::pos(r) as u64;
            let v = &ctx.ooo[tid as usize];
            let k = v.partition_point(|x| x.0 <= p);
            diverted = k > 0 && p < v[k - 1].1;
        }
        if diverted != ctx.diverting {
            continue; // the other pass handles it
        }
        if ctx.strip.is_empty() && ctx.plan.coordinate_preserving {
            // nothing to change: straight into the batch
            if ctx.diverting {
                st.diverted += 1;
            }
            cur.push(r, bam::sort_key(r), o, fp, class, raw.uoff0 + raw.off[j] as u64);
            continue;
        }
        tmp.clear();
        tmp.extend_from_slice(r);
        if !ctx.strip.is_empty() && bam::strip_tags(&mut tmp, ctx.strip)? > 0 {
            st.stripped_old_tags += 1;
        }
        let movable = if ctx.plan.coordinate_preserving { true } else { bam::translate(&mut tmp, &sh).is_ok() };
        if !movable {
            if class != C_DROPPED {
                return Err(Error::check(format!(
                    "kept record {} of pair {} at {}:{} cannot be moved into the new reference: the classification broke its guarantee",
                    String::from_utf8_lossy(bam::name(r)), o, ctx.plan.seqs[tid.max(0) as usize].name, bam::pos(r) + 1
                )));
            }
            st.dropped_unmovable += 1;
            if let Some((t, a, b)) = bam::span(r) {
                for (x, y) in ctx.plan.seqs[t as usize].pieces.part_images(a, b) {
                    spans.push((t as usize, x as i64, y as i64));
                }
            }
            continue;
        }
        if ctx.diverting {
            st.diverted += 1;
        }
        let same = tmp.as_slice() == r;
        cur.push(&tmp, bam::sort_key(&tmp), o, fp, class, if same && !ctx.diverting { raw.uoff0 + raw.off[j] as u64 } else { NEW });
    }
    Ok(AOut { seq, cur, st, spans })
}

/// Old records processed by worker threads and returned in order.
struct OldStream {
    rx: std::sync::mpsc::Receiver<Result<AOut>>,
    pending: std::collections::BTreeMap<u64, Result<AOut>>,
    next: u64,
    done: bool,
}

impl OldStream {
    fn next(&mut self) -> Result<Option<AOut>> {
        loop {
            if let Some(r) = self.pending.remove(&self.next) {
                self.next += 1;
                return r.map(Some);
            }
            if self.done {
                return Ok(None);
            }
            match self.rx.recv() {
                Ok(r) => {
                    let seq = match &r {
                        Ok(o) => o.seq,
                        Err(_) => u64::MAX,
                    };
                    if seq == u64::MAX {
                        return Err(r.err().unwrap());
                    }
                    self.pending.insert(seq, r);
                }
                Err(_) => {
                    self.done = true;
                    if !self.pending.is_empty() {
                        return Err(Error::new("old-record batches were lost"));
                    }
                }
            }
        }
    }
}

fn spawn_old<'scope, 'env: 'scope>(
    s: &'scope std::thread::Scope<'scope, 'env>,
    ctx: &'env ACtx<'env>,
    mut br: bam::Reader,
    mut sc: SidecarReader,
    workers: usize,
) -> OldStream {
    use std::sync::mpsc::sync_channel;
    use std::sync::{Arc, Mutex};
    let (raw_tx, raw_rx) = sync_channel::<(u64, u64, Batch, Vec<u32>)>(workers * 2 + 2);
    let (out_tx, out_rx) = sync_channel::<Result<AOut>>(workers * 2 + 2);
    {
        let out_tx = out_tx.clone();
        s.spawn(move || {
            let mut seq = 0u64;
            let mut first = 0u64;
            loop {
                let mut b = Batch::default();
                if let Err(e) = br.next_batch(4 << 20, &mut b) {
                    let _ = out_tx.send(Err(e));
                    return;
                }
                if b.is_empty() {
                    if !sc.exhausted() {
                        let _ = out_tx.send(Err(Error::check(format!("the ordinal sidecar has more entries than {} has records", br.label))));
                    }
                    return;
                }
                let mut ords = Vec::new();
                if let Err(e) = sc.take(b.len(), &mut ords) {
                    let _ = out_tx.send(Err(e));
                    return;
                }
                let n = b.len() as u64;
                if raw_tx.send((seq, first, b, ords)).is_err() {
                    return;
                }
                seq += 1;
                first += n;
            }
        });
    }
    let raw_rx = Arc::new(Mutex::new(raw_rx));
    for _ in 0..workers.max(1) {
        let rx = raw_rx.clone();
        let tx = out_tx.clone();
        s.spawn(move || loop {
            let job = { rx.lock().unwrap().recv() };
            let (seq, first, b, ords) = match job {
                Ok(j) => j,
                Err(_) => return,
            };
            let r = process_batch(ctx, seq, first, &b, &ords);
            if tx.send(r).is_err() {
                return;
            }
        });
    }
    drop(out_tx);
    OldStream { rx: out_rx, pending: std::collections::BTreeMap::new(), next: 0, done: false }
}

impl Stats {
    fn add(&mut self, o: &Stats) {
        self.old_records += o.old_records;
        self.dropped_unmovable += o.dropped_unmovable;
        self.diverted += o.diverted;
        self.stripped_old_tags += o.stripped_old_tags;
    }
}

/// Records copied out of their batches: one buffer, no allocation per record.
#[derive(Default)]
struct Arena {
    data: Vec<u8>,
    span: Vec<(u32, usize, usize)>, // (ordinal, start, end)
}

impl Arena {
    fn push(&mut self, ord: u32, rec: &[u8]) {
        let a = self.data.len();
        self.data.extend_from_slice(rec);
        self.span.push((ord, a, self.data.len()));
    }
    fn get(&self, i: usize) -> &[u8] {
        let (_, a, b) = self.span[i];
        &self.data[a..b]
    }
    fn is_empty(&self) -> bool {
        self.span.is_empty()
    }
    fn clear(&mut self) {
        self.data.clear();
        self.span.clear();
    }
    /// Indices sorted by (ordinal when `by_ord`, then) record bytes.
    fn sorted(&self, by_ord: bool) -> Vec<usize> {
        let mut v: Vec<usize> = (0..self.span.len()).collect();
        if by_ord {
            v.sort_unstable_by(|&x, &y| (self.span[x].0, self.get(x)).cmp(&(self.span[y].0, self.get(y))));
        } else {
            v.sort_unstable_by(|&x, &y| self.get(x).cmp(self.get(y)));
        }
        v
    }
}

#[derive(Default)]
struct Group {
    // records of the current key: dropped old (mapped) and new (mapped), audit old and new by ordinal
    dropped: Arena,
    new: Arena,
    audit_old: Arena,
    audit_new: Arena,
}

impl Group {
    /// Compare the dropped old records of re-mapped pairs with their re-mapped records at this key.
    /// Records equal in every byte are unchanged; records that differ only in aux tags the caller
    /// does not read (minimap2's s1, s2, rl, cm, de, ...) are counted but do not make regions; every
    /// other difference marks the record's span (old and new) as changed for the caller.
    fn flush(&mut self, st: &mut Stats, spans: &mut [Vec<(i64, i64)>], bad_audit: &mut Vec<(u32, String)>) -> Result<()> {
        if !self.dropped.is_empty() || !self.new.is_empty() {
            let (da, na) = (self.dropped.sorted(false), self.new.sorted(false));
            let (mut i, mut j) = (0, 0);
            let mut any_old: Vec<(&[u8], u32)> = Vec::new();
            let mut any_new: Vec<(&[u8], u32)> = Vec::new();
            while i < da.len() || j < na.len() {
                let x = if i < da.len() { Some(self.dropped.get(da[i])) } else { None };
                let y = if j < na.len() { Some(self.new.get(na[j])) } else { None };
                match (x, y) {
                    (Some(p), Some(q)) if p == q => {
                        st.unchanged_pairs_records += 1;
                        i += 1;
                        j += 1;
                    }
                    (Some(p), Some(q)) if p < q => {
                        st.changed_old += 1;
                        any_old.push((p, self.dropped.span[da[i]].0));
                        i += 1;
                    }
                    (Some(p), None) => {
                        st.changed_old += 1;
                        any_old.push((p, self.dropped.span[da[i]].0));
                        i += 1;
                    }
                    (_, Some(q)) => {
                        st.changed_new += 1;
                        any_new.push((q, self.new.span[na[j]].0));
                        j += 1;
                    }
                    (None, None) => break,
                }
            }
            if !any_old.is_empty() || !any_new.is_empty() {
                st.changed_ords.extend(any_old.iter().chain(any_new.iter()).map(|x| x.1));
                // the records that differ in some byte, compared as the caller sees them
                let mut vo: Vec<(Vec<u8>, u32)> = any_old.iter().map(|r| bam::caller_view(r.0).map(|v| (v, r.1))).collect::<Result<_>>()?;
                let mut vn: Vec<(Vec<u8>, u32)> = any_new.iter().map(|r| bam::caller_view(r.0).map(|v| (v, r.1))).collect::<Result<_>>()?;
                vo.sort_unstable_by(|a, b| a.0.cmp(&b.0));
                vn.sort_unstable_by(|a, b| a.0.cmp(&b.0));
                let (mut i, mut j) = (0, 0);
                while i < vo.len() || j < vn.len() {
                    let r = if i < vo.len() && j < vn.len() && vo[i].0 == vn[j].0 {
                        st.tag_only_changes += 1;
                        i += 1;
                        j += 1;
                        continue;
                    } else if j >= vn.len() || (i < vo.len() && vo[i].0 < vn[j].0) {
                        st.caller_changed_old += 1;
                        st.caller_changed_ords.push(vo[i].1);
                        i += 1;
                        &vo[i - 1].0
                    } else {
                        st.caller_changed_new += 1;
                        st.caller_changed_ords.push(vn[j].1);
                        j += 1;
                        &vn[j - 1].0
                    };
                    if let Some((t, a, b)) = bam::span(r) {
                        spans[t as usize].push((a as i64, b as i64));
                    }
                }
            }
            self.dropped.clear();
            self.new.clear();
        }
        if !self.audit_old.is_empty() || !self.audit_new.is_empty() {
            let (ao, an) = (self.audit_old.sorted(true), self.audit_new.sorted(true));
            let same = ao.len() == an.len()
                && ao.iter().zip(an.iter()).all(|(&x, &y)| self.audit_old.span[x].0 == self.audit_new.span[y].0 && self.audit_old.get(x) == self.audit_new.get(y));
            if !same {
                let mut ords: Vec<u32> = self.audit_old.span.iter().chain(self.audit_new.span.iter()).map(|x| x.0).collect();
                ords.sort_unstable();
                ords.dedup();
                for o in ords {
                    let a: Vec<&[u8]> = ao.iter().filter(|&&x| self.audit_old.span[x].0 == o).map(|&x| self.audit_old.get(x)).collect();
                    let b: Vec<&[u8]> = an.iter().filter(|&&y| self.audit_new.span[y].0 == o).map(|&y| self.audit_new.get(y)).collect();
                    if a != b {
                        let nm = a.first().or(b.first()).map(|r| String::from_utf8_lossy(bam::name(r)).into_owned()).unwrap_or_default();
                        bad_audit.push((o, nm));
                    }
                }
            }
            self.audit_old.clear();
            self.audit_new.clear();
        }
        Ok(())
    }
}

/// The `zo` field of a re-mapped record (gl1seq tag appends it; samtools keeps aux order, so it is
/// normally the last): (ordinal, field start, field end). Found without allocating.
fn zo_field(r: &[u8]) -> Result<(u32, usize, usize)> {
    let mut p = bam::aux_off(r);
    while p + 3 <= r.len() {
        let (t0, t1, ty) = (r[p], r[p + 1], r[p + 2]);
        let body = p + 3;
        let len = match ty {
            b'A' | b'c' | b'C' => 1,
            b's' | b'S' => 2,
            b'i' | b'I' | b'f' => 4,
            b'Z' | b'H' => r[body..].iter().position(|&c| c == 0).ok_or_else(|| Error::new("corrupt aux string"))? + 1,
            b'B' => {
                ensure!(body + 5 <= r.len(), "corrupt aux array");
                let es = match r[body] {
                    b'c' | b'C' => 1,
                    b's' | b'S' => 2,
                    b'i' | b'I' | b'f' => 4,
                    _ => bail!("corrupt aux array type"),
                };
                5 + es * crate::util::le_u32(&r[body + 1..]) as usize
            }
            _ => bail!("corrupt aux type"),
        };
        ensure!(body + len <= r.len(), "corrupt aux data");
        if t0 == b'z' && t1 == b'o' {
            let v: i64 = match ty {
                b'c' => r[body] as i8 as i64,
                b'C' => r[body] as i64,
                b's' => crate::util::le_u16(&r[body..]) as i16 as i64,
                b'S' => crate::util::le_u16(&r[body..]) as i64,
                b'i' => crate::util::le_u32(&r[body..]) as i32 as i64,
                b'I' => crate::util::le_u32(&r[body..]) as i64,
                _ => bail!("the zo tag is not an integer"),
            };
            ensure!(v >= 0 && v <= u32::MAX as i64, "bad zo tag");
            return Ok((v as u32, p, body + len));
        }
        p = body + len;
    }
    Err(Error::new(format!("re-mapped record {} has no zo tag (not from gl1seq tag)", String::from_utf8_lossy(bam::name(r)))))
}

/// One batch of re-mapped records, prepared on the reading thread.
struct BOut {
    cur: Cursor,
    new_records: u64,
    audit_records: u64,
}

/// Read the sorted re-mapped records on a thread of their own: the zo tag removed, the pair checked
/// against the classification and the name fingerprints, the key computed. Returns the receiver
/// and, at the end, the set of pairs seen.
fn spawn_new<'scope, 'env: 'scope>(
    s: &'scope std::thread::Scope<'scope, 'env>,
    mut newr: bam::Reader,
    remap: &'env Bits,
    audit: &'env Bits,
    names: &'env NameFps,
) -> (std::sync::mpsc::Receiver<Result<BOut>>, std::thread::ScopedJoinHandle<'scope, Bits>) {
    let (tx, rx) = sync_channel::<Result<BOut>>(4);
    let h = s.spawn(move || {
        let mut seen = Bits::new(remap.n);
        let mut raw = Batch::default();
        let mut run = |raw: &mut Batch, seen: &mut Bits| -> Result<Option<BOut>> {
            newr.next_batch(4 << 20, raw)?;
            if raw.is_empty() {
                return Ok(None);
            }
            let mut o = BOut { cur: Cursor::new(), new_records: 0, audit_records: 0 };
            for j in 0..raw.len() {
                let r = raw.rec(j);
                let (ord, a, b) = zo_field(r)?;
                let nm = bam::name(r);
                ensure!(remap.get(ord as u64), "re-mapped record {} names pair {}, which classify did not write", String::from_utf8_lossy(nm), ord);
                let fp = name_fp(nm);
                if names.fp.get(ord as usize).copied() != Some(fp) {
                    return Err(Error::check(format!("re-mapped record {} is not of pair {}", String::from_utf8_lossy(nm), ord)));
                }
                seen.set(ord as u64);
                let class = if audit.get(ord as u64) { C_KEPT_AUDIT } else { C_KEPT };
                if class == C_KEPT {
                    o.new_records += 1;
                } else {
                    o.audit_records += 1;
                }
                o.cur.push_cut(r, a, b, ord, fp, class);
            }
            Ok(Some(o))
        };
        let mut ro = Reorder { held: Cursor::new() };
        loop {
            match run(&mut raw, &mut seen) {
                Ok(Some(o)) => {
                    if let Some(x) = ro.take(Some(o.cur)) {
                        if tx.send(Ok(x)).is_err() {
                            break;
                        }
                    }
                }
                Ok(None) => {
                    if let Some(x) = ro.take(None) {
                        let _ = tx.send(Ok(x));
                    }
                    break;
                }
                Err(e) => {
                    let _ = tx.send(Err(e));
                    break;
                }
            }
        }
        seen
    });
    (rx, h)
}

/// Sequence t's regions: its changed spans and changed output intervals, widened by the plan's pad
/// and merged within the sequence.
fn seq_regions(plan: &Plan, spans: &[Vec<(i64, i64)>], t: usize) -> Vec<(u64, u64)> {
    let pad = plan.pad as i64;
    let sp = &plan.seqs[t];
    let mut v: Vec<(i64, i64)> = spans[t].iter().map(|&(a, b)| (a - pad, b + pad)).collect();
    for &(a, b) in &sp.changed_output {
        v.push((a as i64 - pad, b as i64 + pad));
    }
    if v.is_empty() {
        return Vec::new();
    }
    merge_iv(v, 0, sp.new_len as i64)
}

/// DIR/regions.T.bed (--ready): sequence t's regions, as the final regions file will hold them.
fn write_seq_regions(dir: &str, plan: &Plan, spans: &[Vec<(i64, i64)>], t: usize) -> Result<()> {
    let mut bed = String::new();
    for (a, b) in seq_regions(plan, spans, t) {
        bed.push_str(&format!("{}\t{}\t{}\n", plan.seqs[t].name, a, b));
    }
    crate::util::write_atomic(&format!("{}/regions.{}.bed", dir, t), bed.as_bytes())
}

pub fn main(a: &Args) -> Result<()> {
    let clock = Clock::start();
    let plan = Plan::load(&a.req("plan")?)?;
    let old_bam = a.req("old-bam")?;
    let old_ord = a.req("old-ord")?;
    let names = NameFps::load(&a.req("names")?)?;
    let remap_bam = a.req("remap-bam")?;
    let cdir = a.req("classify")?;
    let out = a.opt("out").unwrap_or_else(|| "-".to_string());
    let out_ord = a.opt("out-ord");
    let regions_path = a.opt("regions");
    let report = a.opt("report");
    let out_format = a.opt("out-format").unwrap_or_else(|| "bgzf0".to_string());
    let strip: Vec<[u8; 2]> = a.all("strip-old-tags").iter().flat_map(|s| s.split(',').map(|t| t.as_bytes().to_vec()).collect::<Vec<_>>()).filter(|t| t.len() == 2).map(|t| [t[0], t[1]]).collect();
    let pg = a.opt("pg").unwrap_or_default();
    let threads = crate::util::threads(a)?;
    let wait = a.flag("wait-classify");
    let reasons_path = a.opt("reasons");
    let index_path = a.opt("index");
    let block_copy = !a.flag("no-block-copy");
    let ready_dir = a.opt("ready");
    a.finish()?;
    ensure!(out_format == "bgzf0" || out_format == "raw" || out_format == "bam", "merge: --out-format is bam, bgzf0 or raw");
    let bam_out = out_format == "bam";
    ensure!(!bam_out || out != "-", "merge: --out-format bam writes a file (--out PATH), not standard output");
    ensure!(index_path.is_none() || bam_out, "merge: --index needs --out-format bam");
    ensure!(ready_dir.is_none() || index_path.is_some(), "merge: --ready needs --out-format bam and --index");
    if let Some(d) = &ready_dir {
        std::fs::create_dir_all(d)?;
        for e in std::fs::read_dir(d)? {
            let e = e?;
            let n = e.file_name().to_string_lossy().to_string();
            if n.starts_with("regions.") && n.ends_with(".bed") {
                std::fs::remove_file(e.path())?;
            }
        }
    }
    if wait {
        // in the streaming arm classify runs beside this process: its files are complete once
        // classify.json exists (classify writes it last, before its output streams close)
        let cj = format!("{}/classify.json", cdir);
        while !std::path::Path::new(&cj).exists() {
            std::thread::sleep(std::time::Duration::from_millis(50));
        }
    }
    let remap = Bits::load(&format!("{}/remap.bits", cdir))?;
    let audit = Bits::load(&format!("{}/audit.bits", cdir))?;
    let cj = J::parse(&crate::util::read_all(&format!("{}/classify.json", cdir))?)?;
    if let Some(p) = cj.get("plan_sha256").and_then(|x| x.as_str().ok()) {
        ensure!(p.is_empty() || p == plan.sha256, "the classification in {} was made with another plan", cdir);
    }
    let ooo = out_of_order(&plan);
    let any_ooo = ooo.iter().any(|v| !v.is_empty());
    let inflate = (threads / 2).max(1);
    let workers = (threads - threads / 2).max(1);
    let ctx1 = ACtx { plan: &plan, remap: &remap, audit: &audit, names: &names, strip: &strip, ooo: &ooo, diverting: true, label: &old_bam };
    let ctx2 = ACtx { plan: &plan, remap: &remap, audit: &audit, names: &names, strip: &strip, ooo: &ooo, diverting: false, label: &old_bam };
    let mut st = Stats::default();
    let mut spans: Vec<Vec<(i64, i64)>> = vec![Vec::new(); plan.seqs.len()];
    let mut t_pass1 = 0.0;
    let mut bad_audit: Vec<(u32, String)> = Vec::new();
    let mut b_seen = Bits::new(0);
    let (mut ord_n, mut ord_digest, mut out_bytes) = (0u64, 0u64, 0u64);
    let mut bam_stats: Option<crate::bamout::BamOutStats> = None;

    let check_old_header = |br: &bam::Reader| -> Result<()> {
        ensure!(br.header.refs.len() == plan.seqs.len(), "{} has {} reference sequences, the plan {}", old_bam, br.header.refs.len(), plan.seqs.len());
        for (i, (n, l)) in br.header.refs.iter().enumerate() {
            ensure!(n == &plan.seqs[i].name && *l as u64 == plan.seqs[i].old_len, "{}: sequence {} is {} ({} bases), the plan's old reference has {} ({} bases)", old_bam, i, n, l, plan.seqs[i].name, plan.seqs[i].old_len);
        }
        Ok(())
    };

    std::thread::scope(|scope| -> Result<()> {
        // pass 1 (only when pieces change order): the records of out-of-order pieces, moved and sorted
        let mut diverted = Cursor::new();
        if any_ooo {
            let c1 = Clock::start();
            let br = bam::Reader::open(&old_bam, inflate)?;
            check_old_header(&br)?;
            let mut os = spawn_old(scope, &ctx1, br, SidecarReader::open(&old_ord)?, workers);
            let mut all: Vec<(u64, u32, u32, u8, Vec<u8>)> = Vec::new();
            while let Some(o) = os.next()? {
                st.add(&o.st);
                for (t, x, y) in o.spans {
                    spans[t].push((x, y));
                }
                for i in 0..o.cur.len() {
                    all.push((o.cur.key[i], o.cur.ord[i], o.cur.fp[i], o.cur.class[i], o.cur.rec(i).to_vec()));
                }
            }
            // stable on (key, ordinal): records of one pair with one key keep their order
            all.sort_by(|x, y| (x.0, x.1).cmp(&(y.0, y.1)));
            for (k, o, f, c, r) in all {
                diverted.push(&r, k, o, f, c, NEW);
            }
            t_pass1 = c1.s();
        }
        let br = bam::Reader::open(&old_bam, inflate)?;
        check_old_header(&br)?;
        let mut old = spawn_old(scope, &ctx2, br, SidecarReader::open(&old_ord)?, workers);
        let newr = bam::Reader::open(&remap_bam, 2)?;
        ensure!(newr.header.refs.len() == plan.seqs.len(), "{} has {} reference sequences, the plan {}", remap_bam, newr.header.refs.len(), plan.seqs.len());
        for (i, (n, l)) in newr.header.refs.iter().enumerate() {
            ensure!(n == &plan.seqs[i].name && *l as u64 == plan.seqs[i].new_len, "{}: sequence {} is {} ({} bases), the plan's new reference has {} ({} bases)", remap_bam, i, n, l, plan.seqs[i].name, plan.seqs[i].new_len);
        }
        // output header: the re-mapping's (new @SQ, @RG, its @PG chain) and a gl1seq @PG line
        let mut text = newr.header.text.clone();
        if !text.is_empty() && *text.last().unwrap() != b'\n' {
            text.push(b'\n');
        }
        let last_pg = newr.header.lines("@PG").last().and_then(|l| l.split('\t').find_map(|f| f.strip_prefix("ID:").map(|x| x.to_string())));
        text.extend_from_slice(format!("@PG\tID:gl1seq.merge\tPN:gl1seq\tVN:{}{}\tCL:{}\n", crate::VERSION, last_pg.map(|p| format!("\tPP:{}", p)).unwrap_or_default(), if pg.is_empty() { "gl1seq merge".to_string() } else { pg.clone() }).as_bytes());
        let header = bam::Header { text, refs: newr.header.refs.clone() };

        // writer thread: records with the place of their bytes in the old BAM (bam output)
        let (otx, orx) = sync_channel::<(Vec<u8>, Vec<(u32, u64)>)>(8);
        let raw_out = out_format == "raw";
        let out_path = out.clone();
        let n_ref = header.refs.len();
        let (old_for_copy, idx_for_out) = (if block_copy { Some(old_bam.clone()) } else { None }, index_path.clone());
        let ready_for_out = ready_dir.clone();
        let bam_threads = (threads / 2).max(1);
        let writer = scope.spawn(move || -> Result<(u64, Option<crate::bamout::BamOutStats>)> {
            let mut n = 0u64;
            if bam_out {
                let ready = ready_for_out.map(|dir| crate::bamout::Ready { dir });
                let mut w = BamOut::create_ready(&out_path, idx_for_out.as_deref(), old_for_copy.as_deref(), n_ref, bam_threads, ready)?;
                let mut first = true;
                for (b, info) in orx {
                    n += b.len() as u64;
                    if first {
                        w.header(&b)?;
                        first = false;
                        continue;
                    }
                    let mut p = 0usize;
                    for &(l, u) in &info {
                        w.record(&b[p..p + l as usize], u)?;
                        p += l as usize;
                    }
                }
                let st = w.finish()?;
                return Ok((n, Some(st)));
            }
            let sink: Box<dyn Write + Send> = if out_path == "-" { Box::new(std::io::stdout()) } else { Box::new(std::fs::File::create(&out_path).map_err(|e| Error::new(format!("cannot create {}: {}", out_path, e)))?) };
            let sink = std::io::BufWriter::with_capacity(4 << 20, sink);
            if raw_out {
                let mut s = sink;
                for (b, _) in orx {
                    s.write_all(&b)?;
                    n += b.len() as u64;
                }
                s.flush()?;
            } else {
                let mut w = StoredWriter::new(sink);
                let mut first = true;
                for (b, _) in orx {
                    w.write(&b)?;
                    n += b.len() as u64;
                    if first {
                        w.flush_block()?; // the header in its own block, as samtools writes it
                        first = false;
                    }
                }
                w.finish()?;
            }
            Ok((n, None))
        });
        otx.send((header.encode(), Vec::new())).map_err(|_| Error::new("the output closed"))?;
        let mut sw = match &out_ord {
            Some(p) => Some(SidecarWriter::create(p)?),
            None => None,
        };
        let mut obuf: Vec<u8> = Vec::with_capacity(4 << 20);
        let mut oinfo: Vec<(u32, u64)> = Vec::new();
        // the dropped old records of the current key (bam output): a re-mapped record equal to one
        // of them, of the same pair, is written as that old record's bytes
        let mut kd: Vec<(u32, u64, usize, usize)> = Vec::new();
        let mut kd_data: Vec<u8> = Vec::new();
        let mut a_cur = Cursor::new();
        let mut a_eof = false;
        let mut b_cur = Cursor::new();
        let mut b_eof = false;
        let (b_rx, b_handle) = spawn_new(scope, newr, &remap, &audit, &names);
        let mut group = Group::default();
        let mut cur_key: Option<u64> = None;
        let mut regions_done = 0usize; // sequences whose regions are written (--ready)
        let mut last_out: (u64, u32) = (0, 0);
        let mut have_last = false;
        let mut di = 0usize; // index into the diverted run

        let mut fill_a = |a_cur: &mut Cursor, a_eof: &mut bool, st: &mut Stats, spans: &mut Vec<Vec<(i64, i64)>>| -> Result<()> {
            while a_cur.i >= a_cur.len() && !*a_eof {
                match old.next()? {
                    Some(o) => {
                        st.add(&o.st);
                        for (t, x, y) in o.spans {
                            spans[t].push((x, y));
                        }
                        *a_cur = o.cur;
                    }
                    None => *a_eof = true,
                }
            }
            Ok(())
        };
        let fill_b = |b_cur: &mut Cursor, b_eof: &mut bool, st: &mut Stats| -> Result<()> {
            while b_cur.i >= b_cur.len() && !*b_eof {
                match b_rx.recv() {
                    Ok(Ok(o)) => {
                        st.new_records += o.new_records;
                        st.audit_records += o.audit_records;
                        *b_cur = o.cur;
                    }
                    Ok(Err(e)) => return Err(e),
                    Err(_) => *b_eof = true,
                }
            }
            Ok(())
        };

        fill_a(&mut a_cur, &mut a_eof, &mut st, &mut spans)?;
        fill_b(&mut b_cur, &mut b_eof, &mut st)?;
        loop {
            // the next old record: from the main stream or the diverted run, whichever is smaller
            let a_main = if a_cur.i < a_cur.len() { Some((a_cur.key[a_cur.i], a_cur.ord[a_cur.i])) } else { None };
            let a_div = if di < diverted.len() { Some((diverted.key[di], diverted.ord[di])) } else { None };
            let use_div = match (a_main, a_div) {
                (Some(m), Some(d)) => d < m,
                (None, Some(_)) => true,
                _ => false,
            };
            let a_head = if use_div { a_div } else { a_main };
            let b_head = if b_cur.i < b_cur.len() { Some((b_cur.key[b_cur.i], b_cur.ord[b_cur.i])) } else { None };
            // 5.10: a run of kept old records of the main stream, each below the next re-mapped
            // record and not after the next diverted one, goes out in one piece: the records the
            // one-at-a-time path below would write, in its order, with its checks and its per-key
            // steps (an empty group flushes nothing; regions are written at each new sequence), and
            // their bytes appended at once (they are consecutive in the batch)
            if !use_div && a_cur.i + 1 < a_cur.len() && a_cur.class[a_cur.i] == C_KEPT {
                let i0 = a_cur.i;
                let n = a_cur.len();
                let mut j = i0;
                while j < n && a_cur.class[j] == C_KEPT {
                    let kj = (a_cur.key[j], a_cur.ord[j]);
                    if b_head.map_or(false, |y| kj >= y) || a_div.map_or(false, |d| d < kj) {
                        break;
                    }
                    j += 1;
                }
                if j - i0 >= 2 {
                    for k in i0..j {
                        let key = a_cur.key[k];
                        let ord = a_cur.ord[k];
                        if cur_key != Some(key) {
                            if cur_key.is_some() {
                                group.flush(&mut st, &mut spans, &mut bad_audit)?;
                            }
                            cur_key = Some(key);
                            kd.clear();
                            kd_data.clear();
                            if let Some(d) = &ready_dir {
                                let t = ((key >> 32) as u32 as usize).min(plan.seqs.len());
                                while regions_done < t {
                                    write_seq_regions(d, &plan, &spans, regions_done)?;
                                    regions_done += 1;
                                }
                            }
                        }
                        st.kept += 1;
                        if have_last && (key, ord) < last_out {
                            return Err(Error::new("internal error: output out of order"));
                        }
                        last_out = (key, ord);
                        have_last = true;
                        st.out_records += 1;
                        if bam_out {
                            oinfo.push(((a_cur.off[k + 1] - a_cur.off[k]) as u32, a_cur.uoff[k]));
                        }
                        if let Some(s) = sw.as_mut() {
                            s.push(ord, key, a_cur.fp[k])?;
                        }
                    }
                    obuf.extend_from_slice(&a_cur.data[a_cur.off[i0]..a_cur.off[j]]);
                    a_cur.i = j;
                    if obuf.len() >= (4 << 20) {
                        otx.send((std::mem::replace(&mut obuf, Vec::with_capacity(4 << 20)), std::mem::take(&mut oinfo))).map_err(|_| Error::new("the output closed"))?;
                    }
                    if a_cur.i >= a_cur.len() && !a_eof {
                        fill_a(&mut a_cur, &mut a_eof, &mut st, &mut spans)?;
                    }
                    continue;
                }
            }
            let take_a = match (a_head, b_head) {
                (None, None) => break,
                (Some(_), None) => true,
                (None, Some(_)) => false,
                (Some(x), Some(y)) => {
                    if x == y {
                        // one pair, one key on both sides: a re-mapped pair's dropped old record, or an
                        // audited pair's re-mapped record; never two written records (a pair is written
                        // from one side only), so the order of the two does not reach the output
                        let ca = if use_div { diverted.class[di] } else { a_cur.class[a_cur.i] };
                        let cb = b_cur.class[b_cur.i];
                        if ca != C_DROPPED && cb == C_KEPT {
                            return Err(Error::new(format!("internal error: pair {} would be written from both streams", x.1)));
                        }
                    }
                    x <= y
                }
            };
            let (key, ord) = if take_a { a_head.unwrap() } else { b_head.unwrap() };
            if cur_key != Some(key) {
                if cur_key.is_some() {
                    group.flush(&mut st, &mut spans, &mut bad_audit)?;
                }
                cur_key = Some(key);
                kd.clear();
                kd_data.clear();
                if let Some(d) = &ready_dir {
                    // every key of the sequences before this key's is behind: their spans are all
                    // known (the old side's batches up to here are in, the last group flushed)
                    let t = ((key >> 32) as u32 as usize).min(plan.seqs.len());
                    while regions_done < t {
                        write_seq_regions(d, &plan, &spans, regions_done)?;
                        regions_done += 1;
                    }
                }
            }
            let (src, idx): (u8, usize) = if take_a {
                if use_div {
                    di += 1;
                    (1, di - 1)
                } else {
                    a_cur.i += 1;
                    (0, a_cur.i - 1)
                }
            } else {
                b_cur.i += 1;
                (2, b_cur.i - 1)
            };
            {
                let cur: &Cursor = match src {
                    0 => &a_cur,
                    1 => &diverted,
                    _ => &b_cur,
                };
                let rec = cur.rec(idx);
                let class = cur.class[idx];
                let mapped = bam::flag(rec) & 4 == 0;
                let write = if take_a {
                    match class {
                        C_KEPT => {
                            st.kept += 1;
                            true
                        }
                        C_KEPT_AUDIT => {
                            st.kept_audit += 1;
                            group.audit_old.push(ord, rec);
                            true
                        }
                        _ => {
                            st.dropped += 1;
                            if mapped {
                                group.dropped.push(ord, rec);
                            }
                            if bam_out && cur.uoff[idx] != NEW {
                                let a = kd_data.len();
                                kd_data.extend_from_slice(rec);
                                kd.push((ord, cur.uoff[idx], a, kd_data.len()));
                            }
                            false
                        }
                    }
                } else if class == C_KEPT_AUDIT {
                    group.audit_new.push(ord, rec);
                    false
                } else {
                    if mapped {
                        group.new.push(ord, rec);
                    }
                    true
                };
                if write {
                    if have_last && (key, ord) < last_out {
                        return Err(Error::new("internal error: output out of order"));
                    }
                    last_out = (key, ord);
                    have_last = true;
                    st.out_records += 1;
                    obuf.extend_from_slice(rec);
                    if bam_out {
                        let u = if take_a {
                            cur.uoff[idx]
                        } else {
                            let mut u = NEW;
                            for e in kd.iter_mut() {
                                if e.0 == ord && e.1 != NEW && &kd_data[e.2..e.3] == rec {
                                    u = e.1;
                                    e.1 = NEW;
                                    break;
                                }
                            }
                            u
                        };
                        oinfo.push((rec.len() as u32, u));
                    }
                    if let Some(s) = sw.as_mut() {
                        s.push(ord, key, cur.fp[idx])?;
                    }
                }
            }
            if obuf.len() >= (4 << 20) {
                otx.send((std::mem::replace(&mut obuf, Vec::with_capacity(4 << 20)), std::mem::take(&mut oinfo))).map_err(|_| Error::new("the output closed"))?;
            }
            if a_cur.i >= a_cur.len() && !a_eof {
                fill_a(&mut a_cur, &mut a_eof, &mut st, &mut spans)?;
            }
            if b_cur.i >= b_cur.len() && !b_eof {
                fill_b(&mut b_cur, &mut b_eof, &mut st)?;
            }
        }
        group.flush(&mut st, &mut spans, &mut bad_audit)?;
        if let Some(d) = &ready_dir {
            while regions_done < plan.seqs.len() {
                write_seq_regions(d, &plan, &spans, regions_done)?;
                regions_done += 1;
            }
        }
        b_seen = b_handle.join().map_err(|_| Error::new("the re-mapped record reader failed"))?;
        if !obuf.is_empty() {
            otx.send((obuf, oinfo)).map_err(|_| Error::new("the output closed"))?;
        }
        drop(otx);
        let (nb, bs) = writer.join().map_err(|_| Error::new("the writer thread failed"))??;
        out_bytes = nb;
        bam_stats = bs;
        if let Some(s) = sw {
            let (n, d) = s.finish()?;
            ord_n = n;
            ord_digest = d;
        }
        Ok(())
    })?;
    // every written pair came back
    let mut missing = 0u64;
    for (i, w) in remap.w.iter().enumerate() {
        let got = b_seen.w.get(i).copied().unwrap_or(0);
        missing += (w & !got).count_ones() as u64;
    }
    if missing > 0 {
        return Err(Error::check(format!("{} re-mapped pairs have no record in the sorted re-mapping", missing)));
    }
    // regions: changed spans and changed output intervals, widened by pad, merged
    let mut region_bases = 0u64;
    let mut nreg = 0usize;
    let mut bed = String::new();
    for (t, sp) in plan.seqs.iter().enumerate() {
        for (a, b) in seq_regions(&plan, &spans, t) {
            bed.push_str(&format!("{}\t{}\t{}\n", sp.name, a, b));
            region_bases += b - a;
            nreg += 1;
        }
    }
    if let Some(p) = &regions_path {
        crate::util::write_atomic(p, bed.as_bytes())?;
    }
    let genome: u64 = plan.seqs.iter().map(|s| s.new_len).sum();
    let mut rep = J::obj();
    rep.set("format", "gl1seq-merge/1")
        .set("plan_sha256", plan.sha256.as_str())
        .set("old_records", st.old_records)
        .set("kept_records", st.kept)
        .set("kept_audit_records", st.kept_audit)
        .set("dropped_records", st.dropped + st.dropped_unmovable)
        .set("dropped_unmovable", st.dropped_unmovable)
        .set("diverted_records", st.diverted)
        .set("remapped_records", st.new_records)
        .set("audit_records", st.audit_records)
        .set("output_records", st.out_records)
        .set("changed_records_old", st.changed_old + st.dropped_unmovable)
        .set("changed_records_new", st.changed_new)
        .set("unchanged_remapped_records", st.unchanged_pairs_records)
        .set("tag_only_changed_records", st.tag_only_changes)
        .set("caller_changed_records_old", st.caller_changed_old + st.dropped_unmovable)
        .set("caller_changed_records_new", st.caller_changed_new)
        .set("stripped_old_tags", st.stripped_old_tags)
        .set("audit", {
            let mut aj = J::obj();
            aj.set("pairs", audit.count()).set("differing_pairs", bad_audit.len()).set("examples", J::Arr(bad_audit.iter().take(5).map(|(o, n)| J::obj().set("ordinal", *o).set("name", n.as_str()).clone()).collect()));
            // the audited pairs classify reused by align/minimap2-sr/4 (§2.5), counted apart
            let avp = format!("{}/audit_vanish.bits", cdir);
            if crate::util::exists(&avp) {
                let av = Bits::load(&avp)?;
                aj.set("vanish", J::obj().set("pairs", av.count()).set("differing_pairs", bad_audit.iter().filter(|(o, _)| av.get(*o as u64)).count()).clone());
            }
            aj
        })
        .set("regions", J::obj().set("intervals", nreg).set("bases", region_bases).set("fraction_of_genome", region_bases as f64 / genome.max(1) as f64).set("pad", plan.pad).clone())
        .set("output_ordinals", J::obj().set("records", ord_n).set("digest", format!("{:016x}", ord_digest)).clone())
        .set("output_bytes_uncompressed", out_bytes)
        .set("bam_output", match &bam_stats {
            Some(b) => J::obj()
                .set("format", "bam")
                .set("blocks_copied", b.blocks_copied)
                .set("blocks_written", b.blocks_written)
                .set("compressed_bytes_copied", b.bytes_copied)
                .set("uncompressed_bytes_written", b.bytes_written)
                .set("records", b.records)
                .set("records_in_copied_blocks", b.records_in_copied_blocks)
                .set("deflate_fallbacks", b.deflate_fallbacks)
                .set("file_bytes", b.file_bytes)
                .clone(),
            None => J::Null,
        })
        .set("pass1_seconds", t_pass1)
        .set("threads", threads)
        .set("seconds", clock.s());
    if let Some(rp) = &reasons_path {
        rep.set("by_reason", reason_table(rp, &remap, &mut st)?);
    }
    if let Some(p) = &report {
        crate::util::write_atomic(p, rep.pretty().as_bytes())?;
    }
    eprintln!("{}", rep.to_string());
    if !bad_audit.is_empty() {
        return Err(Error::check(format!("the audit found {} pairs whose re-mapping differs from their kept records", bad_audit.len())));
    }
    Ok(())
}

/// Per classifier reason (classify --reasons: "GL1RSNS1", u64 count, a code per pair): the pairs
/// re-mapped for it, those with a record that changed in some byte, and those with a record that
/// changed as the caller sees it.
fn reason_table(path: &str, remap: &Bits, st: &mut Stats) -> Result<J> {
    let b = crate::util::read_all(path)?;
    ensure!(b.len() >= 16 && &b[..8] == b"GL1RSNS1", "{} is not a classify reasons file", path);
    let n = u64::from_le_bytes(b[8..16].try_into().unwrap()) as usize;
    ensure!(b.len() == 16 + n, "{}: {} reasons announced, {} present", path, n, b.len() - 16);
    let codes = &b[16..];
    let mut remapped = [0u64; 256];
    for (o, &c) in codes.iter().enumerate() {
        if remap.get(o as u64) {
            remapped[c as usize] += 1;
        }
    }
    let tally = |ords: &mut Vec<u32>| -> Result<[u64; 256]> {
        ords.sort_unstable();
        ords.dedup();
        let mut t = [0u64; 256];
        for &o in ords.iter() {
            let c = *codes.get(o as usize).ok_or_else(|| Error::new(format!("{}: no reason for pair {}", path, o)))?;
            t[c as usize] += 1;
        }
        Ok(t)
    };
    let changed = tally(&mut st.changed_ords)?;
    let caller = tally(&mut st.caller_changed_ords)?;
    let mut out = J::obj();
    for c in 0..256usize {
        if remapped[c] + changed[c] + caller[c] > 0 {
            out.set(crate::classify::reason_name(c as u8), J::obj().set("remapped_pairs", remapped[c]).set("changed_pairs", changed[c])
                .set("caller_changed_pairs", caller[c]).clone());
        }
    }
    Ok(out)
}

#[cfg(test)]
mod tests_order {
    use super::heaviest_increasing;

    #[test]
    fn heaviest_run_keeps_bases() {
        // [A 0-1000][B 1000-1200][C 1200-31200] written as A C B: keep A and C (the long tail), not A and B
        let items = [(0u64, 1000u64), (31000, 200), (1000, 30000)];
        assert_eq!(heaviest_increasing(&items), vec![true, false, true]);
        // in order: everything kept
        assert_eq!(heaviest_increasing(&[(0, 5), (5, 5), (10, 5)]), vec![true, true, true]);
        // a reversed pair: the heavier one stays
        assert_eq!(heaviest_increasing(&[(10, 1), (0, 9)]), vec![false, true]);
        assert_eq!(heaviest_increasing(&[]), Vec::<bool>::new());
    }
}

#[cfg(test)]
mod tests_reorder {
    use super::*;

    fn cur(v: &[(u64, u32)]) -> Cursor {
        let mut c = Cursor::new();
        for (j, &(k, o)) in v.iter().enumerate() {
            c.push(&[j as u8], k, o, 0, C_KEPT, NEW);
        }
        c
    }

    fn drain(ro: &mut Reorder, batches: Vec<Vec<(u64, u32)>>) -> Vec<(u64, u32, u8)> {
        let mut out = Vec::new();
        let mut put = |x: Option<BOut>| {
            if let Some(b) = x {
                for i in 0..b.cur.len() {
                    out.push((b.cur.key[i], b.cur.ord[i], b.cur.rec(i)[0]));
                }
            }
        };
        for b in batches {
            put(ro.take(Some(cur(&b))));
        }
        put(ro.take(None));
        out
    }

    /// Records of one key come out in ordinal order, stably (one pair's records keep their order),
    /// across batch boundaries; other keys keep the stream's order.
    #[test]
    fn runs_of_one_key_in_ordinal_order() {
        let mut ro = Reorder { held: Cursor::new() };
        // key 5 spans two batches: ordinals 9, 2 | 2, 7 (pair 2's two records, in the aligner's order)
        let out = drain(&mut ro, vec![vec![(1, 4), (5, 9), (5, 2)], vec![(5, 2), (5, 7), (8, 1)], vec![(9, 3)]]);
        assert_eq!(out.iter().map(|x| (x.0, x.1)).collect::<Vec<_>>(), vec![(1, 4), (5, 2), (5, 2), (5, 7), (5, 9), (8, 1), (9, 3)]);
        // the two records of pair 2: the first batch's (byte 2) before the second batch's (byte 0)
        assert_eq!((out[1].2, out[2].2), (2, 0));
        // an ordered stream passes through unchanged; a stream of one key comes out at its end
        let mut ro2 = Reorder { held: Cursor::new() };
        assert_eq!(drain(&mut ro2, vec![vec![(1, 1), (2, 2)], vec![(3, 3)]]).len(), 3);
        let mut ro3 = Reorder { held: Cursor::new() };
        assert!(ro3.take(Some(cur(&[(4, 9), (4, 1)]))).is_none());
        let last = ro3.take(None).unwrap();
        assert_eq!(last.cur.ord, vec![1, 9]);
        assert_eq!(last.new_records, 2);
    }
}
