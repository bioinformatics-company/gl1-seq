//! gl1seq prep: the minimizer sets of an update (DESIGN §2.1, §2.5) from both minimap2 indexes and
//! the plan, shared by every sample.
//!
//!   gl1seq prep --plan plan.json --old-mmi old.mmi --new-mmi new.mmi --out DIR [--max-occ 5000]
//!        [--no-vanish]
//!
//! A hash is in B when either index stores it at a k-mer that overlaps a zone of that index's
//! reference, in M when it is stored at a k-mer overlapping a moved range, and leaves both when
//! each index stores it more than `max-occ` times (minimap2 never seeds with it). For
//! align/minimap2-sr/4 it also writes N, the hashes the new index stores in a new zone, and the
//! vanish map V: every other hash of B with both counts and the old-zone positions where it was
//! stored (none of which the new index stores: §2.5). For align/minimap2-sr/5 it writes the zone
//! map Z (§2.7): every hash of B with both counts, whether its occurrence list changed, and its zone
//! positions in both indexes with their distances from the nearest change. Writes DIR/B.hset,
//! DIR/M.hset, DIR/N.hset, DIR/V.vmap and DIR/Z.zmap (none of the last three with --no-vanish) and
//! DIR/prep.json.
//!
//! The zone map's counts rest on a fact the zones guarantee (§2.2, 1): outside the zones both indexes
//! store the same hashes at corresponding positions, so n(h) - (old zone positions of h) = n'(h) - (new
//! zone positions of h) for every hash. prep checks it for every hash whose counts it reads from both
//! indexes, and stops if it fails.

use crate::hset::HSet;
use crate::intervals::IvSet;
use crate::json::J;
use crate::mmi::{pos_last_base, pos_rid, Reader, MM_I_HPC};
use crate::plan::Plan;
use crate::util::{Args, Clock, Result};
use crate::vmap::VMap;
use crate::zmap::{r_key, r_last, r_rid, Cores, ZItem, ZMap, ZPos, NO_CHANGE, P_INNER, P_UNSTABLE, RPREV_START, RPREV_UNCHANGED};
use std::collections::HashMap;

/// Zones of one index's reference, per index sequence id: (zones, moved), each widened by k - 1
/// on the right so that a k-mer ending at e overlaps [a, b) exactly when e lies in [a, b + k - 1).
fn zone_sets(plan: &Plan, names: &[String], lens: &[u32], old: bool) -> Result<Vec<(IvSet, IvSet)>> {
    let k1 = plan.k as u64 - 1;
    let mut out = Vec::with_capacity(names.len());
    ensure!(names.len() == plan.seqs.len(), "the {} index has {} sequences, the plan {}", if old { "old" } else { "new" }, names.len(), plan.seqs.len());
    for (i, nm) in names.iter().enumerate() {
        let sp = &plan.seqs[i];
        ensure!(&sp.name == nm, "the {} index's sequence {} is {}, the plan's is {}: the order must match", if old { "old" } else { "new" }, i, nm, sp.name);
        let want = if old { sp.old_len } else { sp.new_len };
        ensure!(lens[i] as u64 == want, "{}: the {} index says {} bases, the plan {}", nm, if old { "old" } else { "new" }, lens[i], want);
        let widen = |s: &IvSet| IvSet::new(s.iv.iter().map(|&(a, b)| (a, b + k1)).collect());
        let (z, m) = if old { (&sp.old_zones, &sp.moved_old) } else { (&sp.new_zones, &sp.moved_new) };
        out.push((widen(z), widen(m)));
    }
    Ok(out)
}

struct Scan {
    zone_hits: Vec<u64>,
    moved_hits: Vec<u64>,
    high: Vec<u64>,
    /// with `detail`: per zone hit, its number of positions and its positions in a zone, each as
    /// minimap2's position word with the word before it in the hash's list (`NO_PRED` for the first)
    zone_detail: Vec<(u64, u32, Vec<(u64, u64)>)>,
    /// with `want`: the number of positions of each wanted hash (0 when the index lacks it)
    want_counts: Vec<u32>,
    keys: u64,
    positions: u64,
    sha256: String,
    bytes: u64,
    header: crate::mmi::Header,
}

fn scan(path: &str, plan: &Plan, old: bool, max_occ: u64, detail: bool, want: Option<&HSet>) -> Result<Scan> {
    let mut r = Reader::open(path)?;
    let h = r.header.clone();
    ensure!(h.k as usize == plan.k && h.w as usize == plan.w, "{}: k = {}, w = {}, the plan has k = {}, w = {}", path, h.k, h.w, plan.k, plan.w);
    ensure!(h.flag & MM_I_HPC == 0, "{} uses homopolymer compression, which the engine does not model", path);
    let zs = zone_sets(plan, &h.names, &h.lens, old)?;
    let any_zone = zs.iter().any(|z| !z.0.is_empty());
    let any_moved = zs.iter().any(|z| !z.1.is_empty());
    let (mut zone_hits, mut moved_hits, mut high) = (Vec::new(), Vec::new(), Vec::new());
    let mut zone_detail = Vec::new();
    let mut want_counts = vec![0u32; want.map(|w| w.len()).unwrap_or(0)];
    let mut unsorted = 0u64;
    let (keys, positions) = r.for_each(|hash, pos| {
        if detail && pos.windows(2).any(|w| w[0] >= w[1]) {
            unsorted += 1;
        }
        if pos.len() as u64 > max_occ {
            high.push(hash);
        }
        if let Some(w) = want {
            if let Some(i) = w.find(hash) {
                want_counts[i] = pos.len().min(u32::MAX as usize) as u32;
            }
        }
        if any_zone {
            let inz = |y: &u64| {
                let z = &zs[pos_rid(*y) as usize].0;
                !z.is_empty() && z.contains(pos_last_base(*y))
            };
            if pos.iter().any(inz) {
                zone_hits.push(hash);
                if detail {
                    // minimap2 stores a hash's positions sorted by their words (index.c worker_post),
                    // the order in which its heap merges occurrence lists
                    let p: Vec<(u64, u64)> = pos.iter().enumerate().filter(|(_, y)| inz(y)).map(|(i, &y)| (y, if i > 0 { pos[i - 1] } else { NO_PRED })).collect();
                    zone_detail.push((hash, pos.len().min(u32::MAX as usize) as u32, p));
                }
            }
        }
        if any_moved {
            if pos.iter().any(|&y| {
                let z = &zs[pos_rid(y) as usize].1;
                !z.is_empty() && z.contains(pos_last_base(y))
            }) {
                moved_hits.push(hash);
            }
        }
    })?;
    ensure!(unsorted == 0, "{}: {} hashes have positions out of order (minimap2 sorts each list): not an index this engine reads", path, unsorted);
    let (sha256, bytes) = r.finish()?;
    Ok(Scan { zone_hits, moved_hits, high, zone_detail, want_counts, keys, positions, sha256, bytes, header: h })
}

/// The word `NO_PRED` stands for "no position before this one in its hash's list".
const NO_PRED: u64 = u64::MAX;

/// The zone map of §2.7 and §2.8 from both indexes' zone positions (`zone_detail`: hash, count,
/// positions with their predecessors) and the new index's counts of the old zone hashes
/// (`want_counts`, in the order of `want`). `moved`: the hashes stored in a moved piece.
fn zone_map(plan: &Plan, od: &[(u64, u32, Vec<(u64, u64)>)], nd: &[(u64, u32, Vec<(u64, u64)>)], want: &HSet, want_counts: &[u32], b: &HSet, moved: &HSet, key_bits: u32) -> Result<ZMap> {
    let k = plan.k as u64;
    let cores: Vec<Option<Cores>> = plan.seqs.iter().map(|q| if q.changed { Some(Cores::of(&q.pieces, q.old_len, q.new_len)) } else { None }).collect();
    let oi: HashMap<u64, usize> = od.iter().enumerate().map(|(i, x)| (x.0, i)).collect();
    let ni: HashMap<u64, usize> = nd.iter().enumerate().map(|(i, x)| (x.0, i)).collect();
    // a stable position: its distances on each side (inner for every anchor when over a change); an
    // unstable one (removed or added by the update): inner for every anchor, and flagged as such
    let zpos = |r: u64, old: bool, stable: bool| -> ZPos {
        let rid = r_rid(r) as usize;
        let lr = if !stable {
            None
        } else {
            match cores.get(rid).and_then(|c| c.as_ref()) {
                Some(c) => Cores::dist_lr(if old { &c.old } else { &c.new }, r_last(r), k),
                None => Some((NO_CHANGE, NO_CHANGE)),
            }
        };
        match lr {
            Some((dl, dr)) => ZPos { r, dl, dr, pf: 0 },
            None => ZPos { r, dl: 0, dr: 0, pf: P_INNER | if stable { 0 } else { P_UNSTABLE } },
        }
    };
    let mut items = Vec::with_capacity(b.len());
    let mut images: Vec<u64> = Vec::new();
    for &h in &b.keys {
        let o = oi.get(&h).map(|&i| &od[i]);
        let n = ni.get(&h).map(|&i| &nd[i]);
        let empty: Vec<(u64, u64)> = Vec::new();
        let opw = o.map(|x| &x.2).unwrap_or(&empty);
        let npw = n.map(|x| &x.2).unwrap_or(&empty);
        let op: Vec<u64> = opw.iter().map(|x| r_key(x.0)).collect();
        let np: Vec<u64> = npw.iter().map(|x| r_key(x.0)).collect();
        let (n_old, n_new) = match (o, n) {
            (Some(x), Some(y)) => (x.1, y.1),
            (Some(x), None) => {
                let i = want.find(h).ok_or_else(|| crate::util::Error::new(format!("prep: old zone hash {:x} was not counted in the new index", h)))?;
                (x.1, want_counts[i])
            }
            (None, Some(y)) => {
                ensure!(y.1 as usize >= np.len(), "prep: hash {:x} has more new zone positions than positions", h);
                (y.1 - np.len() as u32 + op.len() as u32, y.1)
            }
            (None, None) => bail!("prep: zone hash {:x} has no zone positions in either index", h),
        };
        // outside the zones both indexes store h at corresponding positions (§2.2, 1)
        ensure!(n_old as i64 - op.len() as i64 == n_new as i64 - np.len() as i64,
                "prep: hash {:x}: {} positions in the old index ({} in its zones) and {} in the new ({} in its zones) differ outside the zones: the zones do not hold every difference", h, n_old, op.len(), n_new, np.len());
        // The occurrences both runs share are the *stable* ones: an old zone position whose k-mer the
        // pieces copy exactly once, onto a new zone position that no other old zone position maps to.
        // Every other zone position is an anchor one run has and the other has not at the
        // corresponding place: a lost copy, the second image of a duplicated piece, two old copies
        // the update merges. Such a position counts as a change itself (inner for every anchor,
        // §2.7): a duplicated piece adds anchors far from any piece boundary (adversarial seed 502),
        // and a chain on them is a new chain, a new tie.
        images.clear();
        let mut img_of: Vec<(usize, usize)> = Vec::with_capacity(op.len()); // (start, end) in images
        for &p in op.iter() {
            let (r, last) = pos_of(p);
            let q = &plan.seqs[r as usize];
            let s = images.len();
            for (_, e) in q.pieces.images((last + 1).saturating_sub(k), last + 1) {
                images.push((r as u64) << 32 | (e - 1));
            }
            images[s..].sort_unstable();
            let mut w = s;
            for i in s..images.len() {
                if w == s || images[w - 1] != images[i] {
                    images[w] = images[i];
                    w += 1;
                }
            }
            images.truncate(w);
            img_of.push((s, w));
        }
        let mut all = images.clone();
        all.sort_unstable();
        let mult = |x: u64| all.partition_point(|&y| y <= x) - all.partition_point(|&y| y < x);
        let mut np_sorted = np.clone();
        np_sorted.sort_unstable();
        np_sorted.dedup();
        let stable_old: Vec<bool> = img_of
            .iter()
            .map(|&(s, e)| e == s + 1 && np_sorted.binary_search(&images[s]).is_ok() && mult(images[s]) == 1)
            .collect();
        let mut stable_new: Vec<u64> = img_of.iter().zip(&stable_old).filter(|(_, &st)| st).map(|(&(s, _), _)| images[s]).collect();
        stable_new.sort_unstable();
        // removed: an old zone position that is not stable; added: a new zone position that is not
        let removed = stable_old.iter().any(|&st| !st);
        let added = np_sorted.iter().any(|p| stable_new.binary_search(p).is_err());
        let changed = added || removed || n_old != n_new;
        let old: Vec<ZPos> = opw.iter().zip(&stable_old).map(|(&(r, _), &st)| zpos(r, true, st)).collect();
        let new: Vec<ZPos> = npw.iter().map(|&(r, _)| zpos(r, false, stable_new.binary_search(&r_key(r)).is_ok())).collect();
        // §2.8: where minimap2's heap first meets a difference between the two lists. Outside the
        // zones and at stable positions (copied in place: a hash with a position in a moved piece
        // is in M, and gets RPREV_START) both lists hold the same words, so the first difference is
        // at the smallest unstable word d of either list, and every word before d is common to
        // both: the predecessor is the word before d in d's own list. (An unstable word that both
        // lists hold, as when two old copies merge, only makes d earlier: a predecessor no later
        // than the true one.)
        let rprev = if !changed {
            RPREV_UNCHANGED
        } else if moved.contains(h) {
            RPREV_START
        } else {
            let first_unstable = opw.iter().zip(&stable_old).filter(|(_, &st)| !st).map(|(&x, _)| x)
                .chain(npw.iter().filter(|&&(r, _)| stable_new.binary_search(&r_key(r)).is_err()).copied())
                .min_by_key(|&(r, _)| r);
            match first_unstable {
                Some((_, pred)) if pred != NO_PRED => pred,
                _ => RPREV_START,
            }
        };
        items.push(ZItem { hash: h, n_old, n_new, changed, added, removed, rprev, old, new });
    }
    ZMap::new(items, key_bits)
}

/// (sequence id, the k-mer's last base) of a zone position.
#[inline]
fn pos_of(p: u64) -> (u32, u64) {
    ((p >> 32) as u32, p & 0xffff_ffff)
}

pub fn main(a: &Args) -> Result<()> {
    let clock = Clock::start();
    let plan_path = a.req("plan")?;
    let old_mmi = a.req("old-mmi")?;
    let new_mmi = a.req("new-mmi")?;
    let out = a.req("out")?;
    let max_occ: u64 = a.num("max-occ", 5000)?;
    let vanish = !a.flag("no-vanish");
    a.finish()?;
    let plan = Plan::load(&plan_path)?;
    std::fs::create_dir_all(&out)?;
    let key_bits = 2 * plan.k as u32;
    // the old index first: the new index's scan counts the old zone hashes (§2.5)
    let so = scan(&old_mmi, &plan, true, max_occ, vanish, None)?;
    let want = if vanish { Some(HSet::new(so.zone_detail.iter().map(|z| z.0).collect(), key_bits)) } else { None };
    let sn = scan(&new_mmi, &plan, false, max_occ, vanish, want.as_ref())?;
    for f in ["w", "k", "b", "flag"] {
        let (x, y) = match f {
            "w" => (so.header.w, sn.header.w),
            "k" => (so.header.k, sn.header.k),
            "b" => (so.header.b, sn.header.b),
            _ => (so.header.flag, sn.header.flag),
        };
        ensure!(x == y, "the indexes differ in {} ({} and {}): minimap2 takes it from the index, so the runs would differ", f, x, y);
    }
    let mut high_old = so.high.clone();
    high_old.sort_unstable();
    let mut high_new = sn.high.clone();
    high_new.sort_unstable();
    let exempt = |h: &u64| high_old.binary_search(h).is_ok() && high_new.binary_search(h).is_ok();
    let mut zone: Vec<u64> = so.zone_hits.iter().chain(sn.zone_hits.iter()).cloned().collect();
    zone.sort_unstable();
    zone.dedup();
    let zone_n = zone.len();
    let mut moved: Vec<u64> = so.moved_hits.iter().chain(sn.moved_hits.iter()).cloned().collect();
    moved.sort_unstable();
    moved.dedup();
    let moved_n = moved.len();
    zone.retain(|h| !exempt(h));
    moved.retain(|h| !exempt(h));
    let exempt_n = high_old.iter().filter(|h| high_new.binary_search(h).is_ok()).count();
    let b = HSet::new(zone, key_bits);
    let m = HSet::new(moved, key_bits);
    b.save(&format!("{}/B.hset", out))?;
    m.save(&format!("{}/M.hset", out))?;
    // align/minimap2-sr/4: N = hashes the new index stores in a new zone; V = the other old zone
    // hashes with their counts and vanished positions (neither with --no-vanish: a dense update's
    // would hold most of the genome's hashes, and only /4 reads them)
    let mut vanish_rep = J::obj();
    if let Some(w) = &want {
        let mut near: Vec<u64> = sn.zone_hits.iter().cloned().filter(|h| !exempt(h)).collect();
        near.sort_unstable();
        near.dedup();
        let n = HSet::new(near, key_bits);
        let mut items = Vec::new();
        let mut npos = 0u64;
        for (hash, n_old, pos) in &so.zone_detail {
            if n.contains(*hash) || exempt(hash) {
                continue;
            }
            let i = w.find(*hash).expect("a wanted hash");
            npos += pos.len() as u64;
            items.push((*hash, *n_old, sn.want_counts[i], pos.iter().map(|x| r_key(x.0)).collect()));
        }
        let gone = items.iter().filter(|x| x.2 == 0).count();
        let v = VMap::new(items, key_bits)?;
        v.save(&format!("{}/V.vmap", out))?;
        n.save(&format!("{}/N.hset", out))?;
        vanish_rep.set("near_set", n.len()).set("vanish_set", v.len()).set("vanish_positions", npos).set("vanish_absent_from_new_index", gone);
        // align/minimap2-sr/5: the zone map (DESIGN §2.7)
        let z = zone_map(&plan, &so.zone_detail, &sn.zone_detail, w, &sn.want_counts, &b, &m, key_bits)?;
        z.save(&format!("{}/Z.zmap", out))?;
        let starts = z.entries.iter().filter(|e| e.changed() && e.rprev == RPREV_START).count();
        vanish_rep.set("zone_map", J::obj().set("format", "GL1ZMAP2").set("entries", z.len()).set("positions", z.r.len()).set("changed", z.changed())
            .set("changed_from_first_position", starts).set("inner_positions", z.pf.iter().filter(|&&f| f & P_INNER != 0).count())
            .set("unstable_positions", z.pf.iter().filter(|&&f| f & P_UNSTABLE != 0).count()).clone());
    } else {
        vanish_rep.set("skipped", "--no-vanish");
    }
    let mut rep = J::obj();
    rep.set("format", "gl1seq-prep/5")
        .set("semantics", if vanish { "align/minimap2-sr/6" } else { "align/minimap2-sr/3" })
        .set("plan", plan_path.as_str())
        .set("plan_sha256", plan.sha256.as_str())
        .set("max_occ", max_occ)
        .set("k", plan.k)
        .set("w", plan.w)
        .set("block_set", b.len())
        .set("block_candidates", zone_n)
        .set("moved_set", m.len())
        .set("moved_candidates", moved_n)
        .set("exempt_hashes", exempt_n)
        .set("vanish", vanish_rep)
        .set("old_index", J::obj().set("path", old_mmi.as_str()).set("sha256", so.sha256.as_str()).set("bytes", so.bytes).set("keys", so.keys).set("positions", so.positions).set("zone_hits", so.zone_hits.len()).set("moved_hits", so.moved_hits.len()).set("over_max_occ", so.high.len()).clone())
        .set("new_index", J::obj().set("path", new_mmi.as_str()).set("sha256", sn.sha256.as_str()).set("bytes", sn.bytes).set("keys", sn.keys).set("positions", sn.positions).set("zone_hits", sn.zone_hits.len()).set("moved_hits", sn.moved_hits.len()).set("over_max_occ", sn.high.len()).clone())
        .set("seconds", clock.s());
    crate::util::write_atomic(&format!("{}/prep.json", out), rep.pretty().as_bytes())?;
    println!("{}", rep.to_string());
    Ok(())
}
