//! The zone map of an update (align/minimap2-sr/5 and /6, DESIGN §2.7, §2.8): for every minimizer
//! hash that either index stores at a k-mer overlapping a zone (and that is not exempt), its number
//! of positions in each index, whether its occurrence list changed (its old zone positions, moved
//! through the pieces, are not exactly its new zone positions, or its counts differ), and its zone
//! positions in each index. Each position keeps minimap2's position word (sequence id << 32 | the
//! k-mer's last base << 1 | strand), the distances of its k-mer from the nearest change of that
//! reference on its left and on its right (a base not copied in place, a seam of a copied piece, or
//! a sequence end that a piece does not continue), whether it is *inner for every anchor*: a
//! position the update does not keep in place (an old position with no stable image, a new one
//! that is no stable image) or a k-mer over a change, and whether it is the former (*unstable*: an
//! anchor the update removes or adds). A changed hash also keeps the divergence
//! predecessor of its two occurrence lists (§2.8): the last position before the first one in which
//! the old and new lists, in minimap2's order, differ.
//!
//! File (5.1): "GL1ZMAP2", u32 key bits, u32 flags (1: positions carry flag 2; prep 5.1.0), u64
//! entries, u64 positions; the entries
//! sorted by hash, 48 bytes each (hash u64, n_old u32, n_new u32, flags u32 (1 changed, 2 added,
//! 4 removed), old zone positions u32, new zone positions u32, reserved u32, offset u64 into the
//! positions, divergence predecessor u64 (`RPREV_*`)); then the positions, 17 bytes each (position
//! word u64, left distance u32, right distance u32 (`NO_CHANGE` when there is none on that side),
//! flags u8 (1: inner for every anchor, 2: unstable)), each entry's old zone positions first, then its new ones,
//! each run sorted. "GL1ZMAP1" (4.3-5.0) is still read, for align/minimap2-sr/5: 40-byte entries
//! without the predecessor, 12-byte positions (sequence id << 32 | last base, u64; the smaller
//! distance, u32, 0 for an unstable position).

use crate::hset::HSet;
use crate::intervals::PieceMap;
use crate::util::{le_u32, le_u64, read_all, write_atomic, Result};
use std::ops::Range;

pub const Z_CHANGED: u32 = 1;
/// a new zone position that is not the image of an old zone position (an anchor the new run adds)
pub const Z_ADDED: u32 = 2;
/// an old zone position with no image among the new zone positions (an anchor the new run loses)
pub const Z_REMOVED: u32 = 4;
/// position flag: inner for every anchor (not kept in place by the update, or over a change)
pub const P_INNER: u8 = 1;
/// position flag: not kept in place (an old position with no stable image, a new one that is no
/// stable image): an anchor the update removes or adds; always with `P_INNER`
pub const P_UNSTABLE: u8 = 2;
/// file flag: the positions carry `P_UNSTABLE` (prep 5.1.0; a development build of 5.1 did not)
pub const ZMAP_UNSTABLE: u32 = 1;
/// a side of a k-mer with no change of its sequence
pub const NO_CHANGE: u32 = u32::MAX;
/// divergence predecessor of an unchanged list: its order in minimap2's heap is the same
pub const RPREV_UNCHANGED: u64 = u64::MAX;
/// divergence predecessor when the lists differ from their first element, or the hash has a
/// position in a moved piece (positions translate): every order may differ
pub const RPREV_START: u64 = 0;

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ZEntry {
    pub n_old: u32,
    pub n_new: u32,
    pub flags: u32,
    pub zold: u32,
    pub znew: u32,
    pub off: u64,
    pub rprev: u64,
}

impl ZEntry {
    #[inline(always)]
    pub fn changed(&self) -> bool {
        self.flags & Z_CHANGED != 0
    }

    #[inline(always)]
    pub fn added(&self) -> bool {
        self.flags & Z_ADDED != 0
    }
}

/// One zone position: minimap2's position word, the distances of its k-mer from the nearest change
/// on its left and right, and its flags.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub struct ZPos {
    pub r: u64,
    pub dl: u32,
    pub dr: u32,
    pub pf: u8,
}

impl ZPos {
    /// A position as the 4.3-5.0 zone map held it: sequence id << 32 | last base, and the smaller
    /// distance (0 for an unstable position); strand 0.
    pub fn v1(p: u64, d: u32) -> ZPos {
        ZPos { r: (p >> 32) << 32 | (p & 0xffff_ffff) << 1, dl: d, dr: d, pf: 0 }
    }
}

/// minimap2's position word: (sequence id, last base, strand).
#[inline(always)]
pub fn r_rid(r: u64) -> u32 {
    (r >> 32) as u32
}
#[inline(always)]
pub fn r_last(r: u64) -> u64 {
    (r >> 1) & 0x7fff_ffff
}
/// sequence id << 32 | last base: the order of minimap2's heap without the strand
#[inline(always)]
pub fn r_key(r: u64) -> u64 {
    (r >> 32) << 32 | r_last(r)
}

/// One hash's zone positions, old index then new index.
pub struct ZItem {
    pub hash: u64,
    pub n_old: u32,
    pub n_new: u32,
    pub changed: bool,
    pub added: bool,
    pub removed: bool,
    pub rprev: u64,
    pub old: Vec<ZPos>,
    pub new: Vec<ZPos>,
}

pub struct ZMap {
    pub keys: HSet,
    pub entries: Vec<ZEntry>,
    pub r: Vec<u64>,
    pub dl: Vec<u32>,
    pub dr: Vec<u32>,
    pub pf: Vec<u8>,
    /// made by prep 5.1 (GL1ZMAP2): strands, both distances, flags and predecessors are known
    pub v2: bool,
    /// the positions carry `P_UNSTABLE` (prep 5.1.0)
    pub unstable: bool,
}

impl ZMap {
    pub fn new(mut items: Vec<ZItem>, key_bits: u32) -> Result<ZMap> {
        items.sort_unstable_by_key(|x| x.hash);
        ensure!(items.windows(2).all(|w| w[0].hash < w[1].hash), "zone map: a hash appears twice");
        let mut m = ZMap { keys: HSet::new(Vec::new(), key_bits), entries: Vec::with_capacity(items.len()), r: Vec::new(), dl: Vec::new(), dr: Vec::new(), pf: Vec::new(), v2: true, unstable: true };
        let mut hashes = Vec::with_capacity(items.len());
        for mut it in items {
            for v in [&mut it.old, &mut it.new] {
                v.sort_unstable();
                v.dedup_by_key(|p| p.r);
            }
            let off = m.r.len() as u64;
            for p in it.old.iter().chain(it.new.iter()) {
                m.r.push(p.r);
                m.dl.push(p.dl);
                m.dr.push(p.dr);
                m.pf.push(p.pf);
            }
            let flags = (if it.changed { Z_CHANGED } else { 0 }) | (if it.added { Z_ADDED } else { 0 }) | (if it.removed { Z_REMOVED } else { 0 });
            m.entries.push(ZEntry { n_old: it.n_old, n_new: it.n_new, flags, zold: it.old.len() as u32, znew: it.new.len() as u32, off, rprev: it.rprev });
            hashes.push(it.hash);
        }
        m.keys = HSet::new(hashes, key_bits);
        ensure!(m.keys.len() == m.entries.len(), "zone map: hashes were lost");
        Ok(m)
    }

    /// The entry of `h` with the index ranges of its old and new zone positions.
    #[inline(always)]
    pub fn get(&self, h: u64) -> Option<(&ZEntry, Range<usize>, Range<usize>)> {
        let i = self.keys.find(h)?;
        let e = &self.entries[i];
        let a = e.off as usize;
        let b = a + e.zold as usize;
        let c = b + e.znew as usize;
        Some((e, a..b, b..c))
    }

    /// The entry of `h` alone.
    #[inline(always)]
    pub fn entry(&self, h: u64) -> Option<&ZEntry> {
        self.keys.find(h).map(|i| &self.entries[i])
    }

    /// Position i as align/minimap2-sr/5 reads it: sequence id << 32 | the k-mer's last base.
    #[inline(always)]
    pub fn pos(&self, i: usize) -> u64 {
        r_key(self.r[i])
    }

    /// Position i's distance from the nearest change as /5 reads it (0 when inner for every anchor).
    #[inline(always)]
    pub fn dist(&self, i: usize) -> u32 {
        if self.pf[i] & P_INNER != 0 {
            0
        } else {
            self.dl[i].min(self.dr[i])
        }
    }

    pub fn len(&self) -> usize {
        self.entries.len()
    }

    pub fn changed(&self) -> usize {
        self.entries.iter().filter(|e| e.changed()).count()
    }

    pub fn save(&self, path: &str) -> Result<()> {
        ensure!(self.v2, "zone map: only the 5.1 format is written");
        let mut out = Vec::with_capacity(32 + self.entries.len() * 48 + self.r.len() * 17);
        ensure!(self.unstable, "zone map: positions without the unstable flag are not written");
        out.extend_from_slice(b"GL1ZMAP2");
        out.extend_from_slice(&self.keys.key_bits.to_le_bytes());
        out.extend_from_slice(&ZMAP_UNSTABLE.to_le_bytes());
        out.extend_from_slice(&(self.entries.len() as u64).to_le_bytes());
        out.extend_from_slice(&(self.r.len() as u64).to_le_bytes());
        for (h, e) in self.keys.keys.iter().zip(self.entries.iter()) {
            out.extend_from_slice(&h.to_le_bytes());
            out.extend_from_slice(&e.n_old.to_le_bytes());
            out.extend_from_slice(&e.n_new.to_le_bytes());
            out.extend_from_slice(&e.flags.to_le_bytes());
            out.extend_from_slice(&e.zold.to_le_bytes());
            out.extend_from_slice(&e.znew.to_le_bytes());
            out.extend_from_slice(&0u32.to_le_bytes());
            out.extend_from_slice(&e.off.to_le_bytes());
            out.extend_from_slice(&e.rprev.to_le_bytes());
        }
        for i in 0..self.r.len() {
            out.extend_from_slice(&self.r[i].to_le_bytes());
            out.extend_from_slice(&self.dl[i].to_le_bytes());
            out.extend_from_slice(&self.dr[i].to_le_bytes());
            out.push(self.pf[i]);
        }
        write_atomic(path, &out)
    }

    pub fn load(path: &str) -> Result<ZMap> {
        let b = read_all(path)?;
        ensure!(b.len() >= 32 && (&b[..8] == b"GL1ZMAP2" || &b[..8] == b"GL1ZMAP1"), "{} is not a gl1seq zone map", path);
        let v2 = &b[..8] == b"GL1ZMAP2";
        let (esz, psz) = if v2 { (48usize, 17usize) } else { (40, 12) };
        let key_bits = le_u32(&b[8..12]);
        let unstable = v2 && le_u32(&b[12..16]) & ZMAP_UNSTABLE != 0;
        let n = le_u64(&b[16..24]) as usize;
        let np = le_u64(&b[24..32]) as usize;
        ensure!(b.len() as u128 == 32 + esz as u128 * n as u128 + psz as u128 * np as u128, "{} has the wrong size", path);
        let (mut hashes, mut entries) = (Vec::with_capacity(n), Vec::with_capacity(n));
        for i in 0..n {
            let r = &b[32 + esz * i..];
            hashes.push(le_u64(r));
            let e = ZEntry {
                n_old: le_u32(&r[8..]),
                n_new: le_u32(&r[12..]),
                flags: le_u32(&r[16..]),
                zold: le_u32(&r[20..]),
                znew: le_u32(&r[24..]),
                off: le_u64(&r[32..]),
                rprev: if v2 { le_u64(&r[40..]) } else { RPREV_START },
            };
            ensure!(e.off + e.zold as u64 + e.znew as u64 <= np as u64, "{}: an entry points outside the positions", path);
            entries.push(e);
        }
        ensure!(hashes.windows(2).all(|w| w[0] < w[1]), "{} is not sorted", path);
        let base = 32 + esz * n;
        let (mut rv, mut dl, mut dr, mut pf) = (Vec::with_capacity(np), Vec::with_capacity(np), Vec::with_capacity(np), Vec::with_capacity(np));
        for i in 0..np {
            let x = &b[base + psz * i..];
            if v2 {
                rv.push(le_u64(x));
                dl.push(le_u32(&x[8..]));
                dr.push(le_u32(&x[12..]));
                pf.push(x[16]);
            } else {
                let p = ZPos::v1(le_u64(x), le_u32(&x[8..]));
                rv.push(p.r);
                dl.push(p.dl);
                dr.push(p.dr);
                pf.push(p.pf);
            }
        }
        Ok(ZMap { keys: HSet::new(hashes, key_bits), entries, r: rv, dl, dr, pf, v2, unstable })
    }
}

/// The changes of one sequence in old and in new coordinates, as disjoint sorted intervals (a seam
/// is an empty interval [x, x)): the bases a piece does not cover, every piece boundary inside the
/// sequence, and an end where the first or last piece does not continue the other sequence's end.
/// Every piece boundary is taken, joined or not, which can only add changes (DESIGN §2.7).
pub struct Cores {
    pub old: Vec<(u64, u64)>,
    pub new: Vec<(u64, u64)>,
}

fn merge_cores(mut v: Vec<(u64, u64)>) -> Vec<(u64, u64)> {
    v.sort_unstable();
    let mut out: Vec<(u64, u64)> = Vec::with_capacity(v.len());
    for (a, b) in v {
        if let Some(last) = out.last_mut() {
            if a <= last.1 {
                last.1 = last.1.max(b);
                continue;
            }
        }
        out.push((a, b));
    }
    out
}

impl Cores {
    pub fn of(pieces: &PieceMap, old_len: u64, new_len: u64) -> Cores {
        let by_o = pieces.pieces_by_output(); // (o0, o1, s)
        let mut new = Vec::new();
        let mut old = Vec::new();
        let mut cur = 0u64;
        for &(o0, o1, s) in by_o {
            if o0 > cur {
                new.push((cur, o0));
            }
            for x in [o0, o1] {
                if x > 0 && x < new_len {
                    new.push((x, x));
                }
            }
            cur = cur.max(o1);
            let e = s + (o1 - o0);
            for x in [s, e] {
                if x > 0 && x < old_len {
                    old.push((x, x));
                }
            }
        }
        if cur < new_len {
            new.push((cur, new_len));
        }
        // the old bases no piece copies
        let mut by_s: Vec<(u64, u64)> = by_o.iter().map(|&(o0, o1, s)| (s, s + (o1 - o0))).collect();
        by_s.sort_unstable();
        let mut reach = 0u64;
        for (s, e) in by_s {
            if s > reach {
                old.push((reach, s));
            }
            reach = reach.max(e);
        }
        if reach < old_len {
            old.push((reach, old_len));
        }
        // ends: a sequence whose first (last) piece starts (ends) the other sequence elsewhere
        if let Some(&(o0, _, s)) = by_o.first() {
            if o0 == 0 && s != 0 {
                new.push((0, 0));
            }
        }
        if let Some(&(_, o1, s)) = by_o.last() {
            let e = s + (by_o.last().unwrap().1 - by_o.last().unwrap().0);
            if o1 == new_len && e != old_len {
                new.push((new_len, new_len));
            }
        }
        Cores { old: merge_cores(old), new: merge_cores(new) }
    }

    /// The distance between the k-mer ending at `last` ([last + 1 - k, last + 1)) and the nearest
    /// change of `cores` (0 when it overlaps or touches one); u32::MAX when there is none.
    pub fn dist(cores: &[(u64, u64)], last: u64, k: u64) -> u32 {
        if cores.is_empty() {
            return u32::MAX;
        }
        let l = (last + 1).saturating_sub(k);
        let r = last + 1;
        let j = cores.partition_point(|c| c.0 < r);
        let mut best = u64::MAX;
        let d = |a: u64, b: u64| -> u64 {
            if a < r && b > l {
                0
            } else if b <= l {
                l - b
            } else {
                a - r
            }
        };
        if j > 0 {
            best = best.min(d(cores[j - 1].0, cores[j - 1].1));
        }
        if j < cores.len() {
            best = best.min(d(cores[j].0, cores[j].1));
        }
        best.min(u32::MAX as u64 - 1) as u32
    }

    /// The distances between the k-mer ending at `last` and the nearest change of `cores` on its
    /// left (from the k-mer's first base back to the end of the change) and on its right (from the
    /// base after the k-mer to the change's start): a window [first - a, last + 1 + b) of the
    /// sequence meets a change exactly when a > left or b > right. `NO_CHANGE` for a side without
    /// one; None when a change lies inside the k-mer (a seam strictly inside, or a changed base).
    /// The smaller of the two is `dist`.
    pub fn dist_lr(cores: &[(u64, u64)], last: u64, k: u64) -> Option<(u32, u32)> {
        let l = (last + 1).saturating_sub(k);
        let r = last + 1;
        let j = cores.partition_point(|c| c.0 < r);
        let cap = |x: u64| x.min(u32::MAX as u64 - 1) as u32;
        let mut left = NO_CHANGE;
        if j > 0 {
            let (a, b) = cores[j - 1];
            if a < r && b > l {
                return None;
            }
            left = cap(l - b); // b <= l: disjoint sorted cores, the last one starting before r
        }
        let right = if j < cores.len() { cap(cores[j].0 - r) } else { NO_CHANGE };
        Some((left, right))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn zp(rid: u64, last: u64, strand: u64, dl: u32, dr: u32, pf: u8) -> ZPos {
        ZPos { r: rid << 32 | last << 1 | strand, dl, dr, pf }
    }

    #[test]
    fn roundtrip_and_lookup() {
        let items = vec![
            ZItem { hash: 9, n_old: 4, n_new: 3, changed: true, added: true, removed: true, rprev: 1u64 << 32 | 30 << 1,
                    old: vec![zp(1, 50, 1, 7, 9, 0), zp(1, 40, 0, 0, 0, P_INNER | P_UNSTABLE), zp(1, 60, 0, 0, 0, P_INNER)], new: vec![zp(1, 41, 0, 2, NO_CHANGE, 0)] },
            ZItem { hash: 2, n_old: 1, n_new: 1, changed: false, added: false, removed: false, rprev: RPREV_UNCHANGED, old: vec![], new: vec![zp(0, 5, 1, 900, 950, 0)] },
        ];
        let m = ZMap::new(items, 42).unwrap();
        let dir = std::env::temp_dir().join(format!("gl1seq-zmap-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let p = dir.join("z.zmap");
        m.save(p.to_str().unwrap()).unwrap();
        let r = ZMap::load(p.to_str().unwrap()).unwrap();
        assert!(r.v2 && r.unstable);
        let (e, o, n) = r.get(9).unwrap();
        assert!(e.changed() && e.added() && (e.n_old, e.n_new) == (4, 3) && e.rprev == 1u64 << 32 | 60);
        // sorted by position word; /5's view: position without the strand, the smaller distance (0 if inner)
        assert_eq!(o.clone().map(|i| r.pos(i)).collect::<Vec<_>>(), vec![1u64 << 32 | 40, 1u64 << 32 | 50, 1u64 << 32 | 60]);
        assert_eq!(o.clone().map(|i| r.dist(i)).collect::<Vec<_>>(), vec![0, 7, 0]);
        assert_eq!(o.clone().map(|i| r.r[i] & 1).collect::<Vec<_>>(), vec![0, 1, 0]);
        // removed (unstable) and kept over a change (inner only) are told apart
        assert_eq!(o.clone().map(|i| r.pf[i]).collect::<Vec<_>>(), vec![P_INNER | P_UNSTABLE, 0, P_INNER]);
        // a zone map of a development build of 5.1 (no file flag) reads, but without the flag
        let mut raw = std::fs::read(&p).unwrap();
        raw[12..16].copy_from_slice(&0u32.to_le_bytes());
        let pd = dir.join("zd.zmap");
        std::fs::write(&pd, &raw).unwrap();
        let rd = ZMap::load(pd.to_str().unwrap()).unwrap();
        assert!(rd.v2 && !rd.unstable);
        assert_eq!(n.clone().map(|i| (r.pos(i), r.dl[i], r.dr[i], r.dist(i))).collect::<Vec<_>>(), vec![(1u64 << 32 | 41, 2, NO_CHANGE, 2)]);
        let (e2, o2, n2) = r.get(2).unwrap();
        assert!(!e2.changed() && o2.is_empty() && n2.len() == 1 && r.pos(n2.start) == 5 && r.dist(n2.start) == 900 && e2.rprev == RPREV_UNCHANGED);
        assert!(r.get(3).is_none());
        assert_eq!(r.changed(), 1);
        // a 4.3-5.0 zone map (GL1ZMAP1) reads as /5 read it
        let mut b = Vec::new();
        b.extend_from_slice(b"GL1ZMAP1");
        b.extend_from_slice(&42u32.to_le_bytes());
        b.extend_from_slice(&0u32.to_le_bytes());
        b.extend_from_slice(&1u64.to_le_bytes());
        b.extend_from_slice(&2u64.to_le_bytes());
        b.extend_from_slice(&7u64.to_le_bytes());
        for v in [3u32, 2, 1, 1, 1, 0] {
            b.extend_from_slice(&v.to_le_bytes());
        }
        b.extend_from_slice(&0u64.to_le_bytes());
        for (pp, d) in [(2u64 << 32 | 100, 0u32), (2u64 << 32 | 90, 12)] {
            b.extend_from_slice(&pp.to_le_bytes());
            b.extend_from_slice(&d.to_le_bytes());
        }
        let p1 = dir.join("z1.zmap");
        std::fs::write(&p1, &b).unwrap();
        let r1 = ZMap::load(p1.to_str().unwrap()).unwrap();
        assert!(!r1.v2);
        let (e1, o1, n1) = r1.get(7).unwrap();
        assert!(e1.changed() && e1.rprev == RPREV_START);
        assert_eq!((r1.pos(o1.start), r1.dist(o1.start)), (2u64 << 32 | 100, 0));
        assert_eq!((r1.pos(n1.start), r1.dist(n1.start)), (2u64 << 32 | 90, 12));
        std::fs::remove_dir_all(&dir).ok();
    }

    #[test]
    fn left_right_distances() {
        // changes: a seam at 100, bases [300, 320), a seam at 500
        let c = vec![(100u64, 100u64), (300, 320), (500, 500)];
        // the k-mer [130, 151) (last 150): 30 from the seam on the left, 149 to 300 on the right
        assert_eq!(Cores::dist_lr(&c, 150, 21), Some((30, 149)));
        assert_eq!(Cores::dist(&c, 150, 21), 30);
        // touching the seam (k-mer [100, 121)): left 0; the k-mer [79, 100) touches it on the right
        assert_eq!(Cores::dist_lr(&c, 120, 21), Some((0, 179)));
        assert_eq!(Cores::dist_lr(&c, 99, 21), Some((NO_CHANGE, 0)));
        // the seam strictly inside, a changed base inside: None
        assert_eq!(Cores::dist_lr(&c, 110, 21), None);
        assert_eq!(Cores::dist_lr(&c, 305, 21), None);
        // after the last change
        assert_eq!(Cores::dist_lr(&c, 600, 21), Some((80, NO_CHANGE)));
        // dist is the smaller side, whatever the layout
        let mut x = 0x9e3779b97f4a7c15u64;
        for _ in 0..20000 {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            let last = 20 + x % 700;
            if let Some((l, r)) = Cores::dist_lr(&c, last, 21) {
                assert_eq!(l.min(r), Cores::dist(&c, last, 21), "last {}", last);
            } else {
                assert_eq!(Cores::dist(&c, last, 21), 0);
            }
        }
    }

    #[test]
    fn cores_of_a_mask_and_a_rearrangement() {
        // a mask: [100, 200) replaced by letters in place, coordinates kept
        let p = PieceMap::new(&[(0, 100, 0), (200, 1000, 200)]);
        let c = Cores::of(&p, 1000, 1000);
        assert_eq!(c.new, vec![(100, 200)]);
        assert_eq!(c.old, vec![(100, 200)]);
        assert_eq!(Cores::dist(&c.new, 99, 21), 0); // touches
        assert_eq!(Cores::dist(&c.new, 79, 21), 20);
        assert_eq!(Cores::dist(&c.new, 250, 21), 30);
        assert_eq!(Cores::dist(&c.new, 150, 21), 0);
        // a moved block and a deletion: old [100, 150) moved after [150, 400), old [400, 420) deleted
        let q = PieceMap::new(&[(0, 100, 0), (100, 350, 150), (350, 400, 100), (400, 980, 420)]);
        let c = Cores::of(&q, 1000, 980);
        assert_eq!(c.new, vec![(100, 100), (350, 350), (400, 400)]);
        assert_eq!(c.old, vec![(100, 100), (150, 150), (400, 420)]);
        assert_eq!(Cores::dist(&c.old, 129, 21), 9);
        assert_eq!(Cores::dist(&[], 5, 21), u32::MAX);
    }
}
