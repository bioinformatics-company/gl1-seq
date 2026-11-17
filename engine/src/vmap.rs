//! The vanish map of an update (align/minimap2-sr/4, DESIGN §2.5): for every minimizer hash the old
//! index stores at a k-mer overlapping an old zone while the new index stores it at no k-mer
//! overlapping a new zone, its number of positions in each index and the old-zone positions where
//! it was stored (all of which the new index no longer stores, §2.5).
//!
//! File: "GL1VMAP1", u32 key bits, u32 reserved, u64 entries, u64 positions; then the entries sorted
//! by hash, 32 bytes each (hash u64, n_old u32, n_new u32, offset u64 into the positions, count
//! u32, reserved u32); then the positions, u64 each (sequence id << 32 | the k-mer's last base).

use crate::hset::HSet;
use crate::util::{le_u32, le_u64, read_all, write_atomic, Result};

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct VEntry {
    pub n_old: u32,
    pub n_new: u32,
    pub off: u64,
    pub cnt: u32,
}

pub struct VMap {
    pub keys: HSet,
    pub entries: Vec<VEntry>,
    pub positions: Vec<u64>,
}

impl VMap {
    /// Build from (hash, n_old, n_new, positions); hashes must be distinct.
    pub fn new(mut items: Vec<(u64, u32, u32, Vec<u64>)>, key_bits: u32) -> Result<VMap> {
        items.sort_unstable_by_key(|x| x.0);
        ensure!(items.windows(2).all(|w| w[0].0 < w[1].0), "vanish map: a hash appears twice");
        let mut entries = Vec::with_capacity(items.len());
        let mut positions = Vec::new();
        let mut hashes = Vec::with_capacity(items.len());
        for (h, n_old, n_new, mut pos) in items {
            pos.sort_unstable();
            pos.dedup();
            entries.push(VEntry { n_old, n_new, off: positions.len() as u64, cnt: pos.len() as u32 });
            positions.extend_from_slice(&pos);
            hashes.push(h);
        }
        let keys = HSet::new(hashes, key_bits);
        ensure!(keys.len() == entries.len(), "vanish map: hashes were lost");
        Ok(VMap { keys, entries, positions })
    }

    #[inline(always)]
    pub fn get(&self, h: u64) -> Option<(&VEntry, &[u64])> {
        let i = self.keys.find(h)?;
        let e = &self.entries[i];
        Some((e, &self.positions[e.off as usize..e.off as usize + e.cnt as usize]))
    }

    pub fn len(&self) -> usize {
        self.entries.len()
    }

    pub fn save(&self, path: &str) -> Result<()> {
        let mut out = Vec::with_capacity(32 + self.entries.len() * 32 + self.positions.len() * 8);
        out.extend_from_slice(b"GL1VMAP1");
        out.extend_from_slice(&self.keys.key_bits.to_le_bytes());
        out.extend_from_slice(&0u32.to_le_bytes());
        out.extend_from_slice(&(self.entries.len() as u64).to_le_bytes());
        out.extend_from_slice(&(self.positions.len() as u64).to_le_bytes());
        for (h, e) in self.keys.keys.iter().zip(self.entries.iter()) {
            out.extend_from_slice(&h.to_le_bytes());
            out.extend_from_slice(&e.n_old.to_le_bytes());
            out.extend_from_slice(&e.n_new.to_le_bytes());
            out.extend_from_slice(&e.off.to_le_bytes());
            out.extend_from_slice(&e.cnt.to_le_bytes());
            out.extend_from_slice(&0u32.to_le_bytes());
        }
        for p in &self.positions {
            out.extend_from_slice(&p.to_le_bytes());
        }
        write_atomic(path, &out)
    }

    pub fn load(path: &str) -> Result<VMap> {
        let b = read_all(path)?;
        ensure!(b.len() >= 32 && &b[..8] == b"GL1VMAP1", "{} is not a gl1seq vanish map", path);
        let key_bits = le_u32(&b[8..12]);
        let n = le_u64(&b[16..24]) as usize;
        let np = le_u64(&b[24..32]) as usize;
        ensure!(b.len() == 32 + 32 * n + 8 * np, "{} has the wrong size", path);
        let mut hashes = Vec::with_capacity(n);
        let mut entries = Vec::with_capacity(n);
        for i in 0..n {
            let r = &b[32 + 32 * i..];
            hashes.push(le_u64(r));
            let e = VEntry { n_old: le_u32(&r[8..]), n_new: le_u32(&r[12..]), off: le_u64(&r[16..]), cnt: le_u32(&r[24..]) };
            ensure!(e.off + e.cnt as u64 <= np as u64, "{}: an entry points outside the positions", path);
            entries.push(e);
        }
        ensure!(hashes.windows(2).all(|w| w[0] < w[1]), "{} is not sorted", path);
        let base = 32 + 32 * n;
        let positions: Vec<u64> = (0..np).map(|i| le_u64(&b[base + 8 * i..])).collect();
        let keys = HSet::new(hashes, key_bits);
        Ok(VMap { keys, entries, positions })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn roundtrip_and_lookup() {
        let items = vec![(7u64, 3, 2, vec![5u64 << 32 | 100, 5u64 << 32 | 90]), (3u64, 1, 1, vec![1u64 << 32 | 7]), (900u64, 10, 9, vec![])];
        let m = VMap::new(items, 42).unwrap();
        let dir = std::env::temp_dir().join(format!("gl1seq-vmap-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let p = dir.join("v.vmap");
        m.save(p.to_str().unwrap()).unwrap();
        let r = VMap::load(p.to_str().unwrap()).unwrap();
        let (e, pos) = r.get(7).unwrap();
        assert_eq!((e.n_old, e.n_new), (3, 2));
        assert_eq!(pos, &[5u64 << 32 | 90, 5u64 << 32 | 100]);
        assert_eq!(r.get(3).unwrap().1, &[1u64 << 32 | 7]);
        assert_eq!(r.get(900).unwrap().1.len(), 0);
        assert!(r.get(8).is_none() && r.get(0).is_none());
        std::fs::remove_dir_all(&dir).ok();
    }
}
