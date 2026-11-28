//! A compact, immutable set of minimizer hashes: the keys sorted, with an offset table on their top
//! bits (8 bytes a key plus 4 bytes a bucket, about 4 keys a bucket). A lookup reads one table entry
//! and a few keys. Files: "GL1HSET1", u32 key bits, u32 reserved, u64 count, then the sorted keys.

use crate::util::{le_u32, le_u64, read_all, write_atomic, Result};

pub struct HSet {
    pub keys: Vec<u64>,
    off: Vec<u32>,
    shift: u32,
    pub key_bits: u32,
}

impl HSet {
    /// Build from keys of at most `key_bits` bits (sorted and deduplicated here).
    pub fn new(mut keys: Vec<u64>, key_bits: u32) -> HSet {
        keys.sort_unstable();
        keys.dedup();
        assert!(keys.len() < u32::MAX as usize, "too many keys for a 32-bit offset table");
        let n = keys.len().max(1);
        let lg = 64 - (n as u64).leading_zeros(); // ceil-ish log2
        let b = (lg.saturating_sub(2)).clamp(8, key_bits.min(31));
        let shift = key_bits - b;
        let nb = 1usize << b;
        let mut off = vec![0u32; nb + 1];
        for &k in &keys {
            debug_assert!(key_bits == 64 || k >> key_bits == 0);
            off[(k >> shift) as usize + 1] += 1;
        }
        for i in 0..nb {
            off[i + 1] += off[i];
        }
        HSet { keys, off, shift, key_bits }
    }

    #[inline(always)]
    pub fn contains(&self, k: u64) -> bool {
        let b = (k >> self.shift) as usize;
        if b + 1 >= self.off.len() {
            return false;
        }
        let (lo, hi) = (self.off[b] as usize, self.off[b + 1] as usize);
        if hi - lo <= 8 {
            self.keys[lo..hi].contains(&k)
        } else {
            self.keys[lo..hi].binary_search(&k).is_ok()
        }
    }

    /// The rank of `k` among the keys, if present.
    #[inline(always)]
    pub fn find(&self, k: u64) -> Option<usize> {
        let b = (k >> self.shift) as usize;
        if b + 1 >= self.off.len() {
            return None;
        }
        let (lo, hi) = (self.off[b] as usize, self.off[b + 1] as usize);
        if hi - lo <= 8 {
            self.keys[lo..hi].iter().position(|&x| x == k).map(|i| lo + i)
        } else {
            self.keys[lo..hi].binary_search(&k).ok().map(|i| lo + i)
        }
    }

    pub fn len(&self) -> usize {
        self.keys.len()
    }

    pub fn is_empty(&self) -> bool {
        self.keys.is_empty()
    }

    pub fn bytes(&self) -> usize {
        self.keys.len() * 8 + self.off.len() * 4
    }

    pub fn save(&self, path: &str) -> Result<()> {
        let mut out = Vec::with_capacity(24 + self.keys.len() * 8);
        out.extend_from_slice(b"GL1HSET1");
        out.extend_from_slice(&self.key_bits.to_le_bytes());
        out.extend_from_slice(&0u32.to_le_bytes());
        out.extend_from_slice(&(self.keys.len() as u64).to_le_bytes());
        for k in &self.keys {
            out.extend_from_slice(&k.to_le_bytes());
        }
        write_atomic(path, &out)
    }

    pub fn load(path: &str) -> Result<HSet> {
        let b = read_all(path)?;
        ensure!(b.len() >= 24 && &b[..8] == b"GL1HSET1", "{} is not a gl1seq hash set", path);
        let key_bits = le_u32(&b[8..12]);
        let n = le_u64(&b[16..24]) as usize;
        ensure!(b.len() == 24 + 8 * n, "{} has the wrong size", path);
        let keys: Vec<u64> = (0..n).map(|i| le_u64(&b[24 + 8 * i..])).collect();
        ensure!(keys.windows(2).all(|w| w[0] < w[1]), "{} is not sorted", path);
        Ok(HSet::new(keys, key_bits))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn membership() {
        let mut s = 7u64;
        let mut keys = Vec::new();
        for _ in 0..100000 {
            s = crate::hash::mix64(s.wrapping_add(1));
            keys.push(s & ((1 << 42) - 1));
        }
        let h = HSet::new(keys.clone(), 42);
        for &k in &keys {
            assert!(h.contains(k));
        }
        let mut sorted = keys.clone();
        sorted.sort_unstable();
        let mut miss = 0;
        for i in 0..100000u64 {
            let k = crate::hash::mix64(i ^ 0xdead) & ((1 << 42) - 1);
            if h.contains(k) != sorted.binary_search(&k).is_ok() {
                miss += 1;
            }
        }
        assert_eq!(miss, 0);
        let e = HSet::new(Vec::new(), 42);
        assert!(!e.contains(0) && !e.contains(12345));
    }
}
