//! A BAI index built as htslib 1.21 builds it when `samtools index` reads a BAM (hts.c:
//! hts_idx_push, hts_idx_finish with update_loff and compress_binning; sam.c: bam_index), from the
//! records in file order with their virtual offsets. Bins are written in the order of htslib's hash
//! table (KhOrder), so the file is samtools' index byte for byte; bench/v4/evaluate.compare_bai
//! compares indexes as readers use them (bin order aside), and bench/v4/check_bai.py does both on
//! references of human length.

use std::collections::BTreeMap;

const MIN_SHIFT: u32 = 14;
const N_LVLS: u32 = 5;
const N_BINS: u32 = 37449; // ((1 << 18) - 1) / 7
const META_BIN: u32 = N_BINS + 1;
const MIN_MARKER_DIST: u64 = 0x10000;

#[inline]
pub fn reg2bin(beg: i64, end: i64) -> u32 {
    let mut s = MIN_SHIFT;
    let mut t: i64 = ((1i64 << ((N_LVLS << 1) + N_LVLS)) - 1) / 7;
    let end = end - 1;
    let mut l = N_LVLS;
    while l > 0 {
        if beg >> s == end >> s {
            return (t + (beg >> s)) as u32;
        }
        l -= 1;
        s += 3;
        t -= 1i64 << ((l << 1) + l);
    }
    0
}

#[inline]
fn bin_first(l: u32) -> u32 {
    ((1u32 << ((l << 1) + l)) - 1) / 7
}

#[inline]
fn bin_parent(b: u32) -> u32 {
    (b - 1) >> 3
}

/// Where htslib's hash table of bins puts each bin (klib khash.h as in htslib 1.21: integer keys
/// hashed to themselves, triangular probing, growth at 0.77 with the kick-out rehash). Only the
/// buckets are kept, so that the index lists its bins in the order samtools writes them.
#[derive(Clone, Default)]
struct KhOrder {
    keys: Vec<u32>,
    flags: Vec<u8>, // per bucket, as khash's two bits: 2 empty, 1 deleted, 0 occupied
    n_buckets: u32,
    size: u32,
    n_occupied: u32,
    upper_bound: u32,
}

impl KhOrder {
    fn upper(n: u32) -> u32 {
        (n as f64 * 0.77 + 0.5) as u32
    }

    fn resize(&mut self, want: u32) {
        let mut n = want.wrapping_sub(1); // kroundup32
        n |= n >> 1;
        n |= n >> 2;
        n |= n >> 4;
        n |= n >> 8;
        n |= n >> 16;
        n = n.wrapping_add(1).max(4);
        if self.size >= Self::upper(n) {
            return;
        }
        let mut nf = vec![2u8; n as usize];
        if self.n_buckets < n {
            self.keys.resize(n as usize, 0);
        }
        let mask = n - 1;
        for j in 0..self.n_buckets as usize {
            if self.flags[j] != 0 {
                continue;
            }
            let mut key = self.keys[j];
            self.flags[j] |= 1;
            loop {
                let (mut i, mut step) = (key & mask, 0u32);
                while nf[i as usize] & 2 == 0 {
                    step += 1;
                    i = (i + step) & mask;
                }
                nf[i as usize] &= !2;
                if i < self.n_buckets && self.flags[i as usize] == 0 {
                    std::mem::swap(&mut key, &mut self.keys[i as usize]);
                    self.flags[i as usize] |= 1;
                } else {
                    self.keys[i as usize] = key;
                    break;
                }
            }
        }
        self.keys.truncate(n as usize);
        self.flags = nf;
        self.n_buckets = n;
        self.n_occupied = self.size;
        self.upper_bound = Self::upper(n);
    }

    fn put(&mut self, key: u32) {
        if self.n_occupied >= self.upper_bound {
            if self.n_buckets > self.size << 1 {
                self.resize(self.n_buckets - 1);
            } else {
                self.resize(self.n_buckets + 1);
            }
        }
        let (nb, mask) = (self.n_buckets, self.n_buckets - 1);
        let (mut x, mut site) = (nb, nb);
        let mut i = key & mask;
        if self.flags[i as usize] & 2 != 0 {
            x = i;
        } else {
            let (last, mut step) = (i, 0u32);
            while self.flags[i as usize] & 2 == 0 && (self.flags[i as usize] & 1 != 0 || self.keys[i as usize] != key) {
                if self.flags[i as usize] & 1 != 0 {
                    site = i;
                }
                step += 1;
                i = (i + step) & mask;
                if i == last {
                    x = site;
                    break;
                }
            }
            if x == nb {
                x = if self.flags[i as usize] & 2 != 0 && site != nb { site } else { i };
            }
        }
        let f = self.flags[x as usize];
        if f & 2 != 0 {
            self.n_occupied += 1;
        }
        if f != 0 {
            self.keys[x as usize] = key;
            self.flags[x as usize] = 0;
            self.size += 1;
        }
    }

    /// The keys in bucket order.
    fn order(&self) -> impl Iterator<Item = u32> + '_ {
        (0..self.n_buckets as usize).filter(|&j| self.flags[j] == 0).map(|j| self.keys[j])
    }
}

pub struct Bai {
    bidx: Vec<Option<BTreeMap<u32, Vec<(u64, u64)>>>>,
    kh: Vec<KhOrder>,
    lidx: Vec<Vec<u64>>,
    save_bin: u32,
    save_tid: i64,
    save_off: u64,
    last_bin: u32,
    last_tid: i64,
    last_coor: i64,
    last_off: u64,
    off_beg: u64,
    off_end: u64,
    n_mapped: u64,
    n_unmapped: u64,
    n_no_coor: u64,
    finished: bool,
}

impl Bai {
    /// An index of a BAM with `n_ref` sequences whose first record starts at `offset0`.
    pub fn new(n_ref: usize, offset0: u64) -> Bai {
        Bai {
            bidx: vec![None; n_ref],
            kh: vec![KhOrder::default(); n_ref],
            lidx: vec![Vec::new(); n_ref],
            save_bin: u32::MAX,
            save_tid: -1,
            save_off: offset0,
            last_bin: u32::MAX,
            last_tid: -1,
            last_coor: 0xffff_ffff,
            last_off: offset0,
            off_beg: offset0,
            off_end: offset0,
            n_mapped: 0,
            n_unmapped: 0,
            n_no_coor: 0,
            finished: false,
        }
    }

    fn insert_b(&mut self, tid: i64, bin: u32, u: u64, v: u64) {
        self.kh[tid as usize].put(bin);
        let b = self.bidx[tid as usize].get_or_insert_with(BTreeMap::new);
        b.entry(bin).or_default().push((u, v));
    }

    /// The next record: its reference, [beg, end) (bam_endpos), the virtual offset just after it,
    /// and whether it is mapped (hts_idx_push).
    pub fn push(&mut self, tid: i32, beg: i64, end: i64, offset: u64, mapped: bool) -> Result<(), String> {
        let tid = tid as i64;
        let (mut beg, mut end) = if tid < 0 { (-1i64, 0i64) } else { (beg, end) };
        if tid >= self.bidx.len() as i64 {
            return Err(format!("record on sequence {} of {}", tid, self.bidx.len()));
        }
        if self.last_tid != tid || (self.last_tid >= 0 && tid < 0) {
            if tid >= 0 && self.n_no_coor > 0 {
                return Err("records without coordinates are not all at the end".into());
            }
            if tid >= 0 && self.bidx[tid as usize].is_some() {
                return Err(format!("the records of sequence {} are not together", tid));
            }
            self.last_tid = tid;
            self.last_bin = u32::MAX;
        } else if tid >= 0 && self.last_coor > beg {
            return Err(format!("unsorted positions on sequence {}: {} after {}", tid, beg + 1, self.last_coor + 1));
        }
        if end < beg {
            end = beg;
        }
        if tid >= 0 {
            if self.bidx[tid as usize].is_none() {
                self.bidx[tid as usize] = Some(BTreeMap::new());
            }
            if beg < 0 {
                beg = 0;
            }
            if end <= 0 {
                end = 1;
            }
            // linear index: every 16-kb window the record overlaps, first record wins
            let l = &mut self.lidx[tid as usize];
            let (b, e) = ((beg >> MIN_SHIFT) as usize, ((end - 1) >> MIN_SHIFT) as usize);
            if l.len() < e + 1 {
                l.resize(e + 1, u64::MAX);
            }
            for x in l.iter_mut().take(e + 1).skip(b) {
                if *x == u64::MAX {
                    *x = self.last_off;
                }
            }
        } else {
            self.n_no_coor += 1;
        }
        let bin = reg2bin(beg, end);
        if self.last_bin != bin {
            if self.save_bin != u32::MAX {
                let (t, sb, so, lo) = (self.save_tid, self.save_bin, self.save_off, self.last_off);
                self.insert_b(t, sb, so, lo);
            }
            if self.last_bin == u32::MAX && self.save_bin != u32::MAX {
                self.off_end = self.last_off;
                let (t, ob, oe, nm, nu) = (self.save_tid, self.off_beg, self.off_end, self.n_mapped, self.n_unmapped);
                self.insert_b(t, META_BIN, ob, oe);
                self.insert_b(t, META_BIN, nm, nu);
                self.n_mapped = 0;
                self.n_unmapped = 0;
                self.off_beg = self.off_end;
            }
            self.save_off = self.last_off;
            self.save_bin = bin;
            self.last_bin = bin;
            self.save_tid = tid;
        }
        if mapped {
            self.n_mapped += 1;
        } else {
            self.n_unmapped += 1;
        }
        self.last_off = offset;
        self.last_coor = beg;
        Ok(())
    }

    /// Close the index at `final_offset`, the virtual offset where reading ends (the EOF member).
    pub fn finish(&mut self, final_offset: u64) {
        if self.finished {
            return;
        }
        if self.save_tid >= 0 {
            let (t, sb, so, ob, nm, nu) = (self.save_tid, self.save_bin, self.save_off, self.off_beg, self.n_mapped, self.n_unmapped);
            self.insert_b(t, sb, so, final_offset);
            self.insert_b(t, META_BIN, ob, final_offset);
            self.insert_b(t, META_BIN, nm, nu);
        }
        for i in 0..self.bidx.len() {
            self.finalize_ref(i);
        }
        self.finished = true;
    }

    /// The index of the sequences 0 ..= `through` alone (5.7), while the records of a later sequence
    /// are being added: those sequences' bins and windows are complete once a record of a later
    /// sequence (or one without coordinates) has been pushed, and are finished as `finish` finishes
    /// them; later sequences are left empty and n_no_coor is 0. A reader of those sequences' regions
    /// gets from it exactly what it gets from the final index.
    pub fn partial_bytes(&self, through: usize) -> Vec<u8> {
        let mut b = Bai {
            bidx: self.bidx.clone(),
            kh: self.kh.clone(),
            lidx: self.lidx.clone(),
            n_no_coor: 0,
            finished: true,
            ..*self
        };
        for i in 0..b.bidx.len() {
            if i <= through {
                b.finalize_ref(i);
            } else {
                b.bidx[i] = None;
                b.lidx[i].clear();
            }
        }
        b.to_bytes()
    }

    /// `finish`'s work on one sequence: the empty windows filled, small bins joined into their
    /// parents, chunks that touch merged (htslib's update_loff and compress_binning).
    fn finalize_ref(&mut self, i: usize) {
        {
            // update_loff (htslib >= 1.10): an empty window takes the offset of the window after
            // it (the last window always has a record)
            let lidx = &mut self.lidx[i];
            if lidx.len() >= 2 {
                for l in (0..lidx.len() - 1).rev() {
                    if lidx[l] == u64::MAX {
                        lidx[l] = lidx[l + 1];
                    }
                }
            }
            // compress_binning: a bin whose chunks span less than 64 kB of compressed data joins
            // its parent (when the parent exists), level by level from the bottom
            if let Some(b) = self.bidx[i].as_mut() {
                for lv in (1..=N_LVLS).rev() {
                    let start = bin_first(lv);
                    let keys: Vec<u32> = b.keys().copied().filter(|&k| k < N_BINS && k >= start).collect();
                    for k in keys {
                        let Some(p) = b.get_mut(&k) else { continue };
                        if lv < N_LVLS && p.len() > 1 {
                            p.sort_unstable();
                        }
                        if (p[p.len() - 1].1 >> 16).wrapping_sub(p[0].0 >> 16) < MIN_MARKER_DIST {
                            let par = bin_parent(k);
                            if b.contains_key(&par) {
                                let moved = b.remove(&k).unwrap();
                                b.get_mut(&par).unwrap().extend(moved);
                            }
                        }
                    }
                }
                // bin 0 took the chunks of its children after its own: sorted before joining, as
                // htslib 1.21 does (5.0.0 joined them unsorted and lost chunks on references longer
                // than 64 Mb; bench/v4/check_bai.py)
                if let Some(p) = b.get_mut(&0) {
                    p.sort_unstable();
                }
                // merge chunks that start in the block where the previous one ends
                for (&k, p) in b.iter_mut() {
                    if k >= N_BINS || p.is_empty() {
                        continue;
                    }
                    let mut m = 0usize;
                    for l in 1..p.len() {
                        if p[m].1 >> 16 >= p[l].0 >> 16 {
                            if p[m].1 < p[l].1 {
                                p[m].1 = p[l].1;
                            }
                        } else {
                            m += 1;
                            p[m] = p[l];
                        }
                    }
                    p.truncate(m + 1);
                }
            }
        }
    }

    /// The index file (BAI format, SAM specification §5.2), with n_no_coor at the end.
    pub fn to_bytes(&self) -> Vec<u8> {
        let mut o = Vec::new();
        o.extend_from_slice(b"BAI\x01");
        o.extend_from_slice(&(self.bidx.len() as i32).to_le_bytes());
        for i in 0..self.bidx.len() {
            match &self.bidx[i] {
                Some(b) => {
                    o.extend_from_slice(&(b.len() as i32).to_le_bytes());
                    // in htslib's hash-table order (bins joined into their parents are gone)
                    for k in self.kh[i].order() {
                        let Some(p) = b.get(&k) else { continue };
                        o.extend_from_slice(&k.to_le_bytes());
                        o.extend_from_slice(&(p.len() as i32).to_le_bytes());
                        for &(u, v) in p {
                            o.extend_from_slice(&u.to_le_bytes());
                            o.extend_from_slice(&v.to_le_bytes());
                        }
                    }
                }
                None => o.extend_from_slice(&0i32.to_le_bytes()),
            }
            let l = &self.lidx[i];
            o.extend_from_slice(&(l.len() as i32).to_le_bytes());
            for &x in l {
                o.extend_from_slice(&x.to_le_bytes());
            }
        }
        o.extend_from_slice(&self.n_no_coor.to_le_bytes());
        o
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn bins_as_htslib() {
        assert_eq!(reg2bin(0, 1), 4681);
        assert_eq!(reg2bin(16383, 16385), 585); // crosses a 16-kb window: one level up
        assert_eq!(reg2bin(-1, 0), 4680); // records without coordinates (never stored)
        assert_eq!(reg2bin(0, 1 << 29), 0);
    }

    #[test]
    fn small_index() {
        // two sequences, records in two blocks, then one record without coordinates
        let mut b = Bai::new(2, 100 << 16);
        b.push(0, 10, 160, 100 << 16 | 300, true).unwrap();
        b.push(0, 20, 170, 100 << 16 | 600, false).unwrap();
        b.push(0, 70000, 70150, 200 << 16, true).unwrap();
        b.push(1, 5, 155, 200 << 16 | 400, true).unwrap();
        b.push(-1, 0, 0, 200 << 16 | 700, false).unwrap();
        assert!(b.push(0, 1, 2, 0, true).is_err());
        b.finish(300 << 16);
        let x = b.to_bytes();
        assert_eq!(&x[..4], b"BAI\x01");
        assert_eq!(&x[x.len() - 8..], &1u64.to_le_bytes());
        let m = b.bidx[0].as_ref().unwrap().get(&META_BIN).unwrap();
        assert_eq!(m[1], (2, 1)); // mapped, unmapped
        assert_eq!(b.lidx[0][0], 100 << 16);
        assert_eq!(b.lidx[0][4], 100 << 16 | 600); // window of 70000: offset of the record's start
        assert_eq!(b.lidx[0][2], 100 << 16 | 600); // empty windows take the next window's offset
    }

    /// The partial index of the first sequences, taken when the first record of a later sequence is
    /// pushed, is the final index of those sequences alone (later ones empty, no n_no_coor).
    #[test]
    fn partial_index_is_the_final_one_of_its_sequences() {
        let mut recs: Vec<(i32, i64, i64)> = Vec::new();
        let mut x = 17u64;
        for t in 0..3 {
            let mut p = 0i64;
            for _ in 0..3000 {
                x = x.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                p += (x >> 54) as i64;
                let len = if (x >> 20) & 15 == 0 { 20000 } else { 150 };
                recs.push((t, p, p + len));
            }
        }
        recs.push((-1, 0, 0));
        let off = |i: usize| ((i as u64 / 40) * 30000 + 100) << 16 | ((i as u64 % 40) * 1000);
        let mut full = Bai::new(3, 100 << 16);
        let mut parts = Vec::new();
        for (i, &(t, s, e)) in recs.iter().enumerate() {
            full.push(t, s, e, off(i + 1), t >= 0).unwrap();
            if i + 1 < recs.len() && recs[i + 1].0 != t {
                // the next record starts another sequence: once it is pushed, sequence t is complete
                parts.push((t, i + 1));
            }
        }
        let mut grow = Bai::new(3, 100 << 16);
        let mut pushed = 0usize;
        let mut checked = 0;
        for (t, upto) in parts {
            while pushed <= upto {
                let (tt, s, e) = recs[pushed];
                grow.push(tt, s, e, off(pushed + 1), tt >= 0).unwrap();
                pushed += 1;
            }
            let got = grow.partial_bytes(t as usize);
            // the same sequences alone, finished where the next sequence's first record starts
            let mut alone = Bai::new(3, 100 << 16);
            for (i, &(tt, s, e)) in recs.iter().enumerate().take(upto) {
                alone.push(tt, s, e, off(i + 1), tt >= 0).unwrap();
            }
            alone.finish(off(upto));
            let mut want = alone.to_bytes();
            let n = want.len();
            want[n - 8..].copy_from_slice(&0u64.to_le_bytes());
            assert_eq!(got, want, "through sequence {}", t);
            checked += 1;
        }
        assert_eq!(checked, 3);
        full.finish(off(recs.len()) + (1 << 16));
    }

    #[test]
    fn bin0_keeps_the_chunks_of_its_children() {
        // a reference of 200 Mb: a read alone in the first 64-Mb bin (across 16 Mb), reads across
        // 64 Mb and 128 Mb (bin 0) and reads between them, each record in a block of its own. The
        // 64-Mb bin joins bin 0 after bin 0's own chunks; 5.0.0 joined them unsorted, and the
        // chunk at 16 Mb was lost behind the one at 128 Mb (htslib 1.21 sorts bin 0 first).
        let recs = [(1000, 1150), (16_777_141, 16_777_291), (30_000_000, 30_000_150), (67_108_789, 67_108_939),
                    (100_000_000, 100_000_150), (134_217_653, 134_217_803), (150_000_000, 150_000_150)];
        assert_eq!(reg2bin(recs[1].0, recs[1].1), 1);
        assert_eq!(reg2bin(recs[3].0, recs[3].1), 0);
        let mut b = Bai::new(1, 0);
        for (i, &(s, e)) in recs.iter().enumerate() {
            b.push(0, s, e, ((i as u64) * 10 + 5) << 16, true).unwrap();
        }
        b.finish(200 << 16);
        let bin0 = b.bidx[0].as_ref().unwrap().get(&0).unwrap();
        let start = |i: u64| if i == 0 { 0 } else { ((i - 1) * 10 + 5) << 16 };
        assert_eq!(bin0, &vec![(start(1), start(2)), (start(3), start(4)), (start(5), start(6))]);
        assert!(!b.bidx[0].as_ref().unwrap().contains_key(&1));
    }
}
