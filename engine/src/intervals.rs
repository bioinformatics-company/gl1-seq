//! Half-open intervals and the piece map of a verified certificate: which output interval copies
//! which input interval, as `gl1seq.reuse.Change` computes it (images, part images, the unique
//! image a reused record moves through).

pub type Iv = (u64, u64);

/// Sort, clip to [lo, hi), drop empty intervals and merge overlapping or touching ones.
pub fn merge(mut iv: Vec<(i64, i64)>, lo: i64, hi: i64) -> Vec<Iv> {
    for x in iv.iter_mut() {
        x.0 = x.0.max(lo);
        x.1 = x.1.min(hi);
    }
    iv.retain(|x| x.1 > x.0);
    iv.sort_unstable();
    let mut out: Vec<Iv> = Vec::with_capacity(iv.len());
    for (a, b) in iv {
        let (a, b) = (a as u64, b as u64);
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

/// Merged intervals with membership and overlap queries.
#[derive(Clone, Default, Debug)]
pub struct IvSet {
    pub iv: Vec<Iv>,
}

impl IvSet {
    pub fn new(iv: Vec<Iv>) -> IvSet {
        let v: Vec<(i64, i64)> = iv.into_iter().map(|(a, b)| (a as i64, b as i64)).collect();
        IvSet { iv: merge(v, 0, i64::MAX) }
    }

    #[inline]
    pub fn contains(&self, p: u64) -> bool {
        let i = self.iv.partition_point(|x| x.0 <= p);
        i > 0 && p < self.iv[i - 1].1
    }

    /// Whether [a, b) meets any interval.
    #[inline]
    pub fn overlaps(&self, a: u64, b: u64) -> bool {
        if b <= a {
            return false;
        }
        let i = self.iv.partition_point(|x| x.0 < b);
        i > 0 && self.iv[i - 1].1 > a
    }

    pub fn total(&self) -> u64 {
        self.iv.iter().map(|x| x.1 - x.0).sum()
    }

    pub fn is_empty(&self) -> bool {
        self.iv.is_empty()
    }
}

/// The copied pieces of one sequence's certificate: output [o0, o1) copies input [s, s + o1 - o0).
#[derive(Clone, Debug)]
pub struct PieceMap {
    by_s: Vec<(u64, u64, u64)>, // (s, e, o0), sorted by s
    reach: Vec<u64>,            // running maximum of e
    by_o: Vec<(u64, u64, u64)>, // (o0, o1, s), sorted by o0
}

impl PieceMap {
    pub fn new(pieces: &[(u64, u64, u64)]) -> PieceMap {
        let mut by_s: Vec<(u64, u64, u64)> = pieces.iter().map(|&(o0, o1, s)| (s, s + (o1 - o0), o0)).collect();
        by_s.sort_unstable();
        let mut reach = Vec::with_capacity(by_s.len());
        let mut m = 0u64;
        for x in &by_s {
            m = m.max(x.1);
            reach.push(m);
        }
        let mut by_o: Vec<(u64, u64, u64)> = pieces.to_vec();
        by_o.sort_unstable();
        PieceMap { by_s, reach, by_o }
    }

    /// The identity of a sequence of length n.
    pub fn identity(n: u64) -> PieceMap {
        PieceMap::new(&[(0, n, 0)])
    }

    /// Strict images of input [a, b): one per piece that contains it.
    pub fn images(&self, a: u64, b: u64) -> Vec<Iv> {
        let mut out = Vec::new();
        let mut i = self.by_s.partition_point(|x| x.0 <= a);
        while i > 0 {
            i -= 1;
            if self.reach[i] <= a {
                break;
            }
            let (s, e, o0) = self.by_s[i];
            if s <= a && b <= e {
                out.push((o0 + a - s, o0 + b - s));
            }
        }
        out.sort_unstable();
        out
    }

    /// The offset (new - old) of the unique piece containing input [a, b), if exactly one does.
    #[inline]
    pub fn shift(&self, a: u64, b: u64) -> Option<i64> {
        let mut found: Option<i64> = None;
        let mut i = self.by_s.partition_point(|x| x.0 <= a);
        while i > 0 {
            i -= 1;
            if self.reach[i] <= a {
                break;
            }
            let (s, e, o0) = self.by_s[i];
            if s <= a && b <= e {
                if found.is_some() {
                    return None;
                }
                found = Some(o0 as i64 - s as i64);
            }
        }
        found
    }

    /// Images of the parts of input [a, b) that pieces contain (one per piece).
    pub fn part_images(&self, a: u64, b: u64) -> Vec<Iv> {
        let mut out = Vec::new();
        let mut i = self.by_s.partition_point(|x| x.0 < b);
        while i > 0 {
            i -= 1;
            if self.reach[i] <= a {
                break;
            }
            let (s, e, o0) = self.by_s[i];
            let (lo, hi) = (a.max(s), b.min(e));
            if lo < hi {
                out.push((o0 + lo - s, o0 + hi - s));
            }
        }
        out.sort_unstable();
        out
    }

    /// Input intervals whose copies are the parts of output [a, b) inside pieces.
    pub fn preimages(&self, a: u64, b: u64) -> Vec<Iv> {
        let mut out = Vec::new();
        let i0 = self.by_o.partition_point(|x| x.1 <= a);
        for &(o0, o1, s) in &self.by_o[i0..] {
            if o0 >= b {
                break;
            }
            let (lo, hi) = (a.max(o0), b.min(o1));
            if lo < hi {
                out.push((s + lo - o0, s + hi - o0));
            }
        }
        out
    }

    /// The pieces in output order: (o0, o1, s).
    pub fn pieces_by_output(&self) -> &[(u64, u64, u64)] {
        &self.by_o
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn piece_map() {
        // input 0..100: [0,40) kept, [40,50) deleted, [50,100) moved to the front, [60,70) copied twice
        let pm = PieceMap::new(&[(0, 50, 50), (50, 90, 0), (90, 100, 60)]);
        assert_eq!(pm.images(10, 20), vec![(60, 70)]);
        assert_eq!(pm.shift(10, 20), Some(50));
        assert_eq!(pm.images(60, 65), vec![(10, 15), (90, 95)]);
        assert_eq!(pm.shift(60, 65), None);
        assert_eq!(pm.shift(38, 42), None);
        assert_eq!(pm.part_images(35, 55), vec![(0, 5), (85, 90)]);
        assert_eq!(pm.preimages(0, 10), vec![(50, 60)]);
        assert_eq!(pm.preimages(45, 95), vec![(95, 100), (0, 40), (60, 65)]);
        let s = IvSet::new(vec![(5, 10), (8, 12), (20, 30)]);
        assert_eq!(s.iv, vec![(5, 12), (20, 30)]);
        assert!(s.contains(5) && s.contains(11) && !s.contains(12) && s.contains(29) && !s.contains(30));
        assert!(s.overlaps(0, 6) && !s.overlaps(12, 20) && s.overlaps(19, 21) && !s.overlaps(30, 40));
    }
}
