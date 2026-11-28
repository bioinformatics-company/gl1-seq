//! k-mers of reads as minimap2 sees them: 2-bit codes from minimap2's own table (sketch.c
//! `seq_nt4_table`: A/a 0, C/c 1, G/g 2, T/t/U/u 3, bytes 0-3 as themselves, all else ambiguous),
//! canonical k-mers (the smaller of the forward and reverse-complement values, first base most
//! significant), minimap2's hash, and the candidate minimizers of DESIGN §2.3.

use crate::hash::mm_hash64;

pub const INVALID: u64 = u64::MAX;

pub static NT4: [u8; 256] = {
    let mut t = [4u8; 256];
    t[0] = 0;
    t[1] = 1;
    t[2] = 2;
    t[3] = 3;
    t[b'A' as usize] = 0;
    t[b'a' as usize] = 0;
    t[b'C' as usize] = 1;
    t[b'c' as usize] = 1;
    t[b'G' as usize] = 2;
    t[b'g' as usize] = 2;
    t[b'T' as usize] = 3;
    t[b't' as usize] = 3;
    t[b'U' as usize] = 3;
    t[b'u' as usize] = 3;
    t
};

/// Per-thread scratch space for the window computations.
pub struct Sketcher {
    pub k: usize,
    pub w: usize,
    mask: u64,
    shift: u32,
    hr: Box<[u64; 256]>,
    #[cfg_attr(not(test), allow(dead_code))]
    dh: Box<[u64; 256]>,
    zr: Box<[u8; 256]>,
    mk: Box<[bool; 256]>,
    dq: Box<[usize; 256]>,
    rc: Vec<u8>,
    // `scan_clean`'s arrays: hashes, strands, block prefix and suffix extrema, window minima
    hv: Vec<u64>,
    zv: Vec<u8>,
    ga: Vec<u64>,
    ha: Vec<u64>,
    mw: Vec<u64>,
    cb: Vec<u32>,
}

/// The reverse complement of a read as minimap2 builds it before sketching (misc.c
/// `seq_comp_table` through bseq.c `mm_revcomp_bseq`): A/a and T/t, C/c and G/g swap, U/u reads as
/// T; every other byte is ambiguous before and after, written as N.
pub fn revcomp_into(seq: &[u8], out: &mut Vec<u8>) {
    out.clear();
    out.extend(seq.iter().rev().map(|&b| match NT4[b as usize] {
        0 => b'T',
        1 => b'G',
        2 => b'C',
        3 => b'A',
        _ => b'N',
    }));
}

impl Sketcher {
    pub fn new(k: usize, w: usize) -> Sketcher {
        assert!((1..=28).contains(&k) && k % 2 == 1, "k must be odd and at most 28");
        assert!((1..256).contains(&w));
        Sketcher {
            k,
            w,
            mask: (1u64 << (2 * k)) - 1,
            shift: 2 * (k as u32 - 1),
            hr: Box::new([0; 256]),
            dh: Box::new([0; 256]),
            zr: Box::new([0; 256]),
            mk: Box::new([false; 256]),
            dq: Box::new([0; 256]),
            rc: Vec::new(),
            hv: Vec::new(),
            zv: Vec::new(),
            ga: Vec::new(),
            ha: Vec::new(),
            mw: Vec::new(),
            cb: Vec::new(),
        }
    }

    /// Append the candidates of a read pair on the strands minimap2 -x sr sketches (DESIGN §2.3):
    /// read 1 as given, read 2 reverse-complemented (map.c `worker_for`: the sr preset's pe_ori is
    /// FR, so segment 2 goes through `mm_revcomp_bseq` before `mm_sketch`). The candidates of a
    /// sequence cover the minimizers `mm_sketch` emits for that sequence, not for its reverse
    /// complement: `mm_sketch` treats the two ends of a sequence differently (its first-window case
    /// writes the copies of the minimum of the first w - 1 k-mers before the w-th is compared), so a
    /// minimizer it emits at the start of a strand need not be the minimum of any whole window. 4.1
    /// took read 2 as given; on NA12878 it missed the minimizer of a poly-G tail,
    /// CCCCCCCCCCCCCCCCCCCCC on minimap2's strand, which seeded a tied placement, and the pair was
    /// reused when full re-mapping placed it elsewhere (4.2.1 added the reverse complement; 4.3 takes
    /// minimap2's strands only, which the tests check against the port of `mm_sketch`). Each
    /// candidate appears once per position it is marked at, so a hash twice in the list is a
    /// minimizer that can occur at two query positions.
    pub fn pair_candidates(&mut self, s1: &[u8], s2: &[u8], out: &mut Vec<u64>) {
        self.candidates(s1, out);
        let mut rc = std::mem::take(&mut self.rc);
        revcomp_into(s2, &mut rc);
        self.candidates(&rc, out);
        self.rc = rc;
    }

    /// `pair_candidates` with each candidate's *instance* beside its hash (DESIGN §2.8):
    /// `seg << 31 | strand << 30 | q`, where seg is 0 for read 1 and 1 for read 2 reverse-complemented
    /// (minimap2's segments), strand is minimap2's `z` (1 when the reverse complement of the k-mer is
    /// the smaller, the one hashed) and q the k-mer's last base in that segment. The hashes are the
    /// ones `pair_candidates` writes, in the same order.
    pub fn pair_instances(&mut self, s1: &[u8], s2: &[u8], out: &mut Vec<u64>, info: &mut Vec<u32>) {
        self.scan::<true>(s1, 0, out, info);
        let mut rc = std::mem::take(&mut self.rc);
        revcomp_into(s2, &mut rc);
        self.scan::<true>(&rc, 1, out, info);
        self.rc = rc;
    }

    /// Append to `out` the hashes of the candidate minimizers of `seq` (DESIGN §2.3): every valid
    /// k-mer equal to the minimum of a window of w consecutive positions whose k-mers after the
    /// first are all valid, or of the last window (positions n-w..n; the whole read when it has fewer than w
    /// positions), which mm_sketch emits at the end whatever it holds. Every minimizer mm_sketch
    /// emits is such a minimum (with ties: all equal copies count), so this is a superset. Each
    /// candidate position is reported once, in position order.
    ///
    /// One pass with a monotone deque of positions whose hashes do not decrease from front to back
    /// (a position is dropped only for a strictly smaller later hash, so every position of a window
    /// holding the window's minimum is in the deque's front run).
    pub fn candidates(&mut self, seq: &[u8], out: &mut Vec<u64>) {
        let mut none = Vec::new();
        self.scan::<false>(seq, 0, out, &mut none);
    }

    /// The candidates of `seq` (see `candidates`); with INFO, each one's instance word (segment
    /// `seg`, strand, last base) goes to `info` (see `pair_instances`). A read of A, C, G and T only
    /// (the usual case) takes `scan_clean`, which writes the same candidates in the same order.
    #[inline(always)]
    fn scan<const INFO: bool>(&mut self, seq: &[u8], seg: u32, out: &mut Vec<u64>, info: &mut Vec<u32>) {
        if seq.len() >= self.k && seq.iter().fold(0u8, |a, &b| a | NT4[b as usize]) < 4 {
            // 5.9: the ladder when the engine is built for a CPU with AVX2 (setup.sh's
            // target-cpu=native on the campaign's machines); without it the ladder's passes are
            // scalar and slower than the block extrema
            if cfg!(target_feature = "avx2") {
                self.scan_ladder::<INFO>(seq, seg, out, info);
            } else {
                self.scan_clean::<INFO>(seq, seg, out, info);
            }
        } else {
            self.scan_general::<INFO>(seq, seg, out, info);
        }
    }

    /// `scan` for a read without an ambiguous base: every position from k - 1 on holds a valid
    /// k-mer and none before it, so a window's positions after its first are all valid exactly when
    /// it starts at k - 2 or later, and the last window counts whatever it holds.
    ///
    /// 5.6: from the window minima instead of a deque. With blocks of `ww` positions, a window
    /// (`ww` consecutive positions) is a block or spans two neighbouring blocks, so its minimum is
    /// the smaller of the suffix minimum at its start and the prefix minimum at its end
    /// (van Herk, Gil and Werman). A position is a candidate exactly when its hash is the minimum of
    /// a counted window that holds it: every counted window holding it has a minimum at most its
    /// hash, so this is when its hash equals the largest of those minima, found the same way from
    /// the windows' minima (windows j - ww + 1 ..= j hold position j). The same candidates in the
    /// same order as `scan_general` (tests: `clean_scan_equals_general_scan`), with no branch that
    /// depends on the hashes (2.3 times fewer instructions per base than the deque).
    fn scan_clean<const INFO: bool>(&mut self, seq: &[u8], seg: u32, out: &mut Vec<u64>, info: &mut Vec<u32>) {
        let n = seq.len();
        debug_assert!(n >= self.k && n < (1 << 30));
        let (k, mask, shift) = (self.k, self.mask, self.shift);
        let ww = self.w.min(n);
        let nw = n - ww + 1;
        if self.hv.len() < n || self.cb.len() < n + 1 {
            self.hv.resize(n, 0);
            self.zv.resize(n, 0);
            self.ga.resize(n, 0);
            self.ha.resize(n, 0);
            self.mw.resize(n, 0);
            self.cb.resize(n + 1, 0);
        }
        let seq = &seq[..n];
        let v = &mut self.hv[..n];
        let zv = &mut self.zv[..n];
        let g = &mut self.ga[..n];
        let h = &mut self.ha[..n];
        let mw = &mut self.mw[..n];
        // the canonical k-mer ending at each position, then its hash (a loop without dependences
        // between positions); INVALID before k - 1
        let (mut fwd, mut rev) = (0u64, 0u64);
        for i in 0..n {
            let c = NT4[seq[i] as usize] as u64;
            fwd = ((fwd << 2) | c) & mask;
            rev = (rev >> 2) | ((3 ^ c) << shift);
            if INFO {
                zv[i] = (fwd >= rev) as u8;
            }
            v[i] = if fwd < rev { fwd } else { rev };
        }
        for x in v[k - 1..].iter_mut() {
            *x = mm_hash64(*x, mask);
        }
        v[..k - 1].fill(INVALID);
        // prefix (g) and suffix (h) minima within blocks of ww positions
        let mut s = 0;
        while s < n {
            let e = if s + ww < n { s + ww } else { n };
            let vb = &v[s..e];
            let len = vb.len();
            let (gb, hb) = (&mut g[s..s + len], &mut h[s..s + len]);
            let mut x = vb[0];
            gb[0] = x;
            for i in 1..len {
                let a = vb[i];
                x = if a < x { a } else { x };
                gb[i] = x;
            }
            let mut y = vb[len - 1];
            hb[len - 1] = y;
            for i in (0..len - 1).rev() {
                let a = vb[i];
                y = if a < y { a } else { y };
                hb[i] = y;
            }
            s = e;
        }
        // each counted window's minimum plus one (0: not counted, or every position invalid:
        // u64::MAX wraps; a hash is below 2^56)
        let a0 = k.saturating_sub(2).min(nw - 1);
        mw[..a0].fill(0);
        for ((m, &a), &b) in mw[a0..nw].iter_mut().zip(h[a0..nw].iter()).zip(g[a0 + ww - 1..n].iter()) {
            *m = (if a < b { a } else { b }).wrapping_add(1);
        }
        // their prefix (g) and suffix (h) maxima within blocks of ww windows
        let mut s = 0;
        while s < nw {
            let e = if s + ww < nw { s + ww } else { nw };
            let mb = &mw[s..e];
            let len = mb.len();
            let (gb, hb) = (&mut g[s..s + len], &mut h[s..s + len]);
            let mut x = 0u64;
            for i in 0..len {
                let a = mb[i];
                x = if a > x { a } else { x };
                gb[i] = x;
            }
            let mut y = 0u64;
            for i in (0..len).rev() {
                let a = mb[i];
                y = if a > y { a } else { y };
                hb[i] = y;
            }
            s = e;
        }
        // per position, the largest of those over the windows that hold it (s in j + 1 - ww ..= j):
        // a candidate when its hash equals it; candidate positions go to cb without a branch (cb
        // holds n + 1 entries, cnt never passes n)
        let cb = &mut self.cb[..n + 1];
        let mut cnt = 0usize;
        // before ww - 1: windows 0 ..= min(j, nw - 1), all in the first block
        for j in 0..(ww - 1).min(n) {
            let best = g[if j < nw { j } else { nw - 1 }];
            cb[cnt.min(n)] = j as u32;
            cnt += ((best != 0) & (v[j].wrapping_add(1) == best)) as usize;
        }
        // whole runs of ww windows: one block, or the ends of two neighbouring blocks
        if nw >= ww {
            for (j, ((&a, &b), &x)) in (ww - 1..).zip(h[..nw + 1 - ww].iter().zip(g[ww - 1..nw].iter()).zip(v[ww - 1..nw].iter())) {
                let best = if a > b { a } else { b };
                cb[cnt.min(n)] = j as u32;
                cnt += ((best != 0) & (x.wrapping_add(1) == best)) as usize;
            }
        }
        // the end: windows j + 1 - ww ..= nw - 1 (fewer than ww): the last block or the last two
        let last = (nw - 1) / ww * ww;
        let gl = g[nw - 1];
        for j in nw.max(ww - 1)..n {
            let s0 = j + 1 - ww;
            let a = h[s0];
            let best = if s0 >= last || a > gl { a } else { gl };
            cb[cnt.min(n)] = j as u32;
            cnt += ((best != 0) & (v[j].wrapping_add(1) == best)) as usize;
        }
        for &j in &cb[..cnt] {
            let j = j as usize;
            out.push(v[j]);
            if INFO {
                info.push(seg << 31 | (zv[j] as u32) << 30 | j as u32);
            }
        }
    }

    /// 5.9: `scan_clean` in whole-array passes that the compiler turns into vector code (setup.sh
    /// builds the engine for the CPU it runs on, `-C target-cpu=native`). A window of `ww`
    /// positions is covered by two windows of p positions, p the largest power of two not above
    /// `ww` (one at its start, one at its end), so its minimum is the smaller of theirs, and the
    /// minima over 1, 2, 4, ..., p positions come one from the other in log2(p) passes (a ladder).
    /// A position's largest counted-window minimum (plus one, 0 for none) is the same ladder of
    /// maxima over the windows' minima, written ww - 1 places to the right between zeros, so that
    /// the windows holding position j (j + 1 - ww ..= j, those that exist) are the ww entries from
    /// j. The same candidates in the same order as `scan_clean` (tests `ladder_scan_equals_clean_scan`,
    /// `ladder_scan_ties_and_lengths`; `engine/tests/sketch_check.py` against minimap2's sketch.c).
    /// With AVX2, 39% fewer instructions than `scan_clean` on the stand-in's reads, and classify's
    /// read pass 12-15% faster; without AVX2 slower, so `scan` takes it only with AVX2.
    fn scan_ladder<const INFO: bool>(&mut self, seq: &[u8], seg: u32, out: &mut Vec<u64>, info: &mut Vec<u32>) {
        let n = seq.len();
        debug_assert!(n >= self.k && n < (1 << 30));
        let (k, mask, shift) = (self.k, self.mask, self.shift);
        let ww = self.w.min(n);
        let nw = n - ww + 1;
        let lm = n + ww - 1; // the padded window minima: ww - 1 zeros, nw windows, ww - 1 zeros
        if self.hv.len() < n || self.ga.len() < lm || self.cb.len() < n + 1 {
            self.hv.resize(n, 0);
            self.zv.resize(n, 0);
            self.ga.resize(lm, 0);
            self.ha.resize(lm, 0);
            self.mw.resize(lm, 0);
            self.cb.resize(n + 1, 0);
        }
        let Sketcher { hv, zv, ga, ha, mw, cb, .. } = self;
        let v = &mut hv[..n];
        let zv = &mut zv[..n];
        let (mut fwd, mut rev) = (0u64, 0u64);
        for i in 0..n {
            let c = NT4[seq[i] as usize] as u64;
            fwd = ((fwd << 2) | c) & mask;
            rev = (rev >> 2) | ((3 ^ c) << shift);
            if INFO {
                zv[i] = (fwd >= rev) as u8;
            }
            v[i] = if fwd < rev { fwd } else { rev };
        }
        for x in v[k - 1..].iter_mut() {
            *x = mm_hash64(*x, mask);
        }
        v[..k - 1].fill(INVALID);
        let p = 1usize << (usize::BITS - 1 - ww.leading_zeros());
        let d = ww - p;
        // minima over p positions: P1 = v, P2m[i] = min(Pm[i], Pm[i + m]) for i <= n - 2m
        let (mut a, mut b): (&mut [u64], &mut [u64]) = (&mut ga[..], &mut ha[..]);
        a[..n].copy_from_slice(v);
        let mut m = 1usize;
        while m < p {
            let l = n + 1 - 2 * m;
            for ((o, &x), &y) in b[..l].iter_mut().zip(a[..l].iter()).zip(a[m..m + l].iter()) {
                *o = if x < y { x } else { y };
            }
            std::mem::swap(&mut a, &mut b);
            m *= 2;
        }
        // each window's minimum plus one (0: not counted, or every position invalid: u64::MAX
        // wraps; a hash is below 2^56), between ww - 1 zeros on each side
        let mw = &mut mw[..lm];
        let off = ww - 1;
        mw[..off].fill(0);
        for ((o, &x), &y) in mw[off..off + nw].iter_mut().zip(a[..nw].iter()).zip(a[d..d + nw].iter()) {
            *o = (if x < y { x } else { y }).wrapping_add(1);
        }
        let a0 = k.saturating_sub(2).min(nw - 1);
        mw[off..off + a0].fill(0);
        mw[off + nw..].fill(0);
        // maxima over p entries of the padded minima, the same way
        let (mut a, mut b): (&mut [u64], &mut [u64]) = (&mut ga[..], &mut ha[..]);
        a[..lm].copy_from_slice(mw);
        let mut m = 1usize;
        while m < p {
            let l = lm + 1 - 2 * m;
            for ((o, &x), &y) in b[..l].iter_mut().zip(a[..l].iter()).zip(a[m..m + l].iter()) {
                *o = if x > y { x } else { y };
            }
            std::mem::swap(&mut a, &mut b);
            m *= 2;
        }
        // position j: the largest over entries j ..= j + ww - 1 (windows j + 1 - ww ..= j); a
        // candidate when its hash plus one equals it, written to cb without a branch
        let cb = &mut cb[..n + 1];
        let mut cnt = 0usize;
        for (j, ((&x, &y), &h)) in a[..n].iter().zip(a[d..d + n].iter()).zip(v.iter()).enumerate() {
            let best = if x > y { x } else { y };
            cb[cnt.min(n)] = j as u32;
            cnt += ((best != 0) & (h.wrapping_add(1) == best)) as usize;
        }
        for &j in &cb[..cnt] {
            let j = j as usize;
            out.push(v[j]);
            if INFO {
                info.push(seg << 31 | (zv[j] as u32) << 30 | j as u32);
            }
        }
    }

    /// 5.5's `scan_clean`, a monotone deque (the test reference for the window-minima version).
    #[cfg(test)]
    fn scan_deque<const INFO: bool>(&mut self, seq: &[u8], seg: u32, out: &mut Vec<u64>, info: &mut Vec<u32>) {
        let n = seq.len();
        debug_assert!(n >= self.k && n < (1 << 30));
        let (k, mask, shift) = (self.k, self.mask, self.shift);
        let win = self.w.min(n);
        let nw = n - win + 1;
        const RM: usize = 255;
        let hr = &mut self.hr;
        let dh = &mut self.dh;
        let zr = &mut self.zr;
        let mk = &mut self.mk;
        let dq = &mut self.dq;
        let (mut head, mut tail) = (0usize, 0usize);
        let (mut fwd, mut rev) = (0u64, 0u64);
        for i in 0..n {
            let c = NT4[seq[i] as usize] as u64;
            fwd = ((fwd << 2) | c) & mask;
            rev = (rev >> 2) | ((3 ^ c) << shift);
            let v = if i + 1 >= k {
                if INFO {
                    zr[i & RM] = (fwd >= rev) as u8;
                }
                mm_hash64(if fwd < rev { fwd } else { rev }, mask)
            } else {
                INVALID
            };
            hr[i & RM] = v;
            mk[i & RM] = false;
            while tail > head && dh[(tail - 1) & RM] > v {
                tail -= 1;
            }
            dq[tail & RM] = i;
            dh[tail & RM] = v;
            tail += 1;
            if i + 1 < win {
                continue;
            }
            let s = i + 1 - win; // the window s ..= i
            while dq[head & RM] < s {
                head += 1;
            }
            if s + 2 >= k || s == nw - 1 {
                let m = dh[head & RM];
                if m != INVALID {
                    let mut q = head;
                    while q < tail && dh[q & RM] == m {
                        mk[dq[q & RM] & RM] = true;
                        q += 1;
                    }
                }
            }
            if mk[s & RM] {
                out.push(hr[s & RM]);
                if INFO {
                    info.push(seg << 31 | (zr[s & RM] as u32) << 30 | s as u32);
                }
            }
        }
        for j in nw..n {
            if mk[j & RM] {
                out.push(hr[j & RM]);
                if INFO {
                    info.push(seg << 31 | (zr[j & RM] as u32) << 30 | j as u32);
                }
            }
        }
    }

    /// `scan` for any read (ambiguous bases, reads shorter than k).
    fn scan_general<const INFO: bool>(&mut self, seq: &[u8], seg: u32, out: &mut Vec<u64>, info: &mut Vec<u32>) {
        let n = seq.len();
        debug_assert!(n < (1 << 30));
        if n < self.k {
            return;
        }
        let (k, mask, shift) = (self.k, self.mask, self.shift);
        let win = self.w.min(n);
        let nw = n - win + 1;
        const RM: usize = 255; // ring buffers of 256 entries: a window spans at most 255 positions
        let hr = &mut self.hr;
        let zr = &mut self.zr;
        let mk = &mut self.mk;
        let dq = &mut self.dq;
        let (mut head, mut tail) = (0usize, 0usize); // deque entries dq[head..tail] (indices mod 256)
        let (mut fwd, mut rev, mut l) = (0u64, 0u64, 0usize);
        let mut invalid = 0usize; // invalid k-mers among positions s+1 ..= s+win-1
        for i in 0..n {
            // the hash of the k-mer ending at base i (INVALID before k valid bases)
            let c = NT4[seq[i] as usize] as u64;
            let v = if c < 4 {
                fwd = ((fwd << 2) | c) & mask;
                rev = (rev >> 2) | ((3 ^ c) << shift);
                l += 1;
                if l >= k {
                    if INFO {
                        zr[i & RM] = (fwd >= rev) as u8;
                    }
                    mm_hash64(if fwd < rev { fwd } else { rev }, mask)
                } else {
                    INVALID
                }
            } else {
                l = 0;
                INVALID
            };
            hr[i & RM] = v;
            mk[i & RM] = false;
            while tail > head && hr[dq[(tail - 1) & RM] & RM] > v {
                tail -= 1;
            }
            dq[tail & RM] = i;
            tail += 1;
            if i + 1 < win {
                if i >= 1 {
                    invalid += (v == INVALID) as usize;
                }
                continue;
            }
            let s = i + 1 - win; // the window s ..= i
            while dq[head & RM] < s {
                head += 1;
            }
            if s == 0 {
                if win > 1 {
                    invalid += (v == INVALID) as usize;
                }
            } else {
                invalid -= (hr[s & RM] == INVALID) as usize;
                invalid += (v == INVALID) as usize;
            }
            if invalid == 0 || s == nw - 1 {
                let m = hr[dq[head & RM] & RM];
                if m != INVALID {
                    let mut q = head;
                    while q < tail && hr[dq[q & RM] & RM] == m {
                        mk[dq[q & RM] & RM] = true;
                        q += 1;
                    }
                }
            }
            // position s is in no later window
            if mk[s & RM] {
                out.push(hr[s & RM]);
                if INFO {
                    info.push(seg << 31 | (zr[s & RM] as u32) << 30 | s as u32);
                }
            }
        }
        for j in nw..n {
            if mk[j & RM] {
                out.push(hr[j & RM]);
                if INFO {
                    info.push(seg << 31 | (zr[j & RM] as u32) << 30 | j as u32);
                }
            }
        }
    }

    /// Append every valid canonical k-mer value (not hashed) of `seq`: the read side of
    /// align/minimap2-sr/2, for checking the engine against the Python reference.
    pub fn all_kmers(&mut self, seq: &[u8], out: &mut Vec<u64>) {
        let (k, mask, shift) = (self.k, self.mask, self.shift);
        let (mut fwd, mut rev, mut l) = (0u64, 0u64, 0usize);
        for &ch in seq {
            // the Python reference treats only ACGT/acgt as valid
            let c = match ch {
                b'A' | b'a' => 0u64,
                b'C' | b'c' => 1,
                b'G' | b'g' => 2,
                b'T' | b't' => 3,
                _ => 4,
            };
            if c < 4 {
                fwd = ((fwd << 2) | c) & mask;
                rev = (rev >> 2) | ((3 ^ c) << shift);
                l += 1;
                if l >= k {
                    out.push(if fwd < rev { fwd } else { rev });
                }
            } else {
                l = 0;
            }
        }
    }
}

/// minimap2's mm_sketch (sketch.c, version 2.28) ported line by line, without homopolymer
/// compression: the minimizers it emits for one sequence, as hashes. Used only to test that the
/// candidates are a superset; the engine's decisions use `Sketcher::candidates`.
pub fn mm_sketch_reference(seq: &[u8], w: usize, k: usize) -> Vec<u64> {
    mm_sketch_words(seq, w, k).into_iter().map(|x| x.0 >> 8).collect()
}

/// The same port's minimizers as instances: (hash, strand z, the k-mer's last base).
pub fn mm_sketch_instances(seq: &[u8], w: usize, k: usize) -> Vec<(u64, u32, u32)> {
    mm_sketch_words(seq, w, k).into_iter().map(|x| (x.0 >> 8, (x.1 & 1) as u32, (x.1 >> 1) as u32)).collect()
}

/// mm_sketch's (x, y) words: x = hash << 8 | span, y = last base << 1 | z.
pub fn mm_sketch_words(seq: &[u8], w: usize, k: usize) -> Vec<(u64, u64)> {
    let shift1 = 2 * (k as u64 - 1);
    let mask = (1u64 << (2 * k)) - 1;
    let mut kmer = [0u64; 2];
    let (mut l, mut buf_pos, mut min_pos) = (0usize, 0usize, 0usize);
    let mut buf = vec![(u64::MAX, u64::MAX); w];
    let mut min = (u64::MAX, u64::MAX);
    let mut p: Vec<(u64, u64)> = Vec::new();
    let len = seq.len();
    let mut i = 0usize;
    while i < len {
        let c = NT4[seq[i] as usize] as u64;
        let mut info = (u64::MAX, u64::MAX);
        if c < 4 {
            let kmer_span = if l + 1 < k { l + 1 } else { k };
            kmer[0] = (kmer[0] << 2 | c) & mask;
            kmer[1] = (kmer[1] >> 2) | ((3 ^ c) << shift1);
            if kmer[0] == kmer[1] {
                i += 1;
                continue;
            }
            let z = if kmer[0] < kmer[1] { 0 } else { 1 };
            l += 1;
            if l >= k && kmer_span < 256 {
                info.0 = mm_hash64(kmer[z], mask) << 8 | kmer_span as u64;
                info.1 = (i as u64) << 1 | z as u64;
            }
        } else {
            l = 0;
        }
        buf[buf_pos] = info;
        if l == w + k - 1 && min.0 != u64::MAX {
            for j in buf_pos + 1..w {
                if min.0 == buf[j].0 && buf[j].1 != min.1 {
                    p.push(buf[j]);
                }
            }
            for j in 0..buf_pos {
                if min.0 == buf[j].0 && buf[j].1 != min.1 {
                    p.push(buf[j]);
                }
            }
        }
        if info.0 <= min.0 {
            if l >= w + k && min.0 != u64::MAX {
                p.push(min);
            }
            min = info;
            min_pos = buf_pos;
        } else if buf_pos == min_pos {
            if l >= w + k - 1 && min.0 != u64::MAX {
                p.push(min);
            }
            min.0 = u64::MAX;
            for j in buf_pos + 1..w {
                if min.0 >= buf[j].0 {
                    min = buf[j];
                    min_pos = j;
                }
            }
            for j in 0..=buf_pos {
                if min.0 >= buf[j].0 {
                    min = buf[j];
                    min_pos = j;
                }
            }
            if l >= w + k - 1 && min.0 != u64::MAX {
                for j in buf_pos + 1..w {
                    if min.0 == buf[j].0 && min.1 != buf[j].1 {
                        p.push(buf[j]);
                    }
                }
                for j in 0..=buf_pos {
                    if min.0 == buf[j].0 && min.1 != buf[j].1 {
                        p.push(buf[j]);
                    }
                }
            }
        }
        buf_pos += 1;
        if buf_pos == w {
            buf_pos = 0;
        }
        i += 1;
    }
    if min.0 != u64::MAX {
        p.push(min);
    }
    p
}

#[cfg(test)]
mod tests {
    use super::*;

    fn rng(seed: &mut u64) -> u64 {
        *seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        *seed >> 33
    }

    /// The read 2 of NA12878's pair A00296:43:HCLHLDSXX:3:1621:27444:32268 (4.1 campaign,
    /// rearrange): a 32-base insert, the adapter and a poly-G tail. minimap2 sketches it
    /// reverse-complemented, where the tail is a poly-C run at the start, and emits the poly-C
    /// k-mer from its first-window case although a smaller hash lies in the first whole window;
    /// on the given strand that run is at the end, where `candidates` finds the smaller hash.
    #[test]
    fn read2_is_sketched_on_minimap2s_strand() {
        let s1: &[u8] = b"TTCCACTGCACTCCACTACACTCCAATCCTATCCAATCCACTGAGAACCATTCAGAACACAACTCACAAAAGACTATCCACTGAACACAGATCCACTCCACTAAACTCCAGGCCGCGCGGTGCCGGTGGGCTGCGCTGCAGTGCGGTCGG";
        let s2: &[u8] = b"TAGAGGAGTGGAGTGAAGTGGAGTGCAGTGGAAAGATCGGAAGAGCGTCGGGTTGGGAAAGAGTGGTGAGCGGGGGAGTGGTATGGCGTGGGGGGGAACAGAGTGGAACAGAGTGGTGGGGGCTGGGGGGGGGGGGGGGGGGGGGGGGGG";
        let mut sk = Sketcher::new(21, 11);
        let mut rc = Vec::new();
        revcomp_into(s2, &mut rc);
        assert!(rc.starts_with(b"CCCCCCCCCCCCCCCCCCCCCCCCCCAGCC"));
        let polyc = mm_hash64(0x0155_5555_5555, (1u64 << 42) - 1); // 21 x C, the canonical k-mer of 21 x G
        let mm = mm_sketch_reference(&rc, 11, 21);
        assert!(mm.contains(&polyc), "minimap2's strand emits the poly-C minimizer");
        let mut given = Vec::new();
        sk.candidates(s2, &mut given);
        assert!(!given.contains(&polyc), "the given strand alone misses it (4.1)");
        let mut cand = Vec::new();
        sk.pair_candidates(s1, s2, &mut cand);
        cand.sort_unstable();
        for m in mm.iter().chain(mm_sketch_reference(s1, 11, 21).iter()) {
            assert!(cand.binary_search(m).is_ok(), "minimizer {:x} not a candidate", m);
        }
    }

    /// pair_candidates covers what minimap2 -x sr sketches: read 1 as given and read 2
    /// reverse-complemented, on random pairs with ambiguous bases, repeats, homopolymer tails at
    /// either end (NovaSeq poly-G), short reads and the window sizes near the sr preset.
    #[test]
    fn pair_candidates_cover_minimap2s_strands() {
        let mut seed = 777u64;
        let mut cache: Vec<(usize, usize, Sketcher)> = Vec::new();
        let mut rc = Vec::new();
        for trial in 0..6000 {
            let (k, w) = [(21usize, 11usize), (15, 10), (19, 5), (11, 1), (5, 3)][trial % 5];
            if cache.iter().all(|x| (x.0, x.1) != (k, w)) {
                cache.push((k, w, Sketcher::new(k, w)));
            }
            let read = |seed: &mut u64| -> Vec<u8> {
                let len = (rng(seed) % 200) as usize;
                let alphabet: &[u8] = if trial % 6 == 0 { b"ACGTN" } else if trial % 7 == 0 { b"AC" } else { b"ACGTacgt" };
                let mut s: Vec<u8> = (0..len).map(|_| alphabet[(rng(seed) % alphabet.len() as u64) as usize]).collect();
                let tail = (rng(seed) % 40) as usize;
                let base = b"GCAT"[(rng(seed) % 4) as usize];
                match rng(seed) % 4 {
                    0 => s.extend(std::iter::repeat(base).take(tail)),
                    1 => {
                        let mut t: Vec<u8> = std::iter::repeat(base).take(tail).collect();
                        t.extend_from_slice(&s);
                        s = t;
                    }
                    2 if s.len() > 8 => {
                        let at = (rng(seed) as usize) % (s.len() - 4);
                        s[at] = b"ACGTN"[(rng(seed) % 5) as usize];
                        s.extend(std::iter::repeat(base).take(tail));
                    }
                    _ => {}
                }
                s
            };
            let s1 = read(&mut seed);
            let s2 = read(&mut seed);
            let sk = &mut cache.iter_mut().find(|x| (x.0, x.1) == (k, w)).unwrap().2;
            let mut cand = Vec::new();
            sk.pair_candidates(&s1, &s2, &mut cand);
            cand.sort_unstable();
            revcomp_into(&s2, &mut rc);
            for m in mm_sketch_reference(&s1, w, k).into_iter().chain(mm_sketch_reference(&rc, w, k)) {
                assert!(cand.binary_search(&m).is_ok(), "trial {} k {} w {}: minimizer {:x} not a candidate", trial, k, w, m);
            }
        }
    }

    /// pair_instances: the same hashes as pair_candidates in the same order, and every minimizer
    /// minimap2 -x sr emits for the pair is one of them with its segment, strand and position.
    #[test]
    fn pair_instances_cover_minimap2s_instances() {
        let mut seed = 4242u64;
        let mut sk = Sketcher::new(21, 11);
        let mut rc = Vec::new();
        for trial in 0..3000 {
            let len1 = 1 + (rng(&mut seed) % 180) as usize;
            let len2 = 1 + (rng(&mut seed) % 180) as usize;
            let alphabet: &[u8] = if trial % 5 == 0 { b"ACGTN" } else if trial % 7 == 0 { b"AC" } else { b"ACGTacgt" };
            let mut s1: Vec<u8> = (0..len1).map(|_| alphabet[(rng(&mut seed) % alphabet.len() as u64) as usize]).collect();
            let mut s2: Vec<u8> = (0..len2).map(|_| alphabet[(rng(&mut seed) % alphabet.len() as u64) as usize]).collect();
            if trial % 3 == 0 {
                // overlapping mates: read 2 ends with the reverse complement of read 1's end
                revcomp_into(&s1[s1.len() / 2..], &mut rc);
                s2.splice(0..0, rc.iter().cloned());
            }
            if trial % 4 == 0 {
                s1.extend(std::iter::repeat(b'G').take((rng(&mut seed) % 30) as usize));
            }
            let (mut a, mut b, mut info) = (Vec::new(), Vec::new(), Vec::new());
            sk.pair_candidates(&s1, &s2, &mut a);
            sk.pair_instances(&s1, &s2, &mut b, &mut info);
            assert_eq!(a, b, "trial {}", trial);
            assert_eq!(b.len(), info.len());
            let mut inst: Vec<(u64, u32)> = b.iter().cloned().zip(info.iter().cloned()).collect();
            inst.sort_unstable();
            revcomp_into(&s2, &mut rc);
            for (seg, seq) in [(0u32, &s1[..]), (1u32, &rc[..])] {
                for (h, z, q) in mm_sketch_instances(seq, 11, 21) {
                    let want = (h, seg << 31 | z << 30 | q);
                    assert!(inst.binary_search(&want).is_ok(), "trial {}: minimizer {:x} (segment {}, strand {}, at {}) not an instance", trial, h, seg, z, q);
                }
            }
        }
    }

    /// The clean path writes what the general path writes, hashes and instances, on reads of A, C,
    /// G and T (any case), at every k and w the engine allows near the sr preset, short reads too.
    #[test]
    fn clean_scan_equals_general_scan() {
        let mut seed = 9001u64;
        for trial in 0..20000 {
            let (k, w) = [(21usize, 11usize), (15, 10), (19, 5), (11, 1), (5, 3), (1, 4), (3, 1), (27, 30)][trial % 8];
            let mut sk = Sketcher::new(k, w);
            let len = k + (rng(&mut seed) % 260) as usize;
            let alphabet: &[u8] = if trial % 7 == 0 { b"AC" } else if trial % 5 == 0 { b"ACGTacgtUu" } else { b"ACGT" };
            let s: Vec<u8> = (0..len).map(|_| alphabet[(rng(&mut seed) % alphabet.len() as u64) as usize]).collect();
            let (mut a, mut ai, mut b, mut bi) = (Vec::new(), Vec::new(), Vec::new(), Vec::new());
            sk.scan_general::<true>(&s, (trial & 1) as u32, &mut a, &mut ai);
            sk.scan_clean::<true>(&s, (trial & 1) as u32, &mut b, &mut bi);
            assert_eq!((&a, &ai), (&b, &bi), "trial {} k {} w {}", trial, k, w);
            let (mut c, mut ci) = (Vec::new(), Vec::new());
            sk.scan_deque::<true>(&s, (trial & 1) as u32, &mut c, &mut ci);
            assert_eq!((&a, &ai), (&c, &ci), "trial {} k {} w {} (deque)", trial, k, w);
            let mut d = Vec::new();
            sk.scan_clean::<false>(&s, 0, &mut d, &mut Vec::new());
            assert_eq!(a, d, "trial {} k {} w {} (no instances)", trial, k, w);
        }
    }

    /// 5.9: the ladder scan against the window-minima scan (and so the deque and the general scan)
    /// on random reads of every k and w the tests use, and every length from k to k + 300.
    #[test]
    fn ladder_scan_equals_clean_scan() {
        let mut seed = 4242u64;
        for trial in 0..40000 {
            let (k, w) = [(21usize, 11usize), (15, 10), (19, 5), (11, 1), (5, 3), (1, 4), (3, 1), (27, 30), (21, 16), (21, 17), (9, 255)][trial % 11];
            let mut sk = Sketcher::new(k, w);
            let len = k + (rng(&mut seed) % 300) as usize;
            let alphabet: &[u8] = if trial % 7 == 0 { b"AC" } else if trial % 5 == 0 { b"ACGTacgtUu" } else { b"ACGT" };
            let s: Vec<u8> = (0..len).map(|_| alphabet[(rng(&mut seed) % alphabet.len() as u64) as usize]).collect();
            let (mut a, mut ai, mut b, mut bi) = (Vec::new(), Vec::new(), Vec::new(), Vec::new());
            sk.scan_clean::<true>(&s, (trial & 1) as u32, &mut a, &mut ai);
            sk.scan_ladder::<true>(&s, (trial & 1) as u32, &mut b, &mut bi);
            assert_eq!((&a, &ai), (&b, &bi), "trial {} k {} w {} len {}", trial, k, w, len);
            let mut c = Vec::new();
            sk.scan_ladder::<false>(&s, 0, &mut c, &mut Vec::new());
            assert_eq!(a, c, "trial {} k {} w {} (no instances)", trial, k, w);
        }
    }

    /// The ladder scan on reads of few distinct k-mers (ties in every window), every length from k
    /// to k + 3w + 40, against the deque; the same sketcher reused across lengths, long then short.
    #[test]
    fn ladder_scan_ties_and_lengths() {
        let mut seed = 2718u64;
        for &(k, w) in &[(21usize, 11usize), (21, 2), (21, 8), (21, 9), (5, 64), (3, 255), (1, 7), (27, 1), (7, 128), (7, 129)] {
            let mut sk = Sketcher::new(k, w);
            let mut lens: Vec<usize> = (k..k + 3 * w + 40).collect();
            lens.reverse();
            for len in lens {
                for trial in 0..12 {
                    let unit = 1 + (rng(&mut seed) % 6) as usize;
                    let motif: Vec<u8> = (0..unit).map(|_| b"ACGT"[(rng(&mut seed) % 4) as usize]).collect();
                    let s: Vec<u8> = (0..len).map(|i| if trial % 3 == 0 { b"ACGT"[(rng(&mut seed) % 4) as usize] } else { motif[i % unit] }).collect();
                    let (mut a, mut ai, mut b, mut bi) = (Vec::new(), Vec::new(), Vec::new(), Vec::new());
                    sk.scan_deque::<true>(&s, 1, &mut a, &mut ai);
                    sk.scan_ladder::<true>(&s, 1, &mut b, &mut bi);
                    assert_eq!((&a, &ai), (&b, &bi), "k {} w {} len {} trial {}", k, w, len, trial);
                }
            }
        }
    }

    /// The window-minima scan against the deque on reads made of few distinct k-mers (many equal
    /// hashes in a window: every copy of a window's minimum is a candidate), every read length
    /// from k to k + 3w at the sr preset and at w = 2, 64, 255.
    #[test]
    fn clean_scan_ties_and_lengths() {
        let mut seed = 31337u64;
        for &(k, w) in &[(21usize, 11usize), (21, 2), (5, 64), (3, 255), (1, 7), (27, 1)] {
            let mut sk = Sketcher::new(k, w);
            for len in k..k + 3 * w + 40 {
                for trial in 0..20 {
                    let unit = 1 + (rng(&mut seed) % 6) as usize;
                    let motif: Vec<u8> = (0..unit).map(|_| b"ACGT"[(rng(&mut seed) % 4) as usize]).collect();
                    let s: Vec<u8> = (0..len).map(|i| if trial % 3 == 0 { b"ACGT"[(rng(&mut seed) % 4) as usize] } else { motif[i % unit] }).collect();
                    let (mut a, mut ai, mut b, mut bi) = (Vec::new(), Vec::new(), Vec::new(), Vec::new());
                    sk.scan_deque::<true>(&s, 1, &mut a, &mut ai);
                    sk.scan_clean::<true>(&s, 1, &mut b, &mut bi);
                    assert_eq!((&a, &ai), (&b, &bi), "k {} w {} len {} trial {}", k, w, len, trial);
                }
            }
        }
    }

    /// Instructions per base of the two clean scans (`cargo test --release -- --ignored
    /// sketch_speed --nocapture`).
    #[test]
    #[ignore]
    fn sketch_speed() {
        let mut seed = 5u64;
        let reads: Vec<Vec<u8>> = (0..20000).map(|_| (0..150).map(|_| b"ACGT"[(rng(&mut seed) % 4) as usize]).collect()).collect();
        let mut sk = Sketcher::new(21, 11);
        let (mut out, mut info) = (Vec::with_capacity(64), Vec::with_capacity(64));
        for name in ["deque", "minima", "deque", "minima"] {
            let t = std::time::Instant::now();
            let mut tot = 0usize;
            for _ in 0..10 {
                for r in &reads {
                    out.clear();
                    info.clear();
                    if name == "deque" {
                        sk.scan_deque::<true>(r, 0, &mut out, &mut info);
                    } else {
                        sk.scan_clean::<true>(r, 0, &mut out, &mut info);
                    }
                    tot += out.len();
                }
            }
            let ns = t.elapsed().as_secs_f64() * 1e9 / (10.0 * 20000.0 * 150.0);
            eprintln!("{}: {:.2} ns per base ({} candidates)", name, ns, tot);
        }
    }

    #[test]
    fn revcomp_as_minimap2() {
        let mut out = Vec::new();
        // reversed: . X R N u U t g c a T G C A; complemented through the 2-bit table
        revcomp_into(b"ACGTacgtUuNRX.", &mut out);
        assert_eq!(&out[..], b"NNNNAAACGTACGT");
    }

    /// Candidates are a superset of mm_sketch's minimizers, on random reads with ambiguous bases,
    /// repeats, short reads and every window and k-mer size the engine allows near the sr preset.
    #[test]
    fn candidates_cover_minimizers() {
        let mut seed = 12345u64;
        let mut sk_cache: Vec<(usize, usize, Sketcher)> = Vec::new();
        for trial in 0..4000 {
            let len = (rng(&mut seed) % 260) as usize;
            let alphabet: &[u8] = if trial % 5 == 0 { b"ACGTN" } else if trial % 7 == 0 { b"AC" } else { b"ACGTacgt" };
            let mut s: Vec<u8> = (0..len).map(|_| alphabet[(rng(&mut seed) % alphabet.len() as u64) as usize]).collect();
            if trial % 3 == 0 && len > 40 {
                let (a, b) = (5, 25);
                let rep: Vec<u8> = s[a..b].to_vec();
                for (i, &c) in rep.iter().enumerate() {
                    if b + 5 + i < len {
                        s[b + 5 + i] = c;
                    }
                }
            }
            let (k, w) = [(21usize, 11usize), (15, 10), (19, 5), (11, 1), (5, 3)][trial % 5];
            if sk_cache.iter().all(|x| (x.0, x.1) != (k, w)) {
                sk_cache.push((k, w, Sketcher::new(k, w)));
            }
            let sk = &mut sk_cache.iter_mut().find(|x| (x.0, x.1) == (k, w)).unwrap().2;
            let mut cand = Vec::new();
            sk.candidates(&s, &mut cand);
            cand.sort_unstable();
            for m in mm_sketch_reference(&s, w, k) {
                assert!(cand.binary_search(&m).is_ok(), "trial {} k {} w {}: minimizer {:x} not a candidate", trial, k, w, m);
            }
        }
    }

    /// On sequences without ambiguous bases, ties or short segments the candidates are exactly the
    /// distinct minimizers.
    #[test]
    fn candidates_equal_minimizers_on_plain_reads() {
        let mut seed = 99u64;
        let mut sk = Sketcher::new(21, 11);
        let mut extra = 0usize;
        let mut total = 0usize;
        for _ in 0..2000 {
            let s: Vec<u8> = (0..150).map(|_| b"ACGT"[(rng(&mut seed) % 4) as usize]).collect();
            let mut cand = Vec::new();
            sk.candidates(&s, &mut cand);
            let mut m = mm_sketch_reference(&s, 11, 21);
            cand.sort_unstable();
            cand.dedup();
            m.sort_unstable();
            m.dedup();
            total += m.len();
            extra += cand.len() - m.len();
            for x in &m {
                assert!(cand.binary_search(x).is_ok());
            }
        }
        // only the windows past the read ends add candidates (at most a few per read)
        assert!(extra * 10 < total, "{} extra of {}", extra, total);
    }
}

