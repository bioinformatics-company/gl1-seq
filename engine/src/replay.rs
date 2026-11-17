//! Replay of minimap2 2.28's seed merge for one read pair (align/minimap2-sr/7, DESIGN §2.9).
//!
//! mm_map_frag (map.c) collects a pair's minimizers (`collect_minimizers`: mm_sketch of read 1, then
//! of read 2 reverse-complemented, positions on their concatenation; then `mm_seed_mz_flt`), keeps
//! the seeds `mm_collect_matches` keeps (`mm_seed_collect_all`; `mm_seed_select` in the first pass,
//! the plain `max_occ` filter in the re-chaining pass), and merges their occurrence lists into
//! anchors with a binary heap (`collect_seed_hits_heap`, ksort.h's heap on mm128_t with
//! `heap_lt(a, b) = a.x > b.x`). The heap compares positions only, so two seeds' equal positions
//! leave in an order set by its arrangement. Everything here is a line-by-line port of those
//! functions; `gl1seq replay-dump` prints its anchors for comparison with minimap2's own
//! (engine/tests/replay_check.py).

use crate::kmer::{mm_sketch_words, revcomp_into};

/// sr preset (options.c): mid_occ, max_occ (re-chaining pass), max_max_occ, occ_dist, q_occ_frac
pub const MID_OCC: u32 = 1000;
pub const MAX_OCC: u32 = 5000;
pub const MAX_MAX_OCC: u32 = 4095;
pub const OCC_DIST: i32 = 500;
pub const Q_OCC_FRAC: f32 = 0.01;
/// seed.c
const MAX_MAX_HIGH_OCC: i32 = 128;
/// mmpriv.h
pub const SEED_TANDEM: u64 = 1 << 42;
pub const SEED_SEG_SHIFT: u32 = 48;

/// One minimizer as mm_sketch writes it: x = hash << 8 | span; y = segment << 32 | position << 1 |
/// strand, the position on the concatenation of the segments.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Mz {
    pub x: u64,
    pub y: u64,
}

impl Mz {
    #[inline(always)]
    pub fn hash(&self) -> u64 {
        self.x >> 8
    }
}

/// The minimizers mm_map_frag collects for a pair (collect_minimizers, then mm_seed_mz_flt with
/// q_occ_max = mid_occ). Read 2 is reverse-complemented first (worker_for, pe_ori FR).
pub fn pair_minimizers(r1: &[u8], r2: &[u8], w: usize, k: usize, mid_occ: u32, rc: &mut Vec<u8>) -> (Vec<Mz>, u32) {
    let mut mv: Vec<Mz> = Vec::new();
    let mut sum = 0u64;
    revcomp_into(r2, rc);
    for (seg, s) in [(0u64, r1), (1u64, &rc[..])] {
        if !s.is_empty() {
            for (x, y) in mm_sketch_words(s, w, k) {
                mv.push(Mz { x, y: seg << 32 | (y + (sum << 1)) });
            }
        }
        sum += s.len() as u64;
    }
    mz_flt(&mut mv, mid_occ as usize, Q_OCC_FRAC);
    (mv, sum as u32)
}

/// mm_seed_mz_flt (seed.c): minimizers that occur more than q_occ_max times in the query and in more
/// than q_occ_frac of its minimizers are dropped.
fn mz_flt(mv: &mut Vec<Mz>, q_occ_max: usize, frac: f32) {
    let n = mv.len();
    if n <= q_occ_max || frac <= 0.0 || q_occ_max == 0 {
        return;
    }
    let mut a: Vec<(u64, usize)> = mv.iter().enumerate().map(|(i, m)| (m.x, i)).collect();
    a.sort_by_key(|p| p.0);
    let mut kill = vec![false; n];
    let mut st = 0usize;
    for i in 1..=n {
        if i == n || a[i].0 != a[st].0 {
            let cnt = i - st;
            if cnt > q_occ_max && (cnt as f32) > (n as f32) * frac {
                for x in &a[st..i] {
                    kill[x.1] = true;
                }
            }
            st = i;
        }
    }
    let mut j = 0usize;
    for i in 0..n {
        if !kill[i] {
            mv[j] = mv[i];
            j += 1;
        }
    }
    mv.truncate(j);
}

/// A seed (mm_seed_t): the minimizer's query position word and span, its segment, its count in the
/// index and which list holds its positions (`list`: an index the caller resolves).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Seed {
    pub hash: u64,
    pub q_pos: u32,
    pub q_span: u32,
    pub seg: u32,
    pub n: u32,
    pub tandem: bool,
    pub flt: bool,
}

/// mm_seed_collect_all: one seed per minimizer the index holds, in the minimizers' order.
pub fn collect_all<F: Fn(u64) -> u32>(mv: &[Mz], count: F) -> Vec<Seed> {
    let mut m = Vec::with_capacity(mv.len());
    for i in 0..mv.len() {
        let p = &mv[i];
        let h = p.hash();
        let t = count(h);
        if t == 0 {
            continue;
        }
        let tandem = (i > 0 && mv[i - 1].hash() == h) || (i + 1 < mv.len() && mv[i + 1].hash() == h);
        m.push(Seed { hash: h, q_pos: p.y as u32, q_span: (p.x & 0xff) as u32, seg: (p.y >> 32) as u32, n: t, tandem, flt: false });
    }
    m
}

/// ksort.h's heap sift-down for KSORT_INIT_GENERIC(uint64_t): lt(a, b) = a < b (a max-heap).
fn heapdown_u64(mut i: usize, n: usize, l: &mut [u64]) {
    let tmp = l[i];
    let mut k = i;
    loop {
        k = (k << 1) + 1;
        if k >= n {
            break;
        }
        if k != n - 1 && l[k] < l[k + 1] {
            k += 1;
        }
        if l[k] < tmp {
            break;
        }
        l[i] = l[k];
        i = k;
    }
    l[i] = tmp;
}

fn heapmake_u64(l: &mut [u64]) {
    let n = l.len();
    let mut i = (n >> 1).wrapping_sub(1);
    while i != usize::MAX {
        heapdown_u64(i, n, l);
        i = i.wrapping_sub(1);
    }
}

/// mm_seed_select (seed.c): in each streak of seeds above max_occ, keep up to (streak length) /
/// dist of the least frequent ones (at most 128), and drop every seed above max_max_occ.
fn seed_select(a: &mut [Seed], len: i32, max_occ: u32, max_max_occ: u32, dist: i32) {
    let n = a.len();
    if n == 0 || n == 1 {
        return;
    }
    if !a.iter().any(|s| s.n > max_occ) {
        return;
    }
    let mut last0: i64 = -1;
    for i in 0..=n {
        if i == n || a[i].n <= max_occ {
            if i as i64 - last0 > 1 {
                let ps: i32 = if last0 < 0 { 0 } else { (a[last0 as usize].q_pos >> 1) as i32 };
                let pe: i32 = if i == n { len } else { (a[i].q_pos >> 1) as i32 };
                let (st, en) = ((last0 + 1) as usize, i);
                let mut max_high_occ = ((pe - ps) as f64 / dist as f64 + 0.499) as i32;
                if max_high_occ > 0 {
                    if max_high_occ > MAX_MAX_HIGH_OCC {
                        max_high_occ = MAX_MAX_HIGH_OCC;
                    }
                    let mut b: Vec<u64> = Vec::with_capacity(max_high_occ as usize);
                    let mut j = st;
                    while j < en && (b.len() as i32) < max_high_occ {
                        b.push((a[j].n as u64) << 32 | j as u64);
                        j += 1;
                    }
                    let k = b.len();
                    heapmake_u64(&mut b);
                    while j < en {
                        if (a[j].n as u64) < (b[0] >> 32) {
                            b[0] = (a[j].n as u64) << 32 | j as u64;
                            heapdown_u64(0, k, &mut b);
                        }
                        j += 1;
                    }
                    for x in &b {
                        a[(*x as u32) as usize].flt = true;
                    }
                }
                for s in &mut a[st..en] {
                    s.flt = !s.flt;
                }
                for s in &mut a[st..en] {
                    if s.n > max_max_occ {
                        s.flt = true;
                    }
                }
            }
            last0 = i as i64;
        }
    }
}

/// mm_collect_matches' filters: mm_seed_select when dist > 0 and max_max_occ > max_occ, else the
/// plain max_occ filter (sets each seed's `flt`).
pub fn mark(m: &mut [Seed], qlen: u32, max_occ: u32) {
    if OCC_DIST > 0 && MAX_MAX_OCC > max_occ {
        seed_select(m, qlen as i32, max_occ, MAX_MAX_OCC, OCC_DIST);
    } else {
        for s in m.iter_mut() {
            if s.n > max_occ {
                s.flt = true;
            }
        }
    }
}

/// mm_collect_matches' rep_len: the query bases the dropped seeds cover (it enters the mapping
/// quality, mm_set_mapq).
pub fn rep_len(m: &[Seed]) -> i32 {
    let (mut rl, mut st0, mut en0) = (0i32, 0i32, 0i32);
    for q in m.iter().filter(|q| q.flt) {
        let en = (q.q_pos >> 1) as i32 + 1;
        let st = en - q.q_span as i32;
        if st > en0 {
            rl += en0 - st0;
            st0 = st;
            en0 = en;
        } else {
            en0 = en;
        }
    }
    rl + en0 - st0
}

/// The seeds mm_collect_matches keeps, in order.
pub fn filter(mut m: Vec<Seed>, qlen: u32, max_occ: u32) -> Vec<Seed> {
    mark(&mut m, qlen, max_occ);
    m.retain(|s| !s.flt);
    m
}

/// ksort.h's heap sift-down for KSORT_INIT(heap, mm128_t, heap_lt): lt(a, b) = a.x > b.x.
fn heapdown_x(mut i: usize, n: usize, l: &mut [(u64, u64)]) {
    let tmp = l[i];
    let mut k = i;
    loop {
        k = (k << 1) + 1;
        if k >= n {
            break;
        }
        if k != n - 1 && l[k].0 > l[k + 1].0 {
            k += 1;
        }
        if l[k].0 > tmp.0 {
            break;
        }
        l[i] = l[k];
        i = k;
    }
    l[i] = tmp;
}

/// One anchor as collect_seed_hits_heap writes it (x, y), with the seed it came from and the
/// position word it was popped at.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Anchor {
    pub x: u64,
    pub y: u64,
    pub seed: u32,
    pub r: u64,
}

/// collect_seed_hits_heap: the anchors of the kept seeds, forward-strand ones in the heap's pop
/// order, then reverse-strand ones in the heap's pop order. `list(i)` is seed i's occurrence list,
/// sorted as the index stores it, of length seed i's count.
pub fn merge<'a, L: Fn(usize) -> &'a [u64]>(m: &[Seed], list: L, qlen: u32) -> Vec<Anchor> {
    let mut heap: Vec<(u64, u64)> = Vec::with_capacity(m.len());
    for (i, s) in m.iter().enumerate() {
        if s.n > 0 {
            heap.push((list(i)[0], (i as u64) << 32));
        }
    }
    let mut hs = heap.len();
    {
        let mut i = (hs >> 1).wrapping_sub(1);
        while i != usize::MAX {
            heapdown_x(i, hs, &mut heap);
            i = i.wrapping_sub(1);
        }
    }
    let total: usize = m.iter().map(|s| s.n as usize).sum();
    let (mut fwd, mut rev): (Vec<Anchor>, Vec<Anchor>) = (Vec::with_capacity(total), Vec::with_capacity(total));
    while hs > 0 {
        let (r, hy) = heap[0];
        let si = (hy >> 32) as usize;
        let q = &m[si];
        let rpos = (r as u32 >> 1) as u64;
        let extra = (q.seg as u64) << SEED_SEG_SHIFT | if q.tandem { SEED_TANDEM } else { 0 };
        if (r & 1) == (q.q_pos & 1) as u64 {
            fwd.push(Anchor { x: (r & 0xffff_ffff_0000_0000) | rpos, y: (q.q_span as u64) << 32 | (q.q_pos >> 1) as u64 | extra, seed: si as u32, r });
        } else {
            let qy = qlen.wrapping_sub((q.q_pos >> 1) + 1 - q.q_span).wrapping_sub(1);
            rev.push(Anchor { x: 1u64 << 63 | (r & 0xffff_ffff_0000_0000) | rpos, y: (q.q_span as u64) << 32 | qy as u64 | extra, seed: si as u32, r });
        }
        let idx = hy as u32;
        if idx < q.n - 1 {
            heap[0].1 += 1;
            heap[0].0 = list(si)[idx as usize + 1];
        } else {
            heap[0] = heap[hs - 1];
            hs -= 1;
        }
        heapdown_x(0, hs, &mut heap);
    }
    fwd.extend(rev);
    fwd
}

/// Two runs' anchors agree for chaining (§2.9): after leaving out each run's anchors at positions
/// the update removes or adds (`gone`), the sequences hold the same anchors in the same order,
/// except that a group of anchors at one position with no other anchor of its strand and
/// sequence within max_dist_x may come in any order (it can never chain, §2.8, 2).
pub fn agree(a: &[Anchor], b: &[Anchor], gone_a: &dyn Fn(&Anchor) -> bool, gone_b: &dyn Fn(&Anchor) -> bool, max_dist_x: u64) -> bool {
    let ka: Vec<(u64, u64)> = a.iter().filter(|x| !gone_a(x)).map(|x| (x.x, x.y)).collect();
    let kb: Vec<(u64, u64)> = b.iter().filter(|x| !gone_b(x)).map(|x| (x.x, x.y)).collect();
    agree_seq(&ka, &kb, max_dist_x)
}

/// `agree` on the anchors (x, y) each run keeps.
pub fn agree_seq(ka: &[(u64, u64)], kb: &[(u64, u64)], max_dist_x: u64) -> bool {
    if ka.len() != kb.len() {
        return false;
    }
    let n = ka.len();
    let mut i = 0usize;
    while i < n {
        let mut j = i + 1;
        while j < n && ka[j].0 == ka[i].0 {
            j += 1;
        }
        // the same position in both, as a group of the same size
        if (i..j).any(|t| kb[t].0 != ka[i].0) || (j < n && kb[j].0 == ka[i].0) {
            return false;
        }
        if ka[i..j] != kb[i..j] {
            let x = ka[i].0;
            let near = |t: usize| ka[t].0 >> 32 == x >> 32 && ka[t].0.abs_diff(x) <= max_dist_x;
            let alone = j - i >= 2 && !(i > 0 && near(i - 1)) && !(j < n && near(j));
            if !alone {
                return false;
            }
            let (mut sa, mut sb) = (ka[i..j].to_vec(), kb[i..j].to_vec());
            sa.sort_unstable();
            sb.sort_unstable();
            if sa != sb {
                return false;
            }
        }
        i = j;
    }
    true
}

/// One pair classify deferred to the replay (§2.9): its two sequences and read 1's name as minimap2
/// reads it (up to the first white space) in the caller's arena, and whether the original run's
/// re-chaining pass ran (or there is no report: both passes replayed).
#[derive(Clone, Copy, Debug)]
pub struct Pending {
    pub s1: (usize, usize),
    pub s2: (usize, usize),
    pub name: (usize, usize),
    pub pass2: bool,
}

/// The name kseq gives minimap2 for a FASTQ record starting at `rec[0]` = '@': up to the first
/// white space (isspace) or the end of the line.
pub fn kseq_name(rec: &[u8]) -> (usize, usize) {
    let mut e = 1usize;
    while e < rec.len() && !matches!(rec[e], b' ' | b'\t' | b'\n' | b'\r' | 0x0b | 0x0c) {
        e += 1;
    }
    (1.min(rec.len()), e)
}

/// What the replay found for a pair.
pub const V_AGREE: u8 = 0;
pub const V_DIFFER1: u8 = 1;
pub const V_DIFFER2: u8 = 2;
pub const V_REP_LEN: u8 = 3;
pub const V_UNAVAILABLE: u8 = 4;
pub const V_SEEDS: u8 = 5;
pub const V_NOT_ALONE: u8 = 6;
/// align/minimap2-sr/8: the regions chain_post keeps differ; an anchor of one is inner (its
/// alignment can read a change); the original run's first pass makes more anchors than
/// --replay-max-anchors (re-mapped without a replay)
pub const V_REGIONS: u8 = 8;
pub const V_INNER: u8 = 9;
pub const V_HEAVY: u8 = 10;

/// The anchor counts by which the replay's cost is reported (and the deferred pairs sampled):
/// below 1,000, below 3,000, below 10,000, and above.
pub const ANCHOR_EDGES: [u64; 3] = [1000, 3000, 10000];

pub fn anchor_bucket(n: u64) -> usize {
    ANCHOR_EDGES.iter().take_while(|&&e| n >= e).count()
}

/// What a replay compares: the anchors (align/minimap2-sr/7) or the regions chain_post keeps (/8).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Mode {
    Anchors,
    Chains,
}

#[derive(Default, Clone, Debug)]
pub struct Stats {
    pub pairs: u64,
    pub agree: u64,
    pub differ_pass1: u64,
    pub differ_pass2: u64,
    pub rep_len: u64,
    pub unavailable: u64,
    pub seeds: u64,
    pub not_alone: u64,
    pub regions: u64,
    pub inner: u64,
    /// /8: pairs found inner from the original run alone (the new run not replayed)
    pub inner_first: u64,
    /// /8: anchors whose chaining DP values were copied from a cluster computed before, and computed
    pub dp_reused: u64,
    pub dp_computed: u64,
    /// pairs over --replay-max-anchors
    pub heavy: u64,
    /// per anchor bucket (`anchor_bucket` of the original run's first pass): pairs, reused, and the
    /// replay's wall time in ns (the CPU time is apportioned by it)
    pub by_anchors: [[u64; 3]; 4],
    pub batches: u64,
    pub hashes: u64,
    pub derived: u64,
    pub positions: u64,
    pub index_bytes: u64,
    pub index_seconds: f64,
    pub replay_seconds: f64,
    /// CPU time of the replay's threads (the read pass runs beside them)
    pub replay_cpu_seconds: f64,
}

impl Stats {
    pub fn add(&mut self, o: &Stats) {
        self.pairs += o.pairs;
        self.agree += o.agree;
        self.differ_pass1 += o.differ_pass1;
        self.differ_pass2 += o.differ_pass2;
        self.rep_len += o.rep_len;
        self.unavailable += o.unavailable;
        self.seeds += o.seeds;
        self.not_alone += o.not_alone;
        self.regions += o.regions;
        self.inner += o.inner;
        self.inner_first += o.inner_first;
        self.dp_reused += o.dp_reused;
        self.dp_computed += o.dp_computed;
        self.heavy += o.heavy;
        for (a, b) in self.by_anchors.iter_mut().zip(o.by_anchors.iter()) {
            for (x, y) in a.iter_mut().zip(b.iter()) {
                *x += *y;
            }
        }
        self.batches += o.batches;
        self.hashes += o.hashes;
        self.derived += o.derived;
        self.positions = self.positions.max(o.positions);
        self.index_bytes = self.index_bytes.max(o.index_bytes);
        self.index_seconds += o.index_seconds;
        self.replay_seconds += o.replay_seconds;
        self.replay_cpu_seconds += o.replay_cpu_seconds;
    }

    fn count(&mut self, v: u8) {
        match v {
            V_AGREE => self.agree += 1,
            V_DIFFER1 => self.differ_pass1 += 1,
            V_DIFFER2 => self.differ_pass2 += 1,
            V_REP_LEN => self.rep_len += 1,
            V_SEEDS => self.seeds += 1,
            V_NOT_ALONE => self.not_alone += 1,
            V_REGIONS => self.regions += 1,
            V_INNER => self.inner += 1,
            V_HEAVY => self.heavy += 1,
            _ => self.unavailable += 1,
        }
    }
}

/// The occurrence lists of the hashes a batch of deferred pairs holds, in the old index and as the
/// new index holds them (derived through the zone map). A list longer than max_occ is held as a
/// count (it never yields an anchor but in a first pass with one seed, where the pair is re-mapped).
pub struct Store {
    /// the hashes, in the index's bucket order (bucket = hash & mask, then hash)
    keys: Vec<u64>,
    mask: u64,
    boff: Vec<u32>,
    /// old index: count and offset of each hash's list (NO_LIST: a count alone)
    cnt: Vec<u32>,
    off: Vec<u64>,
    /// new index, where it differs (the zone map's hashes): key index -> (count, offset)
    new: std::collections::HashMap<u32, (u32, u64)>,
    pos: Vec<u64>,
}

const NO_LIST: u64 = u64::MAX;

impl Store {
    #[inline(always)]
    fn find(&self, h: u64) -> Option<usize> {
        let bk = (h & self.mask) as usize;
        let (a, b) = (self.boff[bk] as usize, self.boff[bk + 1] as usize);
        self.keys[a..b].binary_search(&h).ok().map(|i| a + i)
    }

    #[inline(always)]
    fn entry(&self, run: usize, h: u64) -> Option<(u32, u64)> {
        let i = self.find(h)?;
        if run == 1 {
            if let Some(&x) = self.new.get(&(i as u32)) {
                return Some(x);
            }
        }
        Some((self.cnt[i], self.off[i]))
    }

    #[inline(always)]
    fn count(&self, run: usize, h: u64) -> u32 {
        self.entry(run, h).map(|x| x.0).unwrap_or(0)
    }

    #[inline(always)]
    fn list(&self, run: usize, h: u64) -> Option<&[u64]> {
        let (c, o) = self.entry(run, h).unwrap_or((0, NO_LIST));
        if o == NO_LIST {
            return if c == 0 { Some(&[]) } else { None };
        }
        Some(&self.pos[o as usize..o as usize + c as usize])
    }
}

/// The old index the prep read, open for the whole classify run: its bucket directory (where each
/// bucket's positions and key table lie), read once; its SHA-256, computed on a thread of its own
/// from the start and checked before the first batch's verdicts are used; then only that the file
/// keeps its size and time. Each batch reads the key tables and positions of the buckets that hold
/// its hashes, on several threads.
pub struct OldIndex {
    path: String,
    sha: String,
    file: std::fs::File,
    pub w: usize,
    pub k: usize,
    b: u32,
    dir: Vec<(u64, u32, u64, u32)>,
    len: u64,
    mtime: Option<std::time::SystemTime>,
    sha_thread: Option<std::thread::JoinHandle<crate::util::Result<String>>>,
}

impl OldIndex {
    pub fn open(path: &str, sha: &str) -> crate::util::Result<OldIndex> {
        use std::os::unix::fs::FileExt;
        let file = std::fs::File::open(path).map_err(|e| crate::util::Error::new(format!("cannot open {}: {}", path, e)))?;
        let meta = file.metadata()?;
        let len = meta.len();
        let rd = |buf: &mut [u8], off: u64| -> crate::util::Result<()> { file.read_exact_at(buf, off).map_err(|e| crate::util::Error::new(format!("{}: {} at byte {}", path, e, off))) };
        let mut h = [0u8; 24];
        rd(&mut h, 0)?;
        crate::ensure!(&h[..4] == b"MMI\x02", "{} is not a minimap2 index (MMI\\2)", path);
        let (w, k, b, n_seq) = (crate::util::le_u32(&h[4..]), crate::util::le_u32(&h[8..]), crate::util::le_u32(&h[12..]), crate::util::le_u32(&h[16..]));
        crate::ensure!(b <= 30 && k <= 28 && w < 256, "{}: implausible index parameters", path);
        let mut off = 24u64;
        for _ in 0..n_seq {
            let mut l = [0u8; 1];
            rd(&mut l, off)?;
            off += 1 + l[0] as u64 + 4;
        }
        let nb = 1usize << b;
        let mut dir = Vec::with_capacity(nb);
        let mut x = [0u8; 4];
        for _ in 0..nb {
            rd(&mut x, off)?;
            let n = crate::util::le_u32(&x);
            let p_off = off + 4;
            let s_off = p_off + 8 * n as u64;
            rd(&mut x, s_off)?;
            let size = crate::util::le_u32(&x);
            let k_off = s_off + 4;
            dir.push((p_off, n, k_off, size));
            off = k_off + 16 * size as u64;
            crate::ensure!(off <= len, "{}: the buckets run past the end of the file", path);
        }
        let p = path.to_string();
        let sha_thread = Some(std::thread::spawn(move || -> crate::util::Result<String> {
            use std::io::Read;
            let mut f = std::fs::File::open(&p)?;
            let mut hs = crate::hash::Sha256::new();
            let mut buf = vec![0u8; 8 << 20];
            loop {
                let n = f.read(&mut buf)?;
                if n == 0 {
                    break;
                }
                hs.update(&buf[..n]);
            }
            Ok(hs.hex())
        }));
        Ok(OldIndex { path: path.to_string(), sha: sha.to_string(), file, w: w as usize, k: k as usize, b, dir, len, mtime: meta.modified().ok(), sha_thread })
    }

    /// The first time: the file's SHA-256 is the prep's. Every time: the file kept its size and time.
    fn verify(&mut self) -> crate::util::Result<()> {
        if let Some(t) = self.sha_thread.take() {
            let got = t.join().map_err(|_| crate::util::Error::new("the SHA-256 thread failed"))??;
            crate::ensure!(got == self.sha, "{}: SHA-256 {}, but the prep read an index with {}: the replay needs the old index the prep read", self.path, got, self.sha);
        }
        let m = std::fs::metadata(&self.path)?;
        crate::ensure!(m.len() == self.len && m.modified().ok() == self.mtime, "{} changed while classify read it", self.path);
        Ok(())
    }

    /// The hashes of a batch's pairs, in bucket order.
    fn hashes(&self, arena: &[u8], pend: &[Pending], mid_occ: u32, threads: usize) -> Vec<u64> {
        let chunk = (pend.len() / (threads * 8)).clamp(256, 65536);
        let next = std::sync::atomic::AtomicUsize::new(0);
        let (w, k) = (self.w, self.k);
        let parts: Vec<Vec<u64>> = std::thread::scope(|sc| {
            let hs: Vec<_> = (0..threads).map(|_| sc.spawn(|| {
                let mut rc = Vec::new();
                let mut out: Vec<u64> = Vec::new();
                loop {
                    let lo = next.fetch_add(1, std::sync::atomic::Ordering::Relaxed) * chunk;
                    if lo >= pend.len() {
                        break;
                    }
                    for p in &pend[lo..(lo + chunk).min(pend.len())] {
                        let (mv, _) = pair_minimizers(&arena[p.s1.0..p.s1.1], &arena[p.s2.0..p.s2.1], w, k, mid_occ, &mut rc);
                        out.extend(mv.iter().map(|m| m.hash()));
                    }
                    if out.len() > 1 << 22 {
                        out.sort_unstable();
                        out.dedup();
                    }
                }
                out.sort_unstable();
                out.dedup();
                out
            })).collect();
            hs.into_iter().map(|h| h.join().expect("a replay thread")).collect()
        });
        let mut all: Vec<u64> = parts.into_iter().flatten().collect();
        all.sort_unstable();
        all.dedup();
        let mask = (1u64 << self.b) - 1;
        all.sort_unstable_by_key(|&h| (h & mask, h));
        all
    }

    /// The lists of `keys` (in bucket order) in the old index, and in the new index through the
    /// zone map; the index checked (`verify`) before they are returned.
    fn load(&mut self, keys: Vec<u64>, zm: &crate::zmap::ZMap, threads: usize, st: &mut Stats) -> crate::util::Result<Store> {
        use std::os::unix::fs::FileExt;
        let nb = 1usize << self.b;
        let mask = (1u64 << self.b) - 1;
        let n = keys.len();
        crate::ensure!(n < u32::MAX as usize, "the replay: too many hashes");
        let mut boff = vec![0u32; nb + 1];
        for &h in &keys {
            boff[(h & mask) as usize + 1] += 1;
        }
        for i in 0..nb {
            boff[i + 1] += boff[i];
        }
        let (file, dir, b, path) = (&self.file, &self.dir, self.b, self.path.as_str());
        let next = std::sync::atomic::AtomicUsize::new(0);
        type Part = (Vec<(u32, u32, u64)>, Vec<u64>);
        let parts: Vec<crate::util::Result<Part>> = std::thread::scope(|sc| {
            let hs: Vec<_> = (0..threads).map(|_| sc.spawn(|| -> crate::util::Result<Part> {
                let (mut ent, mut pos): Part = (Vec::new(), Vec::new());
                let (mut kbuf, mut pbuf): (Vec<u8>, Vec<u8>) = (Vec::new(), Vec::new());
                loop {
                    let b0 = next.fetch_add(16, std::sync::atomic::Ordering::Relaxed);
                    if b0 >= nb {
                        break;
                    }
                    for bk in b0..(b0 + 16).min(nb) {
                        let (lo, hi) = (boff[bk] as usize, boff[bk + 1] as usize);
                        if lo == hi {
                            continue;
                        }
                        let (p_off, pn, k_off, size) = dir[bk];
                        kbuf.resize(size as usize * 16, 0);
                        file.read_exact_at(&mut kbuf, k_off).map_err(|e| crate::util::Error::new(format!("{}: {}", path, e)))?;
                        let mut p_loaded = false;
                        let want = &keys[lo..hi];
                        for e in 0..size as usize {
                            let key = crate::util::le_u64(&kbuf[16 * e..]);
                            let h = ((key >> 1) << b) | bk as u64;
                            let j = match want.binary_search(&h) {
                                Ok(j) => lo + j,
                                Err(_) => continue,
                            };
                            let val = crate::util::le_u64(&kbuf[16 * e + 8..]);
                            if key & 1 == 1 {
                                ent.push((j as u32, 1, pos.len() as u64));
                                pos.push(val);
                                continue;
                            }
                            let (o, c) = ((val >> 32) as usize, (val & 0xffff_ffff) as usize);
                            if c > MAX_OCC as usize {
                                ent.push((j as u32, c as u32, NO_LIST));
                                continue;
                            }
                            if !p_loaded {
                                pbuf.resize(pn as usize * 8, 0);
                                file.read_exact_at(&mut pbuf, p_off).map_err(|e| crate::util::Error::new(format!("{}: {}", path, e)))?;
                                p_loaded = true;
                            }
                            crate::ensure!(o + c <= pn as usize, "{}: a key points outside its bucket", path);
                            ent.push((j as u32, c as u32, pos.len() as u64));
                            for t in o..o + c {
                                pos.push(crate::util::le_u64(&pbuf[8 * t..]));
                            }
                        }
                    }
                }
                Ok((ent, pos))
            })).collect();
            hs.into_iter().map(|h| h.join().expect("an index thread")).collect()
        });
        let mut cnt = vec![0u32; n];
        let mut off = vec![NO_LIST; n];
        let mut pos: Vec<u64> = Vec::new();
        for part in parts {
            let (ent, p) = part?;
            let base = pos.len() as u64;
            pos.extend_from_slice(&p);
            for (j, c, o) in ent {
                cnt[j as usize] = c;
                off[j as usize] = if o == NO_LIST { NO_LIST } else { base + o };
            }
        }
        // the new index's lists: a hash of the zone map loses its old zone positions and gains its
        // new ones (outside the zones both indexes store it alike, §2.2; no deferred pair holds a
        // hash stored in a moved piece)
        let mut new: std::collections::HashMap<u32, (u32, u64)> = std::collections::HashMap::new();
        for (i, &h) in keys.iter().enumerate() {
            let (e, ro, rn) = match zm.get(h) {
                Some(x) => x,
                None => continue,
            };
            crate::ensure!(cnt[i] == e.n_old, "hash {:x}: {} positions in {}, the zone map says {}: the prep's zone map is not this index's", h, cnt[i], path, e.n_old);
            st.derived += 1;
            if off[i] == NO_LIST || e.n_new > MAX_OCC {
                new.insert(i as u32, (e.n_new, NO_LIST)); // a count alone
                continue;
            }
            let old = &pos[off[i] as usize..(off[i] + cnt[i] as u64) as usize];
            let oz = &zm.r[ro];
            let mut v: Vec<u64> = old.iter().copied().filter(|x| oz.binary_search(x).is_err()).collect();
            crate::ensure!(v.len() + oz.len() == old.len(), "hash {:x}: an old zone position is not in {}", h, path);
            v.extend_from_slice(&zm.r[rn]);
            v.sort_unstable();
            crate::ensure!(v.len() == e.n_new as usize && v.windows(2).all(|x| x[0] < x[1]), "hash {:x}: the derived list holds {} positions, the zone map says {}", h, v.len(), e.n_new);
            new.insert(i as u32, (e.n_new, pos.len() as u64));
            pos.extend_from_slice(&v);
        }
        st.hashes += n as u64;
        st.positions = st.positions.max(pos.len() as u64);
        st.index_bytes = self.len;
        self.verify()?;
        Ok(Store { keys, mask, boff, cnt, off, new, pos })
    }
}

/// One batch of deferred pairs: their lists from the old index (and the new, derived), then each
/// pair replayed in both runs. Returns one verdict per pair (V_*).
#[allow(clippy::too_many_arguments)]
pub fn replay_batch(oi: &mut OldIndex, arena: &[u8], pend: &[Pending], mode: Mode, zm: &crate::zmap::ZMap, mid_occ: u32, max_anchors: u64, threads: usize, st: &mut Stats) -> crate::util::Result<(Vec<u8>, Vec<u32>)> {
    let clock = crate::util::Clock::start();
    let threads = threads.max(1);
    st.pairs += pend.len() as u64;
    st.batches += 1;
    let keys = oi.hashes(arena, pend, mid_occ, threads);
    let store = oi.load(keys, zm, threads, st)?;
    st.index_seconds += clock.s();
    let t1 = crate::util::Clock::start();
    let (w, k) = (oi.w, oi.k);
    let chunk = (pend.len() / (threads * 8)).clamp(64, 16384);
    let mut verdict = vec![V_AGREE; pend.len()];
    let mut anchors = vec![0u32; pend.len()];
    let mut wall = vec![0u64; pend.len()];
    {
        let mut rest: &mut [u8] = &mut verdict;
        let mut rest_a: &mut [u32] = &mut anchors;
        let mut rest_w: &mut [u64] = &mut wall;
        let mut sl: Vec<(usize, &mut [u8], &mut [u32], &mut [u64])> = Vec::new();
        let mut at = 0usize;
        while !rest.is_empty() {
            let take = chunk.min(rest.len());
            let (a, b) = rest.split_at_mut(take);
            let (aa, ab) = rest_a.split_at_mut(take);
            let (wa, wb) = rest_w.split_at_mut(take);
            sl.push((at, a, aa, wa));
            at += take;
            rest = b;
            rest_a = ab;
            rest_w = wb;
        }
        sl.reverse();
        let slices = std::sync::Mutex::new(sl);
        let store = &store;
        let dp = std::sync::Mutex::new((0u64, 0u64, 0u64, 0f64));
        std::thread::scope(|sc| {
            let hs: Vec<_> = (0..threads).map(|_| sc.spawn(|| {
                let cpu0 = crate::util::thread_cpu_seconds();
                let mut rc = Vec::new();
                let (mut reused, mut computed, mut first) = (0u64, 0u64, 0u64);
                loop {
                    let job = { slices.lock().unwrap().pop() };
                    let (lo, out, out_a, out_w) = match job {
                        Some(x) => x,
                        None => break,
                    };
                    for (j, v) in out.iter_mut().enumerate() {
                        let p = &pend[lo + j];
                        let (s1, s2) = (&arena[p.s1.0..p.s1.1], &arena[p.s2.0..p.s2.1]);
                        let t0 = std::time::Instant::now();
                        let (vv, na) = match mode {
                            Mode::Anchors => replay_pair(s1, s2, p.pass2, store, w, k, mid_occ, &mut rc),
                            Mode::Chains => {
                                let mut cache = crate::chain::DpCache::default();
                                let (v, early, na) = replay_regions(s1, s2, &arena[p.name.0..p.name.1], store, zm, w, k, mid_occ, max_anchors, &mut rc, &mut cache);
                                reused += cache.reused;
                                computed += cache.computed;
                                first += early as u64;
                                (v, na)
                            }
                        };
                        *v = vv;
                        out_a[j] = na.min(u32::MAX as u64) as u32;
                        out_w[j] = t0.elapsed().as_nanos() as u64;
                    }
                }
                let cpu = crate::util::thread_cpu_seconds() - cpu0;
                let mut d = dp.lock().unwrap();
                d.0 += reused;
                d.1 += computed;
                d.2 += first;
                d.3 += cpu;
            })).collect();
            for h in hs {
                h.join().expect("a replay thread");
            }
        });
        let d = dp.into_inner().unwrap();
        st.dp_reused += d.0;
        st.dp_computed += d.1;
        st.inner_first += d.2;
        st.replay_cpu_seconds += d.3;
    }
    for ((&v, &na), &ns) in verdict.iter().zip(anchors.iter()).zip(wall.iter()) {
        st.count(v);
        let b = &mut st.by_anchors[anchor_bucket(na as u64)];
        b[0] += 1;
        b[1] += (v == V_AGREE) as u64;
        b[2] += ns;
    }
    st.replay_seconds += t1.s();
    Ok((verdict, anchors))
}

/// One pass of one run: the seeds kept, rep_len, their lists (None: a kept seed's list is held as a
/// count) and the anchors.
fn one_pass<'s>(all: &[Seed], qlen: u32, max_occ: u32, st: &'s Store, run: usize) -> Option<(Vec<Seed>, i32, Vec<&'s [u64]>, Vec<Anchor>)> {
    let mut m = all.to_vec();
    mark(&mut m, qlen, max_occ);
    let rl = rep_len(&m);
    m.retain(|s| !s.flt);
    let mut lists: Vec<&[u64]> = Vec::with_capacity(m.len());
    for s in &m {
        lists.push(st.list(run, s.hash)?);
    }
    let a = merge(&m, |i| lists[i], qlen);
    Some((m, rl, lists, a))
}

/// One pair in both runs (align/minimap2-sr/7): each pass that may run (the first; the re-chaining
/// pass when `pass2`) keeps the same seeds and the same query bases filtered (rep_len), and the
/// same anchors in the same order, but for anchors at positions one run stores and the other does
/// not (§2.8, 3 keeps them alone; checked here on the anchors themselves) and groups of anchors at
/// one position with no other anchor within the chaining distance (which never chain).
#[allow(clippy::too_many_arguments)]
fn replay_pair(s1: &[u8], s2: &[u8], pass2: bool, st: &Store, w: usize, k: usize, mid_occ: u32, rc: &mut Vec<u8>) -> (u8, u64) {
    let (mv, qlen) = pair_minimizers(s1, s2, w, k, mid_occ, rc);
    if mv.is_empty() {
        return (V_AGREE, 0);
    }
    let mut n_anchors = 0u64;
    let v = replay_pair_passes(&mv, qlen, pass2, st, mid_occ, &mut n_anchors);
    (v, n_anchors)
}

fn replay_pair_passes(mv: &[Mz], qlen: u32, pass2: bool, st: &Store, mid_occ: u32, n_anchors: &mut u64) -> u8 {
    // mg_lchain_dp's max_dist_x: max_frag_len - qlen_sum, at least max_gap and bw (mm_map_frag)
    let x = 800u64.saturating_sub(qlen as u64).max(100);
    let all: [Vec<Seed>; 2] = [collect_all(mv, |h| st.count(0, h)), collect_all(mv, |h| st.count(1, h))];
    for (pi, max_occ) in [(0usize, mid_occ), (1usize, MAX_OCC)] {
        if pi == 1 && !pass2 {
            continue;
        }
        let r0 = one_pass(&all[0], qlen, max_occ, st, 0);
        if pi == 0 {
            *n_anchors = r0.as_ref().map(|r| r.3.len() as u64).unwrap_or(0);
        }
        let r1 = one_pass(&all[1], qlen, max_occ, st, 1);
        let (Some(r0), Some(r1)) = (r0, r1) else { return V_UNAVAILABLE };
        if r0.1 != r1.1 {
            return V_REP_LEN;
        }
        if r0.0.len() != r1.0.len() || r0.0.iter().zip(r1.0.iter()).any(|(a, b)| a.hash != b.hash || a.q_pos != b.q_pos) {
            return V_SEEDS;
        }
        let mut seq: [Vec<(u64, u64)>; 2] = [Vec::new(), Vec::new()];
        for (run, r, o) in [(0usize, &r0, &r1), (1usize, &r1, &r0)] {
            // an anchor at a position the other run's list lacks: removed or added by the update; it
            // must be alone (no other anchor of its strand and sequence within X, at its own position
            // included), as §2.8's condition 3 found from the zone map
            let a = &r.3;
            let common: Vec<bool> = a.iter().map(|t| o.2[t.seed as usize].binary_search(&t.r).is_ok()).collect();
            for (j, t) in a.iter().enumerate() {
                if common[j] {
                    continue;
                }
                let near = |u: &Anchor| u.x >> 32 == t.x >> 32 && u.x.abs_diff(t.x) <= x;
                if (j > 0 && near(&a[j - 1])) || (j + 1 < a.len() && near(&a[j + 1])) {
                    return V_NOT_ALONE;
                }
            }
            seq[run] = a.iter().zip(common.iter()).filter(|(_, &c)| c).map(|(t, _)| (t.x, t.y)).collect();
        }
        if !agree_seq(&seq[0], &seq[1], x) {
            return if pi == 0 { V_DIFFER1 } else { V_DIFFER2 };
        }
    }
    V_AGREE
}

/// One run's mapping up to the end of chain_post (align/minimap2-sr/8): the first pass, or, when
/// mm_map_frag's re-chaining test asks for it, the second; that pass's rep_len, seeds, anchors and
/// chains, and the regions chain_post keeps.
struct Fin {
    rl: i32,
    seeds: Vec<Seed>,
    anchors: Vec<Anchor>,
    chains: crate::chain::Chains,
    regs: Vec<crate::chain::Reg>,
}

#[allow(clippy::too_many_arguments)]
fn final_regions(all: &[Seed], qlen: u32, lens: [usize; 2], mid_occ: u32, st: &Store, run: usize, k: usize, hash: u32, cache: &mut crate::chain::DpCache) -> Option<Fin> {
    let (s1, rl1, _, a1) = one_pass(all, qlen, mid_occ, st, run)?;
    let xy1: Vec<(u64, u64)> = a1.iter().map(|t| (t.x, t.y)).collect();
    let c1 = crate::chain::chain_sr(&xy1, qlen as i32, k, 2, Some(&mut *cache));
    let (rl, seeds, anchors, xy, chains) = if MAX_OCC > mid_occ && rl1 > 0 && crate::chain::needs_rechain(&c1, &xy1, 2) {
        let (s2, rl2, _, a2) = one_pass(all, qlen, MAX_OCC, st, run)?;
        let xy2: Vec<(u64, u64)> = a2.iter().map(|t| (t.x, t.y)).collect();
        let c2 = crate::chain::chain_sr(&xy2, qlen as i32, k, 2, Some(&mut *cache));
        (rl2, s2, a2, xy2, c2)
    } else {
        (rl1, s1, a1, xy1, c1)
    };
    let regs = crate::chain::chain_post_sr(hash, [lens[0] as i32, lens[1] as i32], &chains, &xy, k);
    Some(Fin { rl, seeds, anchors, chains, regs })
}

/// Whether an anchor is inner in one run (§2.8): its position is a zone position of its hash in
/// that run's index that is inner for every anchor, or a change lies within the reference its
/// alignment can read (the read's bases before and after the k-mer, `sr_reach`). An anchor whose
/// hash or position is outside the zone map lies more than W from every change (outer).
fn inner(zm: &crate::zmap::ZMap, run: usize, t: &Anchor, s: &Seed, lens: [usize; 2], k: u64) -> bool {
    let (_, ro, rn) = match zm.get(s.hash) {
        Some(x) => x,
        None => return false,
    };
    let rg = if run == 0 { ro } else { rn };
    let i = match zm.r[rg.clone()].binary_search(&t.r) {
        Ok(i) => rg.start + i,
        Err(_) => return false,
    };
    let z = (s.q_pos & 1) as u64;
    let seg = (s.seg as usize).min(1);
    let qc = (s.q_pos >> 1) as u64;
    let q = if seg == 1 { qc.saturating_sub(lens[0] as u64) } else { qc };
    let l = lens[seg] as u64;
    let (before, after) = (crate::classify::sr_reach((q + 1).saturating_sub(k)), crate::classify::sr_reach(l.saturating_sub(1 + q)));
    let rev = (t.r & 1) ^ z;
    let (wl, wr) = if rev == 0 { (before, after) } else { (after, before) };
    zm.pf[i] & crate::zmap::P_INNER != 0 || (zm.dl[i] as u64) < wl || (zm.dr[i] as u64) < wr
}

/// Whether an anchor of a region chain_post keeps is inner in its run.
fn any_inner(zm: &crate::zmap::ZMap, run: usize, f: &Fin, lens: [usize; 2], k: u64) -> bool {
    f.regs.iter().any(|r| {
        (r.as_..r.as_ + r.cnt).any(|j| {
            let t = &f.anchors[f.chains.idx[j as usize] as usize];
            inner(zm, run, t, &f.seeds[t.seed as usize], lens, k)
        })
    })
}

/// One pair in both runs (align/minimap2-sr/8, DESIGN §2.10): the same rep_len, the same regions
/// at the end of chain_post (in order, each with its score and its anchors' (x, y) in order), and
/// every anchor of them outer in both runs. Then everything mm_map_frag does after chain_post
/// (mm_seg_gen, mm_set_parent, alignment, pairing, MAPQ, the rl tag) reads the same. The original
/// run is replayed first; a pair with an inner anchor there is re-mapped without replaying the
/// new run (returned: true). The new run copies the chaining DP of every cluster it shares with
/// the original run (`cache`).
#[allow(clippy::too_many_arguments)]
fn replay_regions(s1: &[u8], s2: &[u8], name: &[u8], st: &Store, zm: &crate::zmap::ZMap, w: usize, k: usize, mid_occ: u32, max_anchors: u64, rc: &mut Vec<u8>, cache: &mut crate::chain::DpCache) -> (u8, bool, u64) {
    let (mv, qlen) = pair_minimizers(s1, s2, w, k, mid_occ, rc);
    if mv.is_empty() {
        return (V_AGREE, false, 0); // no seed in either run: unmapped in both
    }
    let lens = [s1.len(), s2.len()];
    let hash = crate::chain::frag_hash(name, qlen as i32);
    let all0 = collect_all(&mv, |h| st.count(0, h));
    // the original run's first pass: as many anchors as its kept seeds have occurrences
    let n_anchors: u64 = {
        let mut m = all0.clone();
        mark(&mut m, qlen, mid_occ);
        m.iter().filter(|s| !s.flt).map(|s| s.n as u64).sum()
    };
    if max_anchors > 0 && n_anchors > max_anchors {
        return (V_HEAVY, false, n_anchors);
    }
    let Some(f0) = final_regions(&all0, qlen, lens, mid_occ, st, 0, k, hash, cache) else { return (V_UNAVAILABLE, false, n_anchors) };
    if any_inner(zm, 0, &f0, lens, k as u64) {
        return (V_INNER, true, n_anchors);
    }
    let Some(f1) = final_regions(&collect_all(&mv, |h| st.count(1, h)), qlen, lens, mid_occ, st, 1, k, hash, cache) else { return (V_UNAVAILABLE, false, n_anchors) };
    if f0.rl != f1.rl {
        return (V_REP_LEN, false, n_anchors);
    }
    let same = f0.regs.len() == f1.regs.len()
        && f0.regs.iter().zip(f1.regs.iter()).all(|(r0, r1)| {
            r0.score == r1.score
                && r0.cnt == r1.cnt
                && (0..r0.cnt).all(|j| {
                    let a = &f0.anchors[f0.chains.idx[(r0.as_ + j) as usize] as usize];
                    let b = &f1.anchors[f1.chains.idx[(r1.as_ + j) as usize] as usize];
                    a.x == b.x && a.y == b.y
                })
        });
    if !same {
        return (V_REGIONS, false, n_anchors);
    }
    if any_inner(zm, 1, &f1, lens, k as u64) {
        return (V_INNER, false, n_anchors);
    }
    (V_AGREE, false, n_anchors)
}

/// FNV-1a over the anchors' (x, y) words, in order (the digest `replay-dump` prints and the
/// test build of minimap2 prints for its own anchors).
pub fn digest(a: &[Anchor]) -> u64 {
    let mut h: u64 = 0xcbf2_9ce4_8422_2325;
    for t in a {
        h = (h ^ t.x).wrapping_mul(0x0000_0100_0000_01b3);
        h = (h ^ t.y).wrapping_mul(0x0000_0100_0000_01b3);
    }
    h
}

/// gl1seq replay-dump --mmi IDX --r1 R1.fq[.gz] --r2 R2.fq[.gz] [--zmap PREP/Z.zmap] [--first N]
///        [--chains FILE]
///
/// For every pair and both passes (1: max_occ = mid_occ with mm_seed_select; 2: the re-chaining
/// pass, max_occ = 5000), the anchors this port of minimap2's seed merge gives from IDX's lists:
/// one line "name max_occ anchors digest rep_len". With --chains, the chains the port of
/// minimap2's chaining makes of them (chain.rs), in FILE: "name pass chains anchors digest" for
/// the first pass and, when the re-chaining test asks for it, the second, then "name R regions
/// rep_len digest" for the regions at the end of chain_post (the test build's GSQR line). With
/// --zmap (the zone map of IDX as the old index), the lists of the new index, derived as
/// align/minimap2-sr/7 derives them (each zone hash's old zone positions replaced by its new ones;
/// every count checked against the zone map). A test tool: it holds the whole index in memory.
pub fn dump_main(a: &crate::util::Args) -> crate::util::Result<()> {
    use std::collections::HashMap;
    use std::io::Write;
    let mmi = a.req("mmi")?;
    let r1p = a.req("r1")?;
    let r2p = a.req("r2")?;
    let zmp = a.opt("zmap");
    let first: u64 = a.num("first", 0)?;
    let chains_path = a.opt("chains");
    a.finish()?;
    let mut co = match &chains_path {
        Some(p) => Some(crate::util::create(p)?),
        None => None,
    };
    let mut rd = crate::mmi::Reader::open(&mmi)?;
    let (w, k) = (rd.header.w as usize, rd.header.k as usize);
    let mut lists: HashMap<u64, Vec<u64>> = HashMap::new();
    rd.for_each(|h, p| {
        lists.insert(h, p.to_vec());
    })?;
    if let Some(zp) = zmp {
        let zm = crate::zmap::ZMap::load(&zp)?;
        let mut derived = 0u64;
        for (i, h) in zm.keys.keys.clone().iter().enumerate() {
            let e = zm.entries[i];
            let (a0, b0) = (e.off as usize, e.off as usize + e.zold as usize);
            let old_z: Vec<u64> = zm.r[a0..b0].to_vec();
            let new_z: Vec<u64> = zm.r[b0..b0 + e.znew as usize].to_vec();
            let cur = lists.remove(h).unwrap_or_default();
            let mut v: Vec<u64> = cur.into_iter().filter(|x| old_z.binary_search(x).is_err()).collect();
            v.extend(new_z);
            v.sort_unstable();
            crate::ensure!(v.len() as u64 == e.n_new as u64, "hash {:x}: derived {} positions, the zone map says {}", h, v.len(), e.n_new);
            if !v.is_empty() {
                lists.insert(*h, v);
            }
            derived += 1;
        }
        eprintln!("replay-dump: {} lists derived for the new index", derived);
    }
    let mut f1 = crate::fastq::FqFile::open(&r1p, 1)?;
    let mut f2 = crate::fastq::FqFile::open(&r2p, 1)?;
    let out = std::io::stdout();
    let mut o = std::io::BufWriter::new(out.lock());
    let (mut rc, mut recs1, mut recs2) = (Vec::new(), Vec::new(), Vec::new());
    let mut done = 0u64;
    loop {
        let (b1, n1) = f1.take(10000)?;
        let (b2, n2) = f2.take(10000)?;
        crate::ensure!(n1 == n2, "the read files have different numbers of records");
        if n1 == 0 {
            break;
        }
        crate::fastq::parse_records(&b1, "r1", done, &mut recs1)?;
        crate::fastq::parse_records(&b2, "r2", done, &mut recs2)?;
        for (x, y) in recs1.iter().zip(recs2.iter()) {
            if first > 0 && done >= first {
                break;
            }
            done += 1;
            let (s1, s2) = (&b1[x.seq.0..x.seq.1], &b2[y.seq.0..y.seq.1]);
            let name = String::from_utf8_lossy(&b1[x.name.0..x.name.1]).into_owned();
            let (mv, qlen) = pair_minimizers(s1, s2, w, k, MID_OCC, &mut rc);
            if qlen == 0 {
                continue;
            }
            let all = collect_all(&mv, |h| lists.get(&h).map(|v| v.len() as u32).unwrap_or(0));
            let mut passes: Vec<Option<(Vec<(u64, u64)>, i32)>> = Vec::new();
            for max_occ in [MID_OCC, MAX_OCC] {
                let mut m = all.clone();
                mark(&mut m, qlen, max_occ);
                let rl = rep_len(&m);
                m.retain(|s| !s.flt);
                if m.iter().any(|s| !lists.contains_key(&s.hash)) {
                    writeln!(o, "{}\t{}\tunavailable\t-\t{}", name, max_occ, rl)?;
                    passes.push(None);
                    continue;
                }
                let anchors = merge(&m, |i| &lists[&m[i].hash][..], qlen);
                writeln!(o, "{}\t{}\t{}\t{:016x}\t{}", name, max_occ, anchors.len(), digest(&anchors), rl)?;
                passes.push(Some((anchors.iter().map(|t| (t.x, t.y)).collect(), rl)));
            }
            if let Some(c) = co.as_mut() {
                match &passes[0] {
                    None => writeln!(c, "{}\t1\tunavailable\t-\t-", name)?,
                    Some((a1, rl1)) => {
                        let c1 = crate::chain::chain_sr(a1, qlen as i32, k, 2, None);
                        writeln!(c, "{}\t1\t{}\t{}\t{:016x}", name, c1.u.len(), c1.idx.len(), crate::chain::digest(&c1, a1))?;
                        let mut fin: Option<(crate::chain::Chains, &Vec<(u64, u64)>, i32)> = None;
                        if MAX_OCC > MID_OCC && *rl1 > 0 && crate::chain::needs_rechain(&c1, a1, 2) {
                            match &passes[1] {
                                None => writeln!(c, "{}\t2\tunavailable\t-\t-", name)?,
                                Some((a2, rl2)) => {
                                    let c2 = crate::chain::chain_sr(a2, qlen as i32, k, 2, None);
                                    writeln!(c, "{}\t2\t{}\t{}\t{:016x}", name, c2.u.len(), c2.idx.len(), crate::chain::digest(&c2, a2))?;
                                    fin = Some((c2, a2, *rl2));
                                }
                            }
                        } else {
                            fin = Some((c1, a1, *rl1));
                        }
                        // the regions at the end of chain_post (minimap2's GSQR line)
                        if let Some((cc, aa, rl)) = fin {
                            let rec = &b1[x.start..x.end];
                            let nm = kseq_name(rec);
                            let hash = crate::chain::frag_hash(&rec[nm.0..nm.1], qlen as i32);
                            let regs = crate::chain::chain_post_sr(hash, [s1.len() as i32, s2.len() as i32], &cc, aa, k);
                            writeln!(c, "{}\tR\t{}\t{}\t{:016x}", name, regs.len(), rl, crate::chain::digest_regs(&regs, &cc, aa))?;
                        }
                    }
                }
            }
        }
        if first > 0 && done >= first {
            break;
        }
    }
    if let Some(mut c) = co {
        c.flush()?;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    /// minimap2's heap on (x, y) pops x in ascending order; equal x follow the arrangement.
    #[test]
    fn heap_pops_in_order() {
        let mut seed = 7u64;
        let mut rnd = || {
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            seed
        };
        for _ in 0..200 {
            let n = (rnd() % 40 + 1) as usize;
            let lists: Vec<Vec<u64>> = (0..n).map(|_| {
                let mut v: Vec<u64> = (0..(rnd() % 6 + 1)).map(|_| rnd() % 50 << 1).collect();
                v.sort_unstable();
                v
            }).collect();
            let m: Vec<Seed> = lists.iter().enumerate().map(|(i, l)| Seed { hash: i as u64, q_pos: (i as u32) << 1, q_span: 21, seg: 0, n: l.len() as u32, tandem: false, flt: false }).collect();
            let a = merge(&m, |i| &lists[i][..], 300);
            let xs: Vec<u64> = a.iter().map(|x| x.x).collect();
            let mut s = xs.clone();
            s.sort_unstable();
            assert_eq!(xs, s);
            assert_eq!(a.len(), lists.iter().map(|l| l.len()).sum::<usize>());
        }
    }

    /// Two runs agree when they keep the same anchors in the same order, but a group at one
    /// position with no other anchor of its strand and sequence within the chaining distance may
    /// come in any order.
    #[test]
    fn agreement() {
        let x = |rid: u64, p: u64| rid << 32 | p;
        let a = vec![(x(0, 100), 1), (x(0, 5000), 7), (x(0, 5000), 40), (x(0, 9000), 3)];
        let mut b = a.clone();
        assert!(agree_seq(&a, &b, 500));
        b.swap(1, 2); // the group at 5000 is alone: any order
        assert!(agree_seq(&a, &b, 500));
        // with a neighbour 300 away it can chain: the order matters
        let mut a2 = a.clone();
        a2.insert(3, (x(0, 5300), 9));
        let mut b2 = a2.clone();
        b2.swap(1, 2);
        assert!(!agree_seq(&a2, &b2, 500));
        assert!(agree_seq(&a2, &b2, 200));
        // a neighbour on another sequence or strand is no neighbour
        let mut a3 = a.clone();
        a3.insert(3, (x(1, 5100), 9));
        let mut b3 = a3.clone();
        b3.swap(1, 2);
        assert!(agree_seq(&a3, &b3, 500));
        // different anchors, or a different count, never agree
        let mut b4 = a.clone();
        b4[3].1 = 4;
        assert!(!agree_seq(&a, &b4, 500));
        assert!(!agree_seq(&a, &a[..3], 500));
    }

    /// rep_len: the query bases the dropped seeds' k-mers cover, overlaps merged
    #[test]
    fn repetitive_length() {
        let s = |end: u32, flt: bool| Seed { hash: 0, q_pos: end << 1, q_span: 21, seg: 0, n: 1, tandem: false, flt };
        assert_eq!(rep_len(&[s(30, false), s(60, false)]), 0);
        // [10, 31) and [20, 41) merge into [10, 41); [80, 101) apart
        assert_eq!(rep_len(&[s(30, true), s(40, true), s(50, false), s(100, true)]), 31 + 21);
    }

    /// mm_seed_select keeps, per high-frequency streak, the least frequent seeds, at most
    /// (streak length / dist) of them, and drops those above max_max_occ.
    #[test]
    fn selection_by_count() {
        let s = |q: u32, n: u32| Seed { hash: q as u64, q_pos: q << 1, q_span: 21, seg: 0, n, tandem: false, flt: false };
        // a streak of 5 high seeds over query 0..600 (no low seed): max_high_occ = 600 / 500 + .499 -> 1
        let m = vec![s(0, 2000), s(100, 1500), s(200, 3000), s(300, 1500), s(400, 5000)];
        let kept = filter(m.clone(), 600, 1000);
        assert_eq!(kept.iter().map(|x| x.q_pos >> 1).collect::<Vec<_>>(), vec![100]);
        // low seeds pass; a seed above 4095 is dropped even when chosen
        let m2 = vec![s(0, 3), s(50, 5000), s(1200, 7)];
        let kept2 = filter(m2, 1300, 1000);
        assert_eq!(kept2.iter().map(|x| x.q_pos >> 1).collect::<Vec<_>>(), vec![0, 1200]);
        // the re-chaining pass: the plain filter at 5000
        let kept3 = filter(m, 600, 5000);
        assert_eq!(kept3.len(), 5);
    }
}

/// gl1seq replay-bench --prep PREP --r1 R1.fq[.gz] --r2 R2.fq[.gz] [--mode chains|anchors]
///        [--old-mmi PATH] [--threads N] [--first N] [--mid-occ N] [--max-anchors N]
///        [--verdicts FILE] [--report FILE]
///
/// The replay alone, on every pair of R1/R2 as a deferred pair (§2.9 `anchors`, §2.10 `chains`,
/// the default) whose re-chaining pass may run (as a pair without a report): the prep's zone map
/// and the old index it read (its SHA-256 checked), in one batch. Prints the replay's statistics as
/// classify's report gives them; --verdicts writes one byte per pair (its verdict, `V_*`), so that
/// two builds can be shown to decide every pair alike, and --report the statistics as JSON. For
/// timing the replay on a sample of deferred pairs (classify --deferred-sample writes one).
pub fn bench_main(a: &crate::util::Args) -> crate::util::Result<()> {
    use crate::json::J;
    let prep = a.req("prep")?;
    let r1p = a.req("r1")?;
    let r2p = a.req("r2")?;
    let mode = match a.opt("mode").as_deref() {
        None | Some("chains") => Mode::Chains,
        Some("anchors") => Mode::Anchors,
        Some(x) => return Err(crate::util::Error::new(format!("replay-bench: --mode is chains or anchors, not {}", x))),
    };
    let mmi_arg = a.opt("old-mmi");
    let threads = crate::util::threads(a)?;
    let first: u64 = a.num("first", 0)?;
    let mid_occ: u32 = a.num("mid-occ", 1000)?;
    let max_anchors: u64 = a.num("max-anchors", 0)?;
    let verdicts_path = a.opt("verdicts");
    let report = a.opt("report");
    a.finish()?;
    let pj = J::parse(&crate::util::read_all(&format!("{}/prep.json", prep))?)?;
    let oi_j = pj.req("old_index")?;
    let path = match mmi_arg {
        Some(p) => p,
        None => oi_j.req("path")?.as_str()?.to_string(),
    };
    let sha = oi_j.req("sha256")?.as_str()?.to_string();
    let zm = crate::zmap::ZMap::load(&format!("{}/Z.zmap", prep))?;
    crate::ensure!(zm.v2, "replay-bench: the zone map in {} was made by gl1seq prep 4.3-5.0 (GL1ZMAP1)", prep);
    let mut oi = OldIndex::open(&path, &sha)?;
    // the pairs: read 1's record, then read 2's, one after the other in one arena
    let mut f1 = crate::fastq::FqFile::open(&r1p, 1)?;
    let mut f2 = crate::fastq::FqFile::open(&r2p, 1)?;
    let (mut recs1, mut recs2) = (Vec::new(), Vec::new());
    let mut arena: Vec<u8> = Vec::new();
    let mut pend: Vec<Pending> = Vec::new();
    loop {
        let want = if first > 0 { (first - pend.len() as u64).min(100_000) as usize } else { 100_000 };
        if want == 0 {
            break;
        }
        let (b1, n1) = f1.take(want)?;
        let (b2, n2) = f2.take(want)?;
        crate::ensure!(n1 == n2, "replay-bench: the read files have different numbers of records");
        if n1 == 0 {
            break;
        }
        crate::fastq::parse_records(&b1, "r1", pend.len() as u64, &mut recs1)?;
        crate::fastq::parse_records(&b2, "r2", pend.len() as u64, &mut recs2)?;
        for (x, y) in recs1.iter().zip(recs2.iter()) {
            let base = arena.len();
            arena.extend_from_slice(&b1[x.start..x.end]);
            let mid = arena.len();
            arena.extend_from_slice(&b2[y.start..y.end]);
            let nm = kseq_name(&arena[base..mid]);
            pend.push(Pending {
                s1: (base + x.seq.0 - x.start, base + x.seq.1 - x.start),
                s2: (mid + y.seq.0 - y.start, mid + y.seq.1 - y.start),
                name: (base + nm.0, base + nm.1),
                pass2: true,
            });
        }
    }
    let mut st = Stats::default();
    let (verdict, _anchors) = replay_batch(&mut oi, &arena, &pend, mode, &zm, mid_occ, max_anchors, threads, &mut st)?;
    if let Some(p) = &verdicts_path {
        std::fs::write(p, &verdict)?;
    }
    let mut digest = crate::hash::Sha256::new();
    digest.update(&verdict);
    let j = J::obj()
        .set("format", "gl1seq-replay-bench/1")
        .set("compares", if mode == Mode::Chains { "regions" } else { "anchors" })
        .set("pairs", st.pairs)
        .set("reused", st.agree)
        .set("differ_regions", st.regions)
        .set("inner_anchor", st.inner)
        .set("inner_in_original_run", st.inner_first)
        .set("differ_first_pass", st.differ_pass1)
        .set("differ_second_pass", st.differ_pass2)
        .set("differ_rep_len", st.rep_len)
        .set("differ_seeds", st.seeds)
        .set("removed_not_alone", st.not_alone)
        .set("list_unavailable", st.unavailable)
        .set("over_max_anchors", st.heavy)
        .set("dp_anchors_reused", st.dp_reused)
        .set("dp_anchors_computed", st.dp_computed)
        .set("verdicts_sha256", digest.hex())
        .set("threads", threads as u64)
        .set("index_seconds", st.index_seconds)
        .set("replay_seconds", st.replay_seconds)
        .set("replay_cpu_seconds", st.replay_cpu_seconds)
        .set("by_anchors", J::from((0..4).map(|b| J::obj().set("anchors_from", if b == 0 { 0 } else { ANCHOR_EDGES[b - 1] })
            .set("anchors_to", if b < 3 { J::from(ANCHOR_EDGES[b]) } else { J::Null })
            .set("pairs", st.by_anchors[b][0]).set("reused", st.by_anchors[b][1])
            .set("replay_wall_seconds", st.by_anchors[b][2] as f64 / 1e9).clone()).collect::<Vec<J>>()))
        .clone();
    let s = j.to_string();
    if let Some(p) = &report {
        std::fs::write(p, format!("{}\n", s))?;
    }
    println!("{}", s);
    Ok(())
}
