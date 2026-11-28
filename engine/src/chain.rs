//! minimap2 2.28's chaining for `-x sr`, ported function by function (align/minimap2-sr/8, DESIGN
//! §2.10): `mg_lchain_dp`, `mg_chain_backtrack`, `mg_chain_bk_end` and `compact_a` (lchain.c),
//! `comput_sc` with `mg_log2` (mmpriv.h), ksort.h's `radix_sort_128x` (insertion sort up to 64
//! elements, in-place most-significant-byte radix sort above: not stable, so the order it leaves
//! equal keys in is part of what is ported), the re-chaining test of `mm_map_frag` (map.c), and
//! what follows up to the end of `chain_post` for a pair: `mm_gen_regs` with its hashes,
//! `mm_set_parent`, `mm_select_sub_multi` and `mm_sync_regs` (hit.c, pe.c). Anchors are `(x, y)` as
//! `collect_seed_hits_heap` writes them. minimap2 is built without `-march` (x86-64: SSE, no FMA), so
//! its float expressions round as these do, operation by operation. `gl1seq replay-dump` prints the
//! chains and the regions for comparison with minimap2's own (engine/tests/replay_check.py).

/// mm_mapopt_init and the sr preset (options.c)
pub const MAX_GAP: i32 = 100;
pub const MAX_FRAG_LEN: i32 = 800;
pub const BW: i32 = 100;
pub const MAX_CHAIN_SKIP: i32 = 25;
pub const MAX_CHAIN_ITER: i32 = 5000;
pub const MIN_CNT: i32 = 2;
pub const MIN_CHAIN_SCORE: i32 = 25;
pub const CHAIN_GAP_SCALE: f32 = 0.8;
pub const CHAIN_SKIP_SCALE: f32 = 0.0;
/// mmpriv.h
const SEG_MASK: u64 = 0xff << 48;
/// ksort.h
const RS_MIN_SIZE: usize = 64;
const RS_MAX_BITS: u32 = 8;

/// mmpriv.h `mg_log2` (valid for x >= 2, as comput_sc calls it).
#[inline(always)]
fn mg_log2(x: f32) -> f32 {
    let mut zi = x.to_bits();
    let mut log_2 = ((zi >> 23) & 255).wrapping_sub(128) as f32;
    zi &= !(255u32 << 23);
    zi = zi.wrapping_add(127u32 << 23);
    let zf = f32::from_bits(zi);
    log_2 += (-0.34484843f32 * zf + 2.02466578f32) * zf - 0.67487759f32;
    log_2
}

/// lchain.c `comput_sc`: the score of chaining anchor j to anchor i (i after j), or i32::MIN.
#[inline(always)]
#[allow(clippy::too_many_arguments)]
fn comput_sc(ai: (u64, u64), aj: (u64, u64), max_dist_x: i32, max_dist_y: i32, bw: i32, pen_gap: f32, pen_skip: f32, is_cdna: bool, n_seg: i32) -> i32 {
    let dq = (ai.1 as i32).wrapping_sub(aj.1 as i32);
    let sidi = ((ai.1 & SEG_MASK) >> 48) as i32;
    let sidj = ((aj.1 & SEG_MASK) >> 48) as i32;
    if dq <= 0 || dq > max_dist_x {
        return i32::MIN;
    }
    let dr = ai.0.wrapping_sub(aj.0) as i32;
    if sidi == sidj && (dr == 0 || dq > max_dist_y) {
        return i32::MIN;
    }
    let dd = if dr > dq { dr - dq } else { dq - dr };
    if sidi == sidj && dd > bw {
        return i32::MIN;
    }
    if n_seg > 1 && !is_cdna && sidi == sidj && dr > max_dist_y {
        return i32::MIN;
    }
    let dg = if dr < dq { dr } else { dq };
    let q_span = ((aj.1 >> 32) & 0xff) as i32;
    let mut sc = if q_span < dg { q_span } else { dg };
    if dd != 0 || dg > q_span {
        let lin_pen = pen_gap * dd as f32 + pen_skip * dg as f32;
        let log_pen = if dd >= 1 { mg_log2((dd + 1) as f32) } else { 0.0f32 };
        if is_cdna || sidi != sidj {
            if sidi != sidj && dr == 0 {
                sc += 1; // possibly due to overlapping paired ends
            } else if dr > dq || sidi != sidj {
                sc -= (if lin_pen < log_pen { lin_pen } else { log_pen }) as i32;
            } else {
                sc -= (lin_pen + 0.5f32 * log_pen) as i32;
            }
        } else {
            sc -= (lin_pen + 0.5f32 * log_pen) as i32;
        }
    }
    sc
}

/// ksort.h `rs_insertsort_128x` (by .0).
fn rs_insertsort(v: &mut [(u64, u64)]) {
    for i in 1..v.len() {
        if v[i].0 < v[i - 1].0 {
            let tmp = v[i];
            let mut j = i;
            while j > 0 && tmp.0 < v[j - 1].0 {
                v[j] = v[j - 1];
                j -= 1;
            }
            v[j] = tmp;
        }
    }
}

/// ksort.h `rs_sort_128x`: in-place radix sort on byte `s` of .0, buckets above RS_MIN_SIZE again
/// on the next byte, smaller ones by insertion sort. A level at which every key has the same byte
/// moves nothing (each element is found in its own bucket) and hands the whole slice to the next
/// level, so levels above the highest byte at which the keys differ are skipped: the same
/// permutation, without the passes (when every key is equal, nothing moves at all).
fn rs_sort(v: &mut [(u64, u64)], n_bits: u32, mut s: u32) {
    let (mut and, mut or) = (!0u64, 0u64);
    for x in v.iter() {
        and &= x.0;
        or |= x.0;
    }
    let diff = and ^ or;
    if diff == 0 {
        return;
    }
    let top = (63 - diff.leading_zeros()) / n_bits * n_bits;
    if top < s {
        s = top;
    }
    let size = 1usize << n_bits;
    let m = (size - 1) as u64;
    let mut bb = [0usize; 1 << RS_MAX_BITS];
    let mut be = [0usize; 1 << RS_MAX_BITS];
    for x in v.iter() {
        be[((x.0 >> s) & m) as usize] += 1;
    }
    for k in 1..size {
        be[k] += be[k - 1];
        bb[k] = be[k - 1];
    }
    let mut k = 0usize;
    while k != size {
        if bb[k] != be[k] {
            let l0 = ((v[bb[k]].0 >> s) & m) as usize;
            if l0 != k {
                let mut tmp = v[bb[k]];
                let mut l = l0;
                loop {
                    let swap = tmp;
                    tmp = v[bb[l]];
                    v[bb[l]] = swap;
                    bb[l] += 1;
                    l = ((tmp.0 >> s) & m) as usize;
                    if l == k {
                        break;
                    }
                }
                v[bb[k]] = tmp;
                bb[k] += 1;
            } else {
                bb[k] += 1;
            }
        } else {
            k += 1;
        }
    }
    bb[0] = 0;
    for k in 1..size {
        bb[k] = be[k - 1];
    }
    if s != 0 {
        let s2 = if s > n_bits { s - n_bits } else { 0 };
        for k in 0..size {
            let n = be[k] - bb[k];
            if n > RS_MIN_SIZE {
                rs_sort(&mut v[bb[k]..be[k]], n_bits, s2);
            } else if n > 1 {
                rs_insertsort(&mut v[bb[k]..be[k]]);
            }
        }
    }
}

/// misc.c `radix_sort_128x` (KRADIX_SORT_INIT(128x, mm128_t, sort_key_128x, 8)).
pub fn radix_sort_128x(v: &mut [(u64, u64)]) {
    if v.len() <= RS_MIN_SIZE {
        rs_insertsort(v);
    } else {
        rs_sort(v, RS_MAX_BITS, 7 * RS_MAX_BITS);
    }
}

/// lchain.c `mg_chain_bk_end`.
fn chain_bk_end(max_drop: i32, z: &[(u64, u64)], f: &[i32], p: &[i64], t: &mut [i32], k: usize) -> i64 {
    let mut i = z[k].1 as i64;
    let mut end_i: i64;
    let mut max_i = i;
    let mut max_s: i32 = 0;
    if i < 0 || t[i as usize] != 0 {
        return i;
    }
    loop {
        t[i as usize] = 2;
        i = p[i as usize];
        end_i = i;
        let s = if i < 0 { z[k].0 as i32 } else { (z[k].0 as i32).wrapping_sub(f[i as usize]) };
        if s > max_s {
            max_s = s;
            max_i = i;
        } else if max_s - s > max_drop {
            break;
        }
        if !(i >= 0 && t[i as usize] == 0) {
            break;
        }
    }
    let mut i = z[k].1 as i64;
    while i >= 0 && i != end_i {
        t[i as usize] = 0;
        i = p[i as usize];
    }
    max_i
}

/// The chains of one pass: `u` as minimap2 keeps it (score << 32 | anchor count, in compact_a's
/// order) and the anchors of each chain in order, as indices into the pass's anchor array.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Chains {
    pub u: Vec<u64>,
    pub idx: Vec<u32>,
}

/// Clusters of at least this many anchors are kept in a [`DpCache`].
const CACHE_MIN: usize = 16;

/// The DP values of chaining clusters computed before, found by their anchors (DESIGN §2.10). A
/// cluster is a maximal run of anchors of one strand and sequence in which each lies within
/// max_dist_x of the one before; `mg_lchain_dp`'s window never leaves one (an anchor's window ends
/// at the anchor before it when that lies more than max_dist_x away, and `max_ii` is recomputed
/// then), so a cluster's scores and predecessors depend on its own anchors alone, wherever it lies
/// in the array. One cache serves one pair's runs and passes, whose distances are the same.
#[derive(Default)]
pub struct DpCache {
    /// a cluster's digest -> (array, start, length)
    map: std::collections::HashMap<u64, Vec<(u32, u32, u32)>>,
    /// each DP's anchors, scores and predecessors (indices into its own array)
    arrays: Vec<(Vec<(u64, u64)>, Vec<i32>, Vec<i64>)>,
    /// anchors whose values were copied, and computed
    pub reused: u64,
    pub computed: u64,
}

/// One cluster of `mg_lchain_dp`'s loop, on its own (indices local to the cluster).
#[inline(always)]
#[allow(clippy::too_many_arguments)]
fn dp_cluster(a: &[(u64, u64)], max_dist_x: i32, max_dist_y: i32, bw: i32, max_skip: i32, max_iter: i32, pen_gap: f32, pen_skip: f32, is_cdna: bool, n_seg: i32, f: &mut [i32], p: &mut [i64], t: &mut [i32]) {
    let n = a.len();
    assert!(f.len() == n && p.len() == n && t.len() == n);
    let mut st = 0usize;
    let mut max_ii: i64 = -1;
    let mdx = max_dist_x as i64 as u64;
    for i in 0..n {
        let ai = a[i];
        let ii = i as i32;
        let mut max_j: i64 = -1;
        let mut max_f: i32 = ((ai.1 >> 32) & 0xff) as i32;
        let mut n_skip: i32 = 0;
        while st < i && (ai.0 >> 32 != a[st].0 >> 32 || ai.0 > a[st].0.wrapping_add(mdx)) {
            st += 1;
        }
        if (i - st) as i64 > max_iter as i64 {
            st = i - max_iter as usize;
        }
        // the predecessors j = i - 1 down to st (slices of length i: no bounds checks in the loop)
        let mut end_j = st as i64 - 1;
        {
            let (ah, fh, ph, th) = (&a[..i], &f[..i], &p[..i], &mut t[..i]);
            let mut ju = i;
            while ju > st {
                ju -= 1;
                let sc = comput_sc(ai, ah[ju], max_dist_x, max_dist_y, bw, pen_gap, pen_skip, is_cdna, n_seg);
                if sc != i32::MIN {
                    let sc = sc.wrapping_add(fh[ju]);
                    if sc > max_f {
                        max_f = sc;
                        max_j = ju as i64;
                        if n_skip > 0 {
                            n_skip -= 1;
                        }
                    } else if th[ju] == ii {
                        n_skip += 1;
                        if n_skip > max_skip {
                            end_j = ju as i64;
                            break;
                        }
                    }
                    let pj = ph[ju];
                    if pj >= 0 {
                        th[pj as usize] = ii;
                    }
                }
            }
        }
        if max_ii < 0 || ai.0.wrapping_sub(a[max_ii as usize].0) > mdx {
            let mut max = i32::MIN;
            max_ii = -1;
            for jj in (st..i).rev() {
                if max < f[jj] {
                    max = f[jj];
                    max_ii = jj as i64;
                }
            }
        }
        if max_ii >= 0 && max_ii < end_j {
            let tmp = comput_sc(ai, a[max_ii as usize], max_dist_x, max_dist_y, bw, pen_gap, pen_skip, is_cdna, n_seg);
            if tmp != i32::MIN && max_f < tmp.wrapping_add(f[max_ii as usize]) {
                max_f = tmp.wrapping_add(f[max_ii as usize]);
                max_j = max_ii;
            }
        }
        f[i] = max_f;
        p[i] = max_j;
        if max_ii < 0 || (ai.0.wrapping_sub(a[max_ii as usize].0) <= mdx && f[max_ii as usize] < f[i]) {
            max_ii = i as i64;
        }
    }
}

/// Clusters of at least this many anchors take [`dp_cluster_avx2`] when the engine is built for
/// AVX2 (and the DP is not cDNA's).
const SIMD_MIN: usize = 24;

/// The constants of [`comput_sc_x8`].
#[cfg(target_arch = "x86_64")]
#[cfg_attr(not(target_feature = "avx2"), allow(dead_code))]
#[derive(Clone, Copy)]
struct K8 {
    max_dist_x: i32,
    max_dist_y: i32,
    bw: i32,
    pen_gap: f32,
    pen_skip: f32,
    seg_check: bool,
}

#[cfg(target_arch = "x86_64")]
#[cfg_attr(not(target_feature = "avx2"), allow(dead_code))]
impl K8 {
    fn new(max_dist_x: i32, max_dist_y: i32, bw: i32, pen_gap: f32, pen_skip: f32, n_seg: i32) -> K8 {
        K8 { max_dist_x, max_dist_y, bw, pen_gap, pen_skip, seg_check: n_seg > 1 }
    }
}

/// `comput_sc` (not cDNA) of anchor i against eight anchors j, given as x and y low words,
/// segments and spans: each lane's score, and a bit per lane that scores (bit k: lane k is not
/// `INT32_MIN`). The integer tests are comput_sc's; the penalty's single-precision operations are
/// its own in its order (mg_log2's exponent and polynomial, then `pen_gap * dd + pen_skip * dg`,
/// then `lin + 0.5 * log` or the smaller of the two), each rounded as the scalar SSE operation
/// rounds it, and `cvttps` truncates toward zero as `as i32` does for these values (test
/// `simd_sc_equals_comput_sc`).
#[cfg(target_arch = "x86_64")]
#[cfg_attr(not(target_feature = "avx2"), allow(dead_code))]
#[target_feature(enable = "avx2")]
#[allow(clippy::too_many_arguments)]
#[inline]
unsafe fn comput_sc_x8(k8: &K8, v_xi: std::arch::x86_64::__m256i, v_yi: std::arch::x86_64::__m256i, v_si: std::arch::x86_64::__m256i,
                       x: std::arch::x86_64::__m256i, y: std::arch::x86_64::__m256i, s: std::arch::x86_64::__m256i,
                       q: std::arch::x86_64::__m256i) -> (std::arch::x86_64::__m256i, u32) {
    use std::arch::x86_64::*;
    let one = _mm256_set1_epi32(1);
    let zero = _mm256_setzero_si256();
    let dq = _mm256_sub_epi32(v_yi, y);
    let dr = _mm256_sub_epi32(v_xi, x);
    let same = _mm256_cmpeq_epi32(s, v_si);
    // comput_sc's INT32_MIN cases
    let mut bad = _mm256_or_si256(_mm256_cmpgt_epi32(one, dq), _mm256_cmpgt_epi32(dq, _mm256_set1_epi32(k8.max_dist_x)));
    let v_mdy = _mm256_set1_epi32(k8.max_dist_y);
    bad = _mm256_or_si256(bad, _mm256_and_si256(same, _mm256_or_si256(_mm256_cmpeq_epi32(dr, zero), _mm256_cmpgt_epi32(dq, v_mdy))));
    let dd = _mm256_abs_epi32(_mm256_sub_epi32(dr, dq));
    bad = _mm256_or_si256(bad, _mm256_and_si256(same, _mm256_cmpgt_epi32(dd, _mm256_set1_epi32(k8.bw))));
    if k8.seg_check {
        bad = _mm256_or_si256(bad, _mm256_and_si256(same, _mm256_cmpgt_epi32(dr, v_mdy)));
    }
    let good = !(_mm256_movemask_ps(_mm256_castsi256_ps(bad)) as u32) & 0xff;
    if good == 0 {
        return (zero, 0);
    }
    let dg = _mm256_min_epi32(dr, dq);
    let sc0 = _mm256_min_epi32(q, dg);
    let pen = _mm256_or_si256(_mm256_xor_si256(_mm256_cmpeq_epi32(dd, zero), _mm256_set1_epi32(-1)), _mm256_cmpgt_epi32(dg, q));
    // mg_log2(dd + 1) (used where dd >= 1)
    let zi = _mm256_castps_si256(_mm256_cvtepi32_ps(_mm256_add_epi32(dd, one)));
    let lb = _mm256_cvtepi32_ps(_mm256_sub_epi32(_mm256_and_si256(_mm256_srli_epi32(zi, 23), _mm256_set1_epi32(255)), _mm256_set1_epi32(128)));
    let zf = _mm256_castsi256_ps(_mm256_add_epi32(_mm256_and_si256(zi, _mm256_set1_epi32(!(255i32 << 23))), _mm256_set1_epi32(127 << 23)));
    let poly = _mm256_sub_ps(_mm256_mul_ps(_mm256_add_ps(_mm256_mul_ps(_mm256_set1_ps(-0.34484843f32), zf), _mm256_set1_ps(2.02466578f32)), zf),
                             _mm256_set1_ps(0.67487759f32));
    let lg = _mm256_add_ps(lb, poly);
    let log_pen = _mm256_blendv_ps(_mm256_setzero_ps(), lg, _mm256_castsi256_ps(_mm256_cmpgt_epi32(dd, zero)));
    let lin = _mm256_add_ps(_mm256_mul_ps(_mm256_set1_ps(k8.pen_gap), _mm256_cvtepi32_ps(dd)), _mm256_mul_ps(_mm256_set1_ps(k8.pen_skip), _mm256_cvtepi32_ps(dg)));
    let a_same = _mm256_cvttps_epi32(_mm256_add_ps(lin, _mm256_mul_ps(_mm256_set1_ps(0.5f32), log_pen)));
    let a_diff = _mm256_cvttps_epi32(_mm256_min_ps(lin, log_pen));
    let sc_diff = _mm256_blendv_epi8(_mm256_sub_epi32(sc0, a_diff), _mm256_add_epi32(sc0, one), _mm256_cmpeq_epi32(dr, zero));
    let sc_pen = _mm256_blendv_epi8(sc_diff, _mm256_sub_epi32(sc0, a_same), same);
    (_mm256_blendv_epi8(sc0, sc_pen, pen), good)
}

/// `dp_cluster` with the predecessor scan eight predecessors at a time (5.10, AVX2): for a block of
/// eight `j` below `i`, `comput_sc` in eight 32-bit lanes (the same integer tests, and the same
/// single-precision operations in the same order as the scalar code, so the same values: no fused
/// multiply-add, and `cvttps` truncates toward zero as `as i32` does for these values), then the
/// lanes that score go through the scan's bookkeeping one by one from the highest `j` down, as the
/// scalar loop takes them (the best score, the skip count and its break, the marks `t`). The last
/// fewer than eight predecessors, the window's start and `max_ii` are the scalar code's. Not for
/// cDNA (`is_cdna` false: the `-x sr` DP). `xl`, `yl`, `sg`, `qs` hold each anchor's x and y low
/// words, segment and query span. The same `f`, `p` and `t` as `dp_cluster` (test
/// `simd_dp_equals_scalar_dp`).
#[cfg(target_arch = "x86_64")]
#[cfg_attr(not(target_feature = "avx2"), allow(dead_code))]
#[target_feature(enable = "avx2")]
#[allow(clippy::too_many_arguments)]
unsafe fn dp_cluster_avx2(a: &[(u64, u64)], xl: &[i32], yl: &[i32], sg: &[i32], qs: &[i32], max_dist_x: i32, max_dist_y: i32, bw: i32, max_skip: i32, max_iter: i32, pen_gap: f32, pen_skip: f32, n_seg: i32, f: &mut [i32], p: &mut [i64], t: &mut [i32]) {
    use std::arch::x86_64::*;
    let n = a.len();
    assert!(f.len() == n && p.len() == n && t.len() == n && xl.len() == n && yl.len() == n && sg.len() == n && qs.len() == n);
    let mdx = max_dist_x as i64 as u64;
    let k8 = K8::new(max_dist_x, max_dist_y, bw, pen_gap, pen_skip, n_seg);
    let mut scs = [0i32; 8];
    let mut st = 0usize;
    let mut max_ii: i64 = -1;
    for i in 0..n {
        let ai = a[i];
        let ii = i as i32;
        let mut max_j: i64 = -1;
        let mut max_f: i32 = ((ai.1 >> 32) & 0xff) as i32;
        let mut n_skip: i32 = 0;
        while st < i && (ai.0 >> 32 != a[st].0 >> 32 || ai.0 > a[st].0.wrapping_add(mdx)) {
            st += 1;
        }
        if (i - st) as i64 > max_iter as i64 {
            st = i - max_iter as usize;
        }
        let mut end_j = st as i64 - 1;
        let v_xi = _mm256_set1_epi32(xl[i]);
        let v_yi = _mm256_set1_epi32(yl[i]);
        let v_si = _mm256_set1_epi32(sg[i]);
        let mut ju = i; // the next predecessor is ju - 1
        let mut broke = false;
        'blocks: while ju >= st + 8 {
            let jb = ju - 8;
            let x = _mm256_loadu_si256(xl.as_ptr().add(jb) as *const __m256i);
            let y = _mm256_loadu_si256(yl.as_ptr().add(jb) as *const __m256i);
            let s = _mm256_loadu_si256(sg.as_ptr().add(jb) as *const __m256i);
            let q = _mm256_loadu_si256(qs.as_ptr().add(jb) as *const __m256i);
            let (sc, good) = comput_sc_x8(&k8, v_xi, v_yi, v_si, x, y, s, q);
            if good == 0 {
                ju = jb;
                continue;
            }
            let fv = _mm256_loadu_si256(f.as_ptr().add(jb) as *const __m256i);
            _mm256_storeu_si256(scs.as_mut_ptr() as *mut __m256i, _mm256_add_epi32(sc, fv));
            // the scan's bookkeeping, from the highest j down
            let mut m = good;
            while m != 0 {
                let k = 31 - m.leading_zeros() as usize;
                m &= !(1u32 << k);
                let j = jb + k;
                let s = scs[k];
                if s > max_f {
                    max_f = s;
                    max_j = j as i64;
                    if n_skip > 0 {
                        n_skip -= 1;
                    }
                } else if t[j] == ii {
                    n_skip += 1;
                    if n_skip > max_skip {
                        end_j = j as i64;
                        broke = true;
                        break 'blocks;
                    }
                }
                let pj = p[j];
                if pj >= 0 {
                    t[pj as usize] = ii;
                }
            }
            ju = jb;
        }
        if !broke {
            while ju > st {
                ju -= 1;
                let sc = comput_sc(ai, a[ju], max_dist_x, max_dist_y, bw, pen_gap, pen_skip, false, n_seg);
                if sc != i32::MIN {
                    let sc = sc.wrapping_add(f[ju]);
                    if sc > max_f {
                        max_f = sc;
                        max_j = ju as i64;
                        if n_skip > 0 {
                            n_skip -= 1;
                        }
                    } else if t[ju] == ii {
                        n_skip += 1;
                        if n_skip > max_skip {
                            end_j = ju as i64;
                            break;
                        }
                    }
                    let pj = p[ju];
                    if pj >= 0 {
                        t[pj as usize] = ii;
                    }
                }
            }
        }
        if max_ii < 0 || ai.0.wrapping_sub(a[max_ii as usize].0) > mdx {
            let mut max = i32::MIN;
            max_ii = -1;
            for jj in (st..i).rev() {
                if max < f[jj] {
                    max = f[jj];
                    max_ii = jj as i64;
                }
            }
        }
        if max_ii >= 0 && max_ii < end_j {
            let tmp = comput_sc(ai, a[max_ii as usize], max_dist_x, max_dist_y, bw, pen_gap, pen_skip, false, n_seg);
            if tmp != i32::MIN && max_f < tmp.wrapping_add(f[max_ii as usize]) {
                max_f = tmp.wrapping_add(f[max_ii as usize]);
                max_j = max_ii;
            }
        }
        f[i] = max_f;
        p[i] = max_j;
        if max_ii < 0 || (ai.0.wrapping_sub(a[max_ii as usize].0) <= mdx && f[max_ii as usize] < f[i]) {
            max_ii = i as i64;
        }
    }
}

/// One cluster's DP: [`dp_cluster_avx2`] for a large cluster when the engine is built for AVX2,
/// else [`dp_cluster`] (the same values).
#[inline]
#[allow(clippy::too_many_arguments)]
fn dp_cluster_any(a: &[(u64, u64)], lanes: Option<(&[i32], &[i32], &[i32], &[i32])>, max_dist_x: i32, max_dist_y: i32, bw: i32, max_skip: i32, max_iter: i32, pen_gap: f32, pen_skip: f32, is_cdna: bool, n_seg: i32, f: &mut [i32], p: &mut [i64], t: &mut [i32]) {
    #[cfg(all(target_arch = "x86_64", target_feature = "avx2"))]
    {
        if let Some((xl, yl, sg, qs)) = lanes {
            if !is_cdna && a.len() >= SIMD_MIN {
                // SAFETY: the engine is built for AVX2 (cfg above)
                unsafe { dp_cluster_avx2(a, xl, yl, sg, qs, max_dist_x, max_dist_y, bw, max_skip, max_iter, pen_gap, pen_skip, n_seg, f, p, t) };
                return;
            }
        }
    }
    let _ = lanes;
    dp_cluster(a, max_dist_x, max_dist_y, bw, max_skip, max_iter, pen_gap, pen_skip, is_cdna, n_seg, f, p, t);
}

/// The lanes [`dp_cluster_avx2`] reads, for a whole anchor array: x and y low words, segment, span.
fn dp_lanes(a: &[(u64, u64)]) -> (Vec<i32>, Vec<i32>, Vec<i32>, Vec<i32>) {
    let mut xl = Vec::with_capacity(a.len());
    let mut yl = Vec::with_capacity(a.len());
    let mut sg = Vec::with_capacity(a.len());
    let mut qs = Vec::with_capacity(a.len());
    for t in a {
        xl.push(t.0 as i32);
        yl.push(t.1 as i32);
        sg.push(((t.1 & SEG_MASK) >> 48) as i32);
        qs.push(((t.1 >> 32) & 0xff) as i32);
    }
    (xl, yl, sg, qs)
}

fn digest_xy(a: &[(u64, u64)]) -> u64 {
    let mut h: u64 = 0xcbf2_9ce4_8422_2325 ^ a.len() as u64;
    for t in a {
        h = (h ^ t.0).wrapping_mul(0x0000_0100_0000_01b3);
        h = (h ^ t.1).wrapping_mul(0x0000_0100_0000_01b3);
    }
    h
}

/// lchain.c `mg_lchain_dp` with `mg_chain_backtrack` and `compact_a`. The DP runs cluster by
/// cluster (the same values as minimap2's single loop, [`DpCache`]); with a cache, a cluster
/// computed before is copied.
#[allow(clippy::too_many_arguments)]
pub fn lchain_dp(mut max_dist_x: i32, mut max_dist_y: i32, bw: i32, max_skip: i32, max_iter: i32, min_cnt: i32, min_sc: i32, pen_gap: f32, pen_skip: f32, is_cdna: bool, n_seg: i32, a: &[(u64, u64)], mut cache: Option<&mut DpCache>) -> Chains {
    let n = a.len();
    if n == 0 {
        return Chains::default();
    }
    if max_dist_x < bw {
        max_dist_x = bw;
    }
    if max_dist_y < bw && !is_cdna {
        max_dist_y = bw;
    }
    let max_drop = if is_cdna { i32::MAX } else { bw };
    let mut p = vec![0i64; n];
    let mut f = vec![0i32; n];
    let mut t = vec![0i32; n];
    let mdx = max_dist_x as i64 as u64;
    let mut fresh: Vec<(u64, u32, u32)> = Vec::new();
    // the lanes of the AVX2 DP, when a cluster may be large enough for it
    let lanes = if cfg!(all(target_arch = "x86_64", target_feature = "avx2")) && !is_cdna && n >= SIMD_MIN { Some(dp_lanes(a)) } else { None };
    let mut g = 0usize;
    while g < n {
        let mut e = g + 1;
        while e < n && a[e].0 >> 32 == a[e - 1].0 >> 32 && a[e].0 <= a[e - 1].0.wrapping_add(mdx) {
            e += 1;
        }
        let cl = &a[g..e];
        let mut hit = false;
        let key = match cache.as_deref() {
            Some(_) if e - g >= CACHE_MIN => Some(digest_xy(cl)),
            _ => None,
        };
        if let (Some(c), Some(d)) = (cache.as_deref_mut(), key) {
            if let Some(v) = c.map.get(&d) {
                for &(ai, st, len) in v {
                    let (st, len) = (st as usize, len as usize);
                    let (xy, fs, ps) = &c.arrays[ai as usize];
                    if len == e - g && xy[st..st + len] == *cl {
                        f[g..e].copy_from_slice(&fs[st..st + len]);
                        for (q, &pg) in p[g..e].iter_mut().zip(ps[st..st + len].iter()) {
                            *q = if pg < 0 { -1 } else { pg - st as i64 + g as i64 };
                        }
                        hit = true;
                        break;
                    }
                }
            }
            if hit {
                c.reused += (e - g) as u64;
            } else {
                c.computed += (e - g) as u64;
                fresh.push((d, g as u32, (e - g) as u32));
            }
        }
        if !hit {
            let ln = lanes.as_ref().map(|(xl, yl, sg, qs)| (&xl[g..e], &yl[g..e], &sg[g..e], &qs[g..e]));
            dp_cluster_any(cl, ln, max_dist_x, max_dist_y, bw, max_skip, max_iter, pen_gap, pen_skip, is_cdna, n_seg, &mut f[g..e], &mut p[g..e], &mut t[g..e]);
            for q in p[g..e].iter_mut() {
                if *q >= 0 {
                    *q += g as i64;
                }
            }
        }
        g = e;
    }
    if let Some(c) = cache.as_deref_mut() {
        if !fresh.is_empty() {
            let ai = c.arrays.len() as u32;
            c.arrays.push((a.to_vec(), f.clone(), p.clone()));
            for (d, st, len) in fresh {
                c.map.entry(d).or_default().push((ai, st, len));
            }
        }
    }
    // mg_chain_backtrack (its first pass only counts; the second, after the same reset, writes)
    let mut z: Vec<(u64, u64)> = Vec::new();
    for i in 0..n {
        if f[i] >= min_sc {
            z.push((f[i] as i64 as u64, i as u64));
        }
    }
    if z.is_empty() {
        return Chains::default();
    }
    radix_sort_128x(&mut z);
    for x in t.iter_mut() {
        *x = 0;
    }
    let mut u: Vec<u64> = Vec::new();
    let mut v: Vec<u32> = Vec::new();
    for k in (0..z.len()).rev() {
        let zk = z[k].1 as usize;
        if t[zk] == 0 {
            let n_v0 = v.len();
            let end_i = chain_bk_end(max_drop, &z, &f, &p, &mut t, k);
            let mut i = zk as i64;
            while i != end_i {
                v.push(i as u32);
                t[i as usize] = 1;
                i = p[i as usize];
            }
            let sc = if i < 0 { z[k].0 as i32 } else { (z[k].0 as i32).wrapping_sub(f[i as usize]) };
            if sc >= min_sc && v.len() > n_v0 && (v.len() - n_v0) as i64 >= min_cnt as i64 {
                u.push((sc as i64 as u64) << 32 | (v.len() - n_v0) as u64);
            } else {
                v.truncate(n_v0);
            }
        }
    }
    if u.is_empty() {
        return Chains::default();
    }
    // compact_a: each chain's anchors in order, the chains sorted by their first anchor's x
    let mut b: Vec<u32> = Vec::with_capacity(v.len());
    let mut k = 0usize;
    for &ui in &u {
        let ni = ui as u32 as usize;
        for j in 0..ni {
            b.push(v[k + (ni - j - 1)]);
        }
        k += ni;
    }
    let mut w: Vec<(u64, u64)> = Vec::with_capacity(u.len());
    let mut k = 0usize;
    for (i, &ui) in u.iter().enumerate() {
        w.push((a[b[k] as usize].0, (k as u64) << 32 | i as u64));
        k += ui as u32 as usize;
    }
    radix_sort_128x(&mut w);
    let mut u2 = Vec::with_capacity(u.len());
    let mut idx = Vec::with_capacity(b.len());
    for x in &w {
        let j = x.1 as u32 as usize;
        let nn = u[j] as u32 as usize;
        u2.push(u[j]);
        let s = (x.1 >> 32) as usize;
        idx.extend_from_slice(&b[s..s + nn]);
    }
    Chains { u: u2, idx }
}

/// mm_map_frag's call for `-x sr`: max_chain_gap_ref = max_frag_len - qlen_sum (at least max_gap),
/// max_chain_gap_qry = max(qlen_sum, max_gap), the gap penalty chain_gap_scale * 0.01 * k.
pub fn chain_sr(a: &[(u64, u64)], qlen_sum: i32, k: usize, n_segs: i32, cache: Option<&mut DpCache>) -> Chains {
    let gap_qry = if qlen_sum > MAX_GAP { qlen_sum } else { MAX_GAP };
    let gap_ref = gap_ref_sr(qlen_sum);
    let pen_gap = (CHAIN_GAP_SCALE as f64 * 0.01 * k as f64) as f32;
    let pen_skip = (CHAIN_SKIP_SCALE as f64 * 0.01 * k as f64) as f32;
    lchain_dp(gap_ref, gap_qry, BW, MAX_CHAIN_SKIP, MAX_CHAIN_ITER, MIN_CNT, MIN_CHAIN_SCORE, pen_gap, pen_skip, false, n_segs, a, cache)
}

/// mm_map_frag's max_chain_gap_ref for `-x sr`.
pub fn gap_ref_sr(qlen_sum: i32) -> i32 {
    let g = MAX_FRAG_LEN - qlen_sum;
    if g < MAX_GAP {
        MAX_GAP
    } else {
        g
    }
}

/// options.c (sr preset) and mm_mapopt_init: what chain_post reads.
const SEED: u32 = 11;
const MASK_LEVEL: f32 = 0.5;
const MASK_LEN: i32 = i32::MAX;
const PRI_RATIO: f32 = 0.5;
const BEST_N: i32 = 20;
/// mmpriv.h
const PARENT_UNSET: i32 = -1;
const PARENT_TMP_PRI: i32 = -2;

/// khash.h `__ac_X31_hash_string` (`char` is signed on x86-64).
pub fn x31_hash(s: &[u8]) -> u32 {
    let mut it = s.iter().take_while(|&&c| c != 0);
    let mut h = match it.next() {
        Some(&c) => c as i8 as i32 as u32,
        None => return 0,
    };
    for &c in it {
        h = (h << 5).wrapping_sub(h).wrapping_add(c as i8 as i32 as u32);
    }
    h
}

/// khash.h `__ac_Wang_hash`.
pub fn wang_hash(mut key: u32) -> u32 {
    key = key.wrapping_add(!(key << 15));
    key ^= key >> 10;
    key = key.wrapping_add(key << 3);
    key ^= key >> 6;
    key = key.wrapping_add(!(key << 11));
    key ^= key >> 16;
    key
}

/// mm_map_frag's hash of a fragment, from read 1's name as minimap2 reads it (up to the first
/// white space, a /1 kept), the pair's length and opt->seed (11).
pub fn frag_hash(qname: &[u8], qlen_sum: i32) -> u32 {
    let mut h = x31_hash(qname);
    h ^= wang_hash(qlen_sum as u32).wrapping_add(wang_hash(SEED));
    wang_hash(h)
}

/// hit.c `hash64`.
fn hash64(mut key: u64) -> u64 {
    key = (!key).wrapping_add(key << 21);
    key ^= key >> 24;
    key = key.wrapping_add(key << 3).wrapping_add(key << 8);
    key ^= key >> 14;
    key = key.wrapping_add(key << 2).wrapping_add(key << 4);
    key ^= key >> 28;
    key = key.wrapping_add(key << 31);
    key
}

/// A region (mm_reg1_t) as chain_post leaves it, before alignment: `as_` and `cnt` place its
/// anchors in the chained anchors (compact_a's order, `Chains::idx`).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Reg {
    pub id: i32,
    pub parent: i32,
    pub score: i32,
    pub hash: u32,
    pub cnt: i32,
    pub as_: i32,
    pub rev: bool,
    pub rid: i32,
    pub rs: i32,
    pub re: i32,
    pub qs: i32,
    pub qe: i32,
    pub subsc: i32,
    pub n_sub: i32,
}

/// hit.c `mm_reg_set_coor` (query strand off; mlen and blen are not read before alignment).
fn set_coor(r: &mut Reg, qlen: i32, ca: &[(u64, u64)]) {
    let k = r.as_ as usize;
    let last = k + r.cnt as usize - 1;
    let q_span = ((ca[k].1 >> 32) & 0xff) as i32;
    r.rev = ca[k].0 >> 63 != 0;
    r.rid = (ca[k].0 << 1 >> 33) as i32;
    let x0 = ca[k].0 as u32 as i32;
    r.rs = if x0 + 1 > q_span { x0 + 1 - q_span } else { 0 };
    r.re = ca[last].0 as u32 as i32 + 1;
    if !r.rev {
        r.qs = ca[k].1 as u32 as i32 + 1 - q_span;
        r.qe = ca[last].1 as u32 as i32 + 1;
    } else {
        r.qs = qlen - (ca[last].1 as u32 as i32 + 1);
        r.qe = qlen - (ca[k].1 as u32 as i32 + 1 - q_span);
    }
}

/// hit.c `mm_gen_regs`: one region per chain, by score (ties by a hash of the chain's first anchor
/// and the fragment).
pub fn gen_regs(hash: u32, qlen: i32, u: &[u64], ca: &[(u64, u64)]) -> Vec<Reg> {
    let mut z: Vec<(u64, u64)> = Vec::with_capacity(u.len());
    let mut k = 0usize;
    for &ui in u {
        let h = hash64(hash64(ca[k].0).wrapping_add(hash64(ca[k].1)) ^ hash as u64) as u32;
        z.push((ui ^ h as u64, (k as u64) << 32 | ui as u32 as u64));
        k += ui as u32 as usize;
    }
    radix_sort_128x(&mut z);
    z.reverse();
    z.iter()
        .enumerate()
        .map(|(i, zi)| {
            let mut r = Reg { id: i as i32, parent: PARENT_UNSET, score: (zi.0 >> 32) as i32, hash: zi.0 as u32, cnt: zi.1 as u32 as i32, as_: (zi.1 >> 32) as i32, ..Reg::default() };
            set_coor(&mut r, qlen, ca);
            r
        })
        .collect()
}

/// hit.c `mm_set_parent` before alignment (no region has alignment data, none is ALT; mask_level
/// 0.5, mask_len INT_MAX, no hard mask level).
pub fn set_parent(r: &mut [Reg]) {
    let n = r.len();
    if n == 0 {
        return;
    }
    for (i, x) in r.iter_mut().enumerate() {
        x.id = i as i32;
    }
    let mut w: Vec<usize> = Vec::with_capacity(n);
    let mut cov: Vec<u64> = Vec::with_capacity(n);
    w.push(0);
    r[0].parent = 0;
    for i in 1..n {
        let (si, ei) = (r[i].qs, r[i].qe);
        let mut uncov_len = 0i32;
        cov.clear();
        for &wj in &w {
            let (mut sj, mut ej) = (r[wj].qs, r[wj].qe);
            if ej <= si || sj >= ei {
                continue;
            }
            if sj < si {
                sj = si;
            }
            if ej > ei {
                ej = ei;
            }
            cov.push((sj as u32 as u64) << 32 | ej as u32 as u64);
        }
        let mut sec: Option<usize> = None;
        if !cov.is_empty() {
            cov.sort_unstable(); // radix_sort_64: equal keys are equal values
            let mut x = si;
            for &c in &cov {
                if ((c >> 32) as i32) > x {
                    uncov_len += (c >> 32) as i32 - x;
                }
                if (c as u32 as i32) > x {
                    x = c as u32 as i32;
                }
            }
            if ei > x {
                uncov_len += ei - x;
            }
            for &wj in &w {
                let (sj, ej) = (r[wj].qs, r[wj].qe);
                if ej <= si || sj >= ei {
                    continue;
                }
                let min = if ej - sj < ei - si { ej - sj } else { ei - si };
                let max = if ej - sj > ei - si { ej - sj } else { ei - si };
                let ol = if si < sj {
                    if ei < sj {
                        0
                    } else if ei < ej {
                        ei - sj
                    } else {
                        ej - sj
                    }
                } else if ej < si {
                    0
                } else if ej < ei {
                    ej - si
                } else {
                    ei - si
                };
                if (ol as f32) / (min as f32) - (uncov_len as f32) / (max as f32) > MASK_LEVEL && uncov_len <= MASK_LEN {
                    sec = Some(wj);
                    break;
                }
            }
        }
        match sec {
            Some(wj) => {
                let sci = r[i].score;
                r[i].parent = r[wj].parent;
                if r[wj].subsc < sci {
                    r[wj].subsc = sci;
                }
                if r[i].cnt >= r[wj].cnt {
                    r[wj].n_sub += 1;
                }
            }
            None => {
                w.push(i);
                r[i].parent = i as i32;
                r[i].n_sub = 0;
            }
        }
    }
}

/// hit.c `mm_sync_regs` (without mm_set_sam_pri, which nothing before alignment reads).
fn sync_regs(r: &mut [Reg]) {
    if r.is_empty() {
        return;
    }
    let max_id = r.iter().map(|x| x.id).max().unwrap_or(-1);
    let mut tmp = vec![-1i32; (max_id + 1).max(0) as usize];
    for (i, x) in r.iter().enumerate() {
        if x.id >= 0 {
            tmp[x.id as usize] = i as i32;
        }
    }
    for i in 0..r.len() {
        let x = &mut r[i];
        x.id = i as i32;
        if x.parent == PARENT_TMP_PRI {
            x.parent = i as i32;
        } else if x.parent >= 0 && (x.parent as usize) < tmp.len() && tmp[x.parent as usize] >= 0 {
            x.parent = tmp[x.parent as usize];
        } else {
            x.parent = PARENT_UNSET;
        }
    }
}

/// pe.c `mm_select_sub_multi` (pri_ratio 0.5, pri1 0.2, pri2 0.7, best_n 20, two segments). It
/// compacts the regions in place and reads each one's parent where the compaction has left it, as
/// minimap2 does.
pub fn select_sub_multi(r: &mut Vec<Reg>, qlens: [i32; 2], max_gap_ref: i32, min_diff: i32) {
    let n = r.len();
    if !(PRI_RATIO > 0.0 && n > 0) {
        return;
    }
    let (pri1, pri2) = (0.2f32, 0.7f32);
    let max_dist = qlens[0] + qlens[1] + max_gap_ref;
    let (mut k, mut n_2nd) = (0usize, 0i32);
    for i in 0..n {
        let q = r[i];
        let mut keep = false;
        if q.parent == i as i32 {
            keep = true;
        } else {
            let p = r[q.parent as usize];
            if q.score + min_diff >= p.score {
                keep = true;
            } else if p.rev == q.rev && p.rid == q.rid && q.re - p.rs < max_dist && p.re - q.rs < max_dist {
                if q.score as f32 >= p.score as f32 * pri1 {
                    keep = true;
                }
            } else {
                let is_par_both = p.qs < qlens[0] && p.qe > qlens[0];
                let is_chi_both = q.qs < qlens[0] && q.qe > qlens[0];
                if is_chi_both || is_chi_both == is_par_both {
                    if q.score as f32 >= p.score as f32 * PRI_RATIO {
                        keep = true;
                    }
                } else if q.score as f32 >= p.score as f32 * pri2 {
                    keep = true;
                }
            }
        }
        if keep && q.parent != i as i32 {
            let c = n_2nd;
            n_2nd += 1;
            if c >= BEST_N {
                keep = false;
            }
        }
        if keep {
            r[k] = q;
            k += 1;
        }
    }
    if k != n {
        r.truncate(k);
        sync_regs(r);
    }
    r.truncate(k);
}

/// mm_map_frag from the chains to `chain_post`'s end for a pair (`-x sr`, two segments): the regions
/// mm_seg_gen splits and everything after reads (their scores and anchors, in order).
pub fn chain_post_sr(hash: u32, qlens: [i32; 2], c: &Chains, a: &[(u64, u64)], k: usize) -> Vec<Reg> {
    if c.u.is_empty() {
        return Vec::new();
    }
    let ca: Vec<(u64, u64)> = c.idx.iter().map(|&i| a[i as usize]).collect();
    let qlen = qlens[0] + qlens[1];
    let mut r = gen_regs(hash, qlen, &c.u, &ca);
    set_parent(&mut r);
    select_sub_multi(&mut r, qlens, gap_ref_sr(qlen), 2 * k as i32);
    r
}

/// The GSQR digest of the dump build: per region its score and count, hash, parent and anchors.
pub fn digest_regs(r: &[Reg], c: &Chains, a: &[(u64, u64)]) -> u64 {
    let mut h: u64 = 0xcbf2_9ce4_8422_2325;
    for x in r {
        h = (h ^ ((x.score as u32 as u64) << 32 | x.cnt as u32 as u64)).wrapping_mul(0x0000_0100_0000_01b3);
        h = (h ^ x.hash as u64).wrapping_mul(0x0000_0100_0000_01b3);
        h = (h ^ x.parent as u32 as u64).wrapping_mul(0x0000_0100_0000_01b3);
        for j in x.as_..x.as_ + x.cnt {
            let t = a[c.idx[j as usize] as usize];
            h = (h ^ t.0).wrapping_mul(0x0000_0100_0000_01b3);
            h = (h ^ t.1).wrapping_mul(0x0000_0100_0000_01b3);
        }
    }
    h
}

/// mm_map_frag's re-chaining test (after a first pass with rep_len > 0): no chain, or the best
/// chain (the first of the highest score) does not hold every segment.
pub fn needs_rechain(c: &Chains, a: &[(u64, u64)], n_segs: i32) -> bool {
    if c.u.is_empty() {
        return true;
    }
    let (mut max, mut max_i, mut max_off, mut off) = (0i32, usize::MAX, 0usize, 0usize);
    for (i, &x) in c.u.iter().enumerate() {
        if max < (x >> 32) as i32 {
            max = (x >> 32) as i32;
            max_i = i;
            max_off = off;
        }
        off += x as u32 as usize;
    }
    if max_i == usize::MAX {
        return false; // no chain of positive score: minimap2 would read u[-1]; never with min_chain_score > 0
    }
    let mut n_chained = 1;
    for i in 1..(c.u[max_i] as u32 as usize) {
        if (a[c.idx[max_off + i] as usize].1 & SEG_MASK) != (a[c.idx[max_off + i - 1] as usize].1 & SEG_MASK) {
            n_chained += 1;
        }
    }
    n_chained < n_segs
}

/// FNV-1a over u, then the chained anchors' (x, y) in order (the GSQC digest of the dump build).
pub fn digest(c: &Chains, a: &[(u64, u64)]) -> u64 {
    let mut h: u64 = 0xcbf2_9ce4_8422_2325;
    for &x in &c.u {
        h = (h ^ x).wrapping_mul(0x0000_0100_0000_01b3);
    }
    for &i in &c.idx {
        let t = a[i as usize];
        h = (h ^ t.0).wrapping_mul(0x0000_0100_0000_01b3);
        h = (h ^ t.1).wrapping_mul(0x0000_0100_0000_01b3);
    }
    h
}

#[cfg(test)]
mod tests {
    use super::*;

    fn rnd(seed: &mut u64) -> u64 {
        *seed ^= *seed << 13;
        *seed ^= *seed >> 7;
        *seed ^= *seed << 17;
        *seed
    }

    /// The radix sort sorts by .0 and keeps every element; below 65 elements it is stable.
    #[test]
    fn radix_sort_sorts() {
        let mut s = 99u64;
        for n in [0usize, 1, 2, 10, 64, 65, 200, 3000] {
            for kbits in [3u32, 20, 64] {
                let mut v: Vec<(u64, u64)> = (0..n as u64).map(|i| (if kbits == 64 { rnd(&mut s) } else { rnd(&mut s) % (1 << kbits) }, i)).collect();
                let mut want = v.clone();
                want.sort_by_key(|x| x.0); // stable
                radix_sort_128x(&mut v);
                assert!(v.windows(2).all(|w| w[0].0 <= w[1].0));
                let mut a: Vec<u64> = v.iter().map(|x| x.1).collect();
                a.sort_unstable();
                assert_eq!(a, (0..n as u64).collect::<Vec<_>>());
                if n <= 64 {
                    assert_eq!(v, want);
                }
            }
        }
    }

    /// ksort.h's rs_sort_128x as written, every level run (the reference for the skipping one).
    fn rs_sort_ref(v: &mut [(u64, u64)], n_bits: u32, s: u32) {
        let size = 1usize << n_bits;
        let m = (size - 1) as u64;
        let mut bb = [0usize; 1 << RS_MAX_BITS];
        let mut be = [0usize; 1 << RS_MAX_BITS];
        for x in v.iter() {
            be[((x.0 >> s) & m) as usize] += 1;
        }
        for k in 1..size {
            be[k] += be[k - 1];
            bb[k] = be[k - 1];
        }
        let mut k = 0usize;
        while k != size {
            if bb[k] != be[k] {
                let l0 = ((v[bb[k]].0 >> s) & m) as usize;
                if l0 != k {
                    let mut tmp = v[bb[k]];
                    let mut l = l0;
                    loop {
                        let swap = tmp;
                        tmp = v[bb[l]];
                        v[bb[l]] = swap;
                        bb[l] += 1;
                        l = ((tmp.0 >> s) & m) as usize;
                        if l == k {
                            break;
                        }
                    }
                    v[bb[k]] = tmp;
                    bb[k] += 1;
                } else {
                    bb[k] += 1;
                }
            } else {
                k += 1;
            }
        }
        bb[0] = 0;
        for k in 1..size {
            bb[k] = be[k - 1];
        }
        if s != 0 {
            let s2 = if s > n_bits { s - n_bits } else { 0 };
            for k in 0..size {
                let n = be[k] - bb[k];
                if n > RS_MIN_SIZE {
                    rs_sort_ref(&mut v[bb[k]..be[k]], n_bits, s2);
                } else if n > 1 {
                    rs_insertsort(&mut v[bb[k]..be[k]]);
                }
            }
        }
    }

    /// Skipping the levels at which every key has the same byte leaves equal keys in the order
    /// ksort.h's sort leaves them.
    #[test]
    fn radix_sort_skips_exactly() {
        let mut s = 4242u64;
        for round in 0..2000 {
            let n = 65 + (rnd(&mut s) % 3000) as usize;
            let bits = [2u64, 9, 16, 30, 40, 64][round % 6];
            let base = if round % 5 == 0 { rnd(&mut s) << 20 } else { 0 };
            let v: Vec<(u64, u64)> = (0..n as u64).map(|i| (base | (if bits == 64 { rnd(&mut s) } else { rnd(&mut s) % (1u64 << bits) }), i)).collect();
            let (mut a, mut b) = (v.clone(), v.clone());
            radix_sort_128x(&mut a);
            rs_sort_ref(&mut b, RS_MAX_BITS, 7 * RS_MAX_BITS);
            assert_eq!(a, b);
        }
        // every key equal: nothing moves
        let mut c: Vec<(u64, u64)> = (0..500u64).map(|i| (7, i)).collect();
        let c0 = c.clone();
        radix_sort_128x(&mut c);
        assert_eq!(c, c0);
    }

    /// mg_log2 against log2 (it is an approximation, good to about 0.01 for x >= 2).
    #[test]
    fn log2_approximates() {
        for x in [2.0f32, 3.0, 10.0, 101.0, 4096.0] {
            assert!((mg_log2(x) - x.log2()).abs() < 0.02, "{} {}", x, mg_log2(x));
        }
    }

    /// Two mates' anchors on one diagonal chain; a lone anchor scores its span and is dropped.
    #[test]
    fn mates_chain() {
        let an = |pos: u64, q: u64, seg: u64| (pos, 21u64 << 32 | q | seg << 48);
        // read 1 at reference 1000.., read 2 (concatenated after 150 bases) 350 bases further
        let mut a: Vec<(u64, u64)> = Vec::new();
        for i in 0..6 {
            a.push(an(1020 + 20 * i, 20 + 20 * i, 0));
        }
        for i in 0..6 {
            a.push(an(1370 + 20 * i, 170 + 20 * i, 1));
        }
        a.push(an(90000, 60, 0)); // alone
        a.sort();
        let c = chain_sr(&a, 300, 21, 2, None);
        assert_eq!(c.u.len(), 1);
        assert_eq!(c.u[0] as u32, 12);
        assert!(!needs_rechain(&c, &a, 2));
        // without read 2's anchors the best chain holds one segment: re-chaining
        let a1: Vec<(u64, u64)> = a.iter().cloned().filter(|x| x.1 >> 48 == 0).collect();
        let c1 = chain_sr(&a1, 300, 21, 2, None);
        assert_eq!(c1.u.len(), 1);
        assert!(needs_rechain(&c1, &a1, 2));
        assert!(needs_rechain(&Chains::default(), &[], 2));
    }

    /// The DP loop as first ported, line by line from lchain.c (the reference for dp_cluster).
    #[allow(clippy::too_many_arguments)]
    fn dp_ref(a: &[(u64, u64)], max_dist_x: i32, max_dist_y: i32, bw: i32, max_skip: i32, max_iter: i32, pen_gap: f32, pen_skip: f32, is_cdna: bool, n_seg: i32, f: &mut [i32], p: &mut [i64], t: &mut [i32]) {
        let n = a.len();
        let mut st = 0usize;
        let mut max_ii: i64 = -1;
        let mdx = max_dist_x as i64 as u64;
        for i in 0..n {
            let mut max_j: i64 = -1;
            let mut max_f: i32 = ((a[i].1 >> 32) & 0xff) as i32;
            let mut n_skip: i32 = 0;
            while st < i && (a[i].0 >> 32 != a[st].0 >> 32 || a[i].0 > a[st].0.wrapping_add(mdx)) {
                st += 1;
            }
            if (i - st) as i64 > max_iter as i64 {
                st = i - max_iter as usize;
            }
            let mut j: i64 = i as i64 - 1;
            while j >= st as i64 {
                let ju = j as usize;
                let sc = comput_sc(a[i], a[ju], max_dist_x, max_dist_y, bw, pen_gap, pen_skip, is_cdna, n_seg);
                if sc != i32::MIN {
                    let sc = sc.wrapping_add(f[ju]);
                    if sc > max_f {
                        max_f = sc;
                        max_j = j;
                        if n_skip > 0 {
                            n_skip -= 1;
                        }
                    } else if t[ju] == i as i32 {
                        n_skip += 1;
                        if n_skip > max_skip {
                            break;
                        }
                    }
                    if p[ju] >= 0 {
                        t[p[ju] as usize] = i as i32;
                    }
                }
                j -= 1;
            }
            let end_j = j;
            if max_ii < 0 || a[i].0.wrapping_sub(a[max_ii as usize].0) > mdx {
                let mut max = i32::MIN;
                max_ii = -1;
                let mut jj = i as i64 - 1;
                while jj >= st as i64 {
                    if max < f[jj as usize] {
                        max = f[jj as usize];
                        max_ii = jj;
                    }
                    jj -= 1;
                }
            }
            if max_ii >= 0 && max_ii < end_j {
                let tmp = comput_sc(a[i], a[max_ii as usize], max_dist_x, max_dist_y, bw, pen_gap, pen_skip, is_cdna, n_seg);
                if tmp != i32::MIN && max_f < tmp.wrapping_add(f[max_ii as usize]) {
                    max_f = tmp.wrapping_add(f[max_ii as usize]);
                    max_j = max_ii;
                }
            }
            f[i] = max_f;
            p[i] = max_j;
            if max_ii < 0 || (a[i].0.wrapping_sub(a[max_ii as usize].0) <= mdx && f[max_ii as usize] < f[i]) {
                max_ii = i as i64;
            }
        }
    }

    /// minimap2's single DP loop over the whole array, as lchain.c writes it (the reference the
    /// cluster-wise DP must equal).
    #[allow(clippy::too_many_arguments)]
    fn dp_single(a: &[(u64, u64)], max_dist_x: i32, max_dist_y: i32, bw: i32, max_skip: i32, max_iter: i32, pen_gap: f32) -> (Vec<i32>, Vec<i64>) {
        let n = a.len();
        let (mut f, mut p, mut t) = (vec![0i32; n], vec![0i64; n], vec![0i32; n]);
        dp_ref(a, max_dist_x, max_dist_y, bw, max_skip, max_iter, pen_gap, 0.0, false, 2, &mut f, &mut p, &mut t);
        (f, p)
    }

    fn rnd_anchors(s: &mut u64, n: usize) -> Vec<(u64, u64)> {
        // dense clusters on two sequences and both strands, with gaps above and below max_dist_x
        let mut a: Vec<(u64, u64)> = Vec::new();
        let mut pos = 1000u64;
        for _ in 0..n {
            pos += match rnd(s) % 10 {
                0 => 600 + rnd(s) % 400,
                1 => 0,
                _ => rnd(s) % 60,
            };
            let rid = (rnd(s) % 2) << 32 | (rnd(s) % 2) << 63;
            let q = rnd(s) % 300;
            a.push((rid | pos, 21u64 << 32 | q | (q / 150) << 48));
        }
        a.sort();
        a
    }

    /// The DP cluster by cluster gives minimap2's single loop's scores and predecessors, and a
    /// cache copies a cluster exactly; the chains are the same with and without it.
    #[test]
    fn clusters_are_independent() {
        let mut s = 12345u64;
        for round in 0..300 {
            let a = rnd_anchors(&mut s, 20 + (round % 7) * 90);
            let (f1, p1) = dp_single(&a, 500, 300, 100, 25, 5000, 0.168);
            let mut c = DpCache::default();
            let c1 = lchain_dp(500, 300, 100, 25, 5000, 2, 25, 0.168, 0.0, false, 2, &a, Some(&mut c));
            let c0 = lchain_dp(500, 300, 100, 25, 5000, 2, 25, 0.168, 0.0, false, 2, &a, None);
            assert_eq!(c0, c1);
            // the same array again through the cache: every cached cluster is copied
            let c2 = lchain_dp(500, 300, 100, 25, 5000, 2, 25, 0.168, 0.0, false, 2, &a, Some(&mut c));
            assert_eq!(c0, c2);
            // f and p of the cluster-wise loop equal the single loop's
            let n = a.len();
            let (mut f, mut p, mut t) = (vec![0i32; n], vec![0i64; n], vec![0i32; n]);
            let mdx = 500u64;
            let mut g = 0;
            while g < n {
                let mut e = g + 1;
                while e < n && a[e].0 >> 32 == a[e - 1].0 >> 32 && a[e].0 <= a[e - 1].0 + mdx {
                    e += 1;
                }
                dp_cluster(&a[g..e], 500, 300, 100, 25, 5000, 0.168, 0.0, false, 2, &mut f[g..e], &mut p[g..e], &mut t[g..e]);
                for q in p[g..e].iter_mut() {
                    if *q >= 0 {
                        *q += g as i64;
                    }
                }
                g = e;
            }
            assert_eq!(f, f1);
            assert_eq!(p, p1);
            // a changed array: the clusters that stay are copied, and the chains are as computed afresh
            let mut b = a.clone();
            if b.len() > 10 {
                b.remove(b.len() / 2);
                b.remove(3);
            }
            let fresh = lchain_dp(500, 300, 100, 25, 5000, 2, 25, 0.168, 0.0, false, 2, &b, None);
            let cached = lchain_dp(500, 300, 100, 25, 5000, 2, 25, 0.168, 0.0, false, 2, &b, Some(&mut c));
            assert_eq!(fresh, cached);
        }
    }

    /// The DP loop over slices equals the line-by-line port, with the skip limit and the iteration
    /// cap reached often (dense anchors, small limits).
    #[test]
    fn dp_loop_equals_port() {
        let mut s = 777u64;
        for round in 0..400 {
            let n = 10 + (rnd(&mut s) % 600) as usize;
            let mut a: Vec<(u64, u64)> = Vec::new();
            let mut pos = 5000u64;
            for _ in 0..n {
                pos += rnd(&mut s) % 12;
                let q = rnd(&mut s) % 300;
                a.push((pos, 21u64 << 32 | q | (q / 150) << 48));
            }
            a.sort();
            let (max_skip, max_iter) = [(25, 5000), (3, 5000), (1, 40), (25, 15), (0, 5000)][round % 5];
            let (mut f1, mut p1, mut t1) = (vec![0i32; n], vec![0i64; n], vec![0i32; n]);
            let (mut f2, mut p2, mut t2) = (vec![0i32; n], vec![0i64; n], vec![0i32; n]);
            dp_ref(&a, 500, 300, 100, max_skip, max_iter, 0.168, 0.0, false, 2, &mut f1, &mut p1, &mut t1);
            dp_cluster(&a, 500, 300, 100, max_skip, max_iter, 0.168, 0.0, false, 2, &mut f2, &mut p2, &mut t2);
            assert_eq!(f1, f2);
            assert_eq!(p1, p2);
            assert_eq!(t1, t2);
        }
    }

    /// 5.10: the AVX2 scan gives the scalar scan's f, p and t, on dense clusters of one and two
    /// segments with the skip limit and the iteration cap reached often, with reference gaps of
    /// zero (two segments: the +1 case) and query gaps past the distances, and on clusters made of
    /// repeats (anchors of a few query positions every few bases, as a read in a satellite gives).
    #[test]
    fn simd_dp_equals_scalar_dp() {
        if !cfg!(all(target_arch = "x86_64", target_feature = "avx2")) {
            return; // the default build has no AVX2 path; the AVX2 builds run this
        }
        let mut s = 4242u64;
        for round in 0..1500 {
            let n = SIMD_MIN + (rnd(&mut s) % 900) as usize;
            let mut a: Vec<(u64, u64)> = Vec::new();
            let mut pos = 1u64 << 32 | 70_000;
            let kind = round % 4;
            for _ in 0..n {
                pos += match kind {
                    0 => rnd(&mut s) % 12,
                    1 => rnd(&mut s) % 3,         // very dense, many equal positions
                    2 => [0, 0, 171, 1, 5][(rnd(&mut s) % 5) as usize],
                    _ => rnd(&mut s) % 40,
                };
                let q = match kind {
                    2 => [5u64, 37, 69, 101, 160, 192, 224][(rnd(&mut s) % 7) as usize], // a few query positions
                    _ => rnd(&mut s) % 300,
                };
                let span = if rnd(&mut s) % 9 == 0 { 15 + rnd(&mut s) % 7 } else { 21 };
                a.push((pos, span << 32 | q | (q / 150) << 48));
            }
            a.sort();
            let (max_skip, max_iter) = [(25, 5000), (3, 5000), (1, 40), (25, 15), (0, 5000), (25, 9), (2, 100)][round % 7];
            let (mdx, mdy, bw) = [(500, 300, 100), (100, 300, 100), (800, 150, 50), (500, 300, 1000)][(round / 7) % 4];
            let pen_gap = [0.168f32, 0.01, 1.3][round % 3];
            let pen_skip = [0.0f32, 0.0, 0.07][(round / 3) % 3];
            let n_seg = if round % 5 == 4 { 1 } else { 2 };
            let (mut f1, mut p1, mut t1) = (vec![0i32; n], vec![0i64; n], vec![0i32; n]);
            let (mut f2, mut p2, mut t2) = (vec![0i32; n], vec![0i64; n], vec![0i32; n]);
            dp_cluster(&a, mdx, mdy, bw, max_skip, max_iter, pen_gap, pen_skip, false, n_seg, &mut f1, &mut p1, &mut t1);
            let (xl, yl, sg, qs) = dp_lanes(&a);
            dp_cluster_any(&a, Some((&xl, &yl, &sg, &qs)), mdx, mdy, bw, max_skip, max_iter, pen_gap, pen_skip, false, n_seg, &mut f2, &mut p2, &mut t2);
            assert_eq!(f1, f2, "round {}", round);
            assert_eq!(p1, p2, "round {}", round);
            assert_eq!(t1, t2, "round {}", round);
        }
    }

    /// The eight-lane comput_sc equals comput_sc lane by lane (whether it scores, and the score),
    /// for random anchors of one and two segments, gaps up to past every distance, equal
    /// positions, spans 1-28 and the gap scales in use; 4 million lanes.
    #[test]
    fn simd_sc_equals_comput_sc() {
        #[cfg(all(target_arch = "x86_64", target_feature = "avx2"))]
        unsafe {
            use std::arch::x86_64::*;
            let mut s = 2026u64;
            for round in 0..500_000u64 {
                let (mdx, mdy, bw) = [(500, 300, 100), (100, 300, 100), (800, 150, 50), (5000, 5000, 1000), (20, 20, 3)][(round % 5) as usize];
                let (pg, ps) = [(0.168f32, 0.0f32), (0.01, 0.0), (1.7, 0.0), (0.4, 0.05), (0.0, 0.0)][((round / 5) % 5) as usize];
                let n_seg = if round % 3 == 0 { 1 } else { 2 };
                let ri = 1_000_000 + rnd(&mut s) % 1_000_000;
                let qi = rnd(&mut s) % 400;
                let segi = rnd(&mut s) % 2;
                let ai = (7u64 << 32 | ri, 21u64 << 32 | qi | segi << 48);
                let mut aj = [(0u64, 0u64); 8];
                for t in aj.iter_mut() {
                    let range = [3u64, 30, 300, 3000, 60000][(rnd(&mut s) % 5) as usize];
                    let r = ri.saturating_sub(rnd(&mut s) % range);
                    let q = (qi + 50).saturating_sub(rnd(&mut s) % (range.min(700) + 1));
                    let span = 1 + rnd(&mut s) % 28;
                    *t = (7u64 << 32 | r, span << 32 | q | (rnd(&mut s) % 2) << 48);
                }
                let k8 = K8::new(mdx, mdy, bw, pg, ps, n_seg);
                let (xl, yl, sg, qs) = dp_lanes(&aj);
                let ld = |v: &Vec<i32>| _mm256_loadu_si256(v.as_ptr() as *const __m256i);
                let (sc, good) = comput_sc_x8(&k8, _mm256_set1_epi32(ai.0 as i32), _mm256_set1_epi32(ai.1 as i32), _mm256_set1_epi32(((ai.1 & SEG_MASK) >> 48) as i32),
                                              ld(&xl), ld(&yl), ld(&sg), ld(&qs));
                let mut out = [0i32; 8];
                _mm256_storeu_si256(out.as_mut_ptr() as *mut __m256i, sc);
                for k in 0..8 {
                    let want = comput_sc(ai, aj[k], mdx, mdy, bw, pg, ps, false, n_seg);
                    assert_eq!(good >> k & 1 == 1, want != i32::MIN, "round {} lane {}: {:?} {:?}", round, k, ai, aj[k]);
                    if want != i32::MIN {
                        assert_eq!(out[k], want, "round {} lane {}: {:?} {:?}", round, k, ai, aj[k]);
                    }
                }
            }
        }
    }

    /// comput_sc's single-precision penalty in the AVX2 lanes equals the scalar one for every gap
    /// a cluster can hold (dd up to 100,000) and for the gap scales the presets use.
    #[test]
    fn simd_penalty_equals_scalar_penalty() {
        if !cfg!(all(target_arch = "x86_64", target_feature = "avx2")) {
            return;
        }
        // one predecessor per cluster position: anchor j at reference 1,000 + r, query 10, then
        // anchor i at reference 1,000 + R, query 10 + dq: every (dr, dq) pair through both scans
        for &(pg, ps) in &[(0.168f32, 0.0f32), (0.01, 0.0), (0.8 * 0.01 * 21.0, 0.0), (0.4, 0.05)] {
            for dq in [1i64, 2, 7, 20, 99, 150, 299, 300] {
                let mut a: Vec<(u64, u64)> = Vec::new();
                for r in 0..40u64 {
                    a.push((1u64 << 32 | (1000 + r * 2500), 21u64 << 32 | 10));
                }
                a.push((1u64 << 32 | (1000 + 39 * 2500 + 1 + dq as u64 * 3), 21u64 << 32 | (10 + dq as u64)));
                a.sort();
                let n = a.len();
                let (mut f1, mut p1, mut t1) = (vec![0i32; n], vec![0i64; n], vec![0i32; n]);
                let (mut f2, mut p2, mut t2) = (vec![0i32; n], vec![0i64; n], vec![0i32; n]);
                dp_cluster(&a, 100_000, 100_000, 100_000, 25, 5000, pg, ps, false, 1, &mut f1, &mut p1, &mut t1);
                let (xl, yl, sg, qs) = dp_lanes(&a);
                dp_cluster_any(&a, Some((&xl, &yl, &sg, &qs)), 100_000, 100_000, 100_000, 25, 5000, pg, ps, false, 1, &mut f2, &mut p2, &mut t2);
                assert_eq!((f1, p1, t1), (f2, p2, t2), "pen {} {} dq {}", pg, ps, dq);
            }
        }
    }

    /// khash's string and integer hashes (values computed with khash.h in C).
    #[test]
    fn khash_hashes() {
        assert_eq!(x31_hash(b""), 0);
        assert_eq!(x31_hash(b"a"), 97);
        assert_eq!(x31_hash(b"ab"), 97 * 31 + 98);
        assert_eq!(x31_hash(b"ab\0cd"), 97 * 31 + 98);
        // a byte above 127 is a negative char
        assert_eq!(x31_hash(&[200u8]), 200u8 as i8 as i32 as u32);
        assert_eq!(wang_hash(0), {
            let mut k: u32 = 0;
            k = k.wrapping_add(!(k << 15));
            k ^= k >> 10;
            k = k.wrapping_add(k << 3);
            k ^= k >> 6;
            k = k.wrapping_add(!(k << 11));
            k ^= k >> 16;
            k
        });
    }

    fn reg(score: i32, qs: i32, qe: i32, rid: i32, rs: i32) -> Reg {
        Reg { score, cnt: 3, qs, qe, rid, rs, re: rs + (qe - qs), ..Reg::default() }
    }

    /// mm_set_parent: a region overlapping a primary on the query by more than mask_level is its
    /// secondary; mm_select_sub_multi drops a weak secondary far from its parent and keeps a
    /// primary and a close or strong one.
    #[test]
    fn parents_and_selection() {
        // 0: primary over the whole pair; 1: its strong copy elsewhere; 2: a weak copy elsewhere;
        // 3: read 2 only, a weak but close one; 4: a primary of its own (no query overlap with 0)
        let mut r = vec![reg(200, 0, 300, 1, 5000), reg(190, 0, 300, 2, 9000), reg(60, 10, 140, 3, 100), reg(50, 160, 290, 1, 5400), reg(30, 300, 320, 4, 0)];
        set_parent(&mut r);
        assert_eq!(r.iter().map(|x| x.parent).collect::<Vec<_>>(), vec![0, 0, 0, 0, 4]);
        assert_eq!(r[0].subsc, 190);
        select_sub_multi(&mut r, [150, 150], 500, 42);
        // the weak copy (60 < 0.5 x 200, far, not spanning both reads) goes; the close one stays
        assert_eq!(r.iter().map(|x| x.score).collect::<Vec<_>>(), vec![200, 190, 50, 30]);
        assert_eq!(r.iter().map(|x| x.parent).collect::<Vec<_>>(), vec![0, 0, 0, 3]);
        assert_eq!(r.iter().map(|x| x.id).collect::<Vec<_>>(), vec![0, 1, 2, 3]);
    }
}
