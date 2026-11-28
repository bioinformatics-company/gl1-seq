//! A deflate encoder (RFC 1951) for BGZF members, standard library only: LZ77 over hash chains
//! (greedy, a 32-KiB window, 4-byte hashes) and one dynamic-Huffman block per member, or a stored
//! block when that is smaller. `merge --out-format bam` compresses with it the blocks it cannot
//! copy from the old BAM (DESIGN §4.5). Every member is inflated again (inflate.rs) and compared
//! with its input before it is used; a member that does not come back is written stored instead,
//! and counted, so an encoder fault can cost size but never change a byte of the BAM.

use crate::bgzf::inflate_block;
use crate::hash::crc32;

/// The most input one BGZF member takes: htslib's BGZF_BLOCK_SIZE (records are not split across
/// members below it).
pub const BGZF_MAX_INPUT: usize = 0xff00;

/// The 28-byte empty member that ends a BGZF file.
pub const BGZF_EOF: [u8; 28] = [
    0x1f, 0x8b, 0x08, 0x04, 0, 0, 0, 0, 0, 0xff, 0x06, 0, 0x42, 0x43, 0x02, 0, 0x1b, 0, 0x03, 0, 0, 0, 0, 0, 0, 0, 0, 0,
];

const WSIZE: usize = 32768;
const HBITS: u32 = 15;
const NONE: u32 = u32::MAX;
const MIN_MATCH: usize = 4;
const MAX_MATCH: usize = 258;
const MAX_CHAIN: usize = 24;
const INSERT_LIMIT: usize = 32;

const LEN_BASE: [u16; 29] = [3, 4, 5, 6, 7, 8, 9, 10, 11, 13, 15, 17, 19, 23, 27, 31, 35, 43, 51, 59, 67, 83, 99, 115, 131, 163, 195, 227, 258];
const LEN_EXTRA: [u8; 29] = [0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 2, 2, 2, 2, 3, 3, 3, 3, 4, 4, 4, 4, 5, 5, 5, 5, 0];
const DIST_BASE: [u16; 30] = [
    1, 2, 3, 4, 5, 7, 9, 13, 17, 25, 33, 49, 65, 97, 129, 193, 257, 385, 513, 769, 1025, 1537, 2049, 3073, 4097, 6145, 8193, 12289, 16385, 24577,
];
const DIST_EXTRA: [u8; 30] = [0, 0, 0, 0, 1, 1, 2, 2, 3, 3, 4, 4, 5, 5, 6, 6, 7, 7, 8, 8, 9, 9, 10, 10, 11, 11, 12, 12, 13, 13];
const CL_ORDER: [usize; 19] = [16, 17, 18, 0, 8, 7, 9, 6, 10, 5, 11, 4, 12, 3, 13, 2, 14, 1, 15];

/// An encoder with its working buffers (one per thread).
pub struct Encoder {
    head: Vec<u32>,
    prev: Vec<u32>,
    syms: Vec<u32>,
    len_code: [u8; 256],  // match length - 3 -> length code index
    dist_lo: [u8; 256],   // distance - 1 (< 256) -> distance code
    dist_hi: [u8; 256],   // (distance - 1) >> 7 -> distance code
    check: Vec<u8>,
    /// members written stored because the compressed form did not inflate back to the input
    pub fallbacks: u64,
}

struct BitW<'a> {
    out: &'a mut Vec<u8>,
    acc: u64,
    n: u32,
}

impl<'a> BitW<'a> {
    #[inline]
    fn put(&mut self, v: u32, bits: u32) {
        self.acc |= (v as u64) << self.n;
        self.n += bits;
        if self.n >= 32 {
            self.out.extend_from_slice(&(self.acc as u32).to_le_bytes());
            self.acc >>= 32;
            self.n -= 32;
        }
    }
    fn flush(&mut self) {
        while self.n > 0 {
            self.out.push(self.acc as u8);
            self.acc >>= 8;
            self.n = self.n.saturating_sub(8);
        }
        self.acc = 0;
    }
}

#[inline]
fn hash4(s: &[u8], i: usize) -> usize {
    let v = u32::from_le_bytes([s[i], s[i + 1], s[i + 2], s[i + 3]]);
    (v.wrapping_mul(2654435761) >> (32 - HBITS)) as usize
}

#[inline]
fn match_len(s: &[u8], a: usize, b: usize, lim: usize) -> usize {
    let mut l = 0;
    while l + 8 <= lim {
        let x = u64::from_le_bytes(s[a + l..a + l + 8].try_into().unwrap()) ^ u64::from_le_bytes(s[b + l..b + l + 8].try_into().unwrap());
        if x != 0 {
            return l + (x.trailing_zeros() / 8) as usize;
        }
        l += 8;
    }
    while l < lim && s[a + l] == s[b + l] {
        l += 1;
    }
    l
}

/// Code lengths (at most `limit` bits) for the frequencies `freq`: Huffman's, then the lengths
/// over the limit folded back so that the code stays complete (the method of miniz's
/// tdefl_huffman_enforce_max_code_size); the most frequent symbols get the shortest codes.
fn code_lengths(freq: &[u32], limit: usize, lens: &mut [u8]) {
    for l in lens.iter_mut() {
        *l = 0;
    }
    let mut syms: Vec<(u32, u16)> = freq.iter().enumerate().filter(|(_, &f)| f > 0).map(|(i, &f)| (f, i as u16)).collect();
    if syms.is_empty() {
        return;
    }
    if syms.len() == 1 {
        lens[syms[0].1 as usize] = 1;
        return;
    }
    syms.sort_unstable();
    let n = syms.len();
    let mut weight: Vec<u64> = syms.iter().map(|x| x.0 as u64).collect();
    weight.reserve(n);
    let mut parent = vec![0usize; 2 * n - 1];
    let (mut li, mut ii) = (0usize, n);
    for next in n..2 * n - 1 {
        let mut pick = [0usize; 2];
        for p in pick.iter_mut() {
            if li < n && (ii >= next || weight[li] <= weight[ii]) {
                *p = li;
                li += 1;
            } else {
                *p = ii;
                ii += 1;
            }
        }
        weight.push(weight[pick[0]] + weight[pick[1]]);
        parent[pick[0]] = next;
        parent[pick[1]] = next;
    }
    let root = 2 * n - 2;
    let mut depth = vec![0usize; 2 * n - 1];
    for i in (0..root).rev() {
        depth[i] = depth[parent[i]] + 1;
    }
    let mut count = [0u32; 64];
    let mut maxd = 0;
    for &d in depth.iter().take(n) {
        count[d.min(63)] += 1;
        maxd = maxd.max(d);
    }
    if maxd > limit {
        for l in limit + 1..64 {
            count[limit] += count[l];
            count[l] = 0;
        }
        let mut total: u64 = 0;
        for l in (1..=limit).rev() {
            total += (count[l] as u64) << (limit - l);
        }
        while total != 1u64 << limit {
            count[limit] -= 1;
            for l in (1..limit).rev() {
                if count[l] > 0 {
                    count[l] -= 1;
                    count[l + 1] += 2;
                    break;
                }
            }
            total -= 1;
        }
    }
    // syms ascending by frequency: the longest codes to the rarest symbols
    let mut i = 0;
    for l in (1..=limit).rev() {
        for _ in 0..count[l] {
            lens[syms[i].1 as usize] = l as u8;
            i += 1;
        }
    }
}

/// Canonical codes for `lens`, bit-reversed for deflate's LSB-first bit order.
fn canonical(lens: &[u8], codes: &mut [u16]) {
    let mut bl = [0u16; 16];
    for &l in lens {
        if l > 0 {
            bl[l as usize] += 1;
        }
    }
    let mut next = [0u16; 16];
    let mut code = 0u16;
    for b in 1..16 {
        code = (code + bl[b - 1]) << 1;
        next[b] = code;
    }
    for (s, &l) in lens.iter().enumerate() {
        if l > 0 {
            let c = next[l as usize];
            next[l as usize] += 1;
            codes[s] = c.reverse_bits() >> (16 - l as u32);
        } else {
            codes[s] = 0;
        }
    }
}

/// Make a code of at least two symbols (a deflate decoder needs a complete code): a lone used
/// symbol gets a partner of the same length.
fn at_least_two(lens: &mut [u8]) {
    let used: Vec<usize> = (0..lens.len()).filter(|&i| lens[i] > 0).collect();
    match used.len() {
        0 => {
            lens[0] = 1;
            lens[1] = 1;
        }
        1 => {
            lens[used[0]] = 1;
            lens[if used[0] == 0 { 1 } else { 0 }] = 1;
        }
        _ => {}
    }
}

impl Default for Encoder {
    fn default() -> Self {
        Self::new()
    }
}

impl Encoder {
    pub fn new() -> Encoder {
        let mut len_code = [0u8; 256];
        for (c, (&b, &e)) in LEN_BASE.iter().zip(LEN_EXTRA.iter()).enumerate().take(28) {
            for l in b as usize..(b as usize + (1usize << e)) {
                if l - 3 < 256 {
                    len_code[l - 3] = c as u8;
                }
            }
        }
        len_code[255] = 28; // 258
        let mut dist_lo = [0u8; 256];
        let mut dist_hi = [0u8; 256];
        for (c, (&b, &e)) in DIST_BASE.iter().zip(DIST_EXTRA.iter()).enumerate() {
            for d in b as usize..(b as usize + (1usize << e)).min(32769) {
                if d - 1 < 256 {
                    dist_lo[d - 1] = c as u8;
                }
                let h = (d - 1) >> 7;
                if d > 256 && h < 256 {
                    dist_hi[h] = c as u8;
                }
            }
        }
        Encoder { head: vec![NONE; 1 << HBITS], prev: Vec::new(), syms: Vec::new(), len_code, dist_lo, dist_hi, check: Vec::new(), fallbacks: 0 }
    }

    #[inline]
    fn dist_code(&self, d: usize) -> usize {
        if d <= 256 {
            self.dist_lo[d - 1] as usize
        } else {
            self.dist_hi[(d - 1) >> 7] as usize
        }
    }

    /// LZ77 symbols of `s`: a literal is its byte, a match 1 << 31 | length << 16 | distance.
    fn parse(&mut self, s: &[u8]) {
        let n = s.len();
        self.syms.clear();
        for h in self.head.iter_mut() {
            *h = NONE;
        }
        if self.prev.len() < n {
            self.prev.resize(n, NONE);
        }
        let mut i = 0usize;
        while i < n {
            if i + MIN_MATCH <= n {
                let h = hash4(s, i);
                let mut cand = self.head[h];
                self.head[h] = i as u32;
                self.prev[i] = cand;
                let lim = (n - i).min(MAX_MATCH);
                let (mut best, mut bdist) = (0usize, 0usize);
                let mut chain = MAX_CHAIN;
                while cand != NONE && chain > 0 {
                    let c = cand as usize;
                    let d = i - c;
                    if d > WSIZE {
                        break;
                    }
                    if s[c + best] == s[i + best] {
                        let l = match_len(s, c, i, lim);
                        if l > best {
                            best = l;
                            bdist = d;
                            if l == lim {
                                break;
                            }
                        }
                    }
                    cand = self.prev[c];
                    chain -= 1;
                }
                if best >= MIN_MATCH {
                    self.syms.push(1 << 31 | (best as u32) << 16 | bdist as u32);
                    let end = i + best;
                    if best <= INSERT_LIMIT {
                        for j in i + 1..end {
                            if j + MIN_MATCH <= n {
                                let h = hash4(s, j);
                                self.prev[j] = self.head[h];
                                self.head[h] = j as u32;
                            }
                        }
                    }
                    i = end;
                    continue;
                }
            }
            self.syms.push(s[i] as u32);
            i += 1;
        }
    }

    /// Raw deflate data for `s` (one final block), appended to `out`.
    pub fn deflate(&mut self, s: &[u8], out: &mut Vec<u8>) {
        let start = out.len();
        if s.is_empty() {
            // a final fixed-Huffman block holding only the end-of-block code (0000000)
            out.extend_from_slice(&[0x03, 0x00]);
            return;
        }
        self.parse(s);
        let mut lf = [0u32; 286];
        let mut df = [0u32; 30];
        for &x in &self.syms {
            if x >> 31 == 0 {
                lf[x as usize] += 1;
            } else {
                let len = ((x >> 16) & 0x1ff) as usize;
                let d = (x & 0xffff) as usize;
                lf[257 + self.len_code[len - 3] as usize] += 1;
                df[self.dist_code(d)] += 1;
            }
        }
        lf[256] = 1;
        let mut ll = [0u8; 286];
        let mut dl = [0u8; 30];
        code_lengths(&lf, 15, &mut ll);
        code_lengths(&df, 15, &mut dl);
        at_least_two(&mut dl);
        at_least_two(&mut ll);
        let hlit = (257..=286).rev().find(|&h| ll[h - 1] > 0).unwrap_or(257).max(257);
        let hdist = (1..=30).rev().find(|&h| dl[h - 1] > 0).unwrap_or(1).max(1);
        // code-length sequence, run-length coded: (symbol, extra bits, extra value)
        let mut seq: Vec<u8> = Vec::with_capacity(hlit + hdist);
        seq.extend_from_slice(&ll[..hlit]);
        seq.extend_from_slice(&dl[..hdist]);
        let mut rle: Vec<(u8, u8, u8)> = Vec::with_capacity(seq.len());
        let mut i = 0;
        while i < seq.len() {
            let l = seq[i];
            let mut run = 1;
            while i + run < seq.len() && seq[i + run] == l {
                run += 1;
            }
            if l == 0 {
                let mut r = run;
                while r >= 11 {
                    let k = r.min(138);
                    rle.push((18, 7, (k - 11) as u8));
                    r -= k;
                }
                if r >= 3 {
                    rle.push((17, 3, (r - 3) as u8));
                    r = 0;
                }
                for _ in 0..r {
                    rle.push((0, 0, 0));
                }
            } else {
                rle.push((l, 0, 0));
                let mut r = run - 1;
                while r >= 3 {
                    let k = r.min(6);
                    rle.push((16, 2, (k - 3) as u8));
                    r -= k;
                }
                for _ in 0..r {
                    rle.push((l, 0, 0));
                }
            }
            i += run;
        }
        let mut cf = [0u32; 19];
        for &(c, _, _) in &rle {
            cf[c as usize] += 1;
        }
        let mut cl = [0u8; 19];
        code_lengths(&cf, 7, &mut cl);
        at_least_two(&mut cl);
        let hclen = (4..=19).rev().find(|&h| cl[CL_ORDER[h - 1]] > 0).unwrap_or(4).max(4);
        let mut lcode = [0u16; 286];
        let mut dcode = [0u16; 30];
        let mut ccode = [0u16; 19];
        canonical(&ll, &mut lcode);
        canonical(&dl, &mut dcode);
        canonical(&cl, &mut ccode);
        {
            let mut w = BitW { out: &mut *out, acc: 0, n: 0 };
            w.put(1, 1); // BFINAL
            w.put(2, 2); // BTYPE 10: dynamic Huffman
            w.put((hlit - 257) as u32, 5);
            w.put((hdist - 1) as u32, 5);
            w.put((hclen - 4) as u32, 4);
            for &c in CL_ORDER.iter().take(hclen) {
                w.put(cl[c] as u32, 3);
            }
            for &(c, eb, ev) in &rle {
                w.put(ccode[c as usize] as u32, cl[c as usize] as u32);
                if eb > 0 {
                    w.put(ev as u32, eb as u32);
                }
            }
            for &x in &self.syms {
                if x >> 31 == 0 {
                    w.put(lcode[x as usize] as u32, ll[x as usize] as u32);
                } else {
                    let len = ((x >> 16) & 0x1ff) as usize;
                    let d = (x & 0xffff) as usize;
                    let lc = self.len_code[len - 3] as usize;
                    w.put(lcode[257 + lc] as u32, ll[257 + lc] as u32);
                    if LEN_EXTRA[lc] > 0 {
                        w.put((len - LEN_BASE[lc] as usize) as u32, LEN_EXTRA[lc] as u32);
                    }
                    let dc = self.dist_code(d);
                    w.put(dcode[dc] as u32, dl[dc] as u32);
                    if DIST_EXTRA[dc] > 0 {
                        w.put((d - DIST_BASE[dc] as usize) as u32, DIST_EXTRA[dc] as u32);
                    }
                }
            }
            w.put(lcode[256] as u32, ll[256] as u32);
            w.flush();
        }
        if out.len() - start >= s.len() + 5 {
            out.truncate(start);
            stored(s, out);
        }
    }

    /// One BGZF member (gzip header with the BC field, deflate data, CRC-32, ISIZE) for `s`
    /// (at most BGZF_MAX_INPUT bytes), appended to `out`; checked by inflating it again.
    pub fn bgzf_member(&mut self, s: &[u8], out: &mut Vec<u8>) {
        assert!(s.len() <= BGZF_MAX_INPUT, "a BGZF member holds at most 65,280 input bytes");
        let start = out.len();
        out.extend_from_slice(&[0x1f, 0x8b, 0x08, 0x04, 0, 0, 0, 0, 0, 0xff, 0x06, 0, 0x42, 0x43, 0x02, 0, 0, 0]);
        let d0 = out.len();
        self.deflate(s, out);
        out.extend_from_slice(&crc32(0, s).to_le_bytes());
        out.extend_from_slice(&(s.len() as u32).to_le_bytes());
        let bsize = out.len() - start - 1;
        out[start + 16..start + 18].copy_from_slice(&(bsize as u16).to_le_bytes());
        self.check.clear();
        let ok = bsize <= 0xffff && inflate_block(&out[start..], &mut self.check).is_ok() && self.check.as_slice() == s;
        if !ok {
            self.fallbacks += 1;
            out.truncate(d0);
            stored(s, out);
            out.extend_from_slice(&crc32(0, s).to_le_bytes());
            out.extend_from_slice(&(s.len() as u32).to_le_bytes());
            let bsize = out.len() - start - 1;
            out[start + 16..start + 18].copy_from_slice(&(bsize as u16).to_le_bytes());
        }
    }
}

/// A final stored block (s.len() < 65,536).
fn stored(s: &[u8], out: &mut Vec<u8>) {
    out.push(1); // BFINAL 1, BTYPE 00, then padding to the byte
    out.extend_from_slice(&(s.len() as u16).to_le_bytes());
    out.extend_from_slice(&(!(s.len() as u16)).to_le_bytes());
    out.extend_from_slice(s);
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::inflate::inflate;

    fn roundtrip(e: &mut Encoder, s: &[u8]) -> usize {
        let mut c = Vec::new();
        e.deflate(s, &mut c);
        let mut o = Vec::new();
        inflate(&c, &mut o, s.len()).expect("inflates");
        assert_eq!(o, s, "round trip of {} bytes", s.len());
        let mut m = Vec::new();
        e.bgzf_member(s, &mut m);
        let mut o2 = Vec::new();
        inflate_block(&m, &mut o2).expect("member inflates");
        assert_eq!(o2, s);
        c.len()
    }

    #[test]
    fn round_trips() {
        let mut e = Encoder::new();
        let mut x = 0x9e3779b97f4a7c15u64;
        let mut rnd = || {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            x
        };
        assert_eq!(roundtrip(&mut e, b""), 2);
        roundtrip(&mut e, b"a");
        roundtrip(&mut e, b"abcabcabcabcabcabcabcabc");
        roundtrip(&mut e, &[7u8; 65280]);
        // random bytes: incompressible, stored
        let r: Vec<u8> = (0..65280).map(|_| rnd() as u8).collect();
        assert!(roundtrip(&mut e, &r) <= 65280 + 5);
        // BAM-like: sequences over 4 letters, qualities over a few values, repeated names
        let mut b = Vec::new();
        while b.len() < 65000 {
            b.extend_from_slice(b"A00296:43:HCLHLDSXX:3:1621:");
            b.extend_from_slice(format!("{}:{}", rnd() % 30000, rnd() % 40000).as_bytes());
            for _ in 0..75 {
                b.push([0x11u8, 0x12, 0x14, 0x18, 0x41, 0x42, 0x44, 0x48][(rnd() % 8) as usize]);
            }
            for _ in 0..150 {
                b.push([37u8, 25, 11, 37, 37, 37][(rnd() % 6) as usize]);
            }
        }
        b.truncate(65280);
        let n = roundtrip(&mut e, &b);
        assert!(n < b.len() * 7 / 10, "BAM-like data compresses ({} of {})", n, b.len());
        // many short random blocks, with repeats mixed in
        for k in 0..300 {
            let len = (rnd() % 3000) as usize + k;
            let mut v: Vec<u8> = (0..len).map(|_| (rnd() % (1 + k as u64 % 7)) as u8).collect();
            if len > 10 {
                let (a, c) = ((rnd() as usize) % len, (rnd() as usize) % len);
                let l = (len - a.max(c)).min(300);
                let tmp = v[a..a + l].to_vec();
                v[c..c + l].copy_from_slice(&tmp);
            }
            roundtrip(&mut e, &v);
        }
        assert_eq!(e.fallbacks, 0);
    }

    #[test]
    fn lengths_are_limited_and_complete() {
        // Fibonacci frequencies force deep Huffman trees
        let mut f = vec![0u32; 286];
        let (mut a, mut b) = (1u32, 1u32);
        for x in f.iter_mut().take(30) {
            *x = a;
            let c = a.saturating_add(b);
            a = b;
            b = c;
        }
        let mut l = vec![0u8; 286];
        code_lengths(&f, 15, &mut l);
        assert!(l.iter().all(|&x| x <= 15));
        let kraft: f64 = l.iter().filter(|&&x| x > 0).map(|&x| 2f64.powi(-(x as i32))).sum();
        assert!((kraft - 1.0).abs() < 1e-12, "complete code (Kraft sum {})", kraft);
        let mut c = vec![0u8; 19];
        code_lengths(&f[..19], 7, &mut c);
        assert!(c.iter().all(|&x| x <= 7));
    }
}
