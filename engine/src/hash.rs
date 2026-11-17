//! Hash functions: SHA-256 (file bindings), BLAKE2b (read-name hashes, compatible with the Python
//! reference's `name_hash` and `audit_hash`), CRC-32 (gzip/BGZF), minimap2's `hash64` (the order of
//! its minimizers) and a 64-bit mixer for tile boundaries.

// ----------------------------------------------------------------------------- SHA-256
const K256: [u32; 64] = [
    0x428a2f98, 0x71374491, 0xb5c0fbcf, 0xe9b5dba5, 0x3956c25b, 0x59f111f1, 0x923f82a4, 0xab1c5ed5, 0xd807aa98,
    0x12835b01, 0x243185be, 0x550c7dc3, 0x72be5d74, 0x80deb1fe, 0x9bdc06a7, 0xc19bf174, 0xe49b69c1, 0xefbe4786,
    0x0fc19dc6, 0x240ca1cc, 0x2de92c6f, 0x4a7484aa, 0x5cb0a9dc, 0x76f988da, 0x983e5152, 0xa831c66d, 0xb00327c8,
    0xbf597fc7, 0xc6e00bf3, 0xd5a79147, 0x06ca6351, 0x14292967, 0x27b70a85, 0x2e1b2138, 0x4d2c6dfc, 0x53380d13,
    0x650a7354, 0x766a0abb, 0x81c2c92e, 0x92722c85, 0xa2bfe8a1, 0xa81a664b, 0xc24b8b70, 0xc76c51a3, 0xd192e819,
    0xd6990624, 0xf40e3585, 0x106aa070, 0x19a4c116, 0x1e376c08, 0x2748774c, 0x34b0bcb5, 0x391c0cb3, 0x4ed8aa4a,
    0x5b9cca4f, 0x682e6ff3, 0x748f82ee, 0x78a5636f, 0x84c87814, 0x8cc70208, 0x90befffa, 0xa4506ceb, 0xbef9a3f7,
    0xc67178f2,
];

#[derive(Clone)]
pub struct Sha256 {
    h: [u32; 8],
    buf: [u8; 64],
    nbuf: usize,
    len: u64,
}

impl Default for Sha256 {
    fn default() -> Self {
        Self::new()
    }
}

impl Sha256 {
    pub fn new() -> Sha256 {
        Sha256 {
            h: [0x6a09e667, 0xbb67ae85, 0x3c6ef372, 0xa54ff53a, 0x510e527f, 0x9b05688c, 0x1f83d9ab, 0x5be0cd19],
            buf: [0; 64],
            nbuf: 0,
            len: 0,
        }
    }

    /// Whole 64-byte blocks of `data` (its length a multiple of 64): with the CPU's SHA
    /// instructions where it has them (found when the program runs, so a build for any x86-64
    /// uses them: about five times the table-free code below on the machines measured), else
    /// block by block in plain code. Both give the same state (tests::sha_ni_equals_plain).
    #[inline]
    fn blocks(h: &mut [u32; 8], data: &[u8]) {
        debug_assert!(data.len() % 64 == 0);
        #[cfg(target_arch = "x86_64")]
        {
            if sha_ni::available() {
                // SAFETY: the instructions were found on this CPU
                unsafe { sha_ni::blocks(h, data) };
                return;
            }
        }
        for b in data.chunks_exact(64) {
            Self::block(h, b);
        }
    }

    fn block(h: &mut [u32; 8], b: &[u8]) {
        let mut w = [0u32; 64];
        for i in 0..16 {
            w[i] = u32::from_be_bytes([b[4 * i], b[4 * i + 1], b[4 * i + 2], b[4 * i + 3]]);
        }
        for i in 16..64 {
            let s0 = w[i - 15].rotate_right(7) ^ w[i - 15].rotate_right(18) ^ (w[i - 15] >> 3);
            let s1 = w[i - 2].rotate_right(17) ^ w[i - 2].rotate_right(19) ^ (w[i - 2] >> 10);
            w[i] = w[i - 16].wrapping_add(s0).wrapping_add(w[i - 7]).wrapping_add(s1);
        }
        let (mut a, mut bb, mut c, mut d, mut e, mut f, mut g, mut hh) = (h[0], h[1], h[2], h[3], h[4], h[5], h[6], h[7]);
        for i in 0..64 {
            let s1 = e.rotate_right(6) ^ e.rotate_right(11) ^ e.rotate_right(25);
            let ch = (e & f) ^ (!e & g);
            let t1 = hh.wrapping_add(s1).wrapping_add(ch).wrapping_add(K256[i]).wrapping_add(w[i]);
            let s0 = a.rotate_right(2) ^ a.rotate_right(13) ^ a.rotate_right(22);
            let maj = (a & bb) ^ (a & c) ^ (bb & c);
            let t2 = s0.wrapping_add(maj);
            hh = g;
            g = f;
            f = e;
            e = d.wrapping_add(t1);
            d = c;
            c = bb;
            bb = a;
            a = t1.wrapping_add(t2);
        }
        for (x, y) in h.iter_mut().zip([a, bb, c, d, e, f, g, hh]) {
            *x = x.wrapping_add(y);
        }
    }

    pub fn update(&mut self, mut data: &[u8]) {
        self.len += data.len() as u64;
        if self.nbuf > 0 {
            let take = (64 - self.nbuf).min(data.len());
            self.buf[self.nbuf..self.nbuf + take].copy_from_slice(&data[..take]);
            self.nbuf += take;
            data = &data[take..];
            if self.nbuf == 64 {
                let b = self.buf;
                Self::blocks(&mut self.h, &b);
                self.nbuf = 0;
            }
        }
        let whole = data.len() & !63;
        if whole > 0 {
            Self::blocks(&mut self.h, &data[..whole]);
            data = &data[whole..];
        }
        if !data.is_empty() {
            self.buf[..data.len()].copy_from_slice(data);
            self.nbuf = data.len();
        }
    }

    pub fn finish(mut self) -> [u8; 32] {
        let bits = self.len.wrapping_mul(8);
        let mut pad = vec![0x80u8];
        while (self.nbuf + pad.len()) % 64 != 56 {
            pad.push(0);
        }
        pad.extend_from_slice(&bits.to_be_bytes());
        let len = self.len;
        self.update(&pad);
        self.len = len;
        let mut out = [0u8; 32];
        for i in 0..8 {
            out[4 * i..4 * i + 4].copy_from_slice(&self.h[i].to_be_bytes());
        }
        out
    }

    pub fn hex(self) -> String {
        crate::util::to_hex(&self.finish())
    }
}

/// SHA-256's compression function with the x86 SHA extensions (SHA-NI): four rounds at a time,
/// the message schedule by `sha256msg1`/`sha256msg2`, as in Intel's description of the extension
/// (Gulley et al., 2013). The state is kept as the two words ABEF and CDGH that `sha256rnds2` takes.
#[cfg(target_arch = "x86_64")]
mod sha_ni {
    use super::K256;
    use std::arch::x86_64::*;

    pub fn available() -> bool {
        std::is_x86_feature_detected!("sha") && std::is_x86_feature_detected!("sse4.1") && std::is_x86_feature_detected!("ssse3")
    }

    #[inline]
    #[target_feature(enable = "sha,sse2,ssse3,sse4.1")]
    unsafe fn schedule(v0: __m128i, v1: __m128i, v2: __m128i, v3: __m128i) -> __m128i {
        let t1 = _mm_sha256msg1_epu32(v0, v1);
        let t2 = _mm_alignr_epi8(v3, v2, 4);
        let t3 = _mm_add_epi32(t1, t2);
        _mm_sha256msg2_epu32(t3, v3)
    }

    macro_rules! rounds4 {
        ($abef:ident, $cdgh:ident, $w:expr, $i:expr) => {{
            let k = _mm_loadu_si128(K256.as_ptr().add(4 * $i) as *const __m128i);
            let t1 = _mm_add_epi32($w, k);
            $cdgh = _mm_sha256rnds2_epu32($cdgh, $abef, t1);
            let t2 = _mm_shuffle_epi32(t1, 0x0E);
            $abef = _mm_sha256rnds2_epu32($abef, $cdgh, t2);
        }};
    }

    macro_rules! schedule_rounds4 {
        ($abef:ident, $cdgh:ident, $w0:expr, $w1:expr, $w2:expr, $w3:expr, $w4:expr, $i:expr) => {{
            $w4 = schedule($w0, $w1, $w2, $w3);
            rounds4!($abef, $cdgh, $w4, $i);
        }};
    }

    /// The state after the whole 64-byte blocks of `data`.
    #[target_feature(enable = "sha,sse2,ssse3,sse4.1")]
    pub unsafe fn blocks(state: &mut [u32; 8], data: &[u8]) {
        // big-endian words from the message bytes
        let mask = _mm_set_epi64x(0x0C0D_0E0F_0809_0A0Bu64 as i64, 0x0405_0607_0001_0203u64 as i64);
        let sp = state.as_ptr() as *const __m128i;
        let dcba = _mm_loadu_si128(sp);
        let hgfe = _mm_loadu_si128(sp.add(1));
        let cdab = _mm_shuffle_epi32(dcba, 0xB1);
        let efgh = _mm_shuffle_epi32(hgfe, 0x1B);
        let mut abef = _mm_alignr_epi8(cdab, efgh, 8);
        let mut cdgh = _mm_blend_epi16(efgh, cdab, 0xF0);
        for block in data.chunks_exact(64) {
            let (abef_save, cdgh_save) = (abef, cdgh);
            let dp = block.as_ptr() as *const __m128i;
            let mut w0 = _mm_shuffle_epi8(_mm_loadu_si128(dp), mask);
            let mut w1 = _mm_shuffle_epi8(_mm_loadu_si128(dp.add(1)), mask);
            let mut w2 = _mm_shuffle_epi8(_mm_loadu_si128(dp.add(2)), mask);
            let mut w3 = _mm_shuffle_epi8(_mm_loadu_si128(dp.add(3)), mask);
            let mut w4;
            rounds4!(abef, cdgh, w0, 0);
            rounds4!(abef, cdgh, w1, 1);
            rounds4!(abef, cdgh, w2, 2);
            rounds4!(abef, cdgh, w3, 3);
            schedule_rounds4!(abef, cdgh, w0, w1, w2, w3, w4, 4);
            schedule_rounds4!(abef, cdgh, w1, w2, w3, w4, w0, 5);
            schedule_rounds4!(abef, cdgh, w2, w3, w4, w0, w1, 6);
            schedule_rounds4!(abef, cdgh, w3, w4, w0, w1, w2, 7);
            schedule_rounds4!(abef, cdgh, w4, w0, w1, w2, w3, 8);
            schedule_rounds4!(abef, cdgh, w0, w1, w2, w3, w4, 9);
            schedule_rounds4!(abef, cdgh, w1, w2, w3, w4, w0, 10);
            schedule_rounds4!(abef, cdgh, w2, w3, w4, w0, w1, 11);
            schedule_rounds4!(abef, cdgh, w3, w4, w0, w1, w2, 12);
            schedule_rounds4!(abef, cdgh, w4, w0, w1, w2, w3, 13);
            schedule_rounds4!(abef, cdgh, w0, w1, w2, w3, w4, 14);
            schedule_rounds4!(abef, cdgh, w1, w2, w3, w4, w0, 15);
            let _ = (w0, w1, w2, w3, w4);
            abef = _mm_add_epi32(abef, abef_save);
            cdgh = _mm_add_epi32(cdgh, cdgh_save);
        }
        let feba = _mm_shuffle_epi32(abef, 0x1B);
        let dchg = _mm_shuffle_epi32(cdgh, 0xB1);
        let dcba = _mm_blend_epi16(feba, dchg, 0xF0);
        let hgef = _mm_alignr_epi8(dchg, feba, 8);
        let op = state.as_mut_ptr() as *mut __m128i;
        _mm_storeu_si128(op, dcba);
        _mm_storeu_si128(op.add(1), hgef);
    }
}

pub fn sha256(data: &[u8]) -> [u8; 32] {
    let mut h = Sha256::new();
    h.update(data);
    h.finish()
}

/// SHA-256 of a whole file, streamed.
pub fn sha256_file(path: &str) -> crate::util::Result<String> {
    use std::io::Read;
    let mut f = crate::util::open_read(path)?;
    let mut h = Sha256::new();
    let mut buf = vec![0u8; 1 << 22];
    loop {
        let n = f.read(&mut buf)?;
        if n == 0 {
            break;
        }
        h.update(&buf[..n]);
    }
    Ok(h.hex())
}

// ----------------------------------------------------------------------------- BLAKE2b
const B2_IV: [u64; 8] = [
    0x6a09e667f3bcc908, 0xbb67ae8584caa73b, 0x3c6ef372fe94f82b, 0xa54ff53a5f1d36f1, 0x510e527fade682d1,
    0x9b05688c2b3e6c1f, 0x1f83d9abfb41bd6b, 0x5be0cd19137e2179,
];
const SIGMA: [[usize; 16]; 12] = [
    [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15],
    [14, 10, 4, 8, 9, 15, 13, 6, 1, 12, 0, 2, 11, 7, 5, 3],
    [11, 8, 12, 0, 5, 2, 15, 13, 10, 14, 3, 6, 7, 1, 9, 4],
    [7, 9, 3, 1, 13, 12, 11, 14, 2, 6, 5, 10, 4, 0, 15, 8],
    [9, 0, 5, 7, 2, 4, 10, 15, 14, 1, 11, 12, 6, 8, 3, 13],
    [2, 12, 6, 10, 0, 11, 8, 3, 4, 13, 7, 5, 15, 14, 1, 9],
    [12, 5, 1, 15, 14, 13, 4, 10, 0, 7, 6, 3, 9, 2, 8, 11],
    [13, 11, 7, 14, 12, 1, 3, 9, 5, 0, 15, 4, 8, 6, 2, 10],
    [6, 15, 14, 9, 11, 3, 0, 8, 12, 2, 13, 7, 1, 4, 10, 5],
    [10, 2, 8, 4, 7, 6, 1, 5, 15, 11, 9, 14, 3, 12, 13, 0],
    [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15],
    [14, 10, 4, 8, 9, 15, 13, 6, 1, 12, 0, 2, 11, 7, 5, 3],
];

#[inline(always)]
fn g(v: &mut [u64; 16], a: usize, b: usize, c: usize, d: usize, x: u64, y: u64) {
    v[a] = v[a].wrapping_add(v[b]).wrapping_add(x);
    v[d] = (v[d] ^ v[a]).rotate_right(32);
    v[c] = v[c].wrapping_add(v[d]);
    v[b] = (v[b] ^ v[c]).rotate_right(24);
    v[a] = v[a].wrapping_add(v[b]).wrapping_add(y);
    v[d] = (v[d] ^ v[a]).rotate_right(16);
    v[c] = v[c].wrapping_add(v[d]);
    v[b] = (v[b] ^ v[c]).rotate_right(63);
}

fn b2_compress(h: &mut [u64; 8], block: &[u8; 128], t: u128, last: bool) {
    let mut m = [0u64; 16];
    for i in 0..16 {
        m[i] = u64::from_le_bytes(block[8 * i..8 * i + 8].try_into().unwrap());
    }
    let mut v = [0u64; 16];
    v[..8].copy_from_slice(h);
    v[8..].copy_from_slice(&B2_IV);
    v[12] ^= t as u64;
    v[13] ^= (t >> 64) as u64;
    if last {
        v[14] = !v[14];
    }
    for s in SIGMA.iter() {
        g(&mut v, 0, 4, 8, 12, m[s[0]], m[s[1]]);
        g(&mut v, 1, 5, 9, 13, m[s[2]], m[s[3]]);
        g(&mut v, 2, 6, 10, 14, m[s[4]], m[s[5]]);
        g(&mut v, 3, 7, 11, 15, m[s[6]], m[s[7]]);
        g(&mut v, 0, 5, 10, 15, m[s[8]], m[s[9]]);
        g(&mut v, 1, 6, 11, 12, m[s[10]], m[s[11]]);
        g(&mut v, 2, 7, 8, 13, m[s[12]], m[s[13]]);
        g(&mut v, 3, 4, 9, 14, m[s[14]], m[s[15]]);
    }
    for i in 0..8 {
        h[i] ^= v[i] ^ v[i + 8];
    }
}

/// BLAKE2b with an optional key (at most 64 bytes) and `outlen` bytes of output (1..=64).
pub fn blake2b(data: &[u8], key: &[u8], outlen: usize) -> Vec<u8> {
    assert!((1..=64).contains(&outlen) && key.len() <= 64);
    let mut h = B2_IV;
    h[0] ^= 0x0101_0000 ^ ((key.len() as u64) << 8) ^ outlen as u64;
    let mut t: u128 = 0;
    let mut block = [0u8; 128];
    let mut rest = data;
    if !key.is_empty() {
        block[..key.len()].copy_from_slice(key);
        if data.is_empty() {
            b2_compress(&mut h, &block, 128, true);
            return h_out(&h, outlen);
        }
        t = 128;
        b2_compress(&mut h, &block, t, false);
    }
    while rest.len() > 128 {
        block.copy_from_slice(&rest[..128]);
        t += 128;
        b2_compress(&mut h, &block, t, false);
        rest = &rest[128..];
    }
    block = [0u8; 128];
    block[..rest.len()].copy_from_slice(rest);
    t += rest.len() as u128;
    b2_compress(&mut h, &block, t, true);
    h_out(&h, outlen)
}

fn h_out(h: &[u64; 8], outlen: usize) -> Vec<u8> {
    let mut out = Vec::with_capacity(64);
    for x in h {
        out.extend_from_slice(&x.to_le_bytes());
    }
    out.truncate(outlen);
    out
}

/// The Python reference's `name_hash`: BLAKE2b-64 of the read name, as a little-endian integer.
#[inline]
pub fn name_hash(name: &[u8]) -> u64 {
    B2Key::unkeyed().hash64(name)
}

/// The Python reference's `audit_hash`: keyed BLAKE2b-64 of the read name.
#[inline]
pub fn audit_hash(key: &[u8], name: &[u8]) -> u64 {
    B2Key::new(key).hash64(name)
}

/// BLAKE2b with an 8-byte digest, its key block absorbed once (5.6): `hash64(m)` equals the first
/// eight bytes of `blake2b(m, key, 8)` as a little-endian integer, without allocating, for every
/// message (an empty one under a key, where the key block is the last block, goes the long way).
#[derive(Clone)]
pub struct B2Key {
    h: [u64; 8],
    keyed: bool,
    key: [u8; 64],
    klen: usize,
}

impl B2Key {
    pub fn unkeyed() -> B2Key {
        let mut h = B2_IV;
        h[0] ^= 0x0101_0000 ^ 8;
        B2Key { h, keyed: false, key: [0; 64], klen: 0 }
    }

    pub fn new(key: &[u8]) -> B2Key {
        assert!(key.len() <= 64);
        if key.is_empty() {
            return B2Key::unkeyed();
        }
        let mut h = B2_IV;
        h[0] ^= 0x0101_0000 ^ ((key.len() as u64) << 8) ^ 8;
        let mut block = [0u8; 128];
        block[..key.len()].copy_from_slice(key);
        b2_compress(&mut h, &block, 128, false);
        let mut k = [0u8; 64];
        k[..key.len()].copy_from_slice(key);
        B2Key { h, keyed: true, key: k, klen: key.len() }
    }

    #[inline]
    pub fn hash64(&self, data: &[u8]) -> u64 {
        if data.is_empty() && self.keyed {
            let d = blake2b(data, &self.key[..self.klen], 8);
            return u64::from_le_bytes(d[..8].try_into().unwrap());
        }
        let mut h = self.h;
        let mut t: u128 = if self.keyed { 128 } else { 0 };
        let mut block = [0u8; 128];
        let mut rest = data;
        while rest.len() > 128 {
            block.copy_from_slice(&rest[..128]);
            t += 128;
            b2_compress(&mut h, &block, t, false);
            rest = &rest[128..];
        }
        block = [0u8; 128];
        block[..rest.len()].copy_from_slice(rest);
        t += rest.len() as u128;
        b2_compress(&mut h, &block, t, true);
        h[0]
    }

    /// `hash64` of four messages (5.10): with AVX2, when each fits one block (at most 128 bytes, and
    /// not empty under a key), the four compressions run in the four lanes of one set of vectors;
    /// otherwise one at a time. The same values as `hash64` (test `hash64_x4_equals_hash64`).
    #[inline]
    pub fn hash64_x4(&self, m: [&[u8]; 4]) -> [u64; 4] {
        #[cfg(all(target_arch = "x86_64", target_feature = "avx2"))]
        {
            if m.iter().all(|x| x.len() <= 128 && !(x.is_empty() && self.keyed)) {
                // SAFETY: the build has AVX2
                return unsafe { self.x4_avx2(m) };
            }
        }
        [self.hash64(m[0]), self.hash64(m[1]), self.hash64(m[2]), self.hash64(m[3])]
    }

    /// `hash64` of every message of `ms` into `out` (cleared first), four at a time.
    pub fn hash64_all(&self, ms: &[&[u8]], out: &mut Vec<u64>) {
        out.clear();
        let mut c = ms.chunks_exact(4);
        for q in &mut c {
            out.extend_from_slice(&self.hash64_x4([q[0], q[1], q[2], q[3]]));
        }
        for m in c.remainder() {
            out.push(self.hash64(m));
        }
    }

    #[cfg(all(target_arch = "x86_64", target_feature = "avx2"))]
    #[target_feature(enable = "avx2")]
    unsafe fn x4_avx2(&self, m: [&[u8]; 4]) -> [u64; 4] {
        use std::arch::x86_64::*;
        // the message words, word j of every lane in w[j]
        let mut w = [[0u64; 4]; 16];
        for (lane, msg) in m.iter().enumerate() {
            let mut blk = [0u8; 128];
            blk[..msg.len()].copy_from_slice(msg);
            for (j, x) in w.iter_mut().enumerate() {
                x[lane] = u64::from_le_bytes(blk[8 * j..8 * j + 8].try_into().unwrap());
            }
        }
        let mw: [__m256i; 16] = core::array::from_fn(|j| _mm256_loadu_si256(w[j].as_ptr() as *const __m256i));
        let t0: u64 = if self.keyed { 128 } else { 0 };
        let mut v: [__m256i; 16] = core::array::from_fn(|i| {
            if i < 8 {
                _mm256_set1_epi64x(self.h[i] as i64)
            } else {
                _mm256_set1_epi64x(B2_IV[i - 8] as i64)
            }
        });
        let tl = _mm256_set_epi64x(
            (t0 + m[3].len() as u64) as i64,
            (t0 + m[2].len() as u64) as i64,
            (t0 + m[1].len() as u64) as i64,
            (t0 + m[0].len() as u64) as i64,
        );
        v[12] = _mm256_xor_si256(v[12], tl);
        v[14] = _mm256_xor_si256(v[14], _mm256_set1_epi64x(-1));
        let r24 = _mm256_setr_epi8(3, 4, 5, 6, 7, 0, 1, 2, 11, 12, 13, 14, 15, 8, 9, 10, 3, 4, 5, 6, 7, 0, 1, 2, 11, 12, 13, 14, 15, 8, 9, 10);
        let r16 = _mm256_setr_epi8(2, 3, 4, 5, 6, 7, 0, 1, 10, 11, 12, 13, 14, 15, 8, 9, 2, 3, 4, 5, 6, 7, 0, 1, 10, 11, 12, 13, 14, 15, 8, 9);
        macro_rules! g {
            ($a:expr, $b:expr, $c:expr, $d:expr, $x:expr, $y:expr) => {
                v[$a] = _mm256_add_epi64(_mm256_add_epi64(v[$a], v[$b]), $x);
                v[$d] = _mm256_shuffle_epi32(_mm256_xor_si256(v[$d], v[$a]), 0xB1);
                v[$c] = _mm256_add_epi64(v[$c], v[$d]);
                v[$b] = _mm256_shuffle_epi8(_mm256_xor_si256(v[$b], v[$c]), r24);
                v[$a] = _mm256_add_epi64(_mm256_add_epi64(v[$a], v[$b]), $y);
                v[$d] = _mm256_shuffle_epi8(_mm256_xor_si256(v[$d], v[$a]), r16);
                v[$c] = _mm256_add_epi64(v[$c], v[$d]);
                let x = _mm256_xor_si256(v[$b], v[$c]);
                v[$b] = _mm256_or_si256(_mm256_srli_epi64(x, 63), _mm256_add_epi64(x, x));
            };
        }
        for s in SIGMA.iter() {
            g!(0, 4, 8, 12, mw[s[0]], mw[s[1]]);
            g!(1, 5, 9, 13, mw[s[2]], mw[s[3]]);
            g!(2, 6, 10, 14, mw[s[4]], mw[s[5]]);
            g!(3, 7, 11, 15, mw[s[6]], mw[s[7]]);
            g!(0, 5, 10, 15, mw[s[8]], mw[s[9]]);
            g!(1, 6, 11, 12, mw[s[10]], mw[s[11]]);
            g!(2, 7, 8, 13, mw[s[12]], mw[s[13]]);
            g!(3, 4, 9, 14, mw[s[14]], mw[s[15]]);
        }
        let r = _mm256_xor_si256(_mm256_set1_epi64x(self.h[0] as i64), _mm256_xor_si256(v[0], v[8]));
        let mut out = [0u64; 4];
        _mm256_storeu_si256(out.as_mut_ptr() as *mut __m256i, r);
        out
    }
}

// ----------------------------------------------------------------------------- CRC-32
static CRC_TABLES: std::sync::OnceLock<Box<[[u32; 256]; 8]>> = std::sync::OnceLock::new();

fn crc_tables() -> &'static [[u32; 256]; 8] {
    CRC_TABLES.get_or_init(|| {
        let mut t = Box::new([[0u32; 256]; 8]);
        for i in 0..256u32 {
            let mut c = i;
            for _ in 0..8 {
                c = if c & 1 != 0 { 0xEDB88320 ^ (c >> 1) } else { c >> 1 };
            }
            t[0][i as usize] = c;
        }
        for i in 0..256 {
            for k in 1..8 {
                let p = t[k - 1][i];
                t[k][i] = (p >> 8) ^ t[0][(p & 0xff) as usize];
            }
        }
        t
    })
}

/// CRC-32 (IEEE 802.3, as gzip), continued from `crc` (0 to start). 5.10: by carry-less
/// multiplication (folding four 128-bit lanes, then a Barrett reduction; Intel's "Fast CRC
/// Computation for Generic Polynomials Using PCLMULQDQ", in its bit-reflected form) when the engine
/// is built for a CPU with PCLMULQDQ and SSE4.1 (setup.sh's target-cpu=native), for 64 bytes and
/// more; the tables otherwise. The same value either way (tests `clmul_crc_equals_table_crc`).
pub fn crc32(crc: u32, data: &[u8]) -> u32 {
    #[cfg(all(target_arch = "x86_64", target_feature = "pclmulqdq", target_feature = "sse4.1"))]
    {
        if data.len() >= 64 {
            // SAFETY: the engine is built for these features (cfg above)
            return unsafe { crc32_clmul(crc, data) };
        }
    }
    crc32_table(crc, data)
}

/// The constants of the bit-reflected CRC-32 folding: x^(4*128+32), x^(4*128-32) mod P (fold by
/// four), x^(128+32), x^(128-32) (fold by one), x^64 (to 64 bits), P and floor(x^64 / P) (Barrett),
/// each bit-reflected and shifted as the reflected algorithm takes them.
#[cfg(all(target_arch = "x86_64", target_feature = "pclmulqdq", target_feature = "sse4.1"))]
mod clmul {
    pub const K1: i64 = 0x1_5444_2bd4;
    pub const K2: i64 = 0x1_c6e4_1596;
    pub const K3: i64 = 0x1_7519_97d0;
    pub const K4: i64 = 0x0_ccaa_009e;
    pub const K5: i64 = 0x1_63cd_6124;
    pub const P_X: i64 = 0x1_db71_0641;
    pub const U_PRIME: i64 = 0x1_f701_1641;
}

#[cfg(all(target_arch = "x86_64", target_feature = "pclmulqdq", target_feature = "sse4.1"))]
#[target_feature(enable = "pclmulqdq", enable = "sse4.1")]
unsafe fn crc32_clmul(crc: u32, data: &[u8]) -> u32 {
    use clmul::*;
    use std::arch::x86_64::*;
    debug_assert!(data.len() >= 64);
    #[inline(always)]
    unsafe fn fold(a: __m128i, b: __m128i, k: __m128i) -> __m128i {
        _mm_xor_si128(_mm_xor_si128(b, _mm_clmulepi64_si128(a, k, 0x00)), _mm_clmulepi64_si128(a, k, 0x11))
    }
    let mut p = data.as_ptr();
    let mut n = data.len();
    let ld = |p: *const u8| _mm_loadu_si128(p as *const __m128i);
    let mut x3 = ld(p);
    let mut x2 = ld(p.add(16));
    let mut x1 = ld(p.add(32));
    let mut x0 = ld(p.add(48));
    p = p.add(64);
    n -= 64;
    x3 = _mm_xor_si128(x3, _mm_cvtsi32_si128(!crc as i32));
    let k1k2 = _mm_set_epi64x(K2, K1);
    while n >= 64 {
        x3 = fold(x3, ld(p), k1k2);
        x2 = fold(x2, ld(p.add(16)), k1k2);
        x1 = fold(x1, ld(p.add(32)), k1k2);
        x0 = fold(x0, ld(p.add(48)), k1k2);
        p = p.add(64);
        n -= 64;
    }
    let k3k4 = _mm_set_epi64x(K4, K3);
    let mut x = fold(x3, x2, k3k4);
    x = fold(x, x1, k3k4);
    x = fold(x, x0, k3k4);
    while n >= 16 {
        x = fold(x, ld(p), k3k4);
        p = p.add(16);
        n -= 16;
    }
    // 128 bits to 64, then Barrett to 32
    let x = _mm_xor_si128(_mm_clmulepi64_si128(x, k3k4, 0x10), _mm_srli_si128(x, 8));
    let lo32 = _mm_set_epi32(0, 0, 0, !0);
    let x = _mm_xor_si128(_mm_clmulepi64_si128(_mm_and_si128(x, lo32), _mm_set_epi64x(0, K5), 0x00), _mm_srli_si128(x, 4));
    let pu = _mm_set_epi64x(U_PRIME, P_X);
    let t1 = _mm_clmulepi64_si128(_mm_and_si128(x, lo32), pu, 0x10);
    let t2 = _mm_clmulepi64_si128(_mm_and_si128(t1, lo32), pu, 0x00);
    let c = _mm_extract_epi32(_mm_xor_si128(x, t2), 1) as u32;
    let rest = std::slice::from_raw_parts(p, n);
    crc32_table(!c, rest)
}

/// CRC-32 by eight tables (slicing by 8), continued from `crc`.
pub fn crc32_table(crc: u32, data: &[u8]) -> u32 {
    let t = crc_tables();
    let mut c = !crc;
    let mut d = data;
    while d.len() >= 8 {
        let lo = c ^ u32::from_le_bytes([d[0], d[1], d[2], d[3]]);
        let hi = u32::from_le_bytes([d[4], d[5], d[6], d[7]]);
        c = t[7][(lo & 0xff) as usize]
            ^ t[6][((lo >> 8) & 0xff) as usize]
            ^ t[5][((lo >> 16) & 0xff) as usize]
            ^ t[4][(lo >> 24) as usize]
            ^ t[3][(hi & 0xff) as usize]
            ^ t[2][((hi >> 8) & 0xff) as usize]
            ^ t[1][((hi >> 16) & 0xff) as usize]
            ^ t[0][(hi >> 24) as usize];
        d = &d[8..];
    }
    for &b in d {
        c = t[0][((c ^ b as u32) & 0xff) as usize] ^ (c >> 8);
    }
    !c
}

// ----------------------------------------------------------------------------- minimap2 and mixers
/// minimap2's invertible integer hash of a 2k-bit k-mer (sketch.c `hash64`): the order in which it
/// picks minimizers, and the key its index stores.
#[inline(always)]
pub fn mm_hash64(key: u64, mask: u64) -> u64 {
    let mut key = (!key).wrapping_add(key << 21) & mask;
    key ^= key >> 24;
    key = (key.wrapping_add(key << 3)).wrapping_add(key << 8) & mask;
    key ^= key >> 14;
    key = (key.wrapping_add(key << 2)).wrapping_add(key << 4) & mask;
    key ^= key >> 28;
    key = key.wrapping_add(key << 31) & mask;
    key
}

/// A fast 32-bit fingerprint of a read name (per pair ordinal, to check that two files hold the
/// same pairs in the same order): eight bytes at a time through `mix64`, with the length.
#[inline]
pub fn name_fp(name: &[u8]) -> u32 {
    let mut h: u64 = 0x9E37_79B9_7F4A_7C15 ^ name.len() as u64;
    let mut c = name.chunks_exact(8);
    for w in &mut c {
        h = mix64(h ^ u64::from_le_bytes(w.try_into().unwrap()));
    }
    let r = c.remainder();
    if !r.is_empty() {
        let mut b = [0u8; 8];
        b[..r.len()].copy_from_slice(r);
        h = mix64(h ^ u64::from_le_bytes(b) ^ 0xff00_0000_0000_0000);
    }
    (mix64(h) >> 32) as u32
}

/// SplitMix64's finalizer: a bijective 64-bit mixer (tile boundaries, prefilters).
#[inline(always)]
pub fn mix64(mut z: u64) -> u64 {
    z = (z ^ (z >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94d049bb133111eb);
    z ^ (z >> 31)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// 5.10: CRC-32 by carry-less multiplication equals the tables' on every length from 0 to
    /// 1,500 at every alignment within 16 bytes, on long buffers, continued from earlier values,
    /// and on the check value of "123456789".
    #[test]
    fn clmul_crc_equals_table_crc() {
        assert_eq!(crc32(0, b"123456789"), 0xCBF4_3926);
        assert_eq!(crc32_table(0, b"123456789"), 0xCBF4_3926);
        let mut s = 0x9E37_79B9_7F4A_7C15u64;
        let mut buf = vec![0u8; 70_000];
        for b in buf.iter_mut() {
            s ^= s << 13;
            s ^= s >> 7;
            s ^= s << 17;
            *b = s as u8;
        }
        for off in 0..16 {
            for len in 0..1500 {
                let d = &buf[off..off + len];
                assert_eq!(crc32(0, d), crc32_table(0, d), "off {} len {}", off, len);
                assert_eq!(crc32(0x1234_5678, d), crc32_table(0x1234_5678, d), "off {} len {} (continued)", off, len);
            }
        }
        for len in [4096usize, 65_280, 65_536, 69_999] {
            assert_eq!(crc32(0, &buf[..len]), crc32_table(0, &buf[..len]));
            let (a, b) = buf[..len].split_at(len / 3);
            assert_eq!(crc32(crc32(0, a), b), crc32_table(0, &buf[..len]));
        }
        let zeros = vec![0u8; 100_000];
        assert_eq!(crc32(0, &zeros), crc32_table(0, &zeros));
        let ones = vec![0xffu8; 100_001];
        assert_eq!(crc32(0, &ones), crc32_table(0, &ones));
    }
    use crate::util::to_hex;

    #[test]
    fn sha256_vectors() {
        assert_eq!(to_hex(&sha256(b"abc")), "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad");
        assert_eq!(to_hex(&sha256(b"")), "e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855");
        let long = vec![b'a'; 1_000_000];
        let mut h = Sha256::new();
        for c in long.chunks(777) {
            h.update(c);
        }
        assert_eq!(h.hex(), "cdc76e5c9914fb9281a1c7e284d73e67f1809a48a497200e046d39ccc7112cd0");
    }

    #[test]
    fn sha_ni_equals_plain() {
        // the CPU's SHA instructions (where this machine has them) and the plain code: the same
        // state after the same blocks, and the same digest of messages of every length around
        // one, two and three blocks, fed whole and in pieces
        fn plain(data: &[u8]) -> [u8; 32] {
            let mut m = data.to_vec();
            m.push(0x80);
            while m.len() % 64 != 56 {
                m.push(0);
            }
            m.extend_from_slice(&((data.len() as u64) * 8).to_be_bytes());
            let mut h = Sha256::new().h;
            for c in m.chunks_exact(64) {
                Sha256::block(&mut h, c);
            }
            let mut out = [0u8; 32];
            for i in 0..8 {
                out[4 * i..4 * i + 4].copy_from_slice(&h[i].to_be_bytes());
            }
            out
        }
        let mut x = 0x9E37_79B9_7F4A_7C15u64;
        let mut data = vec![0u8; 64 * 67 + 13];
        for b in data.iter_mut() {
            x = mix64(x.wrapping_add(0x1234_5678_9ABC_DEF1));
            *b = (x >> 24) as u8;
        }
        let (mut a, mut b) = (Sha256::new().h, Sha256::new().h);
        Sha256::blocks(&mut a, &data[..64 * 67]);
        for c in data[..64 * 67].chunks_exact(64) {
            Sha256::block(&mut b, c);
        }
        assert_eq!(a, b);
        for n in (0..200).chain([64 * 67, 64 * 67 + 13]) {
            let want = plain(&data[..n]);
            assert_eq!(sha256(&data[..n]), want, "length {}", n);
            for piece in [1usize, 7, 63, 64, 65, 130] {
                let mut h = Sha256::new();
                for c in data[..n].chunks(piece) {
                    h.update(c);
                }
                assert_eq!(h.finish(), want, "length {} in pieces of {}", n, piece);
            }
        }
        assert_eq!(to_hex(&plain(b"abc")), "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad");
    }

    #[test]
    fn hash64_x4_equals_hash64() {
        let mut seed = 0x1234_5678_9abc_def0u64;
        let mut rnd = || {
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            seed
        };
        for key in [&b""[..], &b"k"[..], &[7u8; 16][..], &[0xa5u8; 64][..]] {
            let k = B2Key::new(key);
            for round in 0..3000 {
                let ms: Vec<Vec<u8>> = (0..4)
                    .map(|_| {
                        let n = match round % 5 {
                            0 => (rnd() % 129) as usize,
                            1 => 120 + (rnd() % 9) as usize, // the block's end
                            2 => (rnd() % 3) as usize,       // empty ones among them
                            3 => 129 + (rnd() % 200) as usize, // more than a block: one at a time
                            _ => 30 + (rnd() % 40) as usize, // read names
                        };
                        (0..n).map(|_| rnd() as u8).collect()
                    })
                    .collect();
                let got = k.hash64_x4([&ms[0], &ms[1], &ms[2], &ms[3]]);
                for i in 0..4 {
                    assert_eq!(got[i], k.hash64(&ms[i]), "key {} message {:?}", key.len(), ms[i]);
                }
                let refs: Vec<&[u8]> = ms.iter().map(|m| m.as_slice()).collect();
                let mut all = Vec::new();
                k.hash64_all(&refs[..1 + round % 4], &mut all);
                assert_eq!(all, refs[..1 + round % 4].iter().map(|m| k.hash64(m)).collect::<Vec<_>>());
            }
        }
    }

    #[test]
    fn b2key_equals_blake2b() {
        let mut seed = 7u64;
        for len in [0usize, 1, 7, 8, 9, 63, 64, 100, 127, 128, 129, 200, 255, 256, 257, 300] {
            for klen in [0usize, 1, 16, 32, 64] {
                let mut r = |n: usize| -> Vec<u8> {
                    (0..n).map(|_| {
                        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                        (seed >> 56) as u8
                    }).collect()
                };
                let (m, k) = (r(len), r(klen));
                let want = u64::from_le_bytes(blake2b(&m, &k, 8)[..8].try_into().unwrap());
                assert_eq!(B2Key::new(&k).hash64(&m), want, "len {} key {}", len, klen);
                assert_eq!(audit_hash(&k, &m), want);
                if klen == 0 {
                    assert_eq!(name_hash(&m), want);
                }
            }
        }
    }

    #[test]
    fn blake2b_vectors() {
        assert_eq!(
            to_hex(&blake2b(b"abc", &[], 64)),
            "ba80a53f981c4d0d6a2797b69f12f6e94c212f14685ac4b74b12bb6fdbffa2d17d87c5392aab792dc252d5de4533cc9518d38aa8dbf1925ab92386edd4009923"
        );
        assert_eq!(
            to_hex(&blake2b(b"", &[], 64)),
            "786a02f742015903c6c6fd852552d272912f4740e15847618a86e217f71f5419d25e1031afee585313896444934eb04b903a685b1448b755d56f701afe9be2ce"
        );
        // RFC 7693 / reference keyed vector: key 00..3f, message 00..fe (255 bytes), last vector
        let key: Vec<u8> = (0..64).collect();
        let msg: Vec<u8> = (0..255).collect();
        assert_eq!(
            to_hex(&blake2b(&msg, &key, 64)),
            "142709d62e28fcccd0af97fad0f8465b971e82201dc51070faa0372aa43e92484be1c1e73ba10906d5d1853db6a4106e0a7bf9800d373d6dee2d46d62ef2a461"
        );
        assert_eq!(
            to_hex(&blake2b(&[], &key, 64)),
            "10ebb67700b1868efb4417987acf4690ae9d972fb7a590c2f02871799aaa4786b5e996e8f0f4eb981fc214b005f42d2ff4233499391653df7aefcbc13fc51568"
        );
    }

    #[test]
    fn crc_vector() {
        assert_eq!(crc32(0, b"123456789"), 0xCBF43926);
        let a = crc32(0, b"12345");
        assert_eq!(crc32(a, b"6789"), 0xCBF43926);
    }

    #[test]
    fn hash64_is_a_bijection_on_small_k() {
        let k = 6;
        let mask = (1u64 << (2 * k)) - 1;
        let mut seen = vec![false; 1 << (2 * k)];
        for x in 0..=mask {
            let h = mm_hash64(x, mask);
            assert!(!seen[h as usize]);
            seen[h as usize] = true;
        }
    }
}
