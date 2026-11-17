//! A DEFLATE decoder (RFC 1951) for gzip/BGZF members: stored, fixed and dynamic Huffman blocks,
//! with zlib's validity checks (over-subscribed and incomplete codes, distances before the start,
//! bad lengths). The input of one call is a complete deflate stream held in memory (a BGZF block is
//! at most 64 KiB); the output is appended to `out`.

use crate::util::{Error, Result};

const LEN_BASE: [u16; 29] = [3, 4, 5, 6, 7, 8, 9, 10, 11, 13, 15, 17, 19, 23, 27, 31, 35, 43, 51, 59, 67, 83, 99, 115, 131, 163, 195, 227, 258];
const LEN_EXTRA: [u8; 29] = [0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 2, 2, 2, 2, 3, 3, 3, 3, 4, 4, 4, 4, 5, 5, 5, 5, 0];
const DIST_BASE: [u16; 30] = [
    1, 2, 3, 4, 5, 7, 9, 13, 17, 25, 33, 49, 65, 97, 129, 193, 257, 385, 513, 769, 1025, 1537, 2049, 3073, 4097, 6145, 8193,
    12289, 16385, 24577,
];
const DIST_EXTRA: [u8; 30] = [0, 0, 0, 0, 1, 1, 2, 2, 3, 3, 4, 4, 5, 5, 6, 6, 7, 7, 8, 8, 9, 9, 10, 10, 11, 11, 12, 12, 13, 13];
const CL_ORDER: [usize; 19] = [16, 17, 18, 0, 8, 7, 9, 6, 10, 5, 11, 4, 12, 3, 13, 2, 14, 1, 15];

const FAST: u32 = 11;

fn bad(what: &str) -> Error {
    Error::new(format!("corrupt deflate data: {}", what))
}

struct BitReader<'a> {
    s: &'a [u8],
    pos: usize,
    buf: u64,
    n: u32,
    over: usize, // zero bytes supplied past the end of the input
}

impl<'a> BitReader<'a> {
    #[inline(always)]
    fn refill(&mut self) {
        if self.pos + 8 <= self.s.len() {
            let w = u64::from_le_bytes(self.s[self.pos..self.pos + 8].try_into().unwrap());
            self.buf |= w << self.n;
            self.pos += ((63 - self.n) >> 3) as usize;
            self.n |= 56;
        } else {
            while self.n <= 56 {
                let b = if self.pos < self.s.len() {
                    let b = self.s[self.pos];
                    self.pos += 1;
                    b
                } else {
                    self.over += 1;
                    0
                };
                self.buf |= (b as u64) << self.n;
                self.n += 8;
            }
        }
    }

    #[inline(always)]
    fn bits(&mut self, k: u32) -> u32 {
        if self.n < k {
            self.refill();
        }
        let v = (self.buf & ((1u64 << k) - 1)) as u32;
        self.buf >>= k;
        self.n -= k;
        v
    }

    /// Discard to a byte boundary; returns the position of the next unread input byte.
    fn align(&mut self) -> usize {
        let drop = self.n & 7;
        self.buf >>= drop;
        self.n -= drop;
        // bytes held in the buffer go back to the input
        let held = (self.n / 8) as usize;
        let p = self.pos + self.over - held;
        self.buf = 0;
        self.n = 0;
        self.over = 0;
        self.pos = p.min(self.s.len());
        p
    }

    fn consumed(&self) -> usize {
        self.pos + self.over - (self.n / 8) as usize
    }
}

/// A canonical Huffman code: a FAST-bit lookup table for short codes, and per-length counts and
/// sorted symbols for the rest (decoded bit by bit, as puff.c does).
struct Huff {
    fast: Vec<u16>, // sym << 4 | len, 0 = not in the table
    count: [u16; 16],
    syms: Vec<u16>,
    empty: bool,
}

/// zlib's checks of a code's lengths, as `Huff::build` makes them: not over-subscribed, and complete
/// unless it is empty or (when allowed) a single code of length 1.
fn check_lengths(lens: &[u8], allow_incomplete_single: bool, check: bool) -> Result<()> {
    let mut count = [0u16; 16];
    for &l in lens {
        count[l as usize] += 1;
    }
    count[0] = 0;
    let used: u32 = count.iter().map(|&c| c as u32).sum();
    let mut left: i32 = 1;
    for len in 1..16 {
        left <<= 1;
        left -= count[len] as i32;
        if left < 0 {
            return Err(bad("over-subscribed code"));
        }
    }
    let max_len = (1..16).rev().find(|&l| count[l] > 0).unwrap_or(0);
    if check && left > 0 && used > 0 && !(allow_incomplete_single && max_len == 1) {
        return Err(bad("incomplete code"));
    }
    Ok(())
}

impl Huff {
    fn new(lens: &[u8], allow_incomplete_single: bool) -> Result<Huff> {
        Self::build(lens, allow_incomplete_single, true)
    }

    fn build(lens: &[u8], allow_incomplete_single: bool, check: bool) -> Result<Huff> {
        let mut count = [0u16; 16];
        for &l in lens {
            count[l as usize] += 1;
        }
        count[0] = 0;
        let used: u32 = count.iter().map(|&c| c as u32).sum();
        let mut left: i32 = 1;
        for len in 1..16 {
            left <<= 1;
            left -= count[len] as i32;
            if left < 0 {
                return Err(bad("over-subscribed code"));
            }
        }
        let max_len = (1..16).rev().find(|&l| count[l] > 0).unwrap_or(0);
        if check && left > 0 && used > 0 && !(allow_incomplete_single && max_len == 1) {
            return Err(bad("incomplete code"));
        }
        let mut offs = [0u16; 16];
        for len in 1..15 {
            offs[len + 1] = offs[len] + count[len];
        }
        let mut syms = vec![0u16; used as usize];
        for (s, &l) in lens.iter().enumerate() {
            if l != 0 {
                syms[offs[l as usize] as usize] = s as u16;
                offs[l as usize] += 1;
            }
        }
        // fast table: canonical codes, bit-reversed (deflate sends Huffman codes MSB first)
        let mut fast = vec![0u16; 1 << FAST];
        let mut code: u32 = 0;
        let mut idx = 0usize;
        for len in 1..=15u32 {
            for _ in 0..count[len as usize] {
                if len <= FAST {
                    let rev = code.reverse_bits() >> (32 - len);
                    let e = (syms[idx] << 4) | len as u16;
                    let mut i = rev as usize;
                    while i < (1 << FAST) {
                        fast[i] = e;
                        i += 1 << len;
                    }
                }
                code += 1;
                idx += 1;
            }
            code <<= 1;
        }
        Ok(Huff { fast, count, syms, empty: used == 0 })
    }

    #[inline(always)]
    fn decode(&self, br: &mut BitReader) -> Result<u16> {
        if br.n < 15 {
            br.refill();
        }
        let e = self.fast[(br.buf & ((1 << FAST) - 1)) as usize];
        if e != 0 {
            let l = (e & 15) as u32;
            br.buf >>= l;
            br.n -= l;
            return Ok(e >> 4);
        }
        self.slow(br)
    }

    #[cold]
    fn slow(&self, br: &mut BitReader) -> Result<u16> {
        if self.empty {
            return Err(bad("a symbol of an empty code"));
        }
        let (mut code, mut first, mut index): (i32, i32, i32) = (0, 0, 0);
        for len in 1..16 {
            code |= br.bits(1) as i32;
            let count = self.count[len] as i32;
            if code - first < count {
                return Ok(self.syms[(index + code - first) as usize]);
            }
            index += count;
            first += count;
            first <<= 1;
            code <<= 1;
        }
        Err(bad("invalid Huffman code"))
    }
}

fn fixed_tables() -> (Huff, Huff) {
    let mut l = [0u8; 288];
    for (i, x) in l.iter_mut().enumerate() {
        *x = match i {
            0..=143 => 8,
            144..=255 => 9,
            256..=279 => 7,
            _ => 8,
        };
    }
    let d = [5u8; 30];
    // the fixed distance code has 30 codes of length 5 (incomplete by design, RFC 1951 3.2.6)
    (Huff::new(&l, false).unwrap(), Huff::build(&d, true, false).unwrap())
}

static FIXED: std::sync::OnceLock<(Huff, Huff)> = std::sync::OnceLock::new();

#[inline(always)]
fn copy_match(out: &mut Vec<u8>, dist: usize, len: usize) {
    let start = out.len() - dist;
    if dist >= len {
        out.extend_from_within(start..start + len);
    } else if dist == 1 {
        let b = out[start];
        out.resize(out.len() + len, b);
    } else {
        let mut copied = 0;
        while copied < len {
            let avail = dist + copied;
            let chunk = (len - copied).min(avail);
            out.extend_from_within(start..start + chunk);
            copied += chunk;
        }
    }
}

/// The 5.6 decoder (a fast table of FAST bits, longer codes bit by bit): the reference the tests
/// hold `inflate` to, output for output and error for error.
pub fn inflate_ref(input: &[u8], out: &mut Vec<u8>, limit: usize) -> Result<usize> {
    let base = out.len();
    let mut br = BitReader { s: input, pos: 0, buf: 0, n: 0, over: 0 };
    loop {
        let last = br.bits(1);
        let kind = br.bits(2);
        match kind {
            0 => {
                let p = br.align();
                if p + 4 > input.len() {
                    return Err(bad("truncated stored block"));
                }
                let len = u16::from_le_bytes([input[p], input[p + 1]]) as usize;
                let nlen = u16::from_le_bytes([input[p + 2], input[p + 3]]) as usize;
                if len != (!nlen & 0xffff) {
                    return Err(bad("stored block length check"));
                }
                if p + 4 + len > input.len() {
                    return Err(bad("truncated stored block"));
                }
                if out.len() - base + len > limit {
                    return Err(bad("output larger than declared"));
                }
                out.extend_from_slice(&input[p + 4..p + 4 + len]);
                br.pos = p + 4 + len;
            }
            1 | 2 => {
                let dyn_tables;
                let (lit, dist): (&Huff, &Huff) = if kind == 1 {
                    let f = FIXED.get_or_init(fixed_tables);
                    (&f.0, &f.1)
                } else {
                    dyn_tables = read_dynamic(&mut br)?;
                    (&dyn_tables.0, &dyn_tables.1)
                };
                loop {
                    let sym = lit.decode(&mut br)? as usize;
                    if sym < 256 {
                        // 5.10: checked per literal (a stream that never ends its block would fill
                        // memory with literals before the end-of-block check)
                        if out.len() - base >= limit {
                            return Err(bad("output larger than declared"));
                        }
                        out.push(sym as u8);
                        continue;
                    }
                    if sym == 256 {
                        break;
                    }
                    let s = sym - 257;
                    if s >= 29 {
                        return Err(bad("invalid length symbol"));
                    }
                    let len = LEN_BASE[s] as usize + br.bits(LEN_EXTRA[s] as u32) as usize;
                    let ds = dist.decode(&mut br)? as usize;
                    if ds >= 30 {
                        return Err(bad("invalid distance symbol"));
                    }
                    let d = DIST_BASE[ds] as usize + br.bits(DIST_EXTRA[ds] as u32) as usize;
                    if d > out.len() - base {
                        return Err(bad("distance too far back"));
                    }
                    copy_match(out, d, len);
                    if out.len() - base > limit {
                        return Err(bad("output larger than declared"));
                    }
                }
                if out.len() - base > limit {
                    return Err(bad("output larger than declared"));
                }
            }
            _ => return Err(bad("invalid block type")),
        }
        if br.over > 0 && br.consumed() > input.len() {
            return Err(bad("truncated stream"));
        }
        if last == 1 {
            break;
        }
    }
    let used = br.consumed();
    if used > input.len() {
        return Err(bad("truncated stream"));
    }
    Ok(used)
}


// ----------------------------------------------------------------------------- the 5.10 decoder
//
// Two-level tables: a main table indexed by the next `bits` bits of the stream (codes are sent
// least significant bit first, so a code's index is its bit-reversed value), and for codes longer
// than `bits`, subtables indexed by the bits after them. An entry is a u32: bits 0-4 the bits it
// consumes (0: no code is there: an invalid code), bits 5-7 its kind, bits 8-12 the extra bits that
// follow the code (lengths, distances) or a subtable's index bits, bits 16-31 its value (a literal,
// a base length or distance, a subtable's start). The output goes into the reserved capacity of
// `out`, the declared length checked before every write; a match copies 8 bytes at a time when its
// distance is at least 8 (each word read lies before the words written), so up to 7 bytes past its
// end are written into the reserved slack and overwritten after.

const E_LIT: u32 = 0 << 5; // literal (litlen) or distance (dist)
const E_LEN: u32 = 1 << 5;
const E_EOB: u32 = 2 << 5;
const E_LINK: u32 = 3 << 5;
const E_BAD: u32 = 4 << 5; // a symbol a valid stream never sends (lengths 286, 287; distances 30, 31)
const E_KIND: u32 = 7 << 5;
const LBITS: u32 = 11;
const DBITS: u32 = 9;
const SLACK: usize = 32;
const UNUSED: u32 = E_BAD | 1;

/// Copy a match of `len` bytes from `dv` bytes back to `op` (5.10): 16 or 8 bytes at a time when
/// the source is that far back, one byte broadcast for dv = 1, and for 2 <= dv < 8 the first 8
/// bytes one at a time and the rest 8 at a time from the multiple of dv at or above 8 (the output
/// repeats with period dv, so that is the same byte). Writes up to 15 bytes past op + len.
///
/// SAFETY: 1 <= dv <= op (bytes [op - dv, op) written), and op + len + 15 within the allocation.
#[inline(always)]
unsafe fn copy_match_raw(ptr: *mut u8, op: usize, dv: usize, len: usize) {
    let dst = ptr.add(op);
    let src = ptr.add(op - dv);
    if dv >= 16 {
        let mut k = 0usize;
        while k < len {
            (dst.add(k) as *mut u128).write_unaligned((src.add(k) as *const u128).read_unaligned());
            k += 16;
        }
    } else if dv >= 8 {
        let mut k = 0usize;
        while k < len {
            (dst.add(k) as *mut u64).write_unaligned((src.add(k) as *const u64).read_unaligned());
            k += 8;
        }
    } else if dv == 1 {
        let v = (*src as u64).wrapping_mul(0x0101_0101_0101_0101);
        let mut k = 0usize;
        while k < len {
            (dst.add(k) as *mut u64).write_unaligned(v);
            k += 8;
        }
    } else {
        let first = if len < 8 { len } else { 8 };
        for k in 0..first {
            *dst.add(k) = *src.add(k);
        }
        if len > 8 {
            let d2 = dv * ((8 + dv - 1) / dv);
            let mut k = 8usize;
            while k < len {
                (dst.add(k) as *mut u64).write_unaligned((dst.add(k - d2) as *const u64).read_unaligned());
                k += 8;
            }
        }
    }
}

/// A two-level decoding table of the code with lengths `lens` (checked as zlib does), each
/// symbol's entry from `entry_of` (kind, extra bits, value; the bits it consumes are added here).
fn build_table(lens: &[u8], bits: u32, entry_of: &dyn Fn(usize) -> u32) -> Vec<u32> {
    let mut count = [0u32; 16];
    for &l in lens {
        count[l as usize] += 1;
    }
    count[0] = 0;
    let mut next = [0u32; 16];
    let mut code = 0u32;
    for l in 1..16 {
        code = (code + count[l - 1]) << 1;
        next[l] = code;
    }
    let size = 1usize << bits;
    // 5.10: an entry no code reaches (an incomplete code) is E_BAD consuming one bit: a stream that
    // sends it is refused like one that sends a symbol it may not, and no entry consumes nothing
    let mut t = vec![UNUSED; size];
    let mut codes = vec![0u32; lens.len()];
    let mut maxl = vec![0u32; size];
    for (s, &l) in lens.iter().enumerate() {
        let l = l as u32;
        if l == 0 {
            continue;
        }
        let c = next[l as usize];
        next[l as usize] += 1;
        let rev = c.reverse_bits() >> (32 - l);
        codes[s] = rev;
        if l <= bits {
            let e = entry_of(s) | l;
            let mut i = rev as usize;
            while i < size {
                t[i] = e;
                i += 1 << l;
            }
        } else {
            let p = (rev as usize) & (size - 1);
            maxl[p] = maxl[p].max(l);
        }
    }
    for p in 0..size {
        if maxl[p] > 0 {
            let sb = maxl[p] - bits;
            let start = t.len();
            t.resize(start + (1usize << sb), UNUSED);
            t[p] = E_LINK | (sb << 8) | ((start as u32) << 16) | bits;
        }
    }
    for (s, &l) in lens.iter().enumerate() {
        let l = l as u32;
        if l <= bits {
            continue;
        }
        let rev = codes[s];
        let link = t[(rev as usize) & (size - 1)];
        let sb = (link >> 8) & 31;
        let start = (link >> 16) as usize;
        let e = entry_of(s) | (l - bits);
        let mut i = (rev >> bits) as usize;
        while i < (1usize << sb) {
            t[start + i] = e;
            i += 1 << (l - bits);
        }
    }
    t
}

fn litlen_entry(s: usize) -> u32 {
    match s {
        0..=255 => E_LIT | ((s as u32) << 16),
        256 => E_EOB,
        257..=285 => E_LEN | ((LEN_EXTRA[s - 257] as u32) << 8) | ((LEN_BASE[s - 257] as u32) << 16),
        _ => E_BAD,
    }
}

fn dist_entry(s: usize) -> u32 {
    if s < 30 {
        E_LIT | ((DIST_EXTRA[s] as u32) << 8) | ((DIST_BASE[s] as u32) << 16)
    } else {
        E_BAD
    }
}

struct Tables {
    lit: Vec<u32>,
    dist: Vec<u32>,
}

fn fixed_tables2() -> Tables {
    let mut l = [0u8; 288];
    for (i, x) in l.iter_mut().enumerate() {
        *x = match i {
            0..=143 => 8,
            144..=255 => 9,
            256..=279 => 7,
            _ => 8,
        };
    }
    Tables { lit: build_table(&l, LBITS, &litlen_entry), dist: build_table(&[5u8; 30], DBITS, &dist_entry) }
}

static FIXED2: std::sync::OnceLock<Tables> = std::sync::OnceLock::new();

/// The code-length code and the two codes of a dynamic block (RFC 1951 3.2.7), checked as zlib
/// checks them (as `read_dynamic` does).
fn read_dynamic2(br: &mut BitReader) -> Result<Tables> {
    let nlen = br.bits(5) as usize + 257;
    let ndist = br.bits(5) as usize + 1;
    let ncode = br.bits(4) as usize + 4;
    if nlen > 286 || ndist > 30 {
        return Err(bad("too many length or distance symbols"));
    }
    let mut cl = [0u8; 19];
    for &i in CL_ORDER.iter().take(ncode) {
        cl[i] = br.bits(3) as u8;
    }
    let clh = Huff::new(&cl, false)?;
    let mut lens = [0u8; 286 + 30];
    let total = nlen + ndist;
    let mut i = 0;
    while i < total {
        let sym = clh.decode(br)?;
        if sym < 16 {
            lens[i] = sym as u8;
            i += 1;
        } else {
            let (val, rep) = match sym {
                16 => {
                    if i == 0 {
                        return Err(bad("repeat with no first length"));
                    }
                    (lens[i - 1], 3 + br.bits(2) as usize)
                }
                17 => (0, 3 + br.bits(3) as usize),
                _ => (0, 11 + br.bits(7) as usize),
            };
            if i + rep > total {
                return Err(bad("too many lengths"));
            }
            for x in lens.iter_mut().skip(i).take(rep) {
                *x = val;
            }
            i += rep;
        }
    }
    if lens[256] == 0 {
        return Err(bad("no end-of-block code"));
    }
    check_lengths(&lens[..nlen], true, true)?;
    check_lengths(&lens[nlen..total], true, true)?;
    Ok(Tables { lit: build_table(&lens[..nlen], LBITS, &litlen_entry), dist: build_table(&lens[nlen..total], DBITS, &dist_entry) })
}

/// Inflate one complete deflate stream from `input`, appending to `out` (at most `limit` bytes of
/// output). Returns the number of input bytes the stream used. The same output as `inflate_ref`, and
/// an error for every stream it refuses (tests `fast_inflate_equals_reference`).
pub fn inflate(input: &[u8], out: &mut Vec<u8>, limit: usize) -> Result<usize> {
    let base = out.len();
    out.reserve(limit + SLACK);
    let end = base + limit; // the output may not pass this
    let ptr = out.as_mut_ptr();
    let mut op = base;
    let mut br = BitReader { s: input, pos: 0, buf: 0, n: 0, over: 0 };
    let r = (|| -> Result<()> {
        loop {
            let last = br.bits(1);
            let kind = br.bits(2);
            match kind {
                0 => {
                    let p = br.align();
                    if p + 4 > input.len() {
                        return Err(bad("truncated stored block"));
                    }
                    let len = u16::from_le_bytes([input[p], input[p + 1]]) as usize;
                    let nlen = u16::from_le_bytes([input[p + 2], input[p + 3]]) as usize;
                    if len != (!nlen & 0xffff) {
                        return Err(bad("stored block length check"));
                    }
                    if p + 4 + len > input.len() {
                        return Err(bad("truncated stored block"));
                    }
                    if op + len > end {
                        return Err(bad("output larger than declared"));
                    }
                    // SAFETY: op + len <= end <= the reserved capacity; the source is the input
                    unsafe { std::ptr::copy_nonoverlapping(input.as_ptr().add(p + 4), ptr.add(op), len) };
                    op += len;
                    br.pos = p + 4 + len;
                }
                1 | 2 => {
                    let dyn_t;
                    let t: &Tables = if kind == 1 {
                        FIXED2.get_or_init(fixed_tables2)
                    } else {
                        dyn_t = read_dynamic2(&mut br)?;
                        &dyn_t
                    };
                    let (lit, dist) = (&t.lit[..], &t.dist[..]);
                    let inp = input.as_ptr();
                    let ilen = input.len();
                    'block: loop {
                        // 5.10, the fast loop: while 8 input bytes can be read at pos and the output
                        // has room for the longest match, no bounds checks: one refill (at least 56
                        // bits) per iteration, which holds a length and distance with their extra
                        // bits (at most 48) or up to three literals (at most 15 + 11 + 11)
                        while br.pos + 8 <= ilen && op + 258 <= end {
                            // SAFETY: pos + 8 <= input.len()
                            let w = u64::from_le(unsafe { (inp.add(br.pos) as *const u64).read_unaligned() });
                            br.buf |= w << br.n;
                            br.pos += ((63 - br.n) >> 3) as usize;
                            br.n |= 56;
                            let mut e = lit[(br.buf & ((1 << LBITS) - 1)) as usize];
                            if e & E_KIND == E_LINK {
                                br.buf >>= LBITS;
                                br.n -= LBITS;
                                e = lit[((e >> 16) + (br.buf as u32 & ((1u32 << ((e >> 8) & 31)) - 1))) as usize];
                            }
                            let l = e & 31;
                            br.buf >>= l;
                            br.n -= l;
                            let kind = e & E_KIND;
                            if kind == E_LIT {
                                // SAFETY: op + 3 <= op + 258 <= end <= the reserved capacity
                                unsafe { *ptr.add(op) = (e >> 16) as u8 };
                                op += 1;
                                // two more literals of the main table, if they come (n >= 41 here)
                                let e2 = lit[(br.buf & ((1 << LBITS) - 1)) as usize];
                                if e2 & E_KIND == E_LIT {
                                    let l2 = e2 & 31;
                                    br.buf >>= l2;
                                    br.n -= l2;
                                    unsafe { *ptr.add(op) = (e2 >> 16) as u8 };
                                    op += 1;
                                    let e3 = lit[(br.buf & ((1 << LBITS) - 1)) as usize];
                                    if e3 & E_KIND == E_LIT {
                                        let l3 = e3 & 31;
                                        br.buf >>= l3;
                                        br.n -= l3;
                                        unsafe { *ptr.add(op) = (e3 >> 16) as u8 };
                                        op += 1;
                                    }
                                }
                                continue;
                            }
                            if kind != E_LEN {
                                if kind == E_EOB {
                                    break 'block;
                                }
                                return Err(bad("invalid length symbol"));
                            }
                            let xb = (e >> 8) & 31;
                            let len = (e >> 16) as usize + (br.buf & ((1u64 << xb) - 1)) as usize;
                            br.buf >>= xb;
                            br.n -= xb;
                            let mut d = dist[(br.buf & ((1 << DBITS) - 1)) as usize];
                            if d & E_KIND == E_LINK {
                                br.buf >>= DBITS;
                                br.n -= DBITS;
                                d = dist[((d >> 16) + (br.buf as u32 & ((1u32 << ((d >> 8) & 31)) - 1))) as usize];
                            }
                            if d & E_KIND == E_BAD {
                                return Err(bad("invalid distance symbol"));
                            }
                            let dl = d & 31;
                            br.buf >>= dl;
                            br.n -= dl;
                            let dx = (d >> 8) & 31;
                            let dv = (d >> 16) as usize + (br.buf & ((1u64 << dx) - 1)) as usize;
                            br.buf >>= dx;
                            br.n -= dx;
                            if dv > op - base {
                                return Err(bad("distance too far back"));
                            }
                            // SAFETY: as copy_match_raw states; op + len <= op + 258 <= end
                            unsafe { copy_match_raw(ptr, op, dv, len) };
                            op += len;
                        }
                        // the careful loop: one symbol, every bound checked
                        if br.n < 48 {
                            br.refill();
                        }
                        let mut e = lit[(br.buf & ((1 << LBITS) - 1)) as usize];
                        if e & E_KIND == E_LINK {
                            br.buf >>= LBITS;
                            br.n -= LBITS;
                            e = lit[((e >> 16) + (br.buf as u32 & ((1u32 << ((e >> 8) & 31)) - 1))) as usize];
                        }
                        let l = e & 31;
                        br.buf >>= l;
                        br.n -= l;
                        match e & E_KIND {
                            E_LIT => {
                                if op >= end {
                                    return Err(bad("output larger than declared"));
                                }
                                // SAFETY: op < end <= the reserved capacity
                                unsafe { *ptr.add(op) = (e >> 16) as u8 };
                                op += 1;
                            }
                            E_LEN => {
                                let xb = (e >> 8) & 31;
                                let len = (e >> 16) as usize + (br.buf & ((1u64 << xb) - 1)) as usize;
                                br.buf >>= xb;
                                br.n -= xb;
                                let mut d = dist[(br.buf & ((1 << DBITS) - 1)) as usize];
                                if d & E_KIND == E_LINK {
                                    br.buf >>= DBITS;
                                    br.n -= DBITS;
                                    d = dist[((d >> 16) + (br.buf as u32 & ((1u32 << ((d >> 8) & 31)) - 1))) as usize];
                                }
                                if d & E_KIND == E_BAD {
                                    return Err(bad("invalid distance symbol"));
                                }
                                let dl = d & 31;
                                br.buf >>= dl;
                                br.n -= dl;
                                let dx = (d >> 8) & 31;
                                let dv = (d >> 16) as usize + (br.buf & ((1u64 << dx) - 1)) as usize;
                                br.buf >>= dx;
                                br.n -= dx;
                                if dv > op - base {
                                    return Err(bad("distance too far back"));
                                }
                                if op + len > end {
                                    return Err(bad("output larger than declared"));
                                }
                                // SAFETY: as copy_match_raw states; op + len <= end
                                unsafe { copy_match_raw(ptr, op, dv, len) };
                                op += len;
                            }
                            E_EOB => break 'block,
                            _ => return Err(bad("invalid length symbol")),
                        }
                    }
                }
                _ => return Err(bad("invalid block type")),
            }
            if br.over > 0 && br.consumed() > input.len() {
                return Err(bad("truncated stream"));
            }
            if last == 1 {
                return Ok(());
            }
        }
    })();
    // SAFETY: every byte of [base, op) was written
    unsafe { out.set_len(op) };
    r?;
    let used = br.consumed();
    if used > input.len() {
        return Err(bad("truncated stream"));
    }
    Ok(used)
}

fn read_dynamic(br: &mut BitReader) -> Result<(Huff, Huff)> {
    let nlen = br.bits(5) as usize + 257;
    let ndist = br.bits(5) as usize + 1;
    let ncode = br.bits(4) as usize + 4;
    if nlen > 286 || ndist > 30 {
        return Err(bad("too many length or distance symbols"));
    }
    let mut cl = [0u8; 19];
    for &i in CL_ORDER.iter().take(ncode) {
        cl[i] = br.bits(3) as u8;
    }
    let clh = Huff::new(&cl, false)?;
    let mut lens = vec![0u8; nlen + ndist];
    let mut i = 0;
    while i < nlen + ndist {
        let sym = clh.decode(br)?;
        if sym < 16 {
            lens[i] = sym as u8;
            i += 1;
        } else {
            let (val, rep) = match sym {
                16 => {
                    if i == 0 {
                        return Err(bad("repeat with no first length"));
                    }
                    (lens[i - 1], 3 + br.bits(2) as usize)
                }
                17 => (0, 3 + br.bits(3) as usize),
                _ => (0, 11 + br.bits(7) as usize),
            };
            if i + rep > nlen + ndist {
                return Err(bad("too many lengths"));
            }
            for x in lens.iter_mut().skip(i).take(rep) {
                *x = val;
            }
            i += rep;
        }
    }
    if lens[256] == 0 {
        return Err(bad("no end-of-block code"));
    }
    let lit = Huff::new(&lens[..nlen], true)?;
    let dist = Huff::new(&lens[nlen..], true)?;
    Ok((lit, dist))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn stored_block() {
        let mut raw = vec![0x01u8, 5, 0, 0xfa, 0xff];
        raw.extend_from_slice(b"abcde");
        let mut out = Vec::new();
        let used = inflate(&raw, &mut out, 100).unwrap();
        assert_eq!(out, b"abcde");
        assert_eq!(used, raw.len());
    }

    /// The 5.10 decoder against the 5.6 one: the same output and the same bytes used on every
    /// stream the deflater writes (every level, data with long runs, short periods, random bytes,
    /// lengths up to 64 KiB), on fixed and stored blocks, and on every BGZF member of
    /// $GSQ_INFLATE_FILES (comma-separated, when set); and on 200,000 corrupted streams (bytes flipped,
    /// cut short, a tail of garbage): both succeed with the same output, or both fail.
    #[test]
    fn fast_inflate_equals_reference() {
        fn both(c: &[u8], limit: usize) -> (Option<(Vec<u8>, usize)>, Option<(Vec<u8>, usize)>) {
            let mut a = Vec::new();
            let ra = inflate_ref(c, &mut a, limit).ok().map(|u| (a, u));
            let mut b = vec![7u8, 7, 7]; // appended after existing bytes, as BGZF readers call it
            let rb = inflate(c, &mut b, limit).ok().map(|u| (b[3..].to_vec(), u));
            (ra, rb)
        }
        let mut s = 0x2545F4914F6CDD1Du64;
        let mut rnd = move || {
            s ^= s << 13;
            s ^= s >> 7;
            s ^= s << 17;
            s
        };
        let mut inputs: Vec<Vec<u8>> = Vec::new();
        for n in [0usize, 1, 2, 7, 8, 9, 63, 64, 300, 4096, 30_000, 65_280] {
            inputs.push((0..n).map(|_| rnd() as u8).collect());
            inputs.push((0..n).map(|i| b"ACGTTGCA"[(i / 3) % 8]).collect());
            inputs.push((0..n).map(|i| if (rnd() % 50) == 0 { rnd() as u8 } else { b"IIIII#" [i % 6] }).collect());
            inputs.push(vec![b'F'; n]);
            inputs.push((0..n).map(|i| (i % 7) as u8 + if rnd() % 97 == 0 { 1 } else { 0 }).collect());
        }
        let mut streams: Vec<(Vec<u8>, usize)> = Vec::new();
        let mut enc = crate::deflate::Encoder::new();
        for d in &inputs {
            let mut c = Vec::new();
            enc.deflate(d, &mut c);
            streams.push((c, d.len()));
        }
        // streams of other deflaters (zlib's levels and strategies, written by a script):
        // $GSQ_INFLATE_STREAMS holds u32 compressed length, u32 output length, the stream, ...
        if let Ok(p) = std::env::var("GSQ_INFLATE_STREAMS") {
            let data = std::fs::read(&p).unwrap();
            let mut i = 0usize;
            let mut k = 0;
            while i + 8 <= data.len() {
                let cl = u32::from_le_bytes(data[i..i + 4].try_into().unwrap()) as usize;
                let n = u32::from_le_bytes(data[i + 4..i + 8].try_into().unwrap()) as usize;
                streams.push((data[i + 8..i + 8 + cl].to_vec(), n));
                i += 8 + cl;
                k += 1;
            }
            eprintln!("{}: {} streams", p, k);
        }
        // stored blocks and a fixed-Huffman block, written by hand
        streams.push((vec![0x01, 3, 0, 0xfc, 0xff, b'a', b'b', b'c'], 3));
        streams.push((vec![0x03, 0x00], 0)); // a fixed block with only the end code
        for (c, n) in &streams {
            let (a, b) = both(c, *n);
            assert!(a.is_some(), "the reference refuses a stream the deflater wrote");
            assert_eq!(a, b);
        }
        if let Ok(list) = std::env::var("GSQ_INFLATE_FILES") {
            for p in list.split(',').filter(|p| !p.is_empty()) {
                let data = std::fs::read(p).unwrap();
                let mut i = 0usize;
                let mut members = 0;
                while i + 18 <= data.len() {
                    let bsize = u16::from_le_bytes([data[i + 16], data[i + 17]]) as usize + 1;
                    let m = &data[i..i + bsize];
                    let isize = u32::from_le_bytes(m[bsize - 4..].try_into().unwrap()) as usize;
                    let (a, b) = both(&m[18..bsize - 8], isize);
                    assert!(a.is_some() && a == b, "{} member at {}", p, i);
                    members += 1;
                    i += bsize;
                }
                eprintln!("{}: {} members alike", p, members);
            }
        }
        // corruptions: both accept with the same output, or both refuse
        let mut agree = 0u64;
        for round in 0..200_000usize {
            let (c, n) = &streams[round % streams.len()];
            let mut m = c.clone();
            match round % 4 {
                0 if !m.is_empty() => {
                    let k = (rnd() as usize) % m.len();
                    m[k] ^= 1 << (rnd() % 8);
                }
                1 if !m.is_empty() => {
                    let k = (rnd() as usize) % m.len();
                    m.truncate(k);
                }
                2 => {
                    for _ in 0..(1 + rnd() % 4) {
                        if !m.is_empty() {
                            let k = (rnd() as usize) % m.len();
                            m[k] = rnd() as u8;
                        }
                    }
                }
                _ => m.extend((0..(rnd() % 9)).map(|_| rnd() as u8)),
            }
            let limit = if round % 7 == 0 { n / 2 } else { *n };
            let (a, b) = both(&m, limit);
            assert_eq!(a.is_some(), b.is_some(), "round {}: one accepts what the other refuses", round);
            assert_eq!(a, b, "round {}", round);
            agree += 1;
        }
        assert_eq!(agree, 200_000);
    }

    #[test]
    fn overlapping_copy() {
        let mut v = b"ab".to_vec();
        copy_match(&mut v, 2, 7);
        assert_eq!(v, b"ababababa");
        let mut w = b"xyz".to_vec();
        copy_match(&mut w, 1, 4);
        assert_eq!(w, b"xyzzzzz");
        let mut u = b"abcdef".to_vec();
        copy_match(&mut u, 6, 3);
        assert_eq!(u, b"abcdefabc");
    }
}
