//! BAM records (SAM specification §4.2): reading a BGZF/raw BAM stream in batches, field access,
//! samtools' coordinate key, moving a record into new coordinates, removing aux tags, and writing.

use crate::bgzf::Stream;
use crate::util::{le_i32, le_u16, le_u32, Error, Result};

/// The reference sequences of a BAM header.
#[derive(Clone, Debug, PartialEq)]
pub struct Header {
    pub text: Vec<u8>,
    pub refs: Vec<(String, u32)>,
}

impl Header {
    pub fn encode(&self) -> Vec<u8> {
        let mut out = Vec::with_capacity(12 + self.text.len() + self.refs.len() * 32);
        out.extend_from_slice(b"BAM\x01");
        out.extend_from_slice(&(self.text.len() as u32).to_le_bytes());
        out.extend_from_slice(&self.text);
        out.extend_from_slice(&(self.refs.len() as u32).to_le_bytes());
        for (n, l) in &self.refs {
            out.extend_from_slice(&((n.len() + 1) as u32).to_le_bytes());
            out.extend_from_slice(n.as_bytes());
            out.push(0);
            out.extend_from_slice(&l.to_le_bytes());
        }
        out
    }

    pub fn tid(&self, name: &str) -> Option<usize> {
        self.refs.iter().position(|x| x.0 == name)
    }

    /// Header text lines that start with `prefix` (e.g. "@SQ", "@RG", "@PG").
    pub fn lines(&self, prefix: &str) -> Vec<String> {
        String::from_utf8_lossy(&self.text).lines().filter(|l| l.starts_with(prefix)).map(|l| l.to_string()).collect()
    }
}

/// A batch of records held contiguously: record i is data[off[i]..off[i+1]] (with its block_size).
#[derive(Default)]
pub struct Batch {
    pub data: Vec<u8>,
    pub off: Vec<usize>,
    /// where the first record starts in the file's decompressed stream (record i at uoff0 + off[i])
    pub uoff0: u64,
}

impl Batch {
    pub fn len(&self) -> usize {
        self.off.len().saturating_sub(1)
    }
    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }
    #[inline]
    pub fn rec(&self, i: usize) -> &[u8] {
        &self.data[self.off[i]..self.off[i + 1]]
    }
}

/// A BAM file read as batches of records, decompressed in parallel.
pub struct Reader {
    s: Stream,
    buf: Vec<u8>,
    pos: usize,
    consumed: u64, // decompressed bytes dropped from the front of buf
    pub header: Header,
    eof: bool,
    pub records: u64,
    pub label: String,
}

impl Reader {
    pub fn open(path: &str, threads: usize) -> Result<Reader> {
        let mut s = Stream::open_opts(path, threads, false)?;
        let mut buf = Vec::new();
        let mut eof = false;
        let need = |buf: &mut Vec<u8>, n: usize, s: &mut Stream, eof: &mut bool| -> Result<()> {
            while buf.len() < n && !*eof {
                match s.next_chunk()? {
                    Some(c) => buf.extend_from_slice(&c),
                    None => *eof = true,
                }
            }
            if buf.len() < n {
                return Err(Error::new(format!("{}: truncated BAM header", path)));
            }
            Ok(())
        };
        need(&mut buf, 8, &mut s, &mut eof)?;
        ensure!(&buf[..4] == b"BAM\x01", "{} is not a BAM file", path);
        let lt = le_u32(&buf[4..]) as usize;
        need(&mut buf, 12 + lt, &mut s, &mut eof)?;
        let text = buf[8..8 + lt].to_vec();
        let nref = le_u32(&buf[8 + lt..]) as usize;
        let mut p = 12 + lt;
        let mut refs = Vec::with_capacity(nref);
        for _ in 0..nref {
            need(&mut buf, p + 4, &mut s, &mut eof)?;
            let ln = le_u32(&buf[p..]) as usize;
            need(&mut buf, p + 8 + ln, &mut s, &mut eof)?;
            let name = String::from_utf8_lossy(&buf[p + 4..p + 4 + ln.saturating_sub(1)]).into_owned();
            let l = le_u32(&buf[p + 4 + ln..]);
            refs.push((name, l));
            p += 8 + ln;
        }
        Ok(Reader { s, buf, pos: p, consumed: 0, header: Header { text, refs }, eof, records: 0, label: path.to_string() })
    }

    /// The next batch of whole records (about `target` bytes), or an empty batch at the end.
    pub fn next_batch(&mut self, target: usize, out: &mut Batch) -> Result<()> {
        out.data.clear();
        out.off.clear();
        out.off.push(0);
        out.uoff0 = self.consumed + self.pos as u64;
        loop {
            // cut records from buf[pos..]
            while self.pos + 4 <= self.buf.len() {
                let bs = le_u32(&self.buf[self.pos..]) as usize;
                if bs < 32 {
                    return Err(Error::new(format!("{}: corrupt BAM record (block size {})", self.label, bs)));
                }
                if self.pos + 4 + bs > self.buf.len() {
                    break;
                }
                out.data.extend_from_slice(&self.buf[self.pos..self.pos + 4 + bs]);
                out.off.push(out.data.len());
                self.pos += 4 + bs;
                self.records += 1;
                if out.data.len() >= target {
                    return Ok(());
                }
            }
            if self.eof {
                if self.pos != self.buf.len() {
                    return Err(Error::new(format!("{}: truncated BAM record at the end", self.label)));
                }
                return Ok(());
            }
            match self.s.next_chunk()? {
                Some(c) => {
                    if self.pos > 0 {
                        self.buf.drain(..self.pos);
                        self.consumed += self.pos as u64;
                        self.pos = 0;
                    }
                    self.buf.extend_from_slice(&c);
                }
                None => self.eof = true,
            }
            if !out.is_empty() && self.buf.len() - self.pos < 4 && self.eof {
                return Ok(());
            }
        }
    }
}

// ----------------------------------------------------------------------------- record fields
// offsets within a record including its 4-byte block_size
pub const O_REF: usize = 4;
pub const O_POS: usize = 8;
pub const O_LNAME: usize = 12;
pub const O_MAPQ: usize = 13;
pub const O_BIN: usize = 14;
pub const O_NCIG: usize = 16;
pub const O_FLAG: usize = 18;
pub const O_LSEQ: usize = 20;
pub const O_MREF: usize = 24;
pub const O_MPOS: usize = 28;
pub const O_TLEN: usize = 32;
pub const O_NAME: usize = 36;

#[inline]
pub fn ref_id(r: &[u8]) -> i32 {
    le_i32(&r[O_REF..])
}
#[inline]
pub fn pos(r: &[u8]) -> i32 {
    le_i32(&r[O_POS..])
}
#[inline]
pub fn flag(r: &[u8]) -> u16 {
    le_u16(&r[O_FLAG..])
}
#[inline]
pub fn mref(r: &[u8]) -> i32 {
    le_i32(&r[O_MREF..])
}
#[inline]
pub fn mpos(r: &[u8]) -> i32 {
    le_i32(&r[O_MPOS..])
}
#[inline]
pub fn tlen(r: &[u8]) -> i32 {
    le_i32(&r[O_TLEN..])
}
#[inline]
pub fn name(r: &[u8]) -> &[u8] {
    let l = r[O_LNAME] as usize;
    &r[O_NAME..O_NAME + l.saturating_sub(1)]
}
#[inline]
fn ncig(r: &[u8]) -> usize {
    le_u16(&r[O_NCIG..]) as usize
}
#[inline]
fn lseq(r: &[u8]) -> usize {
    le_u32(&r[O_LSEQ..]) as usize
}
#[inline]
fn cigar_off(r: &[u8]) -> usize {
    O_NAME + r[O_LNAME] as usize
}
#[inline]
pub fn aux_off(r: &[u8]) -> usize {
    let l = lseq(r);
    cigar_off(r) + 4 * ncig(r) + (l + 1) / 2 + l
}

/// The CIGAR as the record holds it: four bytes per operation (length << 4 | operation).
#[inline]
pub fn cigar(r: &[u8]) -> &[u8] {
    let c = cigar_off(r);
    &r[c..c + 4 * ncig(r)]
}

/// Reference length of the alignment (CIGAR operations M, D, N, =, X).
pub fn ref_len(r: &[u8]) -> u64 {
    let c = cigar_off(r);
    let mut n = 0u64;
    for i in 0..ncig(r) {
        let op = le_u32(&r[c + 4 * i..]);
        if matches!(op & 15, 0 | 2 | 3 | 7 | 8) {
            n += (op >> 4) as u64;
        }
    }
    n
}

/// samtools' coordinate key (bam_sort.c): (tid as unsigned, pos + 1, reverse), packed so that
/// u64 order is samtools' order.
#[inline]
pub fn sort_key(r: &[u8]) -> u64 {
    let tid = ref_id(r) as u32 as u64;
    let p1 = (pos(r) as i64 + 1) as u64 & 0x7fff_ffff;
    (tid << 32) | (p1 << 1) | ((flag(r) >> 4) & 1) as u64
}

/// The key from SAM text fields: tid (-1 for "*"), 1-based POS (0 when unplaced), FLAG.
#[inline]
pub fn sort_key_text(tid: i32, pos1: u64, flag: u16) -> u64 {
    ((tid as u32 as u64) << 32) | ((pos1 & 0x7fff_ffff) << 1) | ((flag >> 4) & 1) as u64
}

/// htslib's hts_reg2bin(beg, end, 14, 5).
pub fn reg2bin(beg: i64, end: i64) -> u16 {
    let end = end - 1;
    let mut s = 14;
    let mut t: i64 = ((1i64 << 15) - 1) / 7;
    let mut l = 5;
    while l > 0 {
        if beg >> s == end >> s {
            return (t + (beg >> s)) as u16;
        }
        l -= 1;
        s += 3;
        t -= 1i64 << ((l << 1) + l);
    }
    0
}

/// The bin htslib computes for a record (sam.c: end = pos + reference length, or pos + 1 when
/// unmapped or the length is 0).
pub fn compute_bin(r: &[u8]) -> u16 {
    let p = pos(r) as i64;
    let rl = if flag(r) & 4 != 0 { 1 } else { (ref_len(r) as i64).max(1) };
    reg2bin(p, p + rl)
}

/// The record's span on the reference for regions: [pos, pos + max(1, reference length)) when
/// mapped (pipeline._span), else None.
pub fn span(r: &[u8]) -> Option<(i32, u64, u64)> {
    if flag(r) & 4 != 0 || ref_id(r) < 0 || pos(r) < 0 {
        return None;
    }
    let p = pos(r) as u64;
    Some((ref_id(r), p, p + ref_len(r).max(1)))
}

/// Iterate aux fields: (offset of the field, total length, tag, type).
pub fn aux_fields(r: &[u8]) -> Result<Vec<(usize, usize, [u8; 2], u8)>> {
    let mut out = Vec::new();
    let mut p = aux_off(r);
    while p < r.len() {
        ensure!(p + 3 <= r.len(), "corrupt aux data");
        let tag = [r[p], r[p + 1]];
        let ty = r[p + 2];
        let body = p + 3;
        let len = match ty {
            b'A' | b'c' | b'C' => 1,
            b's' | b'S' => 2,
            b'i' | b'I' | b'f' => 4,
            b'Z' | b'H' => {
                let z = r[body..].iter().position(|&c| c == 0).ok_or_else(|| Error::new("corrupt aux string"))?;
                z + 1
            }
            b'B' => {
                ensure!(body + 5 <= r.len(), "corrupt aux array");
                let sub = r[body];
                let n = le_u32(&r[body + 1..]) as usize;
                let es = match sub {
                    b'c' | b'C' => 1,
                    b's' | b'S' => 2,
                    b'i' | b'I' | b'f' => 4,
                    _ => bail!("corrupt aux array type"),
                };
                5 + n * es
            }
            _ => bail!("unknown aux type {}", ty as char),
        };
        ensure!(body + len <= r.len(), "corrupt aux data");
        out.push((p, 3 + len, tag, ty));
        p = body + len;
    }
    Ok(out)
}

/// The integer value of an aux tag, if present.
pub fn aux_int(r: &[u8], tag: &[u8; 2]) -> Result<Option<i64>> {
    for (p, _, t, ty) in aux_fields(r)? {
        if &t == tag {
            let b = p + 3;
            return Ok(Some(match ty {
                b'c' => r[b] as i8 as i64,
                b'C' => r[b] as i64,
                b's' => le_u16(&r[b..]) as i16 as i64,
                b'S' => le_u16(&r[b..]) as i64,
                b'i' => le_i32(&r[b..]) as i64,
                b'I' => le_u32(&r[b..]) as i64,
                _ => bail!("tag {} is not an integer", String::from_utf8_lossy(tag)),
            }));
        }
    }
    Ok(None)
}

/// The aux tags that bcftools mpileup and call (1.21, with htslib 1.21) read from a BAM record: the
/// read group (sample assignment), NM (NM annotations), BQ and ZQ (BAQ), CG (long CIGARs). Every other
/// aux tag is invisible to the caller (DESIGN §5.2).
pub const CALLER_TAGS: [[u8; 2]; 5] = [*b"RG", *b"NM", *b"BQ", *b"ZQ", *b"CG"];

/// The record as the caller sees it: every fixed field, the name, CIGAR, sequence and qualities, and
/// only the aux fields in CALLER_TAGS (in their order); block_size set to the result's length.
pub fn caller_view(r: &[u8]) -> Result<Vec<u8>> {
    let a = aux_off(r);
    let mut v = Vec::with_capacity(r.len());
    v.extend_from_slice(&r[..a]);
    for (p, len, t, _) in aux_fields(r)? {
        if CALLER_TAGS.contains(&t) {
            v.extend_from_slice(&r[p..p + len]);
        }
    }
    let bs = (v.len() - 4) as u32;
    v[..4].copy_from_slice(&bs.to_le_bytes());
    Ok(v)
}

/// Remove every aux field with one of `tags`, fixing block_size. Returns how many were removed.
pub fn strip_tags(r: &mut Vec<u8>, tags: &[[u8; 2]]) -> Result<usize> {
    let f = aux_fields(r)?;
    let mut removed = 0;
    for &(p, len, t, _) in f.iter().rev() {
        if tags.contains(&t) {
            r.drain(p..p + len);
            removed += 1;
        }
    }
    if removed > 0 {
        let bs = (r.len() - 4) as u32;
        r[..4].copy_from_slice(&bs.to_le_bytes());
    }
    Ok(removed)
}

/// TLEN after the record moves by `s_self` and its mate by `s_mate` within one sequence. minimap2
/// (format.c) writes TLEN = d + 1 when d > 0, d - 1 when d < 0 and 0 when d = 0, where d is the
/// mate's 5' end minus this record's 5' end, for mates on one sequence (0 for an unmapped mate,
/// whose PNEXT is the record's own position, so both shifts are equal there). Both 5' ends move
/// with their alignments, so d becomes d + s_mate - s_self and TLEN follows, sign changes included
/// (a mate pair whose order a move reverses).
pub fn tlen_after_move(t: i64, s_self: i64, s_mate: i64) -> i64 {
    let d = if t > 0 { t - 1 } else if t < 0 { t + 1 } else { 0 };
    let d2 = d + (s_mate - s_self);
    if d2 > 0 {
        d2 + 1
    } else if d2 < 0 {
        d2 - 1
    } else {
        0
    }
}

fn set_i32(r: &mut [u8], off: usize, v: i32) {
    r[off..off + 4].copy_from_slice(&v.to_le_bytes());
}

/// What `translate` needs: per tid, the offset of the unique piece containing an old interval.
pub trait Shifter {
    /// Offset (new - old) of the unique piece of sequence `tid` containing old [a, b); Some(0)
    /// for unchanged sequences; None when no unique piece contains it.
    fn shift(&self, tid: usize, a: u64, b: u64) -> Option<i64>;
    fn changed(&self, tid: usize) -> bool;
    fn tid_of(&self, name: &[u8]) -> Option<usize>;
    fn name_of(&self, tid: usize) -> &str;
}

/// Move a kept record into new coordinates (pipeline.translate_sam_record): POS by its piece's
/// offset, PNEXT by the mate's, TLEN recomputed as minimap2 computes it (`tlen_after_move`), the
/// positions of SA entries, and the bin. Errors when a position has no unique image.
pub fn translate(r: &mut Vec<u8>, sh: &dyn Shifter) -> Result<()> {
    let (tid, p) = (ref_id(r), pos(r));
    let mut s_self = 0i64;
    if tid >= 0 && p >= 0 && sh.changed(tid as usize) {
        let a = p as u64;
        let b = a + if flag(r) & 4 == 0 && ncig(r) > 0 { ref_len(r).max(1) } else { 1 };
        s_self = sh.shift(tid as usize, a, b).ok_or_else(|| Error::new(format!("record {} at {}:{} has no unique image in the new sequence", String::from_utf8_lossy(name(r)), sh.name_of(tid as usize), p + 1)))?;
        set_i32(r, O_POS, (p as i64 + s_self) as i32);
    }
    let (mt, mp) = (mref(r), mpos(r));
    let mut s_mate = 0i64;
    if mt >= 0 && mp >= 0 && sh.changed(mt as usize) {
        s_mate = sh.shift(mt as usize, mp as u64, mp as u64 + 1).ok_or_else(|| Error::new(format!("the mate of {} at {}:{} has no unique image", String::from_utf8_lossy(name(r)), sh.name_of(mt as usize), mp + 1)))?;
        set_i32(r, O_MPOS, (mp as i64 + s_mate) as i32);
    }
    if mt == tid && tid >= 0 && mp >= 0 && (s_self != 0 || s_mate != 0) {
        let t2 = tlen_after_move(tlen(r) as i64, s_self, s_mate);
        ensure!(t2 >= i32::MIN as i64 && t2 <= i32::MAX as i64, "the template length of {} overflows", String::from_utf8_lossy(name(r)));
        set_i32(r, O_TLEN, t2 as i32);
    }
    // SA:Z:rname,pos,strand,CIGAR,mapQ,NM;...
    let fields = aux_fields(r)?;
    if let Some(&(fp, flen, _, _)) = fields.iter().find(|f| &f.2 == b"SA" && f.3 == b'Z') {
        let body = &r[fp + 3..fp + flen - 1];
        let text = std::str::from_utf8(body).map_err(|_| Error::new("SA tag is not text"))?;
        let mut parts = Vec::new();
        let mut changed = false;
        for e in text.split(';') {
            if e.is_empty() {
                continue;
            }
            let f: Vec<&str> = e.split(',').collect();
            ensure!(f.len() >= 6, "malformed SA entry {}", e);
            let p1: i64 = f[1].parse().map_err(|_| Error::new(format!("malformed SA entry {}", e)))?;
            let mut np = p1;
            if let Some(t) = sh.tid_of(f[0].as_bytes()) {
                if sh.changed(t) {
                    let rl = cigar_text_ref_len(f[3]).max(1);
                    let s = sh.shift(t, (p1 - 1) as u64, (p1 - 1) as u64 + rl).ok_or_else(|| Error::new(format!("an SA entry of {} has no unique image", String::from_utf8_lossy(name(r)))))?;
                    np = p1 + s;
                    changed |= s != 0;
                }
            }
            let mut g: Vec<String> = f.iter().map(|x| x.to_string()).collect();
            g[1] = np.to_string();
            parts.push(g.join(","));
        }
        if changed {
            let mut nb: Vec<u8> = Vec::new();
            for p in &parts {
                nb.extend_from_slice(p.as_bytes());
                nb.push(b';');
            }
            nb.push(0);
            let mut newr = Vec::with_capacity(r.len() + 16);
            newr.extend_from_slice(&r[..fp + 3]);
            newr.extend_from_slice(&nb);
            newr.extend_from_slice(&r[fp + flen..]);
            *r = newr;
            let bs = (r.len() - 4) as u32;
            r[..4].copy_from_slice(&bs.to_le_bytes());
        }
    }
    let bin = compute_bin(r);
    r[O_BIN..O_BIN + 2].copy_from_slice(&bin.to_le_bytes());
    Ok(())
}

fn cigar_text_ref_len(c: &str) -> u64 {
    let (mut n, mut num) = (0u64, 0u64);
    for ch in c.bytes() {
        if ch.is_ascii_digit() {
            num = num * 10 + (ch - b'0') as u64;
        } else {
            if matches!(ch, b'M' | b'D' | b'N' | b'=' | b'X') {
                n += num;
            }
            num = 0;
        }
    }
    n
}

#[cfg(test)]
mod tests_tlen {
    use super::tlen_after_move;

    #[test]
    fn tlen_follows_minimap2() {
        // no move, no change
        assert_eq!(tlen_after_move(401, 0, 0), 401);
        assert_eq!(tlen_after_move(-401, 0, 0), -401);
        assert_eq!(tlen_after_move(0, 5, 5), 0);
        // both mates move together
        assert_eq!(tlen_after_move(401, 1000, 1000), 401);
        // the mate moves away / closer
        assert_eq!(tlen_after_move(401, 0, 100), 501);
        assert_eq!(tlen_after_move(-401, 100, 0), -501);
        // order reversed by the move: d = 400 becomes -600, so TLEN -601
        assert_eq!(tlen_after_move(401, 1000, 0), -601);
        assert_eq!(tlen_after_move(-401, 0, 1000), 601);
        // 5' ends meeting: d = 0
        assert_eq!(tlen_after_move(401, 400, 0), 0);
        // from d = 0 apart
        assert_eq!(tlen_after_move(0, 0, 7), 8);
        assert_eq!(tlen_after_move(0, 7, 0), -8);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn bins() {
        // htslib: unmapped at pos -1 -> 4680; small intervals at level 5
        assert_eq!(reg2bin(-1, 0), 4680);
        assert_eq!(reg2bin(0, 1), 4681);
        assert_eq!(reg2bin(16383, 16385), 585);
        assert_eq!(reg2bin(0, 1 << 29), 0);
    }

    #[test]
    fn keys_order() {
        let a = sort_key_text(0, 100, 0);
        let b = sort_key_text(0, 100, 16);
        let c = sort_key_text(0, 101, 0);
        let d = sort_key_text(1, 1, 0);
        let u = sort_key_text(-1, 0, 0);
        assert!(a < b && b < c && c < d && d < u);
    }
}
