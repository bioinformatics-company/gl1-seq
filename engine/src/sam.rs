//! SAM text filters around minimap2.
//!
//! `gl1seq tag` sits between minimap2 (re-mapping the pairs classify wrote) and samtools sort: it
//! checks that every written pair comes back, in order, under its name, with one primary record per
//! mate, and appends `zo:i:<pair ordinal>` to each record so the merge can order ties as full
//! recomputation does.
//!
//! `gl1seq original-tee` sits between the tie-reporting minimap2 (the original mapping) and samtools
//! sort: it removes the `ht:i:` tags (the BAM then equals stock minimap2's), keeps the tie bits of
//! each pair, its name fingerprint, and each record's sort key with its pair ordinal for
//! `sidecar-build`.

use crate::bam::sort_key_text;
use crate::fastq::NameFps;
use crate::hash::name_fp;
use crate::json::J;
use crate::util::{create, Args, Clock, Error, Result};
use std::io::{BufRead, BufReader, BufWriter, Write};

/// Split a SAM record line into its first `n` tab-separated fields (and the rest).
#[inline]
fn fields(line: &[u8], n: usize) -> Vec<&[u8]> {
    line.splitn(n + 1, |&c| c == b'\t').collect()
}

fn parse_u64(b: &[u8]) -> Option<u64> {
    if b.is_empty() || b.len() > 19 {
        return None;
    }
    let mut v = 0u64;
    for &c in b {
        if !c.is_ascii_digit() {
            return None;
        }
        v = v * 10 + (c - b'0') as u64;
    }
    Some(v)
}

/// Per-pair record checks shared by both filters.
#[derive(Default)]
struct PairCheck {
    prim1: u32,
    prim2: u32,
    other: u32,
    unpaired: u32,
}

impl PairCheck {
    fn add(&mut self, flag: u16) {
        if flag & 1 == 0 {
            self.unpaired += 1;
        }
        if flag & 0x900 == 0 {
            if flag & 0x40 != 0 {
                self.prim1 += 1;
            } else if flag & 0x80 != 0 {
                self.prim2 += 1;
            } else {
                self.other += 1;
            }
        }
    }
    fn ok(&self) -> bool {
        self.prim1 == 1 && self.prim2 == 1 && self.other == 0 && self.unpaired == 0
    }
}

/// The ordinals of the written pairs, in the order classify wrote them: a file (DIR/remap.ord,
/// with name fingerprints from --names if given) or classify's ordinal stream (--ord-fifo: u32
/// ordinal + u32 name fingerprint per pair, read by a helper thread so that classify never waits on
/// this process).
enum OrdSrc {
    File { v: Vec<u32>, i: usize, names: Option<NameFps> },
    Stream { rx: std::sync::mpsc::Receiver<Result<Vec<u8>>>, buf: Vec<u8>, off: usize, eof: bool },
}

impl OrdSrc {
    fn file(path: &str, names: Option<NameFps>) -> Result<OrdSrc> {
        let b = crate::util::read_all(path)?;
        ensure!(b.len() >= 16 && &b[..8] == b"GL1ORDS1", "{} is not a gl1seq ordinal list", path);
        let n = crate::util::le_u64(&b[8..16]) as usize;
        ensure!(b.len() == 16 + 4 * n, "{} has the wrong size", path);
        Ok(OrdSrc::File { v: (0..n).map(|i| crate::util::le_u32(&b[16 + 4 * i..])).collect(), i: 0, names })
    }

    fn stream(path: &str) -> OrdSrc {
        let (tx, rx) = std::sync::mpsc::channel::<Result<Vec<u8>>>();
        let path = path.to_string();
        std::thread::spawn(move || {
            use std::io::Read;
            let mut f = match std::fs::File::open(&path) {
                Ok(f) => f,
                Err(e) => {
                    let _ = tx.send(Err(Error::new(format!("cannot open {}: {}", path, e))));
                    return;
                }
            };
            loop {
                let mut b = vec![0u8; 1 << 16];
                match f.read(&mut b) {
                    Ok(0) => return,
                    Ok(n) => {
                        b.truncate(n);
                        b.shrink_to_fit(); // the queue can hold many small reads while the aligner works
                        if tx.send(Ok(b)).is_err() {
                            return;
                        }
                    }
                    Err(e) if e.kind() == std::io::ErrorKind::Interrupted => continue,
                    Err(e) => {
                        let _ = tx.send(Err(Error::new(format!("reading {}: {}", path, e))));
                        return;
                    }
                }
            }
        });
        OrdSrc::Stream { rx, buf: Vec::new(), off: 0, eof: false }
    }

    /// The next pair: (ordinal, name fingerprint if known).
    fn next(&mut self) -> Result<Option<(u32, Option<u32>)>> {
        match self {
            OrdSrc::File { v, i, names } => {
                if *i >= v.len() {
                    return Ok(None);
                }
                let o = v[*i];
                *i += 1;
                let fp = match names {
                    Some(n) => {
                        ensure!((o as usize) < n.fp.len(), "ordinal {} is beyond the {} pairs of the name list", o, n.fp.len());
                        Some(n.fp[o as usize])
                    }
                    None => None,
                };
                Ok(Some((o, fp)))
            }
            OrdSrc::Stream { rx, buf, off, eof } => {
                while buf.len() - *off < 8 && !*eof {
                    match rx.recv() {
                        Ok(Ok(b)) => {
                            buf.drain(..*off);
                            *off = 0;
                            buf.extend_from_slice(&b);
                        }
                        Ok(Err(e)) => return Err(e),
                        Err(_) => *eof = true,
                    }
                }
                if buf.len() - *off < 8 {
                    ensure!(buf.len() == *off, "the ordinal stream ends inside an entry");
                    return Ok(None);
                }
                let o = crate::util::le_u32(&buf[*off..]);
                let fp = crate::util::le_u32(&buf[*off + 4..]);
                *off += 8;
                Ok(Some((o, Some(fp))))
            }
        }
    }
}

#[inline]
fn tab_after(b: &[u8], from: usize) -> Option<usize> {
    b[from..].iter().position(|&c| c == b'\t').map(|i| i + from)
}

/// gl1seq tag (--ord DIR/remap.ord [--names SAMPLE.names] | --ord-stream FIFO) [--report FILE]
/// (SAM stdin -> stdout)
pub fn tag_main(a: &Args) -> Result<()> {
    let clock = Clock::start();
    let ord_file = a.opt("ord");
    let ord_stream = a.opt("ord-stream");
    let names = a.opt("names");
    let report = a.opt("report");
    a.finish()?;
    let mut src = match (ord_file, ord_stream) {
        (Some(f), None) => OrdSrc::file(&f, names.map(|p| NameFps::load(&p)).transpose()?)?,
        (None, Some(p)) => {
            ensure!(names.is_none(), "tag: --names goes with --ord (the ordinal stream carries the name fingerprints)");
            OrdSrc::stream(&p)
        }
        _ => bail!("tag: give one of --ord and --ord-stream"),
    };
    let stdin = std::io::stdin();
    let mut r = BufReader::with_capacity(4 << 20, stdin.lock());
    let stdout = std::io::stdout();
    let mut w = BufWriter::with_capacity(4 << 20, stdout.lock());
    let mut line = Vec::with_capacity(1024);
    let (mut records, mut pairs, mut secondary, mut supplementary) = (0u64, 0u64, 0u64, 0u64);
    let mut cur: Vec<u8> = Vec::new();
    let mut check = PairCheck::default();
    let mut num = String::new();
    let mut have = false;
    let mut header_done = false;
    let finish_pair = |cur: &[u8], check: &PairCheck, pairs: u64| -> Result<()> {
        if !check.ok() {
            return Err(Error::check(format!(
                "re-mapped pair {} ({}) came back with {} primary first-mate, {} primary second-mate records ({} unpaired)",
                pairs, String::from_utf8_lossy(cur), check.prim1, check.prim2, check.unpaired
            )));
        }
        Ok(())
    };
    loop {
        line.clear();
        let n = r.read_until(b'\n', &mut line)?;
        if n == 0 {
            break;
        }
        if line.last() == Some(&b'\n') {
            line.pop();
        }
        if line.first() == Some(&b'@') {
            ensure!(!header_done, "a header line after the records");
            w.write_all(&line)?;
            w.write_all(b"\n")?;
            continue;
        }
        header_done = true;
        let t1 = tab_after(&line, 0).ok_or_else(|| Error::new("a SAM record with fewer than 3 fields"))?;
        let t2 = tab_after(&line, t1 + 1).ok_or_else(|| Error::new("a SAM record with fewer than 3 fields"))?;
        let mut nm = &line[..t1];
        if nm.len() > 2 && nm[nm.len() - 2] == b'/' && (nm[nm.len() - 1] == b'1' || nm[nm.len() - 1] == b'2') {
            nm = &nm[..nm.len() - 2];
        }
        let flag = parse_u64(&line[t1 + 1..t2]).ok_or_else(|| Error::new("a SAM record with a bad FLAG"))? as u16;
        if !have || nm != &cur[..] {
            if have {
                finish_pair(&cur, &check, pairs)?;
            }
            let (o, fp) = match src.next()? {
                Some(x) => x,
                None => bail!("minimap2 returned more pairs than were written ({}); the stream is not the classify output", pairs),
            };
            if let Some(fp) = fp {
                if fp != name_fp(nm) {
                    return Err(Error::check(format!("re-mapped pair {} is {}, not the pair the ordinals name (ordinal {})", pairs + 1, String::from_utf8_lossy(nm), o)));
                }
            }
            cur.clear();
            cur.extend_from_slice(nm);
            check = PairCheck::default();
            have = true;
            pairs += 1;
            num = o.to_string();
        }
        check.add(flag);
        records += 1;
        secondary += (flag & 0x100 != 0) as u64;
        supplementary += (flag & 0x800 != 0) as u64;
        w.write_all(&line)?;
        w.write_all(b"\tzo:i:")?;
        w.write_all(num.as_bytes())?;
        w.write_all(b"\n")?;
    }
    if have {
        finish_pair(&cur, &check, pairs)?;
    }
    w.flush()?;
    let mut left = 0u64;
    while src.next()?.is_some() {
        left += 1;
    }
    if left > 0 {
        return Err(Error::check(format!("minimap2 returned {} of the {} pairs written: the re-mapping is incomplete", pairs, pairs + left)));
    }
    let mut rep = J::obj();
    rep.set("format", "gl1seq-tag/1")
        .set("pairs", pairs)
        .set("records", records)
        .set("secondary", secondary)
        .set("supplementary", supplementary)
        .set("seconds", clock.s());
    if let Some(p) = report {
        crate::util::write_atomic(&p, rep.pretty().as_bytes())?;
    }
    Ok(())
}

/// Bucket files of (sort key u64, ordinal u32) in input order, partitioned so that the buckets in
/// order hold increasing key ranges (sidecar-build sorts each stably).
pub struct KeyBuckets {
    dir: String,
    pub bounds: Vec<u64>, // bucket i holds keys in [bounds[i], bounds[i+1])
    files: Vec<Option<BufWriter<std::fs::File>>>,
    pub counts: Vec<u64>,
}

pub const BUCKET_SPAN: u64 = 1 << 24;

impl KeyBuckets {
    /// Buckets of at most 2^24 positions per reference sequence, plus one for unplaced records.
    pub fn new(dir: &str, ref_lens: &[u64]) -> Result<KeyBuckets> {
        std::fs::create_dir_all(dir)?;
        let mut bounds = Vec::new();
        for (tid, &len) in ref_lens.iter().enumerate() {
            let mut p = 0u64;
            loop {
                bounds.push(((tid as u64) << 32) | (p << 1));
                p += BUCKET_SPAN;
                if p > len {
                    break;
                }
            }
        }
        bounds.push(0xffff_ffffu64 << 32);
        let n = bounds.len();
        bounds.push(u64::MAX);
        Ok(KeyBuckets { dir: dir.to_string(), bounds, files: (0..n).map(|_| None).collect(), counts: vec![0; n] })
    }

    #[inline]
    pub fn bucket(&self, key: u64) -> usize {
        self.bounds.partition_point(|&b| b <= key) - 1
    }

    pub fn path(dir: &str, i: usize) -> String {
        format!("{}/b{:05}.keys", dir, i)
    }

    pub fn push(&mut self, key: u64, ordinal: u32) -> Result<()> {
        let i = self.bucket(key);
        if self.files[i].is_none() {
            self.files[i] = Some(create(&Self::path(&self.dir, i))?);
        }
        let f = self.files[i].as_mut().unwrap();
        f.write_all(&key.to_le_bytes())?;
        f.write_all(&ordinal.to_le_bytes())?;
        self.counts[i] += 1;
        Ok(())
    }

    pub fn finish(mut self) -> Result<J> {
        for f in self.files.iter_mut().flatten() {
            f.flush()?;
        }
        let total: u64 = self.counts.iter().sum();
        let mut j = J::obj();
        j.set("format", "gl1seq-keys/1").set("buckets", self.counts.len()).set("records", total).set("bounds", J::from(self.bounds.clone())).set("counts", J::from(self.counts.clone()));
        crate::util::write_atomic(&format!("{}/keys.json", self.dir), j.pretty().as_bytes())?;
        Ok(j)
    }
}

/// gl1seq original-tee --prefix P [--keep-ht] [--reports-only]   (SAM stdin -> stdout)
/// Writes P.ties, P.names, P.keys/ (bucketed sort keys), P.foot (gsq-ht4/ht5), P.tee.json. With
/// --reports-only nothing goes to stdout and no sort keys are written: the reports of a mapping
/// whose BAM already exists (5.1: gsq-ht5's footprints for an original analysis made with gsq-ht4,
/// checked against it with `gl1seq foot-compare`).
pub fn tee_main(a: &Args) -> Result<()> {
    let clock = Clock::start();
    let prefix = a.req("prefix")?;
    let keep_ht = a.opt("keep-ht").map(|x| x == "yes").unwrap_or(false);
    let reports_only = a.flag("reports-only");
    a.finish()?;
    let stdin = std::io::stdin();
    let mut r = BufReader::with_capacity(4 << 20, stdin.lock());
    let stdout = std::io::stdout();
    let mut w = BufWriter::with_capacity(4 << 20, stdout.lock());
    let mut line = Vec::with_capacity(1024);
    let mut sq: Vec<(Vec<u8>, u64)> = Vec::new();
    let mut tid_of: std::collections::HashMap<Vec<u8>, i32> = std::collections::HashMap::new();
    let mut buckets: Option<KeyBuckets> = None;
    let mut ties: Vec<u16> = Vec::new();
    let mut names: Vec<u32> = Vec::new();
    let mut cur: Vec<u8> = Vec::new();
    let mut have = false;
    let mut cur_ties = 0u16;
    let mut check = PairCheck::default();
    let (mut records, mut stripped, mut minimap2_vn) = (0u64, 0u64, String::new());
    let mut bad_pairs = 0u64;
    // gsq-ht4: one hf:B:I report per pair (bits, flags, footprint intervals), written to PREFIX.foot
    let mut ht4: Option<bool> = None;
    let mut foot_w: Option<crate::foot::FootWriter> = None;
    let mut cur_foot = crate::foot::Foot::default();
    let mut cur_hf = 0u32;
    let mut hf_stripped = 0u64;
    let mut ht5_pairs = 0u64;
    loop {
        line.clear();
        let n = r.read_until(b'\n', &mut line)?;
        if n == 0 {
            break;
        }
        if line.last() == Some(&b'\n') {
            line.pop();
        }
        if line.first() == Some(&b'@') {
            if line.starts_with(b"@SQ\t") {
                let (mut sn, mut ln) = (None, None);
                for f in line.split(|&c| c == b'\t') {
                    if let Some(x) = f.strip_prefix(b"SN:") {
                        sn = Some(x.to_vec());
                    } else if let Some(x) = f.strip_prefix(b"LN:") {
                        ln = parse_u64(x);
                    }
                }
                let (sn, ln) = (sn.ok_or_else(|| Error::new("@SQ without SN"))?, ln.ok_or_else(|| Error::new("@SQ without LN"))?);
                tid_of.insert(sn.clone(), sq.len() as i32);
                sq.push((sn, ln));
            } else if line.starts_with(b"@PG\t") {
                let s = String::from_utf8_lossy(&line).into_owned();
                if s.contains("ID:minimap2") {
                    if let Some(v) = s.split('\t').find_map(|f| f.strip_prefix("VN:")) {
                        minimap2_vn = v.to_string();
                    }
                }
            }
            if !reports_only {
                w.write_all(&line)?;
                w.write_all(b"\n")?;
            }
            continue;
        }
        if buckets.is_none() && !reports_only {
            let lens: Vec<u64> = sq.iter().map(|x| x.1).collect();
            buckets = Some(KeyBuckets::new(&format!("{}.keys", prefix), &lens)?);
        }
        if ht4.is_none() {
            // gsq-ht5 (5.1) writes the ht4 report and, per chaining pass, where its last tie lies
            let v = minimap2_vn.ends_with("gsq-ht4") || minimap2_vn.ends_with("gsq-ht5");
            ht4 = Some(v);
            if v {
                foot_w = Some(crate::foot::FootWriter::create(&format!("{}.foot", prefix))?);
            }
        }
        let f = fields(&line, 4);
        ensure!(f.len() >= 5, "a SAM record with fewer than 5 fields");
        let mut nm = f[0];
        if nm.len() > 2 && nm[nm.len() - 2] == b'/' && (nm[nm.len() - 1] == b'1' || nm[nm.len() - 1] == b'2') {
            nm = &nm[..nm.len() - 2];
        }
        let flag = parse_u64(f[1]).ok_or_else(|| Error::new("bad FLAG"))? as u16;
        let tid = if f[2] == b"*" { -1 } else { *tid_of.get(f[2]).ok_or_else(|| Error::new(format!("record on {} which no @SQ line names", String::from_utf8_lossy(f[2]))))? };
        let pos1 = parse_u64(f[3]).ok_or_else(|| Error::new("bad POS"))?;
        if !have || nm != &cur[..] {
            if have {
                if !check.ok() {
                    bad_pairs += 1;
                }
                finish_report(&mut cur_ties, cur_hf, &mut cur_foot, foot_w.as_mut())?;
                ties.push(cur_ties);
            }
            cur.clear();
            cur.extend_from_slice(nm);
            names.push(name_fp(nm));
            cur_ties = 0;
            cur_hf = 0;
            check = PairCheck::default();
            have = true;
        }
        check.add(flag);
        let ordinal = (names.len() - 1) as u32;
        // ht:i:N anywhere among the optional fields
        let mut stripped_line: Option<Vec<u8>> = None;
        if let Some(i) = find_tag(&line, b"\tht:i:") {
            let end = line[i + 1..].iter().position(|&c| c == b'\t').map(|e| i + 1 + e).unwrap_or(line.len());
            let v = parse_u64(&line[i + 6..end]).ok_or_else(|| Error::new("bad ht tag"))?;
            cur_ties |= (v & 0x7fff) as u16;
            if !keep_ht {
                let mut o = Vec::with_capacity(line.len());
                o.extend_from_slice(&line[..i]);
                o.extend_from_slice(&line[end..]);
                stripped_line = Some(o);
                stripped += 1;
            }
        } else if flag & 4 == 0 {
            // a mapped record without a tie report: the pair cannot use the tie-free rule
            cur_ties |= 0x8000;
        }
        if tid >= 0 && sq[tid as usize].1 >= (1u64 << 30) {
            cur_ties |= 0x8000;
        }
        // hf:B:I,bits,flags,(rid,rs,re)... once per pair, on its first record (gsq-ht4)
        let base_line: &[u8] = stripped_line.as_deref().unwrap_or(&line);
        let mut hf_line: Option<Vec<u8>> = None;
        if let Some(i) = find_tag(base_line, b"\thf:B:I,") {
            let end = base_line[i + 1..].iter().position(|&c| c == b'\t').map(|e| i + 1 + e).unwrap_or(base_line.len());
            let mut vals = Vec::new();
            for x in base_line[i + 8..end].split(|&c| c == b',') {
                let v = parse_u64(x).filter(|&v| v < (1 << 32)).ok_or_else(|| Error::new("bad hf tag"))?;
                vals.push(v as u32);
            }
            parse_hf(&vals, &mut cur_foot)?;
            if cur_foot.ht5 {
                ht5_pairs += 1;
            }
            cur_hf += 1;
            cur_ties |= (vals[0] & 0x7ff) as u16; // the ht3 bits; the ht4 ones go to the footprint record
            if !keep_ht {
                let mut o = Vec::with_capacity(base_line.len());
                o.extend_from_slice(&base_line[..i]);
                o.extend_from_slice(&base_line[end..]);
                hf_line = Some(o);
                hf_stripped += 1;
            }
        }
        if let Some(o) = hf_line {
            stripped_line = Some(o);
        }
        if let Some(b) = buckets.as_mut() {
            b.push(sort_key_text(tid, pos1, flag), ordinal)?;
        }
        records += 1;
        if !reports_only {
            w.write_all(stripped_line.as_deref().unwrap_or(&line))?;
            w.write_all(b"\n")?;
        }
    }
    if have {
        if !check.ok() {
            bad_pairs += 1;
        }
        finish_report(&mut cur_ties, cur_hf, &mut cur_foot, foot_w.as_mut())?;
        ties.push(cur_ties);
    }
    w.flush()?;
    let foot_rep = match foot_w.take() {
        Some(fw) => {
            let (with_report, intervals) = (fw.with_report, fw.intervals);
            let (np, bytes) = fw.finish()?;
            ensure!(np == names.len() as u64, "the footprint file holds {} pairs, the mapping {}", np, names.len());
            J::obj().set("pairs_with_report", with_report).set("intervals", intervals).set("bytes", bytes).set("hf_tags_removed", hf_stripped).clone()
        }
        None => J::Null,
    };
    if buckets.is_none() && !reports_only {
        let lens: Vec<u64> = sq.iter().map(|x| x.1).collect();
        buckets = Some(KeyBuckets::new(&format!("{}.keys", prefix), &lens)?);
    }
    let kj = match buckets.take() {
        Some(b) => b.finish()?,
        None => J::Null,
    };
    // ties and names
    let mut t = Vec::with_capacity(16 + ties.len() * 2);
    t.extend_from_slice(b"GL1TIES1");
    t.extend_from_slice(&(ties.len() as u64).to_le_bytes());
    for x in &ties {
        t.extend_from_slice(&x.to_le_bytes());
    }
    crate::util::write_atomic(&format!("{}.ties", prefix), &t)?;
    let mut nb = Vec::with_capacity(16 + names.len() * 4);
    nb.extend_from_slice(b"GL1NAME1");
    nb.extend_from_slice(&(names.len() as u64).to_le_bytes());
    for x in &names {
        nb.extend_from_slice(&x.to_le_bytes());
    }
    crate::util::write_atomic(&format!("{}.names", prefix), &nb)?;
    let tied = ties.iter().filter(|&&x| x & 0x7fff != 0).count();
    let mut rep = J::obj();
    rep.set("format", "gl1seq-tee/1")
        .set("pairs", names.len())
        .set("records", records)
        .set("ht_tags_removed", stripped)
        .set("pairs_with_tie_bits", tied)
        .set("pairs_without_report", ties.iter().filter(|&&x| x & 0x8000 != 0).count())
        .set("pairs_failing_checks", bad_pairs)
        .set("minimap2_version", minimap2_vn.as_str())
        .set("report", if ht4 == Some(true) { if minimap2_vn.ends_with("gsq-ht5") { "gsq-ht5" } else { "gsq-ht4" } } else { "gsq-ht3" })
        .set("pairs_with_tie_positions", ht5_pairs)
        .set("footprints", foot_rep)
        .set("reports_only", reports_only)
        .set("keys", kj)
        .set("seconds", clock.s());
    crate::util::write_atomic(&format!("{}.tee.json", prefix), rep.pretty().as_bytes())?;
    if bad_pairs > 0 {
        return Err(Error::check(format!("{} pairs of the original mapping lack one primary record per mate", bad_pairs)));
    }
    Ok(())
}

/// One pair's gsq-ht4 or -ht5 report from its hf:B:I values: bits, flags (number of intervals;
/// 1 << 16: the first is the re-chaining test's chain; 1 << 17: the test ran on no chain; 1 << 18
/// (ht5): four values follow the intervals, per chaining pass the sequence id and position of its
/// last tie, sequence id 0xffffffff when the pass met none or did not run), intervals.
pub fn parse_hf(v: &[u32], f: &mut crate::foot::Foot) -> Result<()> {
    ensure!(v.len() >= 2, "an hf tag with fewer than two values");
    let n = (v[1] & 0xffff) as usize;
    let has_best = v[1] >> 16 & 1 != 0;
    let ht5 = v[1] >> 18 & 1 != 0;
    ensure!(v[1] >> 19 == 0 && v.len() == 2 + 3 * n + if ht5 { 4 } else { 0 } && (!has_best || n >= 1), "a malformed hf tag");
    f.report = true;
    f.flags = crate::foot::ht_flags(v[0]);
    f.best_none = v[1] >> 17 & 1 != 0;
    f.best = None;
    f.kept.clear();
    for i in 0..n {
        let iv = (v[2 + 3 * i], v[3 + 3 * i], v[4 + 3 * i]);
        ensure!(iv.1 <= iv.2, "an hf interval ends before it starts");
        if i == 0 && has_best {
            f.best = Some(iv);
        } else {
            f.kept.push(iv);
        }
    }
    f.ht5 = ht5;
    f.tie = [None, None];
    if ht5 {
        let t = &v[2 + 3 * n..];
        for pass in 0..2 {
            if t[2 * pass] != u32::MAX {
                f.tie[pass] = Some((t[2 * pass], t[2 * pass + 1]));
            }
        }
        // a reported tie is two anchors at one position, which the ht3 bit 32 reports too; bit 32
        // without a position is a pair whose every tie group is alone (no other anchor of its strand
        // within max_dist_x), which ht5 leaves out of its positions
        ensure!(!(f.tie[0].is_some() || f.tie[1].is_some()) || v[0] & 32 != 0, "an hf tag with a tie position but without bit 32");
        ensure!(f.tie[1].is_none() || v[0] & 2048 != 0, "an hf tag with a tie in a re-chaining pass that did not run");
    }
    Ok(())
}

/// Close one pair's report: under gsq-ht4 a pair needs exactly one hf tag (else "no report").
fn finish_report(ties: &mut u16, n_hf: u32, foot: &mut crate::foot::Foot, w: Option<&mut crate::foot::FootWriter>) -> Result<()> {
    if let Some(w) = w {
        if n_hf != 1 {
            *ties |= 0x8000;
            foot.report = false;
            foot.flags = 0;
            foot.best = None;
            foot.best_none = false;
            foot.kept.clear();
            foot.ht5 = false;
            foot.tie = [None, None];
        }
        w.push(foot)?;
    }
    *foot = crate::foot::Foot::default();
    Ok(())
}

fn find_tag(line: &[u8], pat: &[u8]) -> Option<usize> {
    // the optional fields start after the 11th tab
    let mut tabs = 0;
    let mut start = line.len();
    for (i, &c) in line.iter().enumerate() {
        if c == b'\t' {
            tabs += 1;
            if tabs == 11 {
                start = i;
                break;
            }
        }
    }
    if start >= line.len() {
        return None;
    }
    line[start..].windows(pat.len()).position(|w| w == pat).map(|p| start + p)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn hf_reports_of_ht4_and_ht5() {
        let mut f = crate::foot::Foot::default();
        // ht4: bits, flags (2 intervals, the first the re-chaining test's chain), intervals
        parse_hf(&[2048 | 32, 2 | 1 << 16, 0, 100, 250, 3, 7, 9], &mut f).unwrap();
        assert!(f.report && !f.ht5 && f.best == Some((0, 100, 250)) && f.kept == vec![(3, 7, 9)]);
        assert_eq!(f.flags, crate::foot::HT_RECHAIN | crate::foot::HT_DUP_ANCHORS);
        // ht5: four values follow; a tie in the first pass at (2, 5000), none in the second
        parse_hf(&[32, 1 | 1 << 18, 1, 10, 20, 2, 5000, u32::MAX, 0], &mut f).unwrap();
        assert!(f.ht5 && f.tie == [Some((2, 5000)), None] && f.kept == vec![(1, 10, 20)] && f.best.is_none());
        // no tie in either pass
        parse_hf(&[0, 1 << 18, u32::MAX, 0, u32::MAX, 0], &mut f).unwrap();
        assert!(f.ht5 && f.tie == [None, None]);
        // bit 32 without a position: every tie group alone (adversarial E7, substitutions in repeats)
        parse_hf(&[32, 1 << 18, u32::MAX, 0, u32::MAX, 0], &mut f).unwrap();
        assert!(f.ht5 && f.tie == [None, None] && f.flags & crate::foot::HT_DUP_ANCHORS != 0);
        assert!(parse_hf(&[0, 1 << 18, 0, 5, u32::MAX, 0], &mut f).is_err()); // a tie position without bit 32
        assert!(parse_hf(&[32, 1 << 18, 0, 5, 0, 6], &mut f).is_err()); // a re-chaining tie without the pass
        assert!(parse_hf(&[0, 1 << 18, u32::MAX, 0], &mut f).is_err()); // too short
        assert!(parse_hf(&[0, 1 << 19], &mut f).is_err()); // unknown flag
    }
}
