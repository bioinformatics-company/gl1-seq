//! VCF assembly from per-tile parts (call/bcftools-mpileup/4) or batches (/5) and VCF comparison.
//!
//!   gl1seq vcf-assemble (--callplan CALLPLAN.tsv | --tiles REF.tiles) (--parts DIR | --batches LIST)
//!        --out OUT.vcf [--old-vcf OLD.vcf --old-tiles OLD.tiles] [--report FILE]
//!
//! Tile i's computed part is DIR/t<i>.vcf (i counts the tiles in order from 0). With --batches, the
//! called tiles' records come from batch files instead: LIST has a line per bcftools run, its VCF
//! (relative to LIST's folder) and the tiles it called (`b000003.vcf<TAB>4,6,8`); every record must
//! fall in one of its run's tiles, a tile's records must be contiguous, every called tile must be
//! in exactly one run and no reused tile in any, and every run must have the same header. Reused tiles copy
//! the old VCF's records of the old tile, POS moved by the tile's offset. Audited tiles are reused
//! tiles that were called too: their reused records are written and compared with the call (exit
//! status 3 when any audited tile differs). The header is the first
//! part's (or the old VCF's) with the per-process details removed from bcftools' command lines
//! (the region, the output file, the date), so that every arm writes the same header.
//!
//!   gl1seq compare-vcf --a A.vcf --b B.vcf [--report FILE]

use crate::json::J;
use crate::tiles::Tiles;
use crate::util::{create, Args, Clock, Error, Result};
use std::collections::HashMap;
use std::io::{BufRead, BufReader, Read, Seek, SeekFrom, Write};

/// A header line with bcftools' per-process details removed: in every `##bcftools...Command=` line
/// the region (-r/-R), the output file (-o) and the date go, and mpileup's input file becomes
/// `<alignments>` (the full arm and gl1-seq call different BAM files with the same command).
pub fn normalize_header_line(line: &str) -> String {
    if !line.starts_with("##bcftools") {
        return line.to_string();
    }
    let k = match line.find("Command=") {
        Some(k) => k + "Command=".len(),
        None => return line.to_string(),
    };
    let (prefix, rest) = line.split_at(k);
    let body = rest.split("; Date=").next().unwrap_or(rest);
    let toks: Vec<&str> = body.split_whitespace().collect();
    let pairs = ["-r", "--regions", "-R", "--regions-file", "-o", "--output"];
    let mut out: Vec<String> = Vec::new();
    let mut i = 0;
    while i < toks.len() {
        let t = toks[i];
        if pairs.contains(&t) && i + 1 < toks.len() {
            i += 2;
            continue;
        }
        if pairs.iter().any(|p| p.starts_with("--") && t.starts_with(&format!("{}=", p))) {
            i += 1;
            continue;
        }
        out.push(t.to_string());
        i += 1;
    }
    if out.first().map(|x| x == "mpileup").unwrap_or(false) {
        if let Some(last) = out.last_mut() {
            *last = "<alignments>".to_string();
        }
    }
    format!("{}{}", prefix, out.join(" "))
}

struct Body {
    lines: Vec<u8>,
}

fn read_part(path: &str, want_header: bool) -> Result<(Vec<String>, Body)> {
    let mut f = BufReader::new(std::fs::File::open(path).map_err(|e| Error::new(format!("cannot open {}: {}", path, e)))?);
    let mut header = Vec::new();
    let mut body = Vec::new();
    let mut line = String::new();
    loop {
        line.clear();
        if f.read_line(&mut line)? == 0 {
            break;
        }
        if line.starts_with('#') {
            if want_header {
                header.push(normalize_header_line(line.trim_end_matches(['\n', '\r'])));
            }
        } else {
            if !line.ends_with('\n') {
                line.push('\n');
            }
            body.extend_from_slice(line.as_bytes());
        }
    }
    Ok((header, Body { lines: body }))
}

fn pos_of(line: &[u8]) -> Result<(&[u8], u64)> {
    let mut it = line.splitn(3, |&c| c == b'\t');
    let chrom = it.next().ok_or_else(|| Error::new("empty VCF line"))?;
    let p = it.next().ok_or_else(|| Error::new("VCF line without POS"))?;
    let v: u64 = std::str::from_utf8(p).ok().and_then(|x| x.parse().ok()).ok_or_else(|| Error::new("bad VCF POS"))?;
    Ok((chrom, v))
}

/// Byte ranges of each old tile's records in the old VCF: (name, start) -> (from, to).
fn index_old(old_vcf: &str, old_tiles: &Tiles) -> Result<HashMap<(String, u64), (u64, u64)>> {
    let mut f = BufReader::with_capacity(4 << 20, std::fs::File::open(old_vcf).map_err(|e| Error::new(format!("cannot open {}: {}", old_vcf, e)))?);
    let by: HashMap<&str, &Vec<(u64, u64)>> = old_tiles.seqs.iter().map(|(n, _, v)| (n.as_str(), v)).collect();
    let mut out: HashMap<(String, u64), (u64, u64)> = HashMap::new();
    let mut off = 0u64;
    let mut line = Vec::new();
    let mut cur: Option<(String, u64, u64, u64, u64)> = None; // (name, tile start, tile end, from, to)
    loop {
        line.clear();
        let n = f.read_until(b'\n', &mut line)? as u64;
        if n == 0 {
            break;
        }
        if line[0] == b'#' {
            off += n;
            continue;
        }
        let (chrom, pos1) = pos_of(&line)?;
        let p = pos1 - 1;
        let same = cur.as_ref().map(|c| c.0.as_bytes() == chrom && p >= c.1 && p < c.2).unwrap_or(false);
        if !same {
            if let Some(c) = cur.take() {
                ensure!(out.insert((c.0.clone(), c.1), (c.3, c.4)).is_none(), "{}: the records of tile {}:{} are not contiguous (is the VCF sorted?)", old_vcf, c.0, c.1);
            }
            let name = String::from_utf8_lossy(chrom).into_owned();
            let tiles = by.get(name.as_str()).ok_or_else(|| Error::new(format!("{}: a record on {}, which the old tiles do not cover", old_vcf, name)))?;
            let k = tiles.partition_point(|t| t.0 <= p);
            ensure!(k > 0 && p < tiles[k - 1].1, "{}: a record at {}:{} outside the old tiles", old_vcf, name, pos1);
            let (ts, te) = tiles[k - 1];
            cur = Some((name, ts, te, off, off + n));
        } else if let Some(c) = cur.as_mut() {
            c.4 = off + n;
        }
        off += n;
    }
    if let Some(c) = cur.take() {
        ensure!(out.insert((c.0.clone(), c.1), (c.3, c.4)).is_none(), "{}: the records of tile {}:{} are not contiguous", old_vcf, c.0, c.1);
    }
    Ok(out)
}

/// The called tiles' records in batch files (call/bcftools-mpileup/5: many tiles per bcftools run).
/// `list` names each batch file and the tiles (indices into the tile list) it called; every record
/// must fall in one of its batch's tiles, and a tile's records must be contiguous in its file.
/// Returns, per called tile, (batch, from, to) byte ranges (a tile without records has none), the
/// headers of the batches (each normalized), and their paths.
struct Batches {
    paths: Vec<String>,
    headers: Vec<Vec<String>>,
    tile: HashMap<usize, (usize, u64, u64)>,
    member: HashMap<usize, usize>,
}

fn index_batches(list: &str, tiles: &[(String, u64, u64, Option<(u64, u64)>)]) -> Result<Batches> {
    let text = String::from_utf8(crate::util::read_all(list)?).map_err(|_| Error::new(format!("{} is not text", list)))?;
    let base = std::path::Path::new(list).parent().map(|p| p.to_path_buf()).unwrap_or_default();
    let mut b = Batches { paths: Vec::new(), headers: Vec::new(), tile: HashMap::new(), member: HashMap::new() };
    for (bi, line) in text.lines().filter(|l| !l.is_empty() && !l.starts_with('#')).enumerate() {
        let (p, idx) = line.split_once('\t').ok_or_else(|| Error::new(format!("{}: bad line {}", list, line)))?;
        let path = if std::path::Path::new(p).is_absolute() { p.to_string() } else { base.join(p).to_string_lossy().into_owned() };
        // the batch's tiles by sequence, sorted by start: (start, end, tile index)
        let mut by: HashMap<&str, Vec<(u64, u64, usize)>> = HashMap::new();
        for x in idx.split(',').filter(|x| !x.is_empty()) {
            let i: usize = x.parse().map_err(|_| Error::new(format!("{}: bad tile index {}", list, x)))?;
            ensure!(i < tiles.len(), "{}: tile {} is beyond the {} tiles", list, i, tiles.len());
            ensure!(b.member.insert(i, bi).is_none(), "{}: tile {} is in two batches", list, i);
            by.entry(tiles[i].0.as_str()).or_default().push((tiles[i].1, tiles[i].2, i));
        }
        for v in by.values_mut() {
            v.sort();
            for w in v.windows(2) {
                ensure!(w[0].1 <= w[1].0, "{}: two tiles of batch {} overlap", list, bi);
            }
        }
        let mut f = BufReader::with_capacity(4 << 20, std::fs::File::open(&path).map_err(|e| Error::new(format!("cannot open {}: {}", path, e)))?);
        let mut header = Vec::new();
        let mut off = 0u64;
        let mut line = Vec::new();
        let mut cur: Option<(usize, u64, u64)> = None; // (tile, from, to)
        let mut done: std::collections::HashSet<usize> = std::collections::HashSet::new();
        loop {
            line.clear();
            let n = f.read_until(b'\n', &mut line)? as u64;
            if n == 0 {
                break;
            }
            if line[0] == b'#' {
                ensure!(cur.is_none(), "{}: a header line after records", path);
                header.push(normalize_header_line(String::from_utf8_lossy(&line).trim_end_matches(['\n', '\r'])));
                off += n;
                continue;
            }
            ensure!(line.ends_with(b"\n"), "{}: the last record has no newline (was the file cut?)", path);
            let (chrom, pos1) = pos_of(&line)?;
            let p = pos1 - 1;
            let name = std::str::from_utf8(chrom).map_err(|_| Error::new("bad VCF CHROM"))?;
            let v = by.get(name).ok_or_else(|| Error::new(format!("{}: a record on {}, where batch {} calls no tile", path, name, bi)))?;
            let k = v.partition_point(|t| t.0 <= p);
            ensure!(k > 0 && p < v[k - 1].1, "{}: a record at {}:{} outside the tiles of batch {}", path, name, pos1, bi);
            let ti = v[k - 1].2;
            match cur.as_mut() {
                Some(c) if c.0 == ti => c.2 = off + n,
                _ => {
                    if let Some(c) = cur.take() {
                        b.tile.insert(c.0, (bi, c.1, c.2));
                        done.insert(c.0);
                    }
                    ensure!(!done.contains(&ti), "{}: the records of tile {} are not contiguous", path, ti);
                    cur = Some((ti, off, off + n));
                }
            }
            off += n;
        }
        if let Some(c) = cur.take() {
            b.tile.insert(c.0, (bi, c.1, c.2));
        }
        ensure!(header.last().map(|l| l.starts_with("#CHROM")).unwrap_or(false), "{}: no VCF header", path);
        b.paths.push(path);
        b.headers.push(header);
    }
    Ok(b)
}

/// The batch files vcf-assemble keeps open at once (see `assemble_main`).
const BATCH_FILES_OPEN: usize = 64;

pub fn assemble_main(a: &Args) -> Result<()> {
    let clock = Clock::start();
    let callplan = a.opt("callplan");
    let tiles_path = a.opt("tiles");
    let parts = a.opt("parts").unwrap_or_default();
    let batches_list = a.opt("batches");
    let out = a.req("out")?;
    let old_vcf = a.opt("old-vcf");
    let old_tiles = a.opt("old-tiles");
    let report = a.opt("report");
    a.finish()?;
    ensure!(batches_list.is_some() != !parts.is_empty(), "vcf-assemble: give --parts DIR (a file per tile) or --batches LIST");
    // the tile list: (name, start, end, reuse from (old start, old end)); audited tiles
    let mut list: Vec<(String, u64, u64, Option<(u64, u64)>)> = Vec::new();
    let mut audit: Vec<bool> = Vec::new();
    match (&callplan, &tiles_path) {
        (Some(cp), None) => {
            let text = String::from_utf8(crate::util::read_all(cp)?).map_err(|_| Error::new("bad call plan"))?;
            for line in text.lines() {
                let f: Vec<&str> = line.split('\t').collect();
                ensure!(f.len() == 6, "{}: bad line {}", cp, line);
                let (s, e): (u64, u64) = (f[1].parse().map_err(|_| Error::new("bad call plan"))?, f[2].parse().map_err(|_| Error::new("bad call plan"))?);
                ensure!(f[3] == "reuse" || f[3] == "audit" || f[3] == "call", "{}: bad decision {}", cp, f[3]);
                let src = if f[3] != "call" { Some((f[4].parse().map_err(|_| Error::new("bad call plan"))?, f[5].parse().map_err(|_| Error::new("bad call plan"))?)) } else { None };
                list.push((f[0].to_string(), s, e, src));
                audit.push(f[3] == "audit");
            }
        }
        (None, Some(tp)) => {
            for (n, _, v) in Tiles::load(tp)?.seqs {
                for (s, e) in v {
                    list.push((n.clone(), s, e, None));
                    audit.push(false);
                }
            }
        }
        _ => bail!("vcf-assemble: give --callplan or --tiles"),
    }
    let reuse_any = list.iter().any(|x| x.3.is_some());
    let old_index = if reuse_any {
        let ov = old_vcf.clone().ok_or_else(|| Error::new("vcf-assemble: reused tiles need --old-vcf and --old-tiles"))?;
        let ot = Tiles::load(&old_tiles.clone().ok_or_else(|| Error::new("vcf-assemble: reused tiles need --old-tiles"))?)?;
        Some((ov.clone(), index_old(&ov, &ot)?))
    } else {
        None
    };
    let batches = match &batches_list {
        Some(l) => {
            let b = index_batches(l, &list)?;
            for i in 0..list.len() {
                let called = list[i].3.is_none() || audit[i];
                ensure!(called == b.member.contains_key(&i), "{}: tile {} is {} but {} a batch", l, i,
                        if called { "called" } else { "reused" }, if called { "in no" } else { "in" });
            }
            for (k, h) in b.headers.iter().enumerate() {
                // every batch must have the same header (same caller, options, contigs, sample)
                ensure!(h == &b.headers[0], "{}: its header differs from the first batch's", b.paths[k]);
            }
            Some(b)
        }
        None => None,
    };
    // 5.9.1: a batch file is opened when one of its tiles is read, and at most BATCH_FILES_OPEN
    // stay open (the least recently used is closed): an arm that calls during its merge writes a
    // few batches per announced run of sequences, thousands on a whole genome, and opening them all
    // at once ran past the usual limit of 1,024 open files on NA12878 (5.9.0)
    let mut open: Vec<(usize, std::fs::File)> = Vec::new(); // most recently used last
    // a called tile's header and records: from its part file, or from its batch
    let mut called_body = |i: usize| -> Result<(Vec<String>, Body)> {
        match &batches {
            None => read_part(&format!("{}/t{:06}.vcf", parts, i), true),
            Some(b) => {
                let bi = b.member[&i];
                let mut lines = Vec::new();
                if let Some(&(_, from, to)) = b.tile.get(&i) {
                    let entry = match open.iter().position(|x| x.0 == bi) {
                        Some(k) => open.remove(k),
                        None => {
                            if open.len() >= BATCH_FILES_OPEN {
                                open.remove(0);
                            }
                            let f = std::fs::File::open(&b.paths[bi]).map_err(|e| Error::new(format!("cannot open {}: {}", b.paths[bi], e)))?;
                            (bi, f)
                        }
                    };
                    open.push(entry);
                    let f = &mut open.last_mut().expect("just pushed").1;
                    f.seek(SeekFrom::Start(from))?;
                    lines.resize((to - from) as usize, 0);
                    f.read_exact(&mut lines)?;
                }
                Ok((b.headers[bi].clone(), Body { lines }))
            }
        }
    };
    // header
    let first_called = (0..list.len()).find(|&i| list[i].3.is_none() || audit[i]);
    let header: Vec<String> = match first_called {
        Some(i) => called_body(i)?.0,
        None => {
            let ov = old_vcf.clone().unwrap();
            let mut h = Vec::new();
            for line in BufReader::new(std::fs::File::open(&ov)?).lines() {
                let line = line?;
                if !line.starts_with('#') {
                    break;
                }
                h.push(normalize_header_line(&line));
            }
            h
        }
    };
    ensure!(header.last().map(|l| l.starts_with("#CHROM")).unwrap_or(false), "the VCF header has no #CHROM line");
    let mut w = create(&format!("{}.tmp", out))?;
    for l in &header {
        w.write_all(l.as_bytes())?;
        w.write_all(b"\n")?;
    }
    let mut old_f = match &old_index {
        Some((p, _)) => Some(std::fs::File::open(p)?),
        None => None,
    };
    let (mut records, mut reused_records, mut called_records) = (0u64, 0u64, 0u64);
    let (mut audited_tiles, mut audited_records) = (0u64, 0u64);
    let mut bad_audit: Vec<String> = Vec::new();
    let mut buf = Vec::new();
    let mut moved: Vec<u8> = Vec::new();
    for (i, (nm, s, e, src)) in list.iter().enumerate() {
        match src {
            None => {
                let path = match &batches {
                    None => format!("{}/t{:06}.vcf", parts, i),
                    Some(b) => format!("{} (tile {})", b.paths[b.member[&i]], i),
                };
                let (h, body) = called_body(i)?;
                // every part must have the same header (same caller, options, contigs, sample)
                ensure!(h == header, "{}: its header differs from the first part's", path);
                for line in body.lines.split_inclusive(|&c| c == b'\n') {
                    let (chrom, pos1) = pos_of(line)?;
                    ensure!(chrom == nm.as_bytes() && pos1 > *s && pos1 <= *e, "{}: a record at {}:{} outside its tile {}:{}-{}", path, String::from_utf8_lossy(chrom), pos1, nm, s + 1, e);
                    records += 1;
                    called_records += 1;
                }
                w.write_all(&body.lines)?;
            }
            Some((os, oe)) => {
                let (_, idx) = old_index.as_ref().unwrap();
                let shift = *s as i64 - *os as i64;
                ensure!(oe - os == e - s, "tile {}:{} reuses an old tile of another length", nm, s);
                moved.clear();
                if let Some(&(from, to)) = idx.get(&(nm.clone(), *os)) {
                    let f = old_f.as_mut().unwrap();
                    f.seek(SeekFrom::Start(from))?;
                    buf.resize((to - from) as usize, 0);
                    f.read_exact(&mut buf)?;
                    for line in buf.split_inclusive(|&c| c == b'\n') {
                        records += 1;
                        reused_records += 1;
                        if shift == 0 {
                            moved.extend_from_slice(line);
                        } else {
                            let (chrom, pos1) = pos_of(line)?;
                            let rest = &line[chrom.len() + 1..];
                            let tab = rest.iter().position(|&c| c == b'\t').ok_or_else(|| Error::new("bad VCF line"))?;
                            moved.extend_from_slice(chrom);
                            moved.extend_from_slice(format!("\t{}", pos1 as i64 + shift).as_bytes());
                            moved.extend_from_slice(&rest[tab..]);
                        }
                    }
                }
                w.write_all(&moved)?;
                if audit[i] {
                    // the tile was called too: its records must be the reused ones
                    let path = match &batches {
                        None => format!("{}/t{:06}.vcf", parts, i),
                        Some(b) => format!("{} (tile {})", b.paths[b.member[&i]], i),
                    };
                    let (h, body) = called_body(i)?;
                    ensure!(h == header, "{}: its header differs from the first part's", path);
                    audited_tiles += 1;
                    audited_records += body.lines.split_inclusive(|&c| c == b'\n').count() as u64;
                    if body.lines != moved {
                        bad_audit.push(format!("{}:{}-{}", nm, s + 1, e));
                    }
                }
            }
        }
    }
    w.flush()?;
    drop(w);
    std::fs::rename(format!("{}.tmp", out), &out)?;
    let mut rep = J::obj();
    rep.set("format", "gl1seq-vcf-assemble/1")
        .set("tiles", list.len())
        .set("reused_tiles", list.iter().filter(|x| x.3.is_some()).count())
        .set("records", records)
        .set("reused_records", reused_records)
        .set("called_records", called_records)
        .set("audit", J::obj().set("tiles", audited_tiles).set("records", audited_records).set("differing_tiles", bad_audit.len())
            .set("examples", J::from(bad_audit.iter().take(5).cloned().collect::<Vec<_>>())).clone())
        .set("seconds", clock.s());
    if let Some(p) = report {
        crate::util::write_atomic(&p, rep.pretty().as_bytes())?;
    }
    println!("{}", rep.to_string());
    if !bad_audit.is_empty() {
        return Err(Error::check(format!("the call audit found {} tiles whose call differs from the reused records (first {})", bad_audit.len(), bad_audit[0])));
    }
    Ok(())
}

struct VcfLines {
    r: BufReader<std::fs::File>,
    header: Vec<String>,
    pending: Option<String>,
}

impl VcfLines {
    fn open(p: &str) -> Result<VcfLines> {
        let mut r = BufReader::with_capacity(4 << 20, std::fs::File::open(p).map_err(|e| Error::new(format!("cannot open {}: {}", p, e)))?);
        let mut header = Vec::new();
        let mut pending = None;
        loop {
            let mut l = String::new();
            if r.read_line(&mut l)? == 0 {
                break;
            }
            if l.starts_with('#') {
                let t = l.trim_end_matches(['\n', '\r']).to_string();
                if !(t.starts_with("##bcftools_") || t.starts_with("##fileDate") || t.starts_with("##source=")) {
                    header.push(t);
                }
            } else {
                pending = Some(l);
                break;
            }
        }
        Ok(VcfLines { r, header, pending })
    }

    fn next(&mut self) -> Result<Option<String>> {
        if let Some(l) = self.pending.take() {
            return Ok(Some(l));
        }
        let mut l = String::new();
        if self.r.read_line(&mut l)? == 0 {
            return Ok(None);
        }
        Ok(Some(l))
    }
}

/// Record-level concordance of two VCF files by position: per (CHROM, POS), records paired first
/// by identical lines, then by REF and ALT; a pair with the same first-sample genotype differs in
/// annotations only (QUAL, INFO, other FORMAT fields). Counted for all records, SNVs and others.
struct Conc {
    c: [[u64; 5]; 3], // [all, snv, other][equal, annotations, genotype, only_a, only_b]
}

const CONC_NAMES: [&str; 5] = ["equal", "same_genotype_other_fields_differ", "genotype_differs", "only_a", "only_b"];

fn vcf_fields(l: &str) -> Vec<&str> {
    l.trim_end_matches(['\n', '\r']).split('\t').collect()
}

fn vcf_type(f: &[&str]) -> usize {
    if f.len() > 4 && f[3].len() == 1 && f[4].split(',').all(|x| x.len() == 1 && x != "*" && x != ".") {
        1
    } else {
        2
    }
}

fn vcf_gt<'a>(f: &[&'a str]) -> &'a str {
    if f.len() < 10 {
        return "";
    }
    match f[8].split(':').position(|k| k == "GT") {
        Some(i) => f[9].split(':').nth(i).unwrap_or(""),
        None => "",
    }
}

impl Conc {
    fn add(&mut self, t: usize, k: usize) {
        self.c[0][k] += 1;
        self.c[t][k] += 1;
    }

    /// Compare the records of both files at one position.
    fn group(&mut self, a: &mut Vec<String>, b: &mut Vec<String>) {
        // identical lines
        let mut i = 0;
        while i < a.len() {
            if let Some(j) = b.iter().position(|y| *y == a[i]) {
                let t = vcf_type(&vcf_fields(&a[i]));
                self.add(t, 0);
                a.swap_remove(i);
                b.swap_remove(j);
            } else {
                i += 1;
            }
        }
        // the same alleles
        let mut i = 0;
        while i < a.len() {
            let fa = vcf_fields(&a[i]);
            let found = b.iter().position(|y| {
                let fb = vcf_fields(y);
                fb.len() > 4 && fa.len() > 4 && fb[3] == fa[3] && fb[4] == fa[4]
            });
            if let Some(j) = found {
                let fb = vcf_fields(&b[j]);
                let t = vcf_type(&fa);
                self.add(t, if vcf_gt(&fa) == vcf_gt(&fb) { 1 } else { 2 });
                drop(fb);
                a.swap_remove(i);
                b.swap_remove(j);
            } else {
                i += 1;
            }
        }
        for x in a.drain(..) {
            self.add(vcf_type(&vcf_fields(&x)), 3);
        }
        for y in b.drain(..) {
            self.add(vcf_type(&vcf_fields(&y)), 4);
        }
    }

    fn json(&self) -> J {
        let mut o = J::obj();
        for (ti, tn) in ["all", "snv", "other"].iter().enumerate() {
            let mut x = J::obj();
            for (k, n) in CONC_NAMES.iter().enumerate() {
                x.set(n, self.c[ti][k]);
            }
            o.set(tn, x);
        }
        o
    }
}

/// The position key of a record: (contig rank, POS); contigs ranked by the header's ##contig lines,
/// then by first appearance.
fn vcf_key(l: &str, rank: &mut HashMap<String, u64>) -> Result<(u64, u64)> {
    let mut it = l.splitn(3, '\t');
    let chrom = it.next().unwrap_or("");
    let pos: u64 = it
        .next()
        .and_then(|x| x.parse().ok())
        .ok_or_else(|| Error::new(format!("bad VCF record: {}", l.chars().take(80).collect::<String>())))?;
    let n = rank.len() as u64;
    let r = *rank.entry(chrom.to_string()).or_insert(1_000_000 + n);
    Ok((r, pos))
}

fn concordance(pa: &str, pb: &str) -> Result<J> {
    let mut va = VcfLines::open(pa)?;
    let mut vb = VcfLines::open(pb)?;
    let mut rank: HashMap<String, u64> = HashMap::new();
    for h in va.header.iter().chain(vb.header.iter()) {
        if let Some(rest) = h.strip_prefix("##contig=<ID=") {
            let id: String = rest.chars().take_while(|&c| c != ',' && c != '>').collect();
            let n = rank.len() as u64;
            rank.entry(id).or_insert(n);
        }
    }
    let mut conc = Conc { c: [[0; 5]; 3] };
    let (mut xa, mut xb) = (va.next()?, vb.next()?);
    let (mut ga, mut gb): (Vec<String>, Vec<String>) = (Vec::new(), Vec::new());
    let mut last = (0u64, 0u64);
    while xa.is_some() || xb.is_some() {
        let ka = match &xa {
            Some(l) => Some(vcf_key(l, &mut rank)?),
            None => None,
        };
        let kb = match &xb {
            Some(l) => Some(vcf_key(l, &mut rank)?),
            None => None,
        };
        let k = match (ka, kb) {
            (Some(x), Some(y)) => x.min(y),
            (Some(x), None) => x,
            (None, Some(y)) => y,
            (None, None) => break,
        };
        ensure!(k >= last, "the VCF records are not sorted by position (at {:?})", k);
        last = k;
        while let Some(l) = xa.take() {
            if vcf_key(&l, &mut rank)? == k {
                ga.push(l);
                xa = va.next()?;
            } else {
                xa = Some(l);
                break;
            }
        }
        while let Some(l) = xb.take() {
            if vcf_key(&l, &mut rank)? == k {
                gb.push(l);
                xb = vb.next()?;
            } else {
                xb = Some(l);
                break;
            }
        }
        conc.group(&mut ga, &mut gb);
    }
    Ok(conc.json())
}

pub fn compare_main(a: &Args) -> Result<()> {
    let clock = Clock::start();
    let pa = a.req("a")?;
    let pb = a.req("b")?;
    let report = a.opt("report");
    a.finish()?;
    let mut va = VcfLines::open(&pa)?;
    let mut vb = VcfLines::open(&pb)?;
    let (mut na, mut nb) = (0u64, 0u64);
    let mut first: Option<J> = None;
    loop {
        let (x, y) = (va.next()?, vb.next()?);
        if x.is_none() && y.is_none() {
            break;
        }
        na += x.is_some() as u64;
        nb += y.is_some() as u64;
        if x != y && first.is_none() {
            first = Some(J::obj()
                .set("record", na.max(nb))
                .set("a", x.as_deref().map(|s| J::from(s.trim_end())).unwrap_or(J::Null))
                .set("b", y.as_deref().map(|s| J::from(s.trim_end())).unwrap_or(J::Null))
                .clone());
        }
    }
    let eq = first.is_none();
    let header_equal = va.header == vb.header;
    // equal files need no concordance pass: every record is equal
    let conc = if eq {
        let mut c = Conc { c: [[0; 5]; 3] };
        let mut v = VcfLines::open(&pa)?;
        while let Some(l) = v.next()? {
            c.add(vcf_type(&vcf_fields(&l)), 0);
        }
        c.json()
    } else {
        concordance(&pa, &pb)?
    };
    let mut rep = J::obj();
    rep.set("format", "gl1seq-compare-vcf/2")
        .set("a", pa.as_str())
        .set("b", pb.as_str())
        .set("records_a", na)
        .set("records_b", nb)
        .set("bodies_equal", eq)
        .set("headers_equal", header_equal)
        .set("first_difference", first.unwrap_or(J::Null))
        .set("concordance", conc)
        .set("seconds", clock.s());
    if let Some(p) = report {
        crate::util::write_atomic(&p, rep.pretty().as_bytes())?;
    }
    println!("{}", rep.to_string());
    if !eq {
        return Err(Error::check("the VCF records differ"));
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn rec(pos: u64, r: &str, a: &str, qual: &str, gt: &str) -> String {
        format!("chr1\t{}\t.\t{}\t{}\t{}\t.\tDP=5\tGT:PL\t{}:0,3,30\n", pos, r, a, qual, gt)
    }

    #[test]
    fn concordance_of_one_position() {
        let mut c = Conc { c: [[0; 5]; 3] };
        let mut a = vec![rec(5, "A", "G", "30", "1/1"), rec(5, "AT", "A", "20", "0/1"), rec(5, "A", "C", "9", "0/1")];
        let mut b = vec![rec(5, "A", "G", "30", "1/1"), rec(5, "AT", "A", "21", "0/1"), rec(5, "A", "T", "9", "0/1")];
        c.group(&mut a, &mut b);
        // SNV identical; indel same genotype, other QUAL; A>C missed, A>T extra
        assert_eq!(c.c[0], [1, 1, 0, 1, 1]);
        assert_eq!(c.c[1], [1, 0, 0, 1, 1]);
        assert_eq!(c.c[2], [0, 1, 0, 0, 0]);
        let mut a = vec![rec(9, "C", "T", "50", "0/1")];
        let mut b = vec![rec(9, "C", "T", "50", "1/1")];
        c.group(&mut a, &mut b);
        assert_eq!(c.c[0][2], 1);
        assert!(a.is_empty() && b.is_empty());
    }

    #[test]
    fn variant_types() {
        assert_eq!(vcf_type(&vcf_fields(&rec(1, "A", "G,T", "1", "1/2"))), 1);
        assert_eq!(vcf_type(&vcf_fields(&rec(1, "A", "AT", "1", "0/1"))), 2);
        assert_eq!(vcf_type(&vcf_fields(&rec(1, "A", "*", "1", "0/1"))), 2);
        assert_eq!(vcf_gt(&vcf_fields(&rec(1, "A", "G", "1", "0|1"))), "0|1");
    }
}
