//! Errors, command-line arguments, files and small helpers shared by every subcommand.

use std::collections::BTreeMap;
use std::fmt;
use std::fs::File;
use std::io::{self, BufReader, BufWriter, Read, Write};
use std::path::Path;
use std::time::Instant;

/// The engine's error: a message for the user. Every failure stops the run with exit status 2
/// (bad input or a broken binding) or 3 (a check found a difference), never with partial output
/// presented as complete.
#[derive(Debug)]
pub struct Error {
    pub msg: String,
    pub code: i32,
}

impl Error {
    pub fn new<S: Into<String>>(msg: S) -> Error {
        Error { msg: msg.into(), code: 2 }
    }
    pub fn check<S: Into<String>>(msg: S) -> Error {
        Error { msg: msg.into(), code: 3 }
    }
}

impl fmt::Display for Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(&self.msg)
    }
}

impl From<io::Error> for Error {
    fn from(e: io::Error) -> Error {
        Error::new(format!("I/O error: {}", e))
    }
}

pub type Result<T> = std::result::Result<T, Error>;

#[macro_export]
macro_rules! bail {
    ($($t:tt)*) => { return Err($crate::util::Error::new(format!($($t)*))) };
}

#[macro_export]
macro_rules! ensure {
    ($c:expr, $($t:tt)*) => { if !$c { return Err($crate::util::Error::new(format!($($t)*))); } };
}

/// `--name value` options and `--flag` switches, in any order, plus positional arguments.
pub struct Args {
    pub cmd: String,
    vals: BTreeMap<String, Vec<String>>,
    flags: Vec<String>,
    pub pos: Vec<String>,
    used: std::cell::RefCell<Vec<String>>,
}

impl Args {
    /// Parse `argv[2..]`; `switches` names the options that take no value.
    pub fn parse(cmd: &str, argv: &[String], switches: &[&str]) -> Result<Args> {
        let mut vals: BTreeMap<String, Vec<String>> = BTreeMap::new();
        let mut flags = Vec::new();
        let mut pos = Vec::new();
        let mut i = 0;
        while i < argv.len() {
            let a = &argv[i];
            if let Some(name) = a.strip_prefix("--") {
                if let Some((k, v)) = name.split_once('=') {
                    vals.entry(k.to_string()).or_default().push(v.to_string());
                } else if switches.contains(&name) {
                    flags.push(name.to_string());
                } else {
                    if i + 1 >= argv.len() {
                        bail!("{}: --{} needs a value", cmd, name);
                    }
                    vals.entry(name.to_string()).or_default().push(argv[i + 1].clone());
                    i += 1;
                }
            } else {
                pos.push(a.clone());
            }
            i += 1;
        }
        Ok(Args { cmd: cmd.to_string(), vals, flags, pos, used: Default::default() })
    }

    fn mark(&self, k: &str) {
        self.used.borrow_mut().push(k.to_string());
    }

    pub fn opt(&self, k: &str) -> Option<String> {
        self.mark(k);
        self.vals.get(k).and_then(|v| v.last().cloned())
    }

    pub fn all(&self, k: &str) -> Vec<String> {
        self.mark(k);
        self.vals.get(k).cloned().unwrap_or_default()
    }

    pub fn req(&self, k: &str) -> Result<String> {
        self.opt(k).ok_or_else(|| Error::new(format!("{}: --{} is required", self.cmd, k)))
    }

    pub fn flag(&self, k: &str) -> bool {
        self.mark(k);
        self.flags.iter().any(|x| x == k)
    }

    pub fn num<T: std::str::FromStr>(&self, k: &str, default: T) -> Result<T> {
        match self.opt(k) {
            None => Ok(default),
            Some(s) => s.parse::<T>().map_err(|_| Error::new(format!("{}: --{} {} is not a valid number", self.cmd, k, s))),
        }
    }

    pub fn req_num<T: std::str::FromStr>(&self, k: &str) -> Result<T> {
        let s = self.req(k)?;
        s.parse::<T>().map_err(|_| Error::new(format!("{}: --{} {} is not a valid number", self.cmd, k, s)))
    }

    /// Refuse options the subcommand did not read (a misspelt option must not be ignored).
    pub fn finish(&self) -> Result<()> {
        let used = self.used.borrow();
        for k in self.vals.keys().chain(self.flags.iter()) {
            if !used.iter().any(|u| u == k) {
                bail!("{}: unknown option --{}", self.cmd, k);
            }
        }
        Ok(())
    }
}

pub fn open_read(path: &str) -> Result<BufReader<File>> {
    let f = File::open(path).map_err(|e| Error::new(format!("cannot open {}: {}", path, e)))?;
    Ok(BufReader::with_capacity(1 << 20, f))
}

pub fn create(path: &str) -> Result<BufWriter<File>> {
    let f = File::create(path).map_err(|e| Error::new(format!("cannot create {}: {}", path, e)))?;
    Ok(BufWriter::with_capacity(1 << 20, f))
}

/// Write a file atomically: to `path.tmp`, then renamed over `path`.
pub fn write_atomic(path: &str, data: &[u8]) -> Result<()> {
    let tmp = format!("{}.tmp", path);
    {
        let mut f = create(&tmp)?;
        f.write_all(data)?;
        f.flush()?;
    }
    std::fs::rename(&tmp, path).map_err(|e| Error::new(format!("cannot rename {} to {}: {}", tmp, path, e)))?;
    Ok(())
}

/// A file of fixed-size little-endian values after a 16-byte header (8-byte magic, u64 count),
/// read straight into its final vector in 4 MiB chunks: the memory peak is the vector itself (name
/// fingerprints and tie bits of 300 million pairs are read while the aligner loads its index).
pub fn read_values<T, F: Fn(&[u8]) -> T>(path: &str, magic: &[u8; 8], width: usize, conv: F) -> Result<Vec<T>> {
    let mut f = open_read(path)?;
    let mut head = [0u8; 16];
    f.read_exact(&mut head).map_err(|_| Error::new(format!("{} is too short", path)))?;
    ensure!(&head[..8] == magic, "{} is not a gl1seq {} file", path, String::from_utf8_lossy(&magic[3..]).to_lowercase());
    let n = le_u64(&head[8..16]) as usize;
    ensure!(file_size(path)? == 16 + (width * n) as u64, "{} has the wrong size", path);
    let mut v = Vec::with_capacity(n);
    let mut buf = vec![0u8; (4 << 20) / width * width];
    let mut left = n * width;
    while left > 0 {
        let take = left.min(buf.len());
        f.read_exact(&mut buf[..take]).map_err(|e| Error::new(format!("reading {}: {}", path, e)))?;
        for c in buf[..take].chunks_exact(width) {
            v.push(conv(c));
        }
        left -= take;
    }
    Ok(v)
}

pub fn read_all(path: &str) -> Result<Vec<u8>> {
    let mut v = Vec::new();
    open_read(path)?.read_to_end(&mut v)?;
    Ok(v)
}

pub fn file_size(path: &str) -> Result<u64> {
    Ok(std::fs::metadata(path).map_err(|e| Error::new(format!("cannot stat {}: {}", path, e)))?.len())
}

pub fn exists(path: &str) -> bool {
    Path::new(path).exists()
}

/// Read exactly `buf.len()` bytes, or report a truncated file.
pub fn read_exact_or<R: Read>(r: &mut R, buf: &mut [u8], what: &str) -> Result<()> {
    r.read_exact(buf).map_err(|e| {
        if e.kind() == io::ErrorKind::UnexpectedEof {
            Error::new(format!("{} is truncated", what))
        } else {
            Error::from(e)
        }
    })
}

/// Read as many bytes as available up to `buf.len()`, retrying short reads (pipes, FIFOs).
pub fn read_full<R: Read>(r: &mut R, buf: &mut [u8]) -> io::Result<usize> {
    let mut n = 0;
    while n < buf.len() {
        match r.read(&mut buf[n..]) {
            Ok(0) => break,
            Ok(k) => n += k,
            Err(e) if e.kind() == io::ErrorKind::Interrupted => continue,
            Err(e) => return Err(e),
        }
    }
    Ok(n)
}

pub fn le_u16(b: &[u8]) -> u16 {
    u16::from_le_bytes([b[0], b[1]])
}
pub fn le_u32(b: &[u8]) -> u32 {
    u32::from_le_bytes([b[0], b[1], b[2], b[3]])
}
pub fn le_i32(b: &[u8]) -> i32 {
    i32::from_le_bytes([b[0], b[1], b[2], b[3]])
}
pub fn le_u64(b: &[u8]) -> u64 {
    u64::from_le_bytes([b[0], b[1], b[2], b[3], b[4], b[5], b[6], b[7]])
}

/// A wall clock for the run reports.
pub struct Clock(Instant);

impl Clock {
    pub fn start() -> Clock {
        Clock(Instant::now())
    }
    pub fn s(&self) -> f64 {
        self.0.elapsed().as_secs_f64()
    }
}

/// The calling thread's CPU time (user + system) in seconds, from /proc/thread-self/stat (Linux, in
/// clock ticks of 1/100 s); 0 where that is not readable.
pub fn thread_cpu_seconds() -> f64 {
    let s = match std::fs::read_to_string("/proc/thread-self/stat") {
        Ok(s) => s,
        Err(_) => return 0.0,
    };
    // the fields after the command name, which is in parentheses and may hold spaces
    let rest = match s.rfind(')') {
        Some(i) => &s[i + 1..],
        None => return 0.0,
    };
    let f: Vec<&str> = rest.split_whitespace().collect();
    if f.len() < 13 {
        return 0.0;
    }
    let t = |i: usize| f[i].parse::<u64>().unwrap_or(0);
    (t(11) + t(12)) as f64 / 100.0
}

/// A fixed-size bit set indexed by u64 (pair ordinals), with a compact file form.
#[derive(Clone)]
pub struct Bits {
    pub n: u64,
    pub w: Vec<u64>,
}

impl Bits {
    pub fn new(n: u64) -> Bits {
        Bits { n, w: vec![0; ((n + 63) / 64) as usize] }
    }
    #[inline]
    pub fn set(&mut self, i: u64) {
        self.w[(i >> 6) as usize] |= 1u64 << (i & 63);
    }
    #[inline]
    pub fn get(&self, i: u64) -> bool {
        i < self.n && (self.w[(i >> 6) as usize] >> (i & 63)) & 1 == 1
    }
    pub fn grow(&mut self, n: u64) {
        if n > self.n {
            self.n = n;
            self.w.resize(((n + 63) / 64) as usize, 0);
        }
    }
    pub fn count(&self) -> u64 {
        self.w.iter().map(|x| x.count_ones() as u64).sum()
    }
    const MAGIC: &'static [u8; 8] = b"GL1BITS1";
    pub fn save(&self, path: &str) -> Result<()> {
        let mut out = Vec::with_capacity(16 + self.w.len() * 8);
        out.extend_from_slice(Self::MAGIC);
        out.extend_from_slice(&self.n.to_le_bytes());
        for x in &self.w {
            out.extend_from_slice(&x.to_le_bytes());
        }
        write_atomic(path, &out)
    }
    pub fn load(path: &str) -> Result<Bits> {
        let b = read_all(path)?;
        ensure!(b.len() >= 16 && &b[..8] == Self::MAGIC, "{} is not a gl1seq bit set", path);
        let n = le_u64(&b[8..16]);
        let nw = ((n + 63) / 64) as usize;
        ensure!(b.len() == 16 + nw * 8, "{} has the wrong size", path);
        let w = (0..nw).map(|i| le_u64(&b[16 + i * 8..])).collect();
        Ok(Bits { n, w })
    }
}

/// Parse a hexadecimal string (a key or a digest).
pub fn from_hex(s: &str) -> Result<Vec<u8>> {
    ensure!(s.len() % 2 == 0, "{} is not hexadecimal", s);
    (0..s.len() / 2)
        .map(|i| u8::from_str_radix(&s[2 * i..2 * i + 2], 16).map_err(|_| Error::new(format!("{} is not hexadecimal", s))))
        .collect()
}

pub fn to_hex(b: &[u8]) -> String {
    let mut s = String::with_capacity(b.len() * 2);
    for x in b {
        s.push_str(&format!("{:02x}", x));
    }
    s
}

/// The number of threads to use: the option, else the processor count.
pub fn threads(a: &Args) -> Result<usize> {
    let d = std::thread::available_parallelism().map(|x| x.get()).unwrap_or(4);
    let n: usize = a.num("threads", d)?;
    Ok(n.max(1))
}

/// A queue of byte chunks between threads that holds up to `budget` bytes (5.10): `send` waits
/// while the chunks queued come to `budget` or more (a chunk is taken whenever the queue is empty,
/// however long), `recv` (the iterator) waits for a chunk and ends when every sender is gone. When
/// the receiver is dropped, sending fails. classify's output streams use it so that the read pass
/// can run ahead of an aligner that is still loading its index, instead of waiting at four chunks.
pub struct ByteQueue {
    m: std::sync::Mutex<ByteQueueState>,
    cv: std::sync::Condvar,
    budget: usize,
}

struct ByteQueueState {
    q: std::collections::VecDeque<Vec<u8>>,
    bytes: usize,
    senders: usize,
    receiver: bool,
    peak: usize,
}

pub struct ByteSender(std::sync::Arc<ByteQueue>);
pub struct ByteReceiver(std::sync::Arc<ByteQueue>);

pub fn byte_queue(budget: usize) -> (ByteSender, ByteReceiver) {
    let q = std::sync::Arc::new(ByteQueue {
        m: std::sync::Mutex::new(ByteQueueState { q: std::collections::VecDeque::new(), bytes: 0, senders: 1, receiver: true, peak: 0 }),
        cv: std::sync::Condvar::new(),
        budget: budget.max(1),
    });
    (ByteSender(q.clone()), ByteReceiver(q))
}

impl ByteSender {
    pub fn send(&self, v: Vec<u8>) -> std::result::Result<(), Vec<u8>> {
        let q = &self.0;
        let mut s = q.m.lock().unwrap();
        loop {
            if !s.receiver {
                return Err(v);
            }
            if s.bytes == 0 || s.bytes + v.len() <= q.budget {
                break;
            }
            s = q.cv.wait(s).unwrap();
        }
        s.bytes += v.len();
        s.peak = s.peak.max(s.bytes);
        s.q.push_back(v);
        q.cv.notify_all();
        Ok(())
    }

    /// The most bytes the queue has held at once.
    pub fn peak(&self) -> usize {
        self.0.m.lock().unwrap().peak
    }
}

impl Clone for ByteSender {
    fn clone(&self) -> Self {
        self.0.m.lock().unwrap().senders += 1;
        ByteSender(self.0.clone())
    }
}

impl Drop for ByteSender {
    fn drop(&mut self) {
        let mut s = self.0.m.lock().unwrap();
        s.senders -= 1;
        self.0.cv.notify_all();
    }
}

impl Iterator for ByteReceiver {
    type Item = Vec<u8>;
    fn next(&mut self) -> Option<Vec<u8>> {
        let q = &self.0;
        let mut s = q.m.lock().unwrap();
        loop {
            if let Some(v) = s.q.pop_front() {
                s.bytes -= v.len();
                q.cv.notify_all();
                return Some(v);
            }
            if s.senders == 0 {
                return None;
            }
            s = q.cv.wait(s).unwrap();
        }
    }
}

impl Drop for ByteReceiver {
    fn drop(&mut self) {
        let mut s = self.0.m.lock().unwrap();
        s.receiver = false;
        s.q.clear();
        s.bytes = 0;
        self.0.cv.notify_all();
    }
}

#[cfg(test)]
mod byte_queue_tests {
    use super::*;

    #[test]
    fn order_budget_and_end() {
        let (tx, rx) = byte_queue(10);
        let t2 = tx.clone();
        // this sender's chunk goes in while the queue is empty, so it cannot wait: sent after the
        // other sender had started, it waited for room whenever that one had filled the budget
        // first (four chunks, 10 bytes), with the receiver not yet reading, and the test hung (seen
        // once, on a machine whose cores were all busy)
        tx.send(vec![255]).unwrap();
        drop(tx);
        let h = std::thread::spawn(move || {
            for i in 0..100u8 {
                t2.send(vec![i; (i % 7) as usize + 1]).unwrap();
            }
            t2.send(vec![200; 50]).unwrap(); // longer than the budget: goes through alone
        });
        let got: Vec<Vec<u8>> = rx.collect();
        h.join().unwrap();
        assert_eq!(got.len(), 102);
        let mine: Vec<u8> = got.iter().filter(|v| v[0] != 255).map(|v| v[0]).collect();
        let mut want: Vec<u8> = (0..100u8).collect();
        want.push(200);
        assert_eq!(mine, want); // one sender's chunks keep their order
        assert!(got.iter().all(|v| v.iter().all(|&b| b == v[0])));
    }

    #[test]
    fn senders_wait_at_the_budget_and_fail_without_a_receiver() {
        let (tx, mut rx) = byte_queue(8);
        tx.send(vec![1; 5]).unwrap();
        let t2 = tx.clone();
        let h = std::thread::spawn(move || t2.send(vec![2; 5]).is_ok()); // waits: 5 + 5 > 8
        std::thread::sleep(std::time::Duration::from_millis(50));
        assert!(!h.is_finished());
        assert_eq!(rx.next().unwrap(), vec![1; 5]);
        assert!(h.join().unwrap());
        assert_eq!(rx.next().unwrap(), vec![2; 5]);
        drop(rx);
        assert!(tx.send(vec![3]).is_err());
    }
}
