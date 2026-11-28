"""Does minimap2 map a read pair the same way whatever else is in the same run? Tests on a campaign's
own reads and references. Read-only on the campaign; writes only under --out.

    python3 -I context_test.py --out /data/gsq/ctx                    # batch and ends tests
    python3 -I context_test.py --out /data/gsq/ctx --poison-test      # and the memory-fill test

batch: rebuilds the mini-batch that full recomputation mapped the given pair in (minimap2 -x sr reads
pairs until they hold 50,000,000 bases and maps those pairs together, with fresh per-thread memory),
then maps on the update's new reference, with the full arm's binary, options and threads: the pair
alone, the batch, the batch on one thread, and the batch with its pairs in reverse order. It prints
the pair's records each time, and how many of the batch's pairs differ between the runs. The batch's
reads are kept under --out, so later runs skip reading the read files.

ends: every read pair whose two primary records lie within --ends-kb of a chromosome end in the
original analysis (telomeric and subtelomeric repeats, where placements are near-ties), mapped on the
new reference in their name order twice and in a shuffled order once; it counts the pairs whose
records differ.

--poison-test: builds a copy of the campaign's minimap2 (from the source tree beside its binary,
same Makefile) whose allocator fills every block it hands out with the byte in GSQ_POISON (unset: the
stock behaviour), and maps the batch and the ends with fills 0x00, 0xff and 0x5a. Records that change
with the fill depend on what earlier reads left in reused memory.

Each minimap2 run loads the index (7-8 GB of memory, 10-30 s); the runs go one after another. It
refuses to start while a campaign runs on this machine (its arms are timed) unless --force.
"""
import argparse
import fcntl
import gzip
import json
import os
import random
import re
import shutil
import struct
import subprocess
import time

DEFAULT_NAME = "A00296:43:HCLHLDSXX:1:1565:7636:28964"
M64 = (1 << 64) - 1
COMP = {"A": "T", "C": "G", "G": "C", "T": "A", "N": "N", "a": "t", "c": "g", "g": "c", "t": "a", "n": "n"}

POISON_C = r'''

/* gsq diagnostic (bench/v4/context_test.py --poison-test): every block kmalloc hands out is first
   filled with the byte in GSQ_POISON; unset, nothing is filled (minimap2's own behaviour). Output
   that changes with the byte depends on what earlier reads left in reused memory. */
#include <string.h>
static int gsq_poison = -2;
void *kmalloc(void *_km, size_t n_bytes)
{
	void *p = kmalloc_raw(_km, n_bytes);
	if (gsq_poison == -2) { const char *e = getenv("GSQ_POISON"); gsq_poison = e ? (int)strtol(e, 0, 0) : -1; }
	if (p && gsq_poison >= 0) memset(p, gsq_poison, n_bytes);
	return p;
}
'''


def mix64(z):
    z = ((z ^ (z >> 30)) * 0xBF58476D1CE4E5B9) & M64
    z = ((z ^ (z >> 27)) * 0x94D049BB133111EB) & M64
    return z ^ (z >> 31)


def name_fp(name):
    """engine/src/hash.rs name_fp: the names sidecar's 32-bit fingerprint of a read name."""
    h = 0x9E3779B97F4A7C15 ^ len(name)
    n8 = len(name) // 8
    for i in range(n8):
        h = mix64(h ^ int.from_bytes(name[8 * i:8 * i + 8], "little"))
    r = name[8 * n8:]
    if r:
        h = mix64(h ^ int.from_bytes(r + bytes(8 - len(r)), "little") ^ 0xFF00000000000000)
    return mix64(h) >> 32


def revcomp(s):
    return "".join(COMP.get(c, "N") for c in reversed(s))


def ordinals(names_path, fp):
    out = []
    pat = struct.pack("<I", fp)
    with open(names_path, "rb") as f:
        if f.read(8) != b"GL1NAME1":
            raise SystemExit("%s is not a names sidecar" % names_path)
        f.read(8)
        base = 0
        while True:
            b = f.read(1 << 26)
            if not b:
                break
            i = b.find(pat)
            while i >= 0:
                if i % 4 == 0:
                    out.append((base + i) // 4)
                i = b.find(pat, i + 1)
            base += len(b)
    return out


def mmi_names(path):
    with open(path, "rb") as f:
        b = f.read(24)
        if b[:4] != b"MMI\x02":
            raise SystemExit("%s is not a minimap2 index" % path)
        n_seq = struct.unpack("<I", b[16:20])[0]
        out = []
        for _ in range(n_seq):
            l = f.read(1)[0]
            nm = f.read(l).decode()
            out.append((nm, struct.unpack("<I", f.read(4))[0]))
        return out


def campaign_running(work):
    p = os.path.join(work, "campaign.lock")
    if not os.path.exists(p):
        return False
    with open(p, "a+") as f:
        try:
            fcntl.flock(f, fcntl.LOCK_EX | fcntl.LOCK_NB)
            fcntl.flock(f, fcntl.LOCK_UN)
            return False
        except OSError:
            return True


def mem_available():
    try:
        with open("/proc/meminfo") as f:
            for line in f:
                if line.startswith("MemAvailable:"):
                    return int(line.split()[1]) * 1024
    except OSError:
        pass
    return 0


# --------------------------------------------------------------------------- reads
class FastqStream:
    """The records of a FASTQ file (gzip-compressed or not) as (header, sequence, quality) byte
    strings without '@' and newlines; decompressed by a separate pigz or gzip process."""

    def __init__(self, path):
        self.path = path
        self.proc = None
        if path.endswith(".gz"):
            z = shutil.which("pigz") or shutil.which("gzip")
            if z:
                self.proc = subprocess.Popen([z, "-dc", path], stdout=subprocess.PIPE, bufsize=1 << 22)
                self.f = self.proc.stdout
            else:
                self.f = gzip.open(path, "rb")
        else:
            self.f = open(path, "rb", buffering=1 << 22)

    def __iter__(self):
        f = self.f
        while True:
            h = f.readline()
            if not h:
                return
            s, p, q = f.readline(), f.readline(), f.readline()
            if h[:1] != b"@" or p[:1] != b"+":
                raise SystemExit("%s: not a four-line FASTQ record near %r" % (self.path, h[:60]))
            yield h[1:].rstrip(b"\r\n"), s.rstrip(b"\r\n"), q.rstrip(b"\r\n")

    def close(self):
        if self.proc:
            self.proc.kill()
            self.proc.wait()
        else:
            self.f.close()


def batch_of(r1, r2, ordinal, chunk):
    """The pairs of minimap2's mini-batch that holds pair `ordinal` (0-based), as map.c's
    mm_bseq_read_frag2 forms them: pairs are added until their bases reach `chunk`; the batch
    ends after the pair that reaches it. Returns (first ordinal, [(rec1, rec2), ...])."""
    start, size, cur = 0, 0, []
    t0 = time.time()
    f1, f2 = FastqStream(r1), FastqStream(r2)
    try:
        for i, (x, y) in enumerate(zip(f1, f2)):
            cur.append((x, y))
            size += len(x[1]) + len(y[1])
            if size >= chunk:
                if start <= ordinal <= i:
                    return start, cur
                start, size, cur = i + 1, 0, []
            if i and i % 10_000_000 == 0:
                print("    read %d M pairs (%.0f s)" % (i // 1_000_000, time.time() - t0), flush=True)
        if start <= ordinal and cur:
            return start, cur
    finally:
        f1.close()
        f2.close()
    raise SystemExit("pair %d is beyond the reads" % ordinal)


def write_pairs(prefix, pairs):
    with open(prefix + "_1.fq", "wb") as f1, open(prefix + "_2.fq", "wb") as f2:
        for (h1, s1, q1), (h2, s2, q2) in pairs:
            f1.write(b"@%s\n%s\n+\n%s\n" % (h1, s1, q1))
            f2.write(b"@%s\n%s\n+\n%s\n" % (h2, s2, q2))
    return prefix + "_1.fq", prefix + "_2.fq"


def read_pairs(prefix):
    a = list(FastqStream(prefix + "_1.fq"))
    b = list(FastqStream(prefix + "_2.fq"))
    if len(a) != len(b):
        raise SystemExit("%s: the two files hold %d and %d records" % (prefix, len(a), len(b)))
    return list(zip(a, b))


# --------------------------------------------------------------------------- minimap2
def minimap2(exe, index, r1, r2, sample, threads, out_sam, fill=None):
    rg = "@RG\\tID:%s\\tSM:%s" % (sample, sample)
    cmd = [exe, "-ax", "sr", "-t", str(threads), "--secondary=no", "-R", rg, index, r1, r2]
    env = dict(os.environ)
    env.pop("GSQ_POISON", None)
    if fill is not None:
        env["GSQ_POISON"] = str(fill)
    t0 = time.time()
    with open(out_sam, "w") as f:
        r = subprocess.run(cmd, stdout=f, stderr=subprocess.PIPE, text=True, env=env)
    if r.returncode != 0:
        raise SystemExit("minimap2 failed: %s" % r.stderr.strip()[-400:])
    return time.time() - t0


def build_poison(stock_exe, out):
    """A copy of the stock build's source tree with the allocator fill (POISON_C), built with its
    own Makefile, in OUT/minimap2-poison."""
    dst = os.path.join(out, "minimap2-poison")
    exe = os.path.join(dst, "minimap2")
    if os.path.exists(exe) and os.path.exists(os.path.join(dst, ".gsq_poison")):
        return exe
    src = os.path.dirname(os.path.realpath(stock_exe))
    if not os.path.exists(os.path.join(src, "kalloc.c")):
        raise SystemExit("no minimap2 source beside %s (kalloc.c): the memory-fill test needs it" % stock_exe)
    if os.path.lexists(dst):
        if os.path.commonpath([os.path.realpath(dst), os.path.realpath(out)]) != os.path.realpath(out):
            raise SystemExit("refusing to remove %s" % dst)
        shutil.rmtree(dst)
    shutil.copytree(src, dst, symlinks=True)
    k = os.path.join(dst, "kalloc.c")
    with open(k) as f:
        s = f.read()
    head = "void *kmalloc(void *_km, size_t n_bytes)\n{"
    if s.count(head) != 1:
        raise SystemExit("%s is not minimap2 2.28's kalloc.c (kmalloc's definition not found once)" % k)
    with open(k, "w") as f:
        f.write(s.replace(head, "static void *kmalloc_raw(void *_km, size_t n_bytes)\n{", 1) + POISON_C)
    subprocess.run(["make", "clean"], cwd=dst, capture_output=True)
    r = subprocess.run(["make", "-j", str(os.cpu_count() or 4)], cwd=dst, capture_output=True, text=True)
    if r.returncode != 0 or not os.path.exists(exe):
        raise SystemExit("building the memory-fill minimap2 failed:\n%s" % (r.stderr or r.stdout)[-800:])
    with open(os.path.join(dst, ".gsq_poison"), "w") as f:
        f.write("built from %s\n" % src)
    return exe


def records_by_name(sam, only=None):
    out = {}
    with open(sam) as f:
        for line in f:
            if line.startswith("@"):
                continue
            x = line.rstrip("\n").split("\t")
            if only is not None and x[0] not in only:
                continue
            out.setdefault(x[0], []).append(tuple(x[1:9] + x[11:]))
    for v in out.values():
        v.sort()
    return out


def differing(a, b):
    return sorted(n for n in set(a) | set(b) if a.get(n) != b.get(n))


def show(recs):
    return ["%s %s:%s mapq %s %s %s" % (r[0], r[1], r[2], r[3], r[4], " ".join(t for t in r[8:] if t[:2] in ("AS", "s1", "s2", "rl", "cm")))
            for r in recs] or ["no record"]


# --------------------------------------------------------------------------- the tests
def the_batch(a, C, ctx):
    """The pairs of the batch that holds the pair under test, from the read files or, when an earlier
    run kept them, from --out."""
    d = os.path.join(a.out, "batch")
    os.makedirs(d, exist_ok=True)
    meta_p = os.path.join(d, "batch.json")
    r1, r2 = C["samples"][ctx["sample"]]
    key = {"name": a.name, "batch_bases": a.batch_bases, "r1": r1, "r2": r2}
    if os.path.exists(meta_p):
        with open(meta_p) as f:
            meta = json.load(f)
        if all(meta.get(k) == v for k, v in key.items()) and os.path.exists(os.path.join(d, "batch_1.fq")):
            print("  the batch's reads, kept by an earlier run: %s" % os.path.join(d, "batch_*.fq"), flush=True)
            return meta, read_pairs(os.path.join(d, "batch"))
    os_ = ordinals(ctx["names"], name_fp(a.name.encode()))
    if not os_:
        raise SystemExit("no ordinal has this name's fingerprint")
    if len(os_) > 1:
        print("  %d ordinals share this name's fingerprint: %s; the reads decide" % (len(os_), os_))
    for cand in sorted(os_):
        print("  reading %s and %s up to pair %d ..." % (r1, r2, cand), flush=True)
        b0, pairs = batch_of(r1, r2, cand, a.batch_bases)
        if pairs[cand - b0][0][0].split()[0] == a.name.encode():
            meta = dict(key, ordinal=cand, first=b0, k=cand - b0, n=len(pairs))
            write_pairs(os.path.join(d, "batch"), pairs)
            with open(meta_p, "w") as f:
                json.dump(meta, f, indent=1)
            return meta, pairs
    raise SystemExit("none of ordinals %s holds %s" % (os_, a.name))


def test_batch(a, C, ctx):
    name = a.name
    print("\n== batch: %s in its full-recomputation mini-batch" % name, flush=True)
    meta, pairs = the_batch(a, C, ctx)
    k, T = meta["k"], ctx["threads"]
    print("  pair %d is number %d of a batch of %d pairs (%d..%d); on %d threads it goes to thread %d"
          % (meta["ordinal"], k, len(pairs), meta["first"], meta["first"] + len(pairs) - 1, T, k % T), flush=True)
    d = os.path.join(a.out, "batch")
    b1, b2 = os.path.join(d, "batch_1.fq"), os.path.join(d, "batch_2.fq")
    p1, p2 = write_pairs(os.path.join(d, "alone"), [pairs[k]])
    v1, v2 = write_pairs(os.path.join(d, "reversed"), pairs[::-1])
    runs = [("alone", ctx["minimap2"], p1, p2, T, None),
            ("batch, %d threads (as the full arm)" % T, ctx["minimap2"], b1, b2, T, None),
            ("batch, 1 thread", ctx["minimap2"], b1, b2, 1, None),
            ("batch, pairs in reverse order", ctx["minimap2"], v1, v2, T, None)]
    if ctx.get("poison"):
        for fill in (None, 0x00, 0xFF, 0x5A):
            runs.append(("batch, memory fill %s" % ("none" if fill is None else "0x%02x" % fill), ctx["poison"], b1, b2, T, fill))
    res = []
    for i, (label, exe, f1, f2, th, fill) in enumerate(runs):
        sam = os.path.join(d, "run%d.sam" % i)
        secs = minimap2(exe, ctx["new_mmi"], f1, f2, ctx["sample"], th, sam, fill)
        allrec = records_by_name(sam)
        res.append((label, allrec))
        print("  %-36s (%4.0f s): %s" % (label, secs, " | ".join(show(allrec.get(name, [])))), flush=True)
    base = res[1][1]
    print("  pairs of the batch whose records differ from the batch on %d threads:" % T)
    for label, recs in res[2:]:
        dd = differing(base, recs)
        print("    %-34s %d of %d%s" % (label, len(dd), len(base), (": " + ", ".join(dd[:5])) if dd else ""))
    same = all(r.get(name) == res[0][1].get(name) for _, r in res)
    print("  verdict for %s: %s" % (name, "the same records in every run" if same else
                                     "its records depend on what else is in the run"), flush=True)
    if a.bisect and res[2][1].get(name) != res[0][1].get(name):
        bisect_context(a, ctx, d, pairs, k, name, res[0][1].get(name))
    return same


def bisect_context(a, ctx, d, pairs, k, name, alone):
    """On one thread minimap2 maps a batch's fragments in order, each after those before it, so what
    the pair gets can depend only on pairs 0..k-1. Bisect for the shortest run pairs[j..k] whose
    records for the pair differ from its records alone, then try each of the first pairs of that run
    alone before it."""
    print("\n== bisect: which pairs before %s change its records (one thread)" % name, flush=True)
    cache = {}

    def differs(j):
        if j not in cache:
            f1, f2 = write_pairs(os.path.join(d, "bisect"), pairs[j:k + 1])
            sam = os.path.join(d, "bisect.sam")
            secs = minimap2(ctx["minimap2"], ctx["new_mmi"], f1, f2, ctx["sample"], 1, sam)
            got = records_by_name(sam, only={name}).get(name)
            cache[j] = got != alone
            print("  pairs %6d..%d (%6d pairs, %4.0f s): %s" % (j, k, k - j + 1, secs, "differs" if cache[j] else "as alone"), flush=True)
        return cache[j]

    if not differs(0):
        print("  the whole prefix on one thread gives the records the pair gets alone: no context found")
        return
    lo, hi = 0, k          # differs(lo) holds; differs(hi) (the pair alone) does not
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if differs(mid):
            lo = mid
        else:
            hi = mid
    print("  the shortest run that changes it starts at pair %d of the batch (%d pairs before it): %s" % (
        lo, k - lo, pairs[lo][0][0].split()[0].decode(errors="replace")), flush=True)
    one = [pairs[lo], pairs[k]]
    f1, f2 = write_pairs(os.path.join(d, "culprit"), one)
    sam = os.path.join(d, "culprit.sam")
    minimap2(ctx["minimap2"], ctx["new_mmi"], f1, f2, ctx["sample"], 1, sam)
    got = records_by_name(sam).get(name)
    print("  that pair alone before it: %s" % ("changes it: %s" % " | ".join(show(got or [])) if got != alone else
                                              "does not change it (the pairs between matter too)"), flush=True)
    print("  reads kept: %s_1.fq, %s_2.fq (the context pair, then the pair); bisect runs in %s" % (
        os.path.join(d, "culprit"), os.path.join(d, "culprit"), os.path.join(d, "bisect_*.fq")), flush=True)


def test_ends(a, C, ctx):
    print("\n== ends: read pairs within %d kb of a chromosome end, two orders" % a.ends_kb, flush=True)
    E = a.ends_kb * 1000
    chroms = [(n, l) for n, l in mmi_names(ctx["old_mmi"]) if re.match(r"^(chr)?([0-9]+|X|Y)$", n) and l > 2 * E]
    reads = {}
    for n, l in chroms:
        for reg in ("%s:1-%d" % (n, E), "%s:%d-%d" % (n, l - E + 1, l)):
            r = subprocess.run([ctx["samtools"], "view", ctx["bam"], reg], capture_output=True, text=True)
            if r.returncode != 0:
                raise SystemExit("samtools view %s: %s" % (reg, r.stderr.strip()[-300:]))
            for line in r.stdout.splitlines():
                x = line.split("\t")
                flag = int(x[1])
                if flag & 0x900:
                    continue
                seg = 1 if flag & 0x40 else 2
                s, q = (revcomp(x[9]), x[10][::-1]) if flag & 0x10 else (x[9], x[10])
                reads.setdefault(x[0], {})[seg] = (x[0].encode(), s.encode(), q.encode())
    pairs = [(v[1], v[2]) for k, v in sorted(reads.items()) if 1 in v and 2 in v]
    print("  %d read pairs with both primary records in those regions" % len(pairs), flush=True)
    if not pairs:
        return True
    d = os.path.join(a.out, "ends")
    os.makedirs(d, exist_ok=True)
    shuffled = list(pairs)
    random.Random(2026).shuffle(shuffled)
    n1, n2 = write_pairs(os.path.join(d, "names"), pairs)
    s1, s2 = write_pairs(os.path.join(d, "shuffled"), shuffled)
    runs = [("name order", ctx["minimap2"], n1, n2, None), ("name order again", ctx["minimap2"], n1, n2, None),
            ("shuffled", ctx["minimap2"], s1, s2, None)]
    if ctx.get("poison"):
        runs += [("name order, memory fill 0xff", ctx["poison"], n1, n2, 0xFF), ("name order, memory fill 0x00", ctx["poison"], n1, n2, 0x00)]
    res = []
    for i, (label, exe, f1, f2, fill) in enumerate(runs):
        sam = os.path.join(d, "run%d.sam" % i)
        secs = minimap2(exe, ctx["new_mmi"], f1, f2, ctx["sample"], ctx["threads"], sam, fill)
        res.append((label, records_by_name(sam)))
        print("  %-30s mapped in %4.0f s" % (label, secs), flush=True)
    base = res[0][1]
    ok = True
    print("  pairs whose records differ from the name order's (of %d):" % len(base))
    allbad = []
    for label, recs in res[1:]:
        dd = differing(base, recs)
        ok &= not dd
        allbad += dd
        print("    %-30s %d" % (label, len(dd)))
        for n in dd[:4]:
            print("      %s\n        name order: %s\n        %-11s %s" % (n, " | ".join(show(base.get(n, []))), label[:10] + ":",
                                                                   " | ".join(show(recs.get(n, [])))))
    with open(os.path.join(d, "differing.txt"), "w") as f:
        for n in sorted(set(allbad)):
            f.write(n + "\n")
    return ok


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--config", default="~/gsq/v50.json",
                    help="the campaign's configuration (default ~/gsq/v50.json, the 5.0 campaign's)")
    ap.add_argument("--update", default="rearrange")
    ap.add_argument("--sample")
    ap.add_argument("--name", default=DEFAULT_NAME, help="the read pair of the batch test")
    ap.add_argument("--out", required=True, help="a folder for the test's reads and alignments")
    ap.add_argument("--only", choices=("batch", "ends"))
    ap.add_argument("--ends-kb", type=int, default=20)
    ap.add_argument("--threads", type=int, help="default: the campaign's threads")
    ap.add_argument("--batch-bases", type=int, default=50_000_000, help="minimap2 -x sr's mini-batch size (-K)")
    ap.add_argument("--minimap2", help="default: the campaign's (stock) minimap2")
    ap.add_argument("--poison-test", action="store_true", help="also map with a build that fills new memory with a chosen byte")
    ap.add_argument("--bisect", action="store_true",
                    help="when the batch on one thread changes the pair's records, find the pairs before it that do")
    ap.add_argument("--force", action="store_true", help="run even while a campaign runs")
    a = ap.parse_args()
    with open(os.path.expanduser(a.config)) as f:
        C = json.load(f)
    work = os.path.expanduser(C["work"])
    a.out = os.path.abspath(os.path.expanduser(a.out))
    if os.path.commonpath([a.out, work]) == work:
        raise SystemExit("--out must be outside the campaign's work folder %s" % work)
    if campaign_running(work) and not a.force:
        raise SystemExit("a campaign runs in %s: its arms are timed; stop it first (bench/v4/stop_campaign.py) "
                         "or pass --force" % work)
    os.makedirs(a.out, exist_ok=True)
    sample = a.sample or C.get("main_sample", "NA12878")
    T = C["tools"]
    with open(os.path.expanduser(C["updates_json"])) as f:
        U = json.load(f)
    new_fa = U["updates"][a.update]["new_reference"]
    old_fa = U["updates"][a.update].get("old_reference") or C["old_reference"]
    sfx = C.get("mmi_suffix", ".v4.mmi")
    th = a.threads or (int(C["threads"]) if str(C.get("threads", "auto")).isdigit() else os.cpu_count())
    orig = os.path.join(work, sample, "original")
    ctx = {"sample": sample, "minimap2": os.path.expanduser(a.minimap2 or T["minimap2"]), "samtools": T["samtools"],
           "threads": th, "new_mmi": new_fa + sfx, "old_mmi": old_fa + sfx,
           "bam": os.path.join(orig, sample + ".old.bam"), "names": os.path.join(orig, sample + ".names")}
    need = os.path.getsize(ctx["new_mmi"]) * 1.3 + (2 << 30)
    if mem_available() < need:
        raise SystemExit("%.1f GB of memory available, %.1f GB needed for the index" % (mem_available() / 2**30, need / 2**30))
    if a.poison_test:
        print("building the memory-fill copy of %s ..." % ctx["minimap2"], flush=True)
        ctx["poison"] = build_poison(ctx["minimap2"], a.out)
    print("minimap2 %s, index %s, %d threads" % (ctx["minimap2"], ctx["new_mmi"], th), flush=True)
    ok = True
    if a.only in (None, "batch"):
        ok &= test_batch(a, C, ctx)
    if a.only in (None, "ends"):
        ok &= test_ends(a, C, ctx)
    print("\n%s" % ("minimap2 gave every tested pair the same records in every run" if ok else
                    "minimap2's records for some pairs depend on what else is in the run, or on memory contents"))


if __name__ == "__main__":
    main()
