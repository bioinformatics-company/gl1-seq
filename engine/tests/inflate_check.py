"""Check `gl1seq inflate` against Python's zlib on BGZF files made with every zlib level and
strategy (stored, fixed and dynamic Huffman blocks, run-length and Huffman-only streams), on
random, repetitive and FASTQ-like data, and on gzip files that are not BGZF (read via gzip -dc).

    python3 engine/tests/inflate_check.py ENGINE_BINARY WORKDIR
"""
import gzip
import hashlib
import os
import random
import struct
import subprocess
import sys
import zlib

eng, work = sys.argv[1], sys.argv[2]
os.makedirs(work, exist_ok=True)


def bgzf_block(data, level, strategy):
    c = zlib.compressobj(level, zlib.DEFLATED, -15, 9, strategy)
    comp = c.compress(data) + c.flush()
    bsize = 18 + len(comp) + 8 - 1
    hdr = bytes([31, 139, 8, 4, 0, 0, 0, 0, 0, 255, 6, 0, 66, 67, 2, 0]) + struct.pack("<H", bsize)
    return hdr + comp + struct.pack("<II", zlib.crc32(data) & 0xFFFFFFFF, len(data))


EOF_BLOCK = bytes([31, 139, 8, 4, 0, 0, 0, 0, 0, 255, 6, 0, 66, 67, 2, 0, 27, 0, 3, 0, 0, 0, 0, 0, 0, 0, 0, 0])


def write_bgzf(path, data, level, strategy, bs):
    with open(path, "wb") as f:
        for i in range(0, len(data), bs):
            f.write(bgzf_block(data[i:i + bs], level, strategy))
        f.write(EOF_BLOCK)


rng = random.Random(7)
datasets = {
    "random": bytes(rng.getrandbits(8) for _ in range(300000)),
    "repeat": (b"ACGT" * 1000 + b"N" * 5000 + b"hello world " * 300) * 20,
    "zeros": bytes(200000),
    "text": b"".join(b"line %d of some text with words %s\n" % (i, b"xy" * (i % 17)) for i in range(20000)),
}
fq = []
for i in range(30000):
    s = "".join(rng.choice("ACGT") for _ in range(150))
    q = "".join(rng.choice("FFFF:,#") for _ in range(150))
    fq.append("@read%d/1 comment\n%s\n+\n%s\n" % (i, s, q))
datasets["fastq"] = "".join(fq).encode()

n = bad = 0
strategies = [zlib.Z_DEFAULT_STRATEGY, zlib.Z_FILTERED, zlib.Z_HUFFMAN_ONLY, zlib.Z_RLE, zlib.Z_FIXED]
for name, data in datasets.items():
    want = hashlib.sha256(data).hexdigest()
    for level in (0, 1, 3, 6, 9):
        for st in strategies:
            for bs in (65280, 4096, 1):
                if bs == 1 and (level != 6 or st != 0 or len(data) > 5000):
                    continue
                p = os.path.join(work, "t.gz")
                write_bgzf(p, data if bs != 1 else data[:3000], level, st, bs)
                exp = want if bs != 1 else hashlib.sha256(data[:3000]).hexdigest()
                for threads in ("1", "4"):
                    out = subprocess.run([eng, "inflate", "--threads", threads, p], capture_output=True)
                    got = hashlib.sha256(out.stdout).hexdigest()
                    n += 1
                    if out.returncode or got != exp:
                        bad += 1
                        print("MISMATCH", name, level, st, bs, threads, out.returncode, out.stderr[:200])
    # plain gzip (not BGZF): through gzip -dc
    p = os.path.join(work, "plain.gz")
    with gzip.open(p, "wb", compresslevel=6) as f:
        f.write(data)
    out = subprocess.run([eng, "inflate", p], capture_output=True)
    n += 1
    if out.returncode or hashlib.sha256(out.stdout).hexdigest() != want:
        bad += 1
        print("MISMATCH plain gzip", name)
    p = os.path.join(work, "plain.raw")
    with open(p, "wb") as f:
        f.write(data)
    out = subprocess.run([eng, "inflate", p], capture_output=True)
    n += 1
    if out.returncode or out.stdout != data:
        bad += 1
        print("MISMATCH plain file", name)

# corrupted inputs must fail, never pass silently
data = datasets["fastq"][:200000]
p = os.path.join(work, "c.gz")
write_bgzf(p, data, 6, 0, 65280)
raw = bytearray(open(p, "rb").read())
for k in range(40):
    b = bytearray(raw)
    i = rng.randrange(20, len(b) - 40)
    b[i] ^= 1 << rng.randrange(8)
    q = os.path.join(work, "c2.gz")
    with open(q, "wb") as f:
        f.write(b)
    out = subprocess.run([eng, "inflate", q], capture_output=True)
    n += 1
    if out.returncode == 0 and out.stdout == data:
        # a flip in a header field that does not matter is allowed to pass, but the output must be right
        continue
    if out.returncode == 0:
        bad += 1
        print("CORRUPTION NOT DETECTED at byte", i)
# truncation
q = os.path.join(work, "c3.gz")
with open(q, "wb") as f:
    f.write(raw[:len(raw) // 2])
out = subprocess.run([eng, "inflate", q], capture_output=True)
n += 1
if out.returncode == 0:
    bad += 1
    print("TRUNCATION NOT DETECTED")
print("inflate checks: %d, failures: %d" % (n, bad))
sys.exit(1 if bad else 0)
