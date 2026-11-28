"""The engine's classification under align/minimap2-sr/2 (--debug-kmers) equals the Python
reference's `reads_to_remap` pair for pair: the same block set (exported from Python), the same
reads, the same decisions. Checks the engine's FASTQ handling, k-mer canonicalization and set
lookups against the reference implementation.

    python3 -I validate_classify_v2.py ROOT ENGINE CERT OLD.fa NEW.fa R1.fq R2.fq WORKDIR
"""
import json
import os
import struct
import subprocess
import sys
import time

root, eng, cert_p, old_fa, new_fa, r1, r2, work = sys.argv[1:9]
sys.path.insert(0, root)
import numpy as np  # noqa: E402
from gl1seq import pipeline as PL  # noqa: E402
from gl1seq import reuse as RU  # noqa: E402
from gl1seq.cli import _load_certificate, _fasta_assembly  # noqa: E402

os.makedirs(work, exist_ok=True)
cert = _load_certificate(cert_p)
names, codes, ids = _fasta_assembly(old_fa, int(cert["profile"]))
asm = PL.AssemblyChange.of([cert], names, codes, ids)
t0 = time.perf_counter()
keys, st = PL.block_set(asm, k=21, window=2000)
keys = np.asarray(keys, np.uint64)
hset = os.path.join(work, "B2.hset")
with open(hset, "wb") as f:
    f.write(b"GL1HSET1" + struct.pack("<IIQ", 42, 0, len(keys)))
    f.write(keys.astype("<u8").tobytes())
print("python block set (/2):", len(keys), "keys in %.1f s" % (time.perf_counter() - t0))
t0 = time.perf_counter()
res = PL.reads_to_remap(asm, None, None, r1, r2, k=21, window=2000, names=True, block=(keys, st))
print("python reads_to_remap: %d of %d pairs to re-map in %.1f s" % (res["to_remap"], res["pairs"], time.perf_counter() - t0))
py_hashes = set(int(x) for x in res["remap_hashes"])
cdir = os.path.join(work, "classify_v2")
t0 = time.perf_counter()
p = subprocess.run([eng, "classify", "--debug-kmers", "--block-keys", hset, "--r1", r1, "--r2", r2, "--out", cdir,
                    "--threads", "4"], capture_output=True, text=True)
if p.returncode:
    sys.exit("engine classify failed: " + p.stderr)
rep = json.load(open(os.path.join(cdir, "classify.json")))
print("engine classify (/2 debug): %d of %d pairs in %.1f s" % (rep["to_remap"], rep["pairs"], time.perf_counter() - t0))
# the engine's re-mapped pairs by name: ordinals -> names (FASTQ order)
bits = open(os.path.join(cdir, "remap.bits"), "rb").read()
n = struct.unpack("<Q", bits[8:16])[0]
words = np.frombuffer(bits[16:], dtype="<u8")
eng_ord = set()
for wi, w in enumerate(words.tolist()):
    while w:
        b = (w & -w).bit_length() - 1
        eng_ord.add(wi * 64 + b)
        w &= w - 1
eng_hashes = set()
with open(r1, "rb") as f:
    for i, line in enumerate(f):
        if i % 4 == 0:
            o = i // 4
            if o in eng_ord:
                eng_hashes.add(PL.name_hash(PL.fastq_name(line + b"x\n")))
ok = eng_hashes == py_hashes and rep["names"]["all"]["digest"] == res["names"]["all"]["digest"]
print("equal decisions:", eng_hashes == py_hashes, "| engine-only:", len(eng_hashes - py_hashes),
      "| python-only:", len(py_hashes - eng_hashes), "| name digest equal:",
      rep["names"]["all"]["digest"] == res["names"]["all"]["digest"])
sys.exit(0 if ok else 1)
