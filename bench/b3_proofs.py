#!/usr/bin/env python3
"""B3. Verifiable random access: proof size and verification time for ranges of chr21.

Compares gl1-seq v3 range proofs with (a) fetching the 1 Mb chunk that holds the range plus a
binary Merkle path (GL1ENCv2/SeqNFT layout, DNA4 as shipped) and (b) an RFC 6962-style binary
Merkle tree over fixed 1 kb chunks of 2-bit DNA (the smallest-proof fixed layout)."""
import math
import random
import statistics

import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))   # runs under python -I too
from common import CHR21, Timer, read_one, save
from gl1seq import alphabet as A
from gl1seq import proof as P
from gl1seq import tree as T

R = random.Random(9)


def fixed_proof_bytes(n, start, end, chunk, bytes_per_base, digest=32):
    first, last = start // chunk, (end - 1) // chunk
    k = last - first + 1
    leaves = k * math.ceil(chunk * bytes_per_base)
    path = math.ceil(math.log2(max(2, math.ceil(n / chunk)))) * digest * 2   # two boundary paths
    return leaves + path


def main():
    _, name, seq = read_one(CHR21)
    codes, _ = A.normalize(seq, A.DNA)
    t = T.build(codes, A.DNA)
    n = len(codes)
    rows = []
    for L in (1, 100, 1_000, 10_000, 100_000, 1_000_000):
        sizes, times, objs = [], [], []
        for _ in range(30):
            s = R.randrange(9_000_000, n - L)          # skip the leading N block
            pr = P.prove(t, s, s + L)
            with Timer() as tv:
                got, _ = P.verify(pr)
            assert got == codes[s:s + L]
            sizes.append(P.proof_size(pr))
            times.append(tv.s)
            objs.append(len(pr["nodes"]) + len(pr["leaves"]))
        rows.append({"range": L, "v3 proof bytes (median)": int(statistics.median(sizes)),
                     "v3 objects (median)": int(statistics.median(objs)),
                     "v3 verify ms (median)": round(1000 * statistics.median(times), 2),
                     "v3 bytes per base": round(statistics.median(sizes) / L, 3),
                     "GL1 1 Mb chunk + Merkle path (DNA4)": fixed_proof_bytes(n, s, s + L, 1_000_000, 0.5),
                     "binary Merkle over 1 kb 2-bit chunks": fixed_proof_bytes(n, s, s + L, 1_000, 0.25)})
    save("b3_proofs", {"sequence": name, "length": n, "depth": t.depth, "rows": rows})


if __name__ == "__main__":
    main()
