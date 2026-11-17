"""B13: work per edit against sequence length — the splice engine and the list-copying editor.

The reviewer of v3.0 observed that the incremental editor (tree.edit_many) copies the level lists
and recomputes cumulative leaf positions after every edit, so a small number of new objects did
not imply logarithmic work. The splice engine (gl1seq.splice, THEORY §5) keeps each level as runs of
the input tree and touches only the seams. This benchmark builds trees of uniformly random DNA from
1 Mb to 1 Gb and times point edits (SNVs and 1-20 bp indels at uniform positions) with both
editors, which return identical trees; it also records objects read and written.

Run: python3 -I b13_scaling.py   (B13_MAX_MB, default 1024; about 1.6 GB of RAM at 1 Gb)
"""
import gc
import os
import random
import statistics
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import save  # noqa: E402

from gl1seq import DNA, build  # noqa: E402
from gl1seq import splice as S  # noqa: E402
from gl1seq import tree as TR  # noqa: E402


def main():
    max_mb = int(os.environ.get("B13_MAX_MB", 1024))
    edits = int(os.environ.get("B13_EDITS", 60))
    sizes = [s for s in (1, 4, 16, 64, 256, 1024) if s <= max_mb]
    rows = []
    rng = random.Random(13)
    for mb in sizes:
        n = mb * 1_000_000
        rs = np.random.default_rng(mb)
        table = np.array([1, 2, 4, 8], dtype=np.uint8)
        codes = bytearray(n)              # filled in chunks: no n-sized index array (8 GB at 1 Gb)
        for i in range(0, n, 1 << 24):
            j = min(n, i + (1 << 24))
            codes[i:j] = table[rs.integers(0, 4, j - i, dtype=np.uint8)].tobytes()
        t0 = time.perf_counter()
        t = build(codes, DNA)
        tb = time.perf_counter() - t0
        T = S.Tree.of(t)
        get = t.objects.get
        new_ms, old_ms, reads, writes = [], [], [], []
        for _ in range(edits):
            p = rng.randrange(100, n - 100)
            if rng.random() < 0.6:
                e = (p, 1, bytes([rng.choice([c for c in (1, 2, 4, 8) if c != codes[p]])]))
            elif rng.random() < 0.5:
                e = (p, rng.randint(1, 20), b"")
            else:
                e = (p, 0, bytes(rng.choice((1, 2, 4, 8)) for _ in range(rng.randint(1, 20))))
            a = time.perf_counter()
            r = S.apply_edits(get, T, [e])
            b = time.perf_counter()
            t2, _ = TR.edit_many(t, lambda x, y: codes[x:y], [e])
            c = time.perf_counter()
            if t2.top != r.tree.top:
                raise AssertionError("editors disagree")
            new_ms.append(1e3 * (b - a))
            old_ms.append(1e3 * (c - b))
            reads.append(r.stats["objects_read"])
            writes.append(len(r.objects))
        row = {"mb": mb, "n": n, "leaves": len(t.leaves), "depth": t.depth, "build_s": tb,
               "splice_ms_median": statistics.median(new_ms), "splice_ms_p90": sorted(new_ms)[int(0.9 * edits)],
               "list_editor_ms_median": statistics.median(old_ms), "list_editor_ms_p90": sorted(old_ms)[int(0.9 * edits)],
               "objects_read_mean": statistics.fmean(reads), "objects_written_mean": statistics.fmean(writes)}
        rows.append(row)
        print("%5d Mb  depth %d  build %6.1f s  splice %.2f ms  list editor %.2f ms  read %.1f  written %.1f" % (
            mb, t.depth, tb, row["splice_ms_median"], row["list_editor_ms_median"], row["objects_read_mean"],
            row["objects_written_mean"]), flush=True)
        del t, T, codes, get
        gc.collect()
    save("b13_scaling", {"edits_per_size": edits, "rows": rows})


if __name__ == "__main__":
    main()
