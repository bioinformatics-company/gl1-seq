"""B13r: repository edits against sequence length — v3.2 (splice engine) against v3.1 (list editor).

A review of v3.1 noted that the splice engine's scaling (B13) did not yet apply to repository
operations: `Repo.edit`, `edit_view` and `edit_assembly` still called the list-copying editor. In
v3.2 they splice from the seams and derive the in-memory skeleton (the item lists that diff, reads
and leaf-aligned layers use) by slicing the old lists. This benchmark stores uniformly random DNA
of 1 Mb to 1 Gb, with a soft mask of one 5-kb run every 200 kb, in an SQLite repository and times
point edits (SNVs and 1-20 bp indels at uniform positions, each applied to the stored original):

* v3.2 `edit`, the old skeleton not in memory (a splice and the new objects written, nothing else);
* v3.2 `edit`, the old skeleton in memory (the new skeleton derived as well);
* v3.2 `edit_view` (the soft-mask layer carried along, which needs the leaf changes), with the old
  skeleton in memory and without it (then read from the store first);
* the v3.1 path (skeleton, `tree.edit_many`, `put_tree`), without and with the mask layer, with the
  skeleton in memory and without it.
Cold and warm are compared with cold and warm (3.2 review: the first version compared a cold 3.2
edit with a warm 3.1 one).
All paths give identical ids (checked here on every edit; tests/test_repo_splice.py checks 150
chained states against ids computed by the v3.1 code).

Run: python3 -I b13_repo.py   (B13R_MAX_MB, default 1024; B13R_EDITS, default 30)
"""
import gc
import os
import random
import shutil
import statistics
import sys
import tempfile
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import save  # noqa: E402

from gl1seq import DNA  # noqa: E402
from gl1seq import delta as DL  # noqa: E402
from gl1seq import repo as RP  # noqa: E402
from gl1seq import tree as T  # noqa: E402


def v31_edit(repo, sid, eds, mask=None):
    """The v3.1 repository path: skeleton, list-copying editor, put_tree (and the mask layer)."""
    t = repo.skeleton(sid)
    t2, changes = T.edit_many(t, T.range_reader(t, repo.leaf_codes(t)), [(e.pos, e.dellen, e.ins) for e in eds],
                              repo.cache)
    new = repo.put_tree(t2)
    if mask is not None:
        mask = repo._edit_mask(mask, t, t2, changes, eds)
        repo.put_view(new, mask)
    return new, mask


def fresh_cache(repo):
    repo._skeletons = RP._LRU(2_000_000, lambda t: len(t.levels[0]) + 1)


def main():
    max_mb = int(os.environ.get("B13R_MAX_MB", 1024))
    n_edits = int(os.environ.get("B13R_EDITS", 30))
    sizes = [s for s in (1, 16, 256, 1024) if s <= max_mb]
    rows = []
    rng = random.Random(1313)
    for mb in sizes:
        n = mb * 1_000_000
        rs = np.random.default_rng(100 + mb)
        table = np.array([1, 2, 4, 8], dtype=np.uint8)
        codes = bytearray(n)
        for i in range(0, n, 1 << 24):
            j = min(n, i + (1 << 24))
            codes[i:j] = table[rs.integers(0, 4, j - i, dtype=np.uint8)].tobytes()
        runs = [(s, 5000) for s in range(100_000, n - 5000, 200_000)]
        d = tempfile.mkdtemp(dir=os.environ.get("B13R_TMP"))
        try:
            repo = RP.Repo(os.path.join(d, "r.gsq"))
            t0 = time.perf_counter()
            res = repo.add_codes(bytes(codes), DNA, runs)
            t_add = time.perf_counter() - t0
            sid, vid = res["id"], res["view_id"]
            _, mask = repo.view_parts(vid)
            timings = {k: [] for k in ("v32_edit_cold", "v32_edit_warm", "v32_edit_view", "v31_edit", "v31_edit_view",
                                       "v32_edit_view_cold", "v31_edit_cold", "v31_edit_view_cold")}
            for _ in range(n_edits):
                p = rng.randrange(100, n - 100)
                if rng.random() < 0.6:
                    e = DL.Edit(p, 1, bytes([rng.choice([c for c in (1, 2, 4, 8) if c != codes[p]])]))
                elif rng.random() < 0.5:
                    e = DL.Edit(p, rng.randint(1, 20), b"")
                else:
                    e = DL.Edit(p, 0, bytes(rng.choice((1, 2, 4, 8)) for _ in range(rng.randint(1, 20))))
                eds = [e]
                fresh_cache(repo)
                a = time.perf_counter()
                s_cold = repo.edit(sid, eds)
                b = time.perf_counter()
                timings["v32_edit_cold"].append(1e3 * (b - a))
                fresh_cache(repo)
                a = time.perf_counter()
                v_cold = repo.edit_view(vid, eds)                     # reads the skeleton from the store
                b = time.perf_counter()
                timings["v32_edit_view_cold"].append(1e3 * (b - a))
                fresh_cache(repo)
                a = time.perf_counter()
                s_old_c, _ = v31_edit(repo, sid, eds)
                b = time.perf_counter()
                timings["v31_edit_cold"].append(1e3 * (b - a))
                fresh_cache(repo)
                a = time.perf_counter()
                s_old_c2, m_old_c = v31_edit(repo, sid, eds, mask)
                b = time.perf_counter()
                timings["v31_edit_view_cold"].append(1e3 * (b - a))
                fresh_cache(repo)
                repo.skeleton(sid)                                    # the original's skeleton in memory
                a = time.perf_counter()
                s_warm = repo.edit(sid, eds)
                b = time.perf_counter()
                timings["v32_edit_warm"].append(1e3 * (b - a))
                a = time.perf_counter()
                v_new = repo.edit_view(vid, eds)
                b = time.perf_counter()
                timings["v32_edit_view"].append(1e3 * (b - a))
                a = time.perf_counter()
                s_old, _ = v31_edit(repo, sid, eds)
                b = time.perf_counter()
                timings["v31_edit"].append(1e3 * (b - a))
                a = time.perf_counter()
                s_old2, m_old = v31_edit(repo, sid, eds, mask)
                b = time.perf_counter()
                timings["v31_edit_view"].append(1e3 * (b - a))
                if not s_cold == s_warm == s_old == s_old2 == s_old_c == s_old_c2 \
                        or not repo.put_view(s_old2, m_old) == v_new == v_cold == repo.put_view(s_old_c2, m_old_c):
                    raise AssertionError("repository paths disagree")
            row = {"mb": mb, "n": n, "add_s": t_add, "leaves": res["leaves"], "depth": res["depth"],
                   "mask_runs": len(runs)}
            for k, v in timings.items():
                row[k + "_ms_median"] = statistics.median(v)
                row[k + "_ms_p90"] = sorted(v)[int(0.9 * len(v))]
            rows.append(row)
            print("%5d Mb  add %6.1f s | cold: v3.2 edit %.2f view %.2f, v3.1 edit %.2f view %.2f ms | "
                  "warm: v3.2 edit %.2f view %.2f, v3.1 edit %.2f view %.2f ms" % (
                      mb, t_add, row["v32_edit_cold_ms_median"], row["v32_edit_view_cold_ms_median"],
                      row["v31_edit_cold_ms_median"], row["v31_edit_view_cold_ms_median"],
                      row["v32_edit_warm_ms_median"], row["v32_edit_view_ms_median"],
                      row["v31_edit_ms_median"], row["v31_edit_view_ms_median"]), flush=True)
            repo.close()
        finally:
            shutil.rmtree(d, ignore_errors=True)
        del codes
        gc.collect()
    save("b13_repo", {"edits_per_size": n_edits, "mask": "one 5-kb run every 200 kb", "rows": rows})


if __name__ == "__main__":
    main()
