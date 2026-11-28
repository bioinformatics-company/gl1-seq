"""B22: the canonical content-defined family, optimized replay witnesses, and stratified tails.

The 3.2 review: "The outstanding comparison is against an optimized authenticated structure with
content-defined grouping at every level, including appropriate boundary context"; "Include
optimized authenticated replay and a fully content-defined canonical competitor"; "Tail behavior
also needs substantially larger samples ... Use stratified sampling across repeats, low-complexity
sequence, edit locations, and edit types, then report distributions and uncertainty."

Structures. All are built over the AMST's own content-defined leaves (so leaf-level work is equal),
with Keccak-256, nodes of 3 + 40 m bytes, at most G_MAX = 64 children, at least G_MIN = 4 before a
content-defined end, and the AMST's end probability, so that only the internal grouping differs:

  AMST       item-local ends: a child's own hash decides whether it ends its group (gl1-seq)
  PROLLY-w   a group ends after a child when the hash of the last w children of the level (a
             rolling window across group ends, as in prolly trees: Noms, Dolt) has the end flag;
             w = 2, 4, 8 (w = 1 is the AMST rule, used as a check)
  CDC32      positional internal grouping: 32 children per node by index (B17)

Witness model ("optimized replay"). For an update from canonical tree T to canonical tree T', the
old objects a verifier holding only T's root must read to recompute T''s root: (a) the old leaves
that the new leaves copy symbols from; (b) for every node of T' that T lacks, the old nodes holding
its children that T has (to learn their hashes and lengths); (c) with a window that can reach
across a group start (w > G_MIN), the old parents of the nodes next to each run of new nodes at a
level, whose hashes the end decisions there read (with w <= G_MIN an end decision reads only
children of its own group, so nothing is added: THEORY Theorem 2 at an internal level); (d) the
paths from T's root to all of these. It assumes a verifier that asks for exactly these objects and
reuses every shared subtree whole: an estimate of what replay over that structure must read, not an
implementation of a verifier, and not a bound on certificates, whose verifier checks the output
against the inputs' frontiers instead of replaying; the AMST's actual compact certificate is
reported beside the AMST's own model witness. Sizes include the statement (pieces) as B17 does.
(The first 3.3 run charged the neighbouring nodes themselves for every w > 1, which overstated
PROLLY-2 and PROLLY-4; corrected after an external review.)

Stratified tails: point and small edits of chr21 drawn per stratum (unique 32-mer context,
repeated 32-mer context, low complexity: homopolymer or short tandem repeat, within 5 kb of an
assembly gap, within 32 bases of a leaf end) and per type (SNV, 1-bp and 50-bp insertions and
deletions, 1-kb insertions and deletions); the AMST certificate for every draw, the model
witnesses for a subsample; medians, 90th and 99th percentiles and maxima with bootstrap
confidence intervals.

Run: GSQ_DATA=... B16_GRCH37=... python3 -I b22_family.py [cert_per_cell] [model_per_cell]
"""
import bisect
import os
import random
import statistics
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import CHR21, CHR22, read_one, save  # noqa: E402

from gl1seq import DNA, build, normalize  # noqa: E402
from gl1seq import binary as BIN  # noqa: E402
from gl1seq import certify as C  # noqa: E402
from gl1seq import reuse as RU  # noqa: E402
from gl1seq import splice as S  # noqa: E402
from gl1seq.hashing import K  # noqa: E402
from gl1seq.segment import G_MAX, G_MIN, group_flag  # noqa: E402
from gl1seq.tree import decode_node, encode_node  # noqa: E402

import b17_auth as B17  # noqa: E402

RULES = [("AMST", ("window", 1)), ("PROLLY-2", ("window", 2)), ("PROLLY-4", ("window", 4)),
         ("PROLLY-8", ("window", 8)), ("CDC32", ("positional", 32))]


# ----------------------------------------------------------------------------- shapes
class Shape:
    """A canonical tree as levels of items: levels[0] the leaves, levels[j] the nodes of level j,
    ranges[j][i] the children of node i of level j (a range of level j - 1), size[j][i] its bytes."""

    def __init__(self, levels, ranges, size):
        self.levels, self.ranges, self.size = levels, ranges, size
        self.parent = [None] * len(levels)
        for j in range(1, len(levels)):
            par = np.zeros(len(levels[j - 1]), np.int64)
            for i, (c0, c1) in enumerate(ranges[j]):
                par[c0:c1] = i
            self.parent[j - 1] = par
        self.hashset = [set(h for h, _ in lv) for lv in levels]
        self._pos = [None] * len(levels)
        self.starts = np.concatenate(([0], np.cumsum([ln for _, ln in levels[0]], dtype=np.int64)))

    def positions(self, j):
        if self._pos[j] is None:
            d = {}
            for i, (h, _) in enumerate(self.levels[j]):
                d.setdefault(h, []).append(i)
            self._pos[j] = d
        return self._pos[j]

    @property
    def top(self):
        return self.levels[-1][0][0]


def shape_of_tree(get, top, n, leaf_size):
    """The shape of a stored canonical tree (an AMST, old or spliced), read from its top down."""
    levels_td, sizes_td, counts_td = [], [], []
    cur = [(top, n)]
    lvl = decode_node(get(top))[0]
    while True:
        sizes, counts, nxt = [], [], []
        for h, _ in cur:
            x = get(h)
            kids = decode_node(x)[1]
            sizes.append(len(x))
            counts.append(len(kids))
            nxt.extend(kids)
        levels_td.append(cur)
        sizes_td.append(sizes)
        counts_td.append(counts)
        if lvl == 1:
            levels_td.append(nxt)
            sizes_td.append([leaf_size(h) for h, _ in nxt])
            counts_td.append(None)
            break
        cur = nxt
        lvl -= 1
    levels, sizes, counts = levels_td[::-1], sizes_td[::-1], counts_td[::-1]
    ranges = [None]
    for j in range(1, len(levels)):
        out, c = [], 0
        for m in counts[j]:
            out.append((c, c + m))
            c += m
        ranges.append(out)
    return Shape(levels, ranges, sizes)


_FLAG = {}
_NODE = {}


def window_ends(hashes, w):
    """Greedy group ends with G_MIN/G_MAX, ending after child j when the window of the last w
    children of the level (across group ends) has the end flag."""
    def flag(j):
        if w == 1:
            return group_flag(hashes[j])
        key = b"".join(hashes[max(0, j - w + 1):j + 1])
        f = _FLAG.get(key)
        if f is None:
            f = _FLAG[key] = group_flag(K(key))
        return f
    ends, s, n = [], 0, len(hashes)
    while s < n:
        cap = min(s + G_MAX, n)
        e = cap
        for j in range(s + G_MIN - 1, cap):
            if flag(j):
                e = j + 1
                break
        ends.append(e)
        s = e
    return ends


def shape_of_rule(leaves, leaf_sizes, rule):
    kind, p = rule
    levels, ranges, sizes = [list(leaves)], [None], [list(leaf_sizes)]
    lvl = 0
    while len(levels[-1]) > 1:
        items = levels[-1]
        lvl += 1
        if kind == "positional":
            ends = list(range(p, len(items), p)) + [len(items)]
        else:
            ends = window_ends([h for h, _ in items], p)
        nxt, rg, sz, s = [], [], [], 0
        for e in ends:
            kids = items[s:e]
            enc = encode_node(lvl, kids)
            h = _NODE.get(enc)
            if h is None:
                h = _NODE[enc] = K(enc)
            nxt.append((h, sum(ln for _, ln in kids)))
            rg.append((s, e))
            sz.append(len(enc))
            s = e
        levels.append(nxt)
        ranges.append(rg)
        sizes.append(sz)
    return Shape(levels, ranges, sizes)


# ----------------------------------------------------------------------------- the witness model
def piece_segments(pieces):
    segs, o = [], 0
    for p in pieces:
        ln = len(p)
        if ln:
            segs.append((o, o + ln, p.start if isinstance(p, S.Ref) else None))
        o += ln
    return segs


def model_witness(old: Shape, new: Shape, pieces, w: int) -> dict:
    R = set()
    # (a) old leaves the new leaves copy from
    segs = piece_segments(pieces)
    seg_starts = [s[0] for s in segs]
    for i, (h, ln) in enumerate(new.levels[0]):
        if h in old.hashset[0]:
            continue
        o0 = int(new.starts[i])
        o1 = o0 + ln
        k = max(0, bisect.bisect_right(seg_starts, o0) - 1)
        while k < len(segs) and segs[k][0] < o1:
            s0, s1, src = segs[k]
            x, y = max(o0, s0), min(o1, s1)
            if x < y and src is not None:
                a, b = src + x - s0, src + y - s0
                i0 = int(np.searchsorted(old.starts, a, "right")) - 1
                i1 = int(np.searchsorted(old.starts, b - 1, "right")) - 1
                for t in range(max(0, i0), min(len(old.levels[0]) - 1, i1) + 1):
                    R.add((0, t))
            k += 1
    # (b) old parents of the old children of new nodes; (c) neighbours of runs of new nodes
    top_old = len(old.levels) - 1
    for j in range(1, len(new.levels)):
        hs = old.hashset[j] if j < len(old.levels) else set()
        pos_prev = old.positions(j - 1) if j - 1 < len(old.levels) else {}
        is_new = [h not in hs for h, _ in new.levels[j]]
        for i, (h, ln) in enumerate(new.levels[j]):
            if not is_new[i]:
                continue
            c0, c1 = new.ranges[j][i]
            for c in range(c0, c1):
                hc = new.levels[j - 1][c][0]
                cand = pos_prev.get(hc)
                if not cand or j - 1 >= top_old:
                    continue
                par = old.parent[j - 1]
                pick = next((p for p in cand if (j, int(par[p])) in R), cand[0])
                R.add((j, int(par[pick])))
        # (c) a window that can reach across a group start (w > G_MIN: the first eligible end of a
        # group, after its G_MIN-th child, reads w - G_MIN children of the group before) makes the
        # end decisions next to a run of new nodes read the old groups on both sides of the run:
        # their parents hold the hashes. With w <= G_MIN every window an end decision reads lies
        # inside its own group, as for the AMST (THEORY Theorem 2 at an internal level), and nothing
        # is added. (3.3's first B22 added the neighbouring nodes themselves for every w > 1.)
        if w > G_MIN and j < len(old.levels) - 1:
            pos_j = old.positions(j)
            i = 0
            while i < len(is_new):
                if not is_new[i]:
                    i += 1
                    continue
                e = i
                while e < len(is_new) and is_new[e]:
                    e += 1
                for q in (i - 1, e):
                    if 0 <= q < len(is_new) and not is_new[q]:
                        cand = pos_j.get(new.levels[j][q][0])
                        if cand:
                            R.add((j + 1, int(old.parent[j][cand[0]])))
                i = e
    # (d) paths to the root
    for (j, p) in list(R):
        while j < top_old:
            p = int(old.parent[j][p])
            j += 1
            if (j, p) in R:
                break
            R.add((j, p))
    sizes = [old.size[j][p] for j, p in R]
    return {"objects": len(R), "bytes": sum(B17.uv_len(x) + x for x in sizes) + 2 * B17.uv_len(len(sizes))}


# ----------------------------------------------------------------------------- one update
class Base:
    """The input chromosome under every rule."""

    def __init__(self, codes):
        self.codes = codes
        self.tree = build(codes, DNA)
        self.store = dict(self.tree.objects)
        self.T = S.Tree.of(self.tree)
        self.leaf_size = lambda h: len(self.store[h])
        self.leaves = list(self.tree.leaves)
        self.leaf_sizes = [len(self.store[h]) for h, _ in self.leaves]
        self.shapes = {}
        for name, rule in RULES:
            if name == "AMST":
                self.shapes[name] = shape_of_tree(self.store.get, self.tree.top, self.tree.n, self.leaf_size)
            else:
                self.shapes[name] = shape_of_rule(self.leaves, self.leaf_sizes, rule)
        # the AMST rule rebuilt from the leaves is the AMST (a check of the shape builder)
        assert shape_of_rule(self.leaves, self.leaf_sizes, ("window", 1)).top == self.tree.top


def run_update(base: Base, pieces, models=True):
    t0 = time.perf_counter()
    r = S.splice(base.store.get, pieces, DNA)
    get2 = lambda h: r.objects.get(h) or base.store.get(h)      # noqa: E731
    cert = C.certify(get2, pieces, r.tree, r.objects)
    compact = BIN.encode_certificate_compact(cert)
    t_prove = time.perf_counter() - t0
    t0 = time.perf_counter()
    C.verify_certificate(BIN.decode(compact))
    t_verify = time.perf_counter() - t0
    row = {"AMST certificate": len(compact), "prove_s": t_prove, "verify_s": t_verify}
    if not models:
        return row
    st = B17.statement_bytes_compact(cert)
    new_amst = shape_of_tree(get2, r.tree.top, r.tree.n, lambda h: len(get2(h)))
    leaves = new_amst.levels[0]
    sizes = new_amst.size[0]
    for name, rule in RULES:
        new = new_amst if name == "AMST" else shape_of_rule(leaves, sizes, rule)
        w = rule[1] if rule[0] == "window" else 1
        m = model_witness(base.shapes[name], new, pieces, w)
        row[name] = m["bytes"] + st + 16
    return row


# ----------------------------------------------------------------------------- strata
def strata_positions(codes, tree, rng, per, k=32):
    """Positions of chr21 by stratum (first matching): gap (within 5 kb of a run of >= 1 kb N),
    low complexity (a 24-base window around the position is periodic with period 1-6), leaf end
    (within 32 bases of an AMST leaf end), repeat (the 32-mer around it occurs again), unique."""
    n = len(codes)
    counts = RU.KmerCounts(codes, k)
    import b16_assembly_sv as B16
    gaps = B16.n_runs(codes)
    gap_lo = [a - 5000 for a, b in gaps]
    cuts = np.array(tree.cuts, np.int64)
    want = {s: [] for s in ("gap", "low complexity", "leaf end", "repeat", "unique")}
    tries = 0
    while min(len(v) for v in want.values()) < per and tries < 50_000_000:
        tries += 1
        p = rng.randrange(1000, n - 2_000_000)
        if codes[p] not in (1, 2, 4, 8):
            continue
        i = bisect.bisect_right(gap_lo, p) - 1
        if i >= 0 and p < gaps[i][1] + 5000:
            s = "gap"
        else:
            win = codes[p - 12:p + 12]
            if any(all(win[t] == win[t + d] for t in range(len(win) - d)) for d in range(1, 7)):
                s = "low complexity"
            else:
                c = int(np.searchsorted(cuts, p))
                near = min(abs(int(cuts[min(c, len(cuts) - 1)]) - p), abs(int(cuts[max(0, c - 1)]) - p))
                if near <= 32:
                    s = "leaf end"
                else:
                    v, ok = RU.kmers(np.frombuffer(codes[p - 16:p + 16], np.uint8), k)
                    s = "repeat" if ok[0] and counts.count(v[:1])[0] >= 2 else ("unique" if ok[0] else None)
        if s and len(want[s]) < per:
            want[s].append(p)
    return want


def edit_of(kind, p, codes, rng):
    alt = bytes([next(c for c in (2, 4, 8, 1) if c != codes[p])])
    rnd = lambda m: bytes(rng.choice((1, 2, 4, 8)) for _ in range(m))     # noqa: E731
    return {"snv": (p, 1, alt), "ins1": (p, 0, b"\x02"), "del1": (p, 1, b""), "ins50": (p, 0, rnd(50)),
            "del50": (p, 50, b""), "ins1kb": (p, 0, rnd(1000)), "del1kb": (p, 1000, b"")}[kind]


KINDS = ("snv", "ins1", "del1", "ins50", "del50", "ins1kb", "del1kb")


def describe(values, rng, boot=1000):
    v = np.array(sorted(values), float)
    out = {"n": len(v), "median": float(np.median(v)), "p90": float(np.percentile(v, 90)),
           "p99": float(np.percentile(v, 99)), "max": float(v.max()), "mean": float(v.mean())}
    if len(v) >= 20:
        idx = np.array([[rng.randrange(len(v)) for _ in range(len(v))] for _ in range(boot)])
        meds = np.median(v[idx], axis=1)
        p99 = np.percentile(v[idx], 99, axis=1)
        out["median_ci95"] = [float(np.percentile(meds, 2.5)), float(np.percentile(meds, 97.5))]
        out["p99_ci95"] = [float(np.percentile(p99, 2.5)), float(np.percentile(p99, 97.5))]
    return out


def main():
    per_cert = int(sys.argv[1]) if len(sys.argv) > 1 else 200
    per_model = int(sys.argv[2]) if len(sys.argv) > 2 else 40
    _, _, seq = read_one(CHR21)
    codes, _ = normalize(seq, DNA)
    t0 = time.perf_counter()
    base = Base(codes)
    shapes = {name: {"depth": len(s.levels) - 1, "nodes": sum(len(lv) for lv in s.levels[1:]),
                     "mean_children": len(s.levels[0]) / max(1, len(s.levels[1]))} for name, s in base.shapes.items()}
    print("built %.1fs" % (time.perf_counter() - t0), shapes, flush=True)
    res = {"n": len(codes), "shapes": shapes, "rules": RULES}
    rng = random.Random(22)
    # ---- B17's workloads under the model
    rows = []
    for w, pieces in B17.workloads(codes, rng, base.T):
        row = run_update(base, pieces)
        row["workload"] = w
        rows.append(row)
    res["workloads"] = {}
    for w in dict.fromkeys(r["workload"] for r in rows):
        sub = [r for r in rows if r["workload"] == w]
        res["workloads"][w] = {k: statistics.median(r[k] for r in sub) for k in sub[0] if k != "workload"}
        res["workloads"][w]["trials"] = len(sub)
        print(w, {k: round(v) if k not in ("prove_s", "verify_s") else round(v, 4)
                  for k, v in res["workloads"][w].items()}, flush=True)
    # ---- the assembly revision
    g37 = os.environ.get("B16_GRCH37")
    if g37:
        import b16_assembly_sv as B16
        c37 = normalize(read_one(g37)[2], DNA)[0]
        c38 = normalize(read_one(CHR22)[2], DNA)[0]
        b37 = Base(c37)
        t38 = build(c38, DNA)
        pieces, _ = B16.piece_table_between(c37, b37.tree, c38, t38)
        row = run_update(b37, pieces)
        res["grch37_to_38"] = row
        print("grch37_to_38", {k: round(v) if not k.endswith("_s") else round(v, 3) for k, v in row.items()}, flush=True)
        del b37
    # ---- stratified tails
    srng = random.Random(2022)
    t0 = time.perf_counter()
    pos = strata_positions(codes, base.tree, srng, per_cert)
    print("strata drawn %.0fs" % (time.perf_counter() - t0), {k: len(v) for k, v in pos.items()}, flush=True)
    tails = {}
    for stratum, ps in pos.items():
        for kind in KINDS:
            certs, times, models = [], [], {name: [] for name, _ in RULES}
            for t, p in enumerate(ps):
                e = edit_of(kind, p, codes, srng)
                pieces = S.edit_pieces(base.T, [e])
                row = run_update(base, pieces, models=t < per_model)
                certs.append(row["AMST certificate"])
                times.append(row["verify_s"])
                if t < per_model:
                    for name, _ in RULES:
                        models[name].append(row[name])
            cell = {"AMST certificate": describe(certs, srng), "verify_s": describe(times, srng),
                    "models": {name: describe(v, srng) for name, v in models.items() if v}}
            tails["%s / %s" % (stratum, kind)] = cell
            print(stratum, kind, "cert median %.0f p99 %.0f max %.0f" % (
                cell["AMST certificate"]["median"], cell["AMST certificate"]["p99"], cell["AMST certificate"]["max"]),
                {k: round(v["median"]) for k, v in cell["models"].items()}, flush=True)
    res["tails"] = {"per_cell_certificates": per_cert, "per_cell_models": per_model, "cells": tails}
    save("b22_family", res)


if __name__ == "__main__":
    main()
