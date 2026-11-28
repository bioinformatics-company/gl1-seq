#!/usr/bin/env python3
"""B6. The model against the data: leaf and node size distributions, depth, edit locality and
history independence, on random sequence and on real chr21 / proteome."""
import bisect
import math
import os
import sys
import random
import statistics

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import CHR21, PROTEOME, Timer, read_one, save
from gl1seq import alphabet as A
from gl1seq import delta as DL
from gl1seq import records as RC
from gl1seq import tree as T
from gl1seq.repo import lift_runs, merge_runs
from gl1seq.fasta import read_fasta
from gl1seq.segment import G_MAX, G_MIN, SEG

R = random.Random(13)


def model_leaf(p):
    """Truncated geometric: L = Lmin + G, G >= 0 the anchor wait beyond Lmin-1, capped at Lmax."""
    q = p.tau / 2 ** 64
    span = p.lmax - p.lmin
    mean = p.lmin + sum((1 - q) ** g for g in range(1, span + 1))
    p_cap = (1 - q) ** span
    return {"mean": round(mean, 1), "P(cut at Lmax)": round(p_cap, 5)}


def model_fanout():
    q = 1 / 16
    m = sum(min(G_MAX, G_MIN + j) * q * (1 - q) ** j for j in range(G_MAX - G_MIN)) + G_MAX * (1 - q) ** (G_MAX - G_MIN)
    return round(m, 2)


def leaf_stats(t, lmax):
    ls = [ln for _, ln in t.leaves[:-1]]
    return {"leaves": len(t.leaves), "mean": round(statistics.mean(ls), 1), "sd": round(statistics.pstdev(ls), 1),
            "p5": int(np.percentile(ls, 5)), "median": int(np.percentile(ls, 50)), "p95": int(np.percentile(ls, 95)),
            "cut at Lmax (%)": round(100 * sum(1 for x in ls if x == lmax) / len(ls), 2),
            "mean fanout": round(statistics.mean(len(T.decode_node(t.objects[h])[1]) for lvl in t.levels[1:-1]
                                                  for h, _ in lvl) if t.depth > 1 else 0, 2),
            "depth": t.depth}


def random_edit(codes, lo=0, hi=None):
    """A random SNV (70%), deletion or insertion of 1-20 bp at a position drawn uniformly from the
    whole chromosome (its N runs included), or from [lo, hi)."""
    p = R.randrange(lo, (len(codes) - 100) if hi is None else hi)
    kind = R.random()
    if kind < 0.7:
        return DL.Edit(p, 1, bytes([1 if codes[p] != 1 else 2]))
    if kind < 0.85:
        return DL.Edit(p, R.randint(1, 20), b"")
    return DL.Edit(p, 0, bytes(R.choice((1, 2, 4, 8)) for _ in range(R.randint(1, 20))))


def n_runs(codes, min_len=1000):
    """(start, end) of runs of N of at least min_len."""
    a = np.frombuffer(codes, np.uint8) == A.normalize("N", A.DNA)[0][0]
    d = np.diff(np.concatenate([[0], a.view(np.int8), [0]]))
    starts, ends = np.flatnonzero(d == 1), np.flatnonzero(d == -1)
    return [(int(x), int(y)) for x, y in zip(starts, ends) if y - x >= min_len]


def edit_locality(t, codes, k=400, lo=0, hi=None):
    """Incremental edits (tree.edit_many) on the in-memory chr21 tree at uniformly drawn positions:
    new objects, leaves re-cut and time, reported overall and split by whether the edit falls in a
    run of N (an anchor-free region: the cuts there follow Lmax, so an insertion re-cuts the rest of
    the run, though the re-cut leaves are again all N and mostly already stored)."""
    runs = n_runs(codes)
    starts = [a for a, _ in runs]
    old = set(t.objects)
    reader = lambda a, b: codes[a:b]
    rows = []
    for _ in range(k):
        e = random_edit(codes, lo, hi)
        with Timer() as te:
            t2, changes = T.edit_many(t, reader, [(e.pos, e.dellen, e.ins)])
        fresh = [h for h in dict.keys(t2.objects) if h not in old]
        leaves = {h for h, _ in t2.leaves}
        i = bisect.bisect_right(starts, e.pos) - 1
        in_n = i >= 0 and runs[i][0] <= e.pos < runs[i][1]
        rows.append((in_n, sum(1 for h in fresh if h in leaves), len(fresh), sum(j1 - j0 for j0, j1, _ in changes), te.s,
                     e.dellen == 1 and len(e.ins) == 1))

    def summ(rs):
        if not rs:
            return {"edits": 0}
        return {"edits": len(rs), "new leaves per edit (mean)": round(statistics.mean(r[1] for r in rs), 3),
                "new leaves per edit (max)": max(r[1] for r in rs),
                "new objects per edit (mean)": round(statistics.mean(r[2] for r in rs), 2),
                "old leaves re-cut per edit (mean)": round(statistics.mean(r[3] for r in rs), 2),
                "old leaves re-cut per edit (max)": max(r[3] for r in rs),
                "incremental edit ms (median)": round(1000 * statistics.median(r[4] for r in rs), 2),
                "incremental edit ms (mean)": round(1000 * statistics.mean(r[4] for r in rs), 2),
                "incremental edit ms (max)": round(1000 * max(r[4] for r in rs), 1)}
    out = summ(rows)
    out["N runs >= 1 kb: bases (%)"] = round(100 * sum(b - a for a, b in runs) / len(codes), 2)
    out["edits outside N runs"] = summ([r for r in rows if not r[0]])
    if any(not r[0] and r[5] for r in rows) and any(not r[0] and not r[5] for r in rows):
        out["edits outside N runs"]["SNVs: new leaves per edit (mean)"] = \
            round(statistics.mean(r[1] for r in rows if not r[0] and r[5]), 3)
        out["edits outside N runs"]["indels: new leaves per edit (mean)"] = \
            round(statistics.mean(r[1] for r in rows if not r[0] and not r[5]), 3)
    out["edits inside N runs"] = summ([r for r in rows if r[0]])
    return out


def region_stats(t, codes, lo, hi, k=20):
    """Repetitiveness and leaf statistics of [lo, hi): distinct k-mers, leaves, Lmax cuts."""
    a = np.frombuffer(codes[lo:hi], np.uint8)
    v = np.zeros(len(a) - k + 1, np.uint64)
    for i in range(k):
        v = (v << np.uint64(3)) ^ a[i:len(a) - k + 1 + i].astype(np.uint64)
    cuts = np.array(t.cuts)
    lens = np.diff(np.concatenate(([0], cuts)))
    sel = (cuts > lo) & (cuts <= hi)
    return {"span": [lo, hi], "distinct 20-mers (%)": round(100 * len(np.unique(v)) / len(v), 1),
            "leaves": int(sel.sum()), "mean leaf": round(float(lens[sel].mean()), 1),
            "Lmax cuts (%)": round(100 * float((lens[sel] == SEG["nuc"].lmax).mean()), 1)}


def batch_edits(t, codes, k=1000):
    pos = sorted(R.sample(range(0, len(codes) - 100), k))
    eds = DL.canonicalize([DL.Edit(p, 1, bytes([1 if codes[p] != 1 else 2])) for p in pos], len(codes))
    with Timer() as te:
        t2, _ = T.edit_many(t, lambda a, b: codes[a:b], [(e.pos, e.dellen, e.ins) for e in eds])
    with Timer() as tf:
        ref = T.build(DL.apply(codes, eds), A.DNA)
    return {"SNVs": len(eds), "incremental s": round(te.s, 2), "rebuild s": round(tf.s, 2),
            "identical id": t2.id == ref.id}


def uvarint(x):
    out = bytearray()
    while True:
        b = x & 127
        x >>= 7
        out.append(b | (128 if x else 0))
        if not x:
            return bytes(out)


def mask_locality(t, codes, mask, k=50):
    """Records and objects an indel rewrites in a soft-mask layer, and the layer's size: leaf-aligned
    records (gl1-seq) against absolute (start, length) records as u32 pairs, and against
    gap-encoded runs (varint gap from the previous run's end, varint length). Gap encoding also
    rewrites O(1) records, but finding the runs at a position then needs prefix sums over the
    whole layer; leaf-aligned records are found through the sequence's own leaf index."""
    runs = merge_runs(mask)
    absolute = lambda rs: RC.build_rtree(RC.KIND_LIST, [s.to_bytes(4, "big") + l.to_bytes(4, "big") for s, l in rs])

    def gapped(rs):
        recs, prev = [], 0
        for s0, l0 in rs:
            recs.append(uvarint(s0 - prev) + uvarint(l0))
            prev = s0 + l0
        return RC.build_rtree(RC.KIND_LIST, recs)
    abs_old = absolute(runs)
    gap_old = gapped(runs)
    track_old = RC.build_rtree(RC.KIND_MASK, RC.mask_track(t.cuts, runs))
    abs_recs, abs_objs, tr_recs, tr_objs, gap_recs, gap_objs = [], [], [], [], [], []
    for _ in range(k):
        p = R.randrange(0, len(codes) - 100)
        e = DL.Edit(p, R.randint(1, 20), b"") if R.random() < 0.5 else DL.Edit(p, 0, bytes([1, 2, 4, 8])[:R.randint(1, 4)])
        new_runs = lift_runs(runs, [e])
        a2 = absolute(new_runs)
        abs_recs.append(sum(1 for x, y in zip(abs_old.records, a2.records) if x != y) + abs(len(a2.records) - len(abs_old.records)))
        abs_objs.append(len(set(a2.objects) - set(abs_old.objects)))
        g2 = gapped(new_runs)
        gap_recs.append(sum(1 for x, y in zip(gap_old.records, g2.records) if x != y) + abs(len(g2.records) - len(gap_old.records)))
        gap_objs.append(len(set(g2.objects) - set(gap_old.objects)))
        t2, changes = T.edit_many(t, lambda a, b: codes[a:b], [(e.pos, e.dellen, e.ins)])
        rec_changes, dj = [], 0
        for j0, j1, items in changes:
            jn0 = j0 + dj
            a_new = t2.cuts[jn0 - 1] if jn0 else 0
            region = t2.cuts[jn0:jn0 + len(items)]
            rec_changes.append((j0, j1, RC.mask_track(region, [r for r in new_runs if r[0] < region[-1] and r[0] + r[1] > a_new], a_new)))
            dj += len(items) - (j1 - j0)
        tr2 = RC.edit_rtree(track_old, rec_changes)
        assert tr2.id == RC.build_rtree(RC.KIND_MASK, RC.mask_track(t2.cuts, new_runs)).id
        tr_recs.append(sum(1 for x, y in zip(track_old.records, tr2.records) if x != y) + abs(len(tr2.records) - len(track_old.records)))
        tr_objs.append(len([h for h in dict.keys(tr2.objects) if h not in track_old.objects]))
    return {"indels": k, "mask runs": len(runs),
            "absolute records rewritten (mean)": round(statistics.mean(abs_recs)),
            "absolute objects rewritten (mean)": round(statistics.mean(abs_objs)),
            "gap-encoded records rewritten (mean)": round(statistics.mean(gap_recs), 2),
            "gap-encoded objects rewritten (mean)": round(statistics.mean(gap_objs), 2),
            "gap-encoded layer bytes": sum(len(v) for v in gap_old.objects.values()),
            # an augmented tree (each child entry also carries its subtree's span, 8 bytes) finds a
            # position by descent instead of prefix sums; an indel rewrites the same path
            "gap-encoded + subtree spans, layer bytes": sum(len(v) for v in gap_old.objects.values()) +
                8 * sum(len(T.decode_node(gap_old.objects[h])[1]) for lvl in gap_old.levels[1:] for h, _ in lvl),
            "leaf-aligned records rewritten (mean)": round(statistics.mean(tr_recs), 2),
            "leaf-aligned objects rewritten (mean)": round(statistics.mean(tr_objs), 2),
            "absolute layer bytes": sum(len(v) for v in abs_old.objects.values()),
            "leaf-aligned layer bytes": sum(len(v) for v in track_old.objects.values())}


def history_independence(n=200_000, trials=20):
    """The id depends only on the final sequence: the same edits (substitutions, deletions and
    insertions) applied one by one in random orders, each mapped into the coordinates of the
    sequence it is applied to, always give the id of a fresh build."""
    base, _ = A.normalize("".join(R.choice("ACGT") for _ in range(n)), A.DNA)
    edits = []
    for p in sorted(R.sample(range(0, n - 50, 50), 60)):         # spaced 50 apart: never overlapping
        kind = R.random()
        if kind < 0.4:
            edits.append(DL.Edit(p, 1, bytes([1 if base[p] != 1 else 2])))
        elif kind < 0.7:
            edits.append(DL.Edit(p, R.randint(1, 30), b""))
        else:
            edits.append(DL.Edit(p, 0, bytes(R.choice((1, 2, 4, 8)) for _ in range(R.randint(1, 30)))))
    target = T.build(DL.apply(base, edits), A.DNA).id
    same = 0
    for _ in range(trials):
        order = list(edits)
        R.shuffle(order)
        t, c, done = T.build(base, A.DNA), base, []
        for e in order:
            shift = sum(len(d.ins) - d.dellen for d in done if d.pos < e.pos)
            t, c = T.edit(t, c, e.pos + shift, e.dellen, e.ins)
            done.append(e)
        same += t.id == target
    return {"trials": trials, "edits": len(edits),
            "indels": sum(1 for e in edits if e.dellen != len(e.ins)), "identical ids": same}


def main():
    out = {"model": {"nuc leaf": model_leaf(SEG["nuc"]), "aa leaf": model_leaf(SEG["aa"]),
                     "node fanout": model_fanout()}}
    rnd, _ = A.normalize("".join(R.choice("ACGT") for _ in range(20_000_000)), A.DNA)
    tr = T.build(rnd, A.DNA)
    out["random DNA 20 Mb"] = leaf_stats(tr, SEG["nuc"].lmax)
    _, name, seq = read_one(CHR21)
    codes, mask = A.normalize(seq, A.DNA)
    t = T.build(codes, A.DNA)
    out["chr21"] = leaf_stats(t, SEG["nuc"].lmax)
    out["chr21 edit locality"] = edit_locality(t, codes)
    # the centromeric alpha-satellite arrays of chr21 (GRCh38 models; 9-23% distinct 20-mers):
    # anchors either recur every few monomers (short leaves) or never (Lmax cuts, no resync)
    sat = (10_900_000, 12_950_000)
    out["chr21 centromeric satellite"] = {"region": region_stats(t, codes, *sat),
                                          "edit locality": edit_locality(t, codes, 300, *sat)}
    out["chr21 batch of 1000 SNVs"] = batch_edits(t, codes)
    out["chr21 soft-mask layer under indels"] = mask_locality(t, codes, mask)
    with Timer() as tb:
        T.build(codes, A.DNA)
    out["chr21 full rebuild ms"] = round(1000 * tb.s)
    out["history independence"] = history_independence()
    # proteins: one leaf unless longer than Lmin of the aa family
    lens = [len(A.normalize(s, A.PROTEIN)[0]) for _, s in read_fasta(PROTEOME)]
    out["human proteome"] = {"proteins": len(lens), "single-leaf proteins (%)": round(100 * sum(1 for x in lens if x < SEG["aa"].lmin) / len(lens), 2),
                             "longest": max(lens)}
    save("b6_theory", out)


if __name__ == "__main__":
    main()
