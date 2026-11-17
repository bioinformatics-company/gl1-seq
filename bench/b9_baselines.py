#!/usr/bin/env python3
"""B9. Matched baselines: what the anchored Merkle sequence tree (AMST) itself contributes.

A reviewer asked for a matched comparison against generic prolly / POS-style sequence trees with the
same nucleotide codec and comparable chunk sizes. Every scheme here cuts the same DNA code string
(gl1seq.normalize, codes 0..15), stores its leaves with gl1-seq's canonical leaf encoding and hash
(N2R/N4, K(0x00 | leaf)) and its internal nodes in gl1-seq's node format
(0x01 | level | m | m x (len:u64 | hash:32), hash K(node)), so only the chunking rules differ.

  S1     AMST (gl1seq.build): k = 16 anchors, theta = 1/3072, Lmin = 1024, Lmax = 16384; groups end
         at a child hash flag (1/16) with G_MIN = 4, G_MAX = 64.
  S2     prolly / Noms-style: a leaf ends after every position whose window hash (the last w symbols)
         passes a threshold, no minimum, no maximum; a group ends after every child whose hash flag
         fires (1/19), no minimum, no maximum. w = 16 and w = 64 (Noms hashes a 64-byte window).
  S3     POS-tree-style (ForkBase): pattern probability 1/4096 on a w = 16 (or 48) window, no
         minimum, forced split at 16384; child-hash pattern 1/16, no minimum, at most 64 children.
  S4     fixed: 4096-symbol leaves, fan-out 19 (a position-defined Merkle tree).
  S5     AMST ablations: (a) Lmin = 1, theta kept, and theta re-tuned to the AMST's mean leaf;
         (b) no Lmax; (c) groups without G_MIN / G_MAX (flag re-tuned to 1/19 to keep the fan-out).

Metrics: M1 storage, M2 worst case in runs of N, M3 certification context, M4 edit locality,
M5 range-proof size, M6 sharing between haplotypes, M7 write-time verification cost. The script
writes results/b9_baselines.json and results/b9_baselines.md (the tables and findings are generated
from the JSON; `--md-only` regenerates the markdown from an existing JSON).
"""
import bisect
import json
import os
import statistics
import sys
import time
from dataclasses import dataclass
from typing import Dict, List, Optional

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))   # runs under python -I too
from common import CHR21, CHR22, GNOMAD21, RESULTS, read_one, save
import gl1seq
from gl1seq import alphabet as A
from gl1seq import delta as DL
from gl1seq import leafcodec as LC
from gl1seq import proof as PF
from gl1seq import segment as SG
from gl1seq.hashing import K, M64, mix64, seed

U64 = np.uint64
TWO64 = 1 << 64
NCODE = 15
LMIN, LMAX = SG.SEG["nuc"].lmin, SG.SEG["nuc"].lmax
TAU_AMST = SG.SEG["nuc"].tau                 # floor(2^64 / 3072)
TAU_POS = TWO64 // 4096                      # POS-tree leaf pattern, 1/4096
TAU_POOL = TWO64 // 1024                     # candidates kept for calibration (theta up to 1/1024)
FANOUT = 19                                  # flag 1/19 for the schemes without G_MIN/G_MAX
G_TAU_19 = TWO64 // FANOUT
T0 = time.perf_counter()


def log(*a):
    print(f"[{time.perf_counter() - T0:7.1f}s]", *a, flush=True)


def plain(o):
    """JSON-safe copy (numpy scalars become Python numbers)."""
    return json.loads(json.dumps(o, default=lambda x: x.item() if hasattr(x, "item") else str(x)))


PARTIAL = os.path.join(RESULTS, "b9_baselines.partial.json")


def checkpoint(res):
    with open(PARTIAL, "w") as fh:
        json.dump(plain(res), fh)


# ----------------------------------------------------------------------------- window hashes
@dataclass(frozen=True)
class WinHash:
    """Window hash of the last w = 16 * words symbols ending at position q. One word is the
    segment.py construction, mix64(kmer16(q) XOR sigma); longer windows chain their 16-symbol
    words through mix64, oldest first: h = mix64(... mix64(mix64(w0 XOR sigma) XOR w1) ... XOR wJ)."""
    name: str
    words: int
    sigma: int

    @property
    def w(self) -> int:
        return 16 * self.words

    def all_n_value(self) -> int:
        word = M64                               # 16 codes of 15 (N), 4 bits each
        h = mix64(word ^ self.sigma)
        for _ in range(self.words - 1):
            h = mix64(h ^ word)
        return h


FUNCS = {f.name: f for f in (
    WinHash("amst", 1, SG.SEG["nuc"].sigma),
    WinHash("p16", 1, seed("b9/prolly/w16")),
    WinHash("p64", 4, seed("b9/prolly/w64")),
    WinHash("pos16", 1, seed("b9/pos/w16")),
    WinHash("pos48", 3, seed("b9/pos/w48")),
)}


def mix64_np(z):
    """SplitMix64 finalizer on a uint64 array (z itself is not modified)."""
    z = z ^ (z >> U64(30))
    z *= U64(0xBF58476D1CE4E5B9)
    z ^= z >> U64(27)
    z *= U64(0x94D049BB133111EB)
    z ^= z >> U64(31)
    return z


def kmer16(a, lo, hi):
    """kmer16(q) (4 bits per code, first code in the high bits) for q in [lo, hi); lo >= 15."""
    m = hi - lo
    seg = a[lo - 15:hi]
    pb = (seg[:-1] << 4) | seg[1:]               # byte i = code i, code i + 1
    out = np.zeros(m, U64)
    for j in range(8):
        out |= pb[2 * j:2 * j + m].astype(U64) << U64(8 * (7 - j))
    return out


def chain(words, base, lo, hi, f):
    h = None
    for j in range(f.words):
        off = 16 * (f.words - 1 - j)
        x = words[lo - off - base:hi - off - base]
        h = mix64_np(x ^ U64(f.sigma)) if h is None else mix64_np(h ^ x)
    return h


def win_values(a, lo, hi, f):
    """Window values for window-end positions [lo, hi); lo >= f.w - 1."""
    base = lo - 16 * (f.words - 1)
    return chain(kmer16(a, base, hi), base, lo, hi, f)


def pools(codes, names=tuple(FUNCS), tau_max=TAU_POOL, block=1 << 22):
    """For each window hash: positions q (window end) and values with value < tau_max, sorted by q."""
    a = np.frombuffer(codes, np.uint8)
    n = len(a)
    fs = [FUNCS[x] for x in names]
    jmax = max(f.words for f in fs)
    out = {f.name: ([], []) for f in fs}
    with np.errstate(over="ignore"):
        for lo in range(15, n, block):
            hi = min(n, lo + block)
            base = max(15, lo - 16 * (jmax - 1))
            words = kmer16(a, base, hi)
            for f in fs:
                flo = max(lo, f.w - 1)
                if flo >= hi:
                    continue
                h = chain(words, base, flo, hi, f)
                sel = np.flatnonzero(h < U64(tau_max))
                out[f.name][0].append(sel.astype(np.int64) + flo)
                out[f.name][1].append(h[sel])
    res = {}
    for k, (p, v) in out.items():
        res[k] = (np.concatenate(p) if p else np.zeros(0, np.int64), np.concatenate(v) if v else np.zeros(0, U64))
    return res


def seg_cands(seg: bytes, f: WinHash, tau: int):
    """Window-end positions r (relative to seg) whose whole window lies inside seg and passes tau."""
    L = len(seg)
    if L < f.w:
        return np.zeros(0, np.int64)
    a = np.frombuffer(seg, np.uint8)
    with np.errstate(over="ignore"):
        h = win_values(a, f.w - 1, L, f)
    return np.flatnonzero(h < U64(tau)).astype(np.int64) + (f.w - 1)


# ----------------------------------------------------------------------------- schemes
@dataclass(frozen=True)
class Scheme:
    key: str
    label: str
    fn: Optional[str] = None          # window hash (None: fixed-size leaves)
    tau: Optional[int] = None         # leaf threshold; None: calibrated per dataset (`tune`)
    tune: Optional[str] = None        # "count": match the AMST leaf count (no min, no max)
                                      # "count_lmax": the same with forced splits at lmax
    lmin: int = 1
    lmax: Optional[int] = None
    fixed: Optional[int] = None
    g_sigma: int = 0
    g_tau: int = 0
    g_min: int = 1
    g_max: Optional[int] = None
    g_fixed: Optional[int] = None

    @property
    def leaf_context(self) -> int:
        """Symbols before a leaf that its own boundaries depend on, from the rule: anchors at
        relative positions r in [lmin - 1, L - 1] count, and the window ending at r reaches w - 1 - r
        symbols back, so the deepest reach is w - lmin (none when lmin >= w)."""
        if self.fixed:
            return 0
        return max(0, FUNCS[self.fn].w - self.lmin)


SG_SIGMA = SG.G_SIGMA
SCHEMES = [
    Scheme("S1", "AMST (gl1-seq v3)", "amst", TAU_AMST, None, LMIN, LMAX, None, SG_SIGMA, SG.G_TAU, SG.G_MIN, SG.G_MAX),
    Scheme("S2-w16", "prolly/Noms, w=16, no min/max", "p16", None, "count", 1, None, None,
           seed("b9/prolly/group"), G_TAU_19, 1, None),
    Scheme("S2-w64", "prolly/Noms, w=64, no min/max", "p64", None, "count", 1, None, None,
           seed("b9/prolly/group"), G_TAU_19, 1, None),
    Scheme("S3-w16", "POS-tree, w=16, split at 16384", "pos16", TAU_POS, None, 1, 4 * 4096, None,
           seed("b9/pos/group"), TWO64 // 16, 1, 64),
    Scheme("S3-w48", "POS-tree, w=48, split at 16384", "pos48", TAU_POS, None, 1, 4 * 4096, None,
           seed("b9/pos/group"), TWO64 // 16, 1, 64),
    Scheme("S4", "fixed 4096 / fan-out 19", fixed=4096, g_fixed=FANOUT),
    Scheme("S5a", "AMST, Lmin=1 (theta 1/3072)", "amst", TAU_AMST, None, 1, LMAX, None, SG_SIGMA, SG.G_TAU,
           SG.G_MIN, SG.G_MAX),
    Scheme("S5a-t", "AMST, Lmin=1, theta re-tuned", "amst", None, "count_lmax", 1, LMAX, None, SG_SIGMA,
           SG.G_TAU, SG.G_MIN, SG.G_MAX),
    Scheme("S5b", "AMST, no Lmax", "amst", TAU_AMST, None, LMIN, None, None, SG_SIGMA, SG.G_TAU, SG.G_MIN, SG.G_MAX),
    Scheme("S5c", "AMST, groups w/o G_MIN/G_MAX", "amst", TAU_AMST, None, LMIN, LMAX, None, SG_SIGMA, G_TAU_19, 1,
           None),
]
BY_KEY = {s.key: s for s in SCHEMES}


def tau_of(sch: Scheme, params: Dict[str, int]) -> Optional[int]:
    return params[sch.key] if sch.tune else sch.tau


# ----------------------------------------------------------------------------- objects
def leaf_bytes(codes: bytes) -> bytes:
    """gl1-seq's canonical leaf. leafcodec.encode_leaf is used unchanged up to 65,535 symbols (it
    encodes past Lmax; only decode_leaf refuses L > 16,384). Longer leaves (schemes without a
    maximum) keep the layout with the N2R run count, run offsets and run lengths widened from u16
    to u32, choosing N2R iff 9 + ceil(L/4) + 9R <= 5 + ceil(L/2)."""
    L = len(codes)
    if L <= 65535:
        return LC.encode_leaf("nuc", codes)
    runs = LC.nuc_runs(codes)
    if 9 + -(-L // 4) + 9 * len(runs) <= 5 + -(-L // 2):
        body = b"".join(o.to_bytes(4, "big") + n.to_bytes(4, "big") + bytes([c]) for o, n, c in runs)
        return b"\x01" + L.to_bytes(4, "big") + len(runs).to_bytes(4, "big") + LC._pack2(codes) + body
    return b"\x02" + L.to_bytes(4, "big") + LC._pack4(codes)


_LEAF_CACHE: Dict[object, tuple] = {}


def leaf_obj(seg: bytes):
    """(hash, stored bytes) of a leaf; leaves of one repeated code and tiny leaves are memoized."""
    L = len(seg)
    key = None
    if L <= 32:
        key = seg
    elif seg.count(seg[0]) == L:
        key = (seg[0], L)
    if key is not None:
        r = _LEAF_CACHE.get(key)
        if r is not None:
            return r
    b = leaf_bytes(seg)
    r = (K(b"\x00" + b), len(b))
    if key is not None:
        _LEAF_CACHE[key] = r
    return r


def node_header(level: int, m: int) -> bytes:
    """gl1-seq's node header; m is a u8, so a node with more than 255 children (possible only
    without a maximum) is written 0x01 | level | 0x00 | m:u32 (m = 0 never occurs otherwise)."""
    if level > 255:
        raise RuntimeError("more than 255 levels")
    return bytes((1, level, m)) if m <= 255 else bytes((1, level, 0)) + m.to_bytes(4, "big")


class Level:
    __slots__ = ("h", "sz", "m", "ends")

    def __init__(self, h, sz, m, ends):
        self.h, self.sz, self.m, self.ends = h, sz, m, ends


class Tree:
    __slots__ = ("n", "cuts", "lh", "lsz", "levels")

    def __init__(self, n, cuts, lh, lsz, levels):
        self.n, self.cuts, self.lh, self.lsz, self.levels = n, cuts, lh, lsz, levels

    @property
    def top(self) -> bytes:
        return self.levels[-1].h[0] if self.levels else self.lh[0]

    @property
    def starts(self):
        return np.concatenate(([0], self.cuts[:-1]))


def greedy_ends(n: int, C, lmin: int, lmax: Optional[int]):
    """Ends (exclusive) of the greedy rule over n items with marked positions C (sorted): from s the
    segment ends after the first mark q >= s + lmin - 1 with q < cap, else at cap = min(s + lmax, n)
    (cap = n without a maximum). This is the rule of segment.cuts_from_anchors / group_ends."""
    C = np.asarray(C, np.int64)
    if lmin == 1:                                   # every mark ends a segment: vectorized
        b = C[C < n - 1] + 1
        if lmax is None:
            return np.append(b, np.int64(n))
        B = np.concatenate(([0], b, [n])).astype(np.int64)
        g = np.diff(B)
        k = (g - 1) // lmax
        if not k.any():
            return B[1:]
        reps = k + 1
        st = np.repeat(B[:-1], reps)
        j = np.arange(int(reps.sum()), dtype=np.int64) - np.repeat(np.cumsum(reps) - reps, reps) + 1
        return np.minimum(st + j * lmax, np.repeat(B[1:], reps))
    Cl = C.tolist()
    nc = len(Cl)
    out = []
    s = 0
    while s < n:
        lo = s + lmin - 1
        cap = n if lmax is None else min(s + lmax, n)
        j = bisect.bisect_left(Cl, lo)
        e = Cl[j] + 1 if j < nc and Cl[j] < cap else cap
        out.append(e)
        s = e
    return np.asarray(out, np.int64)


def leaf_cuts(n: int, cands, sch: Scheme):
    if sch.fixed:
        return np.append(np.arange(sch.fixed, n, sch.fixed, dtype=np.int64), np.int64(n))
    return greedy_ends(n, cands, sch.lmin, sch.lmax)


def group_ends(hs: List[bytes], sch: Scheme):
    n = len(hs)
    if sch.g_fixed:
        return np.append(np.arange(sch.g_fixed, n, sch.g_fixed, dtype=np.int64), np.int64(n))
    be = np.frombuffer(b"".join(h[:8] for h in hs), dtype=">u8").astype(U64)
    with np.errstate(over="ignore"):
        flags = mix64_np(be ^ U64(sch.g_sigma)) < U64(sch.g_tau)
    return greedy_ends(n, np.flatnonzero(flags), sch.g_min, sch.g_max)


def build_levels(lh: List[bytes], lens, sch: Scheme) -> List[Level]:
    levels = []
    hs, lens = lh, np.asarray(lens, np.int64)
    lvl = 0
    while len(hs) > 1:
        lvl += 1
        ends = group_ends(hs, sch)
        ent = [ln.to_bytes(8, "big") + h for ln, h in zip(lens.tolist(), hs)]
        nh = []
        sz = np.empty(len(ends), np.int64)
        ms = np.empty(len(ends), np.int64)
        s = 0
        for i, e in enumerate(ends.tolist()):
            node = node_header(lvl, e - s) + b"".join(ent[s:e])
            nh.append(K(node))
            sz[i] = len(node)
            ms[i] = e - s
            s = e
        cl = np.concatenate(([0], np.cumsum(lens)))
        spans = cl[ends] - cl[np.concatenate(([0], ends[:-1]))]
        levels.append(Level(nh, sz, ms, ends))
        hs, lens = nh, spans
    return levels


def build_tree(codes: bytes, sch: Scheme, cands) -> Tree:
    n = len(codes)
    cuts = leaf_cuts(n, cands, sch)
    lh = []
    lsz = np.empty(len(cuts), np.int64)
    s = 0
    for i, e in enumerate(cuts.tolist()):
        h, b = leaf_obj(codes[s:e])
        lh.append(h)
        lsz[i] = b
        s = e
    return Tree(n, cuts, lh, lsz, build_levels(lh, np.diff(np.concatenate(([0], cuts))), sch))


def scheme_cands(pool, sch: Scheme, tau: Optional[int]):
    if sch.fixed:
        return None
    pos, val = pool[sch.fn]
    return pos[val < U64(tau)]


def build_all(codes: bytes, params: Dict[str, int], pl=None, keys=None) -> Dict[str, Tree]:
    pl = pl if pl is not None else pools(codes)
    return {s.key: build_tree(codes, s, scheme_cands(pl, s, tau_of(s, params)))
            for s in SCHEMES if keys is None or s.key in keys}


def objects(t: Tree) -> Dict[bytes, int]:
    o = dict(zip(t.lh, t.lsz.tolist()))
    for lv in t.levels:
        o.update(zip(lv.h, lv.sz.tolist()))
    return o


# ----------------------------------------------------------------------------- calibration
def calibrate(pool, n: int, target: int, lmax: Optional[int]):
    """Threshold whose leaf count is closest to `target` (the AMST's leaf count) for a rule without a
    minimum: every candidate q < n - 1 cuts, plus forced splits every lmax symbols of a gap."""
    pos, val = pool
    sel = pos < n - 1
    pos, val = pos[sel], val[sel]
    order = np.argsort(val, kind="stable")
    vs, ps = val[order], pos[order]

    def count(t):                           # leaves when the t smallest values are candidates
        if lmax is None:
            return t + 1
        P = np.sort(ps[:t])
        B = np.concatenate(([0], P + 1, [n]))
        return int(np.sum((np.diff(B) + lmax - 1) // lmax))
    lo, hi = 0, len(vs)
    while lo < hi:
        mid = (lo + hi) // 2
        if count(mid) >= target:
            hi = mid
        else:
            lo = mid + 1
    t = lo
    if t > 0 and abs(count(t - 1) - target) <= abs(count(t) - target):
        t -= 1
    if t >= len(vs):
        raise RuntimeError("calibration pool too small")
    return int(vs[t])                        # candidates are the values < vs[t]


# ----------------------------------------------------------------------------- statistics
def pct(x, q):
    return float(np.percentile(np.asarray(x, dtype=np.float64), q)) if len(x) else 0.0


def tree_stats(t: Tree) -> dict:
    lens = np.diff(np.concatenate(([0], t.cuts)))
    ul = dict(zip(t.lh, t.lsz.tolist()))
    un: Dict[bytes, int] = {}
    nodes = 0
    for lv in t.levels:
        un.update(zip(lv.h, lv.sz.tolist()))
        nodes += len(lv.h)
    inner = [lv for lv in t.levels[:-1]] or t.levels
    fan_inner = np.concatenate([lv.m for lv in inner]) if inner else np.zeros(0)
    fan_all = np.concatenate([lv.m for lv in t.levels]) if t.levels else np.zeros(0)
    ulb, unb = sum(ul.values()), sum(un.values())
    cum = np.concatenate(([0], np.cumsum(lens)))
    if t.levels:
        e1 = t.levels[0].ends
        sp1 = cum[e1] - cum[np.concatenate(([0], e1[:-1]))]
        node1 = round(float(np.sum(sp1 * t.levels[0].sz)) / t.n, 1)
    else:
        node1 = 0.0
    return {
        "length": t.n, "leaves": len(t.lh), "unique leaves": len(ul), "nodes": nodes, "unique nodes": len(un),
        "unique leaf bytes": ulb, "unique node bytes": unb, "total bytes": ulb + unb,
        "bits/base": round(8 * (ulb + unb) / t.n, 4),
        "mean leaf": round(t.n / len(t.lh), 1), "median leaf": float(np.median(lens)), "max leaf": int(lens.max()),
        "min leaf": int(lens.min()), "max leaf bytes": int(t.lsz.max()),
        "leaves longer than 16384": int((lens > LMAX).sum()), "leaves shorter than 16": int((lens < 16).sum()),
        "leaves longer than 65535 (widened N2R fields)": int((lens > 65535).sum()),
        "nodes with more than 64 children": int(sum(int((lv.m > 64).sum()) for lv in t.levels)),
        "nodes with more than 255 children (escape header)": int(sum(int((lv.m > 255).sum()) for lv in t.levels)),
        "depth": len(t.levels),
        "max node bytes": int(max(lv.sz.max() for lv in t.levels)) if t.levels else 0,
        "max node children": int(fan_all.max()) if len(fan_all) else 0,
        "mean fan-out (non-top nodes)": round(float(fan_inner.mean()), 2) if len(fan_inner) else 0.0,
        "mean fan-out (all nodes)": round(float(fan_all.mean()), 2) if len(fan_all) else 0.0,
        "leaf bytes at a random position (length-weighted mean)": round(float(np.sum(lens * t.lsz)) / t.n, 1),
        "level-1 node bytes at a random position (length-weighted mean)": node1,
        "top": "0x" + t.top.hex(),
    }


def summ(x) -> dict:
    x = np.asarray(x, dtype=np.float64)
    mx = float(x.max())
    return {"mean": round(float(x.mean()), 2), "p50": round(pct(x, 50), 2), "p99": round(pct(x, 99), 2),
            "max": int(mx) if mx == int(mx) else round(mx, 2)}


def n_runs(codes: bytes, min_len=1):
    a = np.frombuffer(codes, np.uint8) == NCODE
    d = np.diff(np.concatenate(([0], a.view(np.int8), [0])))
    st, en = np.flatnonzero(d == 1), np.flatnonzero(d == -1)
    keep = (en - st) >= min_len
    return st[keep].astype(np.int64), en[keep].astype(np.int64)


# ----------------------------------------------------------------------------- per-dataset build
def dataset(name: str, codes: bytes):
    """Pools, the reference AMST (gl1seq.build), calibration, all trees and M1 statistics."""
    pl = pools(codes)
    log(name, "window-hash pools done")
    ref = gl1seq.build(codes, A.DNA)
    target = len(ref.leaves)
    params = {}
    for s in SCHEMES:
        if s.tune:
            params[s.key] = calibrate(pl[s.fn], len(codes), target, s.lmax)
    trees = build_all(codes, params, pl)
    if trees["S1"].top != ref.top or list(trees["S1"].cuts) != list(ref.cuts):
        raise AssertionError("generic S1 differs from gl1seq.build")
    log(name, "trees built; generic S1 equals gl1seq.build:", "0x" + ref.id.hex()[:16])
    st = {k: tree_stats(t) for k, t in trees.items()}
    cal = {k: {"tau": v, "effective 1/theta": round(TWO64 / v, 1)} for k, v in params.items()}
    all_n = {}
    for s in SCHEMES:
        if s.fixed:
            continue
        v = FUNCS[s.fn].all_n_value()
        all_n[s.key] = "always" if v < tau_of(s, params) else "never"
    info = {"length": len(codes), "AMST leaves (target)": target, "AMST id": "0x" + ref.id.hex(),
            "calibrated thresholds": cal, "all-N window is a cut candidate": all_n}
    return pl, params, trees, st, info


# ----------------------------------------------------------------------------- M2
def m2(trees: Dict[str, Tree], codes: bytes, params):
    rs, re_ = n_runs(codes)
    out = {}
    for k, t in trees.items():
        st, en = t.starts, t.cuts
        j = np.searchsorted(rs, st, side="right") - 1
        inside = (j >= 0) & (en <= re_[np.maximum(j, 0)])
        jj = np.searchsorted(re_, st, side="right")
        overl = (jj < len(rs)) & (rs[np.minimum(jj, len(rs) - 1)] < en)
        lens = en - st
        idx = np.flatnonzero(inside)
        big = int(idx[np.argmax(lens[idx])]) if len(idx) else None
        ov = np.flatnonzero(overl)
        bigo = int(ov[np.argmax(lens[ov])]) if len(ov) else None
        ob = objects(t)
        node_max = max(((int(lv.sz.max()), int(lv.m[np.argmax(lv.sz)])) for lv in t.levels), default=(0, 0))
        out[k] = {"all-N leaves": int(inside.sum()), "unique all-N leaves": len({t.lh[i] for i in idx}),
                  "leaves overlapping N": int(overl.sum()),
                  "unique leaves overlapping N": len({t.lh[i] for i in ov}),
                  "bytes of unique leaves overlapping N": int(sum(dict((t.lh[i], int(t.lsz[i])) for i in ov).values())),
                  "largest all-N leaf (symbols)": int(lens[big]) if big is not None else 0,
                  "largest all-N leaf (bytes)": int(t.lsz[big]) if big is not None else 0,
                  "largest leaf overlapping N (symbols)": int(lens[bigo]) if bigo is not None else 0,
                  "largest leaf overlapping N (bytes)": int(t.lsz[bigo]) if bigo is not None else 0,
                  "largest leaf (symbols)": int(lens.max()), "largest leaf (bytes)": int(t.lsz.max()),
                  "largest node (bytes)": node_max[0], "largest node (children)": node_max[1],
                  "largest object (bytes)": int(max(ob.values()))}
    return {"N bases": int((re_ - rs).sum()), "N runs": len(rs), "longest N run": int((re_ - rs).max()),
            "schemes": out}


# ----------------------------------------------------------------------------- M3
def leaf_only(sch: Scheme, seg: bytes, last: bool, tau) -> bool:
    """Validity of a leaf from its own bytes and a last/non-last bit. Windows that would need
    symbols before the leaf cannot be evaluated and are treated as not passing."""
    L = len(seg)
    if L == 0:
        return last
    if sch.fixed:
        return L == sch.fixed or (last and L <= sch.fixed)
    if sch.lmax is not None and L > sch.lmax:
        return False
    vis = seg_cands(seg, FUNCS[sch.fn], tau)
    if np.any((vis >= sch.lmin - 1) & (vis <= L - 2)):
        return False
    if last:
        return True
    return (L >= sch.lmin and len(vis) > 0 and int(vis[-1]) == L - 1) or (sch.lmax is not None and L == sch.lmax)


def node_only(sch: Scheme, child_hashes: List[bytes], last: bool) -> bool:
    m = len(child_hashes)
    if m == 0:
        return False
    if sch.g_fixed:
        return m == sch.g_fixed or (last and m <= sch.g_fixed)
    if sch.g_max is not None and m > sch.g_max:
        return False
    be = np.frombuffer(b"".join(h[:8] for h in child_hashes), dtype=">u8").astype(U64)
    with np.errstate(over="ignore"):
        fl = mix64_np(be ^ U64(sch.g_sigma)) < U64(sch.g_tau)
    if fl[sch.g_min - 1:m - 1].any():
        return False
    if last:
        return True
    return (m >= sch.g_min and bool(fl[m - 1])) or (sch.g_max is not None and m == sch.g_max)


def local_cuts(seq: bytes, sch: Scheme, tau):
    """The scheme's canonical cuts of a short stand-alone sequence."""
    c = None if sch.fixed else seg_cands(seq, FUNCS[sch.fn], tau)
    return leaf_cuts(len(seq), c, sch)


def m3(trees: Dict[str, Tree], codes: bytes, params, samples=2000, seed_=93):
    n = len(codes)
    out = {}
    for sch in SCHEMES:
        t = trees[sch.key]
        tau = tau_of(sch, params)
        rng = np.random.default_rng(seed_)
        st, en = t.starts, t.cuts
        nl = len(en)
        idx = np.sort(rng.choice(np.arange(1, nl - 1), size=min(samples, nl - 2), replace=False))
        fr = fa = alts = disagree = 0
        for i in idx.tolist():
            a, b = int(st[i]), int(en[i])
            ok = leaf_only(sch, codes[a:b], False, tau)
            fr += not ok
            if sch.key == "S1":
                disagree += ok != SG.leaf_is_valid(codes[a:b], "nuc", False)
            ends = [b - 1, b + 1, int(en[i + 1]), a + (b - a) // 2]
            for e2 in ends:
                if a < e2 <= n and e2 != b:
                    alts += 1
                    acc = leaf_only(sch, codes[a:e2], e2 == n, tau)
                    fa += acc
                    if sch.key == "S1":
                        disagree += acc != SG.leaf_is_valid(codes[a:e2], "nuc", e2 == n)
        # the same leaf bytes after another canonical leaf Q (placed first, Q stays a leaf): does the
        # scheme still cut exactly these bytes out? The leaf-only predicate cannot tell the cases apart.
        qs = rng.choice(np.arange(0, nl - 1), size=len(idx))
        conclusive = earlier = later = fa_swap = 0
        example = first_any = None
        example_clean = False
        for i, q in zip(idx.tolist(), qs.tolist()):
            if q == i - 1:
                continue
            a, b = int(st[i]), int(en[i])
            qa, qb = int(st[q]), int(en[q])
            if (b - a) + (qb - qa) > 4_000_000:          # skip pairs with a multi-megabase leaf
                continue
            X, Q = codes[a:b], codes[qa:qb]
            B = Q + X + codes[b:b + 1]
            cb = local_cuts(B, sch, tau)
            if int(cb[0]) != len(Q):
                continue                                  # Q is not a leaf when placed first
            conclusive += 1
            e1 = int(cb[1])
            if e1 == len(Q) + len(X):
                continue
            accepted = leaf_only(sch, X, False, tau)
            fa_swap += accepted
            if e1 < len(Q) + len(X):
                earlier += 1
            else:
                later += 1
            if first_any is None:
                first_any = (a, b, qa, qb, B, cb)
            if accepted and e1 < len(Q) + len(X):
                w = FUNCS[sch.fn].w
                clean = NCODE not in B[max(0, len(Q) - w):len(Q) + w]
                if example is None or (clean and not example_clean):
                    example, example_clean = describe_flip(sch, tau, codes, a, b, qa, qb, B, cb), clean
        node = m3_nodes(sch, t, rng)
        lens_all = en - st
        out[sch.key] = {
            "context symbols before a leaf (rule)": sch.leaf_context,
            "chr21 leaves shorter than the window (end window reaches into the predecessor)":
                0 if sch.fixed else int((lens_all < FUNCS[sch.fn].w).sum()) if sch.leaf_context else 0,
            "chr21 leaves": int(nl),
            "context items outside a node (rule)": 0,
            "sampled canonical leaves": len(idx), "false rejects (canonical leaf refused without context)": fr,
            "near-miss segments tested": alts, "false accepts among near misses": fa,
            "swap trials (same leaf bytes after another canonical leaf that stays a leaf)": conclusive,
            "swap trials where the leaf is no longer canonical": earlier + later,
            "no longer canonical: cut earlier (a window across the leaf start passes)": earlier,
            "no longer canonical: cut later (its end window reaches into the predecessor and fails)": later,
            "swap false accepts (not canonical, leaf-only predicate accepts)": fa_swap,
            "nodes": node}
        if sch.key == "S1":
            out[sch.key]["disagreements with segment.leaf_is_valid"] = disagree
        if sch.leaf_context and example is None:
            example = targeted_example(sch, tau, codes, t, rng)
        if example is None and first_any is not None:
            example = describe_flip(sch, tau, codes, *first_any)
        if example is not None:
            out[sch.key]["example"] = example
        if not sch.leaf_context and earlier + later:
            log("WARNING: a context-free scheme changed a leaf's status", sch.key)
        log("M3", sch.key, "FR", fr, "FA", fa, "/", alts, "flips", earlier, later, "/", conclusive)
    return out


def describe_flip(sch, tau, codes, a, b, qa, qb, B, cb):
    w = FUNCS[sch.fn].w
    L, lq = b - a, qb - qa
    e1 = int(cb[1])
    d = {"leaf": {"chr21 start": a, "length": L, "leaf hash": "0x" + leaf_obj(codes[a:b])[0].hex(),
                  "first letters": A.render(codes[a:a + min(L, w + 8)], A.DNA)},
         "context A (chr21)": {"predecessor tail": A.render(codes[a - (w - 1):a], A.DNA), "leaf is canonical": True},
         "context B": {"predecessor": {"chr21 start": qa, "length": lq},
                       "predecessor tail": A.render(B[lq - (w - 1):lq], A.DNA),
                       "predecessor is a leaf": True, "leaf is canonical": False,
                       "leaf starting at the same place ends after (symbols)": e1 - lq},
         "leaf-only predicate on the leaf bytes": leaf_only(sch, codes[a:b], False, tau)}
    if e1 < lq + L:                       # a window straddling the boundary passes in context B
        d["context B"]["deciding window (ends at leaf offset)"] = e1 - 1 - lq
        d["context B"]["deciding window"] = A.render(B[e1 - w:e1], A.DNA)
        d["context B"]["window letters from the predecessor"] = max(0, lq - (e1 - w))
    return d


def targeted_example(sch, tau, codes, t, rng, tries=20_000):
    """Fallback when the random swaps found no leaf that the leaf-only predicate accepts but a new
    predecessor makes non-canonical: keep drawing (leaf, predecessor) pairs until one appears."""
    st, en = t.starts, t.cuts
    nl = len(en)
    w = FUNCS[sch.fn].w
    for _ in range(tries):
        i = int(rng.integers(1, nl - 1))
        q = int(rng.integers(0, nl - 1))
        a, b, qa, qb = int(st[i]), int(en[i]), int(st[q]), int(en[q])
        if q == i - 1 or b - a < w or (b - a) + (qb - qa) > 200_000:
            continue
        B = codes[qa:qb] + codes[a:b] + codes[b:b + 1]
        cb = local_cuts(B, sch, tau)
        if int(cb[0]) == qb - qa and int(cb[1]) < (qb - qa) + (b - a) and leaf_only(sch, codes[a:b], False, tau):
            return describe_flip(sch, tau, codes, a, b, qa, qb, B, cb)
    return None


def m3_nodes(sch: Scheme, t: Tree, rng, samples=2000):
    cand = [(li, j) for li, lv in enumerate(t.levels[:-1]) for j in range(len(lv.h))]
    if not cand:
        return {"sampled nodes": 0}
    pick = rng.choice(len(cand), size=min(samples, len(cand)), replace=False)
    fr = fa = alts = 0
    for c in pick.tolist():
        li, j = cand[c]
        lv = t.levels[li]
        below = t.lh if li == 0 else t.levels[li - 1].h
        s = int(lv.ends[j - 1]) if j else 0
        e = int(lv.ends[j])
        nb = len(below)
        fr += not node_only(sch, below[s:e], e == nb)
        for e2 in (e - 1, e + 1):
            if s < e2 <= nb:
                alts += 1
                fa += node_only(sch, below[s:e2], e2 == nb)
    return {"sampled nodes": len(pick), "false rejects": fr, "near-miss groups tested": alts, "false accepts": fa}


# ----------------------------------------------------------------------------- M5 / M7
def parents(t: Tree):
    """Ancestor index of every leaf at each internal level."""
    anc = np.arange(len(t.lh))
    out = []
    for lv in t.levels:
        anc = np.searchsorted(lv.ends, anc, side="right")
        out.append(anc)
    return out


def proof_bytes(t: Tree, s: int, e: int) -> int:
    i0 = bisect.bisect_right(t.cuts, s)
    i1 = bisect.bisect_right(t.cuts, e - 1)
    seen = {}
    for i in range(i0, i1 + 1):
        seen[t.lh[i]] = int(t.lsz[i])
    lo, hi = i0, i1
    for lv in t.levels:
        lo = bisect.bisect_right(lv.ends, lo)
        hi = bisect.bisect_right(lv.ends, hi)
        for j in range(lo, hi + 1):
            seen[lv.h[j]] = int(lv.sz[j])
    return sum(seen.values())


def m5(trees: Dict[str, Tree], codes: bytes, ref_tree, k=200, seed_=55):
    n = len(codes)
    rng = np.random.default_rng(seed_)
    rs, re_ = n_runs(codes)
    out = {"ranges per length": k}
    check = 0
    for L in (1, 1000, 100_000):
        starts = rng.integers(0, n - L + 1, size=k).tolist()
        touchN = sum(1 for s in starts if np.any((rs < s + L) & (re_ > s)))
        row = {"ranges touching N": touchN}
        for key, t in trees.items():
            sizes = [proof_bytes(t, s, s + L) for s in starts]
            row[key] = {"mean": round(statistics.mean(sizes), 1), "p50": float(np.median(sizes)), "max": max(sizes)}
            if key == "S1":
                for s, sz in list(zip(starts, sizes))[:20]:
                    pr = PF.prove(ref_tree, s, s + L)
                    assert PF.proof_size(pr) == sz, "proof size differs from gl1seq.proof"
                    check += 1
        out[f"{L} bp"] = row
    out["S1 sizes checked against gl1seq.proof.prove"] = check
    return out


def m7(trees: Dict[str, Tree]):
    out = {}
    for key, t in trees.items():
        sch = BY_KEY[key]
        ctx = sch.leaf_context
        lsz = t.lsz
        nl = len(lsz)
        if not ctx:
            cost = lsz.astype(np.float64)
            out[key] = {"reads": "the leaf", "mean bytes": round(float(cost.mean()), 1),
                        "max bytes": int(cost.max())}
            continue
        st = t.starts
        path = np.zeros(nl, np.int64)
        for lv, anc in zip(t.levels, parents(t)):
            path += lv.sz[anc]
        cl = np.concatenate(([0], np.cumsum(lsz)))
        i = np.arange(nl)
        j = np.maximum(np.searchsorted(st, st[i] - ctx, side="right") - 1, 0)     # first leaf needed
        j[0] = 0                                                                   # leaf 0 needs no context
        cost = lsz[i] + (cl[i] - cl[j]) + np.where(i > 0, path[np.maximum(i - 1, 0)], 0)
        npred = i - j
        out[key] = {"reads": f"the leaf + the leaves covering the {ctx} symbols before it + one root-to-leaf path",
                    "mean bytes": round(float(cost.mean()), 1), "max bytes": int(cost.max()),
                    "mean predecessor leaves needed": round(float(npred.mean()), 4),
                    "max predecessor leaves needed": int(npred.max()), "estimate": True}
    return out


# ----------------------------------------------------------------------------- M4
class WinState:
    """A window's tree under one scheme, with the lookups an edit needs."""

    def __init__(self, codes: bytes, sch: Scheme, tau, cands):
        self.sch, self.tau = sch, tau
        self.t = build_tree(codes, sch, cands)
        self.cands = cands
        self.starts = self.t.starts
        self.ends = self.t.cuts
        self.lh = np.empty(len(self.t.lh), dtype=object)
        self.lh[:] = self.t.lh
        self.leafset = set(self.t.lh)
        self.nodeset = {h for lv in self.t.levels for h in lv.h}


def edit_tree(win: bytes, ws: WinState, p: int, d: int, ins: bytes):
    """The scheme's canonical tree of win[:p] + ins + win[p+d:], computed exactly: window hashes
    are recomputed where a window overlaps the edit, every cut is recomputed with the scheme's rule,
    a leaf is hashed unless it is an unchanged old leaf (same bounds before the edit, or same bounds
    shifted after it), and every internal level is rebuilt."""
    sch = ws.sch
    m = len(ins)
    D = m - d
    N2 = len(win) + D

    def get(s, e):
        parts = []
        if s < p:
            parts.append(win[s:min(e, p)])
        a0, a1 = max(s, p), min(e, p + m)
        if a0 < a1:
            parts.append(ins[a0 - p:a1 - p])
        b0 = max(s, p + m)
        if b0 < e:
            parts.append(win[b0 - D:e - D])
        return b"".join(parts)

    if sch.fixed:
        C2 = None
    else:
        f = FUNCS[sch.fn]
        w = f.w
        C = ws.cands
        i0 = int(np.searchsorted(C, p))
        i1 = int(np.searchsorted(C, p + d + w - 1))
        lo, hi = max(p, w - 1), min(p + m + w - 1, N2)
        mid = seg_cands(get(lo - w + 1, hi), f, ws.tau) + (lo - w + 1) if lo < hi else np.zeros(0, np.int64)
        C2 = np.concatenate((C[:i0], mid, C[i1:] + D))
    cuts = leaf_cuts(N2, C2, sch)
    starts = np.concatenate(([0], cuts[:-1]))
    hs = np.empty(len(cuts), dtype=object)
    for sel, shift in ((np.flatnonzero(cuts <= p), 0), (np.flatnonzero(starts >= p + m), D)):
        if len(sel):
            s0 = starts[sel] - shift
            j = np.minimum(np.searchsorted(ws.starts, s0), len(ws.starts) - 1)
            ok = (ws.starts[j] == s0) & (ws.ends[j] == cuts[sel] - shift)
            hs[sel[ok]] = ws.lh[j[ok]]
    new_leaf = {}
    lsz = {}
    for i in np.flatnonzero(hs == None).tolist():     # noqa: E711 (object array)
        h, b = leaf_obj(get(int(starts[i]), int(cuts[i])))
        hs[i] = h
        lsz[h] = b
        if h not in ws.leafset:
            new_leaf[h] = b
    hl = hs.tolist()
    levels = build_levels(hl, cuts - starts, sch)
    new_node = {}
    for lv in levels:
        for h, b in zip(lv.h, lv.sz.tolist()):
            if h not in ws.nodeset:
                new_node[h] = b
    return new_leaf, new_node, Tree(N2, cuts, hl, None, levels), get


def full_check(codes2: bytes, pl2, ws: WinState, new_leaf, new_node, t2):
    """Rebuild the edited window from scratch and compare object sets with edit_tree's result."""
    sch = ws.sch
    full = build_tree(codes2, sch, scheme_cands(pl2, sch, ws.tau))
    o_full = objects(full)
    nl_full = {h: b for h, b in o_full.items() if h in set(full.lh) and h not in ws.leafset}
    nn_full = {h: b for lv in full.levels for h, b in zip(lv.h, lv.sz.tolist()) if h not in ws.nodeset}
    return full.top == t2.top and nl_full == new_leaf and nn_full == new_node


def make_edits(rng, win: bytes, lo: int, hi: int, kind: str, k: int):
    nm = np.frombuffer(win, np.uint8) == NCODE
    acgt = np.array([1, 2, 4, 8], np.uint8)
    out = []
    tries = 0
    while len(out) < k:
        tries += 1
        if tries > 1000 * k + 10_000:
            raise RuntimeError(f"cannot place {kind} edits in [{lo}, {hi})")
        p = int(rng.integers(lo, hi))
        if kind == "snv":
            if nm[p]:
                continue
            alts = [x for x in (1, 2, 4, 8) if x != win[p]]
            out.append((p, 1, bytes([alts[int(rng.integers(len(alts)))]])))
        elif kind == "indel":
            L = int(rng.integers(1, 21))
            if nm[p:p + L].any():
                continue
            if rng.random() < 0.5:
                out.append((p, L, b""))
            else:
                out.append((p, 0, rng.choice(acgt, L).tobytes()))
        elif kind == "ins1k":
            if nm[p]:
                continue
            out.append((p, 0, rng.choice(acgt, 1000).tobytes()))
        elif kind == "nrun":                     # inside a run of N: delete N, or insert bases
            L = int(rng.integers(1, 21))
            if not nm[p:p + L].all():
                continue
            out.append((p, L, b"") if len(out) % 2 == 0 else (p, 0, rng.choice(acgt, L).tobytes()))
    return out


def m4_window(name, win: bytes, params, classes, checks=1, core=None):
    log("M4", name, "start", len(win))
    pl = pools(win)
    states = {s.key: WinState(win, s, tau_of(s, params), scheme_cands(pl, s, tau_of(s, params))) for s in SCHEMES}
    res = {"length": len(win), "N bases": int(win.count(bytes([NCODE]))),
           "leaves in the window": {k: len(st.t.lh) for k, st in states.items()}}
    if core is not None:                     # leaves lying inside the region where the edits fall
        lo, hi = core
        cs = {}
        for k, st in states.items():
            sel = (st.starts >= lo) & (st.ends <= hi)
            L = st.ends[sel] - st.starts[sel]
            cs[k] = {"leaves": int(sel.sum()), "mean leaf": round(float(L.mean()), 1),
                     "bases in leaves of exactly 16384 (%)": round(100 * float(L[L == LMAX].sum()) / float(L.sum()), 1),
                     "leaves longer than 16384": int((L > LMAX).sum())}
        res["leaves inside the edited region"] = cs
    checked = passed = 0
    for cname, edits in classes:
        rows = {k: ([], [], []) for k in states}
        for ei, (p, d, ins) in enumerate(edits):
            if ei < checks:
                codes2 = win[:p] + ins + win[p + d:]
                pl2 = pools(codes2)
            for k, ws in states.items():
                nl, nn, t2, _ = edit_tree(win, ws, p, d, ins)
                r = rows[k]
                r[0].append(len(nl))
                r[1].append(len(nn))
                r[2].append(sum(nl.values()) + sum(nn.values()))
                if ei < checks:
                    checked += 1
                    passed += full_check(codes2, pl2, ws, nl, nn, t2)
        res[cname] = {"edits": len(edits), "schemes": {
            k: {"new leaves": summ(r[0]), "new nodes": summ(r[1]), "new bytes": summ(r[2])} for k, r in rows.items()}}
        log("M4", name, cname, "S1 mean bytes", res[cname]["schemes"]["S1"]["new bytes"]["mean"])
    res["edits checked against a full rebuild"] = {"checked": checked, "identical": passed}
    if passed != checked:
        raise AssertionError(f"edit_tree differs from a full rebuild in {checked - passed} cases")
    return res


# ----------------------------------------------------------------------------- M6
def m6(codes: bytes, params, haplotypes=8, seed_=2109):
    import b2_cohort as B2                         # gnomAD sampler of B2, used read-only
    R0, R1 = 20_000_000, 28_000_000
    region = codes[R0:R1]
    pos, ref, alt, af, bad = B2.load_gnomad(GNOMAD21, codes)
    rl = np.array([len(r) for r in ref])
    sel = np.flatnonzero((pos >= R0 + 1000) & (pos + rl <= R1 - 1000))
    pos_s, af_s = pos[sel], af[sel]
    ref_s, alt_s = [ref[i] for i in sel], [alt[i] for i in sel]
    del pos, ref, alt, af
    log("M6 gnomAD sites in region:", len(sel))
    rt = build_all(region, params)
    ro = {k: objects(t) for k, t in rt.items()}
    rleaf = {k: set(t.lh) for k, t in rt.items()}
    seen = {k: set(o) for k, o in ro.items()}
    rng = np.random.default_rng(seed_)
    rows = []
    for hidx in range(haplotypes):
        eds = B2.haplotype_edits(rng, pos_s, ref_s, alt_s, af_s, codes)
        eds = [DL.Edit(e.pos - R0, e.dellen, e.ins) for e in eds if e.pos >= R0 and e.pos + e.dellen <= R1]
        hc = DL.apply(region, eds)
        ht = build_all(hc, params)
        row = {"variants": len(eds), "snv": sum(1 for e in eds if e.dellen == 1 and len(e.ins) == 1),
               "indels": sum(1 for e in eds if e.dellen != len(e.ins)), "length": len(hc), "schemes": {}}
        for k, t in ht.items():
            lens = np.diff(np.concatenate(([0], t.cuts)))
            shared = int(sum(L for h, L in zip(t.lh, lens.tolist()) if h in rleaf[k]))
            o = objects(t)
            newb = sum(b for h, b in o.items() if h not in ro[k])
            grow = sum(b for h, b in o.items() if h not in seen[k])
            seen[k].update(o)
            row["schemes"][k] = {"shared bases": [shared, len(hc)], "shared %": round(100 * shared / len(hc), 2),
                                 "new bytes vs reference": newb, "new bytes vs reference and earlier haplotypes": grow}
        rows.append(row)
        log("M6 haplotype", hidx, row["variants"], {k: v["shared %"] for k, v in row["schemes"].items()})
    mean = {k: {"shared %": round(statistics.mean(r["schemes"][k]["shared %"] for r in rows), 2),
                "new bytes vs reference": round(statistics.mean(r["schemes"][k]["new bytes vs reference"] for r in rows)),
                "new bytes vs reference and earlier haplotypes":
                    round(statistics.mean(r["schemes"][k]["new bytes vs reference and earlier haplotypes"] for r in rows)),
                "reference tree bytes": sum(ro[k].values())}
            for k in rt}
    return {"region": [R0, R1], "gnomAD sites in region": int(len(sel)), "haplotypes": rows,
            "mean variants": round(statistics.mean(r["variants"] for r in rows), 1),
            "mean variants per kb": round(statistics.mean(r["variants"] for r in rows) / ((R1 - R0) / 1000), 2),
            "mean indels": round(statistics.mean(r["indels"] for r in rows), 1), "mean": mean}


# ----------------------------------------------------------------------------- main
def main():
    res = {"schemes": {s.key: {"label": s.label, "window": FUNCS[s.fn].w if s.fn else None,
                               "lmin": s.lmin if not s.fixed else None, "lmax": s.lmax, "fixed leaf": s.fixed,
                               "leaf threshold": "calibrated" if s.tune else (round(TWO64 / s.tau, 1) if s.tau else None),
                               "group flag 1/p": None if s.g_fixed else round(TWO64 / s.g_tau, 2),
                               "G_MIN": None if s.g_fixed else s.g_min, "G_MAX": s.g_max, "fixed fan-out": s.g_fixed}
                       for s in SCHEMES},
           "seconds": {}, "cpu count": os.cpu_count(), "processes": 1}
    t0 = time.perf_counter()

    # chr21: M1, M2, M3, M5, M7
    _, _, seq = read_one(CHR21)
    c21, _ = A.normalize(seq, A.DNA)
    del seq
    pl21, p21, trees21, st21, info21 = dataset("chr21", c21)
    del pl21
    res["M1"] = {"chr21": {"info": info21, "schemes": st21}}
    res["M2"] = m2(trees21, c21, p21)
    log("M2 done")
    res["M3"] = m3(trees21, c21, p21)
    ref21 = gl1seq.build(c21, A.DNA)
    res["M5"] = m5(trees21, c21, ref21)
    del ref21
    log("M5 done")
    res["M7"] = m7(trees21)
    del trees21
    res["seconds"]["chr21 build + M2 M3 M5 M7"] = round(time.perf_counter() - t0, 1)
    checkpoint(res)

    # random 20 Mb and chr22: M1
    t1 = time.perf_counter()
    rnd = np.random.default_rng(20).choice(np.array([1, 2, 4, 8], np.uint8), 20_000_000).tobytes()
    _, p_rnd, tr, st_rnd, info_rnd = dataset("random", rnd)
    del tr
    res["M1"]["random 20 Mb"] = {"info": info_rnd, "schemes": st_rnd}
    _, _, seq = read_one(CHR22)
    c22, _ = A.normalize(seq, A.DNA)
    del seq
    _, p22, tr, st22, info22 = dataset("chr22", c22)
    del tr, c22
    res["M1"]["chr22"] = {"info": info22, "schemes": st22}
    res["seconds"]["random + chr22 M1"] = round(time.perf_counter() - t1, 1)
    checkpoint(res)

    # M4: edit locality
    t2 = time.perf_counter()
    rng = np.random.default_rng(4)
    m4 = {}
    W = 4_000_000
    win = c21[30_000_000:30_000_000 + W]
    m4["chr21 30-34 Mb"] = m4_window("chr21 30-34 Mb", win, p21, [
        (k, make_edits(rng, win, 25, W - 1100, k, 300)) for k in ("snv", "indel", "ins1k")])
    s0 = 9_925_000                                       # 10.9-12.95 Mb satellite, centred in 4 Mb
    win = c21[s0:s0 + W]
    m4["chr21 centromeric satellite"] = m4_window("chr21 satellite", win, p21, [
        (k, make_edits(rng, win, 10_900_000 - s0, 12_950_000 - s0, k, 300)) for k in ("snv", "indel", "ins1k")],
        core=(10_900_000 - s0, 12_950_000 - s0))
    m4["chr21 centromeric satellite"]["window"] = [s0, s0 + W]
    m4["chr21 centromeric satellite"]["edits placed in"] = [10_900_000, 12_950_000]
    win = rnd[:W]
    m4["random 4 Mb"] = m4_window("random 4 Mb", win, p_rnd, [
        (k, make_edits(rng, win, 25, W - 1100, k, 300)) for k in ("snv", "indel", "ins1k")])
    rs, re_ = n_runs(c21, 1_000_000)
    n0, n1 = int(rs[0]), int(re_[0])                    # the 5-Mb leading run of N
    a0, a1 = n1 - 2_110_000, 5_166_000                  # 2.11 Mb of N and the flank up to the next gap
    win = c21[a0:a1]
    m4["chr21 N run"] = m4_window("chr21 N run", win, p21, [("indel in N run", make_edits(
        rng, win, max(n0, a0) - a0 + 1000, n1 - a0 - 1000, "nrun", 50))])
    m4["chr21 N run"]["window"] = [a0, a1]
    m4["chr21 N run"]["N run"] = [n0, n1]
    res["M4"] = m4
    res["seconds"]["M4"] = round(time.perf_counter() - t2, 1)
    checkpoint(res)

    # M6: sharing between haplotypes
    t3 = time.perf_counter()
    res["M6"] = m6(c21, p21)
    res["seconds"]["M6"] = round(time.perf_counter() - t3, 1)
    res["seconds"]["total"] = round(time.perf_counter() - T0, 1)
    import resource
    res["peak RSS MB"] = round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024, 1)
    res = derive(plain(res))
    save("b9_baselines", res)
    write_md(res)
    if os.path.exists(PARTIAL):
        os.remove(PARTIAL)


# ----------------------------------------------------------------------------- markdown
KEYS = [s.key for s in SCHEMES]
KE = "no longer canonical: cut earlier (a window across the leaf start passes)"
KL = "no longer canonical: cut later (its end window reaches into the predecessor and fails)"
DATASETS = ("chr21", "random 20 Mb", "chr22")
LENGTHS = ("1 bp", "1000 bp", "100000 bp")
WINDOWS = ("chr21 30-34 Mb", "chr21 centromeric satellite", "random 4 Mb")
CLASSES = (("snv", "SNV"), ("indel", "indel 1-20 bp"), ("ins1k", "1-kb insertion"))


def r2(x):
    return round(x, 2) + 0.0                  # + 0.0 turns -0.0 into 0.0


def derive(res):
    """Ratios and differences quoted in the findings, stored in the JSON with everything else."""
    m1 = res["M1"]
    s = {"M1 total bytes relative to S1 (%)": {
        ds: {k: r2(100 * (m1[ds]["schemes"][k]["total bytes"] / m1[ds]["schemes"]["S1"]["total bytes"] - 1))
             for k in KEYS} for ds in DATASETS},
        "M5 mean proof bytes relative to S1 (x)": {
        L: {k: round(res["M5"][L][k]["mean"] / res["M5"][L]["S1"]["mean"], 2) for k in KEYS} for L in LENGTHS},
        "M7 mean bytes relative to S1 (x)": {
        k: round(res["M7"][k]["mean bytes"] / res["M7"]["S1"]["mean bytes"], 2) for k in KEYS},
        "M4 mean new bytes relative to S1 (x)": {
        w: {c: {k: round(res["M4"][w][c]["schemes"][k]["new bytes"]["mean"] /
                         res["M4"][w][c]["schemes"]["S1"]["new bytes"]["mean"], 2) for k in KEYS}
            for c, _ in CLASSES} for w in WINDOWS},
        "M4 N run: mean new bytes relative to S1 (x)": {
        k: round(res["M4"]["chr21 N run"]["indel in N run"]["schemes"][k]["new bytes"]["mean"] /
                 res["M4"]["chr21 N run"]["indel in N run"]["schemes"]["S1"]["new bytes"]["mean"], 2) for k in KEYS},
        "M6 new bytes vs reference relative to S1 (x)": {
        k: round(res["M6"]["mean"][k]["new bytes vs reference"] / res["M6"]["mean"]["S1"]["new bytes vs reference"], 2)
        for k in KEYS},
        "M6 new bytes vs reference relative to S1 (%)": {
        k: r2(100 * (res["M6"]["mean"][k]["new bytes vs reference"] / res["M6"]["mean"]["S1"]["new bytes vs reference"] - 1))
        for k in KEYS}}
    res["summary"] = s
    return res


def fm(x):
    if x is None:
        return "-"
    if isinstance(x, bool):
        return "yes" if x else "no"
    if isinstance(x, (int, float)):
        return f"{x:,}"
    return str(x)


def table(header, rows):
    out = ["| " + " | ".join(header) + " |", "|" + "|".join("---" for _ in header) + "|"]
    out += ["| " + " | ".join(r) + " |" for r in rows]
    return "\n".join(out)


def write_md(res):
    sc, m1, m2, m3, m4, m5, m6, m7 = (res[k] for k in ("schemes", "M1", "M2", "M3", "M4", "M5", "M6", "M7"))
    S = res["summary"]
    L = []
    add = L.append
    add("# B9. Matched baselines: what the AMST itself contributes\n")
    add("Generated by `bench/b9_baselines.py` from `results/b9_baselines.json` (every number below is in the "
        f"JSON). Runtime {fm(res['seconds']['total'])} s in one process (the machine has {fm(res.get('cpu count'))} "
        "cores, shared with other jobs).\n")
    add("All schemes cut the same DNA code string (`gl1seq.normalize`, codes 0-15), store leaves with gl1-seq's "
        "canonical leaf encoding and hash (N2R/N4, `K(0x00|leaf)`) and internal nodes in gl1-seq's node format "
        "(`0x01|level|m|m x (len:u64|hash:32)`, `K(node)`), so they differ only in their chunking rules. "
        "Thresholds marked *calibrated* are set per dataset so that the scheme has exactly as many leaves as the "
        "AMST on that dataset (same mean leaf length); flags of schemes without G_MIN/G_MAX use 1/19, about the "
        "AMST's measured mean fan-out (M1). S3 uses the brief's literal POS-tree parameters (1/4096, 16,384, 1/16, 64).\n")
    rows = []
    for k in KEYS:
        d = sc[k]
        cal = [m1[ds]["info"]["calibrated thresholds"].get(k) for ds in DATASETS]
        if d["fixed leaf"]:
            leaf = f"fixed {fm(d['fixed leaf'])} symbols"
        else:
            th = ("calibrated, 1/theta = " + " / ".join(fm(c["effective 1/theta"]) for c in cal) +
                  " (chr21 / random / chr22)") if cal[0] else f"1/theta = {fm(d['leaf threshold'])}"
            leaf = (f"w = {d['window']}, {th}, Lmin {fm(d['lmin'])}, " +
                    (f"Lmax {fm(d['lmax'])}" if d["lmax"] else "no max"))
        grp = (f"fixed fan-out {d['fixed fan-out']}" if d["fixed fan-out"] else
               f"flag 1/{fm(d['group flag 1/p'])}, G_MIN {d['G_MIN']}, " + (f"G_MAX {d['G_MAX']}" if d["G_MAX"] else "no max"))
        rows.append([k, d["label"], leaf, grp])
    add(table(["key", "scheme", "leaves", "internal levels"], rows) + "\n")

    add("## M1. Storage\n")
    add("Unique leaf bytes + unique node bytes (what a store keeps; the soft-mask layer is not included). "
        "Bits/base = 8 x total / length. In the per-dataset tables, mean fan-out is over non-top nodes, and "
        "*leaf / node at a random position* is the length-weighted mean size in bytes of the leaf, and of its "
        "level-1 node, that holds a uniformly drawn position (what a point edit or a point proof touches).\n")
    rows = []
    for k in KEYS:
        r = [k]
        for ds in DATASETS:
            x = m1[ds]["schemes"][k]
            r += [fm(x["total bytes"]), fm(x["bits/base"]), fm(S["M1 total bytes relative to S1 (%)"][ds][k])]
        rows.append(r)
    add(table(["scheme"] + [f"{ds} {c}" for ds in DATASETS for c in ("total bytes", "bits/base", "vs S1 (%)")], rows) + "\n")
    for ds in DATASETS:
        rows = []
        for k in KEYS:
            x = m1[ds]["schemes"][k]
            rows.append([k, fm(x["leaves"]), fm(x["unique leaves"]), fm(x["mean leaf"]), fm(x["median leaf"]),
                         fm(x["max leaf"]), fm(x["leaves longer than 16384"]), fm(x["leaves shorter than 16"]),
                         fm(x["unique leaf bytes"]), fm(x["nodes"]), fm(x["unique node bytes"]), fm(x["depth"]),
                         fm(x["mean fan-out (non-top nodes)"]), f"{fm(x['max node bytes'])} ({fm(x['max node children'])})",
                         fm(x["leaf bytes at a random position (length-weighted mean)"]),
                         fm(x["level-1 node bytes at a random position (length-weighted mean)"])])
        add(f"**{ds}** ({fm(m1[ds]['info']['length'])} symbols; AMST leaves {fm(m1[ds]['info']['AMST leaves (target)'])})\n")
        add(table(["scheme", "leaves", "unique", "mean leaf", "median", "max leaf", "> 16,384", "< 16",
                   "unique leaf bytes", "nodes", "unique node bytes", "depth", "mean fan-out", "max node bytes (children)",
                   "leaf at a random position", "node at a random position"],
                  rows) + "\n")

    add("## M2. Worst case in runs of N (chr21)\n")
    add(f"chr21 has {fm(m2['N bases'])} N in {fm(m2['N runs'])} runs, the longest {fm(m2['longest N run'])}. "
        "An all-N leaf lies entirely inside a run; a leaf overlapping N holds at least one N. The window of all "
        "N has one hash value per window function, so it is a cut candidate everywhere or nowhere: the second "
        "column says which, for each scheme's sigma and threshold.\n")
    an = m1["chr21"]["info"]["all-N window is a cut candidate"]
    rows = []
    for k in KEYS:
        x = m2["schemes"][k]
        rows.append([k, an.get(k, "-"), f"{fm(x['all-N leaves'])} ({fm(x['unique all-N leaves'])})",
                     f"{fm(x['largest all-N leaf (symbols)'])} / {fm(x['largest all-N leaf (bytes)'])}",
                     f"{fm(x['leaves overlapping N'])} ({fm(x['unique leaves overlapping N'])})",
                     fm(x["bytes of unique leaves overlapping N"]),
                     f"{fm(x['largest leaf overlapping N (symbols)'])} / {fm(x['largest leaf overlapping N (bytes)'])}",
                     f"{fm(x['largest node (bytes)'])} ({fm(x['largest node (children)'])})",
                     fm(x["largest object (bytes)"])])
    add(table(["scheme", "all-N window passes", "all-N leaves (unique)", "largest all-N leaf: symbols / bytes",
               "leaves overlapping N (unique)", "bytes of those unique leaves", "largest leaf overlapping N: symbols / bytes",
               "largest node: bytes (children)", "largest object (bytes)"], rows) + "\n")

    add("## M3. Certification context (chr21)\n")
    add("*Rule*: symbols before a leaf that its own boundaries depend on (`max(0, w - Lmin)`; a fixed size needs "
        "none) and items outside a node (every node rule here reads only its own children's hashes or their "
        "count). *Empirical*, 2,000 random canonical leaves per scheme (not first, not last): the leaf-only "
        "predicate (the scheme's rule evaluated on the leaf's bytes and a last bit, windows that reach before the "
        "leaf counted as not passing) on the leaf itself (false rejects) and on four near misses starting at the "
        "same canonical start (one symbol shorter, one longer, merged with the next leaf, half; false accepts); "
        "then each leaf placed after another random canonical leaf of chr21 that stays a leaf when placed first "
        "(swap trials), counting the leaves the scheme no longer cuts out exactly. For S1 every verdict was also "
        "compared with `segment.leaf_is_valid`.\n")
    rows = []
    for k in KEYS:
        x = m3[k]
        nd = x["nodes"]
        rows.append([k, fm(x["context symbols before a leaf (rule)"]), fm(x["context items outside a node (rule)"]),
                     f"{fm(x['false rejects (canonical leaf refused without context)'])} / {fm(x['sampled canonical leaves'])}",
                     f"{fm(x['false accepts among near misses'])} / {fm(x['near-miss segments tested'])}",
                     f"{fm(x['swap trials where the leaf is no longer canonical'])} / "
                     f"{fm(x['swap trials (same leaf bytes after another canonical leaf that stays a leaf)'])} "
                     f"({fm(x[KE])}, {fm(x[KL])})",
                     fm(x["swap false accepts (not canonical, leaf-only predicate accepts)"]),
                     f"{fm(nd.get('false rejects'))} / {fm(nd.get('false accepts'))} ({fm(nd.get('sampled nodes'))}, "
                     f"{fm(nd.get('near-miss groups tested'))})"])
    add(table(["scheme", "symbols before a leaf (rule)", "items outside a node (rule)", "false rejects",
               "false accepts (near misses)", "swaps: no longer canonical (earlier, later)",
               "swaps: leaf-only predicate still accepts", "nodes: false rejects / accepts (nodes, near misses)"], rows) + "\n")
    if "disagreements with segment.leaf_is_valid" in m3["S1"]:
        add(f"S1 verdicts that differ from `segment.leaf_is_valid`: {fm(m3['S1']['disagreements with segment.leaf_is_valid'])}.\n")
    add("Same leaf bytes, canonical after one predecessor and not after another (one example per "
        "context-dependent scheme; context A is the leaf's place in chr21, context B puts another canonical leaf of "
        "chr21 in front of it, which stays a leaf):\n")
    for k in KEYS:
        ex = m3[k].get("example")
        if not ex:
            continue
        lf, ca, cb = ex["leaf"], ex["context A (chr21)"], ex["context B"]
        txt = (f"* **{k}**: the {fm(lf['length'])}-symbol leaf at chr21:{fm(lf['chr21 start'])} (`{lf['leaf hash']}`, "
               f"`{lf['first letters']}...`) is canonical after `...{ca['predecessor tail']}`. After the leaf from "
               f"chr21:{fm(cb['predecessor']['chr21 start'])} ({fm(cb['predecessor']['length'])} symbols, ending "
               f"`...{cb['predecessor tail']}`) ")
        if "deciding window" in cb:
            txt += (f"the window `{cb['deciding window']}` ({fm(cb['window letters from the predecessor'])} of its letters "
                    f"from the predecessor) passes, so the leaf starting there ends after "
                    f"{fm(cb['leaf starting at the same place ends after (symbols)'])} symbols.")
        else:
            txt += (f"the leaf's end window no longer passes, so the leaf starting there ends after "
                    f"{fm(cb['leaf starting at the same place ends after (symbols)'])} symbols.")
        txt += (" The leaf-only predicate " + ("accepts" if ex["leaf-only predicate on the leaf bytes"] else "rejects") +
                " these bytes in both contexts.")
        add(txt)
    add("")

    add("## M4. Edit locality\n")
    add("300 edits per class at the same positions for every scheme (SNV; indel of 1-20 bp, half deletions, half "
        "insertions of random bases; insertion of 1,000 random bases), each applied to the original window, which "
        "is then re-built and diffed against the original object set. Cells: new bytes per edit, mean (p99, max); "
        "p99 is numpy's interpolated 99th percentile of 300 values. Edits avoid N; in the satellite window they lie in "
        f"{fm(m4['chr21 centromeric satellite']['edits placed in'][0])}-{fm(m4['chr21 centromeric satellite']['edits placed in'][1])} "
        f"(the window is {fm(m4['chr21 centromeric satellite']['window'][0])}-{fm(m4['chr21 centromeric satellite']['window'][1])}). "
        "The edited trees are computed exactly (unchanged leaves reused only when their bounds are unchanged); the "
        "first edit of each class was also re-built from scratch for every scheme "
        "and matched in every case (`edits checked against a full rebuild` in the JSON).\n")
    for w in WINDOWS:
        x = m4[w]
        add(f"**{w}** ({fm(x['length'])} symbols, {fm(x['N bases'])} N; checked against full rebuilds: "
            f"{fm(x['edits checked against a full rebuild']['identical'])} of {fm(x['edits checked against a full rebuild']['checked'])})\n")
        rows = []
        for k in KEYS:
            r = [k, fm(x["leaves in the window"][k])]
            for c, _ in CLASSES:
                b = x[c]["schemes"][k]["new bytes"]
                r.append(f"{fm(b['mean'])} ({fm(b['p99'])}, {fm(b['max'])})")
            r.append(" / ".join(fm(x[c]["schemes"][k]["new leaves"]["mean"]) for c, _ in CLASSES))
            r.append(" / ".join(fm(x[c]["schemes"][k]["new nodes"]["mean"]) for c, _ in CLASSES))
            rows.append(r)
        add(table(["scheme", "leaves in window"] + [f"{lab}: new bytes" for _, lab in CLASSES] +
                  ["new leaves, mean (SNV / indel / 1 kb)", "new nodes, mean (SNV / indel / 1 kb)"], rows) + "\n")
        if "leaves inside the edited region" in x:
            c = x["leaves inside the edited region"]
            add(f"Leaves lying inside the satellite region where the edits fall "
                f"({fm(x['edits placed in'][0])}-{fm(x['edits placed in'][1])}): an anchor-free stretch is cut every "
                "16,384 symbols, and an indel there re-cuts the following leaves of the stretch.\n")
            add(table(["scheme", "leaves", "mean leaf", "bases in leaves of exactly 16,384 (%)", "leaves longer than 16,384"],
                      [[k, fm(c[k]["leaves"]), fm(c[k]["mean leaf"]), fm(c[k]["bases in leaves of exactly 16384 (%)"]),
                        fm(c[k]["leaves longer than 16384"])] for k in KEYS]) + "\n")
    x = m4["chr21 N run"]
    e = x["indel in N run"]
    add(f"**Indels inside the 5-Mb N run**: window chr21:{fm(x['window'][0])}-{fm(x['window'][1])} "
        f"({fm(x['N bases'])} N, then sequence up to the next gap), {fm(e['edits'])} indels inside the run "
        "(alternately a deletion of 1-20 N and an insertion of 1-20 random bases); checked against full rebuilds: "
        f"{fm(x['edits checked against a full rebuild']['identical'])} of {fm(x['edits checked against a full rebuild']['checked'])}.\n")
    rows = []
    for k in KEYS:
        y = e["schemes"][k]
        rows.append([k, fm(x["leaves in the window"][k]), f"{fm(y['new leaves']['mean'])} ({fm(y['new leaves']['max'])})",
                     f"{fm(y['new nodes']['mean'])} ({fm(y['new nodes']['max'])})",
                     f"{fm(y['new bytes']['mean'])} ({fm(y['new bytes']['p50'])}, {fm(y['new bytes']['p99'])}, {fm(y['new bytes']['max'])})"])
    add(table(["scheme", "leaves in window", "new leaves: mean (max)", "new nodes: mean (max)",
               "new bytes: mean (p50, p99, max)"], rows) + "\n")

    add("## M5. Range-proof size (chr21)\n")
    add(f"{fm(m5['ranges per length'])} ranges per length, starts uniform over the whole chromosome (runs of N "
        "included; the same starts for every scheme). Bytes of the objects a range proof carries: nodes on the "
        "root-to-leaf paths and the covered leaves, each once. S1 sizes equal `gl1seq.proof.proof_size` on "
        f"{fm(m5['S1 sizes checked against gl1seq.proof.prove'])} checked ranges.\n")
    rows = []
    for k in KEYS:
        r = [k]
        for Ln in LENGTHS:
            y = m5[Ln][k]
            r.append(f"{fm(y['mean'])} / {fm(y['p50'])} / {fm(y['max'])}")
        rows.append(r)
    add(table(["scheme"] + [f"{Ln} (ranges touching N: {fm(m5[Ln]['ranges touching N'])}): mean / p50 / max"
                            for Ln in LENGTHS], rows) + "\n")

    add("## M6. Sharing between haplotypes (chr21:20-28 Mb)\n")
    add(f"{len(m6['haplotypes'])} haplotypes drawn with B2's gnomAD sampler (`b2_cohort.haplotype_edits`, imported "
        f"read-only: every PASS site of the region independently with its allele frequency; "
        f"{fm(m6['gnomAD sites in region'])} sites), {fm(m6['mean variants'])} variants per haplotype on average, "
        f"{fm(m6['mean indels'])} of them indels. Shared = share of a haplotype's bases lying in leaves identical to "
        "a leaf of the reference tree of the same scheme; new bytes = bytes of the haplotype tree's objects that "
        "the reference tree (and, in the last column, also the earlier haplotypes) does not hold.\n")
    rows = []
    for k in KEYS:
        y = m6["mean"][k]
        rows.append([k, fm(y["reference tree bytes"]), fm(y["shared %"]), fm(y["new bytes vs reference"]),
                     fm(S["M6 new bytes vs reference relative to S1 (%)"][k]),
                     fm(y["new bytes vs reference and earlier haplotypes"])])
    add(table(["scheme", "reference tree bytes", "shared bases (%)", "new bytes vs reference", "vs S1 (%)",
               "new bytes vs reference + earlier haplotypes"], rows) + "\n")

    add("## M7. Write-time verification cost per new leaf (chr21)\n")
    add("Bytes a verifier must read to validate one leaf, mean over every leaf of chr21. Context-free schemes: the "
        "leaf. Context-dependent schemes (*estimate*): the leaf, the preceding leaves that cover the context "
        "symbols (usually one), and one root-to-leaf path standing in for the proof that they are adjacent.\n")
    rows = []
    for k in KEYS:
        y = m7[k]
        rows.append([k, y["reads"] + (" (estimate)" if y.get("estimate") else ""), fm(y["mean bytes"]),
                     fm(S["M7 mean bytes relative to S1 (x)"][k]), fm(y["max bytes"]),
                     fm(y.get("mean predecessor leaves needed"))])
    add(table(["scheme", "reads", "mean bytes", "vs S1 (x)", "max bytes", "mean predecessor leaves"], rows) + "\n")

    add("## Findings\n")
    for line in findings(res):
        add(f"* {line}")
    add("")
    add("## Method notes and deviations\n")
    for line in notes(res):
        add(f"* {line}")
    path = os.path.join(RESULTS, "b9_baselines.md")
    with open(path, "w") as fh:
        fh.write("\n".join(L) + "\n")
    print("wrote", path)


def span(vals):
    lo, hi = min(vals), max(vals)
    return fm(lo) if lo == hi else f"{fm(lo)}-{fm(hi)}"


def findings(res):
    """Plain-language findings. Every figure is read from the JSON; the qualitative wording is checked
    against the same figures (an assertion fails if a later run contradicts it)."""
    m1, m2, m3, m4, m5, m6, m7, S = (res[k] for k in ("M1", "M2", "M3", "M4", "M5", "M6", "M7", "summary"))
    out = []
    # M3: self-certification
    free = [k for k in KEYS if m3[k]["context symbols before a leaf (rule)"] == 0]
    dep = [k for k in KEYS if m3[k]["context symbols before a leaf (rule)"] > 0]
    bad_free = [k for k in free if m3[k]["false rejects (canonical leaf refused without context)"] or
                m3[k]["false accepts among near misses"] or m3[k]["swap trials where the leaf is no longer canonical"]]
    assert not bad_free and m3["S1"].get("disagreements with segment.leaf_is_valid") == 0
    assert all(m3[k]["nodes"]["false rejects"] == 0 and m3[k]["nodes"]["false accepts"] == 0 for k in KEYS)
    fl = {k: m3[k]["swap trials where the leaf is no longer canonical"] for k in dep}
    tr = {k: m3[k]["swap trials (same leaf bytes after another canonical leaf that stays a leaf)"] for k in dep}
    ac = {k: m3[k]["swap false accepts (not canonical, leaf-only predicate accepts)"] for k in dep}
    worst = max(dep, key=lambda k: fl[k] / tr[k])
    assert min(fl.values()) > 0
    out.append(
        f"**Among content-defined rules, self-certification comes from Lmin >= k.** {', '.join(free)} need no "
        "symbol outside a leaf: no false reject, no false accept among the near misses and no changed leaf in the "
        "predecessor swaps (S1 also agreed with `segment.leaf_is_valid` on every verdict). The rules without a "
        f"minimum ({', '.join(dep)}) need w - 1 symbols of the predecessor: after another predecessor, {span(fl.values())} "
        f"of about 2,000 leaves per scheme stop being canonical ({worst}: {fm(fl[worst])} of {fm(tr[worst])}), and the "
        f"leaf-only check still accepts {span(ac.values())} of them. The fixed tree is self-certifying too, and every "
        "node rule here, prolly and POS included, reads only its own children.")
    # M1: storage
    R = S["M1 total bytes relative to S1 (%)"]
    others = [k for k in KEYS if k not in ("S1", "S5a")]
    rnd = max(abs(R["random 20 Mb"][k]) for k in others)
    nomax = ("S2-w16", "S2-w64", "S5b")
    assert R["chr21"]["S3-w16"] < 0 and R["chr22"]["S3-w16"] < 0 and R["chr22"]["S4"] < 0 and R["random 20 Mb"]["S5a"] > rnd
    out.append(
        f"**Outside runs of N, storage is a wash.** At the AMST's leaf count every scheme is within {fm(rnd)}% of the "
        f"AMST's bytes on random DNA except S5a ({fm(R['random 20 Mb']['S5a'])}% more: Lmin = 1 at the AMST's theta "
        f"gives more, shorter leaves). The AMST does not win on the human chromosomes: S3-w16 is {fm(-R['chr21']['S3-w16'])}% "
        f"(chr21) and {fm(-R['chr22']['S3-w16'])}% (chr22) smaller, the fixed tree {fm(-R['chr22']['S4'])}% smaller on "
        f"chr22. Without Lmax a run of N becomes one unique leaf that the codec stores in full, so S2 and S5b are "
        f"{span([R['chr21'][k] for k in nomax])}% larger on chr21 and {span([R['chr22'][k] for k in nomax])}% on chr22, "
        f"whereas the AMST's Lmax-cut all-N leaves deduplicate to one object ("
        f"{fm(m2['schemes']['S1']['bytes of unique leaves overlapping N'])} against "
        f"{fm(m2['schemes']['S2-w16']['bytes of unique leaves overlapping N'])} bytes of unique leaves overlapping N "
        "on chr21).")
    # M2: bounds
    sm = m2["schemes"]
    out.append(
        f"**Bounds matter on real data.** The AMST's largest object on chr21 is {fm(sm['S1']['largest object (bytes)'])} "
        f"bytes; without Lmax it is a {fm(sm['S2-w16']['largest leaf (symbols)'])}-symbol leaf of "
        f"{fm(sm['S2-w16']['largest leaf (bytes)'])} bytes (S2-w16), which every proof, edit or check that touches "
        f"the leading N run carries; without G_MAX nodes reach {fm(sm['S2-w16']['largest node (children)'])} children "
        f"(S2-w16) and {fm(sm['S5c']['largest node (children)'])} ({fm(sm['S5c']['largest node (bytes)'])} bytes, S5c).")
    # M4: locality (unique and random windows; the satellite and the N run follow)
    X = S["M4 mean new bytes relative to S1 (x)"]
    W2 = ("chr21 30-34 Mb", "random 4 Mb")
    C2 = ("snv", "indel")
    s1b = [m4[w][c]["schemes"]["S1"]["new bytes"]["mean"] for w in W2 for c in C2]
    s2x = [X[w][c][k] for w in W2 for c in C2 for k in ("S2-w16", "S2-w64")]
    s3x = [X[w][c][k] for w in W2 for c in C2 for k in ("S3-w16", "S3-w48")]
    s4snv = [X[w]["snv"]["S4"] for w in WINDOWS]
    s4ind = [m4[w]["indel"]["schemes"]["S4"]["new bytes"]["mean"] for w in WINDOWS]
    s4indx = [X[w]["indel"]["S4"] for w in WINDOWS]
    nl = [m4[w][c]["schemes"][k]["new leaves"]["mean"] for w in W2 for c in C2 for k in KEYS if k != "S4"]
    lw = {k: m1["chr21"]["schemes"][k]["leaf bytes at a random position (length-weighted mean)"] for k in KEYS}
    nw = {k: m1["chr21"]["schemes"][k]["level-1 node bytes at a random position (length-weighted mean)"] for k in KEYS}
    lr = {k: m1["random 20 Mb"]["schemes"][k]["leaf bytes at a random position (length-weighted mean)"] for k in KEYS}
    nr = {k: m1["random 20 Mb"]["schemes"][k]["level-1 node bytes at a random position (length-weighted mean)"] for k in KEYS}
    assert max(s4snv) < 1 and min(s2x) > 1 and lr["S2-w16"] > lr["S1"] and nr["S2-w16"] > nr["S1"]
    out.append(
        f"**Edit locality is shared by every content-defined rule.** On chr21's unique sequence and on random DNA "
        f"each writes {span(nl)} new leaves per SNV or small indel on average, plus a few nodes; the AMST writes "
        f"{span(s1b)} bytes per edit. The POS-tree needs {span(s3x)}x the AMST's bytes per SNV or indel, prolly "
        f"{span(s2x)}x: its leaves and nodes vary more in size, and the ones an edit lands in are larger (on random "
        f"DNA the leaf holding a random position averages {fm(lr['S2-w16'])} bytes for S2-w16 against "
        f"{fm(lr['S1'])} for the AMST, its parent node {fm(nr['S2-w16'])} against {fm(nr['S1'])}). The fixed tree "
        f"writes the least per SNV ({span(s4snv)}x) but rewrites everything after an indel: {span(s4ind)} bytes per "
        f"indel in a 4-Mb window ({span(s4indx)}x).")
    # M4: satellite and N run
    core = m4["chr21 centromeric satellite"]["leaves inside the edited region"]
    N = S["M4 N run: mean new bytes relative to S1 (x)"]
    sat = m4["chr21 centromeric satellite"]["indel"]["schemes"]
    satx = [X["chr21 centromeric satellite"][c][k] for c, _ in CLASSES for k in ("S2-w16", "S2-w64")]
    out.append(
        f"**Repeats and runs of N.** In the centromeric satellite an indel costs the AMST "
        f"{fm(sat['S1']['new bytes']['mean'])} bytes on average and prolly {span(satx)}x as much per edit; S5a-t, "
        f"whose re-tuned threshold leaves {fm(core['S5a-t']['bases in leaves of exactly 16384 (%)'])}% of the region "
        f"in 16,384-symbol cuts (AMST {fm(core['S1']['bases in leaves of exactly 16384 (%)'])}%), needs "
        f"{fm(X['chr21 centromeric satellite']['indel']['S5a-t'])}x per indel: which k-mers are anchors in a satellite "
        "is luck of the hash, for any content-defined rule. Inside the 5-Mb N run an indel costs the AMST "
        f"{fm(m4['chr21 N run']['indel in N run']['schemes']['S1']['new bytes']['mean'])} bytes (re-cut all-N leaves "
        f"deduplicate), the POS-tree and Lmin = 1 variants {span([N[k] for k in ('S3-w16', 'S3-w48', 'S5a', 'S5a-t')])}x, "
        f"the fixed tree {fm(N['S4'])}x and the rules without Lmax {span([N[k] for k in nomax])}x (the whole run leaf "
        "is rewritten).")
    # M5: proofs
    P5 = S["M5 mean proof bytes relative to S1 (x)"]
    assert all(P5[L]["S4"] < 1 for L in LENGTHS)
    out.append(
        f"**Proofs: the fixed tree is smaller.** Its range proofs are {span([P5[L]['S4'] for L in LENGTHS])}x the "
        f"AMST's: all its leaves and nodes are small and equal (on chr21 the leaf holding a random position has "
        f"{fm(lw['S4'])} bytes and its parent node {fm(nw['S4'])}, against {fm(lw['S1'])} and {fm(nw['S1'])} for the "
        f"AMST), while a random position more often falls in a long leaf and a large node of a content-defined tree. "
        f"The POS-tree needs {span([P5[L][k] for L in LENGTHS for k in ('S3-w16', 'S3-w48')])}x, "
        f"S5c {span([P5[L]['S5c'] for L in LENGTHS])}x; without Lmax the mean is "
        f"{span([P5[L][k] for L in LENGTHS for k in nomax])}x (max {fm(max(m5[L][k]['max'] for L in LENGTHS for k in nomax))} "
        f"bytes) because {span([m5[L]['ranges touching N'] for L in LENGTHS])} of the {fm(m5['ranges per length'])} ranges touch N.")
    # M6: sharing
    M6 = m6["mean"]
    P6 = S["M6 new bytes vs reference relative to S1 (%)"]
    nomin = ("S5a", "S2-w16", "S5a-t")
    assert all(M6[k]["shared %"] > M6["S1"]["shared %"] and P6[k] < 0 for k in nomin) and M6["S4"]["shared %"] == 0
    out.append(
        f"**Sharing: some rules without a minimum do slightly better.** At gnomAD's density "
        f"({fm(m6['mean variants per kb'])} variants per kb) most leaves of every scheme hold a variant; S5a, S2-w16 "
        f"and S5a-t share {fm(M6['S5a']['shared %'])}%, {fm(M6['S2-w16']['shared %'])}% and {fm(M6['S5a-t']['shared %'])}% "
        f"of a haplotype's bases with the reference against the AMST's {fm(M6['S1']['shared %'])}%, and need "
        f"{span([-P6[k] for k in nomin])}% fewer new bytes; the fixed tree shares {fm(M6['S4']['shared %'])}% and "
        f"needs {fm(P6['S4'])}% more (the POS-trees share {fm(M6['S3-w16']['shared %'])}% and "
        f"{fm(M6['S3-w48']['shared %'])}%).")
    # M7: verification
    V = S["M7 mean bytes relative to S1 (x)"]
    out.append(
        f"**Verification on write.** For the AMST a verifier reads the new leaf only (mean "
        f"{fm(m7['S1']['mean bytes'])} bytes, at most {fm(m7['S1']['max bytes'])}); the context-dependent rules also "
        f"need the predecessor's tail and an adjacency proof, estimated at {span([V[k] for k in dep])}x as many bytes. "
        f"S5b reads one leaf too, but up to {fm(m7['S5b']['max bytes'])} bytes of it.")
    out.append(
        "**Net.** Of the ten rules only the AMST has all three properties: leaves and nodes valid from their own "
        "bytes, every object bounded, and content-defined locality. Each baseline gives one up (prolly: context and "
        "bounds; POS-tree and Lmin = 1: context; fixed: locality; no Lmax: leaf bound; no G_MIN/G_MAX: node bound). "
        "The AMST does not win on size: S3-w16 is marginally smaller on both human chromosomes and the fixed tree on "
        "chr22, the fixed tree has smaller proofs and cheaper SNVs, and S5a, S2-w16 and S5a-t share slightly more "
        "between haplotypes.")
    return out


def notes(res):
    m1, m3, m4, m5, m6 = (res[k] for k in ("M1", "M3", "M4", "M5", "M6"))

    def counts(field):
        parts = [f"{k} {fm(m1[ds]['schemes'][k][field])} ({ds})" for ds in DATASETS for k in KEYS
                 if m1[ds]["schemes"][k][field]]
        return ", ".join(parts) if parts else "none"
    out = [
        "Leaf encoding. `leafcodec.encode_leaf` is used unchanged up to 65,535 symbols: it does not refuse "
        "L > 16,384 (only `decode_leaf` does), but N2R's u16 run fields overflow above 65,535. Longer leaves, which "
        "only schemes without a maximum produce, keep the layout with the N2R run count, offsets and lengths widened "
        "to u32 (9-byte header, 9-byte runs), N2R chosen iff 9 + ceil(L/4) + 9R <= 5 + ceil(L/2) (encoded, not "
        f"estimated). Leaves above 65,535 symbols: {counts('leaves longer than 65535 (widened N2R fields)')}. "
        f"Nodes above gl1-seq's 64 children (which `decode_node` would refuse): {counts('nodes with more than 64 children')}; "
        "above 255 children a node would need the escape header `0x01|level|0x00|m:u32`: "
        f"{counts('nodes with more than 255 children (escape header)')}.",
        "Window hashes. w = 16 windows use segment.py's construction `mix64(kmer16 XOR sigma)` (S1 and the S5 "
        "ablations with gl1-seq's own sigma and threshold unless re-tuned; S2 and S3 with `seed(\"b9/prolly/w16\")`, "
        "`seed(\"b9/pos/w16\")`); w = 48 and 64 chain the window's 16-symbol words through mix64, oldest first "
        "(`seed(\"b9/pos/w48\")`, `seed(\"b9/prolly/w64\")`). Group flags are `mix64(be64(child hash) XOR sigma) < tau` "
        "with gl1-seq's `seed(\"group\")` for S1 and S5, `seed(\"b9/prolly/group\")` for S2, `seed(\"b9/pos/group\")` for S3.",
        "Matching. Calibrated thresholds give each scheme exactly the AMST's leaf count on each dataset (the "
        "count is a step function of the threshold; the closest count was taken). M4 and M6 use the chr21 "
        "thresholds on chr21 windows and the random-DNA thresholds on the random window. S3 keeps the brief's "
        "literal parameters, S5a and S5b keep the AMST's theta, so their leaf counts differ (M1).",
        "Reference check. On each dataset the generic builder's S1 reproduced `gl1seq.build` exactly (same cuts and "
        f"top hash; asserted, ids in the JSON), and S1 range-proof sizes equal `gl1seq.proof.proof_size` on "
        f"{fm(m5['S1 sizes checked against gl1seq.proof.prove'])} ranges.",
        "Edits (M4). Trees of edited windows are computed exactly rather than with gl1-seq's incremental editor: "
        "window hashes are recomputed where a window overlaps the edit, all cuts are recomputed with the scheme's "
        "rule, a leaf is re-hashed unless its bounds are unchanged before the edit or unchanged-but-shifted after it, "
        "and every internal level is rebuilt. The first edit of each class was rebuilt from scratch for every scheme "
        "and matched. S4's cost per indel scales with the distance to the end of the window (everything downstream "
        "is rewritten), so on a whole chromosome it would be larger. The N-run window has no left flank because the "
        f"run starts chr21 (window chr21:{fm(m4['chr21 N run']['window'][0])}-{fm(m4['chr21 N run']['window'][1])}).",
        "M2 adds leaves *overlapping* N: without a maximum, a run of N ends inside a leaf that also holds the "
        "flanking sequence, so no leaf lies entirely inside N.",
        "M3. Treating windows that reach before the leaf as not passing is the most permissive choice for a "
        "verifier without context; refusing whenever such a window exists would refuse every leaf after the first "
        "of a context-dependent scheme. The swap test places another canonical leaf Q first in a stand-alone "
        "sequence Q + leaf + one following symbol and runs the scheme's own segmentation on it; trials where Q "
        "itself is not a leaf there are not counted.",
        f"M6 uses B2's gnomAD sampler (imported read-only), not the brief's fallback model: {fm(m6['mean variants'])} "
        f"variants per haplotype ({fm(m6['mean variants per kb'])} per kb), so most leaves of every scheme hold a variant.",
        "M7 is an estimate for context-dependent schemes, as the brief specifies (predecessor leaves + one "
        "root-to-leaf path); a real adjacency proof could share nodes with the leaf's own path.",
        "The soft-mask layer is not counted in M1 (B1 counts it for the AMST). Nothing was subsampled: 2,000 leaves "
        "(M3), 300 edits per class and 50 in the N run (M4), 200 ranges per length (M5), 8 haplotypes (M6), full "
        f"chromosomes and 20 Mb of random DNA (M1). Peak RSS {fm(res.get('peak RSS MB'))} MB.",
    ]
    return out


if __name__ == "__main__":
    if "--md-only" in sys.argv:
        with open(os.path.join(RESULTS, "b9_baselines.json")) as fh:
            r = derive(json.load(fh))
        save("b9_baselines", r)
        write_md(r)
    else:
        main()
