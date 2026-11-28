"""A git-like repository for sequences (off-chain reference; mirrors contracts/GsqStore.vy).

Content-addressed objects live in one SQLite file. Sequences can be *materialized* (all leaves and
nodes stored) or *derived* (only base id + delta stored; the id is still the canonical id of the
full sequence, recomputed and checkable by anyone). Commits, refs, logs, diffs, three-way merges
and liftover work like git, at symbol resolution, on single sequences and on whole assemblies.

  commit = K(0x06 | tree:32 | n_parents:u8 | pd:32 | author:20 | time:u64 | meta:32)
           pd = parents hash chain (pd_0 = 0^32, pd_i = K(pd_{i-1} || parent_i))
  meta   = K(0x08 | canonical JSON)   (sorted keys, ASCII only, no floats)
  view   = K(0x04 | seq:32 | n_layers:u8 | n x (layer_kind:u8 | rtree_id:32))

A commit's tree is a sequence id, a view id (sequence + soft-mask layer) or an assembly id
(record tree of name -> sequence). Revisions are written like git: a ref name, a hex prefix,
REV~N (N-th first-parent ancestor), REV^N (N-th parent), and REV:NAME for one sequence of an
assembly.
"""
from __future__ import annotations

import bisect
import itertools
import json
import os
import re
import sqlite3
import time as _time
from collections import OrderedDict
from typing import Callable, Dict, Iterable, List, Optional, Sequence, Tuple

from . import alphabet as A
from . import certify as CE
from . import delta as DL
from . import derive as DV
from . import interop as IO
from . import proof as P
from . import records as RC
from . import splice as SP
from . import tree as T
from .hashing import D_COMMIT, D_META, D_VIEW, K, u64
from .leafcodec import decode_leaf

SCHEMA = """
CREATE TABLE IF NOT EXISTS objects (h BLOB PRIMARY KEY, kind INTEGER NOT NULL, data BLOB NOT NULL);
CREATE TABLE IF NOT EXISTS seqs (id BLOB PRIMARY KEY, profile INTEGER, n INTEGER, top BLOB,
                                 materialized INTEGER, receipt BLOB, name TEXT);
CREATE TABLE IF NOT EXISTS rtrees (id BLOB PRIMARY KEY, kind INTEGER, count INTEGER, top BLOB);
CREATE TABLE IF NOT EXISTS receipts (id BLOB PRIMARY KEY, op INTEGER, inputs BLOB, params BLOB, output BLOB);
CREATE TABLE IF NOT EXISTS commits (id BLOB PRIMARY KEY, tree BLOB, parents BLOB, author BLOB,
                                    time INTEGER, meta BLOB, message TEXT);
CREATE TABLE IF NOT EXISTS metas (h BLOB PRIMARY KEY, json TEXT);
CREATE TABLE IF NOT EXISTS views (id BLOB PRIMARY KEY, seq BLOB, layers BLOB);
CREATE TABLE IF NOT EXISTS refs (name TEXT PRIMARY KEY, commit_id BLOB);
CREATE TABLE IF NOT EXISTS config (k TEXT PRIMARY KEY, v TEXT);
CREATE INDEX IF NOT EXISTS seqs_name ON seqs(name);
"""
K_LEAF, K_NODE, K_PAGE = 0, 1, 2
ZERO = b"\0" * 32
_REV = re.compile(r"^(.*?)((?:[~^]\d*)*)$")


MAX_SAFE_INT = (1 << 53) - 1      # integers every JSON implementation represents exactly
MAX_META_DEPTH = 32               # arrays and objects nested at most this deep


def canonical_json(obj) -> bytes:
    """Canonical JSON of metadata (SPEC §10.1): null, booleans, integers within ±(2^53 - 1), strings
    of Unicode scalar values, arrays, and objects with distinct ASCII keys, nested at most 32 deep;
    no whitespace, keys sorted, everything above U+007F escaped as lowercase \\uxxxx (surrogate pairs
    above U+FFFF)."""
    def check(o, depth):
        if o is None or isinstance(o, bool):
            return
        if isinstance(o, int):
            if not -MAX_SAFE_INT <= o <= MAX_SAFE_INT:
                raise ValueError("metadata integers must lie within ±(2^53 - 1)")
        elif isinstance(o, float):
            raise ValueError("metadata numbers must be integers (no floats)")
        elif isinstance(o, str):
            if any(0xD800 <= ord(ch) <= 0xDFFF for ch in o):
                raise ValueError("metadata strings must not hold unpaired surrogates")
        elif isinstance(o, (dict, list, tuple)):
            if depth >= MAX_META_DEPTH:
                raise ValueError(f"metadata nests arrays and objects at most {MAX_META_DEPTH} deep")
            if isinstance(o, dict):
                for k, v in o.items():
                    if not isinstance(k, str) or not k.isascii():
                        raise ValueError("metadata keys must be ASCII strings")
                    check(v, depth + 1)
            else:
                for v in o:
                    check(v, depth + 1)
        else:
            raise ValueError(f"metadata cannot hold a {type(o).__name__}")
    check(obj, 0)
    return json.dumps(obj, sort_keys=True, separators=(",", ":"), ensure_ascii=True).encode("ascii")


def parse_metadata_json(text):
    """Metadata read from JSON text, as SPEC §10.1 asks of every reader: UTF-8 without a byte-order
    mark, standard JSON, no repeated key, numbers written as integers (no fraction or exponent, so
    1.0 and 1e2 are refused; -0 is 0); then the value rules of canonical_json."""
    if isinstance(text, (bytes, bytearray)):
        if bytes(text[:3]) == b"\xef\xbb\xbf":
            raise ValueError("metadata text must not start with a byte-order mark")
        text = bytes(text).decode("utf-8")              # strict: invalid UTF-8 raises a ValueError
    elif text.startswith("\ufeff"):
        raise ValueError("metadata text must not start with a byte-order mark")

    def pairs(kv):
        d = {}
        for k, v in kv:
            if k in d:
                raise ValueError(f"repeated key {k!r} in metadata")
            d[k] = v
        return d

    def no_float(s):
        raise ValueError(f"metadata numbers are integers written without a fraction or exponent, not {s}")

    def no_constant(s):
        raise ValueError(f"{s} is not JSON")
    try:
        obj = json.loads(text, object_pairs_hook=pairs, parse_float=no_float, parse_constant=no_constant)
    except RecursionError:
        raise ValueError(f"metadata nests arrays and objects at most {MAX_META_DEPTH} deep") from None
    canonical_json(obj)
    return obj


def meta_digest(obj) -> bytes:
    return K(bytes([D_META]) + canonical_json(obj))


def commit_id(tree: bytes, parents: Sequence[bytes], author: bytes, t: int, meta: bytes) -> bytes:
    if len(parents) > 8:
        raise ValueError("a commit has at most 8 parents")
    if len(tree) != 32 or len(author) != 20 or len(meta) != 32 or any(len(p) != 32 for p in parents):
        raise ValueError("commit fields have the wrong size")
    if not 0 <= t < 1 << 64:
        raise ValueError("commit time is a u64")
    pd = ZERO
    for p in parents:
        pd = K(pd + p)
    return K(bytes([D_COMMIT]) + tree + bytes([len(parents)]) + pd + author + u64(t) + meta)


def view_id(seq: bytes, layers: Sequence[Tuple[int, bytes]]) -> bytes:
    return K(bytes([D_VIEW]) + seq + bytes([len(layers)]) + b"".join(bytes([k]) + r for k, r in layers))


def hx(b: Optional[bytes]) -> Optional[str]:
    return None if b is None else "0x" + b.hex()


def merge_runs(runs: Iterable[Tuple[int, int]]) -> List[Tuple[int, int]]:
    """Sort and merge overlapping or adjacent (start, length) runs."""
    out: List[List[int]] = []
    for s, l in sorted(r for r in runs if r[1] > 0):
        if out and s <= out[-1][0] + out[-1][1]:
            out[-1][1] = max(out[-1][1], s + l - out[-1][0])
        else:
            out.append([s, l])
    return [(s, l) for s, l in out]


def lift_runs(runs: Sequence[Tuple[int, int]], edits: Sequence[DL.Edit]) -> List[Tuple[int, int]]:
    lf = DL.Lifter(edits)
    out = []
    for s, l in runs:
        r = lf.interval(s, s + l, strict=False)
        if r:
            out.append((r[0], r[1] - r[0]))
    return merge_runs(out)


class RepoError(ValueError):
    pass


class _LRU:
    """Least-recently-used cache bounded by a total weight. Objects are named by their content, so
    cached values never go stale: nothing is ever invalidated."""

    def __init__(self, capacity: int, weigh: Callable[[object], int] = lambda v: 1):
        self.capacity, self.weigh = capacity, weigh
        self.data: "OrderedDict[bytes, object]" = OrderedDict()
        self.weight = 0

    def get(self, k):
        v = self.data.get(k)
        if v is not None:
            self.data.move_to_end(k)
        return v

    def put(self, k, v):
        if k in self.data:
            return v
        w = self.weigh(v)
        self.data[k] = v
        self.weight += w
        while self.weight > self.capacity and len(self.data) > 1:
            _, old = self.data.popitem(last=False)
            self.weight -= self.weigh(old)
        return v


class _NodeMemo(dict):
    """Node-bytes -> hash memo for full rebuilds, cleared when it grows past a bound."""

    def __init__(self, limit: int = 200_000):
        super().__init__()
        self.limit = limit

    def __setitem__(self, k, v):
        if len(self) >= self.limit:
            self.clear()
        super().__setitem__(k, v)


class Repo:
    def __init__(self, path: str):
        self.path = path
        os.makedirs(path, exist_ok=True)
        self.db = sqlite3.connect(os.path.join(path, "gsq.db"), timeout=30)    # several agents may share it
        self.db.executescript(SCHEMA)
        self.cache: Dict[bytes, bytes] = _NodeMemo()
        self._skeletons = _LRU(2_000_000, lambda t: len(t.levels[0]) + 1)      # by sequence id
        self._rtrees = _LRU(2_000_000, lambda rt: rt.count + 1)                # by record-tree id

    def close(self) -> None:
        self.db.close()

    def __enter__(self) -> "Repo":
        return self

    def __exit__(self, *exc) -> None:
        self.close()

    # ------------------------------------------------------------------ objects
    def _put_objects(self, objects: Dict[bytes, bytes], kinds: Dict[bytes, int]):
        self.db.executemany("INSERT OR IGNORE INTO objects(h, kind, data) VALUES (?,?,?)",
                            ((h, kinds[h], d) for h, d in objects.items()))

    def get(self, h: bytes) -> Optional[bytes]:
        r = self.db.execute("SELECT data FROM objects WHERE h=?", (h,)).fetchone()
        return r[0] if r else None

    def object_bytes(self) -> int:
        return self.db.execute("SELECT COALESCE(SUM(LENGTH(data)),0) FROM objects").fetchone()[0]

    def stats(self) -> dict:
        q = lambda s: self.db.execute(s).fetchone()[0]
        return {"objects": q("SELECT COUNT(*) FROM objects"), "object_bytes": self.object_bytes(),
                "sequences": q("SELECT COUNT(*) FROM seqs"), "record_trees": q("SELECT COUNT(*) FROM rtrees"),
                "commits": q("SELECT COUNT(*) FROM commits"), "receipts": q("SELECT COUNT(*) FROM receipts"),
                "refs": q("SELECT COUNT(*) FROM refs")}

    def put_tree(self, t: T.SeqTree, name: Optional[str] = None) -> bytes:
        leaf_set = {h for h, _ in t.leaves}
        kinds = {h: (K_LEAF if h in leaf_set else K_NODE) for h in t.objects}
        self._put_objects(t.objects, kinds)
        self.db.execute("INSERT OR IGNORE INTO seqs VALUES (?,?,?,?,1,NULL,?)", (t.id, t.profile, t.n, t.top, name))
        self.db.execute("UPDATE seqs SET materialized=1 WHERE id=?", (t.id,))
        if name:
            self.db.execute("UPDATE seqs SET name=? WHERE id=? AND name IS NULL", (name, t.id))
        self.db.commit()
        self._cache_skeleton(t)
        return t.id

    def _cache_skeleton(self, t: T.SeqTree) -> None:
        """Keep the internal nodes of a tree just written, so the next edit or read of it does not
        walk the store again (leaves stay on disk)."""
        if self._skeletons.get(t.id) is not None:
            return
        nodes = {h: t.objects[h] for lvl in t.levels[1:] for h, _ in lvl}
        sk = T.SeqTree(t.profile, t.n, t.cuts, t.levels, T.ObjectView(lambda h: nodes.get(h) or self.get(h)))
        self._skeletons.put(t.id, sk)

    def put_rtree(self, rt: RC.RTree) -> bytes:
        page_set = {h for h, _ in rt.levels[0]}
        kinds = {h: (K_PAGE if h in page_set else K_NODE) for h in rt.objects}
        self._put_objects(rt.objects, kinds)
        self.db.execute("INSERT OR IGNORE INTO rtrees VALUES (?,?,?,?)", (rt.id, rt.kind, rt.count, rt.top))
        self.db.commit()
        return rt.id

    def kind_of(self, h: bytes) -> Optional[str]:
        for table, kind in (("seqs", "seq"), ("rtrees", "rtree"), ("commits", "commit"),
                            ("views", "view"), ("receipts", "receipt")):
            if self.db.execute(f"SELECT 1 FROM {table} WHERE id=?", (h,)).fetchone():
                return kind
        return None

    def seq_info(self, sid: bytes) -> dict:
        r = self.db.execute("SELECT profile, n, top, materialized, receipt, name FROM seqs WHERE id=?", (sid,)).fetchone()
        if not r:
            raise RepoError("unknown sequence 0x" + sid.hex())
        return {"profile": r[0], "n": r[1], "top": r[2], "materialized": bool(r[3]), "receipt": r[4], "name": r[5]}

    def rtree_info(self, rid: bytes) -> dict:
        r = self.db.execute("SELECT kind, count, top FROM rtrees WHERE id=?", (rid,)).fetchone()
        if not r:
            raise RepoError("unknown record tree 0x" + rid.hex())
        return {"kind": r[0], "kind_name": RC.KIND_NAMES.get(r[0]), "count": r[1], "top": r[2]}

    def skeleton(self, sid: bytes) -> T.SeqTree:
        """The tree of a sequence with its internal nodes in memory and its leaves read on demand
        (`objects` falls back to the store). Cached by id: about 40 bytes per leaf."""
        t = self._skeletons.get(sid)
        if t is not None:
            return t
        info = self.seq_info(sid)
        if not info["materialized"]:
            return self._skeletons.put(sid, T.build(self.codes(sid), info["profile"], self.cache))
        top, n = info["top"], info["n"]
        nodes: Dict[bytes, bytes] = {}
        data = self.get(top)
        if data is None:
            raise RepoError("missing object " + hx(top))
        if data[0] == 1 and K(data) == top:
            levels: List[List[Tuple[bytes, int]]] = [[] for _ in range(data[1] + 1)]

            def walk(h: bytes, span: int, lvl: int):
                levels[lvl].append((h, span))
                if lvl:
                    node = nodes.get(h) or self.get(h)
                    nodes[h] = node
                    for ch, ln in T.decode_node(node)[1]:
                        walk(ch, ln, lvl - 1)

            walk(top, n, data[1])
        else:
            levels = [[(top, n)]]
        cuts = list(itertools.accumulate(ln for _, ln in levels[0]))
        objects = T.ObjectView(lambda h: nodes.get(h) or self.get(h))
        return self._skeletons.put(sid, T.SeqTree(info["profile"], n, cuts, levels, objects))

    def load_tree(self, sid: bytes) -> T.SeqTree:
        """Tree of a stored sequence (a skeleton: leaves are read from the store when used)."""
        return self.skeleton(sid)

    def leaf_codes(self, t: T.SeqTree) -> Callable[[int], bytes]:
        return lambda j: decode_leaf(t.objects[t.levels[0][j][0]])[1]

    def lazy_codes(self, sid: bytes) -> T.LazyCodes:
        """Bytes-like view of a sequence's codes; leaves are decoded when touched."""
        t = self.skeleton(sid)
        return T.LazyCodes(t, self.leaf_codes(t))

    def load_rtree(self, rid: bytes) -> RC.RTree:
        rt = self._rtrees.get(rid)
        if rt is None:
            rt = self._rtrees.put(rid, self._load_rtree(rid))
        return rt

    def _load_rtree(self, rid: bytes) -> RC.RTree:
        info = self.rtree_info(rid)
        objects: Dict[bytes, bytes] = {}
        levels: List[List[Tuple[bytes, int]]] = []
        records: List[bytes] = []

        def walk(h, span, level_hint):
            data = self.get(h)
            objects[h] = data
            if data[0] == 1 and K(data) == h and level_hint != 0:
                lvl, kids = T.decode_node(data)
                while len(levels) <= lvl:
                    levels.append([])
                levels[lvl].append((h, span))
                for ch, ln in kids:
                    walk(ch, ln, lvl - 1)
            else:
                if not levels:
                    levels.append([])
                levels[0].append((h, span))
                records.extend(RC.decode_page(data))

        walk(info["top"], info["count"], None)
        ends, acc = [], 0
        for _, ln in levels[0]:
            acc += ln
            ends.append(acc)
        return RC.RTree(info["kind"], info["count"], ends, levels, objects, records)

    def codes(self, sid: bytes, start: int = 0, end: Optional[int] = None) -> bytes:
        info = self.seq_info(sid)
        end = info["n"] if end is None else min(end, info["n"])
        start = max(0, start)
        if start >= end:
            return b""
        if not info["materialized"]:
            rc = self.db.execute("SELECT op, inputs, params FROM receipts WHERE id=?", (info["receipt"],)).fetchone()
            op, inputs, params = rc
            ins = [inputs[i:i + 32] for i in range(0, len(inputs), 32)]
            ins_data = [(self.seq_info(x)["profile"], self.codes(x)) for x in ins]
            _, out = DV.run(op, ins_data, params, resolve_delta=self.delta_edits)
            return out[start:end]
        t = self.skeleton(sid)
        cuts, leaves = t.cuts, t.levels[0]
        out = bytearray()
        j = bisect.bisect_right(cuts, start)
        while j < len(cuts) and (cuts[j - 1] if j else 0) < end:
            s0 = cuts[j - 1] if j else 0
            c = decode_leaf(t.objects[leaves[j][0]])[1]
            out += c[max(start, s0) - s0:min(end, cuts[j]) - s0]
            j += 1
        return bytes(out)

    # ------------------------------------------------------------------ soft masks (leaf-aligned layers)
    def _mask_records(self, mid: bytes, t: T.SeqTree) -> List[bytes]:
        recs = self.load_rtree(mid).records
        if len(recs) != len(t.cuts):
            raise RepoError("soft mask " + hx(mid) + " is not aligned with this sequence")
        return recs

    def mask_runs(self, mid: Optional[bytes], sid) -> List[Tuple[int, int]]:
        """Absolute (start, length) soft-masked runs of a sequence (id or tree)."""
        if mid is None:
            return []
        t = sid if isinstance(sid, T.SeqTree) else self.skeleton(sid)
        return RC.mask_track_runs(t.cuts, self._mask_records(mid, t))

    def put_mask(self, sid, runs: Sequence[Tuple[int, int]]) -> Optional[bytes]:
        """Store the leaf-aligned soft-mask layer of a sequence (id or tree); None if nothing is masked."""
        runs = merge_runs(runs)
        if not runs:
            return None
        t = sid if isinstance(sid, T.SeqTree) else self.skeleton(sid)
        if runs[-1][0] + runs[-1][1] > t.n:
            raise RepoError("soft-mask run beyond the end of the sequence")
        return self.put_rtree(RC.build_rtree(RC.KIND_MASK, RC.mask_track(t.cuts, runs), cache=self.cache))

    def _edit_mask(self, mid: bytes, t_old: T.SeqTree, t_new: T.SeqTree, changes, edits) -> Optional[bytes]:
        """Carry a soft-mask layer through an incremental edit: only the records of re-segmented
        leaves are recomputed (runs lifted through the edits, loose mode), the rest are reused."""
        mrt = self.load_rtree(mid)
        recs = self._mask_records(mid, t_old)
        lf = DL.Lifter(edits)
        oc, nc = t_old.cuts, t_new.cuts
        rec_changes, dj = [], 0

        def leaf_runs(j):
            return RC.parse_mask_record(recs[j], oc[j] - (oc[j - 1] if j else 0))

        for j0, j1, items in changes:
            a_old = oc[j0 - 1] if j0 else 0
            b_old = oc[j1 - 1] if j1 else 0
            jn0 = j0 + dj
            a_new = nc[jn0 - 1] if jn0 else 0
            region_cuts = nc[jn0:jn0 + len(items)]
            b_new = region_cuts[-1] if region_cuts else a_new
            runs: List[List[int]] = []
            s0 = a_old
            for j in range(j0, j1):
                for off, ln in leaf_runs(j):
                    x = s0 + off
                    if runs and runs[-1][1] == x:
                        runs[-1][1] = x + ln
                    else:
                        runs.append([x, x + ln])
                s0 = oc[j]
            # a run that continues into an unchanged neighbour leaf is lifted whole: extend it by
            # one position into that leaf (which holds no edit), lift, then clip to the region
            if runs and j0 > 0 and runs[0][0] == a_old:
                prev = leaf_runs(j0 - 1)
                if prev and prev[-1][0] + prev[-1][1] == a_old - (oc[j0 - 2] if j0 > 1 else 0):
                    runs[0][0] = a_old - 1
            if runs and j1 < len(oc) and runs[-1][1] == b_old:
                nxt = leaf_runs(j1)
                if nxt and nxt[0][0] == 0:
                    runs[-1][1] = b_old + 1
            lifted = []
            for x, y in runs:
                r = lf.interval(x, y, strict=False)
                if r:
                    a, b = max(r[0], a_new), min(r[1], b_new)
                    if a < b:
                        lifted.append((a, b - a))
            rec_changes.append((j0, j1, RC.mask_track(region_cuts, merge_runs(lifted), a_new)))
            dj += len(items) - (j1 - j0)
        mrt2 = RC.edit_rtree(mrt, rec_changes, cache=self.cache)
        if not any(mrt2.records):
            return None
        return self.put_rtree(mrt2)

    def text(self, sid: bytes, start: int = 0, end: Optional[int] = None,
             mask: Optional[bytes] = None) -> str:
        """Letters of a sequence range, soft-masked runs in lowercase."""
        info = self.seq_info(sid)
        end = info["n"] if end is None else min(end, info["n"])
        start = max(0, start)
        s = bytearray(A.render_bytes(self.codes(sid, start, end), info["profile"]))
        if mask is not None and start < end:
            t = self.skeleton(sid)
            recs, cuts = self._mask_records(mask, t), t.cuts
            j = bisect.bisect_right(cuts, start)
            while j < len(cuts) and (cuts[j - 1] if j else 0) < end:
                ls = cuts[j - 1] if j else 0
                for off, ln in RC.parse_mask_record(recs[j], cuts[j] - ls):
                    a, b = max(ls + off, start), min(ls + off + ln, end)
                    if a < b:
                        s[a - start:b - start] = bytes(s[a - start:b - start]).lower()
                j += 1
        return s.decode("ascii")

    # ------------------------------------------------------------------ sequences and assemblies
    def add_codes(self, codes: bytes, profile, mask: Optional[List[Tuple[int, int]]] = None,
                  name: Optional[str] = None) -> dict:
        prof = A.get_profile(profile).id
        t = T.build(codes, prof, self.cache)
        sid = self.put_tree(t, name)
        res = {"id": sid, "n": t.n, "profile": prof, "leaves": len(t.leaves), "depth": t.depth}
        if mask:
            mid = self.put_mask(t, mask)
            vid = view_id(sid, [(RC.KIND_MASK, mid)])
            self.db.execute("INSERT OR IGNORE INTO views VALUES (?,?,?)", (vid, sid, bytes([RC.KIND_MASK]) + mid))
            self.db.commit()
            res.update({"mask_id": mid, "view_id": vid, "mask_runs": len(merge_runs(mask))})
        return res

    def add_text(self, text, profile, name=None) -> dict:
        codes, mask = A.normalize(text, profile)
        return self.add_codes(codes, profile, mask, name)

    def put_assembly(self, entries: Sequence[dict]) -> bytes:
        recs = [RC.assembly_record(e["name"], e["id"], e["n"], e.get("mask")) for e in entries]
        return self.put_rtree(RC.build_rtree(RC.KIND_ASSEMBLY, recs))

    def assembly(self, rid: bytes) -> List[dict]:
        rt = self.load_rtree(rid)
        if rt.kind != RC.KIND_ASSEMBLY:
            raise RepoError("not an assembly")
        out = []
        for r in rt.records:
            name, sid, n, mask = RC.parse_assembly_record(r)
            out.append({"name": name, "id": sid, "n": n, "mask": mask})
        if len({e["name"] for e in out}) != len(out):
            raise RepoError("the assembly repeats a member name, so a name does not name one sequence")
        return out

    def add_fasta(self, path: str, profile) -> dict:
        from .fasta import read_fasta
        entries, out = [], []
        seen = set()
        for name, raw in read_fasta(path):
            if name in seen:
                raise RepoError(f"duplicate sequence name {name!r} in {path}")
            seen.add(name)
            codes, mask = A.normalize(raw, profile)
            r = self.add_codes(codes, profile, mask, name)
            entries.append({"name": name, "id": r["id"], "n": r["n"], "mask": r.get("mask_id")})
            out.append({"name": name, **{k: (hx(v) if isinstance(v, bytes) else v) for k, v in r.items()}})
        aid = self.put_assembly(entries)
        return {"assembly_id": aid, "records": out}

    def _edit_tree(self, sid: bytes, edits: Sequence[DL.Edit], need_leaves: bool = False):
        """(old skeleton, splice result, new skeleton, leaf changes) for a canonical edit script.

        The new tree is built by the splice engine from the seams (it reads the root-to-leaf paths
        at the edits and the leaves it re-cuts, and writes only new objects). Skeletons (the item
        lists of every level, kept in memory for diff, reads and leaf-aligned layers) are derived
        by slicing the old lists around the seams, and only when the old one is at hand or
        `need_leaves` asks for them (a soft-mask layer needs the leaf changes); otherwise the old
        skeleton and the new skeleton and changes are None. A sequence without stored objects
        (a claimed output) is edited through its codes."""
        info = self.seq_info(sid)
        script = [(e.pos, e.dellen, e.ins) for e in edits]
        if not info["materialized"]:
            # A lazy sequence (a claimed derivation) has no stored objects, so the edited tree is
            # stored whole: every object it reaches, not only the new ones, before it is registered
            # as materialized (3.2 review: registering only the new objects left a sequence that a
            # fresh process could not read).
            t = self.skeleton(sid)
            t2, changes = T.edit_many(t, T.range_reader(t, self.leaf_codes(t)), script, self.cache)
            objs = {h: t2.objects[h] for lvl in t2.levels for h, _ in lvl}
            r = SP.SpliceResult(SP.Tree(t2.profile, t2.n, t2.top), objs, t2.depth)
            return t, r, t2, changes
        old = self._skeletons.get(sid)
        if old is None and need_leaves:
            old = self.skeleton(sid)
        tree = SP.Tree(info["profile"], info["n"], info["top"])
        get = old.objects.get if old is not None else self.get        # a skeleton holds the nodes in memory
        r = SP.splice(get, SP.edit_pieces(tree, script), tree.profile, levels=old is not None)
        if old is None:
            return None, r, None, None
        return old, r, self._skeleton_after(old, r), self._leaf_changes(old, r.levels[0])

    def _skeleton_after(self, old: T.SeqTree, r: SP.SpliceResult) -> T.SeqTree:
        """The skeleton of a splice of `old` alone, from the splice's level segments: runs of old
        items are slices of the old lists (C-level copies, no object read from the store), and leaf
        ends after a run are the old ends shifted by one offset."""
        if r.tree.n == 0:
            return T.build(b"", r.tree.profile, self.cache)
        src = SP.Tree(old.profile, old.n, old.top)
        ocuts = old.cuts

        def leaf_index(u: int) -> int:                       # the old leaf that starts at u
            if u == 0:
                return 0
            j = bisect.bisect_left(ocuts, u)
            if j >= len(ocuts) or ocuts[j] != u:
                raise RepoError("a run of reused leaves does not start on a leaf boundary")
            return j + 1

        levels: List[List[Tuple[bytes, int]]] = []
        cuts: List[int] = []
        for lv, segs in enumerate(r.levels):
            items = old.levels[lv] if lv < len(old.levels) else []
            bounds: Optional[List[int]] = None
            out: List[Tuple[bytes, int]] = []
            pos = 0                                          # symbols before the next segment
            for sg in segs:
                if isinstance(sg, list):
                    out.extend(sg)
                    if lv == 0:
                        for _, ln in sg:
                            pos += ln
                            cuts.append(pos)
                    continue
                if sg.tree != src or sg.level != lv:
                    raise RepoError("an edit's splice reused items of another tree")
                if lv == 0:
                    i, j = leaf_index(sg.u), leaf_index(sg.v)
                    out.extend(items[i:j])
                    shift = pos - sg.u
                    tail = ocuts[i:j]
                    cuts.extend(tail if not shift else map(shift.__add__, tail))
                    pos += sg.v - sg.u
                    continue
                if bounds is None:
                    bounds = [0] + list(itertools.accumulate(ln for _, ln in items))
                i, j = bisect.bisect_left(bounds, sg.u), bisect.bisect_left(bounds, sg.v)
                if bounds[i] != sg.u or bounds[j] != sg.v:
                    raise RepoError("a run of reused items does not start and end on item boundaries")
                out.extend(items[i:j])
            levels.append(out)
        if len(levels[-1]) != 1 or levels[-1][0][0] != r.tree.top or not cuts or cuts[-1] != r.tree.n:
            raise RepoError("the spliced levels do not end in the top")
        new = r.objects
        return T.SeqTree(r.tree.profile, r.tree.n, cuts, levels, T.ObjectView(lambda h: new.get(h) or self.get(h)))

    @staticmethod
    def _leaf_changes(old: T.SeqTree, segs) -> List[Tuple[int, int, List[Tuple[bytes, int]]]]:
        """Leaf changes (j0, j1, new items) on the old leaf list, from the splice's level-0 segments."""
        ocuts = old.cuts

        def leaf_index(u: int) -> int:
            return 0 if u == 0 else bisect.bisect_left(ocuts, u) + 1
        changes: List[Tuple[int, int, List[Tuple[bytes, int]]]] = []
        j_old, pending = 0, []
        for sg in segs:
            if isinstance(sg, list):
                pending.extend(sg)
                continue
            i, j = leaf_index(sg.u), leaf_index(sg.v)
            if pending or i != j_old:
                changes.append((j_old, i, pending))
                pending = []
            j_old = j
        if pending or j_old != len(ocuts):
            changes.append((j_old, len(ocuts), pending))
        return changes

    def _store_edit(self, r: SP.SpliceResult, new_sk: Optional[T.SeqTree]) -> bytes:
        sid = self.put_spliced(r)
        if new_sk is not None and self._skeletons.get(sid) is None:
            self._skeletons.put(sid, new_sk)
        return sid

    def edit(self, sid: bytes, edits: Sequence[DL.Edit]) -> bytes:
        """Apply an edit script to a sequence: a splice from the seams, writing only new objects."""
        info = self.seq_info(sid)
        edits = DL.canonicalize(edits, info["n"])
        if not edits:
            return sid
        _, r, new_sk, _ = self._edit_tree(sid, edits)
        return self._store_edit(r, new_sk)

    def put_view(self, sid: bytes, mask: Optional[bytes]) -> bytes:
        """A sequence with its soft-mask layer (the sequence itself when there is no mask)."""
        if mask is None:
            return sid
        vid = view_id(sid, [(RC.KIND_MASK, mask)])
        self.db.execute("INSERT OR IGNORE INTO views VALUES (?,?,?)", (vid, sid, bytes([RC.KIND_MASK]) + mask))
        self.db.commit()
        return vid

    def view_parts(self, vid: bytes) -> Tuple[bytes, Optional[bytes]]:
        r = self.db.execute("SELECT seq, layers FROM views WHERE id=?", (vid,)).fetchone()
        if not r:
            raise RepoError("unknown view " + hx(vid))
        seq, layers = r
        return seq, (layers[1:33] if layers and layers[0] == RC.KIND_MASK else None)

    def edit_view(self, vid: bytes, edits: Sequence[DL.Edit]) -> bytes:
        """Edit the sequence of a view and carry its soft mask along (incrementally)."""
        sid, mask = self.view_parts(vid)
        eds = DL.canonicalize(edits, self.seq_info(sid)["n"])
        if not eds:
            return vid
        t, r, t2, changes = self._edit_tree(sid, eds, need_leaves=mask is not None)
        new = self._store_edit(r, t2)
        if mask is not None:
            mask = self._edit_mask(mask, t, t2, changes, eds)
        return self.put_view(new, mask)

    def edit_assembly(self, rid: bytes, name: str, edits: Sequence[DL.Edit]) -> bytes:
        """Edit one sequence of an assembly. Its soft-mask layer and the assembly record tree are
        updated incrementally: the work is proportional to the change, not to the genome."""
        rt = self.load_rtree(rid)
        if rt.kind != RC.KIND_ASSEMBLY:
            raise RepoError("not an assembly")
        self.assembly(rid)                                # refuses an assembly that repeats a name
        for i, r in enumerate(rt.records):
            nm, sid, n, mask = RC.parse_assembly_record(r)
            if nm != name:
                continue
            eds = DL.canonicalize(edits, n)
            if not eds:
                return rid
            t, r, t2, changes = self._edit_tree(sid, eds, need_leaves=mask is not None)
            new = self._store_edit(r, t2)
            if mask is not None:
                mask = self._edit_mask(mask, t, t2, changes, eds)
            rec = RC.assembly_record(name, new, r.tree.n, mask)
            return self.put_rtree(RC.edit_rtree(rt, [(i, i + 1, [rec])], cache=self.cache))
        raise RepoError(f"no sequence named {name!r}")

    # ------------------------------------------------------------------ diff and merge
    def diff(self, a: bytes, b: bytes) -> List[DL.Edit]:
        """Normalized edit script from a to b. Leaves shared by both versions are skipped without
        being decoded, so the cost follows the size of the change."""
        ia, ib = self.seq_info(a), self.seq_info(b)
        if ia["profile"] != ib["profile"]:
            raise RepoError("cannot diff sequences of different profiles")
        if a == b:
            return []
        ta, tb = self.skeleton(a), self.skeleton(b)
        return DL.diff_trees(ta, T.LazyCodes(ta, self.leaf_codes(ta)), tb, T.LazyCodes(tb, self.leaf_codes(tb)))

    def _render_conflicts(self, conflicts: List[dict], profile: int, name: Optional[str] = None) -> List[dict]:
        out = []
        for c in conflicts:
            d = {"start": c["start"], "end": c["end"]}
            for k in ("base", "ours", "theirs"):
                d[k] = A.render(c[k], profile)
            if "positions" in c:
                d["positions"] = c["positions"]
            if name is not None:
                d["name"] = name
            out.append(d)
        return out

    def merge(self, base: bytes, ours: bytes, theirs: bytes, prefer: Optional[str] = None) -> dict:
        """Three-way merge of sequence versions at symbol resolution (see delta.merge3)."""
        if ours == theirs or theirs == base:
            return {"merged": ours, "conflicts": []}
        if ours == base:
            return {"merged": theirs, "conflicts": []}
        prof = self.seq_info(base)["profile"]
        e1, e2 = self.diff(base, ours), self.diff(base, theirs)
        edits, conflicts = DL.merge3(self.lazy_codes(base), e1, e2, prefer)
        if conflicts:
            return {"merged": None, "conflicts": self._render_conflicts(conflicts, prof)}
        return {"merged": self.edit(base, edits), "conflicts": [], "edits": len(edits)}

    def _entry_merge(self, b: Optional[dict], o: Optional[dict], t: Optional[dict], name: str,
                     prefer: Optional[str]) -> Tuple[Optional[dict], List[dict]]:
        key = lambda e: None if e is None else (e["id"], e.get("mask"))
        if key(o) == key(t):
            return o, []
        if key(o) == key(b):
            return t, []
        if key(t) == key(b):
            return o, []
        if o is not None and t is not None and o["id"] == t["id"]:
            runs = merge_runs(self.mask_runs(o.get("mask"), o["id"]) + self.mask_runs(t.get("mask"), t["id"]))
            return {**o, "mask": self.put_mask(o["id"], runs)}, []
        if b is None or o is None or t is None:
            if prefer in ("ours", "theirs"):
                return (o if prefer == "ours" else t), []
            what = "added on both sides" if b is None else "deleted on one side, changed on the other"
            return None, [{"name": name, "conflict": what}]
        m = self.merge(b["id"], o["id"], t["id"], prefer)
        if m["conflicts"]:
            for c in m["conflicts"]:
                c["name"] = name
            return None, m["conflicts"]
        mid = m["merged"]
        runs = []
        for side in (o, t):
            if side.get("mask"):
                runs += lift_runs(self.mask_runs(side["mask"], side["id"]), self.diff(side["id"], mid))
        return {"name": name, "id": mid, "n": self.seq_info(mid)["n"], "mask": self.put_mask(mid, runs)}, []

    def _as_entries(self, tree: Optional[bytes]) -> Tuple[str, List[dict]]:
        if tree is None:
            return "assembly", []
        kind = self.kind_of(tree)
        if kind == "seq":
            return "seq", [{"name": "", "id": tree, "n": self.seq_info(tree)["n"], "mask": None}]
        if kind == "view":
            seq, layers = self.db.execute("SELECT seq, layers FROM views WHERE id=?", (tree,)).fetchone()
            mask = layers[1:33] if layers and layers[0] == RC.KIND_MASK else None
            return "seq", [{"name": "", "id": seq, "n": self.seq_info(seq)["n"], "mask": mask}]
        if kind == "rtree":
            return "assembly", self.assembly(tree)
        raise RepoError(f"cannot merge objects of kind {kind}")

    def _from_entries(self, kind: str, entries: List[dict]) -> bytes:
        if kind == "seq":
            e = entries[0]
            if not e.get("mask"):
                return e["id"]
            vid = view_id(e["id"], [(RC.KIND_MASK, e["mask"])])
            self.db.execute("INSERT OR IGNORE INTO views VALUES (?,?,?)", (vid, e["id"], bytes([RC.KIND_MASK]) + e["mask"]))
            self.db.commit()
            return vid
        return self.put_assembly(entries)

    def merge_trees(self, base: Optional[bytes], ours: bytes, theirs: bytes,
                    prefer: Optional[str] = None) -> Tuple[Optional[bytes], List[dict]]:
        if ours == theirs or theirs == base:
            return ours, []
        if ours == base:
            return theirs, []
        kb, eb = self._as_entries(base)
        ko, eo = self._as_entries(ours)
        kt, et = self._as_entries(theirs)
        if ko != kt or (base is not None and kb != ko):
            return None, [{"conflict": "trees of different kinds"}]
        if ko == "seq":
            m, c = self._entry_merge(eb[0] if eb else None, eo[0], et[0], "", prefer)
            return (self._from_entries("seq", [m]) if m else None), c
        mb = {e["name"]: e for e in eb}
        mo = {e["name"]: e for e in eo}
        mt = {e["name"]: e for e in et}
        order: List[str] = []
        for lst in (eb, eo, et):
            for e in lst:
                if e["name"] not in order:
                    order.append(e["name"])
        out, conflicts = [], []
        for name in order:
            m, c = self._entry_merge(mb.get(name), mo.get(name), mt.get(name), name, prefer)
            conflicts.extend(c)
            if m is not None:
                out.append({**m, "name": name})
        if conflicts:
            return None, conflicts
        return self._from_entries("assembly", out), []

    def diff_trees(self, a: Optional[bytes], b: bytes, max_edits: int = 1000) -> dict:
        """Per-sequence diff between two trees (sequences, views or assemblies)."""
        ka, ea = self._as_entries(a)
        kb, eb = self._as_entries(b)
        ma = {e["name"]: e for e in ea}
        mb = {e["name"]: e for e in eb}
        out = {"added": [], "removed": [], "changed": []}
        for name, e in mb.items():
            if name not in ma:
                out["added"].append({"name": name, "id": hx(e["id"]), "n": e["n"]})
        for name, e in ma.items():
            if name not in mb:
                out["removed"].append({"name": name, "id": hx(e["id"]), "n": e["n"]})
        for name, e in ma.items():
            f = mb.get(name)
            if f is None or (f["id"] == e["id"] and f.get("mask") == e.get("mask")):
                continue
            prof = self.seq_info(e["id"])["profile"]
            edits = self.diff(e["id"], f["id"])
            sub = sum(1 for x in edits if x.dellen == len(x.ins))
            item = {"name": name, "from": hx(e["id"]), "to": hx(f["id"]), "n_from": e["n"], "n_to": f["n"],
                    "edits": len(edits), "substitution_edits": sub,
                    "inserted": sum(len(x.ins) for x in edits), "deleted": sum(x.dellen for x in edits),
                    "mask_changed": f.get("mask") != e.get("mask")}
            if len(edits) <= max_edits:
                item["edit_script"] = [x.to_json(lambda s: A.render(s, prof)) for x in edits]
            out["changed"].append(item)
        return out

    def liftover(self, a: bytes, b: bytes, intervals: Sequence[Tuple[int, int]], strict: bool = True) -> List[Optional[Tuple[int, int]]]:
        lf = DL.Lifter(self.diff(a, b))
        return [lf.interval(s, e, strict) for s, e in intervals]

    # ------------------------------------------------------------------ derivations
    def delta_edits(self, rid: bytes, family: Optional[str] = None) -> List[DL.Edit]:
        """Edits of a stored delta; with `family`, inserted codes, inline leaves and by-reference
        sequences must belong to that family (the base's)."""
        rt = self.load_rtree(rid)

        def resolve(sid: bytes):
            return A.get_profile(self.seq_info(sid)["profile"]).family, self.codes(sid)
        return DL.from_records(rt.records, resolve=resolve, family=family)

    def derive(self, op: int, inputs: Sequence[bytes], params: bytes, materialize: bool = True) -> dict:
        if op in (DV.OP_SLICE, DV.OP_CONCAT, DV.OP_APPLY) and all(self.seq_info(x)["materialized"] for x in inputs):
            # a piece table: built from the seams by a splice, never from the whole sequences
            _, _, _, pieces = self.derivation_pieces(op, inputs, params)
            r = SP.splice(self.get, pieces, self.seq_info(inputs[0])["profile"])
            prof, n, top, sid = r.tree.profile, r.tree.n, r.tree.top, r.tree.id
            rid = DV.receipt_id(op, inputs, params, sid)
            self.db.execute("INSERT OR IGNORE INTO receipts VALUES (?,?,?,?,?)", (rid, op, b"".join(inputs), params, sid))
            if materialize:
                self.put_spliced(r)
            else:
                self.db.execute("INSERT OR IGNORE INTO seqs VALUES (?,?,?,?,0,?,NULL)", (sid, prof, n, top, rid))
            self.db.commit()
            return {"output": sid, "receipt": rid, "profile": prof, "n": n, "op": DV.OP_NAMES[op]}
        ins = [(self.seq_info(x)["profile"], self.codes(x)) for x in inputs]
        prof, out = DV.run(op, ins, params, resolve_delta=self.delta_edits)
        t = T.build(out, prof, self.cache)
        rid = DV.receipt_id(op, inputs, params, t.id)
        self.db.execute("INSERT OR IGNORE INTO receipts VALUES (?,?,?,?,?)", (rid, op, b"".join(inputs), params, t.id))
        if materialize:
            self.put_tree(t)
        else:
            self.db.execute("INSERT OR IGNORE INTO seqs VALUES (?,?,?,?,0,?,NULL)", (t.id, prof, t.n, t.top, rid))
        self.db.commit()
        return {"output": t.id, "receipt": rid, "profile": prof, "n": t.n, "op": DV.OP_NAMES[op]}

    # ------------------------------------------------------------------ splices and certificates
    def seq_tree(self, sid: bytes) -> SP.Tree:
        """(profile, n, top) of a stored, materialized sequence, for the splice engine."""
        info = self.seq_info(sid)
        if not info["materialized"]:
            raise RepoError("sequence %s has no stored objects (a claimed output)" % hx(sid))
        return SP.Tree(info["profile"], info["n"], info["top"])

    def put_spliced(self, r: SP.SpliceResult) -> bytes:
        """Store a splice's new objects and register its sequence."""
        kinds = {h: (K_NODE if (x[:1] == b"\x01" and K(x) == h) else K_LEAF) for h, x in r.objects.items()}
        self._put_objects(r.objects, kinds)
        t = r.tree
        self.db.execute("INSERT OR IGNORE INTO seqs VALUES (?,?,?,?,1,NULL,NULL)", (t.id, t.profile, t.n, t.top))
        self.db.execute("UPDATE seqs SET materialized=1 WHERE id=?", (t.id,))
        self.db.commit()
        return t.id

    def splice(self, pieces: Sequence[SP.Piece], profile=None, store: bool = True) -> SP.SpliceResult:
        r = SP.splice(self.get, pieces, profile)
        if store:
            self.put_spliced(r)
        return r

    def derivation_pieces(self, op: int, inputs: Sequence[bytes], params: bytes):
        """(input trees, delta records, referenced trees, piece table) of a SLICE, CONCAT or APPLY."""
        trees = [self.seq_tree(x) for x in inputs]
        recs = refs = None
        if op == DV.OP_APPLY:
            if self.kind_of(bytes(params)) != "rtree" or self.rtree_info(bytes(params))["kind"] != RC.KIND_DELTA:
                raise RepoError("apply needs a stored DELTA record tree")
            recs = self.load_rtree(bytes(params)).records
            refs = {}
            for rec in recs:
                body = DL.record_ref(rec)
                if body is not None:
                    refs[body] = self.seq_tree(body)
        try:
            pieces = CE.receipt_pieces(op, trees, params, recs, refs)
        except CE.CertError as e:
            raise RepoError(str(e)) from None
        return trees, recs, refs, pieces

    def certify_receipt(self, rid: bytes) -> dict:
        """A certified receipt for a stored receipt (SPEC §9.1): a splice certificate for SLICE,
        CONCAT and APPLY, range proofs for recomputation otherwise."""
        r = self.receipt(rid)
        op, ins, params = r["op"], r["inputs"], r["params"]
        if op in (DV.OP_SLICE, DV.OP_CONCAT, DV.OP_APPLY):
            trees, recs, refs, _ = self.derivation_pieces(op, ins, params)
            out = None
            info = self.seq_info(r["output"])
            if info["materialized"]:
                out = SP.Tree(info["profile"], info["n"], info["top"])
            return CE.certify_receipt(self.get, op, trees, params, recs, refs, output=out)
        return CE.certify_recompute(self.get, op, [self.seq_tree(x) for x in ins], params)

    def certify_edit(self, base: bytes, edits: Sequence[DL.Edit], target: Optional[bytes] = None) -> dict:
        """A splice certificate that `target` (by default, the result) is `base` with the edits applied."""
        t = self.seq_tree(base)
        eds = DL.canonicalize(edits, t.n)
        pieces = SP.edit_pieces(t, [(e.pos, e.dellen, e.ins) for e in eds])
        if target is None:
            r = SP.splice(self.get, pieces, t.profile)
            return CE.certify(self.get, pieces, r.tree, r.objects)
        return CE.certify(self.get, pieces, self.seq_tree(target))

    def store_script(self, base: bytes, edits: Sequence[DL.Edit]) -> bytes:
        """Store an edit script on `base` as a DELTA record tree (long insertions as sequences)."""
        prof = self.seq_info(base)["profile"]
        reg = lambda codes: self.add_codes(codes, prof)["id"]
        return self.put_rtree(DL.build_delta(DL.canonicalize(edits), A.get_profile(prof).family, by_ref=reg,
                                             cache=self.cache))

    def recorded_script(self, cid: bytes, name: Optional[str], parent_seq: bytes,
                        child_seq: bytes) -> Optional[List[DL.Edit]]:
        """The edit script commit `cid` recorded for sequence `name` (metadata "edit_script"), if it is
        there and turns the parent's sequence into the commit's (checked by an incremental edit).
        Two scripts can produce one sequence (an A inserted before or after AAAA), so only the
        recorded script says which edit was made; a diff can only choose one."""
        rec = (self.commit_info(cid)["meta"] or {}).get("edit_script")
        if not isinstance(rec, dict) or rec.get("member") != name or rec.get("base") != hx(parent_seq):
            return None
        try:
            fam = A.get_profile(self.seq_info(parent_seq)["profile"]).family
            eds = self.delta_edits(bytes.fromhex(str(rec["delta"])[2:]), fam)
            if not eds:
                return None
            _, r, _, _ = self._edit_tree(parent_seq, eds)
        except (RepoError, DL.DeltaError, SP.SpliceError, ValueError, KeyError, TypeError):
            return None
        return eds if r.tree.id == child_seq else None

    def apply_delta(self, base: bytes, edits: Sequence[DL.Edit], materialize: bool = False) -> dict:
        fam = A.get_profile(self.seq_info(base)["profile"]).family
        reg = lambda codes: self.add_codes(codes, self.seq_info(base)["profile"])["id"]
        dt = DL.build_delta(DL.canonicalize(edits), fam, by_ref=reg, cache=self.cache)
        did = self.put_rtree(dt)
        res = self.derive(DV.OP_APPLY, [base], did, materialize)
        res["delta"] = did
        res["delta_records"] = dt.count
        res["delta_bytes"] = sum(len(v) for v in dt.objects.values())
        return res

    def receipt(self, rid: bytes) -> dict:
        r = self.db.execute("SELECT op, inputs, params, output FROM receipts WHERE id=?", (rid,)).fetchone()
        if not r:
            raise RepoError("unknown receipt")
        op, inputs, params, output = r
        return {"op": op, "inputs": [inputs[i:i + 32] for i in range(0, len(inputs), 32)],
                "params": params, "output": output}

    def verify_receipt(self, rid: bytes) -> bool:
        r = self.receipt(rid)
        ins = r["inputs"]
        prof, out = DV.run(r["op"], [(self.seq_info(x)["profile"], self.codes(x)) for x in ins], r["params"],
                           resolve_delta=self.delta_edits)
        return T.build(out, prof, self.cache).id == r["output"] and \
            DV.receipt_id(r["op"], ins, r["params"], r["output"]) == rid

    # ------------------------------------------------------------------ commits and refs
    def commit(self, tree: bytes, message: str = "", parents: Optional[Sequence[bytes]] = None,
               author: bytes = b"\0" * 20, meta: Optional[dict] = None, t: Optional[int] = None) -> bytes:
        parents = list(parents or [])
        if len(parents) > 8:
            raise RepoError("at most 8 parents")
        if len(author) != 20:
            raise RepoError("author is a 20-byte address")
        meta = self.full_meta(message, meta)
        md = meta_digest(meta)
        self.db.execute("INSERT OR IGNORE INTO metas VALUES (?,?)", (md, canonical_json(meta).decode()))
        t = int(_time.time()) if t is None else t
        cid = commit_id(tree, parents, author, t, md)
        self.db.execute("INSERT OR IGNORE INTO commits VALUES (?,?,?,?,?,?,?)",
                        (cid, tree, b"".join(parents), author, t, md, message))
        self.db.commit()
        return cid

    def commit_info(self, cid: bytes) -> dict:
        r = self.db.execute("SELECT tree, parents, author, time, meta, message FROM commits WHERE id=?", (cid,)).fetchone()
        if not r:
            raise RepoError("unknown commit 0x" + cid.hex())
        tree, parents, author, t, md, msg = r
        meta = self.db.execute("SELECT json FROM metas WHERE h=?", (md,)).fetchone()
        return {"commit": cid, "tree": tree, "parents": [parents[i:i + 32] for i in range(0, len(parents), 32)],
                "author": author, "time": t, "meta_digest": md, "message": msg,
                "meta": json.loads(meta[0]) if meta else None}

    def tree_of(self, cid: bytes) -> bytes:
        return self.commit_info(cid)["tree"]

    @staticmethod
    def full_meta(message: str, meta: Optional[dict]) -> dict:
        """The metadata a commit stores: the caller's, plus the message."""
        meta = dict(meta or {})
        if message:
            meta.setdefault("message", message)
        return meta

    def same_write(self, cid: bytes, tree: bytes, parents: Sequence[bytes], author: bytes, message: str,
                   meta: Optional[dict]) -> bool:
        """Whether commit `cid` is this write (same tree, parents, author and metadata; only the time
        may differ), i.e. whether a repeated call already succeeded."""
        r = self.db.execute("SELECT tree, parents, author, meta FROM commits WHERE id=?", (cid,)).fetchone()
        if not r:
            return False
        try:
            md = meta_digest(self.full_meta(message, meta))
        except ValueError:
            return False
        return r[0] == tree and r[1] == b"".join(parents) and r[2] == author and r[3] == md

    def find_write(self, head: Optional[bytes], stop: Optional[bytes], tree: bytes, parents: Sequence[bytes],
                   author: bytes, message: str, meta: Optional[dict], limit: int = 64) -> Optional[bytes]:
        """The commit on `head`'s first-parent chain (newer than `stop`) that is this write, if any.
        Lets a retried call recognize its own earlier success even after others committed on top."""
        cur = head
        for _ in range(limit):
            if cur is None or cur == stop:
                return None
            if self.same_write(cur, tree, parents, author, message, meta):
                return cur
            r = self.db.execute("SELECT parents FROM commits WHERE id=?", (cur,)).fetchone()
            cur = r[0][:32] if r and r[0] else None
        return None

    def set_ref(self, name: str, cid: bytes):
        self.db.execute("INSERT OR REPLACE INTO refs VALUES (?,?)", (name, cid))
        self.db.commit()

    def update_ref(self, name: str, new: bytes, expected: Optional[bytes]) -> None:
        """Compare-and-swap, like the on-chain ref (and git push --force-with-lease): move `name` to
        `new` only if it points at `expected` (None: only if it does not exist). One conditional
        statement, so it is atomic between processes sharing the repository."""
        if expected is None:
            cur = self.db.execute("INSERT OR IGNORE INTO refs VALUES (?,?)", (name, new))
        else:
            cur = self.db.execute("UPDATE refs SET commit_id=? WHERE name=? AND commit_id=?", (new, name, expected))
        swapped = cur.rowcount == 1
        self.db.commit()
        if not swapped:
            raise RepoError(f"ref {name} moved: expected {hx(expected)}, found {hx(self.get_ref(name))}")

    def get_ref(self, name: str) -> Optional[bytes]:
        r = self.db.execute("SELECT commit_id FROM refs WHERE name=?", (name,)).fetchone()
        return r[0] if r else None

    def refs(self) -> Dict[str, bytes]:
        return {n: c for n, c in self.db.execute("SELECT name, commit_id FROM refs ORDER BY name")}

    def head(self) -> str:
        r = self.db.execute("SELECT v FROM config WHERE k='HEAD'").fetchone()
        return r[0] if r else "main"

    def set_head(self, branch: str):
        self.db.execute("INSERT OR REPLACE INTO config VALUES ('HEAD', ?)", (branch,))
        self.db.commit()

    def log(self, start: bytes, limit: int = 50) -> List[dict]:
        out, cur = [], start
        while cur and len(out) < limit:
            try:
                c = self.commit_info(cur)
            except RepoError:
                break
            out.append({"commit": hx(cur), "tree": hx(c["tree"]), "time": c["time"], "message": c["message"],
                        "author": hx(c["author"]), "parents": [hx(p) for p in c["parents"]], "meta": c["meta"]})
            cur = c["parents"][0] if c["parents"] else None
        return out

    def ancestors(self, cid: bytes) -> Dict[bytes, int]:
        """All ancestors (including cid) with their BFS distance."""
        seen = {cid: 0}
        frontier = [cid]
        while frontier:
            nxt = []
            for c in frontier:
                for p in self.commit_info(c)["parents"]:
                    if p not in seen and self.kind_of(p) == "commit":
                        seen[p] = seen[c] + 1
                        nxt.append(p)
            frontier = nxt
        return seen

    def is_ancestor(self, a: bytes, b: bytes) -> bool:
        """Whether commit `a` is `b` or one of its ancestors."""
        seen, frontier = {b}, [b]
        while frontier:
            if a in seen:
                return True
            nxt = []
            for c in frontier:
                for p in self.commit_info(c)["parents"]:
                    if p not in seen and self.kind_of(p) == "commit":
                        seen.add(p)
                        nxt.append(p)
            frontier = nxt
        return a in seen

    def merge_base(self, a: bytes, b: bytes) -> Optional[bytes]:
        """Best common ancestor: a common ancestor that is not an ancestor of another common
        ancestor; ties broken by commit time, then id (deterministic)."""
        aa, ab = self.ancestors(a), self.ancestors(b)
        common = set(aa) & set(ab)
        if not common:
            return None
        best = set(common)
        for c in common:
            for x in self.ancestors(c):
                if x != c:
                    best.discard(x)
        return max(best, key=lambda c: (self.commit_info(c)["time"], c))

    def merge_commits(self, ours: bytes, theirs: bytes, message: str = "merge",
                      author: bytes = b"\0" * 20, prefer: Optional[str] = None,
                      meta: Optional[dict] = None, t: Optional[int] = None) -> dict:
        base = self.merge_base(ours, theirs)
        if base == theirs:
            return {"commit": ours, "fast_forward": False, "up_to_date": True, "conflicts": []}
        if base == ours:
            return {"commit": theirs, "fast_forward": True, "conflicts": []}
        tb = self.tree_of(base) if base else None
        tree, conflicts = self.merge_trees(tb, self.tree_of(ours), self.tree_of(theirs), prefer)
        if conflicts:
            return {"commit": None, "base": hx(base), "conflicts": conflicts}
        m = dict(meta or {})
        m.setdefault("merge_base", hx(base))
        if prefer:
            m.setdefault("strategy", prefer)
        cid = self.commit(tree, message, parents=[ours, theirs], author=author, meta=m, t=t)
        return {"commit": cid, "tree": tree, "base": hx(base), "conflicts": [], "meta": m}

    def commit_fasta(self, path: str, profile, message: str, branch: Optional[str] = None,
                     author: bytes = b"\0" * 20, meta: Optional[dict] = None, t: Optional[int] = None) -> dict:
        """Import a FASTA file as a new commit on a branch (git add -A && git commit)."""
        branch = branch or self.head()
        parent = self.get_ref(branch)
        res = self.add_fasta(path, profile)
        cid = self.commit(res["assembly_id"], message, parents=[parent] if parent else [], author=author,
                          meta=meta, t=t)
        self.update_ref(branch, cid, parent)
        res.update({"commit": cid, "branch": branch, "parent": parent})
        return res

    # ------------------------------------------------------------------ revisions
    def _by_prefix(self, hexstr: str) -> Optional[bytes]:
        hexstr = hexstr.lower()
        if hexstr.startswith("0x"):
            hexstr = hexstr[2:]
        if len(hexstr) < 6 or any(c not in "0123456789abcdef" for c in hexstr):
            return None
        if len(hexstr) == 64:
            return bytes.fromhex(hexstr)
        lo = bytes.fromhex((hexstr + "0" * (64 - len(hexstr))))
        hi = bytes.fromhex((hexstr + "f" * (64 - len(hexstr))))
        found = set()
        for table in ("seqs", "rtrees", "commits", "views", "receipts"):     # index range scan
            for (h,) in self.db.execute(f"SELECT id FROM {table} WHERE id BETWEEN ? AND ? LIMIT 2", (lo, hi)):
                found.add(h)
        if len(found) > 1:
            raise RepoError(f"ambiguous prefix {hexstr}")
        return found.pop() if found else None

    def resolve(self, spec: str) -> bytes:
        """Resolve a revision: ref | hex prefix | sequence name, with ~N / ^N suffixes, and
        REV:NAME for one sequence of an assembly tree."""
        rev, sep, name = spec.partition(":")
        m = _REV.match(rev)
        root, ops = m.group(1), m.group(2)
        if root in ("", "HEAD"):
            root = self.head()
        h = self.get_ref(root)
        if h is None:
            h = self._by_prefix(root)
        if h is None:
            rows = self.db.execute("SELECT id FROM seqs WHERE name=?", (root,)).fetchall()
            if len(rows) == 1:
                h = rows[0][0]
            elif len(rows) > 1:
                raise RepoError(f"name {root!r} is ambiguous; use an id")
        if h is None:
            raise RepoError(f"unknown revision {root!r}")
        for op, num in re.findall(r"([~^])(\d*)", ops):
            k = int(num) if num else 1
            if op == "~":
                for _ in range(k):
                    ps = self.commit_info(h)["parents"]
                    if not ps:
                        raise RepoError(f"{spec}: no parent")
                    h = ps[0]
            else:
                ps = self.commit_info(h)["parents"]
                if k == 0:
                    continue
                if k > len(ps):
                    raise RepoError(f"{spec}: no parent {k}")
                h = ps[k - 1]
        if sep:
            tree = self.tree_of(h) if self.kind_of(h) == "commit" else h
            for e in self.assembly(tree):
                if e["name"] == name:
                    return e["id"]
            raise RepoError(f"{spec}: no sequence named {name!r}")
        return h

    def resolve_seq(self, spec: str) -> bytes:
        """Resolve to a sequence id (a commit or view resolves to its single sequence)."""
        h = self.resolve(spec)
        kind = self.kind_of(h)
        if kind == "commit":
            h = self.tree_of(h)
            kind = self.kind_of(h)
        if kind == "view":
            return self.db.execute("SELECT seq FROM views WHERE id=?", (h,)).fetchone()[0]
        if kind == "seq":
            return h
        raise RepoError(f"{spec} is a {kind}, not a sequence (use REV:NAME for an assembly member)")

    def resolve_masked(self, spec: str) -> Tuple[bytes, Optional[bytes]]:
        """(sequence id, soft-mask rtree id or None) for REV, REV:NAME, a view or a commit."""
        rev, sep, name = spec.partition(":")
        if sep:
            tree = self.resolve_tree(rev)
            for e in self.assembly(tree):
                if e["name"] == name:
                    return e["id"], e.get("mask")
            raise RepoError(f"{spec}: no sequence named {name!r}")
        h = self.resolve(spec)
        if self.kind_of(h) == "commit":
            h = self.tree_of(h)
        kind = self.kind_of(h)
        if kind == "view":
            seq, layers = self.db.execute("SELECT seq, layers FROM views WHERE id=?", (h,)).fetchone()
            return seq, (layers[1:33] if layers and layers[0] == RC.KIND_MASK else None)
        if kind == "seq":
            return h, None
        raise RepoError(f"{spec} is a {kind}, not a sequence (use REV:NAME for an assembly member)")

    def resolve_tree(self, spec: str) -> bytes:
        h = self.resolve(spec)
        return self.tree_of(h) if self.kind_of(h) == "commit" else h

    # ------------------------------------------------------------------ blame and search
    def member_seq(self, tree: bytes, name: Optional[str]) -> Optional[bytes]:
        """Sequence id of `name` in a tree (the tree's only sequence when name is None)."""
        kind, entries = self._as_entries(tree)
        if kind == "seq":
            return entries[0]["id"]
        for e in entries:
            if e["name"] == name:
                return e["id"]
        return None

    def blame(self, commit: bytes, name: Optional[str], start: int, end: int,
              max_commits: int = 10_000) -> List[Tuple[int, int, bytes]]:
        """Which commit last changed each symbol of [start, end) of a sequence at `commit`.

        Walks first-parent history (like `git blame --first-parent`): at every commit that changed
        the sequence, the symbols it inserted or substituted are attributed to it and the others are
        mapped back to the parent's coordinates through the edit script the commit recorded (commits
        made by `edit` bind it), or else through the exact diff, which picks one of the scripts that
        explain the change. Returns (start, end, commit) segments in the coordinates of `commit`,
        sorted and merged."""
        cur_c = commit
        cur_s = self.member_seq(self.tree_of(cur_c), name)
        if cur_s is None:
            raise RepoError(f"no sequence {name!r} in commit {hx(commit)}")
        n = self.seq_info(cur_s)["n"]
        start, end = max(0, start), min(end, n)
        pending = [(start, end, start)] if start < end else []      # (a, b) here, origin of a
        out: List[Tuple[int, int, bytes]] = []
        steps = 0
        while pending:
            parents = self.commit_info(cur_c)["parents"]
            p_s = self.member_seq(self.tree_of(parents[0]), name) if parents and steps < max_commits else None
            if p_s is None:                       # introduced here (root, newly added, or limit)
                out.extend((o, o + b - a, cur_c) for a, b, o in pending)
                break
            if p_s != cur_s:
                script = self.recorded_script(cur_c, name, p_s, cur_s)
                eds = script if script is not None else self.diff(p_s, cur_s)
                cm = T.ChangeMap([(e.pos, e.pos + e.dellen, len(e.ins)) for e in eds])
                nxt = []
                for a, b, o in pending:
                    x = a
                    while x < b:
                        k, off, old = cm.locate(x)
                        if off is not None:                       # written by this commit
                            y = min(b, cm.ne[k])
                            out.append((o + x - a, o + y - a, cur_c))
                        else:                                     # unchanged: map to the parent
                            y = min(b, cm.ns[k]) if k < len(cm.ns) else b
                            nxt.append((old, old + y - x, o + x - a))
                        x = y
                pending = nxt
                cur_s = p_s
            cur_c = parents[0]
            steps += 1
        out.sort()
        merged: List[Tuple[int, int, bytes]] = []
        for a, b, c in out:
            if merged and merged[-1][1] == a and merged[-1][2] == c:
                merged[-1] = (merged[-1][0], b, c)
            else:
                merged.append((a, b, c))
        return merged

    def search(self, sid: bytes, pattern: bytes, start: int = 0, end: Optional[int] = None,
               both_strands: bool = True, max_hits: int = 1000) -> List[Tuple[int, str]]:
        """Occurrences of a pattern (codes) in [start, end): (position, strand) with overlaps.
        Nucleotides: a pattern code matches a sequence code that is a non-empty subset of it, so
        IUPAC R matches A, G or R and N matches any base (a sequence N matches only N). Proteins: X
        matches any residue, B matches D/N/B, Z matches E/Q/Z, J matches I/L/J. Text: exact."""
        info = self.seq_info(sid)
        prof = A.get_profile(info["profile"])
        if not pattern:
            raise RepoError("empty pattern")
        codes = self.codes(sid, start, end)

        def cls(c: int) -> bytes:
            if prof.family == A.FAMILY_NUC:
                allowed = [x for x in range(1, 16) if x & ~c == 0] if c else [0]
            elif prof.family == A.FAMILY_AA:
                groups = {26: list(range(1, 27)), 21: [3, 12, 21], 22: [4, 14, 22], 23: [8, 10, 23]}
                allowed = groups.get(c, [c])
            else:
                allowed = [c]
            return b"[" + b"".join(re.escape(bytes([x])) for x in allowed) + b"]"

        def scan(pat: bytes, strand: str):
            rx = re.compile(b"(?=(" + b"".join(cls(c) for c in pat) + b"))", re.DOTALL)
            for m in rx.finditer(codes):
                yield start + m.start(), strand

        hits = list(itertools.islice(scan(pattern, "+"), max_hits))
        if both_strands and prof.family == A.FAMILY_NUC:
            rc = DV.revcomp(pattern)
            if rc != pattern:
                hits += list(itertools.islice(scan(rc, "-"), max_hits))
            hits.sort()
        return hits[:max_hits]

    # ------------------------------------------------------------------ proofs, aliases, export
    def prove(self, sid: bytes, start: int, end: int) -> dict:
        return P.prove(self.load_tree(sid), start, end)

    def aliases(self, sid: bytes) -> dict:
        info = self.seq_info(sid)
        refget, md5 = IO.refget_and_md5(self.codes(sid), info["profile"])
        return {"gsq": hx(sid), "refget": refget, "md5": md5, "length": info["n"],
                "profile": A.get_profile(info["profile"]).name}

    def seqcol(self, tree: bytes) -> dict:
        """GA4GH sequence-collection digests of an assembly (or of one sequence as a collection of
        one, named ""): names, lengths and refget ids of its members, in order."""
        kind, entries = self._as_entries(tree)
        names, lengths, seqs = [], [], []
        for e in entries:
            info = self.seq_info(e["id"])
            rid = IO.refget_id(self.codes(e["id"]), info["profile"])
            if rid is None:
                raise RepoError("member %r has no refget digest (letters outside A-Z)" % e["name"])
            names.append(e["name"])
            lengths.append(info["n"])
            seqs.append(rid)
        out = IO.seqcol_digests(names, lengths, seqs)
        out.update({"tree": hx(tree), "names": names, "lengths": lengths, "sequences": seqs})
        return out

    def export_fasta(self, tree: bytes, width: int = 60, soft_mask: bool = True) -> str:
        kind, entries = self._as_entries(tree)
        lines = []
        for e in entries:
            lines.append(">" + (e["name"] or "0x" + e["id"].hex()))
            s = self.text(e["id"], mask=e.get("mask") if soft_mask else None)
            lines.extend(s[i:i + width] for i in range(0, len(s), width))
        return "\n".join(lines) + "\n"
