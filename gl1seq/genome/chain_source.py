"""The genome contracts read over JSON-RPC, as a source of objects and entries (no dependencies).

    chain = Chain(url, registry)          chain id, block, the store's address
    chain.assemblies(), chain.genomes()   the registry's entries (the pack header's fields)
    chain.sequences_of(ids)               {id: (profile, n, top)} of registered sequences
    chain.fetch(ids)                      {id: (bytes, word)}: objects and their store words, batched
    ChainPack(chain)                      what gl1seq.genome.reader.Genomes reads: `header` and `get`

Every object is checked against its id by the reader (reader.checked) or the mirror (mirror.py);
the node is trusted for nothing but availability. JSON-RPC calls go in batches of up to 8 per HTTP
request, getMany and infoMany calls of up to 48 objects each (what the browser sends too).
"""
from __future__ import annotations

import json
import threading
import urllib.request
from typing import Dict, Iterable, List, Optional, Sequence, Tuple

from . import onchain as OC

ZERO32 = bytes(32)


class ChainError(RuntimeError):
    pass


def _word(b: bytes, i: int) -> int:
    return int.from_bytes(b[32 * i:32 * i + 32], "big")


def _string_at(b: bytes, base: int) -> str:
    n = int.from_bytes(b[base:base + 32], "big")
    return b[base + 32:base + 32 + n].decode("utf-8")


def _entry_at(b: bytes, t: int, assembly: bool) -> dict:
    """An Assembly or a Genome tuple whose head starts at byte t (its strings' offsets are from t)."""
    w = lambda k: b[t + 32 * k:t + 32 * k + 32]
    if assembly:
        return {"id": "0x" + w(0).hex(), "top": "0x" + w(1).hex(), "count": int.from_bytes(w(2), "big"),
                "layers_top": "0x" + w(3).hex(), "layers_count": int.from_bytes(w(4), "big"), "curator": "0x" + w(5)[12:].hex(),
                "time": int.from_bytes(w(6), "big"), "status": int.from_bytes(w(7), "big"),
                "name": _string_at(b, t + int.from_bytes(w(8), "big")), "meta": _string_at(b, t + int.from_bytes(w(9), "big"))}
    return {"id": "0x" + w(0).hex(), "assembly_id": "0x" + w(1).hex(), "top": "0x" + w(2).hex(), "count": int.from_bytes(w(3), "big"),
            "curator": "0x" + w(4)[12:].hex(), "time": int.from_bytes(w(5), "big"), "status": int.from_bytes(w(6), "big"),
            "name": _string_at(b, t + int.from_bytes(w(7), "big")), "meta": _string_at(b, t + int.from_bytes(w(8), "big"))}


def _entries(b: bytes, assembly: bool) -> List[dict]:
    off = _word(b, 0)
    n = int.from_bytes(b[off:off + 32], "big")
    return [_entry_at(b, off + 32 + int.from_bytes(b[off + 32 + 32 * i:off + 64 + 32 * i], "big"), assembly) for i in range(n)]


def _bytes_array(b: bytes) -> List[bytes]:
    off = _word(b, 0)
    n = int.from_bytes(b[off:off + 32], "big")
    base = off + 32
    out = []
    for i in range(n):
        o = base + int.from_bytes(b[base + 32 * i:base + 32 * i + 32], "big")
        ln = int.from_bytes(b[o:o + 32], "big")
        out.append(bytes(b[o + 32:o + 32 + ln]))
    return out


def _uint_array(b: bytes) -> List[int]:
    off = _word(b, 0) // 32
    n = _word(b, off)
    return [_word(b, off + 1 + i) for i in range(n)]


def _seq_array(b: bytes) -> List[Tuple[int, int, bytes]]:
    off = _word(b, 0) // 32
    n = _word(b, off)
    return [(_word(b, off + 1 + 3 * i), _word(b, off + 2 + 3 * i), bytes(b[32 * (off + 3 + 3 * i):32 * (off + 4 + 3 * i)])) for i in range(n)]


class Chain:
    """A registry and its store over JSON-RPC."""

    BATCH = 8           # JSON-RPC calls per HTTP request (as the browser's chain source sends them)
    PER_CALL = 48       # objects per getMany / infoMany: a response of a few megabytes at most

    def __init__(self, url: str, registry: str, timeout: float = 120):
        self.url, self.timeout = url, timeout
        self.registry = registry.lower()
        self._id = 0
        self._lock = threading.Lock()
        self.chain_id = int(self.rpc("eth_chainId"), 16)
        self.block = int(self.rpc("eth_blockNumber"), 16)
        blk = self.rpc("eth_getBlockByNumber", hex(self.block), False) or {}
        self.block_hash = blk.get("hash")
        self.store = "0x" + self.call(self.registry, OC.calldata("store()"))[12:32].hex()
        if self.store == "0x" + "00" * 20:
            raise ChainError("%s answers no store(): not a genome registry" % self.registry)

    # --------------------------------------------------------------------------- JSON-RPC
    def _post(self, body):
        req = urllib.request.Request(self.url, json.dumps(body).encode(), {"Content-Type": "application/json"})
        with urllib.request.urlopen(req, timeout=self.timeout) as r:
            return json.loads(r.read())

    def rpc(self, method: str, *params):
        with self._lock:
            self._id += 1
            i = self._id
        res = self._post({"jsonrpc": "2.0", "id": i, "method": method, "params": list(params)})
        if "error" in res:
            raise ChainError("%s: %s" % (method, res["error"].get("message", res["error"])))
        return res["result"]

    def batch(self, calls: Sequence[Tuple[str, list]]) -> list:
        """[(method, params)] -> results, BATCH calls per HTTP request."""
        out = []
        for k in range(0, len(calls), self.BATCH):
            part = calls[k:k + self.BATCH]
            with self._lock:
                ids = list(range(self._id + 1, self._id + 1 + len(part)))
                self._id += len(part)
            body = [{"jsonrpc": "2.0", "id": i, "method": m, "params": p} for i, (m, p) in zip(ids, part)]
            res = self._post(body)
            if not isinstance(res, list):
                res = [res]
            by = {r.get("id"): r for r in res}
            for i, (m, _) in zip(ids, part):
                r = by.get(i)
                if r is None:
                    raise ChainError("no answer to %s" % m)
                if "error" in r:
                    raise ChainError("%s: %s" % (m, r["error"].get("message", r["error"])))
                out.append(r["result"])
        return out

    def call(self, to: str, data: bytes) -> bytes:
        return bytes.fromhex(self.rpc("eth_call", {"to": to, "data": "0x" + data.hex()}, "latest")[2:])

    def calls(self, items: Sequence[Tuple[str, bytes]]) -> List[bytes]:
        res = self.batch([("eth_call", [{"to": to, "data": "0x" + d.hex()}, "latest"]) for to, d in items])
        return [bytes.fromhex(r[2:]) for r in res]

    # --------------------------------------------------------------------------- the registry
    def _pages(self, kind: str, assembly: bool) -> List[dict]:
        n = _word(self.call(self.registry, OC.calldata(kind + "Count()")), 0)
        out: List[dict] = []
        sig = "assembliesPage(uint256,uint256)" if assembly else "genomesPage(uint256,uint256)"
        for i in range(0, n, 50):
            out += _entries(self.call(self.registry, OC.calldata(sig, i, 50)), assembly)
        return out

    def assemblies(self) -> List[dict]:
        return self._pages("assembly", True)

    def genomes(self) -> List[dict]:
        return self._pages("genome", False)

    def sequences_of(self, ids: Iterable[bytes]) -> Dict[bytes, Tuple[int, int, bytes]]:
        ids = list(dict.fromkeys(ids))
        out: Dict[bytes, Tuple[int, int, bytes]] = {}
        chunks = [ids[i:i + 200] for i in range(0, len(ids), 200)]
        res = self.calls([(self.registry, OC.calldata("sequencesOf(bytes32[])", c)) for c in chunks])
        for c, r in zip(chunks, res):
            for sid, (p, n, top) in zip(c, _seq_array(r)):
                if top != ZERO32:
                    out[sid] = (p, n, top)
        return out

    def counts(self) -> Tuple[int, int]:
        """The store's objectCount and storedBytes."""
        a, b = self.calls([(self.store, OC.calldata("objectCount()")), (self.store, OC.calldata("storedBytes()"))])
        return _word(a, 0), _word(b, 0)

    # --------------------------------------------------------------------------- objects
    def fetch(self, ids: Sequence[bytes]) -> Dict[bytes, Tuple[bytes, int]]:
        """Objects and their store words (data contract | length << 160 | level << 224 | family << 232);
        an absent object comes back as (b"", 0)."""
        ids = list(dict.fromkeys(ids))
        chunks = [ids[i:i + self.PER_CALL] for i in range(0, len(ids), self.PER_CALL)]
        items = []
        for c in chunks:
            items.append((self.store, OC.calldata("getMany(bytes32[])", c)))
            items.append((self.store, OC.calldata("infoMany(bytes32[])", c)))
        res = self.calls(items)
        out: Dict[bytes, Tuple[bytes, int]] = {}
        for k, c in enumerate(chunks):
            datas, words = _bytes_array(res[2 * k]), _uint_array(res[2 * k + 1])
            if len(datas) != len(c) or len(words) != len(c):
                raise ChainError("getMany / infoMany answered %d / %d objects for %d" % (len(datas), len(words), len(c)))
            for oid, d, w in zip(c, datas, words):
                out[oid] = (d, w)
        return out


def word_fields(w: int) -> Tuple[int, int, int]:
    """(length, level, family) of a store word."""
    return (w >> 160) & ((1 << 64) - 1), (w >> 224) & 0xFF, (w >> 232) & 0xFF


class ChainPack:
    """The registry and store as gl1seq.genome.reader.Genomes reads a pack: `header` (assemblies,
    genomes, the sequences of the first assembly) and `get(oid)`. Objects are fetched one at a time
    as the reader asks (and kept); `sequence_of` resolves a sequence a delta inserts by reference."""

    def __init__(self, chain: Chain, assembly: Optional[str] = None):
        from ..records import parse_assembly_record
        from .reader import checked, records
        self.chain = chain
        self._objs: Dict[bytes, bytes] = {}
        self._lock = threading.Lock()
        asms = chain.assemblies()
        if not asms:
            raise ChainError("the registry holds no assembly")
        if assembly:
            pick = [a for a in asms if a["name"] == assembly or a["id"].lower() == assembly.lower()]
            if not pick:
                raise ChainError("no assembly %r (the registry holds %s)" % (assembly, ", ".join(a["name"] for a in asms)))
            asms = pick + [a for a in asms if a not in pick]
        a = asms[0]
        get = checked(lambda oid: self.get(oid))
        members = [parse_assembly_record(r)[1] for r in records(get, bytes.fromhex(a["top"][2:]), a["count"])]
        seqs = chain.sequences_of(members)
        self.header = {"assemblies": asms, "genomes": [g for g in chain.genomes() if g["assembly_id"].lower() == a["id"].lower()],
                       "sequences": [["0x" + sid.hex(), p, n, "0x" + top.hex()] for sid, (p, n, top) in seqs.items()],
                       "chain": {"chain_id": chain.chain_id, "block": chain.block, "store": chain.store, "registry": chain.registry}}

    def get(self, oid: bytes, verify: bool = False) -> Optional[bytes]:
        with self._lock:
            b = self._objs.get(oid)
        if b is None:
            d, w = self.chain.fetch([oid])[oid]
            if not w:
                return None
            b = d
            with self._lock:
                self._objs[oid] = b
        return b

    def prefetch(self, ids: Sequence[bytes]) -> None:
        want = [i for i in ids if i not in self._objs]
        if want:
            got = self.chain.fetch(want)
            with self._lock:
                for oid, (d, w) in got.items():
                    if w:
                        self._objs[oid] = d

    def sequence_of(self, sid: bytes) -> Optional[Tuple[int, int, bytes]]:
        return self.chain.sequences_of([sid]).get(sid)
