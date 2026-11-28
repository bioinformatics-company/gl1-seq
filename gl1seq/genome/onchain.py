"""The genome contracts, mirrored in Python: what every call writes, word for word.

`Store` and `Registry` apply the same checks in the same order as genome/contracts/GenomeStore.sol
and GenomeRegistry.sol and keep the same state: each object's word (data contract | length |
level | family) in the slot Solidity gives `obj[id]`, the data contract's address (CREATE2, salt =
id) and code (SPEC §12 loader + bytes), the counters, the registry's entries, and the events. A
call that the contract would revert raises `Revert` with the contract's error name and arguments.

`plan` turns a set of objects and registry entries into the transactions to send, with their
calldata (ABI-encoded here, without third-party code) and a gas estimate; `LocalChain` runs a plan
on the two models. tests/test_genome_evm.py runs the same plan on the compiled contracts in revm
and compares the raw storage, codes, views and events with these models.
"""
from __future__ import annotations

import json
from dataclasses import dataclass, field
from typing import Dict, Iterable, List, Optional, Sequence, Tuple

from ..hashing import K

FAM_NUC, FAM_AA, FAM_BYTE, FAM_REC = 1, 2, 3, 16
MAX_LEAF, MAX_PAGE, MAX_NODE = 16389, 12418, 2563
LOADER_TAIL = bytes.fromhex("80600c6000396000f3")
KIND_ASSEMBLY, KIND_DELTA, KIND_LIST = 1, 5, 6
ACTIVE, WITHDRAWN, SUPERSEDED = 0, 1, 2
# storage slots, in declaration order (constants take none)
STORE_SLOT_OBJ, STORE_SLOT_COUNT, STORE_SLOT_BYTES = 0, 1, 2


class Revert(Exception):
    """A call the contract reverts: the custom error's name and arguments."""

    def __init__(self, name: str, *args):
        super().__init__("%s(%s)" % (name, ", ".join(a.hex() if isinstance(a, bytes) else str(a) for a in args)))
        self.name, self.args_ = name, args


def family_of(profile: int) -> int:
    return {1: FAM_NUC, 2: FAM_NUC, 3: FAM_AA, 4: FAM_BYTE}.get(profile, 0)


# ----------------------------------------------------------------------------- data contracts
def loader(n: int) -> bytes:
    """SPEC §12: PUSH2 n, DUP1, PUSH1 12, PUSH1 0, CODECOPY, PUSH1 0, RETURN."""
    return b"\x61" + n.to_bytes(2, "big") + LOADER_TAIL


def runtime_code(data: bytes) -> bytes:
    return loader(len(data)) + data


def init_code(data: bytes) -> bytes:
    rt = runtime_code(data)
    return loader(len(rt)) + rt


def create2_address(deployer: bytes, salt: bytes, init: bytes) -> bytes:
    return K(b"\xff" + deployer + salt + K(init))[12:]


def create_address(sender: bytes, nonce: int) -> bytes:
    """CREATE: K(rlp([sender, nonce]))[12:] (the store and registry deployments)."""
    def rlp_int(x: int) -> bytes:
        if x == 0:
            return b"\x80"
        b = x.to_bytes((x.bit_length() + 7) // 8, "big")
        return b if len(b) == 1 and b[0] < 0x80 else bytes([0x80 + len(b)]) + b
    payload = bytes([0x80 + 20]) + sender + rlp_int(nonce)
    return K(bytes([0xc0 + len(payload)]) + payload)[12:]


def mapping_slot(key: bytes, slot: int) -> int:
    """The storage slot Solidity gives mapping(bytes32 => ...)[key] declared at `slot`."""
    return int.from_bytes(K(key + slot.to_bytes(32, "big")), "big")


# ----------------------------------------------------------------------------- object framing
def leaf_frame(x: bytes) -> Tuple[int, int, bool]:
    """GenomeStore._leafFrame: (length, family, ok)."""
    n = len(x)
    if n < 5 or n > MAX_LEAF:
        return 0, 0, False
    tag, ln = x[0], int.from_bytes(x[1:5], "big")
    if tag == 1:
        if n < 7:
            return 0, 0, False
        r = int.from_bytes(x[5:7], "big")
        return ln, FAM_NUC, ln <= 16384 and n == 7 + (ln + 3) // 4 + 5 * r
    if tag == 2:
        return ln, FAM_NUC, ln <= 16384 and n == 5 + (ln + 1) // 2
    if tag == 3:
        return ln, FAM_AA, ln <= 8192 and n == 5 + (5 * ln + 7) // 8
    if tag == 4:
        return ln, FAM_BYTE, ln <= 16384 and n == 5 + ln
    return 0, 0, False


def page_frame(x: bytes) -> Tuple[int, bool]:
    """GenomeStore._pageFrame: (count, ok)."""
    n = len(x)
    if n < 3 or n > MAX_PAGE or x[0] != 0x10:
        return 0, False
    count = int.from_bytes(x[1:3], "big")
    if count > 64:
        return 0, False
    o = 3
    for _ in range(count):
        if o + 2 > n:
            return 0, False
        ln = int.from_bytes(x[o:o + 2], "big")
        if ln > 4096:
            return 0, False
        o += 2 + ln
    return count, o == n


def leaf_id(x: bytes) -> bytes:
    return K(b"\x00" + x)


page_id = leaf_id


def node_id(x: bytes) -> bytes:
    return K(x)


# ----------------------------------------------------------------------------- the store
@dataclass
class Event:
    contract: str
    name: str
    args: tuple


class Store:
    """GenomeStore at `address` (20 bytes)."""

    def __init__(self, address: bytes):
        self.address = address
        self.obj: Dict[bytes, int] = {}
        self.code: Dict[bytes, bytes] = {}          # data contract address -> runtime code (or its K)
        self.keep_code = True                       # False: keep K(code) only (whole genomes)
        self.keep_events = True                     # 5.11.19: False keeps no Stored events (whole genomes)
        self.object_count = 0
        self.stored_bytes = 0
        self.events: List[Event] = []

    # writes ------------------------------------------------------------------
    def _deploy(self, oid: bytes, x: bytes) -> bytes:
        a = create2_address(self.address, oid, init_code(x))
        if a in self.code:
            raise Revert("CreateFailed", oid)
        rt = runtime_code(x)
        self.code[a] = rt if self.keep_code else K(rt)
        return a

    def _record(self, oid: bytes, a: bytes, length: int, level: int, fam: int, size: int) -> None:
        self.obj[oid] = int.from_bytes(a, "big") | (length << 160) | (level << 224) | (fam << 232)
        if self.keep_events:
            self.events.append(Event("store", "Stored", (oid, level, fam, length, size)))

    def _count(self, added: int, nbytes: int) -> None:
        self.object_count += added
        self.stored_bytes += nbytes

    def put_leaves(self, leaves: Sequence[bytes]) -> int:
        staged, seen = [], set()
        for i, x in enumerate(leaves):
            ln, fam, ok = leaf_frame(x)
            if not ok:
                raise Revert("BadLeaf", i)
            oid = leaf_id(x)
            if oid in self.obj or oid in seen:
                continue
            seen.add(oid)
            staged.append((oid, x, ln, fam))
        return self._commit(staged, 0)

    def put_pages(self, pages: Sequence[bytes]) -> int:
        staged, seen = [], set()
        for i, x in enumerate(pages):
            count, ok = page_frame(x)
            if not ok:
                raise Revert("BadPage", i)
            oid = page_id(x)
            if oid in self.obj or oid in seen:
                continue
            seen.add(oid)
            staged.append((oid, x, count, FAM_REC))
        return self._commit(staged, 0)

    def put_nodes(self, nodes: Sequence[bytes]) -> int:
        """Children may be earlier nodes of the same call (bottom-up), as in the contract. 5.11.19: a
        call that reverts takes back what it wrote (the objects it added), not a copy of the store."""
        added_ids: List[bytes] = []
        counters = (self.object_count, self.stored_bytes, len(self.events))
        try:
            added = nb = 0
            for i, x in enumerate(nodes):
                n = len(x)
                if n < 43 or n > MAX_NODE or x[0] != 0x01:
                    raise Revert("BadNode", i, (1 << 256) - 1)
                level, m = x[1], x[2]
                if level == 0 or m == 0 or m > 64 or n != 3 + 40 * m:
                    raise Revert("BadNode", i, (1 << 256) - 1)
                oid = node_id(x)
                if oid in self.obj:
                    continue
                total, fam = 0, 0
                for j in range(m):
                    o = 3 + 40 * j
                    ln = int.from_bytes(x[o:o + 8], "big")
                    w = self.obj.get(x[o + 8:o + 40], 0)
                    if w == 0 or ln == 0 or (w >> 160) & ((1 << 64) - 1) != ln or ((w >> 224) & 0xFF) + 1 != level:
                        raise Revert("BadNode", i, j)
                    f = (w >> 232) & 0xFF
                    if j == 0:
                        fam = f
                    elif f != fam:
                        raise Revert("BadNode", i, j)
                    total += ln
                if total >= 1 << 64:
                    raise Revert("BadNode", i, (1 << 256) - 1)
                self._record(oid, self._deploy(oid, x), total, level, fam, n)
                added_ids.append(oid)
                added += 1
                nb += n
            self._count(added, nb)
            return added
        except Revert:
            for oid in added_ids:
                w = self.obj.pop(oid)
                self.code.pop((w & ((1 << 160) - 1)).to_bytes(20, "big"), None)
            self.object_count, self.stored_bytes = counters[0], counters[1]
            del self.events[counters[2]:]
            raise

    def _commit(self, staged, level: int) -> int:
        nb = 0
        for oid, x, length, fam in staged:
            self._record(oid, self._deploy(oid, x), length, level, fam, len(x))
            nb += len(x)
        self._count(len(staged), nb)
        return len(staged)

    # reads -------------------------------------------------------------------
    def info(self, oid: bytes) -> Tuple[bytes, int, int, int]:
        w = self.obj.get(oid, 0)
        return ((w & ((1 << 160) - 1)).to_bytes(20, "big"), (w >> 160) & ((1 << 64) - 1), (w >> 224) & 0xFF, (w >> 232) & 0xFF)

    def get(self, oid: bytes) -> bytes:
        if not self.keep_code:
            raise ValueError("this store model keeps code hashes only")
        w = self.obj.get(oid, 0)
        return b"" if w == 0 else self.code[(w & ((1 << 160) - 1)).to_bytes(20, "big")][12:]

    def seq_id(self, profile: int, top: bytes) -> bytes:
        w = self.obj.get(top, 0)
        if w == 0:
            raise Revert("NotStored", top)
        if (w >> 232) & 0xFF != family_of(profile):
            raise Revert("WrongFamily", top)
        return K(bytes([0x02, profile, 0x03]) + ((w >> 160) & ((1 << 64) - 1)).to_bytes(8, "big") + top)

    def rtree_id(self, kind: int, top: bytes) -> bytes:
        w = self.obj.get(top, 0)
        if w == 0:
            raise Revert("NotStored", top)
        if (w >> 232) & 0xFF != FAM_REC:
            raise Revert("WrongFamily", top)
        return K(bytes([0x03, kind, 0x03]) + ((w >> 160) & ((1 << 64) - 1)).to_bytes(8, "big") + top)

    def storage(self) -> Dict[int, int]:
        """Every non-zero storage slot of the contract (slot -> value), as Solidity lays it out."""
        out = {mapping_slot(k, STORE_SLOT_OBJ): w for k, w in self.obj.items()}
        if self.object_count:
            out[STORE_SLOT_COUNT] = self.object_count
        if self.stored_bytes:
            out[STORE_SLOT_BYTES] = self.stored_bytes
        return out


# ----------------------------------------------------------------------------- the registry
@dataclass
class Assembly:
    id: bytes
    top: bytes
    count: int
    layers_top: bytes
    layers_count: int
    curator: bytes
    time: int
    status: int
    name: str
    meta: str


@dataclass
class Genome:
    id: bytes
    assembly_id: bytes
    top: bytes
    count: int
    curator: bytes
    time: int
    status: int
    name: str
    meta: str


class Registry:
    """GenomeRegistry at `address` over `store`, deployed by `owner`."""

    def __init__(self, address: bytes, store: Store, owner: bytes):
        self.address, self.store, self.owner = address, store, owner
        self.curators = {owner: True}
        self.seqs: Dict[bytes, Tuple[int, int, bytes]] = {}
        self.sequence_count = 0
        self.assemblies: List[Assembly] = []
        self.genomes: List[Genome] = []
        self.assembly_index: Dict[bytes, int] = {}
        self.genome_index: Dict[bytes, int] = {}
        self.events: List[Event] = [Event("registry", "OwnerSet", (owner,)), Event("registry", "CuratorSet", (owner, True))]

    def _curator(self, sender: bytes) -> None:
        if not self.curators.get(sender):
            raise Revert("NotCurator")

    def _editor(self, sender: bytes) -> None:          # the owner, or a curator
        if sender != self.owner and not self.curators.get(sender):
            raise Revert("NotCurator")

    def _may_edit(self, sender: bytes, curator: bytes, eid: bytes) -> None:   # the owner, or the entry's curator
        if sender != self.owner and sender != curator:
            raise Revert("NotEntryCurator", eid)

    def _records(self, top: bytes) -> int:
        a, count, _, fam = self.store.info(top)
        if a == bytes(20):
            raise Revert("NotStored", top)
        if fam != FAM_REC:
            raise Revert("WrongFamily", top)
        return count

    def set_owner(self, sender: bytes, nxt: bytes) -> None:
        if sender != self.owner:
            raise Revert("NotOwner")
        if nxt == bytes(20):
            raise Revert("BadInput")
        self.owner = nxt
        self.events.append(Event("registry", "OwnerSet", (nxt,)))

    def set_curator(self, sender: bytes, who: bytes, enabled: bool) -> None:
        if sender != self.owner:
            raise Revert("NotOwner")
        self.curators[who] = enabled
        self.events.append(Event("registry", "CuratorSet", (who, enabled)))

    def register_sequences(self, sender: bytes, profiles: Sequence[int], tops: Sequence[bytes]) -> List[bytes]:
        if len(profiles) != len(tops):
            raise Revert("BadInput")
        staged, ids = [], []
        for p, t in zip(profiles, tops):
            a, n, _, fam = self.store.info(t)
            if a == bytes(20):
                raise Revert("NotStored", t)
            want = family_of(p)
            if want == 0 or fam != want:
                raise Revert("WrongFamily", t)
            sid = K(bytes([0x02, p, 0x03]) + n.to_bytes(8, "big") + t)
            ids.append(sid)
            if sid in self.seqs or any(s[0] == sid for s in staged):
                continue
            staged.append((sid, p, n, t))
        for sid, p, n, t in staged:
            self.seqs[sid] = (p, n, t)
            self.events.append(Event("registry", "SequenceRegistered", (sid, p, n, t)))
        self.sequence_count += len(staged)
        return ids

    def add_assembly(self, sender: bytes, top: bytes, layers_top: bytes, name: str, meta: str, time: int) -> bytes:
        self._curator(sender)
        count = self._records(top)
        lc = 0 if layers_top == bytes(32) else self._records(layers_top)
        aid = K(bytes([0x03, KIND_ASSEMBLY, 0x03]) + count.to_bytes(8, "big") + top)
        if aid in self.assembly_index:
            raise Revert("Exists", aid)
        self.assemblies.append(Assembly(aid, top, count, layers_top, lc, sender, time, ACTIVE, name, meta))
        self.assembly_index[aid] = len(self.assemblies)
        self.events.append(Event("registry", "AssemblyAdded", (aid, len(self.assemblies) - 1, top, count, name, sender)))
        return aid

    def add_genome(self, sender: bytes, assembly_id: bytes, top: bytes, name: str, meta: str, time: int) -> bytes:
        self._curator(sender)
        if assembly_id not in self.assembly_index:
            raise Revert("Unknown", assembly_id)
        if self.assemblies[self.assembly_index[assembly_id] - 1].status == WITHDRAWN:
            raise Revert("Withdrawn", assembly_id)
        count = self._records(top)
        gid = K(bytes([0x03, KIND_LIST, 0x03]) + count.to_bytes(8, "big") + top)
        if gid in self.genome_index:
            raise Revert("Exists", gid)
        self.genomes.append(Genome(gid, assembly_id, top, count, sender, time, ACTIVE, name, meta))
        self.genome_index[gid] = len(self.genomes)
        self.events.append(Event("registry", "GenomeAdded", (gid, assembly_id, len(self.genomes) - 1, name, sender)))
        return gid

    def set_status(self, sender: bytes, eid: bytes, status: int) -> None:
        self._editor(sender)
        if status > SUPERSEDED:
            raise Revert("BadInput")
        if eid in self.genome_index:
            e = self.genomes[self.genome_index[eid] - 1]
        elif eid in self.assembly_index:
            e = self.assemblies[self.assembly_index[eid] - 1]
        else:
            raise Revert("Unknown", eid)
        self._may_edit(sender, e.curator, eid)
        e.status = status
        self.events.append(Event("registry", "StatusSet", (eid, status, sender)))

    def set_layers(self, sender: bytes, aid: bytes, layers_top: bytes) -> None:
        self._editor(sender)
        if aid not in self.assembly_index:
            raise Revert("Unknown", aid)
        e = self.assemblies[self.assembly_index[aid] - 1]
        self._may_edit(sender, e.curator, aid)
        lc = 0 if layers_top == bytes(32) else self._records(layers_top)
        e.layers_top, e.layers_count = layers_top, lc
        self.events.append(Event("registry", "LayersSet", (aid, layers_top, lc, sender)))


# ----------------------------------------------------------------------------- ABI (no dependencies)
def selector(sig: str) -> bytes:
    return K(sig.encode())[:4]


def _split_types(s: str) -> List[str]:
    out, depth, cur = [], 0, ""
    for c in s:
        if c == "," and depth == 0:
            out.append(cur)
            cur = ""
            continue
        depth += c == "("
        depth -= c == ")"
        cur += c
    if cur:
        out.append(cur)
    return out


def _is_dynamic(t: str) -> bool:
    if t.endswith("[]") or t in ("bytes", "string"):
        return True
    if t.startswith("("):
        return any(_is_dynamic(x) for x in _split_types(t[1:-1]))
    return False


def _enc_static(t: str, v) -> bytes:
    if t == "bytes32":
        assert len(v) == 32
        return bytes(v)
    if t == "address":
        return bytes(12) + bytes(v)
    if t == "bool":
        return int(bool(v)).to_bytes(32, "big")
    if t.startswith("uint"):
        return int(v).to_bytes(32, "big")
    raise ValueError("unsupported ABI type %s" % t)


def _enc_one(t: str, v) -> bytes:
    if t in ("bytes", "string"):
        b = v.encode() if isinstance(v, str) else bytes(v)
        return len(b).to_bytes(32, "big") + b + bytes(-len(b) % 32)
    if t.endswith("[]"):
        inner = t[:-2]
        return len(v).to_bytes(32, "big") + encode_args([inner] * len(v), list(v))
    if t.startswith("("):
        return encode_args(_split_types(t[1:-1]), list(v))
    return _enc_static(t, v)


def encode_args(types: Sequence[str], values: Sequence) -> bytes:
    """ABI encoding of a tuple of values (heads, then tails)."""
    heads, tails = [], []
    head_len = 32 * len(types)
    for t, v in zip(types, values):
        if _is_dynamic(t):
            heads.append(None)
            tails.append(_enc_one(t, v))
        else:
            heads.append(_enc_one(t, v))
            tails.append(b"")
    out, off = [], head_len
    for h, tl in zip(heads, tails):
        if h is None:
            out.append(off.to_bytes(32, "big"))
            off += len(tl)
        else:
            out.append(h)
    return b"".join(out) + b"".join(tails)


def calldata(sig: str, *values) -> bytes:
    types = _split_types(sig[sig.index("(") + 1:-1])
    return selector(sig) + encode_args(types, values)


SIG = {
    "putLeaves": "putLeaves(bytes[])",
    "putPages": "putPages(bytes[])",
    "putNodes": "putNodes(bytes[])",
    "registerSequences": "registerSequences(uint8[],bytes32[])",
    "addAssembly": "addAssembly(bytes32,bytes32,string,string)",
    "addGenome": "addGenome(bytes32,bytes32,string,string)",
    "setCurator": "setCurator(address,bool)",
    "setStatus": "setStatus(bytes32,uint8)",
    "setLayers": "setLayers(bytes32,bytes32)",
    "setOwner": "setOwner(address)",
}


# ----------------------------------------------------------------------------- gas model
def calldata_gas(data: bytes) -> int:
    z = data.count(0)
    return 4 * z + 16 * (len(data) - z)


# Fitted on the compiled contracts in revm (tests/test_genome_evm.py checks that every estimate is at
# least the gas used, and the plan's total within 25% of it). A new object costs about 61,000 gas
# (CREATE2 32,000, its word 22,100, hashing, copying, the event) plus 200 a byte (the code deposit is
# 200 a byte of runtime: the object and its 12-byte loader); a page about 640 more per record (its
# framing walk), a node about 1,500 more per child (a cold SLOAD and the checks). A call adds 21,000
# and its calldata; a store call adds its two counters, 22,100 each the first time they are written
# and 5,000 each after that. A registry entry is about ten new slots, plus one for every string and
# one per 32 bytes of a string longer than 31. Estimates assume the dearer case where they cannot
# know (a counter's first write, an entry list's first push), so they never fall short.
GAS_TX = 21_000
GAS_COUNTERS_FIRST = 44_200       # the store's objectCount and storedBytes, written for the first time
GAS_COUNTERS = 10_000             # written again
GAS_CALL_BASE = GAS_TX + GAS_COUNTERS_FIRST   # a store call whose place in a plan is unknown (deploy.py)
GAS_OBJECT_BASE = 62_000
GAS_PER_OBJECT_BYTE = 202
GAS_PER_PAGE_RECORD = 640
GAS_PER_CHILD = 1_500
GAS_SEQUENCES_BASE = 22_100       # registerSequences: sequenceCount's first write
GAS_REGISTER_SEQUENCE = 53_000    # a new sequence: two slots, the store's word, the event
GAS_ASSEMBLY_BASE = 175_000       # addAssembly with empty strings and no layers
GAS_ASSEMBLY_LAYERS = 30_000      # a list of layers: its word in the store, its slot
GAS_GENOME_BASE = 173_000         # addGenome with empty strings
GAS_PER_STRING_SLOT = 22_300
GAS_SET_LAYERS = 32_000           # setLayers: the list's word in the store, two slots, the event
GAS_SET_STATUS = 12_000           # setStatus: one slot, the event


def object_gas(fn: str, x: bytes) -> int:
    g = GAS_OBJECT_BASE + GAS_PER_OBJECT_BYTE * len(x)
    if fn == "putPages":
        g += GAS_PER_PAGE_RECORD * int.from_bytes(x[1:3], "big")
    elif fn == "putNodes":
        g += GAS_PER_CHILD * x[2]
    return g


def string_slots(s: str) -> int:
    """Storage slots a string takes: none when empty, one up to 31 bytes, else one plus one per 32 bytes."""
    n = len(s.encode())
    return 0 if n == 0 else 1 if n <= 31 else 1 + (n + 31) // 32


def entry_gas(base: int, *strings: str) -> int:
    return base + GAS_PER_STRING_SLOT * sum(string_slots(s) for s in strings)


# ----------------------------------------------------------------------------- plans
@dataclass
class Call:
    to: str                      # "store" or "registry"
    fn: str
    args: tuple
    calldata: bytes
    gas: int
    objects: int = 0
    nbytes: int = 0

    def to_json(self) -> dict:
        return {"to": self.to, "fn": self.fn, "sig": SIG[self.fn], "objects": self.objects, "bytes": self.nbytes,
                "gas": self.gas, "calldata": "0x" + self.calldata.hex()}


@dataclass
class Plan:
    calls: List[Call] = field(default_factory=list)

    @property
    def gas(self) -> int:
        return sum(c.gas for c in self.calls)

    def summary(self) -> dict:
        by: Dict[str, dict] = {}
        for c in self.calls:
            d = by.setdefault(c.fn, {"calls": 0, "objects": 0, "bytes": 0, "gas": 0, "calldata_bytes": 0})
            d["calls"] += 1
            d["objects"] += c.objects
            d["bytes"] += c.nbytes
            d["gas"] += c.gas
            d["calldata_bytes"] += len(c.calldata)
        return {"calls": len(self.calls), "gas": self.gas, "calldata_bytes": sum(len(c.calldata) for c in self.calls), "by_function": by}

    def write_jsonl(self, path: str) -> None:
        with open(path, "w") as f:
            for c in self.calls:
                f.write(json.dumps(c.to_json()) + "\n")


def _object_calls(fn: str, items: List[bytes], max_bytes: int, max_gas: int, max_items: int, first: bool = True) -> List[Call]:
    """Batches of `items` for `fn`; `first`: the first of them may be the store's first write."""
    base = lambda: GAS_TX + (GAS_COUNTERS_FIRST if first and not calls else GAS_COUNTERS)
    calls: List[Call] = []
    cur, cur_bytes, cur_gas = [], 0, base()
    def flush():
        if cur:
            data = calldata(SIG[fn], list(cur))
            calls.append(Call("store", fn, (list(cur),), data, cur_gas + calldata_gas(data), len(cur), sum(len(x) for x in cur)))
    for x in items:
        g = object_gas(fn, x)
        size = len(x) + 64 + 32       # the element, its offset word and length word, padding
        if cur and (len(cur) >= max_items or cur_bytes + size > max_bytes or cur_gas + g + 16 * size > max_gas):
            flush()
            cur, cur_bytes, cur_gas = [], 0, base()
        cur.append(x)
        cur_bytes += size
        cur_gas += g
    flush()
    return calls


def plan_objects(leaves: Iterable[bytes], pages: Iterable[bytes], node_levels: Sequence[Sequence[bytes]],
                 max_tx_bytes: int = 900_000, max_tx_gas: int = 900_000_000, max_items: int = 256) -> Plan:
    """The store's calls: leaves and pages in any order, then nodes level by level (children are
    stored before their parents, which putNodes requires)."""
    p = Plan()
    p.calls += _object_calls("putLeaves", list(leaves), max_tx_bytes, max_tx_gas, max_items, first=not p.calls)
    p.calls += _object_calls("putPages", list(pages), max_tx_bytes, max_tx_gas, max_items, first=not p.calls)
    for lvl in node_levels:
        p.calls += _object_calls("putNodes", list(lvl), max_tx_bytes, max_tx_gas, max_items, first=not p.calls)
    return p


def plan_sequences(profiles: Sequence[int], tops: Sequence[bytes], per_call: int = 256) -> List[Call]:
    out = []
    for i in range(0, len(tops), per_call):
        ps, ts = list(profiles[i:i + per_call]), list(tops[i:i + per_call])
        data = calldata(SIG["registerSequences"], ps, ts)
        out.append(Call("registry", "registerSequences", (ps, ts), data,
                        GAS_TX + calldata_gas(data) + GAS_SEQUENCES_BASE + GAS_REGISTER_SEQUENCE * len(ts), len(ts)))
    return out


def call_assembly(top: bytes, layers_top: bytes, name: str, meta: str) -> Call:
    data = calldata(SIG["addAssembly"], top, layers_top, name, meta)
    base = GAS_ASSEMBLY_BASE + (GAS_ASSEMBLY_LAYERS if layers_top != bytes(32) else 0)
    return Call("registry", "addAssembly", (top, layers_top, name, meta), data, GAS_TX + calldata_gas(data) + entry_gas(base, name, meta))


def call_set_layers(assembly_id: bytes, layers_top: bytes) -> Call:
    data = calldata(SIG["setLayers"], assembly_id, layers_top)
    return Call("registry", "setLayers", (assembly_id, layers_top), data, GAS_TX + calldata_gas(data) + GAS_SET_LAYERS)


def call_set_status(eid: bytes, status: int) -> Call:
    data = calldata(SIG["setStatus"], eid, status)
    return Call("registry", "setStatus", (eid, status), data, GAS_TX + calldata_gas(data) + GAS_SET_STATUS)


def call_genome(assembly_id: bytes, top: bytes, name: str, meta: str) -> Call:
    data = calldata(SIG["addGenome"], assembly_id, top, name, meta)
    return Call("registry", "addGenome", (assembly_id, top, name, meta), data, GAS_TX + calldata_gas(data) + entry_gas(GAS_GENOME_BASE, name, meta))


# ----------------------------------------------------------------------------- the local chain
class LocalChain:
    """Both contracts as the plan's sender sees them: deploy addresses from (deployer, nonce) as on a
    fresh account (store at nonce 0, registry at nonce 1), unless given."""

    def __init__(self, deployer: bytes, store_address: Optional[bytes] = None, registry_address: Optional[bytes] = None,
                 time: int = 0):
        self.deployer = deployer
        self.store = Store(store_address or create_address(deployer, 0))
        self.registry = Registry(registry_address or create_address(deployer, 1), self.store, deployer)
        self.time = time

    def apply(self, c: Call, sender: Optional[bytes] = None):
        s = sender or self.deployer
        if c.fn == "putLeaves":
            return self.store.put_leaves(c.args[0])
        if c.fn == "putPages":
            return self.store.put_pages(c.args[0])
        if c.fn == "putNodes":
            return self.store.put_nodes(c.args[0])
        if c.fn == "registerSequences":
            return self.registry.register_sequences(s, c.args[0], c.args[1])
        if c.fn == "addAssembly":
            return self.registry.add_assembly(s, *c.args, time=self.time)
        if c.fn == "addGenome":
            return self.registry.add_genome(s, *c.args, time=self.time)
        if c.fn == "setStatus":
            return self.registry.set_status(s, *c.args)
        if c.fn == "setLayers":
            return self.registry.set_layers(s, *c.args)
        if c.fn == "setCurator":
            return self.registry.set_curator(s, *c.args)
        if c.fn == "setOwner":
            return self.registry.set_owner(s, *c.args)
        raise ValueError("unknown call %s" % c.fn)

    def run(self, plan: Plan, sender: Optional[bytes] = None) -> list:
        return [self.apply(c, sender) for c in plan.calls]

    def state_digest(self) -> str:
        """K over the store's storage (sorted slots) and codes, and the registry's entries: two
        runs that write the same state have the same digest."""
        h = []
        for slot, v in sorted(self.store.storage().items()):
            h.append(slot.to_bytes(32, "big") + v.to_bytes(32, "big"))
        for a, code in sorted(self.store.code.items()):
            h.append(a + (K(code) if self.store.keep_code else code))
        for e in self.registry.assemblies:
            h.append(e.id + e.top + e.layers_top + e.name.encode() + K(e.meta.encode()) + bytes([e.status]))
        for e in self.registry.genomes:
            h.append(e.id + e.assembly_id + e.top + e.name.encode() + K(e.meta.encode()) + bytes([e.status]))
        for sid, (p, n, t) in sorted(self.registry.seqs.items()):
            h.append(sid + bytes([p]) + n.to_bytes(8, "big") + t)
        return K(b"".join(h)).hex()
