"""A verified local copy of the chain's genome data: every object the registry's entries reach.

    python3 -m gl1seq.genome.mirror --rpc URL --registry 0xREGISTRY --out genome.gsqpack [--update]
    python3 -m gl1seq.genome.mirror --rpc URL --registry 0xREGISTRY --check genome.gsqpack

From the registry's assemblies and genomes it walks everything they name: each assembly's records,
its reference sequences (registered ids), its layers (overview, soft mask, genes, gene index,
proteins and their protein sequences), each genome's manifest, its deltas and the sequences a delta
inserts by reference. Objects come from the store (getMany, with their words from infoMany) and are
written to a genome pack only after their bytes hash to their ids (a node as it is, a leaf or page
behind 0x00), their word says the store holds them at the level the tree has, a node's children add up
to its length, and every entry's id is recomputed from its top and count (sequences:
K(0x02 | profile | 0x03 | n | top)). The node is trusted for nothing but answering.

The pack is what gl1seq.genome.prepare writes, with the registry's entries as the chain holds them
and a `mirror` section (chain id, block, store, registry, counts, a digest of the object ids), so the
genome browser, gl1seq.genome.reader and gl1seq.genome.compare read it as they read a prepared pack.
`--update` keeps the objects the pack already holds and fetches only the new ones (objects never
change: an id names its content); the new pack replaces the old one when it is complete. `--check`
compares a pack with the chain without downloading objects: the entries, and every object's word.
"""
from __future__ import annotations

import argparse
import json
import os
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from typing import Callable, Dict, Iterable, List, Optional, Set, Tuple

from .. import __version__
from ..delta import record_ref
from ..hashing import K
from ..leafcodec import decode_leaf
from ..records import decode_page, parse_assembly_record, rtree_id
from ..tree import decode_node, seq_id
from . import genes as GN
from . import onchain as OC
from .chain_source import Chain, ChainError, word_fields
from .pack import Pack, PackWriter
from .prepare import parse_manifest_record

CHUNK = 48 * 4                  # objects per HTTP request: two calls (getMany, infoMany) per 48
LEAF_FAMILY = {"nuc": OC.FAM_NUC, "aa": OC.FAM_AA, "byte": OC.FAM_BYTE}


class MirrorError(RuntimeError):
    pass


def _layer_rows(recs: List[bytes]) -> List[Tuple[str, int, int, bytes]]:
    out = []
    for r in recs:
        nl = r[1]
        out.append((r[2:2 + nl].decode("ascii"), r[2 + nl], int.from_bytes(r[3 + nl:11 + nl], "big"), bytes(r[11 + nl:43 + nl])))
    return out


class Mirror:
    def __init__(self, chain: Chain, out: str, old: Optional[Pack] = None, log: Callable[[str], None] = print, workers: int = 4):
        self.chain, self.out, self.old, self.log = chain, out, old, log
        self.w = PackWriter(out)
        self.workers = workers
        self.levels: Dict[bytes, int] = {}          # id -> level, of everything written
        self.lengths: Dict[bytes, int] = {}         # id -> length (symbols or records), from the walk
        self.fetched = self.copied = self.fetched_bytes = 0
        self.t0 = self.last = time.time()

    # --------------------------------------------------------------------------- objects
    def _verify(self, oid: bytes, data: bytes, word: int) -> Tuple[int, int, int]:
        if not word or not data:
            raise MirrorError("object %s is not in the store" % oid.hex())
        length, level, fam = word_fields(word)
        if level > 0:
            if K(data) != oid:
                raise MirrorError("object %s does not hash to its id (a node)" % oid.hex())
            if len(data) < 43 or data[0] != 1 or len(data) != 3 + 40 * data[2]:
                raise MirrorError("object %s hashes as a node but is not one" % oid.hex())
        elif K(b"\x00" + data) != oid:
            raise MirrorError("object %s does not hash to its id (a leaf or page)" % oid.hex())
        return length, level, fam

    def _obtain(self, ids: List[bytes]) -> Dict[bytes, Tuple[bytes, int, int, Optional[int]]]:
        """id -> (bytes, level, family, length or None), from the old pack when it holds the object."""
        out: Dict[bytes, Tuple[bytes, int, int, Optional[int]]] = {}
        need = []
        for oid in ids:
            e = self.old.index.get(oid) if self.old is not None else None
            if e is not None:
                out[oid] = (self.old.get(oid, verify=True), e[2], e[3], None)
                self.copied += 1
            else:
                need.append(oid)
        chunks = [need[i:i + CHUNK] for i in range(0, len(need), CHUNK)]
        with ThreadPoolExecutor(max_workers=self.workers) as ex:
            for got in ex.map(self.chain.fetch, chunks):
                for oid, (d, wd) in got.items():
                    length, level, fam = self._verify(oid, d, wd)
                    out[oid] = (d, level, fam, length)
                    self.fetched += 1
                    self.fetched_bytes += len(d)
        if time.time() - self.last > 10:
            self.last = time.time()
            self.log("  %d objects fetched (%.1f MB), %d kept from the old pack, %.0f s" % (
                self.fetched, self.fetched_bytes / 1e6, self.copied, time.time() - self.t0))
        return out

    def walk(self, roots: Iterable[Tuple[bytes, int]], family: int) -> None:
        """Write every object of the trees (top, length), level by level, checking lengths and levels."""
        frontier: Dict[bytes, int] = {}
        for top, n in roots:
            if top in self.levels or top in frontier:
                continue
            frontier[top] = n
        expect_level: Dict[bytes, int] = {}
        while frontier:
            ids = list(frontier)
            nxt: Dict[bytes, int] = {}
            for k in range(0, len(ids), CHUNK * self.workers):
                part = ids[k:k + CHUNK * self.workers]
                got = self._obtain(part)
                for oid in part:
                    d, level, fam, length = got[oid]
                    want_n = frontier[oid]
                    if length is not None and length != want_n:
                        raise MirrorError("object %s: the store says %d units, its parent %d" % (oid.hex(), length, want_n))
                    if oid in expect_level and expect_level[oid] != level:
                        raise MirrorError("object %s: level %d, its parent wants %d" % (oid.hex(), level, expect_level[oid]))
                    if fam != family:
                        raise MirrorError("object %s: family %d, expected %d" % (oid.hex(), fam, family))
                    if level > 0:
                        _, kids = decode_node(d)
                        if sum(x[1] for x in kids) != want_n:
                            raise MirrorError("node %s: children lengths do not add up" % oid.hex())
                        for kid, kl in kids:
                            if kid not in self.levels and kid not in nxt:
                                nxt[kid] = kl
                                expect_level[kid] = level - 1
                    elif family == OC.FAM_REC:
                        if len(decode_page(d)) != want_n:
                            raise MirrorError("page %s: %d records, its parent says %d" % (oid.hex(), len(decode_page(d)), want_n))
                    else:
                        lf, codes = decode_leaf(d)
                        if len(codes) != want_n or LEAF_FAMILY.get(lf) != family:
                            raise MirrorError("leaf %s: %d %s codes, its parent says %d of family %d" % (oid.hex(), len(codes), lf, want_n, family))
                    self.w.add(oid, d, level, fam)
                    self.levels[oid] = level
                    self.lengths[oid] = want_n
            frontier = nxt

    def records(self, top: bytes, count: int) -> List[bytes]:
        """The records of a tree already written (read back in order from the pack being written)."""
        out: List[bytes] = []
        stack = [top]
        while stack:
            h = stack.pop()
            b = self.w.read(h)
            if self.levels[h] > 0:
                _, kids = decode_node(b)
                stack.extend(k[0] for k in reversed(kids))
            else:
                out.extend(decode_page(b))
        if len(out) != count:
            raise MirrorError("record tree %s holds %d records, its entry says %d" % (top.hex(), len(out), count))
        return out

    # --------------------------------------------------------------------------- the whole state
    def run(self) -> dict:
        ch = self.chain
        asms, gens = ch.assemblies(), ch.genomes()
        self.log("registry %s (store %s, chain %d, block %d): %d assemblies, %d genomes" % (
            ch.registry, ch.store, ch.chain_id, ch.block, len(asms), len(gens)))
        for a in asms:
            if rtree_id(1, a["count"], bytes.fromhex(a["top"][2:])).hex() != a["id"][2:]:
                raise MirrorError("assembly %s: its id is not that of its top and count" % a["name"])
        for g in gens:
            if rtree_id(6, g["count"], bytes.fromhex(g["top"][2:])).hex() != g["id"][2:]:
                raise MirrorError("genome %s: its id is not that of its top and count" % g["name"])
        top = lambda e, k="top": bytes.fromhex(e[k][2:])
        # 1. the entries' record trees: assemblies, layers lists, manifests
        self.walk([(top(a), a["count"]) for a in asms], OC.FAM_REC)
        self.walk([(top(a, "layers_top"), a["layers_count"]) for a in asms if a["layers_count"]], OC.FAM_REC)
        self.walk([(top(g), g["count"]) for g in gens], OC.FAM_REC)
        members: List[bytes] = []
        layer_roots: List[Tuple[str, int, int, bytes]] = []
        for a in asms:
            members += [parse_assembly_record(r)[1] for r in self.records(top(a), a["count"])]
            if a["layers_count"]:
                layer_roots += _layer_rows(self.records(top(a, "layers_top"), a["layers_count"]))
        deltas: List[Tuple[bytes, int]] = []
        for g in gens:
            for r in self.records(top(g), g["count"]):
                e = parse_manifest_record(r)
                if e["delta_top"] != bytes(32):          # an empty delta is an empty page, stored like any other
                    deltas.append((e["delta_top"], e["delta_count"]))
        self.log("  %d reference sequences, %d layers, %d haplotype deltas" % (len(members), len(layer_roots), len(deltas)))
        # 2. layers and deltas
        self.walk([(t, n) for _, _, n, t in layer_roots if t != bytes(32)], OC.FAM_REC)
        self.walk(deltas, OC.FAM_REC)
        proteins: List[Tuple[bytes, int]] = []
        for name, kind, n, t in layer_roots:
            if kind == GN.LAYER_PROTEINS and n:
                _, rows = GN.parse_proteins(self.records(t, n))
                proteins += [(r["top"], r["n"]) for r in rows]
        inserted: List[bytes] = []
        for t, n in deltas:
            inserted += [x for x in (record_ref(r) for r in self.records(t, n)) if x is not None]
        # 3. sequences: references, insertions by reference, proteins
        want = list(dict.fromkeys(members + inserted))
        seqs = ch.sequences_of(want)
        missing = [s for s in want if s not in seqs]
        if missing:
            raise MirrorError("%d sequences the entries name are not registered (first %s)" % (len(missing), missing[0].hex()))
        for sid, (p, n, t) in seqs.items():
            if seq_id(p, n, t) != sid:
                raise MirrorError("sequence %s: the registry gives a tree of another id" % sid.hex())
        by_family: Dict[int, List[Tuple[bytes, int]]] = {}
        for sid, (p, n, t) in seqs.items():
            by_family.setdefault(OC.family_of(p), []).append((t, n))
        for fam, roots in sorted(by_family.items()):
            self.walk(roots, fam)
        self.walk(proteins, OC.FAM_AA)
        store_objects, store_bytes = ch.counts()
        ids = sorted(self.levels)
        header = {
            "created": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), "tool": "gl1seq %s mirror" % __version__,
            "assemblies": asms, "genomes": gens,
            "sequences": [["0x" + sid.hex(), p, n, "0x" + t.hex()] for sid, (p, n, t) in sorted(seqs.items())],
            "chain": {"store": ch.store, "registry": ch.registry},
            "mirror": {"chain_id": ch.chain_id, "block": ch.block, "block_hash": ch.block_hash, "store_objects": store_objects,
                       "store_bytes": store_bytes, "objects": len(ids), "object_bytes": self.w.bytes,
                       "ids_digest": K(b"".join(ids)).hex(), "fetched": self.fetched, "kept": self.copied},
        }
        self.w.close(header)
        rep = dict(header["mirror"], seconds=round(time.time() - self.t0, 1), out=self.out)
        unreached = store_objects - len(ids)
        self.log("%d objects (%.1f MB): %d fetched, %d kept; the store holds %d%s (%.0f s)" % (
            len(ids), self.w.bytes / 1e6, self.fetched, self.copied, store_objects,
            "" if unreached <= 0 else ", %d of them named by no entry (an upload never registered)" % unreached, rep["seconds"]))
        return rep


def mirror(chain: Chain, out: str, update: bool = False, log: Callable[[str], None] = print, workers: int = 4) -> dict:
    old = Pack(out) if update and os.path.exists(out) else None
    try:
        return Mirror(chain, out, old, log, workers).run()
    finally:
        if old is not None:
            old.close()


def check(chain: Chain, pack: Pack, log: Callable[[str], None] = print) -> int:
    """Compare a pack with the chain: its entries with the registry's, its objects' levels and
    families with the store's words (every object must be stored). Returns the number of problems."""
    bad = 0
    fields = {"assembly": ("id", "top", "count", "layers_top", "layers_count", "status", "name", "meta"),
              "genome": ("id", "assembly_id", "top", "count", "status", "name", "meta")}
    norm = lambda d: {k: (v.lower() if isinstance(v, str) and v.startswith("0x") else v) for k, v in d.items()}
    chain_a = {a["id"].lower(): norm(a) for a in chain.assemblies()}
    chain_g = {g["id"].lower(): norm(g) for g in chain.genomes()}
    for kind, mine, theirs in (("assembly", pack.header["assemblies"], chain_a), ("genome", pack.header["genomes"], chain_g)):
        for e in mine:
            c = theirs.get(e["id"].lower())
            if c is None:
                bad += 1
                log("the registry holds no %s %s (%s)" % (kind, e["name"], e["id"]))
            else:
                diff = [k for k in fields[kind] if c.get(k) != norm(e).get(k)]
                if diff:
                    bad += 1
                    log("%s %s differs on chain: %s" % (kind, e["name"], ", ".join(diff)))
        new = set(theirs) - {e["id"].lower() for e in mine}
        if new:
            log("the registry holds %d %s entries the pack does not (run with --update)" % (len(new), kind))
    ids = list(pack.index)
    for k in range(0, len(ids), CHUNK):
        part = ids[k:k + CHUNK]
        res = chain.calls([(chain.store, OC.calldata("infoMany(bytes32[])", part[i:i + 48])) for i in range(0, len(part), 48)])
        from .chain_source import _uint_array
        words = [w for r in res for w in _uint_array(r)]
        for oid, w in zip(part, words):
            _, level, fam = word_fields(w)
            e = pack.index[oid]
            if not w:
                bad += 1
                if bad < 20:
                    log("object %s is not stored on chain" % oid.hex())
            elif (level, fam) != (e[2], e[3]):
                bad += 1
                if bad < 20:
                    log("object %s: level/family %d/%d on chain, %d/%d in the pack" % (oid.hex(), level, fam, e[2], e[3]))
    log("%d objects checked against the store's words, %d assemblies and %d genomes against the registry: %s" % (
        len(ids), len(pack.header["assemblies"]), len(pack.header["genomes"]), "no differences" if not bad else "%d differences" % bad))
    return bad


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--rpc", required=True, help="JSON-RPC URL of a node (http://127.0.0.1:8545)")
    ap.add_argument("--registry", required=True, help="the GenomeRegistry's address")
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--out", help="the genome pack to write")
    g.add_argument("--check", metavar="PACK", help="compare a pack with the chain (no objects downloaded)")
    ap.add_argument("--update", action="store_true", help="keep what the pack at --out holds; fetch only new objects")
    ap.add_argument("--workers", type=int, default=4, help="concurrent requests (default 4)")
    ap.add_argument("--json", action="store_true", help="print the report as JSON")
    a = ap.parse_args(argv)
    try:
        chain = Chain(a.rpc, a.registry)
        if a.check:
            p = Pack(a.check)
            try:
                return 1 if check(chain, p) else 0
            finally:
                p.close()
        rep = mirror(chain, a.out, update=a.update, log=(lambda s: print(s, file=sys.stderr)) if a.json else print, workers=a.workers)
        if a.json:
            print(json.dumps(rep, indent=1))
        return 0
    except (ChainError, MirrorError, OSError, ValueError) as e:
        print("mirror: %s" % e, file=sys.stderr)
        return 1


if __name__ == "__main__":
    sys.exit(main())
