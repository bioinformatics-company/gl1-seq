"""Read genomes back from a pack (or any object source) and rebuild them, checking every id.

    python3 -m gl1seq.genome.reader list PACK
    python3 -m gl1seq.genome.reader reconstruct PACK --genome NAME --chrom chr21 --hap 1 [-o out.fa]
    python3 -m gl1seq.genome.reader verify PACK [--genome NAME]

`reconstruct` reads the reference sequence and the genome's delta from the objects alone, applies
the delta and checks the haplotype's id against the one its manifest records; `verify` does that
for every haplotype (and checks the reference's ids). This is what the genome browser does in the
page, here for scripts and tests. Every object read is checked against its id.

Reads of a region touch only the objects that hold it: `window` the reference leaves under
[start, end), `edits_in` the delta pages of the edits there (an interpolation search over the pages
by position, two to four pages for a gene in a delta of a few hundred thousand edits), so comparing
a gene across a thousand genomes reads kilobytes per genome, not their deltas.
"""
from __future__ import annotations

import argparse
import sys
import threading
from collections import OrderedDict
from typing import Callable, Dict, Iterator, List, Optional, Tuple

from ..alphabet import render
from ..delta import DeltaError, Edit, apply as apply_edits, decode_record, from_records, read_uvarint
from ..hashing import K
from ..leafcodec import decode_leaf
from ..records import decode_page, parse_assembly_record, rtree_id
from ..tree import build as build_tree, decode_node, seq_id
from .pack import Pack
from .prepare import parse_manifest_record

Get = Callable[[bytes], Optional[bytes]]


class ReadError(ValueError):
    pass


def checked(get: Get) -> Get:
    """`get` with every object checked against its id (a node hashes as it is, a leaf or page
    behind 0x00; which one is asked for is known to the walk, so both forms are tried)."""
    def g(oid: bytes) -> bytes:
        b = get(oid)
        if b is None:
            raise ReadError("object %s is missing" % oid.hex())
        if K(b) != oid and K(b"\x00" + b) != oid:
            raise ReadError("object %s does not hash to its id" % oid.hex())
        return b
    return g


def items(get: Get, top: bytes, n: int) -> Iterator[Tuple[bytes, bytes, int]]:
    """The leaves (or pages) under `top`, in order: (id, bytes, length)."""
    stack = [(top, n)]
    while stack:
        h, ln = stack.pop()
        b = get(h)
        if K(b) == h and b[0] == 0x01 and len(b) >= 43 and len(b) == 3 + 40 * b[2]:
            _, kids = decode_node(b)
            if sum(k[1] for k in kids) != ln:
                raise ReadError("node %s: children lengths do not add up" % h.hex())
            stack.extend(reversed(kids))
        else:
            yield h, b, ln


def _is_node(h: bytes, b: bytes) -> bool:
    return K(b) == h and b[0] == 0x01 and len(b) >= 43 and len(b) == 3 + 40 * b[2]


def spans(get: Get, top: bytes, n: int, start: int, end: int) -> List[Tuple[int, bytes, bytes, int]]:
    """The leaves (or pages) under `top` that hold units (symbols or records) of [start, end), in
    order: (offset of their first unit, id, bytes, length). Only the nodes above them are read."""
    out = []
    stack = [(top, n, 0)]
    while stack:
        h, ln, off = stack.pop()
        b = get(h)
        if _is_node(h, b):
            _, kids = decode_node(b)
            if sum(k[1] for k in kids) != ln:
                raise ReadError("node %s: children lengths do not add up" % h.hex())
            sub, o = [], off
            for kid, kl in kids:
                if o < end and o + kl > start:
                    sub.append((kid, kl, o))
                o += kl
            stack.extend(reversed(sub))
        else:
            out.append((off, h, b, ln))
    return out


def unit_at(get: Get, top: bytes, n: int, k: int) -> Tuple[int, bytes, int]:
    """The leaf (or page) under `top` that holds unit k: (offset of its first unit, bytes, length)."""
    if not 0 <= k < n:
        raise ReadError("unit %d of %d" % (k, n))
    h, ln, off = top, n, 0
    while True:
        b = get(h)
        if not _is_node(h, b):
            return off, b, ln
        _, kids = decode_node(b)
        if sum(x[1] for x in kids) != ln:
            raise ReadError("node %s: children lengths do not add up" % h.hex())
        for kid, kl in kids:
            if k < off + kl:
                h, ln = kid, kl
                break
            off += kl


def records(get: Get, top: bytes, count: int) -> List[bytes]:
    out: List[bytes] = []
    for _, page, ln in items(get, top, count):
        rs = decode_page(page)
        if len(rs) != ln:
            raise ReadError("page records %d, expected %d" % (len(rs), ln))
        out.extend(rs)
    if len(out) != count:
        raise ReadError("record tree holds %d records, its id says %d" % (len(out), count))
    return out


def sequence(get: Get, top: bytes, n: int) -> bytes:
    parts = []
    for _, leaf, ln in items(get, top, n):
        _, codes = decode_leaf(leaf)
        if len(codes) != ln:
            raise ReadError("leaf length %d, expected %d" % (len(codes), ln))
        parts.append(codes)
    return b"".join(parts)


class Cached:
    """Objects kept once read (up to `limit` bytes, least recently used out first); safe to share
    between threads."""

    def __init__(self, get: Get, limit: int = 256 << 20):
        self.inner, self.limit, self.size = get, limit, 0
        self.m: "OrderedDict[bytes, bytes]" = OrderedDict()
        self.lock = threading.Lock()
        self.reads = 0

    def __call__(self, oid: bytes) -> bytes:
        with self.lock:
            b = self.m.get(oid)
            if b is not None:
                self.m.move_to_end(oid)
                return b
        b = self.inner(oid)
        with self.lock:
            if oid not in self.m:
                self.m[oid] = b
                self.size += len(b)
                self.reads += 1
            while self.size > self.limit and len(self.m) > 1:
                _, old = self.m.popitem(last=False)
                self.size -= len(old)
        return b


def _pos_end(r: bytes) -> Tuple[int, int]:
    """A delta record's position and the end of the bases it deletes (no insertion read)."""
    pos = int.from_bytes(r[:5], "big")
    dl, _ = read_uvarint(r, 5)
    return pos, pos + dl


def region_edits(get: Get, top: bytes, count: int, base_n: int, start: int, end: int,
                 resolve: Optional[Callable[[bytes], bytes]] = None) -> List[Edit]:
    """The edits of a delta (record tree `top`, `count` records, of a sequence of `base_n` bases) that
    touch [start, end]: deleted bases in [start, end), or an insertion at a position in [start, end].
    Only the pages that hold them are read: an interpolation search by position for the first edit
    whose deleted bases end at or after `start` (canonical edits are sorted and never overlap or
    touch, so their ends increase), alternating with bisection so that it takes O(log pages) reads at
    worst; then the pages from there to `end`. Records are checked as from_records checks a whole
    delta: canonical order and consistent shifts."""
    if count == 0 or end < start:
        return []
    pages: Dict[int, List[bytes]] = {}

    def page(k: int) -> Tuple[int, List[bytes]]:
        off, b, ln = unit_at(get, top, count, k)
        if off not in pages:
            rs = decode_page(b)
            if len(rs) != ln:
                raise ReadError("page records %d, expected %d" % (len(rs), ln))
            pages[off] = rs
        return off, pages[off]
    lo, hi = 0, count
    lo_pos, hi_pos = 0, max(base_n, start + 1)
    step, first = 0, None
    while lo < hi:
        if step % 2 == 0 and hi_pos > lo_pos:
            k = lo + int((hi - lo) * max(0, start - lo_pos) / (hi_pos - lo_pos))
        else:
            k = (lo + hi) // 2
        k = min(max(k, lo), hi - 1)
        step += 1
        off, rs = page(k)
        if _pos_end(rs[-1])[1] < start:
            lo, lo_pos = off + len(rs), _pos_end(rs[-1])[1]
        elif _pos_end(rs[0])[1] >= start:
            hi, hi_pos = off, _pos_end(rs[0])[0]
        else:
            first = off + next(i for i, r in enumerate(rs) if _pos_end(r)[1] >= start)
            break
    if first is None:
        first = lo
    out: List[Edit] = []
    i, prev_shift, prev_end = first, None, -1
    while i < count:
        off, rs = page(i)
        pos, dl, sb, ins = decode_record(rs[i - off], "nuc", resolve)
        if pos > end:
            break
        if prev_shift is not None and sb != prev_shift:
            raise DeltaError("inconsistent shift_before")
        if pos <= prev_end or not (dl or ins):
            raise ReadError("delta records are not canonical")
        prev_shift, prev_end = sb + len(ins) - dl, pos + dl
        if (dl > 0 and pos < end and pos + dl > start) or (dl == 0 and start <= pos <= end):
            out.append(Edit(pos, dl, ins))
        i += 1
    return out


class Genomes:
    """A pack's assembly, sequences and genomes, read through checked objects (any object source
    with the pack's `get(oid, verify=False)` and `header`, such as a pack or the chain)."""

    def __init__(self, pack: Pack, assembly: Optional[str] = None):
        self.pack = pack
        self.get = Cached(checked(lambda oid: pack.get(oid, verify=False)))
        h = pack.header
        asms = h["assemblies"]
        if not asms:
            raise ReadError("the source holds no assembly")
        if assembly:
            pick = [a for a in asms if a["name"] == assembly or a["id"].lower() == assembly.lower()]
            if not pick:
                raise ReadError("no assembly %r (the source holds %s)" % (assembly, ", ".join(a["name"] for a in asms)))
            self.assembly = pick[0]
        else:
            self.assembly = asms[0]
        self.sequences = {bytes.fromhex(s[0][2:]): (s[1], s[2], bytes.fromhex(s[3][2:])) for s in h["sequences"]}
        top, count = bytes.fromhex(self.assembly["top"][2:]), self.assembly["count"]
        if rtree_id(1, count, top).hex() != self.assembly["id"][2:]:
            raise ReadError("assembly id does not match its top and count")
        self.members = {}
        for r in records(self.get, top, count):
            name, sid, n, mask = parse_assembly_record(r)
            self.members[name] = (sid, n, mask)
        aid = self.assembly["id"].lower()
        self.genomes = {g["name"]: g for g in h["genomes"] if g.get("assembly_id", aid).lower() == aid}

    def reference(self, chrom: str) -> bytes:
        sid, n, _ = self.members[chrom]
        p, n2, top = self.sequences[sid]
        if seq_id(p, n, top) != sid or n2 != n:
            raise ReadError("sequence %s: id does not match" % chrom)
        return sequence(self.get, top, n)

    def length(self, chrom: str) -> int:
        return self.members[chrom][1]

    def window(self, chrom: str, start: int, end: int) -> bytes:
        """Reference codes of [start, end) (clipped to the sequence), reading only the leaves there."""
        sid, n, _ = self.members[chrom]
        p, n2, top = self.sequences[sid]
        if seq_id(p, n, top) != sid or n2 != n:
            raise ReadError("sequence %s: id does not match" % chrom)
        start, end = max(0, start), min(n, end)
        if end <= start:
            return b""
        parts, first = [], None
        for off, _, leaf, ln in spans(self.get, top, n, start, end):
            _, codes = decode_leaf(leaf)
            if len(codes) != ln:
                raise ReadError("leaf length %d, expected %d" % (len(codes), ln))
            first = off if first is None else first
            parts.append(codes)
        codes = b"".join(parts)
        return codes[start - first:end - first]

    def _layers(self) -> Dict[Tuple[str, int], Tuple[int, bytes]]:
        if not hasattr(self, "_layer_map"):
            a = self.assembly
            out: Dict[Tuple[str, int], Tuple[int, bytes]] = {}
            top = bytes.fromhex(a.get("layers_top", "0x" + "00" * 32)[2:])
            if a.get("layers_count") and top != bytes(32):
                for r in records(self.get, top, a["layers_count"]):
                    nl = r[1]
                    out[(r[2:2 + nl].decode("ascii"), r[2 + nl])] = (int.from_bytes(r[3 + nl:11 + nl], "big"), bytes(r[11 + nl:43 + nl]))
            self._layer_map = out
        return self._layer_map

    def layer(self, name: str, kind: int) -> Optional[List[bytes]]:
        """The records of a layer of the assembly's layers list (genes.LAYER_*), or None."""
        e = self._layers().get((name, kind))
        return records(self.get, e[1], e[0]) if e else None

    def genes(self, chrom: str) -> list:
        from . import genes as GN
        if not hasattr(self, "_genes"):
            self._genes: Dict[str, list] = {}
        if chrom not in self._genes:
            recs = self.layer(chrom, GN.LAYER_GENES)
            self._genes[chrom] = GN.parse_gene_layer(recs) if recs else []
        return self._genes[chrom]

    def gene_index(self) -> Tuple[dict, List[dict]]:
        from . import genes as GN
        recs = self.layer(GN.ASSEMBLY_WIDE, GN.LAYER_GENE_INDEX)
        return GN.parse_index(recs) if recs else ({}, [])

    def proteins(self) -> Tuple[dict, List[dict]]:
        from . import genes as GN
        recs = self.layer(GN.ASSEMBLY_WIDE, GN.LAYER_PROTEINS)
        return GN.parse_proteins(recs) if recs else ({}, [])

    def protein_letters(self, row: dict) -> str:
        """A proteins-layer entry's sequence (its tree read and its id checked)."""
        return render(sequence(self.get, row["top"], row["n"]), 3)

    def find_gene(self, name: str) -> Tuple[str, object]:
        """(sequence, Gene) of a symbol or gene id (case-insensitive; a gene id with or without its
        version), through the gene index."""
        _, rows = self.gene_index()
        key = name.upper()
        hit = [r for r in rows if r["symbol"].upper() == key] or \
              [r for r in rows if r["gene"].upper() == key or r["gene"].split(".")[0].upper() == key.split(".")[0]]
        if not hit:
            raise ReadError("no gene %r in the gene index" % name)
        r = hit[0]
        k = 0
        for g in self.genes(r["sequence"]):
            if k == r["record"]:
                return r["sequence"], g
            k += 1 + len(g.transcripts)
        raise ReadError("the gene index points at no gene record for %r" % name)

    def entries(self, chrom: str, genomes: Optional[List[str]] = None) -> List[Tuple[str, dict]]:
        """(genome, manifest entry) of every haplotype of `chrom`, genome by genome."""
        out = []
        for name in (genomes if genomes is not None else list(self.genomes)):
            if name not in self.genomes:
                raise ReadError("no genome %r" % name)
            out += [(name, e) for e in self.manifest(name) if e["name"] == chrom]
        return out

    def edits_in(self, entry: dict, start: int, end: int) -> List[Edit]:
        """The edits of a haplotype that touch [start, end], reading only the delta pages that hold
        them (region_edits)."""
        return region_edits(self.get, entry["delta_top"], entry["delta_count"], entry["base_n"], start, end, self._inserted)

    def _inserted(self, sid: bytes) -> bytes:
        """An insertion stored as a sequence of its own, by id."""
        if sid not in self.sequences and hasattr(self.pack, "sequence_of"):
            got = self.pack.sequence_of(sid)
            if got:
                self.sequences[sid] = got
        if sid not in self.sequences:
            raise ReadError("insertion %s: the pack does not name its tree" % sid.hex())
        p, n, top = self.sequences[sid]
        if p != 1 or seq_id(p, n, top) != sid:   # the header's entry must be the sequence the delta names
            raise ReadError("insertion %s: the pack names a tree of another id" % sid.hex())
        return sequence(self.get, top, n)

    def manifest(self, genome: str) -> List[dict]:
        g = self.genomes[genome]
        top = bytes.fromhex(g["top"][2:])
        if rtree_id(6, g["count"], top).hex() != g["id"][2:]:
            raise ReadError("genome %s: manifest id does not match" % genome)
        return [parse_manifest_record(r) for r in records(self.get, top, g["count"])]

    def edits(self, entry: dict) -> list:
        recs = records(self.get, entry["delta_top"], entry["delta_count"])
        return from_records(recs, resolve=self._inserted, family="nuc")

    def haplotype(self, genome: str, chrom: str, hap: int, ref: Optional[bytes] = None, verify: bool = True) -> bytes:
        e = next((x for x in self.manifest(genome) if x["name"] == chrom and x["hap"] == hap), None)
        if e is None:
            raise ReadError("%s has no haplotype %d of %s" % (genome, hap, chrom))
        base = ref if ref is not None else self.reference(chrom)
        codes = apply_edits(base, self.edits(e))
        if len(codes) != e["result_n"]:
            raise ReadError("%s %s/%d: %d codes, the manifest says %d" % (genome, chrom, hap, len(codes), e["result_n"]))
        if verify and e["result_id"] != bytes(32):
            got = build_tree(codes, 1).id
            if got != e["result_id"]:
                raise ReadError("%s %s/%d: rebuilt id %s, recorded %s" % (genome, chrom, hap, got.hex(), e["result_id"].hex()))
        return codes


def main(argv=None) -> int:
    from ..alphabet import render
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    a1 = sub.add_parser("list")
    a1.add_argument("pack")
    a2 = sub.add_parser("reconstruct")
    a2.add_argument("pack")
    a2.add_argument("--genome", required=True)
    a2.add_argument("--chrom", required=True)
    a2.add_argument("--hap", type=int, default=1)
    a2.add_argument("-o", "--out", default="-")
    a3 = sub.add_parser("verify")
    a3.add_argument("pack")
    a3.add_argument("--genome")
    a3.add_argument("--jobs", type=int, default=1,
                    help="processes: a sequence at a time, its haplotypes side by side (5.11.19; whole genomes)")
    a3.add_argument("--reference", action="store_true",
                    help="also rebuild every reference sequence and compare it with its id (5.11.19)")
    a = ap.parse_args(argv)
    with Pack(a.pack) as pack:
        return _main(a, Genomes(pack))


def _main(a, gs: "Genomes") -> int:
    from ..alphabet import render
    if a.cmd == "list":
        print("assembly %s (%s): %d sequences" % (gs.assembly["name"], gs.assembly["id"], len(gs.members)))
        for name, g in gs.genomes.items():
            m = gs.manifest(name)
            print("  %s: %d haplotype entries, %d variants" % (name, len(m), sum(e["snv"] + e["ins"] + e["del"] + e["complex"] for e in m)))
        return 0
    if a.cmd == "reconstruct":
        codes = gs.haplotype(a.genome, a.chrom, a.hap)
        out = sys.stdout if a.out == "-" else open(a.out, "w")
        out.write(">%s_%s_hap%d gl1seq %s\n" % (a.genome, a.chrom, a.hap, build_tree(codes, 1).id.hex()))
        text = render(codes, 1)
        for i in range(0, len(text), 70):
            out.write(text[i:i + 70] + "\n")
        if out is not sys.stdout:
            out.close()
        return 0
    if getattr(a, "jobs", 1) > 1 or getattr(a, "reference", False):
        return _verify_by_sequence(gs, [a.genome] if a.genome else list(gs.genomes), max(1, a.jobs), a.reference)
    bad = 0
    refs: Dict[str, bytes] = {}
    for name in ([a.genome] if a.genome else list(gs.genomes)):
        for e in gs.manifest(name):
            ch = e["name"]
            if ch not in refs:
                refs[ch] = gs.reference(ch)
            try:
                gs.haplotype(name, ch, e["hap"], ref=refs[ch])
                if e["result_id"] == bytes(32):   # prepared with --no-results: nothing to compare with
                    print("ok   %s %s hap %d (rebuilt; no recorded id to compare with)" % (name, ch, e["hap"]))
                else:
                    print("ok   %s %s hap %d" % (name, ch, e["hap"]))
            except ReadError as ex:
                bad += 1
                print("FAIL %s" % ex)
    return 1 if bad else 0


_JOB: dict = {}


def _rebuild(task) -> Tuple[str, str, int, Optional[str]]:
    """(genome, sequence, haplotype, error or None): one haplotype rebuilt in a forked process from
    the reference its parent read (_JOB)."""
    name, ch, hap = task
    gs, ref = _JOB["gs"], _JOB["ref"]
    try:
        gs.haplotype(name, ch, hap, ref=ref)
        return name, ch, hap, None
    except (ReadError, DeltaError, ValueError) as ex:
        return name, ch, hap, str(ex)


def _verify_by_sequence(gs: "Genomes", genomes: List[str], jobs: int, reference: bool) -> int:
    """5.11.19: sequence after sequence (in the assembly's order), the reference read once (and with
    `reference`, rebuilt to its id), then every listed genome's haplotypes of it, `jobs` at a time in
    forked processes that share the reference: a whole genome's haplotypes in a fraction of the time
    and memory of reading them genome after genome."""
    import multiprocessing as mp
    import time as _time
    t0 = _time.time()
    by_seq: Dict[str, List[Tuple[str, str, int]]] = {}
    total = 0
    for name in genomes:
        for e in gs.manifest(name):
            by_seq.setdefault(e["name"], []).append((name, e["name"], e["hap"]))
            total += 1
    bad = done = 0
    for ch in gs.members:
        tasks = by_seq.pop(ch, [])
        if not tasks and not reference:
            continue
        try:
            ref = gs.reference(ch)
        except ReadError as ex:
            bad += 1
            print("FAIL reference %s: %s" % (ch, ex), flush=True)
            continue
        if reference:
            sid = gs.members[ch][0]
            got = build_tree(ref, 1).id
            if got != sid:
                bad += 1
                print("FAIL reference %s: rebuilt id %s, the assembly's %s" % (ch, got.hex(), sid.hex()), flush=True)
            else:
                print("ok   reference %s (%d bases)" % (ch, len(ref)), flush=True)
        if tasks:
            _JOB.update(gs=gs, ref=ref)
            if jobs > 1 and len(tasks) > 1:
                with mp.get_context("fork").Pool(min(jobs, len(tasks))) as pool:
                    results = pool.map(_rebuild, tasks, chunksize=1)
            else:
                results = [_rebuild(t) for t in tasks]
            _JOB.clear()
            for name, c, hap, err in results:
                done += 1
                if err is None:
                    print("ok   %s %s hap %d" % (name, c, hap), flush=True)
                else:
                    bad += 1
                    print("FAIL %s %s/%d: %s" % (name, c, hap, err), flush=True)
            print("     %s: %d haplotypes (%d of %d, %.0f s)" % (ch, len(tasks), done, total, _time.time() - t0), flush=True)
        del ref
    for ch, tasks in by_seq.items():          # a manifest naming a sequence the assembly lacks
        for name, c, hap in tasks:
            bad += 1
            print("FAIL %s %s/%d: the assembly has no sequence %s" % (name, c, hap, c), flush=True)
    print("%d haplotypes checked%s: %s" % (total, " and every reference sequence" if reference else "",
                                           "all ok" if not bad else "%d failed" % bad), flush=True)
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
