"""The genome pack: every object a chain would hold, and the registry's entries, in one file.

The genome browser reads it as a local source (genome/README.md) with the same interface it uses
for the chain: objects by id, assemblies, genomes, sequences. It reads the trailer, then the header
and the index, and then only the objects it needs (file slices), so a whole-genome pack of a
gigabyte opens at once.

    "GSQPACK1"
    objects, back to back
    index: count x (id:32 | offset:u64 | length:u32 | level:u8 | family:u8), ascending by id
    header: UTF-8 JSON (format "gl1seq-genome-pack/1")
    trailer: index_offset:u64 | count:u64 | header_offset:u64 | header_length:u64 | "GSQPEND1"
"""
from __future__ import annotations

import json
import os
import struct
from typing import Dict, Iterator, Optional, Tuple

from ..hashing import K

MAGIC, END = b"GSQPACK1", b"GSQPEND1"
FORMAT = "gl1seq-genome-pack/1"
ENTRY = struct.Struct(">32sQIBB")      # 46 bytes
TRAILER = struct.Struct(">QQQQ8s")     # 40 bytes


class PackWriter:
    """Objects are appended as they come (each id once); `close(header)` writes index and header."""

    def __init__(self, path: str):
        self.path = path
        self.tmp = path + ".tmp"
        self.f = open(self.tmp, "wb")
        self.f.write(MAGIC)
        self.index: Dict[bytes, Tuple[int, int, int, int]] = {}
        self.bytes = 0

    def add(self, oid: bytes, data: bytes, level: int, family: int) -> bool:
        if oid in self.index:
            return False
        off = self.f.tell()
        self.f.write(data)
        self.index[oid] = (off, len(data), level, family)
        self.bytes += len(data)
        return True

    def __contains__(self, oid: bytes) -> bool:
        return oid in self.index

    def read(self, oid: bytes) -> bytes:
        """An object already written (the plan re-reads objects while the pack is open)."""
        off, ln, _, _ = self.index[oid]
        self.f.flush()
        with open(self.tmp, "rb") as g:
            g.seek(off)
            return g.read(ln)

    def close(self, header: dict) -> None:
        header = dict(header, format=FORMAT, objects=len(self.index), object_bytes=self.bytes)
        index_off = self.f.tell()
        for oid in sorted(self.index):
            off, ln, lvl, fam = self.index[oid]
            self.f.write(ENTRY.pack(oid, off, ln, lvl, fam))
        header_off = self.f.tell()
        hb = json.dumps(header, sort_keys=True, separators=(",", ":")).encode()
        self.f.write(hb)
        self.f.write(TRAILER.pack(index_off, len(self.index), header_off, len(hb), END))
        self.f.close()
        os.replace(self.tmp, self.path)


class Pack:
    """A pack opened for reading (objects checked against their ids when asked to)."""

    def __init__(self, path: str):
        self.path = path
        self.f = open(path, "rb")
        if self.f.read(8) != MAGIC:
            raise ValueError("%s is not a genome pack" % path)
        self.f.seek(-TRAILER.size, os.SEEK_END)
        index_off, count, header_off, header_len, end = TRAILER.unpack(self.f.read(TRAILER.size))
        if end != END:
            raise ValueError("%s: no pack trailer" % path)
        self.f.seek(header_off)
        self.header = json.loads(self.f.read(header_len))
        if self.header.get("format") != FORMAT:
            raise ValueError("%s: format %r" % (path, self.header.get("format")))
        self.f.seek(index_off)
        raw = self.f.read(count * ENTRY.size)
        self.index = {}
        for i in range(count):
            oid, off, ln, lvl, fam = ENTRY.unpack_from(raw, i * ENTRY.size)
            self.index[oid] = (off, ln, lvl, fam)

    def get(self, oid: bytes, verify: bool = True) -> Optional[bytes]:
        e = self.index.get(oid)
        if e is None:
            return None
        self.f.seek(e[0])
        b = self.f.read(e[1])
        if verify:
            h = K(b) if e[2] > 0 else K(b"\x00" + b)
            if h != oid:
                raise ValueError("pack object %s does not hash to its id" % oid.hex())
        return b

    def __len__(self) -> int:
        return len(self.index)

    def items(self) -> Iterator[Tuple[bytes, bytes, int, int]]:
        for oid, (off, ln, lvl, fam) in sorted(self.index.items(), key=lambda kv: kv[1][0]):
            self.f.seek(off)
            yield oid, self.f.read(ln), lvl, fam

    def close(self) -> None:
        self.f.close()

    def __enter__(self) -> "Pack":
        return self

    def __exit__(self, *exc) -> None:
        self.close()
