"""Hashing primitives for gl1-seq v3.

Every commitment uses Keccak-256 (the EVM KECCAK256 opcode) over a preimage whose first
byte is a domain tag, so no two object kinds can ever share a preimage.

mix64 is the SplitMix64 finalizer, a bijection on 64-bit integers built from xor, shift
and multiply. It decides segment anchors and group boundaries; it costs a handful of EVM
opcodes and is exactly reproducible in any language with 64-bit unsigned arithmetic.
"""
from __future__ import annotations

try:  # fast path
    from Crypto.Hash import keccak as _ck

    def keccak256(data: bytes) -> bytes:
        return _ck.new(digest_bits=256, data=bytes(data)).digest()

    KECCAK_BACKEND = "pycryptodome"
except Exception:  # pragma: no cover - exercised in tests by importing _keccak directly
    from ._keccak import keccak256  # type: ignore

    KECCAK_BACKEND = "pure-python"

M64 = (1 << 64) - 1

# Domain tags: the first byte of every hashed preimage.
D_LEAF = 0x00      # sequence leaf or record page:   K(0x00 || leaf_bytes)
D_NODE = 0x01      # internal node (its bytes start with 0x01)
D_SEQ = 0x02       # sequence identifier
D_RTREE = 0x03     # record-tree identifier (collections, layers, deltas)
D_VIEW = 0x04      # sequence + annotation layers
D_DERIV = 0x05     # derivation receipt
D_COMMIT = 0x06    # commit
D_RECFLAG = 0x07   # per-record hash used only for page boundaries
D_META = 0x08      # metadata blob
D_ALIAS = 0x09     # external alias claim (refget, md5, ...)

SPEC_VERSION = 3


def K(data: bytes) -> bytes:
    return keccak256(data)


def mix64(z: int) -> int:
    """SplitMix64 finalizer (bijective on [0, 2^64))."""
    z &= M64
    z = ((z ^ (z >> 30)) * 0xBF58476D1CE4E5B9) & M64
    z = ((z ^ (z >> 27)) * 0x94D049BB133111EB) & M64
    return z ^ (z >> 31)


def seed(label: str) -> int:
    """64-bit public seed derived from a label, e.g. seed('anchor/nuc')."""
    return int.from_bytes(K(("gl1seq/v3/" + label).encode("ascii"))[:8], "big")


def u8(x: int) -> bytes:
    return int(x).to_bytes(1, "big")


def u16(x: int) -> bytes:
    return int(x).to_bytes(2, "big")


def u32(x: int) -> bytes:
    return int(x).to_bytes(4, "big")


def u64(x: int) -> bytes:
    return int(x).to_bytes(8, "big")


def i64(x: int) -> bytes:
    return int(x).to_bytes(8, "big", signed=True)


def be64(b: bytes) -> int:
    return int.from_bytes(b[:8], "big")
