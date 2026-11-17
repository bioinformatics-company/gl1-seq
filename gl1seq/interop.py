"""Interoperability aliases: GA4GH refget (sha512t24u, "SQ." prefix), MD5 (CRAM M5, refget v1),
GA4GH sequence-collection (seqcol) digests of assemblies, and IPFS CIDv1 for any stored object.

Aliases never replace the gl1-seq id; they let tools that already speak refget, CRAM or IPFS
find and verify the same sequence. On GenesisL1 the refget digest can also be computed on-chain
(contracts/Sha512.vy), so the alias itself can be trustless.
"""
from __future__ import annotations

import base64
import hashlib
import json
from typing import Optional, Sequence, Tuple

from .alphabet import render_bytes


def refget_text(codes: bytes, profile) -> Optional[bytes]:
    """refget hashes the uppercase letters A-Z only; gaps or stops have no refget digest."""
    txt = render_bytes(codes, profile)
    if txt and (min(txt) < 0x41 or max(txt) > 0x5A):     # A-Z only, as GsqAlias checks on chain
        return None
    return txt


def sha512t24u(data: bytes) -> str:
    return base64.urlsafe_b64encode(hashlib.sha512(data).digest()[:24]).decode("ascii").rstrip("=")


def refget_id(codes: bytes, profile) -> Optional[str]:
    t = refget_text(codes, profile)
    return None if t is None else "SQ." + sha512t24u(t)


def md5_id(codes: bytes, profile) -> Optional[str]:
    t = refget_text(codes, profile)
    return None if t is None else hashlib.md5(t).hexdigest()


def refget_and_md5(codes: bytes, profile) -> Tuple[Optional[str], Optional[str]]:
    """Both digests from one rendering of the letters."""
    t = refget_text(codes, profile)
    return (None, None) if t is None else ("SQ." + sha512t24u(t), hashlib.md5(t).hexdigest())


def seqcol_canonical(obj) -> bytes:
    """RFC 8785 canonical JSON for the values sequence-collection digests take (objects with ASCII
    keys, arrays, strings and integers below 2^63 in magnitude), as the seqcol reference does."""
    def check(o):
        if isinstance(o, bool) or o is None or isinstance(o, float):
            raise ValueError("seqcol values are strings, integers, arrays and objects")
        if isinstance(o, int) and not -(1 << 63) < o < 1 << 63:
            raise ValueError("integer out of range")
        if isinstance(o, dict):
            for k, v in o.items():
                if not isinstance(k, str) or not k.isascii():
                    raise ValueError("object keys are ASCII strings")
                check(v)
        if isinstance(o, list):
            for v in o:
                check(v)
    check(obj)
    return json.dumps(obj, separators=(",", ":"), sort_keys=True, ensure_ascii=False, allow_nan=False).encode("utf-8")


SEQCOL_SCHEMA = "GA4GH Sequence Collections 1.0.0, recommended schema (inherent: names, sequences)"
SEQCOL_INHERENT = ("names", "sequences")


def seqcol_level2(names: Sequence[str], lengths: Sequence[int], sequences: Sequence[str]) -> dict:
    """The level-2 (canonical) representation of a sequence collection under the recommended
    schema of seqcol 1.0.0: the collated `names`, `lengths` and `sequences` (refget ids), and the
    recommended ancillary attributes `name_length_pairs` (collated objects), the transient
    `sorted_name_length_pairs` (sorted digests of the canonical pair objects) and the optional
    `sorted_sequences`."""
    if not len(names) == len(lengths) == len(sequences):
        raise ValueError("names, lengths and sequences are collated arrays of one length")
    pairs = [{"length": int(ln), "name": nm} for nm, ln in zip(names, lengths)]
    return {"lengths": [int(x) for x in lengths], "names": list(names), "sequences": list(sequences),
            "name_length_pairs": pairs,
            "sorted_name_length_pairs": sorted(sha512t24u(seqcol_canonical(p)) for p in pairs),
            "sorted_sequences": sorted(sequences)}


def seqcol_digests(names: Sequence[str], lengths: Sequence[int], sequences: Sequence[str]) -> dict:
    """GA4GH sequence-collection digests (seqcol 1.0.0, recommended schema). Level 1: the
    sha512t24u digest of each attribute's RFC 8785 canonical value. Level 0 (`digest`, the
    collection's identifier): the digest of the canonical object of the level-1 digests of the
    inherent attributes only, `names` and `sequences`; `lengths` and the ancillary attributes are
    level-1 metadata and do not contribute. Checked against the specification's worked examples
    (tests/test_layers.py). `legacy_0_1_0` is the identifier that gl1-seq 3.2 computed under the
    0.1.0 draft, which also digested `lengths`; it is reported, labelled, for lookups made with
    3.2 and is not a seqcol 1.0.0 identifier."""
    level2 = seqcol_level2(names, lengths, sequences)
    level1 = {k: sha512t24u(seqcol_canonical(v)) for k, v in level2.items()}
    top = sha512t24u(seqcol_canonical({k: level1[k] for k in SEQCOL_INHERENT}))
    legacy = sha512t24u(seqcol_canonical({k: level1[k] for k in ("lengths", "names", "sequences")}))
    return {"digest": top, "level1": level1, "sorted_name_length_pairs": level1["sorted_name_length_pairs"],
            "schema": SEQCOL_SCHEMA, "spec": "GA4GH seqcol 1.0.0",
            "legacy_0_1_0": {"digest": legacy, "note": "gl1-seq 3.2 digest under the seqcol 0.1.0 draft "
                                                       "(lengths inherent); not interoperable with seqcol 1.0.0"}}


_B32 = "abcdefghijklmnopqrstuvwxyz234567"


def _base32(b: bytes) -> str:
    bits, val, out = 0, 0, []
    for byte in b:
        val = (val << 8) | byte
        bits += 8
        while bits >= 5:
            bits -= 5
            out.append(_B32[(val >> bits) & 31])
    if bits:
        out.append(_B32[(val << (5 - bits)) & 31])
    return "".join(out)


def cid_raw_keccak(object_bytes: bytes) -> str:
    """CIDv1, codec raw (0x55), multihash keccak-256 (0x1b): the address of the exact stored bytes
    of a node or record page. Leaves are addressed by K(0x00||leaf); their CID covers the
    domain-tagged preimage so the multihash equals the gl1-seq leaf hash."""
    from .hashing import K
    digest = K(object_bytes)
    return "b" + _base32(bytes([0x01, 0x55, 0x1B, 0x20]) + digest)
