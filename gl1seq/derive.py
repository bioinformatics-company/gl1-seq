"""Derivation receipts: verifiable statements "output = op(inputs, params)".

  receipt = K(0x05 | op:u8 | n:u8 | input ids (32 each) | K(params) | output id)

Every op is a pure, integer-only function of symbol codes, so anyone (an agent, a light
client, an EVM contract for small inputs) can recompute and check it. Ops:

  1 SLICE      params = start:u64 | end:u64
  2 CONCAT     params = (empty)          inputs share one profile
  3 REVCOMP    params = (empty)          DNA/RNA only (IUPAC-aware bit permutation)
  4 TRANSLATE  params = frame:u8 | table:u8 | to_stop:u8      NCBI genetic codes 1 and 11
  5 APPLY      params = delta rtree id (32)                    edit script on one input
  6 CONVERT    params = to_profile:u8                          DNA <-> RNA (codes unchanged)
"""
from __future__ import annotations

from itertools import product
from typing import Dict, List, Sequence, Tuple

from .alphabet import AA_LETTERS, COMPLEMENT_TABLE, DNA, FAMILY_NUC, PROTEIN, RNA, get_profile
from .hashing import D_DERIV, K, u64

OP_SLICE, OP_CONCAT, OP_REVCOMP, OP_TRANSLATE, OP_APPLY, OP_CONVERT = 1, 2, 3, 4, 5, 6
OP_NAMES = {1: "slice", 2: "concat", 3: "revcomp", 4: "translate", 5: "apply", 6: "convert"}

# NCBI standard code (table 1); table 11 has the same amino acids (it differs in start codons).
_BASES = "TCAG"
_AA1 = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
_NUC_BIT = {"A": 1, "C": 2, "G": 4, "T": 8}
_AA_CODE = {ch: i for i, ch in enumerate(AA_LETTERS)}
X_CODE = _AA_CODE["X"]
GAP_CODE = 0


def _codon_table(table: int) -> Dict[Tuple[int, int, int], int]:
    if table not in (1, 11):
        raise ValueError("supported genetic codes: 1, 11")
    t = {}
    i = 0
    for a in _BASES:
        for b in _BASES:
            for c in _BASES:
                t[(_NUC_BIT[a], _NUC_BIT[b], _NUC_BIT[c])] = _AA_CODE[_AA1[i]]
                i += 1
    return t


_TABLE1 = _codon_table(1)


def _expand(code: int) -> List[int]:
    return [b for b in (1, 2, 4, 8) if code & b]


def translate_codon(c1: int, c2: int, c3: int) -> int:
    """IUPAC-aware: an ambiguous codon translates to the unique residue all its expansions share,
    else X. Codons containing a gap translate to X (alignments should be ungapped first)."""
    if 0 in (c1, c2, c3):
        return X_CODE
    aas = {_TABLE1[t] for t in product(_expand(c1), _expand(c2), _expand(c3))}
    return aas.pop() if len(aas) == 1 else X_CODE


def translate(codes: bytes, frame: int = 0, table: int = 1, to_stop: bool = False) -> bytes:
    _codon_table(table)
    out = bytearray()
    stop = _AA_CODE["*"]
    for i in range(frame, len(codes) - 2, 3):
        aa = translate_codon(codes[i], codes[i + 1], codes[i + 2])
        if to_stop and aa == stop:
            break
        out.append(aa)
    return bytes(out)


def revcomp(codes: bytes) -> bytes:
    return bytes(codes).translate(COMPLEMENT_TABLE)[::-1]


def receipt_id(op: int, inputs: Sequence[bytes], params: bytes, output: bytes) -> bytes:
    return K(bytes([D_DERIV, op, len(inputs)]) + b"".join(inputs) + K(params) + output)


def run(op: int, inputs: Sequence[Tuple[int, bytes]], params: bytes, resolve_delta=None) -> Tuple[int, bytes]:
    """Evaluate op on [(profile, codes), ...]. Returns (output_profile, output_codes).

    The checks are those of GsqOps.output_length_ok: exact parameter lengths, one input except for
    CONCAT, TRANSLATE frames 0..2, tables 1 and 11 and to_stop 0 or 1, CONVERT between DNA and RNA
    only."""
    params = bytes(params)
    want = {OP_SLICE: 16, OP_CONCAT: 0, OP_REVCOMP: 0, OP_TRANSLATE: 3, OP_APPLY: 32, OP_CONVERT: 1}
    if op not in want:
        raise ValueError("unknown op")
    if len(params) != want[op]:
        raise ValueError(f"{OP_NAMES[op]} takes {want[op]} parameter bytes, not {len(params)}")
    if not inputs or (op != OP_CONCAT and len(inputs) != 1):
        raise ValueError(f"{OP_NAMES[op]} takes {'one or more inputs' if op == OP_CONCAT else 'one input'}")
    if op == OP_SLICE:
        (prof, codes), = inputs
        s, e = int.from_bytes(params[:8], "big"), int.from_bytes(params[8:16], "big")
        if not 0 <= s <= e <= len(codes):
            raise ValueError("slice out of range")
        return prof, codes[s:e]
    if op == OP_CONCAT:
        profs = {p for p, _ in inputs}
        if len(profs) != 1:
            raise ValueError("concat needs one profile")
        return profs.pop(), b"".join(c for _, c in inputs)
    if op == OP_REVCOMP:
        (prof, codes), = inputs
        if get_profile(prof).family != FAMILY_NUC:
            raise ValueError("revcomp needs a nucleotide profile")
        return prof, revcomp(codes)
    if op == OP_TRANSLATE:
        (prof, codes), = inputs
        if get_profile(prof).family != FAMILY_NUC:
            raise ValueError("translate needs a nucleotide profile")
        if params[0] > 2:
            raise ValueError("translate frames are 0, 1 and 2")
        if params[2] > 1:
            raise ValueError("translate to_stop is 0 or 1")              # one receipt id per derivation
        return PROTEIN, translate(codes, params[0], params[1], params[2] == 1)
    if op == OP_APPLY:
        (prof, codes), = inputs
        from .delta import apply
        edits = resolve_delta(params[:32], get_profile(prof).family)   # alphabet and family checked
        return prof, apply(codes, edits)                                # every edit inside the base
    (prof, codes), = inputs                                             # OP_CONVERT
    to = params[0]
    if (prof, to) not in ((DNA, RNA), (RNA, DNA)):
        raise ValueError("convert turns DNA into RNA or RNA into DNA")
    return to, codes


def slice_params(start: int, end: int) -> bytes:
    return u64(start) + u64(end)


def translate_params(frame: int = 0, table: int = 1, to_stop: bool = False) -> bytes:
    return bytes([frame, table, 1 if to_stop else 0])
