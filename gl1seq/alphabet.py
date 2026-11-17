"""Alphabet profiles, strict normalization and rendering.

A sequence is (profile, codes): a profile id and a string of small integer symbol codes.
Normalization is byte-level and deliberately tiny so every implementation (Python, EVM,
Rust, ...) agrees bit for bit:

  1. remove the four whitespace bytes 0x20 0x09 0x0A 0x0D anywhere;
  2. nucleotide and protein profiles: fold a-z to A-Z, recording lowercase runs as a
     soft-mask layer (the mask is an annotation, never part of sequence identity);
  3. map every remaining byte through the profile's table; any unmapped byte is an error.

No Unicode, no locale, no other bytes are ever accepted or silently changed.
"""
from __future__ import annotations

import re
from dataclasses import dataclass
from typing import List, Tuple, Union

DNA, RNA, PROTEIN, TEXT = 1, 2, 3, 4
FAMILY_NUC, FAMILY_AA, FAMILY_BYTE = "nuc", "aa", "byte"

# NUC codes are the IUPAC bitmask over {A,C,G,T}: A=1 C=2 G=4 T=8, ambiguity = OR, gap = 0.
# The table order "-ACMGRSVTWYHKDBN" is identical to NCBI4na (and BAM's table with '=' -> '-').
NUC_LETTERS = "-ACMGRSVTWYHKDBN"
# Protein: gap, the 20 standard residues, then B Z J U O X and stop.
AA_LETTERS = "-ACDEFGHIKLMNPQRSTVWYBZJUOX*"
ACGT_CODES = (1, 2, 4, 8)

_WS = b" \t\n\r"


@dataclass(frozen=True)
class Profile:
    id: int
    name: str
    family: str
    bits: int           # bits per symbol code used in k-mer integers
    letters: str        # render table (code -> letter); TEXT renders bytes as themselves

    def render_code(self, c: int) -> str:
        if self.family == FAMILY_BYTE:
            return chr(c)
        return self.letters[c]


PROFILES = {
    DNA: Profile(DNA, "dna", FAMILY_NUC, 4, NUC_LETTERS),
    RNA: Profile(RNA, "rna", FAMILY_NUC, 4, NUC_LETTERS.replace("T", "U")),
    PROTEIN: Profile(PROTEIN, "protein", FAMILY_AA, 5, AA_LETTERS),
    TEXT: Profile(TEXT, "text", FAMILY_BYTE, 8, ""),
}
PROFILE_BY_NAME = {p.name: p for p in PROFILES.values()}


def get_profile(p: Union[int, str, Profile]) -> Profile:
    if isinstance(p, Profile):
        return p
    if isinstance(p, str):
        return PROFILE_BY_NAME[p.lower()]
    return PROFILES[int(p)]


def _build_lut(profile: Profile) -> bytes:
    lut = bytearray([255] * 256)
    if profile.family == FAMILY_NUC:
        for code, ch in enumerate(NUC_LETTERS):
            lut[ord(ch)] = code
        lut[ord("U")] = 8  # U and T share code 8; the profile decides how it renders
    elif profile.family == FAMILY_AA:
        for code, ch in enumerate(AA_LETTERS):
            lut[ord(ch)] = code
    else:
        for b in range(0x21, 0x7F):
            lut[b] = b
    return bytes(lut)


_LUTS = {pid: _build_lut(p) for pid, p in PROFILES.items()}
_UPPER = bytes(range(256)).translate(bytes.maketrans(b"abcdefghijklmnopqrstuvwxyz",
                                                     b"ABCDEFGHIJKLMNOPQRSTUVWXYZ"))


class NormalizationError(ValueError):
    pass


_LOWER_RUN = re.compile(rb"[a-z]+")


def lowercase_runs(raw: bytes) -> List[Tuple[int, int]]:
    """(start, length) runs of bytes a-z in an already whitespace-free byte string."""
    return [(m.start(), m.end() - m.start()) for m in _LOWER_RUN.finditer(raw)]


def normalize(data: Union[bytes, bytearray, str], profile) -> Tuple[bytes, List[Tuple[int, int]]]:
    """Return (codes, soft_mask_runs). codes is a bytes object with one code per symbol."""
    prof = get_profile(profile)
    if isinstance(data, str):
        try:
            data = data.encode("ascii")
        except UnicodeEncodeError as e:  # strict: non-ASCII input is rejected, never folded
            raise NormalizationError(f"non-ASCII character at index {e.start}") from None
    raw = bytes(data).translate(None, _WS)
    mask: List[Tuple[int, int]] = []
    if prof.family != FAMILY_BYTE:
        upper = raw.translate(_UPPER)
        if upper != raw:
            mask = lowercase_runs(raw)
        raw = upper
    codes = raw.translate(_LUTS[prof.id])
    bad = codes.find(b"\xff")
    if bad >= 0:
        raise NormalizationError(
            f"byte 0x{raw[bad]:02x} ({chr(raw[bad])!r}) at position {bad} is not in the {prof.name} alphabet")
    return codes, mask


def render(codes: bytes, profile) -> str:
    prof = get_profile(profile)
    if prof.family == FAMILY_BYTE:
        return bytes(codes).decode("ascii")
    table = prof.letters.encode("ascii")
    return bytes(table[c] for c in codes).decode("ascii")


def render_bytes(codes: bytes, profile) -> bytes:
    prof = get_profile(profile)
    if prof.family == FAMILY_BYTE:
        return bytes(codes)
    table = bytearray(256)
    for c, ch in enumerate(prof.letters):
        table[c] = ord(ch)
    return bytes(codes).translate(bytes(table))


# Complement on NUC codes is a bit permutation: A<->T (bit0<->bit3), C<->G (bit1<->bit2).
def complement_code(c: int) -> int:
    return ((c & 1) << 3) | ((c & 8) >> 3) | ((c & 2) << 1) | ((c & 4) >> 1)


COMPLEMENT_TABLE = bytes(complement_code(c) if c < 16 else 255 for c in range(256))
