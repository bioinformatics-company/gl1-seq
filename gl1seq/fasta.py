"""Streaming FASTA reading (gzip aware). Sequence bytes are returned raw (case and IUPAC kept);
gl1seq.alphabet.normalize turns them into codes plus a soft-mask layer."""
from __future__ import annotations

import gzip
import re
from typing import Iterator, Tuple

# the bytes that end a record's name: ASCII whitespace as C's isspace() has it, so a name is what
# samtools faidx, minimap2 and BWA call the sequence (3.3a5; before, only a space ended it)
_NAME_END = re.compile(r"[ \t\n\x0b\x0c\r]")


def _open(path: str):
    return gzip.open(path, "rb") if path.endswith(".gz") else open(path, "rb")


def header_name(header: str) -> Tuple[str, str]:
    """(name, description) of a stripped header line without its '>': the name ends at the first
    ASCII whitespace byte ("seq" when empty), the description is what follows that byte."""
    m = _NAME_END.search(header)
    name, desc = (header[:m.start()], header[m.end():]) if m else (header, "")
    return name or "seq", desc


def read_fasta_full(path: str) -> Iterator[Tuple[str, str, bytes]]:
    """Yield (name, description, raw_sequence_bytes)."""
    name, desc, parts = None, "", []
    with _open(path) as f:
        for line in f:
            if line.startswith(b">"):
                if name is not None:
                    yield name, desc, b"".join(parts)
                name, desc = header_name(line[1:].strip().decode("ascii", "replace"))
                parts = []
            elif line.strip():
                parts.append(line.strip())
    if name is not None:
        yield name, desc, b"".join(parts)


def read_fasta(path: str) -> Iterator[Tuple[str, bytes]]:
    for name, _desc, raw in read_fasta_full(path):
        yield name, raw
