"""Analysis manifests: what a result was computed from (SPEC §15, "Manifests").

A certificate proves how two reference sequences relate; it says nothing about the files of an
analysis made on them. A manifest binds those files: the reference it used (every sequence's name,
length and gl1-seq id), the files read and written (SHA-256 of each), the program, its version and
arguments, and the declared semantics with their parameters. Reuse tools that are given a manifest
check the files they read against it, so that an alignment file is accepted as the output of
mapping these reads to that reference, not merely as a file whose @SQ lengths match.

A manifest is an attestation by whoever wrote it, not a proof that the program produced the files:
a recipient who trusts its author (or a signature over its digest, which gl1-seq does not define)
can rely on it; anyone else can recompute. Its digest (`digest`) is what a reuse record cites.
"""
from __future__ import annotations

import hashlib
import json
import os
from typing import Dict, Iterable, List, Optional, Sequence

KIND = "analysis-manifest"


class ManifestError(ValueError):
    pass


_DIGESTS: Dict[tuple, str] = {}


def _file_key(st: os.stat_result, path: str) -> tuple:
    return (os.path.realpath(path), st.st_dev, st.st_ino, st.st_size, st.st_mtime_ns, st.st_ctime_ns)


_CACHE_FROM = 1 << 26                 # bytes; smaller files are cheap to read again


def sha256_file(path: str, chunk: int = 1 << 22) -> str:
    """The file's SHA-256 (hex). One command checks some files more than once (an old SAM file of
    several hundred gigabytes against a reuse record and its manifest, then in the record it
    writes), so digests of large files are kept for the life of the process, keyed by the file's
    identity, size and modification and change times: a file rewritten since is read again."""
    st = os.stat(path)
    key = _file_key(st, path) if st.st_size >= _CACHE_FROM else None
    got = _DIGESTS.get(key) if key else None
    if got is not None:
        return got
    h = hashlib.sha256()
    with open(path, "rb") as f:
        while True:
            b = f.read(chunk)
            if not b:
                break
            h.update(b)
    out = h.hexdigest()
    if key and _file_key(os.stat(path), path) == key:        # unchanged while it was read
        _DIGESTS[key] = out
    return out


def file_entry(path: str, role: str, base: Optional[str] = None) -> dict:
    rel = os.path.relpath(path, base) if base else path
    return {"role": role, "path": rel, "sha256": sha256_file(path), "bytes": os.path.getsize(path)}


def make(reference: Sequence[dict], files: Iterable[dict], program: Optional[dict] = None,
         semantics: Optional[str] = None, parameters: Optional[dict] = None, note: Optional[str] = None) -> dict:
    """A manifest. `reference`: [{"name", "n", "id"}] in assembly order (ids as 0x-hex); `files`:
    entries from `file_entry`; `program`: {"name", "version", "args"}."""
    m = {"gsq": 3, "kind": KIND, "reference": {"sequences": [dict(r) for r in reference]},
         "files": [dict(f) for f in files]}
    if program:
        m["program"] = dict(program)
    if semantics:
        m["semantics"] = semantics
    if parameters:
        m["parameters"] = dict(parameters)
    if note:
        m["note"] = note
    return m


def dumps(m: dict) -> bytes:
    return (json.dumps(m, indent=1, sort_keys=True) + "\n").encode()


def digest(m: dict) -> str:
    """SHA-256 of the manifest's canonical form (sorted keys, no spaces)."""
    return hashlib.sha256(json.dumps(m, sort_keys=True, separators=(",", ":")).encode()).hexdigest()


def load(path: str) -> dict:
    with open(path, "rb") as f:
        m = json.loads(f.read())
    if not isinstance(m, dict) or m.get("kind") != KIND or m.get("gsq") != 3:
        raise ManifestError("%s is not a gl1-seq analysis manifest" % path)
    seqs = m.get("reference", {}).get("sequences")
    if not isinstance(seqs, list) or not all(isinstance(s, dict) and {"name", "n", "id"} <= set(s) for s in seqs):
        raise ManifestError("%s: reference.sequences must list name, n and id" % path)
    if not isinstance(m.get("files"), list):
        raise ManifestError("%s: files must be a list" % path)
    return m


def files_with_role(m: dict, role: str) -> List[dict]:
    return [f for f in m["files"] if f.get("role") == role]


def check_file(m: dict, role: str, path: str, base: Optional[str] = None) -> dict:
    """Refuse `path` unless its SHA-256 is that of a file of this role in the manifest."""
    h = sha256_file(path)
    for f in files_with_role(m, role):
        if f.get("sha256") == h:
            return f
    raise ManifestError("%s is not the %s file the manifest names (SHA-256 %s)" % (path, role, h))


def check_files_in_order(m: dict, role: str, paths: Sequence[str]) -> None:
    """Refuse unless `paths` are, in order, exactly the manifest's files of this role."""
    want = [f.get("sha256") for f in files_with_role(m, role)]
    got = [sha256_file(p) for p in paths]
    if want != got:
        raise ManifestError("the %s files are not the ones the manifest names, in its order" % role)


def check_reference(m: dict, sequences: Sequence[dict]) -> None:
    """Refuse unless `sequences` ([{"name", "n", "id"}]) are the manifest's reference, in order."""
    want = [(s["name"], int(s["n"]), s["id"]) for s in m["reference"]["sequences"]]
    got = [(s["name"], int(s["n"]), s["id"]) for s in sequences]
    if want != got:
        raise ManifestError("the reference is not the one the manifest names (names, lengths and ids, in order)")


def check_parameters(m: dict, family: str, parameters: Dict[str, int]) -> None:
    """Refuse when the manifest declares semantics of another family (the name without its version:
    align/minimap2-sr/1 and /2 describe the same program and differ only in the reuse rule) or other
    values for these parameters."""
    sem = m.get("semantics")
    if sem is not None and sem != family and sem.rsplit("/", 1)[0] != family:
        raise ManifestError("the manifest declares %s, not %s" % (sem, family))
    for k, v in (m.get("parameters") or {}).items():
        if k in parameters and int(parameters[k]) != int(v):
            raise ManifestError("the manifest declares %s = %s, not %s" % (k, v, parameters[k]))
