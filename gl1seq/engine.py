"""The plan that the gl1-seq 4 engine (engine/, binary `gl1seq`) reads: everything it needs from
verified certificates, computed once per update and shared by every sample (engine/DESIGN.md).

    gsq engine-export CERT... --old OLD.fa --new NEW.fa -o plan.json

The certificates are verified here (`reuse.Change.of`, which runs `certify.coordinate_map`); each
applies to the old sequence whose id is its input id; the new reference must hold, for each changed
sequence, exactly the certificate's output (`certify.materialize`) and, for every other sequence,
the old residues. The plan lists, per sequence in assembly order, the old and new lengths and, for
changed sequences, the copied pieces, the zones of align/minimap2-sr/3 in both coordinate systems,
the moved ranges, the changed output intervals (call/bcftools-mpileup/4 regions) and the old
intervals not copied in place. The engine trusts the plan, so it records the SHA-256 of every
certificate and of both FASTA files.
"""
from __future__ import annotations

import hashlib
import json
import os
from typing import Dict, Iterator, List, Optional, Sequence, Tuple

from . import reuse as RU

Interval = Tuple[int, int]
PLAN_FORMAT = "gl1seq-plan/1"


def sha256_file(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 24), b""):
            h.update(chunk)
    return h.hexdigest()


def _sequences(path: str, profile: int) -> Iterator[Tuple[str, bytes]]:
    from .alphabet import normalize
    from .fasta import read_fasta
    for nm, raw in read_fasta(path):
        yield nm, normalize(raw, profile)[0]


def reference_ids(path: str, profile: int, cache: bool = True) -> List[dict]:
    """[{name, n, id, sha256}] of every sequence of a FASTA file: its gl1-seq id (canonical tree)
    and the SHA-256 of its normalized codes. Kept next to the file (`PATH.gsq-ids.json`, bound to
    the file's SHA-256), since an update's old reference serves every update."""
    from .tree import build
    digest = sha256_file(path)
    cpath = path + ".gsq-ids.json"
    if cache and os.path.exists(cpath):
        try:
            with open(cpath) as f:
                c = json.load(f)
            if c.get("fasta_sha256") == digest and c.get("profile") == profile:
                return c["sequences"]
        except (OSError, ValueError, KeyError):
            pass
    out = []
    for nm, codes in _sequences(path, profile):
        out.append({"name": nm, "n": len(codes), "id": "0x" + build(codes, profile).id.hex(),
                    "sha256": hashlib.sha256(codes).hexdigest()})
    if cache:
        tmp = cpath + ".tmp%d" % os.getpid()
        try:
            with open(tmp, "w") as f:
                json.dump({"fasta_sha256": digest, "profile": profile, "sequences": out}, f)
            os.replace(tmp, cpath)
        except OSError:
            pass
    return out


def _merge(iv: Sequence[Tuple[int, int]], lo: int, hi: int) -> List[List[int]]:
    out: List[List[int]] = []
    for a, b in sorted((max(lo, a), min(hi, b)) for a, b in iv):
        if b <= a:
            continue
        if out and a <= out[-1][1]:
            out[-1][1] = max(out[-1][1], b)
        else:
            out.append([a, b])
    return out


def new_seams(change: RU.Change) -> List[int]:
    """Positions of R' where a copied piece starts or ends, except where it continues a sequence
    end of both sequences (the output-side counterpart of `reuse.change_boundaries`)."""
    out = []
    for s, e, o0 in change._own:
        if s > 0 or o0 > 0:
            out.append(o0)
        if e < change.n or o0 + (e - s) < change.n2:
            out.append(o0 + (e - s))
    return sorted(set(out))


def preimages(change: RU.Change, a: int, b: int) -> List[Interval]:
    """Input intervals copied into the parts of output [a, b) that pieces cover."""
    out = []
    for o0, o1, kk, s in change.segments:
        if kk != change.input:
            continue
        lo, hi = max(a, o0), min(b, o1)
        if lo < hi:
            out.append((s + lo - o0, s + hi - o0))
    return out


def sequence_plan(change: RU.Change, k: int, window: int) -> dict:
    """The plan entry of one changed sequence (engine/DESIGN.md §2.1, §3)."""
    from . import pipeline as PL
    W = window
    r_ranges, r2 = change.touched_ranges(k)
    old_base = [(a - W, b + k - 1 + W) for a, b, c in r_ranges]
    old_base += [(x - W - k, x + W) for x in RU.change_boundaries(change)]
    new_base = [(a - W, b + k - 1 + W) for a, b in r2]
    new_base += [(o - W - k, o + W) for o in new_seams(change)]
    old_base_m = _merge(old_base, 0, change.n)
    new_base_m = _merge(new_base, 0, change.n2)
    old_z = list(old_base_m)
    for a, b in new_base_m:
        old_z += [list(x) for x in preimages(change, a, b)]
    new_z = list(new_base_m)
    for a, b in old_base_m:
        new_z += [list(x) for x in change.part_images(a, b)]
    moved_old = change.moved_ranges()
    moved_new = []
    for s, e, o0 in change._own:
        if o0 != s and e > s:
            moved_new.append((o0, o0 + (e - s)))
    in_place = sorted((s, e) for s, e, o0 in change._own if o0 == s)
    changed_old, cur = [], 0
    for a, b in in_place:
        if a > cur:
            changed_old.append([cur, a])
        cur = max(cur, b)
    if cur < change.n:
        changed_old.append([cur, change.n])
    # pieces in output order, adjacent ones that continue each other joined (a record across such a
    # split moves by one offset)
    pieces: List[List[int]] = []
    for o0, o1, s in sorted((o0, o1, s) for o0, o1, kk, s in change.segments if kk == change.input):
        if pieces and pieces[-1][1] == o0 and pieces[-1][2] + (pieces[-1][1] - pieces[-1][0]) == s:
            pieces[-1][1] = o1
        else:
            pieces.append([o0, o1, s])
    return {"changed": True, "pieces": pieces,
            "old_zones": _merge(old_z, 0, change.n), "new_zones": _merge(new_z, 0, change.n2),
            "moved_old": [list(x) for x in moved_old], "moved_new": _merge(moved_new, 0, change.n2),
            "changed_output": [list(x) for x in PL.changed_output_intervals(change)],
            "changed_old": changed_old,
            "coordinate_preserving": PL.coordinate_preserving(change),
            "order_preserving": PL.order_preserving(change)}


def export_plan(cert_paths: Sequence[str], old_fasta: str, new_fasta: str, out: Optional[str] = None,
                k: int = 21, w: int = 11, window: int = 2000, pad: int = 1000,
                max_symbols: int = 2_000_000_000, max_steps: int = 200_000_000, cache_ids: bool = True) -> dict:
    """Verify the certificates against both references and write the engine's plan (see the module
    docstring). Returns the plan with a summary under "summary"."""
    import time
    from . import certify as CE
    from .cli import _load_certificate
    t0 = time.perf_counter()
    if k % 2 == 0:
        raise ValueError("k must be odd (minimap2 skips no k-mer of odd length)")
    loaded = [_load_certificate(c, max_symbols, digest=True) for c in cert_paths]
    certs = [c for c, _ in loaded]
    profiles = {int(c["profile"]) for c in certs} or {1}
    if len(profiles) != 1:
        raise ValueError("the certificates use different alphabets")
    profile = profiles.pop()
    old_ids = reference_ids(old_fasta, profile, cache_ids)
    by_id: Dict[str, List[str]] = {}
    for x in old_ids:
        by_id.setdefault(x["id"], []).append(x["name"])
    changes: Dict[str, Tuple[RU.Change, dict, str]] = {}
    t_verify = time.perf_counter()
    for path, (cert, digest) in zip(cert_paths, loaded):
        if not isinstance(cert.get("inputs"), list) or len(cert["inputs"]) != 1:
            raise ValueError("%s: the engine takes certificates with one input (one per changed sequence)" % path)
        ch = RU.Change.of(cert, 0, max_symbols, max_steps)
        hits = by_id.get("0x" + ch.input_id.hex(), [])
        if len(hits) != 1:
            raise ValueError("%s: %s sequences of the old reference have the certificate's input id"
                             % (path, "no" if not hits else "several"))
        if hits[0] in changes:
            raise ValueError("two certificates change %s" % hits[0])
        changes[hits[0]] = (ch, cert, digest, path)
    verify_s = time.perf_counter() - t_verify
    # walk both references in step: changed sequences must equal the certificate's output, the
    # others the old residues
    seqs = []
    t_check = time.perf_counter()
    new_it = _sequences(new_fasta, profile)
    zone_old = zone_new = genome_old = genome_new = 0
    for i, (nm, codes) in enumerate(_sequences(old_fasta, profile)):
        try:
            nm2, codes2 = next(new_it)
        except StopIteration:
            raise ValueError("%s has fewer sequences than %s" % (new_fasta, old_fasta)) from None
        if nm2 != nm:
            raise ValueError("sequence %d is %s in the old reference and %s in the new one: the engine needs the same "
                             "names in the same order" % (i, nm, nm2))
        if old_ids[i]["name"] != nm or old_ids[i]["n"] != len(codes):
            raise ValueError("the id cache of %s does not match it" % old_fasta)
        genome_old += len(codes)
        genome_new += len(codes2)
        if nm in changes:
            ch, cert, digest, _ = changes[nm]
            _, made = CE.materialize(cert, [codes], max_symbols, max_steps, input_ids=[ch.input_id])
            if made != codes2:
                raise ValueError("%s of %s is not the output of its certificate" % (nm, new_fasta))
            e = {"name": nm, "old_len": len(codes), "new_len": len(codes2)}
            e.update(sequence_plan(ch, k, window))
            zone_old += sum(b - a for a, b in e["old_zones"])
            zone_new += sum(b - a for a, b in e["new_zones"])
            seqs.append(e)
        else:
            if hashlib.sha256(codes2).digest() != hashlib.sha256(codes).digest():
                raise ValueError("%s differs between the references but no certificate changes it" % nm)
            seqs.append({"name": nm, "old_len": len(codes), "new_len": len(codes2), "changed": False})
    if next(new_it, None) is not None:
        raise ValueError("%s has more sequences than %s" % (new_fasta, old_fasta))
    check_s = time.perf_counter() - t_check
    plan = {"format": PLAN_FORMAT, "k": k, "w": w, "window": window, "pad": pad,
            "old_reference": {"path": os.path.abspath(old_fasta), "sha256": sha256_file(old_fasta)},
            "new_reference": {"path": os.path.abspath(new_fasta), "sha256": sha256_file(new_fasta)},
            "certificates": [{"path": os.path.abspath(v[3]), "sha256": v[2], "sequence": nm} for nm, v in changes.items()],
            "coordinate_preserving": all(s.get("coordinate_preserving", True) for s in seqs),
            "order_preserving": all(s.get("order_preserving", True) for s in seqs),
            "sequences": seqs,
            "zone_bases_old": zone_old, "zone_bases_new": zone_new, "genome_old": genome_old, "genome_new": genome_new,
            "zones_fraction": max(zone_old / max(1, genome_old), zone_new / max(1, genome_new))}
    if out:
        tmp = out + ".tmp%d" % os.getpid()
        with open(tmp, "w") as f:
            json.dump(plan, f, separators=(",", ":"))
            f.write("\n")
        os.replace(tmp, out)
    plan["summary"] = {"changed_sequences": len(changes), "verify_seconds": verify_s, "check_seconds": check_s,
                       "seconds": time.perf_counter() - t0, "zones_fraction": plan["zones_fraction"],
                       "coordinate_preserving": plan["coordinate_preserving"],
                       "order_preserving": plan["order_preserving"]}
    return plan
