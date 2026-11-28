"""Verifiable histories: a branch's first-parent chain with a certificate for every change of one
sequence (SPEC §10.4).

A light client that trusts one root sequence id (a released reference, say, by its refget alias)
receives a bundle and checks, without the sequences and without the repository, that the head of
the branch is that root plus exactly the certified changes, and who claimed each of them:

* every commit id is recomputed from its fields (tree, parents, author, time, canonical metadata),
  and each commit's first parent is the previous commit, so the chain and its provenance are bound;
* the sequence of the commit's tree is shown by a record proof of the member in the assembly (or
  by the view's id, or it is the tree itself);
* every change of that sequence is certified: a commit whose metadata records the edit script
  (`edit_script`: member, base = the previous sequence, delta) carries a certified receipt for
  APPLY of that delta to the previous sequence, so the recorded script is the certified one; any
  other change (a merge, a commit of a sequence computed elsewhere) carries a splice certificate
  whose first input is the previous sequence. A sequence inserted by reference carries a
  certificate that builds it from its letters, so every input of every certificate is canonical.

By induction from the trusted root (canonical by assumption), every sequence in the chain is the
canonical tree of its content and each differs from the previous one exactly as certified
(THEORY Thm 6). Authorship stays a claim unless commits are signed (THEORY §11).
"""
from __future__ import annotations

from typing import Dict, List, Optional

from . import certify as CE
from . import records as RC
from .repo import Repo, RepoError, canonical_json, commit_id, hx, meta_digest, view_id


class HistoryError(ValueError):
    pass


def _b(x, size: Optional[int] = None) -> bytes:
    """Bytes of a hex string, strictly (CE._hx), optionally of a fixed size."""
    try:
        b = CE._hx(x)
    except CE.CertError as e:
        raise HistoryError(str(e)) from None
    if size is not None and len(b) != size:
        raise HistoryError("expected %d bytes, got %d" % (size, len(b)))
    return b


def _member_sid(repo: Repo, tree: bytes, member: Optional[str]):
    kind = repo.kind_of(tree)
    if kind == "rtree":
        rt = repo.load_rtree(tree)
        if rt.kind != RC.KIND_ASSEMBLY:
            raise RepoError("the commit's tree is a record tree but not an assembly")
        repo.assembly(tree)                               # refuses an assembly that repeats a name
        for i, rec in enumerate(rt.records):
            name, sid, n, mask = RC.parse_assembly_record(rec)
            if name == member:
                return sid, {"member_proof": RC.prove_index(rt, i)}
        raise RepoError("no member %r in the commit's assembly" % member)
    if kind == "view":
        seq, mask = repo.view_parts(tree)
        layers = [[RC.KIND_MASK, hx(mask)]] if mask is not None else []
        return seq, {"view": {"seq": hx(seq), "layers": layers}}
    if kind == "seq":
        return tree, {}
    raise RepoError("unsupported tree kind %r" % kind)


def history_bundle(repo: Repo, head: bytes, member: Optional[str] = None, limit: int = 1000) -> dict:
    """The verifiable history of `member` (an assembly member name; None for sequence or view
    trees) along the first-parent chain ending at commit `head` (at most `limit` commits)."""
    chain: List[dict] = []
    c: Optional[bytes] = head
    while c is not None and len(chain) < limit:
        info = repo.commit_info(c)
        chain.append(info)
        c = info["parents"][0] if info["parents"] else None
    chain.reverse()
    entries: List[dict] = []
    prev: Optional[bytes] = None
    total = 0
    for info in chain:
        sid, how = _member_sid(repo, info["tree"], member)
        e = {"commit": hx(info["commit"]), "tree": hx(info["tree"]), "parents": [hx(p) for p in info["parents"]],
             "author": hx(info["author"]), "time": info["time"], "meta": info["meta"], "sequence": hx(sid), **how}
        if prev is not None and sid != prev:
            es = (info["meta"] or {}).get("edit_script")
            if _records_script(info["meta"], member, prev):
                rid = _b(info["meta"]["edit_script"]["delta"], 32)
                from .derive import OP_APPLY
                trees, recs, refs, _ = repo.derivation_pieces(OP_APPLY, [prev], rid)
                bundle = CE.certify_receipt(repo.get, OP_APPLY, trees, rid, recs, refs, output=repo.seq_tree(sid))
                e["certified_receipt"] = bundle          # carries input_certificates for by-reference insertions
                total += CE.certificate_bytes(bundle["certificate"])
            else:
                script = repo.diff(prev, sid)
                cert = repo.certify_edit(prev, script, sid)
                e["certificate"] = cert
                total += CE.certificate_bytes(cert)
        entries.append(e)
        prev = sid
    return {"gsq": 3, "kind": "history", "member": member, "root_sequence": entries[0]["sequence"] if entries else None,
            "head": hx(head), "entries": entries, "certificate_bytes": total}


def _records_script(meta, member, prev: Optional[bytes]) -> bool:
    """Whether commit metadata records the edit script of `member` from the sequence `prev`."""
    es = meta.get("edit_script") if isinstance(meta, dict) else None
    if not isinstance(es, dict) or es.get("member") != member or prev is None:
        return False
    try:
        return CE._hx(es.get("base")) == prev
    except CE.CertError:
        return False


def verify_history(bundle: dict, trusted_root: Optional[str] = None, max_symbols: Optional[int] = None,
                   max_steps: Optional[int] = None) -> dict:
    """Check a history bundle; returns {head, root, sequence, commits, changes}. Raises HistoryError.

    Accepted means: the commits form a first-parent chain whose ids hash from their fields; the
    member's sequence in each commit is as stated; each change is certified from the previous
    sequence (by a certified receipt for the commit's recorded edit script, if it records one); so
    if the root sequence is canonical (trusted), every later one is the canonical tree of the root
    with the certified changes applied in order. What it cannot show: that an assembly has no other
    member of the same name (a member proof shows one record), and who wrote a commit."""
    if not isinstance(bundle, dict) or not CE._is_gsq3(bundle) or bundle.get("kind") != "history":
        raise HistoryError("not a gl1-seq history bundle")
    try:
        return _verify_history(bundle, trusted_root, max_symbols, max_steps)
    except HistoryError:
        raise
    except CE.CertError as e:
        raise HistoryError(str(e)) from None
    except (KeyError, TypeError, AttributeError, IndexError, ValueError) as e:
        raise HistoryError("malformed history bundle: %s %s" % (type(e).__name__, e)) from None


def _entry(k: int, f, *args):
    """Run a nested check of entry k, naming the entry in its error."""
    try:
        return f(*args)
    except CE.CertError as x:
        raise HistoryError("entry %d: %s" % (k, x)) from None


def _verify_history(bundle: dict, trusted_root: Optional[str], max_symbols: Optional[int],
                    max_steps: Optional[int]) -> dict:
    member = bundle.get("member")
    if member is not None and not isinstance(member, str):
        raise HistoryError("member must be a name or null")
    entries = bundle.get("entries")
    if not isinstance(entries, list) or not entries:
        raise HistoryError("empty history")
    prev_commit = prev_sid = None
    changes = 0
    for k, e in enumerate(entries):
        if not isinstance(e, dict):
            raise HistoryError("entry %d is not an object" % k)
        try:
            if e["meta"] is None:
                raise HistoryError("commit without metadata")
            md = meta_digest(e["meta"])
            if not isinstance(e["parents"], list):
                raise HistoryError("parents must be a list")
            cid = commit_id(_b(e["tree"], 32), [_b(p, 32) for p in e["parents"]], _b(e["author"], 20),
                            CE._uint(e["time"], "commit time"), md)
        except HistoryError as x:
            raise HistoryError("entry %d: %s" % (k, x)) from None
        except (KeyError, ValueError, TypeError) as x:
            raise HistoryError("entry %d: %s" % (k, x)) from None
        if cid != _b(e["commit"], 32):
            raise HistoryError("entry %d: commit id does not hash from its fields" % k)
        if prev_commit is not None and (not e["parents"] or _b(e["parents"][0], 32) != prev_commit):
            raise HistoryError("entry %d: first parent is not the previous commit" % k)
        tree = _b(e["tree"], 32)
        if "member_proof" in e:
            p = e["member_proof"]
            if _b(p["rtree"], 32) != tree or type(p.get("rkind")) is not int or p["rkind"] != RC.KIND_ASSEMBLY:
                raise HistoryError("entry %d: the member proof is not for the commit's assembly" % k)
            try:
                name, sid, n, mask = RC.parse_assembly_record(RC.verify_index(p))
            except (RC.RecordError, ValueError, KeyError, TypeError) as x:
                raise HistoryError("entry %d: member proof: %s" % (k, x)) from None
            if name != member:
                raise HistoryError("entry %d: the proof shows member %r" % (k, name))
        elif "view" in e:
            v = e["view"]
            sid = _b(v["seq"], 32)
            layers = [(CE._uint(kd, "layer kind"), _b(x, 32)) for kd, x in v["layers"]]
            if view_id(sid, layers) != tree:
                raise HistoryError("entry %d: view id mismatch" % k)
        else:
            if member is not None:
                raise HistoryError("entry %d: a member history needs a member proof" % k)
            sid = tree
        if _b(e["sequence"], 32) != sid:
            raise HistoryError("entry %d: stated sequence differs from the tree's" % k)
        if prev_sid is not None and sid != prev_sid:
            changes += 1
            extra_certs = e.get("input_certificates") or {}
            if not isinstance(extra_certs, dict):
                raise HistoryError("entry %d: input_certificates must be an object" % k)
            extra_by_id = {_b(key, 32): v for key, v in extra_certs.items()}
            if "certified_receipt" in e and "certificate" in e:
                raise HistoryError("entry %d: a change carries one proof, a certified receipt or a certificate" % k)
            if _records_script(e["meta"], member, prev_sid):
                # the commit names its edit script: only a certified receipt for exactly that
                # script certifies it (a plain certificate would prove some piece table, not this one)
                b = e.get("certified_receipt")
                if not isinstance(b, dict):
                    raise HistoryError("entry %d: the commit records an edit script but carries no certified receipt" % k)
                es = e["meta"]["edit_script"]
                if b.get("op") != "apply" or [_b(x, 32) for x in b.get("inputs", [])] != [prev_sid]:
                    raise HistoryError("entry %d: the receipt does not apply a delta to the previous sequence" % k)
                if _b(es.get("delta"), 32) != _b(b.get("params"), 32):
                    raise HistoryError("entry %d: the receipt is not the edit the commit records" % k)
                if extra_certs and "input_certificates" not in b:
                    b = dict(b, input_certificates=extra_certs)      # bundles of v3.1.0 kept them on the entry
                s = _entry(k, CE.verify_receipt_bundle, b, max_symbols, max_steps)
                if _b(s["output"], 32) != sid:
                    raise HistoryError("entry %d: the receipt's output is not the commit's sequence" % k)
                unproven = [x for x in s["assumes_canonical"] if _b(x, 32) != prev_sid]
                if unproven:
                    raise HistoryError("entry %d: inserted sequence %s is not certified from its letters" % (k, unproven[0]))
            elif "certificate" in e:
                s = _entry(k, CE.verify_certificate, e["certificate"], max_symbols, max_steps)
                if _b(s["output"], 32) != sid:
                    raise HistoryError("entry %d: the certificate's output is not the commit's sequence" % k)
                ins = [_b(x, 32) for x in s["inputs"]]
                if not ins or ins[0] != prev_sid:
                    raise HistoryError("entry %d: the certificate's first input must be the previous sequence" % k)
                for extra in dict.fromkeys(ins[1:]):
                    if extra == prev_sid:
                        continue
                    ic = extra_by_id.get(extra)
                    if ic is None:
                        raise HistoryError("entry %d: input %s is neither the previous sequence nor certified" % (k, hx(extra)))
                    si = _entry(k, CE.verify_certificate, ic, max_symbols, max_steps)
                    if _b(si["output"], 32) != extra or si["inputs"]:
                        raise HistoryError("entry %d: inserted sequence must be built from letters alone" % k)
            elif "certified_receipt" in e:
                raise HistoryError("entry %d: a certified receipt for an edit script the commit does not record" % k)
            else:
                raise HistoryError("entry %d: an uncertified change" % k)
        prev_commit, prev_sid = cid, sid
    root = entries[0]["sequence"]
    if "root_sequence" in bundle and _b(bundle["root_sequence"], 32) != _b(root, 32):
        raise HistoryError("root_sequence is not the first entry's sequence")
    if "head" in bundle and _b(bundle["head"], 32) != prev_commit:
        raise HistoryError("head is not the last entry's commit")
    if trusted_root is not None and _b(root, 32) != _b(trusted_root, 32):
        raise HistoryError("the history does not start at the trusted root")
    return {"head": hx(prev_commit), "root": hx(_b(root, 32)), "sequence": hx(prev_sid), "commits": len(entries),
            "changes": changes, "member": member}


def lift_history(bundle: dict, intervals, strict: bool = True, trusted_root: Optional[str] = None,
                 max_symbols: Optional[int] = None, max_steps: Optional[int] = None) -> dict:
    """Verify a history bundle, then carry intervals [a, b) of the root sequence through every
    certified change to the head. Returns the verify_history summary plus `lifted`: for each
    interval, its images in the head's coordinates, in order (none if no change copies it whole,
    strict, or at all, loose). Every image is backed by the certificates: the symbols are identical
    to the root's. No image is not a proof that the symbols are absent from the head."""
    summary = verify_history(bundle, trusted_root, max_symbols, max_steps)
    try:
        cur = [[iv] for iv in CE._check_intervals(intervals)]
    except CE.CertError as e:
        raise HistoryError(str(e)) from None
    prev: Optional[bytes] = None
    for e in bundle["entries"]:
        sid = _b(e["sequence"], 32)
        if prev is not None and sid != prev:
            cert = e["certified_receipt"]["certificate"] if "certified_receipt" in e else e["certificate"]
            _, inputs, pieces, _, _, _ = CE._parse(cert)
            ks = [i for i, t in enumerate(inputs) if t.id == prev]
            segs = CE._segments(cert, pieces)
            # verify_history made the previous sequence the first input; images through it, in order
            cur = [sorted(img for iv in imgs for img in CE.lift(segs, [iv], ks[0], strict)[0]) if ks else []
                   for imgs in cur]
        prev = sid
    summary["lifted"] = [[list(x) for x in imgs] for imgs in cur]
    return summary
