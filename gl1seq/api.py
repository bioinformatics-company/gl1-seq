"""One JSON-in / JSON-out service layer shared by the `gsq` CLI and the MCP server.

Every function takes plain JSON values (ids as 0x-hex strings, sequences as letters) and returns
a JSON-serializable dict whose ids an agent can hand to another agent, a contract or a proof
verifier.

Content writes (storing, editing or deriving without a commit) are pure functions of their
inputs: a repeated call returns the same ids. Writes that move a branch are compare-and-swap.
The branch must still point at the commit the write started from: the commit `ref` names, or
`expected`, the commit id the caller read. Otherwise nothing is committed and the error says
where the branch is now. A repeated call that finds its own earlier commit on the branch returns
that commit instead of committing twice.
"""
from __future__ import annotations

import json
import os
import re
from typing import Any, Dict, List, Optional, Sequence

from . import alphabet as A
from . import binary as BIN
from . import certify as CE
from . import delta as DL
from . import derive as DV
from . import interop as IO
from . import proof as P
from . import records as RC
from .repo import Repo, RepoError, canonical_json, hx
from .tree import seq_id

MAX_LETTERS = 1_000_000          # largest range returned inline (ask for ranges, not genomes)
MAX_VERIFY = 300_000_000         # longest range a proof may claim here (a human chromosome is at most 249 Mb)
MAX_CERT_SYMBOLS = 50_000_000    # most symbols a certificate check may decode and compare here
MAX_CERT_STEPS = 4_000_000       # most walk steps (SPEC §9.1); the largest benchmark certificate needs far fewer
MAX_INTERVALS = 100_000          # most intervals one call may lift or trace through a certificate


class ApiError(ValueError):
    pass


def _b(x: Optional[str]) -> Optional[bytes]:
    if x is None:
        return None
    x = x[2:] if x.startswith("0x") else x
    return bytes.fromhex(x)


def _author(a: Optional[str]) -> bytes:
    if not a:
        return b"\0" * 20
    b = _b(a)
    if len(b) != 20:
        raise ApiError("author must be a 20-byte address")
    return b


class Service:
    def __init__(self, path: Optional[str] = None, allow_paths: Optional[Sequence[str]] = None):
        """`allow_paths`: directories whose files may be read on a caller's behalf (FASTA imports);
        None means any path (the CLI, run by the user). The MCP server always sets it."""
        self.path = path or os.environ.get("GSQ_REPO") or os.path.join(os.getcwd(), ".gsq")
        self.repo = Repo(self.path)
        self.allow = None if allow_paths is None else [os.path.realpath(p) for p in allow_paths]

    def _readable(self, path: str) -> str:
        real = os.path.realpath(path)
        if self.allow is not None and not any(real == r or real.startswith(r.rstrip(os.sep) + os.sep)
                                              for r in self.allow):
            raise ApiError(f"{path!r} is outside the directories this server may read ({os.pathsep.join(self.allow)}); "
                           f"set GSQ_ALLOW to change them")
        return real

    # ------------------------------------------------------------------ helpers
    def _seq(self, ref: str) -> bytes:
        return self.repo.resolve_seq(ref)

    def _profile(self, sid: bytes):
        return A.get_profile(self.repo.seq_info(sid)["profile"])

    def _letters_to_codes(self, letters: str, prof) -> bytes:
        codes, _ = A.normalize(letters, prof)
        return codes

    # ------------------------------------------------------------------ branch writes
    def _lease(self, expected: Optional[str]) -> Optional[bytes]:
        """The commit a caller says a branch points at (None: not given; b"": the branch must not
        exist yet). Only commit ids are accepted: a branch name would always match itself."""
        if expected is None:
            return None
        e = expected.strip().lower()
        if e in ("", "0x", "none", "null"):
            return b""
        h = self.repo._by_prefix(e)
        if h is None or self.repo.kind_of(h) != "commit":
            raise ApiError(f"expected must be a commit id you read (hex), or '' for a new branch; got {expected!r}")
        return h

    def _at(self, rev: str, branch: Optional[str], lease: Optional[bytes]) -> bytes:
        """Resolve the revision a write starts from. With a lease, a revision naming the branch being
        written means the leased commit: the caller's coordinates refer to the version it read."""
        if lease and branch is not None:
            m = re.match(r"^(.*?)((?:[~^]\d*)*)$", rev)
            root, ops = m.group(1), m.group(2)
            if root == branch or (root in ("", "HEAD") and self.repo.head() == branch):
                return self.repo.resolve(hx(lease) + ops)
        return self.repo.resolve(rev)

    def _want(self, lease: Optional[bytes], fallback: Optional[bytes]) -> Optional[bytes]:
        return (lease or None) if lease is not None else fallback

    @staticmethod
    def _moved(branch: str, want: Optional[bytes], cur: Optional[bytes], tree: Optional[bytes]) -> str:
        msg = (f"branch {branch} moved: expected {hx(want) if want else 'no branch'}, found "
               f"{hx(cur) if cur else 'no branch'}; nothing was committed.")
        if tree is not None:
            msg += (f" Your result is tree {hx(tree)}: commit it to another branch and merge, or redo the"
                    f" change on {hx(cur) if cur else 'a new branch'}.")
        return msg

    def _commit_to_branch(self, branch: str, tree: bytes, message: str, parents: List[bytes], author,
                          meta: Optional[dict], want: Optional[bytes], skip_noop: bool = False) -> dict:
        """Commit `tree` and move `branch` from `want` to it by compare-and-swap (want None: the
        branch must not exist). A retry whose commit is already on the branch returns it."""
        auth = _author(author)
        cur = self.repo.get_ref(branch)
        if cur != want:
            done = self.repo.find_write(cur, want, tree, parents, auth, message, meta)
            if done is not None:
                return {"commit": hx(done), "branch": branch, "parent": hx(parents[0]) if parents else None,
                        "retried": True}
            raise ApiError(self._moved(branch, want, cur, tree))
        if skip_noop and want is not None and self.repo.tree_of(want) == tree:
            return {"commit": hx(want), "branch": branch, "unchanged": True}
        cid = self.repo.commit(tree, message, parents=parents, author=auth, meta=meta)
        try:
            self.repo.update_ref(branch, cid, want)
        except RepoError:
            raise ApiError(self._moved(branch, want, self.repo.get_ref(branch), tree)) from None
        return {"commit": hx(cid), "branch": branch, "parent": hx(parents[0]) if parents else None}

    def _maybe_commit(self, tree: bytes, message: Optional[str], branch: Optional[str], author, meta,
                      lease: Optional[bytes] = None, base: Optional[bytes] = None) -> dict:
        """Commit a write's result on a branch, on top of the commit it started from."""
        if not message:
            return {}
        branch = branch or self.repo.head()
        cur = self.repo.get_ref(branch)
        if lease is not None:
            want = lease or None
        elif base is not None:
            want = base if cur is not None else None     # a new branch may start at any commit
        else:
            want = cur
        parent = base if base is not None else want
        if want is not None and parent != want:
            raise ApiError(f"the change was made to {hx(parent)} but {branch} is expected at {hx(want)}; "
                           f"edit the branch's version, or commit elsewhere and merge")
        if want is None and parent is not None and self.repo.tree_of(parent) == tree:
            # nothing changed: a new branch starts at the commit the change was made to
            try:
                self.repo.update_ref(branch, parent, None)
            except RepoError:
                cur = self.repo.get_ref(branch)
                if cur != parent:
                    raise ApiError(self._moved(branch, None, cur, tree)) from None
            return {"commit": hx(parent), "branch": branch, "unchanged": True}
        return self._commit_to_branch(branch, tree, message, [parent] if parent else [], author, meta, want,
                                      skip_noop=True)

    def _commit_of(self, ref: str) -> Optional[bytes]:
        """The commit the revision part of `ref` names, if it names one."""
        try:
            h = self.repo.resolve(ref.partition(":")[0] or self.repo.head())
        except RepoError:
            return None
        return h if self.repo.kind_of(h) == "commit" else None

    # ------------------------------------------------------------------ sequences
    def add(self, sequence: Optional[str] = None, fasta_path: Optional[str] = None, profile: str = "dna",
            name: Optional[str] = None, message: Optional[str] = None, branch: Optional[str] = None,
            author: Optional[str] = None, meta: Optional[dict] = None, expected: Optional[str] = None) -> dict:
        prof = A.get_profile(profile)
        if (sequence is None) == (fasta_path is None):
            raise ApiError("give exactly one of sequence or fasta_path")
        if expected is not None and not message:
            raise ApiError("expected guards a commit: give message (and branch)")
        lease = self._lease(expected)
        if fasta_path:
            res = self.repo.add_fasta(self._readable(fasta_path), prof)
            out = {"assembly": hx(res["assembly_id"]), "sequences": res["records"]}
            tree = res["assembly_id"]
        else:
            r = self.repo.add_text(sequence, prof, name)
            out = {k: (hx(v) if isinstance(v, bytes) else v) for k, v in r.items()}
            out["profile"] = prof.name
            tree = r.get("view_id") or r["id"]
        out.update(self._maybe_commit(tree, message, branch, author, meta, lease))
        return out

    def get(self, ref: str, start: int = 0, end: Optional[int] = None, proof: bool = False,
            soft_mask: bool = True) -> dict:
        h, mask = self.repo.resolve_masked(ref)
        info = self.repo.seq_info(h)
        end = info["n"] if end is None else min(int(end), info["n"])
        start = max(0, int(start))
        if end - start > MAX_LETTERS:
            raise ApiError(f"range too long ({end - start}); ask for at most {MAX_LETTERS} symbols")
        out = {"id": hx(h), "profile": A.get_profile(info["profile"]).name, "n": info["n"], "start": start,
               "end": end, "sequence": self.repo.text(h, start, end, mask if soft_mask else None)}
        c = self._commit_of(ref)
        if c is not None:
            out["commit"] = hx(c)            # pass as `expected` to a write based on this read
        if proof:
            out["proof"] = self.repo.prove(h, start, end)
        return out

    def info(self, ref: str) -> dict:
        h = self.repo.resolve(ref)
        kind = self.repo.kind_of(h)
        out: Dict[str, Any] = {"id": hx(h), "kind": kind}
        if kind == "seq":
            i = self.repo.seq_info(h)
            out.update({"profile": A.get_profile(i["profile"]).name, "n": i["n"], "top": hx(i["top"]),
                        "materialized": i["materialized"], "receipt": hx(i["receipt"]), "name": i["name"]})
        elif kind == "rtree":
            i = self.repo.rtree_info(h)
            out.update({"record_kind": i["kind_name"], "count": i["count"], "top": hx(i["top"])})
            if i["kind"] == RC.KIND_ASSEMBLY:
                out["members"] = [{"name": e["name"], "id": hx(e["id"]), "n": e["n"], "mask": hx(e["mask"])}
                                  for e in self.repo.assembly(h)[:1000]]
        elif kind == "commit":
            c = self.repo.commit_info(h)
            out.update({"tree": hx(c["tree"]), "parents": [hx(p) for p in c["parents"]], "author": hx(c["author"]),
                        "time": c["time"], "message": c["message"], "meta": c["meta"],
                        "tree_kind": self.repo.kind_of(c["tree"])})
        elif kind == "receipt":
            r = self.repo.receipt(h)
            out.update({"op": DV.OP_NAMES[r["op"]], "inputs": [hx(x) for x in r["inputs"]],
                        "params": hx(r["params"]), "output": hx(r["output"])})
        return out

    def edit(self, ref: str, edits: List[dict], member: Optional[str] = None, message: Optional[str] = None,
             branch: Optional[str] = None, author: Optional[str] = None, meta: Optional[dict] = None,
             expected: Optional[str] = None, certify: bool = False) -> dict:
        rev, sep, name = ref.partition(":")
        if sep:
            if member is not None and member != name:
                raise ApiError("name the member once: as REV:NAME or as member")
            member = name
        if expected is not None and not message:
            raise ApiError("expected guards a commit: give message (and branch)")
        lease = self._lease(expected)
        target = (branch or self.repo.head()) if message else None
        h = self._at(rev, target, lease)
        base = h if self.repo.kind_of(h) == "commit" else None
        tree = self.repo.tree_of(h) if base is not None else h
        kind = self.repo.kind_of(tree)
        if message and base is None:
            # The edit starts from content named by id, not from a commit. It may be committed only
            # where that content is the branch's version: on top of any other version, committing the
            # result would silently undo whatever changed there since.
            at = (lease or None) if lease is not None else self.repo.get_ref(target)
            if at is not None and self.repo.tree_of(at) != tree:
                where = f"{target}:{member}" if member else target
                raise ApiError(f"the edit names {hx(tree)}, but {target} is at {hx(at)} whose tree is "
                               f"{hx(self.repo.tree_of(at))}: committing would undo the changes made since. "
                               f"Edit the branch's version (ref {where!r}, expected {hx(at)!r}), or commit "
                               f"to a new branch and merge")

        def script(sid):
            prof = self._profile(sid)
            return [DL.Edit(int(e["pos"]), int(e.get("del", 0)), self._letters_to_codes(e.get("ins", ""), prof))
                    for e in edits]

        if member is not None:
            if kind != "rtree":
                raise ApiError(f"{rev} is a {kind}, not an assembly; drop the member")
            entries = {e["name"]: e for e in self.repo.assembly(tree)}
            if member not in entries:
                raise ApiError(f"no member {member!r}")
            old_sid = entries[member]["id"]
            eds = script(old_sid)
            new = self.repo.edit_assembly(tree, member, eds)
            out = {"assembly": hx(new), "member": member,
                   "sequence": hx({x["name"]: x for x in self.repo.assembly(new)}[member]["id"])}
        elif kind == "view":
            old_sid, _ = self.repo.view_parts(tree)
            eds = script(old_sid)
            new = self.repo.edit_view(tree, eds)
            nsid = self.repo.view_parts(new)[0] if self.repo.kind_of(new) == "view" else new
            out = {"id": hx(nsid), "view": hx(new), "n": self.repo.seq_info(nsid)["n"]}
        elif kind == "seq":
            old_sid = tree
            eds = script(tree)
            new = self.repo.edit(tree, eds)
            out = {"id": hx(new), "n": self.repo.seq_info(new)["n"]}
        else:
            raise ApiError(f"{ref} is a {kind}; name an assembly member (REV:NAME) or a sequence")
        if base is not None:
            out["base"] = hx(base)
        if certify:
            new_sid = bytes.fromhex((out.get("sequence") or out["id"])[2:])
            out["certificate"] = self.repo.certify_edit(old_sid, DL.canonicalize(eds, self.repo.seq_info(old_sid)["n"]), new_sid)
        if message and new != tree:
            # bind the edit as made, so blame and audits need not guess it back from a diff
            eds = DL.canonicalize(eds, self.repo.seq_info(old_sid)["n"])
            meta = dict(meta or {})
            meta["edit_script"] = {"member": member, "base": hx(old_sid), "delta": hx(self.repo.store_script(old_sid, eds))}
            out["edit_script"] = meta["edit_script"]["delta"]
        out.update(self._maybe_commit(new, message, target, author, meta, lease, base))
        return out

    def diff(self, a: str, b: str, max_edits: int = 200) -> dict:
        ta, tb = self.repo.resolve_tree(a), self.repo.resolve_tree(b)
        return self.repo.diff_trees(ta, tb, max_edits=max_edits)

    def merge(self, ours: str, theirs: str, message: str = "merge", prefer: Optional[str] = None,
              branch: Optional[str] = None, author: Optional[str] = None, meta: Optional[dict] = None,
              expected: Optional[str] = None) -> dict:
        if expected is not None and not branch:
            raise ApiError("expected guards a branch move: give branch")
        lease = self._lease(expected)
        o, t = self._at(ours, branch, lease), self.repo.resolve(theirs)
        if self.repo.kind_of(o) != "commit" or self.repo.kind_of(t) != "commit":
            raise ApiError("merge takes two commits (use refs or commit ids); for sequences use merge3")
        auth = _author(author)
        want = None
        if branch:
            want = self._want(lease, o if self.repo.get_ref(branch) is not None else None)
            if want is not None and want != o:
                raise ApiError(f"ours is {hx(o)} but {branch} is expected at {hx(want)}; "
                               f"merge into the branch's commit (ours={branch})")
        res = self.repo.merge_commits(o, t, message, auth, prefer, meta)
        out = {"commit": hx(res.get("commit")), "conflicts": res["conflicts"],
               "fast_forward": res.get("fast_forward", False), "up_to_date": res.get("up_to_date", False),
               "base": res.get("base")}
        if res.get("tree"):
            out["tree"] = hx(res["tree"])
        if branch and res.get("commit") and not res["conflicts"]:
            new, cur = res["commit"], self.repo.get_ref(branch)
            if cur == new:
                pass                                     # already there (a repeated fast-forward)
            elif cur != want:
                if not res.get("tree"):
                    # a fast-forward or up-to-date merge: done if the branch already contains its result
                    done = new if cur is not None and self.repo.is_ancestor(new, cur) else None
                else:
                    done = self.repo.find_write(cur, want, res["tree"], [o, t], auth, message, res["meta"])
                if done is None:
                    raise ApiError(self._moved(branch, want, cur, res.get("tree")))
                out.update({"commit": hx(done), "retried": True})
            else:
                try:
                    self.repo.update_ref(branch, new, want)
                except RepoError:
                    raise ApiError(self._moved(branch, want, self.repo.get_ref(branch), res.get("tree"))) from None
            out["branch"] = branch
        return out

    def merge3(self, base: str, ours: str, theirs: str, prefer: Optional[str] = None) -> dict:
        res = self.repo.merge(self._seq(base), self._seq(ours), self._seq(theirs), prefer)
        return {"merged": hx(res["merged"]), "conflicts": res["conflicts"]}

    # ------------------------------------------------------------------ history
    def commit(self, tree: str, message: str, parents: Optional[List[str]] = None, author: Optional[str] = None,
               meta: Optional[dict] = None, branch: Optional[str] = None, expected: Optional[str] = None) -> dict:
        if expected is not None and not branch:
            raise ApiError("expected guards a branch move: give branch")
        lease = self._lease(expected)
        t = self.repo.resolve_tree(tree)
        if parents is None:
            want = self._want(lease, self.repo.get_ref(branch)) if branch else None
            ps = [want] if want else []
        else:
            ps = [self.repo.resolve(p) for p in parents]
            if any(self.repo.kind_of(p) != "commit" for p in ps):
                raise ApiError("parents must be commits")
            # a new branch may start anywhere; an existing one only moves forward from its first parent
            want = self._want(lease, (ps[0] if ps else None) if branch and self.repo.get_ref(branch) else None)
            if branch and lease and (not ps or ps[0] != lease):
                raise ApiError(f"the first parent must be {branch}'s head {hx(lease)}: a commit only moves a "
                               f"branch forward (to move it elsewhere, use branch with expected)")
        if branch:
            cur = self.repo.get_ref(branch)
            if parents is None and lease is None and cur is not None:
                ci = self.repo.commit_info(cur)          # a repeated call: the head is this very commit
                if self.repo.same_write(cur, t, ci["parents"], _author(author), message, meta):
                    return {"commit": hx(cur), "tree": hx(t), "branch": branch,
                            "parent": hx(ci["parents"][0]) if ci["parents"] else None, "retried": True}
            out = {"tree": hx(t)}
            out.update(self._commit_to_branch(branch, t, message, ps, author, meta, want))
            return out
        cid = self.repo.commit(t, message, parents=ps, author=_author(author), meta=meta)
        return {"commit": hx(cid), "tree": hx(t)}

    def log(self, ref: Optional[str] = None, limit: int = 20) -> dict:
        start = self.repo.resolve(ref or self.repo.head())
        return {"commits": self.repo.log(start, limit)}

    def branch(self, name: Optional[str] = None, commit: Optional[str] = None,
               expected: Optional[str] = None, force: bool = False) -> dict:
        if name is None:
            return {"head": self.repo.head(), "branches": {k: hx(v) for k, v in self.repo.refs().items()}}
        if commit is None:
            return {"branch": name, "commit": hx(self.repo.get_ref(name))}
        new = self.repo.resolve(commit)
        if self.repo.kind_of(new) != "commit":
            raise ApiError(f"{commit} is not a commit")
        cur = self.repo.get_ref(name)
        if force:
            self.repo.set_ref(name, new)
        elif cur == new:
            return {"branch": name, "commit": hx(new), "previous": hx(cur), "unchanged": True}
        else:
            lease = self._lease(expected)
            want = self._want(lease, cur)
            try:
                self.repo.update_ref(name, new, want)
            except RepoError:
                raise ApiError(self._moved(name, want, self.repo.get_ref(name), None)) from None
        return {"branch": name, "commit": hx(new), "previous": hx(cur)}

    # ------------------------------------------------------------------ proofs and ids
    def prove(self, ref: str, start: int, end: int) -> dict:
        p = self.repo.prove(self._seq(ref), int(start), int(end))
        p["bytes"] = P.proof_size(p)
        return p

    def verify_proof(self, proof: dict) -> dict:
        try:
            codes, text = P.verify(proof, max_range=MAX_VERIFY)
        except Exception as e:      # any failure is a verdict, not a crash
            return {"valid": False, "error": str(e)}
        return {"valid": True, "id": proof["id"], "start": proof["start"], "end": proof["end"],
                "sequence": text if len(text) <= MAX_LETTERS else None}

    def aliases(self, ref: str) -> dict:
        sid = self._seq(ref)
        out = self.repo.aliases(sid)
        return out

    def seqcol(self, ref: str) -> dict:
        """GA4GH sequence-collection (seqcol 1.0.0, recommended schema) digests of an assembly, a
        commit's tree or a sequence: the level-0 digest names the collection in seqcol services."""
        try:
            return self.repo.seqcol(self.repo.resolve_tree(ref))
        except (RepoError, ValueError) as e:
            raise ApiError(str(e)) from None

    def find(self, query: str) -> dict:
        q = query.strip()
        hits = []
        if q.startswith("SQ."):
            for (sid,) in self.repo.db.execute("SELECT id FROM seqs"):
                info = self.repo.seq_info(sid)
                if IO.refget_id(self.repo.codes(sid), info["profile"]) == q:
                    hits.append(hx(sid))
            return {"query": q, "matches": hits}
        try:
            return {"query": q, "matches": [hx(self.repo.resolve(q))]}
        except RepoError as e:
            return {"query": q, "matches": [], "note": str(e)}

    def liftover(self, source: str, target: str, intervals: List[List[int]], strict: bool = True) -> dict:
        a, b = self._seq(source), self._seq(target)
        res = self.repo.liftover(a, b, [(int(s), int(e)) for s, e in intervals], strict)
        return {"source": hx(a), "target": hx(b),
                "intervals": [None if r is None else list(r) for r in res]}

    def blame(self, ref: str, start: int = 0, end: Optional[int] = None, max_commits: int = 10_000) -> dict:
        """Which commit (author, time, message, provenance) last changed each base of a range."""
        rev, sep, name = ref.partition(":")
        cid = self.repo.resolve(rev or self.repo.head())
        if self.repo.kind_of(cid) != "commit":
            raise ApiError("blame needs a commit or branch, optionally with :NAME")
        sid = self.repo.member_seq(self.repo.tree_of(cid), name if sep else None)
        if sid is None:
            raise ApiError(f"no sequence {name!r} at {rev}")
        n = self.repo.seq_info(sid)["n"]
        end = n if end is None else min(int(end), n)
        segs = self.repo.blame(cid, name if sep else None, int(start), end, max_commits)
        commits = {}
        for _, _, c in segs:
            if c not in commits:
                ci = self.repo.commit_info(c)
                commits[c] = {"commit": hx(c), "message": ci["message"], "author": hx(ci["author"]),
                              "time": ci["time"], "meta": ci["meta"]}
        return {"ref": ref, "sequence": hx(sid), "start": int(start), "end": end,
                "segments": [{"start": a, "end": b, "commit": hx(c)} for a, b, c in segs],
                "commits": list(commits.values())}

    def search(self, ref: str, pattern: str, start: int = 0, end: Optional[int] = None,
               both_strands: bool = True, max_hits: int = 1000) -> dict:
        """Positions of a motif (IUPAC-aware for nucleotides) on one or both strands."""
        sid = self._seq(ref)
        prof = self._profile(sid)
        pat = self._letters_to_codes(pattern, prof)
        max_hits = max(1, min(int(max_hits), 100_000))
        hits = self.repo.search(sid, pat, int(start), end, both_strands, max_hits + 1)
        return {"sequence": hx(sid), "pattern": pattern, "length": len(pat), "truncated": len(hits) > max_hits,
                "hits": [{"pos": p, "end": p + len(pat), "strand": st} for p, st in hits[:max_hits]]}

    # ------------------------------------------------------------------ derivations
    def derive(self, op: str, inputs: List[str], start: Optional[int] = None, end: Optional[int] = None,
               frame: int = 0, table: int = 1, to_stop: bool = False, to_profile: Optional[str] = None,
               edits: Optional[List[dict]] = None, materialize: bool = True, certify: bool = False) -> dict:
        ops = {v: k for k, v in DV.OP_NAMES.items()}
        if op not in ops:
            raise ApiError(f"op must be one of {sorted(ops)}")
        code = ops[op]
        ids = [self._seq(x) for x in inputs]
        if code == DV.OP_APPLY:
            prof = self._profile(ids[0])
            eds = [DL.Edit(int(e["pos"]), int(e.get("del", 0)), self._letters_to_codes(e.get("ins", ""), prof))
                   for e in (edits or [])]
            res = self.repo.apply_delta(ids[0], eds, materialize)
        else:
            if code == DV.OP_SLICE:
                params = DV.slice_params(int(start or 0), int(end if end is not None else self.repo.seq_info(ids[0])["n"]))
            elif code == DV.OP_TRANSLATE:
                params = DV.translate_params(int(frame), int(table), bool(to_stop))
            elif code == DV.OP_CONVERT:
                params = bytes([A.get_profile(to_profile or "rna").id])
            else:
                params = b""
            res = self.repo.derive(code, ids, params, materialize)
        if certify:
            res["certified_receipt"] = self.repo.certify_receipt(res["receipt"])
        return {k: (hx(v) if isinstance(v, bytes) else v) for k, v in res.items()}

    # ------------------------------------------------------------------ certificates
    def certify(self, receipt: Optional[str] = None, base: Optional[str] = None, edits: Optional[List[dict]] = None,
                target: Optional[str] = None, binary: bool = False) -> dict:
        """A certified receipt for a stored receipt, or a splice certificate that `target` (by default
        the result) is `base` with `edits` applied (SPEC §9.1)."""
        if receipt is not None:
            if base is not None or edits is not None:
                raise ApiError("give a receipt, or a base and edits, not both")
            try:
                out = self.repo.certify_receipt(self.repo.resolve(receipt))
            except (RepoError, CE.CertError) as e:
                raise ApiError(str(e)) from None
        elif base is not None:
            sid = self._seq(base)
            prof = self._profile(sid)
            eds = [DL.Edit(int(e["pos"]), int(e.get("del", 0)), self._letters_to_codes(e.get("ins", ""), prof))
                   for e in (edits or [])]
            try:
                out = self.repo.certify_edit(sid, eds, self._seq(target) if target else None)
            except (RepoError, CE.CertError, ValueError) as e:
                raise ApiError(str(e)) from None
        else:
            raise ApiError("give a receipt, or a base and edits")
        if binary:
            cert = out.get("certificate", out)
            if cert.get("kind") != "splice":
                raise ApiError("only splice certificates have a binary form")
            data = BIN.encode_certificate_compact(cert)      # kind 0x03; decoders read 0x02 too
            return {"binary": "0x" + data.hex(), "bytes": len(data)}
        if out.get("kind") == "splice":
            out["bytes"] = CE.certificate_bytes(out)
        elif "certificate" in out:
            out["bytes"] = CE.certificate_bytes(out["certificate"])
        else:
            out["bytes"] = sum(P.proof_size(p) for p in out["recompute"]["proofs"])
        return out

    def history(self, ref: str, member: Optional[str] = None, limit: int = 1000) -> dict:
        """A verifiable history of one sequence along a branch's first-parent chain (SPEC §10.4)."""
        from .history import history_bundle
        rev, sep, name = ref.partition(":")
        if sep:
            member = name
        c = self.repo.resolve(rev)
        if self.repo.kind_of(c) != "commit":
            raise ApiError("history takes a branch or commit (REV or REV:NAME)")
        try:
            return history_bundle(self.repo, c, member, int(limit))
        except RepoError as e:
            raise ApiError(str(e)) from None

    def verify_certificate(self, certificate: Any, lift: Optional[list] = None, input: int = 0,
                           strict: bool = True, origin: Optional[list] = None, chain: bool = False,
                           names: Optional[list] = None) -> dict:
        return verify_certificate(certificate, lift, input, strict, origin, chain=chain, names=names)

    def reuse(self, certificate: Any, semantics: str, pairs: List[list], params: Optional[dict] = None,
              old: Optional[str] = None, new: Optional[str] = None) -> dict:
        """Certified reuse (SPEC §15): which results of `semantics` computed on the certificate's input
        for the first record of each pair hold on its output for the second, without recomputing.
        Global semantics (uniq/1) also read the symbols around the seams of the sequences `old` and
        `new` (refs in this repository)."""
        read_old = read_new = so = sn = None
        if old is not None:
            so = self._seq(old)
            read_old = lambda a, b: self.repo.codes(so, a, b)          # noqa: E731
        if new is not None:
            sn = self._seq(new)
            read_new = lambda a, b: self.repo.codes(sn, a, b)          # noqa: E731
        return reuse_check(certificate, semantics, pairs, params or {}, read_old, read_new, old_id=so, new_id=sn)

    def verify_receipt(self, receipt: str) -> dict:
        rid = self.repo.resolve(receipt)
        return {"receipt": hx(rid), "valid": self.repo.verify_receipt(rid)}

    # ------------------------------------------------------------------ export and status
    def export(self, ref: str, width: int = 60, soft_mask: bool = True) -> dict:
        return {"fasta": self.repo.export_fasta(self.repo.resolve_tree(ref), width, soft_mask)}

    def stats(self) -> dict:
        s = self.repo.stats()
        s["path"] = self.path
        s["head"] = self.repo.head()
        return s

    # ------------------------------------------------------------------ genome packs
    def genome_info(self, pack: str) -> dict:
        """The assemblies, genomes and layers of a genome pack (prepared, or a mirror of the chain)."""
        from .genome.pack import Pack
        from .genome.reader import Genomes
        with Pack(self._readable(pack)) as p:
            gs = Genomes(p)
            idx_meta, idx = gs.gene_index()
            return {"assemblies": [{k: a.get(k) for k in ("id", "name", "count", "meta", "status")} for a in p.header["assemblies"]],
                    "sequences": [{"name": k, "length": v[1]} for k, v in gs.members.items()],
                    "genomes": [{"name": n, "id": g["id"], "meta": g.get("meta", ""), "haplotypes": len(gs.manifest(n))}
                                for n, g in gs.genomes.items()],
                    "genes": len(idx), "annotation": idx_meta.get("sources", {}).get("annotation"),
                    "mirror": p.header.get("mirror"), "chain": p.header.get("chain", {}).get("registry")}

    def gene_compare(self, pack: str, gene: str, transcript: Optional[str] = None, genomes: Optional[List[str]] = None,
                     mode: str = "exons", flank: int = 20, format: str = "json", max_variants: int = 200,
                     max_proteins: int = 50, max_chars: int = 200_000) -> dict:
        """A gene compared across the genomes of a genome pack (gl1seq.genome.compare): its variants
        (HGVS, consequence terms and impact, frequencies), the distinct proteins with their carriers
        and changes, as bounded JSON; or one of the text formats (summary, tsv, vcf, fasta, aln,
        clustal), cut at max_chars."""
        from .genome import cohort as C
        from .genome import compare as CMP
        from .genome.pack import Pack
        from .genome.reader import Genomes
        if format not in CMP.FORMATS:
            raise ApiError(f"format must be one of {list(CMP.FORMATS)}")
        if mode not in ("exons", "transcript", "gene"):
            raise ApiError("mode must be exons, transcript or gene")
        max_variants = max(1, min(int(max_variants), 5000))
        with Pack(self._readable(pack)) as p:
            r = CMP.compare(Genomes(p), gene, transcript, genomes, mode, int(flank), with_alignment=format in ("aln", "clustal"))
        if format != "json":
            text = CMP.render(r, format)
            return {"format": format, "gene": r["gene"]["symbol"], "transcript": r["transcript"]["id"],
                    "truncated": len(text) > max_chars, "chars": len(text), "text": text[:max_chars]}
        pub = C.public(r)
        n_h = len(r["haplotypes"])
        order = sorted(pub["variants"], key=lambda v: (C.IMPACTS.index(v["impact"]), C.RANK[v["terms"][0]] if v["terms"] else 99, v["pos"]))
        keep = ("hgvs_g", "hgvs_c", "hgvs_p", "terms", "impact", "location", "vcf", "kind", "cdna_pos", "cds_pos", "protein_pos",
                "amino_acids", "codons", "ac", "an", "af", "hom", "het", "hemi")
        out = {"assembly": pub.get("assembly"), "chrom": pub["chrom"], "gene": pub["gene"], "transcript": pub["transcript"],
               "region": pub["region"], "summary": pub["summary"], "uniprot": pub.get("uniprot"),
               "genomes": [g["name"] for g in pub["genomes"]], "haplotypes": n_h,
               "reference_protein": pub.get("reference_protein", ""),
               "variants": [{k: v[k] for k in keep if k in v} for v in order[:max_variants]],
               "variants_truncated": len(order) > max_variants}
        if "proteins" in pub:
            hs = r["haplotypes"]
            max_proteins = max(1, min(int(max_proteins), 1000))
            out["proteins"] = [dict({k: q[k] for k in q if k != "carriers"}, carriers=["%s.%d" % (hs[i]["genome"], hs[i]["hap"]) for i in q["carriers"][:50]],
                                    carriers_truncated=len(q["carriers"]) > 50) for q in pub["proteins"][:max_proteins]]
            out["proteins_truncated"] = len(pub["proteins"]) > max_proteins
        return out

    def chain_plan(self, ref: str, max_tx_bytes: int = 1_000_000, max_tx_gas: int = 900_000_000) -> dict:
        from . import chain
        h = self.repo.resolve_tree(ref)
        kind = self.repo.kind_of(h)
        if kind == "seq":
            plan = chain.plan_tree(self.repo.load_tree(h), max_tx_bytes, max_tx_gas)
        elif kind == "rtree":
            plan = chain.plan_rtree(self.repo.load_rtree(h), max_tx_bytes, max_tx_gas)
        else:
            raise ApiError("plan a sequence or a record tree")
        return plan.summary()


def verify_certificate(certificate: Any, lift: Optional[list] = None, input: int = 0,
                       strict: bool = True, origin: Optional[list] = None,
                       max_symbols: int = MAX_CERT_SYMBOLS, max_steps: int = MAX_CERT_STEPS,
                       chain: bool = False, names: Optional[list] = None) -> dict:
    """Check a splice certificate, a certified receipt or a history (JSON, or binary given as
    0x-hex). With `lift` (intervals [start, end) of input `input`; of the root for a history),
    also return their images in the output, proven by the certificate; with `origin`
    (intervals of the output), where each part of them comes from (an input range or letters);
    with `chain`, the verified coordinate map as a UCSC chain file for liftOver and CrossMap
    (`names`: one per input, then the output's). Work is bounded by `max_symbols` symbols
    compared (and bytes decoded from a compact binary) and `max_steps` walk steps."""
    if lift is not None and len(lift) > MAX_INTERVALS or origin is not None and len(origin) > MAX_INTERVALS:
        raise ApiError("at most %d intervals" % MAX_INTERVALS)
    try:
        if isinstance(certificate, str):
            certificate = BIN.decode(CE._hx(certificate), max_bytes=max_symbols)   # decoding counts as work
        if not isinstance(certificate, dict):
            raise CE.CertError("not a gl1-seq certificate, receipt or history")
        kind = certificate.get("kind")
        if kind == "history":
            from .history import lift_history, verify_history
            if origin is not None or chain:
                raise CE.CertError("origin and chain files come from the certificate of one change, not a history")
            res = lift_history(certificate, lift, strict, max_symbols=max_symbols, max_steps=max_steps) \
                if lift is not None else verify_history(certificate, max_symbols=max_symbols, max_steps=max_steps)
            return {"valid": True, "kind": "history", **res}
        want_map = lift is not None or origin is not None or chain
        segs, cert = None, certificate
        if kind == "certified_receipt":
            res = CE.verify_receipt_bundle(certificate, max_symbols, max_steps)
            if want_map:
                cert = certificate.get("certificate")
                if cert is None:
                    raise CE.CertError("a receipt certified by recomputation has no coordinate map")
                segs = CE._segments(cert, CE._parse(cert)[2])
        elif want_map:
            res, segs = CE.coordinate_map(certificate, max_symbols, max_steps)
        else:
            res = CE.verify_certificate(certificate, max_symbols, max_steps)
        res = {"kind": kind or "splice", **res}
        if lift is not None:
            res["lifted"] = [[list(x) for x in imgs] for imgs in CE.lift(segs, lift, input, strict)]
        if origin is not None:
            res["origin"] = [[{"start": a, "end": b, **({"input": k, "input_start": st} if k is not None else {"letters": True})}
                              for a, b, k, st in parts] for parts in CE.origin(segs, origin)]
        if chain:
            sizes = [CE._uint(t["n"], "input n") for t in cert["inputs"]]
            nm = list(names) if names else ["input%d" % k for k in range(len(sizes))] + ["output"]
            if len(nm) != len(sizes) + 1:
                raise CE.CertError("names: one per input, then the output's")
            ids = [hx(seq_id(CE._uint(cert["profile"], "profile"), n, CE._hx(t["top"])))
                   for n, t in zip(sizes, cert["inputs"])]
            res["chain"] = CE.chain_file(segs, sizes, CE._uint(cert["output"]["n"], "output n"), nm[:-1], nm[-1],
                                         ["gl1-seq certified chain: every block is a copied piece of a verified "
                                          "splice certificate between these sequence ids",
                                          "output %s %s" % (nm[-1], res.get("output", ""))]
                                         + ["input %s %s" % (a, b) for a, b in zip(nm[:-1], ids)])
    except Exception as e:      # any failure is a verdict, not a crash
        return {"valid": False, "error": str(e)}
    return {"valid": True, **res}


MAX_REUSE_PAIRS = 1_000_000


def reuse_check(certificate: Any, semantics: str, pairs: List[list], params: dict,
                read_old=None, read_new=None, max_symbols: int = MAX_CERT_SYMBOLS,
                max_steps: int = MAX_CERT_STEPS, old_id: Optional[bytes] = None,
                new_id: Optional[bytes] = None) -> dict:
    """Verify `certificate` (JSON or 0x-hex binary) and decide reuse for each (old record, new
    record) pair under `semantics` (gl1seq.reuse). The checker computes every footprint and
    structure from the records; it reads sequence symbols only for global semantics, and then only
    from sequences bound to the certificate: a reader comes with the id of the sequence it reads
    (`old_id`, `new_id`), which must be the certificate's input and output ids (3.3: an unbound
    reader could make a global decision from the wrong sequence)."""
    from . import reuse as RU
    if not isinstance(pairs, list) or len(pairs) > MAX_REUSE_PAIRS:
        raise ApiError("pairs is a list of at most %d [old, new] record pairs" % MAX_REUSE_PAIRS)
    try:
        if isinstance(certificate, str):
            certificate = BIN.decode(CE._hx(certificate), max_bytes=max_symbols)
        if not isinstance(certificate, dict) or certificate.get("kind", "splice") not in ("splice",):
            raise CE.CertError("reuse needs a splice certificate")
        ch = RU.Change.of(certificate, 0, max_symbols, max_steps)
    except (CE.CertError, BIN.BinaryError, ValueError) as e:
        return {"valid": False, "error": str(e)}
    sem = RU.semantics(semantics)
    if sem.kind == "global" and (read_old is None or read_new is None):
        raise ApiError("%s also reads the symbols around the seams: name the old and new sequences" % semantics)
    for reader, sid, want, what in ((read_old, old_id, ch.input_id, "old"), (read_new, new_id, ch.output_id, "new")):
        if reader is None:
            continue
        if sid is None:
            raise ApiError("the %s sequence's id is needed to bind it to the certificate" % what)
        if bytes(sid) != want:
            return {"valid": False, "error": "the %s sequence (%s) is not the certificate's %s (%s)"
                    % (what, hx(sid), "input" if what == "old" else "output", hx(want))}
    for pr in pairs:
        if not (isinstance(pr, (list, tuple)) and len(pr) == 2 and all(isinstance(x, dict) for x in pr)):
            raise ApiError("each pair is [old record, new record]")
    res = RU.reuse_all(ch, sem, [tuple(p) for p in pairs], params, read_old, read_new)
    return {"valid": True, "semantics": semantics, "pairs": len(pairs), "reused": res["reused"],
            "refused": len(pairs) - res["reused"],
            "decisions": [{"reused": ok, "reason": why} for ok, why in res["decisions"]],
            "touched_kmers": res["touched_kmers"]}


def dumps(obj) -> str:
    return json.dumps(obj, indent=1, sort_keys=False, default=lambda o: hx(o) if isinstance(o, bytes) else str(o))
