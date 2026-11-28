"""Branch writes through the agent API: compare-and-swap against what the caller read, retries
recognized, member and view edits that keep the rest of the tree, no-op edits, merges, commits,
atomic ref updates between processes, and the MCP file-read boundary. (Several of these were
found by an independent review: a stale edit used to discard another agent's commit, and a
retried commit used to commit twice.)"""
import json
import os
import random
import shutil
import sys
import tempfile
import time
import unittest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

from gl1seq import delta as DL  # noqa: E402
from gl1seq.api import ApiError, Service  # noqa: E402
from gl1seq.mcp import Server  # noqa: E402
from gl1seq.repo import Repo, RepoError  # noqa: E402

R = random.Random(5)


def flip(c):
    return "T" if c != "T" else "G"


class TestBranchWrites(unittest.TestCase):
    def setUp(self):
        self.d = tempfile.mkdtemp()
        self.svc = Service(os.path.join(self.d, ".gsq"))
        self.seq = "".join(R.choice("ACGT") for _ in range(6000))
        self.x = self.svc.add(sequence=self.seq, name="s", message="import", branch="main")["commit"]

    def tearDown(self):
        self.svc.repo.close()
        shutil.rmtree(self.d)

    def snv(self, pos, cur=None):
        cur = cur if cur is not None else self.seq
        return [{"pos": pos, "del": 1, "ins": flip(cur[pos])}]

    def head(self):
        return self.svc.branch("main")["commit"]

    def test_stale_edit_is_refused(self):
        y = self.svc.edit("main", self.snv(10), message="B", branch="main")["commit"]
        with self.assertRaises(ApiError) as cm:                  # agent A still works from X
            self.svc.edit(self.x, self.snv(4000), message="A", branch="main")
        self.assertIn("moved", str(cm.exception))
        self.assertIn("tree 0x", str(cm.exception))              # the computed result is reported
        self.assertEqual(self.head(), y)
        self.assertNotEqual(self.svc.get("main")["sequence"][10], self.seq[10])   # B's edit survives

    def test_lease_on_branch_name(self):
        r = self.svc.get("main", 0, 10)
        self.assertEqual(r["commit"], self.x)                    # reads say which commit they saw
        self.svc.edit("main", self.snv(10), message="B", branch="main")
        with self.assertRaises(ApiError):
            self.svc.edit("main", self.snv(4000), message="A", branch="main", expected=r["commit"])
        with self.assertRaises(ApiError):                        # a branch name is not a lease
            self.svc.edit("main", self.snv(4000), message="A", branch="main", expected="main")

    def test_retry_returns_the_same_commit(self):
        a1 = self.svc.edit("main", self.snv(4000), message="A", branch="main", expected=self.x)
        time.sleep(1.1)                                          # a different commit time
        again = self.svc.edit("main", self.snv(4000), message="A", branch="main", expected=self.x)
        self.assertEqual(again["commit"], a1["commit"])
        self.assertTrue(again.get("retried"))
        self.assertEqual([c["message"] for c in self.svc.log("main")["commits"]], ["A", "import"])
        # also after someone else committed on top of it
        cur = self.svc.get("main")["sequence"]
        self.svc.edit("main", self.snv(20, cur), message="B", branch="main")
        late = self.svc.edit("main", self.snv(4000), message="A", branch="main", expected=self.x)
        self.assertEqual(late["commit"], a1["commit"])
        # an insertion retried with a lease is not applied twice
        n0 = len(self.svc.get("main")["sequence"])
        lease = self.head()
        ins = [{"pos": 100, "del": 0, "ins": "ACGT"}]
        self.svc.edit("main", ins, message="ins", branch="main", expected=lease)
        self.svc.edit("main", ins, message="ins", branch="main", expected=lease)
        self.assertEqual(len(self.svc.get("main")["sequence"]), n0 + 4)

    def test_retry_with_commit_ref(self):
        a1 = self.svc.edit(self.x, self.snv(4000), message="A", branch="main")
        again = self.svc.edit(self.x, self.snv(4000), message="A", branch="main")
        self.assertEqual(again["commit"], a1["commit"])

    def test_noop_edit_commits_nothing(self):
        r = self.svc.edit("main", [{"pos": 5, "del": 1, "ins": self.seq[5]}], message="nothing", branch="main")
        self.assertTrue(r.get("unchanged"))
        self.assertEqual(self.head(), self.x)

    def test_new_branch_from_an_edit(self):
        r = self.svc.edit("main", self.snv(30), message="start feature", branch="feature")
        self.assertEqual(r["parent"], self.x)
        self.assertEqual(self.head(), self.x)
        self.assertEqual(self.svc.branch("feature")["commit"], r["commit"])
        with self.assertRaises(ApiError):                        # '' = the branch must not exist yet
            self.svc.edit("main", self.snv(31), message="again", branch="feature", expected="")

    def test_merge_with_lease_and_retry(self):
        self.svc.branch("agent", self.x)
        self.svc.edit("agent", self.snv(50), message="agent work", branch="agent")
        self.svc.edit("main", self.snv(5000), message="main work", branch="main")
        m0 = self.head()
        m = self.svc.merge("main", "agent", "merge agent", branch="main", expected=m0)
        self.assertFalse(m["conflicts"])
        time.sleep(1.1)
        again = self.svc.merge("main", "agent", "merge agent", branch="main", expected=m0)
        self.assertEqual(again["commit"], m["commit"])
        self.assertTrue(again.get("retried"))
        plain = self.svc.merge("main", "agent", "merge agent", branch="main")   # now up to date
        self.assertTrue(plain["up_to_date"])
        self.assertEqual(self.head(), m["commit"])
        # ours is not where the branch is: fine when the branch already holds the result (a retry)...
        self.assertTrue(self.svc.merge(self.x, "agent", "again", branch="main").get("retried"))
        self.svc.branch("agent2", self.x)
        self.svc.edit("agent2", self.snv(90), message="more work", branch="agent2")
        with self.assertRaises(ApiError):                        # ...refused when it does not
            self.svc.merge(self.x, "agent2", "bad", branch="main")

    def test_commit_rules(self):
        t = self.svc.edit("main", self.snv(60))["id"]           # a content write, no commit
        with self.assertRaises(ApiError):                        # a root commit cannot replace a branch
            self.svc.commit(t, "root", parents=[], branch="main")
        c = self.svc.commit(t, "edit", branch="main")
        again = self.svc.commit(t, "edit", branch="main")
        self.assertEqual(again["commit"], c["commit"])
        self.assertEqual(self.svc.repo.commit_info(bytes.fromhex(c["commit"][2:]))["parents"],
                         [bytes.fromhex(self.x[2:])])
        with self.assertRaises(ApiError):                        # first parent must be the branch head
            self.svc.commit(t, "stale", parents=[self.x], branch="main")
        side = self.svc.commit(t, "side", parents=[self.x], branch="side")    # a new branch may start anywhere
        self.assertEqual(self.svc.branch("side")["commit"], side["commit"])

    def test_edit_through_a_content_id_cannot_undo_a_commit(self):
        """Second review: an edit made to a sequence or assembly id (not a commit) was committed on top
        of the head, silently undoing another agent's change, even with `expected`."""
        old_id = self.svc.get("main")["id"]
        y = self.svc.edit("main", self.snv(10), message="B", branch="main")["commit"]
        for kw in ({}, {"expected": y}):
            with self.assertRaises(ApiError) as cm:
                self.svc.edit(old_id, self.snv(4000), message="A", branch="main", **kw)
            self.assertIn("undo", str(cm.exception))
        self.assertEqual(self.head(), y)
        cur = self.svc.get("main")
        r = self.svc.edit(cur["id"], self.snv(4000, cur["sequence"]), message="A", branch="main", expected=y)
        self.assertEqual(r["parent"], y)                          # the head's own content: fine
        self.assertNotEqual(self.svc.get("main")["sequence"][10], self.seq[10])
        self.assertIn("commit", self.svc.edit(old_id, self.snv(20), message="A2", branch="fresh"))

    def test_noop_edit_to_a_new_branch_starts_it_at_the_base(self):
        r = self.svc.edit("main", [{"pos": 5, "del": 1, "ins": self.seq[5]}], message="nothing", branch="feature")
        self.assertTrue(r.get("unchanged"))
        self.assertEqual(self.svc.branch("feature")["commit"], self.x)
        again = self.svc.edit("main", [{"pos": 5, "del": 1, "ins": self.seq[5]}], message="nothing", branch="feature")
        self.assertTrue(again.get("unchanged"))

    def test_retried_fast_forward_after_commits_on_top(self):
        self.svc.branch("agent", self.x)
        a = self.svc.edit("agent", self.snv(50), message="agent work", branch="agent")["commit"]
        m0 = self.head()
        first = self.svc.merge("main", "agent", "merge agent", branch="main", expected=m0)
        self.assertTrue(first["fast_forward"])
        cur = self.svc.get("main")["sequence"]
        self.svc.edit("main", self.snv(70, cur), message="someone else", branch="main")
        again = self.svc.merge("main", "agent", "merge agent", branch="main", expected=m0)
        self.assertEqual(again["commit"], first["commit"])
        self.assertTrue(again.get("retried"))
        self.assertEqual(first["commit"], a)

    def test_commit_with_parents_only_moves_forward(self):
        y = self.svc.edit("main", self.snv(10), message="y", branch="main")["commit"]
        t = self.svc.edit(self.x, self.snv(20))["id"]
        with self.assertRaises(ApiError):                         # would drop y from main's history
            self.svc.commit(t, "rewrite", parents=[self.x], branch="main", expected=y)
        ok = self.svc.commit(t, "on top", parents=[y], branch="main", expected=y)
        self.assertEqual(self.head(), ok["commit"])

    def test_branch_moves(self):
        y = self.svc.edit("main", self.snv(70), message="y", branch="main")["commit"]
        r = self.svc.branch("main", y)
        self.assertTrue(r.get("unchanged"))
        self.svc.branch("old", self.x)
        with self.assertRaises(ApiError):
            self.svc.branch("old", y, expected=y)               # old is at X
        self.assertEqual(self.svc.branch("old", y, expected=self.x)["commit"], y)

    def test_atomic_ref_update_between_processes(self):
        r1, r2 = Repo(self.svc.path), Repo(self.svc.path)
        try:
            x = bytes.fromhex(self.x[2:])
            c1 = r1.commit(r1.tree_of(x), "one", parents=[x])
            c2 = r2.commit(r2.tree_of(x), "two", parents=[x])
            r1.update_ref("main", c1, x)
            with self.assertRaises(RepoError):
                r2.update_ref("main", c2, x)
            with self.assertRaises(RepoError):
                r2.update_ref("main", c2, None)                  # exists: cannot be created
            r2.update_ref("fresh", c2, None)
        finally:
            r1.close()
            r2.close()


class TestTreeKinds(unittest.TestCase):
    def setUp(self):
        self.d = tempfile.mkdtemp()
        self.svc = Service(os.path.join(self.d, ".gsq"))

    def tearDown(self):
        self.svc.repo.close()
        shutil.rmtree(self.d)

    def test_member_edit_by_rev_name_keeps_the_assembly(self):
        fa = os.path.join(self.d, "two.fa")
        a = "".join(R.choice("ACGT") for _ in range(3000))
        b = "".join(R.choice("ACGT") for _ in range(2000))
        with open(fa, "w") as f:
            f.write(f">chrA\n{a}\n>chrB\n{b}\n")
        self.svc.add(fasta_path=fa, message="import", branch="main")
        self.svc.edit("main:chrA", [{"pos": 7, "del": 1, "ins": flip(a[7])}], message="fix chrA", branch="main")
        members = {m["name"] for m in self.svc.info(self.svc.info("main")["tree"])["members"]}
        self.assertEqual(members, {"chrA", "chrB"})
        self.assertEqual(self.svc.get("main:chrB")["sequence"], b)
        self.assertNotEqual(self.svc.get("main:chrA")["sequence"][7], a[7])
        with self.assertRaises(ApiError):
            self.svc.edit("main:chrA", [{"pos": 1, "del": 1}], member="chrB")
        with self.assertRaises(ApiError):
            self.svc.edit("main", [{"pos": 1, "del": 1}], message="which member?", branch="main")

    def test_view_edit_keeps_the_soft_mask(self):
        s = "".join(R.choice("ACGT") for _ in range(4000))
        s = s[:1000] + s[1000:1500].lower() + s[1500:]
        self.svc.add(sequence=s, name="v", message="import", branch="main")
        r = self.svc.edit("main", [{"pos": 3000, "del": 0, "ins": "GG"}], message="insert", branch="main")
        self.assertIn("view", r)
        got = self.svc.get("main")["sequence"]
        self.assertEqual(got[:3000], s[:3000])
        self.assertEqual(got[1000:1500], s[1000:1500])           # still lowercase


    def test_fragmented_soft_mask_uses_a_bitmap(self):
        """Review regression: 16,384 alternating masked and unmasked N give one leaf with 8,192 runs,
        too many for a 4,096-byte run-list record; the record switches to a bitmap."""
        s = "ACGT" * 3000 + "nN" * 8192 + "ACGT" * 3000
        self.svc.add(sequence=s, name="frag", message="import", branch="main")
        self.assertEqual(self.svc.get("main")["sequence"], s)
        r = self.svc.edit("main", [{"pos": 12000 + 5001, "del": 0, "ins": "A"}], message="ins", branch="main")
        got = self.svc.get("main")["sequence"]
        self.assertEqual(got, s[:17001] + "A" + s[17001:])
        self.assertIn("view", r)


class TestBlameUsesRecordedScripts(unittest.TestCase):
    """Review point: AAAA -> AAAAA is equally an A inserted first or last; a diff cannot tell which
    edit was made. Commits made by edit bind the script, and blame follows it."""

    def test_insertion_at_either_end_of_a_run(self):
        rng = random.Random(8)
        left = "".join(rng.choice("CGT") for _ in range(3000))
        right = "".join(rng.choice("CGT") for _ in range(3000))
        for where in (3000, 3004):                       # before the first A / after the last A
            d = tempfile.mkdtemp()
            try:
                svc = Service(os.path.join(d, ".gsq"))
                svc.add(sequence=left + "AAAA" + right, name="s", message="import", branch="main")
                r = svc.edit("main", [{"pos": where, "del": 0, "ins": "A"}], message="one more A", branch="main")
                self.assertIn("edit_script", r)
                b = svc.blame("main")
                mine = [seg for seg in b["segments"] if seg["commit"] == r["commit"]]
                self.assertEqual([(seg["start"], seg["end"]) for seg in mine], [(where, where + 1)])
                svc.repo.close()
            finally:
                shutil.rmtree(d)


class TestMcpFileBoundary(unittest.TestCase):
    def test_fasta_reads_are_confined(self):
        d = tempfile.mkdtemp()
        other = tempfile.mkdtemp()
        old = os.environ.pop("GSQ_ALLOW", None)
        try:
            inside = os.path.join(d, "in.fa")
            outside = os.path.join(other, "out.fa")
            for p in (inside, outside):
                with open(p, "w") as f:
                    f.write(">x\nACGTACGTAC\n")
            srv = Server(os.path.join(d, ".gsq"))

            def call(args):
                return srv.handle({"jsonrpc": "2.0", "id": 1, "method": "tools/call",
                                   "params": {"name": "gsq_add", "arguments": args}})["result"]
            self.assertFalse(call({"fasta_path": inside})["isError"])
            res = call({"fasta_path": outside})
            self.assertTrue(res["isError"])
            self.assertIn("outside", res["structuredContent"]["message"])
            res = call({"fasta_path": os.path.join(d, "..", os.path.basename(other), "out.fa")})
            self.assertTrue(res["isError"])                      # no escape through ..
            os.environ["GSQ_ALLOW"] = other
            srv2 = Server(os.path.join(d, ".gsq2"))
            self.assertFalse(srv2.handle({"jsonrpc": "2.0", "id": 2, "method": "tools/call",
                                          "params": {"name": "gsq_add",
                                                     "arguments": {"fasta_path": outside}}})["result"]["isError"])
            srv.svc.repo.close()
            srv2.svc.repo.close()
        finally:
            os.environ.pop("GSQ_ALLOW", None)
            if old is not None:
                os.environ["GSQ_ALLOW"] = old
            shutil.rmtree(d)
            shutil.rmtree(other)


class TestMergeInteraction(unittest.TestCase):
    def test_touching_insertions_conflict(self):
        from gl1seq import alphabet as A
        base = A.normalize("A" * 20, A.DNA)[0]
        C, G, T = (A.normalize(x, A.DNA)[0] for x in "CGT")
        ours = DL.canonicalize([DL.Edit(10, 1, C), DL.Edit(11, 0, G)], len(base))   # fused to (10, 1, CG)
        self.assertIsNone(DL.merge3(base, ours, [DL.Edit(11, 0, T)])[0])
        self.assertIsNone(DL.merge3(base, [DL.Edit(11, 0, T)], ours)[0])
        m, c = DL.merge3(base, [DL.Edit(10, 1, C)], [DL.Edit(11, 1, T)])             # adjacent SNVs merge
        self.assertEqual(c, [])
        self.assertEqual(A.render(DL.apply(base, m), A.DNA), "A" * 10 + "CT" + "A" * 8)
        m, c = DL.merge3(base, [DL.Edit(10, 1, b"")], [DL.Edit(11, 0, T)])           # deletion + insertion
        self.assertEqual(A.render(DL.apply(base, m), A.DNA), "A" * 10 + "T" + "A" * 9)
        # property: an edit (p, 1, XY) may be "X replaces p, Y inserted at p+1" or "X inserted at p,
        # Y replaces p"; an insertion at q merges only if both readings give one result
        rnd = random.Random(9)
        for _ in range(400):
            b = bytes(rnd.choice([1, 2, 3, 4]) for _ in range(12))
            p, q = rnd.randrange(0, 12), rnd.randrange(0, 13)
            x, y, z = (bytes([rnd.choice([1, 2, 3, 4])]) for _ in range(3))
            ours, theirs = [DL.Edit(p, 1, x + y)], [DL.Edit(q, 0, z)]
            m, conf = DL.merge3(b, ours, theirs)
            m2, conf2 = DL.merge3(b, theirs, ours)
            self.assertEqual(bool(conf), bool(conf2))                                  # symmetric
            if q in (p, p + 1):                  # conflict, unless both sides wrote the same letters
                if m is not None:
                    self.assertEqual(DL.apply(b, m), DL.apply(b, ours))
                    self.assertEqual(DL.apply(b, ours), DL.apply(b, theirs))
            else:
                want = DL.apply(b, [DL.Edit(p, 1, x + y), DL.Edit(q, 0, z)])
                self.assertEqual(DL.apply(b, m), want)
                self.assertEqual(DL.apply(b, m2), want)

if __name__ == "__main__":
    unittest.main(verbosity=1)
