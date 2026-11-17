"""Records, deltas, derivations and the git-like repository."""
import os
import random
import shutil
import sys
import tempfile
import unittest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

from gl1seq import alphabet as A
from gl1seq import delta as DL
from gl1seq import derive as DV
from gl1seq import interop as IO
from gl1seq import records as RC
from gl1seq import tree as T
from gl1seq.repo import Repo

R = random.Random(99)


def dna(n):
    return A.normalize("".join(R.choice("ACGT") for _ in range(n)), A.DNA)[0]


class TestRecords(unittest.TestCase):
    def test_map_lookup_inclusion_and_absence(self):
        keys = sorted({("P%05d" % R.randrange(100000)).encode() for _ in range(3000)})
        recs = [RC.map_record(k, R.randbytes(40)) for k in keys]
        rt = RC.build_rtree(RC.KIND_MAP, recs)
        self.assertGreater(rt.depth, 0)
        for k in R.sample(keys, 20):
            res = RC.lookup(rt, k)
            self.assertTrue(res["found"])
            self.assertEqual(RC.verify_lookup(res, k)[:32].rstrip(b"\0"), k)
        for k in [b"A0000", b"P99999z", b"Z"] + [("P%05d" % R.randrange(100000) + "x").encode() for _ in range(10)]:
            res = RC.lookup(rt, k)
            self.assertFalse(res["found"])
            self.assertIsNone(RC.verify_lookup(res, k))

    def test_pages_canonical_and_local(self):
        recs = [R.randbytes(R.randint(1, 600)) for _ in range(500)]
        rt = RC.build_rtree(RC.KIND_LIST, recs)
        s = 0
        for i, e in enumerate(rt.page_ends):
            self.assertTrue(RC.page_is_valid(recs[s:e], i == len(rt.page_ends) - 1))
            if i < len(rt.page_ends) - 1:
                self.assertFalse(RC.page_is_valid(recs[s:e - 1], False))
            s = e
        for i in R.sample(range(500), 10):
            self.assertEqual(RC.verify_index(RC.prove_index(rt, i)), recs[i])

    def test_release_update_is_local(self):
        keys = sorted({("Q%06d" % R.randrange(10 ** 6)).encode() for _ in range(20000)})
        recs = [RC.map_record(k, R.randbytes(64)) for k in keys]
        r1 = RC.build_rtree(RC.KIND_MAP, recs)
        recs2 = list(recs)
        for i in R.sample(range(len(recs2)), 100):
            recs2[i] = recs2[i][:32] + R.randbytes(64)
        r2 = RC.build_rtree(RC.KIND_MAP, recs2)
        new = set(r2.objects) - set(r1.objects)
        self.assertLess(len(new), 0.2 * len(r2.objects))


class TestDelta(unittest.TestCase):
    def test_apply_records_roundtrip(self):
        base = dna(50000)
        edits = [DL.Edit(100, 1, b"\x04"), DL.Edit(5000, 3, b""), DL.Edit(9000, 0, dna(20)),
                 DL.Edit(20000, 500, dna(1200)), DL.Edit(49999, 1, b"")]
        out = DL.apply(base, edits)
        recs = DL.to_records(edits, "nuc")
        self.assertEqual(DL.from_records(recs), DL.canonicalize(edits))
        for y in R.sample(range(len(out)), 200):
            kind, where = DL.map_position(DL.canonicalize(edits), y)
            if kind == "base":
                self.assertEqual(out[y], base[where])

    def test_adjacent_merge_and_overlap(self):
        self.assertEqual(DL.canonicalize([DL.Edit(10, 2, b"\x01"), DL.Edit(12, 1, b"\x02")]),
                         [DL.Edit(10, 3, b"\x01\x02")])
        with self.assertRaises(DL.DeltaError):
            DL.canonicalize([DL.Edit(10, 5, b""), DL.Edit(12, 1, b"")])

    def test_normalization_left_align(self):
        base = A.normalize("GATTTTTC", A.DNA)[0]
        e = DL.normalize_edit(base, DL.Edit(5, 1, b""))       # delete one T in the T run
        self.assertEqual((e.pos, e.dellen), (2, 1))
        e = DL.normalize_edit(base, DL.Edit(6, 0, A.normalize("T", A.DNA)[0]))
        self.assertEqual((e.pos, e.dellen, e.ins), (2, 0, A.normalize("T", A.DNA)[0]))

    def test_diff_minimal_and_paths(self):
        # a substitution is one edit, never a delete+insert pair
        a = A.normalize("GGGAATCCC", A.DNA)[0]
        b = A.normalize("GGGATTCCC", A.DNA)[0]
        self.assertEqual(DL.diff_codes(a, b), [DL.Edit(4, 1, A.normalize("T", A.DNA)[0])])
        # Myers path (large region, few edits) and anchor path (divergent region)
        x = dna(20000)
        edits = DL.canonicalize([DL.Edit(p, 1, b"\x02" if x[p] != 2 else b"\x04") for p in range(500, 20000, 997)]
                                + [DL.Edit(7777, 3, b""), DL.Edit(15000, 0, dna(9))])
        y = DL.apply(x, edits)
        d = DL.diff_codes(x, y)
        self.assertEqual(DL.apply(x, d), y)
        self.assertLessEqual(len(d), len(edits) + 2)
        z = bytearray(x)
        for p in range(0, len(z), 50):                   # 2% divergence: Myers gives up, anchors win
            z[p] = 1 if z[p] != 1 else 4
        z = bytes(z)
        d = DL.diff_codes(x, z)
        self.assertEqual(DL.apply(x, d), z)
        self.assertEqual(len(d), 400)

    def test_merge3_rules(self):
        base = A.normalize("ACGTACGTACGTACGTACGT", A.DNA)[0]
        T_, G_ = A.normalize("T", A.DNA)[0], A.normalize("G", A.DNA)[0]
        # same SNV on both sides, plus an extra SNV next to it on one side: clean
        m, c = DL.merge3(base, [DL.Edit(4, 1, T_)], [DL.Edit(4, 2, T_ + G_)])
        self.assertEqual((m, c), ([DL.Edit(4, 2, T_ + G_)], []))
        # two different insertions at one point: conflict
        m, c = DL.merge3(base, [DL.Edit(8, 0, T_)], [DL.Edit(8, 0, G_)])
        self.assertIsNone(m)
        self.assertEqual(len(c), 1)
        # insertion inside a deletion: conflict; next to it: clean
        self.assertTrue(DL.merge3(base, [DL.Edit(10, 0, T_)], [DL.Edit(8, 5, b"")])[1])
        m, c = DL.merge3(base, [DL.Edit(13, 0, T_)], [DL.Edit(8, 5, b"")])
        self.assertEqual(DL.apply(base, m), base[:8] + T_ + base[13:])
        # git -X ours / -X theirs
        m, _ = DL.merge3(base, [DL.Edit(8, 0, T_)], [DL.Edit(8, 0, G_)], prefer="theirs")
        self.assertEqual(m, [DL.Edit(8, 0, G_)])

    def test_tree_diff_exact(self):
        a = dna(300000)
        edits = [DL.Edit(p, R.randint(0, 5), dna(R.randint(0, 5))) for p in sorted(R.sample(range(299000), 40))]
        edits = DL.canonicalize(edits)
        b = DL.apply(a, edits)
        ta, tb = T.build(a, A.DNA), T.build(b, A.DNA)
        d = DL.diff_trees(ta, a, tb, b)
        self.assertEqual(DL.apply(a, d), b)


class TestDerive(unittest.TestCase):
    def test_translate_and_revcomp(self):
        cds = A.normalize("ATGGCCATTGTAATGGGCCGCTGAAAGGGTGCCCGATAG", A.DNA)[0]
        prot = DV.translate(cds)
        self.assertEqual(A.render(prot, A.PROTEIN), "MAIVMGR*KGAR*")
        self.assertEqual(A.render(DV.translate(A.normalize("CTNGCNRAY", A.DNA)[0]), A.PROTEIN), "LAX")
        self.assertEqual(A.render(DV.translate(A.normalize("CTNGCNGAY", A.DNA)[0]), A.PROTEIN), "LAD")
        rc = DV.revcomp(A.normalize("AACGTN-R", A.DNA)[0])
        self.assertEqual(A.render(rc, A.DNA), "Y-NACGTT")

    def test_refget_known_value(self):
        self.assertEqual(IO.refget_id(A.normalize("ACGT", A.DNA)[0], A.DNA), "SQ.aKF498dAxcJAqme6QYQ7EZ07-fiw8Kw2")

    def test_seqcol_digests(self):
        """GA4GH Sequence Collections 1.0.0, recommended schema: the specification's worked examples
        (docs/README.md of ga4gh/seqcol-spec, its level-0/1/2 example, and
        docs/seqcols/digest_from_collection.md). Only names and sequences are inherent; lengths
        are level-1 metadata. The 3.2 (0.1.0 draft) digest, which also covered lengths, is the
        labelled legacy value (the 3.2 review reproduced it for the first example)."""
        import base64
        import hashlib
        vectors = [
            (["chr1", "chr2", "chr3"], [248956422, 242193529, 198295559],
             ["SQ.2YnepKM7OkBoOrKmvHbGqguVfF9amCST", "SQ.lwDyBi432Py-7xnAISyQlnlhWDEaBPv2",
              "SQ.Eqk6_SvMMDCc6C-uEfickOUWTatLMDQZ"],
             {"lengths": "5K4odB173rjao1Cnbk5BnvLt9V7aPAa2", "names": "g04lKdxiYtG3dOGeUC5AdKEifw65G0Wp",
              "sequences": "rD29ZKmEqwwHRXjiQ36p6UMZQ5hemmsb"}, "sjNNwm4zov3Dl0FRWbRTcZwzqrTQKIqL",
             "_o76wQfpeS1QHlQkoW9V3-X9fsA1s3t1"),
            (["A", "B", "C"], [1216, 970, 1788],
             ["SQ.OL3sVAcd_5IZaDxUkH-yQkLmBz2iwY0s", "SQ.kny8cdhEEPHXoNlXmps8NQapGtUKZlM9",
              "SQ.DA-GLdXVihnYKs-fBS5MMgqMi7tVMJbt"],
             {"lengths": "QWhPI-Cll_0Y5NJ_2krRryuV97vzhbgJ", "names": "1zOnTYE5slcISev72o62ySxbssEXeoUL",
              "sequences": "uPCc00rq-daL3zPnzYH-sBg9_z7HpB8B"}, "Zjx9_tD2o-1yKB6RR2v2g3W9c5ufydUc", None),
            (["chr1", "chr2", "chr3"], [248956422, 133797422, 135086622],
             ["SQ.2648ae1bacce4ec4b6cf337dcae37816", "SQ.907112d17fcb73bcab1ed1c72b97ce68",
              "SQ.1511375dc2dd1b633af8cf439ae90cec"],
             {"lengths": "IOlarejnLTmdv3-CqehLpcxAR9yNeR1i"}, "KxZO6qIbVNCIKtQj0WR3fwzg2rsJLlC3", None),
        ]
        for names, lengths, seqs, lv1, top, legacy in vectors:
            d = IO.seqcol_digests(names, lengths, seqs)
            for k, v in lv1.items():
                self.assertEqual(d["level1"][k], v)
            self.assertEqual(d["digest"], top)
            if legacy:
                self.assertEqual(d["legacy_0_1_0"]["digest"], legacy)

        def t24(b):
            return base64.urlsafe_b64encode(hashlib.sha512(b).digest()[:24]).decode().rstrip("=")
        names, lengths = ["chr1", "chr2"], [4, 3]
        seqs = [IO.refget_id(A.normalize(x, A.DNA)[0], A.DNA) for x in ("ACGT", "GGC")]
        d = IO.seqcol_digests(names, lengths, seqs)
        pairs = sorted(t24(b'{"length":%d,"name":"%s"}' % (ln, nm.encode())) for nm, ln in zip(names, lengths))
        self.assertEqual(d["level1"]["sorted_name_length_pairs"], t24(('["%s","%s"]' % tuple(pairs)).encode()))
        self.assertEqual(d["level1"]["name_length_pairs"],
                         t24(b'[{"length":4,"name":"chr1"},{"length":3,"name":"chr2"}]'))
        self.assertEqual(d["digest"], t24(('{"names":"%s","sequences":"%s"}' % (
            d["level1"]["names"], d["level1"]["sequences"])).encode()))
        with self.assertRaises(ValueError):
            IO.seqcol_digests(names, [4], seqs)
        with self.assertRaises(ValueError):
            IO.seqcol_canonical([1.5])


class TestRepo(unittest.TestCase):
    def setUp(self):
        self.dir = tempfile.mkdtemp()
        self.repo = Repo(self.dir)

    def tearDown(self):
        self.repo.close()
        shutil.rmtree(self.dir)

    def test_commit_log_edit_diff_merge(self):
        base = bytearray(dna(120000))
        base[1000] = 1                                    # make the test independent of the RNG
        base = bytes(base)
        r = self.repo.add_codes(base, A.DNA, name="chrT")
        sid = r["id"]
        c1 = self.repo.commit(sid, "import", author=b"\x11" * 20, meta={"agent": "unit-test"}, t=1)
        self.repo.set_ref("main", c1)
        ins = dna(30)
        ours = self.repo.edit(sid, [DL.Edit(1000, 1, b"\x08"), DL.Edit(50000, 0, ins)])
        theirs = self.repo.edit(sid, [DL.Edit(90000, 10, b""), DL.Edit(1000, 1, b"\x08")])
        m = self.repo.merge(sid, ours, theirs)
        self.assertEqual(m["conflicts"], [])
        want = DL.apply(base, [DL.Edit(1000, 1, b"\x08"), DL.Edit(50000, 0, ins), DL.Edit(90000, 10, b"")])
        self.assertEqual(self.repo.codes(m["merged"]), want)
        clash = self.repo.edit(sid, [DL.Edit(1000, 1, b"\x02")])
        mc = self.repo.merge(sid, ours, clash)
        self.assertEqual(len(mc["conflicts"]), 1)
        self.assertEqual((mc["conflicts"][0]["ours"], mc["conflicts"][0]["theirs"]), ("T", "C"))
        self.assertEqual(self.repo.codes(self.repo.merge(sid, ours, clash, prefer="theirs")["merged"])[1000], 2)
        c2 = self.repo.commit(m["merged"], "merge", parents=[c1], t=2)
        log = self.repo.log(c2)
        self.assertEqual([x["message"] for x in log], ["merge", "import"])
        self.assertEqual(log[1]["meta"], {"agent": "unit-test", "message": "import"})

    def test_commit_graph_merge_and_revisions(self):
        """Two agents branch from one assembly, edit different chromosomes and the same one, and
        merge; revision syntax REV~N, REV^N and REV:NAME resolves like git."""
        path = os.path.join(self.dir, "g.fa")
        a, b = A.render(dna(60000), A.DNA), A.render(dna(40000), A.DNA)
        with open(path, "w") as f:
            f.write(">chr1\n" + a[:100].lower() + a[100:] + "\n>chr2\n" + b + "\n")
        res = self.repo.commit_fasta(path, A.DNA, "release 1", branch="main", t=10)
        root = res["commit"]
        asm = self.repo.tree_of(root)
        chr1 = self.repo.resolve("main:chr1")
        self.assertEqual(self.repo.text(chr1, 0, 5), a[:5])
        # agent A: SNV on chr1 at 5000 and an insertion on chr2
        tA = self.repo.edit_assembly(asm, "chr1", [DL.Edit(5000, 1, bytes([1 if a[5000] != "A" else 2]))])
        tA = self.repo.edit_assembly(tA, "chr2", [DL.Edit(100, 0, dna(12))])
        cA = self.repo.commit(tA, "agent A", parents=[root], t=11)
        # agent B: deletion on chr1 far away
        tB = self.repo.edit_assembly(asm, "chr1", [DL.Edit(40000, 25, b"")])
        cB = self.repo.commit(tB, "agent B", parents=[root], t=12)
        self.assertEqual(self.repo.merge_base(cA, cB), root)
        m = self.repo.merge_commits(cA, cB, "merge B into A", t=13)
        self.assertEqual(m["conflicts"], [])
        merged = {e["name"]: e for e in self.repo.assembly(m["tree"])}
        self.assertEqual(merged["chr1"]["n"], 60000 - 25)
        self.assertEqual(merged["chr2"]["n"], 40000 + 12)
        # the soft-masked prefix of chr1 survives edits and the merge
        self.assertEqual(self.repo.text(merged["chr1"]["id"], 0, 100, merged["chr1"]["mask"]), a[:100].lower())
        self.repo.set_ref("main", m["commit"])
        self.assertEqual(self.repo.resolve("main^2"), cB)
        self.assertEqual(self.repo.resolve("main~1"), cA)
        self.assertEqual(self.repo.resolve("main~2"), root)
        self.assertEqual(self.repo.resolve(m["commit"].hex()[:10]), m["commit"])
        d = self.repo.diff_trees(asm, m["tree"])
        self.assertEqual(sorted(x["name"] for x in d["changed"]), ["chr1", "chr2"])
        # fast-forward and up-to-date cases
        self.assertTrue(self.repo.merge_commits(root, cA)["fast_forward"])
        self.assertTrue(self.repo.merge_commits(m["commit"], cA)["up_to_date"])
        fa = self.repo.export_fasta(m["tree"])
        self.assertTrue(fa.startswith(">chr1\n" + a[:60].lower()))

    def test_liftover_through_edits(self):
        base = bytearray(dna(30000))
        ins = dna(7)
        base[999], base[1009] = 1, 2                      # the deletion cannot slide left
        base[19999] = 1 if ins[-1] != 1 else 2           # nor can the insertion
        base = bytes(base)
        sid = self.repo.add_codes(base, A.DNA)["id"]
        new = self.repo.edit(sid, [DL.Edit(1000, 10, b""), DL.Edit(20000, 0, ins)])
        lf = self.repo.liftover(sid, new, [(100, 200), (995, 1005), (2000, 2100), (25000, 25010)])
        self.assertEqual(lf[0], (100, 200))
        self.assertIsNone(lf[1])
        self.assertEqual(lf[2], (1990, 2090))
        self.assertEqual(lf[3], (24997, 25007))
        loose = self.repo.liftover(sid, new, [(995, 1005)], strict=False)[0]
        self.assertEqual(loose, (995, 1000))

    def test_derived_sequences_and_receipts(self):
        base = dna(80000)
        sid = self.repo.add_codes(base, A.DNA)["id"]
        edits = [DL.Edit(p, 1, b"\x01") for p in sorted(R.sample(range(80000), 100))]
        res = self.repo.apply_delta(sid, edits, materialize=False)
        self.assertEqual(res["output"], T.build(DL.apply(base, edits), A.DNA).id)
        self.assertTrue(self.repo.verify_receipt(res["receipt"]))
        self.assertEqual(self.repo.codes(res["output"], 100, 200), DL.apply(base, edits)[100:200])
        rc = self.repo.derive(DV.OP_REVCOMP, [sid], b"")
        self.assertEqual(self.repo.codes(rc["output"]), DV.revcomp(base))
        tr = self.repo.derive(DV.OP_TRANSLATE, [sid], DV.translate_params(0))
        self.assertEqual(self.repo.seq_info(tr["output"])["profile"], A.PROTEIN)
        pr = self.repo.prove(res["output"], 5000, 5100)
        from gl1seq import proof as P
        self.assertEqual(P.verify(pr)[0], DL.apply(base, edits)[5000:5100])

    def test_fasta_assembly(self):
        path = os.path.join(self.dir, "x.fa")
        with open(path, "w") as f:
            f.write(">chrA desc\nACGTacgtNNNN\nACGT\n>chrB\nGGGGCCCC\n")
        res = self.repo.add_fasta(path, A.DNA)
        rt = self.repo.load_rtree(res["assembly_id"])
        names = [RC.parse_assembly_record(r)[0] for r in rt.records]
        self.assertEqual(names, ["chrA", "chrB"])
        self.assertEqual(res["records"][0]["mask_runs"], 1)


if __name__ == "__main__":
    unittest.main(verbosity=1)
