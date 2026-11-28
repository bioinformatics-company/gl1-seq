"""Read reuse for multi-sequence references, certificates that move coordinates, manifests and
reuse records (3.3a3). The aligner and caller are not run here (they are not dependencies); the
decisions are checked against their definitions, and B24/B25 check them against full reprocessing."""
import hashlib
import json
import os
import random
import subprocess
import sys
import tempfile
import unittest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

from gl1seq import DNA, build  # noqa: E402
from gl1seq import binary as BIN  # noqa: E402
from gl1seq import certify as CE  # noqa: E402
from gl1seq import manifest as MF  # noqa: E402
from gl1seq import pipeline as PL  # noqa: E402
from gl1seq import reuse as RU  # noqa: E402
from gl1seq import splice as S  # noqa: E402
from gl1seq.alphabet import render  # noqa: E402

CODES = bytes([1, 2, 4, 8])
# what minimap2 writes as its program line; the later steps compare the old and new files' aligners
PG = "@PG\tID:minimap2\tPN:minimap2\tVN:2.28-r1209\tCL:minimap2 -ax sr --secondary=no ref.fa r_1.fq r_2.fq\n"
# what bcftools writes; the later steps compare the old and new files' callers
BCF = ("##bcftoolsVersion=1.24+htslib-1.24\n##bcftoolsCommand=mpileup -f ref.fa -a AD,DP -Ob -o x.bcf in.bam\n"
       "##bcftools_callVersion=1.24+htslib-1.24\n##bcftools_callCommand=call -mv -Ov -o x.vcf x.bcf; Date=Mon Oct 26 2026\n")


def rnd(rng, n):
    return bytes(rng.choice(CODES) for _ in range(n))


def certify(codes, pieces_of):
    tree = build(codes, DNA)
    T = S.Tree.of(tree)
    pieces = pieces_of(T)
    store = dict(tree.objects)
    r = S.splice(store.get, pieces, DNA)
    cert = CE.certify(lambda h: r.objects.get(h) or store.get(h), pieces, r.tree, r.objects)
    summary, new = CE.materialize(cert, [codes])
    assert build(new, DNA).id == r.tree.id
    return cert, new


def revcomp_text(t):
    return t.translate(str.maketrans("ACGT", "TGCA"))[::-1]


class TestAssemblyReads(unittest.TestCase):
    """Two sequences; the certificate changes one. A read of the other sequence that shares a
    touched k-mer is re-mapped (its best placement can move to the changed copy); others are kept."""

    def setUp(self):
        rng = random.Random(33)
        self.shared = rnd(rng, 3000)
        self.A = rnd(rng, 30000) + self.shared + rnd(rng, 27000)
        self.B = rnd(rng, 15000) + self.shared + rnd(rng, 22000)
        x = 30000 + 1500                                   # middle of A's copy of the shared segment
        sub = bytes([{1: 2, 2: 4, 4: 8, 8: 1}[self.A[x]]])
        self.x = x
        self.cert, self.A2 = certify(self.A, lambda T: [S.Ref(T, 0, x), S.Lit(sub), S.Ref(T, x + 1, len(self.A))])
        self.idA, self.idB = build(self.A, DNA).id, build(self.B, DNA).id

    def test_counts_add_over_sequences(self):
        c = RU.KmerCounts([self.A, self.B], 21)
        ca, cb = RU.KmerCounts(self.A, 21), RU.KmerCounts(self.B, 21)
        self.assertTrue((c.count(c.keys) == ca.count(c.keys) + cb.count(c.keys)).all())
        # no k-mer spans the two sequences: the total is the two sequences' k-mer starts
        self.assertEqual(int(c.counts.sum()), (len(self.A) - 20) + (len(self.B) - 20))

    def test_cross_sequence_competition(self):
        asm = PL.AssemblyChange.of([self.cert], ["A", "B"], [self.A, self.B], [self.idA, self.idB])
        self.assertEqual(sorted(asm.changes), ["A"])
        self.assertEqual(asm.new["B"], self.B)
        self.assertEqual(asm.new["A"], self.A2)
        block, st = RU.seed_reuse_set_many([(asm.changes["A"], PL._reader(self.A), PL._reader(self.A2))], 21, 500,
                                           RU.KmerCounts([self.A, self.B], 21), 5000)
        tB = render(self.B, DNA)
        # a read of B over the shared segment's middle carries k-mers touched by A's change
        r_shared = tB[15000 + 1450:15000 + 1550]
        r_far = tB[35000:35100]
        ok = RU.reads_reusable([r_shared.encode(), r_far.encode()], 21, block, threads=1)
        self.assertEqual(list(ok), [False, True])
        # through the file interface, with read names bound
        d = tempfile.mkdtemp()
        with open(os.path.join(d, "r.fq"), "w") as f:
            f.write("@s1/1\n%s\n+\n%s\n@f1/1\n%s\n+\n%s\n" % (r_shared, "I" * 100, r_far, "I" * 100))
        res = PL.reads_to_remap(asm, None, None, os.path.join(d, "r.fq"), None, os.path.join(d, "o.fq"), None,
                                21, 500, names=True)
        self.assertEqual((res["reads"], res["to_remap"]), (2, 1))
        ns = PL.NameSet()
        ns.add(b"s1")
        self.assertEqual(res["names"]["remap"], ns.as_dict())

    def test_exemption_matches_its_definition(self):
        # with a small max_occ the exemption is exercised: k-mers counted more than max_occ times in
        # both sequences (old counts plus the summed count changes) leave the block set
        import numpy as np
        rng = random.Random(9)
        unit = rnd(rng, 200)
        A = b"".join(rnd(rng, 3000) + unit for _ in range(6))
        B = unit + rnd(rng, 5000) + unit
        sub = bytes([{1: 2, 2: 4, 4: 8, 8: 1}[A[3100]]])
        cert, A2 = certify(A, lambda T: [S.Ref(T, 0, 3100), S.Lit(sub), S.Ref(T, 3101, len(A))])
        ch = RU.Change.of(cert)
        counts = RU.KmerCounts([A, B], 21)
        for mo in (1, 2, 3, 6, 7, 100):
            got, _ = RU.seed_reuse_set_many([(ch, PL._reader(A), PL._reader(A2))], 21, 500, counts, mo)
            touched, delta, _ = ch.touched(21, PL._reader(A), PL._reader(A2))
            allk, _ = RU.seed_reuse_set_many([(ch, PL._reader(A), PL._reader(A2))], 21, 500, None, None)
            c_old = counts.count(allk)
            c_new = c_old + np.array([delta.get(int(x), 0) for x in allk], np.int64)
            want = allk[~((c_old > mo) & (c_new > mo))]
            self.assertEqual(got.tolist(), want.tolist(), mo)

    def test_certificates_bind_by_id(self):
        # a certificate applies to the sequence with its input id, whatever its name or position
        asm = PL.AssemblyChange.of([self.cert], ["B", "A"], [self.B, self.A], [self.idB, self.idA])
        self.assertEqual(sorted(asm.changes), ["A"])
        with self.assertRaises(ValueError):
            PL.AssemblyChange.of([self.cert], ["B"], [self.B], [self.idB])          # input id absent
        with self.assertRaises(ValueError):
            PL.AssemblyChange.of([self.cert, self.cert], ["A", "B"], [self.A, self.B], [self.idA, self.idB])
        with self.assertRaises(ValueError):                                       # one id under two names
            PL.AssemblyChange.of([self.cert], ["A", "A2"], [self.A, self.A], [self.idA, self.idA])


class TestMovedCoordinates(unittest.TestCase):
    """A 50-base insertion at 40,000 and a 30-base deletion at 70,000: reused records move by their
    piece's offset, TLEN by the mates' offset difference, SA entries too; calls likewise."""

    def setUp(self):
        rng = random.Random(7)
        self.A = rnd(rng, 100000)
        self.ins = rnd(rng, 50)
        self.cert, self.A2 = certify(self.A, lambda T: [S.Ref(T, 0, 40000), S.Lit(self.ins), S.Ref(T, 40000, 70000),
                                                         S.Ref(T, 70030, 100000)])
        self.ch = RU.Change.of(self.cert)
        self.asm = PL.AssemblyChange(["A"], {"A": self.ch}, {"A": 100000})

    def test_changed_output_intervals(self):
        self.assertEqual(PL.changed_output_intervals(self.ch), [(40000, 40050), (70050, 70050)])
        self.assertFalse(PL.coordinate_preserving(self.ch))

    def test_translate_records(self):
        tr = PL.Translator(self.asm)
        self.assertEqual(tr.shift("A", 10000, 10100), 0)
        self.assertEqual(tr.shift("A", 50000, 50100), 50)
        self.assertEqual(tr.shift("A", 80000, 80100), 20)
        with self.assertRaises(RU.ReuseError):
            tr.shift("A", 39950, 40050)                  # crosses the insertion seam: not a reusable record
        with self.assertRaises(RU.ReuseError):
            tr.shift("A", 70010, 70020)                  # deleted
        t = PL.translate_sam_record
        self.assertEqual(t(b"p\t99\tA\t50001\t60\t100M\t=\t50301\t400\t*\t*\n", tr),
                         b"p\t99\tA\t50051\t60\t100M\t=\t50351\t400\t*\t*\n")
        # mates 30 kb apart across the insertion: TLEN grows by 50 (minus for the reverse mate)
        self.assertEqual(t(b"q\t97\tA\t30001\t60\t100M\t=\t60001\t30100\t*\t*", tr),
                         b"q\t97\tA\t30001\t60\t100M\t=\t60051\t30150\t*\t*")
        self.assertEqual(t(b"q\t145\tA\t60001\t60\t100M\t=\t30001\t-30100\t*\t*", tr),
                         b"q\t145\tA\t60051\t60\t100M\t=\t30001\t-30150\t*\t*")
        # unmapped mate placed at its mate's position; supplementary alignment positions
        self.assertEqual(t(b"u\t137\tA\t80001\t0\t*\t=\t80001\t0\t*\t*", tr),
                         b"u\t137\tA\t80021\t0\t*\t=\t80021\t0\t*\t*")
        self.assertEqual(t(b"v\t2048\tA\t10001\t60\t50M50H\t*\t0\t0\t*\t*\tSA:Z:A,80001,+,50S50M,60,0;", tr),
                         b"v\t2048\tA\t10001\t60\t50M50H\t*\t0\t0\t*\t*\tSA:Z:A,80021,+,50S50M,60,0;")

    def test_regions_and_calls(self):
        d = tempfile.mkdtemp()
        J = lambda x: os.path.join(d, x)                 # noqa: E731
        with open(J("old.sam"), "w") as f:
            f.write("@SQ\tSN:A\tLN:100000\n" + PG +
                    "m\t99\tA\t20001\t60\t100M\t=\t20301\t400\t*\t*\nm\t147\tA\t20301\t60\t100M\t=\t20001\t-400\t*\t*\n"
                    "k\t99\tA\t60001\t60\t100M\t=\t60301\t400\t*\t*\nk\t147\tA\t60301\t60\t100M\t=\t60001\t-400\t*\t*\n")
        with open(J("new.sam"), "w") as f:
            f.write("@SQ\tSN:A\tLN:100020\n" + PG +
                    "m\t99\tA\t85001\t60\t100M\t=\t85301\t400\t*\t*\nm\t147\tA\t85301\t60\t100M\t=\t85001\t-400\t*\t*\n")
        res = PL.recall_regions_assembly(self.asm, J("old.sam"), J("new.sam"), pad=1000, guard=2000)
        reg = res["regions"]["A"]
        inside = lambda p: PL.in_regions(res["regions"], "A", p)     # noqa: E731
        self.assertTrue(inside(20000) and inside(85000) and inside(40020) and inside(70050) and inside(69100))
        self.assertFalse(inside(10000) or inside(60050) or inside(50000) or inside(95000))
        self.assertEqual(res["changed_pairs"], 1)
        self.assertTrue(all(a < b for a, b in reg))
        hdr = "##fileformat=VCFv4.2\n" + BCF + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        with open(J("old.vcf"), "w") as f:
            f.write(hdr + "A\t10001\t.\tA\tC\t50\t.\t.\nA\t40011\t.\tA\tC\t50\t.\t.\nA\t50001\t.\tA\tC\t50\t.\t.\n"
                    "A\t70021\t.\tA\tC\t50\t.\t.\nA\t80001\t.\tAC\tA\t50\t.\t.\n")
        with open(J("fresh.vcf"), "w") as f:
            f.write(hdr + "A\t40021\t.\tA\tT\t50\t.\t.\nA\t45001\t.\tA\tT\t50\t.\t.\nA\t85101\t.\tA\tG\t50\t.\t.\n")
        st = PL.merge_calls(self.asm, J("old.vcf"), J("fresh.vcf"), res["regions"], J("out.vcf"))
        with open(J("out.vcf")) as f:
            body = [line.split("\t")[:2] for line in f if not line.startswith("#")]
        self.assertEqual(body, [["A", "10001"], ["A", "40021"], ["A", "50051"], ["A", "80021"], ["A", "85101"]])
        self.assertEqual((st["records_kept"], st["records_recomputed"]), (3, 2))
        # SAM headers must be the assembly's names and lengths
        with open(J("bad.sam"), "w") as f:
            f.write("@SQ\tSN:A\tLN:100000\n")
        with self.assertRaises(ValueError):
            PL.recall_regions_assembly(self.asm, J("old.sam"), J("bad.sam"))
        with open(J("bare.sam"), "w") as f:
            f.write("m\t99\tA\t85001\t60\t100M\t=\t85301\t400\t*\t*\nm\t147\tA\t85301\t60\t100M\t=\t85001\t-400\t*\t*\n")
        with self.assertRaises(ValueError):
            PL.recall_regions_assembly(self.asm, J("old.sam"), J("bare.sam"))
        with self.assertRaises(ValueError):              # bound some other way, but no program line to compare
            PL.recall_regions_assembly(self.asm, J("old.sam"), J("bare.sam"), headerless_ok=True)
        PL.recall_regions_assembly(self.asm, J("old.sam"), J("bare.sam"), headerless_ok=True, unchecked_tools=True)

    def test_audit_sampling_and_bound(self):
        # one-sided 95% Clopper-Pearson bounds, and a keyed sample independent of the names' order
        self.assertAlmostEqual(PL.binomial_upper(0, 100), 1 - 0.05 ** 0.01, places=12)
        self.assertAlmostEqual(PL.binomial_upper(1, 100), 0.04656, places=4)
        self.assertAlmostEqual(PL.binomial_upper(5, 1000), 0.01048, places=4)
        self.assertEqual((PL.binomial_upper(3, 3), PL.binomial_upper(0, 0)), (1.0, 1.0))
        names = [b"read%d" % i for i in range(20000)]
        picked = [x for x in names if PL.audit_pick(b"k", x, 0.01)]
        self.assertTrue(150 < len(picked) < 260)
        self.assertEqual(picked, [x for x in names if PL.audit_pick(b"k", x, 0.01)])
        self.assertNotEqual(picked, [x for x in names if PL.audit_pick(b"other key", x, 0.01)])
        self.assertFalse(any(PL.audit_pick(b"k", x, 0.0) for x in names[:100]))
        self.assertTrue(all(PL.audit_pick(b"k", x, 1.0) for x in names[:100]))

    def test_records_compared_as_moved_and_canonical(self):
        # a re-mapped pair whose new records are its old ones moved into the new coordinates did not
        # change, and float tags compare by value (minimap2 writes de:f:0.0200, samtools 0.02)
        self.assertEqual(PL.canonical_record(b"r\t0\tA\t5\t60\t4M\t*\t0\t0\t*\t*\tde:f:0.0200\n"),
                         PL.canonical_record(b"r\t0\tA\t5\t60\t4M\t*\t0\t0\t*\t*\tde:f:0.02"))
        self.assertNotEqual(PL.canonical_record(b"r\t0\tA\t5\t60\t4M\t*\t0\t0\t*\t*\tde:f:0.0201"),
                            PL.canonical_record(b"r\t0\tA\t5\t60\t4M\t*\t0\t0\t*\t*\tde:f:0.02"))
        d = tempfile.mkdtemp()
        J = lambda x: os.path.join(d, x)                 # noqa: E731
        with open(J("old.sam"), "w") as f:
            f.write("@SQ\tSN:A\tLN:100000\n" + PG +
                    "u\t99\tA\t50001\t60\t100M\t=\t50301\t400\t*\t*\tde:f:0.02\n"
                    "u\t147\tA\t50301\t60\t100M\t=\t50001\t-400\t*\t*\tde:f:0\n"
                    "v\t99\tA\t50501\t60\t100M\t=\t50801\t400\t*\t*\tde:f:0\n"
                    "v\t147\tA\t50801\t60\t100M\t=\t50501\t-400\t*\t*\tde:f:0\n")
        with open(J("new.sam"), "w") as f:
            f.write("@SQ\tSN:A\tLN:100020\n" + PG +
                    "u\t99\tA\t50051\t60\t100M\t=\t50351\t400\t*\t*\tde:f:0.0200\n"
                    "u\t147\tA\t50351\t60\t100M\t=\t50051\t-400\t*\t*\tde:f:0\n"
                    "v\t99\tA\t50551\t59\t100M\t=\t50851\t400\t*\t*\tde:f:0\n"
                    "v\t147\tA\t50851\t60\t100M\t=\t50551\t-400\t*\t*\tde:f:0\n")
        res = PL.recall_regions_assembly(self.asm, J("old.sam"), J("new.sam"), pad=100, guard=100)
        self.assertEqual((res["remapped_pairs"], res["changed_pairs"]), (2, 1))       # v's MAPQ changed
        inside = lambda p: PL.in_regions(res["regions"], "A", p)     # noqa: E731
        self.assertTrue(inside(50600) and not inside(50200))

    def test_ties_are_remapped(self):
        d = tempfile.mkdtemp()
        J = lambda x: os.path.join(d, x)                 # noqa: E731
        with open(J("old.sam"), "w") as f:
            f.write("@SQ\tSN:A\tLN:100000\n"
                    "t\t99\tA\t50001\t0\t100M\t=\t50301\t400\t*\t*\ts1:i:80\ts2:i:80\n"
                    "t\t147\tA\t50301\t60\t100M\t=\t50001\t-400\t*\t*\ts1:i:90\ts2:i:0\n"
                    "u\t99\tA\t60001\t60\t100M\t=\t60301\t400\t*\t*\ts1:i:90\ts2:i:10\n"
                    "u\t147\tA\t60301\t60\t100M\t=\t60001\t-400\t*\t*\ts1:i:90\ts2:i:0\n")
        self.assertEqual(PL.tied_pairs(J("old.sam"), reasons=PL.TIE_RULES["ties"]), {b"t"})
        self.assertEqual(PL.tied_pairs(J("old.sam")), {b"t", b"u"})     # u has another chain (s2 > 0)
        with open(J("more.sam"), "w") as f:
            f.write("@SQ\tSN:A\tLN:100000\n"
                    "w\t0\tA\t20001\t60\t50M50S\t*\t0\t0\t*\t*\ts1:i:50\ts2:i:0\tSA:Z:A,70001,+,50S50M,60,0;\n"
                    "w\t2048\tA\t70001\t60\t50H50M\t*\t0\t0\t*\t*\ts1:i:50\ts2:i:0\n"
                    "x\t0\tA\t30001\t0\t100M\t*\t0\t0\t*\t*\ts1:i:90\ts2:i:70\n"
                    "y\t0\tA\t40001\t60\t100M\t*\t0\t0\t*\t*\ts1:i:90\ts2:i:70\n"
                    "z\t0\tA\t45001\t60\t100M\t*\t0\t0\t*\t*\n"
                    "q\t0\tA\t47001\t60\t100M\t*\t0\t0\t*\t*\ts1:i:90\ts2:i:0\n")
        names, why = PL.tied_pairs(J("more.sam"), detail=True)
        self.assertEqual((names, why), ({b"w", b"x", b"y", b"z"}, {"mapq0": 1, "chain_tie": 0, "part_tie": 1,
                                                                   "alt_chain": 2, "split": 1, "below60": 1,
                                                                   "untagged": 1}))
        self.assertEqual(PL.tied_pairs(J("more.sam"), reasons=PL.TIE_RULES["ties"]), {b"w", b"x"})
        self.assertEqual(PL.tied_pairs(J("more.sam"), reasons=PL.TIE_RULES["none"]), set())
        txt = render(self.A2, DNA)
        with open(J("r.fq"), "w") as f:
            for nm, p in (("t", 50050), ("u", 60050), ("v", 85000)):
                f.write("@%s/1\n%s\n+\n%s\n" % (nm, txt[p:p + 100], "I" * 100))
        res = PL.reads_to_remap(self.asm_full(), None, None, J("r.fq"), None, J("o.fq"), None, 21, 500,
                                force=PL.tied_pairs(J("old.sam"), reasons=PL.TIE_RULES["ties"]))
        self.assertEqual((res["to_remap"], res["forced"], res["forced_names"]), (1, 1, {b"t"}))
        res = PL.reads_to_remap(self.asm_full(), None, None, J("r.fq"), None, J("o.fq"), None, 21, 500,
                                force=PL.tied_pairs(J("old.sam")))
        self.assertEqual((res["to_remap"], res["forced"], res["forced_names"]), (2, 2, {b"t", b"u"}))
        # the command line refuses a certificate that moves coordinates without the old alignments
        with open(J("c.gsq"), "wb") as f:
            f.write(BIN.encode_certificate_compact(self.cert))
        with open(J("old.fa"), "w") as f:
            f.write(">A\n%s\n" % render(self.A, DNA))
        env = dict(os.environ, PYTHONPATH=os.path.join(os.path.dirname(__file__), ".."))
        base = [sys.executable, "-m", "gl1seq", "reuse-reads", J("c.gsq"), "--old", J("old.fa"), "--reads", J("r.fq"),
                "--remap", J("redo"), "--window", "500"]
        # the default (stationary rule) needs no old alignments: every pair with a k-mer in a moved piece
        # is re-mapped (t, u and v all lie after the insertion)
        r = subprocess.run(base, capture_output=True, text=True, env=env)
        self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
        out = json.loads(r.stdout)
        self.assertEqual((out["to_remap"], out["forced"], out["moving_rule"], out["coordinate_preserving"]),
                         (3, 3, "stationary", False))
        self.assertTrue(out["moving_rule_condition"].startswith("certified"))
        self.assertEqual(out["moved_block"]["kind"], "exact")
        # the unique rule is an explicit choice, needs the old alignments, and is recorded as not exact
        r = subprocess.run(base + ["--moving-rule", "unique"], capture_output=True, text=True, env=env)
        self.assertNotEqual(r.returncode, 0)
        r = subprocess.run(base + ["--moving-rule", "unique", "--old-sam", J("old.sam")], capture_output=True, text=True,
                           env=env)
        self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
        out = json.loads(r.stdout)
        self.assertEqual((out["to_remap"], out["forced"], out["coordinate_preserving"]), (2, 2, False))
        self.assertTrue(out["moving_rule_condition"].startswith("assumed"))

    def test_tie_report(self):
        """The ht tags of minimap2 with gsq's tie report decide which pairs move under --tie-tags;
        a file the patched aligner did not write is refused."""
        d = tempfile.mkdtemp()
        J = lambda x: os.path.join(d, x)                 # noqa: E731
        pg = "@PG\tID:minimap2\tPN:minimap2\tVN:%s\tCL:minimap2 -ax sr\n" % PL.TIE_REPORT_VERSION
        with open(J("ht.sam"), "w") as f:
            f.write("@SQ\tSN:A\tLN:100000\n" + pg +
                    # t: MAPQ 0 but no tie decided anything; u: unique by its record, but a tie decided its pair
                    "t\t99\tA\t50001\t0\t100M\t=\t50301\t400\t*\t*\ts1:i:80\ts2:i:80\tht:i:0\n"
                    "t\t147\tA\t50301\t60\t100M\t=\t50001\t-400\t*\t*\ts1:i:90\ts2:i:0\tht:i:0\n"
                    "u\t99\tA\t60001\t60\t100M\t=\t60301\t400\t*\t*\ts1:i:90\ts2:i:0\tht:i:4\n"
                    "u\t147\tA\t60301\t60\t100M\t=\t60001\t-400\t*\t*\ts1:i:90\ts2:i:0\tht:i:4\n"
                    "v\t77\t*\t0\t0\t*\t*\t0\t0\t*\t*\n"
                    "v\t141\t*\t0\t0\t*\t*\t0\t0\t*\t*\n")
        self.assertEqual(PL.tie_flagged_pairs(J("ht.sam")), {b"u"})
        names, by = PL.tie_flagged_pairs(J("ht.sam"), detail=True)
        self.assertEqual(by["pairing"], 1)
        self.assertEqual(sum(by.values()), 1)
        # bit 32 (anchors at one position) counts only when a certificate reorders pieces
        with open(J("ht.sam")) as f:
            txt32 = f.read().replace("\tht:i:0\n", "\tht:i:32\n")
        with open(J("ht32.sam"), "w") as f:
            f.write(txt32)
        self.assertEqual(PL.tie_flagged_pairs(J("ht32.sam"), mask=PL.TIE_MASK_ALL), {b"t", b"u"})
        self.assertEqual(PL.tie_flagged_pairs(J("ht32.sam"), mask=PL.TIE_MASK_HASH), {b"u"})
        self.assertTrue(self.asm_full().order_preserving())                  # insertions and deletions only
        self.assertFalse(PL.order_preserving(RU.Change([(0, 100, 0, 200), (100, 300, 0, 0)], 300, 300)))   # a move
        self.assertFalse(PL.order_preserving(RU.Change([(0, 100, 0, 0), (100, 200, 0, 50)], 300, 200)))    # a duplication
        self.assertTrue(PL.order_preserving(RU.Change([(0, 100, 0, 0), (100, 150, None, 0), (150, 250, 0, 120)], 220, 250)))
        self.assertEqual(PL.tie_mask(self.asm_full()), PL.TIE_MASK_HASH)
        self.assertEqual(PL.tied_pairs(J("ht.sam")), {b"t"})          # the record-based rule says the opposite
        with open(J("ht.sam")) as f:
            txt = f.read()
        with open(J("stock.sam"), "w") as f:                         # stock minimap2: no tags
            f.write(txt.replace("\tht:i:0", "").replace("\tht:i:4", "").replace(PL.TIE_REPORT_VERSION, "2.28-r1209"))
        with self.assertRaises(ValueError):
            PL.tie_flagged_pairs(J("stock.sam"))
        with open(J("notag.sam"), "w") as f:                         # one mapped record without its tag
            f.write(txt.replace("\tht:i:0\n", "\n", 1))
        with self.assertRaises(ValueError):
            PL.tie_flagged_pairs(J("notag.sam"))
        # the command line moves t and re-maps u under --tie-tags; the record names the rule
        txt2 = render(self.A2, DNA)
        with open(J("r_1.fq"), "w") as f1, open(J("r_2.fq"), "w") as f2:
            for nm, p in (("t", 50000), ("u", 60000), ("v", 85000)):
                f1.write("@%s/1\n%s\n+\n%s\n" % (nm, txt2[p:p + 100], "I" * 100))
                f2.write("@%s/2\n%s\n+\n%s\n" % (nm, txt2[p + 300:p + 400], "I" * 100))
        with open(J("c.gsq"), "wb") as f:
            f.write(BIN.encode_certificate_compact(self.cert))
        with open(J("old.fa"), "w") as f:
            f.write(">A\n%s\n" % render(self.A, DNA))
        env = dict(os.environ, PYTHONPATH=os.path.join(os.path.dirname(__file__), ".."))
        base = [sys.executable, "-m", "gl1seq", "reuse-reads", J("c.gsq"), "--old", J("old.fa"), "--reads", J("r_1.fq"),
                J("r_2.fq"), "--remap", J("redo"), "--window", "500", "--old-sam"]
        r = subprocess.run(base + [J("ht.sam"), "--tie-tags"], capture_output=True, text=True, env=env)
        self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
        out = json.loads(r.stdout)
        self.assertEqual((out["forced"], out["moving_rule"]), (1, "tie-free"))
        with open(out["record"]) as f:
            self.assertEqual(json.load(f)["moving_rule"], "tie-free")
        with open(J("redo_1.fq")) as f:
            self.assertIn("@u/1", f.read())
        r = subprocess.run(base + [J("ht.sam")], capture_output=True, text=True, env=env)
        self.assertEqual(json.loads(r.stdout)["moving_rule"], "stationary")     # the tie report only on request
        # a pair the tie report would move but whose k-mers all stay in place is moved under either rule
        with open(J("ht2.sam"), "w") as f:                           # the incomplete 3.3a3 report is refused
            f.write(txt.replace(PL.TIE_REPORT_VERSION, "2.28-r1209-gsq-ht2"))
        r = subprocess.run(base + [J("ht2.sam"), "--tie-tags"], capture_output=True, text=True, env=env)
        self.assertNotEqual(r.returncode, 0)
        self.assertEqual(PL.tie_flagged_pairs(J("ht2.sam"), versions=PL.TIE_REPORT_VERSIONS), {b"u"})
        r = subprocess.run(base + [J("stock.sam"), "--tie-tags"], capture_output=True, text=True, env=env)
        self.assertNotEqual(r.returncode, 0)
        self.assertIn("reports no ties", r.stdout + r.stderr)

    def test_command_line_moves_reused_records(self):
        d = tempfile.mkdtemp()
        J = lambda x: os.path.join(d, x)                 # noqa: E731
        txt = render(self.A, DNA)
        reads = {"a": 10000, "b": 50000, "c": 80000, "s": 39960}
        with open(J("r.fq"), "w") as f:
            for nm, p in reads.items():
                f.write("@%s\n%s\n+\n%s\n" % (nm, txt[p:p + 100], "I" * 100))
        with open(J("old.sam"), "w") as f:
            f.write("@SQ\tSN:A\tLN:100000\n" + PG)
            for nm, p in reads.items():
                f.write("%s\t0\tA\t%d\t60\t100M\t*\t0\t0\t*\t*\ts1:i:90\ts2:i:0\n" % (nm, p + 1))
        with open(J("c.gsq"), "wb") as f:
            f.write(BIN.encode_certificate_compact(self.cert))
        with open(J("old.fa"), "w") as f:
            f.write(">A\n%s\n" % txt)
        env = dict(os.environ, PYTHONPATH=os.path.join(os.path.dirname(__file__), ".."))
        run = lambda *a: subprocess.run([sys.executable, "-m", "gl1seq", *a], capture_output=True, text=True, env=env)  # noqa: E731
        r = run("reuse-reads", J("c.gsq"), "--old", J("old.fa"), "--reads", J("r.fq"), "--remap", J("redo"),
                "--window", "500")
        self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
        self.assertEqual(json.loads(r.stdout)["to_remap"], 3)           # stationary: b and c lie in moved pieces
        r = run("reuse-reads", J("c.gsq"), "--old", J("old.fa"), "--reads", J("r.fq"), "--remap", J("redo"),
                "--window", "500", "--old-sam", J("old.sam"), "--moving-rule", "unique")
        self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
        self.assertEqual(json.loads(r.stdout)["to_remap"], 1)
        with open(J("redo.fq")) as f:
            self.assertEqual(f.readline().strip(), "@s")
        with open(J("new.sam"), "w") as f:
            f.write("@SQ\tSN:A\tLN:100020\n" + PG + "s\t0\tA\t39961\t60\t100M\t*\t0\t0\t*\t*\n")
        r = run("reuse-merge", "--reuse", J("redo.reuse.json"), "--old-sam", J("old.sam"), "--new-sam", J("new.sam"),
                "-o", J("m.sam"))
        self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
        with open(J("m.sam")) as f:
            body = {line.split("\t")[0]: int(line.split("\t")[3]) for line in f if not line.startswith("@")}
        self.assertEqual(body, {"a": 10001, "b": 50051, "c": 80021, "s": 39961})
        # an audit re-maps a sample of the reusable reads (here all) and compares them at the merge
        r = run("reuse-reads", J("c.gsq"), "--old", J("old.fa"), "--reads", J("r.fq"), "--remap", J("aud"),
                "--window", "500", "--old-sam", J("old.sam"), "--moving-rule", "unique", "--audit", "1",
                "--audit-key", "00")
        self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
        out = json.loads(r.stdout)
        self.assertEqual((out["to_remap"], out["audited"]), (1, 3))
        with open(J("aud.fq")) as f:
            self.assertEqual(sorted(x.strip()[1:] for x in f if x.startswith("@")), ["a", "b", "c", "s"])
        moved = {"a": 10001, "b": 50051, "c": 80021}

        def new_sam(mapq_c):                           # in the reads' order, as reuse-reads writes them
            with open(J("anew.sam"), "w") as f:
                f.write("@SQ\tSN:A\tLN:100020\n" + PG)
                for nm, p in moved.items():
                    f.write("%s\t0\tA\t%d\t%d\t100M\t*\t0\t0\t*\t*\ts1:i:90\ts2:i:0\n"
                            % (nm, p, mapq_c if nm == "c" else 60))
                f.write("s\t0\tA\t39961\t60\t100M\t*\t0\t0\t*\t*\n")
        new_sam(60)
        args = ("reuse-merge", "--reuse", J("aud.reuse.json"), "--old-sam", J("old.sam"), "--new-sam", J("anew.sam"),
                "-o", J("am.sam"))
        r = run(*args)
        self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
        au = json.loads(r.stdout)["audit"]
        self.assertEqual((au["sampled"], au["differing"], au["declaration_held"]), (3, 0, True))
        self.assertAlmostEqual(au["rate_upper_95"], 1 - 0.05 ** (1 / 3))
        new_sam(59)                                    # re-mapping disagrees with the moved record of c
        r = run(*args)
        self.assertEqual(r.returncode, 3, r.stdout + r.stderr)
        au = json.loads(r.stdout)["audit"]
        self.assertEqual((au["differing"], au["declaration_held"], au["examples"][0]["name"]), (1, False, "c"))
        with open(J("am.sam")) as f:
            body = {line.split("\t")[0]: line.split("\t")[4] for line in f if not line.startswith("@")}
        self.assertEqual(body["c"], "59")              # the merged output keeps the re-mapped records
        with open(J("aud.audit.txt"), "a") as f:
            f.write("x\n")
        r = run(*args)
        self.assertEqual(r.returncode, 1)              # the sample file must be the one the record names

    def asm_full(self):
        return PL.AssemblyChange(["A"], {"A": self.ch}, {"A": 100000}, {"A": self.A}, {"A": self.A2})

    def test_same_regions_as_before_when_coordinates_kept(self):
        # for a certificate that keeps coordinates the general function gives the 3.3 regions
        rng = random.Random(5)
        A = rnd(rng, 60000)
        cert, A2 = certify(A, lambda T: [S.Ref(T, 0, 20000), S.Lit(bytes([15]) * 3000), S.Ref(T, 23000, 50000),
                                         S.Lit(bytes([2])), S.Ref(T, 50001, 60000)])
        ch = RU.Change.of(cert)
        d = tempfile.mkdtemp()
        for trial in range(20):
            lines_old, lines_new = [], []
            for i in range(30):
                p = rng.randrange(1, 59000)
                q = p if rng.random() < 0.5 else rng.randrange(1, 59000)
                lines_old.append("r%d\t0\tA\t%d\t60\t%dM\t*\t0\t0\t*\t*\n" % (i, p, rng.randint(50, 150)))
                lines_new.append("r%d\t0\tA\t%d\t60\t%dM\t*\t0\t0\t*\t*\n" % (i, q, rng.randint(50, 150)))
            for nm, lines in (("o.sam", lines_old), ("n.sam", lines_new)):
                with open(os.path.join(d, nm), "w") as f:
                    f.write("@SQ\tSN:A\tLN:60000\n" + PG + "".join(lines))
            old = PL.recall_regions(ch, os.path.join(d, "o.sam"), os.path.join(d, "n.sam"))
            new = PL.recall_regions_assembly(PL.AssemblyChange.single(ch, name="A"), os.path.join(d, "o.sam"),
                                             os.path.join(d, "n.sam"))
            self.assertEqual(old["regions"], new["regions"].get("A", []))
            self.assertEqual(old["compute"], new["compute"].get("A", []))


class TestManifestsAndRecords(unittest.TestCase):
    def setUp(self):
        rng = random.Random(44)
        self.A = rnd(rng, 40000)
        self.B = rnd(rng, 20000)
        self.cert, self.A2 = certify(self.A, lambda T: [S.Ref(T, 0, 15000), S.Lit(bytes([15]) * 2000),
                                                         S.Ref(T, 17000, 40000)])
        self.d = tempfile.mkdtemp()
        J = self.J = lambda x: os.path.join(self.d, x)    # noqa: E731
        with open(J("c.gsq"), "wb") as f:
            f.write(BIN.encode_certificate_compact(self.cert))
        with open(J("old.fa"), "w") as f:
            f.write(">A\n%s\n>B\n%s\n" % (render(self.A, DNA), render(self.B, DNA)))
        tA, tB = render(self.A, DNA), render(self.B, DNA)
        with open(J("r_1.fq"), "w") as f1, open(J("r_2.fq"), "w") as f2:
            for i in range(300):
                t = tA if i % 3 else tB
                p = rng.randrange(0, len(t) - 400)
                f1.write("@p%d/1\n%s\n+\n%s\n" % (i, t[p:p + 100], "I" * 100))
                f2.write("@p%d/2\n%s\n+\n%s\n" % (i, revcomp_text(t[p + 300:p + 400]), "I" * 100))
        self.env = dict(os.environ, PYTHONPATH=os.path.join(os.path.dirname(__file__), ".."))

    def gsq(self, *args):
        r = subprocess.run([sys.executable, "-m", "gl1seq", *args], capture_output=True, text=True, env=self.env)
        return r.returncode, (json.loads(r.stdout) if r.stdout.strip() else {}), r.stderr

    def unmapped_sam(self, path, names, header=True, lengths=(40000, 20000), pg=PG):
        with open(path, "w") as f:
            if header:
                f.write("@SQ\tSN:A\tLN:%d\n@SQ\tSN:B\tLN:%d\n" % lengths + pg)
            for nm in names:
                f.write("%s\t77\t*\t0\t0\t*\t*\t0\t0\t*\t*\n%s\t141\t*\t0\t0\t*\t*\t0\t0\t*\t*\n" % (nm, nm))

    def fq_names(self, path):
        with open(path) as f:
            return [line[1:].split()[0][:-2] for k, line in enumerate(f) if k % 4 == 0]

    def test_manifest_record_chain(self):
        J = self.J
        names = self.fq_names(J("r_1.fq"))
        self.unmapped_sam(J("old.sam"), names)
        self.unmapped_sam(J("old_bare.sam"), names, header=False)
        rc, res, err = self.gsq("manifest", "make", "--reference", J("old.fa"), "--reads", J("r_1.fq"), J("r_2.fq"),
                                "--alignments", J("old.sam"), J("old_bare.sam"), "--program", "minimap2",
                                "--program-version", "2.28-r1209", "--args", "-ax sr --secondary=no",
                                "--semantics", "align/minimap2-sr/1", "--param", "k=21", "--param", "window=500",
                                "-o", J("run.json"))
        self.assertEqual(rc, 0, err + str(res))
        self.assertEqual(res["sequences"], 2)
        rc, res, err = self.gsq("manifest", "check", J("run.json"), "--reference", J("old.fa"))
        self.assertEqual(rc, 0, err + str(res))
        self.assertEqual(len(res["checked"]), 1 + 5)      # the reference's ids, then every listed file
        # reads, parameters and reference must be the manifest's
        rc, res, err = self.gsq("reuse-reads", J("c.gsq"), "--old", J("old.fa"), "--reads", J("r_1.fq"), J("r_2.fq"),
                                "--remap", J("redo"), "--window", "2000", "--manifest", J("run.json"))
        self.assertNotEqual(rc, 0)                         # window 2,000 against the manifest's 500
        rc, res, err = self.gsq("reuse-reads", J("c.gsq"), "--old", J("old.fa"), "--reads", J("r_2.fq"), J("r_1.fq"),
                                "--remap", J("redo"), "--window", "500", "--manifest", J("run.json"))
        self.assertNotEqual(rc, 0)                         # reads swapped
        rc, res, err = self.gsq("reuse-reads", J("c.gsq"), "--old", J("old.fa"), "--reads", J("r_1.fq"), J("r_2.fq"),
                                "--remap", J("redo"), "--window", "500", "--manifest", J("run.json"))
        self.assertEqual(rc, 0, err + str(res))
        self.assertTrue(res["manifest_checked"])
        self.assertEqual((res["sequences"], res["changed_sequences"]), (2, ["A"]))
        self.assertEqual(res["reference_ids"], "from the manifest (file SHA-256)")   # the file is the one it names
        # the same sequences in another FASTA layout: not the file the manifest names, so the ids are computed
        with open(J("old.fa")) as f:
            txt = f.read()
        with open(J("old_wrapped.fa"), "w") as f:
            for line in txt.splitlines():
                f.write(line + "\n" if line.startswith(">") else "\n".join(line[i:i + 60] for i in range(0, len(line), 60)) + "\n")
        rc, res2, err = self.gsq("reuse-reads", J("c.gsq"), "--old", J("old_wrapped.fa"), "--reads", J("r_1.fq"),
                                 J("r_2.fq"), "--remap", J("redo2"), "--window", "500", "--manifest", J("run.json"))
        self.assertEqual(rc, 0, err + str(res2))
        self.assertEqual(res2["reference_ids"], "computed")
        self.assertEqual(res2["to_remap"], res["to_remap"])
        with open(res["record"]) as f:
            rec = json.load(f)
        self.assertEqual(rec["remap_names"]["count"], res["to_remap"])
        # the digests computed in the classification pass are the files' own
        self.assertEqual([x["sha256"] for x in rec["reads"]], [MF.sha256_file(J("r_1.fq")), MF.sha256_file(J("r_2.fq"))])
        self.assertEqual([x["sha256"] for x in rec["remap"]],
                         [MF.sha256_file(J("redo_1.fq")), MF.sha256_file(J("redo_2.fq"))])
        self.assertEqual(rec["reads_names"]["count"], 300)
        self.assertEqual(PL.NameSet.of_sam(J("old.sam")).as_dict(), rec["reads_names"])
        redo = self.fq_names(J("redo_1.fq"))
        self.unmapped_sam(J("new.sam"), redo, lengths=(40000, 20000))
        common = ["--regions", J("r.bed"), "--compute", J("c.bed")]
        rc, res, err = self.gsq("reuse-regions", "--reuse", res["record"], "--old-sam", J("old.sam"),
                                "--new-sam", J("new.sam"), *common)
        self.assertEqual(rc, 0, err + str(res))
        with open(J("r.bed")) as f:
            bed = [line.split() for line in f]
        self.assertEqual(bed, [["A", "14000", "18000"]])           # the masked letters, padded by 1 kb
        record = J("redo.reuse.json")
        # a new SAM that is not the re-mapped reads, a headerless old SAM, a manifest that does not name it
        self.unmapped_sam(J("wrong.sam"), redo[1:])
        rc, res, err = self.gsq("reuse-regions", "--reuse", record, "--old-sam", J("old.sam"), "--new-sam",
                                J("wrong.sam"), *common)
        self.assertNotEqual(rc, 0)
        # the record carries its manifest, which names the headerless old SAM: bound without --manifest
        rc, res, err = self.gsq("reuse-regions", "--reuse", record, "--old-sam", J("old_bare.sam"), "--new-sam",
                                J("new.sam"), *common)
        self.assertEqual(rc, 0, err + str(res))
        self.assertTrue(res["old_sam_bound_by_manifest"])
        rc, res, err = self.gsq("reuse-regions", "--reuse", record, "--old-sam", J("old_bare.sam"), "--new-sam",
                                J("new.sam"), "--manifest", J("run.json"), *common)
        self.assertEqual(rc, 0, err + str(res))
        self.assertTrue(res["old_sam_bound_by_manifest"])
        with open(J("old_bare.sam"), "a") as f:
            f.write("extra\t77\t*\t0\t0\t*\t*\t0\t0\t*\t*\n")
        rc, res, err = self.gsq("reuse-regions", "--reuse", record, "--old-sam", J("old_bare.sam"), "--new-sam",
                                J("new.sam"), "--manifest", J("run.json"), *common)
        self.assertNotEqual(rc, 0)
        # merge and calls through the record
        rc, res, err = self.gsq("reuse-merge", "--reuse", record, "--old-sam", J("old.sam"), "--new-sam", J("new.sam"),
                                "-o", J("m.sam"))
        self.assertEqual(rc, 0, err + str(res))
        self.assertEqual(res["remapped_reads"], len(redo))
        hdr = "##fileformat=VCFv4.2\n" + BCF + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        with open(J("old.vcf"), "w") as f:
            f.write(hdr + "A\t1001\t.\tA\tC\t50\t.\t.\nA\t15001\t.\tA\tC\t50\t.\t.\nB\t501\t.\tA\tC\t50\t.\t.\n")
        with open(J("fresh.vcf"), "w") as f:
            f.write(hdr + "A\t14501\t.\tA\tG\t50\t.\t.\nA\t30001\t.\tA\tG\t50\t.\t.\n")
        rc, res, err = self.gsq("reuse-calls", "--reuse", record, "--old-vcf", J("old.vcf"), "--new-vcf",
                                J("fresh.vcf"), "--regions", J("r.bed"), "-o", J("calls.vcf"))
        self.assertEqual(rc, 0, err + str(res))
        with open(J("calls.vcf")) as f:
            body = [line.split("\t")[:2] for line in f if not line.startswith("#")]
        self.assertEqual(body, [["A", "1001"], ["A", "14501"], ["B", "501"]])
        # an edited certificate no longer matches the record
        with open(J("c.gsq"), "ab") as f:
            f.write(b"\x00")
        rc, res, err = self.gsq("reuse-merge", "--reuse", record, "--old-sam", J("old.sam"), "--new-sam", J("new.sam"),
                                "-o", J("m2.sam"))
        self.assertNotEqual(rc, 0)

    def test_later_steps_honour_the_record(self):
        # every later step re-reads the record's manifest and refuses files it does not name, SAM
        # files mapped to another assembly, VCFs called on one, and regions reuse-regions did not write
        J = self.J
        names = self.fq_names(J("r_1.fq"))
        self.unmapped_sam(J("old.sam"), names)
        hdr = "##fileformat=VCFv4.2\n##contig=<ID=A,length=40000>\n##contig=<ID=B,length=20000>\n" + BCF + \
              "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        with open(J("old.vcf"), "w") as f:
            f.write(hdr + "A\t1001\t.\tA\tC\t50\t.\t.\nA\t15001\t.\tA\tC\t50\t.\t.\nB\t501\t.\tA\tC\t50\t.\t.\n")
        rc, res, err = self.gsq("manifest", "make", "--reference", J("old.fa"), "--reads", J("r_1.fq"), J("r_2.fq"),
                                "--alignments", J("old.sam"), "--calls", J("old.vcf"), "-o", J("run.json"))
        self.assertEqual(rc, 0, err)
        rc, res, err = self.gsq("reuse-reads", J("c.gsq"), "--old", J("old.fa"), "--reads", J("r_1.fq"), J("r_2.fq"),
                                "--remap", J("redo"), "--window", "500", "--manifest", J("run.json"))
        self.assertEqual(rc, 0, err + str(res))
        record = res["record"]
        redo = self.fq_names(J("redo_1.fq"))
        self.unmapped_sam(J("new.sam"), redo)
        with open(J("old.sam")) as f:
            lines = f.read().split("\n")
        lines[3] = lines[3].replace("\t77\t*\t0\t0\t", "\t77\t*\t0\t1\t")      # same read names, one record edited
        assert lines[3].startswith("p0\t77\t*\t0\t1\t")
        with open(J("old_edited.sam"), "w") as f:
            f.write("\n".join(lines))
        self.unmapped_sam(J("new_wrong_header.sam"), redo, lengths=(40000, 20001))
        merge = ("reuse-merge", "--reuse", record, "-o", J("m.sam"))
        rc, res, err = self.gsq(*merge, "--old-sam", J("old_edited.sam"), "--new-sam", J("new.sam"))
        self.assertNotEqual(rc, 0)
        self.assertIn("manifest", res.get("error", ""))
        rc, res, err = self.gsq(*merge, "--old-sam", J("old.sam"), "--new-sam", J("new_wrong_header.sam"))
        self.assertNotEqual(rc, 0)
        self.assertIn("new assembly", res.get("error", ""))
        rc, res, err = self.gsq(*merge, "--old-sam", J("old.sam"), "--new-sam", J("new.sam"))
        self.assertEqual(rc, 0, err + str(res))
        self.assertTrue(res["old_sam_bound"])
        # calls: the regions must come from reuse-regions under this record
        calls = ("reuse-calls", "--reuse", record, "--new-vcf", J("fresh.vcf"), "-o", J("calls.vcf"))
        new_hdr = hdr.replace("ID=A,length=40000", "ID=A,length=40000")
        with open(J("fresh.vcf"), "w") as f:
            f.write(new_hdr + "A\t14501\t.\tA\tG\t50\t.\t.\n")
        with open(J("r.bed"), "w") as f:
            f.write("A\t14000\t18000\n")
        rc, res, err = self.gsq(*calls, "--old-vcf", J("old.vcf"), "--regions", J("r.bed"))
        self.assertNotEqual(rc, 0)                         # no regions record yet
        rc, res, err = self.gsq("reuse-regions", "--reuse", record, "--old-sam", J("old.sam"), "--new-sam",
                                J("new.sam"), "--regions", J("r.bed"), "--compute", J("c.bed"))
        self.assertEqual(rc, 0, err + str(res))
        rc, res, err = self.gsq(*calls, "--old-vcf", J("old.vcf"), "--regions", J("r.bed"))
        self.assertEqual(rc, 0, err + str(res))
        self.assertTrue(res["old_vcf_bound_by_manifest"])
        self.assertEqual(res["vcf_headers_checked"], {"old": True, "new": True})
        self.assertEqual(res["new_records_outside_compute"], 0)
        with open(J("old.vcf")) as f:
            edited = f.read().replace("A\t1001\t.\tA\tC\t50", "A\t1001\t.\tA\tT\t50")
        with open(J("old_edited.vcf"), "w") as f:
            f.write(edited)
        rc, res, err = self.gsq(*calls, "--old-vcf", J("old_edited.vcf"), "--regions", J("r.bed"))
        self.assertNotEqual(rc, 0)                         # not the calls the manifest names
        with open(J("r2.bed"), "w") as f:
            f.write("A\t14000\t18001\n")
        rc, res, err = self.gsq(*calls, "--old-vcf", J("old.vcf"), "--regions", J("r2.bed"))
        self.assertNotEqual(rc, 0)                         # not the regions reuse-regions wrote
        with open(J("fresh_other.vcf"), "w") as f:
            f.write(hdr.replace("ID=B,length=20000", "ID=B,length=19999") + "A\t14501\t.\tA\tG\t50\t.\t.\n")
        calls_other = ("reuse-calls", "--reuse", record, "--new-vcf", J("fresh_other.vcf"), "-o", J("calls.vcf"))
        rc, res, err = self.gsq(*calls_other, "--old-vcf", J("old.vcf"), "--regions", J("r.bed"))
        self.assertNotEqual(rc, 0)                         # called on another assembly
        # a manifest edited after the record was made is refused by every step
        with open(J("run.json"), "a") as f:
            f.write(" ")
        rc, res, err = self.gsq(*merge, "--old-sam", J("old.sam"), "--new-sam", J("new.sam"))
        self.assertNotEqual(rc, 0)
        self.assertIn("changed after", res.get("error", ""))

    def test_bounded_and_call_audits(self):
        # an audit sized from a target bound (exhaustive when there are fewer reusable pairs), and
        # windows where calls are reused that the caller recomputes, compared with the old calls
        J = self.J
        names = self.fq_names(J("r_1.fq"))
        self.unmapped_sam(J("old.sam"), names)
        rc, res, err = self.gsq("reuse-reads", J("c.gsq"), "--old", J("old.fa"), "--reads", J("r_1.fq"), J("r_2.fq"),
                                "--remap", J("redo"), "--window", "500", "--audit-bound", "0.001",
                                "--audit-key", "0a", "--old-sam", J("old.sam"))
        self.assertEqual(rc, 0, err + str(res))
        self.assertEqual(res["audit_needed"], PL.audit_size(0.001))            # 2,995 pairs
        self.assertEqual((res["audited"], res["audit_exhaustive"]), (res["reused"], True))
        rec_path = res["record"]
        with open(rec_path) as f:
            rec = json.load(f)
        self.assertEqual((rec["audit"]["mode"], rec["audit"]["needed"]), ("bound", 2995))
        redo = self.fq_names(J("redo_1.fq"))
        self.assertEqual(len(redo), res["to_remap"] + res["audited"])
        self.unmapped_sam(J("new.sam"), redo)
        rc, res, err = self.gsq("reuse-merge", "--reuse", rec_path, "--old-sam", J("old.sam"), "--new-sam", J("new.sam"),
                                "-o", J("m.sam"))
        self.assertEqual(rc, 0, err + str(res))
        self.assertEqual((res["audit"]["differing"], res["audit"]["target_met"]), (0, True))
        # a bound the sample cannot reach without exhausting it is reported as such
        rc, res, err = self.gsq("reuse-reads", J("c.gsq"), "--old", J("old.fa"), "--reads", J("r_1.fq"), J("r_2.fq"),
                                "--remap", J("redo2"), "--window", "500", "--audit-bound", "0.5", "--audit-key", "0a")
        self.assertEqual(rc, 0, err + str(res))
        self.assertEqual((res["audit_needed"], res["audited"], res["audit_exhaustive"]), (5, 5, False))
        # call audit windows
        rc, res, err = self.gsq("reuse-regions", "--reuse", rec_path, "--old-sam", J("old.sam"), "--new-sam",
                                J("new.sam"), "--regions", J("r.bed"), "--compute", J("c.bed"), "--audit-windows", "4",
                                "--audit-window-bases", "3000", "--audit-key", "0b")
        self.assertEqual(rc, 0, err + str(res))
        self.assertEqual(res["audit_windows"], 4)
        with open(res["regions_record"]) as f:
            win = json.load(f)["audit"]["windows"]
        for nm, v in win.items():
            for a, b in v:
                self.assertTrue(nm != "A" or b <= 14000 or a >= 18000)     # outside the replaced regions
        hdr = "##fileformat=VCFv4.2\n" + BCF + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        old_recs = [("A", 1001), ("A", 9001), ("A", 15001), ("A", 25001), ("B", 501), ("B", 12001)]
        with open(J("old.vcf"), "w") as f:
            f.write(hdr + "".join("%s\t%d\t.\tA\tC\t50\t.\t.\n" % x for x in old_recs))
        inside = [x for x in old_recs if any(a <= x[1] - 1 < b for a, b in win.get(x[0], []))]

        def fresh(path, change=False):
            with open(path, "w") as f:
                f.write(hdr + "A\t14501\t.\tA\tG\t50\t.\t.\n")
                for i, x in enumerate(inside):
                    alt = "T" if change and i == 0 else "C"
                    f.write("%s\t%d\t.\tA\t%s\t50\t.\t.\n" % (x[0], x[1], alt))
        fresh(J("fresh.vcf"))
        calls = ("reuse-calls", "--reuse", rec_path, "--old-vcf", J("old.vcf"), "--regions", J("r.bed"))
        rc, res, err = self.gsq(*calls, "--new-vcf", J("fresh.vcf"), "-o", J("calls.vcf"))
        self.assertEqual(rc, 0, err + str(res))
        self.assertEqual((res["audit"]["windows"], res["audit"]["differing_windows"],
                          res["audit"]["records_compared"]), (4, 0, len(inside)))
        self.assertTrue(inside)                                    # key 0b puts B:501 in a window
        fresh(J("fresh_bad.vcf"), change=True)
        rc, res, err = self.gsq(*calls, "--new-vcf", J("fresh_bad.vcf"), "-o", J("calls2.vcf"))
        self.assertEqual(rc, 3, err + str(res))                      # the caller's declaration failed here
        self.assertGreaterEqual(res["audit"]["differing_windows"], 1)
        # a window the caller cannot recompute from its reads (3.3a6: for bcftools, one holding a
        # column of more than 255 reads) is left out: not compared, its old calls kept
        nm0, p0 = inside[0]
        w0 = [(nm0, a, b) for a, b in win[nm0] if a <= p0 - 1 < b]
        with open(J("skip.bed"), "w") as f:
            f.writelines("%s\t%d\t%d\n" % w for w in sorted(set(w0)))
        rc, res, err = self.gsq(*calls, "--new-vcf", J("fresh_bad.vcf"), "-o", J("calls3.vcf"), "--audit-skip",
                                J("skip.bed"))
        self.assertEqual(rc, 0, err + str(res))
        self.assertEqual(res["audit_windows_skipped"], len(w0))
        self.assertEqual(res.get("audit", {}).get("differing_windows", 0), 0)
        with open(J("calls3.vcf")) as f:
            self.assertIn("%s\t%d\t.\tA\tC\t" % (nm0, p0), f.read())          # the old call, not the window's
        with open(J("skip_bad.bed"), "w") as f:
            f.write("%s\t%d\t%d\n" % (nm0, w0[0][1] + 1, w0[0][2] + 1))
        rc, res, err = self.gsq(*calls, "--new-vcf", J("fresh.vcf"), "-o", J("calls4.vcf"), "--audit-skip",
                                J("skip_bad.bed"))
        self.assertNotEqual(rc, 0)
        self.assertIn("regions record does not hold", res.get("error", "") + err)
        # a sequence called whole: all its calls are the new ones; the audit's windows on it are left out
        with open(J("whole.vcf"), "w") as f:
            f.write(hdr + "A\t14501\t.\tA\tG\t50\t.\t.\n" + "B\t7\t.\tA\tG\t50\t.\t.\n")
        rc, res, err = self.gsq(*calls, "--new-vcf", J("whole.vcf"), "-o", J("calls5.vcf"), "--whole-sequences", "B")
        self.assertEqual(rc, 0, err + str(res))
        self.assertEqual(res["whole_sequences"], ["B"])
        self.assertEqual(res["audit_windows_on_whole_sequences"], len(win.get("B", [])))
        with open(J("calls5.vcf")) as f:
            body = [x.split("\t")[:2] for x in f if not x.startswith("#")]
        self.assertEqual([x for x in body if x[0] == "B"], [["B", "7"]])
        self.assertIn(["A", "1001"], body)
        rc, res, err = self.gsq(*calls, "--new-vcf", J("whole.vcf"), "-o", J("calls6.vcf"), "--whole-sequences", "C")
        self.assertNotEqual(rc, 0)
        self.assertIn("does not hold", res.get("error", "") + err)

    def test_plan(self):
        from gl1seq import plan as PN
        J = self.J
        # rates under which re-mapping everything is cheaper: every pair goes to re-mapping
        with open(J("rates.json"), "w") as f:
            json.dump({"map_per_pair": 1e-9, "merge_per_pair": 1.0}, f)
        rc, res, err = self.gsq("reuse-reads", J("c.gsq"), "--old", J("old.fa"), "--reads", J("r_1.fq"), J("r_2.fq"),
                                "--remap", J("all"), "--window", "500", "--plan", "auto", "--rates", J("rates.json"))
        self.assertEqual(rc, 0, err + str(res))
        # decided from the certificate and the read count, before building the block set
        self.assertEqual((res["plan"]["stage"], res["plan"]["choice"], res["plan"]["applied"]),
                         ("certificate", "recompute", True))
        self.assertEqual((res["classified"], res["reused"], res["to_remap"], res["pairs"]), (False, 0, 300, 300))
        with open(J("all_1.fq")) as f, open(J("r_1.fq")) as g:
            self.assertEqual(f.read(), g.read())
        with open(J("all.reuse.json")) as f:
            rec = json.load(f)
        self.assertEqual(rec["remap_names"], rec["reads_names"])
        self.assertEqual(rec["remap"][0]["sha256"], rec["reads"][0]["sha256"])
        # cheap classification, but re-mapped pairs a thousand times harder than the average one:
        # passes the certificate stage, decided from the classified sample (planner v2)
        with open(J("rates2.json"), "w") as f:
            json.dump({"map_per_pair": 1e-2, "classify_per_pair": 1e-9, "zone_per_symbol": 1e-12,
                       "merge_cli_per_pair": 1e-9, "step_fixed_s": 0.0, "map_fixed_per_base": 0.0,
                       "remap_difficulty_hi": 1000.0}, f)
        rc, res, err = self.gsq("reuse-reads", J("c.gsq"), "--old", J("old.fa"), "--reads", J("r_1.fq"), J("r_2.fq"),
                                "--remap", J("all2"), "--window", "500", "--plan", "auto", "--rates", J("rates2.json"))
        self.assertEqual(rc, 0, err + str(res))
        self.assertEqual((res["plan"]["stage"], res["plan"]["choice"], res["reused"], res["to_remap"]),
                         ("sample", "recompute", 0, 300))
        self.assertEqual(res["plan"]["sample"]["sampled"], 300)          # a small read set is sampled whole
        self.assertEqual(res["plan"]["model"], "v2")
        # with the default rates a read set this small maps in milliseconds: the fixed costs of
        # reuse decide at the certificate stage (B26)
        rc, res, err = self.gsq("reuse-reads", J("c.gsq"), "--old", J("old.fa"), "--reads", J("r_1.fq"), J("r_2.fq"),
                                "--remap", J("some0"), "--window", "500", "--plan", "report")
        self.assertEqual((rc, res["plan"]["choice"], res["plan"]["stage"]), (0, "recompute", "certificate"), err)
        # a costly aligner: reuse pays
        with open(J("rates3.json"), "w") as f:
            json.dump({"map_per_pair": 1.0}, f)
        rc, res, err = self.gsq("reuse-reads", J("c.gsq"), "--old", J("old.fa"), "--reads", J("r_1.fq"), J("r_2.fq"),
                                "--remap", J("some"), "--window", "500", "--plan", "report", "--rates", J("rates3.json"))
        self.assertEqual((rc, res["plan"]["choice"], res["plan"]["stage"]), (0, "reuse", "sample"), err)
        self.assertLess(res["to_remap"], 300)
        # the predictions are linear in the sizes
        p = PN.plan_alignment(1000, 100)
        self.assertAlmostEqual(p["full_s"], 1000 * PN.DEFAULT_RATES["map_per_pair"])
        self.assertEqual(PN.plan_calls(10 ** 6, 10 ** 6, 50)["choice"], "recompute")
        s = PN.sample_fraction([True] * 30 + [False] * 70)
        self.assertTrue(s["low"] < 0.3 < s["high"])

    def test_verification_budget(self):
        """The reuse commands verify certificates within gsq verify's budget, which the options change;
        reuse-reads verifies each certificate once and records the SHA-256 of the bytes it verified."""
        J = self.J
        names = self.fq_names(J("r_1.fq"))
        self.unmapped_sam(J("old.sam"), names)
        args = ["reuse-reads", J("c.gsq"), "--old", J("old.fa"), "--reads", J("r_1.fq"), J("r_2.fq"),
                "--remap", J("redo"), "--window", "500", "--old-sam", J("old.sam")]
        rc, res, err = self.gsq(*args, "--max-steps", "1")
        self.assertEqual(rc, 1, err + str(res))
        self.assertIn("steps", res["error"])
        rc, res, err = self.gsq(*args, "--max-symbols", "100")
        self.assertEqual(rc, 1, err + str(res))
        rc, res, err = self.gsq(*args, "--max-symbols", "500000000", "--max-steps", "40000000")
        self.assertEqual(rc, 0, err + str(res))
        with open(J("redo.reuse.json")) as f:
            rec = json.load(f)
        with open(J("c.gsq"), "rb") as f:
            self.assertEqual(rec["certificates"][0]["sha256"], hashlib.sha256(f.read()).hexdigest())
        self.assertEqual(rec["certificates"][0]["sequence"], "A")
        self.unmapped_sam(J("redo.sam"), self.fq_names(J("redo_1.fq")), lengths=(40000, 20000))
        merge = ["reuse-merge", "--reuse", J("redo.reuse.json"), "--old-sam", J("old.sam"), "--new-sam", J("redo.sam"),
                 "-o", J("merged.sam")]
        rc, res, err = self.gsq(*merge, "--max-steps", "1")          # the later steps verify again, within theirs
        self.assertEqual(rc, 1, err + str(res))
        self.assertIn("steps", res["error"])
        rc, res, err = self.gsq(*merge)
        self.assertEqual(rc, 0, err + str(res))

    def test_manifest_names_cache(self):
        J = self.J
        args = ["reuse-reads", J("c.gsq"), "--old", J("old.fa"), "--reads", J("r_1.fq"), J("r_2.fq"), "--remap",
                J("redo"), "--window", "500", "--max-occ", "5000", "--kmer-counts", J("k.npz")]
        rc, res, err = self.gsq(*args)
        self.assertEqual((rc, res.get("kmer_counts", {}).get("cache")), (0, "written"), err)
        rc, res, err = self.gsq("manifest", "make", "--reference", J("old.fa"), "--reads", J("r_1.fq"), J("r_2.fq"),
                                "--kmer-counts", J("k.npz"), "-o", J("run.json"))
        self.assertEqual(rc, 0, err)
        rc, res, err = self.gsq(*args, "--manifest", J("run.json"))
        self.assertEqual(rc, 0, err + str(res))
        self.assertEqual(res["kmer_counts"], {"file": J("k.npz"), "cache": "read", "named_by_manifest": True})
        # another valid cache (re-written, same counts and label) is not the file the manifest names
        RU.KmerCounts([self.A, self.B], 21).save(J("k2.npz"), PL.kmer_label([build(self.A, DNA).id,
                                                                            build(self.B, DNA).id]))
        with open(J("k2.npz"), "ab") as f:
            f.write(b"\x00")
        args[-1] = J("k2.npz")
        rc, res, err = self.gsq(*args, "--manifest", J("run.json"))
        self.assertNotEqual(rc, 0)


if __name__ == "__main__":
    unittest.main()
