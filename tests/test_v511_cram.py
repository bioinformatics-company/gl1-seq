"""5.11: the CRAM-only archive (E10, bench/v4/campaign.py st_e10 and arms.py): the commands that write
and read CRAM, classify's two sources of pairs, the stage's control flow with the tools replaced by
stand-ins (samtools is not needed), and its report section."""
import json
import os
import shutil
import sys
import tempfile
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, os.path.join(ROOT, "bench", "v4"))

import arms as A  # noqa: E402
import campaign as CA  # noqa: E402
import evaluate as EV  # noqa: E402
import report as RP  # noqa: E402


class FakeR:
    def __init__(self, d):
        self.calls = []
        self.markers = {}
        self.d = d

    def run(self, step, argv, outputs=(), stdout=None, ok=(0,), meta=None, force=False):
        self.calls.append((step, [str(x) for x in argv], stdout))
        if "compare-bam" in step:
            rep = argv[argv.index("--report") + 1]
            with open(rep, "w") as f:
                json.dump({"identical_in_order": self.roundtrip_ok, "first_difference": None if self.roundtrip_ok else "record 7"}, f)
        if "reads digest" in step and stdout:
            with open(stdout, "w") as f:
                json.dump({"digest": "d" * 64, "pairs": 10}, f)
        self.markers[step] = {"wall_s": 1.0, "cpu_s": 2.0}
        return self.markers[step]

    def pipeline(self, step, procs, outputs=(), meta=None, force=False, side=None):
        self.calls.append((step, [p.argv for p in procs], None))
        self.markers[step] = {"wall_s": 1.0, "cpu_s": 2.0}
        return self.markers[step]

    def done(self, step, outputs=()):
        return self.markers.get(step)

    def forget_prefix(self, p):
        self.forgotten = getattr(self, "forgotten", []) + [p]
        for k in [k for k in self.markers if k.startswith(p)]:
            del self.markers[k]
        return 0

    def consumed(self, step, path):
        if os.path.exists(path):
            os.remove(path)

    roundtrip_ok = True


class FakeX:
    def __init__(self, C, d):
        self.C, self.R = C, FakeR(d)
        self.samtools, self.engine = "samtools", "gl1seq"
        self.threads = self.view_threads = self.engine_threads = self.merge_threads = 4

    def st(self, *a):
        return ["samtools"] + [str(x) for x in a]

    def eng(self, *a):
        return ["gl1seq"] + [str(x) for x in a]

    def tmp(self, label):
        return os.path.join(self.C["sort_tmp"], label)

    def settle(self, inputs):
        return {}

    def consume(self, step, path):
        self.R.consumed(step, path)


class TestCommands(unittest.TestCase):
    def setUp(self):
        self.d = tempfile.mkdtemp()
        self.X = FakeX({"sort_tmp": self.d}, self.d)

    def tearDown(self):
        shutil.rmtree(self.d)

    def test_cram_written_with_the_tags_kept_and_read_back_without_a_pg_line(self):
        A.cram_encode(self.X, "e", "in.bam", "ref.fa", "out.cram")
        A.cram_encode(self.X, "e31", "in.bam", "ref.fa", "out31.cram", version="3.1")
        A.cram_decode(self.X, "d", "out.cram", "ref.fa", "back.bam")
        A.cram_decode_time(self.X, "t", "out.cram", "ref.fa")
        (_, enc, _), (_, enc31, _), (_, dec, _), (_, tm, _) = self.X.R.calls
        self.assertEqual(enc[:2], ["samtools", "view"])
        for x in ("--no-PG", "store_nm=1", "store_md=1"):
            self.assertIn(x, enc)
        self.assertEqual(enc[enc.index("--output-fmt") + 1], "cram,version=3.0")   # named: samtools' default moved
        self.assertEqual(enc31[enc31.index("--output-fmt") + 1], "cram,version=3.1")
        self.assertEqual(enc[enc.index("-T") + 1], "ref.fa")
        self.assertEqual(enc[-3:], ["-o", "out.cram", "in.bam"])
        # decoding is samtools into the engine's restore step (the RG tag's place, the @SQ lines)
        view, restore = dec
        self.assertEqual(view[:2], ["samtools", "view"])
        self.assertIn("--no-PG", view)
        self.assertIn("-u", view)
        self.assertNotIn("-l", view)             # `samtools view -l` selects a library: it would write nothing
        self.assertEqual(view[view.index("--input-fmt-option") + 1], "decode_md=0")
        self.assertEqual(view[-1], "out.cram")
        self.assertEqual(restore[:2], ["gl1seq", "bam-restore"])
        self.assertEqual(restore[restore.index("--out") + 1], "back.bam")
        self.assertNotIn("--header", restore)    # no original header beside this BAM
        hdr = os.path.join(self.d, "o.header")
        open(hdr, "w").close()
        A.cram_decode(self.X, "d2", "out.cram", "ref.fa", "back2.bam", header=hdr)
        self.assertEqual(self.X.R.calls[-1][1][1][-2:], ["--header", hdr])
        self.assertNotIn("--expect-digest", self.X.R.calls[-1][1][1])
        # with the original BAM's ordered digest, the restore step checks what it writes
        A.cram_decode(self.X, "d3", "out.cram", "ref.fa", "back3.bam", header=hdr, expect="ab" * 32)
        self.assertEqual(self.X.R.calls[-1][1][1][-4:], ["--header", hdr, "--expect-digest", "ab" * 32])
        self.assertEqual(tm[-4:], ["-u", "-o", "/dev/null", "out.cram"])
        # a CRAM checked without a BAM made of it
        A.cram_check(self.X, "c", "out31.cram", "ref.fa", "r.json", header=hdr, expect="cd" * 32)
        view, restore = self.X.R.calls[-1][1]
        self.assertEqual(view[-1], "out31.cram")
        self.assertIn("--check-only", restore)
        self.assertNotIn("--out", restore)
        self.assertEqual(restore[restore.index("--report") + 1], "r.json")
        self.assertEqual(restore[-4:], ["--header", hdr, "--expect-digest", "cd" * 32])

    def test_the_fastq_rebuilt_as_archives_rebuild_it(self):
        A.fastq_rebuild(self.X, "r", "a.cram", "ref.fa", "r1.fq.gz", "r2.fq.gz", "/tmp/c")
        step, (collate, fastq), _ = self.X.R.calls[0]
        self.assertEqual(collate[:2], ["samtools", "collate"])
        self.assertIn("--reference", collate)
        self.assertEqual(collate[-2:], ["a.cram", "/tmp/c"])
        self.assertEqual(fastq[:2], ["samtools", "fastq"])
        self.assertEqual(fastq[fastq.index("-1") + 1], "r1.fq.gz")
        self.assertEqual(fastq[-1], "-")
        # the names as the alignment holds them, unless the reads record says the FASTQ files' names
        # ended in /1 and /2 (minimap2's choice among equal hits is drawn from the name as it stood)
        self.assertIn("-n", fastq)
        self.assertNotIn("-N", fastq)
        rec = os.path.join(self.d, "reads.json")
        for ns, want in (({"r1": "/1", "r2": "/2"}, "-N"), ({"r1": "", "r2": ""}, "-n"), ({"r1": "/1", "r2": None}, "-n"), (None, "-n")):
            with open(rec, "w") as f:
                json.dump({"name_suffix": ns} if ns is not None else {}, f)
            A.fastq_rebuild(self.X, "r", "a.cram", "ref.fa", "r1.fq.gz", "r2.fq.gz", "/tmp/c", record=rec)
            fq = self.X.R.calls[-1][1][1]
            self.assertIn(want, fq)
            self.assertNotIn("-n" if want == "-N" else "-N", fq)
        self.assertFalse(A.names_had_endings(os.path.join(self.d, "missing.json")))

    def test_classify_reads_the_fastq_or_the_alignment(self):
        old = {"r1": "a_1.fq.gz", "r2": "a_2.fq.gz"}
        self.assertEqual(A.reads_args(old, None), ["--r1", "a_1.fq.gz", "--r2", "a_2.fq.gz"])
        a = A.reads_args(old, {"bam": "o.bam", "ord": "o.bam.gord", "tmp": "/t", "digest": "ab"})
        self.assertEqual(a, ["--reads-bam", "o.bam", "--reads-ord", "o.bam.gord", "--reads-tmp", "/t", "--reads-digest", "ab"])
        self.assertNotIn("--reads-digest", A.reads_args(old, {"bam": "o.bam", "ord": "o.bam.gord", "tmp": "/t"}))
        # the digest alone, with the names' endings where they had them
        a = A.reads_args(old, {"bam": "o.bam", "ord": "o.bam.gord", "tmp": "/t", "digest": "ab", "suffix": "/1,/2"})
        self.assertEqual(a[-4:], ["--reads-digest", "ab", "--reads-suffix", "/1,/2"])
        # the reads record gives both (and goes before a digest given beside it)
        rec = os.path.join(self.d, "reads.json")
        open(rec, "w").close()
        a = A.reads_args(old, {"bam": "o.bam", "ord": "o.bam.gord", "tmp": "/t", "digest": "ab", "record": rec})
        self.assertEqual(a, ["--reads-bam", "o.bam", "--reads-ord", "o.bam.gord", "--reads-tmp", "/t", "--expect-reads", rec])
        a = A.reads_args(old, {"bam": "o.bam", "ord": "o.bam.gord", "tmp": "/t", "digest": "ab", "record": rec + ".missing"})
        self.assertEqual(a[-2:], ["--reads-digest", "ab"])
        # the original analysis' own record, where the arm gives none
        a = A.reads_args(dict(old, reads_json=rec), {"bam": "o.bam", "ord": "o.bam.gord", "tmp": "/t"})
        self.assertEqual(a[-2:], ["--expect-reads", rec])
        self.assertEqual(A.reads_args(dict(old, reads_json=rec), None)[-2:], ["--expect-reads", rec])


class TestStage(unittest.TestCase):
    def setUp(self):
        self.d = tempfile.mkdtemp()
        work = os.path.join(self.d, "work")
        os.makedirs(os.path.join(work, "S", "original"))
        self.uj = os.path.join(self.d, "updates.json")
        with open(self.uj, "w") as f:
            json.dump({"updates": {"fix": {"new_reference": "new.fa", "certificates": []}, "dense": {"new_reference": "d.fa", "certificates": []}}}, f)
        P = os.path.join(work, "S", "original", "S")
        self.old = {"bam": P + ".old.bam", "names": P + ".names", "ties": P + ".ties", "foot": P + ".foot", "r1": P + "_1.fq.gz",
                    "r2": P + "_2.fq.gz", "vcf": P + ".old.vcf", "tiles": "t", "fa": "old.fa"}
        for p in (self.old["bam"], self.old["bam"] + ".gord", self.old["names"], self.old["ties"], self.old["foot"], self.old["r1"], self.old["r2"]):
            with open(p, "wb") as f:
                f.write(b"x" * 100)
        self.C = {"work": work, "sort_tmp": os.path.join(self.d, "tmp"), "main_sample": "S", "old_reference": "old.fa",
                  "updates_json": self.uj, "e10_updates": ["fix", "dense", "missing"]}
        self.X = FakeX(self.C, self.d)
        self.saved = {}
        self.restored_digest = "0f" * 32
        self.kw = {}
        self.patch = []

        def setp(mod, name, val):
            self.patch.append((mod, name, getattr(mod, name)))
            setattr(mod, name, val)

        def enc(X, step, bam, fa, out, version=None):
            with open(out, "wb") as f:
                f.write(b"c" * (40 if version else 50))
            return X.R.run(step, ["samtools", "view", "-o", out, bam])

        def dec(X, step, cram, fa, out, header=None, expect=None):
            self.saved.setdefault("expect", []).append(expect)
            with open(out, "wb") as f:
                f.write(b"b")
            with open(out + ".restore.json", "w") as f:
                json.dump({"records": 7, "rg_moved_first": 7, "ordered": self.restored_digest}, f)
            return X.R.run(step, ["samtools", "view", "-o", out, cram])

        def arm(name):
            def f(X, s, U, W, *a, **k):
                self.saved.setdefault(name, []).append(U["name"])
                self.kw.setdefault(name, []).append(k)
                return {"x": {"wall_s": 100.0 if name == "g" else 1000.0, "cpu_s": 10.0 if name == "g" else 90.0}}
            return f

        setp(A, "cram_encode", enc)
        setp(A, "cram_decode", dec)
        setp(A, "cram_decode_time", lambda X, step, cram, fa: X.R.run(step, ["samtools", "view", cram]))
        setp(A, "arm_gl1seq_cram", arm("g"))
        setp(A, "arm_full_cram", arm("f"))
        setp(A, "engine_id", lambda X: {"version": "5.8.0"})
        setp(EV, "digests", lambda X, step, bam, vcf, out: {"bam": {"ordered": "0f" * 32, "records": 7}})
        setp(A, "plan_info", lambda X, U: {"coordinate_preserving": True, "zones_fraction": 0.9 if U["name"] == "dense" else 0.03})
        setp(EV, "exactness", lambda X, step, *a, **k: {"exact": "full" not in step.split()[-1], "alignment_multisets_equal": True})
        setp(CA, "tool_version", lambda exe, name: "samtools 1.21")

    def tearDown(self):
        for mod, name, val in reversed(self.patch):
            setattr(mod, name, val)
        shutil.rmtree(self.d)

    def test_both_arms_per_update_and_the_archive_once(self):
        res = CA.st_e10(self.X, self.old)
        a = res["archive"]
        self.assertTrue(a["done"])
        # the round trip's BAM is kept for the comparison (its digest is compared here, not enforced
        # by the restore step, so that a difference can be located)
        self.assertEqual(a["original_digest"]["ordered"], "0f" * 32)
        self.assertEqual(self.saved.pop("expect"), [None])
        self.assertTrue(a["roundtrip_digest_equal"])
        # CRAM 3.1 is checked by the digest too (bam-restore --check-only)
        chk = [c for c in self.X.R.calls if c[0] == "S e10 check cram 3.1"]
        self.assertEqual(len(chk), 1)
        self.assertEqual(chk[0][1][1][-2:], ["--expect-digest", "0f" * 32])
        # and so is the decode of the gl1-seq arm; both arms get the reads record (the reads digest,
        # the names' endings)
        dj = os.path.join(self.C["work"], "S", "e10", "S.reads.digest.json")
        self.assertEqual(self.kw["g"][0], {"record": dj, "expect": "0f" * 32})
        self.assertEqual(self.kw["f"][0], {"record": dj})
        self.assertEqual(a["bytes"]["cram_3.0"], 50)
        self.assertEqual(a["bytes"]["cram_3.1"], 40)
        self.assertEqual(a["bytes"]["sidecars_total"], 400)
        self.assertEqual(res["reads_digest"]["digest"], "d" * 64)
        # the 3.1 copy and the round trip's BAM are removed; the archive's CRAM stays
        W = os.path.join(self.C["work"], "S", "e10")
        self.assertFalse(os.path.exists(os.path.join(W, "S.old.v31.cram")))
        self.assertFalse(os.path.exists(os.path.join(W, "S.roundtrip.bam")))
        self.assertTrue(os.path.exists(os.path.join(W, "S.old.cram")))
        u = res["updates"]
        self.assertEqual(sorted(u), ["dense", "fix"])
        self.assertAlmostEqual(u["fix"]["speedup"], 10.0)
        self.assertAlmostEqual(u["fix"]["cpu_ratio"], 9.0)
        self.assertTrue(u["dense"]["gl1seq"]["dense"])
        self.assertEqual(self.saved["g"], ["fix"])
        self.assertEqual(self.saved["f"], ["fix", "dense"])
        with open(os.path.join(self.C["work"], "results", "e10_cram.json")) as f:
            self.assertEqual(json.load(f)["updates"]["fix"]["speedup"], 10.0)
        # resumed: finished arms are kept, nothing runs again
        self.saved.clear()
        CA.st_e10(self.X, self.old)
        self.assertEqual(self.saved, {})
        # the report's view of it
        cv = RP.cram_view(res)
        self.assertTrue(cv["roundtrip_identical"])
        row = [r for r in cv["updates"] if r["update"] == "fix"][0]
        self.assertTrue(row["gl1seq"]["exact"])
        self.assertFalse(row["full"]["exact"])
        self.assertTrue(row["full"]["multisets_equal"])

    def test_a_cram_that_does_not_give_the_records_back_stops_the_stage(self):
        # the arms are not run, the result says why, and the campaign goes on (its other stages do
        # not depend on this one); a later run tries the archive again
        self.X.R.roundtrip_ok = False
        res = CA.st_e10(self.X, self.old)
        self.assertIn("record 7", res["not_run"])
        self.assertFalse(res["archive"]["done"])
        self.assertNotIn("updates", res)
        self.assertNotIn("g", self.saved)
        self.assertEqual(self.X.R.forgotten, ["S e10 round trip"])
        with open(os.path.join(self.C["work"], "results", "e10_cram.json")) as f:
            self.assertIn("record 7", json.load(f)["not_run"])
        self.assertIn("not run", "\n".join(RP.cram_lines(RP.cram_view(res))).lower())
        # so does a restored BAM with another digest, even where the comparison found nothing
        self.X.R.roundtrip_ok = True
        self.restored_digest = "aa" * 32
        res = CA.st_e10(self.X, self.old)
        self.assertIn("digests equal: False", res["not_run"])
        self.assertFalse(res["archive"]["done"])
        self.restored_digest = "0f" * 32
        self.X.R.roundtrip_ok = False
        # with e10_required the campaign stops there
        self.C["e10_required"] = True
        with self.assertRaises(SystemExit) as e:
            CA.st_e10(self.X, self.old)
        self.assertIn("record 7", str(e.exception))
        # the archive read back equal on a later run: the stage runs, and the note is gone
        del self.C["e10_required"]
        self.X.R.roundtrip_ok = True
        res = CA.st_e10(self.X, self.old)
        self.assertNotIn("not_run", res)
        self.assertTrue(res["archive"]["done"])
        self.assertEqual(self.saved["g"], ["fix"])


if __name__ == "__main__":
    unittest.main()
