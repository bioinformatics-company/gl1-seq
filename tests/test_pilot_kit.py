"""The pilot kit (pilot/): updates made from a BED, a TSV or a VCF and accepted by the engine's plan;
the pilot's stages with the tools replaced by stand-ins (the order, resumption, what is removed and
when, the records and their batch of salted commitments, the report)."""
import importlib.util
import json
import os
import random
import shutil
import sys
import tempfile
import unittest
from pathlib import Path

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
# bench/v4 ahead of bench/home, which has a campaign.py of its own (the 3.3 campaign)
sys.path[:0] = [ROOT, os.path.join(ROOT, "bench", "v4")]
sys.path.append(os.path.join(ROOT, "bench", "home"))

import arms as A  # noqa: E402
import campaign as CA  # noqa: E402
import evaluate as EV  # noqa: E402
import make_updates as MU  # noqa: E402
from gl1seq.engine import export_plan  # noqa: E402
from pilot import commitments as CM  # noqa: E402
from pilot import make_update as MK  # noqa: E402

# pilot/pilot.py is a script beside the package's modules: loaded by its path, under its own name
_spec = importlib.util.spec_from_file_location("gsq_pilot", os.path.join(ROOT, "pilot", "pilot.py"))
PI = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(PI)


def fasta(path, seqs):
    with open(path, "w") as f:
        for nm, s in seqs:
            f.write(">%s\n" % nm)
            for i in range(0, len(s), 70):
                f.write(s[i:i + 70] + "\n")


class TestMakeUpdate(unittest.TestCase):
    def setUp(self):
        self.d = tempfile.mkdtemp()
        rng = random.Random(7)
        self.seqs = [("chr1", "".join(rng.choice("ACGT") for _ in range(20000))),
                     ("chr2", "".join(rng.choice("acgt") for _ in range(9000))), ("chrM", "ACGT" * 100)]
        self.ref = os.path.join(self.d, "ref.fa")
        fasta(self.ref, self.seqs)
        self.out = os.path.join(self.d, "upd")

    def tearDown(self):
        shutil.rmtree(self.d)

    def make(self, name, **kw):
        a = ["--reference", self.ref, "--out", self.out, "--name", name]
        for k, v in kw.items():
            a += ["--" + k, v]
        self.assertEqual(MK.main(a), 0)
        with open(os.path.join(self.out, "updates.json")) as f:
            return json.load(f)

    def plan(self, u, name):
        e = u["updates"][name]
        return export_plan(e["certificates"], u["old_reference"], e["new_reference"])

    def test_masks_keep_coordinates_and_the_plan_accepts_them(self):
        bed = os.path.join(self.d, "m.bed")
        with open(bed, "w") as f:
            f.write("track name=x\nchr1\t100\t300\nchr1\t250\t400\nchr2\t10\t20\nchrUn\t1\t5\n")
        u = self.make("mask", mask=bed)
        e = u["updates"]["mask"]
        self.assertEqual(len(e["certificates"]), 2)
        self.assertTrue(e["stats"]["coordinates_kept"])
        self.assertEqual(e["stats"]["input"]["skipped_unknown_sequence"], 1)
        self.assertEqual(e["stats"]["input"]["masked_bases"], 310)
        new = dict(MU.load_reference(e["new_reference"])[1].items())
        self.assertEqual(bytes(new["chr1"][100:400]), bytes([15]) * 300)
        p = self.plan(u, "mask")
        self.assertTrue(p["coordinate_preserving"])
        self.assertEqual(p["summary"]["changed_sequences"], 2)
        # old.fa: upper case, every sequence in order
        names, old = MU.load_reference(u["old_reference"])
        self.assertEqual(names, ["chr1", "chr2", "chrM"])
        with open(u["old_reference"]) as f:
            self.assertNotIn("a", f.read().split("\n", 2)[1])

    def test_edits_and_a_vcf_move_coordinates(self):
        tsv = os.path.join(self.d, "e.tsv")
        with open(tsv, "w") as f:
            f.write("#s\tp\td\ti\nchr1\t50\t2\t.\nchr1\t900\t0\tACGTA\nchrM\t10\t1\tT\n")
        u = self.make("ed", edits=tsv)
        self.assertFalse(u["updates"]["ed"]["stats"]["coordinates_kept"])
        self.assertFalse(self.plan(u, "ed")["coordinate_preserving"])
        s1 = self.seqs[0][1]
        vcf = os.path.join(self.d, "v.vcf")
        with open(vcf, "w") as f:
            f.write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
            f.write("chr1\t2001\t.\t%s\t%s\t.\tPASS\t.\n" % (s1[2000:2003], s1[2000]))          # a deletion
            f.write("chr1\t1001\t.\t%s\t%s\t.\tPASS\t.\n" % (s1[1000], "A" if s1[1000] != "A" else "C"))  # out of order
            f.write("chr1\t2002\t.\t%s\tA\t.\tPASS\t.\n" % s1[2001])                          # overlaps the deletion
            f.write("chr1\t3001\t.\t%s\tG\t.\tq10\t.\n" % s1[3000])                           # filtered
            f.write("chr1\t4001\t.\t%s\tC\t.\tPASS\t.\n" % ("A" if s1[4000] != "A" else "C"))  # REF does not match
        u = self.make("v", vcf=vcf)
        st = u["updates"]["v"]["stats"]["input"]
        self.assertEqual((st["taken"], st["skipped_overlap"], st["skipped_filter"], st["skipped_ref_mismatch"]), (2, 1, 1, 1))
        new = MU.load_reference(u["updates"]["v"]["new_reference"])[1]
        self.assertEqual(len(new["chr1"]), len(s1) - 2)
        self.assertFalse(self.plan(u, "v")["coordinate_preserving"])

    def test_listed_updates_are_kept_and_another_reference_is_refused(self):
        tsv = os.path.join(self.d, "e.tsv")
        with open(tsv, "w") as f:
            f.write("chr1\t5\t1\tG\n")
        self.make("a", edits=tsv)
        mt = os.path.getmtime(os.path.join(self.out, "a", "new.fa"))
        self.make("a", edits=tsv)
        self.assertEqual(os.path.getmtime(os.path.join(self.out, "a", "new.fa")), mt)
        # the folder's own old.fa as the reference is the same reference
        self.assertEqual(MK.main(["--reference", os.path.join(self.out, "old.fa"), "--out", self.out, "--name", "b", "--edits", tsv]), 0)
        # a relative --out still lists absolute paths, which a pilot run from any folder finds
        cwd = os.getcwd()
        try:
            os.chdir(self.d)
            self.assertEqual(MK.main(["--reference", "ref.fa", "--out", "upd", "--name", "rel", "--edits", tsv]), 0)
        finally:
            os.chdir(cwd)
        with open(os.path.join(self.out, "updates.json")) as f:
            u = json.load(f)
        self.assertTrue(os.path.isabs(u["old_reference"]))
        self.assertTrue(all(os.path.isabs(x) for x in u["updates"]["rel"]["certificates"] + [u["updates"]["rel"]["new_reference"]]))
        other = os.path.join(self.d, "other.fa")
        fasta(other, [("chr1", "ACGT" * 50)])
        with self.assertRaises(SystemExit) as e:
            MK.main(["--reference", other, "--out", self.out, "--name", "c", "--edits", tsv])
        self.assertIn("another reference", str(e.exception))
        bad = os.path.join(self.d, "bad.tsv")
        with open(bad, "w") as f:
            f.write("chr1\t5\t3\t.\nchr1\t6\t1\tA\n")
        with self.assertRaises(SystemExit) as e:
            MK.main(["--reference", self.ref, "--out", self.out, "--name", "d", "--edits", bad])
        self.assertIn("overlap", str(e.exception))


# ------------------------------------------------------------------------------ the pilot with stand-ins
class FakeR:
    def __init__(self):
        self.markers, self.calls, self.consumed_paths = {}, [], []
        self.identical = True

    def _mark(self, step, outputs=()):
        self.markers[step] = {"wall_s": 10.0, "cpu_s": 100.0, "peak_tree_mb": 5}
        return self.markers[step]

    def run(self, step, argv, outputs=(), stdout=None, ok=(0,), meta=None, force=False):
        if step in self.markers and not force:
            return self.markers[step]
        argv = [str(x) for x in argv]
        self.calls.append(step)
        if "reads-digest" in argv and stdout:
            with open(stdout, "w") as f:
                json.dump({"format": "gl1seq-reads-digest/1", "digest": "ab" * 32, "pairs": 1000, "digest_method": "gl1seq-reads/1"}, f)
        if "compare-bam" in argv:
            with open(argv[argv.index("--report") + 1], "w") as f:
                json.dump({"identical_in_order": self.identical, "first_difference": None if self.identical else "record 3"}, f)
        return self._mark(step)

    def pipeline(self, step, procs, outputs=(), meta=None, force=False, side=None):
        if step in self.markers and not force:
            return self.markers[step]
        self.calls.append(step)
        return self._mark(step)

    def done(self, step, outputs=()):
        return self.markers.get(step)

    def consumed(self, step, path):
        self.consumed_paths.append(path)
        if os.path.exists(path):
            os.remove(path)

    def forget_prefix(self, p):
        return 0


class FakeX:
    def __init__(self, C):
        self.C, self.R = C, FakeR()
        self.engine_threads = self.threads = 4
        self.mm2_ht, self.bcftools, self.bcftools_gsq = "minimap2-ht5", "bcftools", "bcftools-gsq"

    def eng(self, *a):
        return ["gl1seq"] + [str(x) for x in a]

    def st(self, *a):
        return ["samtools"] + [str(x) for x in a]

    def tmp(self, label):
        return os.path.join(self.C["sort_tmp"], label)

    def settle(self, inputs):
        return {"waited_s": 0}

    def consume(self, step, path):
        self.R.consumed(step, path)

    def ht_version(self):
        return "2.28-r1209-gsq-ht5"


def touch(path, n=100):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "wb") as f:
        f.write(os.urandom(n))


class TestPilot(unittest.TestCase):
    def setUp(self):
        self.d = tempfile.mkdtemp()
        work = os.path.join(self.d, "work")
        self.uj = os.path.join(self.d, "updates.json")
        old_fa = os.path.join(self.d, "old.fa")
        fasta(old_fa, [("chr1", "ACGTTGCA" * 50), ("chr2", "GATTACA" * 40)])
        news = {}
        new_seqs = {"fix": [("chr1", "ACGTTGCA" * 20 + "N" * 80 + "ACGTTGCA" * 20), ("chr2", "GATTACA" * 40)],
                    "dense": [("chr1", "ACGTTGCA" * 50), ("chr2", "GATTGCA" * 40)],
                    "moved": [("chr1", "ACGTTGCA" * 50), ("chr2", "GATTACA" * 39)]}
        for nm, sq in new_seqs.items():
            news[nm] = os.path.join(self.d, nm + ".fa")
            fasta(news[nm], sq)
            touch(os.path.join(self.d, nm + ".gsq"))
        with open(self.uj, "w") as f:
            json.dump({"old_reference": old_fa, "updates": {nm: {"new_reference": news[nm], "certificates": [os.path.join(self.d, nm + ".gsq")]}
                                                            for nm in news}}, f)
        cram = os.path.join(self.d, "in", "P1.cram")
        touch(cram, 500)
        r1, r2 = os.path.join(self.d, "in", "P2_1.fq.gz"), os.path.join(self.d, "in", "P2_2.fq.gz")
        touch(r1)
        touch(r2)
        tj = os.path.join(self.d, "tools.json")
        with open(tj, "w") as f:
            json.dump({"programs": {"samtools": "samtools", "bcftools": "bcftools", "bcftools_gsq": "bcftools-gsq", "minimap2": "minimap2",
                                    "minimap2_ht5": "minimap2-ht5"}}, f)
        self.cfg = os.path.join(self.d, "pilot.json")
        PI.main(["init", "--config", self.cfg, "--work", work, "--tools", tj, "--updates", self.uj,
                 "--sample", "P1=" + cram, "--sample", "P2=%s,%s" % (r1, r2), "--institution", "Test Biobank"])
        self.C = PI.load(self.cfg)
        self.X = FakeX(self.C)
        self.ran = []
        self.patch = []

        def setp(mod, name, val):
            self.patch.append((mod, name, getattr(mod, name)))
            setattr(mod, name, val)

        def fastq_rebuild(X, step, cram, fa, r1, r2, tmp):
            if X.R.done(step) is None:             # as the runner does: a finished step is not run again
                touch(r1)
                touch(r2)
                self.ran.append(step)
            return X.R.pipeline(step, [], [r1, r2])

        def original(X, s, r1, r2, fa, W):
            P = os.path.join(W, s)
            if X.R.done("%s original map+sort" % s) is None:
                for x in (".old.bam", ".old.bam.bai", ".old.bam.gord", ".names", ".ties", ".foot", ".old.vcf"):
                    touch(P + x)
                self.ran.append("%s original" % s)
            return {"map": X.R.pipeline("%s original map+sort" % s, []), "sidecar": X.R.run("%s original sidecar" % s, []),
                    "calls": X.R.run("%s original calls" % s, []), "tile_control": {"tiles": 10, "differing_tiles": 0}}

        def original_control(X, s, r1, r2, fa, W):
            self.ran.append("%s control" % s)
            return {"map": {"wall_s": 9.0, "cpu_s": 97.0}, "compare": {"identical_in_order": True, "sq_equal": True, "rg_equal": True}}

        def cram_encode(X, step, bam, fa, out, version=None):
            touch(out, 300)
            return X.R.run(step, ["samtools", "view", "-o", out, bam])

        def cram_decode(X, step, cram, fa, out, header=None, expect=None):
            # the round trip's digest is compared by the stage (the BAM stays for the comparison)
            self.assertIsNone(expect)
            touch(out)
            with open(out + ".restore.json", "w") as f:
                json.dump({"records": 5, "rg_moved_first": 5, "ordered": "o" * 8, "digest_checked": False}, f)
            return X.R.run(step, ["samtools", "view", "-o", out, cram])

        def arm_gl1seq_cram(X, s, U, W, old, cram, digest, rule=None, label=".cram", record=None, expect=None):
            self.assertEqual(digest, "ab" * 32)
            # the reads record (reads digest, the names' endings) and the original BAM's digest,
            # which the arm's own decode is checked against (the BAM is gone by then)
            self.assertEqual(record, os.path.join(self.C["work"], "samples", s, "reads", s + ".reads.digest.json"))
            self.assertEqual(expect, "o" * 8)
            with open(os.path.join(W, "old.dec.bam.restore.json"), "w") as f:
                json.dump({"records": 5, "ordered": expect, "digest_checked": True}, f)
            self.assertTrue(os.path.exists(old["bam"] + ".gord"))
            tag = "gl1seq" + ("." + rule if rule else "")
            for x in (".bam", ".bam.bai", ".vcf", ".cram"):
                touch(os.path.join(W, tag + x))
            os.makedirs(os.path.join(W, tag + ".classify"), exist_ok=True)
            with open(os.path.join(W, tag + ".classify", "classify.json"), "w") as f:
                json.dump({"pairs": 1000, "to_remap": 40, "semantics": "align/minimap2-sr/7", "reads": {"digest_checked": True}}, f)
            self.ran.append("%s %s gl1seq%s" % (s, U["name"], "." + rule if rule else ""))
            X.R.markers["%s %s %s classify+map+merge+calls" % (s, U["name"], tag)] = {"wall_s": 1}
            return {"decode": {"wall_s": 5.0, "cpu_s": 20.0}, "remap": {"wall_s": 30.0, "cpu_s": 300.0}, "encode": {"wall_s": 5.0, "cpu_s": 30.0}}

        def arm_full(X, s, r1, r2, U, W, label=""):
            self.assertTrue(os.path.exists(r1), "the FASTQ is there while full recomputation runs")
            for x in ("full.bam", "full.bam.bai", "full.vcf"):
                touch(os.path.join(W, x))
            self.ran.append("%s %s full" % (s, U["name"]))
            X.R.markers["%s %s full map+sort" % (s, U["name"])] = {"wall_s": 1}
            return {"map": {"wall_s": 300.0, "cpu_s": 4000.0}, "calls": {"wall_s": 60.0, "cpu_s": 900.0}}

        def plan_info(X, U):
            return {"coordinate_preserving": U["name"] != "moved", "order_preserving": True,
                    "zones_fraction": 0.9 if U["name"] == "dense" else 0.02, "changed": ["chr2"]}

        self.exact = {"fix": True, "moved": True}

        def exactness(X, step, full_bam, bam, full_vcf, vcf, W, tag, full_digests=None):
            nm = step.split()[1]
            return {"exact": self.exact[nm], "by": "comparison", "alignments_identical_in_order": self.exact[nm], "calls_equal_every_field": True}

        def digests(X, step, bam, vcf, out_json):
            return {"bam": {"ordered": "o" * 8, "multiset": "m" * 8, "records": 5}, "vcf": {"header": "h", "body": "b", "records": 2}}

        setp(A, "fastq_rebuild", fastq_rebuild)
        setp(A, "original", original)
        setp(A, "original_control", original_control)
        setp(A, "cram_encode", cram_encode)
        setp(A, "cram_decode", cram_decode)
        setp(A, "arm_gl1seq_cram", arm_gl1seq_cram)
        setp(A, "arm_full", arm_full)
        setp(A, "plan_info", plan_info)
        setp(A, "engine_id", lambda X: {"version": "gl1seq 5.8.0", "sha256": "e" * 64})
        setp(EV, "exactness", exactness)
        setp(EV, "digests", digests)
        setp(CA, "tool_version", lambda exe, name: {"gl1seq": "gl1seq 5.8.0"}.get(name, name + " 1.21"))

    def tearDown(self):
        for mod, name, val in reversed(self.patch):
            setattr(mod, name, val)
        shutil.rmtree(self.d)

    def run_all(self):
        for s in self.C["samples"]:
            PI.run_sample(self.X, s, PI.SAMPLE_STAGES)

    def test_init_writes_a_configuration_with_the_campaigns_settings(self):
        self.assertEqual(self.C["format"], PI.FORMAT)
        self.assertEqual(sorted(self.C["samples"]), ["P1", "P2"])
        self.assertIn("cram", self.C["samples"]["P1"])
        self.assertEqual(self.C["samples"]["P2"]["r1"][-8:], "_1.fq.gz")
        self.assertEqual(self.C["updates"], ["dense", "fix", "moved"])
        for k, v in PI.ARM_SETTINGS.items():
            self.assertEqual(self.C[k], v)
        with self.assertRaises(SystemExit):
            PI.main(["init", "--config", self.cfg, "--work", "w", "--tools", "t", "--updates", self.uj, "--sample", "X=y"])

    def test_every_stage_of_every_sample_then_records_and_report(self):
        self.patch.append((A, "prepare_reference", A.prepare_reference))
        A.prepare_reference = lambda X, fa, label: {}
        refs = PI.st_references(self.X)
        self.assertEqual(sorted(refs), ["dense", "fix", "moved", "old"])
        self.assertTrue(all(v["identity"]["seqcol"] for v in refs.values()))
        self.run_all()
        r1 = PI.load_res(self.C, "sample_P1")
        # P1 came as CRAM: its FASTQ was rebuilt, timed, and removed once nothing needed it
        self.assertTrue(r1["reads"]["rebuilt"])
        self.assertTrue(r1["reads"]["fastq_removed"])
        self.assertFalse(os.path.exists(r1["reads"]["r1"]))
        self.assertEqual(r1["reads"]["digest"]["digest"], "ab" * 32)
        self.assertEqual(len(r1["reads"]["source"]["sha256"][0]), 64)
        # the control on the first sample only
        self.assertIn("P1 control", self.ran)
        self.assertNotIn("P2 control", self.ran)
        # the archive: round trip checked, BAM removed, sidecars and CRAM kept with their digests
        a = r1["archive"]
        self.assertTrue(a["done"] and a["roundtrip"]["identical_in_order"])
        old = PI.old_of(self.C, "P1", r1)
        self.assertFalse(os.path.exists(old["bam"]))
        self.assertTrue(os.path.exists(old["bam"] + ".gord"))
        self.assertEqual(set(a["sha256"]), {"cram", "vcf", "gord", "names", "ties", "foot"})
        # updates: the dense one is left to full recomputation, the moving one takes the stationary rule
        u = r1["updates"]
        self.assertTrue(u["dense"]["gl1seq"]["dense"])
        self.assertNotIn("full", u["dense"])
        self.assertEqual(u["moved"]["tag"], "gl1seq.stationary")
        self.assertIn("P1 moved gl1seq.stationary", self.ran)
        for nm in ("fix", "moved"):
            self.assertTrue(u[nm]["exactness"]["exact"])
            # full from the archive: the FASTQ rebuilt from the CRAM (10 s), map, sort and calls (360 s), CRAM (10 s)
            self.assertEqual(u[nm]["full_from_archive"]["wall_s"], 10.0 + 360.0 + 10.0)
            self.assertAlmostEqual(u[nm]["speedup"], 380.0 / 40.0)
            W = os.path.join(self.C["work"], "samples", "P1")
            self.assertFalse(os.path.exists(os.path.join(W, nm + ".full", "full.bam")))
            self.assertFalse(os.path.exists(os.path.join(W, nm, u[nm]["tag"] + ".bam")))
            self.assertTrue(os.path.exists(os.path.join(W, nm, u[nm]["tag"] + ".cram")))
        # P2 came as FASTQ: never removed, and full recomputation has no rebuild to add
        r2 = PI.load_res(self.C, "sample_P2")
        self.assertFalse(r2["reads"]["rebuilt"])
        self.assertTrue(os.path.exists(self.C["samples"]["P2"]["r1"]))
        self.assertEqual(r2["updates"]["fix"]["full_from_archive"]["wall_s"], 370.0)
        # status says what is done, per sample
        import contextlib
        import io
        buf = io.StringIO()
        with contextlib.redirect_stdout(buf):
            PI.status(self.C)
        self.assertIn("reads original archive update verify; dense full recomputation by plan, fix exact, moved exact", buf.getvalue())
        # resumed: nothing runs again
        n = len(self.ran)
        self.run_all()
        self.assertEqual(len(self.ran), n)
        # records and their batch
        rec = PI.st_records(self.X)
        self.assertEqual(rec["objects"], 2 * (1 + 1 + 2))   # reads, original, two updates per sample
        lines = [json.loads(x) for x in Path(rec["records"]).read_text(encoding="utf-8").splitlines()]
        kinds = sorted({x["record"]["kind"] for x in lines})
        self.assertEqual(kinds, ["original-analysis", "reads", "update-result"])
        up = [x for x in lines if x["object"] == "P1/fix"][0]["record"]
        self.assertTrue(up["verified"]["exact"])
        self.assertEqual(up["semantics"]["align"], "align/minimap2-sr/7")
        self.assertEqual(len(up["original"]), 64)
        self.assertEqual(oct(os.stat(rec["records"]).st_mode & 0o777), "0o600")
        b, book = CM.load_batch(rec["batch"])
        self.assertEqual(b["size"], rec["objects"])
        self.assertTrue(CM.check(CM.prove(b, book, "P2/moved"))["ok"])
        self.assertIn("gl1seq-engine:gl1seq 5.8.0", rec["refs"])
        self.assertEqual(sum(r.startswith("ga4gh-seqcol:") for r in rec["refs"]), 4)   # the old reference and three new ones
        self.assertEqual(up["update"]["new_reference"]["seqcol"], refs["fix"]["identity"]["seqcol"])
        # not committed yet: made again, with new salts
        again = PI.st_records(self.X)
        self.assertEqual(again["batch"], rec["batch"])
        self.assertNotEqual(again["root"], rec["root"])
        # committed (as `commitments.py commit` records it): kept for good; nothing new, nothing to commit
        bj = os.path.join(rec["batch"], "batch.json")
        with open(bj) as f:
            b = json.load(f)
        b.update({"batch_id": 7, "registry": "0x" + "ab" * 20})
        with open(bj, "w") as f:
            json.dump(b, f)
        third = PI.st_records(self.X)
        self.assertEqual((third["new"], third["batch"]), (0, None))
        self.assertEqual(third["committed"][0]["batch_id"], 7)
        # a changed record (P1/fix verified again, differently) goes into batch-2 with batch 7 as parent;
        # an object unlinked in the committed batch never comes back
        CM.unlink(rec["batch"], "P2/reads")
        r1 = PI.load_res(self.C, "sample_P1")
        r1["updates"]["fix"]["exactness"]["calls_equal_every_field"] = False
        PI.save_res(self.C, "sample_P1", r1)
        fourth = PI.st_records(self.X)
        self.assertEqual(fourth["new"], 1)
        self.assertEqual(os.path.basename(fourth["batch"]), "batch-2")
        self.assertEqual(fourth["parents"], [7])
        self.assertEqual(fourth["left_out_erased"], ["P2/reads"])
        b2, book2 = CM.load_batch(fourth["batch"])
        self.assertEqual([e["object"] for e in book2], ["P1/fix"])
        self.assertEqual(b2["parents"], [7])
        # back as committed: the stale batch-2 (never committed) goes
        r1["updates"]["fix"]["exactness"]["calls_equal_every_field"] = True
        PI.save_res(self.C, "sample_P1", r1)
        self.assertEqual(PI.st_records(self.X)["new"], 0)
        self.assertFalse(os.path.exists(fourth["batch"]))
        # the report
        rep = PI.st_report(self.X)
        self.assertEqual(len(rep["summary"]["updates"]), 6)
        with open(os.path.join(self.C["work"], "PILOT_REPORT.md")) as f:
            md = f.read()
        self.assertIn("**4 of 4 identical**", md)
        self.assertIn("Test Biobank", md)
        self.assertIn("dense update", md)
        self.assertIn("Committed: batch 7", md)
        self.assertGreater(rep["costs"]["saved_per_genome"][0], 0)

    def test_a_difference_is_a_result_and_its_files_stay(self):
        self.exact["moved"] = False
        PI.run_sample(self.X, "P1", PI.SAMPLE_STAGES)
        r1 = PI.load_res(self.C, "sample_P1")
        self.assertFalse(r1["updates"]["moved"]["exactness"]["exact"])
        W = os.path.join(self.C["work"], "samples", "P1")
        self.assertTrue(os.path.exists(os.path.join(W, "moved.full", "full.bam")))
        self.assertTrue(os.path.exists(os.path.join(W, "moved", "gl1seq.stationary.bam")))
        self.assertFalse(os.path.exists(os.path.join(W, "fix.full", "full.bam")))

    def test_a_cram_that_does_not_give_the_bam_back_stops_the_sample(self):
        self.X.R.identical = False
        with self.assertRaises(SystemExit) as e:
            PI.run_sample(self.X, "P1", PI.SAMPLE_STAGES)
        self.assertIn("record 3", str(e.exception))
        r1 = PI.load_res(self.C, "sample_P1")
        self.assertFalse(r1["archive"].get("done"))
        self.assertTrue(os.path.exists(PI.old_of(self.C, "P1", r1)["bam"]), "the BAM stays when the CRAM is not it")
        self.assertNotIn("P1 fix gl1seq", self.ran)

    def test_stages_in_order_and_verification_where_asked(self):
        with self.assertRaises(SystemExit) as e:
            PI.run_sample(self.X, "P1", ["update"])
        self.assertIn("needs stage archive", str(e.exception))
        self.C["verify"] = ["P2"]
        PI.run_sample(self.X, "P1", PI.SAMPLE_STAGES)
        r1 = PI.load_res(self.C, "sample_P1")
        self.assertNotIn("full", r1["updates"]["fix"])
        # not verified: the new BAM goes after the update, the CRAM stays
        W = os.path.join(self.C["work"], "samples", "P1", "fix")
        self.assertFalse(os.path.exists(os.path.join(W, "gl1seq.bam")))
        self.assertTrue(os.path.exists(os.path.join(W, "gl1seq.cram")))
        self.assertTrue(r1["reads"]["fastq_removed"])

    def test_reference_identity_is_the_ga4gh_digest_and_kept_beside_the_file(self):
        fa = os.path.join(self.d, "id.fa")
        fasta(fa, [("chr1", "acgtNNNNACGT"), ("chr2", "GGCC")])
        a = PI.ref_identity(fa)
        from gl1seq.interop import seqcol_digests, sha512t24u
        want = seqcol_digests(["chr1", "chr2"], [12, 4], ["SQ." + sha512t24u(b"ACGTNNNNACGT"), "SQ." + sha512t24u(b"GGCC")])["digest"]
        self.assertEqual(a["seqcol"], want)
        self.assertTrue(os.path.exists(fa + ".gsq-seqcol.json"))
        self.assertEqual(PI.ref_identity(fa), a)


if __name__ == "__main__":
    unittest.main()
