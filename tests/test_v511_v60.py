"""5.11, campaign v60: documented updates from published FASTA pairs (bench/home/make_updates.py), the
second rearrangement, the fetcher's sources, the disk probe, interval arithmetic for the accuracy
strata, lifted calls compared as variants, the stand-in for BCFtools/liftover, and the helpers the
campaign's new stages use. No external program is needed."""
import gzip
import json
import os
import random
import sys
import tempfile
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.join(ROOT, "bench", "home"))     # fetch, make_updates
sys.path.insert(0, os.path.join(ROOT, "bench", "v4"))       # first: its campaign.py, not bench/home's

import campaign as CA  # noqa: E402
import disk_probe as DISK  # noqa: E402
import evaluate as EV  # noqa: E402
import fetch as FE  # noqa: E402
import make_updates as MU  # noqa: E402
import report60 as R60  # noqa: E402
import standin_liftover as SL  # noqa: E402

LET = {1: "A", 2: "C", 4: "G", 8: "T", 15: "N"}


def text(codes):
    return "".join(LET[c] for c in codes)


def write_gz_fasta(path, records, width=60, lower=False):
    with gzip.open(path, "wt") as f:
        for name, codes in records:
            f.write(">%s  some description\n" % name)
            t = text(codes)
            if lower:
                t = t[:50] + t[50:120].lower() + t[120:]
            for i in range(0, len(t), width):
                f.write(t[i:i + width] + "\n")


class Data:
    """A downloads folder with a lock file, as fetch.py leaves it."""

    def __init__(self, d):
        self.d, self.lock = d, {}

    def add(self, source, name, write, sample=None):
        sub = os.path.join(self.d, "%s_%d" % (source, len(self.lock)))
        os.makedirs(sub)
        path = os.path.join(sub, name)
        write(path)
        self.lock["test://%s/%s" % (source, name)] = {"path": path, "sha256": "0" * 64, "bytes": os.path.getsize(path),
                                                       "source": source, "sample": sample}
        with open(os.path.join(self.d, "sources.lock.json"), "w") as f:
            json.dump(self.lock, f)
        return path


def bed(rows):
    def w(path):
        with open(path, "w") as f:
            f.write("".join("%s\t%d\t%d\n" % r for r in rows))
    return w


class DiffRuns(unittest.TestCase):
    def test_runs_are_maximal_and_cross_blocks(self):
        rng = random.Random(3)
        for _ in range(60):
            n = rng.randint(1, 400)
            a = bytes(rng.choice((1, 2, 4, 8)) for _ in range(n))
            b = bytearray(a)
            for _ in range(rng.randint(0, 6)):
                x = rng.randrange(n)
                y = min(n, x + rng.randint(1, 40))
                for i in range(x, y):
                    b[i] = 15 if a[i] != 15 else 1
            b = bytes(b)
            runs = MU.diff_runs(a, b, block=rng.choice((1, 7, 64, 1 << 16)))
            want, i = [], 0
            while i < n:
                if a[i] != b[i]:
                    j = i
                    while j < n and a[j] != b[j]:
                        j += 1
                    want.append([i, j])
                    i = j
                else:
                    i += 1
            self.assertEqual(runs, want)
        with self.assertRaises(ValueError):
            MU.diff_runs(b"\x01", b"\x01\x02")

    def test_outside(self):
        self.assertEqual(MU.outside([[5, 10], [20, 30]], [[0, 7], [8, 9], [25, 100]]), 1 + 1 + 5)
        self.assertEqual(MU.outside([[5, 10]], []), 5)
        self.assertEqual(MU.outside([[5, 10]], [[0, 100]]), 0)


class Documented(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.d = os.path.join(self.tmp.name, "data")
        self.w = os.path.join(self.tmp.name, "ref")
        os.makedirs(self.d)
        rng = random.Random(11)
        self.chr1 = bytes(rng.choice((1, 2, 4, 8)) for _ in range(30000))
        self.chr1 = self.chr1[:1000] + bytes([15]) * 50 + self.chr1[1050:]          # a run of N in the old reference
        self.ctg = bytes(rng.choice((1, 2, 4, 8)) for _ in range(4000))
        self.D = Data(self.d)
        self.D.add("reference", "old.fna.gz", lambda p: write_gz_fasta(p, [("chr1", self.chr1), ("ctg", self.ctg)], lower=True))
        self.v2 = [("chr1", 900, 1200), ("chr1", 20000, 21000), ("ctg", 1, 4000)]
        self.v1 = [("chr1", 900, 1200), ("chr1", 5000, 5100)]

    def tearDown(self):
        self.tmp.cleanup()

    def masked(self, codes, rows, name):
        b = bytearray(codes)
        for nm, x, y in rows:
            if nm == name:
                b[x:y] = bytes([15]) * (y - x)
        return bytes(b)

    def publish(self, source, rows, name="new.fasta.gz", **kw):
        return self.D.add(source, name, lambda p: write_gz_fasta(p, [("chr1", self.masked(self.chr1, rows, "chr1")),
                                                                   ("ctg", self.masked(self.ctg, rows, "ctg"))], width=70, **kw))

    def run_maker(self, *updates):
        argv = sys.argv
        sys.argv = ["make_updates.py", self.d, self.w] + list(updates)
        try:
            MU.main()
        finally:
            sys.argv = argv
        with open(os.path.join(self.w, "updates.json")) as f:
            return json.load(f)

    def test_documented_update_and_chain(self):
        self.publish("reference_grc_v2", self.v2)
        self.publish("reference_grc_v1", self.v1)
        self.D.add("grc_exclusions", "x_GRC_exclusions_T2Tv2.bed", bed(self.v2))
        self.D.add("grc_exclusions_v1", "x_GRC_exclusions.bed", bed(self.v1))
        U = self.run_maker("grc-v2", "grc-v1", "grc-v1+grc-v2")
        e = U["updates"]["grc-v2"]
        d = e["documented"]
        self.assertTrue(d["strict"] and d["checked_against_list"])
        # 300 listed bases on chr1 of which 50 were N already; 1,000; the contig from its second base
        self.assertEqual(d["difference"]["bases_changed"], 250 + 1000 + 3999)
        self.assertEqual(d["difference"]["to_N"], 250 + 1000 + 3999)
        self.assertEqual((d["difference"]["from_N"], d["difference"]["other"], d["difference"]["outside_list"],
                          d["difference"]["listed_not_N"]), (0, 0, 0, 0))
        self.assertEqual(d["sequences"]["chr1"]["runs"], 3)          # the old run of N splits the first interval
        self.assertEqual(d["list"]["intervals_applied"], 3)
        self.assertTrue(e["stats"]["coordinates_kept"])
        self.assertEqual(e["kind"], "grc-v2")
        # the new reference written equals the published file
        _, new = MU.load_reference(e["new_reference"])
        self.assertEqual(new["chr1"], self.masked(self.chr1, self.v2, "chr1"))
        self.assertEqual(new["ctg"], self.masked(self.ctg, self.v2, "ctg"))
        # the chain: the second release reached from the first restores what only the first masked
        c = U["updates"]["grc-v1+grc-v2"]
        self.assertEqual(c["after"], "grc-v1")
        self.assertEqual(c["old_reference"], U["updates"]["grc-v1"]["new_reference"])
        self.assertFalse(c["documented"]["strict"])
        self.assertEqual(c["documented"]["difference"]["from_N"], 100)
        self.assertEqual(c["documented"]["difference"]["to_N"], 1000 + 3999)
        _, end = MU.load_reference(c["new_reference"])
        self.assertEqual(end, new)
        # a second run keeps what is there
        U2 = self.run_maker("grc-v2")
        self.assertEqual(U2["updates"]["grc-v2"]["made"], e["made"])

    def test_a_change_outside_the_list_stops_the_build(self):
        self.publish("reference_grc_v2", self.v2 + [("chr1", 15000, 15001)])
        self.D.add("grc_exclusions", "x_GRC_exclusions_T2Tv2.bed", bed(self.v2))
        with self.assertRaises(SystemExit) as cm:
            self.run_maker("grc-v2")
        self.assertIn("outside", str(cm.exception))

    def test_a_listed_base_that_is_not_masked_stops_the_build(self):
        self.publish("reference_grc_v2", self.v2[:2])
        self.D.add("grc_exclusions", "x_GRC_exclusions_T2Tv2.bed", bed(self.v2))
        with self.assertRaises(SystemExit) as cm:
            self.run_maker("grc-v2")
        self.assertIn("listed bases not N", str(cm.exception))

    def test_names_order_and_lengths_must_be_the_old_reference_s(self):
        self.D.add("grc_exclusions", "x_GRC_exclusions_T2Tv2.bed", bed(self.v2))
        self.D.add("reference_grc_v2", "new.fasta.gz", lambda p: write_gz_fasta(p, [("ctg", self.ctg), ("chr1", self.chr1)]))
        with self.assertRaises(SystemExit) as cm:
            self.run_maker("grc-v2")
        self.assertIn("names and order", str(cm.exception))

    def test_a_longer_sequence_is_refused(self):
        self.D.add("grc_exclusions", "x_GRC_exclusions_T2Tv2.bed", bed(self.v2))
        self.D.add("reference_grc_v2", "new.fasta.gz", lambda p: write_gz_fasta(p, [("chr1", self.chr1 + b"\x01"), ("ctg", self.ctg)]))
        with self.assertRaises(SystemExit) as cm:
            self.run_maker("grc-v2")
        self.assertIn("keeps lengths", str(cm.exception))

    def test_an_optional_list_may_be_missing_and_a_required_one_may_not(self):
        self.publish("reference_grc_v1", self.v1)
        U = self.run_maker("grc-v1")
        d = U["updates"]["grc-v1"]["documented"]
        self.assertIsNone(d["list"])
        self.assertFalse(d["checked_against_list"])
        self.assertEqual(d["difference"]["bases_changed"], 250 + 100)
        self.publish("reference_grc_v2", self.v2)
        with self.assertRaises(SystemExit) as cm:
            self.run_maker("grc-v2")
        self.assertIn("grc_exclusions", str(cm.exception))

    def test_another_old_reference(self):
        rng = random.Random(5)
        a = bytes(rng.choice((1, 2, 4, 8)) for _ in range(9000))
        y = bytes(rng.choice((1, 2, 4, 8)) for _ in range(6000))
        self.D.add("chm13", "c.fa.gz", lambda p: write_gz_fasta(p, [("chr21", a), ("chrY", y)]))
        self.D.add("chm13_maskedY", "cm.fa.gz", lambda p: write_gz_fasta(p, [("chr21", a), ("chrY", y[:1000] + bytes([15]) * 2000 + y[3000:])]))
        self.D.add("chm13_notes", "c_PAR.bed", bed([("chrX", 0, 500), ("chrY", 1000, 3000)]))
        U = self.run_maker("chm13-maskedY")
        e = U["updates"]["chm13-maskedY"]
        self.assertEqual(os.path.basename(e["old_reference"]), "chm13.fa")
        self.assertEqual(e["documented"]["list"]["intervals_applied"], 1)       # the chrX row is not this file's
        self.assertEqual(e["documented"]["difference"]["bases_changed"], 2000)
        self.assertTrue(e["documented"]["strict"])
        self.assertEqual(U["old_reference"], os.path.join(self.w, "old.fa"))
        self.assertTrue(os.path.exists(U["old_reference"]))                     # the campaign's old reference is written too


class Rearrange2(unittest.TestCase):
    def test_layout_follows_the_first_rearrangement(self):
        rng = random.Random(9)
        for n in (600_000, 1_500_000):
            base = {"s": bytes(rng.choice((1, 2, 4, 8)) for _ in range(n))}
            _, mid = MU.certify_pieces(base["s"], MU.edits_rearrange(base)["s"])
            a, L, off, cut, gap = MU.rearrange_layout(n)
            self.assertEqual(len(mid), n - gap + 5000)
            self.assertEqual(mid[a + off - L:a + off], base["s"][a:a + L])       # where the first update put its block
            _, end = MU.certify_pieces(mid, MU.edits_rearrange2({"s": mid})["s"])
            b = a + off
            dlen = max(100, L // 20)
            self.assertEqual(len(end), len(mid) + 3000 - dlen)
            # the deletion lies inside the block the first update moved
            self.assertTrue(b - L <= b - L // 2 and b - L // 2 + dlen <= b)
            # the second update's own block now sits upstream of where it was
            a2, t, L2 = a + off // 3, a + off // 3 - off // 6, 3 * L // 4
            self.assertEqual(end[t + 3000:t + 3000 + L2], mid[a2:a2 + L2])


class Fetch(unittest.TestCase):
    def test_giab_files_have_two_addresses(self):
        s3 = "https://giab.s3.amazonaws.com/release/references/GRCh38/x.bed"
        nc = "https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/references/GRCh38/x.bed"
        self.assertEqual(FE.candidates(s3), [s3, nc])
        self.assertEqual(FE.candidates(nc), [nc, s3])

    def test_sources(self):
        with open(os.path.join(ROOT, "bench", "home", "sources.json")) as f:
            S = json.load(f)
        self.assertEqual(len(FE.resolve(S["reads"], "HG002")), 2)
        with self.assertRaises(SystemExit):
            FE.resolve(S["reads"], "nobody")
        for key in ("reference_grc_v1", "reference_grc_v2", "grc_exclusions", "chm13", "chm13_maskedY", "chm13_notes",
                    "truth_HG002", "truth_HG002_CMRG", "truth_HG005"):
            for u in FE.resolve(S[key]):
                self.assertTrue(u.startswith("https://"), u)
        # every documented update's sources are sources
        for k, d in MU.DOCUMENTED.items():
            for src in (d["new"], d["manifest"][0], d.get("base", "reference")):
                self.assertIn(src, S, k)


class Disk(unittest.TestCase):
    def test_probe_and_settle(self):
        with tempfile.TemporaryDirectory() as d:
            r = DISK.write_probe(d, 32, 16)
            self.assertGreaterEqual(r["mb"], 32)
            self.assertEqual(len(r["steps"]), 2)
            self.assertGreater(r["mb_s"], 0)
            self.assertEqual(os.listdir(d), [])                                 # the test file is gone
            s = DISK.settle_disk({"fstrim": False, "disk_probe_mb": 16, "disk_min_write_mb_s": 0.001, "disk_wait_max_s": 1}, [d])
            self.assertFalse(s["trim"]["allowed"])
            self.assertEqual(len(s["probes_mb_s"]), 1)
            self.assertFalse(s["below_floor"])
            s = DISK.settle_disk({"fstrim": False, "disk_probe_mb": 16, "disk_min_write_mb_s": 1e12, "disk_wait_max_s": 0}, [d])
            self.assertTrue(s["below_floor"])                                   # recorded, and the arm goes on
            s = DISK.settle_disk({"fstrim": False, "disk_probe_mb": 0}, [d])
            self.assertNotIn("write_mb_s", s)
            # a configuration that does not say never trims: sudo only where it was asked for
            called = []
            orig = DISK.trim
            DISK.trim = lambda folders: called.append(folders) or {"allowed": True}
            try:
                s = DISK.settle_disk({"disk_probe_mb": 0}, [d])
                self.assertEqual(called, [])
                self.assertFalse(s["trim"]["allowed"])
                DISK.settle_disk({"fstrim": "auto", "disk_probe_mb": 0}, [d])
                self.assertEqual(called, [[d]])
            finally:
                DISK.trim = orig
            m = DISK.mount_of(d)
            self.assertTrue(m.get("mount", "/").startswith("/"))
            info = DISK.device_info(d)
            self.assertIn("mounted_with_discard", info)
            self.assertIsInstance(DISK.nvme_temps(), dict)


class Intervals(unittest.TestCase):
    def test_and_minus(self):
        rng = random.Random(2)
        for _ in range(200):
            def rnd():
                return {"s": EV.bed_merge([(a, a + rng.randint(1, 9)) for a in rng.sample(range(120), rng.randint(0, 14))])}
            p, q = rnd(), rnd()
            sp = {i for a, b in p["s"] for i in range(a, b)}
            sq = {i for a, b in q["s"] for i in range(a, b)}
            self.assertEqual({i for a, b in EV.bed_and(p, q).get("s", []) for i in range(a, b)}, sp & sq)
            self.assertEqual({i for a, b in EV.bed_minus(p, q).get("s", []) for i in range(a, b)}, sp - sq)
            self.assertEqual(EV.bed_bases(p), len(sp))
        with tempfile.TemporaryDirectory() as d:
            path = os.path.join(d, "x.bed")
            self.assertEqual(EV.bed_write(path, {"b": [[1, 5]], "a": [[0, 2], [7, 9]]}), 8)
            self.assertEqual(EV.bed_read(path), {"a": [[0, 2], [7, 9]], "b": [[1, 5]]})


class PartnerList(unittest.TestCase):
    """5.11.1: a published list of intervals in the form the engine reads (the wide region
    re-mapping arm hands it FixItFelix's duplicated.bed, whose columns are separated by spaces)."""

    def setUp(self):
        import arms as A
        self.A = A
        self.t = tempfile.TemporaryDirectory()
        self.d = self.t.name
        self.lens = {"chr11": 5000, "chr21": 3000, "chrUn": 100}

    def tearDown(self):
        self.t.cleanup()

    def put(self, text):
        p = os.path.join(self.d, "duplicated.bed")
        with open(p, "w", newline="") as f:
            f.write(text)
        return p

    def test_spaces_tabs_headers_and_order(self):
        src = self.put("track name=x\n# a comment\n\nchr21 100 200\nchr11 1944 2040 dup 0 +\nchr21\t150\t260\r\nchr11   10\t 20\n"
                       "chr21 260 300\nchrOther 5 9\nchr21 2990 4000\nchrUn 7 7\n")
        out = os.path.join(self.d, "w.partners.bed")
        rec = self.A.bed_for_engine(src, out, self.lens)
        with open(out) as f:
            text = f.read()
        # tabs only, three columns, the reference's order, overlapping and touching intervals as
        # one, an interval clipped to its sequence, an empty one and another reference's left out
        self.assertEqual(text, "chr11\t10\t20\nchr11\t1944\t2040\nchr21\t100\t300\nchr21\t2990\t3000\n")
        self.assertEqual(rec["intervals"], 4)
        self.assertEqual(rec["bases"], 10 + 96 + 200 + 10)
        self.assertEqual(rec["lines"], 8)
        self.assertEqual(rec["on_other_sequences"], 1)
        with open(out + ".json") as f:
            self.assertEqual(json.load(f), rec)
        # what the engine's reader asks of every line (callplan.rs read_bed)
        for line in text.splitlines():
            f3 = line.split("\t")
            self.assertEqual(len(f3), 3)
            int(f3[1]), int(f3[2])
        self.assertFalse(os.path.exists(out + ".tmp"))

    def test_a_line_that_is_not_an_interval_is_refused(self):
        from runner import StepError
        for bad in ("chr21 100\n", "chr21 a b\n", "chr21,100,200\n"):
            with self.assertRaises(StepError) as e:
                self.A.bed_for_engine(self.put("chr11 1 2\n" + bad), os.path.join(self.d, "o.bed"), self.lens)
            self.assertIn("not a line of a BED file", str(e.exception))

    def test_the_wide_arm_hands_the_engine_the_list_in_its_form(self):
        # the arm's first step gets the normalized list, and its call regions are the partners widened
        A = self.A
        W = os.path.join(self.d, "w")
        upd = os.path.join(self.d, "work", "updates", "u")
        os.makedirs(W)
        os.makedirs(upd)
        with open(os.path.join(upd, "plan.json"), "w") as f:
            json.dump({"sequences": [{"name": "chr11", "new_len": 5000, "changed_output": [[3000, 3100]]},
                                     {"name": "chr21", "new_len": 3000, "changed_output": []}]}, f)
        src = self.put("chr11 1944 2040\nchr21 100 200\n")
        calls = []

        class Stop(Exception):
            pass

        class R:
            def run(self_, step, cmd, outs, **k):
                calls.append((step, cmd))
                return {"wall_s": 0.0}

        class X:
            C = {"work": os.path.join(self.d, "work"), "region_remap_wide_pad": 50, "stream_calls": False}
            R_ = None
            engine_threads = 2
            call_batch = False

            def eng(self_, *a):
                return ["gl1seq"] + [str(x) for x in a]

        x = X()
        x.R = R()
        orig = A._remap_pipeline
        A._remap_pipeline = lambda *a, **k: (_ for _ in ()).throw(Stop())
        try:
            with self.assertRaises(Stop):
                A.arm_region_remap(x, "S", {"name": "u", "partner_bed": src, "new_reference": "new.fa"}, W, {"bam": "o.bam"}, wide=True)
        finally:
            A._remap_pipeline = orig
        step, cmd = calls[0]
        self.assertEqual(step, "S u region_remap_wide select")
        norm = os.path.join(W, "region_remap_wide.partners.bed")
        self.assertEqual(cmd[cmd.index("--extra-bed") + 1], norm)
        with open(norm) as f:
            self.assertEqual(f.read(), "chr11\t1944\t2040\nchr21\t100\t200\n")
        with open(os.path.join(W, "region_remap_wide.calls.bed")) as f:
            self.assertEqual(f.read(), "chr11\t2950\t3150\nchr11\t1894\t2090\nchr21\t50\t250\n")
        # without a list the arm says so
        from runner import StepError
        with self.assertRaises(StepError):
            A.arm_region_remap(x, "S", {"name": "u", "new_reference": "new.fa"}, W, {"bam": "o.bam"}, wide=True)

    def test_the_stand_in_list_is_written_as_the_real_one(self):
        # spaces between the columns, as FixItFelix's own duplicated.bed has them: with tabs the
        # stand-in passed where the real file failed
        with open(os.path.join(ROOT, "bench", "v4", "standin.py")) as f:
            src = f.read()
        i = src.index('D.add("fixitfelix", "duplicated.bed"')
        self.assertIn('.replace("\\t", " ")', src[i:i + 400])


class BedWrite(unittest.TestCase):
    def test_an_unchanged_list_keeps_its_file_and_time(self):
        # vcfeval runs an evaluation again when an input is a newer file; a stratum list written
        # again with the same intervals must not look new (5.11.1)
        with tempfile.TemporaryDirectory() as d:
            p = os.path.join(d, "s.bed")
            by = {"chr2": [[5, 9]], "chr1": [[1, 4], [10, 12]]}
            self.assertEqual(EV.bed_write(p, by), 9)
            with open(p) as f:
                self.assertEqual(f.read(), "chr1\t1\t4\nchr1\t10\t12\nchr2\t5\t9\n")
            os.utime(p, (1_000_000, 1_000_000))
            sig = EV._sig(p)
            self.assertEqual(EV.bed_write(p, by), 9)
            self.assertEqual(os.path.getmtime(p), 1_000_000)
            self.assertEqual(EV._sig(p), sig)
            # other intervals, or another order of the sequences: written, and new
            self.assertEqual(EV.bed_write(p, {"chr1": [[1, 4]]}), 3)
            self.assertNotEqual(EV._sig(p), sig)
            os.utime(p, (1_000_000, 1_000_000))
            EV.bed_write(p, by, order=["chr2", "chr1"])
            with open(p) as f:
                self.assertEqual(f.read(), "chr2\t5\t9\nchr1\t1\t4\nchr1\t10\t12\n")
            self.assertNotEqual(os.path.getmtime(p), 1_000_000)
            self.assertFalse(os.path.exists(p + ".tmp"))


class Lifted(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        d = self.tmp.name
        self.fa = os.path.join(d, "new.fa")
        seq = "ACGTACGTAC" * 30
        with open(self.fa, "w") as f:
            f.write(">s\n" + "\n".join(seq[i:i + 50] for i in range(0, len(seq), 50)) + "\n>t\n" + "N" * 40 + "\n")
        with open(self.fa + ".fai", "w") as f:
            f.write("s\t300\t3\t50\t51\nt\t40\t312\t40\t41\n")
        self.seq = seq

    def tearDown(self):
        self.tmp.cleanup()

    def vcf(self, name, rows):
        p = os.path.join(self.tmp.name, name)
        with open(p, "w") as f:
            f.write("##fileformat=VCFv4.2\n##contig=<ID=s,length=300>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tX\n")
            for r in rows:
                f.write("\t".join(str(x) for x in r) + "\n")
        return p

    def test_ref_mismatches_reads_across_lines(self):
        v = self.vcf("a.vcf", [("s", 1, ".", "A", "C", 50, ".", ".", "GT", "0/1"),
                               ("s", 48, ".", self.seq[47:55], "A", 50, ".", ".", "GT", "1/1"),      # spans a line end
                               ("s", 10, ".", "A", "C", 50, ".", ".", "GT", "0/1"),                 # the reference has C here
                               ("t", 5, ".", "A", "C", 50, ".", ".", "GT", "0/1"),                  # masked
                               ("u", 5, ".", "A", "C", 50, ".", ".", "GT", "0/1")])                 # no such sequence
        r = CA.ref_mismatches(v, self.fa)
        self.assertEqual((r["records"], r["ref_not_reference"]), (5, 3))

    def test_norm_records_and_counts(self):
        v = self.vcf("b.vcf", [("s", 1, ".", "A", "C", 50, ".", ".", "GT", "1/0"), ("s", 2, ".", "C", "<*>", 0, ".", ".", "GT", "0/0"),
                               ("s", 5, ".", "a", "g", 50, ".", ".", "GT:AD", "1|1:0,9")])
        self.assertEqual(EV._norm_records(v), {("s", "1", "A", "C"): "0/1", ("s", "5", "A", "G"): "1/1"})
        self.assertEqual(EV.count_records(v), 3)
        self.assertIsNone(EV.count_records(os.path.join(self.tmp.name, "none")))

    def test_the_liftover_stand_in(self):
        d = self.tmp.name
        chain = os.path.join(d, "c.chain")
        with open(chain, "w") as f:     # s: bases 0-100 stay, 100-110 are deleted, the rest moves by -10; t is not in the chain
            f.write("chain 290 s 300 + 0 300 s 290 + 0 290 1\n100\t10\t0\n190\n\n")
        new = os.path.join(d, "lift.fa")
        seq2 = self.seq[:100] + self.seq[110:]
        with open(new, "w") as f:
            f.write(">s\n" + seq2 + "\n")
        with open(new + ".fai", "w") as f:
            f.write("s\t290\t3\t290\t291\n")
        v = self.vcf("in.vcf", [("s", 5, ".", self.seq[4], "T", 50, ".", ".", "GT", "0/1"),
                                ("s", 105, ".", self.seq[104], "T", 50, ".", ".", "GT", "0/1"),     # in the deleted stretch
                                ("s", 151, ".", self.seq[150:153], "A", 50, ".", ".", "GT", "1/1"),
                                ("s", 99, ".", self.seq[98:104], "A", 50, ".", ".", "GT", "1/1")])  # crosses the block's end
        out, rej = os.path.join(d, "out.vcf"), os.path.join(d, "rej.vcf")
        argv = sys.argv
        sys.argv = ["x", "+liftover", "--no-version", "-Ov", "-o", out, v, "--", "-s", self.fa, "-f", new, "-c", chain, "--reject", rej]
        try:
            SL.main()
        finally:
            sys.argv = argv
        with open(out) as f:
            got = [l.split("\t")[:2] for l in f if not l.startswith("#")]
        self.assertEqual(got, [["s", "5"], ["s", "141"]])
        self.assertEqual(EV.count_records(rej), 2)
        with open(out) as f:
            self.assertIn("##contig=<ID=s,length=290>", f.read())


class Campaign(unittest.TestCase):
    def test_a_stage_error_is_recorded_listed_and_cleared(self):
        # a stage nothing else builds on may stop on an error and the campaign goes on: the error
        # is kept for the report, and goes when the stage has run through
        with tempfile.TemporaryDirectory() as d:
            C = {"work": d}
            try:
                {}["missing"]
            except KeyError as e:
                errs = CA.stage_error(C, "e11", e)
            self.assertIn("KeyError", errs["e11"]["error"])
            self.assertTrue(errs["e11"]["where"][-1].startswith("test_v511_v60.py:"))
            self.assertIn("e11", CA.load_result(C, "stage_errors"))
            CA.stage_error(C, "e12", None)                      # a stage with no error: nothing changes
            self.assertEqual(list(CA.load_result(C, "stage_errors")), ["e11"])
            CA.stage_error(C, "e11", None)
            self.assertEqual(CA.load_result(C, "stage_errors"), {})
        # the stages that may: none that another builds on; a failed check is never among the passed-over
        self.assertNotIn("e1", CA.MAY_FAIL)
        self.assertNotIn("original", CA.MAY_FAIL)
        self.assertTrue(set(CA.MAY_FAIL) <= set(CA.STAGES))
        import inspect
        src = inspect.getsource(CA.main)
        self.assertLess(src.index("except CheckFailed"), src.index("except Exception"))

    def test_wanted_updates_and_sources(self):
        C = {"e1_updates": ["grc-v2", "rearrange"], "e6_chain": ["grc-v1", "grc-v1+grc-v2"], "cohort_updates": ["grc-v2"],
             "e10_updates": ["grc-v2"], "moves_chain": ["rearrange", "rearrange+rearrange2"], "e11": {"update": "chm13-maskedY"},
             "scaling_update": "grc-v2", "headline_update": "grc-v2"}
        self.assertEqual(CA.wanted_updates(C), ["grc-v2", "rearrange", "grc-v1", "grc-v1+grc-v2", "rearrange+rearrange2", "chm13-maskedY"])
        self.assertEqual(CA.headline_variants(dict(C, zone_variants=["block", "local8"], reach_ablation=True), "grc-v2"),
                         ["block", "local8", "noreach"])
        self.assertEqual(CA.headline_variants(dict(C, zone_variants=["block"]), "rearrange"), [])
        with tempfile.TemporaryDirectory() as d:
            os.makedirs(os.path.join(d, "data", "x"))
            b = os.path.join(d, "data", "x", "duplicated.bed")
            v, tb = os.path.join(d, "data", "x", "t.vcf.gz"), os.path.join(d, "data", "x", "t.bed")
            for p in (b, v, tb):
                open(p, "w").close()
            lock = {"u1": {"path": b, "source": "fixitfelix"}, "u2": {"path": v, "source": "truth_X"}, "u3": {"path": tb, "source": "truth_X"}}
            with open(os.path.join(d, "data", "sources.lock.json"), "w") as f:
                json.dump(lock, f)
            C2 = {"data": d, "truth": {"S": "truth_X"}, "truth_extra": {"S": {"CMRG": "truth_missing"}}}
            self.assertEqual(CA.resolve_source_file(C2, "fixitfelix:duplicated.bed"), b)
            self.assertEqual(CA.resolve_source_file(C2, b), b)
            self.assertIsNone(CA.resolve_source_file(C2, "fixitfelix:collapsed.bed"))
            self.assertIsNone(CA.resolve_source_file(C2, None))
            self.assertEqual(CA.truth_sets(C2, "S"), [("truth", "truth_X", v, tb)])     # a truth set that is not there is left out
            self.assertEqual(CA.truth_sets(C2, "T"), [])

    def test_stage_names(self):
        for s in ("e11", "e12", "e10", "e7"):
            self.assertIn(s, CA.STAGES)
        self.assertEqual(CA.CAMPAIGN, "v62")      # 5.11.18: v62, run once from the start (v61 and v60 are left as they are)
        self.assertIn("bcftools_liftover", CA.VCF_ONLY)

    def test_bgzf_from_gzip_keeps_the_content(self):
        with tempfile.TemporaryDirectory() as d:
            src, dst = os.path.join(d, "a.fastq.gz"), os.path.join(d, "a.bgzf.gz")
            body = b"".join(b"@r%d 1:N:0:ACGT\nACGTACGT\n+\nIIIIIIII\n" % i for i in range(30000))
            with open(src, "wb") as f:                       # two gzip members, as lanes joined together are
                f.write(gzip.compress(body[:400000]) + gzip.compress(body[400000:]))
            CA.bgzf_write(src, dst, 2)
            with gzip.open(dst, "rb") as f:
                self.assertEqual(f.read(), body)
            with open(dst, "rb") as f:
                head = f.read(16)
            self.assertEqual(head[:4], b"\x1f\x8b\x08\x04")
            self.assertEqual(head[12:14], b"BC")


class Report60(unittest.TestCase):
    def test_sections_from_small_records(self):
        o = {"config": {"main_sample": "S", "headline_update": "u", "disk_probe_mb": 64},
             "plans": {"u": {"kind": "grc-v2", "coordinate_preserving": True, "changed": ["chr21"],
                             "certificates": {"count": 1, "bytes": 10, "build_s": 1.0, "verify_s": 0.1},
                             "documented": {"what": "x", "new_file": {"url": "https://h/new.fa.gz", "sha256": "ab" * 32},
                                            "list": {"url": "https://h/list.bed", "intervals_applied": 2, "bases_applied": 30},
                                            "strict": True, "difference": {"runs": 2, "bases_changed": 30, "to_N": 30, "from_N": 0,
                                                                           "other": 0, "outside_list": 0, "listed_not_N": 0}}}},
             "check": {"disk": {"work": {"model": "M", "device": "nvme0n1", "fstype": "ext4", "mount": "/", "options": "rw"}}},
             "updates": [{"sample": "S", "update": "u", "label": "", "strata": {"truth": {"all": 1000, "partner_loci": 50}},
                          "arms": {"full": {"wall_s": 100.0, "settle": {"disk": {"write_mb_s": 900.0, "probes_mb_s": [900.0], "trim": {"allowed": True, "mounts": {"/": {"seconds": 3}}}}}},
                                   "gl1seq": {"wall_s": 10.0, "settle": {"disk": {"write_mb_s": 250.0, "probes_mb_s": [100.0, 250.0], "below_floor": True, "trim": {"allowed": True}}},
                                              "classify": {"pairs": 1000, "to_remap": 10, "semantics": "align/minimap2-sr/7", "reads": {"digest_checked": True}},
                                              "callplan": {"tiles": 50, "called_tiles": 3, "called_for_reach": 1, "reach_checked": 50,
                                                           "reused_with_reach_beyond_pad_margin": 2, "semantics": "call/bcftools-mpileup/6"},
                                              "reach": {"tiles_listed": 4, "tiles_reaching_beyond_pad": 3, "widest_reach_beyond_a_tile": 7000},
                                              "exactness": {"exact": True}},
                                   "gl1seq.block": {"wall_s": 20.0, "variant": {"name": "block"}, "classify": {"pairs": 1000, "to_remap": 400, "semantics": "align/minimap2-sr/3"},
                                                    "callplan": {"tiles": 50, "called_tiles": 5}, "exactness": {"exact": True}},
                                   "bcftools_liftover": {"wall_s": 2.0, "ref_check": {"ref_not_reference": 4},
                                                         "normalized": {"full_alleles": 100, "arm_alleles": 97, "same_allele_same_genotype": 90,
                                                                        "same_allele_other_genotype": 2, "only_full": 8, "only_arm": 5, "rejected_by_tool": 3}}},
                          "calls_accuracy": {"full": {"truth": {"truth": {"all": {"tp_baseline": 90, "tp_call": 90, "fp": 5, "fn": 10, "precision": 0.95, "recall": 0.9, "f1": 0.92},
                                                                             "partner_loci": {"tp_baseline": 9, "tp_call": 9, "fp": 0, "fn": 1, "precision": 1.0, "recall": 0.9, "f1": 0.95}}}},
                                             "original": {"reference": "old", "truth": {"truth": {"partner_loci": {"tp_baseline": 5, "tp_call": 5, "fp": 2, "fn": 5, "precision": 0.71, "recall": 0.5, "f1": 0.59}}}},
                                             "gl1seq": {"identical_to_full": True, "truth": {"truth": {"all": {"tp_baseline": 90, "tp_call": 90, "fp": 5, "fn": 10, "precision": 0.95, "recall": 0.9, "f1": 0.92}}}}}}],
             "original": {"S": {"reach_report": {"indel_columns": 9, "scans": 9, "tiles_listed": 4, "tiles_reaching_beyond_pad": 3},
                                "reads_record": {"pairs": 1000, "digest": "c" * 64, "digest_method": "gl1seq-reads/1",
                                                 "files": {"r1": {"bytes": 5 * 10 ** 8, "digest": "d" * 64}, "r2": {"bytes": 5 * 10 ** 8, "digest": "e" * 64}}},
                                "side_files": {"names": 10 ** 9, "reach": 10 ** 6}, "outputs": {"bam": 5 * 10 ** 10}}}}
        with tempfile.TemporaryDirectory() as d:
            os.makedirs(os.path.join(d, "results"))
            with open(os.path.join(d, "results", "e11_assembly.json"), "w") as f:
                json.dump({"update": "chm13-maskedY", "fraction": 1.0, "old_reference": "/x/chm13.fa",
                           "run": {"arms": {"full": {"wall_s": 50.0}, "gl1seq": {"wall_s": 5.0, "classify": {"pairs": 10, "to_remap": 1},
                                                                                  "callplan": {"tiles": 9, "called_tiles": 1}, "exactness": {"exact": True}}}}}, f)
            with open(os.path.join(d, "results", "e12_moves.json"), "w") as f:
                json.dump({"fraction": 0.17, "chain": ["a", "a+b"],
                           "steps": {"a": {"arms": {"full": {"wall_s": 9.0}, "gl1seq.stationary": {"wall_s": 3.0, "exactness": {"exact": True}}}},
                                     "a+b tie-free": {"skipped": "nothing"}}}, f)
            with open(os.path.join(d, "results", "e7_targeted.json"), "w") as f:
                json.dump({"cases": 2, "must_be_exact": 1, "exact_of_those": 1, "failed": [], "without_the_reach_check": {"runs": 1, "calls_differ": 1},
                           "cases_detail": [{"case": "long_ref", "seed": 1, "call_reach": True, "must_be_exact": True,
                                             "steps": [{"update": "substitution", "exact": True, "tiles": 8, "tiles_called": 2, "tiles_called_for_reach": 1}]}]}, f)
            R60.collect({"work": d, "main_sample": "S", "headline_update": "u"}, o)
        md = "\n".join(R60.sections(o))
        for want in ("## The updates and where they come from", "every changed base listed, every listed base N",
                     "## The disk under the arms", "1 started below the floor", "## The headline update under each alignment rule",
                     "align/minimap2-sr/3", "## Calls: the reach check", "1 of 1 gl1-seq arms checked".replace("1 of 1", "1 of 2"),
                     "## Accuracy against the truth sets, by stratum", "original (old reference)", "gl1seq (= full)",
                     "## Lifted calls as variants", "## E11: another assembly", "10.00×", "## E12: successive moving updates",
                     "## E7: targeted cases", "What gl1-seq keeps per genome"):
            self.assertIn(want, md)
        self.assertEqual(len(o["rule_ladder"]), 2)
        self.assertEqual(o["reads_check"]["checked"], 1)
        p = [{"update": "u", "rule": "None", "measured": 0.01}]
        R60.planner_spread({"u None spread": {"estimate": {"fraction_remap": 0.011, "low": 0.009, "high": 0.013}, "seconds": 2.0, "pairs": 100}}, p)
        self.assertTrue(p[0]["spread_covered"])


if __name__ == "__main__":
    unittest.main()
