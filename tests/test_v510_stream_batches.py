"""5.10: the streamed calls' batches (bench/v4/arms.py StreamCalls._submit): about one batch per job
slot and announcement, each of at least stream_calls_batch_min tiles, one parity each, every tile
once, consecutive in its parity, and the batch list that vcf-assemble reads in submission order."""
import json
import os
import shutil
import sys
import tempfile
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, os.path.join(ROOT, "bench", "v4"))

import arms  # noqa: E402


def tiles_of(n_per_seq):
    t = []
    for k, n in enumerate(n_per_seq):
        for i in range(n):
            t.append(("s%d" % k, 25000 * i, 25000 * (i + 1)))
    return t


class FakeX:
    def __init__(self, tiles, jobs, **C):
        self.C = dict(C)
        self.C.setdefault("stream_calls_nice", 0)
        self.call_jobs = jobs
        self._tiles = tiles

    def tile_list(self, path):
        return list(self._tiles)

    def btg(self, *a):
        return ["bcftools"] + list(a)


class FakePool:
    def __init__(self):
        self.jobs = []

    def submit(self, fn, job, label):
        self.jobs.append((job, label))
        return None


class TestBatches(unittest.TestCase):
    def setUp(self):
        self.d = tempfile.mkdtemp()
        self.plan = os.path.join(self.d, "plan.json")

    def tearDown(self):
        shutil.rmtree(self.d)

    def sc(self, n_per_seq, jobs, **C):
        tiles = tiles_of(n_per_seq)
        with open(self.plan, "w") as f:
            json.dump({"sequences": [{"name": "s%d" % k} for k in range(len(n_per_seq))]}, f)
        parts = os.path.join(self.d, "parts")
        os.makedirs(parts, exist_ok=True)
        s = arms.StreamCalls(FakeX(tiles, jobs, **C), "step", os.path.join(self.d, "ready"), self.plan, "old.tiles",
                             "new.tiles", "ref.fa", parts, os.path.join(self.d, "callplan.tsv"))
        s.pool = FakePool()
        return s

    def per(self, s):
        return max(1, s.X.call_jobs * int(s.X.C.get("stream_calls_per_job", 1)))

    def check(self, s, called):
        """Every called tile in exactly one batch, one parity per batch, consecutive in its parity."""
        seen = []
        for vcf, tl in s.batches:
            self.assertEqual(len({i % 2 for i in tl}), 1)
            par = [i for i in called if i % 2 == tl[0] % 2]
            k = par.index(tl[0])
            self.assertEqual(par[k:k + len(tl)], tl)
            seen += tl
        self.assertEqual(sorted(seen), sorted(called))

    def test_a_chromosome_gets_about_one_batch_per_job_slot(self):
        s = self.sc([4400], 20)
        called = list(range(0, 4400, 2)) + list(range(1, 4400, 2))
        called.sort()
        s._submit(called, os.path.join(self.d, "s0.bam"), self.per(s))
        self.assertEqual(s.batch_size(len(called), self.per(s)), 220)
        self.assertEqual(len(s.batches), 20)
        self.check(s, called)
        # each batch is mpileup | call on the announced BAM, its regions 1-based
        job, label = s.pool.jobs[0]
        self.assertEqual([p.name for p in job], ["mpileup", "call"])
        self.assertIn(os.path.join(self.d, "s0.bam"), job[0].argv)
        with open(os.path.join(self.d, "parts", "b000000.regions")) as f:
            first = f.readline().split("\t")
        self.assertEqual(first, ["s0", "1", "25000\n"])

    def test_small_announcements_keep_the_minimum(self):
        s = self.sc([80], 20)
        called = list(range(80))
        s._submit(called, "s0.bam", self.per(s))
        self.assertEqual(s.batch_size(80, self.per(s)), 32)
        self.assertEqual([len(t) for _, t in s.batches], [32, 8, 32, 8])
        self.check(s, called)

    def test_the_old_split_on_request(self):
        # stream_calls_per_job 6 and a minimum of 16 give 5.7-5.9's batches
        s = self.sc([4400], 20, stream_calls_per_job=6, stream_calls_batch_min=16)
        called = list(range(4400))
        s._submit(called, "s0.bam", self.per(s))
        self.assertEqual(s.batch_size(4400, self.per(s)), 37)
        self.assertEqual(len(s.batches), 2 * -(-2200 // 37))
        self.check(s, called)

    def test_cap(self):
        s = self.sc([5000], 1, call_batch_max=1000)
        called = list(range(5000))
        s._submit(called, "s0.bam", self.per(s))
        self.assertTrue(all(len(t) <= 1000 for _, t in s.batches))
        self.check(s, called)

    def test_many_announcements(self):
        # a genome-sized run: 24 large sequences and many small ones, announced one by one with
        # flushes of at least call_jobs * 4 tiles as the loop makes them
        sizes = [3000 - 100 * k for k in range(24)] + [3] * 150
        s = self.sc(sizes, 20)
        pending, first = [], 0
        for n in sizes:
            pending += list(range(first, first + n))
            first += n
            if len(pending) >= 80:
                s._submit(pending, "x.bam", self.per(s))
                pending = []
        if pending:
            s._submit(pending, "x.bam", self.per(s))
        n_tiles = sum(sizes)
        self.assertEqual(sum(len(t) for _, t in s.batches), n_tiles)
        # 5.9 made 2 * ceil(n / 2 / 16) batches per flush at least; now about 20 per large flush
        self.assertLess(len(s.batches), 24 * 22 + 20)
        self.assertGreater(min(len(t) for _, t in s.batches[:400]), 30)


if __name__ == "__main__":
    unittest.main()
