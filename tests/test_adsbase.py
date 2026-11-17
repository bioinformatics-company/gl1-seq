"""The authenticated-execution baselines of B17 (bench/adsbase.py) are correct and their proofs are
needed: for every structure (fixed or content-defined leaves, grouped by index in twos, 32s or
174s), an update recorded by the prover and replayed by the verifier from the proof alone gives the
canonical tree of the new sequence (equal to a full rebuild), and a proof missing any object it
recorded is refused. Point edits, indels, long insertions, slices and block moves, including edits
inside a run of N."""
import os
import random
import sys
import unittest

HERE = os.path.dirname(__file__)
sys.path.insert(0, os.path.join(HERE, ".."))
sys.path.insert(0, os.path.join(HERE, "..", "bench"))

import adsbase as AB  # noqa: E402
from gl1seq.splice import Lit, Ref  # noqa: E402


class TestADSBaselines(unittest.TestCase):
    def test_replay_equals_rebuild(self):
        rng = random.Random(1)

        def rnd(n):
            return bytes(rng.choice([1, 2, 4, 8]) for _ in range(n))
        base = rnd(150000) + bytes([15]) * 20000 + rnd(100000)
        n = len(base)
        configs = [("FB2", 2, 4096), ("FB32", 32, 4096), ("IPFS", 174, 65536), ("CDC2", 2, None), ("CDC32", 32, None)]
        for name, F, B in configs:
            t = AB.build(base, F, B)
            for trial in range(15):
                kind = trial % 5
                if kind == 0:
                    p = rng.randrange(n)
                    pieces = [Ref(None, 0, p), Lit(bytes([2])), Ref(None, p + 1, n)]
                elif kind == 1:
                    p = rng.randrange(n)
                    pieces = [Ref(None, 0, p), Lit(rnd(rng.randint(1, 3000))), Ref(None, p, n)]
                elif kind == 2:
                    p = rng.randrange(n - 100)
                    pieces = [Ref(None, 0, p), Ref(None, p + rng.randint(1, 50), n)]
                elif kind == 3:
                    a = rng.randrange(n)
                    pieces = [Ref(None, a, rng.randrange(a, n + 1))]
                else:
                    a, b, c = sorted(rng.sample(range(1, n), 3))
                    pieces = [Ref(None, 0, a), Ref(None, b, c), Ref(None, a, b), Ref(None, c, n)]
                pieces = [p for p in pieces if len(p)]
                newc = b"".join(base[p.start:p.end] if isinstance(p, Ref) else p.codes for p in pieces)
                want = AB.build(newc, F, B)
                top, nn, m, _, proof = AB.update(t.store, t.root, t.n, t.m0, F, B, pieces, record=True)
                self.assertEqual((top, nn, m), (want.root, want.n, want.m0), (name, kind))
                self.assertEqual(AB.update(proof, t.root, t.n, t.m0, F, B, pieces)[0], top, (name, kind))
                if proof:
                    k = rng.choice(sorted(proof))
                    short = dict(proof)
                    del short[k]
                    with self.assertRaises(AB.ProofError, msg=(name, kind)):
                        AB.update(short, t.root, t.n, t.m0, F, B, pieces)


if __name__ == "__main__":
    unittest.main()
