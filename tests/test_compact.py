"""Compact binary certificates (SPEC §6.1, kind 0x03): an encoding, never a check.

* decoding a compact certificate gives back exactly the JSON certificate it encodes, for random
  piece tables over DNA, protein and text (edits, slices, concatenations, rearrangements, long
  literals, runs of N);
* the verdict of the decoded certificate is the verdict of the original, including for refused
  certificates the encoder agrees to write;
* a decoder refuses every corrupted byte string with BinaryError, or returns a certificate that the
  verifier then judges on its own (no other exception escapes);
* compact certificates of edits are about half the size of the plain binary form.
"""
import os
import random
import sys
import unittest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

from gl1seq import DNA, PROTEIN, TEXT, build, normalize  # noqa: E402
from gl1seq import binary as BIN  # noqa: E402
from gl1seq import certify as C  # noqa: E402
from gl1seq import splice as S  # noqa: E402


def rnd_text(rng, alphabet, n):
    return "".join(rng.choice(alphabet) for _ in range(n))


class World:
    def __init__(self, seed=7):
        rng = self.rng = random.Random(seed)
        self.store = {}
        self.trees = {}
        dna = rnd_text(rng, "ACGT", 120000) + "N" * 20000 + rnd_text(rng, "ACGTRY", 60000) + "A" * 9000 \
            + rnd_text(rng, "ACGT", 90000)
        prot = rnd_text(rng, "ACDEFGHIKLMNPQRSTVWY", 60000)
        text = rnd_text(rng, "".join(chr(c) for c in range(0x21, 0x7F)), 40000)
        for name, prof, s in (("dna", DNA, dna), ("prot", PROTEIN, prot), ("text", TEXT, text)):
            t = build(normalize(s, prof)[0], prof)
            self.store.update(t.objects)
            self.trees[name] = (prof, S.Tree.of(t))

    def lit(self, prof, n):
        alpha = {DNA: "ACGTN", PROTEIN: "ACDEFGHIKLMNPQRSTVWY", TEXT: "abcdefXYZ0123"}[prof]
        return S.Lit(normalize(rnd_text(self.rng, alpha, n), prof)[0])

    def random_pieces(self, name):
        prof, t = self.trees[name]
        rng = self.rng
        kind = rng.choice(["edits", "slice", "concat", "move", "literal"])
        if kind == "edits":
            k = rng.randint(1, 6)
            pos = sorted(rng.sample(range(1, t.n - 200), k))
            eds, last = [], -1
            for p in pos:
                if p <= last + 1:
                    continue
                d = rng.choice([0, 1, 1, 3, 50])
                ins = self.lit(prof, rng.choice([0, 1, 1, 5, 400])).codes
                if d == 0 and not ins:
                    ins = self.lit(prof, 1).codes
                eds.append((p, d, ins))
                last = p + d
            return prof, S.edit_pieces(t, eds)
        if kind == "slice":
            a = rng.randrange(t.n)
            return prof, [S.Ref(t, a, rng.randrange(a, t.n + 1))]
        if kind == "concat":
            return prof, [S.Ref(t, 0, t.n), self.lit(prof, rng.choice([1, 30, 20000])), S.Ref(t, 0, rng.randrange(1, t.n))]
        if kind == "move":
            a, b, c = sorted(rng.sample(range(1, t.n), 3))
            return prof, [S.Ref(t, 0, a), S.Ref(t, b, c), S.Ref(t, a, b), S.Ref(t, c, t.n)]
        return prof, [self.lit(prof, rng.choice([1, 100, 17000, 40000]))]

    def certificate(self, prof, pieces):
        r = S.splice(self.store.get, pieces, prof)
        return C.certify(lambda h: r.objects.get(h) or self.store.get(h), pieces, r.tree, r.objects)


def verdict(c):
    try:
        return ("ok", C.verify_certificate(c)["output"])
    except (C.CertError, ValueError, KeyError) as e:
        return ("refused", type(e).__name__)


class TestCompact(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.w = World()
        cls.certs = []
        for i in range(60):
            prof, pieces = cls.w.random_pieces(("dna", "dna", "prot", "text")[i % 4])
            cls.certs.append(cls.w.certificate(prof, pieces))

    def test_round_trip_is_exact(self):
        for c in self.certs:
            raw = BIN.encode_certificate_compact(c)
            self.assertEqual(raw[4], BIN.KIND_SPLICE_COMPACT)
            self.assertEqual(BIN.decode(raw), c)
            self.assertEqual(BIN.decode(raw), BIN.decode(BIN.encode_certificate(c)))
            self.assertLessEqual(len(raw), len(BIN.encode_certificate(c)))
            C.verify_certificate(BIN.decode(raw))

    def test_verdicts_are_preserved_for_tampered_certificates(self):
        rng = random.Random(3)
        for c in self.certs[:30]:
            for _ in range(4):
                d = dict(c)
                what = rng.choice(["piece", "letters", "drop_leaf", "drop_node", "output"])
                if what == "piece" and any("input" in p for p in c["pieces"]):
                    d["pieces"] = [dict(p) for p in c["pieces"]]
                    p = next(p for p in d["pieces"] if "input" in p)
                    p["end"] = max(p["start"], p["end"] - 1)
                elif what == "letters" and any("letters" in p for p in c["pieces"]):
                    d["pieces"] = [dict(p) for p in c["pieces"]]
                    p = next(p for p in d["pieces"] if "letters" in p)
                    p["letters"] = p["letters"][:-1] + ("A" if p["letters"][-1] != "A" else "C")
                elif what == "drop_leaf" and c["leaves"]:
                    d["leaves"] = c["leaves"][1:]
                elif what == "drop_node" and c["nodes"]:
                    d["nodes"] = c["nodes"][:-1]
                else:
                    d["output"] = dict(c["output"])
                    d["output"].pop("id", None)
                    d["output"]["n"] = c["output"]["n"] + 1
                try:
                    raw = BIN.encode_certificate_compact(d)
                except BIN.BinaryError:
                    continue
                self.assertEqual(verdict(BIN.decode(raw)), verdict(d))

    def test_corrupted_bytes(self):
        rng = random.Random(11)
        raws = [BIN.encode_certificate_compact(c) for c in self.certs[:20]]
        for _ in range(3000):
            b = bytearray(rng.choice(raws))
            m = rng.random()
            if m < 0.5:
                for _ in range(rng.randint(1, 4)):
                    b[rng.randrange(len(b))] = rng.randrange(256)
            elif m < 0.75:
                del b[rng.randrange(5, len(b)):]
            else:
                i = rng.randrange(5, len(b))
                b[i:i] = bytes(rng.randrange(256) for _ in range(rng.randint(1, 3)))
            try:
                d = BIN.decode(bytes(b))
            except BIN.BinaryError:
                continue
            verdict(d)                                   # judged by the verifier, never a crash

    def test_edits_are_about_half_size(self):
        w = self.w
        prof, t = w.trees["dna"]
        ratios = []
        rng = random.Random(5)
        for _ in range(10):
            p = rng.randrange(1000, 110000)
            c = w.certificate(prof, S.edit_pieces(t, [(p, 1, normalize("G", DNA)[0])]))
            ratios.append(len(BIN.encode_certificate_compact(c)) / len(BIN.encode_certificate(c)))
        self.assertLess(sorted(ratios)[len(ratios) // 2], 0.62)

    def test_long_letters_are_packed(self):
        prof, t = self.w.trees["dna"]
        lit = self.w.lit(DNA, 40000)
        c = self.w.certificate(prof, [S.Ref(t, 0, 5000), lit, S.Ref(t, 5000, t.n)])
        raw = BIN.encode_certificate_compact(c)
        self.assertEqual(BIN.decode(raw), c)
        self.assertLess(len(raw), len(BIN.encode_certificate(c)) * 0.45)


def _hx(b):
    return "0x" + b.hex()


class CompactCorners(unittest.TestCase):
    """Certificates the parser accepts and the walk refuses, found by the JavaScript port's
    differential fixture: the compact encoder writes them without derivations, so that its decoder
    gives them back exactly (Proposition 6.4a), and raises nothing but BinaryError; the decoder
    counts a derived node's children and a derived leaf's codes before it copies them, and honours
    a caller's bound on the bytes it builds."""

    @staticmethod
    def corners():
        from gl1seq.hashing import K
        from gl1seq.leafcodec import encode_leaf, leaf_hash
        from gl1seq.tree import encode_node

        def nuc(s):
            return normalize(s, DNA)[0]
        a, b = nuc("ACGTTGCAAC"), nuc("GGATCCTTAA")
        A, B = encode_leaf("nuc", a), encode_leaf("nuc", b)
        X = encode_leaf("nuc", a + b[:5])
        n_in = encode_node(1, [(leaf_hash(A), 15), (leaf_hash(B), 10)])     # A holds 10 codes, not 15
        n_out = encode_node(1, [(leaf_hash(X), 20)])                        # X holds 15, not 20
        n_neg = encode_node(1, [(leaf_hash(X), 30), (leaf_hash(A), 10)])    # 40 symbols under a top of 20
        return [
            ("a piece that ends before it starts", [{"n": 10, "top": _hx(leaf_hash(A))}],
             [{"input": 0, "start": 7, "end": 3}], {"n": 10, "top": _hx(leaf_hash(A))}, [], [A]),
            ("an output leaf and no pieces", [], [], {"n": 10, "top": _hx(leaf_hash(A))}, [], [A]),
            ("node lengths that overstate their leaves", [{"n": 25, "top": _hx(K(n_in))}],
             [{"input": 0, "start": 0, "end": 20}], {"n": 20, "top": _hx(K(n_out))}, [n_in, n_out], [A, B, X]),
            ("a leaf before the output's start", [], [{"letters": "ACGT"}, {"letters": "ACGTTGCAACGGATC" * 3}],
             {"n": 20, "top": _hx(K(n_neg))}, [n_neg], [X, A]),
        ]

    def test_corner_certificates_round_trip(self):
        for why, inputs, pieces, output, nodes, leaves in self.corners():
            c = {"gsq": 3, "kind": "splice", "profile": DNA, "inputs": inputs, "pieces": pieces, "output": output,
                 "nodes": [_hx(x) for x in nodes], "leaves": [_hx(x) for x in leaves]}
            try:
                raw = BIN.encode_certificate_compact(c)
            except BIN.BinaryError:
                continue
            back = BIN.decode(raw)
            self.assertEqual(back, BIN.decode(BIN.encode_certificate(c)), why)
            with self.assertRaises(Exception, msg=why):
                C.verify_certificate(back)

    def test_decoder_counts_before_it_copies(self):
        import time
        from gl1seq.tree import encode_node
        U = BIN._uv
        kids64 = encode_node(1, [(bytes([i]) * 32, 1) for i in range(64)])

        def compact(nodes=(), leaves=(), pieces=()):
            return (BIN.MAGIC + bytes([BIN.KIND_SPLICE_COMPACT, DNA]) + U(0) + U(len(pieces)) + b"".join(pieces)
                    + (0).to_bytes(8, "big") + bytes(32) + U(len(nodes)) + b"".join(nodes)
                    + U(len(leaves)) + b"".join(leaves))
        copy = b"\x00" + U(0) + U(64)
        raw = compact(nodes=[b"\x00" + U(len(kids64)) + kids64, b"\x01" + U(0) + b"\x01" + U(20000) + copy * 20000])
        t0 = time.perf_counter()
        with self.assertRaisesRegex(BIN.BinaryError, "derived node: bad node shape"):
            BIN.decode(raw)
        self.assertLess(time.perf_counter() - t0, 2.0)
        # 128 children, then a range outside the base: the range is reported, as before
        raw = compact(nodes=[b"\x00" + U(len(kids64)) + kids64,
                             b"\x01" + U(0) + b"\x01" + U(3) + copy + copy + b"\x00" + U(0) + U(65)])
        with self.assertRaisesRegex(BIN.BinaryError, "child range outside the base node"):
            BIN.decode(raw)

    def test_decoder_honours_a_bound(self):
        from gl1seq.api import verify_certificate
        from gl1seq.leafcodec import encode_leaf
        U = BIN._uv
        codes = normalize(rnd_text(random.Random(9), "ACGT", 16384), DNA)[0]
        leaf = encode_leaf("nuc", codes)
        piece = b"\x02" + U(len(codes)) + U(len(leaf)) + leaf
        dleaf = b"\x01" + U(1) + b"\x01" + U(0) + U(0) + U(len(codes))      # all of letters piece 0
        raw = (BIN.MAGIC + bytes([BIN.KIND_SPLICE_COMPACT, DNA]) + U(0) + U(1) + piece + (0).to_bytes(8, "big")
               + bytes(32) + U(0) + U(300) + dleaf * 300)
        self.assertLess(len(raw), 10000)
        self.assertEqual(len(BIN.decode(raw)["leaves"]), 300)               # about 1.2 MB of leaves
        with self.assertRaisesRegex(BIN.BinaryError, "larger than the bound"):
            BIN.decode(raw, max_bytes=1_000_000)
        res = verify_certificate("0x" + raw.hex(), max_symbols=1_000_000)  # the service passes its budget
        self.assertFalse(res["valid"])
        self.assertIn("larger than the bound", res["error"])


if __name__ == "__main__":
    unittest.main()
