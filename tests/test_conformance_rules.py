"""Rules the ports brought to light: what the reference must refuse, and the readers and verifiers
that every implementation must share (SPEC §6, §7, §9, §10.1, §11)."""
import io
import json
import os
import sys
import unittest

HERE = os.path.dirname(__file__)
sys.path.insert(0, os.path.join(HERE, ".."))

from gl1seq import DNA, PROTEIN, RNA, TEXT, build, normalize  # noqa: E402
from gl1seq import derive as DV  # noqa: E402
from gl1seq import interop as IO  # noqa: E402
from gl1seq import leafcodec as LC  # noqa: E402
from gl1seq import proof as P  # noqa: E402
from gl1seq import records as RC  # noqa: E402
from gl1seq.repo import canonical_json, commit_id, meta_digest, parse_metadata_json  # noqa: E402


class TestMetadataJson(unittest.TestCase):
    def test_unicode_is_escaped_not_refused(self):
        self.assertEqual(canonical_json({"m": "Замена основания \U0001f9ec", "a": 1}),
                         b'{"a":1,"m":"\\u0417\\u0430\\u043c\\u0435\\u043d\\u0430 '
                         b'\\u043e\\u0441\\u043d\\u043e\\u0432\\u0430\\u043d\\u0438\\u044f \\ud83e\\uddec"}')

    def test_values_refused(self):
        def nested(depth):
            v = []
            for _ in range(depth - 1):
                v = [v]
            return v
        for bad in ({"x": 0.5}, {"x": 2 ** 53}, {"x": -2 ** 53}, {"ключ": 1}, {"s": "\ud800"}, {1: "a"},
                    {"x": b"bytes"}, nested(33)):
            with self.assertRaises(ValueError, msg=repr(bad)[:40]):
                canonical_json(bad)
        self.assertEqual(canonical_json(nested(32)), b"[" * 32 + b"]" * 32)        # 32 deep: the limit

    def test_text_reader(self):
        self.assertEqual(parse_metadata_json('{"x": -0}'), {"x": 0})
        self.assertEqual(parse_metadata_json(b' {"k": "\\u00e9"} '), {"k": "é"})
        for bad in ['{"a": 1, "a": 2}', '{"x": 1.0}', '[1e2]', '[-0.0]', '[NaN]', '[Infinity]', '"a\x01"', '[01]',
                    '{"a": 1,}', '', '[1] 2', b'\xef\xbb\xbf{}', b'["\xff"]', b'["\xed\xa0\x80"]']:
            with self.assertRaises(ValueError, msg=repr(bad)):
                parse_metadata_json(bad)


class TestReferenceRefusals(unittest.TestCase):
    def test_derivations_match_the_contract(self):
        x = normalize("ATGGCCATTGTAATGGGCCGCTGAAAGGGTGCCCGATAG", DNA)[0]
        ok = DV.run(DV.OP_TRANSLATE, [(DNA, x)], DV.translate_params(2, 11, False))
        self.assertEqual(ok[0], PROTEIN)
        for op, ins, params in ((DV.OP_TRANSLATE, [(DNA, x)], bytes([3, 1, 0])),
                                (DV.OP_TRANSLATE, [(DNA, x)], bytes([0, 1, 0, 0])),
                                (DV.OP_SLICE, [(DNA, x)], DV.slice_params(0, 5) + b"\x00"),
                                (DV.OP_CONVERT, [(DNA, x)], bytes([DNA])),
                                (DV.OP_CONVERT, [(PROTEIN, b"\x01")], bytes([RNA])),
                                (DV.OP_REVCOMP, [(DNA, x)], b"\x00"),
                                (DV.OP_CONCAT, [], b""),
                                (DV.OP_SLICE, [(DNA, x), (DNA, x)], DV.slice_params(0, 1))):
            with self.assertRaises(ValueError):
                DV.run(op, ins, params)

    def test_commit_parents_and_fields(self):
        md = meta_digest({"m": "x"})
        commit_id(b"\x01" * 32, [bytes([i]) * 32 for i in range(8)], b"\x02" * 20, 1, md)
        with self.assertRaises(ValueError):
            commit_id(b"\x01" * 32, [bytes([i]) * 32 for i in range(9)], b"\x02" * 20, 1, md)
        with self.assertRaises(ValueError):
            commit_id(b"\x01" * 32, [], b"\x02" * 19, 1, md)

    def test_refget_is_uppercase_letters_only(self):
        self.assertIsNotNone(IO.refget_id(normalize("HELLO", TEXT)[0], TEXT))
        self.assertIsNone(IO.refget_id(normalize("Hello", TEXT)[0], TEXT))
        self.assertIsNone(IO.md5_id(normalize("HELL0", TEXT)[0], TEXT))

    def test_decoders_bound_lengths(self):
        with self.assertRaises(LC.LeafError):
            LC.decode_leaf(LC.encode_leaf("byte", b"A" * 16385))
        LC.decode_leaf(LC.encode_leaf("byte", b"A" * 16384))
        with self.assertRaises(RC.RecordError):
            RC.decode_page(b"\x10\x00\x41" + b"\x00\x00" * 65)
        self.assertEqual(len(RC.decode_page(b"\x10\x00\x40" + b"\x00\x00" * 64)), 64)
        with self.assertRaises(RC.RecordError):
            RC.parse_assembly_record(b"\x02a " + b"\x00" * 40)          # a space in the name


class TestVerifiers(unittest.TestCase):
    def setUp(self):
        self.codes = normalize("ACGTTGCAAC" * 3000 + "N" * 40000 + "GATTACA" * 3000, DNA)[0]
        self.t = build(self.codes, DNA)

    def test_path_proofs(self):
        t = self.t
        for pos in (0, 17, 29999, 30000, 69999, t.n - 1):
            nodes, leaf, _ = P.path_proof(t, pos)
            self.assertEqual(P.verify_path(t.id, DNA, t.n, t.top, nodes, leaf, pos), self.codes[pos])
        nodes, leaf, _ = P.path_proof(t, 5)
        with self.assertRaises(P.ProofError):
            P.verify_path(t.id, DNA, t.n, t.top, nodes, leaf, 60000)        # a position in another leaf
        with self.assertRaises(P.ProofError):
            P.verify_path(t.id, DNA, t.n, t.top, nodes[1:] if len(nodes) > 1 else [], leaf, 5)

    def test_range_bound(self):
        pr = P.prove(self.t, 30000, 70000)                               # the run of N: repeated leaves
        self.assertEqual(len(P.verify(pr, max_range=40000)[0]), 40000)
        with self.assertRaises(P.ProofError):
            P.verify(pr, max_range=39999)
        rt = RC.build_rtree(RC.KIND_LIST, [bytes([i]) for i in range(100)])
        good = RC.prove_index(rt, 10)
        for idx in (-1, 100, True):
            with self.assertRaises(RC.RecordError):
                RC.verify_index(dict(good, index=idx))


class TestMcpRefusesAmbiguity(unittest.TestCase):
    def test_repeated_keys_are_a_parse_error(self):
        from gl1seq.mcp import Server
        out = []
        srv = Server.__new__(Server)                      # only the message layer is exercised
        srv.send = out.append
        srv.serve(io.StringIO('{"jsonrpc": "2.0", "id": 1, "id": 2, "method": "tools/list"}\n'))
        self.assertEqual(out[0]["error"]["code"], -32700)
        self.assertIn("repeated key", out[0]["error"]["message"])


if __name__ == "__main__":
    unittest.main()
