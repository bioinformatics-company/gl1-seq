"""EVM parity: the Vyper codec verifier must agree with the Python reference bit for bit."""
import json
import os
import random
import sys
import unittest
from pathlib import Path

HERE = os.path.dirname(__file__)
sys.path.insert(0, os.path.join(HERE, ".."))
sys.path.insert(0, HERE)

from evmtools import deploy  # noqa: E402
from gl1seq import alphabet as A  # noqa: E402
from gl1seq import leafcodec as LC  # noqa: E402
from gl1seq import proof as P  # noqa: E402
from gl1seq import segment as S  # noqa: E402
from gl1seq import tree as T  # noqa: E402
from gl1seq.hashing import mix64  # noqa: E402

VEC = json.load(open(os.path.join(HERE, "vectors", "core_vectors.json")))
EXTRA = json.load(open(os.path.join(HERE, "vectors", "extra_vectors.json")))
FAMNUM = {"nuc": 1, "aa": 2, "byte": 3}


def recipe(pieces):
    """Letters of an extended-vector recipe (["rnd", seed, alphabet, n], ["lit", s], ["rep", c, n])."""
    from gl1seq.hashing import K
    out = []
    for p in pieces:
        if p[0] == "rnd":
            data, j = bytearray(), 0
            while len(data) < p[3]:
                data += K(b"gl1-seq vectors" + p[1].to_bytes(8, "big") + j.to_bytes(8, "big"))
                j += 1
            out.append("".join(p[2][b % len(p[2])] for b in data[:p[3]]))
        elif p[0] == "lit":
            out.append(p[1])
        else:
            out.append(p[1] * p[2])
    return "".join(out)
R = random.Random(7)
GAS = {}


def hb(s):
    return bytes.fromhex(s[2:])


class TestCodecEVM(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.c = deploy(os.path.join(HERE, "..", "contracts", "GsqCodec.vy"))

    def test_mix64(self):
        for v in VEC["mix64"]:
            self.assertEqual(self.c.call("mix", int(v["in"])), int(v["out"]))
        for _ in range(200):
            x = R.getrandbits(64)
            self.assertEqual(self.c.call("mix", x), mix64(x))

    def test_vector_leaves(self):
        for v in VEC["leaves"]:
            leaf = hb(v["leaf"])
            self.assertEqual(self.c.call("leaf_hash", leaf), hb(v["leaf_hash"]))
            fam, L, vl, vn = self.c.call("check_leaf", leaf)
            self.assertEqual((L, vl, vn), (len(hb(v["codes"])), v["valid_last"], v["valid_nonlast"]))

    def test_reject_leaves(self):
        for x in VEC["reject_leaves"]:
            with self.assertRaises(RuntimeError):
                self.c.call("check_leaf", hb(x))

    def test_extra_leaf_decode(self):
        # the strict decoder cases of the extended vectors: the contract accepts exactly what the
        # reference accepts, with the same family and length
        for v in EXTRA["leaf_decode"]:
            leaf = hb(v["leaf"])
            if v["ok"]:
                fam, L, _, _ = self.c.call("check_leaf", leaf)
                self.assertEqual((fam, L), (FAMNUM[v["family"]], len(hb(v["codes"]))), v["leaf"])
            else:
                with self.assertRaises(RuntimeError, msg=v["leaf"]):
                    self.c.call("check_leaf", leaf)

    def test_extra_proof_rejects(self):
        # every path and record proof the extended vectors mark as refused is refused on chain too
        rej = EXTRA["proof_reject"]
        for pp in rej["path"]:
            if pp["pos"] >= 2 ** 256 or any(len(hb(x)) > 2563 for x in pp["nodes"]):
                continue
            with self.assertRaises(RuntimeError, msg=pp["why"]):
                self.c.call("verify_symbol", hb(pp["id"]), pp["profile"], pp["n"], hb(pp["top"]),
                            [hb(x) for x in pp["nodes"]], hb(pp["leaf"]), pp["pos"])
        for case in rej["record"]:
            pr = case["proof"]
            if not (0 <= pr["index"] < 2 ** 256) or not (0 <= pr["count"] < 2 ** 64):
                continue                                   # not expressible as the contract's arguments
            with self.assertRaises(RuntimeError, msg=case["why"]):
                self.c.call("verify_record", hb(pr["rtree"]), pr["rkind"], pr["count"], hb(pr["top"]),
                            [hb(x) for x in pr["nodes"]], hb(pr["page"]), pr["index"])

    def test_extra_segment_validity(self):
        # segments that end exactly at, one before and one after the cut rule's boundaries
        for case in EXTRA["segmentation"]:
            prof = case["profile"]
            fam = A.get_profile(prof).family
            codes = A.normalize(recipe(case["pieces"]), prof)[0]
            for seg in case["segments"]:
                if seg["end"] - seg["start"] > S.SEG[fam].lmax:
                    continue                      # longer than any leaf: the decoder refuses it outright
                leaf = LC.encode_leaf(fam, codes[seg["start"]:seg["end"]])
                _, L, vl, vn = self.c.call("check_leaf", leaf)
                self.assertEqual((vl, vn), (seg["valid_last"], seg["valid_nonlast"]), seg)

    def test_random_leaves_parity(self):
        cases = []
        for _ in range(25):
            n = R.choice([1, 7, 100, 1023, 1024, 1025, 3000, 5000, 16384])
            amb = R.choice([0, 0, 0.001, 0.05, 0.6])
            s = "".join(R.choice("NRY-") if R.random() < amb else R.choice("ACGT") for _ in range(n))
            cases.append((A.DNA, s))
        for _ in range(8):
            n = R.choice([1, 50, 2047, 2048, 4000, 8192])
            cases.append((A.PROTEIN, "".join(R.choice(A.AA_LETTERS) for _ in range(n))))
        for _ in range(5):
            n = R.choice([1, 999, 1024, 5000])
            cases.append((A.TEXT, "".join(chr(R.randrange(0x21, 0x7F)) for _ in range(n))))
        for prof, s in cases:
            codes, _ = A.normalize(s, prof)
            fam = A.get_profile(prof).family
            leaf = LC.encode_leaf(fam, codes)
            got = self.c.call("check_leaf", leaf)
            want = (FAMNUM[fam], len(codes), S.leaf_is_valid(codes, fam, True), S.leaf_is_valid(codes, fam, False))
            self.assertEqual(tuple(got), want, (prof, len(codes)))
            for i in R.sample(range(len(codes)), min(5, len(codes))):
                self.assertEqual(self.c.call("leaf_symbol", leaf, i), codes[i])

    def test_real_segment_leaves_are_valid(self):
        codes, _ = A.normalize("".join(R.choice("ACGT") for _ in range(120000)), A.DNA)
        t = T.build(codes, A.DNA)
        for idx, (h, ln) in enumerate(t.leaves):
            is_last = idx == len(t.leaves) - 1
            fam, L, vl, vn = self.c.call("check_leaf", t.objects[h])
            self.assertTrue(vl)
            self.assertEqual(vn, not is_last or S.leaf_is_valid(codes[t.cuts[idx] - ln:t.cuts[idx]], "nuc", False))
            if idx == 3:
                GAS["check_leaf_dna_%d" % ln] = self.c.last_gas
        for lvl in t.levels[1:]:
            for j, (h, ln) in enumerate(lvl):
                node = t.objects[h]
                level, m, total, vl, vn = self.c.call("check_node", node)
                _, kids = T.decode_node(node)
                self.assertEqual((m, total), (len(kids), ln))
                self.assertEqual(vl, S.node_is_valid([k for k, _ in kids], True))
                self.assertEqual(vn, S.node_is_valid([k for k, _ in kids], False))
        GAS["check_node"] = self.c.last_gas

    def test_seq_id_and_paths(self):
        for s in VEC["sequences"]:
            top = hb(s["top"])
            self.assertEqual(self.c.call("seq_id", s["profile"], s["n"], top), hb(s["id"]))
            pp = s["path_proof"]
            if s["n"] == 0:
                continue
            code = self.c.call("verify_symbol", hb(s["id"]), s["profile"], s["n"], top,
                               [hb(x) for x in pp["nodes"]], hb(pp["leaf"]), pp["pos"])
            self.assertEqual(code, pp["symbol"])
            GAS["verify_symbol_depth%d" % s["depth"]] = self.c.last_gas

    def test_bad_path_rejected(self):
        s = VEC["sequences"][3]
        pp = s["path_proof"]
        nodes = [hb(x) for x in pp["nodes"]]
        leaf = bytearray(hb(pp["leaf"]))
        leaf[30] ^= 1
        with self.assertRaises(RuntimeError):
            self.c.call("verify_symbol", hb(s["id"]), s["profile"], s["n"], hb(s["top"]), nodes, bytes(leaf), pp["pos"])

    def test_leaf_codes_parity(self):
        def unpack(words, count):
            b = b"".join(w.to_bytes(32, "big") for w in words)
            return b[:count]
        cases = []
        for amb in (0, 0.01, 0.4):
            s = "".join(R.choice("NRY-") if R.random() < amb else R.choice("ACGT") for _ in range(9000))
            cases.append((A.DNA, s))
        cases.append((A.PROTEIN, "".join(R.choice(A.AA_LETTERS) for _ in range(3000))))
        cases.append((A.TEXT, "".join(chr(R.randrange(0x21, 0x7F)) for _ in range(2000))))
        for prof, s in cases:
            codes, _ = A.normalize(s, prof)
            leaf = LC.encode_leaf(A.get_profile(prof).family, codes)
            for start, count in [(0, len(codes)), (0, 1), (5, 300), (127, 129), (len(codes) - 33, 33), (1000, 0)]:
                got = unpack(self.c.call("leaf_codes", leaf, start, count), count)
                self.assertEqual(got, codes[start:start + count], (prof, start, count))
        GAS["leaf_codes_full_9000_dna"] = None

    def test_pages_and_record_proofs(self):
        from gl1seq import records as RC
        recs = [R.randbytes(R.randint(0, 300)) for _ in range(700)] + [R.randbytes(4096), R.randbytes(4000)]
        rt = RC.build_rtree(RC.KIND_LIST, recs)
        for idx, (h, cnt) in enumerate(rt.levels[0]):
            page = rt.objects[h]
            is_last = idx == len(rt.levels[0]) - 1
            m, tot, vl, vn = self.c.call("check_page", page)
            pr = RC.decode_page(page)
            self.assertEqual((m, tot), (len(pr), sum(len(r) for r in pr)))
            self.assertEqual((vl, vn), (RC.page_is_valid(pr, True), RC.page_is_valid(pr, False)))
            if idx == 1:
                GAS["check_page_%d_records" % m] = self.c.last_gas
                bad = RC.encode_page(pr[:-1])          # a cut too early must fail
                self.assertFalse(self.c.call("check_page", bad)[3])
            self.assertEqual(self.c.call("page_record", page, 0), pr[0] if pr else b"")
        for i in R.sample(range(len(recs)), 12) + [len(recs) - 1]:
            pf = RC.prove_index(rt, i)
            got = self.c.call("verify_record", rt.id, rt.kind, rt.count, rt.top,
                              [hb(x) for x in pf["nodes"]], hb(pf["page"]), i)
            self.assertEqual(got, recs[i])
        GAS["verify_record_depth%d" % rt.depth] = self.c.last_gas
        self.assertEqual(self.c.call("rtree_id", rt.kind, rt.count, rt.top), rt.id)
        for bad in [b"\x11\x00\x00", b"\x10\x00\x01\x00\x05ab", RC.encode_page([b"x"]) + b"\x00"]:
            with self.assertRaises(RuntimeError):
                self.c.call("check_page", bad)

    def test_vector_pages(self):
        # the published page rules on chain: B_CAP cuts, and every page a reader must reject
        from gl1seq import records as RC
        lv = json.loads(Path(HERE, "vectors", "layer_vectors.json").read_text(encoding="utf-8"))
        for case in lv["page_reject"]:
            page = hb(case["page"])
            if len(page) > 12418:                     # beyond MAXPAGE: the calldata type itself refuses it
                continue
            with self.assertRaises(RuntimeError, msg=case["why"]):
                self.c.call("check_page", page)
        bc = lv["list_tree_bcap"]
        recs = [bytes([b]) * n for b, n in bc["records"]]
        rt = RC.build_rtree(RC.KIND_LIST, recs)
        self.assertEqual(rt.page_ends, bc["page_ends"])
        for idx, (h, _) in enumerate(rt.levels[0]):
            pr = RC.decode_page(rt.objects[h])
            m, tot, vl, vn = self.c.call("check_page", rt.objects[h])
            self.assertEqual((m, tot, vl), (len(pr), sum(len(r) for r in pr), True))
            if idx < len(rt.levels[0]) - 1:
                self.assertTrue(vn)                  # every page but the last ends at a cut

    def test_gas_per_base(self):
        codes, _ = A.normalize("".join(R.choice("ACGT") for _ in range(400000)), A.DNA)
        t = T.build(codes, A.DNA)
        tot_gas = tot_len = 0
        for h, ln in t.leaves[:40]:
            self.c.call("check_leaf", t.objects[h])
            tot_gas += self.c.last_gas
            tot_len += ln
        GAS["check_leaf_gas_per_base_dna"] = round(tot_gas / tot_len, 1)
        self.assertLess(tot_gas / tot_len, 400)

    @classmethod
    def tearDownClass(cls):
        print("\nGAS", json.dumps(GAS, indent=1))


if __name__ == "__main__":
    unittest.main(verbosity=1)
