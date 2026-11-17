"""The reference implementation reproduces the published conformance vectors byte for byte."""
import json
import os
import subprocess
import sys
import tempfile
import unittest

HERE = os.path.dirname(__file__)


class TestVectors(unittest.TestCase):
    def regenerate(self, script, name):
        with open(os.path.join(HERE, "vectors", name)) as f:
            published = json.load(f)
        tmp = tempfile.mkdtemp()
        try:
            # run the generator against a scratch copy of the vectors directory
            env = dict(os.environ, PYTHONPATH=os.path.join(HERE, ".."))
            with open(os.path.join(HERE, script)) as f:
                src = f.read()
            code = src.replace(
                'os.path.join(os.path.dirname(__file__), "vectors", ', repr(tmp) + ' and os.path.join(' + repr(tmp) + ', ')
            p = os.path.join(tmp, script)
            with open(p, "w") as f:
                f.write(code.replace('sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))', ""))
            subprocess.run([sys.executable, p], check=True, env=env, capture_output=True)
            with open(os.path.join(tmp, name)) as f:
                return published, json.load(f)
        finally:
            import shutil
            shutil.rmtree(tmp)

    def test_core_vectors(self):
        a, b = self.regenerate("make_vectors.py", "core_vectors.json")
        self.assertEqual(a, b)

    def test_layer_vectors(self):
        a, b = self.regenerate("make_layer_vectors.py", "layer_vectors.json")
        self.assertEqual(a, b)

    def test_extra_vectors(self):
        a, b = self.regenerate("make_extra_vectors.py", "extra_vectors.json")
        self.assertEqual(a, b)

    def test_splice_vectors(self):
        a, b = self.regenerate("make_splice_vectors.py", "splice_vectors.json")
        self.assertEqual(a, b)

    def test_splice_vectors_verdicts(self):
        """Every published certificate, receipt and binary string gets the verdict it is labelled with."""
        sys.path.insert(0, os.path.join(HERE, ".."))
        from gl1seq import binary as BIN
        from gl1seq import certify as C
        with open(os.path.join(HERE, "vectors", "splice_vectors.json")) as f:
            v = json.load(f)
        for c in v["certificates"]["accept"]:
            s = C.verify_certificate(c["certificate"])
            self.assertEqual({"steps": s["steps"], "symbols_compared": s["symbols_compared"]}, c["walk"], c["name"])
            if s["steps"]:                       # the empty output takes no step
                with self.assertRaises(C.CertError, msg=c["name"]):
                    C.verify_certificate(c["certificate"], max_steps=s["steps"] - 1)
            C.verify_certificate(c["certificate"], max_steps=s["steps"])
        for c in v["certificates"]["reject"]:
            with self.assertRaises((C.CertError, ValueError, KeyError), msg=c["name"]):
                C.verify_certificate(c["certificate"])
        for r in v["receipts"]["accept"]:
            s = C.verify_receipt_bundle(r["bundle"])
            self.assertEqual(s["assumes_canonical"], r["assumes_canonical"], r["name"])
        for r in v["receipts"]["reject"]:
            with self.assertRaises((C.CertError, ValueError, KeyError), msg=r["name"]):
                C.verify_receipt_bundle(r["bundle"])
        for d in v["binary"]["proofs"]:
            self.assertEqual("0x" + BIN.encode_proof(d["json"]).hex(), d["hex"])
            self.assertEqual(BIN.decode_proof(bytes.fromhex(d["hex"][2:])), d["json"])
        for d in v["binary"]["certificates"]:
            self.assertEqual("0x" + BIN.encode_certificate(d["json"]).hex(), d["hex"])
            C.verify_certificate(BIN.decode_certificate(bytes.fromhex(d["hex"][2:])))
        for d in v["binary"]["reject"]:
            with self.assertRaises((BIN.BinaryError, ValueError), msg=d["name"]):
                BIN.decode(bytes.fromhex(d["hex"][2:]))
        accepted_json = {c["name"]: c["certificate"] for c in v["certificates"]["accept"]}
        for d in v["binary"]["compact"]:
            raw = bytes.fromhex(d["hex"][2:])
            self.assertEqual(BIN.decode(raw), accepted_json[d["name"]], d["name"])     # decoding is normative
            self.assertEqual(BIN.encode_certificate_compact(accepted_json[d["name"]]), raw, d["name"])  # the reference encoder is stable
            self.assertLessEqual(len(raw), d["plain_bytes"], d["name"])
        for d in v["binary"]["compact_reject"]:
            with self.assertRaises((BIN.BinaryError, ValueError), msg=d["name"]):
                BIN.decode(bytes.fromhex(d["hex"][2:]))
        # coordinate maps (informative) and verifiable histories
        accepted = {c["name"]: c["certificate"] for c in v["certificates"]["accept"]}
        for m in v["maps"]:
            _, segs = C.coordinate_map(accepted[m["certificate"]])
            self.assertEqual([list(sg) for sg in segs], m["segments"], m["certificate"])
            for q in m["lift"]:
                for strict, key in ((True, "strict"), (False, "loose")):
                    got = [[list(x) for x in im] for im in C.lift(segs, q["intervals"], q["input"], strict)]
                    self.assertEqual(got, q[key], m["certificate"])
            got = [[list(x) for x in parts] for parts in C.origin(segs, m["origin"]["intervals"])]
            self.assertEqual(got, m["origin"]["parts"], m["certificate"])
        from gl1seq.history import HistoryError, lift_history, verify_history
        for hb in v["histories"]["accept"]:
            self.assertEqual(verify_history(hb["bundle"], trusted_root=hb["trusted_root"]), hb["summary"])
            for strict, key in ((True, "strict"), (False, "loose")):
                got = lift_history(hb["bundle"], hb["lift"]["intervals"], strict, trusted_root=hb["trusted_root"])
                self.assertEqual(got["lifted"], hb["lift"][key])
        for hb in v["histories"]["reject"]:
            with self.assertRaises(HistoryError, msg=hb["name"]):
                verify_history(hb["bundle"], trusted_root=hb["trusted_root"])

    def test_rejections(self):
        """Every decoder must reject the published non-canonical leaves and mask records."""
        sys.path.insert(0, os.path.join(HERE, ".."))
        from gl1seq import leafcodec as LC
        from gl1seq import records as RC
        with open(os.path.join(HERE, "vectors", "core_vectors.json")) as f:
            core = json.load(f)
        for x in core["reject_leaves"]:
            with self.assertRaises(LC.LeafError, msg=x[:24]):
                LC.decode_leaf(bytes.fromhex(x[2:]))
        with open(os.path.join(HERE, "vectors", "layer_vectors.json")) as f:
            layer = json.load(f)
        mr = layer["mask_records"]
        for a in mr["accept"]:
            self.assertEqual(RC.parse_mask_record(bytes.fromhex(a["record"][2:]), a["leaf_len"]),
                             [tuple(r) for r in a["runs"]])
        for r in mr["reject"]:
            with self.assertRaises(RC.RecordError, msg=r["why"]):
                RC.parse_mask_record(bytes.fromhex(r["record"][2:]), r["leaf_len"])
        self.assertLessEqual(layer["mask_bitmap"]["record_bytes"], RC.MAX_RECORD)


if __name__ == "__main__":
    unittest.main(verbosity=1)
