"""Certificates through the service layer, the CLI and the MCP server (SPEC §6.1, §9.1)."""
import json
import os
import random
import shutil
import subprocess
import sys
import tempfile
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)

from gl1seq import certify as C  # noqa: E402
from gl1seq.api import Service  # noqa: E402


class TestCertifyApi(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.dir = tempfile.mkdtemp()
        cls.svc = Service(os.path.join(cls.dir, "r.gsq"))
        r = random.Random(9)
        cls.seq = "".join(r.choice("ACGT") for _ in range(400000))
        cls.sid = cls.svc.add(sequence=cls.seq, message="init", branch="main")["id"]

    @classmethod
    def tearDownClass(cls):
        cls.svc.repo.close()
        shutil.rmtree(cls.dir, ignore_errors=True)

    def test_certified_derivations(self):
        s = self.svc
        for kw in ({"op": "slice", "start": 7, "end": 350000},
                   {"op": "apply", "edits": [{"pos": 100, "del": 1, "ins": "G"}, {"pos": 200000, "ins": "ACGT" * 60},
                                             {"pos": 300000, "del": 20}]}):
            d = s.derive(inputs=[self.sid], certify=True, **kw)
            v = s.verify_certificate(d["certified_receipt"])
            self.assertTrue(v["valid"], v)
            self.assertEqual(v["receipt"], d["receipt"])
            self.assertEqual(v["output"], d["output"])
        d = s.derive("concat", [self.sid, self.sid], certify=True)
        self.assertTrue(s.verify_certificate(d["certified_receipt"])["valid"])
        # the splice path stores the same tree a rebuild would
        self.assertEqual(s.info(d["output"])["n"], 2 * len(self.seq))
        t = s.derive("translate", [s.derive("slice", [self.sid], start=0, end=3000)["output"]])
        c = s.certify(receipt=t["receipt"])
        self.assertIn("recompute", c)
        self.assertTrue(s.verify_certificate(c)["valid"])

    def test_edit_certificate_and_binary(self):
        s = self.svc
        e = s.edit(self.sid, [{"pos": 1000, "del": 2, "ins": "T"}], certify=True)
        self.assertTrue(s.verify_certificate(e["certificate"])["valid"])
        b = s.certify(base=self.sid, edits=[{"pos": 1000, "del": 2, "ins": "T"}], binary=True)
        v = s.verify_certificate(b["binary"])
        self.assertTrue(v["valid"])
        self.assertEqual(v["output"], e["certificate"]["output"]["id"])
        bad = json.loads(json.dumps(e["certificate"]))
        bad["pieces"][1]["letters"] = "A"
        self.assertFalse(s.verify_certificate(bad)["valid"])
        self.assertFalse(s.verify_certificate("0x00")["valid"])

    def test_cli_verify_any_artifact(self):
        s = self.svc
        cert = s.certify(base=self.sid, edits=[{"pos": 5, "ins": "GG"}])
        cert.pop("bytes", None)
        p = os.path.join(self.dir, "c.json")
        with open(p, "w") as f:
            json.dump(cert, f)
        env = dict(os.environ, PYTHONPATH=ROOT)
        out = subprocess.run([sys.executable, "-m", "gl1seq", "verify", p], capture_output=True, text=True, env=env)
        self.assertEqual(out.returncode, 0, out.stdout + out.stderr)
        self.assertTrue(json.loads(out.stdout)["valid"])
        with open(p, "w") as f:
            f.write("not json")
        out = subprocess.run([sys.executable, "-m", "gl1seq", "verify", p], capture_output=True, text=True, env=env)
        self.assertEqual(out.returncode, 1)
        self.assertFalse(json.loads(out.stdout)["valid"])

    def test_mcp_tools_listed(self):
        from gl1seq.mcp import make_tools
        names = {t["name"] for t in make_tools(self.svc)}
        self.assertIn("gsq_certify", names)
        self.assertIn("gsq_verify_certificate", names)
        tools = {t["name"]: t for t in make_tools(self.svc)}
        res = tools["gsq_certify"]["fn"]({"base": self.sid, "edits": [{"pos": 3, "del": 1, "ins": "C"}]})
        self.assertTrue(tools["gsq_verify_certificate"]["fn"]({"certificate": res})["valid"])
        self.assertTrue(C.verify_certificate(res))


class TestHistory(unittest.TestCase):
    def test_history_bundle_round_trip(self):
        d = tempfile.mkdtemp()
        try:
            svc = Service(os.path.join(d, "h.gsq"))
            r = random.Random(4)
            fa = os.path.join(d, "x.fa")
            with open(fa, "w") as f:
                f.write(">chrT\n" + "".join(r.choice("ACGT") for _ in range(300000)) + "\n")
            root = svc.add(fasta_path=fa, message="root", branch="main")
            root_sid = root["sequences"][0]["id"]
            svc.edit("main:chrT", [{"pos": 1000, "del": 1, "ins": "G"}], message="fix 1", branch="main", meta={"agent": "a"})
            svc.branch("side", "main")
            svc.edit("side:chrT", [{"pos": 200000, "del": 0, "ins": "A" * 5000}], message="insert", branch="side")
            svc.edit("main:chrT", [{"pos": 50000, "del": 30}], message="delete", branch="main")
            svc.merge("main", "side", message="merge side", branch="main")
            h = svc.history("main:chrT")
            self.assertEqual(h["root_sequence"], root_sid)
            v = svc.verify_certificate(json.loads(json.dumps(h)))
            self.assertTrue(v["valid"], v)
            self.assertEqual(v["changes"], 3)
            from gl1seq.history import HistoryError, verify_history
            verify_history(h, trusted_root=root_sid)
            with self.assertRaises(HistoryError):
                verify_history(h, trusted_root="0x" + "00" * 32)
            bad = json.loads(json.dumps(h))
            bad["entries"][1]["meta"]["agent"] = "mallory"
            self.assertFalse(svc.verify_certificate(bad)["valid"])
            bad = json.loads(json.dumps(h))
            for e in bad["entries"]:
                e.pop("certificate", None)
                e.pop("certified_receipt", None)
            self.assertFalse(svc.verify_certificate(bad)["valid"])
            svc.repo.close()
        finally:
            shutil.rmtree(d, ignore_errors=True)

    def test_history_lift(self):
        d = tempfile.mkdtemp()
        try:
            svc = Service(os.path.join(d, "l.gsq"))
            r = random.Random(5)
            seq = "".join(r.choice("ACGT") for _ in range(200000))
            fa = os.path.join(d, "y.fa")
            with open(fa, "w") as f:
                f.write(">chrL\n" + seq + "\n")
            svc.add(fasta_path=fa, message="root", branch="main")
            svc.edit("main:chrL", [{"pos": 1000, "ins": "TTTT"}], message="insert", branch="main")
            svc.edit("main:chrL", [{"pos": 100000, "del": 500}], message="delete", branch="main")
            h = json.loads(json.dumps(svc.history("main:chrL")))
            v = svc.verify_certificate(h, lift=[[10, 20], [5000, 5100], [100100, 100200], [150000, 150010]])
            self.assertTrue(v["valid"], v)
            self.assertEqual(v["lifted"], [[[10, 20]], [[5004, 5104]], [], [[149504, 149514]]])
            head = svc.get("main:chrL", 149504, 149514)["sequence"]
            self.assertEqual(head, seq[150000:150010])
            svc.repo.close()
        finally:
            shutil.rmtree(d, ignore_errors=True)


class TestCoordinateMap(unittest.TestCase):
    """A certificate is also a proven coordinate map (certify.coordinate_map, lift, origin)."""

    @classmethod
    def setUpClass(cls):
        from gl1seq import DNA, build, normalize
        from gl1seq import splice as S
        r = random.Random(21)
        cls.text = "".join(r.choice("ACGT") for _ in range(300000))
        codes, _ = normalize(cls.text, DNA)
        t = build(codes, DNA)
        cls.store = dict(t.objects)
        T = S.Tree.of(t)
        lit, _ = normalize("ACGT" * 10, DNA)
        cls.pieces = [S.Ref(T, 0, 100000), S.Lit(lit), S.Ref(T, 150000, 300000), S.Ref(T, 50000, 60000)]
        res, cls.cert = C.splice_certified(cls.store.get, cls.pieces, DNA)
        cls.out = "".join(cls.text[p.start:p.end] if isinstance(p, S.Ref) else "ACGT" * 10 for p in cls.pieces)

    def test_lift_and_origin(self):
        summary, segs = C.coordinate_map(self.cert)
        self.assertEqual(summary["n"], len(self.out))
        tail = 100000 + 40 + 150000
        self.assertEqual(C.lift(segs, [(10, 20)]), [[(10, 20)]])
        self.assertEqual(C.lift(segs, [(50000, 50010)]), [[(50000, 50010), (tail, tail + 10)]])
        self.assertEqual(C.lift(segs, [(120000, 120010)]), [[]])                 # deleted
        self.assertEqual(C.lift(segs, [(99990, 150010)]), [[]])                  # split by a seam
        self.assertEqual(C.lift(segs, [(99990, 150010)], strict=False), [[(99990, 100000), (100040, 100050)]])
        for a, b in [(10, 20), (50000, 50010), (200000, 200500)]:
            for x, y in C.lift(segs, [(a, b)])[0]:
                self.assertEqual(self.out[x:y], self.text[a:b])
        o = C.origin(segs, [(99990, 100050)])[0]
        self.assertEqual(o, [(99990, 100000, 0, 99990), (100000, 100040, None, 0), (100040, 100050, 0, 150000)])
        with self.assertRaises(C.CertError):
            C.lift(segs, [(5, 3)])

    def test_api_cli_and_tampering(self):
        from gl1seq.api import verify_certificate
        v = verify_certificate(self.cert, lift=[[50000, 50010]], origin=[[100000, 100002]])
        self.assertTrue(v["valid"], v)
        self.assertEqual(len(v["lifted"][0]), 2)
        self.assertEqual(v["origin"][0], [{"start": 100000, "end": 100002, "letters": True}])
        bad = json.loads(json.dumps(self.cert))
        bad["pieces"][2]["start"] = 150001                                         # shifts every image after it
        self.assertFalse(verify_certificate(bad, lift=[[200000, 200010]])["valid"])
        d = tempfile.mkdtemp()
        try:
            p = os.path.join(d, "c.json")
            with open(p, "w") as f:
                json.dump(self.cert, f)
            env = dict(os.environ, PYTHONPATH=ROOT)
            out = subprocess.run([sys.executable, "-m", "gl1seq", "verify", p, "--lift", "10-20,50000-50010"],
                                 capture_output=True, text=True, env=env)
            self.assertEqual(out.returncode, 0, out.stdout + out.stderr)
            self.assertEqual(json.loads(out.stdout)["lifted"][0], [[10, 20]])
            out = subprocess.run([sys.executable, "-m", "gl1seq", "verify", p, "--lift", "10"],
                                 capture_output=True, text=True, env=env)
            self.assertEqual(out.returncode, 1)
        finally:
            shutil.rmtree(d, ignore_errors=True)


class TestHardening(unittest.TestCase):
    """Refusals an independent review asked for: bounded verification work, strict JSON and binary
    encoding, typed errors, unique assembly names, canonical TRANSLATE parameters."""

    def test_work_is_bounded_by_steps_not_size(self):
        # THEORY Prop 8.1: in a run of identical leaves, a slice that drops one leaf leaves the two
        # groupings out of step for the whole run, so the walk matches leaf by leaf; the certificate
        # stays small, compares no symbols, and needs a step per leaf.
        from gl1seq import DNA, build
        from gl1seq import splice as S
        m = 512
        t = build(b"\x01" * (m * 16384), DNA)
        store = dict(t.objects)
        T = S.Tree.of(t)
        res, cert = C.splice_certified(store.get, [S.Ref(T, 16384, T.n)], DNA)
        s = C.verify_certificate(cert)
        self.assertEqual(s["symbols_compared"], 0)
        self.assertGreaterEqual(s["steps"], m - 1)
        self.assertLess(len(cert["nodes"]) + len(cert["leaves"]), 20)
        with self.assertRaises(C.CertError) as e:
            C.verify_certificate(cert, max_steps=m // 2)
        self.assertIn("walk steps", str(e.exception))
        from gl1seq.api import verify_certificate
        self.assertTrue(verify_certificate(cert)["valid"])
        self.assertFalse(verify_certificate(cert, max_steps=m // 2)["valid"])

    def test_strict_json(self):
        for text in ('{"a": 1, "a": 2}', '{"a": 1.5}', '{"a": NaN}', '{"a": 1e3}', b'\xef\xbb\xbf{}', b'{"a": "\xff"}'):
            with self.assertRaises(C.CertError, msg=repr(text)):
                C.loads(text)
        self.assertEqual(C.loads('{"a": [1, "x", null]}'), {"a": [1, "x", None]})
        # the CLI refuses a certificate whose key is repeated rather than keeping one value
        from gl1seq import DNA, build, normalize
        from gl1seq import splice as S
        codes, _ = normalize("ACGT" * 3000, DNA)
        t = build(codes, DNA)
        _, cert = C.splice_certified(dict(t.objects).get, [S.Ref(S.Tree.of(t), 0, 6000)], DNA)
        text = json.dumps(cert)
        dup = text[:-1] + ', "output": ' + json.dumps(cert["output"]) + "}"
        d = tempfile.mkdtemp()
        try:
            p = os.path.join(d, "dup.json")
            with open(p, "w") as f:
                f.write(dup)
            env = dict(os.environ, PYTHONPATH=ROOT)
            out = subprocess.run([sys.executable, "-m", "gl1seq", "verify", p], capture_output=True, text=True, env=env)
            self.assertEqual(out.returncode, 1, out.stdout)
            self.assertIn("repeated key", json.loads(out.stdout)["error"])
        finally:
            shutil.rmtree(d, ignore_errors=True)

    def test_binary_encoder_refuses_what_json_refuses(self):
        from gl1seq import DNA, build, normalize
        from gl1seq import binary as BIN
        from gl1seq import proof as P
        from gl1seq import splice as S
        codes, _ = normalize("ACGT" * 3000, DNA)
        t = build(codes, DNA)
        _, cert = C.splice_certified(dict(t.objects).get, [S.Ref(S.Tree.of(t), 0, 6000), S.Lit(codes[:5])], DNA)
        BIN.encode_certificate(cert)
        for path, value in ((("pieces", 0, "start"), 0.0), (("inputs", 0, "n"), " 12000"), (("profile",), True),
                            (("output", "id"), "0x" + "00" * 32), (("gsq",), 2), (("pieces", 0, "input"), False),
                            (("output", "top"), "0x" + "11" * 31), (("output", "n"), "1" * 5000)):
            c = json.loads(json.dumps(cert))
            obj = c
            for k in path[:-1]:
                obj = obj[k]
            obj[path[-1]] = value
            with self.assertRaises(BIN.BinaryError, msg=str(path)):
                BIN.encode_certificate(c)
            with self.assertRaises(C.CertError, msg=str(path)):
                C.verify_certificate(c)
        pr = P.prove(t, 10, 20)
        BIN.encode_proof(pr)
        for key, value in (("start", 10.0), ("id", "0x" + "00" * 32), ("n", True), ("top", "0x12")):
            q = dict(pr, **{key: value})
            with self.assertRaises(BIN.BinaryError, msg=key):
                BIN.encode_proof(q)

    def test_typed_errors(self):
        from gl1seq.history import HistoryError, verify_history
        for bad in ({"gsq": 3, "kind": "splice", "profile": 1},
                    {"gsq": 3, "kind": "splice", "profile": 1, "output": {"n": "9" * 5000, "top": "0x" + "00" * 32}},
                    {"gsq": 3, "kind": "splice", "profile": 1, "inputs": {}, "output": {"n": 0, "top": "0x" + "00" * 32}},
                    {"gsq": 3, "kind": "splice", "profile": 1, "pieces": [{"start": 0}],
                     "output": {"n": 0, "top": "0x" + "00" * 32}}):
            with self.assertRaises(C.CertError, msg=str(bad)[:60]):
                C.verify_certificate(bad)
        with self.assertRaises(C.CertError):
            C.verify_receipt_bundle({"gsq": 3, "kind": "certified_receipt", "op": "slice", "certificate": {}})
        with self.assertRaises(C.CertError):
            C.verify_receipt_bundle({"gsq": 3, "kind": "certified_receipt", "op": "slice", "inputs": "0x00"})
        for bad in ({"gsq": 3, "kind": "history", "entries": [{}]},
                    {"gsq": 3, "kind": "history", "entries": [{"meta": {}, "tree": "zz"}]},
                    {"gsq": 3, "kind": "history", "entries": ["x"]},
                    {"gsq": 3, "kind": "history", "member": 5, "entries": [{}]}):
            with self.assertRaises(HistoryError, msg=str(bad)[:60]):
                verify_history(bad)

    def test_assembly_names_are_unique(self):
        from gl1seq import records as RC
        a, b = b"\x01" * 32, b"\x02" * 32
        with self.assertRaises(RC.RecordError):
            RC.build_rtree(RC.KIND_ASSEMBLY, [RC.assembly_record("chrD", a, 10), RC.assembly_record("chrD", b, 10)])
        RC.build_rtree(RC.KIND_ASSEMBLY, [RC.assembly_record("chrD", a, 10), RC.assembly_record("chrE", b, 10)])
        d = tempfile.mkdtemp()
        try:
            svc = Service(os.path.join(d, "u.gsq"))
            fa = os.path.join(d, "dup.fa")
            with open(fa, "w") as f:
                f.write(">chrD\nACGTACGT\n>chrD\nTTTT\n")
            with self.assertRaises(Exception):
                svc.add(fasta_path=fa)
            svc.repo.close()
        finally:
            shutil.rmtree(d, ignore_errors=True)

    def test_translate_to_stop_is_zero_or_one(self):
        from gl1seq import DNA, normalize
        from gl1seq import derive as DV
        codes, _ = normalize("ATGAAATGA" * 10, DNA)
        self.assertEqual(DV.run(DV.OP_TRANSLATE, [(DNA, codes)], bytes([0, 1, 1]))[1],
                         DV.translate(codes, 0, 1, True))
        for b in (2, 255):
            with self.assertRaises(ValueError):
                DV.run(DV.OP_TRANSLATE, [(DNA, codes)], bytes([0, 1, b]))


if __name__ == "__main__":
    unittest.main()
