"""Certified chain files: the coordinate map of a verified certificate as a UCSC chain file.

* the chain file parses as the UCSC format describes it (header fields, block lines, gaps that
  advance both sides, ends that match the blocks);
* every block holds the same symbols in the input and the output (as the certificate proves);
* lifting intervals through the parsed chains, the way liftOver does for an interval inside one
  block, gives exactly the strict images of `certify.lift`;
* the service, the command line and the MCP schema expose it; names are checked.
"""
import json
import os
import random
import sys
import tempfile
import unittest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

from gl1seq import DNA, build, normalize  # noqa: E402
from gl1seq import binary as BIN  # noqa: E402
from gl1seq import certify as C  # noqa: E402
from gl1seq import splice as S  # noqa: E402
from gl1seq.api import verify_certificate  # noqa: E402


def parse_chains(text):
    """A minimal reader of the UCSC chain format (comments, headers, blocks, final block)."""
    chains, cur = [], None
    for line in text.splitlines():
        if not line.strip() or line.startswith("#"):
            continue
        f = line.split()
        if f[0] == "chain":
            assert len(f) == 13, line
            cur = {"score": int(f[1]), "t": f[2], "tsize": int(f[3]), "tstrand": f[4], "tstart": int(f[5]),
                   "tend": int(f[6]), "q": f[7], "qsize": int(f[8]), "qstrand": f[9], "qstart": int(f[10]),
                   "qend": int(f[11]), "id": int(f[12]), "blocks": [], "open": True}
            chains.append(cur)
            t, q = cur["tstart"], cur["qstart"]
            continue
        assert cur is not None and cur["open"], line
        size = int(f[0])
        cur["blocks"].append((t, q, size))
        if len(f) == 3:
            dt, dq = int(f[1]), int(f[2])
            assert dt >= 0 and dq >= 0
            t, q = t + size + dt, q + size + dq
        else:
            assert len(f) == 1
            t, q = t + size, q + size
            assert (t, q) == (cur["tend"], cur["qend"]), "a chain's end matches its blocks"
            cur["open"] = False
    assert all(not c["open"] for c in chains)
    return chains


class ChainFiles(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        rng = random.Random(17)
        s = "".join(rng.choice("ACGT") for _ in range(300000))
        cls.codes = normalize(s, DNA)[0]
        t = build(cls.codes, DNA)
        cls.T = T = S.Tree.of(t)
        cls.store = store = dict(t.objects)
        lit = S.Lit(normalize("ACGTTGCA" * 3, DNA)[0])
        cls.pieces = [S.Ref(T, 0, 40000), lit, S.Ref(T, 40020, 120000),          # an indel
                      S.Ref(T, 60000, 75000),                                     # a duplicated range
                      S.Ref(T, 200000, 300000), S.Ref(T, 120000, 200000)]        # a moved block
        r = S.splice(store.get, cls.pieces, DNA)
        cls.out_codes = b"".join(cls.codes[p.start:p.end] if isinstance(p, S.Ref) else p.codes for p in cls.pieces)
        cls.cert = C.certify(lambda h: r.objects.get(h) or store.get(h), cls.pieces, r.tree, r.objects)
        cls.summary, cls.segs = C.coordinate_map(cls.cert)

    def test_format_and_identity(self):
        text = C.chain_file(self.segs, [self.T.n], len(self.out_codes), ["grch37"], "grch38")
        chains = parse_chains(text)
        self.assertEqual(len(chains), 3)                       # main line, the duplicate, the moved block
        for c in chains:
            self.assertEqual((c["t"], c["q"], c["tstrand"], c["qstrand"]), ("grch37", "grch38", "+", "+"))
            self.assertEqual((c["tsize"], c["qsize"]), (self.T.n, len(self.out_codes)))
            self.assertEqual(c["score"], sum(b[2] for b in c["blocks"]))
            for t0, q0, size in c["blocks"]:
                self.assertEqual(self.codes[t0:t0 + size], self.out_codes[q0:q0 + size])
        self.assertEqual(sorted(c["id"] for c in chains), [1, 2, 3])
        copied = sum(p.end - p.start for p in self.pieces if isinstance(p, S.Ref))
        self.assertEqual(sum(b[2] for c in chains for b in c["blocks"]), copied)

    def test_lift_matches_certified_lift(self):
        chains = parse_chains(C.chain_file(self.segs, [self.T.n], len(self.out_codes)))
        rng = random.Random(5)
        ivs = []
        for _ in range(2000):
            a = rng.randrange(self.T.n)
            ivs.append((a, min(self.T.n, a + rng.choice([1, 10, 100, 1000, 30000]))))
        ivs += [(39990, 40030), (60000, 75000), (119990, 120010), (0, 0), (300000, 300000)]
        want = C.lift(self.segs, ivs, 0, True)
        for (a, b), imgs in zip(ivs, want):
            got = sorted({(q0 + a - t0, q0 + b - t0) for c in chains for t0, q0, size in c["blocks"]
                          if t0 <= a and b <= t0 + size and (a < b or size)})
            self.assertEqual(got, sorted(imgs), (a, b))

    def test_service_cli_and_names(self):
        res = verify_certificate(self.cert, chain=True, names=["old", "new"])
        self.assertTrue(res["valid"], res.get("error"))
        self.assertIn("#output new " + res["output"], res["chain"])
        self.assertEqual(len(parse_chains(res["chain"])), 3)
        raw = "0x" + BIN.encode_certificate_compact(self.cert).hex()
        self.assertEqual(verify_certificate(raw, chain=True, names=["old", "new"])["chain"], res["chain"])
        bad = verify_certificate(self.cert, chain=True, names=["old chr", "new"])
        self.assertFalse(bad["valid"])
        self.assertFalse(verify_certificate(self.cert, chain=True, names=["only"])["valid"])
        from gl1seq import cli
        with tempfile.TemporaryDirectory() as d:
            cf, chain = os.path.join(d, "c.gsq"), os.path.join(d, "map.chain")
            with open(cf, "wb") as f:
                f.write(BIN.encode_certificate_compact(self.cert))
            import contextlib
            import io
            buf = io.StringIO()
            with contextlib.redirect_stdout(buf):
                rc = cli.run(["--json", "verify", cf, "--chain", chain, "--names", "old,new"])
            self.assertEqual(rc, 0, buf.getvalue())
            self.assertEqual(json.loads(buf.getvalue())["chain_file"], chain)
            with open(chain) as f:
                self.assertEqual(f.read(), res["chain"])
        from gl1seq import mcp
        with tempfile.TemporaryDirectory() as d:
            from gl1seq.api import Service
            tools = {t["name"]: t for t in mcp.make_tools(Service(os.path.join(d, "repo")))}
            props = tools["gsq_verify_certificate"]["inputSchema"]["properties"]
            self.assertIn("chain", props)
            self.assertIn("names", props)
            out = tools["gsq_verify_certificate"]["fn"]({"certificate": raw, "chain": True, "names": ["old", "new"]})
            self.assertEqual(out["chain"], res["chain"])


if __name__ == "__main__":
    unittest.main()
