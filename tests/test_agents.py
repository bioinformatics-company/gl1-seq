"""Agent interfaces: the gsq CLI, the MCP server over stdio, and on-chain upload plans."""
import io
import json
import os
import random
import shutil
import subprocess
import sys
import tempfile
import unittest
from contextlib import redirect_stdout

HERE = os.path.dirname(__file__)
ROOT = os.path.join(HERE, "..")
sys.path.insert(0, ROOT)
sys.path.insert(0, HERE)

from gl1seq import alphabet as A  # noqa: E402
from gl1seq import chain  # noqa: E402
from gl1seq import tree as T  # noqa: E402
from gl1seq.cli import run  # noqa: E402

R = random.Random(3)


def gsq(repo, *args):
    buf = io.StringIO()
    with redirect_stdout(buf):
        code = run(["--repo", repo, "--json", *args])
    out = buf.getvalue().strip()
    try:
        return code, json.loads(out)
    except json.JSONDecodeError:
        return code, out


class TestCLI(unittest.TestCase):
    def setUp(self):
        self.dir = tempfile.mkdtemp()
        self.repo = os.path.join(self.dir, "repo")
        self.fa = os.path.join(self.dir, "g.fa")
        self.a = "".join(R.choice("ACGT") for _ in range(30000))
        self.b = "".join(R.choice("ACGT") for _ in range(12000))
        with open(self.fa, "w") as f:
            f.write(">chr1 test\n" + self.a[:50].lower() + self.a[50:] + "\n>chr2\n" + self.b + "\n")

    def tearDown(self):
        shutil.rmtree(self.dir)

    def test_git_like_session(self):
        code, r = gsq(self.repo, "add", self.fa, "-m", "release 1", "--meta", "source=test")
        self.assertEqual(code, 0, r)
        c1 = r["commit"]
        code, r = gsq(self.repo, "cat", "main:chr1", "--start", "40", "--end", "60")
        self.assertEqual(r["sequence"], self.a[40:50].lower() + self.a[50:60])
        code, r = gsq(self.repo, "edit", "main", "--member", "chr2", "--at", "100", "--del", "1", "--ins", "GG",
                      "-m", "agent edit", "--meta", "agent=unit")
        self.assertEqual(code, 0, r)
        code, log = gsq(self.repo, "log")
        self.assertEqual([c["message"] for c in log["commits"]], ["agent edit", "release 1"])
        self.assertEqual(log["commits"][0]["meta"]["agent"], "unit")
        code, d = gsq(self.repo, "diff", "main~1", "main")
        self.assertEqual([x["name"] for x in d["changed"]], ["chr2"])
        self.assertEqual(d["changed"][0]["inserted"] - d["changed"][0]["deleted"], 1)
        proof_file = os.path.join(self.dir, "p.json")
        code, r = gsq(self.repo, "prove", "main:chr1", "1000", "1100", "-o", proof_file)
        code, v = gsq(self.repo, "verify", proof_file)
        self.assertTrue(v["valid"])
        self.assertEqual(v["sequence"], self.a[1000:1100])
        code, r = gsq(self.repo, "derive", "translate", "main:chr1", "--frame", "2")
        self.assertEqual(r["profile"], A.PROTEIN)
        code, r = gsq(self.repo, "liftover", "main~1:chr2", "main:chr2", "0-50", "200-300", "90-110")
        self.assertEqual(r["intervals"][:2], [[0, 50], [201, 301]])
        self.assertIsNone(r["intervals"][2])
        code, r = gsq(self.repo, "alias", "main:chr2")
        self.assertTrue(r["refget"].startswith("SQ."))
        code, r = gsq(self.repo, "find", r["refget"])
        self.assertEqual(len(r["matches"]), 1)
        # blame: the edited bases belong to the agent's commit, the rest to the release
        code, r = gsq(self.repo, "blame", "main:chr2", "--start", "90", "--end", "110")
        self.assertEqual(code, 0, r)
        by = {c["commit"]: c for c in r["commits"]}
        agent = [s for s in r["segments"] if by[s["commit"]]["message"] == "agent edit"]
        self.assertTrue(agent and all(99 <= s["start"] and s["end"] <= 103 for s in agent))
        self.assertEqual(by[agent[0]["commit"]]["meta"]["agent"], "unit")
        self.assertEqual((r["segments"][0]["start"], r["segments"][-1]["end"]), (90, 110))
        # motif search on both strands
        probe = self.a[5000:5016]
        code, r = gsq(self.repo, "search", "main:chr1", probe)
        self.assertIn({"pos": 5000, "end": 5016, "strand": "+"}, r["hits"])
        # compare-and-swap: a stale writer is refused
        code, r = gsq(self.repo, "branch", "main", c1, "--expected", c1)
        self.assertEqual(code, 2)
        self.assertIn("moved", r["message"])
        code, r = gsq(self.repo, "chain-plan", "main:chr1")
        self.assertGreater(r["transactions"], 1)

    def test_errors_are_json(self):
        code, r = gsq(self.repo, "cat", "nonexistent")
        self.assertEqual(code, 2)
        self.assertEqual(r["error"], "RepoError")


class TestMCP(unittest.TestCase):
    def test_stdio_session(self):
        d = tempfile.mkdtemp()
        try:
            env = dict(os.environ, GSQ_REPO=os.path.join(d, "repo"), PYTHONPATH=ROOT)
            p = subprocess.Popen([sys.executable, "-m", "gl1seq", "mcp"], stdin=subprocess.PIPE, stdout=subprocess.PIPE,
                                 stderr=subprocess.PIPE, env=env, text=True, cwd=d)
            seq = "".join(R.choice("ACGT") for _ in range(5000))

            def rpc(i, method, params=None):
                p.stdin.write(json.dumps({"jsonrpc": "2.0", "id": i, "method": method, "params": params or {}}) + "\n")
                p.stdin.flush()
                return json.loads(p.stdout.readline())

            init = rpc(1, "initialize", {"protocolVersion": "2025-06-18", "capabilities": {},
                                         "clientInfo": {"name": "test", "version": "0"}})
            self.assertEqual(init["result"]["serverInfo"]["name"], "gl1seq")
            p.stdin.write(json.dumps({"jsonrpc": "2.0", "method": "notifications/initialized"}) + "\n")
            tools = rpc(2, "tools/list")["result"]["tools"]
            names = {t["name"] for t in tools}
            self.assertTrue({"gsq_add", "gsq_get", "gsq_prove", "gsq_verify_proof", "gsq_merge"} <= names)
            add = rpc(3, "tools/call", {"name": "gsq_add", "arguments": {"sequence": seq, "message": "first"}})
            sid = add["result"]["structuredContent"]["id"]
            got = rpc(4, "tools/call", {"name": "gsq_get", "arguments": {"ref": sid, "start": 10, "end": 30, "proof": True}})
            sc = got["result"]["structuredContent"]
            self.assertEqual(sc["sequence"], seq[10:30])
            ver = rpc(5, "tools/call", {"name": "gsq_verify_proof", "arguments": {"proof": sc["proof"]}})
            self.assertTrue(ver["result"]["structuredContent"]["valid"])
            ed = rpc(6, "tools/call", {"name": "gsq_edit", "arguments": {"ref": "main", "edits": [{"pos": 5, "del": 2, "ins": "T"}],
                                                                           "message": "edit by agent", "meta": {"agent": "mcp-test"}}})
            self.assertFalse(ed["result"]["isError"], ed)
            log = rpc(7, "tools/call", {"name": "gsq_log", "arguments": {}})
            self.assertEqual([c["message"] for c in log["result"]["structuredContent"]["commits"]], ["edit by agent", "first"])
            ed2 = rpc(12, "tools/call", {"name": "gsq_edit", "arguments": {"ref": "main", "edits": [{"pos": 50, "ins": "GATTACAGATTACA"}],
                                                                            "message": "insert by agent", "meta": {"agent": "mcp-test"}}})
            self.assertFalse(ed2["result"]["isError"], ed2)
            bl = rpc(10, "tools/call", {"name": "gsq_blame", "arguments": {"ref": "main", "start": 40, "end": 80}})
            sc = bl["result"]["structuredContent"]
            mine = [s for s in sc["segments"] if s["commit"] in {c["commit"] for c in sc["commits"] if (c["meta"] or {}).get("agent") == "mcp-test"}]
            self.assertEqual(sum(s["end"] - s["start"] for s in mine), 14)
            se = rpc(11, "tools/call", {"name": "gsq_search", "arguments": {"ref": "main", "pattern": seq[100:120]}})
            self.assertTrue(any(h["pos"] == 99 + 14 for h in se["result"]["structuredContent"]["hits"]), se)
            bad = rpc(8, "tools/call", {"name": "gsq_get", "arguments": {"ref": "nope"}})
            self.assertTrue(bad["result"]["isError"])
            self.assertEqual(rpc(9, "ping")["result"], {})
            p.stdin.close()
            p.wait(timeout=30)
            p.stdout.close()
            p.stderr.close()
        finally:
            shutil.rmtree(d)


class TestChainPlan(unittest.TestCase):
    def test_plan_executes_on_evm(self):
        from evmtools import ME, deploy
        from test_evm_store import deploy_with
        codec = deploy(os.path.join(ROOT, "contracts", "GsqCodec.vy"))
        store = deploy_with(codec.evm, "GsqStore.vy", ["address"], [codec.addr])
        codes, _ = A.normalize("".join(R.choice("ACGT") for _ in range(600000)), A.DNA)
        t = T.build(codes, A.DNA)
        plan = chain.plan_tree(t, max_tx_bytes=200_000, max_tx_gas=300_000_000)
        used = 0
        for c in plan.calls:
            codec.evm.message_call(ME, store.addr, calldata=c.calldata, gas=2_000_000_000)
            res = codec.evm.result
            self.assertTrue(res.is_success, c.fn)
            used += res.gas_used
            self.assertLess(res.gas_used, 300_000_000)
        self.assertEqual(store.call("sequences", t.id)[2], t.top)
        est = plan.summary()["gas_estimate"]
        self.assertLess(abs(est - used) / used, 0.35, (est, used))

    def test_abi_encoding_matches_eth_abi(self):
        try:
            import eth_abi
        except ImportError:
            self.skipTest("needs eth-abi: pip install -e '.[evm]'")
        for _ in range(100):
            items = [R.randbytes(R.randrange(0, 300)) for _ in range(R.randrange(0, 30))]
            self.assertEqual(chain.abi_bytes_array(items), eth_abi.encode(["bytes[]"], [items]))

    def test_push_through_json_rpc(self):
        """push() against a minimal JSON-RPC node that executes transactions in revm."""
        from evmtools import ME, deploy
        from test_evm_store import deploy_with
        codec = deploy(os.path.join(ROOT, "contracts", "GsqCodec.vy"))
        store = deploy_with(codec.evm, "GsqStore.vy", ["address"], [codec.addr])
        evm, receipts, sent = codec.evm, {}, []

        def rpc(method, *params):
            if method == "eth_chainId":
                return hex(29)
            if method == "eth_getTransactionCount":
                return "0x0"
            if method == "eth_gasPrice":
                return "0x1"
            if method == "eth_getBlockByNumber":
                return {"gasLimit": hex(1_000_000_000)}
            if method == "eth_sendTransaction":
                tx = params[0]
                sent.append(tx)
                evm.message_call(tx["from"], tx["to"], calldata=bytes.fromhex(tx["data"][2:]), gas=int(tx["gas"], 16))
                h = "0x%064x" % len(sent)
                receipts[h] = {"status": "0x1" if evm.result.is_success else "0x0"}
                return h
            if method == "eth_getTransactionReceipt":
                return receipts.get(params[0])
            raise AssertionError(method)

        codes, _ = A.normalize("".join(R.choice("ACGT") for _ in range(200000)), A.DNA)
        t = T.build(codes, A.DNA)
        plan = chain.plan_tree(t)
        hashes = chain.push(plan, rpc, store.addr, ME, log=lambda *_: None)
        self.assertEqual(len(hashes), len(plan.calls))
        self.assertEqual([int(tx["nonce"], 16) for tx in sent], list(range(len(sent))))
        self.assertTrue(all(int(tx["gas"], 16) <= 1_000_000_000 for tx in sent))
        self.assertEqual(store.call("sequences", t.id)[2], t.top)
        chain.push(plan, rpc, store.addr, ME, log=lambda *_: None)      # resending is harmless
        self.assertEqual(store.call("sequences", t.id)[2], t.top)


if __name__ == "__main__":
    unittest.main(verbosity=1)
