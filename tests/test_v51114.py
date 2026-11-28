"""5.11.14: genome/deploy.py push in transactions that the endpoint takes, through an endpoint that fails.

GenesisL1's JSON-RPC endpoint refused the chr21 pilot's first transaction, a whole plan call, with
HTTP 413. A push now sends each call's objects in transactions of at most --max-tx-bytes of call data,
and when the endpoint (HTTP 413), the mempool (tx too large) or a fee cap refuses one, splits it and
lowers the limit to three quarters of it; an endpoint that fails for a moment is asked again (a signed transaction as the
same bytes, which the chain takes once at most); a push waits for the account's pending transactions
and holds a lock on its folder; verify reads the data contracts' code in parallel. The test node
(tests/genome_rpc.py) refuses and fails as real ones do. Needs pyrevm and eth-account.
"""
import fcntl
import importlib.util
import io
import json
import os
import random
import re
import shutil
import subprocess
import sys
import tempfile
import unittest
from contextlib import redirect_stdout

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)
sys.path.insert(0, HERE)

try:
    import pyrevm  # noqa: F401
    import eth_account  # noqa: F401
except ImportError:  # pragma: no cover
    raise unittest.SkipTest("the push tests need pyrevm and eth-account")

from pyrevm import AccountInfo                                 # noqa: E402

from genome_data import synthetic                              # noqa: E402
from genome_rpc import Node, serve                             # noqa: E402
from gl1seq.genome import onchain as OC                        # noqa: E402
from gl1seq.genome.pack import Pack                            # noqa: E402
from gl1seq.genome.prepare import prepare                      # noqa: E402

spec = importlib.util.spec_from_file_location("gsq_genome_deploy_51114", os.path.join(ROOT, "genome", "deploy.py"))
D = importlib.util.module_from_spec(spec)
spec.loader.exec_module(D)

KEY = "0x" + "11" * 32


def run(argv):
    """deploy.py's main: (exit code, or the SystemExit that stopped it; what it printed)."""
    buf = io.StringIO()
    with redirect_stdout(buf):
        try:
            code = D.main(argv)
        except SystemExit as e:
            code = e
    return code, buf.getvalue()


class Chunks(unittest.TestCase):
    def test_chunk_counts(self):
        """Each transaction's call data is what chunk_counts predicts and fits the limit (one object alone
        when it does not); the objects keep their order and each goes once; a chunk takes as many as fit."""
        R = random.Random(51114)
        for _ in range(300):
            sizes = [R.choice([43, 83, 123, 455, 923, 2563, 3791, 12418, 16389, R.randint(1, 17000)]) for _ in range(R.randint(1, 50))]
            limit = R.choice([1, 100, 5_000, 20_000, 40_000, 384_000, 900_000])
            counts = D.chunk_counts(sizes, limit)
            self.assertEqual(sum(counts), len(sizes))
            i = 0
            for c in counts:
                self.assertGreaterEqual(c, 1)
                part = sizes[i:i + c]
                n = len(OC.calldata(OC.SIG["putLeaves"], [bytes([1]) * x for x in part]))
                self.assertEqual(n, 68 + sum(64 + (x + 31) // 32 * 32 for x in part))
                self.assertTrue(n <= limit or c == 1, (n, limit, c))
                if i + c < len(sizes):                         # the next object would not have fitted
                    self.assertGreater(n + 64 + (sizes[i + c] + 31) // 32 * 32, limit)
                i += c

    def test_retries_are_said_at_most_every_30_s(self):
        D.NOTES.update(last=0.0, quiet=0)
        buf = io.StringIO()
        with redirect_stdout(buf):
            for i in range(5):
                D.note("     the endpoint did not answer eth_getCode (HTTP Error 429: Too Many Requests); asking again in 2 s")
            D.NOTES["last"] -= 31
            D.note("     the endpoint did not answer eth_getCode (HTTP Error 429: Too Many Requests); asking again in 2 s")
        lines = buf.getvalue().splitlines()
        self.assertEqual(len(lines), 2)
        self.assertTrue(lines[1].endswith("; 4 more reads were asked again since the last such line"), lines[1])

    def test_errors_are_told_apart(self):
        import urllib.error
        e413 = urllib.error.HTTPError("http://x", 413, "Request Entity Too Large", {}, None)
        with self.assertRaises(D.TooLarge):
            D.size_refusal(e413)
        for m in ("tx too large. Max size is 1048576, but got 1048577", "tx size is too big: 2000000, max: 1048576",
                  "tx fee (6.00 ether) exceeds the configured cap (1.00 ether)", "tx gas (2000000000) exceeds block gas limit (1000000000)",
                  "gas wanted 2000000000 is greater than max gas 1000000000", "oversized data"):
            with self.assertRaises(D.TooLarge, msg=m):
                D.size_refusal(RuntimeError("eth_sendRawTransaction: {'code': -32000, 'message': '%s'}" % m))
        for m in ("insufficient funds for gas * price + value", "execution reverted", "invalid nonce; got 3, expected 4: invalid sequence"):
            D.size_refusal(RuntimeError(m))                    # not a refusal for size: nothing raised
        self.assertTrue(D.transient(urllib.error.HTTPError("http://x", 502, "Bad Gateway", {}, None)))
        self.assertTrue(D.transient(urllib.error.HTTPError("http://x", 429, "Too Many Requests", {}, None)))
        self.assertFalse(D.transient(e413))
        self.assertTrue(D.transient(urllib.error.URLError(ConnectionResetError(104, "Connection reset by peer"))))
        self.assertTrue(D.transient(TimeoutError("timed out")))
        self.assertTrue(D.transient(RuntimeError("eth_sendRawTransaction: mempool is full")))
        self.assertFalse(D.transient(RuntimeError("eth_call: execution reverted")))
        self.assertTrue(D.KNOWN_TX.search("tx already in mempool") and D.KNOWN_TX.search("tx already exists in cache"))
        self.assertTrue(D.NONCE_USED.search("invalid nonce; got 3, expected 4: invalid sequence"))


class Push(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        from eth_account import Account
        cls.tmp = tempfile.mkdtemp(prefix="gsq-v51114-")
        cls.addr = Account.from_key(KEY).address
        cls.key = os.path.join(cls.tmp, "owner.key")
        with open(cls.key, "w") as f:
            f.write(KEY + "\n")
        synthetic(cls.tmp)
        vcf = os.path.join(cls.tmp, "g.vcf")
        cls.out = os.path.join(cls.tmp, "out")
        prepare(os.path.join(cls.tmp, "ref.fa"), cls.out, "Synthetic", [{"name": "A", "vcf": [vcf]}, {"name": "B", "vcf": [vcf]}],
                log=lambda *a: None, deployer=bytes.fromhex(cls.addr[2:]))
        pack = Pack(os.path.join(cls.out, "genome.gsqpack"))
        cls.objects = len(pack)
        pack.close()

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.tmp, ignore_errors=True)

    def setUp(self):
        self.saved = D.RETRY_SLEEPS, D.POLL
        D.RETRY_SLEEPS, D.POLL = (0,) * 9, 0.01
        D.NOTES.update(last=0.0, quiet=0)
        for f in ("push.log", "push.lock"):
            if os.path.exists(os.path.join(self.out, f)):
                os.remove(os.path.join(self.out, f))

    def tearDown(self):
        D.RETRY_SLEEPS, D.POLL = self.saved

    def chain(self):
        """A new test chain with the contracts deployed (signed with the key, as on GenesisL1)."""
        node = Node([])
        node.base_fee = 50 * 10 ** 9
        srv, url = serve(node)
        self.addCleanup(srv.server_close)
        self.addCleanup(srv.shutdown)
        code, out = run(["deploy", "--rpc", url, "--from", self.addr, "--key-file", self.key, "--gas-price-gwei", "50", "--yes"])
        self.assertEqual(code, 0, out)
        a = json.loads(out[out.index("{"):])
        node.calls, node.largest_body = {}, 0
        return node, url, a["store"], a["registry"]

    def push(self, url, store, registry, *more):
        return run(["push", "--rpc", url, "--from", self.addr, "--key-file", self.key, "--gas-price-gwei", "50", "--yes",
                    "--out", self.out, "--store", store, "--registry", registry] + list(more))

    def verified(self, url, store, registry, *more):
        code, out = run(["verify", "--rpc", url, "--out", self.out, "--store", store, "--registry", registry, "--codes", "all"] + list(more))
        self.assertEqual(code, 0, out)
        self.assertIn("the chain holds the pack", out)

    def log(self):
        with open(os.path.join(self.out, "push.log")) as f:
            return [json.loads(x) for x in f]

    def objects_sent(self):
        return sum(x["objects"] for x in self.log() if "objects" in x)

    # ------------------------------------------------------------------ refusals for size
    def test_http_413_splits_until_taken(self):
        """GenesisL1's answer to the pilot's first transaction: the transaction split, the limit lowered."""
        node, url, store, registry = self.chain()
        node.max_body = 60_000                   # 40 kB of call data travel as 80 kB of hex, 30 kB as 60 kB: refused
        code, out = self.push(url, store, registry, "--max-tx-bytes", "40000")
        self.assertEqual(code, 0, out)
        self.assertIn("bytes of call data refused (HTTP 413 from the endpoint); from now on at most", out)
        self.assertLessEqual(node.largest_body, 60_000)
        self.assertEqual(self.objects_sent(), self.objects)                 # every object once
        self.assertEqual(node.sent - 2, len(self.log()))                     # no transaction twice (2: the deployment)
        self.assertTrue(all(2 * x["bytes"] < 60_000 for x in self.log() if "bytes" in x))  # all sent after the refusal
        refused = [int(m.group(1).replace(",", "")) for m in re.finditer(r"     ([\d,]+) bytes of call data refused \(HTTP 413", out)]
        limits = [int(m.group(1).replace(",", "")) for m in re.finditer(r"from now on at most ([\d,]+) bytes a transaction", out)]
        self.assertTrue(refused and len(refused) == len(limits), out)
        self.assertEqual(limits, [r * 3 // 4 for r in refused])                      # three quarters of each refused
        self.assertTrue(all(x["bytes"] <= limits[-1] for x in self.log() if "bytes" in x))
        self.verified(url, store, registry)

    def test_mempool_and_fee_cap_refusals(self):
        node, url, store, registry = self.chain()
        node.max_tx_bytes = 25_000               # CometBFT: "tx too large. Max size is ..."
        code, out = self.push(url, store, registry, "--max-tx-bytes", "40000")
        self.assertEqual(code, 0, out)
        self.assertIn("refused (eth_sendRawTransaction: {'code': -32000, 'message': 'tx too large. Max size is 25000", out)
        self.assertEqual(self.objects_sent(), self.objects)
        self.verified(url, store, registry)
        node, url, store, registry = self.chain()
        os.remove(os.path.join(self.out, "push.log"))
        node.fee_cap = 5 * 10 ** 17              # 0.5 L1: Ethermint's txfee-cap, if an endpoint applied it to raw transactions
        code, out = self.push(url, store, registry, "--max-tx-bytes", "40000")
        self.assertEqual(code, 0, out)
        self.assertIn("exceeds the configured cap (0.50 ether)", out)
        self.assertEqual(self.objects_sent(), self.objects)
        self.verified(url, store, registry)

    def test_an_object_too_large_alone_stops(self):
        node, url, store, registry = self.chain()
        node.max_body = 6_000                    # less than the largest leaf (3,791 bytes) as hex
        code, out = self.push(url, store, registry)
        self.assertIsInstance(code, SystemExit)
        self.assertIn("one object (3,", str(code))
        self.assertIn("use an endpoint that takes it (--rpc)", str(code))
        self.assertLessEqual(node.largest_body, 6_000)
        # the smaller leaves before it went one or a few at a time; the large one was not sent
        pack = Pack(os.path.join(self.out, "genome.gsqpack"))
        big = [i for i, (_, ln, _, _) in pack.index.items() if ln > 2_900]
        pack.close()
        words = D._stored(D.PatientRpc(url), store, big)
        self.assertIn(0, words)

    # ------------------------------------------------------------------ an endpoint that fails for a moment
    def test_an_endpoint_failing_for_a_moment(self):
        for mined_answer in ("mempool", "nonce"):
            with self.subTest(mined_answer=mined_answer):
                node, url, store, registry = self.chain()
                if os.path.exists(os.path.join(self.out, "push.log")):
                    os.remove(os.path.join(self.out, "push.log"))
                node.mined_answer = mined_answer
                D.NOTES.update(last=0.0, quiet=0)
                node.faults = {("eth_sendRawTransaction", 1): "after",      # taken, its answer lost: sent again, known
                               ("eth_sendRawTransaction", 3): "before",     # lost before the node: sent again, taken
                               ("eth_getTransactionReceipt", 2): "before",
                               ("eth_call", 3): "before",
                               ("eth_getTransactionCount", 4): "after",
                               ("eth_getBlockByNumber", 2): "before"}
                code, out = self.push(url, store, registry, "--max-tx-bytes", "20000")
                self.assertEqual(code, 0, out)
                self.assertIn("the same transaction again in 0 s (it is taken once at most)", out)
                # reads asked again: the first said, the others within 30 s counted (none of the four reads failed for good)
                self.assertRegex(out, r"the endpoint did not answer eth_\w+ \(HTTP Error 502: Bad Gateway\); asking again in 0 s")
                self.assertEqual(self.objects_sent(), self.objects)
                self.assertEqual(node.sent - 2, len(self.log()))             # no transaction twice
                self.verified(url, store, registry)

    def test_an_endpoint_down_stops_and_the_next_push_goes_on(self):
        node, url, store, registry = self.chain()
        node.faults = {("eth_getTransactionReceipt", n): "before" for n in range(1, 11)}   # ten tries: all fail
        code, out = self.push(url, store, registry, "--max-tx-bytes", "20000")
        self.assertIsInstance(code, SystemExit)
        self.assertIn("the endpoint has not answered for minutes", str(code))
        self.assertEqual(node.sent, 3)                                       # the first transaction, mined
        node.faults = {}
        code, out = self.push(url, store, registry, "--max-tx-bytes", "20000")
        self.assertEqual(code, 0, out)
        self.assertEqual(node.sent - 2, len(self.log()) + 1)                 # nothing twice: the first one's objects left out
        self.verified(url, store, registry)

    def test_waits_for_pending_transactions(self):
        class Stub:
            def __init__(self):
                self.asked = 0

            def __call__(self, method, *params):
                if method == "eth_chainId":
                    return "0x1d"
                if method == "eth_getBlockByNumber":
                    return {"number": "0x10", "gasLimit": hex(10 ** 9)}
                if method == "eth_getTransactionCount":
                    self.asked += 1
                    return hex(5) if params[1] == "latest" else hex(7 if self.asked < 6 else 5)
                raise AssertionError(method)
        stub = Stub()
        s = D.Sender(stub, "0x" + "22" * 20)
        buf = io.StringIO()
        with redirect_stdout(buf):
            s.wait_pending()
        self.assertIn("2 transaction(s) of 0x%s pending: waiting until they are mined" % ("22" * 20), buf.getvalue())
        self.assertEqual(stub.asked, 6)

    def test_one_push_of_a_folder_at_a_time(self):
        node, url, store, registry = self.chain()
        with open(os.path.join(self.out, "push.lock"), "a") as f:
            fcntl.flock(f, fcntl.LOCK_EX | fcntl.LOCK_NB)
            code, out = self.push(url, store, registry)
        self.assertIsInstance(code, SystemExit)
        self.assertIn("another push of %s is running" % self.out, str(code))
        self.assertEqual(node.sent, 2)

    def test_the_confirmation_counts_the_transactions(self):
        node, url, store, registry = self.chain()
        code, out = self.push(url, store, registry, "--max-tx-bytes", "20000")
        self.assertEqual(code, 0, out)
        m = re.search(r"in about (\d+) transactions of at most 20,000 bytes of call data each \(smaller if the endpoint refuses "
                      r"one\); one a block, about \d+ minutes at 2\.0 s a block\.", out)
        self.assertTrue(m, out)
        self.assertEqual(int(m.group(1)), node.sent - 2)
        self.assertEqual(len([x for x in self.log() if x["fn"] == "putLeaves"]), 3)       # 53 kB of leaves in three
        # nothing left to send: a second push sends nothing
        code, out = self.push(url, store, registry)
        self.assertEqual(code, 0, out)
        self.assertEqual(int(m.group(1)), node.sent - 2)

    # ------------------------------------------------------------------ verify
    def test_verify_reads_codes_in_parallel_and_finds_a_wrong_one(self):
        node, url, store, registry = self.chain()
        code, out = self.push(url, store, registry)
        self.assertEqual(code, 0, out)
        self.verified(url, store, registry, "--jobs", "4")
        pack = Pack(os.path.join(self.out, "genome.gsqpack"))
        oid = sorted(pack.index)[7]
        addr = "0x" + OC.create2_address(bytes.fromhex(store[2:]), oid, OC.init_code(pack.get(oid))).hex()
        pack.close()
        with node.lock:
            node.evm.insert_account_info(addr, AccountInfo(code=b"\x00\x01\x02"))
        code, out = run(["verify", "--rpc", url, "--out", self.out, "--store", store, "--registry", registry, "--codes", "all", "--jobs", "4"])
        self.assertEqual(code, 1, out)
        self.assertIn("object %s: the data contract's code is not the object" % oid.hex(), out)
        self.assertIn("1 differences", out)


class Rehearsal(unittest.TestCase):
    def test_pilot_rehearsal_stage(self):
        """genome/pilot_chr21.sh rehearse: the whole write on a local test chain whose endpoint refuses requests
        over 512 KiB, as GenesisL1's refused 5.11.13's first transaction, then read back."""
        if subprocess.run(["python3", "-I", "-c", "import pyrevm, eth_account"], capture_output=True).returncode != 0:
            self.skipTest("python3 on PATH lacks pyrevm")
        with tempfile.TemporaryDirectory() as w:
            synthetic(w)
            vcf = os.path.join(w, "g.vcf")
            prepare(os.path.join(w, "ref.fa"), os.path.join(w, "pack"), "Synthetic", [{"name": "A", "vcf": [vcf]}], log=lambda *a: None)
            r = subprocess.run(["bash", os.path.join(ROOT, "genome", "pilot_chr21.sh"), "rehearse"], capture_output=True, text=True,
                               env=dict(os.environ, W=w))
            self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
            self.assertIn("the chain holds the pack", r.stdout)
            self.assertIn("sent this run:", r.stdout)
            self.assertFalse(os.path.exists(os.path.join(w, "pack", "push.log")))          # the rehearsal leaves no log


if __name__ == "__main__":
    unittest.main()
