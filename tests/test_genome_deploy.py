"""genome/deploy.py over JSON-RPC, end to end, on a revm node (tests/genome_rpc.py).

Deploys the shipped contracts (contracts/build/GenomeContracts.json, which must be what solc makes of
the sources when solc is at hand), pushes half of a prepared plan, stops, pushes the whole plan again
(what is already on chain is left out), and verifies the chain against the pack: every object's word
and data contract code, the registered sequences and the registry's entries. Needs pyrevm.
"""
import io
import json
import os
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
except ImportError:  # pragma: no cover
    raise unittest.SkipTest("the deployment test needs pyrevm")

import importlib.util                                         # noqa: E402

from genome_data import synthetic                            # noqa: E402
from genome_rpc import Node, serve                           # noqa: E402
from gl1seq.genome.prepare import prepare                    # noqa: E402

spec = importlib.util.spec_from_file_location("gsq_genome_deploy", os.path.join(ROOT, "genome", "deploy.py"))
D = importlib.util.module_from_spec(spec)
spec.loader.exec_module(D)

ME = "0x" + "10" + "00" * 18 + "01"


def run(argv):
    buf = io.StringIO()
    with redirect_stdout(buf):
        code = D.main(argv)
    return code, buf.getvalue()


class Deploy(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.mkdtemp(prefix="gsq-genome-deploy-")
        synthetic(cls.tmp)
        vcf = os.path.join(cls.tmp, "g.vcf")
        cls.out = os.path.join(cls.tmp, "out")
        prepare(os.path.join(cls.tmp, "ref.fa"), cls.out, "Synthetic", [{"name": "A", "vcf": [vcf]}, {"name": "B", "vcf": [vcf]}],
                log=lambda *a: None, max_tx_bytes=40_000)        # small transactions: many calls
        cls.node = Node([ME])
        cls.srv, cls.url = serve(cls.node)

    @classmethod
    def tearDownClass(cls):
        cls.srv.shutdown()
        cls.srv.server_close()
        shutil.rmtree(cls.tmp, ignore_errors=True)

    def test_artifact_matches_sources(self):
        solc = os.environ.get("GSQ_SOLC") or shutil.which("solc")
        if not solc:
            self.skipTest("solc not at hand (GSQ_SOLC)")
        r = subprocess.run([sys.executable, "-I", os.path.join(ROOT, "genome", "contracts", "compile.py"), "--solc", solc, "--check"],
                           capture_output=True, text=True)
        self.assertEqual(r.returncode, 0, r.stdout + r.stderr)

    def test_deploy_push_resume_verify(self):
        code, out = run(["deploy", "--rpc", self.url, "--from", ME, "--yes"])
        self.assertEqual(code, 0)
        addr = json.loads(out[out.index("{"):])
        store, registry = addr["store"], addr["registry"]
        # an interrupted push: half of the plan
        plan = os.path.join(self.out, "plan.jsonl")
        with open(plan) as f:
            lines = f.readlines()
        half = os.path.join(self.tmp, "half")
        os.makedirs(half, exist_ok=True)
        os.symlink(os.path.join(self.out, "genome.gsqpack"), os.path.join(half, "genome.gsqpack"))
        with open(os.path.join(half, "plan.jsonl"), "w") as f:
            f.writelines(lines[:len(lines) // 2])
        code, out1 = run(["push", "--rpc", self.url, "--from", ME, "--yes", "--out", half, "--store", store, "--registry", registry])
        self.assertEqual(code, 0, out1)
        sent_before = self.node.sent
        code, out2 = run(["push", "--rpc", self.url, "--from", ME, "--yes", "--out", self.out, "--store", store, "--registry", registry])
        self.assertEqual(code, 0, out2)
        self.assertIn("already stored", out2)
        self.assertEqual(self.node.sent - sent_before, len(lines) - len(lines) // 2)   # only what was missing
        code, out3 = run(["verify", "--rpc", self.url, "--out", self.out, "--store", store, "--registry", registry, "--codes", "all"])
        self.assertEqual(code, 0, out3)
        self.assertIn("the chain holds the pack", out3)
        # a third push sends nothing
        before = self.node.sent
        code, out4 = run(["push", "--rpc", self.url, "--from", ME, "--yes", "--out", self.out, "--store", store, "--registry", registry])
        self.assertEqual(self.node.sent, before)

    def test_existing_entries(self):
        """An assembly the registry holds with other layers gets the pack's (setLayers); one with another
        name stops the push; verify compares every field of every entry, status included."""
        code, out = run(["deploy", "--rpc", self.url, "--from", ME, "--yes"])
        addr = json.loads(out[out.index("{"):])
        store, registry = addr["store"], addr["registry"]
        vcf = os.path.join(self.tmp, "g.vcf")
        bare = os.path.join(self.tmp, "bare")          # the same assembly and genomes without overview layers
        prepare(os.path.join(self.tmp, "ref.fa"), bare, "Synthetic", [{"name": "A", "vcf": [vcf]}, {"name": "B", "vcf": [vcf]}],
                overview=False, log=lambda *a: None)
        code, _ = run(["push", "--rpc", self.url, "--from", ME, "--yes", "--out", bare, "--store", store, "--registry", registry])
        self.assertEqual(code, 0)
        code, out1 = run(["verify", "--rpc", self.url, "--out", self.out, "--store", store, "--registry", registry])
        self.assertEqual(code, 1)
        self.assertIn("layers_top is", out1)
        code, out2 = run(["push", "--rpc", self.url, "--from", ME, "--yes", "--out", self.out, "--store", store, "--registry", registry])
        self.assertEqual(code, 0, out2)
        self.assertIn("its layers set to the pack's", out2)
        code, out3 = run(["verify", "--rpc", self.url, "--out", self.out, "--store", store, "--registry", registry])
        self.assertEqual(code, 0, out3)
        self.assertIn("the chain holds the pack", out3)
        # another name for the same assembly: an entry's records are fixed
        renamed = os.path.join(self.tmp, "renamed")
        prepare(os.path.join(self.tmp, "ref.fa"), renamed, "Synthetic, renamed", [{"name": "A", "vcf": [vcf]}, {"name": "B", "vcf": [vcf]}],
                log=lambda *a: None)
        with self.assertRaises(SystemExit) as cm:
            run(["push", "--rpc", self.url, "--from", ME, "--yes", "--out", renamed, "--store", store, "--registry", registry])
        self.assertIn("with another name", str(cm.exception))
        # a withdrawn genome: verify reports it
        with open(os.path.join(self.out, "state.json")) as f:
            gid = json.load(f)["genomes"][0]["id"]
        s = D.Sender(D.Rpc(self.url), ME)
        s.send(registry, D.OC.calldata("setStatus(bytes32,uint8)", bytes.fromhex(gid[2:]), 1), 100_000)
        code, out4 = run(["verify", "--rpc", self.url, "--out", self.out, "--store", store, "--registry", registry])
        self.assertEqual(code, 1)
        self.assertIn("status is 1 on chain, 0 in the pack", out4)


if __name__ == "__main__":
    unittest.main()


class GasPrice(unittest.TestCase):
    """--gas-price-gwei (5.11.10): every transaction at exactly that price, nothing sent while the base
    fee is above it, and what was paid counted from the receipts."""

    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.mkdtemp(prefix="gsq-genome-price-")
        synthetic(cls.tmp)
        cls.out = os.path.join(cls.tmp, "out")
        prepare(os.path.join(cls.tmp, "ref.fa"), cls.out, "Synthetic", [{"name": "A", "vcf": [os.path.join(cls.tmp, "g.vcf")]}],
                log=lambda *a: None)
        cls.node = Node([ME])
        cls.node.base_fee = 50 * 10 ** 9
        cls.srv, cls.url = serve(cls.node)

    @classmethod
    def tearDownClass(cls):
        cls.srv.shutdown()
        cls.srv.server_close()
        shutil.rmtree(cls.tmp, ignore_errors=True)

    def test_fixed_price_cost_and_refusal(self):
        code, out = run(["deploy", "--rpc", self.url, "--from", ME, "--gas-price-gwei", "50", "--yes"])
        self.assertEqual(code, 0, out)
        self.assertIn("at 50 gwei", out)
        addr = json.loads(out[out.index("{"):])
        self.assertEqual(set(self.node.prices), {50 * 10 ** 9})
        # the deployment's measured gas is what the confirmation quotes (within 1%)
        self.assertLess(abs(addr["gas_used"] - D.DEPLOY_GAS), D.DEPLOY_GAS // 100)
        self.assertAlmostEqual(addr["paid_L1"], addr["gas_used"] * 50e9 / 1e18, places=9)
        # the base fee rises above the price: nothing is sent, and the message says how to go on
        self.node.base_fee = 56 * 10 ** 9
        before = self.node.sent
        with self.assertRaises(SystemExit) as cm:
            run(["push", "--rpc", self.url, "--from", ME, "--gas-price-gwei", "50", "--yes", "--out", self.out,
                 "--store", addr["store"], "--registry", addr["registry"]])
        self.assertIn("above --gas-price-gwei 50", str(cm.exception))
        self.assertEqual(self.node.sent, before)
        # back at 50: the push goes through at 50 gwei and reports the fees from the receipts
        self.node.base_fee = 50 * 10 ** 9
        code, out = run(["push", "--rpc", self.url, "--from", ME, "--gas-price-gwei", "50", "--yes", "--out", self.out,
                         "--store", addr["store"], "--registry", addr["registry"]])
        self.assertEqual(code, 0, out)
        self.assertIn("At 50 gwei that is about", out)
        self.assertEqual(set(self.node.prices), {50 * 10 ** 9})
        with open(os.path.join(self.out, "push.log")) as f:
            log = [json.loads(x) for x in f]
        gas = sum(x["gas_used"] for x in log)
        self.assertEqual(sum(x["paid_wei"] for x in log), gas * 50 * 10 ** 9)
        self.assertIn("sent this run: %d gas, %.4f L1 in fees" % (gas, gas * 50e9 / 1e18), out)
        code, out = run(["verify", "--rpc", self.url, "--out", self.out, "--store", addr["store"], "--registry", addr["registry"]])
        self.assertEqual(code, 0, out)

    def test_without_the_option_the_node_price(self):
        node = Node([ME])
        srv, url = serve(node)
        try:
            code, out = run(["deploy", "--rpc", url, "--from", ME, "--yes"])
            self.assertEqual(code, 0, out)
            self.assertEqual(set(node.prices), {1})             # the test node's eth_gasPrice
        finally:
            srv.shutdown()
            srv.server_close()


class SignedLocally(unittest.TestCase):
    """--key-file (as on GenesisL1, where the node manages no account): legacy transactions signed for
    chain 29 (EIP-155) at --gas-price-gwei, sent raw; the test node recovers the sender from the
    signature. Needs eth-account."""

    @classmethod
    def setUpClass(cls):
        try:
            from eth_account import Account
        except ImportError:  # pragma: no cover
            raise unittest.SkipTest("signing locally needs eth-account")
        cls.tmp = tempfile.mkdtemp(prefix="gsq-genome-signed-")
        acct = Account.from_key("0x" + "11" * 32)
        cls.addr = acct.address
        cls.key = os.path.join(cls.tmp, "owner.key")
        with open(cls.key, "w") as f:
            f.write("0x" + "11" * 32 + "\n")
        synthetic(cls.tmp)
        cls.out = os.path.join(cls.tmp, "out")
        prepare(os.path.join(cls.tmp, "ref.fa"), cls.out, "Synthetic", [{"name": "A", "vcf": [os.path.join(cls.tmp, "g.vcf")]}],
                log=lambda *a: None, deployer=bytes.fromhex(cls.addr[2:]))
        cls.node = Node([])
        cls.node.base_fee = 50 * 10 ** 9
        cls.srv, cls.url = serve(cls.node)

    @classmethod
    def tearDownClass(cls):
        cls.srv.shutdown()
        cls.srv.server_close()
        shutil.rmtree(cls.tmp, ignore_errors=True)

    def test_deploy_push_verify_signed(self):
        code, out = run(["deploy", "--rpc", self.url, "--from", self.addr, "--key-file", self.key, "--gas-price-gwei", "50", "--yes"])
        self.assertEqual(code, 0, out)
        addr = json.loads(out[out.index("{"):])
        self.assertEqual(addr["deployer"].lower(), self.addr.lower())
        # the plan's state was made for this deployer at nonce 0 and 1: the addresses agree
        with open(os.path.join(self.out, "state.json")) as f:
            state = json.load(f)
        self.assertEqual((state["store"].lower(), state["registry"].lower()), (addr["store"].lower(), addr["registry"].lower()))
        code, out = run(["push", "--rpc", self.url, "--from", self.addr, "--key-file", self.key, "--gas-price-gwei", "50", "--yes",
                         "--out", self.out, "--store", addr["store"], "--registry", addr["registry"]])
        self.assertEqual(code, 0, out)
        self.assertEqual(set(self.node.prices), {50 * 10 ** 9})
        code, out = run(["verify", "--rpc", self.url, "--out", self.out, "--store", addr["store"], "--registry", addr["registry"], "--codes", "all"])
        self.assertEqual(code, 0, out)
        self.assertIn("the chain holds the pack", out)

    def test_a_key_for_another_address_is_refused(self):
        with self.assertRaises(SystemExit) as cm:
            run(["deploy", "--rpc", self.url, "--from", "0x" + "22" * 20, "--key-file", self.key, "--yes"])
        self.assertIn("is for", str(cm.exception))
