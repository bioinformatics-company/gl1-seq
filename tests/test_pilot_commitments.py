"""The pilot's salted commitments: pilot/commitments.py (trees, leaves, proofs, unlinking, ABI) and
pilot/contracts/GsqCommitments.sol in revm (pyrevm), each against the other. The contract tests need
pyrevm and eth_abi and are skipped without them; the build is compared with a fresh compile when
solc 0.8.28 is at hand (GSQ_SOLC or `solc` on PATH)."""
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

from gl1seq.hashing import keccak256  # noqa: E402
from pilot import commitments as PC  # noqa: E402


def mth(leaves):
    """RFC 9162 §2.1.1, as written (recursive), over leaf data."""
    n = len(leaves)
    if n == 1:
        return keccak256(b"\x00" + leaves[0])
    k = 1
    while k * 2 < n:
        k *= 2
    return keccak256(b"\x01" + mth(leaves[:k]) + mth(leaves[k:]))


def rfc_path(m, leaves):
    """RFC 9162 §2.1.3.1, as written."""
    n = len(leaves)
    if n == 1:
        return []
    k = 1
    while k * 2 < n:
        k *= 2
    if m < k:
        return rfc_path(m, leaves[:k]) + [mth(leaves[k:])]
    return rfc_path(m - k, leaves[k:]) + [mth(leaves[:k])]


class TestTrees(unittest.TestCase):
    def test_tree_head_and_paths_are_rfc_9162s(self):
        g = random.Random(5)
        for n in list(range(1, 70)) + [127, 128, 129, 1000]:
            leaves = [bytes(g.getrandbits(8) for _ in range(32)) for _ in range(n)]
            t = PC.Tree(leaves)
            self.assertEqual(t.root, mth(leaves), n)
            for m in (range(n) if n < 70 else [0, 1, n // 2, n - 2, n - 1]):
                p = t.path(m)
                self.assertEqual(p, rfc_path(m, leaves), (n, m))
                self.assertTrue(PC.inclusion(t.root, n, leaves[m], m, p))
                # any other index, leaf, size or path fails
                self.assertFalse(PC.inclusion(t.root, n, leaves[m], (m + 1) % n, p) and n > 1 and leaves[(m + 1) % n] != leaves[m])
                self.assertFalse(PC.inclusion(t.root, n, keccak256(leaves[m]), m, p))
                # (a path can fit another tree size: the verifier takes the size from the tree head,
                # which the contract holds per batch, never from the prover)
                if p:
                    self.assertFalse(PC.inclusion(t.root, n, leaves[m], m, p[:-1]))
                    bad = list(p)
                    bad[0] = keccak256(bad[0])
                    self.assertFalse(PC.inclusion(t.root, n, leaves[m], m, bad))
            self.assertFalse(PC.inclusion(t.root, n, leaves[0], n, t.path(0)))


class TestBatches(unittest.TestCase):
    def setUp(self):
        self.d = tempfile.mkdtemp()

    def tearDown(self):
        shutil.rmtree(self.d)

    def objects(self, n):
        return [("S%04d" % i, {"schema": "gl1seq/alignment/1", "bam_ordered": "%064x" % (i * 7919), "records": 1000 + i,
                               "reference": "0x" + "ab" * 32}) for i in range(n)]

    def test_batch_prove_check_unlink(self):
        out = os.path.join(self.d, "b1")
        batch, book = PC.build_batch(self.objects(37), "gl1seq/alignment/1", refs=["0x" + "cd" * 32, "gl1seq 5.8.0"], out=out)
        self.assertEqual(oct(os.stat(os.path.join(out, "book.jsonl")).st_mode & 0o777), "0o600")
        self.assertEqual(batch["refs32"][0], "cd" * 32)
        self.assertEqual(batch["refs32"][1], keccak256(b"gl1seq 5.8.0").hex())
        b2, book2 = PC.load_batch(out)
        self.assertEqual(b2["root"], batch["root"])
        for code in ("S0000", "S0017", "S0036"):
            pr = PC.prove(b2, book2, code)
            self.assertTrue(PC.check(pr)["ok"])
            # a record changed by one field no longer gives the leaf
            pr2 = json.loads(json.dumps(pr))
            pr2["record"]["records"] += 1
            self.assertFalse(PC.check(pr2)["ok"])
        # salts are fresh: the same records give other leaves and another root
        b3, _ = PC.build_batch(self.objects(37), "gl1seq/alignment/1")
        self.assertNotEqual(b3["root"], batch["root"])
        # unlinking destroys the salt and the record; the proof can no longer be made
        leaf = PC.unlink(out, "S0017")
        self.assertEqual(leaf, [e for e in book if e["object"] == "S0017"][0]["leaf"])
        b4, book4 = PC.load_batch(out)
        e = [x for x in book4 if x["object"] == "S0017"][0]
        self.assertIsNone(e["salt"])
        self.assertIsNone(e["record"])
        with self.assertRaises(SystemExit):
            PC.prove(b4, book4, "S0017")
        self.assertTrue(PC.check(PC.prove(b4, book4, "S0018"))["ok"])
        with self.assertRaises(ValueError):
            PC.build_batch(self.objects(3) + self.objects(1), "x")
        with self.assertRaises(ValueError):
            PC.build_batch([("a", {"x": 1.5})], "x")          # canonical JSON: integers only

    def test_command_line(self):
        rec = os.path.join(self.d, "r.jsonl")
        with open(rec, "w") as f:
            for c, r in self.objects(5):
                f.write(json.dumps({"object": c, "record": r}) + "\n")
        out = os.path.join(self.d, "b")
        self.assertEqual(PC.main(["batch", "--records", rec, "--schema", "gl1seq/alignment/1", "--ref", "gl1seq 5.8.0", "--out", out]), 0)
        pf = os.path.join(self.d, "p.json")
        self.assertEqual(PC.main(["prove", "--batch", out, "--object", "S0003", "--out", pf]), 0)
        self.assertEqual(PC.main(["check", "--proof", pf]), 0)
        self.assertEqual(PC.main(["unlink", "--batch", out, "--object", "S0003"]), 0)


try:
    import eth_abi
    from pyrevm import EVM, AccountInfo
except ImportError:  # pragma: no cover
    eth_abi = None

ME = "0x1000000000000000000000000000000000000001"
OP = "0x2000000000000000000000000000000000000002"
OTHER = "0x3000000000000000000000000000000000000003"


@unittest.skipIf(eth_abi is None, "the contract tests need pyrevm and eth_abi")
class TestContract(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        with open(PC.BUILD) as f:
            cls.art = json.load(f)["contracts"]["GsqCommitments"]
        cls.abi = {x["name"]: x for x in cls.art["abi"] if x.get("type") == "function"}
        cls.evm = EVM(gas_limit=4_000_000_000)
        for a in (ME, OP, OTHER):
            cls.evm.insert_account_info(a, AccountInfo(balance=10 ** 30))
        init = bytes.fromhex(cls.art["bytecode"][2:]) + PC.abi_encode(["address"], [ME])
        cls.addr = cls.evm.deploy(ME, init, gas=2_000_000_000)

    def _types(self, name, key):
        def t(x):
            if x["type"].startswith("tuple"):
                return "(" + ",".join(t(c) for c in x["components"]) + ")" + x["type"][5:]
            return x["type"]
        return [t(x) for x in self.abi[name][key]]

    def call(self, name, *args, sender=ME):
        ins = self._types(name, "inputs")
        data = PC.selector("%s(%s)" % (name, ",".join(ins))) + eth_abi.encode(ins, list(args))
        out = self.evm.message_call(sender, self.addr, calldata=data, gas=100_000_000)
        self.assertTrue(self.evm.result.is_success, name)
        self.gas = self.evm.result.gas_used
        outs = self._types(name, "outputs")
        dec = eth_abi.decode(outs, bytes(out)) if outs else ()
        return dec[0] if len(dec) == 1 else dec

    def reverts(self, name, *args, sender=ME) -> str:
        ins = self._types(name, "inputs")
        data = PC.selector("%s(%s)" % (name, ",".join(ins))) + eth_abi.encode(ins, list(args))
        try:
            self.evm.message_call(sender, self.addr, calldata=data, gas=100_000_000)
        except Exception as e:                                    # pyrevm raises on a revert
            return str(e)
        self.assertFalse(self.evm.result.is_success, "%s did not revert" % name)
        return ""

    def err(self, name):
        return "0x" + keccak256(("%s()" % name).encode())[:4].hex() if "(" not in name else "0x" + keccak256(name.encode())[:4].hex()

    def test_build_is_the_source_compiled(self):
        solc = os.environ.get("GSQ_SOLC") or shutil.which("solc")
        if not solc or "0.8.28" not in subprocess.run([solc, "--version"], capture_output=True, text=True).stdout:
            self.skipTest("solc 0.8.28 is not at hand")
        r = subprocess.run([sys.executable, "-I", os.path.join(ROOT, "pilot", "contracts", "compile.py"), "--solc", solc, "--check"],
                           capture_output=True, text=True)
        self.assertEqual(r.returncode, 0, r.stdout + r.stderr)

    def test_the_client_encodes_what_the_abi_says(self):
        args = (3, b"\x11" * 32, 1000, b"\x22" * 32, [b"\x33" * 32, b"\x44" * 32], [1, 2, 5])
        self.assertEqual(PC.calldata(PC.SIG["commit"], *args),
                         PC.selector(PC.SIG["commit"]) + eth_abi.encode(["uint64", "bytes32", "uint64", "bytes32", "bytes32[]", "uint64[]"], list(args)))
        self.assertEqual(PC.calldata(PC.SIG["register"], "Pilot biobank", '{"country":"CY"}'),
                         PC.selector(PC.SIG["register"]) + eth_abi.encode(["string", "string"], ["Pilot biobank", '{"country":"CY"}']))
        salt, rh = b"\x05" * 32, b"\x06" * 32
        self.assertEqual(self.call("leafOf", salt, rh), PC.leaf_of(salt, rh))

    def test_a_pilot_from_registration_to_erasure(self):
        n0 = self.call("institutionCount")
        self.call("registerInstitution", "Pilot biobank", '{"jurisdiction":"EU"}', sender=OTHER)
        inst = self.call("institutionCount")
        self.assertEqual(inst, n0 + 1)
        self.assertIn("NotAuthorized", "".join(x["name"] for x in self.art["abi"] if x.get("type") == "error"))
        # the owner appoints an operator; strangers and the registry's owner cannot commit for it
        self.call("setOperator", inst, OP, True, sender=OTHER)
        objs = [("S%03d" % i, {"bam_ordered": "%064x" % i, "reference": "GRCh38"}) for i in range(203)]
        batch, book = PC.build_batch(objs, "gl1seq/alignment/1", refs=["0x" + "aa" * 32, "align/minimap2-sr/7"])
        root, size, sid = bytes.fromhex(batch["root"]), batch["size"], bytes.fromhex(batch["schema_id"])
        refs = [bytes.fromhex(x) for x in batch["refs32"]]
        self.assertTrue(self.reverts("commit", inst, root, size, sid, refs, [], sender=ME))
        self.assertTrue(self.reverts("commit", inst, b"\0" * 32, size, sid, refs, [], sender=OP))
        self.assertTrue(self.reverts("commit", inst, root, 0, sid, refs, [], sender=OP))
        self.assertTrue(self.reverts("commit", inst, root, size, sid, refs, [99], sender=OP))
        self.call("commit", inst, root, size, sid, refs, [], sender=OP)
        commit_gas = self.gas
        b = self.call("batchOfRoot", root)
        self.assertGreater(b, 0)
        self.assertLess(commit_gas, 200_000)
        self.assertTrue(self.reverts("commit", inst, root, size, sid, refs, [], sender=OP))   # a root once
        info = self.call("batchInfo", b)
        self.assertEqual((info[0], info[1], info[2], info[4]), (root, inst, size, 0))
        self.assertTrue(self.call("linksOf", b, refs, []))
        self.assertFalse(self.call("linksOf", b, refs[:1], []))
        # every leaf verifies on chain as the client checks it; others do not
        t = PC.Tree([bytes.fromhex(e["leaf"]) for e in book])
        for e in book[:: 17] + [book[-1]]:
            leaf, idx, path = bytes.fromhex(e["leaf"]), e["index"], t.path(e["index"])
            inc, cur, who, tm = self.call("verify", b, leaf, idx, path)
            self.assertTrue(inc and cur)
            self.assertEqual(who, inst)
            self.assertFalse(self.call("verify", b, leaf, (idx + 1) % size, path)[0])
            self.assertFalse(self.call("verify", b, keccak256(leaf), idx, path)[0])
        self.assertEqual(self.call("verify", 999, leaf, 0, path), (False, False, 0, 0))
        # a derived batch names its parent; an auditor attests; a participant withdraws consent
        b2objs = [("U%03d" % i, {"input_leaf": book[i]["leaf"], "certificate": "0x" + "bb" * 32}) for i in range(10)]
        batch2, book2 = PC.build_batch(b2objs, "gl1seq/update/1", refs=["0x" + "bb" * 32], parents=[b])
        self.call("commit", inst, bytes.fromhex(batch2["root"]), 10, bytes.fromhex(batch2["schema_id"]),
                  [bytes.fromhex(x) for x in batch2["refs32"]], [b], sender=OTHER)
        b2 = self.call("batchOfRoot", bytes.fromhex(batch2["root"]))
        self.call("attest", b2, keccak256(b"audit report v1"), sender=ME)
        self.assertEqual(self.call("attestation", b2, ME), keccak256(b"audit report v1"))
        gone = book[5]
        self.call("withdraw", b, [bytes.fromhex(gone["leaf"])], sender=OP)
        inc, cur, _, _ = self.call("verify", b, bytes.fromhex(gone["leaf"]), 5, t.path(5))
        self.assertTrue(inc and not cur)
        inc, cur, _, _ = self.call("verify", b, bytes.fromhex(book[6]["leaf"]), 6, t.path(6))
        self.assertTrue(inc and cur)
        # the batch revoked: included, not current; once only
        self.call("revoke", b, keccak256(b"records superseded"), sender=OTHER)
        self.assertTrue(self.reverts("revoke", b, keccak256(b"again"), sender=OTHER))
        inc, cur, _, _ = self.call("verify", b, bytes.fromhex(book[6]["leaf"]), 6, t.path(6))
        self.assertTrue(inc and not cur)
        # handing the institution on takes two steps; the old owner loses it
        self.call("transferInstitution", inst, ME, sender=OTHER)
        self.assertTrue(self.reverts("acceptInstitution", inst, sender=OP))
        self.call("acceptInstitution", inst, sender=ME)
        self.assertEqual(self.call("institution", inst)[0], ME)
        self.assertTrue(self.reverts("setOperator", inst, OTHER, True, sender=OTHER))
        # curators mark an institution as checked; nobody else can
        self.assertTrue(self.reverts("setVerified", inst, True, sender=OTHER))
        self.call("setCurator", OTHER, True, sender=ME)
        self.call("setVerified", inst, True, sender=OTHER)
        self.assertTrue(self.call("institution", inst)[3])


class PyrevmNode:
    """A JSON-RPC node in miniature over pyrevm: what pilot/commitments.py asks of one (chain id,
    nonce, gas price, eth_sendTransaction for an account the node manages, receipts with logs,
    eth_call)."""

    def __init__(self, evm):
        self.evm, self.receipts, self.n = evm, {}, 0

    def __call__(self, method, *params):
        if method == "eth_chainId":
            return "0x1d"
        if method in ("eth_getTransactionCount", "eth_gasPrice"):
            return "0x1"
        if method == "eth_getTransactionReceipt":
            return self.receipts.get(params[0])
        if method == "eth_sendRawTransaction":           # signed with --key-file: the sender from the signature
            sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
            from genome_rpc import Node
            tx = Node._raw(params[0])
            self.evm.insert_account_info(tx["from"], AccountInfo(balance=10 ** 30, nonce=self.evm.basic(tx["from"]).nonce))
        elif method != "eth_sendTransaction":
            raise AssertionError("unexpected %s" % method)
        else:
            tx = params[0]
        data = bytes.fromhex(tx["data"][2:])
        self.n += 1
        h = "0x%064x" % self.n
        if not tx.get("to"):
            addr = self.evm.deploy(tx["from"], data, gas=int(tx["gas"], 16))
            self.receipts[h] = {"status": "0x1", "transactionHash": h, "logs": [], "contractAddress": addr}
            return h
        try:
            self.evm.message_call(tx["from"], tx["to"], calldata=data, gas=int(tx["gas"], 16))
            ok = self.evm.result.is_success
        except Exception:                                         # pyrevm raises on a revert
            ok = False
        logs = [{"address": lg.address, "topics": list(lg.topics), "data": "0x" + lg.data[1].hex()}
                for lg in (self.evm.result.logs if ok else [])]
        self.receipts[h] = {"status": "0x1" if ok else "0x0", "transactionHash": h, "logs": logs, "contractAddress": None}
        return h

    def call(self, to, data):
        return bytes(self.evm.message_call(ME, to, calldata=data, gas=100_000_000))


@unittest.skipIf(eth_abi is None, "the client's chain commands are tested on pyrevm")
class TestClientOnChain(unittest.TestCase):
    def setUp(self):
        self.d = tempfile.mkdtemp()
        evm = EVM(gas_limit=4_000_000_000)
        for a in (ME, OP, OTHER):
            evm.insert_account_info(a, AccountInfo(balance=10 ** 30))
        self.node = PyrevmNode(evm)
        self.saved = PC._rpc
        PC._rpc = lambda url: self.node

    def tearDown(self):
        PC._rpc = self.saved
        shutil.rmtree(self.d)

    def cli(self, *argv, status=0):
        import contextlib
        import io
        buf = io.StringIO()
        with contextlib.redirect_stdout(buf):
            self.assertEqual(PC.main([str(x) for x in argv]), status, buf.getvalue())
        return json.loads(buf.getvalue().strip().splitlines()[-1])

    def test_a_pilot_through_the_command_line(self):
        reg = self.cli("deploy", "--rpc", "node", "--from", ME)["registry"]
        r = self.cli("register", "--rpc", "node", "--registry", reg, "--name", "Pilot biobank", "--meta", '{"jurisdiction":"EU"}',
                     "--from", OTHER)
        inst = r["institution"]
        self.assertEqual(inst, 1)
        self.assertEqual(self.cli("register", "--rpc", "node", "--registry", reg, "--name", "Second", "--from", ME)["institution"], 2)
        self.cli("operator", "--rpc", "node", "--registry", reg, "--institution", inst, "--operator", OP, "--from", OTHER)
        rec = os.path.join(self.d, "r.jsonl")
        with open(rec, "w") as f:
            for i in range(9):
                f.write(json.dumps({"object": "P%04d/reads" % i, "record": {"kind": "reads", "reads_digest": "%064x" % i}}) + "\n")
        bd = os.path.join(self.d, "batch")
        self.cli("batch", "--records", rec, "--schema", "gl1seq/pilot/1", "--ref", "ga4gh-seqcol:abc", "--out", bd)
        c = self.cli("commit", "--batch", bd, "--rpc", "node", "--registry", reg, "--institution", inst, "--from", OP)
        self.assertEqual(c["batch_id"], 1)
        # committing a batch twice is refused by the client; another institution's operator cannot commit
        with self.assertRaises(SystemExit):
            PC.main(["commit", "--batch", bd, "--rpc", "node", "--registry", reg, "--institution", str(inst), "--from", OP])
        pf = os.path.join(self.d, "p.json")
        self.cli("prove", "--batch", bd, "--object", "P0004/reads", "--out", pf)
        ok = self.cli("check", "--proof", pf, "--rpc", "node")
        self.assertTrue(ok["ok"] and ok["chain"]["included"] and ok["chain"]["current"])
        self.assertEqual(ok["chain"]["institution"], inst)
        a = self.cli("attest", "--rpc", "node", "--registry", reg, "--batch-id", 1, "--statement", "audited", "--from", ME)
        self.assertEqual(a["statement"], "0x" + keccak256(b"audited").hex())
        # erasure: the salt destroyed, the leaf withdrawn on chain; the other leaves stay current
        leaf = self.cli("unlink", "--batch", bd, "--object", "P0002/reads")["leaf"]
        self.cli("withdraw", "--batch", bd, "--leaf", leaf, "--rpc", "node", "--from", OP)
        batch, book = PC.load_batch(bd)
        t = PC.Tree([bytes.fromhex(e["leaf"]) for e in book])
        v = PC.chain_verify(self.node, reg, 1, bytes.fromhex(leaf), 2, t.path(2))
        self.assertTrue(v["included"] and not v["current"])
        with self.assertRaises(SystemExit):
            PC.prove(batch, book, "P0002/reads")
        self.assertTrue(self.cli("check", "--proof", pf, "--rpc", "node")["chain"]["current"])
        # the batch revoked: the proof still checks offline, and fails on chain (exit status 3)
        self.cli("revoke", "--batch", bd, "--reason", "superseded", "--rpc", "node", "--from", OTHER)
        bad = self.cli("check", "--proof", pf, "--rpc", "node", status=3)
        self.assertTrue(bad["record_gives_leaf"] and bad["leaf_in_root"] and not bad["chain"]["current"])
        # the institution handed on in two steps
        self.cli("transfer", "--rpc", "node", "--registry", reg, "--institution", inst, "--to", ME, "--from", OTHER)
        self.cli("accept", "--rpc", "node", "--registry", reg, "--institution", inst, "--from", ME)
        owner = self.node.call(reg, PC.selector("institution(uint64)") + PC.abi_encode(["uint64"], [inst]))
        self.assertIn(bytes.fromhex(ME[2:]), owner)
        # a transaction that reverts stops the client
        with self.assertRaises(SystemExit) as e:
            PC.main(["accept", "--rpc", "node", "--registry", reg, "--institution", str(inst), "--from", OTHER])
        self.assertIn("reverted", str(e.exception))


if __name__ == "__main__":
    unittest.main()


@unittest.skipIf(eth_abi is None, "the client's chain commands are tested on pyrevm")
class TestClientSignedLocally(unittest.TestCase):
    """--key-file, as on a chain whose nodes manage no account: legacy transactions signed for chain 29
    and sent raw, to a registry address given in lower case (eth-account takes only checksummed text
    or bytes; 5.11.10 passes bytes)."""
    tearDown = TestClientOnChain.tearDown
    cli = TestClientOnChain.cli

    def setUp(self):
        try:
            from eth_account import Account
        except ImportError:  # pragma: no cover
            self.skipTest("signing locally needs eth-account")
        TestClientOnChain.setUp(self)
        self.acct = Account.from_key("0x" + "33" * 32)
        self.key = os.path.join(self.d, "key")
        with open(self.key, "w") as f:
            f.write("0x" + "33" * 32 + "\n")

    def test_deploy_register_signed(self):
        me = self.acct.address
        reg = self.cli("deploy", "--rpc", "node", "--from", me, "--key-file", self.key)["registry"].lower()
        inst = self.cli("register", "--rpc", "node", "--registry", reg, "--name", "Signed biobank", "--from", me,
                        "--key-file", self.key)["institution"]
        self.assertEqual(inst, 1)
