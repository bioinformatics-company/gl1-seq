"""genome/check_contracts.py against a local JSON-RPC node that serves chosen code (no network).

The node answers what the check asks: chain id, block, the registry's store() and owner(), and each
address's runtime code. The code it serves is the build's, with the store's address written into
the registry's immutable slots as the constructor writes it; each test then changes one thing and
checks that the change is found and named. The slot offsets are also checked against the ones the
deployed registry's constructor writes on GenesisL1.
"""
import importlib.util
import io
import json
import os
import shutil
import sys
import tempfile
import threading
import unittest
from contextlib import redirect_stdout
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)

spec = importlib.util.spec_from_file_location("gsq_check_contracts", os.path.join(ROOT, "genome", "check_contracts.py"))
CC = importlib.util.module_from_spec(spec)
spec.loader.exec_module(CC)

with open(CC.BUILD, encoding="utf-8") as f:
    BUILD = json.load(f)
STORE_CODE = bytes.fromhex(BUILD["contracts"]["GenomeStore"]["runtime"][2:])
REGISTRY_CODE = bytes.fromhex(BUILD["contracts"]["GenomeRegistry"]["runtime"][2:])
OWNER = "0x4dd43a38be45670a3fbdf57da1f00f05c9534f6b"


def deployed(code: bytes, address: str) -> bytes:
    """The build's runtime code with an address in its immutable slots, as the constructor leaves it."""
    out = bytearray(code)
    for o in CC.immutable_slots(code):
        out[o:o + 32] = bytes(12) + bytes.fromhex(address[2:])
    return bytes(out)


class Node:
    """The JSON-RPC answers the check needs, from plain fields a test can change."""

    def __init__(self):
        self.chain_id = 29
        self.store = CC.STORE
        self.code = {CC.STORE: STORE_CODE, CC.REGISTRY: deployed(REGISTRY_CODE, CC.STORE)}

    def handle(self, method, params):
        if method == "eth_chainId":
            return hex(self.chain_id)
        if method == "eth_blockNumber":
            return hex(4_200_000)
        if method == "eth_getBlockByNumber":
            return {"hash": "0x" + "ab" * 32}
        if method == "eth_getCode":
            return "0x" + self.code.get(params[0].lower(), b"").hex()
        if method == "eth_call":
            call = params[0]
            if call["to"].lower() != CC.REGISTRY:
                return "0x"
            word = {"975057e7": self.store, "8da5cb5b": OWNER}.get(call["data"][2:10])
            return "0x" + ("00" * 12 + word[2:] if word else "")
        raise ValueError("no method " + method)


def serve(node):
    class H(BaseHTTPRequestHandler):
        def log_message(self, *a):
            pass

        def do_POST(self):
            body = json.loads(self.rfile.read(int(self.headers["Content-Length"])))
            one = not isinstance(body, list)
            out = []
            for q in [body] if one else body:
                try:
                    out.append({"jsonrpc": "2.0", "id": q["id"], "result": node.handle(q["method"], q["params"])})
                except Exception as e:
                    out.append({"jsonrpc": "2.0", "id": q["id"], "error": {"code": -32601, "message": str(e)}})
            data = json.dumps(out[0] if one else out).encode()
            self.send_response(200)
            self.send_header("Content-Type", "application/json")
            self.send_header("Content-Length", str(len(data)))
            self.end_headers()
            self.wfile.write(data)

    srv = ThreadingHTTPServer(("127.0.0.1", 0), H)
    threading.Thread(target=srv.serve_forever, daemon=True).start()
    return srv, "http://127.0.0.1:%d" % srv.server_address[1]


class CheckContracts(unittest.TestCase):
    def setUp(self):
        self.node = Node()
        self.srv, self.url = serve(self.node)

    def tearDown(self):
        self.srv.shutdown()
        self.srv.server_close()

    def run_check(self, *args):
        out = io.StringIO()
        with redirect_stdout(out):
            status = CC.main(["--rpc", self.url, *args])
        return status, out.getvalue()

    def test_the_build_on_chain_passes(self):
        status, out = self.run_check()
        self.assertEqual(status, 0, out)
        self.assertIn("both contracts run the code built from genome/contracts/", out)
        self.assertIn("chain id 29, block 4,200,000", out)
        self.assertIn(f"store() {CC.STORE}, owner() {OWNER}", out)
        lines = {ln.split()[0]: ln for ln in out.splitlines()}
        self.assertIn(f"{CC.STORE}: 4,888 bytes, the build's runtime code", lines["GenomeStore"])
        self.assertIn(f"{CC.REGISTRY}: 10,148 bytes, the build's runtime code, the store's address in all 4 immutable slots",
                      lines["GenomeRegistry"])
        self.assertIn("are the sources the build record names (solc 0.8.28+commit.7893614a", lines["sources"])
        self.assertNotIn("FAIL", out)

    def test_slots_are_where_the_deployed_constructor_writes(self):
        # the creation code of GenesisL1's registry writes the store's address at these offsets of its
        # runtime code (PUSH2 0x0394, 0x081b, 0x090e, 0x1bd5 before each MSTORE of the immutable)
        self.assertEqual(CC.immutable_slots(REGISTRY_CODE), [0x394, 0x81b, 0x90e, 0x1bd5])
        self.assertEqual(CC.immutable_slots(STORE_CODE), [])

    def test_one_changed_byte_is_found(self):
        code = bytearray(STORE_CODE)
        code[1000] ^= 0x01
        self.node.code[CC.STORE] = bytes(code)
        status, out = self.run_check()
        self.assertEqual(status, 1)
        self.assertIn("GenomeStore: the code differs from the build from byte 1,000 (0x3e8)", out)

    def test_other_metadata_is_found(self):
        # the same code compiled from other sources or settings ends with another metadata hash
        code = bytearray(REGISTRY_CODE)
        code[-40] ^= 0xff
        self.node.code[CC.REGISTRY] = deployed(bytes(code), CC.STORE)
        status, out = self.run_check()
        self.assertEqual(status, 1)
        self.assertIn("GenomeRegistry: the code differs from the build from byte 10,108", out)

    def test_another_length_is_found(self):
        self.node.code[CC.STORE] = STORE_CODE + b"\x00"
        status, out = self.run_check()
        self.assertEqual(status, 1)
        self.assertIn("GenomeStore: 4,889 bytes on chain, 4,888 in the build", out)

    def test_no_code_is_found(self):
        del self.node.code[CC.STORE]
        status, out = self.run_check()
        self.assertEqual(status, 1)
        self.assertIn("GenomeStore: no code at this address", out)

    def test_a_slot_without_the_store_is_found(self):
        code = bytearray(self.node.code[CC.REGISTRY])
        code[0x81b + 31] ^= 0x01
        self.node.code[CC.REGISTRY] = bytes(code)
        status, out = self.run_check()
        self.assertEqual(status, 1)
        self.assertIn(f"1 of 4 immutable slots do not hold {CC.STORE} (offsets 0x81b)", out)
        self.assertNotIn("differs from the build", out)   # the rest of the code is the build's

    def test_another_store_is_found(self):
        other = "0x" + "11" * 20
        self.node.store = other
        self.node.code[other] = STORE_CODE
        self.node.code[CC.REGISTRY] = deployed(REGISTRY_CODE, other)
        status, out = self.run_check()
        self.assertEqual(status, 1)
        self.assertIn(f"store() is {other}, not {CC.STORE}", out)

    def test_another_registry_names_its_own_store(self):
        # a registry deployed elsewhere is checked against the build with the store it names
        reg, store = "0x" + "22" * 20, "0x" + "33" * 20
        self.node.store = store
        self.node.code = {store: STORE_CODE, reg: deployed(REGISTRY_CODE, store)}
        orig = self.node.handle

        def handle(method, params):
            if method == "eth_call" and params[0]["to"].lower() == reg:
                params = [dict(params[0], to=CC.REGISTRY)] + params[1:]
            return orig(method, params)
        self.node.handle = handle
        status, out = self.run_check("--registry", reg)
        self.assertEqual(status, 0, out)
        self.assertIn(f"store() {store}", out)

    def test_another_network_is_found(self):
        self.node.chain_id = 1
        status, out = self.run_check()
        self.assertEqual(status, 1)
        self.assertIn("chain id 1, not 29", out)
        self.assertEqual(self.run_check("--chain-id", "1")[0], 0)

    def test_changed_sources_are_found(self):
        with tempfile.TemporaryDirectory() as d:
            for c in BUILD["contracts"].values():
                shutil.copy(os.path.join(CC.CONTRACTS, c["source"]), d)
            with open(os.path.join(d, "GenomeStore.sol"), "a") as f:
                f.write("\n")
            out = io.StringIO()
            with redirect_stdout(out):
                status = CC.check(self.url, contracts=d)
        self.assertEqual(status, 1)
        self.assertIn("GenomeStore.sol: SHA-256", out.getvalue())
        self.assertIn("the build record names " + BUILD["contracts"]["GenomeStore"]["source_sha256"], out.getvalue())

    def test_an_unreachable_endpoint_fails(self):
        self.srv.shutdown()
        self.srv.server_close()
        out = io.StringIO()
        with redirect_stdout(out):
            status = CC.main(["--rpc", self.url])
        self.assertEqual(status, 1)
        network = [ln for ln in out.getvalue().splitlines() if ln.startswith("network")]
        self.assertTrue(network and "FAIL " + self.url in network[0], out.getvalue())
        self.srv, self.url = serve(self.node)      # for tearDown


if __name__ == "__main__":
    unittest.main()
