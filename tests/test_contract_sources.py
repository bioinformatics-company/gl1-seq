"""The Vyper sources stay clear of what Vyper 0.4.3 (the `evm` extra's pin) is known to miscompile.

Advisories published on 21-22 October 2026 cover Vyper 0.4.x up to 0.5.0b1. Each needs a pattern in
the source, and none of them is in contracts/*.vy; this test fails if one comes in, so that the
compiler is upgraded (or the pattern avoided) first.

- CVE-2026-114663 (GHSA-2489-32vh-8rrc): an imported constant or an imported function's default
  argument resolved in the caller's scope when a local name shadows it. Needs a module import.
- CVE-2026-114117 (GHSA-6j9c-gvcw-74fj): `msg.value | K` or `len(msg.data) | K` in a ternary
  branch compiled to 1.
- CVE-2026-114115: a ternary that selects a nested array with narrower inner bounds than its
  result type is read with the wider layout. Every ternary here yields an integer or a bool.
- CVE-2026-114118: `create_from_blueprint` without an offset check.
- CVE-2026-114114 (GHSA-r3c7-7xwm-6vfw) and CVE-2026-114116: multi-byte characters, a byte-order
  mark, or characters Python takes for line breaks shift the source slices that numeric literals
  are rebuilt from. Hence ASCII only, anywhere in the file (comments and docstrings included).

The text checks need nothing; the checks on the annotated AST need the `evm` extra (vyper) and are
skipped without it. SolidityBuilds checks the shipped Solidity bytecode against solc's own 2026 Yul
optimizer bug of 22 October 2026 when solc 0.8.28 is at hand (GSQ_SOLC).
"""
import glob
import importlib.util
import json
import os
import re
import shutil
import subprocess
import sys
import unittest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SOURCES = sorted(glob.glob(os.path.join(ROOT, "contracts", "*.vy")))
SCALAR = {"integer", "bool", "address", "bytes_m", "decimal"}


def read(path: str) -> bytes:
    with open(path, "rb") as f:
        return f.read()


def nodes(tree, kind: str):
    if isinstance(tree, dict):
        if tree.get("ast_type") == kind:
            yield tree
        for v in tree.values():
            yield from nodes(v, kind)
    elif isinstance(tree, list):
        for v in tree:
            yield from nodes(v, kind)


def kind(n: dict) -> str:
    """The type class of an annotated node (bool and address carry only a name)."""
    t = n.get("type") or {}
    return t.get("typeclass") or t.get("name")


def is_msg_value_or_data_len(n: dict) -> bool:
    if n.get("ast_type") == "Attribute" and n.get("attr") == "value":
        return (n.get("value") or {}).get("id") == "msg"
    if n.get("ast_type") == "Call" and (n.get("func") or {}).get("id") == "len":
        args = n.get("args") or []
        return bool(args) and args[0].get("ast_type") == "Attribute" and args[0].get("attr") == "data" \
            and (args[0].get("value") or {}).get("id") == "msg"
    return False


class VyperSourceText(unittest.TestCase):
    def test_the_sources_are_there(self):
        self.assertEqual(len(SOURCES), 8, SOURCES)

    def test_ascii_only(self):
        for path in SOURCES:
            raw = read(path)
            self.assertFalse(raw.startswith(b"\xef\xbb\xbf"), path)
            bad = [i for i, b in enumerate(raw) if b > 0x7F]
            self.assertEqual(bad, [], "%s: non-ASCII bytes at %s" % (path, bad[:5]))
            # \v \f \x1c \x1d \x1e (and \r) are line breaks to str.splitlines(), not to the tokenizer
            self.assertIsNone(re.search(rb"[\x0b\x0c\x0d\x1c-\x1e]", raw), path)

    def test_no_blueprint_and_no_module_import(self):
        for path in SOURCES:
            text = read(path).decode("ascii")
            self.assertNotIn("create_from_blueprint", text, path)
            for n, line in enumerate(text.split("\n"), 1):     # module imports start at column 0
                self.assertIsNone(re.match(r"(import\s|from\s+\S+\s+import\s)", line), "%s:%d" % (path, n))


@unittest.skipIf(importlib.util.find_spec("vyper") is None, "needs vyper (pip install -e '.[evm]')")
class VyperAnnotatedAst(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.trees = {}
        for path in SOURCES:
            out = subprocess.run([sys.executable, "-m", "vyper", "-f", "annotated_ast", "--evm-version", "cancun", path],
                                 capture_output=True, text=True, check=True)
            cls.trees[os.path.basename(path)] = json.loads(out.stdout)

    def test_no_imports(self):
        for name, d in self.trees.items():
            self.assertEqual(d.get("imports") or [], [], name)

    def test_every_ternary_yields_a_scalar(self):
        seen = 0
        for name, d in self.trees.items():
            for n in nodes(d["ast"], "IfExp"):
                seen += 1
                cls = kind(n)
                self.assertIn(cls, SCALAR, "%s:%s: a ternary of type %s" % (name, n.get("lineno"), n.get("type")))
        self.assertGreater(seen, 0)        # the walk finds them (12 in 5.11.10)

    def test_msg_value_and_data_length_are_never_or_ed(self):
        for name, d in self.trees.items():
            self.assertEqual(self.or_ed(d), [], name)

    @staticmethod
    def or_ed(d: dict) -> list:
        hits = []
        for n in nodes(d["ast"], "BinOp"):
            if (n.get("op") or {}).get("ast_type") == "BitOr":
                if any(is_msg_value_or_data_len(s) for s in (n.get("left") or {}, n.get("right") or {})):
                    hits.append(n.get("lineno"))
        return hits

    def test_the_checks_see_what_they_look_for(self):
        import tempfile
        src = ("@external\n@payable\ndef f(a: bool) -> uint256:\n    return msg.value | 1 if a else len(msg.data) | 2\n\n"
               "@external\ndef g(a: bool) -> DynArray[uint256, 4]:\n    x: DynArray[uint256, 4] = [1]\n"
               "    y: DynArray[uint256, 4] = [2]\n    return x if a else y\n")
        with tempfile.TemporaryDirectory() as t:
            p = os.path.join(t, "Probe.vy")
            with open(p, "w", encoding="ascii") as f:
                f.write(src)
            out = subprocess.run([sys.executable, "-m", "vyper", "-f", "annotated_ast", "--evm-version", "cancun", p],
                                 capture_output=True, text=True, check=True)
        d = json.loads(out.stdout)
        kinds = sorted(kind(n) for n in nodes(d["ast"], "IfExp"))
        self.assertEqual(kinds, ["dynamic_array", "integer"])
        self.assertEqual(self.or_ed(d), [4, 4])


SOLC = os.environ.get("GSQ_SOLC") or shutil.which("solc")
# solc 0.8.28's default Yul optimizer sequence and cleanup sequence (libsolidity OptimiserSettings.h)
YUL_MAIN = ("dhfoDgvulfnTUtnIfxa[r]EscLMVcul [j]Trpeulxa[r]cLgvifMCTUca[r]LSsTFOtfDnca[r]IulcscCTUtgvifMx[scCTUt] "
            "TOntnfDIulgvifMjmul[jul] VcTOcul jmul")
YUL_CLEAN = "fDnTOcmu"
SOL_BUILDS = {"genome/contracts/build/GenomeContracts.json": ["genome/contracts/GenomeStore.sol", "genome/contracts/GenomeRegistry.sol"],
              "pilot/contracts/build/GsqCommitments.json": ["pilot/contracts/GsqCommitments.sol"]}


def solc_version() -> str:
    try:
        return subprocess.run([SOLC, "--version"], capture_output=True, text=True).stdout
    except OSError:
        return ""


@unittest.skipIf(not SOLC or "0.8.28+commit.7893614a" not in solc_version(), "needs solc 0.8.28 (GSQ_SOLC)")
class SolidityBuilds(unittest.TestCase):
    """The Yul Optimizer Knowledge Base Stale Bookkeeping Bug (announced 22 October 2026; solc 0.8.19-0.8.37,
    fixed in 0.8.38):
    a wrong transformation by LoadResolver (L) or EqualStoreEliminator (E). The builds compiled with
    the default sequence and with the same sequence minus L and E have the same runtime code, so
    those two steps change nothing in these contracts and the bug cannot be in the shipped bytecode."""

    @staticmethod
    def runtimes(srcs, extra=()):
        out = subprocess.run([SOLC, "--evm-version", "cancun", "--optimize", "--optimize-runs", "200", *extra,
                              "--combined-json", "bin-runtime", *[os.path.join(ROOT, s) for s in srcs]],
                             capture_output=True, text=True, check=True)
        res = {}
        for k, v in json.loads(out.stdout)["contracts"].items():
            code = bytes.fromhex(v["bin-runtime"])
            res[k.split(":")[-1]] = code[:-(int.from_bytes(code[-2:], "big") + 2)]     # without the metadata
        return res

    def test_load_resolver_and_equal_store_eliminator_change_nothing(self):
        without = YUL_MAIN.replace("L", "").replace("E", "") + ":" + YUL_CLEAN
        for build, srcs in SOL_BUILDS.items():
            with open(os.path.join(ROOT, build)) as f:
                shipped = {k: bytes.fromhex(v["runtime"].removeprefix("0x")) for k, v in json.load(f)["contracts"].items()}
            default = self.runtimes(srcs)
            self.assertEqual(default, self.runtimes(srcs, ("--yul-optimizations", YUL_MAIN + ":" + YUL_CLEAN)))
            self.assertEqual(default, self.runtimes(srcs, ("--yul-optimizations", without)))
            for name, code in shipped.items():
                self.assertEqual(code[:-(int.from_bytes(code[-2:], "big") + 2)], default[name], name)
            # and the option is honoured: a short sequence makes other code
            self.assertNotEqual(default, self.runtimes(srcs, ("--yul-optimizations", "u:" + YUL_CLEAN)))


if __name__ == "__main__":
    unittest.main()


class SignedPush(unittest.TestCase):
    """gl1seq.chain.push with a private key (5.11.10): the store's address goes to eth-account as bytes,
    so a lower-case address (as receipts and command lines give it) is signed, for the chain's id."""

    def test_lower_case_store_is_signed(self):
        try:
            from eth_account import Account
        except ImportError:  # pragma: no cover
            self.skipTest("signing locally needs eth-account")
        sys.path.insert(0, ROOT)
        sys.path.insert(0, os.path.join(ROOT, "tests"))
        from gl1seq import chain as C
        try:
            from genome_rpc import Node
        except ImportError:  # pragma: no cover (genome_rpc imports pyrevm)
            self.skipTest("needs pyrevm")
        sent = []

        def rpc(method, *params):
            if method == "eth_chainId":
                return "0x1d"
            if method in ("eth_getTransactionCount", "eth_gasPrice"):
                return "0x0" if method == "eth_getTransactionCount" else hex(50 * 10 ** 9)
            if method == "eth_getBlockByNumber":
                return {"gasLimit": hex(10 ** 9)}
            if method == "eth_sendRawTransaction":
                sent.append(Node._raw(params[0]))
                return "0x" + "ab" * 32
            if method == "eth_getTransactionReceipt":
                return {"status": "0x1"}
            raise AssertionError(method)
        store = "0x" + "ae" * 20
        plan = C.Plan(target="0x" + "00" * 32, kind="test", calls=[C.Call("putLeaves", b"\x01\x02", 1, 2, 50_000)])
        key = "0x" + "44" * 32
        C.push(plan, rpc, store, Account.from_key(key).address, private_key=key, log=lambda *a: None)
        self.assertEqual(len(sent), 1)
        self.assertEqual(sent[0]["to"], store)
        self.assertEqual(sent[0]["from"], Account.from_key(key).address)
        self.assertEqual(int(sent[0]["gasPrice"], 16), 50 * 10 ** 9)
