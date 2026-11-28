"""EVM tests for contracts/Sha512.vy: SHA-512 (FIPS 180-4) and GA4GH sha512t24u in Vyper.

The contract is compiled with the installed Vyper (``python3 -m vyper``, 0.4.3), deployed
into an in-memory revm (pyrevm) and every result is checked against ``hashlib``.

Run from the repository root:
    python3 -m unittest tests/test_sha512_evm.py -v
or directly:
    python3 tests/test_sha512_evm.py

Gas. pyrevm keeps the last transaction's ExecutionResult in ``evm.result``;
``evm.result.gas_used`` is the full transaction gas (21000 base + calldata + execution).
"Execution" figures below subtract the intrinsic cost 21000 + 16 per non-zero and 4 per
zero calldata byte (EIP-2028). This pyrevm build applies no EIP-7623 calldata floor.
"""
from __future__ import annotations

import base64
import hashlib
import math
import random
import re
import subprocess
import sys
import unittest
from dataclasses import dataclass
from pathlib import Path

import importlib.util

if any(importlib.util.find_spec(m) is None for m in ("vyper", "pyrevm", "eth_abi", "Crypto")):
    raise unittest.SkipTest("contract tests need vyper, pyrevm and eth-abi: pip install -e '.[evm]'")

import eth_abi  # noqa: E402
from Crypto.Hash import keccak  # noqa: E402
from pyrevm import EVM, AccountInfo  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
CONTRACT = ROOT / "contracts" / "Sha512.vy"
CALLER = "0x1000000000000000000000000000000000000001"
# Matches "# pragma evm-version cancun" (GenesisL1 v1.6.2 runs a Shanghai + Cancun EVM).
# pyrevm spec names are case-sensitive: an unknown name silently selects the latest fork.
SPEC_ID = "Cancun"
GAS_LIMIT = 100_000_000
MAX_ONESHOT = 16384
MAX_UPDATE = 65536
M64 = (1 << 64) - 1


# ---------------------------------------------------------------------------
# FIPS 180-4 constants, derived from the primes (independent of the contract)
# ---------------------------------------------------------------------------

def _primes(count: int) -> list[int]:
    found: list[int] = []
    p = 2
    while len(found) < count:
        if all(p % q for q in found if q * q <= p):
            found.append(p)
        p += 1
    return found


def _icbrt(n: int) -> int:
    lo, hi = 0, 1 << ((n.bit_length() + 2) // 3 + 1)
    while lo < hi:
        mid = (lo + hi + 1) // 2
        if mid ** 3 <= n:
            lo = mid
        else:
            hi = mid - 1
    return lo


PRIMES = _primes(80)
# First 64 bits of the fractional parts of the cube roots of the first 80 primes.
K_FIPS = [_icbrt(p << 192) & M64 for p in PRIMES]
# First 64 bits of the fractional parts of the square roots of the first 8 primes.
IV_FIPS = [math.isqrt(p << 128) & M64 for p in PRIMES[:8]]


def _rotr(x: int, n: int) -> int:
    return ((x >> n) | (x << (64 - n))) & M64


def py_compress(state: list[int], block: bytes) -> list[int]:
    """Reference SHA-512 compression (FIPS 180-4 section 6.4.2) for intermediate states."""
    w = [int.from_bytes(block[8 * i:8 * i + 8], "big") for i in range(16)]
    for t in range(16, 80):
        s0 = _rotr(w[t - 15], 1) ^ _rotr(w[t - 15], 8) ^ (w[t - 15] >> 7)
        s1 = _rotr(w[t - 2], 19) ^ _rotr(w[t - 2], 61) ^ (w[t - 2] >> 6)
        w.append((w[t - 16] + s0 + w[t - 7] + s1) & M64)
    a, b, c, d, e, f, g, h = state
    for t in range(80):
        t1 = (h + (_rotr(e, 14) ^ _rotr(e, 18) ^ _rotr(e, 41)) + ((e & f) ^ (~e & g)) + K_FIPS[t] + w[t]) & M64
        t2 = ((_rotr(a, 28) ^ _rotr(a, 34) ^ _rotr(a, 39)) + ((a & b) ^ (a & c) ^ (b & c))) & M64
        a, b, c, d, e, f, g, h = (t1 + t2) & M64, a, b, c, (d + t1) & M64, e, f, g
    return [(x + y) & M64 for x, y in zip(state, (a, b, c, d, e, f, g, h))]


def b64url(raw: bytes) -> str:
    return base64.urlsafe_b64encode(raw).rstrip(b"=").decode("ascii")


def intrinsic_gas(calldata: bytes) -> int:
    zeros = calldata.count(0)
    return 21000 + 4 * zeros + 16 * (len(calldata) - zeros)


def revert_reason(exc: Exception) -> str:
    """Decodes Error(string) from a pyrevm revert ("Revert { gas_used: .., output: 0x.. }")."""
    m = re.search(r"output: 0x([0-9a-fA-F]*)", str(exc))
    data = bytes.fromhex(m.group(1)) if m else b""
    if data[:4] == bytes.fromhex("08c379a0"):
        return eth_abi.decode(["string"], data[4:])[0]
    return ""


# ---------------------------------------------------------------------------
# Contract harness
# ---------------------------------------------------------------------------

@dataclass
class CallResult:
    value: object
    gas_used: int  # whole transaction, as reported by pyrevm
    execution_gas: int  # gas_used minus intrinsic (base + calldata)


class Sha512EVM:
    """Compiles contracts/Sha512.vy, deploys it in pyrevm and wraps its functions."""

    def __init__(self, source: Path = CONTRACT):
        proc = subprocess.run(
            [sys.executable, "-m", "vyper", "-f", "bytecode,bytecode_runtime", str(source)],
            capture_output=True,
            text=True,
        )
        if proc.returncode != 0:
            raise RuntimeError("vyper compilation failed:\n" + proc.stderr)
        initcode, runtime = proc.stdout.split()
        self.initcode = bytes.fromhex(initcode[2:])
        self.runtime_size = len(bytes.fromhex(runtime[2:]))
        self.evm = EVM(spec_id=SPEC_ID)
        self.evm.insert_account_info(CALLER, AccountInfo(balance=10**30))
        self.address = self.evm.deploy(CALLER, self.initcode, gas=GAS_LIMIT)
        self.deploy_gas = self.evm.result.gas_used

    def call(self, signature: str, args: list, ret_types: list[str]) -> CallResult:
        arg_types = [t for t in signature[signature.index("(") + 1:-1].split(",") if t]
        selector = keccak.new(digest_bits=256, data=signature.encode()).digest()[:4]
        calldata = selector + eth_abi.encode(arg_types, args)
        out = bytes(self.evm.message_call(CALLER, self.address, calldata=calldata, gas=GAS_LIMIT))
        result = self.evm.result
        assert result.is_success, result.reason
        decoded = eth_abi.decode(ret_types, out)
        return CallResult(decoded[0] if len(decoded) == 1 else decoded,
                          result.gas_used, result.gas_used - intrinsic_gas(calldata))

    # Typed wrappers -------------------------------------------------------

    def iv(self) -> list[int]:
        return list(self.call("iv()", [], ["uint256[8]"]).value)

    def sha512(self, data: bytes) -> bytes:
        hi, lo = self.call("sha512(bytes)", [data], ["bytes32[2]"]).value
        return hi + lo

    def sha512t24u(self, data: bytes) -> bytes:
        return self.call("sha512t24u(bytes)", [data], ["bytes24"]).value

    def refget_id(self, digest24: bytes) -> str:
        return self.call("refget_id(bytes24)", [digest24], ["string"]).value

    def update(self, state: list[int], data: bytes) -> list[int]:
        return list(self.call("update(uint256[8],bytes)", [state, data], ["uint256[8]"]).value)

    def finalize(self, state: list[int], tail: bytes, total_len: int) -> bytes:
        hi, lo = self.call("finalize(uint256[8],bytes,uint256)", [state, tail, total_len],
                           ["bytes32[2]"]).value
        return hi + lo

    def stream(self, message: bytes, block_counts: list[int]) -> bytes:
        """Hashes `message` with update() calls of the given numbers of blocks, then finalize()."""
        state, pos = self.iv(), 0
        whole = len(message) - len(message) % 128
        for count in block_counts:
            chunk = message[pos:min(pos + 128 * count, whole)]
            state = self.update(state, chunk)
            pos += len(chunk)
        assert pos == whole, "block_counts must cover every whole block"
        return self.finalize(state, message[whole:], len(message))


class ContractTestCase(unittest.TestCase):
    c: Sha512EVM

    @classmethod
    def setUpClass(cls):
        if not hasattr(ContractTestCase, "_shared"):
            ContractTestCase._shared = Sha512EVM()
        cls.c = ContractTestCase._shared

    def assert_hash(self, msg: bytes):
        want = hashlib.sha512(msg).digest()
        self.assertEqual(self.c.sha512(msg).hex(), want.hex(), f"sha512, len={len(msg)}")
        self.assertEqual(self.c.sha512t24u(msg).hex(), want[:24].hex(), f"sha512t24u, len={len(msg)}")

    def assert_reverts(self, reason: str, fn, *args):
        with self.assertRaises(RuntimeError) as ctx:
            fn(*args)
        self.assertIn("Revert", str(ctx.exception))
        self.assertEqual(revert_reason(ctx.exception), reason)


# ---------------------------------------------------------------------------
# Tests
# ---------------------------------------------------------------------------

class TestConstants(ContractTestCase):
    def test_iv_function(self):
        self.assertEqual(self.c.iv(), IV_FIPS)

    def test_source_constants_match_fips(self):
        """The hex tables in the source are exactly the FIPS 180-4 values."""
        src = CONTRACT.read_text()

        def table(name: str) -> list[int]:
            body = re.search(rf"^{name}: constant\([^)]*\) = \[(.*?)^\]", src, re.S | re.M).group(1)
            return [int(x, 16) for x in re.findall(r"0x([0-9a-f]+)", body)]

        self.assertEqual(table("IV"), IV_FIPS)
        kp = table("KP")
        self.assertEqual(len(kp), 16)
        for j, packed in enumerate(kp):
            lanes = [(packed >> (64 * i)) & M64 for i in range(4)]
            self.assertEqual(lanes, [K_FIPS[16 * i + j] for i in range(4)], f"KP[{j}]")
        self.assertEqual(table("KT"), K_FIPS[64:])


class TestOneShot(ContractTestCase):
    def test_empty(self):
        self.assert_hash(b"")

    def test_fips_known_answers(self):
        vectors = {
            b"": "cf83e1357eefb8bdf1542850d66d8007d620e4050b5715dc83f4a921d36ce9ce"
                 "47d0d13c5d85f2b0ff8318d2877eec2f63b931bd47417a81a538327af927da3e",
            b"abc": "ddaf35a193617abacc417349ae20413112e6fa4e89a97ea20a9eeee64b55d39a"
                    "2192992a274fc1a836ba3c23a3feebbd454d4423643ce80e2a9ac94fa54ca49f",
            (b"abcdefghbcdefghicdefghijdefghijkefghijklfghijklmghijklmnhijklmnoijklmnopjklmnopq"
             b"klmnopqrlmnopqrsmnopqrstnopqrstu"):
                "8e959b75dae313da8cf4f72814fc143f8f7779c6eb9f7fa17299aeadb6889018"
                "501d289e4900f7e4331b99dec4b5433ac7d329eeb6dd26545e96e55b874be909",
        }
        for msg, digest in vectors.items():
            self.assertEqual(hashlib.sha512(msg).hexdigest(), digest)
            self.assertEqual(self.c.sha512(msg).hex(), digest)

    def test_every_length_1_to_300(self):
        rng = random.Random(1)
        for n in range(1, 301):
            self.assert_hash(rng.randbytes(n))

    def test_padding_boundaries(self):
        rng = random.Random(2)
        for n in (111, 112, 127, 128, 129, 239, 240, 255, 256):
            for msg in (bytes(n), b"\xff" * n, b"A" * n, rng.randbytes(n)):
                self.assert_hash(msg)

    def test_random_lengths_up_to_16384(self):
        rng = random.Random(3)
        lengths = [rng.randrange(301, MAX_ONESHOT + 1) for _ in range(24)]
        lengths += [1023, 1024, 1025, 4096, 8191, 16255, 16256, 16383, MAX_ONESHOT]
        for n in lengths:
            self.assert_hash(rng.randbytes(n))

    def test_rejects_oversized_input(self):
        self.assert_reverts("", self.c.sha512, b"\x00" * (MAX_ONESHOT + 1))


class TestStreaming(ContractTestCase):
    def test_50000_bytes_in_chunks(self):
        rng = random.Random(4)
        msg = rng.randbytes(50_000)  # 390 whole blocks + an 80-byte tail
        want = hashlib.sha512(msg).digest()
        splits = {
            "irregular": [1, 7, 64, 3, 128, 2, 90, 33, 62],
            "one 49920-byte call": [390],
            "64-block chunks": [64] * 6 + [6],
            "with empty updates": [0, 200, 0, 190, 0],
        }
        for name, counts in splits.items():
            self.assertEqual(sum(counts), 390)
            digest = self.c.stream(msg, counts)
            self.assertEqual(digest.hex(), want.hex(), name)
            self.assertEqual(digest[:24], hashlib.sha512(msg).digest()[:24])

    def test_update_returns_standard_intermediate_state(self):
        """update() yields the FIPS intermediate hash value H(i), so states are portable."""
        rng = random.Random(5)
        data = rng.randbytes(128 * 5)
        state = IV_FIPS
        for i in range(5):
            state = py_compress(state, data[128 * i:128 * (i + 1)])
        self.assertEqual(self.c.update(self.c.iv(), data), state)
        self.assertEqual(self.c.update(self.c.update(self.c.iv(), data[:256]), data[256:]), state)

    def test_tail_lengths_and_matches_oneshot(self):
        rng = random.Random(6)
        for blocks in (0, 1, 3):
            for r in (0, 1, 31, 32, 33, 111, 112, 113, 127):
                msg = rng.randbytes(128 * blocks + r)
                want = hashlib.sha512(msg).digest()
                self.assertEqual(self.c.stream(msg, [blocks]), want, (blocks, r))
                self.assertEqual(self.c.sha512(msg), want, (blocks, r))

    def test_maximal_update_chunk(self):
        rng = random.Random(7)
        msg = rng.randbytes(MAX_UPDATE + 300)
        self.assertEqual(self.c.stream(msg, [512, 2]), hashlib.sha512(msg).digest())

    def test_empty_update_is_identity(self):
        iv = self.c.iv()
        self.assertEqual(self.c.update(iv, b""), iv)

    def test_input_validation(self):
        iv = self.c.iv()
        self.assert_reverts("sha512: data must be whole 128-byte blocks", self.c.update, iv, b"\x01" * 100)
        bad = list(iv)
        bad[3] = 1 << 64
        self.assert_reverts("sha512: state word exceeds 64 bits", self.c.update, bad, b"")
        self.assert_reverts("sha512: state word exceeds 64 bits", self.c.finalize, bad, b"", 0)
        self.assert_reverts("sha512: tail length must be total_len % 128", self.c.finalize, iv, b"abc", 4)
        self.assert_reverts("sha512: tail length must be total_len % 128", self.c.finalize, iv, b"", 128 + 5)
        self.assert_reverts("", self.c.update, iv, b"\x00" * (MAX_UPDATE + 128))


class TestRefget(ContractTestCase):
    def test_acgt_example(self):
        t24 = self.c.sha512t24u(b"ACGT")
        self.assertEqual(t24, hashlib.sha512(b"ACGT").digest()[:24])
        self.assertEqual(b64url(t24), "aKF498dAxcJAqme6QYQ7EZ07-fiw8Kw2")
        self.assertEqual(self.c.refget_id(t24), "SQ.aKF498dAxcJAqme6QYQ7EZ07-fiw8Kw2")

    def test_refget_id_matches_base64url(self):
        rng = random.Random(8)
        digests = [bytes(24), b"\xff" * 24]
        for start in (0, 32):  # two digests whose 32 six-bit groups cover all 64 values
            v = 0
            for i in range(32):
                v = (v << 6) | (start + i)
            digests.append(v.to_bytes(24, "big"))
        digests += [rng.randbytes(24) for _ in range(100)]
        for d in digests:
            self.assertEqual(self.c.refget_id(d), "SQ." + b64url(d), d.hex())

    def test_long_sequence_via_streaming(self):
        rng = random.Random(9)
        seq = "".join(rng.choice("ACGT") for _ in range(40_000)).encode()
        digest = self.c.stream(seq, [len(seq) // 128])
        self.assertEqual(self.c.refget_id(digest[:24]), "SQ." + b64url(hashlib.sha512(seq).digest()[:24]))


class TestGas(ContractTestCase):
    def test_gas_report(self):
        c, rng = self.c, random.Random(10)
        iv = c.iv()

        def upd(nblocks: int) -> CallResult:
            return c.call("update(uint256[8],bytes)", [iv, rng.randbytes(128 * nblocks)], ["uint256[8]"])

        def oneshot(n: int) -> CallResult:
            return c.call("sha512(bytes)", [rng.randbytes(n)], ["bytes32[2]"])

        per_block = (upd(64).execution_gas - upd(32).execution_gas) / 32
        per_block_oneshot = (oneshot(16384).execution_gas - oneshot(8192).execution_gas) / 64
        rows = [
            ("sha512, 0 bytes", oneshot(0)),
            ("sha512, 1 KiB", oneshot(1024)),
            ("sha512, 16 KiB", oneshot(16384)),
            ("sha512t24u, b'ACGT'", c.call("sha512t24u(bytes)", [b"ACGT"], ["bytes24"])),
            ("refget_id", c.call("refget_id(bytes24)", [bytes(range(24))], ["string"])),
            ("update, 0 bytes", upd(0)),
            ("update, 1 block", upd(1)),
            ("update, 64 KiB (512 blocks)", upd(512)),
            ("finalize, empty tail", c.call("finalize(uint256[8],bytes,uint256)", [iv, b"", 0], ["bytes32[2]"])),
            ("finalize, 120-byte tail", c.call("finalize(uint256[8],bytes,uint256)",
                                               [iv, rng.randbytes(120), 120], ["bytes32[2]"])),
        ]
        print(f"\n  Sha512.vy gas (pyrevm, {SPEC_ID}); runtime code {c.runtime_size} bytes, "
              f"deployment {c.deploy_gas:,} gas")
        print(f"  marginal per 128-byte block: {per_block:,.0f} execution gas (update), "
              f"{per_block_oneshot:,.0f} (sha512)")
        print(f"  = {8 * per_block:,.0f} gas per KiB, {per_block / 128:,.1f} gas per byte; random calldata "
              f"adds about {16 * 128:,} gas per block on top")
        print(f"  {'call':<30}{'gas_used (tx)':>16}{'execution':>14}")
        for label, r in rows:
            print(f"  {label:<30}{r.gas_used:>16,}{r.execution_gas:>14,}")

        # Loose regression guards.
        self.assertLess(per_block, 40_000)
        self.assertLess(dict(rows)["update, 64 KiB (512 blocks)"].gas_used, 30_000_000)


if __name__ == "__main__":
    unittest.main(verbosity=2)
